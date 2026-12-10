"""Prepare RF2-PPI paired MSA a3m files for ColabFold paired-MSA mode.

Patches each `<pair>.a3m` with a `#L1,L2\\t1,1` chain-split header.
The model-3 runner explicitly applies the 200 residue-index offset; a chain
header alone does not guarantee that setting in every ColabFold version.

Aligned residues and lowercase insertions are preserved. Annotation records
and insertion-gap dots are removed, and paired headers contain two labels.
"""

from __future__ import annotations

from contextlib import nullcontext
import csv
import multiprocessing as mp
import os
from pathlib import Path
import re

from loguru import logger
from tqdm import tqdm
import typer

app = typer.Typer()
ANNOTATIONS = {"ss_pred", "ss_conf", "ss_dssp", "sa_dssp"}
AMINO_ACIDS = set("ARNDCQEGHILKMFPSTWYVX-")


def _load_pair_lengths(index_tsv: Path) -> dict[str, tuple[int, int | None]]:
    """Read a headerless MSA/L1 index or a named pair/length_a/length_b TSV."""
    with index_tsv.open(newline="", encoding="utf-8-sig") as handle:
        rows = [row for row in csv.reader(handle, delimiter="\t") if row]
    if not rows:
        raise ValueError(f"Empty index: {index_tsv}")
    named = "length_a" in rows[0]
    header = rows.pop(0) if named else None
    lengths = {}
    for row in rows:
        if named:
            if len(row) != len(header):
                raise ValueError("Malformed named pair index")
            item = dict(zip(header, row))
            names = {item.get("pair_id", "")}
            for key in ("source_a3m", "paired_hhfilter90", "msa_path"):
                if item.get(key):
                    names.add(Path(item[key]).stem)
            l1 = int(item["length_a"])
            l2 = int(item["length_b"]) if item.get("length_b") else None
        else:
            if len(row) != 2:
                raise ValueError("Legacy index must have exactly two columns: MSA and L1")
            names, l1, l2 = {Path(row[0]).stem}, int(row[1]), None
        if l1 <= 0 or (l2 is not None and l2 <= 0):
            raise ValueError("Chain lengths must be positive")
        for name in names - {""}:
            if name in lengths and lengths[name] != (l1, l2):
                raise ValueError(f"Conflicting lengths for {name}")
            lengths[name] = (l1, l2)
    return lengths


def _records(a3m_path: Path):
    """Read wrapped A3M biological records without comment metadata."""
    header, parts = None, []
    with a3m_path.open(encoding="utf-8-sig") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if header is not None and header.split()[0] not in ANNOTATIONS:
                    yield header, "".join(parts)
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError("Empty A3M header")
            elif header is None:
                raise ValueError("Sequence appears before the first A3M header")
            else:
                parts.append("".join(line.split()))
    if header is not None and header.split()[0] not in ANNOTATIONS:
        yield header, "".join(parts)


def _read_first_query_len(a3m_path: Path) -> int:
    """Return the length (in chars, gaps included) of the first sequence entry.

    a3m structure: lines starting with '>' are headers; subsequent non-'>' lines
    until the next '>' or EOF concatenate to one sequence.
    """
    for _, sequence in _records(a3m_path):
        if "-" in sequence or sequence != sequence.upper() or "." in sequence:
            raise ValueError("The concatenated query must be uppercase and gap-free")
        return len(sequence)
    raise ValueError("A3M has no biological records")


def _patch_one(args: tuple[str, str, int, int | None]) -> dict | None:
    """Patch a single a3m: prepend '#L1,L2\\t1,1' header. Returns audit record or error."""
    src, dst, l1, expected_l2 = args
    src_path = Path(src)
    dst_path = Path(dst)
    temporary = dst_path.with_name(f".{dst_path.name}.{os.getpid()}.tmp")
    try:
        if src_path.resolve() == dst_path.resolve():
            raise ValueError("Input and output A3M paths must differ")
        total = _read_first_query_len(src_path)
        if total <= l1:
            return {"__error__": f"{src_path.name}: query len {total} <= L1 {l1}"}
        l2 = total - l1
        if expected_l2 is not None and l2 != expected_l2:
            raise ValueError(f"Query length disagrees with indexed L1/L2: {l1}/{expected_l2}")
        with src_path.open(encoding="utf-8-sig") as handle:
            leading = handle.readline().strip()
        metadata = re.fullmatch(r"#(\d+),(\d+)\s+(\d+),(\d+)", leading)
        if metadata and tuple(map(int, metadata.groups())) != (l1, l2, 1, 1):
            raise ValueError("Existing chain metadata disagrees with two-chain L1/L2")
        dst_path.parent.mkdir(parents=True, exist_ok=True)
        count = 0
        with temporary.open("w", encoding="utf-8") as fout:
            fout.write(f"#{l1},{l2}\t1,1\n")
            for header, sequence in _records(src_path):
                sequence = sequence.replace(".", "")
                aligned = re.sub(r"[a-z]", "", sequence)
                if len(aligned) != total or set(aligned) - AMINO_ACIDS:
                    raise ValueError(f"Invalid aligned sequence: {header}")
                if any(c.islower() and c.upper() not in AMINO_ACIDS for c in sequence):
                    raise ValueError(f"Invalid insertion symbol: {header}")
                if set(aligned[:l1]) == {"-"} or set(aligned[l1:]) == {"-"}:
                    raise ValueError(f"Unpaired/all-gap chain: {header}")
                if "\t" not in header:
                    header = f"{header}\t{header}"
                if len(header.split("\t")) != 2:
                    raise ValueError("Expected two labels in each paired header")
                fout.write(f">{header}\n{sequence}\n")
                count += 1
        if count < 2:
            raise ValueError("Paired MSA needs a query and at least one homolog")
        os.replace(temporary, dst_path)
        return {"pair": src_path.stem, "L1": l1, "L2": l2, "n_sequences": count}
    except Exception as exc:  # noqa: BLE001
        return {"__error__": f"{src_path.name}: {exc}"}
    finally:
        temporary.unlink(missing_ok=True)


def _worker_init() -> None:
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[var] = "1"


@app.command()
def main(
    input_dir: Path = typer.Option(..., help="Directory of RF2-PPI paired MSA a3m files"),  # noqa: B008
    output_dir: Path = typer.Option(..., help="Directory to write patched a3m files"),  # noqa: B008
    index_tsv: Path = typer.Option(..., help="Legacy MSA/L1 index or named pair/length TSV"),  # noqa: B008
    n_workers: int = typer.Option(1, help="Parallel worker processes (0 = os.cpu_count())"),
    chunksize: int = typer.Option(64, help="Tasks per IPC batch"),
):
    if n_workers <= 0:
        n_workers = os.cpu_count() or 1
    logger.info(f"Loading L1 from {index_tsv}")
    l1_map = _load_pair_lengths(index_tsv)
    logger.info(f"Indexed {len(l1_map)} pairs")

    a3m_files = sorted(input_dir.glob("*.a3m"))
    logger.info(f"Found {len(a3m_files)} a3m files in {input_dir}")

    tasks: list[tuple[str, str, int, int | None]] = []
    missing: list[str] = []
    for f in a3m_files:
        if f.stem not in l1_map:
            missing.append(f.stem)
            continue
        l1, l2 = l1_map[f.stem]
        tasks.append((str(f), str(output_dir / f.name), l1, l2))
    if missing:
        raise ValueError(f"Input A3Ms missing in the index: {missing[:10]}")
    if not tasks:
        raise ValueError("No A3M inputs found")

    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Patching {len(tasks)} files | workers={n_workers} | chunksize={chunksize}")

    n_ok, n_fail = 0, 0
    ctx = mp.get_context("fork")
    manager = (
        ctx.Pool(processes=n_workers, initializer=_worker_init)
        if n_workers > 1
        else nullcontext(None)
    )
    with manager as pool:
        iterator = (
            pool.imap_unordered(_patch_one, tasks, chunksize=chunksize)
            if pool
            else map(_patch_one, tasks)
        )
        for rec in tqdm(
            iterator,
            total=len(tasks),
            desc="Patching a3m",
        ):
            if rec is None:
                continue
            if "__error__" in rec:
                n_fail += 1
                if n_fail <= 20:
                    logger.warning(rec["__error__"])
            else:
                n_ok += 1
    logger.success(f"Patched {n_ok} / {len(tasks)} files (failed: {n_fail}) -> {output_dir}")
    if n_fail:
        raise typer.Exit(code=1)


if __name__ == "__main__":
    app()

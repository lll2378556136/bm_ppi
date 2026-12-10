from __future__ import annotations

from contextlib import nullcontext
import csv
import json
import multiprocessing as mp
import os
from pathlib import Path
import pickle
import re

from loguru import logger
import numpy as np
from tqdm import tqdm
import typer

from prepare_msa_for_colabfold import _load_pair_lengths

app = typer.Typer()

# Match: <pair>_all_rank_<rank>_<arch>_model_<model>_seed_000.pickle
PICKLE_PATTERN = re.compile(
    r"^(?P<pair>.+)_all_rank_(?P<rank>\d{3})_"
    r"(?P<arch>alphafold2(?:_ptm|_multimer_v3)?)"
    r"_model_(?P<model>\d)_seed_(?P<seed>\d+)\.pickle$"
)


def _softmax(x: np.ndarray, axis: int = -1) -> np.ndarray:
    x = x.astype(np.float32)
    x = x - x.max(axis=axis, keepdims=True)
    e = np.exp(x)
    return e / e.sum(axis=axis, keepdims=True)


def _contact_prob_under(distogram: dict, distance_cutoff: float) -> np.ndarray:
    """Compute per-residue-pair contact probability: sum of distogram bins under cutoff (Å)."""
    bin_edges = np.asarray(distogram["bin_edges"], dtype=np.float32)
    logits = np.asarray(distogram["logits"], dtype=np.float32)
    if logits.ndim != 3 or logits.shape[0] != logits.shape[1]:
        raise ValueError("Expected a square residue-by-residue distogram")
    if bin_edges.shape != (logits.shape[-1] - 1,) or not np.all(np.diff(bin_edges) > 0):
        raise ValueError("Invalid distogram bin edges")
    if not np.isfinite(bin_edges).all() or not np.isfinite(logits).all():
        raise ValueError("Nonfinite distogram values")
    probs = _softmax(logits, axis=-1)
    # 64 bins, 63 edges. bin k upper edge = bin_edges[k] for k<63, else +inf.
    upper = np.concatenate([bin_edges, [np.inf]])
    mask = upper <= distance_cutoff
    if not mask.any() or mask.all():
        raise ValueError("Invalid contact distance cutoff")
    return np.clip(probs[..., mask].sum(axis=-1), 0.0, 1.0)


# Task tuple: (pickle_path, L1, L2, pair, architecture, rank, model_id, seed).
Task = tuple[str, int, int, str, str, int, int, int]


def _read_a3m_chain_split(a3m_path: Path) -> tuple[int, int] | None:
    """Parse `#L1,L2\t1,1` header from a ColabFold a3m. Return (L1, L2) or None."""
    try:
        with open(a3m_path, "r") as fh:
            first = fh.readline().strip()
    except OSError:
        return None
    if not first.startswith("#"):
        return None
    # Format: "#L1,L2\t1,1" (multi-chain) or "#T\t1" (single-chain).
    body = first[1:].split("\t", 1)[0]
    if "," not in body:
        return None
    try:
        l1, l2 = (int(x) for x in body.split(",", 1))
    except ValueError:
        return None
    return l1, l2


def _worker_init() -> None:
    """Limit BLAS/OpenMP threads inside each worker to avoid oversubscription."""
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[var] = "1"
    try:
        from threadpoolctl import threadpool_limits

        threadpool_limits(1)
    except Exception as exc:  # noqa: BLE001
        logger.debug(f"Optional threadpoolctl limit was unavailable: {exc}")


def _empty_record(task: Task, status: str, error: str) -> dict:
    """Keep failed/pending pairs without manufacturing a zero score."""
    _, l1, l2, pair, architecture, rank, model_id, seed = task
    return {
        "pair": pair,
        "network": "AFmm" if "multimer" in architecture else "AF2",
        "model_type": architecture,
        "rank": rank,
        "model_id": model_id,
        "seed": seed,
        "L1": l1,
        "L2": l2,
        "linker": None,
        "interaction_probability": None,
        "AFIntProb": None,
        "mean_plddt": None,
        "ptm": None,
        "ranking_confidence": None,
        "status": status,
        "error": error,
    }


def _process_pickle(task: Task) -> dict:
    """Load one pickle and return per-model record.

    Some legacy PTM outputs contain a linker. The paper-mode monomer output
    must have exactly L1+L2 positions. Neither score includes linker positions.
    """
    pkl_path, l1, l2, pair, architecture, _rank, _model_id, _seed = task
    try:
        with open(pkl_path, "rb") as fh:
            d = pickle.load(fh)
        contact = _contact_prob_under(d["distogram"], distance_cutoff=12.0)
        total = contact.shape[0]
        if l1 <= 0 or l2 <= 0 or l1 + l2 > total:
            raise ValueError(f"Invalid L1={l1} L2={l2} total={total}: {pair}")
        if architecture == "alphafold2" and l1 + l2 != total:
            raise ValueError("Paper model-3 output must have exactly L1+L2 positions")
        b_start = total - l2  # skip any linker between chain A end and chain B start
        inter = contact[:l1, b_start:]
        plddt = np.asarray(d["plddt"], dtype=np.float32)
        score = float(inter.max())
        if not np.isfinite(score) or not 0 <= score <= 1.000001:
            raise ValueError("Invalid cross-chain contact probability")
        record = _empty_record(task, "SUCCESS", "")
        record.update(
            {
                "linker": total - l1 - l2,
                "interaction_probability": score,
                "AFIntProb": score,
                "mean_plddt": float(plddt.mean()),
                "ptm": float(np.asarray(d.get("ptm", np.nan))),
                "ranking_confidence": float(np.asarray(d.get("ranking_confidence", np.nan))),
            }
        )
        return record
    except Exception as exc:  # noqa: BLE001
        return _empty_record(task, "FAILED", f"{Path(pkl_path).name}: {exc}")


def _collect_tasks(
    cf_dir: Path,
    lengths: dict[str, tuple[int, int | None]],
    model_type: str = "alphafold2",
    model_id: int = 3,
) -> list[Task]:
    """Build per-pickle tasks.

    For each pair we first try to read L1/L2 from the ColabFold output
    `<pair>.a3m`. Named TSV lengths are also accepted. Both lengths must be
    known; deriving B's length from a potentially linker-padded matrix is unsafe.
    """
    tasks: list[Task] = []
    expected_seed = None
    settings_path = cf_dir / "af2_paper_settings.json"
    if settings_path.is_file():
        settings = json.loads(settings_path.read_text())
        if settings["model_type"] != model_type or settings["model_order"] != [model_id]:
            raise ValueError("Requested models differ from the recorded paper run")
        expected_seed = int(settings["random_seed"])
    missing_l1: set[str] = set()
    a3m_split_cache: dict[str, tuple[int, int] | None] = {}
    for pkl in cf_dir.glob("*_all_rank_*.pickle"):
        m = PICKLE_PATTERN.match(pkl.name)
        if not m:
            continue
        if m["arch"] != model_type or (model_id and int(m["model"]) != model_id):
            continue
        if expected_seed is not None and int(m["seed"]) != expected_seed:
            continue
        pair = m["pair"]
        # Per-pair a3m header (cached across the 5 ranks).
        if pair not in a3m_split_cache:
            a3m_split_cache[pair] = _read_a3m_chain_split(cf_dir / f"{pair}.a3m")
        split = a3m_split_cache[pair]
        if split is not None:
            l1, l2 = split
            if pair in lengths:
                indexed_a, indexed_b = lengths[pair]
                if indexed_a != l1 or (indexed_b is not None and indexed_b != l2):
                    raise ValueError(f"A3M chain metadata disagrees with the index: {pair}")
        elif pair in lengths and lengths[pair][1] is not None:
            l1, l2 = lengths[pair]
        else:
            missing_l1.add(pair)
            continue
        tasks.append(
            (str(pkl), l1, l2, pair, m["arch"], int(m["rank"]), int(m["model"]), int(m["seed"]))
        )
    if missing_l1:
        raise ValueError(f"Both chain lengths are required for: {sorted(missing_l1)[:10]}")
    return tasks


@app.command()
def main(
    cf_dir: Path = typer.Option(..., help="ColabFold output directory (AF2 or AFmm)"),  # noqa: B008
    output_tsv: Path = typer.Option(..., help="Output TSV path for per-model scores"),  # noqa: B008
    index_tsv: Path = typer.Option(..., help="Legacy MSA/L1 index or named pair/length TSV"),  # noqa: B008
    model_type: str = typer.Option(
        "alphafold2", help="alphafold2, alphafold2_ptm or alphafold2_multimer_v3"
    ),
    model_id: int = typer.Option(
        3, help="Model number; 0 selects every model of the requested type"
    ),
    final: bool = typer.Option(
        False, help="Mark missing expected outputs FAILED only after jobs finish"
    ),
    n_workers: int = typer.Option(1, help="Parallel worker processes (0 = os.cpu_count())"),
    chunksize: int = typer.Option(64, help="Tasks per IPC batch for imap_unordered"),
):
    if n_workers <= 0:
        n_workers = os.cpu_count() or 1
    if (
        model_type not in {"alphafold2", "alphafold2_ptm", "alphafold2_multimer_v3"}
        or not 0 <= model_id <= 5
    ):
        raise ValueError("Invalid requested model type or model number")
    logger.info(f"Loading L1 from {index_tsv}")
    l1_map = _load_pair_lengths(index_tsv)
    logger.info(f"Indexed {len(l1_map)} pairs")

    logger.info(f"Scanning pickles in {cf_dir}")
    tasks = _collect_tasks(cf_dir, l1_map, model_type, model_id)
    logger.info(f"Total tasks: {len(tasks)} | workers={n_workers} | chunksize={chunksize}")

    records: list[dict] = []
    n_fail = 0
    ctx = mp.get_context("fork")
    manager = (
        ctx.Pool(processes=n_workers, initializer=_worker_init)
        if n_workers > 1
        else nullcontext(None)
    )
    with manager as pool:
        iterator = (
            pool.imap_unordered(_process_pickle, tasks, chunksize=chunksize)
            if pool
            else map(_process_pickle, tasks)
        )
        for rec in tqdm(
            iterator,
            total=len(tasks),
            desc="Parsing models",
        ):
            if rec is None:
                continue
            if rec["status"] == "FAILED":
                n_fail += 1
                if n_fail <= 20:
                    logger.warning(rec["error"])
            records.append(rec)
    if n_fail:
        logger.warning(f"{n_fail} tasks failed (first 20 logged)")

    expected = cf_dir / "af2_paper_inputs.tsv"
    if expected.is_file() and model_type == "alphafold2" and model_id == 3:
        with expected.open(newline="", encoding="utf-8") as handle:
            expected_pairs = list(csv.DictReader(handle, delimiter="\t"))
        observed = {record["pair"] for record in records}
        for item in expected_pairs:
            if item["pair"] in observed:
                continue
            task = (
                "",
                int(item["L1"]),
                int(item["L2"]),
                item["pair"],
                model_type,
                0,
                model_id,
                -1,
            )
            records.append(
                _empty_record(
                    task, "FAILED" if final else "PENDING", "No selected model-3 pickle yet"
                )
            )
    if not records:
        raise ValueError("No matching model outputs or expected-input manifest found")
    records.sort(key=lambda record: (record["pair"], record["model_id"], record["seed"]))
    fields = [
        "pair",
        "network",
        "rank",
        "model_id",
        "L1",
        "L2",
        "linker",
        "interaction_probability",
        "mean_plddt",
        "ptm",
        "ranking_confidence",
        "AFIntProb",
        "status",
        "error",
        "model_type",
        "seed",
    ]
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    n_fail = sum(record["status"] == "FAILED" for record in records)
    n_pending = sum(record["status"] == "PENDING" for record in records)
    logger.success(
        f"Wrote {len(records)} rows (failed={n_fail}, pending={n_pending}) -> {output_tsv}"
    )


if __name__ == "__main__":
    app()

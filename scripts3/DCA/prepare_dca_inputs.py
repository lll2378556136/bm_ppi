#!/usr/bin/env python3
r"""Prepare full-query, two-chain DCA inputs from HHfilter90 A3Ms.

Requires Python >=3.8, no third-party packages. Run --help for field mappings.
Unified benchmark60_v2 index (run on the project server):

  python3 prepare_dca_inputs.py \
      --project-root /share/home/lll/projects/bm_ppi \
      --index /share/home/lll/projects/bm_ppi/data/interim/paired_msa_v1/benchmark60_v2_entity_pair_index.tsv \
      --msa-col paired_hhfilter90 --a-col entity_a --b-col entity_b \
      --total-length-col total_length --expected-pairs 8047 \
      --out /share/home/lll/projects/bm_ppi/data/interim/dca_input_v1

By default each source is MSA_DIR/PAIR_ID.a3m. Alternatively --msa-col
names a column containing paths relative to MSA_DIR (or absolute paths
inside it). Protein A must be the first block, then protein B, without
linkers or separators. Lengths must describe the actual full query used
to make the A3M. This script does not verify protein identity or chain
order against reference sequences, infer DCA, filter identity, estimate
Meff, trim columns, replace ambiguous residues, or remove unpaired rows.

For a unified index, --project-root replaces --msa-dir as the path base;
--msa-col is required and each resolved input must be in paired_hhfilter90/.
--total-length-col checks the declared total against length_a+length_b.
All source index columns (including entity, parent and run) are retained.
Duplicate checks use entity IDs, without collapsing pairs by parent IDs.

Outputs: dca_pair_index.tsv, dca_input_qc.tsv and aligned_fasta/*.fasta,
only after all inputs are checked. A valid query-only MSA is recorded as
SKIP_QUERY_ONLY in the QC table and excluded from the DCA index and FASTAs.
--expected-pairs counts all input pairs, including skipped query-only pairs.
Missing files, malformed alignments and other validation errors still stop
the batch. Output directory must not already exist. Positions are 1-based,
inclusive; chain B starts at length_a+1. Two records is only a minimum input
check, not a DCA reliability threshold. No DCA confidence cutoff is set.

Format reference: https://github.com/soedinglab/hh-suite/wiki
"""

import argparse
import csv
import re
import sys
import tempfile
from pathlib import Path


ALPHABET = set("ACDEFGHIKLMNPQRSTVWY-")
ANNOTATIONS = {"ss_pred", "ss_conf", "ss_dssp", "sa_dssp"}
INSERTIONS = re.compile(r"[a-z.]")
SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
FIELDS = ["pair_id", "protein_a", "protein_b", "length_a", "length_b",
          "total_length", "chain_b_start", "n_sequences", "msa_path",
          "source_a3m"]
QC_FIELDS = ["index_row", "dca_input_status", "dca_input_reason"]


def records(path, expected_lengths=None):
    """Stream wrapped FASTA/A3M records; skip hash-prefixed comments."""
    header, parts = None, []
    with path.open(encoding="utf-8-sig") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                metadata = re.fullmatch(r"#([0-9]+(?:,[0-9]+)*)\s+([0-9]+(?:,[0-9]+)*)", line)
                if metadata and expected_lengths is not None:
                    lengths = tuple(map(int, metadata.group(1).split(",")))
                    if lengths != expected_lengths:
                        raise ValueError(
                            f"{path}:{number}: A3M chain lengths {lengths} "
                            f"do not match indexed A/B lengths {expected_lengths}")
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError(f"{path}:{number}: empty FASTA header")
            elif header is None:
                raise ValueError(f"{path}:{number}: sequence before FASTA header")
            else:
                parts.append("".join(line.split()))
    if header is not None:
        yield header, "".join(parts)


def convert_a3m(source, destination, length_a, length_b):
    count = 0
    with destination.open("w", encoding="utf-8", newline="\n") as out:
        for header, raw in records(source, (length_a, length_b)):
            if header.split()[0] in ANNOTATIONS:
                continue
            # Uppercasing A3M insertions would incorrectly create columns.
            aligned = INSERTIONS.sub("", raw)
            if len(aligned) != length_a + length_b:
                raise ValueError(
                    f"{source}, {header!r}: {len(aligned)} match columns; "
                    f"expected {length_a}+{length_b}={length_a + length_b}")
            invalid = set(aligned) - ALPHABET
            if invalid:
                raise ValueError(
                    f"{source}, {header!r}: unsupported symbols "
                    f"{''.join(sorted(invalid))!r}; resolve before DCA")
            if count == 0 and (aligned != raw or "-" in aligned):
                raise ValueError(
                    f"{source}: first biological record must be the full, "
                    "uppercase, gap-free concatenated query")
            if (set(aligned[:length_a]) == {"-"} or
                    set(aligned[length_a:]) == {"-"}):
                raise ValueError(
                    f"{source}, {header!r}: one chain is entirely gaps; "
                    "resolve unpaired/empty rows before DCA")
            out.write(f">{header}\n{aligned}\n")
            count += 1
    if count == 0:
        raise ValueError(f"{source}: no biological sequence records")
    return count


def positive_length(value, label):
    if not re.fullmatch(r"[0-9]+", value) or int(value) < 1:
        raise ValueError(f"{label} must be a positive integer; got {value!r}")
    return int(value)


def prepare(args):
    index = args.index.expanduser().resolve()
    msa_dir = (args.project_root or args.msa_dir).expanduser().resolve()
    output = args.out.expanduser().resolve()
    if output.exists():
        raise ValueError(f"output already exists: {output}; choose a new directory")
    if not msa_dir.is_dir():
        raise ValueError(f"MSA directory does not exist: {msa_dir}")
    columns = [args.pair_col, args.a_col, args.b_col,
               args.len_a_col, args.len_b_col]
    if args.msa_col:
        columns.append(args.msa_col)
    if args.total_length_col:
        columns.append(args.total_length_col)
    if len(columns) != len(set(columns)):
        raise ValueError("each input field must map to a distinct TSV column")

    output.parent.mkdir(parents=True, exist_ok=True)
    with index.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)):
            raise ValueError("input TSV has duplicate headers")
        missing = set(columns) - set(headers)
        if missing:
            raise ValueError(f"missing columns: {sorted(missing)}; "
                             f"actual headers: {headers}")
        seen_ids, seen_pairs, seen_sources = set(), set(), set()
        rows, qc_rows, proteins = [], [], set()
        with tempfile.TemporaryDirectory(prefix=".dca_prepare_",
                                         dir=output.parent) as tmp:
            stage = Path(tmp) / "result"
            fasta_dir = stage / "aligned_fasta"
            fasta_dir.mkdir(parents=True)
            for line, row in enumerate(reader, 2):
                try:
                    if None in row or any(row.get(c) is None for c in columns):
                        raise ValueError("malformed TSV row")
                    values = [row[c].strip() for c in columns]
                    if not all(values):
                        raise ValueError("required field is empty")
                    pair_id, a, b, raw_la, raw_lb = values[:5]
                    if not SAFE_ID.fullmatch(pair_id):
                        raise ValueError(f"unsafe pair ID: {pair_id!r}")
                    if pair_id in seen_ids:
                        raise ValueError(f"duplicate pair ID: {pair_id}")
                    pair_key = tuple(sorted((a, b)))
                    if pair_key in seen_pairs:
                        raise ValueError(f"duplicate unordered protein pair: {a}, {b}")
                    la = positive_length(raw_la, args.len_a_col)
                    lb = positive_length(raw_lb, args.len_b_col)
                    if args.total_length_col:
                        declared = positive_length(row[args.total_length_col].strip(),
                                                   args.total_length_col)
                        if declared != la + lb:
                            raise ValueError(f"declared total_length {declared} != "
                                             f"length_a+length_b {la + lb}")
                    source_name = (row[args.msa_col].strip() if args.msa_col
                                   else f"{pair_id}.a3m")
                    source = (msa_dir / source_name).resolve()
                    try:
                        source.relative_to(msa_dir)
                    except ValueError:
                        raise ValueError(f"MSA path is outside the input root: {source}")
                    if args.project_root and source.parent.name != "paired_hhfilter90":
                        raise ValueError(f"expected a paired_hhfilter90 input: {source}")
                    if args.project_root and source.name != f"{pair_id}.a3m":
                        raise ValueError(f"MSA filename does not match pair_id: {source}")
                    if not source.is_file():
                        raise ValueError(f"MSA file does not exist: {source}")
                    if source in seen_sources:
                        raise ValueError(f"MSA reused by multiple pairs: {source}")
                    name = f"{pair_id}.fasta"
                    destination = fasta_dir / name
                    count = convert_a3m(source, destination, la, lb)
                    msa_path = str(output / "aligned_fasta" / name)
                    if count == 1:
                        # Delete only this newly generated staging file.
                        # The original A3M is preserved.
                        destination.unlink()
                        msa_path = ""
                    prepared = dict(row)
                    prepared.update(zip(FIELDS, [
                        pair_id, a, b, la, lb, la + lb, la + 1, count,
                        msa_path, str(source)]))
                    qc = dict(prepared)
                    qc.update(index_row=line,
                              dca_input_status=("SKIP_QUERY_ONLY" if count == 1
                                                else "PREPARED"),
                              dca_input_reason=("Only the query record is present; "
                                                "no paired homolog records"
                                                if count == 1 else ""))
                    qc_rows.append(qc)
                    if count >= 2:
                        rows.append(prepared)
                    seen_ids.add(pair_id)
                    seen_pairs.add(pair_key)
                    seen_sources.add(source)
                    proteins.update((a, b))
                    if len(qc_rows) % 250 == 0:
                        print(f"Checked {len(qc_rows)} pairs: {len(rows)} prepared, "
                              f"{len(qc_rows) - len(rows)} query-only skipped.", flush=True)
                except (ValueError, OSError) as exc:
                    raise ValueError(f"index row {line}: {exc}") from exc
            if not qc_rows:
                raise ValueError("input index contains no protein pairs")
            if args.expected_pairs is not None and len(qc_rows) != args.expected_pairs:
                raise ValueError(f"found {len(qc_rows)} input pairs; "
                                 f"expected {args.expected_pairs}")
            manifest = stage / "dca_pair_index.tsv"
            with manifest.open("w", encoding="utf-8", newline="") as out:
                output_fields = list(dict.fromkeys(FIELDS + headers))
                writer = csv.DictWriter(out, output_fields, delimiter="\t",
                                        lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            with (stage / "dca_input_qc.tsv").open("w", encoding="utf-8", newline="") as out:
                qc_fields = list(dict.fromkeys(output_fields + QC_FIELDS))
                writer = csv.DictWriter(out, qc_fields, delimiter="\t",
                                        lineterminator="\n")
                writer.writeheader()
                writer.writerows(qc_rows)
            stage.rename(output)
    print(f"Processed {len(qc_rows)} input pairs involving {len(proteins)} protein IDs.")
    print(f"Prepared {len(rows)} pairs; skipped {len(qc_rows) - len(rows)} query-only pairs.")
    print(f"Index: {output / 'dca_pair_index.tsv'}")
    print(f"QC: {output / 'dca_input_qc.tsv'}")
    print("n_sequences includes the query; it is not Meff.")
    print("Query-only means insufficient input, not a negative interaction result.")
    print("Lengths validated; A/B identity and order require reference-sequence confirmation.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                    formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--index", type=Path, required=True)
    roots = parser.add_mutually_exclusive_group(required=True)
    roots.add_argument("--msa-dir", type=Path,
                        help="HHfilter90 input directory")
    roots.add_argument("--project-root", type=Path,
                       help="path base for a unified index's paired_hhfilter90 column")
    parser.add_argument("--out", type=Path, required=True,
                        help="new output directory; absolute paths are written to index")
    parser.add_argument("--pair-col", default="pair_id")
    parser.add_argument("--a-col", default="protein_a")
    parser.add_argument("--b-col", default="protein_b")
    parser.add_argument("--len-a-col", default="length_a")
    parser.add_argument("--len-b-col", default="length_b")
    parser.add_argument("--total-length-col", help="optional column to check against A+B")
    parser.add_argument("--msa-col", help="TSV column of paths relative to the input root")
    parser.add_argument("--expected-pairs", type=int,
                        help="input count including query-only pairs; 8047 for benchmark60_v2")
    args = parser.parse_args()
    if args.project_root and not args.msa_col:
        parser.error("--project-root requires --msa-col (e.g. paired_hhfilter90)")
    if args.expected_pairs is not None and args.expected_pairs < 1:
        parser.error("--expected-pairs must be positive")
    try:
        return prepare(args)
    except (ValueError, OSError, csv.Error) as exc:
        print(f"ERROR: {exc}\nNo completed DCA input directory was published.",
              file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
r"""Encode prepared paired MSAs using the supplied author's parse_a3m mapping.

Requires Python >=3.8 and NumPy. Run on a compute node, after step 1.

  python3 scripts/encode_dca_msa.py \
      --index data/interim/dca_input_v1/dca_pair_index.tsv \
      --expected-pairs 7949 --pairs-per-npz 100 \
      --out data/interim/dca_integer_v1

Alphabet: ARNDCQEGHILKMFPSTWYV- -> 0..20. Unknown ASCII symbols also map
to 20, matching the supplied parse_a3m function. This reads ALREADY ALIGNED
FASTA from step 1: it never removes lowercase characters or insertion columns.
Sequence order, the query row, alignment columns and chain boundaries remain
unchanged. Relative msa_path values are resolved against the input index's
directory; absolute paths from step 1 are supported directly.

Outputs: batches/msa_0000.npz etc., dca_integer_index.tsv and encoding.json.
Each NPZ has a uint8 matrix under each pair_id key, plus the string array
__alphabet. Matrix shape is (n_sequences, length_a+length_b). Read a pair:

  with np.load(row['npz_path'], allow_pickle=False) as archive:
      matrix = archive[row['npz_key']]
      alphabet = archive['__alphabet'].item()

Arrays are written individually into standard compressed NPZ archives; memory
holds one MSA matrix at a time, rather than all matrices in a batch. Each
completed archive's keys and first/last matrix are read back for verification.
All input index columns are retained. Output directory must not already exist;
it is published only when the entire conversion and verification succeed.
"""

import argparse
import csv
import json
import re
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np


ALPHABET = "ARNDCQEGHILKMFPSTWYV-"
GAP_CODE = 20
SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
REQUIRED = ["pair_id", "length_a", "length_b", "total_length",
            "n_sequences", "msa_path"]
ADDED = ["npz_path", "npz_key", "matrix_dtype", "unknown_symbols_to_gap"]
LOOKUP = np.full(256, GAP_CODE, dtype=np.uint8)
for _code, _residue in enumerate(ALPHABET):
    LOOKUP[ord(_residue)] = _code


def positive_int(value, label):
    if not re.fullmatch(r"[0-9]+", value) or int(value) < 1:
        raise ValueError(f"{label} must be a positive integer; got {value!r}")
    return int(value)


def fasta_records(path):
    """Read wrapped, aligned FASTA without changing biological symbols."""
    header, parts = None, []
    with path.open(encoding="utf-8-sig") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError(f"{path}:{line_number}: empty FASTA header")
            elif header is None:
                raise ValueError(f"{path}:{line_number}: sequence before FASTA header")
            else:
                parts.append("".join(line.split()))
    if header is not None:
        yield header, "".join(parts)


def encode_fasta(path, n_sequences, length):
    matrix = np.empty((n_sequences, length), dtype=np.uint8)
    count, unknown_count = 0, 0
    for header, sequence in fasta_records(path):
        if count >= n_sequences:
            raise ValueError(f"{path}: more than indexed {n_sequences} records")
        if len(sequence) != length:
            raise ValueError(f"{path}, {header!r}: {len(sequence)} columns; expected {length}")
        try:
            raw = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
        except UnicodeEncodeError as exc:
            raise ValueError(f"{path}, {header!r}: non-ASCII residue symbol") from exc
        if np.any(raw < 32) or np.any(raw > 126):
            raise ValueError(f"{path}, {header!r}: non-printable residue symbol")
        codes = LOOKUP[raw]
        unknown_count += int(np.count_nonzero((codes == GAP_CODE) & (raw != ord("-"))))
        matrix[count] = codes
        count += 1
    if count != n_sequences:
        raise ValueError(f"{path}: {count} records; expected indexed {n_sequences}")
    return matrix, unknown_count


def load_index(path, expected_pairs):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)):
            raise ValueError("duplicate input TSV headers")
        missing = set(REQUIRED) - set(headers)
        if missing:
            raise ValueError(f"missing index columns: {sorted(missing)}")
        if set(ADDED) & set(headers):
            raise ValueError("input already has integer-encoding columns; use step 1's index")
        rows, seen_ids, seen_paths = [], set(), set()
        for line, row in enumerate(reader, 2):
            try:
                if None in row or any(row.get(c) is None for c in headers):
                    raise ValueError("malformed TSV row")
                if any(not row[c].strip() for c in REQUIRED):
                    raise ValueError("required field is empty")
                pair_id = row["pair_id"].strip()
                if not SAFE_ID.fullmatch(pair_id) or pair_id in seen_ids:
                    raise ValueError(f"invalid or duplicate pair_id: {pair_id!r}")
                la = positive_int(row["length_a"].strip(), "length_a")
                lb = positive_int(row["length_b"].strip(), "length_b")
                total = positive_int(row["total_length"].strip(), "total_length")
                count = positive_int(row["n_sequences"].strip(), "n_sequences")
                if total != la + lb:
                    raise ValueError(f"total_length {total} != length_a+length_b {la + lb}")
                if "chain_b_start" in row and positive_int(
                        row["chain_b_start"].strip(), "chain_b_start") != la + 1:
                    raise ValueError("chain_b_start must equal length_a+1 (1-based)")
                if count < 2:
                    raise ValueError("query-only input; use dca_pair_index.tsv, not the QC table")
                source = Path(row["msa_path"].strip()).expanduser()
                if not source.is_absolute():
                    source = path.parent / source
                source = source.resolve()
                if not source.is_file():
                    raise ValueError(f"MSA does not exist: {source}")
                if source in seen_paths:
                    raise ValueError(f"MSA path reused by multiple pairs: {source}")
                rows.append((row, pair_id, source, count, total))
                seen_ids.add(pair_id)
                seen_paths.add(source)
            except (ValueError, OSError) as exc:
                raise ValueError(f"index row {line}: {exc}") from exc
    if not rows:
        raise ValueError("input DCA index is empty")
    if expected_pairs is not None and len(rows) != expected_pairs:
        raise ValueError(f"found {len(rows)} input pairs; expected {expected_pairs}")
    return headers, rows


def write_array(archive, key, array):
    # NPZ is a ZIP of NPY entries. Streaming avoids retaining a batch in RAM.
    with archive.open(f"{key}.npy", "w", force_zip64=True) as member:
        np.save(member, array, allow_pickle=False)


def verify_archive(path, expected):
    """Check all keys and fully compare the first/last matrix to FASTA input."""
    with np.load(path, allow_pickle=False) as archive:
        keys = [pair_id for _, pair_id, _, _, _ in expected]
        if set(archive.files) != set(keys + ["__alphabet"]):
            raise ValueError(f"NPZ key mismatch: {path}")
        if archive["__alphabet"].item() != ALPHABET:
            raise ValueError(f"NPZ alphabet mismatch: {path}")
        samples = [expected[0]]
        if len(expected) > 1:
            samples.append(expected[-1])
        for _, pair_id, source, count, total in samples:
            restored = archive[pair_id]
            if restored.dtype != np.uint8 or restored.shape != (count, total):
                raise ValueError(f"NPZ read-back mismatch: {path}, {pair_id}")
            checked = 0
            for _, sequence in fasta_records(source):
                original_row = LOOKUP[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]
                if checked >= count or not np.array_equal(restored[checked], original_row):
                    raise ValueError(f"NPZ read-back mismatch: {path}, {pair_id}, row {checked + 1}")
                checked += 1
            if checked != count:
                raise ValueError(f"NPZ read-back count mismatch: {path}, {pair_id}")
            del restored


def pack(args):
    index = args.index.expanduser().resolve()
    output = args.out.expanduser().resolve()
    if output.exists():
        raise ValueError(f"output already exists: {output}; choose a new directory")
    headers, rows = load_index(index, args.expected_pairs)
    output.parent.mkdir(parents=True, exist_ok=True)
    encoded_rows, total_unknown, pairs_with_unknown = [], 0, 0
    archives = 0
    with tempfile.TemporaryDirectory(prefix=".dca_encode_", dir=output.parent) as tmp:
        stage = Path(tmp) / "result"
        batches = stage / "batches"
        batches.mkdir(parents=True)
        for start in range(0, len(rows), args.pairs_per_npz):
            batch = rows[start:start + args.pairs_per_npz]
            name = f"msa_{archives:04d}.npz"
            archive_path = batches / name
            with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED,
                                 compresslevel=6, allowZip64=True) as archive:
                write_array(archive, "__alphabet", np.array(ALPHABET))
                for row, pair_id, source, count, total in batch:
                    try:
                        matrix, unknown = encode_fasta(source, count, total)
                        write_array(archive, pair_id, matrix)
                        del matrix
                    except (ValueError, OSError) as exc:
                        raise ValueError(f"pair {pair_id}: {exc}") from exc
                    prepared = dict(row)
                    prepared.update(npz_path=str(output / "batches" / name),
                                    npz_key=pair_id, matrix_dtype="uint8",
                                    unknown_symbols_to_gap=unknown)
                    encoded_rows.append(prepared)
                    total_unknown += unknown
                    pairs_with_unknown += int(unknown > 0)
            verify_archive(archive_path, batch)
            archives += 1
            print(f"Encoded {len(encoded_rows)}/{len(rows)} pairs; "
                  f"verified NPZ batch {archives}.", flush=True)
        with (stage / "dca_integer_index.tsv").open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, headers + ADDED, delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(encoded_rows)
        metadata = {
            "format_version": 1,
            "encoding_source": "User-provided author parse_a3m function",
            "alphabet": ALPHABET,
            "residue_to_integer": {aa: i for i, aa in enumerate(ALPHABET)},
            "gap_code": GAP_CODE,
            "unknown_symbol_policy": "Map unknown printable ASCII symbols to 20",
            "dtype": "uint8",
            "matrix_axes": ["sequences (original FASTA order, query included)",
                            "alignment columns (protein A followed by protein B)"],
            "chain_a_python_slice": "matrix[:, :length_a]",
            "chain_b_python_slice": "matrix[:, length_a:]",
            "input_index": str(index),
            "n_pairs": len(encoded_rows),
            "n_npz_files": archives,
            "pairs_per_npz": args.pairs_per_npz,
            "npz_matrix_key": "pair_id; __alphabet is reserved encoding metadata",
            "unknown_symbols_to_gap": total_unknown,
            "pairs_with_unknown_symbols": pairs_with_unknown,
            "verification": "All archive keys; full first/last matrix comparison per archive",
            "numpy_version": np.__version__,
        }
        with (stage / "encoding.json").open("w", encoding="utf-8") as out:
            json.dump(metadata, out, indent=2, ensure_ascii=False)
            out.write("\n")
        stage.rename(output)
    print(f"Packed {len(encoded_rows)} matrices into {archives} compressed NPZ files.")
    print(f"Index: {output / 'dca_integer_index.tsv'}")
    print(f"Encoding: {output / 'encoding.json'}")
    print(f"Unknown symbols mapped to 20: {total_unknown} in {pairs_with_unknown} pairs.")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                    formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--index", type=Path, required=True,
                        help="step 1's dca_pair_index.tsv, containing prepared pairs only")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--expected-pairs", type=int, help="optional input pair count check")
    parser.add_argument("--pairs-per-npz", type=int, default=100)
    args = parser.parse_args()
    if args.pairs_per_npz < 1:
        parser.error("--pairs-per-npz must be positive")
    if args.expected_pairs is not None and args.expected_pairs < 1:
        parser.error("--expected-pairs must be positive")
    try:
        return pack(args)
    except (ValueError, OSError, csv.Error, zipfile.BadZipFile, MemoryError) as exc:
        print(f"ERROR: {exc}\nNo completed integer-MSA directory was published.",
              file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())

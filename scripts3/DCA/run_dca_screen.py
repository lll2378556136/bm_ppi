#!/usr/bin/env python3
r"""Run M5.3 TensorFlow DCA -> cross-chain APC -> max -> strict >0.12.

Keep dca_m53.py beside this script. Requires NumPy and TensorFlow with
tf.compat.v1 support. Use an allocated compute node. For an initial test:

  pixi run python scripts/run_dca_screen.py --check-env --device gpu
  pixi run python scripts/run_dca_screen.py \
      --index data/interim/dca_integer_v1/dca_integer_index.tsv \
      --expected-pairs 7949 --device gpu --limit 3 \
      --out data/interim/dca_smoke_v1

For the complete run, omit --limit and use a new output directory. --resume
continues an interrupted run with identical inputs/settings. --retry-failed
with --resume also retries recorded failures. --batch-index K selects the
K-th input NPZ (zero-based, 0..79 for the current dataset) and writes to
OUT/batch_KKKK. --expected-pairs always checks the entire input index.

Scores and error details are checkpointed after each pair. Failure scores
remain empty. Summaries are regenerated from the checkpoint on resume.
GPU tensor sizes are checked from index metadata before loading each MSA.
Tensors exceeding the int32 element limit are recorded as FAILED with code
TF_GPU_INT32_LIMIT; they never enter TensorFlow's GPU computation. In the
21-state covariance implementation this rejects total_length >= 2207.
--save-matrices optionally saves each pair's raw float16 and APC float64
cross-chain matrices in a separate NPZ. It is off by default to limit files.
RF2-PPI input uses source_a3m (the HHfilter90 paired MSA) when available,
otherwise msa_path, followed by length_a. Residue positions are 1-based
within each entity/segment, not automatically mapped to parent proteins.
"""

import argparse
from collections import Counter
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time
import zipfile

import numpy as np

from dca_m53 import ALPHABET, METHOD, DCAFailure, M53Engine, summarize


RESULT_FIELDS = ["dca_status", "dca_score", "passes_dca", "dca_threshold", "meff",
                 "top_a_residue", "top_b_residue", "dca_error_type", "dca_error_message",
                 "dca_seconds", "dca_matrix_path"]
GPU_INT32_MAX = 2**31 - 1


def gpu_tensor_sizes(n_sequences, total_length):
    # Python integers avoid overflowing during the size check itself.
    nr, nc, ns = int(n_sequences), int(total_length), len(ALPHABET)
    if nr < 2 or nc < 2:
        raise DCAFailure("MSA_SHAPE", "need at least two sequences and two alignment columns")
    return {
        "one_hot[N,L,21]": nr * nc * ns,
        "sequence_identity[N,N]": nr * nr,
        "covariance[21L,21L]": (nc * ns)**2,
    }


def check_gpu_tensor_sizes(n_sequences, total_length):
    sizes = gpu_tensor_sizes(n_sequences, total_length)
    oversized = {name: count for name, count in sizes.items() if count > GPU_INT32_MAX}
    if oversized:
        detail = "; ".join(f"{name}={count}" for name, count in oversized.items())
        raise DCAFailure("TF_GPU_INT32_LIMIT",
                         f"n_sequences={n_sequences}, total_length={total_length}; "
                         f"{detail} exceeds GPU int32 element limit {GPU_INT32_MAX}")


def index_rows(path, expected, batch_index, limit):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []
        needed = {"pair_id", "npz_path", "npz_key", "length_a", "length_b",
                  "total_length", "n_sequences", "msa_path"}
        if len(headers) != len(set(headers)) or not needed.issubset(headers):
            raise ValueError("invalid integer-MSA index headers")
        if set(headers) & set(RESULT_FIELDS):
            raise ValueError("use dca_integer_index.tsv as input, not a DCA results table")
        rows = list(reader)
    if not rows or (expected is not None and len(rows) != expected):
        raise ValueError(f"found {len(rows)} index pairs; expected {expected}")
    seen, packs = set(), []
    for line, row in enumerate(rows, 2):
        if None in row or any(row.get(c) is None for c in headers):
            raise ValueError(f"malformed index row {line}")
        pair = row["pair_id"]
        if not pair or pair in seen:
            raise ValueError(f"empty or duplicate pair_id at row {line}")
        seen.add(pair)
        la, lb, total, nr = [int(row[c]) for c in ("length_a", "length_b", "total_length", "n_sequences")]
        if min(la, lb) < 1 or total != la + lb or nr < 2:
            raise ValueError(f"invalid lengths/sequence count at row {line}")
        pack = Path(row["npz_path"]).expanduser()
        if not pack.is_absolute():
            pack = path.parent / pack
        pack = str(pack.resolve())
        row["npz_path"] = pack
        if pack not in packs:
            packs.append(pack)
    selected = rows
    if batch_index is not None:
        if batch_index < 0 or batch_index >= len(packs):
            raise ValueError(f"--batch-index must be in 0..{len(packs)-1}")
        selected = [r for r in rows if r["npz_path"] == packs[batch_index]]
    if limit is not None:
        selected = selected[:limit]
    return headers, selected, len(rows)


def atomic_json(path, data):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                         encoding="utf-8")
    os.replace(temporary, path)


def read_checkpoint(path):
    latest = {}
    if not path.exists():
        return latest
    # Only an interrupted final line may be truncated; earlier corruption stops.
    with path.open("r+b") as handle:
        lines = handle.readlines()
        valid_bytes = 0
        for i, line in enumerate(lines):
            try:
                record = json.loads(line)
                if record["dca_status"] not in {"PASS", "BELOW_THRESHOLD", "FAILED"}:
                    raise ValueError("invalid checkpoint status")
                latest[record["pair_id"]] = record
            except (ValueError, KeyError):
                if i == len(lines)-1 and not line.endswith(b"\n"):
                    handle.truncate(valid_bytes)
                    print("Discarded an incomplete final checkpoint line.", flush=True)
                    break
                raise ValueError(f"corrupt checkpoint line {i+1}")
            if i == len(lines)-1 and not line.endswith(b"\n"):
                # A complete JSON object can be interrupted before its newline.
                handle.seek(0, os.SEEK_END)
                handle.write(b"\n")
            valid_bytes += len(line)
    return latest


def write_reports(output, headers, selected, latest, input_count):
    records = [latest[r["pair_id"]] for r in selected if r["pair_id"] in latest]
    groups = {
        "dca_scores.tsv": records,
        "dca_passed.tsv": sorted((r for r in records if r["dca_status"] == "PASS"),
                                  key=lambda r: r["dca_score"], reverse=True),
        "dca_failed.tsv": [r for r in records if r["dca_status"] == "FAILED"],
    }
    for name, entries in groups.items():
        path = output / name
        temporary = output / (name + ".tmp")
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, headers + RESULT_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(entries)
        os.replace(temporary, path)
    temporary = output / "rf2ppi_input.txt.tmp"
    with temporary.open("w", encoding="utf-8") as handle:
        for row in groups["dca_passed.tsv"]:
            msa = row.get("source_a3m") or row["msa_path"]
            handle.write(f"{msa}\t{row['length_a']}\n")
    os.replace(temporary, output / "rf2ppi_input.txt")
    counts = Counter(r["dca_status"] for r in records)
    summary = {
        "input_index_pairs": input_count, "selected_pairs": len(selected),
        "completed_pairs": len(records), "pending_pairs": len(selected)-len(records),
        "complete": len(records) == len(selected),
        "passed": counts["PASS"], "below_threshold": counts["BELOW_THRESHOLD"],
        "failed": counts["FAILED"],
    }
    atomic_json(output / "summary.json", summary)
    return summary


def save_matrices(output, pair, raw, corrected):
    # Hash IDs for safe, stable filenames while retaining pair_id in the table.
    directory = output / "matrices"
    directory.mkdir(exist_ok=True)
    path = directory / (hashlib.sha256(pair.encode()).hexdigest() + ".npz")
    with tempfile.NamedTemporaryFile(dir=directory, prefix=".matrix_", suffix=".npz", delete=False) as handle:
        temporary = Path(handle.name)
        try:
            np.savez_compressed(handle, raw=raw, apc=corrected)
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    os.replace(temporary, path)
    return str(path)


def run(args):
    index = args.index.expanduser().resolve()
    headers, selected, input_count = index_rows(index, args.expected_pairs, args.batch_index, args.limit)
    output = args.out.expanduser().resolve()
    if args.batch_index is not None:
        output = output / f"batch_{args.batch_index:04d}"
    if output.exists() and not args.resume:
        raise ValueError(f"output already exists: {output}; use --resume or a new directory")
    engine = M53Engine(args.device, args.threads)
    try:
        output.mkdir(parents=True, exist_ok=True)
        with (output / "run.lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise ValueError("another process is using this output directory") from exc
            config = {
                "method": METHOD, "threshold": args.threshold,
                "input_index": str(index), "input_sha256": hashlib.sha256(index.read_bytes()).hexdigest(),
                "selected_pair_ids": [r["pair_id"] for r in selected],
                "device": args.device, "threads": args.threads,
                "save_matrices": args.save_matrices,
                "tensorflow_version": engine.tensorflow.__version__,
                "core_sha256": hashlib.sha256(Path(__file__).with_name("dca_m53.py").read_bytes()).hexdigest(),
            }
            pack_stats = {}
            for name in dict.fromkeys(r["npz_path"] for r in selected):
                try:
                    stat = Path(name).stat()
                    pack_stats[name] = {"bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
                except OSError:
                    pack_stats[name] = None
            config["input_npz_stats"] = pack_stats
            config_path = output / "run_config.json"
            if config_path.exists():
                if json.loads(config_path.read_text()) != config:
                    raise ValueError("resume input/settings/core differ from run_config.json; use a new output directory")
            else:
                if args.resume and (output / "checkpoint.jsonl").exists():
                    raise ValueError("checkpoint exists without run_config.json")
                atomic_json(config_path, config)
            journal = output / "checkpoint.jsonl"
            latest = read_checkpoint(journal)
            allowed = {r["pair_id"] for r in selected}
            if set(latest) - allowed:
                raise ValueError("checkpoint contains pairs outside the selected input")
            archive, archive_name = None, None
            try:
                with journal.open("a", encoding="utf-8") as checkpoint:
                    for row in selected:
                        pair = row["pair_id"]
                        old = latest.get(pair)
                        if old is not None and not (args.retry_failed and old["dca_status"] == "FAILED"):
                            continue
                        record = dict(row)
                        record.update({field: "" for field in RESULT_FIELDS})
                        record["dca_threshold"] = args.threshold
                        started, reset = time.monotonic(), False
                        msa = raw = corrected = None
                        try:
                            if args.device == "gpu":
                                check_gpu_tensor_sizes(row["n_sequences"], row["total_length"])
                            if archive_name != row["npz_path"]:
                                if archive is not None:
                                    archive.close()
                                archive, archive_name = None, None
                                archive = np.load(row["npz_path"], allow_pickle=False)
                                if archive["__alphabet"].item() != ALPHABET:
                                    raise DCAFailure("ALPHABET_MISMATCH", "input NPZ alphabet differs from M5.3")
                                archive_name = row["npz_path"]
                            msa = np.copy(archive[row["npz_key"]])
                            if msa.shape != (int(row["n_sequences"]), int(row["total_length"])):
                                raise DCAFailure("MSA_SHAPE", "NPZ shape differs from index")
                            raw, meff = engine.score(msa, int(row["length_a"]))
                            record["meff"] = meff
                            corrected, result = summarize(raw, args.threshold)
                            record.update(dca_status=result["status"], dca_score=result["dca_score"],
                                          passes_dca=result["pass_filter"],
                                          top_a_residue=result["top_a_residue"],
                                          top_b_residue=result["top_b_residue"])
                            if args.save_matrices:
                                record["dca_matrix_path"] = save_matrices(output, pair, raw, corrected)
                            del msa, raw, corrected
                        except DCAFailure as exc:
                            record.update(dca_status="FAILED", dca_error_type=exc.code, dca_error_message=str(exc))
                        except engine.tensorflow.errors.ResourceExhaustedError as exc:
                            record.update(dca_status="FAILED", dca_error_type="TF_RESOURCE_EXHAUSTED", dca_error_message=str(exc))
                            reset = True
                        except engine.tensorflow.errors.OpError as exc:
                            record.update(dca_status="FAILED", dca_error_type=type(exc).__name__, dca_error_message=str(exc))
                            reset = True
                        except (ValueError, OSError, KeyError, EOFError, zipfile.BadZipFile,
                                FloatingPointError, MemoryError) as exc:
                            record.update(dca_status="FAILED", dca_error_type=type(exc).__name__, dca_error_message=str(exc))
                            reset = isinstance(exc, MemoryError)
                        msa = raw = corrected = None
                        if record["dca_status"] == "FAILED":
                            # Never manufacture a zero score or a negative call on failure.
                            record.update(dca_score="", passes_dca="", top_a_residue="", top_b_residue="")
                        record["dca_seconds"] = round(time.monotonic()-started, 6)
                        record["dca_error_message"] = " ".join(record["dca_error_message"].split())[:8000]
                        checkpoint.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")
                        checkpoint.flush()
                        os.fsync(checkpoint.fileno())
                        latest[pair] = record
                        detail = record["dca_error_type"] if record["dca_status"] == "FAILED" else f"score={record['dca_score']:.6g}"
                        print(f"[{len(latest)}/{len(selected)}] {pair}: {record['dca_status']} {detail}", flush=True)
                        if reset:
                            engine.reset()
            finally:
                if archive is not None:
                    archive.close()
                summary = write_reports(output, headers, selected, latest, input_count)
                print(json.dumps(summary, ensure_ascii=False), flush=True)
                print(f"Results: {output}", flush=True)
    finally:
        engine.close()
    return 2 if summary["failed"] == summary["selected_pairs"] else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--index", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--device", choices=["gpu", "cpu"], default="gpu")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    parser.add_argument("--threshold", type=float, default=0.12)
    parser.add_argument("--expected-pairs", type=int)
    parser.add_argument("--batch-index", type=int)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--retry-failed", action="store_true")
    parser.add_argument("--save-matrices", action="store_true")
    parser.add_argument("--check-env", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or not math.isfinite(args.threshold):
        parser.error("--threads must be positive and --threshold must be finite")
    if any(v is not None and v < 1 for v in [args.limit, args.expected_pairs]):
        parser.error("--limit and --expected-pairs must be positive")
    if args.retry_failed and not args.resume:
        parser.error("--retry-failed requires --resume")
    if not args.check_env and (args.index is None or args.out is None):
        parser.error("--index and --out are required unless --check-env is used")
    try:
        if args.check_env:
            engine = M53Engine(args.device, args.threads)
            try:
                print(json.dumps({"tensorflow": engine.tensorflow.__version__, "device": args.device,
                                  "gpus": [g.name for g in engine.tensorflow.config.list_physical_devices("GPU")],
                                  "threads": args.threads}, indent=2))
            finally:
                engine.close()
            return 0
        return run(args)
    except KeyboardInterrupt:
        print("Interrupted; resume with the same command plus --resume.", file=sys.stderr)
        return 130
    except (ValueError, OSError, RuntimeError, ImportError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())

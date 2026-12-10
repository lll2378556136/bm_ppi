"""Score exact disjoint prefix45 index slices with the existing M5.3 implementation."""
import argparse
from collections import Counter, defaultdict
import csv
import fcntl
import gzip
import hashlib
from itertools import islice, zip_longest
import json
import math
import os
from pathlib import Path
import sqlite3
import statistics
import subprocess
import sys
import tempfile
import time

BLOCKS = 45
BLOCK_ROWS = 100_000
SLICE_ROWS = 5_000
GPU_LENGTH_LIMIT = 2206
SCREEN_THRESHOLD = 0.12
BOUNDARIES = (250, 500, 750, 1000, 1250, 1500, 1750, 2000, 2206)
SCORE_STATUSES = {"PASS", "BELOW_THRESHOLD", "FAILED", "SKIP_AFTER_HHFILTER"}
FIELDS = ("ordinal", "pair_id", "block", "protein_A", "protein_B", "entity_A", "entity_B",
          "entity_type_A", "entity_type_B", "length_A", "length_B", "pair_length",
          "uniref30_paired_rows", "environmental_paired_rows", "total_paired_rows",
          "screen_eligibility", "dca_status", "dca_score", "dca_threshold", "meff",
          "top_a_residue", "top_b_residue", "dca_seconds", "prep_seconds", "dca_error_type",
          "dca_error_message", "hhfilter90_paired_rows", "model_input_n_sequences",
          "masked_x_positions", "discarded_all_gap_rows", "model_alignment_sha256")


def tsv_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, headers, rows):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    stage = path.with_name("." + path.name + ".stage")
    stage.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    os.replace(stage, path)


def exact(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(2**20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def paths_for(project):
    data = project / "data/interim"
    source = data / "paired_msa_v1/cc4470_source_taxid_full_v1"
    pilot = data / "dca_cc4470_prefix45_pilot13_v1/scores/dca_scores.tsv"
    return source, pilot


def classify(row, completed):
    if row["pair_id"] in completed:
        return "PILOT_ALREADY_SCORED"
    too_long = int(row["pair_length"]) > GPU_LENGTH_LIMIT
    query_only = int(row["total_paired_rows"]) == 0
    if too_long and query_only:
        return "GPU_LENGTH_AND_QUERY_ONLY"
    if too_long:
        return "GPU_LENGTH_LIMIT"
    return "QUERY_ONLY" if query_only else "ELIGIBLE"


def band(length):
    return next(limit for limit in BOUNDARIES if length <= limit)


def build_plan(project, output):
    source, pilot = paths_for(project)
    pilot_rows = list(tsv_rows(pilot))
    completed = {r["pair_id"] for r in pilot_rows if r["dca_status"] in {"PASS", "BELOW_THRESHOLD"}}
    exact(len(completed) == len(pilot_rows) == 13, "Expected 13 correctly scored baseline pilot pairs")
    root = source / "prefix45"
    expected = json.loads((root / "validation.json").read_text())
    exact(expected["status"] == "passed" and expected["verified_blocks"] == BLOCKS, "Wrong prefix")
    runs, total, lengths = [], Counter(), Counter()
    found = set()
    for i in range(BLOCKS):
        block = f"{i:06}"
        path = root / "blocks" / block / "pairs.tsv.gz"
        block_hash = json.loads((path.parent / "summary.json").read_text())
        totals_for_block = Counter()
        block_ids = set()
        with gzip.open(path, "rt", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            starts = [0] + list(range(SLICE_ROWS, BLOCK_ROWS, SLICE_ROWS))
            if i == 0:
                starts.insert(1, 32)
            for begin, end in zip(starts, starts[1:] + [BLOCK_ROWS]):
                counts = Counter()
                slice_digest = hashlib.sha256()
                for row in islice(reader, end-begin):
                    pair = row["pair_id"]
                    exact(pair not in block_ids, f"Duplicate pair in input block {block}")
                    block_ids.add(pair)
                    disposition = classify(row, completed)
                    counts[disposition] += 1
                    slice_digest.update(("\t".join(row.values())+"\n").encode())
                    if disposition == "ELIGIBLE":
                        lengths[band(int(row["pair_length"]))] += 1
                    if disposition == "PILOT_ALREADY_SCORED":
                        found.add(pair)
                exact(sum(counts.values()) == end-begin, f"Wrong input count for {block}:{begin}")
                runs.append(dict(batch=len(runs), block=block, start=begin, stop=end,
                                 eligible=counts["ELIGIBLE"], rows_sha256=slice_digest.hexdigest(),
                                 input_rows=end-begin, pilot=counts["PILOT_ALREADY_SCORED"],
                                 length_only=counts["GPU_LENGTH_LIMIT"], query_only=counts["QUERY_ONLY"],
                                 length_and_query_only=counts["GPU_LENGTH_AND_QUERY_ONLY"]))
                totals_for_block.update(counts)
            exact(next(reader, None) is None and block_hash["pairs"] == BLOCK_ROWS,
                  f"Wrong input block size: {block}")
        total.update(totals_for_block)
    exact(found == completed and total["PILOT_ALREADY_SCORED"] == 13, "Pilot overlap mismatch")
    exact(sum(total.values()) == expected["pairs"], "Prefix size mismatch")
    exact(total["QUERY_ONLY"] + total["GPU_LENGTH_AND_QUERY_ONLY"] == expected["query_only_pairs"],
          "Wrong query-only count")
    exact(total["ELIGIBLE"] == 4_398_372, "Wrong GPU work count")
    earlier = defaultdict(list)
    for row in tsv_rows(project / "data/interim/dca_screen_v1/dca_scores.tsv"):
        if row["dca_status"] in {"PASS", "BELOW_THRESHOLD"} and int(row["total_length"]) <= GPU_LENGTH_LIMIT:
            earlier[band(int(row["total_length"]))].append(float(row["dca_seconds"]))
    timing = [{"length_bin_max": edge, "pairs": lengths[edge], "historical_n": len(earlier[edge]),
               "historical_median_seconds": statistics.median(earlier[edge])}
              for edge in BOUNDARIES]
    historical_days = sum(t["pairs"] * t["historical_median_seconds"] for t in timing)/86400
    output.mkdir(parents=True, exist_ok=False)
    write_tsv(output / "batches.tsv", list(runs[0]), runs)
    write_tsv(output / "timing_estimate.tsv", list(timing[0]), timing)
    plan = dict(batches=len(runs), blocks=BLOCKS, first_block="000000", last_block="000044",
                input_pairs=sum(total.values()), classifications=dict(total), score_threshold=SCREEN_THRESHOLD,
                gpu_total_length_limit=GPU_LENGTH_LIMIT, prior_pilot=str(pilot), pilot_sha256=sha256(pilot),
                single_gpu_days_from_historical_length_medians=round(historical_days, 2),
                prediction_note="Historical DCA seconds only; omits input prep, queue interruptions and depth differences.")
    write_json(output / "plan.json", plan)
    print(json.dumps(plan, indent=2), flush=True)


def batch_contract(output, batch):
    for row in tsv_rows(output / "batches.tsv"):
        if int(row["batch"]) == batch:
            return row
    raise ValueError(f"Unplanned batch {batch}")


def input_slice(source, contract):
    block = contract["block"]
    begin, end = int(contract["start"]), int(contract["stop"])
    exact(0 <= int(block) < BLOCKS and 0 <= begin < end <= BLOCK_ROWS, "Batch outside authorized scope")
    path = source / "prefix45/blocks" / block / "pairs.tsv.gz"
    rows = list(islice(tsv_rows(path), begin, end))
    digest = hashlib.sha256()
    for row in rows:
        digest.update(("\t".join(row.values())+"\n").encode())
    exact(len(rows) == end-begin and digest.hexdigest() == contract["rows_sha256"], "Input slice changed")
    return rows


def prepare_alignment(store, block, row, scratch, hhfilter, records, alphabet, lookup, np, failure):
    a, b = int(row["length_A"]), int(row["length_B"])
    width = a+b
    query = (store.sequences[row["entity_A"]]+store.sequences[row["entity_B"]]).decode("ascii")
    if set(query) - alphabet:
        raise failure("UNSUPPORTED_QUERY_SYMBOL", "The concatenated query contains a nonstandard residue")
    raw, filtered = scratch / "raw.a3m", scratch / "filtered.a3m"
    payload = store.reconstruct(block, row)
    raw.write_bytes(payload)
    lines = payload.splitlines()
    raw_rows = {h[1:].decode("ascii"): seq.decode("ascii") for h, seq in zip(lines[::2], lines[1::2])}
    depth = int(row["total_paired_rows"])
    if raw_rows.get("query") != query or len(raw_rows) != depth+1 or len(lines) != 2*(depth+1):
        raise failure("RESTORED_ALIGNMENT", "Restored paired rows or query do not match the index")
    filtered.unlink(missing_ok=True)
    try:
        subprocess.run([str(hhfilter), "-i", str(raw), "-o", str(filtered), "-id", "90", "-v", "0"],
                       check=True, timeout=180, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    except subprocess.TimeoutExpired as exc:
        raise failure("HHFILTER_TIMEOUT", str(exc)) from exc
    except subprocess.CalledProcessError as exc:
        error = exc.stderr.decode("utf-8", errors="replace") if exc.stderr else ""
        raise failure("HHFILTER_FAILED", f"exit {exc.returncode} {error[:500]}") from exc
    output = list(records(filtered))
    if (not output or output[0] != ("query", query) or len(output) != len({h for h, _ in output})
            or any(raw_rows.get(header) != seq for header, seq in output)):
        raise failure("HHFILTER_ALIGNMENT", "HHfilter output was not a query-first subset of paired records")
    rows, masked, empty = [], 0, 0
    digest = hashlib.sha256()
    for header, sequence in output:
        if len(sequence) != width or set(sequence) - alphabet - {"X"}:
            raise failure("UNSUPPORTED_HOMOLOG_SYMBOL", "A filtered homolog has invalid residues or width")
        masked += sequence.count("X")
        cleaned = sequence.replace("X", "-")
        if not cleaned[:a].strip("-") or not cleaned[a:].strip("-"):
            empty += 1
            continue
        encoded = lookup[np.frombuffer(cleaned.encode("ascii"), dtype=np.uint8)]
        rows.append(encoded)
        digest.update(f">{header}\n{cleaned}\n".encode("ascii"))
    values = dict(hhfilter90_paired_rows=len(output)-1, model_input_n_sequences=len(rows),
                  masked_x_positions=masked, discarded_all_gap_rows=empty, model_alignment_sha256=digest.hexdigest())
    return np.asarray(rows, dtype=np.uint8), values


def record_pair(row, index, contract, completed, engine, store, scratch, hhfilter, modules):
    np, dc, filter_check, records, alphabet, lookup = modules
    result = {field: row[field] for field in FIELDS if field in row}
    result.update(ordinal=index, block=contract["block"],
                  screen_eligibility=classify(row, completed), dca_threshold=SCREEN_THRESHOLD)
    if result["screen_eligibility"] != "ELIGIBLE":
        result["dca_status"] = result["screen_eligibility"]
        return result
    before = time.monotonic()
    try:
        msa, prep_metrics = prepare_alignment(store, contract["block"], row, scratch, hhfilter,
                                               records, alphabet, lookup, np, dc.DCAFailure)
    except (OSError, ValueError) as exc:
        result.update(dca_status="FAILED", prep_seconds=round(time.monotonic()-before, 6),
                      dca_error_type=getattr(exc, "code", type(exc).__name__),
                      dca_error_message=" ".join(str(exc).split())[:1000])
        return result
    result.update(prep_metrics, prep_seconds=round(time.monotonic()-before, 6))
    if msa.shape[0] < 2:
        result["dca_status"] = "SKIP_AFTER_HHFILTER"
        return result
    start, reset = time.monotonic(), False
    try:
        filter_check(*msa.shape)
        raw, meff = engine.score(msa, int(row["length_A"]))
        _, call = dc.summarize(raw, SCREEN_THRESHOLD)
        result.update(dca_status=call["status"], dca_score=call["dca_score"], meff=meff,
                      top_a_residue=call["top_a_residue"], top_b_residue=call["top_b_residue"])
    except engine.tensorflow.errors.OpError as exc:
        result.update(dca_status="FAILED", dca_error_type=type(exc).__name__,
                      dca_error_message=" ".join(str(exc).split())[:1000])
        reset = True
    except (ValueError, FloatingPointError, MemoryError) as exc:
        result.update(dca_status="FAILED", dca_error_type=getattr(exc, "code", type(exc).__name__),
                      dca_error_message=" ".join(str(exc).split())[:1000])
        reset = isinstance(exc, MemoryError)
    result["dca_seconds"] = round(time.monotonic()-start, 6)
    if reset:
        engine.reset()
    return result


def verify_disposition(record, source_row, ordinal, block, completed):
    expected = classify(source_row, completed)
    exact((str(record["ordinal"]), record["pair_id"], record["block"], record["screen_eligibility"])
          == (str(ordinal), source_row["pair_id"], block, expected), "Index or eligibility changed")
    targets = SCORE_STATUSES if expected == "ELIGIBLE" else {expected}
    exact(record["dca_status"] in targets, "Unexpected score status")
    if record["dca_status"] in {"PASS", "BELOW_THRESHOLD"}:
        score = float(record["dca_score"])
        exact(math.isfinite(score) and float(record["meff"]) > 0
              and (record["dca_status"]=="PASS") == (score > SCREEN_THRESHOLD)
              and 1 <= int(record["top_a_residue"]) <= int(source_row["length_A"])
              and 1 <= int(record["top_b_residue"]) <= int(source_row["length_B"]), "Invalid DCA result")
    else:
        exact(not record.get("dca_score"), "Non-scored pair has a score")


def run_batch(project, output, batch, threads):
    source, pilot = paths_for(project)
    plan = json.loads((output / "plan.json").read_text())
    exact(sha256(pilot)==plan["pilot_sha256"], "Baseline pilot changed")
    completed = {r["pair_id"] for r in tsv_rows(pilot)}
    contract = batch_contract(output, batch)
    batch_dir = output / "batches" / f"{batch:04}"
    batch_dir.mkdir(parents=True, exist_ok=True)
    report, table = batch_dir / "summary.json", batch_dir / "dca_scores.tsv.gz"
    with (batch_dir / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        rows = input_slice(source, contract)
        ledger = batch_dir / "checkpoint.sqlite"
        if report.exists():
            old = json.loads(report.read_text())
            exact(old["input_sha256"] == contract["rows_sha256"] and old["table_sha256"] == sha256(table),
                  "Existing output does not match this batch")
            ledger.unlink(missing_ok=True)
            print(f"Batch {batch} already verified", flush=True)
            return
        begin = int(contract["start"])

        sys.path[:0] = [str(source/"code"), str(project/"scripts/dca_m53_pipeline"), str(project/"scripts")]
        import numpy as np
        from extract_a3m import Store
        import dca_m53 as dc
        from run_dca_screen import check_gpu_tensor_sizes
        from prepare_dca_inputs import records, ALPHABET
        from encode_dca_msa import LOOKUP

        store = Store(source/"prefix45", cache_size=96)
        hhfilter = project / ".pixi/envs/default/bin/hhfilter"
        modules = (np, dc, check_gpu_tensor_sizes, records, ALPHABET, LOOKUP)
        engine = None
        counts, along = Counter(), Counter()
        with sqlite3.connect(ledger) as db, tempfile.TemporaryDirectory(prefix="cc4470-dca-") as temporary:
            db.execute("CREATE TABLE IF NOT EXISTS results (ordinal INTEGER PRIMARY KEY, pair_id TEXT UNIQUE NOT NULL, record TEXT NOT NULL)")
            known = dict(db.execute("SELECT ordinal,record FROM results"))
            exact(set(known).issubset(range(begin,begin+len(rows))), "Checkpoint lies outside authorized range")
            try:
                for ordinal, row in enumerate(rows, begin):
                    if ordinal in known:
                        result = json.loads(known[ordinal])
                    else:
                        if engine is None and classify(row, completed) == "ELIGIBLE":
                            engine = dc.M53Engine("gpu", threads)
                        result = record_pair(row, ordinal, contract, completed, engine, store, Path(temporary), hhfilter, modules)
                        verify_disposition(result, row, ordinal, contract["block"], completed)
                        db.execute("INSERT INTO results VALUES(?,?,?)",
                                   (ordinal, row["pair_id"], json.dumps(result, allow_nan=False)))
                        if (ordinal-begin+1) % 8 == 0:
                            db.commit()
                    verify_disposition(result, row, ordinal, contract["block"], completed)
                    counts[result["dca_status"]] += 1
                    along[result["screen_eligibility"]] += 1
                    if (ordinal-begin+1) % 100 == 0:
                        print(f"{ordinal-begin+1}/{len(rows)} rows, status {dict(counts)}", flush=True)
            finally:
                if engine is not None:
                    engine.close()
                db.commit()
            for kind, col in (("ELIGIBLE", "eligible"), ("PILOT_ALREADY_SCORED", "pilot"),
                              ("GPU_LENGTH_LIMIT", "length_only"), ("QUERY_ONLY", "query_only"),
                              ("GPU_LENGTH_AND_QUERY_ONLY", "length_and_query_only")):
                exact(along[kind] == int(contract[col]), f"Batch totals differ for {kind}")
            scratch = batch_dir / ".scores.stage.tsv.gz"
            write_tsv(scratch, FIELDS, (json.loads(record) for (record,) in
                      db.execute("SELECT record FROM results ORDER BY ordinal")))
            with gzip.open(scratch, "rt", newline="") as handle:
                for i, (result, row) in enumerate(zip_longest(csv.DictReader(handle,delimiter="\t"), rows),begin):
                    exact(result is not None and row is not None, "Output size differs")
                    verify_disposition(result,row,i,contract["block"],completed)
            os.replace(scratch,table)
            write_json(report, dict(batch=batch, block=contract["block"], input_rows=len(rows),
                                    input_sha256=contract["rows_sha256"], eligible=along["ELIGIBLE"],
                                    status_counts=dict(counts), table_sha256=sha256(table),
                                    tensorflow_version=engine.tensorflow.__version__ if engine else None))
        ledger.unlink(missing_ok=True)
        print(json.dumps(json.loads(report.read_text()), indent=2),flush=True)


def finalize(project, output):
    plan = json.loads((output/"plan.json").read_text())
    merged, completed, missing = Counter(), 0, []
    for contract in tsv_rows(output/"batches.tsv"):
        i = int(contract["batch"])
        base = output / "batches" / f"{i:04}"
        path = base / "summary.json"
        if not path.is_file():
            missing.append(i)
            continue
        record = json.loads(path.read_text())
        exact(record["input_sha256"] == contract["rows_sha256"] and record["eligible"] == int(contract["eligible"])
              and record["input_rows"] == int(contract["input_rows"])
              and record["table_sha256"] == sha256(base/"dca_scores.tsv.gz"),
              f"Batch metadata or score checksum changed: {i}")
        merged.update(record["status_counts"])
        completed += 1
    exact(completed+len(missing) == plan["batches"], "Batch listing differs from plan")
    if not missing:
        exact(sum(merged.values()) == plan["input_pairs"] and sum(merged[s] for s in SCORE_STATUSES)
              == plan["classifications"]["ELIGIBLE"], "Final row counts differ from plan")
    report = dict(batches_verified=completed, batches_planned=plan["batches"], missing=missing,
                  status_counts=dict(merged), complete=not missing)
    write_json(output/"run_status.json",report)
    print(json.dumps(report,indent=2),flush=True)
    return bool(missing)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["plan","batch","finalize"])
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--batch", type=int)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.mode == "plan":
        build_plan(args.project,args.output)
    elif args.mode == "batch":
        run_batch(args.project,args.output,args.batch,args.threads)
    else:
        sys.exit(finalize(args.project,args.output))

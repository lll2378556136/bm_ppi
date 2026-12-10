"""Build paired-only pilot MSAs, requiring both database source and species to match."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import csv
from dataclasses import dataclass
import gzip
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
from random import Random
import re
from statistics import median
import sys
from tempfile import TemporaryDirectory
from time import monotonic

PROJECT = Path.cwd()
INTERIM = PROJECT / "data/interim"
COMP = INTERIM / "long_protein_compression"
BASE = COMP / "cc4481_v1"
SUPPLEMENT = BASE / "colabfold_web_a3m_supplement_v1"
TAXID_SOURCE = SUPPLEMENT / "integrated_uniref_taxid_v2"
TAXDUMP = BASE / "environment_taxid_backfill_v1"
PAIRING = INTERIM / "protein_pairs/cc4470_all_versions_v1"
SEGMAP = COMP / "cc4470_segmented_gt1350_20261206_v1/results/coordinate_map.tsv.gz"
DEFAULT_OUTPUT = INTERIM / "paired_msa_v1/cc4470_source_taxid_pilot1000_v1"
DATABASE = {"U": b"uniref30_2302_db", "E": b"colabfold_envdb_202108_db"}
PAIR_TOTAL = 18_118_462
SEED = 20261207
STRATA = ("full_length", "compressed", "segment")
KINDS = {t: p for p, t in enumerate(STRATA)}
LENGTH_BANDS = (900, 1600, 2300, 2700)
WORK = {}
sys.path[:0] = [str(SUPPLEMENT / "uniref_taxid_review_v2"), str(TAXDUMP)]
from annotate_local import Taxonomy
from measure_depth_updated import fasta, normalize, projector, rows, Segment


@dataclass(frozen=True, slots=True)
class Hit:
    key: tuple
    target: bytes
    order: tuple
    provenance: bytes
    raw_taxid: bytes


def require(condition, message):
    if not condition:
        raise ValueError(message)


def select_pairs(source):
    strata = [(a, b, band) for i, a in enumerate(STRATA) for b in STRATA[i:] for band in range(4)]
    base, extra = divmod(1000, len(strata))
    quota = {group: base + (i < extra) for i, group in enumerate(strata)}
    reservoirs = {group: [] for group in strata}
    eligible = Counter()
    rng = Random(SEED)
    with gzip.open(source, "rt", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        names = next(reader)
        index = {name: names.index(name) for name in ("pair_id", "entity_type_A", "entity_type_B", "pair_length")}
        for values in reader:
            total = int(values[index["pair_length"]])
            if total > 2700:
                continue
            a, b = values[index["entity_type_A"]], values[index["entity_type_B"]]
            if KINDS[a] > KINDS[b]:
                a, b = b, a
            band = (total > LENGTH_BANDS[0]) + (total > LENGTH_BANDS[1]) + (total > LENGTH_BANDS[2])
            key = (a, b, band)
            eligible[key] += 1
            bucket = reservoirs[key]
            cap = quota[key]
            if len(bucket) < cap:
                bucket.append(values)
            else:
                j = rng.randrange(eligible[key])
                if j < cap:
                    bucket[j] = values
    require(sum(eligible.values()) == PAIR_TOTAL, "Eligible pair count differs from the validated CC pairing table")
    chosen, bands = [], []
    for key in strata:
        a, b, band = key
        count = len(reservoirs[key])
        require(count == quota[key], f"Insufficient candidates for sample stratum {key}")
        lo, hi = (LENGTH_BANDS[band - 1] + 1 if band else 1), LENGTH_BANDS[band]
        for values in sorted(reservoirs[key], key=lambda value: value[index["pair_id"]]):
            chosen.append(dict(zip(names, values), sample_source_combination=f"{a} x {b}",
                               sample_total_length_band=f"{lo}-{hi}"))
        bands.append(dict(source_A=a, source_B=b, total_length_band=f"{lo}-{hi}",
                          population=eligible[key], sampled=count))
    require(len({r["pair_id"] for r in chosen}) == len(chosen) == 1000, "The pilot must have 1000 distinct pairs")
    return chosen, bands


def entity_geometry(pairs):
    wanted = {r[f"entity_{s}"] for r in pairs for s in ("A", "B")}
    meta = {r["entity_id"]: r for r in rows(PAIRING / "entities.tsv") if r["entity_id"] in wanted}
    seqs = fasta(PAIRING / "entities.faa", wanted)
    require(meta.keys() == seqs.keys() == wanted, "An entity is absent from the catalog or FASTA")
    sources = defaultdict(dict)
    segment_ids = set()
    for entity, r in meta.items():
        if r["entity_type"] == "compressed":
            sources[r["source_batch"]][r["protein_id"]] = entity
        elif r["entity_type"] == "segment":
            segment_ids.add(entity)
        else:
            require(r["entity_type"] == "full_length", f"Unknown source for {entity}")
    positions = defaultdict(list)
    for source, parents in sorted(sources.items()):
        for r in rows(COMP / source / "compressed/coordinate_map.tsv.gz"):
            entity = parents.get(r["protein_id"])
            if entity:
                positions[entity].append((int(r["compressed_position"]), int(r["original_position"]) - 1))
    if segment_ids:
        for r in rows(SEGMAP):
            entity = r["segment_id"]
            if entity in segment_ids:
                require(meta[entity]["protein_id"] == r["protein_id"], f"Coordinate parent mismatch: {entity}")
                positions[entity].append((int(r["segment_position"]), int(r["original_position"]) - 1))
    by_parent = defaultdict(list)
    for entity, r in meta.items():
        seq = seqs[entity]
        length = int(r["length"])
        require(length == len(seq) and length > 0 and b"X" not in seq.upper(), f"Bad catalog sequence: {entity}")
        if r["entity_type"] == "full_length":
            original = tuple(range(length))
        else:
            local = sorted(positions[entity])
            original = tuple(p for _, p in local)
            require(len(local) == length and all(i == j for j, (i, _) in enumerate(local, 1))
                    and original[0] >= 0 and tuple(sorted(set(original))) == original,
                    f"Invalid original alignment coordinates: {entity}")
        by_parent[r["protein_id"]].append(Segment(entity, seq, original))
    for r in pairs:
        for side in ("A", "B"):
            entity = r[f"entity_{side}"]
            require(meta[entity]["protein_id"] == r[f"protein_{side}"]
                    and meta[entity]["length"] == r[f"length_{side}"], f"Pair/catalog mismatch: {entity}")
    return by_parent, seqs


def read_hits(paths, parents, source, taxonomy=None):
    wanted = {p.encode(): p for p in parents}
    matches = defaultdict(dict)
    observed = Counter()
    evidence_names = {}
    env = source == "E"
    fields = ("a3m_header_line", "target_id", "qlen", "bits", "evalue")
    specific = ("validation_status", "species_taxid", "env_msa_rank", "qstart_zero_based",
                "qend_zero_based_inclusive", "search_database", "reference_database",
                "public_reference_database", "raw_source_taxids", "public_raw_source_taxids") if env else (
                    "pairing_eligible", "taxid", "msa_rank", "qstart", "qend", "source_database", "taxid_status")
    keys = {}
    for path in paths:
        with gzip.open(path, "rb") as handle:
            names = handle.readline().rstrip(b"\r\n").split(b"\t")
            require(names[0] == b"query_id", f"Unexpected table layout: {path}")
            get = [(names.index(name.encode())) for name in (*fields, *specific)]
            for line in handle:
                parent = wanted.get(line.split(b"\t", 1)[0])
                if parent is None:
                    continue
                values = line.rstrip(b"\r\n").split(b"\t")
                anchor, target, length, bits, evalue, status, tax, rank, start, end, db, *evidence = (
                    values[i] for i in get
                )
                if status != (b"verified_species_taxid" if env else b"1") or not tax:
                    continue
                require(db == DATABASE[source], f"Unexpected search source for verified row: {db!r}")
                if env:
                    reference, public_reference, raw_taxid, public_raw_taxid = evidence
                    evidence_db = reference or public_reference
                    raw_taxid = raw_taxid or public_raw_taxid or tax
                    if not evidence_db:
                        observed["excluded_without_reference_source"] += 1
                        continue
                    species = int(tax)
                else:
                    evidence_db, = evidence
                    raw_taxid = tax
                    species = taxonomy.species(int(tax))
                if not species or species <= 0:
                    observed["excluded_without_species_taxid"] += 1
                    continue
                anchor_number = int(anchor)
                require(anchor_number not in matches[parent], f"Duplicate hit annotation: {parent}:{anchor_number}")
                qcov = (int(end) - int(start) + 1) / int(length)
                order = (float(evalue), -float(bits), -qcov, target, int(rank))
                key = keys.setdefault(species, (source, species))
                provenance = evidence_names.setdefault(evidence_db, evidence_db)
                matches[parent][anchor_number] = Hit(key, target, order, provenance, raw_taxid)
                observed["accepted_hit_annotations"] += 1
        print(f"Read {source} metadata from {path.name}; {observed['accepted_hit_annotations']:,} accepted rows", flush=True)
    return matches, dict(observed)


def profile(parent):
    msa, expected_sha, entities, annotations = WORK[parent]
    project = [projector(x.positions) for x in entities]
    result = [{} for _ in entities]
    query = None
    query_name = None
    tokens, pieces, hit = None, [], None
    block = seen = number = 0
    digest = hashlib.sha256()

    def is_query(header):
        return len(header) == 1 and header[0].isdigit()

    def process(header, sequence_parts, record, line_number):
        nonlocal query, query_name, seen
        query_block = is_query(header)
        if record is None and not query_block:
            return
        aligned = normalize(b"".join(sequence_parts))
        if query_block:
            require(record is None, f"A query header carried a hit annotation: {parent}:{line_number}")
            if query is None:
                query, query_name = aligned, header[0]
                for entity, crop in zip(entities, project):
                    require(entity.positions[-1] < len(aligned) and crop(aligned) == entity.sequence,
                            f"A3M query projection differs from entity FASTA: {entity.identifier}")
            else:
                require(query == aligned and query_name == header[0], f"The two A3M query blocks disagree: {parent}")
            return
        if record is None:
            return
        require(query is not None and header[0] == record.target and len(aligned) == len(query),
                f"Annotation target or aligned width differs: {parent}:{line_number}")
        seen += 1
        for best, crop in zip(result, project):
            previous = best.get(record.key)
            if previous is not None and previous[0].order <= record.order:
                continue
            projected = crop(aligned)
            if projected.strip(b"-"):
                best[record.key] = (record, projected, line_number)

    with msa.open("rb") as handle:
        for line_number, line in enumerate(handle, 1):
            digest.update(line)
            if line.startswith(b">"):
                if tokens:
                    process(tokens, pieces, hit, number)
                tokens, pieces, hit, number = line[1:].split(), [], annotations.get(line_number), line_number
                if is_query(tokens):
                    block += 1
                if hit is not None:
                    require(block == (1 if hit.key[0] == "U" else 2), f"Evidence from wrong database block: {parent}:{number}")
            elif tokens and (hit is not None or is_query(tokens)) and line.strip():
                pieces.append(line.strip())
        if tokens:
            process(tokens, pieces, hit, number)
    require(digest.hexdigest() == expected_sha and block == 2 and query is not None and seen == len(annotations),
            f"A3M changed or source/row count disagreed: {parent}, {seen}/{len(annotations)} hits, {block} blocks")
    return {entity.identifier: best for entity, best in zip(entities, result)}


def write_table(path, records):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def build_alignments(output, pairs, seqs, profiles):
    bundle = output / "paired_a3m"
    bundle.mkdir()
    output_rows = []
    provenance_fields = ("pair_id", "row_id", "search_database", "species_taxid", "target_A", "target_B",
                         "a3m_header_line_A", "a3m_header_line_B", "taxid_reference_A", "taxid_reference_B",
                         "raw_taxid_A", "raw_taxid_B")
    with gzip.open(output / "paired_rows.tsv.gz", "wt", encoding="utf-8", newline="", compresslevel=4) as trace:
        writer = csv.writer(trace, delimiter="\t", lineterminator="\n")
        writer.writerow(provenance_fields)
        for pair in pairs:
            pair_id = pair["pair_id"]
            require(re.fullmatch(r"[A-Za-z0-9_-]+", pair_id) is not None, f"Unexpected pair ID: {pair_id}")
            a, b = pair["entity_A"], pair["entity_B"]
            query = seqs[a] + seqs[b]
            require(len(query) == int(pair["pair_length"]) <= 2700, f"Pair length mismatch: {pair_id}")
            left, right = profiles[a], profiles[b]
            shared = left.keys() & right.keys()
            counts = Counter(source for source, _ in shared)
            common_taxa_in_both_sources = sum(("E", tax) in shared for source, tax in shared if source == "U")
            ranked = sorted(shared, key=lambda k: (k[0] != "U", max(left[k][0].order[0], right[k][0].order[0]),
                                                   max(left[k][0].order[1], right[k][0].order[1]), k[1]))
            a3m = bundle / f"{pair_id}.a3m"
            with a3m.open("xb") as handle:
                handle.write(b">query\n" + query + b"\n")
                for source, taxid in ranked:
                    key = (source, taxid)
                    h1, seq1, pos1 = left[key]
                    h2, seq2, pos2 = right[key]
                    require(h1.key == h2.key == key and len(seq1) == len(seqs[a]) and len(seq2) == len(seqs[b])
                            and seq1.strip(b"-") and seq2.strip(b"-"), f"Unpaired or invalid alignment row: {pair_id}")
                    database = DATABASE[source].decode()
                    name = f"{database}_taxid_{taxid}"
                    handle.write(f">{name}\n".encode() + seq1 + seq2 + b"\n")
                    writer.writerow((pair_id, name, database, taxid, h1.target.decode(), h2.target.decode(), pos1, pos2,
                                     h1.provenance.decode(), h2.provenance.decode(),
                                     h1.raw_taxid.decode(), h2.raw_taxid.decode()))
            output_rows.append(dict(pair, paired_a3m=str(a3m.relative_to(output)), status="paired" if shared else "query_only",
                                    uniref30_paired_rows=counts["U"], environmental_paired_rows=counts["E"],
                                    total_paired_rows=len(shared), species_with_rows_from_both_databases=common_taxa_in_both_sources))
    return output_rows


def audit_outputs(output, results, seqs):
    trace_total = 0
    with gzip.open(output / "paired_rows.tsv.gz", "rt", newline="") as trace:
        evidence = csv.DictReader(trace, delimiter="\t")
        for row in results:
            a, b = row["entity_A"], row["entity_B"]
            length_a, length_b = int(row["length_A"]), int(row["length_B"])
            observed = Counter()
            headers = set()
            with (output / row["paired_a3m"]).open("rb") as handle:
                require(handle.readline().strip() == b">query" and handle.readline().strip() == seqs[a] + seqs[b],
                        f"Invalid output query for {row['pair_id']}")
                for header in handle:
                    tokens = header.strip().removeprefix(b">").rsplit(b"_taxid_", 1)
                    alignment = handle.readline().strip()
                    require(header.startswith(b">") and len(tokens) == 2 and tokens[0] in DATABASE.values()
                            and tokens[1].isdigit() and int(tokens[1]) > 0 and header not in headers
                            and len(alignment) == length_a + length_b
                            and alignment[:length_a].strip(b"-") and alignment[length_a:].strip(b"-"),
                            f"Invalid paired row in {row['pair_id']}")
                    headers.add(header)
                    row_proof = next(evidence)
                    require(row_proof["pair_id"] == row["pair_id"] and row_proof["search_database"].encode() == tokens[0]
                            and row_proof["species_taxid"].encode() == tokens[1] and row_proof["row_id"].encode() == header[1:].strip()
                            and all(row_proof[f"target_{side}"] and row_proof[f"taxid_reference_{side}"] for side in ("A", "B")),
                            f"Output provenance mismatch in {row['pair_id']}")
                    observed[tokens[0]] += 1
                    trace_total += 1
            require(observed[DATABASE["U"]] == row["uniref30_paired_rows"]
                    and observed[DATABASE["E"]] == row["environmental_paired_rows"]
                    and len(headers) == row["total_paired_rows"], f"Paired depth mismatch: {row['pair_id']}")
        require(next(evidence, None) is None, "Unexpected extra row provenance")
    return trace_total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    started = monotonic()
    output = args.output_dir.resolve()
    require(not output.exists(), f"Output already exists: {output}")
    pairs, strata = select_pairs(PAIRING / "pairs_index.tsv.gz")
    by_parent, seqs = entity_geometry(pairs)
    print(f"Selected {len(pairs)} pairs, {len(by_parent)} parents and {len(seqs)} entities", flush=True)
    manifest = {r["protein_id"]: r for r in rows(TAXID_SOURCE / "input_manifest.tsv") if r["protein_id"] in by_parent}
    require(manifest.keys() == by_parent.keys(), "Selected parents do not all have annotated A3Ms")
    taxonomy = Taxonomy(TAXDUMP / "taxdump.tar.gz")
    with ThreadPoolExecutor(max_workers=2) as pool:
        future = pool.submit(read_hits, [TAXID_SOURCE / f"homolog_hits_{n}.tsv.gz" for n in range(4)], by_parent, "E")
        uniref, uniref_qc = read_hits([TAXID_SOURCE / "uniref_homolog_hits.tsv.gz"], by_parent, "U", taxonomy)
        env, env_qc = future.result()
    del taxonomy
    for parent, entities in by_parent.items():
        one, two = uniref.get(parent, {}), env.get(parent, {})
        require(not one.keys() & two.keys(), f"Source annotations overlap on an A3M header line: {parent}")
        r = manifest[parent]
        WORK[parent] = (Path(r["msa_path"]), r["msa_sha256"], entities, {**one, **two})
    del uniref, env
    profiles = {}
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        for n, data in enumerate(pool.map(profile, by_parent, chunksize=1), 1):
            profiles.update(data)
            if n % 100 == 0:
                print(f"Validated A3M projections for {n}/{len(by_parent)} parents", flush=True)
    WORK.clear()
    require(profiles.keys() == seqs.keys(), "Missing entity profiles")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".paired_msa_pilot-", dir=output.parent) as temporary:
        stage = Path(temporary) / output.name
        stage.mkdir()
        write_table(stage / "pilot_selection.tsv", pairs)
        write_table(stage / "sampling_strata.tsv", strata)
        output_rows = build_alignments(stage, pairs, seqs, profiles)
        write_table(stage / "paired_msa_index.tsv", output_rows)
        audited = audit_outputs(stage, output_rows, seqs)
        depths = {}
        for field in ("uniref30_paired_rows", "environmental_paired_rows", "total_paired_rows"):
            values = [r[field] for r in output_rows]
            depths[field] = dict(total=sum(values), median=median(values), minimum=min(values), maximum=max(values),
                                 pairs_with_rows=sum(value > 0 for value in values))
        require(audited == depths["total_paired_rows"]["total"], "Audit row total differs")
        summary = dict(status="passed", pilot_pairs=len(pairs), eligible_population=PAIR_TOTAL, sample_seed=SEED,
                       selected_parents=len(by_parent), selected_entities=len(seqs), pair_max_length=2700,
                       pairing_key="search database plus validated NCBI species TaxID", representative_selection="after projection: E-value, bits, coverage, accession, rank",
                       unpaired_rows=0, query_in_depth=False, query_only_pairs=sum(r["status"] == "query_only" for r in output_rows),
                       pairs_with_both_sources=sum(r["uniref30_paired_rows"] > 0 and r["environmental_paired_rows"] > 0 for r in output_rows),
                       paired_depths=depths, annotation_qc={"uniref30": uniref_qc, "environmental": env_qc},
                       validated_paired_rows=audited, slurm_job_id=os.environ.get("SLURM_JOB_ID"),
                       elapsed_seconds=round(monotonic()-started, 2))
        (stage / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        require(not output.exists(), f"Output already exists: {output}")
        stage.rename(output)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()

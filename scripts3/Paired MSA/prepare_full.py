"""Freeze eligible pair shards, entity geometry manifests, and normalized hit shards."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

PROJECT = Path.cwd()
INTERIM = PROJECT / "data/interim"
COMP = INTERIM / "long_protein_compression"
BASE = COMP / "cc4481_v1"
INTEGRATED = BASE / "colabfold_web_a3m_supplement_v1/integrated_uniref_taxid_v2"
TAX_ROOT = BASE / "environment_taxid_backfill_v1"
PAIRS = INTERIM / "protein_pairs/cc4470_all_versions_v1"
EXPECTED_PROTEINS = 4464
EXPECTED_PAIRS = 18_118_462
PROFILE_SHARDS = 16
PAIRS_PER_SHARD = 100_000
DATABASES = {"U": b"uniref30_2302_db", "E": b"colabfold_envdb_202108_db"}
sys.path.insert(0, str(TAX_ROOT))
from annotate_local import Taxonomy


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(data)
    return digest.hexdigest()


def rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def table(path, records, fields):
    with path.open("x", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def split_pairs(result):
    verified = json.loads((PAIRS / "validation.json").read_text())
    source = PAIRS / "pairs_index.tsv.gz"
    require(verified["status"] == "passed" and verified["length_counts_only"]["at_most_2700"] == EXPECTED_PAIRS,
            "Expected the approved CC4470 candidate pair table")
    require(sha256(source) == verified["pair_index_sha256"], "Candidate table checksum changed")
    directory = result / "pairs"
    directory.mkdir()
    selected, lengths = set(), []
    n = 0
    output = None
    try:
        with gzip.open(source, "rb") as handle:
            header = handle.readline()
            require(header.rstrip(b"\r\n").split(b"\t")[3:10] == [
                b"entity_A", b"entity_B", b"entity_type_A", b"entity_type_B", b"length_A", b"length_B", b"pair_length"
            ], "Unexpected pair index layout")
            for raw in handle:
                fields = raw.split(b"\t", 10)
                length = int(fields[9])
                if length > 2700:
                    continue
                if n % PAIRS_PER_SHARD == 0:
                    if output is not None:
                        output.close()
                    output = (directory / f"{len(lengths):06}.tsv").open("xb")
                    output.write(header)
                    lengths.append(0)
                output.write(raw)
                selected.update((fields[3], fields[4]))
                lengths[-1] += 1
                n += 1
    finally:
        if output is not None and not output.closed:
            output.close()
    require(n == EXPECTED_PAIRS, f"Eligible pair count changed: {n}")
    print(f"Frozen {n:,} candidate pairs in {len(lengths)} blocks", flush=True)
    return {entity.decode() for entity in selected}, lengths


def split_entities(result, selected):
    records = list(rows(PAIRS / "entities.tsv"))
    retained = [r for r in records if r["entity_id"] in selected]
    by_parent = defaultdict(list)
    for row in retained:
        by_parent[row["protein_id"]].append(row)
    require(len(retained) == len(selected) and len(by_parent) == EXPECTED_PROTEINS,
            "Entity catalog differs from eligible candidates")
    manifest = {r["protein_id"]: r for r in rows(INTEGRATED / "input_manifest.tsv") if r["protein_id"] in by_parent}
    require(manifest.keys() == by_parent.keys(), "An eligible mother protein has no annotated A3M")
    group_weight = [0] * PROFILE_SHARDS
    assignments = {}
    for parent in sorted(manifest, key=lambda p: (-int(manifest[p]["msa_bytes"]), p)):
        group = min(range(PROFILE_SHARDS), key=group_weight.__getitem__)
        group_weight[group] += int(manifest[parent]["msa_bytes"])
        assignments[parent] = group
    groups = defaultdict(list)
    for parent, group in assignments.items():
        groups[group].append(parent)
    coverage = []
    for group in range(PROFILE_SHARDS):
        parents = sorted(groups[group])
        entities = [row for parent in parents for row in by_parent[parent]]
        table(result / f"parents_{group:03}.tsv", (manifest[parent] for parent in parents),
              ("protein_id", "msa_path", "msa_sha256"))
        table(result / f"entities_{group:03}.tsv", entities, list(records[0]))
        coverage.append(dict(shard=f"{group:03}", parents=len(parents), entities=len(entities), msa_bytes=group_weight[group]))
    table(result / "entity_profiles.tsv", (dict(entity_id=r["entity_id"], shard=f"{assignments[r['protein_id']]:03}")
                                            for r in retained), ("entity_id", "shard"))
    shutil.copyfile(PAIRS / "entities.faa", result / "entities.faa")
    return assignments, coverage


def distribute_hits(output, assignments, source, taxonomy=None):
    route = {parent.encode(): shard for parent, shard in assignments.items()}
    stats = Counter()
    env = source == "E"
    paths = [INTEGRATED / f"homolog_hits_{i}.tsv.gz" for i in range(4)] if env else [INTEGRATED / "uniref_homolog_hits.tsv.gz"]
    common = ("a3m_header_line", "target_id", "qlen", "bits", "evalue")
    source_fields = (("validation_status", "species_taxid", "env_msa_rank", "qstart_zero_based", "qend_zero_based_inclusive",
                      "search_database", "reference_database", "public_reference_database", "raw_source_taxids", "public_raw_source_taxids") if env else
                     ("pairing_eligible", "taxid", "msa_rank", "qstart", "qend", "source_database", "taxid_status"))
    memo = {}
    with ExitStack() as stack:
        out = [stack.enter_context((output / f"hits_{source}_{i:03}.tsv").open("xb")) for i in range(PROFILE_SHARDS)]
        for file in out:
            file.write(b"protein_id\ta3m_header_line\tspecies_taxid\ttarget_id\tevalue\tbits\tqcov\trank\tprovenance\traw_taxid\n")
        for path in paths:
            with gzip.open(path, "rb") as handle:
                names = handle.readline().rstrip(b"\r\n").split(b"\t")
                require(names[0] == b"query_id", f"Unexpected homolog metadata layout: {path}")
                indices = [names.index(name.encode()) for name in (*common, *source_fields)]
                for line in handle:
                    parent = line.split(b"\t", 1)[0]
                    shard = route.get(parent)
                    if shard is None:
                        continue
                    fields = line.rstrip(b"\r\n").split(b"\t")
                    anchor, target, length, bits, evalue, status, tax, rank, start, end, database, *evidence = (
                        fields[i] for i in indices
                    )
                    if status != (b"verified_species_taxid" if env else b"1") or not tax:
                        continue
                    require(database == DATABASES[source], f"Unexpected source database: {database!r}")
                    if env:
                        reference, public_reference, raw_taxid, public_raw_taxid = evidence
                        provenance = reference or public_reference
                        raw_taxid = raw_taxid or public_raw_taxid or tax
                        if not provenance:
                            stats["no_reference_source"] += 1
                            continue
                        species = tax if int(tax) > 0 else b""
                    else:
                        provenance, = evidence
                        raw_taxid = tax
                        species = memo.get(tax)
                        if species is None:
                            canonical = taxonomy.species(int(tax))
                            species = str(canonical).encode() if canonical and canonical > 0 else b""
                            memo[tax] = species
                    if not species:
                        stats["no_species_taxid"] += 1
                        continue
                    coverage = repr((int(end) - int(start) + 1) / int(length)).encode()
                    record = (parent, anchor, species, target, evalue, bits, coverage, rank, provenance, raw_taxid)
                    out[shard].write(b"\t".join(record) + b"\n")
                    stats["accepted_annotations"] += 1
            print(f"Prepared {source} annotations from {path.name}: {stats['accepted_annotations']:,}", flush=True)
    return dict(stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    run = args.run.resolve()
    destination = run / "inputs"
    require(run.is_dir() and not destination.exists(), f"Invalid destination: {destination}")
    with TemporaryDirectory(prefix=".inputs-", dir=run) as work:
        output = Path(work) / "inputs"
        output.mkdir()
        selected, pair_sizes = split_pairs(output)
        assignments, profile_sizes = split_entities(output, selected)
        tax = Taxonomy(TAX_ROOT / "taxdump.tar.gz")
        with ThreadPoolExecutor(max_workers=2) as pool:
            future = pool.submit(distribute_hits, output, assignments, "E")
            uniref = distribute_hits(output, assignments, "U", tax)
            env = future.result()
        summary = {"status":"passed", "pairs":sum(pair_sizes), "pair_shards":len(pair_sizes),
                   "pair_counts":pair_sizes, "parents":len(assignments), "entities":len(selected),
                   "profile_shards":profile_sizes, "annotation_qc":{"uniref30":uniref,"environmental":env},
                   "pair_index":str(PAIRS / "pairs_index.tsv.gz"),
                   "reference_manifest_sha256":sha256(INTEGRATED / "input_manifest.tsv"),
                   "taxonomy_sha256":sha256(TAX_ROOT / "taxdump.tar.gz")}
        (output / "manifest.json").write_text(json.dumps(summary, indent=2)+"\n")
        require(not destination.exists(), f"Destination already exists: {destination}")
        output.rename(destination)
    print(json.dumps({k:v for k,v in summary.items() if k not in {"pair_counts","profile_shards"}}, indent=2), flush=True)


if __name__ == "__main__":
    main()

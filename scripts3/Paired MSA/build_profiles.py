"""Build one validated source/species paired-MSA profile per entity in a parent shard."""

import argparse
from collections import Counter, defaultdict
import gzip
import importlib.util
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

HIT_FIELDS = (
    b"protein_id", b"a3m_header_line", b"species_taxid", b"target_id",
    b"evalue", b"bits", b"qcov", b"rank", b"provenance", b"raw_taxid",
)
SOURCE_BIT = {"U": 0, "E": 1}


def load_pilot(path):
    name = "cc4470_validated_paired_msa_pilot"
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Unable to load pilot: {path}")
    pilot = importlib.util.module_from_spec(spec)
    sys.modules[name] = pilot
    spec.loader.exec_module(pilot)
    return pilot


def entity_geometry(pilot, inputs, shard, parents):
    """Project retained catalog sequences using the pilot's original coordinates."""
    meta = {}
    compressed = defaultdict(dict)
    segment_ids = set()
    for row in pilot.rows(inputs / f"entities_{shard}.tsv"):
        entity, parent = row["entity_id"], row["protein_id"]
        pilot.require(entity not in meta and re.fullmatch(r"[A-Za-z0-9_.-]+", entity)
                      and entity not in (".", ".."), f"Invalid or duplicate entity: {entity!r}")
        pilot.require(parent in parents, f"Entity parent is outside shard: {entity}")
        meta[entity] = row
        kind = row["entity_type"]
        if kind == "compressed":
            source = row["source_batch"]
            pilot.require(source and Path(source).name == source and source not in (".", ".."),
                          f"Invalid compression source: {entity}")
            lookup = compressed[source]
            pilot.require(parent not in lookup, f"Duplicate compression version: {entity}")
            lookup[parent] = entity
        elif kind == "segment":
            segment_ids.add(entity)
        else:
            pilot.require(kind == "full_length", f"Unknown entity type: {entity}")

    seqs = pilot.fasta(pilot.PAIRING / "entities.faa", set(meta))
    pilot.require(seqs.keys() == meta.keys(), "An entity is missing from the catalog FASTA")
    positions = defaultdict(list)
    for source, lookup in sorted(compressed.items()):
        for row in pilot.rows(pilot.COMP / source / "compressed/coordinate_map.tsv.gz"):
            entity = lookup.get(row["protein_id"])
            if entity:
                positions[entity].append((int(row["compressed_position"]), int(row["original_position"]) - 1))
    if segment_ids:
        for row in pilot.rows(pilot.SEGMAP):
            entity = row["segment_id"]
            if entity in segment_ids:
                pilot.require(meta[entity]["protein_id"] == row["protein_id"],
                              f"Segment parent disagrees with coordinate map: {entity}")
                positions[entity].append((int(row["segment_position"]), int(row["original_position"]) - 1))

    by_parent = defaultdict(list)
    for entity, row in meta.items():
        length, sequence = int(row["length"]), seqs[entity]
        pilot.require(length > 0 and length == len(sequence) and b"X" not in sequence.upper(),
                      f"Invalid catalog sequence or length: {entity}")
        if row["entity_type"] == "full_length":
            original = tuple(range(length))
        else:
            local = sorted(positions[entity])
            original = tuple(p for _, p in local)
            pilot.require(len(local) == length
                          and all(expected == actual for expected, (actual, _) in enumerate(local, 1))
                          and original[0] >= 0 and tuple(sorted(set(original))) == original,
                          f"Invalid original alignment coordinates: {entity}")
        by_parent[row["protein_id"]].append(pilot.Segment(entity, sequence, original))
    pilot.require(by_parent.keys() == parents.keys(), "A sharded parent has no catalog entities")
    return by_parent


def read_hits(pilot, inputs, shard, parents):
    wanted = {parent.encode(): parent for parent in parents}
    matches = defaultdict(dict)
    recorded = Counter()
    for source in SOURCE_BIT:
        path = inputs / f"hits_{source}_{shard}.tsv"
        with path.open("rb") as handle:
            names = handle.readline().rstrip(b"\r\n").split(b"\t")
            pilot.require(len(set(names)) == len(names) and all(field in names for field in HIT_FIELDS),
                          f"Unexpected sharded hit header: {path}")
            indexes = tuple(names.index(field) for field in HIT_FIELDS)
            for line_number, line in enumerate(handle, 2):
                values = line.rstrip(b"\r\n").split(b"\t")
                pilot.require(len(values) == len(names), f"Incorrect hit row width: {path}:{line_number}")
                p, header, taxid, target, evalue, bits, qcov, rank, provenance, raw_taxid = (
                    values[index] for index in indexes
                )
                parent = wanted.get(p)
                pilot.require(parent is not None, f"Hit parent is outside shard: {path}:{line_number}")
                annotations = matches[parent]
                anchor = int(header)
                species = int(taxid)
                pilot.require(anchor > 0 and anchor not in annotations and species > 0
                              and target and provenance and raw_taxid,
                              f"Bad or duplicate verified hit: {path}:{line_number}")
                order = (float(evalue), -float(bits), -float(qcov), target, int(rank))
                annotations[anchor] = pilot.Hit((source, species), target, order, provenance, raw_taxid)
                recorded[source] += 1
    return matches, recorded


def write_profile(path, best):
    packed = sorted(((species << 1) | SOURCE_BIT[source], hit, seq, line)
                    for (source, species), (hit, seq, line) in best.items())
    with path.open("xb") as handle:
        with gzip.GzipFile(filename="", fileobj=handle, mode="wb", compresslevel=1, mtime=0) as compressed:
            for key, hit, sequence, line in packed:
                evalue, negative_bits = hit.order[:2]
                compressed.write(
                    b"\t".join((
                        str(key).encode(), hit.target, str(line).encode(), repr(evalue).encode(),
                        repr(negative_bits).encode(), hit.provenance, hit.raw_taxid, sequence,
                    )) + b"\n"
                )
    return [key for key, _, _, _ in packed]


def run(root, shard, pilot):
    inputs = root / "inputs"
    output = root / "profiles" / shard
    pilot.require(not output.exists(), f"Profile shard already exists: {output}")

    parents = {}
    for row in pilot.rows(inputs / f"parents_{shard}.tsv"):
        parent = row["protein_id"]
        sha256 = row["msa_sha256"]
        pilot.require(parent and parent not in parents and re.fullmatch(r"[a-f0-9]{64}", sha256),
                      f"Invalid A3M manifest entry: {parent}")
        parents[parent] = (Path(row["msa_path"]), sha256)

    by_parent = entity_geometry(pilot, inputs, shard, parents)
    annotations, recorded = read_hits(pilot, inputs, shard, parents)
    selected = Counter()
    entity_count = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{shard}-", dir=output.parent) as temp:
        stage = Path(temp) / "shard"
        stage.mkdir()
        with (stage / "keys.tsv").open("x", encoding="utf-8", newline="") as key_table:
            key_table.write("entity_id\tkeys\n")
            for parent, (msa, expected_sha) in parents.items():
                entities = by_parent[parent]
                pilot.WORK[parent] = (msa, expected_sha, entities, annotations.pop(parent, {}))
                try:
                    data = pilot.profile(parent)
                finally:
                    del pilot.WORK[parent]
                pilot.require(data.keys() == {item.identifier for item in entities},
                              f"Pilot omitted entity profiles: {parent}")
                for entity, best in data.items():
                    keys = write_profile(stage / f"{entity}.tsv.gz", best)
                    key_table.write(f"{entity}\t{' '.join(map(str, keys))}\n")
                    selected.update(key & 1 for key in keys)
                    entity_count += 1
        pilot.require(not annotations and entity_count == sum(map(len, by_parent.values())),
                      "Incomplete sharded profile output")
        summary = {
            "status": "passed",
            "parents": len(parents),
            "entities": entity_count,
            "uni_rows": selected[0],
            "env_rows": selected[1],
            "uni_hit_annotations": recorded["U"],
            "env_hit_annotations": recorded["E"],
        }
        (stage / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        pilot.require(not output.exists(), f"Profile shard already exists: {output}")
        stage.rename(output)
    print(json.dumps(summary), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("shard")
    parser.add_argument("pilot_script", type=Path)
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9]{3}", args.shard):
        parser.error("shard must be exactly three decimal digits")
    run(args.root.resolve(), args.shard, load_pilot(args.pilot_script.resolve()))


if __name__ == "__main__":
    main()

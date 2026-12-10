from collections import Counter, defaultdict
import csv
import gzip
import json

from Bio import SeqIO

from bm_ppi.long_protein_compression import read_tsv
from bm_ppi.segment_cc_long_proteins import validate_outputs


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ranges_for(positions):
    ranges = []
    for position in positions:
        if ranges and position == ranges[-1][1] + 1:
            ranges[-1][1] = position
        else:
            ranges.append([position, position])
    return ranges


def validate(output, proteins):
    sequences = {protein: record.sequence for protein, record in proteins.items()}
    summary = validate_outputs(output, sequences, 1350)
    require((output / "unsegment.fasta").read_bytes()
            == (output / "unsegmented.fasta").read_bytes(), "Compatibility FASTAs differ")
    coordinate_rows = read_tsv(output / "segment_coordinates.tsv")
    coordinates = {row["segment_id"]: row for row in coordinate_rows}
    segments = {row["segment_id"]: row for row in read_tsv(output / "segments.tsv")}
    require(len(coordinates) == len(coordinate_rows) == len(segments)
            and coordinates.keys() == segments.keys(), "Segment coordinate table differs")
    covered = defaultdict(set)
    for identifier, row in coordinates.items():
        protein = row["protein_id"]
        record = proteins[protein]
        start, end = int(row["compressed_start"]), int(row["compressed_end"])
        require((start, end) == (int(segments[identifier]["start"]), int(segments[identifier]["end"])),
                f"Compressed interval differs: {identifier}")
        original = record.original_positions[start - 1:end]
        require(json.loads(row["original_ranges"]) == ranges_for(original),
                f"Original ranges differ: {identifier}")
        require("".join(record.original_sequence[p - 1] for p in original)
                == record.sequence[start - 1:end], f"Original reconstruction differs: {identifier}")
        expected_file = segments[identifier]["output_file"].replace("unsegmented.", "unsegment.")
        require(row["output_file"] == expected_file, f"Output filename differs: {identifier}")
        covered[protein].update(range(start, end + 1))
    mapped = Counter()
    with gzip.open(output / "coordinate_map.tsv.gz", "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            identifier = row["segment_id"]
            segment = coordinates[identifier]
            protein = segment["protein_id"]
            mapped[identifier] += 1
            local = mapped[identifier]
            compressed = int(segment["compressed_start"]) + local - 1
            require(
                row["protein_id"] == protein
                and int(row["segment_position"]) == local
                and int(row["compressed_position"]) == compressed
                and compressed <= int(segment["compressed_end"])
                and int(row["original_position"]) == proteins[protein].original_positions[compressed - 1],
                f"Output residue mapping differs: {identifier}/{local}",
            )
    for identifier, row in coordinates.items():
        require(mapped[identifier] == int(row["length"]), f"Missing map residues: {identifier}")
    details = {row["protein_id"]: row for row in read_tsv(output / "segment_detail.tsv")}
    for protein, record in proteins.items():
        if record.length <= 1350:
            detail = details[protein]
            require(detail["n_segments"] == "1" and detail["segment_ranges"] == f"1-{record.length}",
                    f"Short input was trimmed or split: {protein}")
    for filename in ("segmented.fasta", "unsegment.fasta", "oversized_segments.fasta", "no_domain.fasta"):
        with (output / filename).open() as handle:
            for record in SeqIO.parse(handle, "fasta"):
                require("coordinate_system=compressed" in record.description,
                        f"Missing coordinate-system label: {record.id}")
    return summary | {
        "status": "passed",
        "short_inputs_preserved": sum(record.length <= 1350 for record in proteins.values()),
        "long_inputs_processed": sum(record.length > 1350 for record in proteins.values()),
        "mapped_output_residues": sum(mapped.values()),
        "compressed_residues_not_emitted": sum(
            record.length - len(covered[protein]) for protein, record in proteins.items()
        ),
        "no_deleted_residues_reintroduced": True,
        "compatibility_copy_identical": True,
    }

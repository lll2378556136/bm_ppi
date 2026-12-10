from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from functools import cache
import gzip
from importlib import import_module
from itertools import pairwise
import json
from pathlib import Path
from typing import Annotated

from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from loguru import logger
import numpy as np
import typer

from bm_ppi.config import INTERIM_DATA_DIR, PROJ_ROOT
from bm_ppi.long_protein_compression import (
    digest,
    load_sequences,
    mask_from_ranges,
    new_output,
    read_tsv,
    runs,
    sequence_hash,
    software_versions,
    write_json,
    write_tsv,
)
from bm_ppi.segment_proteins import _import_segmenter

app = typer.Typer(add_completion=False)
ROOT = INTERIM_DATA_DIR / "long_protein_compression"
SEGMENT_COLUMNS = [
    "segment_id",
    "protein_id",
    "origin",
    "length",
    "within_limit",
    "compressed_start",
    "compressed_end",
    "original_ranges",
    "domains",
    "msa_source",
]
AUDIT_COLUMNS = [
    "protein_id",
    "status",
    "reason",
    "input_flags",
    "original_length",
    "compressed_length",
    "domain_source",
    "n_domains",
    "n_groups",
    "qualified_segments",
    "oversized_segments",
    "supplemental_segments",
    "supplemental_oversized",
    "primary_covered_residues",
    "retained_residues_covered",
    "motifs_preserved",
    "primary_max_length",
]


@cache
def reference():
    _import_segmenter()
    return import_module("pirna_ppi.protein_segmenter.core.segmenter")


def positions_to_ranges(positions):
    positions = np.asarray(positions, dtype=np.int64)
    if not len(positions):
        return []
    boundaries = np.r_[0, np.flatnonzero(np.diff(positions) != 1) + 1, len(positions)]
    return [[int(positions[a]), int(positions[b - 1])] for a, b in pairwise(boundaries)]


def select_domains(features, original_length):
    ref = reference()
    dpam = []
    by_library = defaultdict(list)
    excluded = {
        "MOBIDBLITE",
        "PHOBIUS",
        "SIGNALP_EUK",
        "SIGNALP_GRAM_NEGATIVE",
        "SIGNALP_GRAM_POSITIVE",
        "TMHMM",
        "COILS",
    }
    for feature in features:
        ranges = [tuple(part) for part in json.loads(feature["ranges"])]
        if not ranges:
            raise ValueError("Empty domain residue ranges")
        mask_from_ranges(ranges, original_length)
        if feature["evidence"] == "dpam":
            if feature["protected"] == "true":
                dpam.append(ref.Domain(feature["feature_id"], ranges))
        elif feature["evidence"].startswith("interpro:"):
            library = feature["evidence"].split(":", 1)[1]
            if library not in excluded:
                name = feature["feature_id"].rsplit(":", 1)[0]
                by_library[library].append(ref.Domain(name, ranges))
    library = next((key for key in ("PFAM", "GENE3D") if by_library[key]), None)
    candidates = (
        by_library[library]
        if library
        else [domain for domains in by_library.values() for domain in domains]
    )
    ipr = import_module("pirna_ppi.protein_segmenter.parsers.iprscan_parser")
    candidates = ipr._merge_domains(candidates)
    if dpam and (len(dpam) != 1 or len(candidates) <= 1):
        return dpam, "dpam"
    if candidates:
        return candidates, f"interpro:{library or 'fallback'}"
    return dpam, "dpam" if dpam else "none"


def retained_domains(domains, positions):
    """Keep only domains with at least one residue surviving compression."""
    position_set = set(positions.tolist())
    return [d for d in domains if position_set & set(d.get_residue_indices())]


def load_structure(pdb_path, pae_path, sequence):
    structure = PDBParser(QUIET=True).get_structure("protein", pdb_path)
    models = list(structure)
    if len(models) != 1:
        raise ValueError("Expected one monomer model")
    chains = [chain for chain in models[0] if any(r.id[0] == " " for r in chain)]
    if len(chains) != 1:
        raise ValueError("Expected one monomer chain")
    residues = [r for r in chains[0] if r.id[0] == " "]
    if [r.id[1] for r in residues] != list(range(1, len(sequence) + 1)):
        raise ValueError("PDB residue numbers do not match original sequence coordinates")
    if any(r.id[2] != " " or "CA" not in r for r in residues):
        raise ValueError("PDB has insertion codes or missing CA atoms")
    if "".join(seq1(r.resname) for r in residues) != sequence:
        raise ValueError("PDB sequence differs from original protein")
    coords = np.asarray([r["CA"].coord for r in residues])
    pae = reference().parse_pae(pae_path)
    if pae.shape != (len(sequence), len(sequence)):
        raise ValueError("PAE dimensions differ from original protein")
    if not np.isfinite(coords).all() or not np.isfinite(pae).all() or (pae < 0).any():
        raise ValueError("Invalid coordinates or PAE values")
    return coords, pae


def pair_metrics(domain1, domain2, coords, pae):
    indices1 = np.array(sorted(domain1.get_residue_indices()), dtype=np.int64) - 1
    indices2 = np.array(sorted(domain2.get_residue_indices()), dtype=np.int64) - 1
    n_contact = 0
    for start in range(0, len(indices1), 256):
        block = indices1[start : start + 256]
        diff = coords[block, None, :] - coords[None, indices2, :]
        distances = np.sqrt(np.sum(diff**2, axis=2))
        separated = np.abs(block[:, None] - indices2[None, :]) >= 10
        n_contact += int(np.count_nonzero(separated & (distances < 8.0)))
    forward = pae[np.ix_(indices1, indices2)].sum(dtype=float)
    reverse = pae[np.ix_(indices2, indices1)].sum(dtype=float)
    avg_pae = float((forward + reverse) / (2 * len(indices1) * len(indices2)))
    return reference().ElementPairMetrics(
        domain1,
        domain2,
        n_contact,
        min(domain1.total_length, domain2.total_length),
        avg_pae,
    )


def group_domains(domains, coords, pae):
    adjacent = np.zeros((len(domains), len(domains)), dtype=bool)
    metrics_rows = []
    for i, a in enumerate(domains):
        for j in range(i + 1, len(domains)):
            b = domains[j]
            metric = pair_metrics(a, b, coords, pae)
            adjacent[i, j] = adjacent[j, i] = metric.should_merge
            metrics_rows.append(
                {
                    "domain_a": a.name,
                    "domain_b": b.name,
                    "n_contact": metric.n_contact,
                    "l_min": metric.l_min,
                    "avg_pae": metric.avg_pae,
                    "merged": metric.should_merge,
                }
            )
    return reference().ProteinSegmenter._union_find_groups(domains, adjacent), metrics_rows


def build_segments(protein, compressed, positions, groups, motifs, max_length):
    positions = np.asarray(positions)
    if (
        max_length < 1
        or positions.ndim != 1
        or positions.dtype.kind not in "iu"
        or len(positions) != len(compressed)
        or not len(positions)
        or positions[0] < 1
        or (np.diff(positions) <= 0).any()
    ):
        raise ValueError("Invalid compressed sequence coordinate mapping")
    segments = []

    def append(start, end, origin, names):
        index = 1 + sum(s["origin"] == origin for s in segments)
        suffix = "ret" if origin == "retained_only" else "seg"
        segment = {
            "segment_id": f"{protein}-{suffix}{index}",
            "protein_id": protein,
            "origin": origin,
            "length": end - start,
            "within_limit": end - start <= max_length,
            "compressed_start": start + 1,
            "compressed_end": end,
            "original_ranges": positions_to_ranges(positions[start:end]),
            "domains": names,
            "sequence": compressed[start:end],
        }
        segments.append(segment)

    for group in groups:
        start = min(d.start for d in group)
        end = max(d.end for d in group)
        covered = np.flatnonzero((positions >= start) & (positions <= end))
        if not len(covered):
            raise ValueError("Domain group has no retained residues")
        append(int(covered[0]), int(covered[-1]) + 1, "domain_group", [d.name for d in group])
    if not groups:
        append(0, len(compressed), "no_domain", [])
    covered = np.zeros(len(compressed), dtype=bool)
    for segment in segments:
        covered[segment["compressed_start"] - 1 : segment["compressed_end"]] = True
    supplement = ~covered
    for start, end in motifs:
        indices = np.flatnonzero((positions >= start) & (positions <= end))
        if len(indices) != end - start + 1:
            raise ValueError("Conserved motif is not fully retained in compression input")
        if not any(
            s["compressed_start"] <= indices[0] + 1 and s["compressed_end"] >= indices[-1] + 1
            for s in segments
        ):
            supplement[indices] = True
    for start, end in runs(supplement):
        append(start, end, "retained_only", [])
    return segments


def load_inputs(input_dir, max_length, expected_targets, subset, include_within_limit=False):
    input_dir = Path(input_dir)
    summary = json.loads((input_dir / "summary.json").read_text())
    for name in ("validation.json", "post_run_validation.json"):
        if (input_dir / name).is_file():
            validation_path = input_dir / name
            break
    else:
        raise ValueError("Compression inputs have no validation report")
    validation = json.loads(validation_path.read_text())
    if validation.get("status") != "passed":
        raise ValueError("Compression inputs do not have passed validation")
    manifest_path = Path(summary["manifest_path"])
    snapshot_path = manifest_path.parent / "inputs_summary.json"
    snapshot = json.loads(snapshot_path.read_text())
    fasta_path = Path(snapshot["fasta_path"]).resolve()
    if (
        digest(manifest_path) != summary["manifest_sha256"]
        or digest(manifest_path) != snapshot["manifest_sha256"]
        or digest(input_dir / "domains.tsv") != snapshot["features_sha256"]
        or digest(fasta_path) != snapshot["sources"][str(fasta_path)]
    ):
        raise ValueError("Compression input snapshot has changed")
    original = load_sequences(fasta_path)
    manifest = {r["protein_id"]: r for r in read_tsv(manifest_path)}
    audit = read_tsv(input_dir / "compression_audit.tsv")
    if len({r["protein_id"] for r in audit}) != len(audit):
        raise ValueError("Duplicate proteins in compression audit")
    selected = {
        r["protein_id"]: r
        for r in audit
        if r["status"] == "compressed"
        and (include_within_limit or int(r["compressed_length"]) > max_length)
    }
    if len(selected) != expected_targets:
        raise ValueError(f"Expected {expected_targets} targets, found {len(selected)}")
    if subset:
        wanted = subset.split(",")
        if len(wanted) != len(set(wanted)) or set(wanted) - selected.keys():
            raise ValueError("Invalid subset of selected proteins")
        selected = {key: selected[key] for key in sorted(wanted)}
    compressed = load_sequences(input_dir / "compressed_preview.faa")
    maps = defaultdict(list)
    with gzip.open(input_dir / "coordinate_map.tsv.gz", "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            protein = row["protein_id"]
            if protein in selected:
                if int(row["compressed_position"]) != len(maps[protein]) + 1:
                    raise ValueError(f"Unordered compressed positions: {protein}")
                maps[protein].append(int(row["original_position"]))
    features = defaultdict(list)
    for row in read_tsv(input_dir / "domains.tsv"):
        features[row["protein_id"]].append(row)
    motifs = defaultdict(list)
    for row in read_tsv(input_dir / "conserved_motifs.tsv"):
        motifs[row["protein_id"]].append((int(row["start"]), int(row["end"])))
    targets = {}
    for protein, row in selected.items():
        sequence = original[protein]
        positions = np.array(maps[protein], dtype=np.int64)
        query = compressed[f"{protein}_compressed_preview"]
        if (
            len(sequence) != int(row["original_length"])
            or sequence_hash(sequence) != manifest[protein]["sequence_sha256"]
            or len(query) != int(row["compressed_length"])
            or len(positions) != len(query)
            or not len(positions)
            or positions[0] < 1
            or positions[-1] > len(sequence)
            or (np.diff(positions) <= 0).any()
        ):
            raise ValueError(f"Invalid sequence or mapping: {protein}")
        if "".join(sequence[i - 1] for i in positions) != query:
            raise ValueError(f"Compressed query reconstruction failed: {protein}")
        retained = np.zeros(len(sequence), dtype=bool)
        retained[positions - 1] = True
        for feature in features[protein]:
            if feature["protected"] == "true":
                mask = mask_from_ranges(json.loads(feature["ranges"]), len(sequence))
                if not retained[mask].all():
                    raise ValueError(f"Protected domain was removed: {protein}")
        targets[protein] = {
            "audit": row,
            "original": sequence,
            "compressed": query,
            "positions": positions,
            "features": features[protein],
            "motifs": motifs[protein],
        }
    paths = [
        manifest_path,
        snapshot_path,
        fasta_path,
        *(
            input_dir / name
            for name in (
                "summary.json",
                validation_path.name,
                "compression_audit.tsv",
                "domains.tsv",
                "compressed_preview.faa",
                "coordinate_map.tsv.gz",
                "conserved_motifs.tsv",
            )
        ),
    ]
    return targets, {str(p.resolve()): digest(p) for p in paths}


def validate_output(output_dir, targets, max_length):
    sequences = load_sequences(output_dir / "segments.faa")
    rows = read_tsv(output_dir / "segments.tsv")
    by_id = {r["segment_id"]: r for r in rows}
    if set(sequences) != by_id.keys() or len(rows) != len(by_id):
        raise ValueError("Output FASTA and metadata disagree")
    for filename, origin, within in (
        ("qualified_segments.faa", "domain_group", "True"),
        ("oversized_segments.faa", "domain_group", "False"),
        ("retained_only.faa", "retained_only", None),
    ):
        path = output_dir / filename
        actual = load_sequences(path) if path.stat().st_size else {}
        expected = {
            r["segment_id"]: sequences[r["segment_id"]]
            for r in rows
            if r["origin"] == origin and (within is None or r["within_limit"] == within)
        }
        if actual != expected:
            raise ValueError(f"Categorized output disagrees with metadata: {filename}")
    coverage = {
        protein: np.zeros(len(t["compressed"]), dtype=np.int64) for protein, t in targets.items()
    }
    mapped = Counter()
    with gzip.open(output_dir / "coordinate_map.tsv.gz", "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            segment = by_id[row["segment_id"]]
            protein = segment["protein_id"]
            mapped[row["segment_id"]] += 1
            local = mapped[row["segment_id"]]
            compressed_position = int(segment["compressed_start"]) + local - 1
            if (
                row["protein_id"] != protein
                or int(row["segment_position"]) != local
                or int(row["compressed_position"]) != compressed_position
                or int(row["original_position"])
                != targets[protein]["positions"][compressed_position - 1]
            ):
                raise ValueError("Output coordinate mapping is inconsistent")
    grouped = defaultdict(list)
    for row in rows:
        protein = row["protein_id"]
        target = targets[protein]
        start, end = int(row["compressed_start"]) - 1, int(row["compressed_end"])
        if not 0 <= start < end <= len(target["compressed"]):
            raise ValueError("Output segment interval is invalid")
        if (
            sequences[row["segment_id"]] != target["compressed"][start:end]
            or mapped[row["segment_id"]] != end - start
            or int(row["length"]) != end - start
            or (row["within_limit"] == "True") != (end - start <= max_length)
            or json.loads(row["original_ranges"])
            != positions_to_ranges(target["positions"][start:end])
        ):
            raise ValueError("Output segment reconstruction failed")
        coverage[protein][start:end] += 1
        grouped[protein].append((start, end))
    motifs_preserved = 0
    for protein, target in targets.items():
        if not coverage[protein].all():
            raise ValueError(f"Retained residues are missing: {protein}")
        domains, _ = select_domains(target["features"], len(target["original"]))
        domains = retained_domains(domains, target["positions"])
        for domain in domains:
            inside = np.flatnonzero(
                np.isin(target["positions"], list(domain.get_residue_indices()))
            )
            if not len(inside) or not any(
                a <= inside[0] and b > inside[-1] for a, b in grouped[protein]
            ):
                raise ValueError(f"Domain split across output segments: {protein}/{domain.name}")
        for start, end in target["motifs"]:
            inside = np.flatnonzero((target["positions"] >= start) & (target["positions"] <= end))
            if len(inside) != end - start + 1 or not any(
                a <= inside[0] and b > inside[-1] for a, b in grouped[protein]
            ):
                raise ValueError(f"Motif split across output segments: {protein}/{start}-{end}")
            motifs_preserved += 1
    return {
        "status": "passed",
        "proteins_validated": len(targets),
        "segments_validated": len(rows),
        "motifs_preserved": motifs_preserved,
        "retained_residues_covered": sum(int(np.count_nonzero(c)) for c in coverage.values()),
        "overlapping_output_residues": sum(
            int(np.count_nonzero(c > 1)) for c in coverage.values()
        ),
        "checks": [
            "source_sequence_reconstruction",
            "all_compressed_residues_covered",
            "no_removed_residues_reintroduced",
            "whole_selected_domains_preserved",
            "whole_conserved_motifs_preserved",
            "output_coordinate_map",
            "inclusive_length_qualification",
            "categorized_fastas_match_metadata",
            "input_hashes_unchanged",
        ],
    }


def run_segmentation(
    input_dir,
    structure_dir,
    output_dir,
    max_length=1350,
    expected_targets=132,
    subset=None,
    include_within_limit=False,
):
    input_dir, structure_dir, output_dir = map(Path, (input_dir, structure_dir, output_dir))
    if output_dir.exists():
        raise ValueError(f"Output already exists: {output_dir}")
    if max_length < 1 or expected_targets < 1:
        raise ValueError("Length limit and expected target count must be positive")
    targets, input_hashes = load_inputs(
        input_dir, max_length, expected_targets, subset, include_within_limit
    )
    ref = reference()
    reference_dir = Path(ref.__file__).parents[1]
    source_paths = [
        Path(__file__),
        PROJ_ROOT / "bm_ppi/segment_proteins.py",
        PROJ_ROOT / "pixi.lock",
        *(
            reference_dir / path
            for path in (
                "core/segmenter.py",
                "core/contact_calculator.py",
                "models.py",
                "parsers/pdb_parser.py",
                "parsers/pae_parser.py",
                "parsers/iprscan_parser.py",
            )
        ),
    ]
    source_hashes = {str(path.resolve()): digest(path) for path in source_paths}
    output = new_output(output_dir)
    parameters = {
        "input_dir": str(input_dir.resolve()),
        "structure_dir": str(structure_dir.resolve()),
        "max_length_inclusive": max_length,
        "expected_targets": expected_targets,
        "selected_total": len(targets),
        "subset": subset,
        "include_within_limit": include_within_limit,
        "versions": software_versions(),
        "input_sha256": input_hashes,
        "source_sha256": source_hashes,
        "algorithm": {
            "domain_selection": "frozen_dpam_first_reference_interpro_fallback",
            "contact_coordinates": "original_sequence",
            "min_sequence_separation": 10,
            "max_contact_distance_exclusive": 8.0,
            "pae_average": "both_directions",
            "merge_formula": "Ncontact/Lmin + Ncontact/100 > AvgPAE/8",
            "grouping": "reference_union_find_one_segment_per_group",
            "output_sequence": "reference_envelope_intersect_compressed_positions",
            "uncovered_retained_policy": "separate_supplement_not_structural_evidence",
            "motif_policy": "whole_motif_supplement_if_not_whole_in_primary",
            "missing_or_invalid_structure": "error_no_silent_fallback",
            "within_limit_input": "single_envelope_no_structure_required",
            "force_split_oversized": False,
            "write_segment_msa": False,
        },
    }
    write_json(output / "run_parameters.json", parameters)
    write_tsv(
        output / "selected_proteins.tsv",
        [
            {
                "protein_id": protein,
                "original_length": len(t["original"]),
                "compressed_length": len(t["compressed"]),
            }
            for protein, t in targets.items()
        ],
        ["protein_id", "original_length", "compressed_length"],
    )
    audit, segment_rows = [], []
    structure_hashes = {}
    with ExitStack() as stack:
        fasta = {
            key: stack.enter_context((output / filename).open("x"))
            for key, filename in (
                ("all", "segments.faa"),
                ("qualified", "qualified_segments.faa"),
                ("oversized", "oversized_segments.faa"),
                ("retained_only", "retained_only.faa"),
            )
        }
        map_handle = stack.enter_context(gzip.open(output / "coordinate_map.tsv.gz", "xt"))
        maps = csv.DictWriter(
            map_handle,
            fieldnames=[
                "segment_id",
                "protein_id",
                "segment_position",
                "compressed_position",
                "original_position",
            ],
            delimiter="\t",
        )
        maps.writeheader()
        metrics_handle = stack.enter_context((output / "domain_pair_metrics.tsv").open("x"))
        metrics_writer = csv.DictWriter(
            metrics_handle,
            fieldnames=[
                "protein_id",
                "domain_a",
                "domain_b",
                "n_contact",
                "l_min",
                "avg_pae",
                "merged",
            ],
            delimiter="\t",
        )
        metrics_writer.writeheader()
        for protein, target in targets.items():
            row = {
                "protein_id": protein,
                "status": "error",
                "reason": "",
                "input_flags": target["audit"]["flags"],
                "original_length": len(target["original"]),
                "compressed_length": len(target["compressed"]),
            }
            try:
                domains, domain_source = select_domains(
                    target["features"], len(target["original"])
                )
                domains = retained_domains(domains, target["positions"])
                row.update(domain_source=domain_source, n_domains=len(domains))
                if not domains:
                    raise ValueError("No domain residues survived compression")
                metrics_rows = []
                if len(target["compressed"]) <= max_length:
                    groups = [domains]
                elif domain_source == "dpam":
                    pdb, pae_path = (structure_dir / f"{protein}.{ext}" for ext in ("pdb", "json"))
                    before = {str(path.resolve()): digest(path) for path in (pdb, pae_path)}
                    coords, pae = load_structure(pdb, pae_path, target["original"])
                    groups, metrics_rows = group_domains(domains, coords, pae)
                    del coords, pae
                    if any(digest(Path(path)) != value for path, value in before.items()):
                        raise ValueError("Structure input changed during analysis")
                    structure_hashes[protein] = before
                else:
                    groups = [[domain] for domain in sorted(domains, key=lambda d: d.start)]
                segments = build_segments(
                    protein,
                    target["compressed"],
                    target["positions"],
                    groups,
                    target["motifs"],
                    max_length,
                )
                primary = [s for s in segments if s["origin"] == "domain_group"]
                supplements = [s for s in segments if s["origin"] == "retained_only"]
                primary_coverage = np.zeros(len(target["compressed"]), dtype=bool)
                for segment in segments:
                    kind = (
                        "retained_only"
                        if segment["origin"] == "retained_only"
                        else ("qualified" if segment["within_limit"] else "oversized")
                    )
                    start, end = segment["compressed_start"] - 1, segment["compressed_end"]
                    if kind != "retained_only":
                        primary_coverage[start:end] = True
                    text = (
                        f">{segment['segment_id']} parent={protein} origin={segment['origin']} "
                        f"compressed={start + 1}-{end} length={end - start}\n"
                        f"{segment['sequence']}\n"
                    )
                    fasta["all"].write(text)
                    fasta[kind].write(text)
                    segment_rows.append(
                        {
                            **{key: value for key, value in segment.items() if key != "sequence"},
                            "original_ranges": json.dumps(
                                segment["original_ranges"], separators=(",", ":")
                            ),
                            "domains": json.dumps(segment["domains"], separators=(",", ":")),
                            "msa_source": str(
                                (input_dir / "compressed_msa" / f"{protein}.a3m").resolve()
                            ),
                        }
                    )
                    for local, compressed_position in enumerate(range(start, end), 1):
                        maps.writerow(
                            {
                                "segment_id": segment["segment_id"],
                                "protein_id": protein,
                                "segment_position": local,
                                "compressed_position": compressed_position + 1,
                                "original_position": int(target["positions"][compressed_position]),
                            }
                        )
                for metric in metrics_rows:
                    metrics_writer.writerow({"protein_id": protein, **metric})
                oversized = sum(not s["within_limit"] for s in primary)
                extra_oversized = sum(not s["within_limit"] for s in supplements)
                row.update(
                    {
                        "status": "still_oversized"
                        if oversized or extra_oversized
                        else "all_within_limit",
                        "n_groups": len(groups),
                        "qualified_segments": len(primary) - oversized,
                        "oversized_segments": oversized,
                        "supplemental_segments": len(supplements),
                        "supplemental_oversized": extra_oversized,
                        "primary_covered_residues": int(primary_coverage.sum()),
                        "retained_residues_covered": len(target["compressed"]),
                        "motifs_preserved": len(target["motifs"]),
                        "primary_max_length": max(s["length"] for s in primary),
                    }
                )
                logger.info(
                    f"{protein}: {len(target['compressed'])} aa -> {len(primary)} domain groups; "
                    f"{oversized} oversized; {len(supplements)} retained-only supplements"
                )
            except (ValueError, OSError, KeyError) as exc:
                row["reason"] = str(exc)
                logger.error(f"{protein}: {exc}")
            audit.append(row)
    write_tsv(output / "segments.tsv", segment_rows, SEGMENT_COLUMNS)
    write_tsv(output / "protein_audit.tsv", audit, AUDIT_COLUMNS)
    write_json(output / "structure_inputs.json", structure_hashes)
    counts = Counter(row["status"] for row in audit)
    summary = {
        "status": "failed" if counts["error"] else "complete",
        "selected_total": len(targets),
        "counts": dict(counts),
        "error_total": counts["error"],
        "max_length_inclusive": max_length,
        "primary_segments": sum(s["origin"] == "domain_group" for s in segment_rows),
        "qualified_primary_segments": sum(
            s["origin"] == "domain_group" and s["within_limit"] for s in segment_rows
        ),
        "oversized_primary_segments": sum(
            s["origin"] == "domain_group" and not s["within_limit"] for s in segment_rows
        ),
        "supplemental_segments": sum(s["origin"] == "retained_only" for s in segment_rows),
        "proteins_split_into_multiple_domain_groups": sum(
            int(r.get("n_groups", 0)) > 1 for r in audit
        ),
        "proteins_with_supplements": sum(
            int(r.get("supplemental_segments", 0)) > 0 for r in audit
        ),
        "supplemental_segments_are_structural_evidence": False,
        "segment_msa_written": False,
    }
    try:
        if counts["error"]:
            raise ValueError(f"{counts['error']} proteins failed; inspect protein_audit.tsv")
        for path, value in {**input_hashes, **source_hashes}.items():
            if digest(Path(path)) != value:
                raise ValueError(f"Input or source file changed: {path}")
        validation = validate_output(output, targets, max_length)
    except (ValueError, OSError, KeyError) as exc:
        validation = {"status": "failed", "reason": str(exc)}
        summary["status"] = "failed"
    write_json(output / "validation.json", validation)
    write_json(output / "summary.json", summary)
    logger.info(f"Compressed segmentation complete: {summary}")
    return summary


@app.command()
def main(
    input_dir: Annotated[Path, typer.Option()] = ROOT / "audit_v1",
    structure_dir: Annotated[Path, typer.Option()] = INTERIM_DATA_DIR / "DPAM_input/bm_ppi",
    output_dir: Annotated[Path, typer.Option()] = ROOT / "segmented_gt1350_v1",
    max_length: Annotated[int, typer.Option(min=1)] = 1350,
    expected_targets: Annotated[int, typer.Option(min=1)] = 132,
    subset: Annotated[str | None, typer.Option()] = None,
    include_within_limit: Annotated[bool, typer.Option("--include-within-limit")] = False,
):
    summary = run_segmentation(
        input_dir,
        structure_dir,
        output_dir,
        max_length,
        expected_targets,
        subset,
        include_within_limit,
    )
    if summary["status"] == "failed":
        raise typer.Exit(1)


if __name__ == "__main__":
    app()

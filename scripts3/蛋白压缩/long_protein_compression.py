from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from datetime import datetime, timezone
import gzip
import hashlib
from importlib.metadata import version
import io
import json
from pathlib import Path
import shutil
from typing import Annotated

from Bio import SeqIO
from loguru import logger
import numpy as np
import typer

from bm_ppi.cc_pairs_length_filter import read_known_proteins
from bm_ppi.config import INTERIM_DATA_DIR, RAW_DATA_DIR
from bm_ppi.msa_conservation import analyze_msa, iter_filtered_hits

app = typer.Typer(add_completion=False)
ROOT = INTERIM_DATA_DIR / "long_protein_compression"
FASTA = RAW_DATA_DIR / "GCF_030269925.1_ASM3026992v2_longest_protein_by_gene.faa"
KNOWN = INTERIM_DATA_DIR / "uniprot/cc_spatial_compatibility/stage1/stage1_cc_known_proteins.tsv"
CHUNKS = INTERIM_DATA_DIR / "DPAM_runs/full_v1/chunks.tsv"
REPAIRED = (
    INTERIM_DATA_DIR / "DPAM_runs/cc_long_gt1350/retry_9724_9759/bm_ppi_c0001_domains.repaired.tsv"
)
FEATURE_COLUMNS = [
    "protein_id",
    "feature_id",
    "evidence",
    "entry_type",
    "ranges",
    "protected",
    "reason",
    "source",
]
MANIFEST_COLUMNS = [
    "protein_id",
    "length",
    "sequence_sha256",
    "msa_path",
    "msa_sha256",
    "msa_bytes",
    "domain_source",
    "dpam_warning",
    "dpam_residues",
    "protected_residues",
    "status",
]
AUDIT_COLUMNS = [
    "protein_id",
    "status",
    "reason",
    "flags",
    "original_length",
    "domain_residues",
    "dpam_residues",
    "motif_count",
    "motif_residues",
    "uncertain_residues",
    "linker_residues",
    "removed_residues",
    "compressed_length",
    "reduction_percent",
    "max_removed_gap",
    "msa_raw_hits",
    "msa_unique_hits",
    "gf_threshold",
    "avg_s_threshold",
    "domain_source",
]
LIBRARIES = {"PFAM", "GENE3D", "SUPERFAMILY", "SMART", "PROSITE_PROFILES", "CDD"}
PROTECTED_TYPES = {"DOMAIN", "HOMOLOGOUS_SUPERFAMILY", "REPEAT"}


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def sequence_hash(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def read_tsv(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, columns):
    with Path(path).open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    with Path(path).open("x", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def software_versions():
    return {name: version(name) for name in ("biopython", "numpy", "polars", "typer")}


def new_output(path):
    path = Path(path)
    if path.exists():
        raise ValueError(f"Output already exists: {path}")
    path.mkdir(parents=True)
    return path


def load_sequences(path):
    sequences = {}
    with Path(path).open() as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in sequences:
                raise ValueError(f"Duplicate FASTA ID: {record.id}")
            sequence = str(record.seq)
            if not sequence or set(sequence) - set("ACDEFGHIKLMNPQRSTVWYXBZUOJ"):
                raise ValueError(f"Invalid source sequence: {record.id}")
            sequences[record.id] = sequence
    if not sequences:
        raise ValueError("Empty source FASTA")
    return sequences


def read_target_ids(path, sequences):
    rows = read_tsv(path)
    ids = [row.get("protein_id", "").strip() for row in rows]
    if not ids or any(not protein for protein in ids) or len(set(ids)) != len(ids):
        raise ValueError("Target table must contain unique, nonempty protein_id values")
    if set(ids) - sequences.keys():
        raise ValueError("Target IDs are missing from the FASTA")
    for row, protein in zip(rows, ids):
        if "length" in row and int(row["length"]) != len(sequences[protein]):
            raise ValueError(f"Target length differs from FASTA: {protein}")
    return set(ids)


def parse_ranges(value, length):
    ranges = []
    for token in value.split(","):
        bounds = token.split("-")
        if len(bounds) not in (1, 2):
            raise ValueError(f"Invalid residue range: {value}")
        start, end = int(bounds[0]), int(bounds[-1])
        if not 1 <= start <= end <= length:
            raise ValueError(f"Residue range outside sequence: {token} / {length}")
        ranges.append((start, end))
    return ranges


def mask_from_ranges(ranges, length):
    mask = np.zeros(length, dtype=bool)
    for start, end in ranges:
        if not 1 <= start <= end <= length:
            raise ValueError(f"Residue range outside sequence: {start}-{end} / {length}")
        mask[start - 1 : end] = True
    return mask


def runs(mask):
    bounds = np.flatnonzero(np.diff(np.r_[False, mask, False]))
    return list(zip(bounds[::2].tolist(), bounds[1::2].tolist()))


def fill_short_gaps(mask, max_gap=10):
    if not isinstance(max_gap, int) or not 0 <= max_gap <= 10:
        raise ValueError("Native gap filling must be between 0 and 10 residues")
    filled = np.asarray(mask, dtype=bool).copy()
    for (_, previous_end), (start, _) in zip(runs(filled), runs(filled)[1:]):
        if start - previous_end <= max_gap:
            filled[previous_end:start] = True
    return filled


def select_dpam(chunks_tsv, repaired_path, targets):
    selected = {}
    sources = {}
    for chunk in read_tsv(chunks_tsv):
        directory = Path(chunk["input_dir"])
        validation_path = directory / "validation.json"
        path = directory / f"{chunk['dataset']}_domains"
        if not validation_path.is_file() or not path.is_file():
            continue
        before = digest(path)
        validation_digest = digest(validation_path)
        validation = json.loads(validation_path.read_text())
        if not validation.get("hard_success"):
            continue
        grouped = defaultdict(list)
        for row in read_tsv(path):
            if row["Protein"] in targets:
                grouped[row["Protein"]].append(row)
        if before != digest(path) or validation_digest != digest(validation_path):
            raise ValueError(f"DPAM source changed during snapshot: {path}")
        if not grouped:
            continue
        sources[str(path.resolve())] = before
        sources[str(validation_path.resolve())] = validation_digest
        warning = validation.get("status", "") != "complete"
        for protein, rows in grouped.items():
            if protein in selected:
                raise ValueError(f"Ambiguous full_v1 DPAM source: {protein}")
            selected[protein] = {"rows": rows, "path": str(path.resolve()), "warning": warning}
    repaired_path = Path(repaired_path)
    if not repaired_path.is_file():
        raise ValueError(f"Required repaired DPAM table is missing: {repaired_path}")
    if repaired_path.is_file():
        before = digest(repaired_path)
        grouped = defaultdict(list)
        for row in read_tsv(repaired_path):
            if row["Protein"] in targets:
                grouped[row["Protein"]].append(row)
        if before != digest(repaired_path):
            raise ValueError("Repaired DPAM source changed during snapshot")
        sources[str(repaired_path.resolve())] = before
        retry_summary = repaired_path.parent / "retry_summary.json"
        if retry_summary.is_file():
            metadata = json.loads(retry_summary.read_text())
            if metadata.get("status") != "outputs_validated":
                raise ValueError("Repaired DPAM table lacks validated retry evidence")
            sources[str(retry_summary.resolve())] = digest(retry_summary)
        for protein, rows in grouped.items():
            selected[protein] = {
                "rows": rows,
                "path": str(repaired_path.resolve()),
                "warning": not retry_summary.is_file(),
            }
    return selected, sources


def interpro_features(record, sequences, source):
    ids = {item["id"] for item in record.get("xref", [])} & sequences.keys()
    features = []
    for protein in sorted(ids):
        query = sequences[protein]
        if record.get("sequence") != query:
            raise ValueError(f"InterPro sequence mismatch: {protein}")
        if record.get("md5") != hashlib.md5(query.encode("ascii")).hexdigest():
            raise ValueError(f"InterPro MD5 mismatch: {protein}")
        for index, match in enumerate(record.get("matches", [])):
            signature = match.get("signature") or {}
            library = (signature.get("signatureLibraryRelease") or {}).get("library", "").upper()
            entry = signature.get("entry") or {}
            kind = entry.get("type") or signature.get("type") or "UNKNOWN"
            protected = library in LIBRARIES and kind in PROTECTED_TYPES
            for location_index, location in enumerate(match.get("locations", [])):
                fragments = location.get("location-fragments") or [location]
                ranges = [(int(part["start"]), int(part["end"])) for part in fragments]
                mask_from_ranges(ranges, len(query))
                features.append(
                    {
                        "protein_id": protein,
                        "feature_id": f"{signature.get('accession', index)}:{location_index}",
                        "evidence": f"interpro:{library}",
                        "entry_type": kind,
                        "ranges": json.dumps(ranges, separators=(",", ":")),
                        "protected": str(protected).lower(),
                        "reason": "sequence_domain" if protected else "annotation_only",
                        "source": source,
                    }
                )
    return features


def choose_pilot(manifest, features, limit=12):
    ready = [row for row in manifest if row["status"] == "ready"]
    ranks = [
        ("length", "length"),
        ("msa_depth_proxy", "msa_bytes"),
        ("domain_coverage", "protected_residues"),
    ]
    selected = {}
    for reason, key in ranks:
        ordered = sorted(
            ready,
            key=lambda row: (
                int(row["protected_residues"]) / int(row["length"])
                if reason == "domain_coverage"
                else int(row.get(key, 0)),
                row["protein_id"],
            ),
        )
        if ordered:
            for row in (ordered[0], ordered[-1]):
                selected.setdefault(row["protein_id"], reason)
    special = defaultdict(int)
    for feature in features:
        if feature["protected"] == "true":
            special[feature["protein_id"]] += (
                len(json.loads(feature["ranges"])) > 1 or feature["entry_type"] == "REPEAT"
            )
    for row in sorted(ready, key=lambda row: (-special[row["protein_id"]], row["protein_id"])):
        if len(selected) >= min(limit, len(ready)):
            break
        selected.setdefault(row["protein_id"], "discontinuous_or_repeat")
    return list(selected.items())[:limit]


def audit_inputs(
    fasta_path,
    known_path,
    msa_dir,
    chunks_tsv,
    repaired_path,
    interpro_dir,
    output_dir,
    cutoff=1350,
    expected_targets=300,
    targets_path=None,
):
    if Path(output_dir).exists():
        raise ValueError(f"Output already exists: {output_dir}")
    sequences = load_sequences(fasta_path)
    selection_path = targets_path if targets_path is not None else known_path
    selection_digest = digest(selection_path)
    if targets_path is None:
        known = read_known_proteins(Path(known_path))
        if set(known) - sequences.keys():
            raise ValueError("Known CC IDs are missing from the FASTA")
        targets = {protein for protein in known if len(sequences[protein]) > cutoff}
    else:
        targets = read_target_ids(targets_path, sequences)
    if len(targets) != expected_targets:
        raise ValueError(f"Expected {expected_targets} targets, found {len(targets)}")
    target_sequences = {protein: sequences[protein] for protein in targets}
    sources = {
        str(Path(path).resolve()): digest(path)
        for path in (fasta_path, selection_path, chunks_tsv)
    }
    if sources[str(Path(selection_path).resolve())] != selection_digest:
        raise ValueError("Target selection changed during snapshot")
    selected, domain_sources = select_dpam(chunks_tsv, repaired_path, targets)
    sources.update(domain_sources)
    features = []
    for protein, source in sorted(selected.items()):
        for row in source["rows"]:
            ranges = parse_ranges(row["Range"], len(sequences[protein]))
            protected = row["Judge"] not in {"partial_domain", "low_confidence"}
            features.append(
                {
                    "protein_id": protein,
                    "feature_id": row["Domain"],
                    "evidence": "dpam",
                    "entry_type": row["Judge"],
                    "ranges": json.dumps(ranges, separators=(",", ":")),
                    "protected": str(protected).lower(),
                    "reason": "structural_domain" if protected else "excluded_dpam_quality",
                    "source": source["path"],
                }
            )
    ipr_files = sorted(Path(interpro_dir).glob("chunk_*.json"))
    if not ipr_files:
        raise ValueError("No InterPro JSON input files")
    for path in ipr_files:
        logger.info(f"Reading annotation snapshot: {path.name}")
        before = digest(path)
        with path.open() as handle:
            data = json.load(handle)
        for record in data["results"]:
            features.extend(interpro_features(record, target_sequences, str(path.resolve())))
        del data
        if before != digest(path):
            raise ValueError(f"InterPro source changed during snapshot: {path}")
        sources[str(path.resolve())] = before
    indexed = defaultdict(list)
    for path in sorted(Path(msa_dir).glob("*.a3m")):
        protein = path.stem.split("_", 1)[0]
        if protein in targets:
            indexed[protein].append(path.resolve())
    grouped = defaultdict(list)
    for feature in features:
        grouped[feature["protein_id"]].append(feature)
    manifest = []
    for protein in sorted(targets):
        length = len(sequences[protein])
        domain_mask = np.zeros(length, dtype=bool)
        dpam_mask = domain_mask.copy()
        for feature in grouped[protein]:
            if feature["protected"] == "true":
                mask = mask_from_ranges(json.loads(feature["ranges"]), length)
                domain_mask |= mask
                if feature["evidence"] == "dpam":
                    dpam_mask |= mask
        paths = indexed[protein]
        status = "ready"
        if len(paths) != 1:
            status = "missing_msa" if not paths else "ambiguous_msa"
        elif not domain_mask.any():
            status = "no_domain_background"
        if set(sequences[protein]) - set("ACDEFGHIKLMNPQRSTVWY"):
            status = "invalid_sequence"
        source = selected.get(protein, {})
        manifest.append(
            {
                "protein_id": protein,
                "length": length,
                "sequence_sha256": sequence_hash(sequences[protein]),
                "msa_path": str(paths[0]) if len(paths) == 1 else "",
                "msa_sha256": digest(paths[0]) if len(paths) == 1 else "",
                "msa_bytes": paths[0].stat().st_size if len(paths) == 1 else 0,
                "domain_source": source.get("path", "interpro_only"),
                "dpam_warning": str(source.get("warning", False)).lower(),
                "dpam_residues": int(dpam_mask.sum()),
                "protected_residues": int(domain_mask.sum()),
                "status": status,
            }
        )
    for path in (fasta_path, selection_path, chunks_tsv):
        if sources[str(Path(path).resolve())] != digest(path):
            raise ValueError(f"Source changed during snapshot: {path}")
    output = new_output(output_dir)
    write_tsv(output / "domains.tsv", features, FEATURE_COLUMNS)
    write_tsv(output / "input_manifest.tsv", manifest, MANIFEST_COLUMNS)
    write_tsv(
        output / "pending_inputs.tsv",
        [row for row in manifest if row["status"] != "ready"],
        MANIFEST_COLUMNS,
    )
    pilot = choose_pilot(manifest, features)
    (output / "pilot_ids.txt").write_text("".join(f"{protein}\n" for protein, _ in pilot))
    write_tsv(
        output / "pilot_selection.tsv",
        [{"protein_id": protein, "reason": reason} for protein, reason in pilot],
        ["protein_id", "reason"],
    )
    summary = {
        "target_total": len(targets),
        "cutoff_exclusive": cutoff if targets_path is None else None,
        "selection_mode": "explicit_ids" if targets_path is not None else "known_cc_gt_cutoff",
        "selection_path": str(Path(selection_path).resolve()),
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "counts": dict(Counter(row["status"] for row in manifest)),
        "fasta_path": str(Path(fasta_path).resolve()),
        "sources": sources,
        "versions": software_versions(),
        "nonstandard_source_records": sum(
            bool(set(sequence) - set("ACDEFGHIKLMNPQRSTVWY")) for sequence in sequences.values()
        ),
        "repaired_path": str(Path(repaired_path).resolve()),
        "features_sha256": digest(output / "domains.tsv"),
        "manifest_sha256": digest(output / "input_manifest.tsv"),
        "interpro_rule": "domain_homologous_superfamily_repeat; family_annotation_only",
        "limitations": [
            (
                "DPAM hard_success does not establish success of every upstream step; "
                "complete_with_warnings is retained and flagged."
            ),
            "Absent domain evidence does not establish absence of biological domains.",
            "MSA taxonomy_filter is none; no Bombyx or arthropod lineage filtering.",
        ],
    }
    write_json(output / "inputs_summary.json", summary)
    logger.info(f"Input audit: {summary['counts']}; {len(pilot)} pilot proteins")
    return summary


def _table(stack, path, columns):
    binary = stack.enter_context(path.open("xb"))
    if str(path).endswith(".gz"):
        binary = stack.enter_context(
            gzip.GzipFile(filename="", fileobj=binary, mode="wb", mtime=0)
        )
    handle = stack.enter_context(io.TextIOWrapper(binary, encoding="utf-8", newline=""))
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    return writer


def _number(value):
    return float(value) if value is not None and np.isfinite(value) else None


def compress_inputs(
    manifest_path,
    output_dir,
    subset_path=None,
    min_homologs=20,
    min_support=5,
):
    manifest_path = Path(manifest_path)
    if Path(output_dir).exists():
        raise ValueError(f"Output already exists: {output_dir}")
    snapshot = json.loads((manifest_path.parent / "inputs_summary.json").read_text())
    features_path = manifest_path.parent / "domains.tsv"
    if (
        digest(manifest_path) != snapshot["manifest_sha256"]
        or digest(features_path) != snapshot["features_sha256"]
    ):
        raise ValueError("Input snapshot has changed")
    fasta_path = Path(snapshot["fasta_path"])
    if digest(fasta_path) != snapshot["sources"][str(fasta_path)]:
        raise ValueError("Source FASTA changed since snapshot")
    sequences = load_sequences(fasta_path)
    manifest = read_tsv(manifest_path)
    ids = {row["protein_id"] for row in manifest}
    if len(ids) != len(manifest) or len(ids) != snapshot["target_total"]:
        raise ValueError("Input manifest target coverage mismatch")
    subset = ids
    if subset_path is not None:
        values = Path(subset_path).read_text().split()
        subset = set(values)
        if not subset or len(subset) != len(values) or subset - ids:
            raise ValueError("Invalid subset IDs")
    features = read_tsv(features_path)
    grouped = defaultdict(list)
    for feature in features:
        grouped[feature["protein_id"]].append(feature)
    output = new_output(output_dir)
    (output / "compressed_msa").mkdir()
    (output / "protein_qc").mkdir()
    shutil.copyfile(features_path, output / "domains.tsv")
    audit = []
    lengths = []
    with ExitStack() as stack:
        fasta_out = stack.enter_context((output / "compressed_preview.faa").open("x"))
        maps = _table(
            stack,
            output / "coordinate_map.tsv.gz",
            ["protein_id", "compressed_position", "original_position"],
        )
        regions = _table(
            stack,
            output / "regions.tsv.gz",
            ["protein_id", "start", "end", "reason", "retained", "annotations"],
        )
        scores = _table(
            stack,
            output / "position_scores.tsv.gz",
            ["protein_id", "position", "support", "gf", "avg_s", "domain", "motif", "uncertain"],
        )
        motifs = _table(
            stack,
            output / "conserved_motifs.tsv",
            ["protein_id", "start", "end", "gf_threshold", "avg_s_threshold"],
        )
        for item in manifest:
            protein = item["protein_id"]
            row = {
                "protein_id": protein,
                "status": item["status"],
                "reason": "",
                "flags": "",
                "original_length": item["length"],
                "domain_residues": item["protected_residues"],
                "dpam_residues": item["dpam_residues"],
                "domain_source": item["domain_source"],
            }
            if protein not in subset:
                row["status"] = "not_selected"
                audit.append(row)
                continue
            if item["status"] != "ready":
                row["reason"] = item["status"]
                audit.append(row)
                continue
            try:
                query = sequences[protein]
                if sequence_hash(query) != item["sequence_sha256"] or len(query) != int(
                    item["length"]
                ):
                    raise ValueError("Target sequence differs from snapshot")
                msa_path = Path(item["msa_path"])
                if digest(msa_path) != item["msa_sha256"]:
                    raise ValueError("MSA differs from snapshot")
                domain_mask = np.zeros(len(query), dtype=bool)
                annotation_masks = []
                for feature in grouped[protein]:
                    mask = mask_from_ranges(json.loads(feature["ranges"]), len(query))
                    if feature["protected"] == "true":
                        domain_mask |= mask
                    else:
                        annotation_masks.append((feature["feature_id"], mask))
                result = analyze_msa(
                    msa_path,
                    query,
                    domain_mask,
                    min_homologs=min_homologs,
                    min_support=min_support,
                )
                flags = list(result.flags)
                if item["dpam_warning"] == "true":
                    flags.append("dpam_warning")
                row.update(
                    {
                        "flags": ";".join(flags),
                        "msa_raw_hits": result.stats["raw_hits"],
                        "msa_unique_hits": result.stats["unique_hits"],
                        "gf_threshold": result.stats["gf_threshold"],
                        "avg_s_threshold": result.stats["avg_s_threshold"],
                        "motif_count": len(result.motif_ranges),
                    }
                )
                write_json(
                    output / "protein_qc" / f"{protein}.json",
                    {
                        "stats": result.stats,
                        "flags": flags,
                        "can_compress": result.can_compress,
                        "uncertain_exclusive_residues": int(
                            np.count_nonzero(result.uncertain_mask & ~result.motif_mask)
                        ),
                        "motif_uncertain_overlap": int(
                            np.count_nonzero(result.uncertain_mask & result.motif_mask)
                        ),
                    },
                )
                if digest(msa_path) != item["msa_sha256"]:
                    raise ValueError("MSA changed during analysis")
                if not result.can_compress:
                    row["status"] = "quality_blocked"
                    row["reason"] = ";".join(result.flags)
                    audit.append(row)
                    logger.warning(f"{protein}: no deletion preview; {row['reason']}")
                    continue
                initial = domain_mask | result.motif_mask | result.uncertain_mask
                keep = fill_short_gaps(initial, 10)
                positions = np.flatnonzero(keep)
                compressed = "".join(query[index] for index in positions)
                if not compressed or not keep[domain_mask].all():
                    raise ValueError("Retained domain coverage invariant failed")
                temporary = output / "compressed_msa" / f"{protein}.a3m.tmp"
                msa_rows = all_gap = 0
                with temporary.open("x") as handle:
                    handle.write(f">{protein}_compressed_preview\n{compressed}\n")
                    for header, aligned in iter_filtered_hits(msa_path, query):
                        clipped = "".join(aligned[index] for index in positions)
                        if not clipped.strip("-"):
                            all_gap += 1
                            continue
                        if len(clipped) != len(compressed):
                            raise ValueError("Compressed MSA width mismatch")
                        handle.write(f">{header}\n{clipped}\n")
                        msa_rows += 1
                if digest(msa_path) != item["msa_sha256"]:
                    raise ValueError("MSA changed during cropping")
                temporary.rename(output / "compressed_msa" / f"{protein}.a3m")
                reason = np.full(len(query), "removed", dtype=object)
                reason[keep & ~initial] = "short_linker"
                reason[result.uncertain_mask] = "uncertain"
                reason[result.motif_mask] = "conserved_motif"
                reason[domain_mask] = "domain"
                for name in ("domain", "conserved_motif", "uncertain", "short_linker", "removed"):
                    for start, end in runs(reason == name):
                        overlaps = [
                            feature_id
                            for feature_id, mask in annotation_masks
                            if mask[start:end].any()
                        ]
                        regions.writerow(
                            {
                                "protein_id": protein,
                                "start": start + 1,
                                "end": end,
                                "reason": name,
                                "retained": str(name != "removed").lower(),
                                "annotations": ";".join(sorted(set(overlaps))),
                            }
                        )
                for new_position, original in enumerate(positions, 1):
                    maps.writerow(
                        {
                            "protein_id": protein,
                            "compressed_position": new_position,
                            "original_position": int(original) + 1,
                        }
                    )
                for index in range(len(query)):
                    scores.writerow(
                        {
                            "protein_id": protein,
                            "position": index + 1,
                            "support": int(result.support[index]),
                            "gf": _number(result.gf[index]),
                            "avg_s": _number(result.avg_s[index]),
                            "domain": int(domain_mask[index]),
                            "motif": int(result.motif_mask[index]),
                            "uncertain": int(result.uncertain_mask[index]),
                        }
                    )
                for start, end in result.motif_ranges:
                    motifs.writerow(
                        {
                            "protein_id": protein,
                            "start": start,
                            "end": end,
                            "gf_threshold": result.stats["gf_threshold"],
                            "avg_s_threshold": result.stats["avg_s_threshold"],
                        }
                    )
                fasta_out.write(
                    f">{protein}_compressed_preview parent={protein} audit_only=true "
                    f"length={len(compressed)}\n{compressed}\n"
                )
                row.update(
                    {
                        "status": "compressed",
                        "compressed_length": len(compressed),
                        "reduction_percent": round(100 * (1 - len(compressed) / len(query)), 4),
                        "domain_residues": int(np.count_nonzero(reason == "domain")),
                        "motif_residues": int(np.count_nonzero(reason == "conserved_motif")),
                        "uncertain_residues": int(np.count_nonzero(reason == "uncertain")),
                        "linker_residues": int(np.count_nonzero(reason == "short_linker")),
                        "removed_residues": int(np.count_nonzero(~keep)),
                        "max_removed_gap": max(
                            (end - start for start, end in runs(~keep)), default=0
                        ),
                    }
                )
                if sum(
                    int(row[key])
                    for key in (
                        "domain_residues",
                        "motif_residues",
                        "uncertain_residues",
                        "linker_residues",
                        "removed_residues",
                    )
                ) != len(query):
                    raise ValueError("Residue accounting invariant failed")
                lengths.append(len(compressed))
                logger.info(
                    f"{protein}: {len(query)} -> {len(compressed)} aa; "
                    f"{len(result.motif_ranges)} motifs; {msa_rows} cropped hits; "
                    f"{all_gap} all-gap cropped rows"
                )
            except (ValueError, OSError, KeyError) as exc:
                row["status"] = "error"
                row["reason"] = str(exc)
                logger.error(f"{protein}: {exc}")
            audit.append(row)
    write_tsv(output / "compression_audit.tsv", audit, AUDIT_COLUMNS)
    pending = [row for row in audit if row["status"] not in {"compressed", "not_selected"}]
    write_tsv(output / "pending_inputs.tsv", pending, AUDIT_COLUMNS)
    counts = Counter(row["status"] for row in audit)
    summary = {
        "status": "failed"
        if counts["error"]
        else ("complete_with_pending_inputs" if pending else "complete"),
        "target_total": len(manifest),
        "selected_total": len(subset),
        "counts": dict(counts),
        "versions": software_versions(),
        "manifest_path": str(manifest_path.resolve()),
        "manifest_sha256": snapshot["manifest_sha256"],
        "subset_path": str(Path(subset_path).resolve()) if subset_path is not None else None,
        "subset_sha256": digest(subset_path) if subset_path is not None else None,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "implementation_sha256": {
            str(path): digest(path)
            for path in (
                Path(__file__).resolve(),
                Path(__file__).with_name("msa_conservation.py").resolve(),
                Path(__file__).resolve().parents[1] / "pixi.lock",
            )
        },
        "parameters": {
            "min_homologs": min_homologs,
            "min_support": min_support,
            "window_size": 10,
            "motif_merge_gap_exclusive": 5,
            "native_gap_max_inclusive": 10,
            "taxonomy_filter": "none",
            "final_length_limit": None,
            "audit_only": True,
            "msa_output": "normalized_uppercase_gap_no_insertions",
        },
        "compressed_length_bins": {
            "le750": sum(length <= 750 for length in lengths),
            "751_to_1350": sum(750 < length <= 1350 for length in lengths),
            "gt1350": sum(length > 1350 for length in lengths),
        },
    }
    write_json(output / "summary.json", summary)
    logger.info(f"Compression audit complete: {dict(counts)}")
    return summary


@app.command("audit")
def audit_command(
    output_dir: Annotated[Path, typer.Option()] = ROOT / "inputs_v1",
    fasta_path: Annotated[Path, typer.Option()] = FASTA,
    known_path: Annotated[Path, typer.Option()] = KNOWN,
    msa_dir: Annotated[Path, typer.Option()] = INTERIM_DATA_DIR / "colabfold_msas_gcf",
    chunks_tsv: Annotated[Path, typer.Option()] = CHUNKS,
    repaired_path: Annotated[Path, typer.Option()] = REPAIRED,
    interpro_dir: Annotated[Path, typer.Option()] = INTERIM_DATA_DIR / "interproscan/output",
    expected_targets: Annotated[int, typer.Option(min=1)] = 300,
    targets_tsv: Annotated[
        Path | None,
        typer.Option(
            help="Explicit protein_id TSV; includes all listed lengths, ignoring cutoff."
        ),
    ] = None,
):
    audit_inputs(
        fasta_path,
        known_path,
        msa_dir,
        chunks_tsv,
        repaired_path,
        interpro_dir,
        output_dir,
        expected_targets=expected_targets,
        targets_path=targets_tsv,
    )


@app.command("compress")
def compress_command(
    manifest: Annotated[Path, typer.Option()],
    output_dir: Annotated[Path, typer.Option()],
    subset: Annotated[Path | None, typer.Option()] = None,
    min_homologs: Annotated[int, typer.Option(min=1)] = 20,
    min_support: Annotated[int, typer.Option(min=1)] = 5,
):
    summary = compress_inputs(manifest, output_dir, subset, min_homologs, min_support)
    if summary["status"] == "failed":
        raise typer.Exit(1)


if __name__ == "__main__":
    app()

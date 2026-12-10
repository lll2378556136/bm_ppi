"""Filter Stage 1 CC-compatible pairs to proteins within a per-protein length cutoff.

The Stage 1 pair table contains Same-locality pairs among all 4,481 UniProt
CC-annotated proteins. The full-length RF2-PPI branch only accepts proteins of
at most 1,350 aa, so every kept pair has a total length of at most 2,700 aa
(the RF2 engineering boundary measured on an A6000). Proteins above the cutoff
are routed to the DPAM fragment branch instead of being discarded, so this
module streams the Stage 1 table once, writes the pairs whose both members are
within the cutoff, and records how the remaining pairs split between the
"one side over" and "both sides over" categories.
"""

from __future__ import annotations

from collections import Counter
import csv
from datetime import datetime, timezone
import gzip
import json
from pathlib import Path
from typing import Annotated

from Bio import SeqIO
from loguru import logger
import typer

from bm_ppi.config import INTERIM_DATA_DIR, RAW_DATA_DIR
from bm_ppi.uniprot_cc_spatial_compatibility import (
    EXPECTED_KNOWN_CC_PROTEINS,
    PAIR_COLUMNS,
    sha256sum,
)

app = typer.Typer(add_completion=False)

DEFAULT_PAIRS = (
    INTERIM_DATA_DIR
    / "uniprot"
    / "cc_spatial_compatibility"
    / "stage1"
    / "stage1_spatially_compatible_pairs.tsv.gz"
)
DEFAULT_KNOWN = (
    INTERIM_DATA_DIR
    / "uniprot"
    / "cc_spatial_compatibility"
    / "stage1"
    / "stage1_cc_known_proteins.tsv"
)
DEFAULT_FASTA = RAW_DATA_DIR / "GCF_030269925.1_ASM3026992v2_longest_protein_by_gene.faa"
DEFAULT_OUTPUT_DIR = (
    INTERIM_DATA_DIR / "uniprot" / "cc_spatial_compatibility" / "stage1" / "le1350"
)
REPORT_REFERENCE_WITHIN_CUTOFF = 4_181


def pairs_filename(max_length: int) -> str:
    """Return the filtered pair-table filename for a per-protein cutoff."""
    return f"stage1_le{max_length}_pairs.tsv.gz"


def summary_filename(max_length: int) -> str:
    """Return the summary filename for a per-protein cutoff."""
    return f"stage1_le{max_length}_summary.json"


def load_lengths(fasta_path: Path) -> dict[str, int]:
    """Return a protein ID to sequence length map from the source FASTA."""
    lengths: dict[str, int] = {}
    with fasta_path.open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in lengths:
                raise ValueError(f"Duplicate protein ID in FASTA: {record.id}")
            lengths[record.id] = len(record.seq)
    if not lengths:
        raise ValueError(f"No sequences found in {fasta_path}")
    return lengths


def read_known_proteins(path: Path) -> list[str]:
    """Return gene IDs of every Stage 1 known-CC protein, preserving file order."""
    gene_ids: list[str] = []
    seen: set[str] = set()
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "gene_id" not in (reader.fieldnames or []):
            raise ValueError(f"Known-protein table is missing the gene_id column: {path}")
        for row in reader:
            gene_id = (row.get("gene_id") or "").strip()
            if not gene_id or gene_id in seen:
                raise ValueError(f"Empty or duplicate gene ID in {path}: {gene_id!r}")
            seen.add(gene_id)
            gene_ids.append(gene_id)
    if not gene_ids:
        raise ValueError(f"No known proteins found in {path}")
    return gene_ids


def write_filtered_pairs(
    pairs_path: Path,
    eligible: set[str],
    known: set[str],
    lengths: dict[str, int],
    output_path: Path,
) -> Counter:
    """Stream the Stage 1 table, writing pairs whose both members pass the cutoff."""
    stats: Counter = Counter()
    used: set[str] = set()
    max_pair_len = 0
    with (
        gzip.open(pairs_path, "rt", encoding="utf-8", newline="") as source,
        gzip.open(output_path, "xt", encoding="utf-8", compresslevel=6, newline="") as output,
    ):
        reader = csv.DictReader(source, delimiter="\t")
        missing = sorted(set(PAIR_COLUMNS) - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Stage 1 pair table is missing columns: {missing}")
        writer = csv.DictWriter(output, fieldnames=reader.fieldnames, delimiter="\t")
        writer.writeheader()
        for number, row in enumerate(reader, start=2):
            if None in row or any(row[column] is None for column in PAIR_COLUMNS):
                raise ValueError(f"Malformed Stage 1 pair at row {number}")
            a, b = row["protein_A"].strip(), row["protein_B"].strip()
            if row["pair_class"].strip() != "Same locality" or not a or not b or a == b:
                raise ValueError(f"Invalid Stage 1 pair at row {number}: {a!r}, {b!r}")
            if a not in known or b not in known:
                raise ValueError(
                    f"Pair member outside the known-CC table at row {number}: {a!r}, {b!r}"
                )
            stats["pairs_scanned"] += 1
            if a in eligible and b in eligible:
                writer.writerow(row)
                used.update((a, b))
                stats["pairs_written"] += 1
                max_pair_len = max(max_pair_len, lengths[a] + lengths[b])
            elif a not in eligible and b not in eligible:
                stats["pairs_both_over_cutoff"] += 1
            else:
                stats["pairs_one_side_over_cutoff"] += 1
    stats["proteins_used_in_written_pairs"] = len(used)
    stats["max_written_pair_len"] = max_pair_len
    return stats


def run(
    pairs_path: Path,
    known_path: Path,
    fasta_path: Path,
    output_dir: Path,
    max_length: int = 1350,
    overwrite: bool = False,
    expected_known: int = EXPECTED_KNOWN_CC_PROTEINS,
) -> dict[str, object]:
    """Write the filtered pair table and its summary for one protein-length cutoff."""
    if max_length < 1:
        raise ValueError("max_length must be positive")
    for path in (pairs_path, known_path, fasta_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    lengths = load_lengths(fasta_path)
    known = read_known_proteins(known_path)
    if len(known) != expected_known:
        raise ValueError(f"Expected {expected_known} known-CC proteins, found {len(known)}")
    absent = [gene for gene in known if gene not in lengths]
    if absent:
        raise ValueError(f"{len(absent)} known proteins are absent from the FASTA")
    eligible = {gene for gene in known if lengths[gene] <= max_length}
    if len(eligible) != REPORT_REFERENCE_WITHIN_CUTOFF:
        logger.warning(
            "Within-cutoff protein count {} differs from the opening report reference "
            "{}; counts are recomputed from the detail tables, the report number is "
            "not enforced",
            len(eligible),
            REPORT_REFERENCE_WITHIN_CUTOFF,
        )

    output_pairs = output_dir / pairs_filename(max_length)
    output_summary = output_dir / summary_filename(max_length)
    existing = [path for path in (output_pairs, output_summary) if path.exists()]
    if existing and not overwrite:
        names = ", ".join(path.name for path in existing)
        raise ValueError(f"Output files already exist: {names}; use --overwrite")
    output_dir.mkdir(parents=True, exist_ok=True)
    for path in existing:
        path.unlink()

    stats = write_filtered_pairs(pairs_path, eligible, set(known), lengths, output_pairs)
    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "stage": "Stage 1 per-protein length filter for the full-length RF2-PPI branch",
        "cutoff_inclusive_aa": max_length,
        "branching_rule": (
            "pairs with both members within the cutoff enter the full-length branch; "
            "pairs with at least one member over the cutoff are routed to the DPAM "
            "fragment branch and are not discarded"
        ),
        "inputs": {
            "stage1_pairs": {
                "path": str(pairs_path.resolve()),
                "sha256": sha256sum(pairs_path),
            },
            "known_proteins": {
                "path": str(known_path.resolve()),
                "sha256": sha256sum(known_path),
            },
            "source_fasta": {
                "path": str(fasta_path.resolve()),
                "sha256": sha256sum(fasta_path),
            },
        },
        "counts": {
            "known_cc_proteins": len(known),
            "known_proteins_within_cutoff": len(eligible),
            "known_proteins_over_cutoff": len(known) - len(eligible),
            "proteins_within_cutoff_without_pairs": len(eligible)
            - stats["proteins_used_in_written_pairs"],
            **dict(stats),
        },
        "report_reference": {
            "within_cutoff": REPORT_REFERENCE_WITHIN_CUTOFF,
            "matches_opening_report": len(eligible) == REPORT_REFERENCE_WITHIN_CUTOFF,
        },
        "outputs": {
            "filtered_pairs": str(output_pairs.resolve()),
            "summary": str(output_summary.resolve()),
        },
        "validation": {
            "pairs_partition": (
                stats["pairs_scanned"]
                == stats["pairs_written"]
                + stats["pairs_one_side_over_cutoff"]
                + stats["pairs_both_over_cutoff"]
            ),
            "max_written_pair_len_within_2x_cutoff": stats["max_written_pair_len"]
            <= 2 * max_length,
        },
    }
    if not all(summary["validation"].values()):
        raise ValueError(f"Filter validation failed: {summary['validation']}")
    output_summary.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    logger.info(
        "Proteins within {} aa: {} of {}; pairs kept: {} of {} ({} one-side-over, "
        "{} both-over routed to the DPAM branch)",
        max_length,
        len(eligible),
        len(known),
        stats["pairs_written"],
        stats["pairs_scanned"],
        stats["pairs_one_side_over_cutoff"],
        stats["pairs_both_over_cutoff"],
    )
    return summary


@app.command()
def main(
    pairs_path: Annotated[
        Path, typer.Option(help="Stage 1 gzipped CC pair TSV.")
    ] = DEFAULT_PAIRS,
    known_path: Annotated[
        Path, typer.Option(help="Stage 1 known-CC protein TSV.")
    ] = DEFAULT_KNOWN,
    fasta_path: Annotated[
        Path, typer.Option(help="Full-length protein FASTA indexed by gene ID.")
    ] = DEFAULT_FASTA,
    output_dir: Annotated[
        Path, typer.Option(help="Directory for the filtered pair table and summary.")
    ] = DEFAULT_OUTPUT_DIR,
    max_length: Annotated[
        int, typer.Option(help="Inclusive per-protein length cutoff in amino acids.")
    ] = 1350,
    overwrite: Annotated[
        bool, typer.Option(help="Replace existing output files in output_dir.")
    ] = False,
) -> None:
    """Write Same-locality pairs whose both proteins are within the length cutoff."""
    try:
        run(pairs_path, known_path, fasta_path, output_dir, max_length, overwrite)
    except (OSError, ValueError) as exc:
        logger.error(str(exc))
        raise typer.Exit(code=1) from exc


if __name__ == "__main__":
    app()

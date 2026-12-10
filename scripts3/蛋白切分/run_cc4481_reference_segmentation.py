from importlib import import_module
import json
import os
from pathlib import Path
import shutil

from loguru import logger
import typer
from validate_cc4481_reference_segments import require, validate

from bm_ppi.config import PROJ_ROOT
from bm_ppi.long_protein_compression import digest, software_versions, write_json
from bm_ppi.segment_proteins import DEFAULT_STRUCTURE_DIR, _import_segmenter

app = typer.Typer(add_completion=False)
ROOT = PROJ_ROOT / "data/interim/long_protein_compression/cc4481_v1"


@app.command()
def main(pilot: bool = False):
    prepared = ROOT / "segmentation_inputs_v3"
    validation_path = prepared / "validation.json"
    prepared_report = json.loads(validation_path.read_text())
    require(prepared_report["status"] == "passed"
            and prepared_report["parser_preflight"]["ready_for_segmentation"], "Inputs not validated")
    output = ROOT / (
        "segmented_reference_1350_pilot_v1" if pilot else "segmented_reference_1350_v1"
    )
    require(not output.exists(), f"Output already exists: {output}")
    run_segmentation, config_class = _import_segmenter()
    parser = import_module("pirna_ppi.protein_segmenter.parsers.coordinate_map_parser")
    fasta = Path(prepared_report["compressed_fasta_path"])
    mapping = Path(prepared_report["coordinate_map_path"])
    original = Path(prepared_report["original_fasta_path"])
    dpam, ipr = prepared / "dpam_domains.tsv", prepared / "iprscan.tsv"
    for path, expected in (
        (fasta, prepared_report["source_sha256"][str(fasta)]),
        (mapping, prepared_report["source_sha256"][str(mapping)]),
        (original, prepared_report["source_sha256"][str(original)]),
        (dpam, prepared_report["output_sha256"]["dpam_domains.tsv"]),
        (ipr, prepared_report["output_sha256"]["iprscan.tsv"]),
    ):
        require(digest(path) == expected, f"Prepared input changed: {path}")
    proteins = parser.load_compressed_proteins(fasta, mapping, original)
    require(len(proteins) == 4027, "Expected all 4027 successful compressed proteins")
    if pilot:
        largest = max(
            (p for p in proteins.values() if p.length > 1350), key=lambda p: p.original_length
        ).protein_id
        boundary = next((p.protein_id for p in proteins.values() if p.length == 1350),
                        next(p.protein_id for p in proteins.values() if p.length <= 1350))
        ids = {largest, boundary, "100049060", "101742617", "101744221"}
        proteins = {protein: proteins[protein] for protein in sorted(ids)}
        fasta = ROOT / "reference_pilot_inputs_v1.faa"
        with fasta.open("x") as handle:
            for protein, record in proteins.items():
                handle.write(f">{record.input_id} parent={protein}\n{record.sequence}\n")
    source_paths = [
        validation_path, fasta, mapping, original, dpam, ipr, Path(__file__),
        PROJ_ROOT / "scratch/validate_cc4481_reference_segments.py", PROJ_ROOT / "pixi.lock",
    ]
    reference = PROJ_ROOT / "third_party/pirna_ppi/pirna_ppi/protein_segmenter"
    source_paths.extend(reference.rglob("*.py"))
    structure_manifest = []
    for protein, record in proteins.items():
        if record.length <= 1350:
            continue
        paths = [DEFAULT_STRUCTURE_DIR / f"{protein}.{suffix}" for suffix in ("pdb", "json")]
        structure_manifest.append({
            "protein_id": protein, "pdb_present": paths[0].is_file(),
            "pae_present": paths[1].is_file(),
        })
        source_paths.extend(path for path in paths if path.is_file())
    require(all(row["pdb_present"] and row["pae_present"] for row in structure_manifest),
            "A long input lacks original PDB/PAE; refusing silent structure-free fallback")
    sources = {str(path.resolve()): digest(path) for path in source_paths}
    config = config_class(
        fasta_path=fasta, coordinate_map_path=mapping, original_fasta_path=original,
        dpam_domains_path=dpam, iprscan_path=ipr, structure_dir=DEFAULT_STRUCTURE_DIR,
        output_dir=output, max_segment_length=1350,
    )
    logger.info(f"Starting {'pilot' if pilot else 'full'} segmentation of {len(proteins)} inputs")
    run_segmentation(config)
    summary = validate(output, proteins)
    require(all(digest(path) == expected for path, expected in sources.items()),
            "Input or implementation changed during segmentation")
    if not pilot:
        require(summary["short_inputs_preserved"] == 3895
                and summary["long_inputs_processed"] == 132, "Incorrect length strata")
    for path in (Path(__file__), PROJ_ROOT / "scratch/validate_cc4481_reference_segments.py"):
        shutil.copyfile(path, output / path.name)
    write_json(output / "run_parameters.json", {
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"), "pilot": pilot,
        "max_segment_length": 1350, "selected_proteins": sorted(proteins),
        "structure_availability": structure_manifest, "source_sha256": sources,
        "software_versions": software_versions(), "no_segment_specific_msas_generated": True,
    })
    summary["output_sha256"] = {
        path.name: digest(path) for path in output.iterdir() if path.is_file()
    }
    write_json(output / "post_run_validation.json", summary)
    logger.success(f"Validated segmentation: {output}; summary={summary}")


if __name__ == "__main__":
    app()

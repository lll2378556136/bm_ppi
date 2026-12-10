"""Audit every selected domain and primary segment without changing segmentation."""

from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
from typing import Annotated

from loguru import logger
import numpy as np
import typer

from bm_ppi.config import PROJ_ROOT
from bm_ppi.domain_integrity_metrics import (
    contacts,
    coverage,
    join_rows,
    model_arrays,
    require,
    screen_flags,
    structure_metrics,
)
from bm_ppi.long_protein_compression import (
    digest,
    load_sequences,
    mask_from_ranges,
    new_output,
    read_tsv,
    write_json,
    write_tsv,
)
from bm_ppi.segment_compressed_proteins import ROOT, load_inputs, select_domains

app = typer.Typer(add_completion=False)
DEFAULT_SOURCE = ROOT / "partners_3793_segmented_v1"
DEFAULT_OUTPUT = ROOT / "partners_130_domain_integrity_v1"


def packed(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=True)


def verify_hashes(hashes):
    for path, expected in hashes.items():
        require(digest(Path(path)) == expected, f"Frozen input changed: {path}")


def original_indices(segment, positions):
    start, end = int(segment["compressed_start"]) - 1, int(segment["compressed_end"])
    require(0 <= start < end <= len(positions), "Invalid compressed segment interval")
    return positions[start:end]


def overlap_rows(protein, domains, segments, positions):
    """Identify partial extra domain copies caused by overlapping group envelopes."""
    rows = []
    for domain in domains:
        residues = np.array(sorted(domain.get_residue_indices()), dtype=int)
        for segment in segments:
            count = int(np.isin(residues, original_indices(segment, positions)).sum())
            if count:
                rows.append(
                    {
                        "protein_id": protein,
                        "domain_id": domain.name,
                        "segment_id": segment["segment_id"],
                        "domain_residues": len(residues),
                        "included_residues": count,
                        "whole_domain_in_segment": count == len(residues),
                        "assigned_to_segment": domain.name in json.loads(segment["domains"]),
                    }
                )
    return rows


def audit_protein(protein, target, primary, structure_dir, expected_structures, sequences):
    positions, sequence = target["positions"], target["original"]
    domains, source = select_domains(target["features"], len(sequence))
    require(source == "dpam" and domains, f"Expected selected DPAM domains: {protein}")
    require(len({d.name for d in domains}) == len(domains), "Duplicate selected domain names")
    require(bool(primary), f"No primary segments: {protein}")
    for segment in primary:
        start, end = int(segment["compressed_start"]) - 1, int(segment["compressed_end"])
        original_indices(segment, positions)
        require(
            sequences[segment["segment_id"]] == target["compressed"][start:end],
            f"Segment FASTA differs from compressed sequence: {segment['segment_id']}",
        )
        reconstructed = "".join(sequence[i - 1] for i in original_indices(segment, positions))
        require(
            reconstructed == sequences[segment["segment_id"]], "Original reconstruction failed"
        )
    paths = [structure_dir / f"{protein}.{ext}" for ext in ("pdb", "json")]
    actual = {str(path.resolve()): digest(path) for path in paths}
    require(
        actual == expected_structures[protein], f"Structure differs from segmentation: {protein}"
    )
    coords, pae, confidence, backbone = model_arrays(*paths, sequence)
    pairs, confident = contacts(coords, pae, confidence)
    overlaps = overlap_rows(protein, domains, primary, positions)
    joins = join_rows(protein, positions, primary, coords, confidence, backbone)
    domain_rows, segment_rows, annotation_rows = [], [], []
    by_id = {s["segment_id"]: s for s in primary}
    for domain in domains:
        residues = np.array(sorted(domain.get_residue_indices()), dtype=int)
        related = [r for r in overlaps if r["domain_id"] == domain.name]
        assigned = [r["segment_id"] for r in related if r["assigned_to_segment"]]
        require(
            len(assigned) == 1, f"Expected exactly one assigned primary: {protein}/{domain.name}"
        )
        scope = original_indices(by_id[assigned[0]], positions)
        kept = coverage(residues, positions, primary)
        assigned_full = bool(np.isin(residues, scope).all())
        metrics = structure_metrics(residues - 1, scope - 1, pae, confidence, pairs, confident)
        internal_joins = [
            r
            for r in joins
            if r["original_left"] in residues
            and r["original_right"] in residues
            and assigned[0] in r["primary_ids"]
        ]
        flags = screen_flags(metrics)
        if kept["deleted_residues"]:
            flags.append("selected_domain_residues_deleted")
        if not assigned_full:
            flags.append("selected_domain_not_whole_in_assigned_primary")
        if any(r["original_model_join_requires_geometry_review"] for r in internal_joins):
            flags.append("reference_geometry_of_internal_join_needs_review")
        if any(not r["whole_domain_in_segment"] for r in related):
            flags.append("partial_copy_in_other_primary_envelope")
        domain_rows.append(
            {
                "protein_id": protein,
                "domain_id": domain.name,
                "domain_source": source,
                "original_ranges": packed(domain.ranges),
                **kept,
                "full_covering_primary_ids": packed(kept["full_covering_primary_ids"]),
                "assigned_primary_id": assigned[0],
                "whole_in_assigned_primary": assigned_full,
                "partial_appearances_in_other_primary": sum(
                    not r["whole_domain_in_segment"] for r in related
                ),
                "internal_artificial_joins": len(internal_joins),
                **metrics,
                "flags": ";".join(flags),
                "screen_status": "review_required" if flags else "no_screen_flag",
            }
        )
    for segment in primary:
        residues = original_indices(segment, positions)
        metrics = structure_metrics(residues - 1, residues - 1, pae, confidence, pairs, confident)
        partial = [
            r["domain_id"]
            for r in overlaps
            if r["segment_id"] == segment["segment_id"] and not r["whole_domain_in_segment"]
        ]
        assigned = [r for r in domain_rows if r["assigned_primary_id"] == segment["segment_id"]]
        segment_joins = [r for r in joins if segment["segment_id"] in r["primary_ids"]]
        flags = screen_flags(metrics)
        if partial:
            flags.append("partial_other_domain_in_envelope")
        if any(not r["whole_in_assigned_primary"] for r in assigned):
            flags.append("assigned_domain_not_whole")
        if any(r["original_model_join_requires_geometry_review"] for r in segment_joins):
            flags.append("reference_geometry_of_artificial_join_needs_review")
        segment_rows.append(
            {
                "protein_id": protein,
                "segment_id": segment["segment_id"],
                "length": len(residues),
                "within_1350": len(residues) <= 1350,
                "assigned_domains": len(assigned),
                "assigned_domains_whole": all(r["whole_in_assigned_primary"] for r in assigned),
                "partial_other_domains": packed(partial),
                "partial_other_domain_count": len(partial),
                "artificial_joins": len(segment_joins),
                "joins_ca_gt4_5": sum(r["ca_gt4_5"] for r in segment_joins),
                "joins_ca_gt8": sum(r["ca_gt8"] for r in segment_joins),
                **metrics,
                "flags": ";".join(flags),
                "screen_status": "review_required" if flags else "no_screen_flag",
            }
        )
    for feature in target["features"]:
        if feature["protected"] != "true":
            continue
        residues = (
            np.flatnonzero(mask_from_ranges(json.loads(feature["ranges"]), len(sequence))) + 1
        )
        kept = coverage(residues, positions, primary)
        annotation_rows.append(
            {
                "protein_id": protein,
                "feature_id": feature["feature_id"],
                "evidence": feature["evidence"],
                "entry_type": feature["entry_type"],
                "original_ranges": feature["ranges"],
                **kept,
                "full_covering_primary_ids": packed(kept["full_covering_primary_ids"]),
            }
        )
    verify_hashes(actual)
    return domain_rows, segment_rows, annotation_rows, joins, overlaps


def table(path, rows, fallback_columns=None):
    columns = list(rows[0]) if rows else fallback_columns or ["protein_id"]
    serial = [{k: packed(v) if isinstance(v, list) else v for k, v in row.items()} for row in rows]
    write_tsv(path, serial, columns)


def audit_summary(proteins, domains, segments, annotations, joins):
    flags = {
        name: dict(Counter(flag for row in rows for flag in row["flags"].split(";") if flag))
        for name, rows in (("domain_flags", domains), ("primary_flags", segments))
    }
    errors = sum(r["status"] == "error" for r in proteins)
    return {
        "status": "complete_with_errors" if errors else "complete",
        "proteins": len(proteins),
        "protein_errors": errors,
        "selected_domains": len(domains),
        "primary_segments": len(segments),
        "domains_all_residues_retained": sum(r["deleted_residues"] == 0 for r in domains),
        "domains_whole_in_assigned_primary": sum(r["whole_in_assigned_primary"] for r in domains),
        "domains_with_partial_copy_in_other_primary": sum(
            r["partial_appearances_in_other_primary"] > 0 for r in domains
        ),
        "primary_segments_with_partial_other_domains": sum(
            r["partial_other_domain_count"] > 0 for r in segments
        ),
        "protected_annotations": len(annotations),
        "protected_annotations_deleted": sum(r["deleted_residues"] > 0 for r in annotations),
        "protected_annotations_not_whole_in_one_primary": sum(
            not r["whole_in_one_primary"] for r in annotations
        ),
        "artificial_joins_inside_primary_envelopes": len(joins),
        "joins_ca_gt4_5": sum(r["ca_gt4_5"] for r in joins),
        "joins_ca_gt8": sum(r["ca_gt8"] for r in joins),
        "primary_segments_with_reference_join_geometry_warning": sum(
            "reference_geometry_of_artificial_join_needs_review" in r["flags"] for r in segments
        ),
        "domain_screen_status": dict(Counter(r["screen_status"] for r in domains)),
        "primary_screen_status": dict(Counter(r["screen_status"] for r in segments)),
        **flags,
        "new_prediction_performed": False,
        "screen_cutoffs_are_exploratory_not_validated_integrity_tests": True,
    }


def write_readme(output, summary):
    s = summary
    text = f"""# 130 个压缩后超长蛋白：逐域与逐主片段完整性审计

## 范围与结论

本次审计 {s["proteins"]} 个蛋白，错误 {s["protein_errors"]} 个，
包含 {s["selected_domains"]} 个实际选用的 DPAM 域与 {s["primary_segments"]} 个主片段。
它们不是同一计数单位。未检查其余 3,663 个短输入蛋白，也未重跑切分。

- {s["domains_all_residues_retained"]} 个域的全部定义残基仍在压缩序列中。
- {s["domains_whole_in_assigned_primary"]} 个域完整位于其分配的主片段内。
- {s["domains_with_partial_copy_in_other_primary"]} 个域还在其他主片段中出现部分副本；
  {s["primary_segments_with_partial_other_domains"]} 个主片段因此含其他域的不完整部分。
- {s["protected_annotations"]} 个受保护注释中，{s["protected_annotations_deleted"]} 个有残基被删除，
  {s["protected_annotations_not_whole_in_one_primary"]} 个没有被任一单独主片段完整包含。
- 主片段内有 {s["artificial_joins_inside_primary_envelopes"]} 个压缩拼接断点；
  {s["joins_ca_gt4_5"]} 个两端原模型 CA 距离 >4.5 A，
  {s["joins_ca_gt8"]} 个 >8 A。它们是原全长模型的几何距离，不是新片段结构预测。

## 如何判读

**序列保留完整不等于结构完整。**即使每个选定域在自己的主片段里完整，
域组包络重叠仍可能让另一个主片段携带该域的一部分，需要逐片段检查。
DPAM 不连续域由多个原坐标区间组成；这些区间之间的非域残基不属于域定义，
但删除这些连接区后形成的新邻接仍需进行几何和重新折叠检查。

`no_screen_flag` 仅表示没有触发本次筛查标记，不能写成“已证实结构完整”。
`review_required` 表示需复核，不等于已证实结构损坏。
结果只基于原始全长 ColabFold 单体预测；没有对切分序列重新预测、松弛或实验验证。
把原模型残基裁出来不能替代重新预测，不能据此保证新序列可独立折叠或用于 PPI。

## 筛查指标（探索性阈值）

- 原坐标序列间隔 >=10、CA 距离严格 <8 A 定义接触，残基对不重复计数。
- 可信接触：两端 pLDDT 均 >=70，且两个方向 PAE 均 <=10 A。
- `plddt_*` 来自 ColabFold PDB 的 CA B-factor；均值 <70 或 >20% 残基 pLDDT <50 时标记。
- `long_range_pae_*` 在原坐标相距 >=10 的域内/片段内残基对上计算，取双向 PAE 均值；
  均值 >10 A 或没有可计算对时标记。大域组平均 PAE 较高也可能来自域间自由运动。
- `external_confident_contacts_not_in_primary` 是原模型中接触外部、但接触伙伴未包含在
  当前主片段的可信接触数；>=10 对且占可信外部接触 >=10% 时标记。
  这可能只是拆开了域间界面，不能单凭该指标判定域本身被切坏。
- 新拼接处原模型 CA >4.5 A、C-N >2 A，或缺少 C/N 原子时标记需几何复核。
  原模型没有对删除后的新邻接进行松弛；这些距离不是新片段的实际键长。
- 受保护 InterPro 注释可能覆盖多个独立 DPAM 域，跨主片段不自动等于折叠域被切断。
- 所有阈值均显式记录，非文献验证的统一“结构完整”评分；各质量标记可重叠。

## 文件与字段

- `domain_integrity.tsv` / `.csv`：每个实际选用域一行；`domain_id` 与 `assigned_primary_id`
  对应原切分记录，含残基覆盖、pLDDT、PAE、接触与标记。
- `primary_segment_integrity.tsv`：每个结构域组主片段一行，含不完整的其他域列表与拼接风险。
- `domain_segment_overlap.tsv`：每个域在各相交主片段中的残基数，区分其分配片段与额外副本。
- `protected_annotation_coverage.tsv`：本次压缩快照所有受保护 DPAM/InterPro 区间的覆盖核对，
  不是额外的一组互斥生物学结构域。
- `splice_junctions.tsv`：每个蛋白压缩拼接点一行，`primary_ids` 列出包含该断点的所有主片段。
- `domains_to_review.tsv`、`segments_to_review.tsv`：触发任一筛查标记的行，不是已经确认错误清单。
- `protein_audit.tsv`：逐蛋白执行状态；`summary.json`：互斥状态与非互斥标记汇总。
- `provenance.json`：来源 SHA256、原结构 SHA256、实现与输出哈希；原始压缩和切分结果未修改。

所有残基坐标和区间采用原始蛋白的 1-based inclusive 坐标；
`compressed_left` 是压缩序列中的左残基位置，单位 aa；PAE 和距离单位 A。
`full_covering_primary_ids` 为所有可完整包含该域的主片段，不局限于其分配片段；
`partial_appearances_in_other_primary` 单列记录部分副本，不与完整覆盖混淆。
"""
    with (output / "README.md").open("x", encoding="utf-8") as handle:
        handle.write(text)


def run_audit(source, output, subset=None):
    source, output = Path(source).resolve(), Path(output).resolve()
    require(not output.exists(), f"Output already exists: {output}")
    params = json.loads((source / "run_parameters.json").read_text())
    require(
        json.loads((source / "post_run_validation.json").read_text())["status"] == "passed",
        "Segmentation lacks independent passed validation",
    )
    require(params["max_length_inclusive"] == 1350, "Expected the 1350-aa segmentation run")
    targets, inputs = load_inputs(Path(params["input_dir"]), 1350, 130, subset)
    require(
        all(int(t["audit"]["compressed_length"]) > 1350 for t in targets.values()),
        "Target selection includes short inputs",
    )
    verify_hashes({**params["input_sha256"], **params["source_sha256"]})
    files = {
        str(source / name): digest(source / name)
        for name in (
            "run_parameters.json",
            "post_run_validation.json",
            "structure_inputs.json",
            "segments.tsv",
            "segments.faa",
            "protein_audit.tsv",
        )
    }
    inputs.update(files)
    structures = json.loads((source / "structure_inputs.json").read_text())
    for protein in targets:
        require(protein in structures, f"Missing frozen structure hashes: {protein}")
    segments = defaultdict(list)
    for row in read_tsv(source / "segments.tsv"):
        if row["protein_id"] in targets and row["origin"] == "domain_group":
            segments[row["protein_id"]].append(row)
    sequences = load_sequences(source / "segments.faa")
    output = new_output(output)
    all_domains, all_segments, all_annotations, all_joins, all_overlaps, proteins = (
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for protein, target in targets.items():
        try:
            result = audit_protein(
                protein,
                target,
                segments[protein],
                Path(params["structure_dir"]),
                structures,
                sequences,
            )
            for accumulator, rows in zip(
                (all_domains, all_segments, all_annotations, all_joins, all_overlaps),
                result,
            ):
                accumulator.extend(rows)
            proteins.append(
                {
                    "protein_id": protein,
                    "status": "audited",
                    "reason": "",
                    "selected_domains": len(result[0]),
                    "primary_segments": len(result[1]),
                }
            )
            logger.info(
                f"{protein}: {len(result[0])} domains, {len(result[1])} primary segments audited"
            )
        except (ValueError, OSError, KeyError) as exc:
            proteins.append(
                {
                    "protein_id": protein,
                    "status": "error",
                    "reason": str(exc),
                    "selected_domains": 0,
                    "primary_segments": 0,
                }
            )
            logger.error(f"{protein}: {exc}")
    verify_hashes(inputs)
    for filename, rows in (
        ("domain_integrity.tsv", all_domains),
        ("primary_segment_integrity.tsv", all_segments),
        ("protected_annotation_coverage.tsv", all_annotations),
        ("splice_junctions.tsv", all_joins),
        ("domain_segment_overlap.tsv", all_overlaps),
        ("protein_audit.tsv", proteins),
        ("domains_to_review.tsv", [r for r in all_domains if r["flags"]]),
        ("segments_to_review.tsv", [r for r in all_segments if r["flags"]]),
    ):
        table(output / filename, rows)
    summary = audit_summary(proteins, all_domains, all_segments, all_annotations, all_joins)
    if all_domains:
        with (output / "domain_integrity.csv").open(
            "x", encoding="utf-8-sig", newline=""
        ) as handle:
            writer = csv.DictWriter(handle, fieldnames=list(all_domains[0]))
            writer.writeheader()
            writer.writerows(all_domains)
    write_json(output / "summary.json", summary)
    write_readme(output, summary)
    write_json(
        output / "provenance.json",
        {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "source": str(source),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "subset": subset,
            "input_sha256": inputs,
            "structure_inputs": {p: structures[p] for p in targets},
            "code_sha256": {
                str(p): digest(p)
                for p in (
                    Path(__file__).resolve(),
                    Path(__file__).with_name("domain_integrity_metrics.py"),
                    PROJ_ROOT / "pixi.lock",
                )
            },
            "output_sha256": {p.name: digest(p) for p in output.iterdir() if p.is_file()},
            "model_type": "ColabFold original full-length monomer, CA B-factor interpreted as pLDDT",
            "new_structure_prediction_performed": False,
        },
    )
    return summary


@app.command()
def main(
    source: Annotated[Path, typer.Option()] = DEFAULT_SOURCE,
    output_dir: Annotated[Path, typer.Option()] = DEFAULT_OUTPUT,
    subset: Annotated[str | None, typer.Option()] = None,
):
    if not os.environ.get("SLURM_JOB_ID"):
        raise typer.BadParameter("Run structural auditing on a Slurm compute node")
    summary = run_audit(source, output_dir, subset)
    logger.info(f"Domain integrity audit: {summary}")
    if summary["protein_errors"]:
        raise typer.Exit(1)


if __name__ == "__main__":
    app()

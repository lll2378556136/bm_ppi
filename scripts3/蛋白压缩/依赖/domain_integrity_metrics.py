"""Screen reference-model confidence, contacts, and artificial sequence joins."""

from Bio.PDB import PDBParser
import numpy as np

from bm_ppi.segment_compressed_proteins import load_structure


def require(condition, message):
    if not condition:
        raise ValueError(message)


def model_arrays(pdb, pae_path, sequence):
    """Validate original coordinates; CA B-factors encode ColabFold pLDDT."""
    coords, pae = load_structure(pdb, pae_path, sequence)
    residues = [
        r
        for r in PDBParser(QUIET=True).get_structure("protein", pdb).get_residues()
        if r.id[0] == " "
    ]
    confidence = np.array([r["CA"].bfactor for r in residues], dtype=float)
    require(
        np.isfinite(confidence).all() and ((0 <= confidence) & (confidence <= 100)).all(),
        "CA B-factors are not valid pLDDT values",
    )
    backbone = {
        name: np.array([r[name].coord if name in r else [np.nan] * 3 for r in residues])
        for name in ("C", "N")
    }
    return coords, pae, confidence, backbone


def contacts(coords, pae, confidence):
    """Use unique original-coordinate pairs, strict 8 A, and separation >=10."""
    pairs = []
    numbers = np.arange(len(coords))
    for start in range(0, len(coords), 128):
        block = coords[start : start + 128]
        distance2 = np.sum((block[:, None] - coords[None]) ** 2, axis=2)
        inside = (distance2 < 64) & (numbers[None] - numbers[start : start + 128, None] >= 10)
        left, right = np.nonzero(inside)
        pairs.append(np.column_stack((left + start, right)))
    pairs = np.concatenate(pairs, axis=0)
    a, b = pairs.T
    confident = (
        (confidence[a] >= 70) & (confidence[b] >= 70) & (pae[a, b] <= 10) & (pae[b, a] <= 10)
    )
    return pairs, confident


def coverage(indices, positions, segments):
    """Report all domain residues, not merely the surviving domain intersection."""
    indices = np.unique(np.asarray(indices, dtype=int))
    retained = np.isin(indices, positions)
    counts = []
    for segment in segments:
        start, end = int(segment["compressed_start"]) - 1, int(segment["compressed_end"])
        count = int(np.isin(indices, positions[start:end]).sum())
        counts.append((segment["segment_id"], count))
    best = max((n for _, n in counts), default=0)
    return {
        "residue_count": len(indices),
        "retained_in_compression": int(retained.sum()),
        "deleted_residues": int((~retained).sum()),
        "best_primary_residues": best,
        "whole_in_one_primary": best == len(indices),
        "full_covering_primary_ids": [key for key, n in counts if n == len(indices)],
    }


def long_range_pae(indices, pae):
    """Average both PAE directions over unique pairs separated by >=10."""
    total, low, count = 0.0, 0, 0
    for start in range(0, len(indices), 128):
        block = indices[start : start + 128]
        valid = indices[None] - block[:, None] >= 10
        values = (pae[np.ix_(block, indices)] + pae[np.ix_(indices, block)].T) * 0.5
        values = values[valid]
        total += float(values.sum())
        low += int((values <= 10).sum())
        count += len(values)
    return {
        "long_range_pae_pair_count": count,
        "long_range_pae_mean": total / count if count else None,
        "long_range_pae_le10_fraction": low / count if count else None,
    }


def structure_metrics(indices, scope, pae, confidence, pairs, confident):
    """Lost external contacts are interface warnings, not proof of a broken fold."""
    indices = np.unique(np.asarray(indices, dtype=int))
    n = len(confidence)
    member, in_scope = np.zeros(n, bool), np.zeros(n, bool)
    member[indices], in_scope[np.asarray(scope, dtype=int)] = True, True
    a, b = pairs.T
    internal = member[a] & member[b]
    external = member[a] ^ member[b]
    partners_inside = np.where(member[a], in_scope[b], in_scope[a])
    external_confident = external & confident
    lost_confident = external_confident & ~partners_inside
    external_count, lost_count = int(external_confident.sum()), int(lost_confident.sum())
    score = confidence[indices]
    return {
        "plddt_mean": float(score.mean()),
        "plddt_min": float(score.min()),
        "plddt_lt50_fraction": float((score < 50).mean()),
        "plddt_ge70_fraction": float((score >= 70).mean()),
        **long_range_pae(indices, pae),
        "internal_contacts": int(internal.sum()),
        "internal_confident_contacts": int((internal & confident).sum()),
        "internal_contacts_not_in_primary": int((internal & ~(in_scope[a] & in_scope[b])).sum()),
        "external_contacts": int(external.sum()),
        "external_confident_contacts": external_count,
        "external_confident_contacts_not_in_primary": lost_count,
        "external_confident_contact_loss_fraction": (
            lost_count / external_count if external_count else None
        ),
    }


def join_rows(protein, positions, segments, coords, confidence, backbone):
    """Measure newly adjacent residues in the original, unrelaxed model."""
    rows = []
    for offset in np.flatnonzero(np.diff(positions) > 1):
        left, right = int(positions[offset]), int(positions[offset + 1])
        containing = [
            s["segment_id"]
            for s in segments
            if int(s["compressed_start"]) <= offset + 1 and int(s["compressed_end"]) >= offset + 2
        ]
        if not containing:
            continue
        distance = float(np.linalg.norm(coords[left - 1] - coords[right - 1]))
        cn = float(np.linalg.norm(backbone["C"][left - 1] - backbone["N"][right - 1]))
        rows.append(
            {
                "protein_id": protein,
                "compressed_left": int(offset + 1),
                "original_left": left,
                "original_right": right,
                "deleted_gap_length": right - left - 1,
                "primary_ids": containing,
                "ca_distance_angstrom": distance,
                "c_n_distance_angstrom": cn if np.isfinite(cn) else None,
                "backbone_atoms_available": bool(np.isfinite(cn)),
                "endpoint_min_plddt": float(min(confidence[left - 1], confidence[right - 1])),
                "ca_gt4_5": distance > 4.5,
                "ca_gt8": distance > 8,
                "original_model_join_requires_geometry_review": (
                    distance > 4.5 or not np.isfinite(cn) or cn > 2
                ),
            }
        )
    return rows


def screen_flags(metrics):
    """Use explicit exploratory cutoffs, not validated biological pass/fail rules."""
    flags = []
    if metrics["plddt_mean"] < 70:
        flags.append("mean_plddt_lt70")
    if metrics["plddt_lt50_fraction"] > 0.2:
        flags.append("more_than20pct_plddt_lt50")
    if metrics["long_range_pae_mean"] is None:
        flags.append("no_long_range_pae_pairs")
    elif metrics["long_range_pae_mean"] > 10:
        flags.append("mean_long_range_pae_gt10")
    if (
        metrics["external_confident_contacts_not_in_primary"] >= 10
        and metrics["external_confident_contact_loss_fraction"] >= 0.1
    ):
        flags.append("external_interface_contacts_not_in_primary")
    return flags

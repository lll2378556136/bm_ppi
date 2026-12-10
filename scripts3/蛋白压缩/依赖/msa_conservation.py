from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise
from numbers import Integral
from pathlib import Path
from string import ascii_lowercase, ascii_uppercase

from Bio.Align import substitution_matrices
import numpy as np

_AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
_ALLOWED_CHARACTERS = frozenset(ascii_uppercase + ascii_lowercase + "-.")
_NORMALIZATION = str.maketrans({".": "-", **dict.fromkeys(ascii_lowercase, None)})
_BLOSUM62 = substitution_matrices.load("BLOSUM62")
_SCORES = np.array([[_BLOSUM62[a, b] for b in _AMINO_ACIDS] for a in _AMINO_ACIDS])
_RESIDUE_CODES = np.full(256, -1, dtype=np.int16)
_RESIDUE_CODES[np.frombuffer(_AMINO_ACIDS.encode("ascii"), dtype=np.uint8)] = np.arange(20)


@dataclass(frozen=True)
class ConservationResult:
    positions: np.ndarray
    gf: np.ndarray
    avg_s: np.ndarray
    support: np.ndarray
    motif_mask: np.ndarray
    uncertain_mask: np.ndarray
    motif_ranges: list[tuple[int, int]]
    stats: dict
    flags: tuple[str, ...]
    can_compress: bool


def iter_a3m(path: str | Path) -> Iterator[tuple[str, str]]:
    header = None
    parts = []
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if header is not None:
                    if not parts:
                        raise ValueError(f"{header}: empty sequence")
                    yield header, "".join(parts)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"line {line_number}: empty header")
                parts = []
            elif header is None:
                raise ValueError(f"line {line_number}: sequence before header")
            else:
                parts.append(line)
    if header is not None:
        if not parts:
            raise ValueError(f"{header}: empty sequence")
        yield header, "".join(parts)


def normalize_alignment(sequence: str) -> str:
    invalid = set(sequence) - _ALLOWED_CHARACTERS
    if invalid:
        raise ValueError(f"invalid alignment character(s): {''.join(sorted(invalid))!r}")
    return sequence.translate(_NORMALIZATION)


def _normalize_record(header, sequence):
    try:
        return normalize_alignment(sequence)
    except ValueError as exc:
        raise ValueError(f"{header}: {exc}") from exc


def _validate_query(query):
    if not isinstance(query, str) or not query or set(query) - set(_AMINO_ACIDS):
        raise ValueError("query must be a nonempty uppercase standard amino acid sequence")


def _new_stats():
    return {
        "raw_hits": 0,
        "valid_hits": 0,
        "unique_hits": 0,
        "duplicate_hits": 0,
        "query_identical_hits": 0,
        "unique_query_identical_hits": 0,
        "nonstandard_hits": 0,
        "all_gap_hits": 0,
        "annotation_records": 0,
        "excluded_records": [],
    }


def _filtered_hits(path, query, stats):
    _validate_query(query)
    records = iter_a3m(path)
    found_query = False
    for header, sequence in records:
        if header.split()[0].lower() in {"ss_pred", "ss_conf"}:
            stats["annotation_records"] += 1
            continue
        aligned_query = _normalize_record(header, sequence)
        if aligned_query != query:
            raise ValueError(f"{header}: query mismatch with mother protein")
        found_query = True
        break
    if not found_query:
        raise ValueError("missing query record")
    seen = set()
    for header, sequence in records:
        if header.split()[0].lower() in {"ss_pred", "ss_conf"}:
            stats["annotation_records"] += 1
            continue
        stats["raw_hits"] += 1
        aligned = _normalize_record(header, sequence)
        if len(aligned) != len(query):
            raise ValueError(
                f"{header}: alignment width {len(aligned)} does not match query {len(query)}"
            )
        nonstandard = set(aligned) - set(_AMINO_ACIDS + "-")
        if nonstandard:
            stats["nonstandard_hits"] += 1
            stats["excluded_records"].append(
                {
                    "header": header,
                    "reason": "nonstandard_residue",
                    "residues": "".join(sorted(nonstandard)),
                }
            )
            continue
        if not aligned.strip("-"):
            stats["all_gap_hits"] += 1
            stats["excluded_records"].append({"header": header, "reason": "all_gap"})
            continue
        stats["valid_hits"] += 1
        if aligned == query:
            stats["query_identical_hits"] += 1
        if aligned in seen:
            stats["duplicate_hits"] += 1
            continue
        seen.add(aligned)
        stats["unique_hits"] += 1
        if aligned == query:
            stats["unique_query_identical_hits"] += 1
        yield header, aligned


def iter_filtered_hits(path: str | Path, query: str) -> Iterator[tuple[str, str]]:
    yield from _filtered_hits(path, query, _new_stats())


def _runs(mask):
    boundaries = np.flatnonzero(np.diff(np.r_[False, mask, False]))
    return list(zip(boundaries[::2].tolist(), boundaries[1::2].tolist()))


def _window_sums(values, size):
    cumulative = np.r_[0, np.cumsum(values)]
    return cumulative[size:] - cumulative[:-size]


def _window_union(starts, size):
    indices = np.flatnonzero(starts)
    changes = np.zeros(len(starts) + size, dtype=np.int64)
    np.add.at(changes, indices, 1)
    np.add.at(changes, indices + size, -1)
    return np.cumsum(changes[:-1]) > 0


def _merge_motifs(mask, merge_gap):
    ranges = _runs(mask)
    for (_, previous_end), (start, _) in pairwise(ranges):
        if start - previous_end < merge_gap:
            mask[previous_end:start] = True


def _scan_exterior(
    support, unique_hits, avg_s, supported, runs, gf_threshold, score_threshold, size, merge_gap
):
    motif = np.zeros(len(support), dtype=bool)
    uncertain = np.zeros(len(support), dtype=bool)
    for start, end in runs:
        if end - start < size:
            uncertain[start:end] = True
            continue
        valid = _window_sums(supported[start:end].astype(np.int64), size) == size
        uncertain[start:end] = _window_union(~valid, size)
        mean_gf = _window_sums(support[start:end], size) / (unique_hits * size)
        mean_score = np.lib.stride_tricks.sliding_window_view(avg_s[start:end], size).mean(axis=-1)
        passing = valid & (mean_gf > gf_threshold) & (mean_score > score_threshold)
        region_motif = _window_union(passing, size)
        _merge_motifs(region_motif, merge_gap)
        motif[start:end] = region_motif
    return motif, uncertain


def analyze_msa(
    path: str | Path,
    query: str,
    domain_mask,
    min_homologs=20,
    min_support=5,
    window_size=10,
    merge_gap=5,
) -> ConservationResult:
    _validate_query(query)
    parameters = {
        "min_homologs": min_homologs,
        "min_support": min_support,
        "window_size": window_size,
        "merge_gap": merge_gap,
    }
    for name, value in parameters.items():
        minimum = 0 if name == "merge_gap" else 1
        if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    domains = np.asarray(domain_mask)
    if domains.ndim != 1 or domains.shape != (len(query),) or domains.dtype.kind != "b":
        raise ValueError("domain_mask must be a one-dimensional boolean mask matching query")
    stats = _new_stats()
    length = len(query)
    support = np.zeros(length, dtype=np.int64)
    score_sum = np.zeros(length, dtype=float)
    query_codes = _RESIDUE_CODES[np.frombuffer(query.encode("ascii"), dtype=np.uint8)]
    coverage_min = None
    coverage_max = None
    for _, aligned in _filtered_hits(path, query, stats):
        codes = _RESIDUE_CODES[np.frombuffer(aligned.encode("ascii"), dtype=np.uint8)]
        present = codes >= 0
        support += present
        score_sum[present] += _SCORES[query_codes[present], codes[present]]
        coverage = float(present.mean())
        coverage_min = coverage if coverage_min is None else min(coverage_min, coverage)
        coverage_max = coverage if coverage_max is None else max(coverage_max, coverage)
    unique_hits = stats["unique_hits"]
    gf = support / unique_hits if unique_hits else np.full(length, np.nan)
    avg_s = np.full(length, np.nan)
    np.divide(score_sum, support, out=avg_s, where=support > 0)
    supported = support >= min_support
    background = domains & supported & np.isfinite(avg_s)
    gf_threshold = None
    score_threshold = None
    flags = []
    if unique_hits < min_homologs:
        flags.append("insufficient_msa")
    if not background.any():
        flags.append("no_domain_background")
    else:
        gf_threshold = float(np.quantile(gf[background], 0.25, method="linear"))
        score_threshold = float(np.quantile(avg_s[background], 0.25, method="linear"))
    outside = ~domains
    outside_runs = _runs(outside)
    saturation_metrics = []
    if gf_threshold is not None:
        if gf_threshold >= 1:
            saturation_metrics.append("gf")
        theoretical_scores = _SCORES.max(axis=1)[query_codes]
        bounds = [
            float((_window_sums(theoretical_scores[start:end], window_size) / window_size).max())
            for start, end in outside_runs
            if end - start >= window_size
        ]
        if bounds and score_threshold >= max(bounds):
            saturation_metrics.append("avg_s")
        if saturation_metrics:
            flags.append("threshold_saturation")
    if np.any(outside & ~supported):
        flags.append("local_insufficient_support")
    short_regions = sum(end - start < window_size for start, end in outside_runs)
    if short_regions:
        flags.append("short_exterior_regions")
    can_compress = not any(
        flag in flags
        for flag in ("insufficient_msa", "no_domain_background", "threshold_saturation")
    )
    if can_compress:
        motif, uncertain = _scan_exterior(
            support,
            unique_hits,
            avg_s,
            supported,
            outside_runs,
            gf_threshold,
            score_threshold,
            window_size,
            merge_gap,
        )
    else:
        motif = np.zeros(length, dtype=bool)
        uncertain = outside.copy()
    coverage_mean = float(support.sum() / (unique_hits * length)) if unique_hits else None
    stats.update(
        {
            "query_length": length,
            "domain_columns": int(domains.sum()),
            "valid_domain_columns": int(background.sum()),
            "gf_threshold": gf_threshold,
            "avg_s_threshold": score_threshold,
            "threshold_saturation_metrics": saturation_metrics,
            "gap_fraction": 1 - coverage_mean if coverage_mean is not None else None,
            "mean_hit_coverage": coverage_mean,
            "min_hit_coverage": coverage_min,
            "max_hit_coverage": coverage_max,
            "covered_columns": int(np.count_nonzero(support)),
            "low_support_exterior_columns": int(np.count_nonzero(outside & ~supported)),
            "short_exterior_regions": short_regions,
            "motif_residues": int(motif.sum()),
            "uncertain_residues": int(uncertain.sum()),
            "scoring_convention": "project_defined_query_blosum62_non_gap_mean",
            "parameters": {
                **{key: int(value) for key, value in parameters.items()},
                "quantile": 0.25,
                "quantile_method": "linear",
                "window_step": 1,
                "strict_comparison": ">",
                "query_identical_policy": "retain_one_hit",
                "dot_policy": "gap",
                "coordinate_system": "1_based_inclusive",
            },
        }
    )
    return ConservationResult(
        positions=np.arange(1, length + 1, dtype=np.int64),
        gf=gf,
        avg_s=avg_s,
        support=support,
        motif_mask=motif,
        uncertain_mask=uncertain,
        motif_ranges=[(start + 1, end) for start, end in _runs(motif)],
        stats=stats,
        flags=tuple(flags),
        can_compress=can_compress,
    )

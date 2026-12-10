"""Run the reference ColabFold workflow with the paper's single-model AF2 settings.

Execute this file inside the existing ColabFold container. It does not submit
jobs, search for new alignments, download parameters, or import a custom AF2 model.
"""

import argparse
import csv
import hashlib
import importlib.metadata
import io
import json
import logging
from pathlib import Path
import re

import numpy as np

logger = logging.getLogger(__name__)


def _sha256(path: Path) -> str:
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def apply_paper_chain_gap(features: dict) -> dict:
    """Set a global residue index with an additional 200-position offset for B."""
    chains = np.asarray(features["asym_id"])
    if chains.ndim != 1 or len(np.unique(chains)) != 2:
        raise ValueError("Paper mode requires exactly two chains")
    boundaries = np.flatnonzero(chains[1:] != chains[:-1]) + 1
    if boundaries.size != 1:
        raise ValueError("Chains must be contiguous A followed by B")
    l1, total = int(boundaries[0]), int(chains.size)
    if np.asarray(features["msa"]).shape[1] != total:
        raise ValueError("MSA width and chain labels disagree")
    index = np.arange(total, dtype=np.int32)
    index[l1:] += 200
    features["residue_index"] = index
    return {
        "L1": l1,
        "L2": total - l1,
        "n_positions": total,
        "last_A_index": int(index[l1 - 1]),
        "first_B_index": int(index[l1]),
        "chain_index_offset": 200,
    }


def _write_frozen(path: Path, content: str) -> None:
    """Refuse to mix changed settings or inputs with an existing prediction run."""
    if path.exists():
        if path.read_text() != content:
            raise ValueError(f"Existing run differs: {path}; use a new output directory")
        return
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(content)
    temporary.replace(path)


def run_model3(args) -> None:
    if not args.input_dir.is_dir():
        raise ValueError("Input must be a directory of prepared paired A3M files")
    inputs = sorted(args.input_dir.glob("*.a3m"))
    if not inputs:
        raise ValueError("No paired A3M inputs found")
    version = importlib.metadata.version("colabfold")
    if version != args.expected_version:
        raise ValueError(f"Expected ColabFold {args.expected_version}, found {version}")
    # This container's upstream loader reads all monomer files before selecting model 3.
    weights = [args.params_dir / "params" / f"params_model_{i}.npz" for i in range(1, 6)]
    missing = [str(path) for path in weights if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing non-PTM monomer parameters: {missing}")

    from colabfold import batch

    queries, is_complex = batch.get_queries(args.input_dir, "length")
    if not is_complex or len(queries) != len(inputs):
        raise ValueError("All inputs must be precomputed paired two-chain MSAs")
    expected, manifest_rows, seen = {}, [], set()
    for name, sequence, alignment, template in queries:
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or name in seen:
            raise ValueError("Pair names must be unique, filename-safe IDs")
        if alignment is None or template is not None:
            raise ValueError("Expected paired A3Ms and no template input")
        text = alignment.read_text() if isinstance(alignment, Path) else alignment[0]
        split = re.fullmatch(r"#(\d+),(\d+)\t1,1", text.splitlines()[0])
        if split is None:
            raise ValueError("Prepared A3M must start with #L1,L2 followed by tab and 1,1")
        lengths = tuple(map(int, split.groups()))
        joined = "".join(sequence)
        if min(lengths) < 1 or len(joined) != sum(lengths):
            raise ValueError("Query sequence length does not match two-chain A3M metadata")
        seen.add(name)
        key = hashlib.sha256(joined.encode()).hexdigest()
        expected.setdefault(key, []).append((name, lengths))
        manifest_rows.append(
            {
                "pair": name,
                "L1": lengths[0],
                "L2": lengths[1],
                "msa_sha256": _sha256(args.input_dir / f"{name}.a3m"),
            }
        )

    audits = []

    def feature_callback(features):
        record = apply_paper_chain_gap(features)
        sequence = features["sequence"][0]
        if isinstance(sequence, bytes):
            sequence = sequence.decode()
        key = hashlib.sha256(str(sequence).encode()).hexdigest()
        names = [
            name
            for name, lengths in expected.get(key, [])
            if lengths == (record["L1"], record["L2"])
        ]
        if not names:
            raise ValueError(
                "Generated features changed the query sequence or introduced linker positions"
            )
        record.update(candidate_pairs=names, query_sha256=key)
        audits.append(record)
        logger.info("Paper chain-index check: %s", record)
        if not args.check_only and args.output_dir.is_dir():
            with (args.output_dir / "af2_paper_features.jsonl").open("a") as handle:
                handle.write(json.dumps(record) + "\n")

    settings = {
        "colabfold_version": version,
        "model_type": "alphafold2",
        "model_order": [3],
        "num_models": 1,
        "use_templates": False,
        "chain_index_offset": 200,
        "num_recycle": args.num_recycle,
        "num_ensemble": 1,
        "num_seeds": 1,
        "random_seed": args.seed,
        "save_all": True,
        "recompile_padding": 0,
        "contact_cutoff": 12.0,
        "contact_bin_rule": "upper_edge_le",
        "protein_pair_score": "max_cross_chain_probability",
        "weights_model3_sha256": _sha256(weights[2]),
    }
    if args.check_only:
        for _, sequence, alignment, _ in queries:
            lines = [alignment.read_text()] if isinstance(alignment, Path) else alignment
            unpaired, paired, unique, cardinality, templates = batch.unserialize_msa(
                lines, sequence
            )
            features, _ = batch.generate_input_feature(
                unique, cardinality, unpaired, paired, templates, True, "alphafold2", max_seq=512
            )
            feature_callback(features)
        print(json.dumps({"settings": settings, "checked_pairs": len(audits)}, indent=2))
        return

    args.output_dir.mkdir(parents=True, exist_ok=True)
    config_path = args.output_dir / "af2_paper_settings.json"
    if not config_path.exists() and list(args.output_dir.glob("*_all_rank_*.pickle")):
        raise ValueError("Untracked prediction outputs already exist; use a new output directory")
    _write_frozen(config_path, json.dumps(settings, indent=2, sort_keys=True) + "\n")
    content = io.StringIO()
    writer = csv.DictWriter(
        content, ["pair", "L1", "L2", "msa_sha256"], delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(manifest_rows)
    _write_frozen(args.output_dir / "af2_paper_inputs.tsv", content.getvalue())
    # With one model, pLDDT file ranking cannot replace the distogram-derived AFIntProb.
    batch.run(
        queries=queries,
        result_dir=args.output_dir,
        is_complex=True,
        model_type="alphafold2",
        num_models=1,
        model_order=[3],
        use_templates=False,
        num_recycles=args.num_recycle,
        num_ensemble=1,
        random_seed=args.seed,
        num_seeds=1,
        num_relax=0,
        rank_by="plddt",
        data_dir=args.params_dir,
        save_all=True,
        feature_dict_callback=feature_callback,
        recycle_early_stop_tolerance=0.0,
        recompile_padding=0,
    )
    completed = set()
    pattern = re.compile(r"^(.+)_all_rank_\d+_alphafold2_model_3_seed_(\d+)\.pickle$")
    for path in args.output_dir.glob("*_all_rank_*.pickle"):
        match = pattern.fullmatch(path.name)
        if match and int(match[2]) == args.seed:
            completed.add(match[1])
    missing_outputs = sorted(seen - completed)
    if missing_outputs:
        raise RuntimeError(
            f"ColabFold did not produce selected model-3 outputs: {missing_outputs}"
        )
    logger.info("ColabFold finished; parse distograms with scripts/parse_af_models.py")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--params-dir",
        type=Path,
        default=Path("/cache/colabfold"),
        help="Data directory containing params/params_model_1.npz through model_5",
    )
    parser.add_argument("--seed", type=int, default=20261020)
    parser.add_argument("--num-recycle", type=int, default=3)
    parser.add_argument("--expected-version", default="1.6.2")
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Validate inputs and index features without model inference",
    )
    args = parser.parse_args()
    if args.num_recycle < 0:
        parser.error("--num-recycle must be nonnegative")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    run_model3(args)


if __name__ == "__main__":
    main()

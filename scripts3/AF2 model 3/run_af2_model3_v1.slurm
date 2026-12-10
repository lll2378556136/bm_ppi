#!/bin/bash -l
#SBATCH --job-name=af2m3
#SBATCH --partition=gpu
#SBATCH --nodelist=node4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/share/home/lll/projects/bm_ppi/data/interim/af2_model3_v1/logs/%x_%j.out
#SBATCH --error=/share/home/lll/projects/bm_ppi/data/interim/af2_model3_v1/logs/%x_%j.err

set -euo pipefail

ROOT=/share/home/lll/projects/bm_ppi
BASE="${ROOT}/data/interim/af2_model3_v1"
EXECUTION="${BASE}/execution_20261127T091849Z"
PYTHON="${ROOT}/.pixi/envs/default/bin/python3"
SIF="${ROOT}/sifs/colabfold_1.6.2-cuda12.sif"
PHASE="${1:?Specify pilot or full}"
export BASE PHASE

case "${PHASE}" in
    pilot)
        INPUT="${BASE}/pilot_msa"
        OUTPUT="${BASE}/pilot_predictions"
        ;;
    full)
        INPUT="${BASE}/paired_msa"
        OUTPUT="${BASE}/predictions"
        test -s "${BASE}/pilot_validation.json"
        "${PYTHON}" -c 'import json,os; from pathlib import Path; p=Path(os.environ["BASE"])/"pilot_validation.json"; assert json.loads(p.read_text())["passed"] is True'
        ;;
    *) echo "Unknown phase: ${PHASE}" >&2; exit 2 ;;
esac

cd "${ROOT}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONUNBUFFERED=1
export APPTAINER_TMPDIR=/tmp
export APPTAINER_CACHEDIR="/tmp/apptainer-cache-${USER}"
export SINGULARITYENV_CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:?GPU allocation is required}"
export SINGULARITYENV_XLA_PYTHON_CLIENT_PREALLOCATE=false
export SINGULARITYENV_OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export SINGULARITYENV_OPENBLAS_NUM_THREADS=1
export SINGULARITYENV_MPLCONFIGDIR="/tmp/af2m3-${SLURM_JOB_ID}/matplotlib"
export PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
unset LD_LIBRARY_PATH

echo "phase=${PHASE} job=${SLURM_JOB_ID} node=${SLURM_JOB_NODELIST}"
date --iso-8601=seconds
nvidia-smi --query-gpu=name,memory.total,memory.used --format=csv
df -h /data/ssd/cache /tmp

"${PYTHON}" - <<'PY'
import hashlib
import json
import os
from pathlib import Path

base = Path(os.environ["BASE"])
selection = json.loads((base / "selection.json").read_text())
for path_key, hash_key in (
    ("source_index", "source_index_sha256"),
    ("source_masked_index", "source_masked_index_sha256"),
):
    digest = hashlib.sha256(Path(selection[path_key]).read_bytes()).hexdigest()
    if digest != selection[hash_key]:
        raise ValueError(f"Source index changed: {selection[path_key]}")
PY

if [[ "${PHASE}" == pilot ]]; then
    "${PYTHON}" "${EXECUTION}/prepare_msa_for_colabfold.py" \
        --input-dir "${BASE}/candidates_a3m" \
        --output-dir "${BASE}/paired_msa" \
        --index-tsv "${BASE}/candidates.tsv" --n-workers 1
    mkdir -p "${BASE}/pilot_msa"
    cp "${BASE}/paired_msa/101736448_101745824.a3m" "${BASE}/pilot_msa/"
fi

missing=0
for model in 1 2 3 4 5; do
    weight="/data/ssd/cache/colabfold/params/params_model_${model}.npz"
    if [[ ! -s "${weight}" ]]; then
        echo "MISSING_NON_PTM_WEIGHT=${weight}" >&2
        missing=1
    else
        ls -lh "${weight}"
    fi
done
if [[ "${missing}" != 0 ]]; then exit 78; fi

CONTAINER=(
    /usr/bin/singularity exec --nv --cleanenv
    --bind "${ROOT}:${ROOT}"
    --bind /data/ssd/cache/colabfold:/cache/colabfold:ro
    "${SIF}"
)
"${CONTAINER[@]}" python -c 'import jax; print("JAX_DEVICES", jax.devices(), flush=True); assert jax.default_backend() == "gpu", "AF2 requires a usable GPU backend"'

PREDICT=(
    python "${EXECUTION}/run_af2_model3.py"
    --input-dir "${INPUT}" --output-dir "${OUTPUT}"
    --params-dir /cache/colabfold --seed 20261020 --num-recycle 3
)
if [[ "${PHASE}" == pilot ]]; then
    "${CONTAINER[@]}" "${PREDICT[@]}" --check-only
fi
"${CONTAINER[@]}" "${PREDICT[@]}"

"${PYTHON}" "${EXECUTION}/parse_af_models.py" \
    --cf-dir "${OUTPUT}" --output-tsv "${BASE}/${PHASE}_afintprob.tsv" \
    --index-tsv "${BASE}/candidates.tsv" \
    --model-type alphafold2 --model-id 3 --n-workers 1 --final

"${PYTHON}" - <<'PY'
import csv
import json
import math
import os
from pathlib import Path

base, phase = Path(os.environ["BASE"]), os.environ["PHASE"]
with (base / "candidates.tsv").open() as handle:
    candidates = {row["pair_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
expected = {"101736448_101745824"} if phase == "pilot" else set(candidates)
output = base / ("pilot_predictions" if phase == "pilot" else "predictions")
with (base / f"{phase}_afintprob.tsv").open() as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
observed = [row["pair"] for row in rows]
errors = []
if set(observed) != expected or len(observed) != len(expected):
    errors.append("Parsed pair set does not match expected input set")
audits = [json.loads(line) for line in (output / "af2_paper_features.jsonl").read_text().splitlines() if line]
for row in rows:
    pair = row["pair"]
    try:
        assert pair in expected and row["status"] == "SUCCESS"
        assert row["model_type"] == "alphafold2" and int(row["model_id"]) == 3
        assert int(row["seed"]) == 20261020 and int(row["linker"]) == 0
        score = float(row["AFIntProb"])
        assert math.isfinite(score) and 0 <= score <= 1
        la, lb = int(candidates[pair]["length_a"]), int(candidates[pair]["length_b"])
        assert (int(row["L1"]), int(row["L2"])) == (la, lb)
        matching = [record for record in audits if pair in record["candidate_pairs"]]
        assert matching
        for record in matching:
            assert (record["L1"], record["L2"], record["n_positions"]) == (la, lb, la + lb)
            assert record["last_A_index"] == la - 1
            assert record["first_B_index"] == la + 200
    except (AssertionError, KeyError, ValueError) as error:
        errors.append(f"{pair}: invalid score, model, status or chain-index audit ({error})")
settings = json.loads((output / "af2_paper_settings.json").read_text())
for key, value in {
    "model_type": "alphafold2", "model_order": [3], "num_models": 1,
    "use_templates": False, "random_seed": 20261020,
    "num_recycle": 3, "chain_index_offset": 200, "save_all": True,
}.items():
    if settings.get(key) != value:
        errors.append(f"Unexpected recorded setting: {key}")
report = {
    "phase": phase, "job_id": os.environ["SLURM_JOB_ID"],
    "expected_pairs": len(expected), "parsed_pairs": len(rows),
    "passed": not errors, "errors": errors,
    "score_table": str(base / f"{phase}_afintprob.tsv"),
}
(base / f"{phase}_validation.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
if errors:
    raise SystemExit("AF2 output validation failed")
PY
date --iso-8601=seconds

#!/usr/bin/env bash
#SBATCH --job-name=exp57_python_pool
#SBATCH --account=rrg-mclark
#SBATCH --nodes=2
#SBATCH --ntasks=2
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=04:00:00
#SBATCH --output=/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57/logs/pool_pilot_%j.out
#SBATCH --error=/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57/logs/pool_pilot_%j.err

set -euo pipefail

ROOT="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models"
EXP="$ROOT/experiments/century/MM/exp57"
DATA="/home/armanhad/projects/rrg-mclark/datasets/nawm/century"

WORKER="$EXP/settings/run_production_pool_worker.sh"

MODE="${1:---preview}"
ALGORITHM="${ALGORITHM:?Set ALGORITHM}"
SCENARIO_CONFIG="${SCENARIO_CONFIG:?Set SCENARIO_CONFIG}"

export ALGORITHM SCENARIO_CONFIG

# ---------------------------------------------------------
# Preview: no model execution, staging or job submission
# ---------------------------------------------------------

if [[ "$MODE" == "--preview" ]]; then
    echo "Checking first and last manifest tasks"

    bash "$WORKER" --preview 0
    bash "$WORKER" --preview 223

    echo "POOL PREVIEW PASS"
    exit 0
fi

# ---------------------------------------------------------
# Stage mode: called once per allocated node
# ---------------------------------------------------------

if [[ "$MODE" == "stage" ]]; then

    : "${SLURM_TMPDIR:?Missing node-local scratch}"

    LOCAL_HOME="$SLURM_TMPDIR/rrg-mclark"
    LOCAL_DATA="$LOCAL_HOME/datasets/nawm/century"
    LOCAL_EXP="$LOCAL_HOME/armanhad/hydro_models/experiments/century/MM/exp57"

    mkdir -p "$LOCAL_EXP/common_inputs"
    mkdir -p "$LOCAL_DATA/domain"
    mkdir -p "$LOCAL_DATA/observations/obs-daily"

    echo "[$(hostname)] Staging common inputs"

    rsync -aL \
        "$EXP/common_inputs/" \
        "$LOCAL_EXP/common_inputs/"

    echo "[$(hostname)] Staging CENTURY basins"

    # Read the basin list from the existing scenario manifest.
    mapfile -t BASINS < <(
        python3 - "$EXP" "$SCENARIO_CONFIG" <<'PY'
import sys
import tomllib
from pathlib import Path

exp = Path(sys.argv[1])
scenario = Path(sys.argv[2])

with scenario.open("rb") as f:
    cfg = tomllib.load(f)

manifest_path = exp / cfg["dataset"]["manifest"]

with manifest_path.open("rb") as f:
    manifest = tomllib.load(f)

basins = manifest["multi_case"]["case_names"]
expected = cfg["dataset"]["expected_basins"]

if len(basins) != expected or len(basins) != len(set(basins)):
    raise SystemExit("Invalid basin manifest")

for basin in basins:
    print(basin)
PY
    )

    if [[ "${#BASINS[@]}" -ne 112 ]]; then
        echo "ERROR: Expected 112 basins"
        exit 1
    fi

    for BASIN in "${BASINS[@]}"; do

        SRC="$DATA/domain/$BASIN"
        DST="$LOCAL_DATA/domain/$BASIN"

        for SUBDIR in \
            summa_inputs \
            summa_forcing \
            summa_state \
            mizuroute_inputs
        do
            mkdir -p "$DST/$SUBDIR"

            rsync -aL \
                "$SRC/$SUBDIR/" \
                "$DST/$SUBDIR/"
        done

        rsync -aL \
            "$DATA/observations/obs-daily/${BASIN}_daily_flow_observations.nc" \
            "$LOCAL_DATA/observations/obs-daily/"
    done

    touch "$LOCAL_EXP/STAGING_COMPLETE"

    echo "[$(hostname)] Staging complete: ${#BASINS[@]} basins"
    exit 0
fi

# ---------------------------------------------------------
# Run mode: Slurm allocation required
# ---------------------------------------------------------

if [[ "$MODE" != "--run" && "$MODE" != "--stage-only" ]]; then
    echo "Usage: $0 --preview|--run"
    exit 2
fi

: "${SLURM_JOB_ID:?Slurm job required}"
: "${SLURM_TMPDIR:?Node-local scratch required}"

source "$ROOT/summa_vpr675_python/load_model_env_fir.sh"

module load scipy-stack/2024b

if [[ "$ALGORITHM" == "cmaes" || "$ALGORITHM" == "sceua" ]]; then
    module load mpi4py/4.0.0
fi

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1

mkdir -p "$EXP/logs"

echo "===================================="
echo "Python pooled calibration"
echo "Job:       $SLURM_JOB_ID"
echo "Nodes:     $SLURM_JOB_NUM_NODES"
echo "Workers:   $SLURM_NTASKS"
echo "Algorithm: $ALGORITHM"
echo "Scenario:  $SCENARIO_CONFIG"
echo "===================================="

# Stage once per node.
srun -N 2 -n 2 --ntasks-per-node=1 \
    bash "$EXP/settings/run_production_pool.sh" stage

echo "Node-local staging completed"

# Stop after staging when requested. No SUMMA simulations.
if [[ "$MODE" == "--stage-only" ]]; then
    srun -N 2 -n 2 --ntasks-per-node=1 bash -c '
        test -f "$SLURM_TMPDIR/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57/STAGING_COMPLETE"
        test -f "$SLURM_TMPDIR/rrg-mclark/datasets/nawm/century/domain/CAN_01AD003/summa_inputs/attributes.nc"
        test -f "$SLURM_TMPDIR/rrg-mclark/datasets/nawm/century/observations/obs-daily/CAN_01AD003_daily_flow_observations.nc"
        echo "STAGING PASS: $(hostname)"
    '
    echo "POOL STAGING TEST: PASS"
    exit 0
fi


# Launch 224 independent workers.
# Each worker receives its manifest index from SLURM_PROCID.
# SUMMA is initialized independently in each worker.
srun --mpi=pmix \
    -N 2 \
    -n 2 \
    --ntasks-per-node=1 \
    --cpus-per-task=1 \
    --kill-on-bad-exit=0 \
    --output="$EXP/logs/pool_${SLURM_JOB_ID}_%t.out" \
    --error="$EXP/logs/pool_${SLURM_JOB_ID}_%t.err" \
    bash -c '
        set -euo pipefail

        export POOL_LOCAL_HOME="$SLURM_TMPDIR/rrg-mclark"
        export POOL_LOCAL_DATA="$POOL_LOCAL_HOME/datasets/nawm/century"

        test -f \
            "$POOL_LOCAL_HOME/armanhad/hydro_models/experiments/century/MM/exp57/STAGING_COMPLETE"

        bash "$1" --run "$SLURM_PROCID"
    ' _ "$WORKER"

echo "Python pool execution finished"
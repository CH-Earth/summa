#!/bin/bash
set -euo pipefail

ROOT="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models"
EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"
CONFIG="$EXP/settings/scenario_CMA6.toml"
RUNNER="$EXP/settings/run_production_array.sh"

MAX_PARALLEL="${MAX_PARALLEL:-4}"

if [[ "${1:---preview}" == "--preview" ]]; then
    echo "=== CMA6: first and last task previews ==="
    ALGORITHM=cmaes SCENARIO_CONFIG="$CONFIG" \
        bash "$RUNNER" --preview 0
    ALGORITHM=cmaes SCENARIO_CONFIG="$CONFIG" \
        bash "$RUNNER" --preview 223
elif [[ "$1" == "--submit" ]]; then
    sbatch \
        --job-name=exp57_CMA6 \
        --array="0-223%${MAX_PARALLEL}" \
        --mem=8G \
        --output="$EXP/logs/CMA6_%A_%a.out" \
        --error="$EXP/logs/CMA6_%A_%a.err" \
        --export="ALL,ALGORITHM=cmaes,SCENARIO_CONFIG=$CONFIG" \
        "$RUNNER" --run
else
    echo "Usage: bash $0 [--preview|--submit]"
    exit 2
fi

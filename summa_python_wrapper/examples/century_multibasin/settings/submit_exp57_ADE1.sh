#!/bin/bash
set -euo pipefail

EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"
CONFIG="$EXP/settings/scenario_ADE1.toml"
RUNNER="$EXP/settings/run_production_array_ADE.sh"
MAX_PARALLEL="${MAX_PARALLEL:-64}"

if [[ "${1:---preview}" == "--preview" ]]; then
    ALGORITHM=shade SCENARIO_CONFIG="$CONFIG" bash "$RUNNER" --preview 0
    ALGORITHM=shade SCENARIO_CONFIG="$CONFIG" bash "$RUNNER" --preview 223
elif [[ "$1" == "--submit" ]]; then
    mkdir -p "$EXP/logs"
    sbatch \
        --job-name=exp57_ADE1 \
        --array="0-223%${MAX_PARALLEL}" \
        --cpus-per-task=1 \
        --mem=8G \
        --time=36:00:00 \
        --output="$EXP/logs/ADE1_%A_%a.out" \
        --error="$EXP/logs/ADE1_%A_%a.err" \
        --export="ALL,ALGORITHM=shade,SCENARIO_CONFIG=$CONFIG" \
        "$RUNNER" --run
else
    echo "Usage: bash $0 [--preview|--submit]"
    exit 2
fi

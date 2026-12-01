#!/bin/bash
set -euo pipefail

EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"
SCENARIO="$EXP/settings/scenario_GA4.toml"
LAUNCHER="$EXP/settings/run_production_array.sh"

sbatch \
  --job-name=exp57_GA4 \
  --array=0-223%64 \
  --export=ALL,SCENARIO_CONFIG="$SCENARIO",ALGORITHM=ga \
  "$LAUNCHER" --run

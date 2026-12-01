#!/bin/bash
set -euo pipefail

EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"

sbatch \
  --job-name=exp57_DE7 \
  --array=0-223%64 \
  --export=ALL,SCENARIO_CONFIG="$EXP/settings/scenario_DE7.toml",ALGORITHM=de \
  "$EXP/settings/run_production_array.sh" --run

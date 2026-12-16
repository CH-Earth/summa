#!/usr/bin/env bash
# Century SUMMA: replay calibration, restart at 1990-09-30 23:00,
# then continue through validation using the SAME physical parameter export.
# Uses existing [multi_case] manifest and original experiment TOML template.
# Runs both run0001/run0002, no best-of-two selection, no Python or R.
#
# Usage:
#   DRY_RUN=1 bash validate_century_manifest.sh exp68 8432087
#   MAX_PARALLEL=4 bash validate_century_manifest.sh exp68 8432087
#
# Output: results/validation/exp68/runs/CAN_.../run0001/{*cal*,*val*,state/}
set -euo pipefail

exp=${1:?Usage: validate_century_manifest.sh expNN CALIBRATION_JOB_ID}
job=${2:?Usage: validate_century_manifest.sh expNN CALIBRATION_JOB_ID}
[[ $exp =~ ^exp[0-9]+$ ]] || { echo "ERROR: invalid experiment: $exp" >&2; exit 2; }
[[ $job =~ ^[0-9]+$ ]] || { echo "ERROR: invalid calibration job ID: $job" >&2; exit 2; }

ROOT=${ROOT:-$HOME/projects/rrg-mclark/calibration/data/century/MM}
DOMAIN_ROOT=${DOMAIN_ROOT:-$HOME/data/century/MM/domain}
RESULTS=${RESULTS:-$HOME/data/century/results}
OUT=${OUT:-$RESULTS/validation/$exp}
EXE=${EXE:-$HOME/models/summa/bin/summa_sundials_mizuroute.exe}
MANIFEST=${MANIFEST:-$ROOT/$exp/settings/manifest.toml}
DRY_RUN=${DRY_RUN:-0}
ONLY_BASIN=${ONLY_BASIN:-}
FORCE=${FORCE:-0}
MAX_PARALLEL=${MAX_PARALLEL:-}

# Cold start in October 1981; score calibration only from 1983-10-01.
CAL_START=${CAL_START:-1981-10-01 00:00}
CAL_END=${CAL_END:-1990-09-30 23:00}
# Resume on the very next hourly timestamp. DO NOT skip 1990-1999.
CONT_START=${CONT_START:-1990-10-01 00:00}
CONT_END=${CONT_END:-2009-09-30 23:00}
# Objective date windows are half-open: start_date <= obs_time < end_date.
# Preserve the original experiment end date by default for score comparability.
# For inclusive September 30 scoring, override SCORE_*_END with October 1.
SCORE_CAL_START=${SCORE_CAL_START:-1983-10-01}
SCORE_CAL_END=${SCORE_CAL_END:-1990-09-30}
SCORE_VAL_START=${SCORE_VAL_START:-2000-01-01}
SCORE_VAL_END=${SCORE_VAL_END:-2009-09-30}

fail() { echo "ERROR: $*" >&2; exit 1; }
[[ -f $MANIFEST ]] || fail "Missing existing manifest: $MANIFEST"
[[ -d $RESULTS/$exp/$job ]] || fail "Missing calibration results: $RESULTS/$exp/$job"
if [[ $DRY_RUN != 1 ]]; then [[ -x $EXE ]] || fail "Missing SUMMA executable: $EXE"; fi
command -v ncdump >/dev/null || fail "ncdump is required for checking parameter and restart NetCDFs"

manifest_value() {
  awk -F= -v k="$1" '
    $0 !~ /^[[:space:]]*#/ && $1 ~ "^[[:space:]]*"k"[[:space:]]*$" {
      x=$2; sub(/#.*/, "", x); gsub(/^[[:space:]"]+|[[:space:]"]+$/, "", x);
      print x; exit
    }' "$MANIFEST"
}
MAX_PARALLEL=${MAX_PARALLEL:-$(manifest_value cases_per_node)}
MAX_PARALLEL=${MAX_PARALLEL:-1}
[[ $MAX_PARALLEL =~ ^[1-9][0-9]*$ ]] || fail 'MAX_PARALLEL must be positive'
(( MAX_PARALLEL <= 256 )) || fail 'Unreasonable MAX_PARALLEL'
manifest_exp=$(manifest_value experiment)
[[ -z $manifest_exp || $manifest_exp == "$exp" ]] || fail "Manifest experiment=$manifest_exp (expected $exp)"
[[ $(manifest_value n_runs) == 2 ]] || fail 'Existing manifest must have n_runs = 2'
template_file=$(manifest_value template_file)
[[ -n $template_file ]] || fail 'Missing template_file in manifest'
template_path=$(manifest_value template_path)
if [[ -n $template_path ]]; then
  if [[ $template_path = /* ]]; then template_dir=$template_path
  else template_dir=$(dirname "$MANIFEST")/$template_path; fi
else
  template_dir=$(dirname "$MANIFEST")
fi
TEMPLATE=$template_dir/$template_file
[[ -f $TEMPLATE ]] || fail "Missing existing template: $TEMPLATE"
grep -Eq '^[[:space:]]*settings_path[[:space:]]*=[[:space:]]*"\{home\}/"' "$TEMPLATE" || \
  fail 'Template must use settings_path = "{home}/" so trial_params can be relative to HOME'

mapfile -t cases < <(awk '
  /^[[:space:]]*case_names[[:space:]]*=/ { inside=1 }
  inside {
    sub(/#.*/, ""); done = index($0, "]") > 0
    while (match($0, /"(CAN|USA)_[A-Za-z0-9]+"/)) {
      print substr($0, RSTART+1, RLENGTH-2)
      $0 = substr($0, RSTART+RLENGTH)
    }
    if (done) exit
  }
' "$MANIFEST")
(( ${#cases[@]} > 0 )) || fail 'No cases found in manifest'
if [[ -n $ONLY_BASIN ]]; then
  [[ $ONLY_BASIN =~ ^(CAN|USA)_[A-Za-z0-9]+$ ]] || fail "Invalid ONLY_BASIN: $ONLY_BASIN"
  found=0
  for basin in "${cases[@]}"; do
    [[ $basin == "$ONLY_BASIN" ]] && found=1
  done
  (( found == 1 )) || fail "ONLY_BASIN is not in the existing manifest: $ONLY_BASIN"
  cases=("$ONLY_BASIN")
fi
mkdir -p "$OUT/configs" "$OUT/runs"

# Exactly one positive-sample physical export is expected for each DDS start.
choose_export() {
  local basin=$1 run=$2 f sample head
  local candidates=() matched=()
  shopt -s nullglob
  candidates=( "$RESULTS/$exp/$job/${basin}_run${run}_sample"*"_trialParams.nc" )
  shopt -u nullglob
  for f in "${candidates[@]}"; do
    sample=${f##*_sample}; sample=${sample%_trialParams.nc}
    [[ $sample =~ ^[1-9][0-9]*$ ]] && matched+=("$f")
  done
  if (( ${#matched[@]} == 0 )); then
    return 3  # missing export: skip and record this run
  fi
  (( ${#matched[@]} == 1 )) || fail "$basin run$run: expected one exported physical parameter file, found ${#matched[@]}"
  f=${matched[0]}
  sample=${f##*_sample}; sample=${sample%_trialParams.nc}
  head=$(ncdump -h "$f") || fail "Cannot read $f"
  grep -Eq ":calibration_sample[[:space:]]*=[[:space:]]*${sample}[[:space:]]*;" <<< "$head" || fail "Wrong sample attr in $f"
  grep -Eq ':parameter_space[[:space:]]*=[[:space:]]*"physical"[[:space:]]*;' <<< "$head" || fail "Not a physical parameter export: $f"
  printf '%s\n' "$f"
}

# One derived TOML per stage. Original template remains untouched.
write_config() {
  local basin=$1 params=$2 cfg=$3 output=$4 state=$5 initial=$6 start=$7 finish=$8
  local score_start=$9 score_end=${10}
  local rel common_rel
  # SUMMA joins trial_params with settings_path ("{home}/" in this template).
  # A relative path works even when exports are on /scratch outside $HOME.
  command -v realpath >/dev/null 2>&1 || fail "realpath is required for resolving parameter paths"
  rel=$(realpath --relative-to="$HOME" "$params") || fail "Cannot resolve parameter path: $params"
  # Experiment-specific inputs live under ROOT, not necessarily $HOME/data/century/MM.
  # Keep settings_path={home}/ for basin inputs while fixing common_inputs references.
  common_rel=$(realpath --relative-to="$HOME" "$ROOT") || fail "Cannot resolve config root: $ROOT"
  awk -v basin="$basin" -v experiment="$exp" -v rel="$rel" -v common_rel="$common_rel" \
      -v output="$output" -v state="$state" -v initial="$initial" \
      -v start="$start" -v finish="$finish" \
      -v score_start="$score_start" -v score_end="$score_end" '
    /^[[:space:]]*\[/ {
      # Retain [calibration] and [[calibration.target]] for objective calculation.
      # Strip only parameter-search and parameter-dependency tables.
      in_calibration = ($0 ~ /^[[:space:]]*\[calibration\][[:space:]]*(#.*)?$/)
      skip = ($0 ~ /^[[:space:]]*\[calibration\.parameters([.\]]|$)/ ||
              $0 ~ /^[[:space:]]*\[calibration\.parameter_ratios([.\]]|$)/ ||
              $0 ~ /^[[:space:]]*\[\[?parameter_dependencies([.\]]|$)/)
    }
    skip { next }
    in_calibration && /^[[:space:]]*start_date[[:space:]]*=/ {
      print "start_date = \"" score_start "\""; u=1; next
    }
    in_calibration && /^[[:space:]]*end_date[[:space:]]*=/ {
      print "end_date = \"" score_end "\""; v=1; next
    }
    /^[[:space:]]*trial_params[[:space:]]*=/ { print "trial_params = \"" rel "\""; p=1; next }
    /^[[:space:]]*start_time[[:space:]]*=/ { print "start_time = \"" start "\""; a=1; next }
    /^[[:space:]]*end_time[[:space:]]*=/ { print "end_time = \"" finish "\""; b=1; next }
    /^[[:space:]]*state_path[[:space:]]*=/ { print "state_path = \"" state "/\""; c=1; next }
    /^[[:space:]]*init_condition[[:space:]]*=/ { print "init_condition = \"" initial "\""; d=1; next }
    /^[[:space:]]*output_path[[:space:]]*=/ { print "output_path = \"" output "/\""; e=1; next }
    /^[[:space:]]*write_timeseries[[:space:]]*=/ { print "write_timeseries = true"; t=1; next }
    {
      gsub(/data\/century\/MM\/\{experiment\}\/common_inputs\//, common_rel "/" experiment "/common_inputs/")
      gsub(/\{experiment\}/,experiment); gsub(/\{case_name\}/,basin); print
    }
    END { if (!(p && a && b && c && d && e && t && u && v)) {
      print "Missing required simulation or calibration date key in existing TOML template" > "/dev/stderr"; exit 2
    } }
  ' "$TEMPLATE" > "$cfg" || { rm -f "$cfg"; fail "Cannot create $cfg"; }
}

# A dedicated state directory prevents SUMMA -r e from writing to shared input folders.
run_pair() {
  local basin=$1 run=$2 params=$3 cal_cfg=$4 val_cfg=$5 rundir=$6
  local state="$rundir/state" cold="$DOMAIN_ROOT/$basin/summa_state/coldState.nc"
  local ncfile restart_files=() restart
  [[ -f $cold ]] || fail "Missing basin cold state: $cold"
  write_config "$basin" "$params" "$cal_cfg" "$rundir" "$state" coldState.nc \
    "$CAL_START" "$CAL_END" "$SCORE_CAL_START" "$SCORE_CAL_END"
  if [[ $DRY_RUN == 1 ]]; then
    echo "DRY_RUN: $basin run$run: $EXE -c $cal_cfg -r e -s _cal --home $HOME"
    echo "         then restart from $CAL_END, run $CONT_START to $CONT_END with -s _val"
    return 0
  fi
  # Create initial-condition link only for a real execution.
  mkdir -p "$state"
  [[ -e $state/coldState.nc ]] || ln -s "$cold" "$state/coldState.nc"

  # Stage 1: 1981 cold start -> end 1990; write restart at final step.
  "$EXE" -c "$cal_cfg" --home "$HOME" -r e -s _cal > "$rundir/calibration.log" 2>&1 || \
    fail "Calibration replay failed: $basin run$run ($rundir/calibration.log)"
  shopt -s nullglob
  restart_files=( "$state/"*_restart_*.nc )
  shopt -u nullglob
  (( ${#restart_files[@]} == 1 )) || fail "Expected one end restart in $state, found ${#restart_files[@]}"
  restart=${restart_files[0]}
  ncdump -h "$restart" >/dev/null || fail "Unreadable restart: $restart"
  # Confirm the restart was written at the intended end of calibration.
  [[ ${restart##*/} == *1990093023* ]] || fail "Unexpected restart timestamp (expected 1990-09-30 23h): $restart"

  # Stage 2: restart at next hourly timestamp and simulate through 2009.
  write_config "$basin" "$params" "$val_cfg" "$rundir" "$state" "${restart##*/}" \
    "$CONT_START" "$CONT_END" "$SCORE_VAL_START" "$SCORE_VAL_END"
  "$EXE" -c "$val_cfg" --home "$HOME" -s _val > "$rundir/validation.log" 2>&1 || \
    fail "Validation continuation failed: $basin run$run ($rundir/validation.log)"
  shopt -s nullglob
  local calib_nc=( "$rundir/"*cal*timestep*.nc "$rundir/"*timestep*cal*.nc )
  local valid_nc=( "$rundir/"*val*timestep*.nc "$rundir/"*timestep*val*.nc )
  shopt -u nullglob
  # Existence check avoids treating SUMMA exit=0 as proof that simulations emitted results.
  (( ${#calib_nc[@]} > 0 && ${#valid_nc[@]} > 0 )) || \
    fail "Missing separate calibration/validation timestep output in $rundir (inspect outputControl and suffix convention)"
  printf '%s\n' "$params" > "$rundir/parameter_source.txt"
  printf '%s\n' "$restart" > "$rundir/calibration_restart.txt"
  printf 'calibration_score=%s..%s\nvalidation_score=%s..%s\n' \
    "$SCORE_CAL_START" "$SCORE_CAL_END" "$SCORE_VAL_START" "$SCORE_VAL_END" > "$rundir/scoring_windows.txt"
  touch "$rundir/replay_complete.txt"
  echo "COMPLETE: $exp $basin run$run" >&2
}

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
basins=() runs=() files=() calcfgs=() valcfgs=() rundirs=()
missing="$OUT/missing_parameter_exports.tsv"
printf 'basin\trun\treason\n' > "$missing"
missing_count=0
for basin in "${cases[@]}"; do
  for run in 0001 0002; do
    if params=$(choose_export "$basin" "$run"); then
      :  # one valid physical export
    else
      rc=$?
      if (( rc == 3 )); then
        printf '%s\t%s\t%s\n' "$basin" "run$run" missing_export >> "$missing"
        echo "SKIP: $basin run$run: no positive-sample physical parameter export" >&2
        missing_count=$((missing_count+1))
        continue
      fi
      fail "Cannot select exported physical parameters: $basin run$run (exit $rc)"
    fi
    rundir="$OUT/runs/$basin/run$run"
    cal_cfg="$OUT/configs/${basin}_run${run}_calibration.toml"
    val_cfg="$OUT/configs/${basin}_run${run}_validation.toml"
    if [[ $DRY_RUN != 1 && $FORCE != 1 && -d $rundir && -n $(ls -A "$rundir" 2>/dev/null) ]]; then
      fail "Output not empty: $rundir (FORCE=1 to deliberately rerun)"
    fi
    mkdir -p "$rundir"
    basins+=("$basin"); runs+=("$run"); files+=("$params")
    calcfgs+=("$cal_cfg"); valcfgs+=("$val_cfg"); rundirs+=("$rundir")
  done
done
(( ${#basins[@]} > 0 )) || fail "No runnable exports; inspect $missing"
printf '%s: %d requested basins, %d runnable run/export pairs, %d missing (see %s)\n' \
  "$exp" "${#cases[@]}" "${#basins[@]}" "$missing_count" "$missing"
printf 'Cold-start simulation: %s -> %s (score [%s, %s))\n' "$CAL_START" "$CAL_END" "$SCORE_CAL_START" "$SCORE_CAL_END"
printf 'Restart continuation: %s -> %s (score [%s, %s))\n' "$CONT_START" "$CONT_END" "$SCORE_VAL_START" "$SCORE_VAL_END"

pids=(); failed=0
for idx in "${!basins[@]}"; do
  ( run_pair "${basins[$idx]}" "${runs[$idx]}" "${files[$idx]}" "${calcfgs[$idx]}" \
      "${valcfgs[$idx]}" "${rundirs[$idx]}" ) &
  pids+=("$!")
  if (( ${#pids[@]} >= MAX_PARALLEL )); then
    for pid in "${pids[@]}"; do if ! wait "$pid"; then failed=1; fi; done
    pids=()
  fi
done
for pid in "${pids[@]}"; do if ! wait "$pid"; then failed=1; fi; done
(( failed == 0 )) || fail 'At least one calibration/validation pair failed; inspect per-basin logs'
echo 'All requested replays completed.'

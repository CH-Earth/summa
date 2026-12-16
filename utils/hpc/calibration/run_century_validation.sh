#!/usr/bin/env bash
#
# Run Century verification simulations across experiments.
#
# For each experiment:
#   1. Find the latest SLURM job directory.
#   2. Run validate_century_manifest.sh.
#   3. Save the validation log.
#   4. Copy successful results to persistent storage.
#   5. Continue to the next experiment on failure.
#
# Run inside an existing SLURM allocation.

set -uo pipefail

cd "$HOME/models/summa" || exit 1

module load netcdf
command -v ncdump >/dev/null || {
    echo "ERROR: ncdump unavailable"
    exit 1
}
command -v rsync >/dev/null || {
    echo "ERROR: rsync unavailable"
    exit 1
}

: "${SLURM_TMPDIR:?Run this script inside a SLURM allocation}"

RESULTS="/scratch/mclark/calibration"
VALIDATION_ROOT="$RESULTS/validation"
LOCAL_ROOT="$SLURM_TMPDIR/century_validation"
MAX_PARALLEL=112

VALIDATOR="utils/hpc/calibration/validate_century_manifest.sh"

# All experiments with known configurations.
EXPERIMENTS=(
    exp50 exp51 exp52 exp53 exp54
    exp55 exp56 exp57 exp58
    exp60 exp61 exp62 exp63 exp64
    exp65 exp66 exp67 exp68
)

mkdir -p "$LOCAL_ROOT" "$VALIDATION_ROOT"

# Find highest-numbered SLURM job directory.
latest_job() {
    local exp="$1"
    local path name
    local -a jobs=()

    for path in "$RESULTS/$exp"/[0-9]*; do
        [[ -d "$path" ]] || continue
        name="${path##*/}"
        [[ "$name" =~ ^[0-9]+$ ]] || continue
        jobs+=("$name")
    done

    ((${#jobs[@]})) || return 1

    printf '%s\n' "${jobs[@]}" | sort -n | tail -n 1
}

SUCCESS=()
FAILED=()
SKIPPED=()

echo "========================================"
echo "Century verification driver"
echo "========================================"
echo "Results:      $RESULTS"
echo "Output:       $VALIDATION_ROOT"
echo "Max parallel: $MAX_PARALLEL"
echo "Experiments:  ${EXPERIMENTS[*]}"
echo "========================================"

for EXP in "${EXPERIMENTS[@]}"; do

    echo
    echo "========================================"
    echo "Processing $EXP"
    echo "========================================"

    if ! JOB=$(latest_job "$EXP"); then
        echo "SKIP: No SLURM job directory for $EXP"
        SKIPPED+=("$EXP")
        continue
    fi

    LOCAL_OUT="$LOCAL_ROOT/${EXP}_full"
    SAVE_OUT="$VALIDATION_ROOT/${EXP}_full"
    LOG="$VALIDATION_ROOT/${EXP}_validation.log"

    echo "Experiment: $EXP"
    echo "Job:        $JOB"
    echo "Local:      $LOCAL_OUT"
    echo "Save:       $SAVE_OUT"

    mkdir -p "$LOCAL_OUT"

    if RESULTS="$RESULTS" \
       OUT="$LOCAL_OUT" \
       MAX_PARALLEL="$MAX_PARALLEL" \
       FORCE=1 \
       bash "$VALIDATOR" "$EXP" "$JOB" \
       2>&1 | tee "$SLURM_TMPDIR/${EXP}_validation.log"; then

        echo "Validation completed for $EXP"

        mkdir -p "$SAVE_OUT"

        if rsync -a "$LOCAL_OUT/" "$SAVE_OUT/"; then
            echo "Results copied successfully."
            SUCCESS+=("$EXP")
        else
            echo "ERROR: rsync failed for $EXP"
            FAILED+=("$EXP")
        fi
    else
        echo "ERROR: Validation failed for $EXP"
        echo "Results were not copied."
        FAILED+=("$EXP")
    fi

    # Preserve logs even when validation fails.
    if [[ -f "$SLURM_TMPDIR/${EXP}_validation.log" ]]; then
        cp "$SLURM_TMPDIR/${EXP}_validation.log" "$LOG"
    fi

done

echo
echo "========================================"
echo "CENTURY VERIFICATION SUMMARY"
echo "========================================"
echo "Successful (${#SUCCESS[@]}): ${SUCCESS[*]:-none}"
echo "Failed     (${#FAILED[@]}): ${FAILED[*]:-none}"
echo "Skipped    (${#SKIPPED[@]}): ${SKIPPED[*]:-none}"
echo "========================================"

if ((${#FAILED[@]} > 0)); then
    exit 1
fi

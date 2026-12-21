#!/bin/bash
# run_batch_v2.sh <session-list-file> [workers]
#
# Stage 2 batch runner. Each line of the list: "<sub> <ses> <mode> [SRCROOT]".
# Runs run_glm_v2.sh on each session, <workers> at a time (default 3).
#   - Skips sessions that already have GLM_V2_DONE.
#   - Every failure is appended to results/failures_v2.txt.
#   - Exit code 3 = disk below 20 GB: creates PAUSED_LOW_DISK and no further
#     sessions start. Not counted as a pipeline failure.
#   - After the first pass, each failed session is re-run ONCE with identical
#     settings; the outcome is appended to failures_v2.txt.

LIST=${1:?usage: run_batch_v2.sh <list> [workers]}
WORKERS=${2:-3}
DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)
R=${RESULTS_DIR:-$SCRIPTS/../results}
SCRIPT=${SCRIPT:-$SCRIPTS/2_glm/run_glm_v2.sh}   # add-backs: SCRIPT=.../run_addback_session.sh
FAIL=$R/failures_v2.txt
PAUSE=$R/PAUSED_LOW_DISK
touch "$FAIL"

run_one() {   # <sub> <ses> <mode> [srcroot] <attempt>
    local sub=$1 ses=$2 mode=$3 src=$4 attempt=$5
    local out=$GLM_DIR/$sub/$ses
    [ -f "$PAUSE" ] && return 0
    [ -f "$out/GLM_V2_DONE" ] && return 0
    mkdir -p "$out"
    echo "START $sub/$ses attempt=$attempt $(date '+%F %T')"
    SRCROOT=${src:-$PREPROC_DIR} "$SCRIPT" "$sub" "$ses" "$mode" > "$out/run_attempt$attempt.log" 2>&1
    local rc=$?
    if [ $rc -eq 0 ]; then
        echo "DONE  $sub/$ses attempt=$attempt $(date '+%F %T')"
    elif [ $rc -eq 3 ]; then
        touch "$PAUSE"
        echo "PAUSED (disk < 20 GB) before $sub/$ses $(date '+%F %T')"
    else
        echo "$(date '+%F %T') FAIL $sub/$ses attempt=$attempt exit=$rc log=$out/run_attempt$attempt.log" | tee -a "$FAIL"
        echo "$sub $ses $mode $src" >> "$R/.retry_queue"
    fi
}
export -f run_one
export SCRIPT FAIL PAUSE R GLM_DIR PREPROC_DIR

: > "$R/.retry_queue"
echo "=== batch start $(date '+%F %T'), list=$LIST, workers=$WORKERS ==="
awk '{print $1, $2, $3, ($4==""?"-":$4)}' "$LIST" | \
  xargs -P "$WORKERS" -L 1 bash -c 'run_one "$0" "$1" "$2" "$( [ "$3" = - ] || echo "$3")" 1'

if [ -s "$R/.retry_queue" ] && [ ! -f "$PAUSE" ]; then
    echo "=== re-running $(wc -l < "$R/.retry_queue" | tr -d ' ') failed session(s) once, identical settings ==="
    cp "$R/.retry_queue" "$R/.retry_now"; : > "$R/.retry_queue"
    while read -r sub ses mode src; do
        run_one "$sub" "$ses" "$mode" "$src" 2
        [ -f $GLM_DIR/$sub/$ses/GLM_V2_DONE ] && \
            echo "$(date '+%F %T') RERUN OK $sub/$ses (attempt 2, identical settings)" >> "$FAIL"
    done < "$R/.retry_now"
    rm -f "$R/.retry_now"
fi
echo "=== batch end $(date '+%F %T'): $(ls $GLM_DIR/sub-*/ses-*/GLM_V2_DONE 2>/dev/null | wc -l | tr -d ' ') sessions with GLM_V2_DONE ==="

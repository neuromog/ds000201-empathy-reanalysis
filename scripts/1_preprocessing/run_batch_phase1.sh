#!/bin/bash
# run_batch_phase1.sh <targets-file>
#
# Runs preprocess_subject_session.sh on every "<sub> <ses>" line in the
# targets file, one at a time (16GB RAM -- concurrent FAST runs OOM'd before).
#   - Resumable: skips any target that already has a PHASE1_DONE sentinel, so
#     an interrupted batch can simply be relaunched.
#   - Failure-tolerant: a failing subject is logged to PHASE1_FAILED and the
#     batch moves on, rather than one bad subject halting ~30 hours of work.
#   - Writes BATCH1_COMPLETE next to the targets file when finished, so the
#     Phase 2 watcher knows no more Phase 1 outputs are coming.

DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)

TARGETS_FILE=$1
if [ ! -f "$TARGETS_FILE" ]; then
    echo "Usage: $0 <targets-file>" >&2
    exit 1
fi
DONE_MARKER="${TARGETS_FILE%.txt}.BATCH1_COMPLETE"
rm -f "$DONE_MARKER"

while read -r SUB SES; do
    [ -z "$SUB" ] && continue
    WORKDIR=$PREPROC_DIR/$SUB/$SES
    if [ -f "$WORKDIR/PHASE1_DONE" ]; then
        echo "########## SKIP $SUB/$SES (already done) ##########"
        continue
    fi
    echo "########## STARTING $SUB/$SES $(date '+%Y-%m-%d %H:%M:%S') ##########"
    "$SCRIPTS/1_preprocessing/preprocess_subject_session.sh" "$SUB" "$SES" < /dev/null
    STATUS=$?
    if [ $STATUS -ne 0 ]; then
        mkdir -p "$WORKDIR"
        echo "exit $STATUS at $(date)" > "$WORKDIR/PHASE1_FAILED"
    fi
    echo "########## DONE $SUB/$SES (exit $STATUS) $(date '+%Y-%m-%d %H:%M:%S') ##########"
done < "$TARGETS_FILE"

touch "$DONE_MARKER"
echo "########## BATCH COMPLETE $(date '+%Y-%m-%d %H:%M:%S') ##########"

#!/bin/bash
# run_addback_session.sh <sub> <ses> [mode-ignored]
#
# One add-back session (plan item 7c): Phase 1 without fieldmap steps, then the
# identical v2 GLM, then disk cleanup:
# func_mni_smooth.nii.gz and hands_mcf.nii.gz are deleted once GLM_V2_DONE
# exists. Both are regenerable exactly from the raw BOLD (mcflirt) and the kept
# transforms. hands_mcf.par, the transforms, bbr_cost_comparison.txt,
# meanfunc_mni.nii.gz and all GLM outputs are kept.
set -euo pipefail
DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)
SUB=${1:?}; SES=${2:?}
OUT=$GLM_DIR/$SUB/$SES

if [ ! -f "$OUT/PHASE1_DONE" ]; then
    "$SCRIPTS/1_preprocessing/preprocess_addback_v2.sh" "$SUB" "$SES"
fi
SRCROOT=$GLM_DIR "$SCRIPTS/2_glm/run_glm_v2.sh" "$SUB" "$SES" reuse

if [ -f "$OUT/GLM_V2_DONE" ]; then
    rm -f "$OUT/func_mni_smooth.nii.gz" "$OUT/hands_mcf.nii.gz"
fi

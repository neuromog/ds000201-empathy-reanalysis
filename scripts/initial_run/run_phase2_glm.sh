#!/bin/bash
# run_phase2_glm.sh <subject-id> <session>
#
# Phase 2: first-level GLM. Runs on the already-preprocessed output of
# preprocess_subject_session.sh ($PREPROC_DIR/<sub>/<ses>/func_mni_smooth.nii.gz).
# Model: Pain and No_Pain (Picture-viewing phase only, see build_evs.py for
# why), each convolved with double-gamma HRF, Rating phase as nuisance,
# motion parameters as confound EVs, 100s high-pass filter.
# Output: cope1.nii.gz (Pain > No_Pain contrast) in glm.feat/stats/

set -e

SUB=$1
SES=$2
if [ -z "$SUB" ] || [ -z "$SES" ]; then
    echo "Usage: $0 <subject-id> <session>" >&2
    exit 1
fi

DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)
DATADIR=$DATA_DIR/$SUB/$SES
WORKDIR=$PREPROC_DIR/$SUB/$SES
FUNC="$WORKDIR/func_mni_smooth.nii.gz"

if [ ! -f "$FUNC" ]; then
    echo "ERROR: $FUNC not found -- run preprocess_subject_session.sh $SUB $SES first." >&2
    exit 1
fi

if [ ! -f "${FSLDIR:-}/etc/flirtsch/bbr.sch" ]; then
    DERIVED_FSLDIR="$(cd "$(dirname "$(command -v flirt)")/../../.." && pwd)"
    [ -f "$DERIVED_FSLDIR/etc/flirtsch/bbr.sch" ] && export FSLDIR="$DERIVED_FSLDIR"
fi

cd "$WORKDIR"
mkdir -p evs

echo "=== $SUB/$SES: building EV timing files ==="
python3 "$SCRIPTS/2_glm/build_evs.py" "$DATADIR/func/${SUB}_${SES}_task-hands_events.tsv" evs

TR=$(python3 -c "import json; print(json.load(open('$DATADIR/func/${SUB}_${SES}_task-hands_bold.json'))['RepetitionTime'])")
NPTS=$(fslval "$FUNC" dim4 | tr -d ' ')

echo "=== $SUB/$SES: TR=$TR NPTS=$NPTS ==="

echo "=== High-pass filtering functional data (100s cutoff, matching design) ==="
# sigma_vol = cutoff_sec / (2 * TR)
HP_SIGMA=$(python3 -c "print(100 / (2 * $TR))")
# Standard FSL/FEAT convention: bptf high-pass filtering centers the data near
# zero (that's what removing low-frequency drift does) -- the temporal mean
# must be added back afterward, or film_gls's brain-mask threshold (calibrated
# to raw intensity levels) rejects nearly every voxel as "background."
fslmaths "$FUNC" -Tmean mean_func.nii.gz
fslmaths "$FUNC" -bptf $HP_SIGMA -1 -add mean_func.nii.gz func_mni_smooth_filt.nii.gz

echo "=== Building design.fsf from template ==="
sed \
  -e "s|%%OUTPUTDIR%%|$WORKDIR/glm|g" \
  -e "s|%%TR%%|$TR|g" \
  -e "s|%%NPTS%%|$NPTS|g" \
  -e "s|%%FUNCFILE%%|$WORKDIR/func_mni_smooth_filt.nii.gz|g" \
  -e "s|%%MOTIONPAR%%|$WORKDIR/hands_mcf.par|g" \
  -e "s|%%EV1_PAIN%%|$WORKDIR/evs/Pain.txt|g" \
  -e "s|%%EV2_NOPAIN%%|$WORKDIR/evs/NoPain.txt|g" \
  -e "s|%%EV3_RATING%%|$WORKDIR/evs/Rating.txt|g" \
  "$SCRIPTS/2_glm/design_template.fsf" > design.fsf

echo "=== Running feat_model (builds design matrix + contrasts) ==="
feat_model design

echo "=== Running film_gls (GLM estimation) ==="
# Brain/background threshold: 10% of mean data intensity (matches FEAT's
# own brain_thresh=10 default) -- computed from the PRE-filter data, since
# high-pass filtering removes the mean/DC component by construction (the
# filtered data's mean is ~0, which would silently zero out the threshold).
MEAN_INTENSITY=$(fslstats func_mni_smooth.nii.gz -M)
THR=$(python3 -c "print($MEAN_INTENSITY * 0.10)")
echo "Mean intensity (pre-filter)=$MEAN_INTENSITY, using --thr=$THR"

# film_gls creates the FINAL path component of --rn itself, and appends '+'
# if that exact name already exists -- so the parent dir must exist, but the
# final "stats" dir must NOT (or output silently lands in "stats+" instead).
rm -rf glm.feat
mkdir -p glm.feat
film_gls --in=func_mni_smooth_filt.nii.gz --pd=design.mat --con=design.con \
    --thr=$THR --rn=glm.feat/stats --sa --ms=5

echo "=== Storage cleanup (added 2026-10-04 after the disk filled; storage only) ==="
# Runs only if everything above succeeded (set -e). Deletes intermediates that
# nothing downstream reads, so each session takes ~0.8 GB instead of ~2 GB.
# cope1/varcope1/zstat/mean_func -- the outputs Phase 3 uses -- are untouched.
# Guard: confirm the contrast map is readable before deleting anything.
fslstats glm.feat/stats/cope1.nii.gz -R > /dev/null
if [ -f func_mni.nii.gz ]; then
    # Keep the temporal mean (all the QC alignment renders need), verify it, then
    # drop the full 4D file.
    fslmaths func_mni.nii.gz -Tmean meanfunc_mni.nii.gz
    fslstats meanfunc_mni.nii.gz -R > /dev/null
    rm -f func_mni.nii.gz
fi
rm -f func_mni_smooth_filt.nii.gz glm.feat/stats/res4d.nii.gz

echo ""
echo "=== DONE: $SUB/$SES Phase 2 GLM ==="
echo "Pain > No_Pain contrast: $WORKDIR/glm.feat/stats/cope1.nii.gz"
ls -la glm.feat/stats/ 2>&1

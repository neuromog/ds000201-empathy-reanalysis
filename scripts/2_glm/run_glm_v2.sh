#!/bin/bash
# run_glm_v2.sh <subject-id> <session> <regen|reuse> [--compare]
#
# v2 first-level GLM (docs/analysis_plan_v2.md, items 2-4 and Addendum A2).
# Differences from initial_run/run_phase2_glm.sh, and nothing else:
#   Fix 1: the 6 mcflirt motion parameters are added as confound EVs, the same
#          way FEAT does it with motionevs=1 (featlib.tcl 5540-5551, 5609-5626:
#          .par copied unchanged to confoundevs.txt, then
#          `feat_model design confoundevs.txt`).
#   Fix 2: FEAT-style grand-mean scaling (x 10000 / median in-mask intensity of
#          the whole 4D file; featlib.tcl 5384-5419), applied after smoothing and
#          before high-pass filtering. The scale factor is saved so ROI values
#          can be returned to the original unscaled cope units (Addendum A4).
#
# Input 4D data (Addendum A6):
#   regen : re-resample hands_mcf.nii.gz to MNI with the existing func_to_MNI.mat
#           and re-smooth, exactly as 1_preprocessing/preprocess_subject_session.sh step 9-10.
#   reuse : read the existing func_mni_smooth.nii.gz (read-only).
#   --compare (regen only): report max |regenerated - existing| before cleanup.
#
# Reads from $SRCROOT (default $PREPROC_DIR) and $DATA_DIR -- never writes
# there. Writes only to $GLM_DIR/<sub>/<ses>/. Deletes only the 4D
# intermediates this script itself created there.

set -euo pipefail
FSLDIR=${FSLDIR:-$HOME/fsl}
export PATH=$FSLDIR/share/fsl/bin:$PATH FSLDIR FSLOUTPUTTYPE=NIFTI_GZ
DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)

SUB=${1:?usage: run_glm_v2.sh <sub> <ses> <regen|reuse> [--compare]}
SES=${2:?usage}
MODE=${3:?usage}
COMPARE=${4:-}
SRCROOT=${SRCROOT:-$PREPROC_DIR}

DATADIR=$DATA_DIR/$SUB/$SES
SRC=$SRCROOT/$SUB/$SES
OUT=$GLM_DIR/$SUB/$SES
MNI_BRAIN=$FSLDIR/data/standard/MNI152_T1_2mm_brain.nii.gz
MASK=$FSLDIR/data/standard/MNI152_T1_2mm_brain_mask.nii.gz

# Safety: never write inside $PREPROC_DIR. (For the add-back sessions,
# SRCROOT=$GLM_DIR: Phase 1 output and the GLM share one directory.)
case "$OUT" in "$PREPROC_DIR"*) echo "ERROR: output inside $PREPROC_DIR" >&2; exit 1;; esac

FREE_GB=$(df -k ~ | awk 'NR==2{print int($4/1048576)}')
if [ "$FREE_GB" -lt 20 ]; then
    echo "PAUSE: only ${FREE_GB} GB free (< 20 GB). Not starting $SUB/$SES." >&2
    exit 3
fi

mkdir -p "$OUT"
cd "$OUT"
LOG=$OUT/timing.txt
: > "$LOG"
T0=$(date +%s)
step() { echo "$1 $(( $(date +%s) - T0 ))s" >> "$LOG"; echo "=== [$(( $(date +%s) - T0 ))s] $1"; }

if [ "$MODE" = regen ]; then
    step "start_regen"
    applywarp -i "$SRC/hands_mcf.nii.gz" -r "$MNI_BRAIN" -o func_mni.nii.gz \
          --premat="$SRC/func_to_MNI.mat" --interp=spline
    step "applywarp_done"
    fslmaths func_mni.nii.gz -kernel gauss 2.1233 -fmean func_mni_smooth.nii.gz
    step "smooth_done"
    INPUT=$OUT/func_mni_smooth.nii.gz
    if [ "$COMPARE" = --compare ]; then
        fslmaths "$INPUT" -sub "$SRC/func_mni_smooth.nii.gz" -abs absdiff_vs_original.nii.gz
        echo "absdiff_min_max $(fslstats absdiff_vs_original.nii.gz -R)" > compare_vs_original.txt
        echo "absdiff_mean_in_mask $(fslstats absdiff_vs_original.nii.gz -k "$MASK" -m)" >> compare_vs_original.txt
        echo "original_min_max $(fslstats "$SRC/func_mni_smooth.nii.gz" -R)" >> compare_vs_original.txt
        echo "datatype_regen $(fslval "$INPUT" datatype) original $(fslval "$SRC/func_mni_smooth.nii.gz" datatype)" >> compare_vs_original.txt
        rm -f absdiff_vs_original.nii.gz
        step "compare_done"
    fi
elif [ "$MODE" = reuse ]; then
    step "start_reuse"
    INPUT=$SRC/func_mni_smooth.nii.gz
else
    echo "ERROR: mode must be regen or reuse" >&2; exit 1
fi

# --- Fix 2: grand-mean scaling (FEAT style) ---
MEDIAN=$(fslstats "$INPUT" -k "$MASK" -p 50 | tr -d ' ')
SCALE=$(python3 -c "print(10000.0 / $MEDIAN)")
printf "median_in_mask %s\nscale_factor %s\n" "$MEDIAN" "$SCALE" > scale_factor.txt
fslmaths "$INPUT" -mul "$SCALE" func_scaled.nii.gz
step "scale_done"

# --- High-pass, identical to initial_run/run_phase2_glm.sh (mean added back after bptf) ---
TR=$(python3 -c "import json; print(json.load(open('$DATADIR/func/${SUB}_${SES}_task-hands_bold.json'))['RepetitionTime'])")
NPTS=$(fslval func_scaled.nii.gz dim4 | tr -d ' ')
HP_SIGMA=$(python3 -c "print(100 / (2 * $TR))")
fslmaths func_scaled.nii.gz -Tmean mean_func.nii.gz      # PSC denominator (Addendum A2)
fslmaths func_scaled.nii.gz -bptf $HP_SIGMA -1 -add mean_func.nii.gz func_filt.nii.gz
step "highpass_done"

# --- EVs and design, identical to initial_run/run_phase2_glm.sh ---
mkdir -p evs
python3 "$SCRIPTS/2_glm/build_evs.py" "$DATADIR/func/${SUB}_${SES}_task-hands_events.tsv" evs > evs/build_evs_stdout.txt
sed \
  -e "s|%%OUTPUTDIR%%|$OUT/glm|g" \
  -e "s|%%TR%%|$TR|g" \
  -e "s|%%NPTS%%|$NPTS|g" \
  -e "s|%%FUNCFILE%%|$OUT/func_filt.nii.gz|g" \
  -e "s|%%MOTIONPAR%%|$SRC/hands_mcf.par|g" \
  -e "s|%%EV1_PAIN%%|$OUT/evs/Pain.txt|g" \
  -e "s|%%EV2_NOPAIN%%|$OUT/evs/NoPain.txt|g" \
  -e "s|%%EV3_RATING%%|$OUT/evs/Rating.txt|g" \
  "$SCRIPTS/2_glm/design_template.fsf" > design.fsf

# --- Fix 1: motion confounds, as FEAT does with motionevs=1 ---
cp "$SRC/hands_mcf.par" confoundevs.txt
feat_model design confoundevs.txt > feat_model_stdout.txt 2>&1
step "feat_model_done"

# --- film_gls, identical flags; threshold = 10% of mean pre-filter intensity ---
MEAN_INTENSITY=$(fslstats func_scaled.nii.gz -M)
THR=$(python3 -c "print($MEAN_INTENSITY * 0.10)")
echo "film_thr $THR" >> scale_factor.txt
rm -rf glm.feat
mkdir -p glm.feat
film_gls --in=func_filt.nii.gz --pd=design.mat --con=design.con \
    --thr=$THR --rn=glm.feat/stats --sa --ms=5 > film_gls_stdout.txt 2>&1
step "film_gls_done"

# --- Cleanup: only 4D intermediates this script created, after cope1 verified ---
fslstats glm.feat/stats/cope1.nii.gz -R > /dev/null
du -sk "$OUT" | awk '{print "peak_kb_before_cleanup", $1}' >> "$LOG"
rm -f func_mni.nii.gz func_scaled.nii.gz func_filt.nii.gz glm.feat/stats/res4d.nii.gz
# threshac1 = film_gls autocorrelation estimates; nothing downstream reads it
# (deleted to save disk space).
rm -f glm.feat/stats/threshac1.nii.gz
[ "$MODE" = regen ] && rm -f func_mni_smooth.nii.gz
du -sk "$OUT" | awk '{print "kept_kb_after_cleanup", $1}' >> "$LOG"
step "DONE"
touch GLM_V2_DONE

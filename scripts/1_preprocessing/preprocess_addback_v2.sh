#!/bin/bash
# preprocess_addback_v2.sh <subject-id> <session>
#
# Phase 1 for the 9 add-back subjects (docs/analysis_plan_v2.md item 7c): sessions
# with no usable fieldmap. This is preprocess_subject_session.sh with every
# fieldmap-dependent line removed and NOTHING else changed:
#   removed: JSON echo-time/dwell/unwarpdir read (fieldmap JSONs absent),
#            magnitude BET + erosion, both prelude unwraps, fieldmap calc,
#            fugue unwarp of the mean, the CORRECTED init/BBR/cost lines,
#            winner selection, and the full-4D fugue branch.
#   kept, same options and order: T1w BET (-f 0.5 -R), mcflirt (-meanvol -plots),
#            6-DOF flirt init, FAST (-t 1 -n 3) + WM threshold 0.5, BBR
#            (bbr.sch), BBR cost (measurecost1.sch), 12-DOF T1->MNI flirt,
#            convert_xfm concat, applywarp --premat --interp=spline,
#            5 mm FWHM smoothing (sigma 2.1233).
# The uncorrected registration is therefore always used, as it was in 142/142
# original sessions ("no distortion correction", plan item 4).
#
# Writes only to $GLM_DIR/<sub>/<ses>/. func_mni.nii.gz is replaced by its
# temporal mean (meanfunc_mni.nii.gz, for the visual registration QC render)
# as soon as smoothing is done, as the original Phase 2 cleanup did.

set -eu   # no pipefail: matches the original script; the `flirt | head -1` cost line
          # would otherwise abort on SIGPIPE (exit 141), found in the sub-9017 test
FSLDIR=${FSLDIR:-$HOME/fsl}
export PATH=$FSLDIR/share/fsl/bin:$PATH FSLDIR FSLOUTPUTTYPE=NIFTI_GZ
DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)

SUB=${1:?usage: preprocess_addback_v2.sh <sub> <ses>}
SES=${2:?usage}
DATADIR=$DATA_DIR/$SUB/$SES
WORKDIR=$GLM_DIR/$SUB/$SES
MNI_BRAIN="$FSLDIR/data/standard/MNI152_T1_2mm_brain.nii.gz"

FREE_GB=$(df -k ~ | awk 'NR==2{print int($4/1048576)}')
if [ "$FREE_GB" -lt 20 ]; then
    echo "PAUSE: only ${FREE_GB} GB free (< 20 GB). Not starting $SUB/$SES." >&2
    exit 3
fi

mkdir -p "$WORKDIR"
cd "$WORKDIR"
T0=$(date +%s)

echo "=== $SUB/$SES: add-back Phase 1 (no fieldmap steps) ==="
bet "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" T1w_brain.nii.gz -f 0.5 -R

mcflirt -in "$DATADIR/func/${SUB}_${SES}_task-hands_bold.nii.gz" -out hands_mcf -meanvol -plots

flirt -in hands_mcf_mean_reg.nii.gz -ref T1w_brain.nii.gz -dof 6 -omat func2highres_UNCORRECTED_init.mat

fast -t 1 -n 3 -o fast_T1 T1w_brain.nii.gz
fslmaths fast_T1_pve_2.nii.gz -thr 0.5 -bin wmseg.nii.gz

flirt -in hands_mcf_mean_reg.nii.gz -ref "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" \
      -dof 6 -cost bbr -wmseg wmseg.nii.gz -init func2highres_UNCORRECTED_init.mat \
      -omat func2highres_UNCORRECTED_bbr.mat -schedule "$FSLDIR/etc/flirtsch/bbr.sch" > /dev/null

UNCORR_COST=$(flirt -in hands_mcf_mean_reg.nii.gz -ref "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" \
      -cost bbr -wmseg wmseg.nii.gz -init func2highres_UNCORRECTED_bbr.mat \
      -schedule "$FSLDIR/etc/flirtsch/measurecost1.sch" | head -1 | awk '{print $1}')
echo "BBR cost: uncorrected=$UNCORR_COST corrected=NA winner=UNCORRECTED (no fieldmap)" | tee bbr_cost_comparison.txt
cp func2highres_UNCORRECTED_bbr.mat func2highres_FINAL.mat

flirt -in T1w_brain.nii.gz -ref "$MNI_BRAIN" -omat T1_to_MNI_affine.mat -dof 12
convert_xfm -omat func_to_MNI.mat -concat T1_to_MNI_affine.mat func2highres_FINAL.mat
applywarp -i hands_mcf.nii.gz -r "$MNI_BRAIN" -o func_mni.nii.gz \
      --premat=func_to_MNI.mat --interp=spline

fslmaths func_mni.nii.gz -kernel gauss 2.1233 -fmean func_mni_smooth.nii.gz

# Disk: keep only the temporal mean of the unsmoothed MNI data (QC renders need it).
fslmaths func_mni.nii.gz -Tmean meanfunc_mni.nii.gz
fslstats meanfunc_mni.nii.gz -R > /dev/null
rm -f func_mni.nii.gz

echo "phase1_seconds $(( $(date +%s) - T0 ))" > phase1_timing.txt
echo "=== DONE: $SUB/$SES add-back Phase 1, BBR cost $UNCORR_COST ==="
touch PHASE1_DONE

#!/bin/bash
# preprocess_subject_session.sh <subject-id> <session, e.g. ses-1 or ses-2>
#
# Full Phase 1 preprocessing pipeline
# for one subject/session:
#   1-5.  Fieldmap prep (BET, prelude unwrap, fieldmap calc)
#   6-7.  Motion correction (mcflirt) + fieldmap unwarp (fugue)
#   8.    FAST + BBR registration, both corrected and uncorrected, auto-select
#         winner by BBR cost (per the sub-9048 investigation: on this dataset,
#         uncorrected has won 6/6 subjects tested so far -- verify per subject
#         rather than assuming, in case some subject bucks the pattern)
#   9.    Apply winning transform to the FULL 4D series (not just mean volume),
#         register T1->MNI152 (affine only), combine both transforms into ONE
#         resampling step
#   10.   Spatial smoothing, 5mm FWHM
#   11.   Preserve motion parameters (mcflirt .par file) for GLM nuisance regressors
#
# Output (in $WORKDIR): func_mni_smooth.nii.gz -- ready for Phase 2 GLM.

set -e
DATA_DIR=${DATA_DIR:-$HOME/ds000201-full}
PREPROC_DIR=${PREPROC_DIR:-$HOME/preproc-final}
GLM_DIR=${GLM_DIR:-$HOME/preproc-v2}
SCRIPTS=$(cd "$(dirname "$0")/.." && pwd)

SUB=$1
SES=$2
if [ -z "$SUB" ] || [ -z "$SES" ]; then
    echo "Usage: $0 <subject-id, e.g. sub-9001> <session, e.g. ses-1>" >&2
    exit 1
fi

DATADIR=$DATA_DIR/$SUB/$SES
WORKDIR=$PREPROC_DIR/$SUB/$SES
mkdir -p "$WORKDIR"
cd "$WORKDIR"

if [ ! -f "${FSLDIR:-}/etc/flirtsch/bbr.sch" ]; then
    DERIVED_FSLDIR="$(cd "$(dirname "$(command -v flirt)")/../../.." && pwd)"
    if [ -f "$DERIVED_FSLDIR/etc/flirtsch/bbr.sch" ]; then
        export FSLDIR="$DERIVED_FSLDIR"
    else
        echo "ERROR: could not locate FSL's etc/flirtsch/bbr.sch." >&2
        exit 1
    fi
fi
MNI_BRAIN="$FSLDIR/data/standard/MNI152_T1_2mm_brain.nii.gz"

read TE1 TE2 DWELL PEDIR <<EOF
$(python3 -c "
import json
p1 = json.load(open('$DATADIR/fmap/${SUB}_${SES}_phase1.json'))
p2 = json.load(open('$DATADIR/fmap/${SUB}_${SES}_phase2.json'))
func = json.load(open('$DATADIR/func/${SUB}_${SES}_task-hands_bold.json'))
print(p1['EchoTime']*1000, p2['EchoTime']*1000, func['EffectiveEchoSpacing'], func['PhaseEncodingDirection'])
")
EOF
case "$PEDIR" in
    i)  UNWARPDIR=x ;;  i-) UNWARPDIR=x- ;;
    j)  UNWARPDIR=y ;;  j-) UNWARPDIR=y- ;;
    k)  UNWARPDIR=z ;;  k-) UNWARPDIR=z- ;;
    *) echo "ERROR: unrecognized PhaseEncodingDirection '$PEDIR'" >&2; exit 1 ;;
esac
DELTATE=$(python3 -c "print($TE2 - $TE1)")

echo "=== $SUB/$SES: TE1=${TE1}ms TE2=${TE2}ms dwell=${DWELL}s unwarpdir=${UNWARPDIR} ==="

echo "--- Steps 1-5: fieldmap prep ---"
bet "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" T1w_brain.nii.gz -f 0.5 -R
bet "$DATADIR/fmap/${SUB}_${SES}_magnitude1.nii.gz" magnitude1_brain.nii.gz -f 0.6 -R -m
fslmaths magnitude1_brain.nii.gz -ero magnitude1_brain_ero.nii.gz
prelude -a magnitude1_brain_ero.nii.gz -p "$DATADIR/fmap/${SUB}_${SES}_phase1.nii.gz" -o phase1_unwrapped.nii.gz
prelude -a magnitude1_brain_ero.nii.gz -p "$DATADIR/fmap/${SUB}_${SES}_phase2.nii.gz" -o phase2_unwrapped.nii.gz
fslmaths phase2_unwrapped.nii.gz -sub phase1_unwrapped.nii.gz -mul 1000 -div "$DELTATE" fieldmap_rads.nii.gz -odt float

echo "--- Steps 6-7: motion correction + unwarp ---"
mcflirt -in "$DATADIR/func/${SUB}_${SES}_task-hands_bold.nii.gz" -out hands_mcf -meanvol -plots
fugue --in=hands_mcf_mean_reg.nii.gz --dwell=$DWELL --loadfmap=fieldmap_rads.nii.gz --unwarpdir=$UNWARPDIR -u hands_mean_unwarped.nii.gz

echo "--- Step 8: BBR registration, both versions, auto-select winner ---"
flirt -in hands_mcf_mean_reg.nii.gz -ref T1w_brain.nii.gz -dof 6 -omat func2highres_UNCORRECTED_init.mat
flirt -in hands_mean_unwarped.nii.gz -ref T1w_brain.nii.gz -dof 6 -omat func2highres_CORRECTED_init.mat

fast -t 1 -n 3 -o fast_T1 T1w_brain.nii.gz
fslmaths fast_T1_pve_2.nii.gz -thr 0.5 -bin wmseg.nii.gz

flirt -in hands_mcf_mean_reg.nii.gz -ref "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" \
      -dof 6 -cost bbr -wmseg wmseg.nii.gz -init func2highres_UNCORRECTED_init.mat \
      -omat func2highres_UNCORRECTED_bbr.mat -schedule "$FSLDIR/etc/flirtsch/bbr.sch" > /dev/null
flirt -in hands_mean_unwarped.nii.gz -ref "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" \
      -dof 6 -cost bbr -wmseg wmseg.nii.gz -init func2highres_CORRECTED_init.mat \
      -omat func2highres_CORRECTED_bbr.mat -schedule "$FSLDIR/etc/flirtsch/bbr.sch" > /dev/null

UNCORR_COST=$(flirt -in hands_mcf_mean_reg.nii.gz -ref "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" \
      -cost bbr -wmseg wmseg.nii.gz -init func2highres_UNCORRECTED_bbr.mat \
      -schedule "$FSLDIR/etc/flirtsch/measurecost1.sch" | head -1 | awk '{print $1}')
CORR_COST=$(flirt -in hands_mean_unwarped.nii.gz -ref "$DATADIR/anat/${SUB}_${SES}_T1w.nii.gz" \
      -cost bbr -wmseg wmseg.nii.gz -init func2highres_CORRECTED_bbr.mat \
      -schedule "$FSLDIR/etc/flirtsch/measurecost1.sch" | head -1 | awk '{print $1}')
WINNER=$(awk -v u="$UNCORR_COST" -v c="$CORR_COST" 'BEGIN{print (c<u)?"CORRECTED":"UNCORRECTED"}')
echo "BBR cost: uncorrected=$UNCORR_COST corrected=$CORR_COST winner=$WINNER" | tee bbr_cost_comparison.txt

if [ "$WINNER" = "CORRECTED" ]; then
    echo "NOTE: CORRECTED won for $SUB/$SES -- this bucks the 6/6 pattern seen so far. Flagging for manual review." | tee -a bbr_cost_comparison.txt
    # The CORRECTED registration matrix was fit against the fieldmap-unwarped MEAN
    # volume's geometry -- applying it to the still-distorted full 4D series would
    # be silently wrong. Unwarp all volumes (not just the mean) before resampling.
    echo "--- Unwarping FULL 4D series (winner=CORRECTED) ---"
    fugue --in=hands_mcf.nii.gz --dwell=$DWELL --loadfmap=fieldmap_rads.nii.gz --unwarpdir=$UNWARPDIR -u hands_mcf_unwarped.nii.gz
    FUNC_4D_SOURCE=hands_mcf_unwarped.nii.gz
else
    FUNC_4D_SOURCE=hands_mcf.nii.gz
fi
cp "func2highres_${WINNER}_bbr.mat" func2highres_FINAL.mat

echo "--- Step 9: apply FINAL transform to FULL 4D data + T1->MNI, combined in one resample ---"
flirt -in T1w_brain.nii.gz -ref "$MNI_BRAIN" -omat T1_to_MNI_affine.mat -dof 12

# Combine func->T1 and T1->MNI into a single matrix so the whole 4D series is
# resampled exactly ONCE (avoids the extra interpolation blur of resampling twice).
convert_xfm -omat func_to_MNI.mat -concat T1_to_MNI_affine.mat func2highres_FINAL.mat

# applywarp (not flirt -applyxfm) -- this is FSL's documented tool for resampling
# 4D data; flirt -applyxfm's 4D behavior isn't documented/guaranteed. --premat alone
# (no -w) applies a pure affine transform, consistent with the affine-only decision.
applywarp -i "$FUNC_4D_SOURCE" -r "$MNI_BRAIN" -o func_mni.nii.gz \
      --premat=func_to_MNI.mat --interp=spline

echo "--- Step 10: spatial smoothing, 5mm FWHM ---"
# FWHM -> sigma: FWHM / 2.3548
fslmaths func_mni.nii.gz -kernel gauss 2.1233 -fmean func_mni_smooth.nii.gz

echo "--- Step 11: motion parameters preserved for GLM nuisance regressors ---"
ls -la hands_mcf.par 2>&1

echo ""
echo "=== DONE: $SUB/$SES ==="
echo "Final output: $WORKDIR/func_mni_smooth.nii.gz"
echo "Motion regressors: $WORKDIR/hands_mcf.par"
echo "Winner: $WINNER (uncorrected=$UNCORR_COST corrected=$CORR_COST)"

# Completion sentinel -- written LAST, after everything else has finished and
# been flushed to disk. Downstream automation (Phase 2 watcher) must check for
# THIS, not just func_mni_smooth.nii.gz's existence -- that file can appear in
# a directory listing before fslmaths has finished writing its contents,
# which caused a real "short read, file may be truncated" crash in Phase 2
# when it read a still-being-written file.
touch "$WORKDIR/PHASE1_DONE"

#!/bin/bash
# build_rois.sh -- builds the Phase 3 ROI masks in MNI152 2mm space.
#
# Source: Harvard-Oxford cortical atlas, maxprob-thr25, 2mm.
# Label values = XML index + 1 (verified: MNI (36,18,2) -> 2 = Insular Cortex).
#
# Anatomical y-cuts (MNI mm). Grid: y_mm = 2*y_vox - 126, so 0 mm = voxel 63,
# 30 mm = voxel 78. Both cuts verified by scanning y in MNI mm through the
# region: the mask switches on/off exactly at the intended boundary, and only
# where the raw atlas label is present.
#   ant_insula : Insular Cortex (2), y >= 0 mm
#   amcc       : Cingulate Gyrus anterior division (29), 0 <= y <= 30 mm
#                (approximates Vogt's aMCC: cingulate cortex anterior to the
#                vertical plane through the anterior commissure, posterior
#                to pregenual ACC)
#   combined   : union -- the single primary H1 ROI

set -e
export FSLOUTPUTTYPE=NIFTI_GZ
ATLAS=$FSLDIR/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz
OUT=${ROI_DIR:-$(cd "$(dirname "$0")/../.." && pwd)/rois}
mkdir -p "$OUT" && cd "$OUT"

fslmaths "$ATLAS" -thr 2  -uthr 2  -bin label_2.nii.gz
fslmaths "$ATLAS" -thr 29 -uthr 29 -bin label_29.nii.gz

# fslmaths -roi: xmin xsize ymin ysize zmin zsize tmin tsize (zeroes outside)
fslmaths label_2.nii.gz  -roi 0 91 63 46 0 91 0 1 ant_insula.nii.gz
fslmaths label_29.nii.gz -roi 0 91 63 16 0 91 0 1 amcc_cing.nii.gz
fslmaths ant_insula.nii.gz -add amcc_cing.nii.gz -bin combined_ai_amcc.nii.gz

for m in ant_insula amcc_cing combined_ai_amcc; do
    echo "$m: $(fslstats $m.nii.gz -V | awk '{print $1}') voxels, centroid (mm) $(fslstats $m.nii.gz -c)"
done

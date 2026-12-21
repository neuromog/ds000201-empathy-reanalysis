#!/usr/bin/env python3
"""run_phase3_roi.py

Phase 3: ROI extraction. For every subject/session that has a Phase 2 result
($PREPROC_DIR/<sub>/<ses>/glm.feat/stats/cope1.nii.gz), extracts the mean
Pain > No_Pain COPE within each ROI, plus QC metrics. Re-runnable: always
recomputes every available subject/session, so just run it again after more
of the batch finishes.

ROIs (all in MNI152 2mm space, built by build_rois.sh, from the Harvard-Oxford
cortical maxprob-thr25 atlas; boundaries verified by scanning y in MNI mm):
  ant_insula : Insular Cortex (label 2), y >= 0 mm
  amcc       : Cingulate Gyrus, anterior division (label 29), 0 <= y <= 30 mm
  combined   : union of the two -- ONE value per subject/session, so H1 stays
               a single pre-registered test rather than two

QC columns:
  coverage     : fraction of ROI voxels that film_gls actually fit
                 (varcope > 0). NOTE: film_gls's mask is liberal (10% of mean
                 intensity), so this alone will NOT catch signal dropout.
  signal_ratio : mean raw EPI intensity in the ROI / mean in the MNI brain
                 mask. The real dropout check -- anterior insula sits next to
                 orbitofrontal susceptibility artifacts, and fieldmap
                 correction is not being applied on this dataset.

Output: results/phase3_roi_values.csv (one row per sub x ses x roi)

Every FSL call goes through subprocess with a list of arguments, never a shell
string -- avoids the zsh word-splitting bug that silently broke coordinate
arguments twice during development.
"""
import csv
import glob
import os
import subprocess

HOME = os.path.expanduser("~")
FSLDIR = os.environ.get("FSLDIR", f"{HOME}/fsl")
FSLBIN = f"{FSLDIR}/share/fsl/bin"
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
ROI_DIR = os.environ.get("ROI_DIR", f"{REPO}/rois")
OUT_CSV = f"{RES}/phase3_roi_values.csv"
PF = os.environ.get("PREPROC_DIR", f"{HOME}/preproc-final")
BRAIN_MASK = f"{FSLDIR}/data/standard/MNI152_T1_2mm_brain_mask.nii.gz"

ROIS = {
    "ant_insula": f"{ROI_DIR}/ant_insula.nii.gz",
    "amcc": f"{ROI_DIR}/amcc_cing.nii.gz",
    "combined": f"{ROI_DIR}/combined_ai_amcc.nii.gz",
}

env = dict(os.environ, FSLDIR=FSLDIR, FSLOUTPUTTYPE="NIFTI_GZ",
           PATH=f"{FSLBIN}:{os.environ.get('PATH', '')}")


def fsl(*args):
    return subprocess.run(list(args), capture_output=True, text=True,
                          check=True, env=env).stdout.split()


def stat_in_mask(image, mask, flag):
    """fslstats <image> -k <mask> <flag> -> float"""
    return float(fsl("fslstats", image, "-k", mask, flag)[0])


def nvox(mask):
    return int(fsl("fslstats", mask, "-V")[0])


for path in ROIS.values():
    if not os.path.exists(path):
        raise SystemExit(f"Missing ROI mask {path} -- run build_rois.sh first.")

rows = []
copes = sorted(glob.glob(f"{PF}/sub-*/ses-*/glm.feat/stats/cope1.nii.gz"))
for cope in copes:
    stats_dir = os.path.dirname(cope)
    sesdir = os.path.dirname(os.path.dirname(stats_dir))
    ses = os.path.basename(sesdir)
    sub = os.path.basename(os.path.dirname(sesdir))
    varcope = f"{stats_dir}/varcope1.nii.gz"
    mean_func = f"{sesdir}/mean_func.nii.gz"
    fitted = f"{stats_dir}/fitted_mask.nii.gz"

    # Mask of voxels film_gls actually fit
    fsl("fslmaths", varcope, "-bin", fitted)
    brain_signal = stat_in_mask(mean_func, BRAIN_MASK, "-m")

    for roi_name, roi_mask in ROIS.items():
        valid = f"{stats_dir}/roi_{roi_name}_valid.nii.gz"
        fsl("fslmaths", roi_mask, "-mas", fitted, valid)
        n_roi = nvox(roi_mask)
        n_valid = nvox(valid)
        # -m = mean over ALL voxels in the mask (unlike -M, which silently
        # drops zero-valued voxels); the mask is already restricted to fitted
        # voxels, so every voxel in it is a genuine estimate.
        mean_cope = stat_in_mask(cope, valid, "-m") if n_valid > 0 else float("nan")
        roi_signal = stat_in_mask(mean_func, roi_mask, "-m")
        rows.append({
            "sub": sub, "ses": ses, "roi": roi_name,
            "mean_cope": round(mean_cope, 4),
            "n_roi_voxels": n_roi, "n_valid_voxels": n_valid,
            "coverage": round(n_valid / n_roi, 4),
            "signal_ratio": round(roi_signal / brain_signal, 4),
        })
    print(f"{sub}/{ses}: done")

with open(OUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)
print(f"\nWrote {len(rows)} rows ({len(copes)} subject-sessions x {len(ROIS)} ROIs) to {OUT_CSV}")

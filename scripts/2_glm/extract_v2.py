#!/usr/bin/env python3
"""extract_v2.py -- v2 ROI extraction (docs/analysis_plan_v2.md item 3, Addendum A2/A4).

Mirrors initial_run/run_phase3_roi.py (same ROI masks, same fitted mask = varcope1 > 0,
same `fslstats -k <ROI ∩ fitted> -m`), for every session in $GLM_DIR that
has GLM_V2_DONE. Adds, per ROI:
  cope_scaled   : mean cope1 in ROI (grand-mean-scaled units)
  cope_unscaled : cope_scaled / session scale factor  -> CONFIRMATORY outcome (A4)
  psc           : 100 * cope_scaled * PPheight(Pain EV) / mean(mean_func in ROI)
                  -> SECONDARY outcome (A4). mean_func = temporal mean of the
                  scaled data before filtering (A2). The combined ROI is computed
                  over the union mask, not averaged from the two ROIs (A2).
  signal_ratio  : mean_func in ROI / mean in MNI brain mask (as in Phase 3)

Output: results/v2_roi_values.csv
"""
import csv, glob, os, subprocess

HOME = os.path.expanduser("~")
FSLDIR = os.environ.get("FSLDIR", f"{HOME}/fsl")
GLM_DIR = os.environ.get("GLM_DIR", f"{HOME}/preproc-v2")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
ENV = dict(os.environ, FSLDIR=FSLDIR, FSLOUTPUTTYPE="NIFTI_GZ",
           PATH=f"{FSLDIR}/share/fsl/bin:" + os.environ["PATH"])
ROI_DIR = os.environ.get("ROI_DIR", f"{REPO}/rois")
ROIS = {"ant_insula": f"{ROI_DIR}/ant_insula.nii.gz",
        "amcc": f"{ROI_DIR}/amcc_cing.nii.gz",
        "combined": f"{ROI_DIR}/combined_ai_amcc.nii.gz"}
BRAIN_MASK = f"{FSLDIR}/data/standard/MNI152_T1_2mm_brain_mask.nii.gz"
OUT_CSV = f"{RES}/v2_roi_values.csv"


def fsl(*args):
    return subprocess.run(args, env=ENV, check=True, capture_output=True,
                          text=True).stdout.split()


def stat(image, mask, flag="-m"):
    return float(fsl("fslstats", image, "-k", mask, flag)[0])


def nvox(mask):
    return int(fsl("fslstats", mask, "-V")[0])


rows = []
for done in sorted(glob.glob(f"{GLM_DIR}/sub-*/ses-*/GLM_V2_DONE")):
    sesdir = os.path.dirname(done)
    sub, ses = sesdir.split("/")[-2:]
    st = f"{sesdir}/glm.feat/stats"
    sf = dict(l.split()[:2] for l in open(f"{sesdir}/scale_factor.txt"))
    scale = float(sf["scale_factor"])
    pp = [l for l in open(f"{sesdir}/design.mat") if l.startswith("/PPheights")]
    pp_pain = float(pp[0].split()[1])
    nwaves = int([l for l in open(f"{sesdir}/design.mat")
                  if l.startswith("/NumWaves")][0].split()[1])
    fitted = f"{st}/fitted_mask.nii.gz"
    fsl("fslmaths", f"{st}/varcope1.nii.gz", "-bin", fitted)
    mean_func = f"{sesdir}/mean_func.nii.gz"
    brain = stat(mean_func, BRAIN_MASK)
    for roi, mask in ROIS.items():
        valid = f"{st}/roi_{roi}_valid.nii.gz"
        fsl("fslmaths", mask, "-mas", fitted, valid)
        n_roi, n_valid = nvox(mask), nvox(valid)
        cope = stat(f"{st}/cope1.nii.gz", valid) if n_valid else float("nan")
        mf_valid = stat(mean_func, valid) if n_valid else float("nan")
        rows.append({
            "sub": sub, "ses": ses, "roi": roi, "design_numwaves": nwaves,
            "n_roi_voxels": n_roi, "n_valid_voxels": n_valid,
            "coverage": round(n_valid / n_roi, 4),
            "scale_factor": scale, "ppheight_pain": pp_pain,
            "cope_scaled": cope, "cope_unscaled": cope / scale,
            "meanfunc_roi": mf_valid,
            "psc": 100 * cope * pp_pain / mf_valid,
            "signal_ratio": round(stat(mean_func, mask) / brain, 4),
        })

with open(OUT_CSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(f"Wrote {len(rows)} rows to {OUT_CSV}")

#!/usr/bin/env python3
"""
Reproduce the bimodal ~29-degree image-grid pitch split, Simpson's paradox,
and six-covariate OLS orientation attenuation directly from the public Zenodo archive:

  Yu et al. (2026), Human Brain Mapping, DOI: 10.1002/hbm.70505
  Public data: Zenodo 16916830 (NII_Data_sharing_MECFS.zip, 134 scans)

Output contains aggregate statistics only. No atlas or template registration required.

Usage:
  python reproduce.py                      # downloads Zenodo zip to ./data/
  python reproduce.py --zip /path/to/NII_Data_sharing_MECFS.zip
"""

import argparse
import gzip
import io
import urllib.request
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import statsmodels.api as sm

ZENODO_URL = (
    "https://zenodo.org/api/records/16916830/files/"
    "NII_Data_sharing_MECFS.zip/content"
)


def ensure_zip(zip_path: Path) -> Path:
    if zip_path.exists():
        return zip_path
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    print("Downloading NII_Data_sharing_MECFS.zip (~1.05 GB) from Zenodo 16916830...")
    urllib.request.urlretrieve(ZENODO_URL, zip_path)
    return zip_path


def sagittal_pitch_deg(coords: np.ndarray) -> float:
    cov = np.cov(coords[:, 1:].T)
    return float(np.degrees(0.5 * np.arctan2(2.0 * cov[1, 0], cov[0, 0] - cov[1, 1])))


def read_nii(zf: zipfile.ZipFile, prefix: str, name: str) -> nib.Nifti1Image:
    raw = zf.read(prefix + name)
    return nib.Nifti1Image.from_bytes(gzip.decompress(raw) if name.endswith(".gz") else raw)


def summarize_scan(zf: zipfile.ZipFile, idx: int) -> dict:
    prefix = f"NII_Data_sharing_MECFS/CFS_{idx:03d}/"
    fa_img = read_nii(zf, prefix, "DTI_FA.nii.gz")
    md_img = read_nii(zf, prefix, "DTI_MD.nii.gz")
    rf_img = read_nii(zf, prefix, "NII_RF.nii")

    assert fa_img.shape == md_img.shape == rf_img.shape and len(fa_img.shape) == 3
    assert np.allclose(fa_img.affine, md_img.affine)

    fa = fa_img.get_fdata(dtype=np.float64)
    md = md_img.get_fdata(dtype=np.float64)
    rf = rf_img.get_fdata(dtype=np.float64)

    md_mask = (md > 0.00012) & (md < 0.0025)
    assert np.isfinite(rf[md_mask]).all()

    def wm_mask(thr: float) -> np.ndarray:
        return md_mask & (fa > thr) & (fa < 1.0)

    w35 = wm_mask(0.35)
    vox = np.argwhere(w35)
    world_coords = nib.affines.apply_affine(fa_img.affine, vox)
    header_pitch = float(np.degrees(np.arctan2(fa_img.affine[2, 1], fa_img.affine[1, 1])))

    return {
        "native_pitch_deg": sagittal_pitch_deg(vox),
        "world_pitch_deg": sagittal_pitch_deg(world_coords),
        "header_grid_deg": header_pitch,
        "RF": float(rf[w35].mean()),
        "RF30": float(rf[wm_mask(0.30)].mean()),
        "RF40": float(rf[wm_mask(0.40)].mean()),
        "RFmd": float(rf[md_mask].mean()),
        "rf_header_same": bool(np.allclose(fa_img.affine, rf_img.affine)),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--zip",
        type=Path,
        default=Path(__file__).resolve().parent / "data" / "NII_Data_sharing_MECFS.zip",
        help="Path to NII_Data_sharing_MECFS.zip from Zenodo 16916830",
    )
    args = ap.parse_args()
    zip_path = ensure_zip(args.zip)

    with zipfile.ZipFile(zip_path) as zf:
        demo = pd.read_excel(io.BytesIO(zf.read("Demographics.xlsx")), usecols=range(8))
        assert "1 is Patient" in str(demo.columns[1])
        demo.columns = ["index_in_release", "case", "sex", "age", "bmi", "met", "anxiety", "depression"]
        assert len(demo) == demo["index_in_release"].nunique() == 134
        scans = pd.DataFrame([summarize_scan(zf, int(i)) for i in demo["index_in_release"]])

    df = pd.concat([demo.drop(columns="index_in_release"), scans], axis=1)
    assert df.notna().all().all() and (df["case"].value_counts().to_numpy() == 67).all()
    df["negative"] = (df["native_pitch_deg"] < 0).astype(int)

    print("=== 1. Native-grid vs physical scanner pitch across 134 scans ===")
    print("DTI and RF header affines match:", int(df["rf_header_same"].sum()), "of", len(df))
    print(
        df.groupby("negative")[["native_pitch_deg", "world_pitch_deg", "header_grid_deg"]]
        .agg(["min", "mean", "max"])
        .round(4)
        .to_string()
    )

    print("\n=== 2. Whole-brain white-matter Restricted Fraction (FA > 0.35) by orientation ===")
    print(df.groupby(["negative", "case"])["RF"].agg(["size", "mean", "std"]).round(6).to_string())
    print("\nCombined unadjusted means (0 = Controls, 1 = ME/CFS):")
    print(df.groupby("case")["RF"].mean().round(6).to_string())

    means = df.groupby(["negative", "case"])["RF"].mean().unstack()
    weights = pd.crosstab(df["negative"], df["case"], normalize="columns")
    within = float(weights.mean(axis=1) @ (means[1] - means[0]))
    composition = float(means.mean(axis=1) @ (weights[1] - weights[0]))
    raw_diff = float(df.loc[df["case"] == 1, "RF"].mean() - df.loc[df["case"] == 0, "RF"].mean())
    assert abs(within + composition - raw_diff) < 1e-10
    print(
        f"Exact decomposition: raw_diff = {raw_diff:+.7f} "
        f"| within_orientation = {within:+.7f} | group_mix = {composition:+.7f}"
    )

    print("\n=== 3. Six-covariate OLS (case, age, sex, bmi, met, anxiety, depression; HC3 95% CI, SD units) ===")
    covars = ["case", "age", "sex", "bmi", "met", "anxiety", "depression"]
    for label in ("RF", "RF30", "RF40", "RFmd"):
        y = (df[label] - df[label].mean()) / df[label].std(ddof=1)
        for add_grid in (False, True):
            cols = covars + (["negative"] if add_grid else [])
            X = sm.add_constant(df[cols].astype(float))
            assert np.linalg.matrix_rank(X) == X.shape[1]
            fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
            est = float(fit.params["case"])
            lo, hi = [float(v) for v in fit.conf_int().loc["case"]]
            tag = "with grid   " if add_grid else "without grid"
            print(f"  {label:<4s} {tag}: {est:+.6f} SD  95% CI [{lo:+.6f}, {hi:+.6f}]")


if __name__ == "__main__":
    main()

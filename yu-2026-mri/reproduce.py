#!/usr/bin/env python3
"""
Plain-English Audit of Yu et al. (2026) Diffusion MRI Slice-Orientation Confound
================================================================================
Target paper:
  Yu et al., Human Brain Mapping (2026), DOI: 10.1002/hbm.70505
  Published correction: PMC13239124 (revised biological interpretation)
  Public data: Zenodo 16916830 (NII_Data_sharing_MECFS.zip, 134 scans: 67 ME/CFS, 67 controls)

What the paper claimed:
  Brain white-matter Restricted Fraction (RF) is lower in ME/CFS patients than in
  sedentary controls after adjusting for 6 demographic/clinical covariates.

What this script fetches (public Zenodo archive; ~1.05 GB download, ~13 s once cached):
  - NII_Data_sharing_MECFS.zip containing Demographics.xlsx and per-scan NIfTI files
    (DTI_FA.nii.gz, DTI_MD.nii.gz, NII_RF.nii) for all 134 participants.

What each step tests (no external brain atlas or template registration required):
  STEP 1 — Non-circular header-only check: read ONLY each scan's NIfTI header affine
           (the scanner slice-stack tilt angle, completely blind to image intensities
           and diagnosis) and split the 134 scans into two orientation batches.
  STEP 2 — Load voxel intensities, compute white-matter / MD masks, and compare
           slice-grid tilt in voxel coordinates vs scanner world coordinates.
  STEP 3 — Decompose the unadjusted case-control RF gap into within-orientation vs
           group-composition (Simpson's paradox) components.
  STEP 4 — Fit 6-covariate OLS models (with and without orientation adjustment) across
           four white-matter/MD masks, compute exact paired attenuation shifts (HC3 CI),
           and run 5,000 diagnosis-stratified bootstraps refitting both cutoff and OLS.

Usage:
  python reproduce.py                      # downloads Zenodo zip to ./data/
  python reproduce.py --zip /path/to/NII_Data_sharing_MECFS.zip

Privacy & reproducibility:
  Outputs aggregate statistics only; zero participant identifiers are printed.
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
from scipy.stats import t as student_t

ZENODO_URL = (
    "https://zenodo.org/api/records/16916830/files/"
    "NII_Data_sharing_MECFS.zip/content"
)


def ensure_zip(zip_path: Path) -> Path:
    """Download the public Zenodo archive once if not already cached locally."""
    if zip_path.exists():
        return zip_path
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    print("Downloading NII_Data_sharing_MECFS.zip (~1.05 GB) from Zenodo 16916830...")
    urllib.request.urlretrieve(ZENODO_URL, zip_path)
    return zip_path


def split_two_groups(values: np.ndarray) -> tuple[np.ndarray, float]:
    """
    Exact 1D two-means split (maximizing between-group sum of squares, equivalent to
    1D Otsu thresholding). Applied to NIfTI header pitch angles alone so the orientation
    grouping is completely blind to brain intensities, diagnosis, and covariates.
    """
    u = np.sort(values)
    s = u.cumsum()[:-1]
    j = np.arange(1, len(u))
    between = s * s / j + (u.sum() - s) ** 2 / (len(u) - j)
    # Never place a cut between identical tied values
    between[np.diff(u) <= 0] = -np.inf
    idx = int(between.argmax())
    cut = float((u[idx] + u[idx + 1]) / 2.0)
    return (values > cut).astype(float), cut


def read_header_angle_deg(zf: zipfile.ZipFile, idx: int) -> float:
    """
    Read ONLY the 348-byte NIfTI header (never decompressing the full 3D voxel volume)
    and compute the sagittal pitch angle of the imaging grid's 2nd axis (anterior-posterior
    vs superior-inferior): atan2(affine[2, 1], affine[1, 1]) in degrees.
    """
    with zf.open(f"NII_Data_sharing_MECFS/CFS_{idx:03d}/DTI_FA.nii.gz") as fi:
        hdr = nib.Nifti1Header.from_fileobj(gzip.GzipFile(fileobj=fi))
        aff = hdr.get_best_affine()
        return float(np.degrees(np.arctan2(aff[2, 1], aff[1, 1])))


def sagittal_pitch_deg(coords: np.ndarray) -> float:
    """
    Estimate the principal anterior-posterior tilt angle (degrees) of a 3D white-matter
    mask in the sagittal plane (axes 1 and 2) from the 2x2 coordinate covariance matrix.
    """
    cov = np.cov(coords[:, 1:].T)
    return float(np.degrees(0.5 * np.arctan2(2.0 * cov[1, 0], cov[0, 0] - cov[1, 1])))


def read_nii(zf: zipfile.ZipFile, prefix: str, name: str) -> nib.Nifti1Image:
    """Load a NIfTI volume (.nii or .nii.gz) directly from the open Zenodo zip stream."""
    raw = zf.read(prefix + name)
    return nib.Nifti1Image.from_bytes(
        gzip.decompress(raw) if name.endswith(".gz") else raw
    )


def summarize_scan(zf: zipfile.ZipFile, idx: int) -> dict:
    """
    Compute per-scan orientation geometry (voxel-array pitch, world-space pitch,
    header grid angle) and mean Restricted Fraction (RF) across four masks:
      - RF:   primary white-matter mask (0.35 < FA < 1 and 0.00012 < MD < 0.0025)
      - RF30: broader white-matter mask (0.30 < FA < 1)
      - RF40: stricter white-matter mask (0.40 < FA < 1)
      - RFmd: whole-brain MD-defined mask (no FA threshold)
    """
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
    # Transform the exact same white-matter voxel coordinates into scanner world space
    # to separate slice-stack tilt (~29 deg split) from head posture (~0.7 deg diff).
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


def fit_hc3_case(y: np.ndarray, X: np.ndarray) -> tuple[float, float, float, np.ndarray]:
    """
    Fit OLS y ~ X with HC3 robust standard errors and return (estimate, CI_low, CI_high,
    per-subject HC3 influence score) for column 1 (the ME/CFS diagnosis indicator).
    Returning the influence score lets us compute the exact paired standard error of
    (beta_adjusted - beta_unadjusted) on the same 134 participants.
    """
    assert np.linalg.matrix_rank(X) == X.shape[1]
    res = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    est = float(res.params[1])
    lo, hi = [float(v) for v in res.conf_int()[1]]

    # Exact HC3 score vector for beta[1]: sum(score^2) == HC3 variance of beta[1]
    H = np.linalg.pinv(X)
    h = np.einsum("ij,ji->i", X, H)
    score = res.resid * H[1] / (1.0 - h)
    assert np.isclose(float(score @ score), float(res.bse[1] ** 2))
    return est, lo, hi, score


def ols_case_coef(y: np.ndarray, X: np.ndarray) -> float:
    """Fast point estimate for column 1 (used inside the 5,000-replicate bootstrap)."""
    return float(np.linalg.lstsq(X, y, rcond=None)[0][1])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--zip",
        type=Path,
        default=Path(__file__).resolve().parent / "data" / "NII_Data_sharing_MECFS.zip",
        help="Path to NII_Data_sharing_MECFS.zip from Zenodo 16916830",
    )
    ap.add_argument(
        "--bootstraps",
        type=int,
        default=5000,
        help="Stratified bootstrap resamples for header-split paired shift (default: 5000)",
    )
    args = ap.parse_args()
    zip_path = ensure_zip(args.zip)

    # ==========================================================================
    # STEP 1: Non-circular NIfTI header-only split (blind to voxel intensities)
    # ==========================================================================
    with zipfile.ZipFile(zip_path) as zf:
        demo = pd.read_excel(io.BytesIO(zf.read("Demographics.xlsx")), usecols=range(8))
        assert "1 is Patient" in str(demo.columns[1])
        demo.columns = [
            "index_in_release",
            "case",
            "sex",
            "age",
            "bmi",
            "met",
            "anxiety",
            "depression",
        ]
        assert len(demo) == demo["index_in_release"].nunique() == 134

        # Classify scans using ONLY the NIfTI header 2nd-axis angle before reading any
        # image intensities, diagnosis labels, or covariates.
        header_angles = np.array(
            [read_header_angle_deg(zf, int(i)) for i in demo["index_in_release"]]
        )
        header_high, header_cut = split_two_groups(header_angles)

        # ======================================================================
        # STEP 2: Read voxel intensities & summarize white-matter geometry + RF
        # ======================================================================
        scans = pd.DataFrame(
            [summarize_scan(zf, int(i)) for i in demo["index_in_release"]]
        )

    assert np.allclose(header_angles, scans["header_grid_deg"].to_numpy())

    df = pd.concat([demo.drop(columns="index_in_release"), scans], axis=1)
    assert df.notna().all().all() and (df["case"].value_counts().to_numpy() == 67).all()
    df["negative"] = (df["native_pitch_deg"] < 0).astype(int)
    df["header_high"] = header_high.astype(int)

    agree = int((df["header_high"] == df["negative"]).sum())
    n_hdr_case = int(df.loc[df["case"] == 1, "header_high"].sum())
    n_hdr_ctrl = int(df.loc[df["case"] == 0, "header_high"].sum())
    n_neg_case = int(df.loc[df["case"] == 1, "negative"].sum())
    n_neg_ctrl = int(df.loc[df["case"] == 0, "negative"].sum())

    pos_native = df.loc[df["negative"] == 0, "native_pitch_deg"]
    neg_native = df.loc[df["negative"] == 1, "native_pitch_deg"]
    pos_world = df.loc[df["negative"] == 0, "world_pitch_deg"]
    neg_world = df.loc[df["negative"] == 1, "world_pitch_deg"]
    pos_hdr = df.loc[df["negative"] == 0, "header_grid_deg"]
    neg_hdr = df.loc[df["negative"] == 1, "header_grid_deg"]

    print("=== 1. Non-circular NIfTI header split & voxel-array geometry (134 scans) ===")
    print("DTI and RF header affines match:", int(df["rf_header_same"].sum()), "of", len(df))
    print(f"Header-only 2nd-axis angle cutoff (before reading intensities): {header_cut:.2f} deg")
    print(f"Agreement with anatomy-to-array group (native pitch < 0): {agree} of {len(df)}")
    print(f"High-angle header group: {n_hdr_case}/67 ME/CFS cases vs {n_hdr_ctrl}/67 controls")
    print(f"Negative anatomy-to-array group: {n_neg_case}/67 ME/CFS cases vs {n_neg_ctrl}/67 controls")
    print(
        f"White-matter axis vs voxel array (0.35 < FA < 1, 0.00012 < MD < 0.0025): "
        f"mean diff = {pos_native.mean() - neg_native.mean():.2f} deg, "
        f"non-overlapping gap = {pos_native.min() - neg_native.max():.2f} deg"
    )
    print(
        f"NIfTI header 2nd-axis angle overlap between anatomy-to-array groups: "
        f"{neg_hdr.min():.2f} deg to {pos_hdr.max():.2f} deg"
    )
    print(
        f"Same white-matter mask axis transformed to world coordinates: "
        f"mean diff = {abs(neg_world.mean() - pos_world.mean()):.2f} deg"
    )
    print(
        df.groupby("negative")[["native_pitch_deg", "world_pitch_deg", "header_grid_deg"]]
        .agg(["min", "mean", "max"])
        .round(4)
        .to_string()
    )

    # ==========================================================================
    # STEP 3: Exact Simpson's-paradox decomposition of unadjusted RF gap
    # ==========================================================================
    # Kitagawa / Oaxaca-style identity:
    #   overall diff = (within-orientation case-control diff) + (orientation-mix shift)
    print("\n=== 2. Whole-brain white-matter Restricted Fraction (0.35 < FA < 1, 0.00012 < MD < 0.0025) ===")
    print(df.groupby(["negative", "case"])["RF"].agg(["size", "mean", "std"]).round(6).to_string())
    print("\nCombined unadjusted means (0 = Controls, 1 = ME/CFS):")
    print(df.groupby("case")["RF"].mean().round(6).to_string())

    means = df.groupby(["negative", "case"])["RF"].mean().unstack()
    weights = pd.crosstab(df["negative"], df["case"], normalize="columns")
    within = float(weights.mean(axis=1) @ (means[1] - means[0]))
    composition = float(means.mean(axis=1) @ (weights[1] - weights[0]))
    raw_diff = float(
        df.loc[df["case"] == 1, "RF"].mean() - df.loc[df["case"] == 0, "RF"].mean()
    )
    assert abs(within + composition - raw_diff) < 1e-10
    print(
        f"Exact decomposition: raw_diff = {raw_diff:+.7f} "
        f"| within_orientation = {within:+.7f} | group_mix = {composition:+.7f}"
    )

    # ==========================================================================
    # STEP 4: Six-covariate OLS models, paired shift CIs & stratified bootstrap
    # ==========================================================================
    print("\n=== 3. Six-covariate OLS models (age, sex, BMI, MET, anxiety, depression; HC3 95% CI, SD units) ===")
    X_base = sm.add_constant(
        df[["case", "sex", "age", "bmi", "met", "anxiety", "depression"]].astype(float)
    ).to_numpy()
    assert X_base.shape == (134, 8) and np.isfinite(X_base).all()
    case_vec = X_base[:, 1]
    native_vec = df["negative"].to_numpy(dtype=float)

    specs = [
        ("base", "Six covariates only", None),
        ("header", "+ Header-only group (>15.59 deg)", header_high),
        ("angle", "+ Continuous header angle", header_angles),
        ("native", "+ Anatomy-to-array group", native_vec),
    ]

    for label, desc in [
        ("RF", "WM mask (0.35 < FA < 1, 0.00012 < MD < 0.0025)"),
        ("RF30", "WM mask (0.30 < FA < 1, 0.00012 < MD < 0.0025)"),
        ("RF40", "WM mask (0.40 < FA < 1, 0.00012 < MD < 0.0025)"),
        ("RFmd", "MD-defined mask (0.00012 < MD < 0.0025)"),
    ]:
        # Standardize outcome to SD units so regression coefficients are Cohen's-d-like SD shifts
        y = df[label].to_numpy(dtype=float)
        y = (y - y.mean()) / y.std(ddof=1)
        b_base, lo_base, hi_base, score_base = fit_hc3_case(y, X_base)
        print(f"\n  [{label}] {desc}")

        for key, name, extra in specs:
            X = X_base if extra is None else np.column_stack([X_base, extra])
            b, lo, hi, score = fit_hc3_case(y, X)
            if extra is None:
                print(
                    f"    {name:<34s}: {b:+.3f} SD  95% CI [{lo:+.3f}, {hi:+.3f}]  "
                    f"(exact {b:+.6f})"
                )
            else:
                # Paired difference between nested models using the difference of HC3 score vectors
                diff = b - b_base
                hw = float(
                    np.linalg.norm(score - score_base)
                    * student_t.ppf(0.975, len(y) - X.shape[1])
                )
                print(
                    f"    {name:<34s}: {b:+.3f} SD  95% CI [{lo:+.3f}, {hi:+.3f}]  "
                    f"| paired shift: {diff:+.3f} [{diff - hw:+.3f}, {diff + hw:+.3f}]"
                )

            # For the primary white-matter and MD masks, also test the orientation x diagnosis
            # interaction and run a stratified bootstrap that refits the 15.59 deg cutoff inside
            # every resample (accounting for threshold-estimation uncertainty).
            if key == "header" and label in ("RF", "RFmd"):
                X_int = np.column_stack([X, extra * case_vec])
                int_fit = sm.OLS(y, X_int).fit(cov_type="HC3", use_t=True)
                L = np.eye(X_int.shape[1])
                low_t = int_fit.t_test(L[1])
                high_t = int_fit.t_test(L[1] + L[-1])
                diff_t = int_fit.t_test(L[-1])
                lo_l, hi_l = [float(v) for v in low_t.conf_int()[0]]
                lo_h, hi_h = [float(v) for v in high_t.conf_int()[0]]
                lo_d, hi_d = [float(v) for v in diff_t.conf_int()[0]]
                print(
                    f"      Within header groups: low={float(low_t.effect[0]):+.3f} [{lo_l:+.3f}, {hi_l:+.3f}], "
                    f"high={float(high_t.effect[0]):+.3f} [{lo_h:+.3f}, {hi_h:+.3f}], "
                    f"interaction={float(diff_t.effect[0]):+.3f} [{lo_d:+.3f}, {hi_d:+.3f}]"
                )
                if args.bootstraps > 0:
                    rng = np.random.default_rng(20261220)
                    idx0 = np.where(case_vec == 0)[0]
                    idx1 = np.where(case_vec == 1)[0]
                    reps = []
                    for _ in range(args.bootstraps):
                        ii = np.r_[rng.choice(idx0, len(idx0)), rng.choice(idx1, len(idx1))]
                        g1, cut1 = split_two_groups(header_angles[ii])
                        x1 = X_base[ii]
                        z1 = y[ii] / y[ii].std(ddof=1)
                        b1 = ols_case_coef(z1, np.column_stack([x1, g1]))
                        b0 = ols_case_coef(z1, x1)
                        reps.append((b1, b1 - b0, cut1))
                    q_lo, q_hi = np.quantile(reps, [0.025, 0.975], axis=0)
                    print(
                        f"      {args.bootstraps:,} stratified bootstraps (refitting split + models): "
                        f"paired shift [{q_lo[1]:+.3f}, {q_hi[1]:+.3f}], "
                        f"adjusted [{q_lo[0]:+.3f}, {q_hi[0]:+.3f}], "
                        f"cutoff [{q_lo[2]:.2f}, {q_hi[2]:.2f}] deg"
                    )


if __name__ == "__main__":
    main()

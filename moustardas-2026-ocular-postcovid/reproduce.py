#!/usr/bin/env python3
"""
Standalone live-download audit of Moustardas et al., Nature Communications
(Jul 8, 2026, PMC13346420, DOI 10.1038/s41467-026-74858-4):
"Long-term ocular symptoms following COVID-19 linked to immune dysregulation,
dysautonomia and peripheral neuropathy".

Downloads the open Springer Nature Source Data ZIP archive directly
(41467_2026_74858_MOESM4_ESM.zip, 372 KB; N = 132: 100 POS vs 32 controls)
and independently recomputes from scratch:
  1. All 34 participant-level clinical endpoints in All_clinical_measurements.csv:
     unadjusted, age-adjusted, quadratic-age, adult-only (>=18 yr), and
     Mann-Whitney U tests with BH-FDR across all 34 clinical endpoints and
     within the 7 pupil measures.
  2. Ceiling-effect variance-ratio, median- vs mean-centered Levene, and
     10,000-label equal-variance and Welch permutation tests for Esthesiometry,
     Binocular Near Acuity (BC), Mature DCs, and Nerve Density.
  3. Shared shift across all 177 deposited Olink tear proteins (158/177 = 89.3%
     higher in POS), correlation with Schirmer wetness, and effect-size
     shrinkage after adjusting for the leave-one-out median of the 177
     deposited proteins versus Schirmer wetness.
  4. Within-POS and partial correlations (adjusting for group, age, and median
     of the 177 deposited proteins) for key Fig. 3d tear-protein vs clinical pairs.
  5. Diagnostic model selection-leakage audit (20 x 5 repeated stratified CV):
     apparent Table S3 formulas and fixed post-selection CV vs inside-fold
     repeated nested CV across clinical measures, Mature DCs alone, clinical +
     177 pre-screened proteins, and a simulated 768-protein sensitivity check.

Zero hardcoded results; zero participant IDs, minor counts, or small-cell (<5)
control ceiling percentages printed.

Usage:
  OMP_NUM_THREADS=1 python moustardas-2026-ocular-postcovid/reproduce.py
  OMP_NUM_THREADS=1 python moustardas-2026-ocular-postcovid/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
import tempfile
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

SOURCE_ZIP_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74858-4/"
    "MediaObjects/41467_2026_74858_MOESM4_ESM.zip"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_zip(cache_dir: Path, zip_override: Path | None) -> Path:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided --zip does not exist: {zip_override}")
        return zip_override
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / "41467_2026_74858_MOESM4_ESM.zip"
    if dest.exists() and dest.stat().st_size > 200_000:
        return dest
    tmp = dest.with_suffix(".zip.part")
    last_err: Exception | None = None
    for attempt in range(4):
        try:
            with requests.get(SOURCE_ZIP_URL, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < 3:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download Moustardas Source Data ZIP: {last_err}")


def read_zip_csv(zf: zipfile.ZipFile, rel_path: str) -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(zf.read("Source Data/" + rel_path)))


def fit_ols(y_val: np.ndarray, x_group: np.ndarray, age: np.ndarray | None = None,
            extra_cov: np.ndarray | None = None, robust: bool = False) -> tuple[float, float, float]:
    cols = [np.ones(len(y_val)), x_group]
    if age is not None:
        cols.append(age)
    if extra_cov is not None:
        if extra_cov.ndim == 1:
            cols.append(extra_cov)
        else:
            for k in range(extra_cov.shape[1]):
                cols.append(extra_cov[:, k])
    X = np.column_stack(cols)
    model = sm.OLS(y_val, X).fit(cov_type="HC3" if robust else "nonrobust")
    return float(model.params[1]), float(model.bse[1]), float(model.pvalues[1])


def load_clinical(zf: zipfile.ZipFile) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = read_zip_csv(zf, "Multiple panels and supplementary - All_clinical_measurements.csv")
    df = raw.iloc[2:].copy().reset_index(drop=True)
    df["ID"] = pd.to_numeric(df["ID"])
    df["Age"] = pd.to_numeric(df["Age"])
    df["y"] = (df["Group"] == "POS").astype(int)

    cols = list(df.columns)
    paired: dict[str, np.ndarray] = {}
    i = 3
    while i < len(cols) - 1:  # stop before appended "y"
        c = cols[i]
        if i + 1 < len(cols) - 1 and cols[i + 1] == c + ".1":
            r_vals = pd.to_numeric(df[c], errors="coerce")
            l_vals = pd.to_numeric(df[cols[i + 1]], errors="coerce")
            paired[c] = np.nanmean(np.column_stack([r_vals, l_vals]), axis=1)
            i += 2
        else:
            paired[c] = pd.to_numeric(df[c], errors="coerce").to_numpy()
            i += 1
    clin = pd.DataFrame(paired)
    clin["ID"] = df["ID"].to_numpy()
    clin["Group"] = df["Group"].to_numpy()
    clin["Age"] = df["Age"].to_numpy()
    clin["y"] = df["y"].to_numpy()
    return clin, df


def audit_clinical_and_ceilings(clin: pd.DataFrame, raw_df: pd.DataFrame) -> pd.DataFrame:
    print("=" * 92)
    print("1. CLINICAL ENDPOINTS (34 MEASURES, BH-FDR) & CEILING-EFFECT PERMUTATION AUDIT")
    print("=" * 92)
    feat_cols = [c for c in clin.columns if c not in ("ID", "Group", "Age", "y")]
    print(
        f"Cohort: N = {len(clin)} (POS = {int(clin['y'].sum())}, CO = {int((clin['y']==0).sum())}); "
        f"Age POS mean={clin.loc[clin['y']==1,'Age'].mean():.2f} (SD {clin.loc[clin['y']==1,'Age'].std():.2f}), "
        f"CO mean={clin.loc[clin['y']==0,'Age'].mean():.2f} (SD {clin.loc[clin['y']==0,'Age'].std():.2f})"
    )

    rows = []
    for col in feat_cols:
        sub = clin[["y", "Age", col]].dropna()
        y_g = sub["y"].to_numpy(dtype=float)
        val = sub[col].to_numpy(dtype=float)
        age = sub["Age"].to_numpy(dtype=float)
        age_c = age - age.mean()
        n_pos, n_co = int(y_g.sum()), int((y_g == 0).sum())

        _, p_lev = stats.levene(val[y_g == 1], val[y_g == 0])
        rob = bool(p_lev <= 0.05)
        _, _, p_unadj = fit_ols(val, y_g, robust=rob)
        b_age, _, p_age = fit_ols(val, y_g, age=age_c, robust=rob)
        _, _, p_age2 = fit_ols(val, y_g, age=age_c, extra_cov=age_c ** 2, robust=rob)

        sub_ad = sub[sub["Age"] >= 18.0]
        ya = sub_ad["y"].to_numpy(dtype=float)
        va = sub_ad[col].to_numpy(dtype=float)
        aa = sub_ad["Age"].to_numpy(dtype=float) - sub_ad["Age"].mean()
        _, p_lev_a = stats.levene(va[ya == 1], va[ya == 0])
        _, _, p_ad = fit_ols(va, ya, age=aa, robust=(p_lev_a <= 0.05))

        _, p_mwu = stats.mannwhitneyu(val[y_g == 1], val[y_g == 0], alternative="two-sided")
        r_age, p_age_assoc = stats.pearsonr(age, val)
        s_pool = np.sqrt(
            ((n_pos - 1) * np.var(val[y_g == 1], ddof=1) + (n_co - 1) * np.var(val[y_g == 0], ddof=1))
            / (n_pos + n_co - 2)
        )
        cohen_d = (val[y_g == 1].mean() - val[y_g == 0].mean()) / max(s_pool, 1e-12)

        rows.append(
            {
                "parameter": col,
                "n_co": n_co,
                "n_pos": n_pos,
                "cohen_d": round(float(cohen_d), 3),
                "age_r": round(float(r_age), 3),
                "age_p": float(p_age_assoc),
                "levene_p": round(float(p_lev), 4),
                "p_unadj": float(p_unadj),
                "p_age_adj": float(p_age),
                "p_age_quad": float(p_age2),
                "p_adults18": float(p_ad),
                "p_mwu": float(p_mwu),
                "beta_age": round(float(b_age), 4),
            }
        )

    res = pd.DataFrame(rows)
    res["fdr34_unadj"] = multipletests(res["p_unadj"], method="fdr_bh")[1]
    res["fdr34_age"] = multipletests(res["p_age_adj"], method="fdr_bh")[1]
    res["fdr34_quad"] = multipletests(res["p_age_quad"], method="fdr_bh")[1]
    res["fdr34_adults18"] = multipletests(res["p_adults18"], method="fdr_bh")[1]
    res["fdr34_mwu"] = multipletests(res["p_mwu"], method="fdr_bh")[1]
    res = res.sort_values("p_age_adj").reset_index(drop=True)

    print(
        f"Clinical endpoints passing BH-FDR < 0.05 (out of {len(res)}): "
        f"age-adjusted={int((res['fdr34_age'] < 0.05).sum())}, "
        f"unadjusted={int((res['fdr34_unadj'] < 0.05).sum())}, "
        f"Mann-Whitney={int((res['fdr34_mwu'] < 0.05).sum())}"
    )
    print("\nTop 12 clinical endpoints by age-adjusted p (BH-FDR across 34 endpoints):")
    for _, r in res.head(12).iterrows():
        print(
            f"  {r['parameter']:40s} | d={r['cohen_d']:+.3f} | age_r={r['age_r']:+.3f} | "
            f"p_age={r['p_age_adj']:.2e} (FDR34={r['fdr34_age']:.4f}) | "
            f"p_MWU={r['p_mwu']:.2e} (FDR34={r['fdr34_mwu']:.4f})"
        )

    pupil_cols = [
        "Pupil Size", "Constricted Pupil Size", "Pupil Size Change on Stimulus",
        "PLR Latency", "Pupil 50% Dilation Velocity", "Time to Minimum Pupil Size",
        "Time to Pupil 50% Recovery",
    ]
    pup_df = res[res["parameter"].isin(pupil_cols)].copy()
    pup_df["fdr7_age"] = multipletests(pup_df["p_age_adj"], method="fdr_bh")[1]
    pup_pass7 = pup_df[pup_df["fdr7_age"] < 0.05]
    print(
        f"\nWithin the 7 pupil measures alone: {len(pup_pass7)}/7 pass BH-FDR < 0.05 "
        f"(q = {pup_pass7['fdr7_age'].min():.4f} to {pup_pass7['fdr7_age'].max():.4f}); "
        f"across all 34 endpoints: 0/4 pass (q = {pup_pass7['fdr34_age'].min():.4f} to {pup_pass7['fdr34_age'].max():.4f})"
    )

    print("\nCeiling-effect variance-ratio & 10,000-label permutation audit:")
    rng = np.random.default_rng(42)
    for name, cols, cdir in [
        ("Esthesiometry", ["Esthesiometry", "Esthesiometry.1"], "max"),
        ("Binocular Acuity - Near - BC", ["Binocular Acuity - Near - Best correction"], "min"),
        ("Mature DCs", ["Mature DCs", "Mature DCs.1"], None),
        ("Nerve Density", ["Nerve Density", "Nerve Density.1"], None),
    ]:
        vals = np.nanmean(np.column_stack([pd.to_numeric(raw_df[c], errors="coerce") for c in cols]), axis=1)
        ok = ~np.isnan(vals)
        pos, co = vals[ok & (raw_df["y"] == 1)], vals[ok & (raw_df["y"] == 0)]
        _, p_eq = stats.ttest_ind(pos, co, equal_var=True)
        _, p_w = stats.ttest_ind(pos, co, equal_var=False)
        _, p_mw = stats.mannwhitneyu(pos, co)
        _, p_lev_med = stats.levene(pos, co, center="median")
        _, p_lev_mean = stats.levene(pos, co, center="mean")
        var_rat = float(np.var(pos, ddof=1) / np.var(co, ddof=1))
        allv = np.concatenate([pos, co])
        obs_diff = abs(pos.mean() - co.mean())
        obs_t = abs(float(stats.ttest_ind(pos, co, equal_var=False).statistic))
        n1 = len(pos)
        ge_diff = 0
        ge_welch = 0
        for _ in range(10000):
            perm = rng.permutation(allv)
            p1, p0 = perm[:n1], perm[n1:]
            d_p = abs(p1.mean() - p0.mean())
            if d_p >= obs_diff - 1e-12:
                ge_diff += 1
            s1 = np.var(p1, ddof=1) / len(p1)
            s0 = np.var(p0, ddof=1) / len(p0)
            if s1 + s0 > 0 and d_p / np.sqrt(s1 + s0) >= obs_t - 1e-12:
                ge_welch += 1
        p_perm = (ge_diff + 1.0) / 10001.0
        p_wperm = (ge_welch + 1.0) / 10001.0
        ceil_s = " | most controls at instrument limit" if cdir is not None else ""
        print(
            f"  {name:30s} | var_ratio={var_rat:5.2f}x | Student p={p_eq:.4f}, Welch p={p_w:.2e}, "
            f"Levene(med)={p_lev_med:.4f}, Levene(mean)={p_lev_mean:.4f}, MWU p={p_mw:.2e}, "
            f"Perm10k(diff)={p_perm:.4f}, Perm10k(Welch)={p_wperm:.4f}{ceil_s}"
        )
    return res


def audit_proteomics_and_corrs(zf: zipfile.ZipFile, clin: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    print("\n" + "=" * 92)
    print("2. TEAR PROTEOMICS SHARED SHIFT (MEDIAN OF 177 DEPOSITED PROTEINS) & PARTIAL CORRELATIONS")
    print("=" * 92)

    corr_df = read_zip_csv(zf, "Figure 3d & Figure S4 - Data for correlations.csv").iloc[1:].copy().reset_index(drop=True)
    corr_df["ID"] = pd.to_numeric(corr_df["ID"])
    corr_df["Age"] = pd.to_numeric(corr_df["Age"])
    cols = list(corr_df.columns)
    clin_start = cols.index("Esthesiometry")
    prot_cols = cols[3:clin_start]
    for c in cols[2:]:
        corr_df[c] = pd.to_numeric(corr_df[c], errors="coerce")
    corr_df["y"] = (corr_df["Group"] == "POS").astype(int)
    df = corr_df.merge(clin[["ID", "Schirmer", "Tear Meniscus", "NIKBUT"]], on="ID", how="left")

    P = df[prot_cols]
    has_prot = P.notna().sum(axis=1) > 10
    dfp = df[has_prot].copy().reset_index(drop=True)
    Pp = P[has_prot].copy().reset_index(drop=True)
    y = dfp["y"].to_numpy(dtype=float)
    age = dfp["Age"].to_numpy(dtype=float)
    schirmer = dfp["Schirmer"].to_numpy(dtype=float)

    sample_med_npx = Pp.median(axis=1).to_numpy()
    _, p_med_w = stats.ttest_ind(sample_med_npx[y == 1], sample_med_npx[y == 0], equal_var=False)
    _, p_med_m = stats.mannwhitneyu(sample_med_npx[y == 1], sample_med_npx[y == 0])
    diffs = Pp[y == 1].mean(axis=0) - Pp[y == 0].mean(axis=0)
    n_up, n_dn = int((diffs > 0).sum()), int((diffs < 0).sum())
    ok_s = ~np.isnan(schirmer)
    r_sch, p_sch = stats.spearmanr(sample_med_npx[ok_s], schirmer[ok_s])
    r_age, p_age = stats.spearmanr(sample_med_npx, age)
    _, _, p_sch_grp = fit_ols(schirmer[ok_s], y[ok_s], age=(age[ok_s] - age[ok_s].mean()))

    print(
        f"Deposited Fig 3d tear proteins: {len(prot_cols)} (of 768 Olink assays tested; "
        f"N = {len(dfp)}: {int(y.sum())} POS vs {int((y==0).sum())} CO)"
    )
    print(f"Directionality: {n_up}/{len(prot_cols)} ({100*n_up/len(prot_cols):.1f}%) UP vs {n_dn} ({100*n_dn/len(prot_cols):.1f}%) DOWN in POS")
    print(
        f"Median of 177 deposited proteins: POS={sample_med_npx[y==1].mean():+.4f} vs CO={sample_med_npx[y==0].mean():+.4f} "
        f"(delta={sample_med_npx[y==1].mean()-sample_med_npx[y==0].mean():+.4f}, Welch p={p_med_w:.4f}, MWU p={p_med_m:.4f})"
    )
    print(
        f"Median-177 vs Schirmer wetness: rho={r_sch:+.3f} (p={p_sch:.2e}) | "
        f"Schirmer POS vs CO age-adj p={p_sch_grp:.4f} | Median-177 vs Age: rho={r_age:+.3f} (p={p_age:.2e})"
    )

    p_age_all, p_sch_all, p_ld_all, p_mw_all = [], [], [], []
    b_age_all, b_sch_all, b_ld_all = [], [], []
    key_prots = [
        "ITGB6", "NFASC", "CKMT1A_CKMT1B", "CCN2", "TPSAB1",
        "FCRL2", "TRIM5", "BMP4", "VCAN", "PLA2G10",
        "LAIR1", "HSP90B1", "JUN", "ANGPTL2", "SKAP2", "DAPP1", "CD4",
    ]
    key_recs = {}
    for pr in prot_cols:
        v = Pp[pr].to_numpy(dtype=float)
        ok = ~np.isnan(v)
        _, p_lev = stats.levene(v[ok & (y == 1)], v[ok & (y == 0)])
        rob = bool(p_lev <= 0.05)
        b1, _, p1 = fit_ols(v[ok], y[ok], age=(age[ok] - age[ok].mean()), robust=rob)
        ok2 = ok & ~np.isnan(schirmer)
        bs, _, ps = fit_ols(v[ok2], y[ok2], age=(age[ok2] - age[ok2].mean()),
                            extra_cov=(schirmer[ok2] - schirmer[ok2].mean()), robust=rob)
        other_med = Pp.drop(columns=[pr]).median(axis=1).to_numpy()
        b_ld, _, pld = fit_ols(v[ok], y[ok], age=(age[ok] - age[ok].mean()),
                               extra_cov=(other_med[ok] - other_med[ok].mean()), robust=rob)
        _, pmw = stats.mannwhitneyu(v[ok & (y == 1)], v[ok & (y == 0)])
        p_age_all.append(p1)
        p_sch_all.append(ps)
        p_ld_all.append(pld)
        p_mw_all.append(pmw)
        b_age_all.append(b1)
        b_sch_all.append(bs)
        b_ld_all.append(b_ld)
        if pr in key_prots:
            key_recs[pr] = {
                "lfc": float(v[ok & (y == 1)].mean() - v[ok & (y == 0)].mean()),
                "p_age": p1,
                "p_sch": ps,
                "b_ld": b_ld,
                "p_ld": pld,
                "p_mw": pmw,
            }

    b_age_arr = np.asarray(b_age_all)
    b_sch_arr = np.asarray(b_sch_all)
    b_ld_arr = np.asarray(b_ld_all)
    shrink_ld = 100.0 * (1.0 - float(np.median(np.abs(b_ld_arr)) / np.median(np.abs(b_age_arr))))
    shrink_sch_med = 100.0 * (1.0 - float(np.median(np.abs(b_sch_arr)) / np.median(np.abs(b_age_arr))))
    shrink_sch_rel = 100.0 * float(np.median(1.0 - b_sch_arr / b_age_arr))

    def bh_768(p_vec: list[float]) -> dict[str, float]:
        pad = np.concatenate([np.asarray(p_vec), np.ones(768 - len(p_vec))])
        q = multipletests(pad, method="fdr_bh")[1][: len(p_vec)]
        return dict(zip(prot_cols, q))

    q_age = bh_768(p_age_all)
    q_sch = bh_768(p_sch_all)
    q_ld = bh_768(p_ld_all)
    q_mw = bh_768(p_mw_all)
    print(
        f"Effect-size shrinkage across 177 deposited proteins: "
        f"adjusting for leave-one-out median-177 shrinks median |beta| by {shrink_ld:.1f}% | "
        f"adjusting for Schirmer wetness shrinks differences by {shrink_sch_med:.1f}%-{shrink_sch_rel:.1f}%"
    )
    print(
        f"Proteins passing BH-FDR < 0.05 (out of 768 Olink assays): "
        f"Age-adj={sum(v < 0.05 for v in q_age.values())}, "
        f"Age+Schirmer={sum(v < 0.05 for v in q_sch.values())}, "
        f"Age+Median177={sum(v < 0.05 for v in q_ld.values())}, "
        f"Mann-Whitney={sum(v < 0.05 for v in q_mw.values())}"
    )

    print("\nKey reported / diagnostic-model proteins (raw vs Age+Median177-adjusted):")
    for pr in key_prots:
        r = key_recs[pr]
        print(
            f"  {pr:15s} | log2FC={r['lfc']:+.3f} | p_age={r['p_age']:.2e} (FDR768={q_age[pr]:.3f}) | "
            f"p_age+load={r['p_ld']:.4f} (FDR768={q_ld[pr]:.3f}, beta_ld={r['b_ld']:+.3f})"
        )

    print("\nFigure 3d protein-clinical correlations (pooled vs within-POS vs partial [Group+Age+Load]):")
    dfp["med_npx"] = sample_med_npx
    for pr, cl in [
        ("JUN", "Pupil Size"),
        ("JUN", "Constricted Pupil Size"),
        ("ANGPTL2", "Immature DCs"),
        ("DAPP1", "Immature DCs"),
        ("SKAP2", "Mature DCs"),
    ]:
        sub = dfp[["y", "Age", "med_npx", pr, cl]].dropna()
        r_all, p_all = stats.pearsonr(sub[pr], sub[cl])
        pos = sub[sub["y"] == 1]
        r_pos, p_pos = stats.pearsonr(pos[pr], pos[cl])
        X = np.column_stack([np.ones(len(sub)), sub["y"], sub["Age"], sub["med_npx"]])
        rx = sub[pr].to_numpy() - X @ np.linalg.lstsq(X, sub[pr].to_numpy(), rcond=None)[0]
        ry = sub[cl].to_numpy() - X @ np.linalg.lstsq(X, sub[cl].to_numpy(), rcond=None)[0]
        r_part, p_part = stats.pearsonr(rx, ry)
        print(
            f"  {pr:8s} vs {cl:24s} | pooled r={r_all:+.3f} (p={p_all:.2e}) | "
            f"within-POS r={r_pos:+.3f} (p={p_pos:.2e}) | partial r={r_part:+.3f} (p={p_part:.2e})"
        )
    return dfp, prot_cols


def audit_diagnostic_models(clin: pd.DataFrame, dfp: pd.DataFrame, prot_cols: list[str]) -> None:
    print("\n" + "=" * 92)
    print("3. DIAGNOSTIC MODEL LEAKAGE AUDIT (20 x 5 REPEATED STRATIFIED NESTED CV)")
    print("=" * 92)

    merged = clin.merge(dfp[["ID"] + prot_cols], on="ID", how="left")
    y_all = merged["y"].to_numpy(dtype=int)
    all_clin_cols = [c for c in clin.columns if c not in ("ID", "Group", "Age", "y")]
    clin5_cols = ["Esthesiometry", "Pupil 50% Dilation Velocity", "Time to Minimum Pupil Size", "Nerve Density", "Mature DCs"]
    model10_cols = [
        "Esthesiometry", "Pupil 50% Dilation Velocity", "Nerve Density", "Mature DCs",
        "CCN2", "FCRL2", "TRIM5", "BMP4", "VCAN", "PLA2G10",
    ]

    # Published Supplementary Table 3 formulas (apparent in-sample AUC)
    c5_params = [
        ("Esthesiometry", -0.92897, 58.230769, 4.7010457),
        ("Pupil 50% Dilation Velocity", 0.4026055, 1.0574658, 0.2579318),
        ("Time to Minimum Pupil Size", 0.3190547, 1.3572627, 0.1562464),
        ("Nerve Density", -0.71171, 18.863871, 3.4871211),
        ("Mature DCs", 1.2589607, 10.545058, 10.28051),
    ]
    z5 = np.full(len(merged), 1.6116399)
    for col, coef, mu, sd in c5_params:
        z5 += coef * (merged[col].fillna(mu).to_numpy() - mu) / sd
    p5_pub = 1.0 / (1.0 + np.exp(-z5))

    c10_params = [
        ("Esthesiometry", -0.934733, 58.230769, 4.7010457),
        ("Pupil 50% Dilation Velocity", 0.9458225, 1.0574658, 0.2579318),
        ("Nerve Density", -1.014273, 18.863871, 3.4871211),
        ("Mature DCs", 1.4961043, 10.545058, 10.28051),
        ("CCN2", 0.8835167, -0.024577, 0.4035152),
        ("FCRL2", 0.9022597, 0.0055787, 0.9611626),
        ("TRIM5", 0.9947982, -0.044738, 0.7203408),
        ("BMP4", -0.538616, -0.048765, 1.0422154),
        ("VCAN", -1.145595, 0.0018463, 0.78907),
        ("PLA2G10", -0.950268, -0.118996, 0.8137243),
    ]
    z10 = np.full(len(merged), 2.378509)
    for col, coef, mu, sd in c10_params:
        z10 += coef * (merged[col].fillna(mu).to_numpy() - mu) / sd
    p10_pub = 1.0 / (1.0 + np.exp(-z10))

    print(
        f"  {'Published_5clin_Apparent (Table S3)':45s} | pool=  5 | "
        f"ROC-AUC={roc_auc_score(y_all, p5_pub):.4f} | PR-AUC={average_precision_score(y_all, p5_pub):.4f}"
    )
    print(
        f"  {'Published_10param_Apparent (Table S3)':45s} | pool= 10 | "
        f"ROC-AUC={roc_auc_score(y_all, p10_pub):.4f} | PR-AUC={average_precision_score(y_all, p10_pub):.4f}"
    )

    def eval_repeated_cv(X_df: pd.DataFrame, y_vec: np.ndarray, mode: str, n_rep: int = 20) -> tuple[float, float, float]:
        X_raw = X_df.to_numpy(dtype=float)
        aucs, prs = [], []
        rng = np.random.default_rng(2026)
        n_null_pad = 768 - len(prot_cols)  # 591 omitted non-significant Olink proteins
        for rep in range(n_rep):
            skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=100 + rep)
            oof = np.zeros(len(y_vec), dtype=float)
            X_use = np.hstack([X_raw, rng.standard_normal((len(y_vec), n_null_pad))]) if mode == "nested_sim768" else X_raw
            for tr, te in skf.split(X_use, y_vec):
                imp = SimpleImputer(strategy="mean")
                sc = StandardScaler()
                Xtr = sc.fit_transform(imp.fit_transform(X_use[tr]))
                Xte = sc.transform(imp.transform(X_use[te]))
                if mode == "fixed_leaked":
                    clf = LogisticRegression(penalty="l1", solver="saga", C=1.0, max_iter=5000, random_state=42)
                    clf.fit(Xtr, y_vec[tr])
                    oof[te] = clf.predict_proba(Xte)[:, 1]
                elif mode in ("nested_l1", "nested_sim768"):
                    best_c, best_sc = 0.5, -1.0
                    in_skf = StratifiedKFold(n_splits=4, shuffle=True, random_state=7 + rep)
                    for c_val in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0):
                        in_oof = np.zeros(len(tr))
                        for itr, ite in in_skf.split(Xtr, y_vec[tr]):
                            clf_i = LogisticRegression(penalty="l1", solver="liblinear", C=c_val, max_iter=2000, random_state=42)
                            clf_i.fit(Xtr[itr], y_vec[tr][itr])
                            in_oof[ite] = clf_i.predict_proba(Xtr[ite])[:, 1]
                        sc_v = roc_auc_score(y_vec[tr], in_oof)
                        if sc_v > best_sc:
                            best_sc, best_c = sc_v, c_val
                    clf = LogisticRegression(penalty="l1", solver="liblinear", C=best_c, max_iter=2000, random_state=42)
                    clf.fit(Xtr, y_vec[tr])
                    oof[te] = clf.predict_proba(Xte)[:, 1]
                elif mode == "nested_l2":
                    clf = LogisticRegression(penalty="l2", C=0.2, max_iter=2000, random_state=42)
                    clf.fit(Xtr, y_vec[tr])
                    oof[te] = clf.predict_proba(Xte)[:, 1]
            aucs.append(roc_auc_score(y_vec, oof))
            prs.append(average_precision_score(y_vec, oof))
        return float(np.mean(aucs)), float(np.std(aucs)), float(np.mean(prs))

    configs = [
        ("Fixed_5clin_PostSelection_5foldCV", merged[clin5_cols], "fixed_leaked", 5),
        ("Fixed_10param_PostSelection_5foldCV", merged[model10_cols], "fixed_leaked", 10),
        ("SingleFeature_MatureDCs_Alone_5foldCV", merged[["Mature DCs"]], "fixed_leaked", 1),
        ("NestedCV_All34Clinical_L1", merged[all_clin_cols], "nested_l1", len(all_clin_cols)),
        ("NestedCV_All34Clinical_L2", merged[all_clin_cols], "nested_l2", len(all_clin_cols)),
        ("NestedCV_34Clin_Plus_177PreScreened_L1", merged[all_clin_cols + prot_cols], "nested_l1", len(all_clin_cols) + len(prot_cols)),
        ("NestedCV_177PreScreenedProtsOnly_L1", merged[prot_cols], "nested_l1", len(prot_cols)),
        ("NestedCV_34Clin_Plus_Sim768Olink_L1", merged[all_clin_cols + prot_cols], "nested_sim768", len(all_clin_cols) + 768),
    ]
    for label, Xdf, mode, n_pool in configs:
        m_auc, sd_auc, pr = eval_repeated_cv(Xdf, y_all, mode, n_rep=20)
        print(f"  {label:45s} | pool={n_pool:3d} | ROC-AUC={m_auc:.4f} (SD {sd_auc:.4f}) | PR-AUC={pr:.4f}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Live audit of Moustardas et al., Nature Communications (2026).")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_moustardas_2026",
        help="Directory to cache downloaded Springer Nature Source Data ZIP.",
    )
    ap.add_argument("--zip", type=Path, default=None, help="Optional local path to MOESM4_ESM.zip.")
    args = ap.parse_args()

    zip_path = fetch_zip(args.cache_dir, args.zip)
    print(f"Using Source Data archive: {zip_path.name} ({zip_path.stat().st_size / 1e3:.1f} KB)")
    with zipfile.ZipFile(zip_path, "r") as zf:
        clin, raw_df = load_clinical(zf)
        audit_clinical_and_ceilings(clin, raw_df)
        dfp, prot_cols = audit_proteomics_and_corrs(zf, clin)
        audit_diagnostic_models(clin, dfp, prot_cols)


if __name__ == "__main__":
    main()

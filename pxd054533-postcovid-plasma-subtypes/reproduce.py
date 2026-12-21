#!/usr/bin/env python3
"""
Plain-English Audit of Liu, Yang et al. (2025, PXD054533 / PMC11984345) Post-COVID Plasma Subtypes
==================================================================================================
Target publication & open-access supplement:
  - Liu, Yang et al., Journal of Medical Virology (2025), PMC11984345,
    ProteomeXchange PXD054533 / iProX IPX0007689000.
  - 442 clinical plasma DIA LC-MS/MS runs (663 proteins) across acute
    hospitalization (HO), 6-month (F1), 12-month (F2), and healthy controls (HC).

What this script fetches live (official NCBI PMC Open Access S3 mirror; ~4 MB, ~8 s):
  - JMV-97-e70203-s010.xlsx (663 x 442 protein matrix)
  - JMV-97-e70203-s011.xlsx (Table S9: 138 NMF subtype signature proteins)
  - JMV-97-e70203-s013.xlsx (clinical demographics & 19 follow-up symptoms)
  - JMV-97-e70203-s014.xlsx (NMF subtype labels S1 / S2 / S3)

What each step tests (zero hardcoded headline numbers):
  STEP 1 — Donor deduplication audit (442 plasma draws = 226 unique donors:
           160 paired 6m<->12m JYT, 44 longitudinal SC, 22 unannotated HC) and
           global-matrix-minimum floor imputation audit (1.781140 across 12.75%
           of all matrix entries).
  STEP 2 — NMF S1/S2/S3 subtype audit: PC1 coupling to platelet markers and
           missingness, donor-grouped 5-fold CV AUC predicting S3 from
           PLT_score + frac_imputed alone, Table S9 platelet-correlation share,
           and covariate-adjusted symptom check across all 21 outcomes.
  STEP 3 — Non-imputed within-convalescent symptom screens (replacing 1.781140
           floor cells with NaN across F1 [6m] & F2 [12m] Fatigue, Muscle
           Weakness, Multi-3-Symptom, and Symptom Count), plus explicit audit
           of the imputed CSF1R floor-imputation artifact.
  STEP 4 — Headline 12-month complement/coagulation proteins (C1QA, C1QB, C2,
           CFH, CFHR1, F10): asymptomatic recovered vs HC check, symptomatic vs
           asymptomatic F2 check, and same-timepoint SC vs JYT inter-site
           offset check.

Privacy & reproducibility:
  Research use only (no clinical advice). Raw sample/donor identifiers are used
  strictly in memory for table alignment and are never printed.
"""

from __future__ import annotations

import argparse
import os
import re
import tempfile
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

PMC_S3_BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11984345.1"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> Path:
    """Download a public file with 3-attempt exponential backoff."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def norm_id(x: object) -> str:
    return re.sub(r"[-\s]+", "_", str(x).strip())


def bh_fdr(pvals: np.ndarray | list[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() > 0:
        q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def mean_panel_z(expr_df: pd.DataFrame, genes: list[str]) -> pd.Series:
    present = [g for g in genes if g in expr_df.index]
    sub = expr_df.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=1), axis=0)
    return z.mean(axis=0)


def ols_hc3(y: np.ndarray, X_df: pd.DataFrame, target: str, min_extra: int = 5) -> tuple[float, float, int]:
    df = X_df.copy()
    df["_y"] = np.asarray(y, dtype=float)
    df = df.dropna()
    n = len(df)
    if n < df.shape[1] + min_extra or df[target].nunique() < 2:
        return np.nan, np.nan, n
    X = sm.add_constant(df.drop(columns=["_y"]).astype(float), has_constant="add")
    try:
        fit = sm.OLS(df["_y"].values, X).fit(cov_type="HC3")
        return float(fit.params[target]), float(fit.pvalues[target]), n
    except Exception:
        return np.nan, np.nan, n


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of PXD054533 / PMC11984345 post-COVID plasma subtypes.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="pxd054533_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 94)
        print("AUDIT: Liu, Yang et al. (2025, PXD054533 / PMC11984345) Post-COVID Plasma Proteomic Subtypes")
        print("=" * 94)

        p_s10 = fetch_cached(f"{PMC_S3_BASE}/JMV-97-e70203-s010.xlsx", cache_dir / "s010.xlsx")
        p_s11 = fetch_cached(f"{PMC_S3_BASE}/JMV-97-e70203-s011.xlsx", cache_dir / "s011.xlsx")
        p_s13 = fetch_cached(f"{PMC_S3_BASE}/JMV-97-e70203-s013.xlsx", cache_dir / "s013.xlsx")
        p_s14 = fetch_cached(f"{PMC_S3_BASE}/JMV-97-e70203-s014.xlsx", cache_dir / "s014.xlsx")

        s10 = pd.read_excel(p_s10, header=1)
        s11 = pd.read_excel(p_s11, header=1)
        s13 = pd.read_excel(p_s13, sheet_name="Symptoms at follow-up", header=2)
        s14 = pd.read_excel(p_s14, header=1)

        raw_cols = [norm_id(c) for c in s10.columns[2:]]
        s10.columns = ["Protein", "Gene"] + raw_cols
        s10["Gene_u"] = s10["Gene"].astype(str).str.upper().str.strip()
        s13["norm_id"] = s13["Sample ID"].map(norm_id)
        s14["norm_id"] = s14["Sample name"].map(norm_id)

        meta = pd.DataFrame({"_raw": raw_cols, "anon": [f"PL_{i+1:03d}" for i in range(len(raw_cols))]})
        meta = meta.merge(s13, left_on="_raw", right_on="norm_id", how="left")
        meta = meta.merge(s14[["norm_id", "NMF Subtype"]], left_on="_raw", right_on="norm_id", how="left")
        meta["group"] = meta["Follow-up"].fillna("HC")

        def parse_donor(rid: str) -> tuple[str, str]:
            parts = rid.split("_")
            if parts[0] == "HC":
                return "HC", rid
            if parts[0] in ("JYT6", "JYT12"):
                return "JYT", f"JYT_{parts[1]}"
            return "SC", parts[0]

        parsed = meta["_raw"].map(parse_donor)
        meta["cohort"] = [p[0] for p in parsed]
        raw_d = [p[1] for p in parsed]
        d_map = {d: f"D{i+1:03d}" for i, d in enumerate(sorted(set(raw_d)))}
        meta["donor_id"] = [d_map[d] for d in raw_d]
        meta["is_SC"] = (meta["cohort"] == "SC").astype(int)

        sev_map = {"moderate": 0, "severe": 1, "severe-died": 1, "critical": 2, "critical-died": 2}
        meta["sev_severe_plus"] = (meta["Severity"].map(sev_map) >= 1).astype(float)
        meta.loc[meta["Severity"].isna(), "sev_severe_plus"] = np.nan
        meta["sex_male"] = meta["Sex"].map({"M": 1.0, "F": 0.0})
        meta["Age"] = pd.to_numeric(meta["Age"], errors="coerce")
        meta["days_onset"] = pd.to_numeric(meta["Days from syptoms onset"], errors="coerce")

        symp_raw = [c for c in s13.columns if "follow-up" in str(c).lower() and str(c).strip().lower() != "follow-up"]
        symp_clean = []
        for c in symp_raw:
            short = re.sub(r"[\s\n]+_?follow-up", "", str(c), flags=re.I).strip().lower().replace(" ", "_")
            cn = f"sym_{short}"
            meta[cn] = pd.to_numeric(meta[c], errors="coerce")
            symp_clean.append(cn)

        bin_sym = pd.DataFrame({c: (meta[c] > 0).astype(float).where(meta[c].notna()) for c in symp_clean})
        meta["sym_count_all19"] = bin_sym.sum(axis=1, min_count=1)
        mecfs9 = [c for c in ["sym_fatigue", "sym_myalgia", "sym_muscle", "sym_sleep", "sym_headache", "sym_dizziness", "sym_palpitation", "sym_mmrc", "sym_pain"] if c in bin_sym.columns]
        meta["sym_count_mecfs9"] = bin_sym[mecfs9].sum(axis=1, min_count=1)
        meta["lc_any_sym"] = (meta["sym_count_all19"] >= 1).astype(float).where(meta["sym_count_all19"].notna())
        meta["lc_multi3_sym"] = (meta["sym_count_all19"] >= 3).astype(float).where(meta["sym_count_all19"].notna())
        meta["lc_fatigue"] = (meta["sym_fatigue"] > 0).astype(float).where(meta["sym_fatigue"].notna())
        meta["lc_muscle"] = (meta["sym_muscle"] > 0).astype(float).where(meta["sym_muscle"].notna())

        expr = s10[raw_cols].copy()
        expr.columns = meta["anon"].values
        expr.index = s10["Gene_u"].values

        # STEP 1: Donor structure & global-minimum floor imputation
        print("\n[STEP 1] Longitudinal Donor Structure & Global-Matrix-Minimum Imputation Audit")
        n_jyt_d = meta.loc[meta["cohort"] == "JYT", "donor_id"].nunique()
        n_sc_d = meta.loc[meta["cohort"] == "SC", "donor_id"].nunique()
        n_hc_d = meta.loc[meta["cohort"] == "HC", "donor_id"].nunique()
        print(
            f"  Matrix: {expr.shape[0]} proteins x {expr.shape[1]} draws from ONLY {meta['donor_id'].nunique()} unique donors "
            f"({n_jyt_d} paired JYT [{int((meta['cohort']=='JYT').sum())} draws], {n_sc_d} longitudinal SC [{int((meta['cohort']=='SC').sum())} draws], "
            f"{n_hc_d} unannotated HC [Age/Sex missing in {int(meta.loc[meta['group']=='HC','Age'].isna().sum())}/{n_hc_d}])"
        )

        gmin = float(expr.values.min())
        n_gmin = int((expr.values == gmin).sum())
        n_p_gmin = int((expr.eq(gmin).sum(axis=1) >= 1).sum())
        row_mins = expr.min(axis=1)
        n_ties = expr.eq(row_mins, axis=0).sum(axis=1)
        is_imp = n_ties >= 2
        print(
            f"  Global minimum floor ({gmin:.6f}): {n_gmin:,}/{expr.size:,} cells ({100.0 * n_gmin / expr.size:.2f}%) "
            f"across {n_p_gmin}/{len(expr)} proteins ({int(is_imp.sum())} with >=2 ties, {int((n_ties >= 5).sum())} with >=5 ties)"
        )

        # Build QC panels (non-circular; F13A1 excluded from PLT_score)
        plt_genes = ["PF4", "PPBP", "THBS1", "TUBB1", "TAGLN2", "FERMT3", "TLN1", "VCL", "PLEK", "MYL9", "TPM4", "ACTB", "FLNA"]
        rbc_genes = ["HBB", "HBD", "CA1", "CA2", "PRDX2", "SPTA1", "ANK1", "BLVRB"]
        fib_genes = ["FGA", "FGB", "FGG"]

        imp_mask = expr.loc[is_imp].eq(row_mins.loc[is_imp], axis=0)
        meta["frac_imputed"] = imp_mask.sum(axis=0).values / len(expr)
        meta["all_median"] = expr.median(axis=0).values
        meta["complete_median"] = expr.loc[~is_imp].median(axis=0).values
        meta["PLT_score"] = mean_panel_z(expr, plt_genes).values
        meta["RBC_score"] = mean_panel_z(expr, rbc_genes).values
        meta["FIB_score"] = mean_panel_z(expr, fib_genes).values

        # STEP 2: NMF S1/S2/S3 subtype audit & symptom check
        print("\n[STEP 2] Published NMF Subtypes (S1 / S2 / S3): Platelet + Missingness Coupling & Symptom Check")
        X_s = (expr.values.T - expr.values.T.mean(0)) / expr.values.T.std(0, ddof=1)
        pca = PCA(n_components=3).fit(X_s)
        pc1 = pca.transform(X_s)[:, 0]
        r_pc1_plt = float(stats.spearmanr(pc1, meta["PLT_score"])[0])
        r_pc1_imp = float(stats.spearmanr(pc1, meta["frac_imputed"])[0])
        print(f"  PC1 ({100.0 * pca.explained_variance_ratio_[0]:.1f}% variance): Spearman rho(PLT_score) = {r_pc1_plt:+.3f}, rho(frac_imputed) = {r_pc1_imp:+.3f}")

        sub_nmf = meta[meta["NMF Subtype"].notna()].copy()
        for st in ["S1", "S2", "S3"]:
            s_sub = sub_nmf[sub_nmf["NMF Subtype"] == st]
            print(
                f"    Subtype {st} (n={len(s_sub):3d}): mean PLT_score={s_sub['PLT_score'].mean():+.3f}, "
                f"frac_imputed={100.0 * s_sub['frac_imputed'].mean():4.1f}%, median={s_sub['all_median'].mean():.2f}"
            )

        gkf = GroupKFold(n_splits=5)
        y_s3 = (sub_nmf["NMF Subtype"] == "S3").astype(int).values
        y_s1 = (sub_nmf["NMF Subtype"] == "S1").astype(int).values
        grps = sub_nmf["donor_id"].values
        qc6 = ["PLT_score", "RBC_score", "FIB_score", "frac_imputed", "complete_median", "all_median"]
        oof_s3_2, oof_s3_6, oof_s1_6 = np.zeros(len(sub_nmf)), np.zeros(len(sub_nmf)), np.zeros(len(sub_nmf))
        for tr, te in gkf.split(sub_nmf[qc6].values, y_s3, grps):
            oof_s3_2[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(
                sub_nmf[["PLT_score", "frac_imputed"]].values[tr], y_s3[tr]
            ).predict_proba(sub_nmf[["PLT_score", "frac_imputed"]].values[te])[:, 1]
            oof_s3_6[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(
                sub_nmf[qc6].values[tr], y_s3[tr]
            ).predict_proba(sub_nmf[qc6].values[te])[:, 1]
            oof_s1_6[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(
                sub_nmf[qc6].values[tr], y_s1[tr]
            ).predict_proba(sub_nmf[qc6].values[te])[:, 1]
        print(
            f"  Donor-grouped 5-fold CV AUC predicting 'S3': PLT+frac_imputed ALONE = {roc_auc_score(y_s3, oof_s3_2):.4f} "
            f"(6 QC metrics = {roc_auc_score(y_s3, oof_s3_6):.4f}; S1 vs rest = {roc_auc_score(y_s1, oof_s1_6):.4f})"
        )

        s11_genes = [g for g in s11["Gene symbol"].dropna().astype(str).str.split().str[0].str.upper() if g in expr.index]
        r_plt_s11 = np.array([abs(float(stats.spearmanr(expr.loc[g].values, meta["PLT_score"].values)[0])) for g in s11_genes])
        print(
            f"  Table S9 NMF signature proteins ({len(s11_genes)} matched): median |rho_PLT| = {np.median(r_plt_s11):.3f}, "
            f"|rho_PLT| > 0.50 = {int((r_plt_s11 > 0.5).sum())}/{len(r_plt_s11)} ({100.0 * (r_plt_s11 > 0.5).mean():.1f}%)"
        )

        sub_f = sub_nmf[sub_nmf["group"].isin(["F1", "F2"])].copy()
        sub_f["is_F2"] = (sub_f["group"] == "F2").astype(int)
        sub_f["is_S2"] = (sub_f["NMF Subtype"] == "S2").astype(int)
        sub_f["is_S3"] = (sub_f["NMF Subtype"] == "S3").astype(int)
        p_s3_list = []
        for sc in symp_clean + ["sym_count_all19", "sym_count_mecfs9"]:
            y_sym = (sub_f[sc] > 0).astype(float).where(sub_f[sc].notna()) if sc in symp_clean else sub_f[sc]
            _, p_s3, _ = ols_hc3(y_sym, sub_f[["is_S2", "is_S3", "Age", "sex_male", "sev_severe_plus", "is_F2", "is_SC"]], "is_S3")
            p_s3_list.append(p_s3)
        q_s3 = bh_fdr(p_s3_list)
        print(
            f"  Covariate-adjusted S3 vs S1 symptom links ({len(p_s3_list)} outcomes, Age+Sex+Sev+FollowUp+Cohort): "
            f"BH-FDR < 0.05 = {int((q_s3 < 0.05).sum())}/{len(p_s3_list)} (min q = {np.nanmin(q_s3):.4f})"
        )

        # STEP 3: Non-imputed within-convalescent screens & CSF1R floor-imputation check
        print("\n[STEP 3] True Non-Imputed Within-Convalescent Screens (Replacing 1.781140 Floor With NaN)")
        expr_nan = expr.mask(expr == gmin)
        meta_ni = meta.copy()
        meta_ni["frac_imputed"] = expr.eq(gmin).sum(axis=0).values / len(expr)
        comp_p = expr.index[expr.eq(gmin).sum(axis=1) == 0]
        meta_ni["complete_median"] = expr.loc[comp_p].median(axis=0).values
        meta_ni["PLT_score"] = mean_panel_z(expr_nan, plt_genes).values
        meta_ni["RBC_score"] = mean_panel_z(expr_nan, ["HBB", "HBD", "CA1", "CA2", "PRDX2"]).values
        meta_ni["FIB_score"] = mean_panel_z(expr_nan, fib_genes).values

        covs_wc = ["Age", "sex_male", "sev_severe_plus", "days_onset", "is_SC", "PLT_score", "RBC_score", "FIB_score", "frac_imputed", "complete_median"]
        f1 = meta_ni[meta_ni["group"] == "F1"].copy()
        f2 = meta_ni[meta_ni["group"] == "F2"].copy()

        # First verify CSF1R floor-imputation artifact in F2_Fatigue
        csf_raw_f2 = expr.loc["CSF1R", f2["anon"]].values
        csf_nan_f2 = expr_nan.loc["CSF1R", f2["anon"]].values
        fat_mask = f2["lc_fatigue"].values == 1
        n_fl_pos = int((csf_raw_f2[fat_mask] == gmin).sum())
        n_fl_neg = int((csf_raw_f2[~fat_mask] == gmin).sum())
        _, p_csf_mwu = stats.mannwhitneyu(csf_nan_f2[fat_mask & np.isfinite(csf_nan_f2)], csf_nan_f2[(~fat_mask) & np.isfinite(csf_nan_f2)])
        _, p_csf_adj, _ = ols_hc3(csf_nan_f2, f2[["lc_fatigue"] + covs_wc], "lc_fatigue", min_extra=8)
        print(
            f"  CSF1R in F2_Fatigue (12m): floor-imputed cells = {n_fl_pos}/{int(fat_mask.sum())} Fatigue+ vs "
            f"{n_fl_neg}/{int((~fat_mask).sum())} Fatigue- -> non-imputed MWU p = {p_csf_mwu:.4f}, FullQC p = {p_csf_adj:.4f}"
        )

        for cname, sub_df, outc in [
            ("F1_Fatigue (6m, n=196)", f1, "lc_fatigue"),
            ("F2_Fatigue (12m, n=181)", f2, "lc_fatigue"),
            ("F1_MuscleWeak (6m)", f1, "lc_muscle"),
            ("F2_MuscleWeak (12m)", f2, "lc_muscle"),
            ("F1_Multi3Sym (6m)", f1, "lc_multi3_sym"),
            ("F2_Multi3Sym (12m)", f2, "lc_multi3_sym"),
            ("F2_SymCount (12m)", f2, "sym_count_all19"),
        ]:
            samps = sub_df["anon"].values
            ps, gs = [], []
            for g in expr_nan.index:
                yv = expr_nan.loc[g, samps].values
                sd = np.nanstd(yv, ddof=1)
                yz = (yv - np.nanmean(yv)) / sd if (np.isfinite(sd) and sd > 0) else yv
                _, p_v, _ = ols_hc3(yz, sub_df[[outc] + covs_wc], outc, min_extra=8)
                ps.append(p_v)
                gs.append(g)
            p_arr = np.array(ps, dtype=float)
            q_arr = bh_fdr(p_arr)
            imin = int(np.nanargmin(p_arr))
            print(
                f"  {cname:24s}: tested={int(np.isfinite(p_arr).sum()):3d} | BH q<0.05={int((q_arr < 0.05).sum()):2d} | "
                f"min_q={q_arr[imin]:.4f} (top={gs[imin]}, p={p_arr[imin]:.4g})"
            )

        # STEP 4: Headline complement/coagulation proteins (Asymptomatic vs HC & SC vs JYT batch check)
        print("\n[STEP 4] Headline 12-Month Complement/Coagulation Proteins: Asymptomatic Recovery & Site-Batch Check")
        f2_s = meta[meta["group"] == "F2"].copy()
        hc_s = meta[meta["group"] == "HC"].copy()
        d_f2_hc = expr[f2_s["anon"]].mean(axis=1) - expr[hc_s["anon"]].mean(axis=1)
        plt_r_vec = pd.Series([stats.spearmanr(expr.loc[g], meta["PLT_score"])[0] for g in expr.index], index=expr.index)
        imp_r_vec = pd.Series([stats.spearmanr(expr.loc[g], meta["frac_imputed"])[0] for g in expr.index], index=expr.index)
        print(
            f"  Proteome-wide F2_vs_HC alignment (663 proteins; descriptive rho, no independence p claimed): "
            f"rho(PLT_score) = {stats.spearmanr(d_f2_hc, plt_r_vec)[0]:+.3f}, rho(frac_imputed) = {stats.spearmanr(d_f2_hc, imp_r_vec)[0]:+.3f}"
        )

        f2_asy_hc = meta[(meta["group"] == "HC") | ((meta["group"] == "F2") & (meta["lc_any_sym"] == 0))].copy()
        f2_asy_hc["is_case"] = (f2_asy_hc["group"] == "F2").astype(int)
        rows_hl = []
        for g in ["C1QA", "C1QB", "C2", "CFH", "CFHR1", "F10", "DCD"]:
            if g not in expr.index:
                continue
            y_ah = expr.loc[g, f2_asy_hc["anon"]].values
            y_ah_z = (y_ah - np.mean(y_ah)) / np.std(y_ah, ddof=1)
            b_asy, p_asy, _ = ols_hc3(y_ah_z, f2_asy_hc[["is_case"]], "is_case")

            y_f2 = expr.loc[g, f2_s["anon"]].values
            y_f2_z = (y_f2 - np.mean(y_f2)) / np.std(y_f2, ddof=1)
            b_sym, p_sym, _ = ols_hc3(y_f2_z, f2_s[["lc_any_sym"] + covs_wc], "lc_any_sym")
            b_sc, p_sc, _ = ols_hc3(y_f2_z, f2_s[["is_SC", "Age", "sex_male", "sev_severe_plus", "PLT_score", "RBC_score", "FIB_score", "frac_imputed", "complete_median"]], "is_SC")
            rows_hl.append(
                dict(
                    Gene=g,
                    F2_Asymp_vs_HC_SD=round(b_asy, 3),
                    p_Asymp_vs_HC=round(p_asy, 5),
                    F2_Sym_vs_Asymp_SD=round(b_sym, 3),
                    p_Sym_vs_Asymp=round(p_sym, 4),
                    SC_vs_JYT_12m_SD=round(b_sc, 3),
                    p_SC_vs_JYT=round(p_sc, 5),
                )
            )
        print(pd.DataFrame(rows_hl).to_string(index=False))
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

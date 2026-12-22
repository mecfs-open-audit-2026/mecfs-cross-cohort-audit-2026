#!/usr/bin/env python3
"""
Plain-English Audit of Liu, Yang et al. (2025, PXD054533 / PMC11984345) Post-COVID Plasma Subtypes
==================================================================================================
Target publication & open-access supplement:
  - Liu, Yang et al., Journal of Medical Virology (2025), PMC11984345,
    ProteomeXchange PXD054533 / iProX IPX0007689000.
  - 442 clinical plasma DIA LC-MS/MS runs (663 proteins) across acute
    hospitalization (HO; symptoms not recorded), 6-month (F1), 12-month (F2),
    and 22 healthy controls (HC), from two sub-cohorts at one hospital (JYT, SC).

What this script fetches live (official NCBI PMC Open Access S3 mirror; ~4 MB, ~10 s):
  - JMV-97-e70203-s010.xlsx (663 x 442 protein matrix)
  - JMV-97-e70203-s011.xlsx (Table S9: 138 NMF subtype signature proteins)
  - JMV-97-e70203-s013.xlsx (clinical demographics & 19 follow-up symptoms)
  - JMV-97-e70203-s014.xlsx (NMF subtype labels S1 / S2 / S3)

What each step tests (zero hardcoded headline numbers):
  STEP 1 — Donor structure inferred from sample names (442 draws = 226 inferred
           donors; checking sex/age concordance in all 160 paired JYT donors) and
           global-minimum floor imputation audit (1.781140 across 12.75% of cells,
           with measured-median-minus-floor gap distribution).
  STEP 2 — Lead finding: within-donor 6m-to-12m subtype persistence (agreement vs
           chance, Cohen's kappa) and within-donor protein correlation (platelet
           panel vs non-imputed proteins), plus top-30%-CV clustering input audit
           and consensus NMF sensitivity (binary present/absent only, 1 draw per
           donor, and removing all proteins with floor values).
  STEP 3 — Platelet-axis alignment and S3 predictability (PC1 correlations, mean
           scores across HC and S1-S3, 5-fold CV AUC with 95% bootstrap CI and
           shuffled-label range for PLT+imputed, PLT alone, outside-clustering
           platelet proteins alone, grouped vs ungrouped, and Table S9 overlap).
  STEP 4 — Subtype-by-symptom links: BH-FDR on unadjusted 19-symptom chi-square
           tests, plus covariate-adjusted S3-vs-S1 and joint 3-subtype tests
           (HC3 and donor-clustered standard errors across 21 outcomes).
  STEP 5 — Non-imputed within-convalescent screens (replacing 1.781140 floor with
           NaN across 8 F1/F2 symptom endpoints including F1 symptom count raw vs
           ranked), plus audit of our own screen's CSF1R floor-imputation artifact.
  STEP 6 — 12-month complement/coagulation proteins (C1QA, C1QB, C2, CFH, CFHR1,
           F10): asymptomatic recovered vs HC, symptomatic vs asymptomatic F2
           with 95% CIs, and same-timepoint SC vs JYT sub-cohort offsets.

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
from sklearn.cluster import AgglomerativeClustering
from sklearn.decomposition import NMF, PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import adjusted_rand_score, cohen_kappa_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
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


def ols_hc3_ci(y: np.ndarray, X_df: pd.DataFrame, target: str, min_extra: int = 5) -> tuple[float, float, float, float, int]:
    df = X_df.copy()
    df["_y"] = np.asarray(y, dtype=float)
    df = df.dropna()
    n = len(df)
    if n < df.shape[1] + min_extra or df[target].nunique() < 2:
        return np.nan, np.nan, np.nan, np.nan, n
    X = sm.add_constant(df.drop(columns=["_y"]).astype(float), has_constant="add")
    try:
        fit = sm.OLS(df["_y"].values, X).fit(cov_type="HC3")
        ci = fit.conf_int().loc[target]
        return float(fit.params[target]), float(fit.pvalues[target]), float(ci[0]), float(ci[1]), n
    except Exception:
        return np.nan, np.nan, np.nan, np.nan, n


def consensus_nmf_labels(mat: np.ndarray, n_runs: int = 10) -> np.ndarray:
    """Frobenius consensus NMF (k = 3) with average-linkage clustering on co-assignment."""
    n = mat.shape[1]
    co = np.zeros((n, n), dtype=float)
    for seed in range(n_runs):
        model = NMF(n_components=3, init="random", random_state=seed, max_iter=1000).fit(mat)
        lab = model.components_.argmax(axis=0)
        co += (lab[:, None] == lab[None, :]).astype(float)
    co /= float(n_runs)
    return AgglomerativeClustering(n_clusters=3, metric="precomputed", linkage="average").fit_predict(1.0 - co)


def boot_auc_ci(y: np.ndarray, scores: np.ndarray, rng: np.random.Generator, n_boot: int = 2000) -> tuple[float, float, float]:
    obs = float(roc_auc_score(y, scores))
    n = len(y)
    idx_mat = rng.integers(0, n, size=(n_boot, n))
    vals = [float(roc_auc_score(y[idx], scores[idx])) for idx in idx_mat if len(np.unique(y[idx])) == 2]
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return obs, float(lo), float(hi)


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

        # STEP 1: Donor structure inferred from sample names & floor imputation
        print("\n[STEP 1] Donor Structure (Inferred from Sample Names) & Global-Minimum Floor Imputation")
        n_jyt_d = meta.loc[meta["cohort"] == "JYT", "donor_id"].nunique()
        n_sc_d = meta.loc[meta["cohort"] == "SC", "donor_id"].nunique()
        n_hc_d = meta.loc[meta["cohort"] == "HC", "donor_id"].nunique()
        jyt_m = meta[meta["cohort"] == "JYT"]
        piv_sex = jyt_m.pivot(index="donor_id", columns="group", values="Sex")
        piv_age = jyt_m.pivot(index="donor_id", columns="group", values="Age")
        n_sex_ok = int((piv_sex["F1"] == piv_sex["F2"]).sum())
        n_age_ok = int(((piv_age["F2"] - piv_age["F1"]).abs() <= 1).sum())
        print(
            f"  Matrix: {expr.shape[0]} proteins x {expr.shape[1]} draws from {meta['donor_id'].nunique()} donors inferred from sample names "
            f"({n_jyt_d} paired JYT [{int((meta['cohort']=='JYT').sum())} draws; {n_sex_ok}/{len(piv_sex)} sex match, {n_age_ok}/{len(piv_age)} age within 1 yr], "
            f"{n_sc_d} longitudinal SC [{int((meta['cohort']=='SC').sum())} draws], {n_hc_d} HC [per-sample Age/Sex absent in s013.xlsx; Table 1 gives summary])"
        )

        gmin = float(expr.values.min())
        n_gmin = int((expr.values == gmin).sum())
        has_floor = expr.eq(gmin).sum(axis=1) > 0
        n_p_gmin = int(has_floor.sum())
        row_mins = expr.min(axis=1)
        n_ties = expr.eq(row_mins, axis=0).sum(axis=1)
        is_imp = n_ties >= 2
        gaps = np.array([float(np.median(expr.loc[g].values[expr.loc[g].values > gmin]) - gmin) for g in expr.index[has_floor]])
        print(
            f"  Global minimum floor ({gmin:.6f}, disclosed in paper): {n_gmin:,}/{expr.size:,} cells ({100.0 * n_gmin / expr.size:.2f}%) "
            f"across {n_p_gmin}/{len(expr)} proteins ({int(is_imp.sum())} with >=2 ties, {int((n_ties >= 5).sum())} with >=5 ties)"
        )
        print(
            f"  Imputation gap (measured median minus floor across {len(gaps)} proteins): "
            f"min = {gaps.min():.2f}, 5th-95th pct = {np.percentile(gaps, 5):.2f}-{np.percentile(gaps, 95):.2f}, "
            f"median = {np.median(gaps):.2f}, max = {gaps.max():.2f} log2 units"
        )

        # Build marker/QC panels (F13A1 excluded from PLT_score)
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

        # STEP 2: Lead evidence — within-donor persistence & clustering dependence
        print("\n[STEP 2] Lead Finding: Within-Donor 6m-to-12m Subtype Persistence & Clustering Sensitivity")
        piv_st_jyt = jyt_m.pivot(index="donor_id", columns="group", values="NMF Subtype").dropna()
        agree_obs = float((piv_st_jyt["F1"] == piv_st_jyt["F2"]).mean())
        ct_j = pd.crosstab(piv_st_jyt["F1"], piv_st_jyt["F2"])
        agree_exp = float(sum(ct_j.sum(axis=0)[c] * ct_j.sum(axis=1)[c] for c in ct_j.index) / (len(piv_st_jyt) ** 2))
        kap_obs = float(cohen_kappa_score(piv_st_jyt["F1"], piv_st_jyt["F2"]))
        rng = np.random.default_rng(42)
        f1_lbl = piv_st_jyt["F1"].values
        f2_lbl = piv_st_jyt["F2"].values
        kap_perm = [float(cohen_kappa_score(f1_lbl, rng.permutation(f2_lbl))) for _ in range(2000)]
        p_kap = float((sum(k >= kap_obs for k in kap_perm) + 1) / (len(kap_perm) + 1))

        f1_ids = jyt_m[jyt_m["group"] == "F1"].set_index("donor_id")["anon"]
        f2_ids = jyt_m[jyt_m["group"] == "F2"].set_index("donor_id")["anon"]
        cd = sorted(set(f1_ids.index) & set(f2_ids.index))
        e1 = expr[f1_ids.loc[cd].values].values
        e2 = expr[f2_ids.loc[cd].values].values
        rhos_within = np.array([float(stats.spearmanr(e1[i], e2[i])[0]) for i in range(len(expr))])
        plt_idx = [expr.index.get_loc(g) for g in plt_genes if g in expr.index]
        print(
            f"  Same-donor subtype agreement (6m vs 12m, n = {len(piv_st_jyt)} paired JYT donors): "
            f"{100.0 * agree_obs:.1f}% ({int((piv_st_jyt['F1'] == piv_st_jyt['F2']).sum())}/{len(piv_st_jyt)}) vs "
            f"{100.0 * agree_exp:.1f}% by chance (Cohen's kappa = {kap_obs:.3f}, perm p = {p_kap:.3f})"
        )
        print(
            f"  Within-donor 6m-to-12m protein correlation (n = {len(cd)} donors): "
            f"13 platelet proteins median rho = {np.median(rhos_within[plt_idx]):.3f} vs "
            f"{int((~has_floor).sum())} non-imputed proteins median rho = {np.median(rhos_within[~has_floor.values]):.3f}"
        )

        sub_nmf = meta[meta["NMF Subtype"].notna()].copy()
        X_pat = expr[sub_nmf["anon"].values]
        nmf_true = sub_nmf["NMF Subtype"].values
        top199 = (X_pat.std(axis=1) / X_pat.mean(axis=1)).nlargest(int(round(0.30 * len(expr)))).index
        s11_genes = [g for g in s11["Gene symbol"].dropna().astype(str).str.split().str[0].str.upper() if g in expr.index]
        n_top_floor = int((X_pat.loc[top199].eq(gmin).sum(axis=1) > 0).sum())
        pct_top_cells = 100.0 * float(X_pat.loc[top199].eq(gmin).values.mean())
        share_all_floor = 100.0 * float(X_pat.loc[top199].eq(gmin).values.sum() / X_pat.eq(gmin).values.sum())
        plt_out = [g for g in plt_genes if g not in set(top199)]
        print(
            f"  Top-30%-CV clustering set ({len(top199)} proteins; contains {len(set(s11_genes) & set(top199))}/{len(set(s11_genes))} Table S9 signatures): "
            f"{n_top_floor}/{len(top199)} carry floor values ({pct_top_cells:.1f}% of their cells; {share_all_floor:.1f}% of all patient floor cells); "
            f"{len(plt_out)}/{len(plt_genes)} platelet-panel proteins lie OUTSIDE this clustering set"
        )

        ari_full = float(adjusted_rand_score(nmf_true, consensus_nmf_labels(X_pat.loc[top199].values - gmin)))
        ari_bin = float(adjusted_rand_score(nmf_true, consensus_nmf_labels((X_pat.loc[top199].values > gmin).astype(float))))
        aris_1d = []
        for s_1d in range(5):
            sub1 = sub_nmf.groupby("donor_id", group_keys=False).sample(1, random_state=s_1d)
            X1 = expr[sub1["anon"].values]
            t1_cv = (X1.std(axis=1) / X1.mean(axis=1)).nlargest(len(top199)).index
            aris_1d.append(float(adjusted_rand_score(sub1["NMF Subtype"].values, consensus_nmf_labels(X1.loc[t1_cv].values - gmin))))
        X_nf = X_pat.loc[~has_floor]
        t_nf = (X_nf.std(axis=1) / X_nf.mean(axis=1)).nlargest(int(round(0.30 * len(X_nf)))).index
        ari_nf = float(adjusted_rand_score(nmf_true, consensus_nmf_labels(X_nf.loc[t_nf].values - X_nf.loc[t_nf].values.min())))
        print(
            f"  Consensus NMF agreement (ARI vs published subtypes): full top-199 = {ari_full:.3f} | "
            f"present/absent binary pattern alone = {ari_bin:.3f} | "
            f"1 draw/donor (5-seed median, n={sub_nmf['donor_id'].nunique()}) = {np.median(aris_1d):.3f} | "
            f"no-floor proteins only = {ari_nf:.3f}"
        )

        # STEP 3: Platelet-axis alignment & subtype predictability
        print("\n[STEP 3] Platelet-Axis Alignment & Subtype Predictability (Handling vs Biology Undetermined)")
        X_s = (expr.values.T - expr.values.T.mean(0)) / expr.values.T.std(0, ddof=1)
        pca = PCA(n_components=3).fit(X_s)
        pc1 = pca.transform(X_s)[:, 0]
        r_pc1_plt = float(stats.spearmanr(pc1, meta["PLT_score"])[0])
        r_pc1_imp = float(stats.spearmanr(pc1, meta["frac_imputed"])[0])
        print(f"  PC1 ({100.0 * pca.explained_variance_ratio_[0]:.1f}% variance): Spearman rho(PLT_score) = {r_pc1_plt:+.3f}, rho(frac_imputed) = {r_pc1_imp:+.3f}")

        hc_sub = meta[meta["group"] == "HC"]
        print(
            f"    Controls HC (n={len(hc_sub):3d}): mean PLT_score={hc_sub['PLT_score'].mean():+.3f} (highest), "
            f"frac_imputed={100.0 * hc_sub['frac_imputed'].mean():4.1f}%, median={hc_sub['all_median'].mean():.2f}"
        )
        for st in ["S1", "S2", "S3"]:
            s_sub = sub_nmf[sub_nmf["NMF Subtype"] == st]
            print(
                f"    Subtype  {st} (n={len(s_sub):3d}): mean PLT_score={s_sub['PLT_score'].mean():+.3f}, "
                f"frac_imputed={100.0 * s_sub['frac_imputed'].mean():4.1f}%, median={s_sub['all_median'].mean():.2f}"
            )

        sub_nmf["PLT_out12"] = mean_panel_z(expr, plt_out).loc[sub_nmf["anon"].values].values
        y_s3 = (sub_nmf["NMF Subtype"] == "S3").astype(int).values
        y_s1 = (sub_nmf["NMF Subtype"] == "S1").astype(int).values
        grps = sub_nmf["donor_id"].values

        def cv_oof_probs(cols: list[str], y_bin: np.ndarray, grouped: bool = True) -> np.ndarray:
            oof = np.zeros(len(sub_nmf))
            Xm = sub_nmf[cols].values
            splits = GroupKFold(n_splits=5).split(Xm, y_bin, grps) if grouped else StratifiedKFold(n_splits=5, shuffle=True, random_state=42).split(Xm, y_bin)
            for tr, te in splits:
                oof[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(Xm[tr], y_bin[tr]).predict_proba(Xm[te])[:, 1]
            return oof

        a_2g, lo_2g, hi_2g = boot_auc_ci(y_s3, cv_oof_probs(["PLT_score", "frac_imputed"], y_s3, True), rng)
        a_2u, _, _ = boot_auc_ci(y_s3, cv_oof_probs(["PLT_score", "frac_imputed"], y_s3, False), rng)
        a_plt, lo_p, hi_p = boot_auc_ci(y_s3, cv_oof_probs(["PLT_score"], y_s3, True), rng)
        a_p12, lo_12, hi_12 = boot_auc_ci(y_s3, cv_oof_probs(["PLT_out12"], y_s3, True), rng)
        a_s1, _, _ = boot_auc_ci(y_s1, cv_oof_probs(["PLT_score", "frac_imputed"], y_s1, True), rng)
        X2 = sub_nmf[["PLT_score", "frac_imputed"]].values
        gkf_splits = list(GroupKFold(n_splits=5).split(X2, y_s3, grps))
        shuf_aucs = []
        for _ in range(50):
            ys = rng.permutation(y_s3)
            oof = np.zeros(len(ys))
            for tr, te in gkf_splits:
                oof[te] = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(X2[tr], ys[tr]).predict_proba(X2[te])[:, 1]
            shuf_aucs.append(float(roc_auc_score(ys, oof)))
        print(
            f"  5-fold CV AUC predicting 'S3': PLT+frac_imputed = {a_2g:.4f} (95% CI {lo_2g:.3f}-{hi_2g:.3f}; ungrouped = {a_2u:.4f}; "
            f"50 shuffled-label range = {min(shuf_aucs):.3f}-{max(shuf_aucs):.3f})"
        )
        print(
            f"    PLT_score alone = {a_plt:.4f} (95% CI {lo_p:.3f}-{hi_p:.3f}) | "
            f"12 outside-clustering platelet proteins alone = {a_p12:.4f} (95% CI {lo_12:.3f}-{hi_12:.3f}) | S1 vs rest = {a_s1:.4f}"
        )

        r_plt_s11 = np.array([abs(float(stats.spearmanr(expr.loc[g].values, meta["PLT_score"].values)[0])) for g in s11_genes])
        print(
            f"  Table S9 NMF signature proteins ({len(s11_genes)} matched): median |rho_PLT| = {np.median(r_plt_s11):.3f}, "
            f"|rho_PLT| > 0.50 = {int((r_plt_s11 > 0.5).sum())}/{len(r_plt_s11)} ({100.0 * (r_plt_s11 > 0.5).mean():.1f}%)"
        )

        # STEP 4: Subtype-by-symptom links (unadjusted 19 + adjusted 21, S3-vs-S1 and joint 3-subtype)
        print("\n[STEP 4] Subtype-by-Symptom Links (Unadjusted Chi-Square & Covariate-Adjusted Models)")
        sub_f = sub_nmf[sub_nmf["group"].isin(["F1", "F2"])].copy()
        sub_f["is_F2"] = (sub_f["group"] == "F2").astype(int)
        sub_f["is_S2"] = (sub_f["NMF Subtype"] == "S2").astype(int)
        sub_f["is_S3"] = (sub_f["NMF Subtype"] == "S3").astype(int)

        p_chi = []
        for sc in symp_clean:
            y_sym = (sub_f[sc] > 0).astype(float).where(sub_f[sc].notna())
            ok = y_sym.notna()
            tab = pd.crosstab(sub_f.loc[ok, "NMF Subtype"], y_sym.loc[ok])
            p_chi.append(float(stats.chi2_contingency(tab)[1]))
        q_chi = bh_fdr(p_chi)
        chi_hits = [symp_clean[i].replace("sym_", "") for i in range(len(symp_clean)) if q_chi[i] < 0.05]
        print(
            f"  Unadjusted 3-subtype chi-square across 19 follow-up symptoms: "
            f"raw p < 0.05 = {sum(p < 0.05 for p in p_chi)}/19 | BH-FDR < 0.05 = {len(chi_hits)}/19 ({', '.join(chi_hits)})"
        )

        outcomes_21 = symp_clean + ["sym_count_all19", "sym_count_mecfs9"]
        p_s3_list, p_joint_hc3, p_joint_cl = [], [], []
        for sc in outcomes_21:
            y_sym = (sub_f[sc] > 0).astype(float).where(sub_f[sc].notna()) if sc in symp_clean else sub_f[sc]
            df_m = sub_f[["is_S2", "is_S3", "Age", "sex_male", "sev_severe_plus", "is_F2", "is_SC", "donor_id"]].copy()
            df_m["_y"] = y_sym.values
            df_m = df_m.dropna()
            Xm = sm.add_constant(df_m[["is_S2", "is_S3", "Age", "sex_male", "sev_severe_plus", "is_F2", "is_SC"]].astype(float), has_constant="add")
            f_hc3 = sm.OLS(df_m["_y"].values, Xm).fit(cov_type="HC3")
            f_cl = sm.OLS(df_m["_y"].values, Xm).fit(cov_type="cluster", cov_kwds={"groups": df_m["donor_id"].values})
            p_s3_list.append(float(f_hc3.pvalues["is_S3"]))
            p_joint_hc3.append(float(f_hc3.wald_test("is_S2 = 0, is_S3 = 0", scalar=True).pvalue))
            p_joint_cl.append(float(f_cl.wald_test("is_S2 = 0, is_S3 = 0", scalar=True).pvalue))
        q_s3 = bh_fdr(p_s3_list)
        q_j_hc3 = bh_fdr(p_joint_hc3)
        q_j_cl = bh_fdr(p_joint_cl)
        cl_hits = [(outcomes_21[i].replace("sym_", ""), round(float(q_j_cl[i]), 4)) for i in range(len(outcomes_21)) if q_j_cl[i] < 0.05]
        print(
            f"  Adjusted 21 outcomes (Age+Sex+Sev+Visit+SubCohort): "
            f"S3 vs S1 BH q<0.05 = {int((q_s3 < 0.05).sum())}/21 (min q = {np.nanmin(q_s3):.4f}) | "
            f"All 3 subtypes joint HC3 = {int((q_j_hc3 < 0.05).sum())}/21 (min q = {np.nanmin(q_j_hc3):.4f}) | "
            f"Donor-clustered = {len(cl_hits)}/21 ({cl_hits})"
        )
        hair_rates = {st: 100.0 * float((sub_f.loc[sub_f["NMF Subtype"] == st, "sym_hair"] > 0).mean()) for st in ["S1", "S2", "S3"] if "sym_hair" in sub_f.columns}
        if hair_rates:
            print("    Hair-loss prevalence by subtype (F1+F2): " + ", ".join(f"{k}={v:.1f}%" for k, v in hair_rates.items()))

        # STEP 5: Non-imputed within-convalescent screens & CSF1R audit-screen artifact
        print("\n[STEP 5] Non-Imputed Within-Convalescent Screens (Replacing 1.781140 Floor With NaN)")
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
        f1["sym_count_rank"] = f1["sym_count_all19"].rank()
        f2 = meta_ni[meta_ni["group"] == "F2"].copy()

        csf_raw_f2 = expr.loc["CSF1R", f2["anon"]].values
        csf_nan_f2 = expr_nan.loc["CSF1R", f2["anon"]].values
        fat_mask = f2["lc_fatigue"].values == 1
        n_fl_pos = int((csf_raw_f2[fat_mask] == gmin).sum())
        n_fl_neg = int((csf_raw_f2[~fat_mask] == gmin).sum())
        _, p_csf_fisher = stats.fisher_exact([[n_fl_pos, int(fat_mask.sum()) - n_fl_pos], [n_fl_neg, int((~fat_mask).sum()) - n_fl_neg]])
        _, p_csf_mwu = stats.mannwhitneyu(csf_nan_f2[fat_mask & np.isfinite(csf_nan_f2)], csf_nan_f2[(~fat_mask) & np.isfinite(csf_nan_f2)])
        _, p_csf_adj, _, _, _ = ols_hc3_ci(csf_nan_f2, f2[["lc_fatigue"] + covs_wc], "lc_fatigue", min_extra=8)
        print(
            f"  Audit-screen artifact example (CSF1R in F2_Fatigue; never mentioned in paper): "
            f"floor cells = {n_fl_pos}/{int(fat_mask.sum())} vs {n_fl_neg}/{int((~fat_mask).sum())} (present/absent Fisher p = {p_csf_fisher:.4f}); "
            f"non-imputed MWU p = {p_csf_mwu:.4f}, FullQC p = {p_csf_adj:.4f}"
        )

        for cname, sub_df, outc in [
            ("F1_Fatigue (6m, n=196)", f1, "lc_fatigue"),
            ("F2_Fatigue (12m, n=181)", f2, "lc_fatigue"),
            ("F1_MuscleWeak (6m)", f1, "lc_muscle"),
            ("F2_MuscleWeak (12m)", f2, "lc_muscle"),
            ("F1_Multi3Sym (6m)", f1, "lc_multi3_sym"),
            ("F2_Multi3Sym (12m)", f2, "lc_multi3_sym"),
            ("F1_SymCount (6m, raw)", f1, "sym_count_all19"),
            ("F1_SymCount (6m, rank)", f1, "sym_count_rank"),
            ("F2_SymCount (12m, raw)", f2, "sym_count_all19"),
        ]:
            samps = sub_df["anon"].values
            ps, gs = [], []
            for g in expr_nan.index:
                yv = expr_nan.loc[g, samps].values
                sd = np.nanstd(yv, ddof=1)
                yz = (yv - np.nanmean(yv)) / sd if (np.isfinite(sd) and sd > 0) else yv
                _, p_v, _, _, _ = ols_hc3_ci(yz, sub_df[[outc] + covs_wc], outc, min_extra=8)
                ps.append(p_v)
                gs.append(g)
            p_arr = np.array(ps, dtype=float)
            q_arr = bh_fdr(p_arr)
            imin = int(np.nanargmin(p_arr))
            print(
                f"  {cname:24s}: tested={int(np.isfinite(p_arr).sum()):3d} | BH q<0.05={int((q_arr < 0.05).sum()):2d} | "
                f"min_q={q_arr[imin]:.4f} (top={gs[imin]}, p={p_arr[imin]:.4g})"
            )

        # STEP 6: Complement/coagulation proteins (Asymptomatic vs HC, Symp vs Asymp w/ 95% CI, SC vs JYT sub-cohort)
        print("\n[STEP 6] 12-Month Complement/Coagulation Proteins: Asymptomatic Recovery, 95% CIs, & Sub-Cohort Offsets")
        f2_s = meta[meta["group"] == "F2"].copy()
        hc_s = meta[meta["group"] == "HC"].copy()
        d_f2_hc = expr[f2_s["anon"]].mean(axis=1) - expr[hc_s["anon"]].mean(axis=1)
        plt_r_vec = pd.Series([stats.spearmanr(expr.loc[g], meta["PLT_score"])[0] for g in expr.index], index=expr.index)
        imp_r_vec = pd.Series([stats.spearmanr(expr.loc[g], meta["frac_imputed"])[0] for g in expr.index], index=expr.index)
        print(
            f"  Proteome-wide F2_vs_HC alignment (663 proteins; descriptive rho): "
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
            b_asy, p_asy, _, _, _ = ols_hc3_ci(y_ah_z, f2_asy_hc[["is_case"]], "is_case")

            y_f2 = expr.loc[g, f2_s["anon"]].values
            y_f2_z = (y_f2 - np.mean(y_f2)) / np.std(y_f2, ddof=1)
            b_sym, p_sym, lo_sym, hi_sym, _ = ols_hc3_ci(y_f2_z, f2_s[["lc_any_sym"] + covs_wc], "lc_any_sym")
            b_sc, p_sc, _, _, _ = ols_hc3_ci(
                y_f2_z,
                f2_s[["is_SC", "Age", "sex_male", "sev_severe_plus", "PLT_score", "RBC_score", "FIB_score", "frac_imputed", "complete_median"]],
                "is_SC",
            )
            rows_hl.append(
                dict(
                    Gene=g,
                    F2_Asymp_vs_HC_SD=round(b_asy, 3),
                    p_Asymp_vs_HC=round(p_asy, 5),
                    F2_Sym_vs_Asymp_SD=round(b_sym, 3),
                    Sym_CI95=f"[{lo_sym:+.2f}, {hi_sym:+.2f}]",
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

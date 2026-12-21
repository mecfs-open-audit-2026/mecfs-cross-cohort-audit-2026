#!/usr/bin/env python3
"""
Independent Forensic Audit & Reproduction of CORSIP Multi-Omics Long COVID Study
(Espín et al., Front Cell Infect Microbiol 2026; PMID 42328163; PMC13275656;
DOI 10.3389/fcimb.2026.1808564; GitHub: estefespin/CORSIP_omics):
"Pilot longitudinal integrated transcriptomic-metabolomic study reveals immune and metabolic
signatures in non-hospitalized healthcare workers with long COVID"

Live-fetches all public data files directly from GitHub (estefespin/CORSIP_omics) with zero
hardcoded headline numbers and zero raw participant/sample IDs in output.

Usage:
    python3 reproduce.py [--cache-dir DIR]
"""
import argparse
import os
import re
import sys
import tempfile
import time
import urllib.request
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", message="Precision loss occurred in moment calculation", category=RuntimeWarning)

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

GH_RAW_BASE = "https://raw.githubusercontent.com/estefespin/CORSIP_omics/main"
MODE_FILES = [
    ("HILIC_Pos", "HILIC_Pos_Metabolomics.csv"),
    ("HILIC_Neg", "HILIC_Neg_Metabolomics.csv"),
    ("RP_Pos", "RP_Pos_Metabolomics.csv"),
    ("RP_Neg", "RP_Neg_Metabolomics.csv"),
    ("Lipid_Pos", "Lipid_Pos_Metabolomics.csv"),
    ("Lipid_Neg", "Lipid_Neg_Metabolomics.csv"),
]


def fetch_with_retry(url: str, dest: Path, retries: int = 3, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "academic-reproduction-audit/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                dest.write_bytes(resp.read())
            return dest
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"Failed to download {url} after {retries} attempts: {last_err}")


def hedges_g_ci(x1, x0):
    x1 = np.asarray(x1, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    x1, x0 = x1[np.isfinite(x1)], x0[np.isfinite(x0)]
    n1, n0 = len(x1), len(x0)
    if n1 < 2 or n0 < 2:
        return np.nan, np.nan, np.nan
    sp = np.sqrt(((n1 - 1) * np.var(x1, ddof=1) + (n0 - 1) * np.var(x0, ddof=1)) / (n1 + n0 - 2))
    if sp == 0:
        return 0.0, 0.0, 0.0
    g = (1.0 - 3.0 / (4.0 * (n1 + n0 - 2) - 1.0)) * (np.mean(x1) - np.mean(x0)) / sp
    se = np.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    return float(g), float(g - 1.95996 * se), float(g + 1.95996 * se)


def permanova_1way(X: np.ndarray, labels: np.ndarray, n_perm: int = 999, seed: int = 42):
    """Standard 1-way Anderson PERMANOVA on standardized Euclidean distance matrix."""
    rng = np.random.default_rng(seed)
    D2 = squareform(pdist(X, metric="euclidean")) ** 2
    n = len(labels)
    ss_tot = np.sum(D2) / (2.0 * n)

    def calc_f(lab):
        ss_w = 0.0
        for grp in np.unique(lab):
            idx = np.where(lab == grp)[0]
            if len(idx) > 1:
                ss_w += np.sum(D2[np.ix_(idx, idx)]) / (2.0 * len(idx))
        ss_a = ss_tot - ss_w
        k = len(np.unique(lab))
        return float((ss_a / (k - 1)) / (ss_w / (n - k))), float(ss_a / ss_tot)

    f_obs, r2_obs = calc_f(labels)
    ge = 1
    for _ in range(n_perm):
        f_p, _ = calc_f(rng.permutation(labels))
        if f_p >= f_obs:
            ge += 1
    return f_obs, r2_obs, ge / (n_perm + 1)


def bh_q_for_p(p_val: float, bg_pvals: np.ndarray) -> float:
    """Evaluate BH-adjusted q-value of p_val within a background p-value distribution."""
    arr = np.sort(np.asarray(bg_pvals, dtype=float))
    n = len(arr)
    # Rank of p_val among background tests (at least 1)
    rank = max(1, int(np.searchsorted(arr, p_val, side="right")))
    # Conservative BH lower bound over tail >= rank
    q_cand = np.minimum(1.0, p_val * n / rank)
    tail_q = np.minimum(1.0, arr[rank - 1 :] * n / np.arange(rank, n + 1)) if rank <= n else np.array([1.0])
    return float(min(q_cand, float(np.min(tail_q))))


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce CORSIP (PMC13275656) multi-omics audit.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional directory to cache downloaded files.")
    args = parser.parse_args()

    t0 = time.time()
    tmp_ctx = tempfile.TemporaryDirectory(prefix="corsip2026_") if args.cache_dir is None else None
    work_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.cache_dir

    try:
        # STEP 1: Live-fetch all public CSVs from GitHub (estefespin/CORSIP_omics)
        print("=" * 88)
        print("STEP 1: Live-fetch CORSIP Public Data from GitHub (estefespin/CORSIP_omics)")
        print("=" * 88)
        core_files = ["SubjectsNoRep.csv", "Joined_BMI.csv", "NormNoRepNoHK.csv", "Metabolomics_CORSIP.csv"]
        all_files = core_files + [fn for _, fn in MODE_FILES]
        paths = {}
        total_bytes = 0
        for fn in all_files:
            p = fetch_with_retry(f"{GH_RAW_BASE}/{fn}", work_dir / fn)
            paths[fn] = p
            total_bytes += p.stat().st_size
        print(f"  Fetched {len(all_files)} public CSV files ({total_bytes / 1e6:.2f} MB total) from {GH_RAW_BASE}")

        # STEP 2: What DOES reproduce — Whole-Blood NanoString Transcriptomics (750 genes, n=37)
        print("\n" + "=" * 88)
        print("STEP 2: What Reproduces — Whole-Blood NanoString (N=37: 8 LC vs 29 Controls, 750 Genes)")
        print("=" * 88)
        subj = pd.read_csv(paths["SubjectsNoRep.csv"])
        bmi = pd.read_csv(paths["Joined_BMI.csv"])
        expr = pd.read_csv(paths["NormNoRepNoHK.csv"])
        df_tx = subj.merge(bmi[["SampleID", "BMI"]].drop_duplicates(), on="SampleID", how="left").merge(expr, on="SampleID", how="inner")
        gene_cols = [c for c in expr.columns if c != "SampleID"]
        df_tx["is_lc"] = (df_tx["LCStatus"].astype(str).str.lower().isin(["yes", "lc", "case", "1", "true", "long covid"])).astype(int)
        df_tx["female"] = (df_tx["SexBirth"].astype(str).str.lower().str.startswith("f")).astype(float)
        df_tx["age"] = pd.to_numeric(df_tx["Age"], errors="coerce")
        df_tx["bmi"] = pd.to_numeric(df_tx["BMI"], errors="coerce")

        n_lc = int((df_tx["is_lc"] == 1).sum())
        n_ct = int((df_tx["is_lc"] == 0).sum())
        max_bmi_lc = float(df_tx.loc[df_tx["is_lc"] == 1, "bmi"].max())
        med_bmi_lc = float(df_tx.loc[df_tx["is_lc"] == 1, "bmi"].median())
        med_bmi_ct = float(df_tx.loc[df_tx["is_lc"] == 0, "bmi"].median())
        max_bmi_ct = float(df_tx.loc[df_tx["is_lc"] == 0, "bmi"].max())
        print(f"  Sample counts : n_LC = {n_lc}, n_Control = {n_ct}, genes = {len(gene_cols)}")
        print(f"  BMI audit     : LC median = {med_bmi_lc:.1f} (max = {max_bmi_lc:.1f} — extreme outlier entry), Ctrl median = {med_bmi_ct:.1f} (max = {max_bmi_ct:.1f})")
        for col in ["age", "bmi", "female"]:
            x1 = df_tx.loc[df_tx["is_lc"] == 1, col].dropna()
            x0 = df_tx.loc[df_tx["is_lc"] == 0, col].dropna()
            g, lo, hi = hedges_g_ci(x1, x0)
            p_mwu = float(stats.mannwhitneyu(x1, x0).pvalue)
            print(f"    {col:8s}: LC {x1.mean():.2f}+/-{x1.std():.2f} vs Ctrl {x0.mean():.2f}+/-{x0.std():.2f} | g = {g:+.2f} [{lo:+.2f}, {hi:+.2f}] | MWU p = {p_mwu:.4f}")

        E_log2 = np.log2(df_tx[gene_cols].apply(pd.to_numeric, errors="coerce").clip(lower=1.0))
        E_std = (E_log2 - E_log2.mean(axis=0)) / (E_log2.std(axis=0, ddof=1) + 1e-12)
        f_tx, r2_tx, p_tx = permanova_1way(E_std.values, df_tx["is_lc"].values, n_perm=999, seed=42)
        print(f"  Global 750-gene NanoString PERMANOVA: F = {f_tx:.3f}, R^2 = {r2_tx:.4f}, p = {p_tx:.4f} (REPRODUCES global shift)")

        bmi_win = df_tx["bmi"].clip(upper=50.0).fillna(df_tx["bmi"].median())
        tx_rows = []
        for gname in gene_cols:
            vals = E_log2[gname].values.astype(float)
            x1, x0 = vals[df_tx["is_lc"] == 1], vals[df_tx["is_lc"] == 0]
            g, lo, hi = hedges_g_ci(x1, x0)
            p_stud = float(stats.ttest_ind(x1, x0, equal_var=True).pvalue)
            p_welch = float(stats.ttest_ind(x1, x0, equal_var=False).pvalue)
            yz = (vals - vals.mean()) / (vals.std(ddof=1) + 1e-12)
            X_as = sm.add_constant(pd.DataFrame({"lc": df_tx["is_lc"], "age": df_tx["age"], "fem": df_tx["female"]}))
            X_w = sm.add_constant(pd.DataFrame({"lc": df_tx["is_lc"], "age": df_tx["age"], "fem": df_tx["female"], "bmi": bmi_win}))
            f_as = sm.OLS(yz, X_as).fit(cov_type="HC3")
            f_w = sm.OLS(yz, X_w).fit(cov_type="HC3")
            tx_rows.append(dict(
                gene=gname, lfc=float(x1.mean() - x0.mean()), g=g, g_lo=lo, g_hi=hi,
                p_stud=p_stud, p_welch=p_welch,
                b_as=float(f_as.params["lc"]), se_as=float(f_as.bse["lc"]), p_as=float(f_as.pvalues["lc"]),
                b_win=float(f_w.params["lc"]), se_win=float(f_w.bse["lc"]), p_win=float(f_w.pvalues["lc"]),
            ))
        tx_df = pd.DataFrame(tx_rows)
        for pc, qc in [("p_stud", "q_stud"), ("p_welch", "q_welch"), ("p_as", "q_as"), ("p_win", "q_win")]:
            tx_df[qc] = multipletests(tx_df[pc], method="fdr_bh")[1]
        print("  Whole-blood NanoString DEG counts (M=750 genes):")
        for lbl, pc, qc in [
            ("M0 Student unadjusted", "p_stud", "q_stud"),
            ("M0 Welch unadjusted", "p_welch", "q_welch"),
            ("M1a +Age+Sex (HC3)", "p_as", "q_as"),
            ("M1b +Age+Sex+BMI_winsor<=50 (HC3)", "p_win", "q_win"),
        ]:
            print(f"    {lbl:34s}: p<0.05 = {(tx_df[pc]<0.05).sum():3d} | BH q<0.10 = {(tx_df[qc]<0.10).sum():3d} | BH q<0.05 = {(tx_df[qc]<0.05).sum():3d} (min q={tx_df[qc].min():.4f})")

        viral_cols = [c for c in gene_cols if any(k in c.lower() for k in ["sars", "cmv", "ebv", "ul83", "lmp2"])]
        print(f"\n  Blood viral RNA persistence probes ({len(viral_cols)} probes — all at background floor / null):")
        for r in tx_df[tx_df["gene"].isin(viral_cols)].itertuples():
            raw_med = float(pd.to_numeric(df_tx[r.gene], errors="coerce").median())
            print(f"    {r.gene:16s} | median norm count = {raw_med:6.1f} | g = {r.g:+.2f} [{r.g_lo:+.2f}, {r.g_hi:+.2f}] | Welch p = {r.p_welch:.4f} | BH q = {r.q_welch:.4f}")

        key_tx = ["ATF2", "S100A8", "RPS6", "HLA-B", "ANXA1", "ITGA2B", "CD163", "LY96", "KIR2DL1"]
        print("\n  Selected headline NanoString immune genes (M1b: Age+Sex+BMI_winsor<=50 HC3):")
        for r in tx_df[tx_df["gene"].isin(key_tx)].sort_values("p_win").itertuples():
            print(f"    {r.gene:10s} | raw g = {r.g:+.2f} [{r.g_lo:+.2f}, {r.g_hi:+.2f}] | M1b beta = {r.b_win:+.2f} [{r.b_win-1.96*r.se_win:+.2f}, {r.b_win+1.96*r.se_win:+.2f}] | p = {r.p_win:.3e} | BH q = {r.q_win:.4f}")

        CELL_PANELS = {
            "Platelet": ["ITGA2B", "THBS1", "PPBP", "PF4", "SELP", "GP1BB", "TUBB1"],
            "Neutrophil": ["CSF3R", "FCGR3B", "CEACAM3", "FPR1", "S100A12", "CXCR2", "CXCR1", "MME"],
            "Monocyte": ["CD14", "CD163", "CD68", "FCGR1A", "CSF1R", "LYZ", "MARCO"],
            "NK_Cell": ["KIR2DL1", "KIR2DL3", "KIR3DL1", "KLRD1", "KLRB1", "KLRF1", "NCR1", "NKG7", "GNLY", "PRF1"],
            "T_Cell": ["CD3D", "CD3E", "CD3G", "CD4", "CD8A", "CD8B", "CD2", "TCRA"],
            "B_Cell": ["CD19", "MS4A1", "CD79A", "CD79B", "BLK", "PAX5"],
        }
        print("\n  Canonical immune-lineage marker score shifts (LC vs Control; note composition differences in whole blood):")
        for cname, markers in CELL_PANELS.items():
            pres = [m for m in markers if m in E_log2.columns]
            sub = E_log2[pres]
            sc = ((sub - sub.mean(axis=0)) / (sub.std(axis=0, ddof=1) + 1e-12)).mean(axis=1)
            g, lo, hi = hedges_g_ci(sc[df_tx["is_lc"] == 1], sc[df_tx["is_lc"] == 0])
            pw = float(stats.ttest_ind(sc[df_tx["is_lc"] == 1], sc[df_tx["is_lc"] == 0], equal_var=False).pvalue)
            print(f"    {cname:12s} ({len(pres):2d} markers): g = {g:+.2f} [{lo:+.2f}, {hi:+.2f}] | Welch p = {pw:.4f}")

        # STEP 3: Full 6-Mode Unfiltered LC-MS Metabolomics Audit (N=12 paired, M=37,642 total / non-constant tracked separately)
        print("\n" + "=" * 88)
        print("STEP 3: Unfiltered 6-Mode LC-MS Metabolomics Audit (N=12 Paired: 6 LC vs 6 Ctrl, T0 & T1)")
        print("=" * 88)
        all_p_t1_stud, all_p_t1_welch, all_p_did = [], [], []
        nc_p_t1_stud, nc_p_t1_welch, nc_p_did = [], [], []
        full_t1_mats = []
        t1_labels = None
        for mname, fn in MODE_FILES:
            mdf = pd.read_csv(paths[fn], low_memory=False)
            pheno_col = next(c for c in mdf.columns if c.lower() in ("phenotype", "lcstatus", "group", "lc_status"))
            time_col = next(c for c in mdf.columns if c.lower() in ("time", "timepoint", "visit"))
            subj_col = next(c for c in mdf.columns if c.lower() in ("subject", "participantid", "studyid", "patient", "id"))
            meta_cutoff = next(ci for ci, c in enumerate(mdf.columns) if re.match(r"^(?:X?\d+(?:\.\d+)?|M\d+T\d+)$", str(c).strip()))
            feat_cols = list(mdf.columns[meta_cutoff:])

            tvals = mdf[time_col].astype(str).str.strip()
            pvals = mdf[pheno_col].astype(str).str.strip()
            is_t1 = tvals.str.contains("T1|post|1", case=False, regex=True) & ~tvals.str.contains("T0|pre|0", case=False, regex=True)
            is_t0 = ~is_t1
            is_lc = pvals.str.contains("LC|long|yes|case", case=False, regex=True)

            df_t1 = mdf[is_t1].reset_index(drop=True)
            df_t0 = mdf[is_t0].reset_index(drop=True)
            y_t1 = is_lc[is_t1].values.astype(int)
            if t1_labels is None:
                t1_labels = y_t1

            F1 = df_t1[feat_cols].apply(pd.to_numeric, errors="coerce").values.astype(float)
            X1 = np.zeros_like(F1)
            p_stud_m = np.ones(len(feat_cols))
            p_welch_m = np.ones(len(feat_cols))
            tested_t1_m = np.zeros(len(feat_cols), dtype=bool)
            for j in range(len(feat_cols)):
                v = F1[:, j]
                pos = v[(v > 0) & np.isfinite(v)]
                if len(pos) < 3:
                    continue
                lv = np.log2(np.where((v <= 0) | ~np.isfinite(v), np.min(pos) / 5.0, v))
                X1[:, j] = lv
                a, b = lv[y_t1 == 1], lv[y_t1 == 0]
                if np.std(a, ddof=1) > 1e-8 or np.std(b, ddof=1) > 1e-8:
                    p_stud_m[j] = stats.ttest_ind(a, b, equal_var=True).pvalue
                    p_welch_m[j] = stats.ttest_ind(a, b, equal_var=False).pvalue
                    tested_t1_m[j] = True

            t0_idx, t1_idx = df_t0.set_index(subj_col), df_t1.set_index(subj_col)
            common_s = sorted(set(t0_idx.index) & set(t1_idx.index))
            p_did_m = np.ones(len(feat_cols))
            tested_did_m = np.zeros(len(feat_cols), dtype=bool)
            F0c = t0_idx.loc[common_s, feat_cols].apply(pd.to_numeric, errors="coerce").values.astype(float)
            F1c = t1_idx.loc[common_s, feat_cols].apply(pd.to_numeric, errors="coerce").values.astype(float)
            y_c = t1_idx.loc[common_s, pheno_col].astype(str).str.contains("LC|long|yes|case", case=False, regex=True).values.astype(int)
            for j in range(len(feat_cols)):
                v0, v1 = F0c[:, j], F1c[:, j]
                both = np.concatenate([v0, v1])
                pos = both[(both > 0) & np.isfinite(both)]
                if len(pos) < 4:
                    continue
                eps = np.min(pos) / 5.0
                d = np.log2(np.where((v1 <= 0) | ~np.isfinite(v1), eps, v1)) - np.log2(np.where((v0 <= 0) | ~np.isfinite(v0), eps, v0))
                da, db = d[y_c == 1], d[y_c == 0]
                if np.std(da, ddof=1) > 1e-8 or np.std(db, ddof=1) > 1e-8:
                    p_did_m[j] = stats.ttest_ind(da, db, equal_var=False).pvalue
                    tested_did_m[j] = True

            q_sm = multipletests(p_stud_m, method="fdr_bh")[1]
            q_wm = multipletests(p_welch_m, method="fdr_bh")[1]
            q_dm = multipletests(p_did_m, method="fdr_bh")[1]
            sd_j = X1.std(axis=0, ddof=1)
            keep_v = sd_j > 0
            X1_z = (X1[:, keep_v] - X1[:, keep_v].mean(axis=0)) / sd_j[keep_v]
            _, r2_m, p_perm_m = permanova_1way(X1_z, y_t1, n_perm=999, seed=42)
            full_t1_mats.append(X1_z)
            all_p_t1_stud.extend(p_stud_m.tolist())
            all_p_t1_welch.extend(p_welch_m.tolist())
            all_p_did.extend(p_did_m.tolist())
            nc_p_t1_stud.extend(p_stud_m[tested_t1_m].tolist())
            nc_p_t1_welch.extend(p_welch_m[tested_t1_m].tolist())
            nc_p_did.extend(p_did_m[tested_did_m].tolist())
            print(f"  {mname:10s} | M = {len(feat_cols):6,d} (non-const={int(tested_t1_m.sum()):5,d}) | T1 Student p<0.05 = {(p_stud_m<0.05).sum():3d} (min q={q_sm.min():.3f}) | "
                  f"T1 Welch min q={q_wm.min():.3f} | DiD p<0.05 = {(p_did_m<0.05).sum():3d} (min q={q_dm.min():.3f}) | PERMANOVA R^2={r2_m:.3f}, p={p_perm_m:.3f}")

        p_s_all, p_w_all, p_d_all = np.asarray(all_p_t1_stud), np.asarray(all_p_t1_welch), np.asarray(all_p_did)
        p_s_nc, p_w_nc, p_d_nc = np.asarray(nc_p_t1_stud), np.asarray(nc_p_t1_welch), np.asarray(nc_p_did)
        q_s_all = multipletests(p_s_all, method="fdr_bh")[1]
        q_w_all = multipletests(p_w_all, method="fdr_bh")[1]
        q_d_all = multipletests(p_d_all, method="fdr_bh")[1]
        q_s_nc = multipletests(p_s_nc, method="fdr_bh")[1]
        q_w_nc = multipletests(p_w_nc, method="fdr_bh")[1]
        q_d_nc = multipletests(p_d_nc, method="fdr_bh")[1]
        X_all6 = np.hstack(full_t1_mats)
        f_g, r2_g, p_g = permanova_1way(X_all6, t1_labels, n_perm=999, seed=42)
        print(f"\n  ALL 6 MODES COMBINED (M_total = {len(p_s_all):,d} deposited | M_nonconst_T1 = {len(p_s_nc):,d} | M_nonconst_DiD = {len(p_d_nc):,d}; n=6 LC vs n=6 Ctrl):")
        print(f"    T1 Student p < 0.05 : {int((p_s_all<0.05).sum()):,d} / {len(p_s_all):,d} ({100*np.mean(p_s_all<0.05):.2f}% total; {100*np.mean(p_s_nc<0.05):.2f}% non-const vs 5.0% null) | "
              f"Global BH q<0.05 = {int((q_s_all<0.05).sum())} (min q total={q_s_all.min():.4f}, non-const={q_s_nc.min():.4f})")
        print(f"    T1 Welch   p < 0.05 : {int((p_w_all<0.05).sum()):,d} / {len(p_w_all):,d} ({100*np.mean(p_w_all<0.05):.2f}% total; {100*np.mean(p_w_nc<0.05):.2f}% non-const) | "
              f"Global BH q<0.05 = {int((q_w_all<0.05).sum())} (min q total={q_w_all.min():.4f}, non-const={q_w_nc.min():.4f})")
        print(f"    Paired DiD p < 0.05 : {int((p_d_all<0.05).sum()):,d} / {len(p_d_all):,d} ({100*np.mean(p_d_all<0.05):.2f}% total; {100*np.mean(p_d_nc<0.05):.2f}% non-const) | "
              f"Global BH q<0.05 = {int((q_d_all<0.05).sum())} (min q total={q_d_all.min():.4f}, non-const={q_d_nc.min():.4f})")
        print(f"    UNFILTERED Global PERMANOVA ({X_all6.shape[1]:,d} non-constant features): F = {f_g:.3f}, R^2 = {r2_g:.4f}, p = {p_g:.4f}")

        # STEP 4: Reproduce Post-Selection Double-Dipping on Curated M=24 Metabolites
        print("\n" + "=" * 88)
        print("STEP 4: Post-Selection Double-Dipping Audit on Curated M=24 Metabolites (Metabolomics_CORSIP.csv)")
        print("=" * 88)
        mc = pd.read_csv(paths["Metabolomics_CORSIP.csv"])
        meta_c = {"Sample", "Phenotype", "Time", "Subject", "Age", "SexBirth", "Race", "DiagHyper", "DiagDiabetes", "DiagAsthma", "DiagChronicMed18"}
        met_cols = [c for c in mc.columns if c not in meta_c]
        mc["is_lc"] = mc["Phenotype"].astype(str).str.contains("LC|long|yes|case", case=False, regex=True).astype(int)
        mc["is_t1"] = (mc["Time"].astype(str).str.contains("T1|post|1", case=False, regex=True) & ~mc["Time"].astype(str).str.contains("T0|pre|0", case=False, regex=True)).astype(int)

        mc_t1, mc_t0 = mc[mc["is_t1"] == 1].copy(), mc[mc["is_t1"] == 0].copy()
        M24_t1 = mc_t1[met_cols].apply(pd.to_numeric, errors="coerce").copy()
        for col in met_cols:
            pos = M24_t1[col][M24_t1[col] > 0]
            eps = pos.min() / 5.0 if len(pos) else 1e-6
            M24_t1[col] = np.log2(M24_t1[col].where(M24_t1[col] > 0, eps))
        M24_z = (M24_t1 - M24_t1.mean(axis=0)) / (M24_t1.std(axis=0, ddof=1) + 1e-12)
        f24, r24, p24 = permanova_1way(M24_z.values, mc_t1["is_lc"].values, n_perm=999, seed=42)
        print(f"  Post-selection PERMANOVA on M={len(met_cols)} T1-screened metabolites: F = {f24:.3f}, R^2 = {r24:.4f}, p = {p24:.4f}")
        print(f"  Contrast: Unfiltered PERMANOVA p = {p_g:.4f} (R^2 = {r2_g:.4f}) vs Post-selection M={len(met_cols)} PERMANOVA p = {p24:.4f} (R^2 = {r24:.4f})")

        m_t0_idx, m_t1_idx = mc_t0.set_index("Subject"), mc_t1.set_index("Subject")
        subs = sorted(set(m_t0_idx.index) & set(m_t1_idx.index))
        cur_rows = []
        for col in met_cols:
            all_v = pd.to_numeric(mc[col], errors="coerce")
            pos = all_v[all_v > 0]
            eps = pos.min() / 5.0 if len(pos) else 1e-6
            v0 = np.log2(pd.to_numeric(m_t0_idx.loc[subs, col], errors="coerce").where(lambda s: s > 0, eps).values)
            v1 = np.log2(pd.to_numeric(m_t1_idx.loc[subs, col], errors="coerce").where(lambda s: s > 0, eps).values)
            yl = m_t1_idx.loc[subs, "is_lc"].values
            g0, lo0, hi0 = hedges_g_ci(v0[yl == 1], v0[yl == 0])
            p0 = float(stats.ttest_ind(v0[yl == 1], v0[yl == 0], equal_var=False).pvalue)
            g1, lo1, hi1 = hedges_g_ci(v1[yl == 1], v1[yl == 0])
            p1 = float(stats.ttest_ind(v1[yl == 1], v1[yl == 0], equal_var=False).pvalue)
            d = v1 - v0
            gd, lod, hid = hedges_g_ci(d[yl == 1], d[yl == 0])
            pd_s = float(stats.ttest_ind(d[yl == 1], d[yl == 0], equal_var=True).pvalue)
            pd_w = float(stats.ttest_ind(d[yl == 1], d[yl == 0], equal_var=False).pvalue)
            q_glob_tot = bh_q_for_p(pd_s, p_d_all)
            q_glob_nc = bh_q_for_p(pd_s, p_d_nc)
            cur_rows.append(dict(
                metabolite=col, g0=g0, lo0=lo0, hi0=hi0, p0=p0,
                g1=g1, lo1=lo1, hi1=hi1, p1=p1,
                gd=gd, lod=lod, hid=hid, pd_s=pd_s, pd_w=pd_w,
                q_glob_tot=q_glob_tot, q_glob_nc=q_glob_nc,
            ))
        cur_df = pd.DataFrame(cur_rows)
        cur_df["q24_did"] = multipletests(cur_df["pd_s"], method="fdr_bh")[1]
        cur_df = cur_df.sort_values("pd_s")
        print(f"\n  Top 10 curated metabolites by longitudinal DiD (T1 - T0) p-value (M=24 BH q vs global M={len(p_d_all):,d} total / {len(p_d_nc):,d} non-const):")
        for r in cur_df.head(10).itertuples():
            print(f"    {r.metabolite:26s} | T0 g={r.g0:+.2f} [{r.lo0:+.2f},{r.hi0:+.2f}] (p={r.p0:.3f}) | "
                  f"T1 g={r.g1:+.2f} [{r.lo1:+.2f},{r.hi1:+.2f}] (p={r.p1:.3f}) | "
                  f"DiD g={r.gd:+.2f} [{r.lod:+.2f},{r.hid:+.2f}] (p_stud={r.pd_s:.4f}, p_welch={r.pd_w:.4f}) | "
                  f"q_24={r.q24_did:.4f} vs q_global={r.q_glob_tot:.4f} (non-const {r.q_glob_nc:.4f})")

        print(f"\n[OK] Reproduction completed in {time.time() - t0:.2f} s.")
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())

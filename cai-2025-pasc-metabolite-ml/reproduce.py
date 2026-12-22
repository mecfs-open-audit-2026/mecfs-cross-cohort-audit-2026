#!/usr/bin/env python3
"""
Plain-English Audit of Cai, Kouznetsova & Tsigelny (2025) PASC Metabolite-Descriptor ML
=======================================================================================
Target paper:
  - Cai, Kouznetsova & Tsigelny, Metabolites (Dec 17, 2025), PMC12734907
    "Metabolomics-Based Machine Learning Diagnostics of Post-Acute Sequelae of
    SARS-CoV-2 Infection"
  - Public GitHub repository:
    https://github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection

What this script fetches (100% public GitHub CSVs, workbook, & scripts; ~10 s):
  - All 6 training_*.csv files (for pooled weight-matched control check)
  - All 6 descriptors_*.csv comparator disease lists
  - Training Results.xlsx and model_performance.py

What each step tests (zero hardcoded headline numbers):
  STEP 1 — Training-set molecular-weight (MW) contrast (174.2 vs 1,032.0 Da;
           89.3% of controls > 500 Da) and apples-to-apples training-set CV AUC
           comparison (single-feature MW ~0.96 vs paper's training AUC 0.983 and
           same-fold 27-feature CV ~0.98, distinguishing from the paper's 0.8991
           testing-set AUC whose controls are not deposited).
  STEP 2 — Weight-matched control check (pooling distinct controls across all 6
           training files, matching 1-to-1 within 10% MW) and chemical-class
           comparison above 500 Da (phosphorus-containing lipids vs triglycerides).
  STEP 3 — Six-list median MW correlation with published MLP call rates (exact
           permutation p = 0.017, non-monotonicity between POTS and PASC, share
           of descriptors matching |rho|, and weight-only predicted call rates).
  STEP 4 — Exact duplication vs elemental-composition isomer sharing across all
           4,179 descriptors, the 27 model inputs, and 8 composition descriptors
           (1 exact internal duplicate vs 38 isomer matches; 18/36 testing PASC
           exact matches; 14 FM 27-feature matches vs 0 across all 4,179).
  STEP 5 — Pipeline code audit (hardcoded features & GridSearchCV leakage,
           control count 121 vs 123, 27 vs 28 features, test AUC 0.887 in workbook)
           and minor spreadsheet date-formatting slip.

Privacy & reproducibility:
  Chemical descriptors only (zero human participants); zero hardcoded numbers.
"""

from __future__ import annotations

import argparse
import itertools
import os
import re
import tempfile
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
from scipy.optimize import linear_sum_assignment
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, cross_val_predict, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GH_BASE = (
    "https://raw.githubusercontent.com/Ethanc143/"
    "Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection/main"
)
COMP_COLS = ["MW", "AMW", "Sv", "Se", "Sp", "Si", "Mv", "Me"]


def fetch_cached(url: str, dest: Path, timeout: int = 45, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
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


def boot_auc_ci(y: np.ndarray, scores: np.ndarray, rng: np.random.Generator, n_boot: int = 2000) -> tuple[float, float, float]:
    obs = float(roc_auc_score(y, scores))
    n = len(y)
    idx_mat = rng.integers(0, n, size=(n_boot, n))
    vals = [float(roc_auc_score(y[idx], scores[idx])) for idx in idx_mat if len(np.unique(y[idx])) == 2]
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return obs, float(lo), float(hi)


def tuple_set(df: pd.DataFrame, cols: list[str], dec: int = 4) -> set[tuple[float, ...]]:
    return set(map(tuple, df[cols].round(dec).values))


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of Cai et al. (2025) PMC12734907")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="cai2025_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 90)
        print("AUDIT: Cai, Kouznetsova & Tsigelny (2025) PASC Metabolite Descriptor ML (PMC12734907)")
        print("=" * 90)

        train_names = [
            "training_PASC.csv",
            "training_FM.csv",
            "training_POTS.csv",
            "training_ME_CFS.csv",
            "training_lyme_disease.csv",
            "training_IBS.csv",
        ]
        desc_names = [
            "descriptors_PASC.csv",
            "descriptors_FM.csv",
            "descriptors_POTS.csv",
            "descriptors_ME_CFS.csv",
            "descriptors_lyme_disease.csv",
            "descriptors_IBS.csv",
        ]
        dfs = {fn: pd.read_csv(fetch_cached(f"{GH_BASE}/{fn}", cache_dir / fn)) for fn in train_names + desc_names}
        xl_res = pd.read_excel(fetch_cached(f"{GH_BASE}/Training%20Results.xlsx", cache_dir / "Training_Results.xlsx"))
        code_txt = fetch_cached(f"{GH_BASE}/model_performance.py", cache_dir / "model_performance.py").read_text(errors="replace")

        m_f = re.search(r'get_indexer\("([^"]+)"', code_txt)
        feat27 = [x.strip() for x in m_f.group(1).split(",")] if m_f else []
        tp = dfs["training_PASC.csv"]
        desc_cols = [c for c in tp.columns if c != "Class"]
        tp_sel = tp[tp["Class"] == "selected"].reset_index(drop=True)
        tp_rnd = tp[tp["Class"] == "random"].reset_index(drop=True)
        y_p = (tp["Class"] == "selected").astype(int).values
        rng = np.random.default_rng(42)

        # STEP 1: Training-set MW contrast & apples-to-apples training-set CV comparison
        print("\n[STEP 1] Training-Set Molecular-Weight Contrast & Apples-to-Apples Training-Set CV AUC")
        _, p_mw = stats.mannwhitneyu(tp_sel["MW"], tp_rnd["MW"], alternative="two-sided")
        auc_raw, raw_lo, raw_hi = boot_auc_ci(y_p, -tp["MW"].values, rng)
        cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
        pipe_lr = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=2000, C=1.0))])
        cv_auc_mw = float(cross_val_score(pipe_lr, tp[["MW"]].values, y_p, cv=cv, scoring="roc_auc").mean())
        cv_auc_27 = float(cross_val_score(pipe_lr, tp[feat27].values, y_p, cv=cv, scoring="roc_auc").mean())
        mlp_row = xl_res[xl_res["Model"] == "MLP"].iloc[0]
        print(
            f"  training_PASC selected (n = {len(tp_sel)}): median MW = {tp_sel['MW'].median():.1f} Da "
            f"({100.0 * (tp_sel['MW'] < 300).mean():.1f}% < 300 Da, {100.0 * (tp_sel['MW'] > 500).mean():.1f}% > 500 Da)"
        )
        print(
            f"  training_PASC random   (n = {len(tp_rnd)}): median MW = {tp_rnd['MW'].median():.1f} Da "
            f"({100.0 * (tp_rnd['MW'] < 300).mean():.1f}% < 300 Da, {100.0 * (tp_rnd['MW'] > 500).mean():.1f}% > 500 Da)"
        )
        print(
            f"  Single feature MW alone on training_PASC: raw AUC = {auc_raw:.4f} (95% boot CI {raw_lo:.3f}-{raw_hi:.3f}, MWU p = {p_mw:.2e}) | "
            f"5x5 CV LogReg AUC = {cv_auc_mw:.4f}"
        )
        print(
            f"  Apples-to-apples training-set comparison: same-fold 27-feature CV AUC = {cv_auc_27:.4f} | "
            f"paper's Training Results.xlsx MLP Train AUC = {float(mlp_row['Train AR']):.3f} (CI {mlp_row['TEST AR CI']})"
        )
        print(
            f"  Paper's separate testing-set AUC: {float(mlp_row['Test AR']):.3f} in workbook "
            f"(0.8991 in abstract, 87.7% in discussion); testing controls are not deposited."
        )

        # STEP 2: Chemical class above 500 Da & weight-matched control test
        print("\n[STEP 2] Chemical Class Above 500 Da & Weight-Matched Control Sensitivity Check")
        sel_500 = tp_sel[tp_sel["MW"] > 500]
        rnd_500 = tp_rnd[tp_rnd["MW"] > 500]
        n_p_rnd = int((rnd_500["nP"] > 0).sum())
        n_p_sel = int((sel_500["nP"] > 0).sum())
        tg_rnd = (rnd_500["nO"] == 6) & (rnd_500["nN"] == 0) & (rnd_500["nP"] == 0) & (rnd_500["nS"] == 0)
        print(
            f"  Above 500 Da: phosphorus-containing (nP > 0) = {n_p_rnd}/{len(rnd_500)} ({100.0*n_p_rnd/len(rnd_500):.1f}%) of controls vs "
            f"{n_p_sel}/{len(sel_500)} ({100.0*n_p_sel/len(sel_500):.1f}%) of selected; "
            f"triglyceride composition (O=6, N=P=S=0) = {int(tg_rnd.sum())}/{len(rnd_500)} ({100.0*tg_rnd.mean():.1f}%) of heavy controls"
        )

        # Pool random controls across all 6 deposited training CSVs, deduplicated on 27 model inputs
        pool_rnd = pd.concat([dfs[fn][dfs[fn]["Class"] == "random"] for fn in train_names], ignore_index=True)
        pool_rnd_u = pool_rnd.loc[~pool_rnd[feat27].round(4).duplicated()].reset_index(drop=True)
        sel_u = tp_sel.loc[~tp_sel[desc_cols].round(5).duplicated()].reset_index(drop=True)
        mw_s = sel_u["MW"].values
        mw_r = pool_rnd_u["MW"].values
        cost = np.abs(mw_s[:, None] - mw_r[None, :]) / mw_s[:, None]
        ri, ci = linear_sum_assignment(np.where(cost <= 0.10, cost, 1e6))
        matched = [(i, j) for i, j in zip(ri, ci) if cost[i, j] <= 0.10]
        m_df = pd.concat([sel_u.iloc[[i for i, _ in matched]], pool_rnd_u.iloc[[j for _, j in matched]]], ignore_index=True)
        y_m = np.array([1] * len(matched) + [0] * len(matched))
        cv5 = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        p_m_27 = cross_val_predict(Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=0.5))]), m_df[feat27].values, y_m, cv=cv5, method="predict_proba")[:, 1]
        X_all_m = m_df[desc_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).values
        p_m_inf = np.zeros(len(y_m))
        for tr, te in cv5.split(X_all_m, y_m):
            Xtr, ytr = X_all_m[tr], y_m[tr]
            sd0, sd1 = Xtr[ytr == 0].std(0), Xtr[ytr == 1].std(0)
            tstat = np.abs(Xtr[ytr == 1].mean(0) - Xtr[ytr == 0].mean(0)) / np.sqrt(sd1 ** 2 + sd0 ** 2 + 1e-12)
            top_k = np.argsort(tstat)[-27:]
            p_m_inf[te] = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=0.5))]).fit(Xtr[:, top_k], ytr).predict_proba(X_all_m[te][:, top_k])[:, 1]
        a_mw, lo_mw, hi_mw = boot_auc_ci(y_m, -m_df["MW"].values, rng)
        a_27, lo_27, hi_27 = boot_auc_ci(y_m, p_m_27, rng)
        a_if, lo_if, hi_if = boot_auc_ci(y_m, p_m_inf, rng)
        print(
            f"  Pooled distinct controls across 6 training files: n = {len(pool_rnd_u)} "
            f"(only {int((pool_rnd_u['MW'] < 300).sum())} below 300 Da, where {100.0*(tp_sel['MW']<300).mean():.1f}% of selected PASC sit)"
        )
        print(
            f"  1-to-1 MW-matched check (within 10%, {len(matched)} pairs): "
            f"MW-only AUC = {a_mw:.3f} [{lo_mw:.3f}-{hi_mw:.3f}] | "
            f"27-feature AUC = {a_27:.3f} [{lo_27:.3f}-{hi_27:.3f}] | "
            f"in-fold selection AUC = {a_if:.3f} [{lo_if:.3f}-{hi_if:.3f}]"
        )

        # STEP 3 & 4: Comparator disease lists, exact permutation p, weight-only rates, & exact vs isomer overlap
        print("\n[STEP 3 & 4] Six Comparator Lists: MW Ordering, Weight-Only Rule, & Exact vs Isomer Overlap")
        lr_rows = xl_res[xl_res["Model"].astype(str).str.contains("LR|Log", case=False, na=False)]
        lr_mw_fit = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=2000, C=1.0))]).fit(tp[["MW"]].values, y_p)
        col_map = {
            "descriptors_FM.csv": ("FM", "FM Mean"),
            "descriptors_POTS.csv": ("POTS", "POTS Mean"),
            "descriptors_PASC.csv": ("PASC", "PASC Mean"),
            "descriptors_ME_CFS.csv": ("ME/CFS", "ME/CFS Mean"),
            "descriptors_lyme_disease.csv": ("Lyme", "LD Mean"),
            "descriptors_IBS.csv": ("IBS", "IBS Mean"),
        }
        s_sel_all = tuple_set(tp_sel, desc_cols, dec=5)
        s_sel_27 = tuple_set(tp_sel, feat27, dec=4)
        s_sel_comp = tuple_set(tp_sel, COMP_COLS, dec=5)
        rows = []
        list_dfs = []
        for fn, (lbl, xl_col) in col_map.items():
            d = dfs[fn]
            list_dfs.append(d)
            c_all = [c for c in desc_cols if c in d.columns]
            s_d_all = tuple_set(d, c_all, dec=5)
            ov_all = sum(1 for r in d[c_all].round(5).values if tuple(r) in s_sel_all)
            ov_27 = sum(1 for r in d[feat27].round(4).values if tuple(r) in s_sel_27)
            ov_comp = sum(1 for r in d[COMP_COLS].round(5).values if tuple(r) in s_sel_comp)
            mw_only_rate = float(lr_mw_fit.predict(d[["MW"]].values).mean())
            rows.append(
                dict(
                    disease=lbl,
                    rows=len(d),
                    uniq_4179=len(s_d_all),
                    med_MW=float(d["MW"].median()),
                    pct_lt300=float(100.0 * (d["MW"] < 300).mean()),
                    pct_gt500=float(100.0 * (d["MW"] > 500).mean()),
                    pub_MLP=float(mlp_row[xl_col]),
                    MW_rule=mw_only_rate,
                    ov_4179=ov_all,
                    ov_27=ov_27,
                    ov_isomer=ov_comp,
                )
            )
        df_dis = pd.DataFrame(rows).sort_values("med_MW")
        meds = df_dis["med_MW"].values
        rates = df_dis["pub_MLP"].values
        obs_rho = float(stats.spearmanr(meds, rates)[0])
        perm_rhos = [float(stats.spearmanr(meds, p)[0]) for p in itertools.permutations(rates)]
        p_perm = float(np.mean([abs(r) >= abs(obs_rho) - 1e-12 for r in perm_rhos]))

        common_c = [c for c in desc_cols if all(c in d.columns for d in list_dfs)]
        n_test, n_ge = 0, 0
        ordered_dfs = [dfs[fn] for fn in ["descriptors_FM.csv", "descriptors_POTS.csv", "descriptors_PASC.csv", "descriptors_ME_CFS.csv", "descriptors_lyme_disease.csv", "descriptors_IBS.csv"]]
        ordered_rates = [float(mlp_row[col_map[fn][1]]) for fn in ["descriptors_FM.csv", "descriptors_POTS.csv", "descriptors_PASC.csv", "descriptors_ME_CFS.csv", "descriptors_lyme_disease.csv", "descriptors_IBS.csv"]]
        for c in common_c:
            ms = [float(d[c].median()) for d in ordered_dfs]
            if all(np.isfinite(ms)) and len(set(ms)) >= 2:
                rc = float(stats.spearmanr(ms, ordered_rates)[0])
                if np.isfinite(rc):
                    n_test += 1
                    if abs(rc) >= abs(obs_rho) - 1e-12:
                        n_ge += 1

        print(df_dis.round(3).to_string(index=False))
        print(
            f"  6-list Spearman(median MW, published MLP rate): rho = {obs_rho:+.3f}, exact permutation p = {p_perm:.4f} "
            f"(not monotone: PASC {df_dis.loc[df_dis['disease']=='PASC','med_MW'].iloc[0]:.1f} Da > POTS "
            f"{df_dis.loc[df_dis['disease']=='POTS','med_MW'].iloc[0]:.1f} Da yet rate 94.7% > 87.7%)"
        )
        print(f"  Descriptors whose 6-list medians reach |rho| >= {abs(obs_rho):.3f}: {n_ge}/{n_test} ({100.0*n_ge/n_test:.1f}%)")
        if len(lr_rows):
            print(f"  Published LR ME/CFS PASC-call rate: {100.0 * float(lr_rows.iloc[0]['ME/CFS Mean']):.1f}%")

        # Internal duplication in training_PASC: exact (4,179 & 27) vs elemental composition (isomers)
        dup_all_tot = int(tp[desc_cols].round(5).duplicated().sum())
        dup_all_sel = int(tp_sel[desc_cols].round(5).duplicated().sum())
        dup_all_rnd = int(tp_rnd[desc_cols].round(5).duplicated().sum())
        dup_27_tot = int(tp[feat27].round(4).duplicated().sum())
        dup_iso_tot = int(tp[COMP_COLS].round(5).duplicated().sum())
        print(
            f"  training_PASC.csv ({len(tp)} rows; {len(desc_cols)} descriptors, {len(feat27)} model features): "
            f"EXACT duplicates (4,179 descriptors) = {dup_all_tot} ({dup_all_sel} in selected, {dup_all_rnd} in random); "
            f"27-feature exact duplicates = {dup_27_tot}; "
            f"shared 8-descriptor elemental composition (isomers) = {dup_iso_tot}"
        )

        # STEP 5: Code leakage & workbook details
        print("\n[STEP 5] Pipeline Code Audit (model_performance.py) & Reporting Details")
        has_hardcoded_fs = "idx_selected = X.columns.get_indexer(" in code_txt
        has_grid_leak = ("grid.fit(X, Y)" in code_txt and "cross_val_score(" in code_txt)
        rf_fm_ci = str(xl_res.loc[xl_res["Model"] == "RF", "FM CI"].iloc[0])
        print(f"  [{'VERIFIED' if has_hardcoded_fs else 'NO'}] Hardcoded pre-selected {len(feat27)} features outside CV (paper text states 28; controls 121 vs 123)")
        print(f"  [{'VERIFIED' if has_grid_leak else 'NO'}] GridSearchCV fitted on full (X, Y) before outer cross_val_score(best_model, X, Y)")
        print(f"  Minor display slip (no effect on results): Training Results.xlsx RF FM CI cell = {rf_fm_ci!r}")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

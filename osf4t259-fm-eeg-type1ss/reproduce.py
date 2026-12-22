#!/usr/bin/env python3
"""
Independent Statistical Audit & Reproduction of OSF Deposit 4t259 (August 2026):
"Stage-specific electrophysiological correlates of working memory in fibromyalgia"
(Fibromyalgia Sternberg EEG / temporospatial PCA dataset, N = 34: 16 FM vs 18 HC)

Working pre-publication deposit (analysis may change). Live-fetches the Jamovi (.omv)
analysis bundles and tsPCA factor Excel tables directly from OSF public download URLs
with zero hardcoded headline numbers and zero participant IDs.

Usage:
    python3 reproduce.py [--cache-dir DIR]
"""
import argparse
import json
import os
import sys
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor

OSF_FILES = {
    "P2_MANCOVA_MediationAnalyses.omv": "https://osf.io/download/tf2cn/",
    "P3_MANCOVA.omv": "https://osf.io/download/6a93f2e64657bcf1ea5a74de/",
    "encoding_stPCA_table.xlsx": "https://osf.io/download/6a8f289da6ebca3eab6b1148/",
    "retrieval_stPCA_table.xlsx": "https://osf.io/download/6a8f28da49294b0c80e3a31c/",
}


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


def read_jamovi_omv(path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(path) as zf:
        meta = json.loads(zf.read("metadata.json").decode("utf-8"))
        xdata = json.loads(zf.read("xdata.json").decode("utf-8"))
        raw = zf.read("data.bin")
    nrows = meta["dataSet"]["rowCount"]
    offset = 0
    cols = {}
    for f in meta["dataSet"]["fields"]:
        name, dtype = f["name"], f["dataType"]
        if dtype in ("Integer", "Text"):
            arr = np.frombuffer(raw, dtype="<i4", count=nrows, offset=offset)
            offset += nrows * 4
            if name in xdata and "labels" in xdata[name]:
                lmap = {lbl[0]: lbl[1] for lbl in xdata[name]["labels"]}
                cols[name] = [lmap.get(int(v), np.nan) if int(v) != -2147483648 else np.nan for v in arr]
            else:
                cols[name] = [np.nan if int(v) == -2147483648 else int(v) for v in arr]
        elif dtype == "Decimal":
            arr = np.frombuffer(raw, dtype="<f8", count=nrows, offset=offset)
            offset += nrows * 8
            cols[name] = arr.astype(float)
    return pd.DataFrame(cols)


def hedges_g_ci(x1, x0):
    x1 = np.asarray(x1, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    x1, x0 = x1[np.isfinite(x1)], x0[np.isfinite(x0)]
    n1, n0 = len(x1), len(x0)
    sp = np.sqrt(((n1 - 1) * np.var(x1, ddof=1) + (n0 - 1) * np.var(x0, ddof=1)) / (n1 + n0 - 2))
    g = (1.0 - 3.0 / (4.0 * (n1 + n0 - 2) - 1.0)) * (np.mean(x1) - np.mean(x0)) / sp
    se = np.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    return float(g), float(g - 1.95996 * se), float(g + 1.95996 * se)


def pillai_1df(Y: np.ndarray, X_full: np.ndarray, X_red: np.ndarray, X_err: np.ndarray | None = None) -> tuple[float, float, float]:
    """Exact Pillai's trace and F-test for a 1-df multivariate hypothesis."""
    if X_err is None:
        X_err = X_full
    n, p = Y.shape
    df_e = n - X_err.shape[1]
    res_err = Y - X_err @ np.linalg.lstsq(X_err, Y, rcond=None)[0]
    E = res_err.T @ res_err
    fit_full = X_full @ np.linalg.lstsq(X_full, Y, rcond=None)[0]
    fit_red = X_red @ np.linalg.lstsq(X_red, Y, rcond=None)[0]
    diff = fit_full - fit_red
    H = diff.T @ diff
    V = float(np.trace(H @ np.linalg.inv(H + E)))
    f_val = (V / (1.0 - V)) * ((df_e - p + 1.0) / p)
    p_val = float(stats.f.sf(f_val, p, df_e - p + 1))
    return V, float(f_val), p_val


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce OSF:4t259 FM Sternberg EEG Type-I vs Type-III SS audit.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional directory to cache downloaded files.")
    args = parser.parse_args()

    t0 = time.time()
    tmp_ctx = tempfile.TemporaryDirectory(prefix="osf4t259_") if args.cache_dir is None else None
    work_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.cache_dir

    try:
        # STEP 1: Live-fetch Jamovi .omv bundles & tsPCA Excel tables from OSF
        print("=" * 88)
        print("STEP 1: Live-fetch OSF:4t259 (Working Pre-Publication Deposit; FM EEG / tsPCA, N=34)")
        print("=" * 88)
        paths = {}
        for fn, url in OSF_FILES.items():
            p = fetch_with_retry(url, work_dir / fn)
            paths[fn] = p
            print(f"  Fetched {fn:35s}: {p.stat().st_size:7,d} bytes ({url})")

        df_p2 = read_jamovi_omv(paths["P2_MANCOVA_MediationAnalyses.omv"])
        df_p3 = read_jamovi_omv(paths["P3_MANCOVA.omv"])
        enc_df = pd.read_excel(paths["encoding_stPCA_table.xlsx"])
        ret_df = pd.read_excel(paths["retrieval_stPCA_table.xlsx"])

        d_enc_p2 = float(np.max(np.abs(df_p2["Enc_P2-TF2SF1"].values - enc_df["TF2SF1"].values)))
        d_ret_p2 = float(np.max(np.abs(df_p2["Ret_P2-TF4SF1"].values - ret_df["TF4SF1"].values)))
        d_enc_p3 = float(np.max(np.abs(df_p3["Enc_P3-TF3SF2"].values - enc_df["TF3SF2"].values)))
        d_ret_p3 = float(np.max(np.abs(df_p3["Ret_P3-TF1SF1"].values - ret_df["TF1SF1"].values)))
        fm_bin = (df_p2["diagnosis"] == "fibromyalgia").astype(int).values
        print(f"  Sample size: N = {len(df_p2)} (Fibromyalgia = {int(fm_bin.sum())}, Control = {int((1 - fm_bin).sum())})")
        print(f"  OMV <-> Excel max abs diff: Enc_P2={d_enc_p2:.2e}, Ret_P2={d_ret_p2:.2e}, Enc_P3={d_enc_p3:.2e}, Ret_P3={d_ret_p3:.2e}")

        # STEP 2: Clinical covariate collinearity audit (matching Jamovi Collinearity Checks)
        print("\n" + "=" * 88)
        print("STEP 2: Clinical Covariate Collinearity with Diagnosis (Reproducing Jamovi VIF Table)")
        print("=" * 88)
        df_mod = pd.DataFrame({
            "fm": fm_bin.astype(float),
            "STAIT": df_p2["STAIT-Total"].astype(float),
            "STAIS": df_p2["STAIS-Total"].astype(float),
            "Pain": df_p2["NRS-pain"].astype(float),
            "BDI": df_p2["BDI"].astype(float),
            "Enc_P2": df_p2["Enc_P2-TF2SF1"].astype(float),
            "Ret_P2": df_p2["Ret_P2-TF4SF1"].astype(float),
            "Enc_P3": df_p3["Enc_P3-TF3SF2"].astype(float),
            "Ret_P3": df_p3["Ret_P3-TF1SF1"].astype(float),
        })
        X_vif = sm.add_constant(df_mod[["fm", "STAIT", "STAIS", "BDI", "Pain"]])
        vifs = {col: float(variance_inflation_factor(X_vif.values, i)) for i, col in enumerate(X_vif.columns) if col != "const"}
        for col, lbl in [("Pain", "NRS-pain"), ("BDI", "BDI"), ("STAIT", "STAIT-Total"), ("STAIS", "STAIS-Total")]:
            v1, v0 = df_mod.loc[df_mod["fm"] == 1, col], df_mod.loc[df_mod["fm"] == 0, col]
            g, lo, hi = hedges_g_ci(v1, v0)
            r_dx = float(stats.pearsonr(df_mod["fm"], df_mod[col])[0])
            print(f"  {lbl:12s} | FM {v1.mean():5.2f}+/-{v1.std():5.2f} vs Ctrl {v0.mean():5.2f}+/-{v0.std():5.2f} | "
                  f"r_with_dx = {r_dx:.3f} (R^2 = {r_dx**2:.3f}) | g = {g:+.2f} [{lo:+.2f}, {hi:+.2f}] | VIF = {vifs[col]:.2f}")
        print(f"  Full 5-predictor model VIFs: diagnosis = {vifs['fm']:.2f}, NRS-pain = {vifs['Pain']:.2f}")

        # STEP 3: Pillai Multivariate Test & Jamovi Type-I (Sequential) vs Type-III (Partial) SS
        print("\n" + "=" * 88)
        print("STEP 3: Pillai Multivariate Tests & Jamovi Type-I (Sequential) vs Type-III (Partial) SS")
        print("=" * 88)
        print("  Note: Jamovi's MANCOVA module always places factors before covariates (fixed software order,")
        print("        not an author choice). With group first, it gives a valid unadjusted group test divided")
        print("        by covariate-adjusted residual error; with group last, it equals the partial test.")
        Y_p2 = df_mod[["Enc_P2", "Ret_P2"]].values
        X_int = np.ones((len(df_mod), 1))
        X_fm = sm.add_constant(df_mod[["fm"]].values)
        X_cov = sm.add_constant(df_mod[["STAIT", "STAIS", "Pain", "BDI"]].values)
        X_all = sm.add_constant(df_mod[["fm", "STAIT", "STAIS", "Pain", "BDI"]].values)
        v_first, f_first, p_first = pillai_1df(Y_p2, X_fm, X_int, X_err=X_all)
        v_last, f_last, p_last = pillai_1df(Y_p2, X_all, X_cov, X_err=X_all)
        v_unadj, f_unadj, p_unadj = pillai_1df(Y_p2, X_fm, X_int, X_err=X_fm)
        print(f"  P2 Multivariate Pillai's trace (Enc_P2, Ret_P2):")
        print(f"    Diagnosis FIRST (Jamovi fixed Type-I): V = {v_first:.4f}, F(2,27) = {f_first:.4f}, p = {p_first:.4f}")
        print(f"    Diagnosis LAST  (Type-III partial)   : V = {v_last:.4f}, F(2,27) = {f_last:.4f}, p = {p_last:.4f}")
        print(f"    Unadjusted MANOVA (no covariates)    : V = {v_unadj:.4f}, F(2,31) = {f_unadj:.4f}, p = {p_unadj:.4f}")

        for dv in ["Enc_P2", "Ret_P2", "Enc_P3", "Ret_P3"]:
            fit = smf.ols(f"{dv} ~ fm + STAIT + STAIS + Pain + BDI", data=df_mod).fit()
            a1 = anova_lm(fit, typ=1)
            a3 = anova_lm(fit, typ=3)
            fit_unadj = smf.ols(f"{dv} ~ fm", data=df_mod).fit()
            ss_unadj = float(anova_lm(fit_unadj, typ=1).loc["fm", "sum_sq"])
            ss_t1, f_t1, p_t1 = float(a1.loc["fm", "sum_sq"]), float(a1.loc["fm", "F"]), float(a1.loc["fm", "PR(>F)"])
            ss_t3, f_t3, p_t3 = float(a3.loc["fm", "sum_sq"]), float(a3.loc["fm", "F"]), float(a3.loc["fm", "PR(>F)"])
            ms_res = float(a1.loc["Residual", "sum_sq"] / a1.loc["Residual", "df"])
            b_full = float(fit.params["fm"])
            ci_lo_f, ci_hi_f = [float(x) for x in fit.conf_int().loc["fm"]]
            b_un = float(fit_unadj.params["fm"])
            ci_lo_u, ci_hi_u = [float(x) for x in fit_unadj.conf_int().loc["fm"]]
            p_un = float(fit_unadj.pvalues["fm"])
            fit_mood = smf.ols(f"{dv} ~ fm + BDI + STAIT + STAIS", data=df_mod).fit()
            b_m, p_m = float(fit_mood.params["fm"]), float(fit_mood.pvalues["fm"])
            ci_lo_m, ci_hi_m = [float(x) for x in fit_mood.conf_int().loc["fm"]]
            print(f"\n  --- {dv} ---")
            print(f"    Unadjusted OLS (FM - Ctrl)          : beta = {b_un:+.4f} [{ci_lo_u:+.4f}, {ci_hi_u:+.4f}], p = {p_un:.4f} (SS_unadj = {ss_unadj:.4f})")
            print(f"    Jamovi Type-I SS (diagnosis FIRST)  : SS = {ss_t1:.4f} (== SS_unadj), MS_res = {ms_res:.4f}, F(1,28) = {f_t1:.4f}, p = {p_t1:.4f}")
            print(f"    Type-III SS (all 4 covariates)      : SS = {ss_t3:.4f}, F(1,28) = {f_t3:.4f}, p = {p_t3:.4f} | beta = {b_full:+.4f} [{ci_lo_f:+.4f}, {ci_hi_f:+.4f}]")
            print(f"    Mood-only OLS (BDI+STAIT+STAIS)     : beta = {b_m:+.4f} [{ci_lo_m:+.4f}, {ci_hi_m:+.4f}], p = {p_m:.4f}")

        # STEP 4: Reproduce Jamovi's STAIS Mediation Models
        print("\n" + "=" * 88)
        print("STEP 4: Verification of Jamovi STAIS Mediation Models (Path a, b, Direct c', Indirect a*b)")
        print("=" * 88)
        m1 = smf.ols("STAIS ~ fm", data=df_mod).fit()
        a_est, a_se = float(m1.params["fm"]), float(m1.bse["fm"])
        for dv in ["Enc_P2", "Ret_P2"]:
            m2 = smf.ols(f"{dv} ~ fm + STAIS", data=df_mod).fit()
            b_est, b_se = float(m2.params["STAIS"]), float(m2.bse["STAIS"])
            c_dir, c_p = float(m2.params["fm"]), float(m2.pvalues["fm"])
            ci_dir = [float(x) for x in m2.conf_int().loc["fm"]]
            ind = a_est * b_est
            rng = np.random.default_rng(42)
            boot_ind = []
            for _ in range(2000):
                idx = rng.integers(0, len(df_mod), size=len(df_mod))
                db = df_mod.iloc[idx]
                if db["fm"].nunique() < 2:
                    continue
                ma = smf.ols("STAIS ~ fm", data=db).fit()
                mb = smf.ols(f"{dv} ~ fm + STAIS", data=db).fit()
                boot_ind.append(float(ma.params["fm"] * mb.params["STAIS"]))
            b_lo, b_hi = float(np.percentile(boot_ind, 2.5)), float(np.percentile(boot_ind, 97.5))
            sobel_se = float(np.sqrt((b_est ** 2) * (a_se ** 2) + (a_est ** 2) * (b_se ** 2)))
            sobel_p = float(2.0 * stats.norm.sf(abs(ind / sobel_se)))
            note = " (deposited .omv mediation output uses a different SE and reports p = 0.039)" if dv == "Ret_P2" else ""
            print(f"  {dv}: Indirect (dx -> STAIS -> {dv}) = {ind:+.4f} (boot 95%CI [{b_lo:+.4f}, {b_hi:+.4f}], Sobel p = {sobel_p:.4f}) | "
                  f"Direct (dx | STAIS) = {c_dir:+.4f} [{ci_dir[0]:+.4f}, {ci_dir[1]:+.4f}] (OLS p = {c_p:.4f}){note}")

        # STEP 5: 4-Factor vs 40-Factor tsPCA Multiplicity Audit
        print("\n" + "=" * 88)
        print("STEP 5: 4-Factor vs 40-Factor tsPCA Multiplicity Audit (20 Encoding + 20 Retrieval Factors)")
        print("=" * 88)
        rows40 = []
        for stage, tbl in [("Encoding", enc_df), ("Retrieval", ret_df)]:
            for col in tbl.columns:
                vals = tbl[col].values.astype(float)
                x1, x0 = vals[fm_bin == 1], vals[fm_bin == 0]
                g, lo, hi = hedges_g_ci(x1, x0)
                p_welch = float(stats.ttest_ind(x1, x0, equal_var=False).pvalue)
                p_stud = float(stats.ttest_ind(x1, x0, equal_var=True).pvalue)
                p_mwu = float(stats.mannwhitneyu(x1, x0).pvalue)
                df_tmp = df_mod.assign(y=vals)
                f_mood = smf.ols("y ~ fm + BDI + STAIT + STAIS", data=df_tmp).fit()
                f_all = smf.ols("y ~ fm + BDI + STAIT + STAIS + Pain", data=df_tmp).fit()
                is_hl = int((stage == "Encoding" and col in ("TF2SF1", "TF3SF2")) or (stage == "Retrieval" and col in ("TF4SF1", "TF1SF1")))
                rows40.append(dict(
                    stage=stage, factor=col, is_hl=is_hl, diff=float(x1.mean() - x0.mean()),
                    g=g, g_lo=lo, g_hi=hi, p_welch=p_welch, p_stud=p_stud, p_mwu=p_mwu,
                    b_mood=float(f_mood.params["fm"]), p_mood=float(f_mood.pvalues["fm"]),
                    ci_mood_lo=float(f_mood.conf_int().loc["fm", 0]), ci_mood_hi=float(f_mood.conf_int().loc["fm", 1]),
                    b_all=float(f_all.params["fm"]), p_all=float(f_all.pvalues["fm"]),
                    ci_all_lo=float(f_all.conf_int().loc["fm", 0]), ci_all_hi=float(f_all.conf_int().loc["fm", 1]),
                ))
        df40 = pd.DataFrame(rows40)
        df40["q_welch_40"] = multipletests(df40["p_welch"], method="fdr_bh")[1]
        df40["q_stud_40"] = multipletests(df40["p_stud"], method="fdr_bh")[1]

        # 4-factor family (the 4 targeted P2/P3 factors in the deposited .omv bundles)
        df40["q_welch_4"] = np.nan
        df40["q_stud_4"] = np.nan
        hl_mask = df40["is_hl"] == 1
        df40.loc[hl_mask, "q_welch_4"] = multipletests(df40.loc[hl_mask, "p_welch"], method="fdr_bh")[1]
        df40.loc[hl_mask, "q_stud_4"] = multipletests(df40.loc[hl_mask, "p_stud"], method="fdr_bh")[1]

        print(f"  4-factor family (targeted P2/P3): P2 BH q = {df40.loc[hl_mask, 'q_welch_4'].min():.4f} (Welch) / {df40.loc[hl_mask, 'q_stud_4'].min():.4f} (equal-variance)")
        print(f"  40-factor family (all exported) : Welch p < 0.05 = {int((df40['p_welch'] < 0.05).sum())} / 40 | BH q < 0.05 = {int((df40['q_welch_40'] < 0.05).sum())} / 40 (min q = {df40['q_welch_40'].min():.4f})")
        print(f"  Targeted 4 OMV factors surviving 40-factor BH q < 0.10: {int(((df40['is_hl'] == 1) & (df40['q_welch_40'] < 0.10)).sum())} / 4")
        print("\n  All 4 targeted .omv factors + all exported factors with Welch p < 0.05:")
        show = df40[(df40["is_hl"] == 1) | (df40["p_welch"] < 0.05)].sort_values("p_welch")
        for r in show.itertuples():
            tag = "[IN .OMV]    " if r.is_hl else "[NOT IN .OMV]"
            q4_txt = f"q_4(W/S)={r.q_welch_4:.4f}/{r.q_stud_4:.4f}, " if r.is_hl else ""
            print(f"    {tag} {r.stage:9s} {r.factor:7s} | g = {r.g:+.2f} [{r.g_lo:+.2f}, {r.g_hi:+.2f}] | "
                  f"p_welch = {r.p_welch:.5f}, {q4_txt}q_40 = {r.q_welch_40:.4f} | "
                  f"mood_adj beta = {r.b_mood:+.3f} [{r.ci_mood_lo:+.3f}, {r.ci_mood_hi:+.3f}] (p={r.p_mood:.4f}) | "
                  f"allcov beta = {r.b_all:+.3f} [{r.ci_all_lo:+.3f}, {r.ci_all_hi:+.3f}] (p={r.p_all:.4f})")

        print(f"\n[OK] Reproduction completed in {time.time() - t0:.2f} s.")
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())

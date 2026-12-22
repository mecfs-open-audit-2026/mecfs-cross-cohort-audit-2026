#!/usr/bin/env python3
"""
Standalone live-download audit of Han et al., Communications Medicine
(Aug 20, 2026, PMC13824411, DOI 10.1038/s43856-026-01854-6):
"Circulating MicroRNA ratios as diagnostic biomarkers for long COVID with an
independent validation cohort".

Downloads Springer Nature supplementary data workbooks directly:
  - MOESM4_ESM.xlsx (discovery small RNA-seq raw counts: 20 LC vs 20 Healthy,
    1,870 miRNAs)
  - MOESM5_ESM.xlsx (RT-qPCR source data: Fig 3A training n = 104, Fig 4E/4F
    training batch 1 n = 104 and external test batch 2 n = 127)

Independently recomputes from scratch:
  1. Discovery RNA-seq library-size balance, hemolysis proxy
     log2(miR-451a/miR-23a-3p), TMM-normalized log2CPM differential expression,
     and library-size-invariant log2 miRNA ratios.
  2. Directionality comparison between Discovery RNA-seq (MOESM4) and RT-qPCR
     Training Batch 1 (MOESM5 Fig 3A) across the four single miRNAs reported in
     the training cohort (miR-484, miR-345-5p, miR-210-3p, miR-9-5p), with 95%
     Welch confidence intervals and both mean and median differences.
  3. Headline ratio comparisons across all three cohorts (Discovery RNA-seq,
     RT-qPCR Batch 1, RT-qPCR External Test Batch 2) with 95% intervals, Welch
     t-tests, Mann-Whitney rank tests, AUROC in both directions, and the locked
     two-ratio logistic regression rebuilt from MOESM5.
  4. Inter-cohort RT-qPCR shift (Batch 2 minus Batch 1 in controls and in LC)
     relative to the within-cohort case-control gap.

Zero hardcoded results; zero participant or sample identifiers printed.

Usage:
  OMP_NUM_THREADS=1 python han-2026-postcov-mirna-ratios/reproduce.py
  OMP_NUM_THREADS=1 python han-2026-postcov-mirna-ratios/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

MOESM4_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs43856-026-01854-6/"
    "MediaObjects/43856_2026_1854_MOESM4_ESM.xlsx"
)
MOESM5_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs43856-026-01854-6/"
    "MediaObjects/43856_2026_1854_MOESM5_ESM.xlsx"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_file(url: str, dest: Path, override: Path | None, min_bytes: int = 5000) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Provided local file does not exist: {override}")
        return override
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(4):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            if tmp.stat().st_size < min_bytes:
                raise RuntimeError(f"Downloaded file unexpectedly small ({tmp.stat().st_size} B)")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
            if attempt < 3:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def welch_diff_ci(a: np.ndarray, b: np.ndarray) -> tuple[float, float, float, float]:
    """Welch mean difference (a - b), 95% CI, and two-sided p-value."""
    diff = float(np.mean(a) - np.mean(b))
    s1 = float(np.var(a, ddof=1)) / len(a)
    s0 = float(np.var(b, ddof=1)) / len(b)
    se = float(np.sqrt(s1 + s0))
    dfw = (s1 + s0) ** 2 / (s1**2 / (len(a) - 1) + s0**2 / (len(b) - 1))
    tc = float(stats.t.ppf(0.975, dfw))
    _, pw = stats.ttest_ind(a, b, equal_var=False)
    return diff, diff - tc * se, diff + tc * se, float(pw)


def tmm_norm_factors(counts_mat: np.ndarray) -> np.ndarray:
    """Robinson & Oshlack (2010) TMM normalization factors (rows=features, cols=samples)."""
    mat = np.asarray(counts_mat, dtype=np.float64)
    lib = mat.sum(axis=0)
    f75 = np.percentile(mat / lib[None, :], 75, axis=0)
    ref_idx = int(np.argmin(np.abs(f75 - np.mean(f75))))
    ref = mat[:, ref_idx]
    ref_lib = lib[ref_idx]
    factors = np.ones(mat.shape[1], dtype=np.float64)
    for j in range(mat.shape[1]):
        if j == ref_idx:
            continue
        obs = mat[:, j]
        obs_lib = lib[j]
        ok = (obs > 0) & (ref > 0)
        if ok.sum() < 20:
            continue
        log_r = np.log2((obs[ok] / obs_lib) / (ref[ok] / ref_lib))
        abs_e = 0.5 * (np.log2(obs[ok] / obs_lib) + np.log2(ref[ok] / ref_lib))
        v = (obs_lib - obs[ok]) / (obs_lib * obs[ok]) + (ref_lib - ref[ok]) / (ref_lib * ref[ok])
        lo_r, hi_r = np.quantile(log_r, [0.30, 0.70])
        lo_a, hi_a = np.quantile(abs_e, [0.05, 0.95])
        keep = (log_r >= lo_r) & (log_r <= hi_r) & (abs_e >= lo_a) & (abs_e <= hi_a) & np.isfinite(v) & (v > 0)
        if keep.sum() < 10:
            keep = np.isfinite(v) & (v > 0)
        w = 1.0 / v[keep]
        factors[j] = 2.0 ** (np.sum(w * log_r[keep]) / np.sum(w))
    factors /= np.exp(np.mean(np.log(factors)))
    return factors


def audit_discovery_rnaseq(moesm4_path: Path) -> tuple[pd.DataFrame, list[dict]]:
    print("=" * 92)
    print("1. DISCOVERY SMALL RNA-SEQ COHORT (MOESM4, n = 40: 20 LC vs 20 Healthy)")
    print("=" * 92)

    df = pd.read_excel(moesm4_path, sheet_name="miRNA_raw_reads")
    df = df.rename(columns={df.columns[0]: "miRNA"})
    df = df[df["miRNA"].astype(str) != "Group"].set_index("miRNA")
    hc_cols = [c for c in df.columns if "Healthy" in str(c)]
    lc_cols = [c for c in df.columns if "Healthy" not in str(c)]
    if len(hc_cols) != 20 or len(lc_cols) != 20:
        raise RuntimeError(f"Unexpected discovery group counts: HC={len(hc_cols)}, LC={len(lc_cols)}")

    raw = df[hc_cols + lc_cols].values.astype(np.float64)
    y = np.array([0] * 20 + [1] * 20)
    lib_raw = raw.sum(axis=0)
    tmm = tmm_norm_factors(raw)
    eff_lib = lib_raw * tmm
    cpm_raw = raw / lib_raw[None, :] * 1e6
    cpm_tmm = raw / eff_lib[None, :] * 1e6
    log2cpm_tmm = np.log2(cpm_tmm + 1.0)

    _, p_lib_w = stats.ttest_ind(lib_raw[y == 1], lib_raw[y == 0], equal_var=False)
    _, p_lib_m = stats.mannwhitneyu(lib_raw[y == 1], lib_raw[y == 0])
    print(
        f"Total miRNAs in MOESM4: {len(df):,} | Library size: "
        f"HC mean={lib_raw[y==0].mean():,.0f} (med={np.median(lib_raw[y==0]):,.0f}) vs "
        f"LC mean={lib_raw[y==1].mean():,.0f} (med={np.median(lib_raw[y==1]):,.0f}), "
        f"Welch p={p_lib_w:.4f}, MWU p={p_lib_m:.4f}"
    )

    idx_451 = list(df.index).index("hsa-miR-451a")
    idx_23a = list(df.index).index("hsa-miR-23a-3p")
    hem_ratio = np.log2((raw[idx_451] + 1.0) / (raw[idx_23a] + 1.0))
    _, p_hem = stats.mannwhitneyu(hem_ratio[y == 1], hem_ratio[y == 0])
    print(
        f"Hemolysis proxy log2(miR-451a/miR-23a-3p): "
        f"HC med={np.median(hem_ratio[y==0]):.3f}, LC med={np.median(hem_ratio[y==1]):.3f}, MWU p={p_hem:.4f}"
    )

    expressed = cpm_tmm.mean(axis=1) >= 5.0
    exp_names = df.index[expressed].tolist()
    p_mwu_all, p_welch_all = [], []
    for i in np.where(expressed)[0]:
        v = log2cpm_tmm[i]
        p_mwu_all.append(stats.mannwhitneyu(v[y == 1], v[y == 0])[1])
        p_welch_all.append(stats.ttest_ind(v[y == 1], v[y == 0], equal_var=False)[1])
    q_mwu_all = dict(zip(exp_names, multipletests(p_mwu_all, method="fdr_bh")[1]))
    q_welch_all = dict(zip(exp_names, multipletests(p_welch_all, method="fdr_bh")[1]))
    print(
        f"Expressed miRNAs (mean TMM-CPM >= 5): {len(exp_names)} | "
        f"Welch BH-FDR < 0.05: {sum(q < 0.05 for q in q_welch_all.values())} | "
        f"MWU BH-FDR < 0.05: {sum(q < 0.05 for q in q_mwu_all.values())}"
    )

    key_mirs = [
        "hsa-miR-484", "hsa-miR-345-5p", "hsa-miR-210-3p", "hsa-miR-9-5p",
        "hsa-miR-126-3p", "hsa-miR-126-5p", "hsa-miR-223-3p",
        "hsa-miR-21-3p", "hsa-miR-1307-3p", "hsa-miR-451a", "hsa-miR-23a-3p", "hsa-miR-122-5p",
    ]
    rows = []
    for m in key_mirs:
        i = list(df.index).index(m)
        v_tmm = log2cpm_tmm[i]
        v_raw = np.log2(cpm_raw[i] + 1.0)
        lfc_tmm, ci_lo, ci_hi, pw = welch_diff_ci(v_tmm[y == 1], v_tmm[y == 0])
        lfc_raw = float(v_raw[y == 1].mean() - v_raw[y == 0].mean())
        _, pm = stats.mannwhitneyu(v_tmm[y == 1], v_tmm[y == 0])
        rows.append(
            {
                "miRNA": m,
                "hc_tmm_cpm": round(float(cpm_tmm[i, y == 0].mean()), 1),
                "lc_tmm_cpm": round(float(cpm_tmm[i, y == 1].mean()), 1),
                "rnaseq_log2fc_tmm": round(lfc_tmm, 4),
                "rnaseq_ci_lo": round(ci_lo, 4),
                "rnaseq_ci_hi": round(ci_hi, 4),
                "rnaseq_log2fc_rawcpm": round(lfc_raw, 4),
                "rnaseq_welch_p": float(pw),
                "rnaseq_mwu_p": float(pm),
                "rnaseq_fdr_welch": round(float(q_welch_all.get(m, np.nan)), 4),
                "rnaseq_dir": "UP_in_LC" if lfc_tmm > 0 else "DOWN_in_LC",
                "rnaseq_auroc_hi": round(float(roc_auc_score(y, v_tmm)), 4),
            }
        )

    ratio_rows: list[dict] = []
    for rname, num, den in [
        ("hsa-miR-484/hsa-miR-126-3p", "hsa-miR-484", "hsa-miR-126-3p"),
        ("hsa-miR-345-5p/hsa-miR-223-3p", "hsa-miR-345-5p", "hsa-miR-223-3p"),
        ("hsa-miR-210-3p/hsa-miR-126-3p", "hsa-miR-210-3p", "hsa-miR-126-3p"),
    ]:
        in_idx = list(df.index).index(num)
        id_idx = list(df.index).index(den)
        lrat = np.log2((raw[in_idx] + 0.5) / (raw[id_idx] + 0.5))
        diff_mean, ci_lo, ci_hi, pw = welch_diff_ci(lrat[y == 1], lrat[y == 0])
        diff_med = float(np.median(lrat[y == 1]) - np.median(lrat[y == 0]))
        _, pm = stats.mannwhitneyu(lrat[y == 1], lrat[y == 0])
        auc_hi = float(roc_auc_score(y, lrat))
        r_hem, p_hem_r = stats.spearmanr(lrat, hem_ratio)
        ratio_rows.append(
            {
                "ratio": rname,
                "cohort": "Discovery_RNAseq_n40",
                "n_hc": 20,
                "n_lc": 20,
                "hc_mean": round(float(lrat[y == 0].mean()), 4),
                "lc_mean": round(float(lrat[y == 1].mean()), 4),
                "delta_mean": round(diff_mean, 4),
                "ci_lo": round(ci_lo, 4),
                "ci_hi": round(ci_hi, 4),
                "delta_med": round(diff_med, 4),
                "direction_in_LC": "HIGHER_in_LC" if diff_mean > 0 else "LOWER_in_LC",
                "welch_p": float(pw),
                "mwu_p": float(pm),
                "auroc_lower_in_LC": round(1.0 - auc_hi, 4),
                "auroc_higher_in_LC": round(auc_hi, 4),
                "hem_rho": round(float(r_hem), 3),
                "hem_p": round(float(p_hem_r), 4),
            }
        )
    return pd.DataFrame(rows), ratio_rows


def audit_qpcr_cohorts(moesm5_path: Path, ratio_rows: list[dict]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    d3a = pd.read_excel(moesm5_path, sheet_name="Fig 3A")
    qpcr_single = []
    for mir in ["hsa-miR-484", "hsa-miR-345-5p", "hsa-miR-210-3p", "hsa-miR-9-5p"]:
        hc = pd.to_numeric(d3a.loc[d3a["Group1"] == "Control", mir], errors="coerce").dropna().to_numpy()
        lc = pd.to_numeric(d3a.loc[d3a["Group1"] == "LC", mir], errors="coerce").dropna().to_numpy()
        _, pm = stats.mannwhitneyu(lc, hc)
        dm, ci_lo, ci_hi, pw = welch_diff_ci(lc, hc)
        qpcr_single.append(
            {
                "miRNA": mir,
                "n_hc": len(hc),
                "n_lc": len(lc),
                "qpcr_hc_med": round(float(np.median(hc)), 4),
                "qpcr_lc_med": round(float(np.median(lc)), 4),
                "qpcr_delta_med": round(float(np.median(lc) - np.median(hc)), 4),
                "qpcr_delta_mean": round(dm, 4),
                "qpcr_ci_lo": round(ci_lo, 4),
                "qpcr_ci_hi": round(ci_hi, 4),
                "qpcr_dir": "UP_in_LC" if dm > 0 else "DOWN_in_LC",
                "qpcr_mwu_p": float(pm),
                "qpcr_welch_p": float(pw),
            }
        )

    batch_shifts = []
    raw_ratio_vecs: dict[str, dict[str, np.ndarray]] = {}
    for sh, rname in [("Fig 4E", "hsa-miR-484/hsa-miR-126-3p"), ("Fig 4F", "hsa-miR-345-5p/hsa-miR-223-3p")]:
        d = pd.read_excel(moesm5_path, sheet_name=sh)
        vals = {}
        for col_i, lbl in enumerate(["HC_b1", "LC_b1", "HC_b2", "LC_b2"]):
            vals[lbl] = pd.to_numeric(d.iloc[1:, col_i], errors="coerce").dropna().to_numpy()
        raw_ratio_vecs[rname] = vals

        for batch_lbl, k_hc, k_lc in [
            ("RTqPCR_Training_Batch1", "HC_b1", "LC_b1"),
            ("RTqPCR_ExternalTest_Batch2", "HC_b2", "LC_b2"),
        ]:
            hc, lc = vals[k_hc], vals[k_lc]
            y = np.array([0] * len(hc) + [1] * len(lc))
            x = np.concatenate([hc, lc])
            dm, ci_lo, ci_hi, pw = welch_diff_ci(lc, hc)
            _, pm = stats.mannwhitneyu(lc, hc)
            auc_lo = float(roc_auc_score(y, -x))
            ratio_rows.append(
                {
                    "ratio": rname,
                    "cohort": batch_lbl,
                    "n_hc": len(hc),
                    "n_lc": len(lc),
                    "hc_mean": round(float(np.mean(hc)), 4),
                    "lc_mean": round(float(np.mean(lc)), 4),
                    "delta_mean": round(dm, 4),
                    "ci_lo": round(ci_lo, 4),
                    "ci_hi": round(ci_hi, 4),
                    "delta_med": round(float(np.median(lc) - np.median(hc)), 4),
                    "direction_in_LC": "HIGHER_in_LC" if dm > 0 else "LOWER_in_LC",
                    "welch_p": float(pw),
                    "mwu_p": float(pm),
                    "auroc_lower_in_LC": round(auc_lo, 4),
                    "auroc_higher_in_LC": round(1.0 - auc_lo, 4),
                    "hem_rho": np.nan,
                    "hem_p": np.nan,
                }
            )

        shift_hc = float(np.mean(vals["HC_b2"]) - np.mean(vals["HC_b1"]))
        shift_lc = float(np.mean(vals["LC_b2"]) - np.mean(vals["LC_b1"]))
        eff_b1 = float(np.mean(vals["LC_b1"]) - np.mean(vals["HC_b1"]))
        eff_b2 = float(np.mean(vals["LC_b2"]) - np.mean(vals["HC_b2"]))
        _, p_bhc = stats.ttest_ind(vals["HC_b2"], vals["HC_b1"], equal_var=False)
        _, p_blc = stats.ttest_ind(vals["LC_b2"], vals["LC_b1"], equal_var=False)
        batch_shifts.append(
            {
                "ratio": rname,
                "disease_gap_b1": round(eff_b1, 4),
                "disease_gap_b2": round(eff_b2, 4),
                "batch2_minus_batch1_HC": round(shift_hc, 4),
                "batch2_minus_batch1_LC": round(shift_lc, 4),
                "shift_over_gap_b1": round(abs(shift_hc) / abs(eff_b1), 2),
                "shift_over_gap_b2": round(abs(shift_hc) / abs(eff_b2), 2),
                "p_shift_HC": float(p_bhc),
                "p_shift_LC": float(p_blc),
            }
        )

    # Rebuild Table 2 two-ratio logistic model on Batch 1 and evaluate locked externally on Batch 2
    v1 = raw_ratio_vecs["hsa-miR-484/hsa-miR-126-3p"]
    v2 = raw_ratio_vecs["hsa-miR-345-5p/hsa-miR-223-3p"]
    x1_tr = np.concatenate([v1["HC_b1"], v1["LC_b1"]])
    x2_tr = np.concatenate([v2["HC_b1"], v2["LC_b1"]])
    y_tr = np.array([0] * len(v1["HC_b1"]) + [1] * len(v1["LC_b1"]))
    x1_te = np.concatenate([v1["HC_b2"], v1["LC_b2"]])
    x2_te = np.concatenate([v2["HC_b2"], v2["LC_b2"]])
    y_te = np.array([0] * len(v1["HC_b2"]) + [1] * len(v1["LC_b2"]))

    r_tr = float(np.corrcoef(x1_tr, x2_tr)[0, 1])
    m_both = sm.Logit(y_tr, sm.add_constant(np.column_stack([x1_tr, x2_tr]))).fit(disp=0)
    m_1 = sm.Logit(y_tr, sm.add_constant(x1_tr)).fit(disp=0)
    m_2 = sm.Logit(y_tr, sm.add_constant(x2_tr)).fit(disp=0)
    p_te = m_both.predict(sm.add_constant(np.column_stack([x1_te, x2_te])))
    auc_ext = float(roc_auc_score(y_te, p_te))
    rng = np.random.default_rng(42)
    idx0, idx1 = np.where(y_te == 0)[0], np.where(y_te == 1)[0]
    boot_aucs = []
    for _ in range(2000):
        b0 = rng.choice(idx0, size=len(idx0), replace=True)
        b1 = rng.choice(idx1, size=len(idx1), replace=True)
        bi = np.concatenate([b0, b1])
        boot_aucs.append(float(roc_auc_score(y_te[bi], p_te[bi])))
    model_info = {
        "ratio_corr_train": r_tr,
        "or_r1": float(np.exp(m_both.params[1])),
        "p_r1_multi": float(m_both.pvalues[1]),
        "or_r2": float(np.exp(m_both.params[2])),
        "p_r2_multi": float(m_both.pvalues[2]),
        "p_joint_llr": float(m_both.llr_pvalue),
        "p_r1_uni": float(m_1.pvalues[1]),
        "p_r2_uni": float(m_2.pvalues[1]),
        "ext_auc_locked": auc_ext,
        "ext_auc_lo": float(np.percentile(boot_aucs, 2.5)),
        "ext_auc_hi": float(np.percentile(boot_aucs, 97.5)),
    }

    return pd.DataFrame(qpcr_single), pd.DataFrame(ratio_rows), pd.DataFrame(batch_shifts), model_info


def main() -> None:
    ap = argparse.ArgumentParser(description="Live audit of Han et al., Communications Medicine (2026).")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_han_2026",
        help="Directory to cache downloaded Springer Nature workbooks.",
    )
    ap.add_argument("--moesm4", type=Path, default=None, help="Optional local path to MOESM4_ESM.xlsx.")
    ap.add_argument("--moesm5", type=Path, default=None, help="Optional local path to MOESM5_ESM.xlsx.")
    args = ap.parse_args()

    p4 = fetch_file(MOESM4_URL, args.cache_dir / "43856_2026_1854_MOESM4_ESM.xlsx", args.moesm4)
    p5 = fetch_file(MOESM5_URL, args.cache_dir / "43856_2026_1854_MOESM5_ESM.xlsx", args.moesm5)
    print(f"Using workbooks: {p4.name} ({p4.stat().st_size / 1e3:.1f} KB), {p5.name} ({p5.stat().st_size / 1e3:.1f} KB)")

    disc_df, ratio_rows = audit_discovery_rnaseq(p4)
    qpcr_df, ratio_df, shift_df, model_info = audit_qpcr_cohorts(p5, ratio_rows)

    print("\n" + "=" * 92)
    print("2. DISCOVERY RNA-SEQ vs RT-qPCR TRAINING (Fig 3A, 45 - Ct minus panel mean): SIGN COMPARISON")
    print("=" * 92)
    cmp_df = disc_df.merge(qpcr_df, on="miRNA", how="inner")
    for _, r in cmp_df.iterrows():
        conc = "CONCORDANT" if r["rnaseq_dir"] == r["qpcr_dir"] else "OPPOSITE_SIGN"
        print(
            f"  {r['miRNA']:15s} | RNA-seq mean={r['rnaseq_log2fc_tmm']:+.3f} "
            f"[{r['rnaseq_ci_lo']:+.3f}, {r['rnaseq_ci_hi']:+.3f}] (Welch p={r['rnaseq_welch_p']:.2e}, FDR={r['rnaseq_fdr_welch']:.4f}) | "
            f"qPCR mean={r['qpcr_delta_mean']:+.3f} [{r['qpcr_ci_lo']:+.3f}, {r['qpcr_ci_hi']:+.3f}] "
            f"(Welch p={r['qpcr_welch_p']:.2e}; dMed={r['qpcr_delta_med']:+.3f}, MWU p={r['qpcr_mwu_p']:.2e}) | {conc}"
        )

    print("\nDenominator & reference miRNAs in Discovery RNA-seq (TMM log2FC, LC - HC):")
    for m in ["hsa-miR-126-3p", "hsa-miR-126-5p", "hsa-miR-223-3p", "hsa-miR-451a", "hsa-miR-23a-3p", "hsa-miR-122-5p"]:
        r = disc_df.loc[disc_df["miRNA"] == m].iloc[0]
        print(
            f"  {m:15s} | HC={r['hc_tmm_cpm']:8.1f} vs LC={r['lc_tmm_cpm']:8.1f} TMM-CPM | "
            f"log2FC={r['rnaseq_log2fc_tmm']:+.4f} (Welch p={r['rnaseq_welch_p']:.2e}, FDR={r['rnaseq_fdr_welch']:.4f})"
        )

    print("\n" + "=" * 92)
    print("3. HEADLINE miRNA RATIOS ACROSS ALL THREE COHORTS (RNA-seq vs RT-qPCR Batches 1 & 2)")
    print("=" * 92)
    for _, r in ratio_df.iterrows():
        hem_str = f" | hem rho={r['hem_rho']:+.3f} (p={r['hem_p']:.4f})" if pd.notna(r["hem_rho"]) else ""
        print(
            f"  {r['ratio']:30s} | {r['cohort']:26s} ({int(r['n_lc']):2d} LC vs {int(r['n_hc']):2d} HC) | "
            f"mean={r['delta_mean']:+.3f} [{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}] ({r['direction_in_LC']:12s}) | "
            f"Welch p={r['welch_p']:.2e}, MWU p={r['mwu_p']:.2e} | "
            f"AUROC(lo)={r['auroc_lower_in_LC']:.4f}, AUROC(hi)={r['auroc_higher_in_LC']:.4f}{hem_str}"
        )

    print("\n" + "=" * 92)
    print("4. INTER-COHORT RT-qPCR SHIFT (Batch 2 minus Batch 1) & LOCKED TWO-RATIO MODEL")
    print("=" * 92)
    for _, r in shift_df.iterrows():
        print(
            f"  {r['ratio']:30s} | Gap B1={r['disease_gap_b1']:+.4f}, B2={r['disease_gap_b2']:+.4f} | "
            f"Shift HC={r['batch2_minus_batch1_HC']:+.4f} (p={r['p_shift_HC']:.2e}), "
            f"LC={r['batch2_minus_batch1_LC']:+.4f} (p={r['p_shift_LC']:.2e}) | "
            f"HC Shift/Gap = {r['shift_over_gap_b1']:.2f}x (B1), {r['shift_over_gap_b2']:.2f}x (B2)"
        )
    print(
        f"  Two-ratio logistic model (MOESM5 Batch 1 -> locked Batch 2): "
        f"train corr r={model_info['ratio_corr_train']:.2f} | "
        f"univariate p={model_info['p_r1_uni']:.4f} & {model_info['p_r2_uni']:.4f} | "
        f"multivariable OR={model_info['or_r1']:.3f} (p={model_info['p_r1_multi']:.3f}) & "
        f"OR={model_info['or_r2']:.3f} (p={model_info['p_r2_multi']:.3f}), joint LLR p={model_info['p_joint_llr']:.4f} | "
        f"locked external AUROC={model_info['ext_auc_locked']:.3f} "
        f"(95% bootstrap CI {model_info['ext_auc_lo']:.2f}-{model_info['ext_auc_hi']:.2f})"
    )


if __name__ == "__main__":
    main()

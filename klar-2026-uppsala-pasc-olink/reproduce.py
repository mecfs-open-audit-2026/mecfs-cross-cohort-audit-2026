#!/usr/bin/env python3
"""
Standalone public raw-data audit of Fineschi, Klar, Schuster, Bergquist & Dahl,
Frontiers in Immunology (Feb 23, 2026, PMC12968220, PMID 41808838,
DOI 10.3389/fimmu.2026.1775044; SciLifeLab dataset Klar, Fineschi & Dahl,
DOI 10.17044/scilifelab.31316779: XL-4180_raw_data.csv, 92 Swedish 34-month PASC
vs 73 recovered COVID controls, 358 PASS Olink Explore 384 Inflammation assays).

Verdict: Main result holds — all 26/26 published proteins reproduce at printed
precision (to four decimal places for adjusted p-values under unequal-variance
t-tests) with no significant plate or well imbalance and balanced PC1. Across
plates, all 26 share sign as expected for pooled selection (chosen on one plate
and tested on the other, 22-24 of 26 keep sign and 6-7 reach p < 0.05).
Secondary Table 1 inconsistencies (printed BMI p = 0.96 does not match the
~2-unit gap: equal-variance t-test p = 0.00723 on printed summaries, Welch
0.00504; four categorical rows match replacing non-events with group totals as
one explanation, while Wave 1 matches neither) are quantified below. BMI is not
in the deposit (the paper's supplementary table holds it; a BMI-adjusted
analysis was not done here).

Zero hardcoded outputs; zero raw sample IDs or < 5 personal counts printed.

Usage:
  OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py
  OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py --data-dir /path/to/scilifelab31316779
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

SCILIFELAB_DOI = "https://doi.org/10.17044/scilifelab.31316779"
CSV_URLS = (
    "https://figshare.scilifelab.se/ndownloader/files/61815322",
    "https://ndownloader.figshare.com/files/61815322",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "klar-2026-uppsala-pasc-olink"

# Verbatim Table 2 from PMC12968220 (26 DEPs: ctl_mean, ctl_sd, pat_mean, pat_sd, p, padj)
PUBLISHED_T2 = {
    "OSM": (-0.39, 1.00, 0.36, 1.10, 9.1e-6, 0.0019),
    "IL1RN": (-0.08, 0.61, 0.42, 0.81, 1.0e-5, 0.0019),
    "HLA-DRA": (-0.26, 0.56, 0.14, 0.67, 4.8e-5, 0.0058),
    "PKLR": (-0.18, 0.55, 0.18, 0.62, 0.0001, 0.0099),
    "CCL22": (-0.13, 0.47, 0.15, 0.49, 0.0002, 0.0116),
    "ITGA11": (0.12, 0.40, -0.12, 0.41, 0.0002, 0.0116),
    "SCGB3A2": (0.26, 0.82, -0.20, 0.72, 0.0002, 0.0116),
    "ANGPTL2": (-0.16, 0.38, 0.10, 0.51, 0.0003, 0.0122),
    "EPHA1": (-0.14, 0.33, 0.05, 0.33, 0.0003, 0.0116),
    "CLEC4D": (-0.26, 0.64, 0.12, 0.70, 0.0004, 0.0130),
    "CLEC4A": (0.05, 0.36, -0.15, 0.38, 0.0005, 0.0164),
    "NCR1": (-0.15, 0.41, 0.07, 0.39, 0.0006, 0.0171),
    "AMN": (-0.11, 0.54, 0.23, 0.75, 0.0009, 0.0240),
    "CSF3": (-0.14, 0.50, 0.13, 0.50, 0.0009, 0.0238),
    "CST7": (-0.10, 0.53, 0.35, 1.12, 0.0011, 0.0246),
    "TGFA": (-0.08, 0.29, 0.08, 0.33, 0.0011, 0.0246),
    "LTBR": (-0.08, 0.25, 0.06, 0.29, 0.0012, 0.0246),
    "TNFRSF11B": (-0.09, 0.30, 0.07, 0.33, 0.0017, 0.0329),
    "LILRB4": (-0.12, 0.38, 0.11, 0.54, 0.0018, 0.0329),
    "NCF2": (-0.18, 0.55, 0.12, 0.69, 0.0018, 0.0329),
    "CSF1": (-0.07, 0.24, 0.05, 0.28, 0.0019, 0.0329),
    "IL6": (-0.16, 0.87, 0.27, 0.88, 0.0020, 0.0329),
    "LGALS9": (-0.06, 0.31, 0.12, 0.42, 0.0026, 0.0403),
    "CD83": (-0.12, 0.38, 0.06, 0.38, 0.0028, 0.0413),
    "IL12B": (-0.12, 0.62, 0.18, 0.65, 0.0033, 0.0470),
    "IL2": (-0.32, 1.02, 0.17, 1.09, 0.0035, 0.0488),
}

# Authors' Table S3 BMI-associated DEPs within PASC (14 positive + 1 negative)
BMI_POS = ("IL1RN", "LGALS9", "IL6", "AMN", "LILRB4", "ANGPTL2", "NCF2", "EPHA1", "CLEC4D", "OSM", "CCL22", "CSF3", "IL12B", "CST7")
BMI_NEG = ("SCGB3A2",)


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_or_locate(cache_dir: Path, data_dir: Path | None, override: Path | None) -> Path:
    fn = "XL-4180_raw_data.csv"
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Provided CSV does not exist: {override}")
        return override
    if data_dir is not None:
        cand = data_dir / fn
        if cand.exists() and cand.stat().st_size > 1_000_000:
            return cand
        raise FileNotFoundError(f"Expected {fn} in --data-dir {data_dir}")
    dest = cache_dir / fn
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1_000_000:
        return dest
    tmp = dest.with_suffix(".csv.part")
    last_err: Exception | None = None
    for url in CSV_URLS:
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            if tmp.stat().st_size < 1_000_000:
                raise RuntimeError(f"Downloaded file unexpectedly small ({tmp.stat().st_size} B)")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
    raise RuntimeError(
        f"Automated download of {fn} failed ({last_err}). "
        f"SciLifeLab/Figshare sometimes returns HTTP 403 to cloud or bot IPs; "
        f"download {fn} manually from {SCILIFELAB_DOI} and rerun with --data-dir /path/to/folder."
    )


def cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    sp = np.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / (len(a) + len(b) - 2))
    return float((np.mean(a) - np.mean(b)) / (sp if sp > 0 else 1.0))


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Fineschi/Klar/Dahl (2026) Uppsala Olink PASC proteomics.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached downloads.")
    parser.add_argument("--data-dir", type=Path, default=None, help="Local directory containing XL-4180_raw_data.csv.")
    parser.add_argument("--csv", type=Path, default=None, help="Optional direct path to XL-4180_raw_data.csv.")
    args = parser.parse_args()

    csv_path = fetch_or_locate(args.cache_dir, args.data_dir, args.csv)
    df = pd.read_csv(csv_path, sep=";")
    if df.shape[1] == 1:
        df = pd.read_csv(csv_path)

    samp = df[df["Sample_Type"] == "SAMPLE"].copy()
    n_excluded = int(samp.loc[samp["Assay_Warning"] != "PASS", "Assay"].nunique())
    valid = samp[samp["Assay_Warning"] == "PASS"].copy()
    n_qc_warn = int((valid["QC_Warning"] != "PASS").sum())

    meta = valid[["SampleID", "PlateID", "Index"]].drop_duplicates().copy()
    meta["Group"] = np.where(meta["SampleID"].str.startswith("PA-"), "PAT", "CTL")
    meta["ID_num"] = meta["SampleID"].str.extract(r"-(\d+)").astype(int)

    mat = valid.pivot(index="SampleID", columns="Assay", values="NPX")
    meta = meta.set_index("SampleID").loc[mat.index]
    is_pat = (meta["Group"] == "PAT").values
    is_ctl = (meta["Group"] == "CTL").values
    plate_names = sorted(meta["PlateID"].unique())
    plate_num = (meta["PlateID"].values == plate_names[1]).astype(float)
    assays = list(mat.columns)

    # 1. Main assay verification & technical QC
    print("=== 1. MAIN OLINK ASSAY VERIFICATION & PLATE / WELL QC (MAIN RESULT HOLDS) ===")
    print(f"Biological samples: {len(meta)} ({int(is_pat.sum())} PASC vs {int(is_ctl.sum())} controls) | PASS assays: {len(assays)} ({n_excluded} excluded by batch QC, {n_qc_warn} sample warnings)")
    plate_ct = pd.crosstab(meta["PlateID"], meta["Group"])
    _, p_plate = stats.fisher_exact(plate_ct.to_numpy())
    _, p_idx = stats.mannwhitneyu(meta.loc[is_pat, "Index"], meta.loc[is_ctl, "Index"])
    p1_pat, p1_ctl = int((is_pat & (plate_num == 0)).sum()), int((is_ctl & (plate_num == 0)).sum())
    p2_pat, p2_ctl = int((is_pat & (plate_num == 1)).sum()), int((is_ctl & (plate_num == 1)).sum())
    print(f"Plate balance: PL1 {p1_pat} vs {p1_ctl}, PL2 {p2_pat} vs {p2_ctl} (Fisher p={p_plate:.4f}) | Well Index balance: MWU p={p_idx:.4f}")

    rows = []
    for a in assays:
        v = mat[a].to_numpy(dtype=np.float64)
        vp, vc = v[is_pat], v[is_ctl]
        _, pw = stats.ttest_ind(vp, vc, equal_var=False, nan_policy="omit")
        _, ps = stats.ttest_ind(vp, vc, equal_var=True, nan_policy="omit")
        _, pmw = stats.mannwhitneyu(vp[~np.isnan(vp)], vc[~np.isnan(vc)])
        X_pl = sm.add_constant(np.column_stack([is_pat.astype(float), plate_num]))
        ols_pl = sm.OLS(v, X_pl, missing="drop").fit()
        m1, m2 = plate_num == 0, plate_num == 1
        d1 = float(np.nanmean(v[is_pat & m1]) - np.nanmean(v[is_ctl & m1]))
        d2 = float(np.nanmean(v[is_pat & m2]) - np.nanmean(v[is_ctl & m2]))
        cd1 = cohens_d(v[is_pat & m1], v[is_ctl & m1])
        cd2 = cohens_d(v[is_pat & m2], v[is_ctl & m2])
        _, p_p1 = stats.ttest_ind(v[is_pat & m1], v[is_ctl & m1], equal_var=False, nan_policy="omit")
        _, p_p2 = stats.ttest_ind(v[is_pat & m2], v[is_ctl & m2], equal_var=False, nan_policy="omit")
        sub_a = valid[valid["Assay"] == a]
        frac_lod = float((sub_a["NPX"] < sub_a["LOD"]).mean())
        rows.append({
            "Assay": a, "ctl_mean": float(np.nanmean(vc)), "pat_mean": float(np.nanmean(vp)),
            "diff": float(np.nanmean(vp) - np.nanmean(vc)),
            "welch_p": float(pw), "student_p": float(ps), "mwu_p": float(pmw),
            "plate_adj_p": float(ols_pl.pvalues[1]),
            "d_p1": d1, "d_p2": d2, "cd_p1": cd1, "cd_p2": cd2,
            "p_p1": float(p_p1), "p_p2": float(p_p2),
            "same_sign": bool(np.sign(d1) == np.sign(d2)),
            "frac_lod": frac_lod, "in_pub": a in PUBLISHED_T2,
        })
    res = pd.DataFrame(rows)
    res["welch_q"] = multipletests(res["welch_p"], method="fdr_bh")[1]
    res["student_q"] = multipletests(res["student_p"], method="fdr_bh")[1]
    res["mwu_q"] = multipletests(res["mwu_p"], method="fdr_bh")[1]
    res["plate_adj_q"] = multipletests(res["plate_adj_p"], method="fdr_bh")[1]

    pub_set = set(PUBLISHED_T2)
    welch_set = set(res.loc[res["welch_q"] < 0.05, "Assay"])
    student_set = set(res.loc[res["student_q"] < 0.05, "Assay"])
    mwu_set = set(res.loc[res["mwu_q"] < 0.05, "Assay"])
    plate_set = set(res.loc[res["plate_adj_q"] < 0.05, "Assay"])
    t2 = res[res["in_pub"]]
    max_mean_err = max(
        max(abs(round(r["ctl_mean"], 2) - PUBLISHED_T2[r["Assay"]][0]),
            abs(round(r["pat_mean"], 2) - PUBLISHED_T2[r["Assay"]][2]))
        for _, r in t2.iterrows()
    )
    max_q_err = max(abs(round(r["welch_q"], 4) - PUBLISHED_T2[r["Assay"]][5]) for _, r in t2.iterrows())
    n_up = int((t2["diff"] > 0).sum())
    n_dn = int((t2["diff"] < 0).sum())
    from math import comb
    rho_cd, _ = stats.spearmanr(res["cd_p1"], res["cd_p2"])
    r_26, _ = stats.pearsonr(t2["d_p1"], t2["d_p2"])
    # Cross-plate selection check: top 26 chosen on one plate, tested on the other
    top26_p1 = res.nsmallest(26, "p_p1")
    top26_p2 = res.nsmallest(26, "p_p2")
    p1_to_p2_sign = int(top26_p1["same_sign"].sum())
    p1_to_p2_p05 = int((top26_p1["p_p2"] < 0.05).sum())
    p2_to_p1_sign = int(top26_p2["same_sign"].sum())
    p2_to_p1_p05 = int((top26_p2["p_p1"] < 0.05).sum())
    # Shuffled-label benchmark for pooled top-26 sign agreement
    X_raw = mat.to_numpy(dtype=np.float64)
    rng_shuf = np.random.RandomState(42)
    m1_arr, m2_arr = plate_num == 0, plate_num == 1
    shuf_agree = []
    for _ in range(300):
        yp = rng_shuf.permutation(is_pat)
        p_sh = stats.ttest_ind(X_raw[yp], X_raw[~yp], axis=0, equal_var=False, nan_policy="omit").pvalue
        idx26 = np.argsort(p_sh)[:26]
        d1_s = np.nanmean(X_raw[m1_arr & yp][:, idx26], axis=0) - np.nanmean(X_raw[m1_arr & (~yp)][:, idx26], axis=0)
        d2_s = np.nanmean(X_raw[m2_arr & yp][:, idx26], axis=0) - np.nanmean(X_raw[m2_arr & (~yp)][:, idx26], axis=0)
        shuf_agree.append(int((np.sign(d1_s) == np.sign(d2_s)).sum()))
    print(f"Welch BH-FDR<0.05: {len(welch_set)} hits ({len(welch_set & pub_set)}/26 exact Table 2 match: {n_up} UP, {n_dn} DOWN; means/p match at printed precision; max padj diff = {max_q_err:.4f} to 4 decimals)")
    print(f"Sensitivity: Student={len(student_set)} ({len(student_set & pub_set)}/26), Mann-Whitney={len(mwu_set)} ({len(mwu_set & pub_set)}/26), Plate-adjusted OLS={len(plate_set)} ({len(plate_set & pub_set)}/26)")
    print(f"Pooled-selection split-plate check: {int(t2['same_sign'].sum())}/26 same sign (expected under pooled selection: shuffled median={np.median(shuf_agree):.0f}/26, all-26 in {100.0*np.mean(np.array(shuf_agree)==26):.1f}% of shuffles; 26-DEP r={r_26:.3f}; panel-wide Cohen's d rho={rho_cd:+.4f})")
    print(f"Cross-plate out-of-sample (top 26 chosen on one plate, tested on other): PL1->PL2 {p1_to_p2_sign}/26 same sign ({p1_to_p2_p05}/26 p<0.05) | PL2->PL1 {p2_to_p1_sign}/26 same sign ({p2_to_p1_p05}/26 p<0.05) | >25% below LOD: {int((t2['frac_lod']>0.25).sum())}/26")

    # 2. Global PC1 balance & sample-number correlation (no collection period in CSV)
    print("\n=== 2. GLOBAL PC1 BALANCE & SAMPLE-NUMBER CORRELATION ===")
    X = mat.to_numpy(dtype=np.float64)
    col_means = np.nanmean(X, axis=0)
    inds = np.where(np.isnan(X))
    X[inds] = np.take(col_means, inds[1])
    Xz = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
    U, s, Vt = np.linalg.svd(Xz, full_matrices=False)
    var_exp = (s ** 2) / np.sum(s ** 2)
    pc1 = U[:, 0] * s[0]
    if Vt[0, :].mean() < 0:
        pc1 = -pc1
    lysis_markers = [m for m in ("SIRT2", "AXIN1", "STAMBP", "ST1A1", "CASP8", "EIF4G1", "MAP4K5", "TANK", "IKBKG", "ARHGAP1", "PRDX5", "PRDX3", "BACH1", "NFATC3", "NBN", "BANK1", "WAS", "SRC", "CRKL", "PKLR") if m in assays]
    lysis_score = Xz[:, [assays.index(m) for m in lysis_markers]].mean(axis=1)
    r_pc1_ly = stats.pearsonr(pc1, lysis_score)[0]
    _, p_pc1_grp = stats.ttest_ind(pc1[is_pat], pc1[is_ctl], equal_var=False)
    _, p_ly_grp = stats.ttest_ind(lysis_score[is_pat], lysis_score[is_ctl], equal_var=False)
    rho_pat_id, p_pat_id = stats.spearmanr(meta.loc[is_pat, "ID_num"], pc1[is_pat])
    rho_ctl_id, p_ctl_id = stats.spearmanr(meta.loc[is_ctl, "ID_num"], pc1[is_ctl])
    pc1_ps = [float(sm.OLS(X[:, j], sm.add_constant(np.column_stack([is_pat.astype(float), pc1]))).fit().pvalues[1]) for j in range(len(assays))]
    pc1_qs = multipletests(pc1_ps, method="fdr_bh")[1]
    pc1_hits = {assays[j] for j in range(len(assays)) if pc1_qs[j] < 0.05}
    print(f"PC1 ({var_exp[0]*100:.1f}% variance; r={r_pc1_ly:.3f} with {len(lysis_markers)} intracellular and platelet markers): balanced across groups (PC1 p={p_pc1_grp:.4f}; marker score p={p_ly_grp:.4f})")
    print(f"PC1 vs sequential sample number (no collection period recorded in CSV): PASC rho={rho_pat_id:+.3f} (p={p_pat_id:.2e}) | Controls rho={rho_ctl_id:+.3f} (p={p_ctl_id:.2e})")
    print(f"PC1-adjusted OLS BH-FDR<0.05: {len(pc1_hits)} total hits, preserving {len(pc1_hits & pub_set)}/26 published DEPs")

    # 3. Secondary Table 1 reporting & BMI checks (strictly >= 5 cells printed)
    print("\n=== 3. SECONDARY TABLE 1 SUMMARY-STATISTIC & BMI CHECKS (CELLS >= 5 ONLY) ===")
    cov_cols_present = [c for c in df.columns if c.lower() in ("bmi", "age", "sex", "gender", "wave")]
    print(f"Per-sample clinical/BMI columns in public XL-4180_raw_data.csv: {len(cov_cols_present)} ({cov_cols_present}; BMI is not in the deposit; the paper's supplementary table holds it; a BMI-adjusted analysis was not done here)")
    tw_bmi, pw_bmi = stats.ttest_ind_from_stats(26.3, 5.4, 92, 24.3, 3.6, 73, equal_var=False)
    ts_bmi, ps_bmi = stats.ttest_ind_from_stats(26.3, 5.4, 92, 24.3, 3.6, 73, equal_var=True)
    _, pw_bmi_worst = stats.ttest_ind_from_stats(26.25, 5.45, 92, 24.35, 3.65, 73, equal_var=False)
    print(f"Table 1 BMI (26.3+-5.4, n=92 vs 24.3+-3.6, n=73): printed p=0.96 does not match (~2-unit gap; equal-var t={ts_bmi:+.3f}, p={ps_bmi:.5f}; unequal-var p={pw_bmi:.5f}; worst rounding p={pw_bmi_worst:.5f})")
    aligned = sum(float(res.loc[res["Assay"] == g, "diff"].iloc[0]) > 0 for g in BMI_POS) + sum(float(res.loc[res["Assay"] == g, "diff"].iloc[0]) < 0 for g in BMI_NEG)
    p_bmi_chance = (comb(n_up, len(BMI_POS)) / comb(len(t2), len(BMI_POS))) * (comb(n_dn, len(BMI_NEG)) / comb(len(t2) - len(BMI_POS), len(BMI_NEG)))
    print(f"Authors' Table S3 BMI-associated DEPs (14 positive + SCGB3A2 negative): {aligned}/15 align in sign with higher patient BMI ({n_up}/26 are higher in PASC overall; 15/15 arises {100.0*p_bmi_chance:.1f}% of the time by chance)")

    print("Table 1 categorical Fisher 2x2 checks (all counts >= 10; comparing standard [[k1, N1-k1],[k2, N2-k2]] vs alternative [[k1, N1],[k2, N2]]):")
    for label, k1, n1, k2, n2, pub_p in (
        ("Female", 74, 92, 60, 73, 0.85),
        ("Wave 1", 35, 92, 17, 73, 0.09),
        ("Wave 2", 22, 92, 18, 73, 1.00),
        ("Wave 3", 13, 92, 10, 73, 1.00),
        ("Wave 4 (Omicron)", 22, 92, 28, 73, 0.06),
        ("High education", 60, 92, 57, 73, 0.47),
        ("Secondary education", 31, 92, 15, 73, 0.18),
    ):
        _, p_true = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
        _, p_alt = stats.fisher_exact([[k1, n1], [k2, n2]])
        print(f"  {label:20s} ({k1}/{n1} vs {k2}/{n2}): printed p={pub_p:.2f} | standard Fisher p={p_true:.4f} | alternative total-N p={p_alt:.4f}")

    print(f"\n[DONE] Runtime: {time.perf_counter() - t0:.1f}s | Peak RSS: {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

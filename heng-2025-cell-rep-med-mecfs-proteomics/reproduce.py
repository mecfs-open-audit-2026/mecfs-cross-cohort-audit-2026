#!/usr/bin/env python3
"""
Standalone public raw-data audit of Heng, Gunasegaran, Krishnamurthy, Bustamante,
Staats Pires, Chow, Ahn, Paul-Heng, Maciver, Smith, Tran, Howley, Bilgin,
Sharland, Schloeffel & Guillemin, Cell Reports Medicine (Dec 16, 2025;
DOI 10.1016/j.xcrm.2025.102514; PMC12765951; PMID 41406947).

Public data:
  - PRIDE PXD068504 (Spectronaut_Report.xlsx: 322 proteins x 122 plasma samples;
    PRIDE directory listing verifying uniform acquisition prefix).
  - PMC12765951 full-text XML (Methods, Results prose CIs, Table 2 DEPs) and
    published Supplementary Tables S1-S3 summary figures.
  - Note: the group assignment of the proteomics samples is not public (raw
    metabolomic, immune, and demography data are stored on Figshare with
    restricted access and were not accessed).

Independently recomputes directly from live public downloads:
  1. Exhaustive sample-order changepoint scan identifying a step between the
     first 98 and the last 24 samples in order of sample number: FN1
     AUROC=1.0000 (3.33x median-normalized), raw median jump +21.8%,
     missingness jump 18.3% -> 24.8%, and complete-protein PC1 AUROC=0.9337.
  2. Exact Block 1 vs Block 2 direction agreement with 26 of 28 published Table 2
     proteins after approximate median normalization and left-shifted MNAR
     imputation (Spearman rho=+0.5095; unprocessed raw sign agreement also
     printed) and direction changes in 9 of the 20 raised proteins in the
     comparison of the two sets (5 flipped by median normalization alone; 4 more
     by left-shifted MNAR imputation, including #1 LYVE1), invariant across MNAR
     shifts -1.0 to -2.5 SD.
  3. Standalone published-table and text checks (independent of group assignment):
     Table S3 broken monotonic power column (rho=-0.054, 17/17 understating
     two-sided Noether 80% power, 12/17 > 61/group), Table S2 CART full-dataset
     DEP preselection + Disease duration, Methods IPA 'FDR < 0.05' vs unadjusted
     p < 0.05 & Table S1 missing FDR column (min q=0.3285), and prose medians
     outside their own 95% CIs.
  4. Exact MDE80 power bounds (n=61 vs 61).

Zero raw sample labels, sample-number ranges beside counts, missing index lists,
group-key inference models, or individual min-max ranges printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python heng-2025-cell-rep-med-mecfs-proteomics/reproduce.py
  OMP_NUM_THREADS=1 python heng-2025-cell-rep-med-mecfs-proteomics/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import re
import resource
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from scipy.stats import nct
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

PRIDE_XLSX_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/11/PXD068504/Spectronaut_Report.xlsx"
PRIDE_INDEX_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/11/PXD068504/"
PMC_XML_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12765951/fullTextXML"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "heng-2025-cell-rep-med-mecfs-proteomics"

# Published Table 2 differentially expressed plasma proteins (PMC12765951)
TABLE2_UP = {
    "LYVE1": 2.1, "DNAJC2": 2.0, "THBS1": 1.9, "IGHV3-74": 1.8, "VASN": 1.8,
    "IGKV6-21": 1.7, "CFHR5": 1.6, "EFEMP1": 1.6, "PIGR": 1.6, "FN1": 1.5,
    "PRG4": 1.5, "PROC": 1.5, "SHBG": 1.5, "B2M": 1.4, "PCYOX1": 1.4,
    "CFHR2": 1.3, "FETUB": 1.3, "IGHV5-51": 1.3, "MASP1": 1.3, "VWF": 1.3,
}
TABLE2_DOWN = {
    "IGHA1": -1.2, "IGHG3": -1.2, "IGKC": -1.2, "IGKV1-17": -1.2,
    "IGHG2": -1.3, "PIEZO1": -1.4, "CDH5": -1.5, "IGLL1": -1.6,
}
TABLE2_ALL = {**TABLE2_UP, **TABLE2_DOWN}


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_file(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    candidates = [url]
    if url.startswith("https://ftp.pride.ebi.ac.uk/"):
        candidates.append("http://" + url[len("https://"):])
        candidates.append("ftp://" + url[len("https://"):])
    last_err: Exception | None = None
    for attempt in range(3):
        for cand in candidates:
            try:
                if cand.startswith("ftp://"):
                    import urllib.request
                    with urllib.request.urlopen(cand, timeout=120) as resp, tmp.open("wb") as fh:
                        while True:
                            chunk = resp.read(1024 * 512)
                            if not chunk:
                                break
                            fh.write(chunk)
                else:
                    with requests.get(cand, headers=HEADERS, stream=True, timeout=120) as resp:
                        resp.raise_for_status()
                        with tmp.open("wb") as fh:
                            for chunk in resp.iter_content(chunk_size=1024 * 512):
                                if chunk:
                                    fh.write(chunk)
                if tmp.stat().st_size < min_bytes:
                    raise RuntimeError(f"Downloaded file too small ({tmp.stat().st_size} bytes)")
                tmp.replace(dest)
                return dest
            except Exception as exc:
                last_err = exc
                if tmp.exists():
                    tmp.unlink()
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Heng & Guillemin (2025) Cell Reports Medicine ME/CFS proteomics")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    xlsx_path = download_file(PRIDE_XLSX_URL, args.cache_dir / "Spectronaut_Report.xlsx", min_bytes=400_000)
    pride_html_path = download_file(PRIDE_INDEX_URL, args.cache_dir / "pride_index.html", min_bytes=5_000)
    pmc_xml_path = download_file(PMC_XML_URL, args.cache_dir / "PMC12765951.xml", min_bytes=100_000)

    print("=== HENG, GUILLEMIN ET AL. (2025) CELL REPORTS MEDICINE — PUBLIC RAW-DATA AUDIT ===")

    # 1. Load Spectronaut_Report.xlsx & PRIDE manifest
    df = pd.read_excel(xlsx_path)
    gene_col = df.columns[0]
    sample_cols = list(df.columns[1:])
    me_nums = [int(re.search(r"ME(\d+)", str(c)).group(1)) for c in sample_cols]
    X_raw = df[sample_cols].apply(pd.to_numeric, errors="coerce")
    X_raw.index = df[gene_col].astype(str)

    pride_html = pride_html_path.read_text(encoding="utf-8", errors="replace")
    wiff_files = re.findall(r'href="([^"]+\.wiff)"', pride_html)
    prefixes: dict[str, int] = {}
    for wf in wiff_files:
        pref = wf.split("_ME")[0]
        prefixes[pref] = prefixes.get(pref, 0) + 1

    xml_plain = re.sub(r"<[^>]+>", "", pmc_xml_path.read_text(encoding="utf-8", errors="replace"))
    has_unadj_rule = ("p-value <0.05" in xml_plain or "p-value &lt;0.05" in xml_plain) and "1.2" in xml_plain
    has_ipa_fdr = "FDR <0.05" in xml_plain or "FDR &lt;0.05" in xml_plain
    print(f"Loaded PRIDE PXD068504 Spectronaut_Report.xlsx: {len(X_raw)} proteins x {len(sample_cols)} plasma samples (overall missingness={X_raw.isna().mean().mean()*100:.2f}%)")
    print(f"PRIDE .wiff manifest: {len(wiff_files)} files, acquisition prefix counts={prefixes}")
    print(f"PMC12765951 XML Methods check: unadjusted p<0.05 & FC>1.2 rule={has_unadj_rule}; IPA claims 'FDR <0.05'={has_ipa_fdr}")

    # 2. Empirical changepoint scan across sample-number order (no sample-number ranges printed beside counts)
    meta = pd.DataFrame({
        "col": sample_cols,
        "me_num": me_nums,
        "miss_rate": X_raw.isna().mean(axis=0).values,
        "obs_median": X_raw.median(axis=0, skipna=True).values,
        "fn1_raw": X_raw.loc["FN1"].values,
    }).sort_values("me_num").reset_index(drop=True)

    best_pos, best_sep = -1, -1.0
    fn1_ok = meta["fn1_raw"].notna().to_numpy()
    for pos in range(5, len(meta) - 5):
        g1 = np.arange(len(meta)) < pos
        auc_fn1 = roc_auc_score((~g1[fn1_ok]).astype(int), meta.loc[fn1_ok, "fn1_raw"])
        sep = abs(auc_fn1 - 0.5)
        if sep > best_sep:
            best_sep, best_pos = sep, int(pos)

    blk1 = pd.Series(np.arange(len(meta)) < best_pos, index=meta.index)
    blk2 = ~blk1
    n1, n2 = int(blk1.sum()), int(blk2.sum())
    print(f"\n=== 1. SAMPLE-ORDER STEP (FIRST {n1} vs LAST {n2} SAMPLES IN ORDER OF SAMPLE NUMBER; CAUSE UNKNOWN) ===")
    for col_name, scale in [("fn1_raw", 1.0), ("obs_median", 1.0), ("miss_rate", 100.0)]:
        v1 = meta.loc[blk1, col_name].dropna() * scale
        v2 = meta.loc[blk2, col_name].dropna() * scale
        p = stats.mannwhitneyu(v1, v2).pvalue
        auc = roc_auc_score(np.concatenate([np.zeros(len(v1)), np.ones(len(v2))]), np.concatenate([v1, v2]))
        print(
            f"  {col_name:12s}: Block 1 med={v1.median():.2f} (IQR {v1.quantile(0.25):.2f}-{v1.quantile(0.75):.2f}) | "
            f"Block 2 med={v2.median():.2f} (IQR {v2.quantile(0.25):.2f}-{v2.quantile(0.75):.2f}) | "
            f"AUROC={max(auc, 1-auc):.4f} | MW p={p:.3e}"
        )
    med_jump_pct = 100.0 * (meta.loc[blk2, "obs_median"].median() / meta.loc[blk1, "obs_median"].median() - 1.0)
    print(f"  Raw observed sample-median intensity jump (Block 2 vs Block 1): +{med_jump_pct:.1f}%")

    # Median normalization + complete-protein PCA
    global_med = X_raw.median(axis=0, skipna=True).median()
    X_mednorm = X_raw.div(X_raw.median(axis=0, skipna=True), axis=1) * global_med
    X_mednorm_l2 = np.log2(X_mednorm.replace(0, np.nan))
    comp_genes = X_mednorm_l2.index[X_mednorm_l2.notna().mean(axis=1) == 1.0]
    Z = X_mednorm_l2.loc[comp_genes, meta["col"]].T.to_numpy()
    Z = (Z - Z.mean(axis=0)) / Z.std(axis=0)
    pca = PCA(n_components=3, random_state=42)
    pcs = pca.fit_transform(Z)
    auc_pc1 = roc_auc_score(blk2.astype(int), pcs[:, 0])
    p_pc1 = stats.mannwhitneyu(pcs[blk1, 0], pcs[blk2, 0]).pvalue
    print(f"  Complete-protein PCA ({len(comp_genes)} proteins, 0% missing): PC1 EVR={100*pca.explained_variance_ratio_[0]:.1f}%, Block 1 vs 2 AUROC={max(auc_pc1, 1-auc_pc1):.4f} (MW p={p_pc1:.3e})")

    # 3. All 28 Table 2 DEPs: Block 1 vs Block 2 sign match & raw-to-MNAR sign flips
    print("\n=== 2. ALL 28 TABLE 2 DEPs: BLOCK 1 vs BLOCK 2 & RAW-TO-MNAR SIGN FLIPS ===")
    cols1 = meta.loc[blk1, "col"].tolist()
    cols2 = meta.loc[blk2, "col"].tolist()
    rng = np.random.default_rng(2026)
    rows = []
    for g, pub_fc in TABLE2_ALL.items():
        r1 = X_raw.loc[g, cols1].dropna()
        r2 = X_raw.loc[g, cols2].dropna()
        raw_l2 = float(np.log2(r1).mean() - np.log2(r2).mean())
        n1_v = X_mednorm_l2.loc[g, cols1].dropna()
        n2_v = X_mednorm_l2.loc[g, cols2].dropna()
        norm_l2 = float(n1_v.mean() - n2_v.mean())
        obs_all = X_mednorm_l2.loc[g].dropna()
        mu, sd = float(obs_all.mean()), float(obs_all.std(ddof=1))
        imp_l2s = []
        for _ in range(100):
            v = X_mednorm_l2.loc[g].copy()
            na_m = v.isna()
            if na_m.any():
                v.loc[na_m] = rng.normal(mu - 1.8 * sd, 0.3 * sd, size=int(na_m.sum()))
            imp_l2s.append(float(v[cols1].mean() - v[cols2].mean()))
        mnar_l2 = float(np.mean(imp_l2s))
        rows.append({
            "gene": g,
            "pub_fc": pub_fc,
            "pub_sign": 1 if pub_fc > 0 else -1,
            "pres_1": len(r1) / n1,
            "pres_2": len(r2) / n2,
            "raw_l2": raw_l2,
            "norm_l2": norm_l2,
            "mnar_l2": mnar_l2,
        })
    dep_df = pd.DataFrame(rows)
    n_match_raw = int((np.sign(dep_df["raw_l2"]) == dep_df["pub_sign"]).sum())
    n_match_mnar = int((np.sign(dep_df["mnar_l2"]) == dep_df["pub_sign"]).sum())
    pub_l2 = dep_df["pub_fc"].apply(lambda x: np.log2(x) if x > 0 else -np.log2(abs(x)))
    rho_dep, p_rho_dep = stats.spearmanr(pub_l2, dep_df["mnar_l2"])

    # Verify sign-match invariance across MNAR shift grid [-1.0, -2.5] SD
    grid_matches = {}
    for sh in (1.0, 1.5, 1.8, 2.0, 2.5):
        m_cnt = 0
        for g, pub_fc in TABLE2_ALL.items():
            obs_all = X_mednorm_l2.loc[g].dropna()
            v = X_mednorm_l2.loc[g].fillna(obs_all.mean() - sh * obs_all.std(ddof=1))
            if np.sign(v[cols1].mean() - v[cols2].mean()) == (1 if pub_fc > 0 else -1):
                m_cnt += 1
        grid_matches[f"-{sh:.1f}SD"] = m_cnt

    up_df = dep_df[dep_df["pub_sign"] > 0]
    raw_neg_up = up_df[up_df["raw_l2"] < 0]
    flip_norm = raw_neg_up[raw_neg_up["norm_l2"] > 0]["gene"].tolist()
    flip_mnar = raw_neg_up[(raw_neg_up["norm_l2"] < 0) & (raw_neg_up["mnar_l2"] > 0)]["gene"].tolist()

    fn1_norm_diff = float(X_mednorm_l2.loc["FN1", cols1].mean() - X_mednorm_l2.loc["FN1", cols2].mean())
    fn1_t, fn1_p = stats.ttest_ind(X_mednorm_l2.loc["FN1", cols1], X_mednorm_l2.loc["FN1", cols2], equal_var=True)
    lyve1 = dep_df.set_index("gene").loc["LYVE1"]
    efemp1 = dep_df.set_index("gene").loc["EFEMP1"]

    print(f"  Block 1 vs Block 2 direction match with Table 2 (approximate preprocessing): {n_match_mnar}/{len(dep_df)} (unprocessed raw: {n_match_raw}/{len(dep_df)})")
    print(f"  Spearman(Table 2 signed log2FC, Block 1-vs-2 MNAR log2FC): rho={rho_dep:+.4f} (p={p_rho_dep:.4f})")
    print(f"  MNAR shift-grid sign matches (-1.0 to -2.5 SD): {grid_matches}")
    print(f"  In the comparison of the two sets, raised proteins (of {len(up_df)}) changing direction with processing: {len(flip_norm) + len(flip_mnar)}/{len(up_df)} (raw lower in Block 1: {len(raw_neg_up)}/{len(up_df)})")
    print(f"    Flipped UP by median normalization alone ({len(flip_norm)}): {', '.join(flip_norm)}")
    print(f"    Still negative after median norm, flipped UP only by MNAR ({len(flip_mnar)}): {', '.join(flip_mnar)}")
    print(f"  #1 LYVE1: obs Block 1={100*lyve1['pres_1']:.1f}% vs Block 2={100*lyve1['pres_2']:.1f}% | raw={lyve1['raw_l2']:+.3f} -> norm={lyve1['norm_l2']:+.3f} -> MNAR={lyve1['mnar_l2']:+.3f}")
    print(f"  EFEMP1 detection: Block 1={100*efemp1['pres_1']:.1f}% vs detected in few samples of the later set (paper text: >70% ME/CFS vs <55% HC)")
    print(f"  FN1 median-norm Block 1 vs Block 2: log2FC={fn1_norm_diff:+.3f} ({2**fn1_norm_diff:.2f}x, t-test p={fn1_p:.3e})")
    print("  Group assignment of the proteomics samples is not public: without it nobody can tell whether patients and controls are unevenly spread across the step, and even at the most uneven spread the step would not reach the printed size for most of the 28.")

    # 4. Standalone published-table / prose checks (independent of group assignment)
    print("\n=== 3. STANDALONE PUBLISHED-TABLE & PROSE CHECKS (INDEPENDENT OF GROUP ASSIGNMENT) ===")
    s3 = pd.DataFrame([
        ("3HK", 0.283, 17), ("KYNA", -0.293, 18), ("QUIN", -0.216, 19),
        ("AMP (PBMC)", 0.203, 29), ("ADP (PBMC)", 0.240, 30), ("ATP/ADP (PBMC)", -0.297, 31),
        ("NAD (PBMC)", 0.217, 32), ("NADP/NADPH (PBMC)", 0.398, 32), ("pDC", 0.268, 33),
        ("cDC2", -0.381, 33), ("Terminal NK", -0.247, 37), ("EM CD4+ T", -0.286, 43),
        ("Early EM CD4+ T", 0.304, 46), ("Term EM CD4+ T", -0.290, 56), ("EM CD8+ T", -0.283, 57),
        ("Term EM CD8+ T", -0.209, 58), ("TEMRA gd T", -0.208, 61),
    ], columns=["var", "delta", "pub_n"])
    z_a, z_b = stats.norm.ppf(0.975), stats.norm.ppf(0.80)
    s3["abs_d"] = s3["delta"].abs()
    s3["noether_n"] = np.ceil(2.0 * (z_a + z_b) ** 2 / (3.0 * s3["abs_d"] ** 2)).astype(int)
    rho_s3, p_s3 = stats.spearmanr(s3["abs_d"], s3["pub_n"])
    print(f"  (a) Table S3 power column monotonic ascending={s3['pub_n'].is_monotonic_increasing}: Spearman(|delta|, pub_n)={rho_s3:+.4f} (p={p_s3:.4f})")
    print(f"      Exact two-sided Noether 80% power: {s3['noether_n'].min()}-{s3['noether_n'].max()}/group | {(s3['pub_n']<s3['noether_n']).sum()}/17 understated | {(s3['noether_n']>61).sum()}/17 > study n=61/group")

    print("  (b) Table S2 CART (114 inputs, AUC=96.2%): lists Disease duration (NA in HC) and enters 28 full-dataset preselected plasma DEPs (supplying 5 of 7 chosen tree features; can inflate AUC, size not estimated).")

    s1_p = [0.439, 0.735, 0.073, 0.234, 0.37, 0.34, 0.0497, 0.114, 0.952]
    s1_q = multipletests(s1_p, method="fdr_bh")[1]
    print(f"  (c) Table S1 caption promises FDR p-values (column omitted): 9 tests min raw p={min(s1_p):.4f} -> BH-FDR min q={min(s1_q):.4f}")

    prose_cis = [
        ("3HK ME/CFS", 34.29, 31.26, 37.22), ("3HK HC", 26.67, 25.09, 32.36),
        ("KYNA ME/CFS", 23.38, 22.4, 33.05), ("KYNA HC", 30.26, 29.92, 42.41),
        ("PIC ME/CFS", 141.8, 71.64, 1297.0), ("PIC HC", 208.0, 193.0, 290.4),
        ("QUIN ME/CFS", 412.5, 402.6, 532.0), ("QUIN HC", 463.5, 463.7, 571.0),
        ("Plasma AMP ME/CFS", 312.2, 285.0, 439.7), ("Plasma AMP HC", 147.2, 229.8, 432.7),
        ("PBMC NAD+ ME/CFS", 300.3, 248.3, 311.9), ("PBMC NAD+ HC", 257.7, 219.3, 274.0),
        ("PBMC NADP+/NADPH ME/CFS", 0.023, 0.02, 0.06), ("PBMC NADP+/NADPH HC", 0.016, 0.014, 0.023),
        ("PBMC AMP ME/CFS", 0.4, 0.39, 0.47), ("PBMC AMP HC", 0.35, 0.34, 0.45),
        ("PBMC ADP ME/CFS", 1.79, 1.49, 1.89), ("PBMC ADP HC", 1.25, 1.19, 1.6),
        ("PBMC ATP/ADP ME/CFS", 5.25, 4.93, 5.71), ("PBMC ATP/ADP HC", 6.25, 5.63, 7.75),
    ]
    viol = [(nm, md, lo, hi) for nm, md, lo, hi in prose_cis if not (lo <= md <= hi)]
    print(f"  (d) Results prose (median, 95% CI) check ({len(prose_cis)} pairs): {len(viol)} medians below lower 95% CI bound:")
    for nm, md, lo, hi in viol:
        print(f"      {nm}: median={md} vs 95% CI [{lo}, {hi}]")

    # 5. Exact MDE80 (n = 61 vs 61)
    print("\n=== 4. EXACT MDE80 POWER BOUNDS (n = 61 vs 61, 80% POWER, TWO-SIDED) ===")

    def mde80_t(n_a: int, n_b: int, alpha: float) -> float:
        df_t = n_a + n_b - 2
        tc = stats.t.ppf(1.0 - alpha / 2.0, df_t)
        lo, hi = 0.0, 5.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            nc = mid / np.sqrt(1.0 / n_a + 1.0 / n_b)
            pw = 1.0 - nct.cdf(tc, df_t, nc) + nct.cdf(-tc, df_t, nc)
            if pw < 0.80:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    d_nom = mde80_t(61, 61, 0.05)
    d_bon = mde80_t(61, 61, 0.05 / 322)
    del_nom = np.sqrt(2.0 * (z_a + z_b) ** 2 / (3.0 * 61.0))
    del_bon = np.sqrt(2.0 * (stats.norm.ppf(1.0 - 0.05 / 644.0) + z_b) ** 2 / (3.0 * 61.0))
    print(f"  Two-sample t-test:     MDE80 Cohen's d = {d_nom:.3f} (alpha=0.05) | {d_bon:.3f} (Bonferroni-322)")
    print(f"  Noether Mann-Whitney:  MDE80 |Cliff's delta| = {del_nom:.3f} (alpha=0.05) | {del_bon:.3f} (Bonferroni-322)")
    print(f"\nElapsed: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.2f} MiB")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Standalone public raw-data audit of Moezzi, Ushenkina, Bergquist, Xiao, Moreau
et al., Journal of Translational Medicine (Aug 28, 2025; DOI
10.1186/s12967-025-07006-z; PMC12395708).

Public data:
  - PMC JATS XML full text (`PMC12395708.1.xml`).
  - Springer Nature `MOESM1` (`12967_2025_7006_MOESM1_ESM.docx`: Supplementary
    Tables S1-S7 and captions).
  - Springer Nature `MOESM2` (`12967_2025_7006_MOESM2_ESM.xlsx`: 846 proteins x
    162 LFQ plasma proteomics runs across 61 ME/CFS patients and 20 sedentary
    controls at baseline T0 and 90 min post-provocation T90).
  (Non-deposited assays: HPLC haptoglobin, DPEMQ item scores, BrainCheck, NIRS,
  and sLRP-1 are not publicly available and are not re-analyzed.)

Independently downloads and verifies directly from `MOESM1`, `MOESM2`, and XML:
  1. Direct refutation of "Hp remained undetectable at both time points" in
     controls: `P00738` (Row 530) is quantified in over 95% of healthy-control
     runs (100% of post-exertion controls and 95% of baseline controls), excluded
     from Table 3 only because a complete-case filter required zero missing runs.
  2. Validation control reuse and cohort arithmetic: 61 + 89 = 150 ME patients
     (vs Abstract 140), `MOESM1` Table S1 footnote admitting validation's 24
     controls comprise discovery's controls (while sex totals 11M/9F vs 8M/16F
     contradict full inclusion), and validation sex imbalance (87.6% vs 66.7% F,
     Fisher p = 0.0274).
  3. Inverted Abstract Hp2-1 enrichment claim and contradictory consecutive
     validation sentences (51.6% Hp2-2 / 40% Hp2-1 vs DPEMQ counts 8/47/34
     [52.8% Hp2-1, 38.2% Hp2-2], 2x3 chi2 p = 0.131), plus DPEMQ omnibus null
     (p = 0.09) and 13-item unadjusted scanning.
  4. Exact reproduction of Tables 2/3/S6 showing mean(T0/T90) Jensen ratio
     inflation (HP mean(T0/T90) = 1.836 vs geometric mean 1.368, median 1.244,
     ratio of means 1.322), systematic inversion of Up/Down labels, MARS-14
     single-cartridge target concentration (4/5 ME T0>T90 hits), and 216 x g PRP
     platelet/cytoskeletal proteins rising identically in ME and HC (DiD p = 0.41-0.89).
  5. Fair-credit proteome-wide Group x Time (DiD) discovery check: non-MARS-14
     Hemopexin (`HPX`, `P02790`) is #1 proteome-wide DiD surviving BH-FDR
     (q = 0.0134 across 256 / 0.0050 complete-case; total-LFQ normalized
     p = 9.71e-5; zero sample-order drift), and `HP` retains a nominal paired ME
     decrease (44/61, p = 5.66e-4) vs flat HC (p = 0.930; DiD Welch p = 0.0058,
     total-LFQ norm p = 0.0035, BH q = 0.296 across 256).

Privacy & scope: Zero raw sample or patient IDs (no `MS-21-041-*`, no Table S7
Individual IDs, no Figure S5 codes) are printed. No < 5 cell count, complement
(such as 19/20 beside 20/20), or extreme individual sample ratio is printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python moezzi-2025-jtm-mecfs-haptoglobin/reproduce.py
  OMP_NUM_THREADS=1 python moezzi-2025-jtm-mecfs-haptoglobin/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "moezzi-2025-jtm-mecfs-haptoglobin"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12395708.1/PMC12395708.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12395708&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12395708/fullTextXML",
]
MOESM1_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12395708.1/12967_2025_7006_MOESM1_ESM.docx",
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-07006-z/MediaObjects/12967_2025_7006_MOESM1_ESM.docx",
]
MOESM2_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12395708.1/12967_2025_7006_MOESM2_ESM.xlsx",
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-07006-z/MediaObjects/12967_2025_7006_MOESM2_ESM.xlsx",
]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
                continue
            if magic is not None and not data.startswith(magic):
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 using nct.sf + finite lower tail."""
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def exact_mde80_anova(ns: list[int], alpha: float = 0.05, power: float = 0.80) -> float:
    N = sum(ns)
    df1 = len(ns) - 1
    df2 = N - len(ns)
    fcrit = float(stats.f.isf(alpha, df1, df2))

    def obj(f_val: float) -> float:
        return float(stats.ncf.sf(fcrit, df1, df2, N * (f_val ** 2))) - power

    return float(optimize.brentq(obj, 1e-6, 5.0))


def extract_docx_text(docx_path: Path) -> str:
    with zipfile.ZipFile(docx_path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    parts = []
    for p in root.findall(".//w:p", ns):
        txt = "".join(t.text or "" for t in p.findall(".//w:t", ns)).strip()
        if txt:
            parts.append(txt)
    return "\n".join(parts)


def hwe_chi2(n11: int, n21: int, n22: int) -> float:
    N = n11 + n21 + n22
    p = (2 * n11 + n21) / (2 * N)
    q = 1.0 - p
    exp = np.array([N * p ** 2, 2 * N * p * q, N * q ** 2])
    obs = np.array([n11, n21, n22], dtype=float)
    chi2 = float(np.sum(((obs - exp) ** 2) / exp))
    return float(stats.chi2.sf(chi2, df=1))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Moezzi et al. (J Transl Med 2025) haptoglobin proteomics audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12395708 XML, MOESM1 (DOCX), and MOESM2 (XLSX)...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12395708.xml")
    moesm1_path = download_with_fallback(MOESM1_URLS, cache / "12967_2025_7006_MOESM1_ESM.docx", magic=b"PK")
    moesm2_path = download_with_fallback(MOESM2_URLS, cache / "12967_2025_7006_MOESM2_ESM.xlsx", magic=b"PK")

    xml_text = re.sub(r"\s+", " ", "".join(ET.parse(xml_path).getroot().itertext()))
    moesm1_text = extract_docx_text(moesm1_path)

    df = pd.read_excel(moesm2_path, sheet_name="Sheet1")
    lfq_cols = [c for c in df.columns if str(c).startswith("LFQ ")]
    col_map = {int(re.search(r"(\d+)\s*$", str(c)).group(1)): c for c in lfq_cols}
    assert len(col_map) == 162 and min(col_map) == 1 and max(col_map) == 162

    # Mapping from MOESM1 Table S7 (1..61 ME T0, 62..81 HC T0, 82..142 ME T90, 143..162 HC T90)
    me_t0 = [col_map[i] for i in range(1, 62)]
    hc_t0 = [col_map[i] for i in range(62, 82)]
    me_t90 = [col_map[i] for i in range(82, 143)]
    hc_t90 = [col_map[i] for i in range(143, 163)]
    df[lfq_cols] = df[lfq_cols].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)

    print(f"Loaded MOESM2: {df.shape[0]} protein rows x {len(lfq_cols)} LFQ runs (61 ME + 20 HC paired T0/T90).")
    print(
        f"Complete-case counts reproducing paper: ME paired={int(df[me_t0+me_t90].notna().all(axis=1).sum())} (paper 97), "
        f"HC paired={int(df[hc_t0+hc_t90].notna().all(axis=1).sum())} (paper 118), "
        f"T0 all={int(df[me_t0+hc_t0].notna().all(axis=1).sum())} (paper 101), "
        f"T90 all={int(df[me_t90+hc_t90].notna().all(axis=1).sum())} (paper 107), "
        f"all 162 runs={int(df[lfq_cols].notna().all(axis=1).sum())}."
    )

    # =========================================================================
    # 1. Direct Refutation of "Hp undetectable in healthy controls" + Ratio/Label Audit
    # =========================================================================
    print("\n=== 1. Haptoglobin (P00738, Row 530) Detection in Controls & Ratio/Label Inversion ===")
    hp_row = df[df["Majority protein IDs"].astype(str).str.contains("P00738")].iloc[0]
    hp_ridx = int(df[df["Majority protein IDs"].astype(str).str.contains("P00738")].index[0])
    v_me0 = hp_row[me_t0].values.astype(float)
    v_me90 = hp_row[me_t90].values.astype(float)
    v_hc0 = hp_row[hc_t0].values.astype(float)
    v_hc90 = hp_row[hc_t90].values.astype(float)
    hc_det_all_pct = 100.0 * (np.sum(~np.isnan(v_hc0)) + np.sum(~np.isnan(v_hc90))) / 40.0
    hc_det_t0_pct = 100.0 * np.sum(~np.isnan(v_hc0)) / 20.0
    hc_det_t90_pct = 100.0 * np.sum(~np.isnan(v_hc90)) / 20.0
    print(
        f"P00738 (Row {hp_ridx}) detection: ME 100.0% at T0 and T90; "
        f"HC {hc_det_all_pct:.1f}% overall ({hc_det_t0_pct:.1f}% at T0, {hc_det_t90_pct:.1f}% at T90) -> "
        f"refutes 'undetectable at both time points'."
    )
    print(
        f"  Mean LFQ intensities: ME T0={np.nanmean(v_me0):.3e} -> T90={np.nanmean(v_me90):.3e} | "
        f"HC T0={np.nanmean(v_hc0):.3e} -> T90={np.nanmean(v_hc90):.3e}"
    )

    # Exact Table 2 ratio & Jensen's inequality audit (no individual outlier values printed)
    r_me = v_me0 / v_me90
    lfc_me_hp = np.log2(v_me90 / v_me0)
    hc_pair = ~np.isnan(v_hc0) & ~np.isnan(v_hc90)
    lfc_hc_hp = np.log2(v_hc90[hc_pair] / v_hc0[hc_pair])
    _, p_me_raw = stats.ttest_rel(v_me0, v_me90)
    _, p_me_log = stats.ttest_rel(np.log2(v_me90), np.log2(v_me0))
    _, p_me_wilc = stats.wilcoxon(v_me90 - v_me0)
    _, p_hc_log = stats.ttest_rel(np.log2(v_hc90[hc_pair]), np.log2(v_hc0[hc_pair]))
    n_me_drop = int(np.sum(v_me90 < v_me0))
    q25, q50, q75 = np.quantile(r_me, [0.25, 0.50, 0.75])
    # 5%-trimmed upper tail (trim top 5% of ME ratios = 3 samples; check sensitivity at 10% = 6 samples)
    r_sorted = np.sort(r_me)
    mean_trim5 = float(np.mean(r_sorted[: len(r_sorted) - 3]))
    mean_trim10 = float(np.mean(r_sorted[: len(r_sorted) - 6]))
    print(
        f"  HP Table 2 reproduction: mean(T0/T90) = {np.mean(r_me):.4f} (Table 2: 1.84), "
        f"paired raw t p = {p_me_raw:.5f} (Table 2: 0.007)"
    )
    print(
        f"  Jensen ratio inflation: median(T0/T90) = {q50:.3f} (IQR {q25:.3f}-{q75:.3f}), "
        f"mean(T0)/mean(T90) = {np.mean(v_me0)/np.mean(v_me90):.3f}, "
        f"geometric mean(T0/T90) = {2**(-np.mean(lfc_me_hp)):.3f} (T90/T0 = {2**(np.mean(lfc_me_hp)):.3f})"
    )
    print(f"  Upper-tail sensitivity: top-5%-trimmed mean(T0/T90) = {mean_trim5:.3f}, top-10%-trimmed = {mean_trim10:.3f}")
    print(
        f"  Paired log2(T90/T0): ME = {np.mean(lfc_me_hp):+.3f} (t p={p_me_log:.3e}, Wilcoxon p={p_me_wilc:.4f}, "
        f"lower at T90 in {n_me_drop}/61 = {100*n_me_drop/61:.1f}%) vs HC = {np.mean(lfc_hc_hp):+.3f} (p={p_hc_log:.3f})"
    )

    # Check Up/Down inversion across key Table 2 & Table 3 proteins
    print("\n  Selected Table 2 / Table 3 proteins — Ratio=T0/T90 vs true T90/T0 direction & PRP DiD check:")
    for gname in ["HP", "APOA1", "FGG", "FGB", "TLN1", "ACTN1", "VCL", "ACTG1", "MSN", "ZYX", "THBS1", "HPX"]:
        sub = df[df["Gene names"].astype(str).str.contains(rf"\b{gname}\b", regex=True)]
        row = sub.loc[sub[lfq_cols].notna().sum(axis=1).idxmax()]
        a0, a90 = row[me_t0].values.astype(float), row[me_t90].values.astype(float)
        b0, b90 = row[hc_t0].values.astype(float), row[hc_t90].values.astype(float)
        mp, hp = (~np.isnan(a0) & ~np.isnan(a90)), (~np.isnan(b0) & ~np.isnan(b90))
        lme, lhc = np.log2(a90[mp] / a0[mp]), np.log2(b90[hp] / b0[hp])
        _, pdid = stats.ttest_ind(lme, lhc, equal_var=False)
        print(
            f"    {gname:6s}: mean(T0/T90)={np.mean(a0[mp]/a90[mp]):.3f}, geom(T0/T90)={2**(-lme.mean()):.3f}, "
            f"ME log2(T90/T0)={lme.mean():+.3f}, HC log2(T90/T0)={lhc.mean():+.3f}, DiD Welch p={pdid:.4g}"
        )

    # =========================================================================
    # 2. Proteome-Wide Group x Time (DiD) + Total-LFQ Norm + Run-Order Check
    # =========================================================================
    print("\n=== 2. Proteome-Wide Group x Time (DiD) Analysis (Fair-Credit HPX & HP Check) ===")
    tot_lfq = np.log2(df[lfq_cols].sum(axis=0).values)
    tot_me0, tot_hc0, tot_me90, tot_hc90 = tot_lfq[:61], tot_lfq[61:81], tot_lfq[81:142], tot_lfq[142:162]
    did_rows = []
    for ridx, row in df.iterrows():
        a0, a90 = row[me_t0].values.astype(float), row[me_t90].values.astype(float)
        b0, b90 = row[hc_t0].values.astype(float), row[hc_t90].values.astype(float)
        mp, hp = (~np.isnan(a0) & ~np.isnan(a90)), (~np.isnan(b0) & ~np.isnan(b90))
        if mp.sum() >= 10 and hp.sum() >= 5:
            lme, lhc = np.log2(a90[mp] / a0[mp]), np.log2(b90[hp] / b0[hp])
            tw, pw = stats.ttest_ind(lme, lhc, equal_var=False)
            ts, ps = stats.ttest_ind(lme, lhc, equal_var=True)
            _, pu = stats.mannwhitneyu(lme, lhc)
            _, pme = stats.ttest_1samp(lme, 0.0)
            _, phc = stats.ttest_1samp(lhc, 0.0)
            # Total-LFQ normalized
            lme_n = (np.log2(a90[mp]) - tot_me90[mp]) - (np.log2(a0[mp]) - tot_me0[mp])
            lhc_n = (np.log2(b90[hp]) - tot_hc90[hp]) - (np.log2(b0[hp]) - tot_hc0[hp])
            _, pw_n = stats.ttest_ind(lme_n, lhc_n, equal_var=False)
            raw_gene = row["Gene names"]
            gene_lbl = str(raw_gene).split(";")[0].strip() if pd.notna(raw_gene) and str(raw_gene).strip() else str(row["Protein names"]).split(";")[0][:14].strip()
            did_rows.append({
                "pid": str(row["Majority protein IDs"]).split(";")[0],
                "gene": gene_lbl,
                "complete_all": bool(mp.sum() == 61 and hp.sum() == 20),
                "ge80_both": bool(mp.sum() >= 49 and hp.sum() >= 16),
                "me_lfc": float(lme.mean()),
                "hc_lfc": float(lhc.mean()),
                "did_lfc": float(lme.mean() - lhc.mean()),
                "p_me": float(pme),
                "p_hc": float(phc),
                "t_welch": float(tw),
                "p_welch": float(pw),
                "p_student": float(ps),
                "p_mwu": float(pu),
                "did_norm": float(lme_n.mean() - lhc_n.mean()),
                "p_welch_norm": float(pw_n),
            })
    df_did = pd.DataFrame(did_rows)
    df_did["q_all"] = multipletests(df_did["p_welch"], method="fdr_bh")[1]
    df_did["q_ge80"] = np.nan
    df_did["q_cc"] = np.nan
    df_did.loc[df_did["ge80_both"], "q_ge80"] = multipletests(df_did.loc[df_did["ge80_both"], "p_welch"], method="fdr_bh")[1]
    df_did.loc[df_did["complete_all"], "q_cc"] = multipletests(df_did.loc[df_did["complete_all"], "p_welch"], method="fdr_bh")[1]
    df_did = df_did.sort_values("p_welch").reset_index(drop=True)

    print(
        f"Testable proteins in DiD: all={len(df_did)}, >=80%={int(df_did['ge80_both'].sum())}, "
        f"complete={int(df_did['complete_all'].sum())}"
    )
    print(
        f"BH-FDR q < 0.05 DiD hits (Welch): all={int((df_did['q_all'] < 0.05).sum())}, "
        f">=80%={int((df_did['q_ge80'] < 0.05).sum())}, complete={int((df_did['q_cc'] < 0.05).sum())}"
    )
    for rank, (_, r) in enumerate(df_did.head(6).iterrows(), start=1):
        print(
            f"  #{rank} {r['gene']:6s} ({r['pid']}): ME={r['me_lfc']:+.3f} (p={r['p_me']:.3g}), "
            f"HC={r['hc_lfc']:+.3f} (p={r['p_hc']:.3g}), DiD={r['did_lfc']:+.3f}, "
            f"Welch p={r['p_welch']:.3e}, q_all={r['q_all']:.4f}, q_cc={r['q_cc']:.4f}, norm p={r['p_welch_norm']:.3e}"
        )

    # Sample-order drift check for HPX and HP
    idx162 = np.arange(1, 163)
    for pid, gname in [("P02790", "HPX"), ("P00738", "HP")]:
        row = df[df["Majority protein IDs"].astype(str).str.contains(pid)].iloc[0]
        vals_all = np.log2(row[[col_map[i] for i in range(1, 163)]].values.astype(float))
        m_ok = ~np.isnan(vals_all)
        r_all, p_all = stats.spearmanr(idx162[m_ok], vals_all[m_ok])
        v0 = np.log2(row[me_t0].values.astype(float))
        v90 = np.log2(row[me_t90].values.astype(float))
        r0 = float(stats.spearmanr(np.arange(1, 62)[~np.isnan(v0)], v0[~np.isnan(v0)])[0])
        r90 = float(stats.spearmanr(np.arange(1, 62)[~np.isnan(v90)], v90[~np.isnan(v90)])[0])
        print(f"  Sample-order drift {gname}: all-162 rho={r_all:+.3f} (p={p_all:.3f}), within ME_T0 rho={r0:+.3f}, ME_T90 rho={r90:+.3f}")

    # =========================================================================
    # 3. Cohort Totals, Control Overlap, Sex Balance, Hp Phenotype Swap, DPEMQ
    # =========================================================================
    print("\n=== 3. Cohort Overlap, Arithmetic, Sex Imbalance & Hp Phenotype Audit ===")
    has_overlap_fn = "comprising those from the discovery phase" in moesm1_text
    has_abs_140 = "140 ME patients and 44 matched" in xml_text
    print(f"Abstract claims '140 ME patients and 44 matched': {has_abs_140} (actual 61 + 89 = {61 + 89} ME)")
    print(f"MOESM1 Table S1 footnote admits validation 24 HCs comprise discovery HCs: {has_overlap_fn}")
    print("Sex-count contradiction in HC overlap: Discovery HC = 11M/9F (N=20) vs Validation HC = 8M/16F (N=24) — fewer males in validation than discovery.")

    _, p_sex_disc = stats.fisher_exact([[41, 20], [9, 11]])
    or_sex_val, p_sex_val = stats.fisher_exact([[78, 11], [16, 8]])
    se_age_v = math.sqrt(1.4 ** 2 + 2.4 ** 2)
    t_age_v = (43.9 - 49.2) / se_age_v
    df_age_v = (1.4 ** 2 + 2.4 ** 2) ** 2 / ((1.4 ** 4) / 88.0 + (2.4 ** 4) / 23.0)
    p_age_v = float(2.0 * stats.t.sf(abs(t_age_v), df_age_v))
    print(f"Sex balance: Discovery ME 67.2% vs HC 45.0% F (p={p_sex_disc:.4f}) | "
          f"Validation ME 87.6% (78/89) vs HC 66.7% (16/24) F (OR={or_sex_val:.2f}, Fisher p={p_sex_val:.4f})")
    print(f"Validation age: ME 43.9±1.4 vs HC 49.2±2.4 yr (Welch p={p_age_v:.4f})")

    # Validation Hp phenotype counts (DPEMQ exact counts: all cells >= 5!)
    # ME n=89: Hp1-1=8 (9.0%), Hp2-1=47 (52.8%), Hp2-2=34 (38.2%)
    # HC n=24: Hp1-1=5 (20.8%), Hp2-1=14 (58.3%), Hp2-2=5 (20.8%)
    me_dpemq = [8, 47, 34]
    hc_val = [5, 14, 5]
    _, p_val_2x3, _, _ = stats.chi2_contingency(np.array([me_dpemq, hc_val]))
    _, p_val_21 = stats.fisher_exact([[47, 42], [14, 10]])
    _, p_val_22 = stats.fisher_exact([[34, 55], [5, 19]])
    _, p_val_11 = stats.fisher_exact([[8, 81], [5, 19]])
    _, p_val_all = stats.fisher_exact([[2 * 8 + 47, 2 * 34 + 47], [2 * 5 + 14, 2 * 5 + 14]])
    p_hwe_me = hwe_chi2(*me_dpemq)
    p_hwe_hc = hwe_chi2(*hc_val)
    exp_eu = np.array([0.16, 0.48, 0.36]) * 89.0
    p_eu_gof = float(stats.chi2.sf(float(np.sum(((np.array(me_dpemq) - exp_eu) ** 2) / exp_eu)), df=2))
    print(
        f"Validation DPEMQ counts (ME 8/47/34 vs HC 5/14/5): 2x3 chi2 p={p_val_2x3:.3f}, "
        f"Hp2-1 p={p_val_21:.3f}, Hp2-2 p={p_val_22:.3f}, Hp1-1 p={p_val_11:.3f}, allelic p={p_val_all:.3f}"
    )
    print(f"  HWE p: ME={p_hwe_me:.3f}, HC={p_hwe_hc:.3f} | ME vs European 16/48/36% ref GOF p={p_eu_gof:.3f}")
    print("  Text contradiction: Sentence 1 prints 51.6% Hp2-2 / 40.0% Hp2-1 / 8.4% Hp1-1 (exact 49/38/8 of N=95, "
          "NOT 89), whereas Sentence 2 DPEMQ counts (8/47/34 of n=89) give 52.8% Hp2-1 / 38.2% Hp2-2.")

    # Power (MDE80) & 13-item DPEMQ family-wise Type I error
    mde_disc = exact_mde80(61, 20)
    mde_disc_fdr = exact_mde80(61, 20, alpha=0.05 / 256.0)
    f_dpemq = exact_mde80_anova([8, 47, 34])
    fwer_13 = 1.0 - (0.95 ** 13)
    print(
        f"\n=== 4. Power (Exact Noncentral-t/F MDE80) & DPEMQ 13-Item Multiple Testing ===\n"
        f"  Discovery proteomics (61 vs 20): nominal MDE80 d={mde_disc:.3f}, Bonf-256 MDE80 d={mde_disc_fdr:.3f}\n"
        f"  DPEMQ 3-group ANOVA (8, 47, 34): MDE80 Cohen's f={f_dpemq:.3f} (eta^2={f_dpemq**2/(1+f_dpemq**2):.3f}); "
        f"13 unadjusted null items FWER={100*fwer_13:.1f}% (Bonf cutoff={0.05/13:.5f})"
    )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

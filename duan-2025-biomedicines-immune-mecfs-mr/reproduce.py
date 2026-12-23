#!/usr/bin/env python3
"""
Standalone public raw-data audit of Duan, Yang, Zhao, Chen, Yang & Cai (2025),
Biomedicines (May 15, 2025; 13(5):1200; DOI 10.3390/biomedicines13051200;
PMC12109099; PMID 40427027): "Evaluating the Causal Role of Genetically Inferred
Immune Cells and Inflammatory Cytokines on Myalgic Encephalomyelitis/Chronic
Fatigue Syndrome".

Public data downloaded live (100% aggregate GWAS summary statistics; zero
individual-level participant data):
  - PMC JATS XML full text (PMC12109099).
  - MDPI Supplementary Archive (biomedicines-13-01200-s001.zip ->
    biomedicines-3585362-supplementary.xlsx, Sheets S1-S4).

What this script verifies live:
  1. Multiple-testing audit across all 822 tested exposures (731 immune traits +
     91 inflammatory cytokines): exact lower-bound Benjamini-Hochberg FDR leaves
     0 of 13 immune traits (all q = 1.000; 0/731 reach p < 0.01 vs 7.3 expected)
     and 0 of 3 cytokines (TNF q = 0.637, CCL20 q = 1.000, CXCL5 q = 1.000)
     significant; 16 observed hits at p < 0.05 fall below the 41.1 expected by
     chance.
  2. Instrument selection & F-statistic pipeline forensics on S1 (5,038 rows,
     724 immune traits) and S2 (799 rows, 91 cytokines):
     - Section 2.3 mislabels p < 1e-5 as genome-wide significance; only 15.2%
       (765/5,038) of S1 and 20.8% (166/799) of S2 reach true p < 5e-8, and
       7 of 16 claimed traits (including TNF) have zero p < 5e-8 SNPs.
     - Plugging unstandardized cell-count betas into R^2 = 2*eaf*(1-eaf)*beta^2
       produces 20 S1 rows with R^2 >= 1.0 (1.06 to 184.08) and negative F
       (-3,424.6 to -56,550.21), plus 2 rows with 0 < F < 10 (22 total F < 10
       rows despite Methods stating F < 10 SNPs were excluded). Fairly notes
       none of those 22 rows belongs to the 16 claimed traits and true Wald
       F = (beta/se)^2 >= 19.55 across all 5,038 rows.
  3. Outcome misstatement check: Section 2.2.2 states ukb-b-8961 cases were
     "confirmed using CDC criteria", contradicting both MRC-IEU ukb-b-8961
     (pure UK Biobank nurse-interview self-report, Data-Field 20002 coding 1482,
     2,076/462,933) and the paper's own Discussion ("derived from self-reports").
  4. Optional DecodeME replication (--decodeme-dir): when supplied with
     ME_all.parquet (15,579 cases / 259,909 controls), evaluates all 16 claimed
     traits (deposited p < 1e-5 and strict GWS p < 5e-8) and the full 815-trait
     panel (724 immune + 91 cytokines) with BH-FDR.

Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python duan-2025-biomedicines-immune-mecfs-mr/reproduce.py
  OMP_NUM_THREADS=1 python duan-2025-biomedicines-immune-mecfs-mr/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python duan-2025-biomedicines-immune-mecfs-mr/reproduce.py --decodeme-dir /path/to/sumstats
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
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
import openpyxl
import pandas as pd
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/126.0.0.0 Safari/537.36"
    )
}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "duan-2025-biomedicines-immune-mecfs-mr"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12109099&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12109099/fullTextXML",
]
ZIP_URLS = [
    "https://www.mdpi.com/article/10.3390/biomedicines13051200/s1",
]

# Exact 16 claimed causal traits from PMC12109099 Figures 2 & 3 and Supplementary Sheet S4
CLAIMED_IMMUNE = [
    ("CD8+ Natural Killer T %T cell", 9, 1.02, 0.012, "risk"),
    ("TCRgd T cell %T cell", 6, 0.98, 0.013, "protective"),
    ("CD80 on CD62L+ myeloid Dendritic Cell", 8, 1.01, 0.015, "risk"),
    ("Monocyte Absolute Count", 9, 1.01, 0.017, "risk"),
    ("CD80 on myeloid Dendritic Cell", 9, 1.01, 0.019, "risk"),
    ("CD19 on IgD+ CD38- B cell", 9, 1.01, 0.020, "risk"),
    ("CD3 on naive CD8+ T cell", 9, 0.99, 0.022, "protective"),
    ("CD3 on CD28+ CD45RA- CD8+ T cell", 7, 0.99, 0.030, "protective"),
    ("Activated & secreting CD4 regulatory T cell %CD4 regulatory T cell", 5, 1.01, 0.032, "risk"),
    ("TCRgd T cell %lymphocyte", 8, 0.99, 0.034, "protective"),
    ("CD8+ Natural Killer T %lymphocyte", 9, 1.02, 0.040, "risk"),
    ("CD19 on memory B cell", 7, 0.99, 0.042, "protective"),
    ("FSC-A on CD8+ T cell", 8, 0.99, 0.049, "protective"),
]

CLAIMED_CYTOKINES = [
    ("TNF levels", "Tumor necrosis factor levels", 8, 0.97, 0.007, "protective"),
    ("CCL20", "C-C motif chemokine 20 levels", 9, 1.03, 0.023, "risk"),
    ("CXCL5", "C-X-C motif chemokine 5 levels", 13, 1.02, 0.040, "risk"),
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


def download_with_fallback(
    urls: list[str], dest: Path, min_bytes: int = 500, magic: bytes | None = None, timeout: int = 60
) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        for _ in range(2):
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    data = resp.read()
                if len(data) < min_bytes:
                    continue
                if magic is not None and not data.startswith(magic):
                    continue
                dest.write_bytes(data)
                return dest
            except Exception as exc:
                last_err = exc
                time.sleep(1.0)
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def exact_mde80_mr_or(n_cases: int, n_ctrl: int, r2_exp: float, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided 80% power MDOR per SD exposure (via nct.sf + finite lower tail on large df)."""
    n_eff = 4.0 / (1.0 / n_cases + 1.0 / n_ctrl)
    # Approximate SE(beta_IVW) on log-OR scale ~ 2 / sqrt(n_eff * r2_exp)
    se = 2.0 / math.sqrt(n_eff * r2_exp)
    df = min(n_cases + n_ctrl - 2, 100000)
    tc = float(stats.t.isf(alpha / 2.0, df))

    def obj(ncp: float) -> float:
        pos = float(stats.nct.sf(tc, df, ncp))
        neg_raw = float(stats.nct.cdf(-tc, df, ncp))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    ncp80 = float(optimize.brentq(obj, 1e-6, 50.0))
    return math.exp(ncp80 * se)


def load_sheet(wb: openpyxl.Workbook, name: str) -> pd.DataFrame:
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [str(x).strip() if x is not None else f"col_{i}" for i, x in enumerate(rows[1])]
    df = pd.DataFrame(rows[2:], columns=hdr).dropna(how="all")
    df = df[df["SNP"].notna() & df["SNP"].astype(str).str.startswith("rs")].copy()
    df["Exposure_clean"] = df["Exposure"].astype(str).str.strip()
    for col in ("chr", "pos", "eaf", "beta", "se", "p-value", "samplesize", "steiger_pval", "R2", "F"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    df["ea"] = df["effect allele"].astype(str).str.strip().str.upper()
    df["oa"] = df["other allele"].astype(str).str.strip().str.upper()
    return df.reset_index(drop=True)


def mr_ivw(bx: np.ndarray, by: np.ndarray, se_y: np.ndarray) -> dict[str, float] | None:
    k = len(bx)
    if k == 0:
        return None
    if k == 1:
        b = float(by[0] / bx[0])
        se = float(abs(se_y[0] / bx[0]))
        p = float(2.0 * stats.norm.sf(abs(b / se)))
        return {"k": 1.0, "b": b, "se_re": se, "p_re": p, "Q": float("nan"), "Q_p": float("nan")}
    w = 1.0 / (se_y ** 2)
    b = float(np.sum(w * bx * by) / np.sum(w * bx ** 2))
    se_fe = math.sqrt(1.0 / float(np.sum(w * bx ** 2)))
    q = float(np.sum(w * (by - b * bx) ** 2))
    df = k - 1
    se_re = se_fe * max(1.0, math.sqrt(q / df))
    return {
        "k": float(k), "b": b, "se_re": se_re,
        "p_re": float(2.0 * stats.norm.sf(abs(b / se_re))),
        "Q": q, "Q_p": float(stats.chi2.sf(q, df)),
    }


def audit_sheet(df: pd.DataFrame, label: str) -> None:
    r2_simple = 2.0 * df["eaf"] * (1.0 - df["eaf"]) * (df["beta"] ** 2)
    f_wald = (df["beta"] / df["se"]) ** 2
    f_calc = r2_simple * (df["samplesize"] - 2.0) / (1.0 - r2_simple)
    diff_r2 = float(np.nanmax(np.abs(df["R2"] - r2_simple)))
    diff_f = float(np.nanmedian(np.abs(df["F"] - f_calc)))
    n_gws = int((df["p-value"] < 5e-8).sum())
    n_r2_ge1 = int((df["R2"] >= 1.0).sum())
    n_f_neg = int((df["F"] < 0).sum())
    n_f_lt10 = int((df["F"] < 10).sum())
    n_wald_lt10 = int((f_wald < 10).sum())

    print(f"\n  [{label}] rows={len(df):,} | unique traits={df['Exposure_clean'].nunique()} | unique SNPs={df['SNP'].nunique():,}")
    print(f"    True GWS (p < 5e-8): {n_gws}/{len(df)} ({100.0*n_gws/len(df):.1f}%) | Fail p < 5e-8: {len(df)-n_gws}/{len(df)} ({100.0*(len(df)-n_gws)/len(df):.1f}%)")
    print(f"    Formula match: max|R^2 - 2*eaf*(1-eaf)*b^2|={diff_r2:.2e} | med|F - R^2*(N-2)/(1-R^2)|={diff_f:.2e}")
    print(f"    Anomalies: R^2 >= 1.0: {n_r2_ge1} | Negative F: {n_f_neg} | Reported F < 10: {n_f_lt10} | True Wald (b/se)^2 < 10: {n_wald_lt10}")
    print(f"    Ranges: R^2=[{df['R2'].min():.4f}, {df['R2'].max():.2f}] | Reported F=[{df['F'].min():.2f}, {df['F'].max():.2f}] | Wald F=[{f_wald.min():.2f}, {f_wald.max():.2f}]")


def run_optional_decodeme_block(s1: pd.DataFrame, s2: pd.DataFrame, decodeme_dir: Path) -> None:
    me_path = decodeme_dir / "ME_all.parquet"
    if not me_path.exists():
        print(f"\n[Optional --decodeme-dir skipped]: {me_path} not found.")
        return
    try:
        import duckdb
    except ImportError as exc:
        print(f"\n[Optional --decodeme-dir skipped]: requires duckdb ({exc}).")
        return

    print("\n[5] Optional DecodeME Replication (--decodeme-dir, ME_all: 15,579 cases / 259,909 controls):")
    all_snps = sorted(set(s1["SNP"].astype(str)) | set(s2["SNP"].astype(str)))
    con = duckdb.connect()
    con.execute("PRAGMA threads=1")
    con.execute("PRAGMA memory_limit='500MB'")
    con.register("p3_snps", pd.DataFrame({"SNP": all_snps}))
    me = con.execute(
        f"SELECT SNP, CHR, BP19, UPPER(A1) AS me_ea, UPPER(A2) AS me_oa, "
        f"FRQ AS me_frq, BETA AS me_beta, SE AS me_se FROM read_parquet('{me_path}') "
        f"WHERE SNP IN (SELECT SNP FROM p3_snps)"
    ).df().drop_duplicates("SNP")
    con.close()
    print(f"  Matched {len(me):,}/{len(all_snps):,} ({100.0*len(me)/len(all_snps):.1f}%) unique deposited SNPs in DecodeME ME_all.")

    def run_panel(panel_df: pd.DataFrame, claimed_map: dict, strict_gws: bool = False) -> pd.DataFrame:
        m = panel_df.merge(me, on="SNP", how="inner")
        if strict_gws:
            m = m[m["p-value"] < 5e-8].copy()
        same = (m["ea"] == m["me_ea"]) & (m["oa"] == m["me_oa"])
        swap = (m["ea"] == m["me_oa"]) & (m["oa"] == m["me_ea"])
        pal = (
            ((m["ea"] == "A") & (m["oa"] == "T")) | ((m["ea"] == "T") & (m["oa"] == "A"))
            | ((m["ea"] == "C") & (m["oa"] == "G")) | ((m["ea"] == "G") & (m["oa"] == "C"))
        )
        ambig = pal & (((m["eaf"] >= 0.42) & (m["eaf"] <= 0.58)) | m["eaf"].isna())
        pal_ok = pal & (~ambig)
        pal_same = pal_ok & (((m["eaf"] < 0.5) & (m["me_frq"] < 0.5)) | ((m["eaf"] > 0.5) & (m["me_frq"] > 0.5)))
        pal_swap = pal_ok & (~pal_same)
        keep = ((same | swap) & (~pal)) | pal_same | pal_swap
        m = m[keep].copy()
        flip = (swap & (~pal)) | pal_swap
        m["by"] = np.where(flip[keep], -m["me_beta"], m["me_beta"])

        rows = []
        for exp, grp in m.groupby("Exposure_clean", sort=True):
            iv = mr_ivw(grp["beta"].values.astype(float), grp["by"].values.astype(float), grp["me_se"].values.astype(float))
            if iv is None:
                continue
            ci = claimed_map.get(exp.lower())
            rows.append({
                "exposure": exp, "claimed": ci is not None,
                "paper_p": ci["paper_p"] if ci else np.nan,
                "paper_dir": ci["paper_dir"] if ci else "",
                "k": int(iv["k"]), "or": math.exp(iv["b"]),
                "or_lo": math.exp(iv["b"] - 1.96 * iv["se_re"]),
                "or_hi": math.exp(iv["b"] + 1.96 * iv["se_re"]),
                "p_re": iv["p_re"],
                "same_dir": (((iv["b"] > 0) and (ci["paper_dir"] == "risk")) or ((iv["b"] < 0) and (ci["paper_dir"] == "protective"))) if ci else np.nan,
            })
        out = pd.DataFrame(rows)
        if len(out) > 0:
            out["q_panel"] = multipletests(out["p_re"], method="fdr_bh")[1]
        return out

    imm_map = {x[0].lower(): {"paper_p": x[3], "paper_dir": x[4]} for x in CLAIMED_IMMUNE}
    cyt_map = {x[1].lower(): {"paper_p": x[4], "paper_dir": x[5]} for x in CLAIMED_CYTOKINES}

    r_imm = run_panel(s1, imm_map, strict_gws=False)
    r_cyt = run_panel(s2, cyt_map, strict_gws=False)
    r_imm_gws = run_panel(s1, imm_map, strict_gws=True)
    r_cyt_gws = run_panel(s2, cyt_map, strict_gws=True)

    cl16 = pd.concat([r_imm[r_imm["claimed"]], r_cyt[r_cyt["claimed"]]], ignore_index=True)
    cl16["q16"] = multipletests(cl16["p_re"], method="fdr_bh")[1]
    print(
        f"  16 claimed traits (deposited p<1e-5): same-dir={int(cl16['same_dir'].sum())}/16 | "
        f"nominal p<0.05={int((cl16['p_re']<0.05).sum())}/16 (immune: {int((r_imm[r_imm['claimed']]['p_re']<0.05).sum())}/13) | "
        f"BH-FDR q<0.05={int((cl16['q16']<0.05).sum())}/16 (min q16={cl16['q16'].min():.3f})"
    )
    for _, row in cl16[cl16["exposure"].str.contains("Tumor|chemokine", case=False)].iterrows():
        print(
            f"    Cytokine {row['exposure']:34s}: k={row['k']:2d} | OR={row['or']:.3f} "
            f"[{row['or_lo']:.3f}, {row['or_hi']:.3f}] | p_RE={row['p_re']:.4f} | q16={row['q16']:.3f} | same_dir={row['same_dir']}"
        )

    cl_gws = pd.concat([r_imm_gws[r_imm_gws["claimed"]], r_cyt_gws[r_cyt_gws["claimed"]]], ignore_index=True)
    print(
        f"  16 claimed traits (strict GWS p<5e-8): testable={len(cl_gws)}/16 ({16-len(cl_gws)} have 0 GWS SNPs) | "
        f"nominal p<0.05={int((cl_gws['p_re']<0.05).sum())}/{len(cl_gws)} (min p={cl_gws['p_re'].min():.4f})"
    )
    for lab, rdf in [
        ("Immune S1 (p<1e-5)", r_imm), ("Cytokine S2 (p<1e-5)", r_cyt),
        ("Immune S1 (GWS p<5e-8)", r_imm_gws), ("Cytokine S2 (GWS p<5e-8)", r_cyt_gws),
    ]:
        print(
            f"  Full panel {lab:24s}: M={len(rdf):3d} | p<0.05={int((rdf['p_re']<0.05).sum()):2d} | "
            f"q_BH<0.05={int((rdf['q_panel']<0.05).sum())} | min_q={rdf['q_panel'].min():.3f}"
        )


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Audit Duan et al. (2025, Biomedicines) 731-immune + 91-cytokine MR.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--decodeme-dir", type=Path, default=None, help="Optional dir containing DecodeME ME_all.parquet")
    args = ap.parse_args()

    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("=" * 92)
    print("AUDIT: Duan, Yang, Zhao, Chen, Yang & Cai (2025, Biomedicines, PMC12109099)")
    print("=" * 92)

    xml_path = download_with_fallback(XML_URLS, cache / "PMC12109099.xml", min_bytes=5000)
    zip_path = download_with_fallback(ZIP_URLS, cache / "biomedicines-13-01200-s001.zip", min_bytes=100_000, magic=b"PK")

    # 1. Text & misstatement audit from PMC XML
    root = ET.parse(xml_path).getroot()
    txt = re.sub(r"\s+", " ", "".join(root.itertext()))
    has_cdc = "confirmed using cdc criteria" in txt.lower()
    has_disc_self = "derived from self-reports" in txt.lower()
    has_mislabeled_gws = "genome-wide significance threshold (p < 1" in txt.lower()
    has_null_med = "none of these mediation effects reached statistical significance" in txt.lower()
    print("\n[1] PMC12109099 Text & Case-Definition Audit:")
    print(f"  Methods 2.2.2 claims ukb-b-8961 'confirmed using CDC criteria': {has_cdc}")
    print(f"  Discussion discloses 'derived from self-reports':               {has_disc_self}")
    print(f"  Methods 2.3 mislabels p < 1e-5 as genome-wide significance:     {has_mislabeled_gws}")
    print(f"  Results 3.4 transparently reports null mediation (all p>0.05):  {has_null_med}")

    # 2. Multiple-testing audit across 731 immune traits + 91 cytokines = 822 tests
    print("\n[2] Multiple-Testing Adjustment Audit (731 Immune Traits + 91 Cytokines = 822 Tests):")
    p_imm = np.array([x[3] for x in CLAIMED_IMMUNE])
    q_imm = multipletests(np.concatenate([p_imm, np.ones(731 - len(p_imm))]), method="fdr_bh")[1][: len(p_imm)]
    p_cyt = np.array([x[4] for x in CLAIMED_CYTOKINES])
    q_cyt = multipletests(np.concatenate([p_cyt, np.ones(91 - len(p_cyt))]), method="fdr_bh")[1][: len(p_cyt)]
    q_822 = multipletests(np.concatenate([p_imm, p_cyt, np.ones(822 - 16)]), method="fdr_bh")[1][:16]

    print(
        f"  Immune (M=731): expected at p<0.05 = {0.05*731:.2f} (at p<0.01 = {0.01*731:.2f}) | "
        f"observed = {len(p_imm)} (0 at p<0.01, min p={p_imm.min():.3f}) | "
        f"exact lower-bound BH-FDR q = {q_imm.min():.3f}..{q_imm.max():.3f} (0/731 pass)"
    )
    print(
        f"  Cytokines (M=91): expected at p<0.05 = {0.05*91:.2f} | observed = 3 | "
        f"exact lower-bound BH-FDR: TNF q={q_cyt[0]:.3f}, CCL20 q={q_cyt[1]:.3f}, CXCL5 q={q_cyt[2]:.3f} (0/91 pass)"
    )
    print(
        f"  Combined (M=822): expected at p<0.05 = {0.05*822:.1f} | observed = 16 | "
        f"min BH-FDR q = {q_822.min():.3f} (0/822 pass)"
    )

    # 3. Supplementary workbook forensics (S1, S2, S3)
    print("\n[3] Supplementary Workbook Forensics (biomedicines-3585362-supplementary.xlsx):")
    with zipfile.ZipFile(zip_path) as zf:
        xlsx_name = [n for n in zf.namelist() if n.endswith(".xlsx")][0]
        wb = openpyxl.load_workbook(io.BytesIO(zf.read(xlsx_name)), read_only=True, data_only=True)
        s1 = load_sheet(wb, "S1")
        s2 = load_sheet(wb, "S2")
        s3 = load_sheet(wb, "S3")
        wb.close()

    audit_sheet(s1, "S1: Immune cells -> ME/CFS")
    audit_sheet(s2, "S2: Cytokines -> ME/CFS")
    audit_sheet(s3, "S3: Immune -> Cytokines")

    # Fair-credit check: none of the 22 F < 10 rows belongs to the 16 claimed causal traits
    n_zero_gws = 0
    n_claimed_bad_f = 0
    for name, *_ in CLAIMED_IMMUNE:
        sub = s1[s1["Exposure_clean"] == name]
        if int((sub["p-value"] < 5e-8).sum()) == 0:
            n_zero_gws += 1
        if int((sub["F"] < 10).sum()) > 0:
            n_claimed_bad_f += 1
    for _, full_name, *_ in CLAIMED_CYTOKINES:
        sub = s2[s2["Exposure_clean"].str.lower() == full_name.lower()]
        if int((sub["p-value"] < 5e-8).sum()) == 0:
            n_zero_gws += 1
        if int((sub["F"] < 10).sum()) > 0:
            n_claimed_bad_f += 1
    print(
        f"\n  Claimed 16 traits check: {n_zero_gws}/16 have ZERO true p < 5e-8 SNPs (including TNF 0/8); "
        f"{n_claimed_bad_f}/16 contain any F < 10 or negative-F row (fair nuance: negative-F bug is outside the 16 hits)."
    )

    # 4. Power & LPM context (ukb-b-8961 vs DecodeME) via exact nct.sf + finite lower tail
    mdor_ukb_nom = exact_mde80_mr_or(2076, 460857, r2_exp=0.02, alpha=0.05)
    mdor_ukb_bonf = exact_mde80_mr_or(2076, 460857, r2_exp=0.02, alpha=0.05 / 822.0)
    mdor_dm_nom = exact_mde80_mr_or(15579, 259909, r2_exp=0.02, alpha=0.05)
    mdor_dm_bonf = exact_mde80_mr_or(15579, 259909, r2_exp=0.02, alpha=0.05 / 822.0)
    print(
        f"\n[4] Exact MR Power Benchmark (R^2 = 2% exposure variance, 80% power, nct.sf + finite lower tail):\n"
        f"  ukb-b-8961 (2,076 cases): nominal OR >= {mdor_ukb_nom:.2f} | Bonferroni-822 OR >= {mdor_ukb_bonf:.2f}\n"
        f"  DecodeME  (15,579 cases): nominal OR >= {mdor_dm_nom:.2f} | Bonferroni-822 OR >= {mdor_dm_bonf:.2f}"
    )

    # 5. Optional DecodeME replication
    if args.decodeme_dir is not None:
        run_optional_decodeme_block(s1, s2, args.decodeme_dir)
    else:
        print("\n[5] Optional DecodeME full-panel (815-exposure) replication skipped (pass --decodeme-dir to run).")

    print(f"\n[DONE] Runtime: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

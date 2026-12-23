#!/usr/bin/env python3
"""
Standalone public raw-data audit of Song, Hou, Wu & Zhu (2025),
Scientific Reports (Jan 7, 2025; DOI 10.1038/s41598-025-85217-6; PMC11707087;
PMID 39774380): "Relationship between major depressive disorder and myalgic
encephalomyelitis/chronic fatigue syndrome: a two-sample mendelian
randomization study analysis".

Public data downloaded live (100% aggregate GWAS summary statistics; zero
individual-level participant data):
  - PMC JATS XML full text (PMC11707087).
  - Springer Nature Supplementary Data 1 (41598_2025_85217_MOESM1_ESM.csv,
    the paper's exact 57-SNP harmonized Mendelian randomization table).
  - Locke et al. (2015) GIANT European-ancestry BMI GWAS summary statistics
    (SNP_gwas_mc_merge_nogc.tbl.uniq.gz, Broad Institute GIANT portal).
  - Howard et al. (2019) PGC + UKB + 23andMe depression top 10,000 clumped
    variants (EBI GWAS Catalog GCST007342, PGC_UKB_23andMe_depression_10000.txt).

What this script verifies live:
  1. Exact reproduction of all published MR estimates (IVW, MR-Egger,
     Cochran's Q, Weighted Median, Simple Mode, Weighted Mode) from the 52
     mr_keep == TRUE rows of 41598_2025_85217_MOESM1_ESM.csv, confirming that
     this deposited CSV generated the paper's headline numbers.
  2. Exposure-identity verification: all 57 deposited SNPs match Locke et al.
     (2015) GIANT European-ancestry Body Mass Index (BMI) bit-for-bit on beta,
     SE, and EAF (r = 1.000000, max |diff| = 0.0, 57/57 genome-wide significant
     for BMI, including FTO rs1558902 at p = 1.93e-153), whereas 0 of 57 appear
     among the top 10,000 Howard et al. (2019) depression variants.
  3. Three compounding pipeline errors in MOESM1_ESM.csv:
     - Linear-probability-model (ukb-b-8961, 2,076/462,933) scale error:
       exponentiating absolute risk differences produced an illusory +/-0.18%
       OR CI (0.9992 [0.9974-1.0010]); true log-OR conversion (224.00x) yields
       OR = 0.835 [0.561, 1.243] with 80% power only for OR >= 1.79 (or <= 0.56).
     - Broken F-statistic column: column 32 header is Excel error '#VALUE!'
       storing R^2 = 2*EAF*(1-EAF)*beta^2, column 33 stores true Wald F = (b/se)^2
       (median 41.87), and column 34 'F' (median 221.55) matches
       R^2 * (1 - R^2) * (963,132 - 2) — multiplying by (1 - R^2) instead of
       dividing AND summing exposure N (500,199) + outcome N (462,933) = 963,132.
     - Anonymized local textfile IDs (eKm2YM, QlsOj1) and 5 dropped palindromes.
  4. Optional replication (--decodeme-dir): when supplied with local GWAS
     summary statistics (DecodeME ME_all/ME_inf/ME_noninf/ME_female/ME_male,
     Howard 2019 DEP.parquet, UKB BMI.parquet, optional --plink-dir and
     --panukb-file), compares full-genome Howard 2019 MDD vs UKB BMI, tests
     the paper's BMI SNPs vs genuine Howard 2019 MDD SNPs in DecodeME and
     Pan-UKB CFS, and runs reverse MR (DecodeME -> Howard MDD & BMI).

Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python song-2025-scirep-mdd-mecfs-mr/reproduce.py
  OMP_NUM_THREADS=1 python song-2025-scirep-mdd-mecfs-mr/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python song-2025-scirep-mdd-mecfs-mr/reproduce.py --decodeme-dir /path/to/sumstats
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/126.0.0.0 Safari/537.36"
    )
}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "song-2025-scirep-mdd-mecfs-mr"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11707087&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11707087/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-85217-6/MediaObjects/41598_2025_85217_MOESM1_ESM.csv",
]
GIANT_EUR_URLS = [
    "https://portals.broadinstitute.org/collaboration/giant/images/1/15/SNP_gwas_mc_merge_nogc.tbl.uniq.gz",
]
HOWARD_TOP10K_URLS = [
    "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007342/PGC_UKB_23andMe_depression_10000.txt",
]

SIGNATURE_BMI_GENES = {
    "rs1558902": "FTO",
    "rs663129": "MC4R",
    "rs13021737": "TMEM18",
    "rs10938397": "GNPDA2",
    "rs543874": "SEC16B",
    "rs2207139": "TFAP2B",
    "rs2049045": "BDNF",
    "rs3888190": "SH2B1",
    "rs10182181": "ADCY3",
    "rs11672660": "QPCTL/GIPR",
    "rs7138803": "BCDIN3D/FAIM2",
    "rs3817334": "MTCH2",
    "rs3101336": "NEGR1",
}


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
    urls: list[str], dest: Path, min_bytes: int = 500, magic: bytes | None = None, timeout: int = 90
) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        for attempt in range(2):
            try:
                req = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    tmp = dest.with_suffix(dest.suffix + ".part")
                    with open(tmp, "wb") as out_f:
                        while True:
                            chunk = resp.read(1 << 18)
                            if not chunk:
                                break
                            out_f.write(chunk)
                if tmp.stat().st_size < min_bytes:
                    tmp.unlink(missing_ok=True)
                    continue
                if magic is not None:
                    with open(tmp, "rb") as chk:
                        if chk.read(len(magic)) != magic:
                            tmp.unlink(missing_ok=True)
                            continue
                tmp.replace(dest)
                return dest
            except Exception as exc:
                last_err = exc
                time.sleep(1.0)
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def exact_mde80_t(se: float, df: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided t-test MDE80 (in beta units) via nct.sf + finite lower tail."""
    tc = float(stats.t.isf(alpha / 2.0, df))

    def obj(ncp: float) -> float:
        pos = float(stats.nct.sf(tc, df, ncp))
        neg_raw = float(stats.nct.cdf(-tc, df, ncp))
        neg = neg_raw if math.isfinite(neg_raw) else 0.0
        return (pos + neg) - power

    ncp80 = float(optimize.brentq(obj, 1e-6, 50.0))
    return ncp80 * se


# ---------------- MR Estimators (TwoSampleMR-faithful) ---------------- #
def mr_ivw(bx: np.ndarray, by: np.ndarray, se_y: np.ndarray) -> dict[str, float]:
    w = 1.0 / (se_y ** 2)
    b = float(np.sum(w * bx * by) / np.sum(w * bx ** 2))
    se_fe = math.sqrt(1.0 / float(np.sum(w * bx ** 2)))
    q = float(np.sum(w * (by - b * bx) ** 2))
    df = len(bx) - 1
    q_p = float(stats.chi2.sf(q, df)) if df > 0 else float("nan")
    phi = max(1.0, math.sqrt(q / df)) if df > 0 else 1.0
    se_re = se_fe * phi
    p_fe = float(2.0 * stats.norm.sf(abs(b / se_fe)))
    p_re = float(2.0 * stats.norm.sf(abs(b / se_re)))
    return {
        "b": b, "se_fe": se_fe, "p_fe": p_fe, "se_re": se_re, "p_re": p_re,
        "Q": q, "Q_df": float(df), "Q_p": q_p,
    }


def mr_egger(bx: np.ndarray, by: np.ndarray, se_y: np.ndarray) -> dict[str, float]:
    sign = np.where(bx < 0, -1.0, 1.0)
    x = bx * sign
    y = by * sign
    w = 1.0 / (se_y ** 2)
    X = np.column_stack([np.ones_like(x), x])
    XtW = X.T * w
    cov_fe = np.linalg.inv(XtW @ X)
    coef = cov_fe @ (XtW @ y)
    intercept, slope = float(coef[0]), float(coef[1])
    resid = y - (intercept + slope * x)
    q = float(np.sum(w * resid ** 2))
    df = len(x) - 2
    q_p = float(stats.chi2.sf(q, df)) if df > 0 else float("nan")
    sigma = max(1.0, math.sqrt(q / df)) if df > 0 else 1.0
    se_int = math.sqrt(cov_fe[0, 0]) * sigma
    se_slope = math.sqrt(cov_fe[1, 1]) * sigma
    return {
        "b": slope,
        "se": se_slope,
        "p_t": float(2.0 * stats.t.sf(abs(slope / se_slope), df)),
        "p_z": float(2.0 * stats.norm.sf(abs(slope / se_slope))),
        "intercept": intercept,
        "intercept_se": se_int,
        "intercept_p_t": float(2.0 * stats.t.sf(abs(intercept / se_int), df)),
        "intercept_p_z": float(2.0 * stats.norm.sf(abs(intercept / se_int))),
        "Q": q,
        "Q_df": float(df),
        "Q_p": q_p,
    }


def _weighted_median_point(ratios: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(ratios)
    r = ratios[order]
    w = weights[order]
    cumw = (np.cumsum(w) - 0.5 * w) / np.sum(w)
    idx = int(np.searchsorted(cumw, 0.5))
    if idx == 0:
        return float(r[0])
    if idx >= len(r):
        return float(r[-1])
    w1, w2 = cumw[idx - 1], cumw[idx]
    return float(r[idx - 1] + (0.5 - w1) / (w2 - w1) * (r[idx] - r[idx - 1]))


def mr_weighted_median(
    bx: np.ndarray, by: np.ndarray, se_x: np.ndarray, se_y: np.ndarray, n_boot: int = 2000, seed: int = 12345
) -> dict[str, float]:
    ratios = by / bx
    weights = (bx ** 2) / (se_y ** 2)
    b = _weighted_median_point(ratios, weights)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        bx_b = rng.normal(bx, se_x)
        by_b = rng.normal(by, se_y)
        boots[i] = _weighted_median_point(by_b / bx_b, weights)
    se = float(np.std(boots, ddof=1))
    return {"b": b, "se": se, "p": float(2.0 * stats.norm.sf(abs(b / se)))}


def _mode_point(ratios: np.ndarray, weights: np.ndarray, phi: float = 1.0) -> float:
    w = weights / np.sum(weights)
    n = len(ratios)
    sd = float(np.std(ratios, ddof=1))
    mad = float(1.4826 * np.median(np.abs(ratios - np.median(ratios))))
    s = 0.9 * min(sd, mad) / (n ** 0.2)
    if s <= 0:
        s = 0.9 * sd / (n ** 0.2)
    h = phi * s
    grid = np.linspace(float(np.min(ratios)) - 2 * h, float(np.max(ratios)) + 2 * h, 1024)
    diff = (grid[:, None] - ratios[None, :]) / h
    dens = np.sum(w[None, :] * np.exp(-0.5 * diff ** 2), axis=1)
    return float(grid[int(np.argmax(dens))])


def mr_mode(
    bx: np.ndarray, by: np.ndarray, se_x: np.ndarray, se_y: np.ndarray,
    weighted: bool = True, n_boot: int = 2000, seed: int = 12345
) -> dict[str, float]:
    ratios = by / bx
    se_r2 = (se_y ** 2) / (bx ** 2) + (by ** 2) * (se_x ** 2) / (bx ** 4)
    w = (1.0 / se_r2) if weighted else np.ones_like(ratios)
    b = _mode_point(ratios, w)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot)
    se_r = np.sqrt(se_r2)
    for i in range(n_boot):
        boots[i] = _mode_point(rng.normal(ratios, se_r), w)
    se_mad = float(1.4826 * np.median(np.abs(boots - np.median(boots))))
    return {"b": b, "se_mad": se_mad, "p_mad": float(2.0 * stats.t.sf(abs(b / se_mad), len(bx) - 1))}


def fmt_or(b: float, se: float) -> str:
    return f"OR={math.exp(b):.4f} [{math.exp(b - 1.96 * se):.4f}, {math.exp(b + 1.96 * se):.4f}]"


def stream_giant_subset(gz_path: Path, target_snps: set[str]) -> pd.DataFrame:
    """Stream Locke et al. 2015 GIANT EUR BMI keeping only the 57 target SNPs (minimal RAM)."""
    rows = []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().strip().split()
        for line in fh:
            sp = line.split("\t", 1)[0] if "\t" in line else line.split(None, 1)[0]
            if sp in target_snps:
                rows.append(line.strip().split())
    gdf = pd.DataFrame(rows, columns=header)
    for col in ("Freq1.Hapmap", "b", "se", "p", "N"):
        gdf[col] = pd.to_numeric(gdf[col], errors="coerce")
    return gdf.drop_duplicates("SNP").reset_index(drop=True)


def run_optional_decodeme_block(
    df: pd.DataFrame, d52: pd.DataFrame, decodeme_dir: Path, plink_dir: Path | None, panukb_file: Path | None
) -> None:
    """Optional external MR check using local DecodeME / Howard MDD / UKB BMI parquet files."""
    try:
        import duckdb
    except ImportError as exc:
        print(f"\n[Optional --decodeme-dir skipped]: requires duckdb ({exc}).")
        return

    req_files = ["ME_all.parquet", "DEP.parquet", "BMI.parquet"]
    missing = [f for f in req_files if not (decodeme_dir / f).exists()]
    if missing:
        print(f"\n[Optional --decodeme-dir skipped]: missing {missing} in {decodeme_dir}")
        return

    print("\n[5] Optional External Check (--decodeme-dir): Full Howard 2019 MDD vs UKB BMI & DecodeME MR:")
    con = duckdb.connect()
    con.execute("PRAGMA threads=1")
    con.execute("PRAGMA memory_limit='500MB'")
    snps57 = sorted(set(df["SNP"].astype(str)))
    con.register("snps57", pd.DataFrame({"SNP": snps57}))

    def _align(ea_ref, oa_ref, ea_c, oa_c, val):
        same = (ea_ref == ea_c) & (oa_ref == oa_c)
        swap = (ea_ref == oa_c) & (oa_ref == ea_c)
        return np.where(same, val, np.where(swap, -val, np.nan))

    bmi_df = con.execute(
        f"SELECT SNP, UPPER(A1) AS ea_b, UPPER(A2) AS oa_b, Z AS z_b, P AS p_b "
        f"FROM read_parquet('{decodeme_dir}/BMI.parquet') WHERE SNP IN (SELECT SNP FROM snps57)"
    ).df().drop_duplicates("SNP")
    dep_df = con.execute(
        f"SELECT SNP, UPPER(A1) AS ea_d, UPPER(A2) AS oa_d, Z AS z_d, P AS p_d "
        f"FROM read_parquet('{decodeme_dir}/DEP.parquet') WHERE SNP IN (SELECT SNP FROM snps57)"
    ).df().drop_duplicates("SNP")

    m = df[["SNP", "effect_allele.exposure", "other_allele.exposure", "beta.exposure", "se.exposure"]].copy()
    m["ea"] = m["effect_allele.exposure"].str.upper()
    m["oa"] = m["other_allele.exposure"].str.upper()
    m["zx"] = m["beta.exposure"] / m["se.exposure"]
    m = m.merge(bmi_df, on="SNP", how="left").merge(dep_df, on="SNP", how="left")
    m["zb_al"] = _align(m["ea"], m["oa"], m["ea_b"], m["oa_b"], m["z_b"])
    m["zd_al"] = _align(m["ea"], m["oa"], m["ea_d"], m["oa_d"], m["z_d"])

    ok_b = m["zb_al"].notna()
    rb = stats.pearsonr(m.loc[ok_b, "zx"], m.loc[ok_b, "zb_al"])
    ok_d = m["zd_al"].notna()
    rd = stats.pearsonr(m.loc[ok_d, "zx"], m.loc[ok_d, "zd_al"])
    print(
        f"  vs UKB BMI (N=359,983): matched={ok_b.sum()}/57 | r(Z)={rb.statistic:.4f} (p={rb.pvalue:.2e}) | "
        f"same-sign={(np.sign(m.loc[ok_b,'zx'])==np.sign(m.loc[ok_b,'zb_al'])).sum()}/{ok_b.sum()} | "
        f"GWS={(m.loc[ok_b,'p_b']<5e-8).sum()}/{ok_b.sum()} | p<0.05={(m.loc[ok_b,'p_b']<0.05).sum()}/{ok_b.sum()}"
    )
    print(
        f"  vs Howard 2019 MDD full genome (N_eff=449,856): matched={ok_d.sum()}/57 | "
        f"r(Z)={rd.statistic:.4f} (p={rd.pvalue:.4f}) | GWS={(m.loc[ok_d,'p_d']<5e-8).sum()}/{ok_d.sum()} | "
        f"p<0.05={(m.loc[ok_d,'p_d']<0.05).sum()}/{ok_d.sum()} | med |Z|={m.loc[ok_d,'z_d'].abs().median():.2f} "
        f"(vs {m['zx'].abs().median():.2f} in MOESM1)"
    )

    def harmonize(exp_df, out_df):
        mg = exp_df.merge(out_df, on="SNP", suffixes=("_e", "_o"))
        ea_e, oa_e = mg["A1_e"].str.upper(), mg["A2_e"].str.upper()
        ea_o, oa_o = mg["A1_o"].str.upper(), mg["A2_o"].str.upper()
        same = (ea_e == ea_o) & (oa_e == oa_o)
        swap = (ea_e == oa_o) & (oa_e == ea_o)
        pal = (
            ((ea_e == "A") & (oa_e == "T")) | ((ea_e == "T") & (oa_e == "A"))
            | ((ea_e == "C") & (oa_e == "G")) | ((ea_e == "G") & (oa_e == "C"))
        )
        keep = (same | swap) & (~pal)
        return pd.DataFrame({
            "SNP": mg.loc[keep, "SNP"].values,
            "bx": mg.loc[keep, "BETA_e"].values.astype(float),
            "se_x": mg.loc[keep, "SE_e"].values.astype(float),
            "by": np.where(swap[keep].values, -mg.loc[keep, "BETA_o"].values.astype(float), mg.loc[keep, "BETA_o"].values.astype(float)),
            "se_y": mg.loc[keep, "SE_o"].values.astype(float),
        })

    # Paper's 52 BMI SNPs -> DecodeME
    e52 = d52[["SNP", "effect_allele.exposure", "other_allele.exposure", "beta.exposure", "se.exposure"]].copy()
    e52.columns = ["SNP", "A1", "A2", "BETA", "SE"]
    for strata in ("ME_all", "ME_inf", "ME_noninf"):
        if not (decodeme_dir / f"{strata}.parquet").exists():
            continue
        me_st = con.execute(
            f"SELECT SNP, UPPER(A1) AS A1, UPPER(A2) AS A2, BETA, SE "
            f"FROM read_parquet('{decodeme_dir}/{strata}.parquet') WHERE SNP IN (SELECT SNP FROM snps57)"
        ).df().drop_duplicates("SNP")
        h = harmonize(e52, me_st)
        iv = mr_ivw(h["bx"].values, h["by"].values, h["se_y"].values)
        print(f"  Paper's 52 BMI SNPs -> DecodeME {strata:9s} (k={len(h)}): {fmt_or(iv['b'], iv['se_re'])}, p_RE={iv['p_re']:.4f}")

    # Genuine Howard 2019 MDD GWS SNPs (10 Mb distance-clumped + optional 1000G EUR PLINK LD-clumped)
    dep_gws = con.execute(
        f"SELECT SNP, CHR, BP19, UPPER(A1) AS A1, UPPER(A2) AS A2, FRQ, Z, P, N "
        f"FROM read_parquet('{decodeme_dir}/DEP.parquet') WHERE P < 5e-8 AND FRQ > 0.01 AND FRQ < 0.99"
    ).df()
    dep_gws["SE"] = 2.0 / np.sqrt(2.0 * dep_gws["FRQ"] * (1.0 - dep_gws["FRQ"]) * dep_gws["N"])
    dep_gws["BETA"] = dep_gws["Z"] * dep_gws["SE"]

    def dist_clump(df_in, kb=10000):
        win = kb * 1000
        kept = []
        for _, sub in df_in.sort_values("P").groupby("CHR", sort=True):
            cpos = []
            for _, row in sub.iterrows():
                p = int(row["BP19"])
                if all(abs(p - cp) > win for cp in cpos):
                    kept.append(row)
                    cpos.append(p)
        return pd.DataFrame(kept).reset_index(drop=True)

    def plink_clump(df_in, pdir, r2_thresh=0.001, kb=10000):
        kept = []
        lut = np.array([0.0, np.nan, 1.0, 2.0], dtype=np.float32)
        win = kb * 1000
        for chrom, sub in df_in.sort_values("P").groupby("CHR", sort=True):
            chrom = int(chrom)
            bim, fam, bed = pdir / f"1000G.EUR.QC.{chrom}.bim", pdir / f"1000G.EUR.QC.{chrom}.fam", pdir / f"1000G.EUR.QC.{chrom}.bed"
            if not bim.exists():
                continue
            cands = set(sub["SNP"].astype(str))
            s2i = {}
            with open(bim) as fb:
                for idx, ln in enumerate(fb):
                    pts = ln.split("\t")
                    if len(pts) >= 2 and pts[1] in cands:
                        s2i[pts[1]] = idx
            n_ind = sum(1 for _ in open(fam))
            bps = (n_ind + 3) // 4
            gmap = {}
            with open(bed, "rb") as fbed:
                fbed.read(3)
                for snp, idx in s2i.items():
                    fbed.seek(3 + idx * bps)
                    raw = np.frombuffer(fbed.read(bps), dtype=np.uint8)
                    g = np.empty(len(raw) * 4, dtype=np.float32)
                    g[0::4], g[1::4], g[2::4], g[3::4] = lut[raw & 3], lut[(raw >> 2) & 3], lut[(raw >> 4) & 3], lut[(raw >> 6) & 3]
                    g = g[:n_ind]
                    mu_g = np.nanmean(g)
                    g = np.where(np.isnan(g), mu_g, g) - mu_g
                    nrm = np.linalg.norm(g)
                    if nrm > 0:
                        gmap[snp] = g / nrm
            cpos, cg = [], []
            for _, row in sub.sort_values("P").iterrows():
                g = gmap.get(str(row["SNP"]))
                if g is None:
                    continue
                pos = int(row["BP19"])
                if not any(abs(pos - cp) <= win and (float(np.dot(g, gv)) ** 2) >= r2_thresh for cp, gv in zip(cpos, cg)):
                    kept.append(row)
                    cpos.append(pos)
                    cg.append(g)
        return pd.DataFrame(kept).reset_index(drop=True)

    inst_sets = [("Dist10Mb", dist_clump(dep_gws))]
    if plink_dir is not None and plink_dir.exists():
        inst_sets.insert(0, ("LDclump_1000G_EUR", plink_clump(dep_gws, plink_dir)))

    for lab, idf in inst_sets:
        con.register("mdd_inst", idf[["SNP"]])
        me_all = con.execute(
            f"SELECT SNP, UPPER(A1) AS A1, UPPER(A2) AS A2, BETA, SE, N "
            f"FROM read_parquet('{decodeme_dir}/ME_all.parquet') WHERE SNP IN (SELECT SNP FROM mdd_inst)"
        ).df().drop_duplicates("SNP")
        h = harmonize(idf, me_all)
        iv = mr_ivw(h["bx"].values, h["by"].values, h["se_y"].values)
        eg = mr_egger(h["bx"].values, h["by"].values, h["se_y"].values)
        wm = mr_weighted_median(h["bx"].values, h["by"].values, h["se_x"].values, h["se_y"].values, n_boot=1000, seed=42)
        zx2, zy2 = (h["bx"].values / h["se_x"].values) ** 2, (h["by"].values / h["se_y"].values) ** 2
        r2x, r2y = zx2 / (zx2 + 449856.0 - 2.0), zy2 / (zy2 + float(me_all["N"].iloc[0]) - 2.0)
        st_ok = r2x > r2y
        iv_st = mr_ivw(h.loc[st_ok, "bx"].values, h.loc[st_ok, "by"].values, h.loc[st_ok, "se_y"].values)
        print(
            f"  Genuine Howard MDD ({lab}, k={len(h)}) -> DecodeME ME_all: "
            f"IVW {fmt_or(iv['b'], iv['se_re'])}, p_RE={iv['p_re']:.3e} | "
            f"WMed OR={math.exp(wm['b']):.3f} (p={wm['p']:.2e}) | Egger int_p={eg['intercept_p_t']:.3f} | "
            f"Steiger={int(st_ok.sum())}/{len(h)} (OR={math.exp(iv_st['b']):.3f}, p={iv_st['p_re']:.2e})"
        )

    # Optional Pan-UKB 20002-1482 check
    if panukb_file is not None and panukb_file.exists():
        idf_best = inst_sets[0][1]
        con.register("mdd_pos", idf_best[["SNP", "CHR", "BP19", "A1", "A2", "BETA", "SE"]])
        ukb_m = con.execute(
            f"SELECT d.SNP, d.A1 AS A1_e, d.A2 AS A2_e, d.BETA AS BETA_e, d.SE AS SE_e, "
            f"UPPER(u.alt) AS A1_o, UPPER(u.ref) AS A2_o, "
            f"CAST(u.beta_EUR AS DOUBLE) AS BETA_o, CAST(u.se_EUR AS DOUBLE) AS SE_o "
            f"FROM mdd_pos d JOIN read_csv('{panukb_file}', delim='\t', header=true, nullstr='NA', all_varchar=true, compression='gzip') u "
            f"ON CAST(d.CHR AS VARCHAR) = u.chr AND CAST(d.BP19 AS VARCHAR) = u.pos "
            f"WHERE u.beta_EUR IS NOT NULL AND u.se_EUR IS NOT NULL"
        ).df().drop_duplicates("SNP")
        same = (ukb_m["A1_e"] == ukb_m["A1_o"]) & (ukb_m["A2_e"] == ukb_m["A2_o"])
        swap = (ukb_m["A1_e"] == ukb_m["A2_o"]) & (ukb_m["A2_e"] == ukb_m["A1_o"])
        pal = (
            ((ukb_m["A1_e"] == "A") & (ukb_m["A2_e"] == "T")) | ((ukb_m["A1_e"] == "T") & (ukb_m["A2_e"] == "A"))
            | ((ukb_m["A1_e"] == "C") & (ukb_m["A2_e"] == "G")) | ((ukb_m["A1_e"] == "G") & (ukb_m["A2_e"] == "C"))
        )
        keep = (same | swap) & (~pal)
        uh = ukb_m[keep].copy()
        uh["by"] = np.where(swap[keep], -uh["BETA_o"], uh["BETA_o"])
        iv_u = mr_ivw(uh["BETA_e"].values, uh["by"].values, uh["SE_o"].values)
        eg_u = mr_egger(uh["BETA_e"].values, uh["by"].values, uh["SE_o"].values)
        print(
            f"  Genuine Howard MDD -> Pan-UKB 20002-1482 CFS (k={len(uh)}): "
            f"IVW {fmt_or(iv_u['b'], iv_u['se_re'])}, p_RE={iv_u['p_re']:.4f} | Egger int_p={eg_u['intercept_p_t']:.3f}"
        )

    # Reverse MR: DecodeME -> Howard MDD & UKB BMI
    for pthr, plab in ((5e-8, "p<5e-8"), (1e-6, "p<1e-6")):
        me_g = con.execute(
            f"SELECT SNP, CHR, BP19, UPPER(A1) AS A1, UPPER(A2) AS A2, FRQ, BETA, SE, P "
            f"FROM read_parquet('{decodeme_dir}/ME_all.parquet') WHERE P < {pthr} AND FRQ > 0.01 AND FRQ < 0.99"
        ).df()
        me_cl = plink_clump(me_g, plink_dir) if (plink_dir is not None and plink_dir.exists()) else dist_clump(me_g)
        con.register("me_rev", me_cl[["SNP"]])
        for fn, tname, fac in (("DEP.parquet", "Howard2019_MDD", 2.0), ("BMI.parquet", "UKB_BMI", 1.0)):
            tdf = con.execute(
                f"SELECT SNP, UPPER(A1) AS A1, UPPER(A2) AS A2, FRQ, Z, N "
                f"FROM read_parquet('{decodeme_dir}/{fn}') WHERE SNP IN (SELECT SNP FROM me_rev)"
            ).df().drop_duplicates("SNP")
            tdf["SE"] = fac / np.sqrt(2.0 * tdf["FRQ"] * (1.0 - tdf["FRQ"]) * tdf["N"])
            tdf["BETA"] = tdf["Z"] * tdf["SE"]
            hr = harmonize(me_cl, tdf)
            if len(hr) >= 3:
                ivr = mr_ivw(hr["bx"].values, hr["by"].values, hr["se_y"].values)
                print(
                    f"  Reverse MR DecodeME ({plab}, k={len(hr)}) -> {tname:14s}: "
                    f"IVW b={ivr['b']:+.4f} (SE_RE={ivr['se_re']:.4f}, p_RE={ivr['p_re']:.3e})"
                )
    con.close()


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Audit Song et al. (2025, Sci Rep) MDD -> ME/CFS MR.")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    ap.add_argument("--decodeme-dir", type=Path, default=None, help="Optional dir with ME_all.parquet, DEP.parquet, BMI.parquet")
    ap.add_argument("--plink-dir", type=Path, default=None, help="Optional dir with 1000G.EUR.QC.<chr>.bed/bim/fam")
    ap.add_argument("--panukb-file", type=Path, default=None, help="Optional Pan-UKB categorical-20002-both_sexes-1482.tsv.bgz")
    args = ap.parse_args()

    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("=" * 92)
    print("AUDIT: Song, Hou, Wu & Zhu (2025, Scientific Reports, PMC11707087) — MDD -> ME/CFS MR")
    print("=" * 92)

    # 1. Live public downloads
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11707087.xml", min_bytes=5000)
    csv_path = download_with_fallback(MOESM1_URLS, cache / "41598_2025_85217_MOESM1_ESM.csv", min_bytes=5000)
    giant_path = download_with_fallback(GIANT_EUR_URLS, cache / "SNP_gwas_mc_merge_nogc.tbl.uniq.gz", min_bytes=10_000_000, magic=b"\x1f\x8b")
    howard_path = download_with_fallback(HOWARD_TOP10K_URLS, cache / "PGC_UKB_23andMe_depression_10000.txt", min_bytes=100_000)

    root = ET.parse(xml_path).getroot()
    full_txt = re.sub(r"\s+", " ", "".join(root.itertext()))
    has_or = "0.9992" in full_txt and "0.3743" in full_txt
    has_selfrep = "patient-reported diagnoses" in full_txt.lower()
    print(f"\n[1] PMC11707087 XML verified: headline OR=0.9992/p=0.3743 present={has_or} | self-report disclosed={has_selfrep}")

    # 2. File forensics on MOESM1_ESM.csv
    df = pd.read_csv(csv_path, skiprows=2)
    n_tot = len(df)
    n_keep = int((df["mr_keep"] == True).sum())
    n_drop = int((df["mr_keep"] == False).sum())
    print(f"\n[2] Deposited MOESM1_ESM.csv forensics:")
    print(f"  Rows: {n_tot} total | mr_keep==TRUE: {n_keep} | mr_keep==FALSE (dropped palindromes): {n_drop}")
    print(f"  Local textfile IDs: id.exposure={df['id.exposure'].unique().tolist()} | id.outcome={df['id.outcome'].unique().tolist()} | samplesize.outcome non-NA={int(df['samplesize.outcome'].notna().sum())}")
    print(f"  Trailing column headers (cols 32-34): {list(df.columns[31:])}")

    eaf = df["eaf.exposure"].astype(float)
    bx_all = df["beta.exposure"].astype(float)
    sex_all = df["se.exposure"].astype(float)
    col_r2 = df["#VALUE!"].astype(float)
    col_wald = df["Unnamed: 33"].astype(float)
    col_f = df["F"].astype(float)

    r2_calc = 2.0 * eaf * (1.0 - eaf) * (bx_all ** 2)
    wald_calc = (bx_all / sex_all) ** 2
    f_err_formula = r2_calc * (1.0 - r2_calc) * (500199 + 462933 - 2)
    print(f"  Col '#VALUE!' vs 2*EAF*(1-EAF)*beta^2:             max |diff| = {np.max(np.abs(col_r2 - r2_calc)):.3e}")
    print(f"  Col 'Unnamed: 33' vs true Wald F=(beta/se)^2:      max |diff| = {np.max(np.abs(col_wald - wald_calc)):.3e} (median={wald_calc.median():.2f}, range={wald_calc.min():.2f}-{wald_calc.max():.2f})")
    print(f"  Col 'F' vs R^2*(1-R^2)*(963,132-2) [500199+462933]: max |diff| = {np.max(np.abs(col_f - f_err_formula)):.3e} (median={col_f.median():.2f}, range={col_f.min():.2f}-{col_f.max():.2f})")

    # 3. Exact MR reproduction + LPM scale check
    d52 = df[df["mr_keep"] == True].copy().reset_index(drop=True)
    bx = d52["beta.exposure"].values.astype(float)
    sex = d52["se.exposure"].values.astype(float)
    by = d52["beta.outcome"].values.astype(float)
    sey = d52["se.outcome"].values.astype(float)

    ivw = mr_ivw(bx, by, sey)
    egger = mr_egger(bx, by, sey)
    wmed = mr_weighted_median(bx, by, sex, sey, n_boot=2000, seed=12345)
    smode = mr_mode(bx, by, sex, sey, weighted=False, n_boot=2000, seed=12345)
    wmode = mr_mode(bx, by, sex, sey, weighted=True, n_boot=2000, seed=12345)

    mu = 2076.0 / 462933.0
    lpm_scale = 1.0 / (mu * (1.0 - mu))
    b_logor = ivw["b"] * lpm_scale
    se_logor = ivw["se_re"] * lpm_scale
    mdor80_norm = math.exp(2.8016 * se_logor)
    mdor80_nct = math.exp(exact_mde80_t(se_logor, df=len(d52) - 1))

    print(f"\n[3] Exact MR reproduction from MOESM1_ESM.csv (k = {len(d52)} mr_keep == TRUE SNPs):")
    print(f"  IVW (RE):        {fmt_or(ivw['b'], ivw['se_re'])}, p={ivw['p_re']:.4f} | Q={ivw['Q']:.4f} (p={ivw['Q_p']:.4f})  [Paper: 0.9992, p=0.3743, Q=65.7700, p=0.0799]")
    print(f"  MR-Egger slope:  {fmt_or(egger['b'], egger['se'])}, p={egger['p_t']:.4f} | Q={egger['Q']:.4f} (p={egger['Q_p']:.4f})  [Paper: 1.0036, p=0.1854, Q=62.0144, p=0.1185]")
    print(f"  MR-Egger int.:   int={egger['intercept']:.4e}, p_t={egger['intercept_p_t']:.4f}, p_z={egger['intercept_p_z']:.4f}  [Paper printed P=0.3785]")
    print(f"  Weighted median: {fmt_or(wmed['b'], wmed['se'])}, p={wmed['p']:.4f}  [Paper: 1.0006, p=0.6289]")
    print(f"  Simple mode:     {fmt_or(smode['b'], smode['se_mad'])}, p={smode['p_mad']:.4f}  [Paper: 1.0016, p=0.5481]")
    print(f"  Weighted mode:   {fmt_or(wmode['b'], wmode['se_mad'])}, p={wmode['p_mad']:.4f}  [Paper: 1.0008, p=0.6548]")
    print(f"  LPM -> log-OR scale (mu = 2,076/462,933 = {mu:.6f}, scale = {lpm_scale:.2f}x):")
    print(f"    True log-OR IVW: {fmt_or(b_logor, se_logor)} (b={b_logor:.4f}, SE={se_logor:.4f})")
    print(f"    80% power MDOR per SD: exact nct(df=51) OR >= {mdor80_nct:.3f} (or <= {1/mdor80_nct:.3f}); normal OR >= {mdor80_norm:.3f} (or <= {1/mdor80_norm:.3f})")

    # 4. Live exposure-identity proof vs Locke et al. 2015 GIANT EUR BMI & Howard 2019 MDD top 10k
    snps57 = set(df["SNP"].astype(str))
    gdf = stream_giant_subset(giant_path, snps57)
    mg = df.merge(gdf, on="SNP", how="left")
    ea = mg["effect_allele.exposure"].str.upper()
    oa = mg["other_allele.exposure"].str.upper()
    gea = mg["A1"].str.upper()
    goa = mg["A2"].str.upper()
    same = (ea == gea) & (oa == goa)
    swap = (ea == goa) & (oa == gea)
    gb = np.where(same, mg["b"], np.where(swap, -mg["b"], np.nan))
    geaf = np.where(same, mg["Freq1.Hapmap"], np.where(swap, 1.0 - mg["Freq1.Hapmap"], np.nan))
    ok = ~np.isnan(gb)

    r_b = stats.pearsonr(mg.loc[ok, "beta.exposure"], gb[ok])
    max_db = float(np.max(np.abs(mg.loc[ok, "beta.exposure"] - gb[ok])))
    max_dse = float(np.max(np.abs(mg.loc[ok, "se.exposure"] - mg.loc[ok, "se"])))
    max_deaf = float(np.max(np.abs(mg.loc[ok, "eaf.exposure"] - geaf[ok])))
    n_gws_bmi = int((mg.loc[ok, "p"] < 5e-8).sum())

    hdf = pd.read_csv(howard_path, sep=r"\s+")
    n_in_howard10k = int(df["SNP"].isin(set(hdf["MarkerName"].astype(str))).sum())

    print(f"\n[4] Live Exposure-Identity Proof (All 57 Deposited SNPs):")
    print(f"  vs Locke et al. 2015 GIANT European BMI (SNP_gwas_mc_merge_nogc.tbl.uniq.gz, median N={int(mg['N'].median()):,}):")
    print(f"    Matched: {int(ok.sum())}/57 | r(beta) = {r_b.statistic:.6f} | max |beta diff| = {max_db:.6f} | max |se diff| = {max_dse:.6f} | max |eaf diff| = {max_deaf:.6f}")
    print(f"    Genome-wide significant (p < 5e-8) in GIANT 2015 BMI: {n_gws_bmi}/57")
    print(f"  vs Howard et al. 2019 MDD top 10,000 clumped SNPs (GCST007342, p <= {hdf['P'].max():.4f}, {int((hdf['P']<5e-8).sum())} GWS):")
    print(f"    Overlap with MOESM1 57 SNPs: {n_in_howard10k}/57")

    print("  Top 8 signature GIANT BMI loci in MOESM1_ESM.csv:")
    top8 = mg.sort_values("pval.exposure").head(8)
    for _, row in top8.iterrows():
        gene = SIGNATURE_BMI_GENES.get(row["SNP"], "")
        gb_v = row["b"] if (row["effect_allele.exposure"].upper() == row["A1"].upper()) else -row["b"]
        print(
            f"    {row['SNP']:11s} ({gene:10s}) | MOESM1 b={row['beta.exposure']:+.4f} (se={row['se.exposure']:.4f}, p={row['pval.exposure']:.2e}) "
            f"| GIANT_BMI b={gb_v:+.4f} (se={row['se']:.4f}, p={row['p']:.2e}) | mr_keep={row['mr_keep']}"
        )

    # 5. Optional DecodeME / full-genome Howard MDD check
    if args.decodeme_dir is not None:
        run_optional_decodeme_block(df, d52, args.decodeme_dir, args.plink_dir, args.panukb_file)
    else:
        print("\n[5] Optional DecodeME / full-genome Howard 2019 MDD replication skipped (pass --decodeme-dir to run).")

    print(f"\n[DONE] Runtime: {time.time() - t0:.2f} s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

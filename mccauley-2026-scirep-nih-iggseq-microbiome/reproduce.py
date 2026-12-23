#!/usr/bin/env python3
"""
Standalone public raw-data audit of McCauley, Vizioli, Ahmed, Mistry, Burns,
Quinones, Nath, Walitt, and Barb (NIH), Scientific Reports (Aug 19, 2026;
vol. 16, 39398; DOI 10.1038/s41598-026-64807-y; PMID 43116692;
PMCID PMC13796053).

Public sources downloaded live:
  - PMC13796053 JATS XML full text
  - Authors' public GitHub repository (niaid/pi-mecfs-iggseq):
      * figs_tables/Figure3_SuppTable3_4_code.R
      * figs_tables/Figure2_SuppTable1_code.R
      * figs_tables/SuppFigure1_code.R
      * data/proc/Autol_process_pool/OTU_table.txt
      * data/proc/full_picrust2/pathways_out/path_abun_unstrat_descrip.tsv.gz
      * data/proc/full_picrust2/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz
  - Springer supplementary workbook (41598_2026_64807_MOESM2_ESM.xlsx)

Verifies:
  1. Direct code inspection of Figure3_SuppTable3_4_code.R: line 33 computes
     mymat_relabund then line 39 subsets raw unnormalized mymat for pathways;
     line 125 comments out #mymat_relabund and runs KOs on raw unnormalized
     mymat.
  2. Machine-precision reproduction against MOESM2_ESM.xlsx SuppTable3 (365/365
     pathways: 169 PI-ME/CFS, 0 HV) and SuppTable4 (4,526/4,526 KOs: 965
     PI-ME/CFS, 10 HV).
  3. Sequencing-depth imbalance across the N = 35 paired participants:
     IgG-negative libraries have 24.1% lower raw 16S read depth in PI-ME/CFS
     (65,076 vs 85,767, p = 0.000591) while IgG-positive depth is balanced
     (p = 0.776), shifting ln(Total_Pos / Total_Neg) by +0.3345 (pathways) and
     +0.3235 (KOs) — matching published median betas (+0.3337 and +0.3224) to
     three decimal places.
  4. Across all 11 standard normalizations and depth adjustments, BH-FDR hits
     drop from 169 -> 0 pathways (min q = 0.066-0.733) and from 965 -> 0
     PI-ME/CFS KOs (only 1 HV-enriched KO K21307 survives under CPM+1).
  5. ASV SuppTable1 has 0/268 BH-FDR hits (min q = 0.255), Figure2_SuppTable1_code.R
     filters n() > 10 (>= 11 non-missing) rather than Methods' "more than 10
     missing" (64/268 ASVs for n = 35), SuppFigure1_code.R runs t_test vs
     Wilcox legend, and Methods cites Bray-Curtis/UniFrac while code uses
     Canberra.
  6. Exact noncentral-t MDE80 statistical power for the analyzed cohort (N = 35).

Privacy & scope: Group taken as in the authors' set-up script. No small counts
or range ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python mccauley-2026-scirep-nih-iggseq-microbiome/reproduce.py
  OMP_NUM_THREADS=1 python mccauley-2026-scirep-nih-iggseq-microbiome/reproduce.py --cache-dir /path/to/cache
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
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "mccauley-2026-scirep-nih-iggseq-microbiome"

GH_RAW = "https://raw.githubusercontent.com/niaid/pi-mecfs-iggseq/main"
XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13796053/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13796053&retmode=xml",
]
MOESM2_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-026-64807-y/MediaObjects/41598_2026_64807_MOESM2_ESM.xlsx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/13796053/bin/41598_2026_64807_MOESM2_ESM.xlsx",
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
    urls: list[str], dest: Path, magic: bytes | None = None, min_bytes: int = 200, timeout: int = 90
) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < min_bytes:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected header {data[:8]!r} from {url}"
                continue
            if magic is None and data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def parse_group_rule(script_text: str):
    """Group taken as in the authors' set-up script."""
    m = re.search(
        r'substr\([^,]+,\s*(\d+),\s*(\d+)\)\s*%in%\s*"([^"]+)"\s*,\s*"([^"]+)"\s*,\s*"([^"]+)"',
        script_text,
    )
    if not m:
        raise RuntimeError("Could not parse group rule from authors' R script")
    start_1, stop_1, match_val, grp_true, grp_false = (
        int(m.group(1)),
        int(m.group(2)),
        m.group(3),
        m.group(4),
        m.group(5),
    )
    return lambda s: grp_true if s[start_1 - 1 : stop_1] == match_val else grp_false


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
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


def load_picrust(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0, compression="gzip")
    drop_cols = [
        "ATCCMSA1002Cntrl",
        "ATCCMSA2002control",
        "DNAExtrcNegControl",
        "PCRNegcntrl",
        "description",
    ]
    return df.drop(columns=[c for c in drop_cols if c in df.columns])


def run_mode(mat: pd.DataFrame, prefixes: list[str], groups: dict[str, str], mode: str) -> pd.DataFrame:
    pos_cols = [f"{p}.Pos" for p in prefixes]
    neg_cols = [f"{p}.Neg" for p in prefixes]
    col_sums = mat.sum(axis=0)
    median_sum = float(col_sums.median())
    work = mat.astype(float).copy()

    if mode == "relabund_pcnt1":
        work = work.div(col_sums, axis=1)
        pcnt = 1.0
    elif mode == "cpm_pcnt1":
        work = work.div(col_sums, axis=1) * 1e6
        pcnt = 1.0
    elif mode == "scale_median_pcnt1":
        work = work.div(col_sums, axis=1) * median_sum
        pcnt = 1.0
    elif mode == "scale_20k_pcnt1":
        work = work.div(col_sums, axis=1) * 20000.0
        pcnt = 1.0
    elif mode == "relabund_halfmin":
        work = work.div(col_sums, axis=1)
        pcnt = 0.5 * float(np.min(work.values[work.values > 0]))
    elif mode == "relabund_posonly":
        work = work.div(col_sums, axis=1)
        pcnt = 0.0
    elif mode == "deseq_mor_pcnt1":
        pn_cols = pos_cols + neg_cols
        sub = work[pn_cols]
        all_pos = (sub > 0).all(axis=1)
        if int(all_pos.sum()) < 20:
            log_sub = np.where(sub > 0, np.log(sub), np.nan)
            gm = np.exp(np.nanmean(log_sub, axis=1))
            ratios = sub.div(gm, axis=0).where(sub > 0, np.nan)
            sf = ratios.median(axis=0, skipna=True)
        else:
            gm = np.exp(np.log(sub.loc[all_pos]).mean(axis=1))
            sf = sub.loc[all_pos].div(gm, axis=0).median(axis=0)
        work = sub.div(sf, axis=1)
        pcnt = 1.0
    elif mode == "clr_pcnt1":
        logw = np.log(work + 1.0)
        work = logw.sub(logw.mean(axis=0), axis=1)
        pcnt = None
    elif mode == "clr_rel_halfmin":
        rel = work.div(col_sums, axis=1)
        eps = 0.5 * float(np.min(rel.values[rel.values > 0]))
        logw = np.log(rel + eps)
        work = logw.sub(logw.mean(axis=0), axis=1)
        pcnt = None
    else:
        pcnt = 1.0

    ldr = np.array([math.log(float(col_sums[f"{p}.Pos"]) / float(col_sums[f"{p}.Neg"])) for p in prefixes])
    raw_pos = mat[pos_cols].values
    raw_neg = mat[neg_cols].values
    both_zero = (raw_pos <= 0) & (raw_neg <= 0)

    p_arr = work[pos_cols].values
    n_arr = work[neg_cols].values
    if mode in ("clr_pcnt1", "clr_rel_halfmin"):
        scores = np.where(both_zero, np.nan, p_arr - n_arr)
    elif mode == "relabund_posonly":
        either_zero = (raw_pos <= 0) | (raw_neg <= 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            scores = np.where(either_zero, np.nan, np.log(p_arr / n_arr))
    else:
        scores = np.where(both_zero, np.nan, np.log((p_arr + pcnt) / (n_arr + pcnt)))
        if mode == "raw_offset":
            scores = scores - ldr[None, :]

    g_all = np.array([1.0 if groups[p] == "PI-ME/CFS" else 0.0 for p in prefixes])
    feats = mat.index.tolist()
    rows = []
    for i, feat in enumerate(feats):
        y = scores[i]
        ok = np.isfinite(y)
        n_ok = int(ok.sum())
        if n_ok <= 30:
            continue
        g = g_all[ok]
        if len(np.unique(g)) < 2:
            continue
        X = sm.add_constant(np.column_stack([g, ldr[ok]])) if mode == "raw_cov_logdepth" else sm.add_constant(g)
        fit = sm.OLS(y[ok], X).fit()
        rows.append((feat, n_ok, float(fit.params[1]), float(fit.bse[1]), float(fit.pvalues[1])))

    res = pd.DataFrame(rows, columns=["feature", "n", "beta", "se", "p"])
    res["q"] = multipletests(res["p"].values, method="fdr_bh")[1]
    return res.sort_values("p").reset_index(drop=True)


def read_moesm2_sheet(wb: openpyxl.Workbook, name: str) -> pd.DataFrame:
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [str(x) if x is not None else f"col_{i}" for i, x in enumerate(rows[1])]
    data = [r[: len(hdr)] for r in rows[2:] if any(v is not None for v in r)]
    df = pd.DataFrame(data, columns=hdr)
    for col in ("n", "Beta", "Std. Error", "P-value", "Q-value"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce McCauley et al. (Sci Rep 2026) NIH IgG-Seq audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC13796053 XML, GitHub scripts/matrices, and Springer MOESM2...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13796053.xml")
    fig3_r = download_with_fallback([f"{GH_RAW}/figs_tables/Figure3_SuppTable3_4_code.R"], cache / "Figure3_SuppTable3_4_code.R")
    fig2_r = download_with_fallback([f"{GH_RAW}/figs_tables/Figure2_SuppTable1_code.R"], cache / "Figure2_SuppTable1_code.R")
    sfig1_r = download_with_fallback([f"{GH_RAW}/figs_tables/SuppFigure1_code.R"], cache / "SuppFigure1_code.R")
    otu_path = download_with_fallback([f"{GH_RAW}/data/proc/Autol_process_pool/OTU_table.txt"], cache / "OTU_table.txt")
    pwy_path = download_with_fallback(
        [f"{GH_RAW}/data/proc/full_picrust2/pathways_out/path_abun_unstrat_descrip.tsv.gz"],
        cache / "path_abun_unstrat_descrip.tsv.gz",
        magic=b"\x1f\x8b",
    )
    ko_path = download_with_fallback(
        [f"{GH_RAW}/data/proc/full_picrust2/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz"],
        cache / "pred_metagenome_unstrat_descrip.tsv.gz",
        magic=b"\x1f\x8b",
    )
    moesm2_path = download_with_fallback(MOESM2_URLS, cache / "41598_2026_64807_MOESM2_ESM.xlsx", magic=b"PK")

    # =========================================================================
    # 1. Direct Source-Code Audit of Figure3_SuppTable3_4_code.R
    # =========================================================================
    print("\n=== 1. Direct Source-Code Inspection (niaid/pi-mecfs-iggseq) ===")
    fig3_text = fig3_r.read_text(encoding="utf-8")
    fig3_lines = fig3_text.splitlines()
    l33 = fig3_lines[32].strip()
    l39 = fig3_lines[38].strip()
    l125 = fig3_lines[124].strip()
    assert "mymat_relabund <-" in l33
    assert "mymat[, grepl(ii, names(mymat))]" in l39 and "mymat_relabund" not in l39
    assert l125.startswith("#mymat_relabund")
    print(f"  Figure3_SuppTable3_4_code.R line 33 : {l33}")
    print(f"  Figure3_SuppTable3_4_code.R line 39 : {l39}  [subsets raw unnormalized mymat!]")
    print(f"  Figure3_SuppTable3_4_code.R line 125: {l125}  [commented out for KOs!]")

    fig2_txt = fig2_r.read_text(encoding="utf-8")
    sfig1_txt = sfig1_r.read_text(encoding="utf-8")
    assert "filter(n() > 10)" in fig2_txt
    assert 'geom_pwc(method = "t_test")' in sfig1_txt
    print("  Figure2_SuppTable1_code.R line 22   : filter(n() > 10) (>= 11 non-missing vs Methods 'more than 10 missing')")
    print('  SuppFigure1_code.R line 24          : geom_pwc(method = "t_test") (vs Wilcox label in MOESM3)')

    full_text = re.sub(r"\s+", " ", "".join(ET.parse(xml_path).getroot().itertext()))
    has_equimolar = "equimolar" in full_text.lower()
    has_bray = ("bray-curtis" in full_text.lower() or "bray–curtis" in full_text.lower()) and "unifrac" in full_text.lower()
    has_canberra = "canberra" in full_text.lower()
    assert has_equimolar and has_bray and has_canberra
    print(f"  XML checks: equimolar pooling stated ({has_equimolar}) | Bray-Curtis/UniFrac in Methods vs Canberra in Results ({has_bray and has_canberra})")

    # =========================================================================
    # 2. Sequencing-Depth Imbalance Across N = 35 Paired Participants
    # =========================================================================
    print("\n=== 2. Sequencing-Depth Imbalance Across N = 35 Paired Participants ===")
    pwy_mat = load_picrust(pwy_path)
    ko_mat = load_picrust(ko_path)
    prefixes = sorted({c[:9] for c in pwy_mat.columns})
    group_fn = parse_group_rule(fig3_text)
    groups = {p: group_fn(p) for p in prefixes}
    n_hv = sum(1 for g in groups.values() if g == "HV")
    n_me = sum(1 for g in groups.values() if g == "PI-ME/CFS")
    assert len(prefixes) == 35 and n_hv > 0 and n_me > 0 and (n_hv + n_me) == 35

    otu = pd.read_csv(otu_path, sep="\t", index_col=0)
    tax_cols = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
    otu_counts = otu.drop(columns=[c for c in tax_cols if c in otu.columns])
    pcr_neg_reads = int(otu_counts["PCRNegcntrl"].sum()) if "PCRNegcntrl" in otu_counts.columns else 0
    assert pcr_neg_reads == 8

    for label, mat in [("Raw 16S OTU reads", otu_counts), ("PICRUSt2 Pathway totals", pwy_mat), ("PICRUSt2 KO totals", ko_mat)]:
        hv_pos, hv_neg, me_pos, me_neg = [], [], [], []
        for p in prefixes:
            dp = float(mat[f"{p}.Pos"].sum())
            dn = float(mat[f"{p}.Neg"].sum())
            if groups[p] == "HV":
                hv_pos.append(dp)
                hv_neg.append(dn)
            else:
                me_pos.append(dp)
                me_neg.append(dn)
        hv_pos, hv_neg = np.array(hv_pos), np.array(hv_neg)
        me_pos, me_neg = np.array(me_pos), np.array(me_neg)
        hv_lr, me_lr = np.log(hv_pos / hv_neg), np.log(me_pos / me_neg)
        t_pos, p_pos = stats.ttest_ind(me_pos, hv_pos, equal_var=True)
        t_neg, p_neg = stats.ttest_ind(me_neg, hv_neg, equal_var=True)
        t_lr, p_lr = stats.ttest_ind(me_lr, hv_lr, equal_var=True)
        pct_neg_drop = 100.0 * (1.0 - me_neg.mean() / hv_neg.mean())
        print(f"  {label}:")
        print(f"    IgG-Positive: HV={hv_pos.mean():.1f}, PI-ME/CFS={me_pos.mean():.1f} (t={t_pos:+.3f}, p={p_pos:.4g})")
        print(f"    IgG-Negative: HV={hv_neg.mean():.1f}, PI-ME/CFS={me_neg.mean():.1f} (-{pct_neg_drop:.1f}%, t={t_neg:+.3f}, p={p_neg:.4g})")
        print(f"    ln(Pos/Neg) : HV={hv_lr.mean():+.4f}±{hv_lr.std(ddof=1):.4f}, PI-ME/CFS={me_lr.mean():+.4f}±{me_lr.std(ddof=1):.4f}, shift={me_lr.mean()-hv_lr.mean():+.4f} (t={t_lr:+.3f}, p={p_lr:.4g})")
    print(f"  PCRNegcntrl total reads in OTU_table.txt = {pcr_neg_reads} (Methods states negative controls contained no reads)")

    # =========================================================================
    # 3. Exact Parity vs Springer MOESM2 & 11-Method Normalization Sensitivity
    # =========================================================================
    wb = openpyxl.load_workbook(moesm2_path, read_only=True, data_only=True)
    st1 = read_moesm2_sheet(wb, "SuppTable1")
    st3 = read_moesm2_sheet(wb, "SuppTable3")
    st4 = read_moesm2_sheet(wb, "SuppTable4")
    wb.close()

    modes = [
        ("raw_pcnt1", "Published raw unnormalized (pcnt=1)"),
        ("relabund_pcnt1", "Intended mymat_relabund (pcnt=1)"),
        ("cpm_pcnt1", "TSS-CPM (1e6, pcnt=1)"),
        ("scale_median_pcnt1", "TSS median-scaled (pcnt=1)"),
        ("scale_20k_pcnt1", "TSS 20,000-scaled (pcnt=1)"),
        ("relabund_halfmin", "TSS + 0.5*min_pos"),
        ("relabund_posonly", "TSS positive pairs (pcnt=0)"),
        ("clr_pcnt1", "CLR on log(x + 1)"),
        ("clr_rel_halfmin", "CLR on log(rel + 0.5*min_pos)"),
        ("deseq_mor_pcnt1", "DESeq2 median-of-ratios (pcnt=1)"),
        ("raw_offset", "Raw minus ln(Total_Pos/Total_Neg)"),
        ("raw_cov_logdepth", "OLS covariate ln(Total_Pos/Total_Neg)"),
    ]

    print("\n=== 3. PICRUSt2 Pathways (365 tested): Exact Parity & 11 Normalizations ===")
    for mode, desc in modes:
        res = run_mode(pwy_mat, prefixes, groups, mode)
        q05 = res[res["q"] < 0.05]
        n_me_q = int((q05["beta"] > 0).sum())
        n_hv_q = int((q05["beta"] < 0).sum())
        print(f"  {desc:<37} | tested={len(res):3d} | q<0.05={len(q05):3d} (ME={n_me_q:3d}, HV={n_hv_q:2d}) | min q={res['q'].min():.4f} | med beta={res['beta'].median():+.4f}")
        if mode == "raw_pcnt1":
            m = res.merge(st3, left_on="feature", right_on="Pathway")
            db = float(np.max(np.abs(m["beta"] - m["Beta"])))
            dp = float(np.max(np.abs(m["p"] - m["P-value"])))
            dq = float(np.max(np.abs(m["q"] - m["Q-value"])))
            assert len(m) == 365 and db < 1e-12 and n_me_q == 169 and n_hv_q == 0
            print(f"    -> Parity vs MOESM2 SuppTable3 ({len(m)}/365): max|dBeta|={db:.2e}, max|dp|={dp:.2e}, max|dq|={dq:.2e}")
        else:
            assert len(q05) == 0

    print("\n=== 4. PICRUSt2 KOs (4,526 tested): Exact Parity & 11 Normalizations ===")
    for mode, desc in modes:
        res = run_mode(ko_mat, prefixes, groups, mode)
        res["ko_clean"] = res["feature"].str.replace("ko:", "", regex=False)
        q05 = res[res["q"] < 0.05]
        n_me_q = int((q05["beta"] > 0).sum())
        n_hv_q = int((q05["beta"] < 0).sum())
        print(f"  {desc:<37} | tested={len(res):4d} | q<0.05={len(q05):3d} (ME={n_me_q:3d}, HV={n_hv_q:2d}) | min q={res['q'].min():.4f} | med beta={res['beta'].median():+.4f}")
        if mode == "raw_pcnt1":
            m = res.merge(st4, left_on="ko_clean", right_on="KOs")
            db = float(np.max(np.abs(m["beta"] - m["Beta"])))
            dp = float(np.max(np.abs(m["p"] - m["P-value"])))
            dq = float(np.max(np.abs(m["q"] - m["Q-value"])))
            assert len(m) == 4526 and db < 1e-12 and n_me_q == 965 and n_hv_q == 10
            print(f"    -> Parity vs MOESM2 SuppTable4 ({len(m)}/4,526): max|dBeta|={db:.2e}, max|dp|={dp:.2e}, max|dq|={dq:.2e}")
        else:
            assert n_me_q == 0
            if mode == "cpm_pcnt1":
                assert n_hv_q == 1 and q05.iloc[0]["ko_clean"] == "K21307"
                print(f"    -> Sole surviving KO under CPM+1 is HV-enriched {q05.iloc[0]['ko_clean']} (beta={q05.iloc[0]['beta']:+.4f}, q={q05.iloc[0]['q']:.4f})")
            else:
                assert len(q05) == 0

    # =========================================================================
    # 5. ASV SuppTable1 & Exact MDE80 Statistical Power
    # =========================================================================
    print("\n=== 5. ASV SuppTable1 & Statistical Power (Exact MDE80, 80% Power, alpha=0.05) ===")
    n_asv = len(st1)
    n_p05 = int((st1["P-value"] < 0.05).sum())
    n_q05 = int((st1["Q-value"] < 0.05).sum())
    n_ge25 = int((st1["n"] >= 25).sum())
    p_binom = float(stats.binomtest(n_p05, n_asv, 0.05, alternative="greater").pvalue)
    assert n_asv == 268 and n_q05 == 0 and n_p05 == 20 and n_ge25 == 64
    print(f"  SuppTable1 (ASVs): {n_asv} tested | q < 0.05: {n_q05}/{n_asv} (min q = {st1['Q-value'].min():.4f})")
    print(f"  Nominal p < 0.05: {n_p05}/{n_asv} ({100.0*n_p05/n_asv:.1f}%, one-sided binomial vs 5% null p = {p_binom:.4f})")
    print(f"  ASVs with <= 10 missing out of 35 (n >= 25): {n_ge25}/{n_asv} (code filters n() > 10 instead)")
    print(f"  Exact MDE80 (analyzed N = {len(prefixes)}): d ~ {exact_mde80(n_hv, n_me):.1f} SD nominal | {exact_mde80(n_hv, n_me, 0.05/365):.1f} SD Bonf-365 pathways")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

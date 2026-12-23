#!/usr/bin/env python3
"""
Standalone public raw-data audit of Madrid, Balnis, Drake, Tiwari, Patel,
Feustel, Liu, Keles, Xu, Wright, Hernandez, Yucel, Judson, Singer, Alisch &
Jaitovich, JCI Insight (2026; Vol. 11(22):e210824; PMC13826181; PMID 42809362;
DOI 10.1172/jci.insight.210824).

Public data & code downloaded live:
  - JCI Insight supplementary workbooks (sdd2, sdd3, sdd6, sdd7, sdd8, sdval)
  - GitHub analysis scripts (andymadrid/PASC_WGMS_Analysis)
  - GEO GSE270454 series matrix (aggregate cohort counts only; zero raw IDs)
  - UCSC hg38 tracks (genomicSuperDups, centromeres, gap, chromInfo)

Independently recomputes directly from primary public sources:
  1. Bulk metadata & global methylation counts: sdd2 (103 + 94 = 197 vs
     Abstract 203), Figure 3A Colorado N = 45 (matching all 45 GSE270454 WGBS
     samples: 25 healthy + 10 MCI + 10 AD) vs Methods N = 25, and -1.13 pp /
     -1.72 pp global methylation shifts across DRAGEN+EM-seq vs gemBS+WGBS.
  2. Segmental duplication & centromere/telomere enrichment across all bulk
     DMR tables vs same-platform ScaleMethyl scDNAm, plus paralogous cluster
     merging (16 rows <- 14 Albany intervals -> 6 independent clusters).
  3. Programmatic audit of WGMS_Analysis.R (bs.sub PC1/PC2 attachment &
     prepandemic inclusion) and scdnam_analysis_updated.R (fair credit for
     donor-level pseudobulk limma vs hardcoded zero-FDR README note).
  4. Single-cell DNA methylation (n = 3 vs 3) MDE80 power, sdd6/sdd8 FDR
     counts, sdd7 length-matched GO, S. Figure 3 immune cCRE depletion, and
     Figure 5F binomial test against both 50% and lineage sdd6 baselines.

Zero hardcoded results; zero raw participant/sample/GSM IDs, individual
min-max ranges, or < 5 personal subgroup counts printed.

Usage:
  OMP_NUM_THREADS=1 python madrid-2026-jci-insight-pasc-wgms/reproduce.py
  OMP_NUM_THREADS=1 python madrid-2026-jci-insight-pasc-wgms/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import re
import resource
import time
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "madrid-2026-jci-insight-pasc-wgms"

JCI_BASE = "https://df6sxcketz7bb.cloudfront.net/manuscripts/210000/210824"
GH_BASE = "https://raw.githubusercontent.com/andymadrid/PASC_WGMS_Analysis/main"
UCSC_BASE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database"
GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270454/matrix/GSE270454_series_matrix.txt.gz"

DOWNLOAD_SPECS = {
    "jci.insight.210824.sdd2.xlsx": f"{JCI_BASE}/jci.insight.210824.sdd2.xlsx",
    "jci.insight.210824.sdd3.xlsx": f"{JCI_BASE}/jci.insight.210824.sdd3.xlsx",
    "jci.insight.210824.sdd6.xlsx": f"{JCI_BASE}/jci.insight.210824.sdd6.xlsx",
    "jci.insight.210824.sdd7.xlsx": f"{JCI_BASE}/jci.insight.210824.sdd7.xlsx",
    "jci.insight.210824.sdd8.xlsx": f"{JCI_BASE}/jci.insight.210824.sdd8.xlsx",
    "jci.insight.210824.sdval.xlsx": f"{JCI_BASE}/jci.insight.210824.sdval.xlsx",
    "WGMS_Analysis.R": f"{GH_BASE}/R/PASC_COHORT_2/DNAm/WGMS_Analysis.R",
    "scdnam_analysis_updated.R": f"{GH_BASE}/R/PASC_COHORT_2/scdnam_analysis_updated.R",
    "GSE270454_series_matrix.txt.gz": GEO_URL,
    "genomicSuperDups.txt.gz": f"{UCSC_BASE}/genomicSuperDups.txt.gz",
    "centromeres.txt.gz": f"{UCSC_BASE}/centromeres.txt.gz",
    "gap.txt.gz": f"{UCSC_BASE}/gap.txt.gz",
    "chromInfo.txt.gz": f"{UCSC_BASE}/chromInfo.txt.gz",
}


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_file(cache_dir: Path, filename: str, url: str) -> Path:
    dest = cache_dir / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 500:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=128 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to download {filename} from {url}: {last_err}")


def merge_intervals(iv_list: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not iv_list:
        return []
    iv_list = sorted(iv_list)
    merged = [list(iv_list[0])]
    for s, e in iv_list[1:]:
        if s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def interval_overlap_bp(s: int, e: int, merged_ivs: list[tuple[int, int]]) -> int:
    if not merged_ivs or e <= s:
        return 0
    lo, hi = 0, len(merged_ivs) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        if merged_ivs[mid][1] <= s:
            lo = mid + 1
        else:
            hi = mid - 1
    ov = 0
    idx = lo
    while idx < len(merged_ivs) and merged_ivs[idx][0] < e:
        a = max(s, merged_ivs[idx][0])
        b = min(e, merged_ivs[idx][1])
        if b > a:
            ov += b - a
        idx += 1
    return ov


def bh_adjust(pvals: np.ndarray | list[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranks = np.arange(1, n + 1, dtype=float)
    adj = np.minimum.accumulate((p[order] * n / ranks)[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def mde80_two_sample_t(n1: int, n2: int, alpha: float = 0.05) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    s_hi = max(np.sqrt(max(df - 1, 1)) + 15.0, 30.0)
    gx, gw = np.polynomial.legendre.leggauss(200)
    s = 0.5 * s_hi * (gx + 1.0)
    w = 0.5 * s_hi * gw * stats.chi.pdf(s, df)
    ts = tcrit * s / np.sqrt(df)
    scale = np.sqrt((n1 * n2) / (n1 + n2))
    lo, hi = 0.0, 100.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid * scale
        power = float(np.sum(w * (stats.norm.sf(ts - ncp) + stats.norm.cdf(-ts - ncp))))
        if power < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load_hg38_annotations(paths: dict[str, Path]):
    autosomes = {f"chr{i}" for i in range(1, 23)}
    chrom_sizes: dict[str, int] = {}
    with gzip.open(paths["chromInfo.txt.gz"], "rt", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if parts[0] in autosomes:
                chrom_sizes[parts[0]] = int(parts[1])

    sd_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    sd_edges: dict[str, list[tuple[int, int, str, int, int, float]]] = defaultdict(list)
    with gzip.open(paths["genomicSuperDups.txt.gz"], "rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.strip().split("\t")
            c1, s1, e1 = p[1], int(p[2]), int(p[3])
            c2, s2, e2 = p[7], int(p[8]), int(p[9])
            fm = float(p[26])
            if c1 in autosomes:
                sd_raw[c1].append((s1, e1))
                sd_edges[c1].append((s1, e1, c2, s2, e2, fm))
    sd_merged = {c: merge_intervals(v) for c, v in sd_raw.items()}

    gap_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    telo_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(paths["gap.txt.gz"], "rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.strip().split("\t")
            c, s, e, gtype = p[1], int(p[2]), int(p[3]), p[7]
            if c in autosomes:
                gap_raw[c].append((s, e))
                if gtype == "telomere":
                    telo_raw[c].append((s, e))
    gap_merged = {c: merge_intervals(v) for c, v in gap_raw.items()}

    cen_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(paths["centromeres.txt.gz"], "rt", encoding="utf-8") as fh:
        for line in fh:
            p = line.strip().split("\t")
            c, s, e = p[1], int(p[2]), int(p[3])
            if c in autosomes:
                cen_raw[c].append((s, e))
    cen_bounds = {c: (min(x[0] for x in v), max(x[1] for x in v)) for c, v in cen_raw.items()}

    ct5_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for c, clen in chrom_sizes.items():
        ct5_raw[c].append((0, min(5_000_000, clen)))
        ct5_raw[c].append((max(0, clen - 5_000_000), clen))
        for ts, te in telo_raw.get(c, []):
            ct5_raw[c].append((max(0, ts - 5_000_000), min(clen, te + 5_000_000)))
        if c in cen_bounds:
            cs, ce = cen_bounds[c]
            ct5_raw[c].append((max(0, cs - 5_000_000), min(clen, ce + 5_000_000)))
    ct5_merged = {c: merge_intervals(v) for c, v in ct5_raw.items()}

    tot_auto = sum(chrom_sizes.values())
    tot_gap = sum(sum(e - s for s, e in gap_merged.get(c, [])) for c in autosomes)
    tot_sd = sum(sum(e - s for s, e in sd_merged.get(c, [])) for c in autosomes)
    tot_ct5 = sum(sum(e - s for s, e in ct5_merged.get(c, [])) for c in autosomes)
    sd_nongap = 0
    for c in autosomes:
        for s, e in sd_merged.get(c, []):
            sd_nongap += (e - s) - interval_overlap_bp(s, e, gap_merged.get(c, []))

    bg = {
        "tot_auto_bp": tot_auto,
        "tot_nongap_bp": tot_auto - tot_gap,
        "sd_frac_total": tot_sd / tot_auto,
        "sd_frac_nongap": sd_nongap / (tot_auto - tot_gap),
        "ct5_frac_total": tot_ct5 / tot_auto,
    }
    return autosomes, sd_merged, sd_edges, ct5_merged, bg


def read_sdd3_sheet(wb, name: str) -> pd.DataFrame:
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = list(rows[2])
    data = [r for r in rows[3:] if r and r[0] is not None and str(r[0]).startswith("chr")]
    return pd.DataFrame(data, columns=hdr)


def annotate_regions(df: pd.DataFrame, chr_col: str, s_col: str, e_col: str, sd_merged, ct5_merged) -> dict:
    n = len(df)
    ov_sd_any = ov_sd_50 = ov_ct5_any = ov_either = 0
    sd_bp_sum = tot_bp_sum = 0
    for _, r in df.iterrows():
        c = str(r[chr_col])
        s, e = int(r[s_col]), int(r[e_col])
        w = max(1, e - s)
        sbp = interval_overlap_bp(s, e, sd_merged.get(c, []))
        cbp = interval_overlap_bp(s, e, ct5_merged.get(c, []))
        tot_bp_sum += w
        sd_bp_sum += sbp
        if sbp > 0:
            ov_sd_any += 1
        if sbp / w >= 0.5:
            ov_sd_50 += 1
        if cbp > 0:
            ov_ct5_any += 1
        if sbp > 0 or cbp > 0:
            ov_either += 1
    return {
        "n": n,
        "sd_any": ov_sd_any,
        "sd_any_pct": 100.0 * ov_sd_any / n if n else np.nan,
        "sd_ge50": ov_sd_50,
        "sd_ge50_pct": 100.0 * ov_sd_50 / n if n else np.nan,
        "sd_bp_pct": 100.0 * sd_bp_sum / tot_bp_sum if tot_bp_sum else np.nan,
        "ct5_any": ov_ct5_any,
        "ct5_any_pct": 100.0 * ov_ct5_any / n if n else np.nan,
        "sd_or_ct5": ov_either,
        "sd_or_ct5_pct": 100.0 * ov_either / n if n else np.nan,
    }


def find_paralog_clusters(df_in: pd.DataFrame, chr_col: str, s_col: str, e_col: str, sd_edges):
    rows = df_in.reset_index(drop=True)
    n = len(rows)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i in range(n):
        c1, s1, e1 = str(rows.loc[i, chr_col]), int(rows.loc[i, s_col]), int(rows.loc[i, e_col])
        p_ivs = [(c2, a2, b2) for a1, b1, c2, a2, b2, _ in sd_edges.get(c1, []) if s1 < b1 and e1 > a1]
        for j in range(i + 1, n):
            c2_j, s2_j, e2_j = str(rows.loc[j, chr_col]), int(rows.loc[j, s_col]), int(rows.loc[j, e_col])
            matched = False
            if c1 == c2_j and s2_j < e1 + 50_000 and e2_j > s1 - 50_000:
                union(i, j)
                matched = True
            if not matched:
                for pc, ps, pe in p_ivs:
                    if pc == c2_j and s2_j < pe + 50_000 and e2_j > ps - 50_000:
                        union(i, j)
                        matched = True
                        break
            if not matched:
                p_ivs_j = [(c2, a2, b2) for a1, b1, c2, a2, b2, _ in sd_edges.get(c2_j, []) if s2_j < b1 and e2_j > a1]
                for pc1, ps1, pe1 in p_ivs:
                    for pc2, ps2, pe2 in p_ivs_j:
                        if pc1 == pc2 and ps1 < pe2 and pe1 > ps2:
                            union(i, j)
                            matched = True
                            break
                    if matched:
                        break
    clusters: dict[int, list[int]] = defaultdict(list)
    for i in range(n):
        clusters[find(i)].append(i)
    return list(clusters.values())


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Madrid et al. (2026) JCI Insight WGMS/scDNAm")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Madrid et al. (JCI Insight 2026, PMC13826181) — Bulk WGMS & scDNAm Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    paths = {fn: fetch_file(args.cache_dir, fn, url) for fn, url in DOWNLOAD_SPECS.items()}

    # 1. Sample counts, global methylation (Figure 3A & 6A), and GSE270454 aggregate metadata
    print("\n[1] SAMPLE COUNTS, GLOBAL METHYLATION & GSE270454 COLORADO METADATA")
    wb2 = openpyxl.load_workbook(paths["jci.insight.210824.sdd2.xlsx"], read_only=True, data_only=True)
    pasc_counts = {}
    for sh in wb2.sheetnames:
        rows = [r for r in wb2[sh].iter_rows(values_only=True) if any(x is not None for x in r)]
        # Header rows occupy first 2 lines; count participant rows
        n_rows = sum(1 for r in rows[2:] if r[0] is not None)
        pasc_counts[sh] = n_rows
    wb2.close()
    tot_pasc = sum(pasc_counts.values())
    print(f"  sdd2.xlsx cohort rows: {pasc_counts} | Total = {tot_pasc} (vs Abstract 203; diff = {203 - tot_pasc})")

    wbv = openpyxl.load_workbook(paths["jci.insight.210824.sdval.xlsx"], read_only=True, data_only=True)
    r3a = list(wbv["Figure 3A"].iter_rows(values_only=True))
    df3a = pd.DataFrame([r for r in r3a[1:] if r and r[0] is not None], columns=r3a[0])
    df3a["Mean Methylation"] = pd.to_numeric(df3a["Mean Methylation"])
    print("  Figure 3A global methylation (mean +/- SD; median [IQR]; zero individual min-max):")
    pasc2_vals = df3a[df3a["Group"] == "PASC 2"]["Mean Methylation"].to_numpy()
    for grp, gdf in df3a.groupby("Group", sort=False):
        vals = gdf["Mean Methylation"].to_numpy()
        q25, q50, q75 = np.quantile(vals, [0.25, 0.50, 0.75])
        extra = ""
        if grp != "PASC 2":
            _, p_mw = stats.mannwhitneyu(pasc2_vals, vals, alternative="two-sided")
            extra = f" | delta vs PASC 2 = {vals.mean() - pasc2_vals.mean():+.3f} pp (MW p = {p_mw:.2e})"
        print(f"    {str(grp):10s}: N = {len(vals):2d}, mean = {vals.mean():.3f}% +/- {vals.std(ddof=1):.3f}%, median = {q50:.3f}% [IQR {q25:.3f}-{q75:.3f}%]{extra}")

    r6a = list(wbv["Figure 6A"].iter_rows(values_only=True))
    df6a = pd.DataFrame([r for r in r6a[1:] if r and r[0] is not None], columns=r6a[0])
    df6a["meansCols"] = pd.to_numeric(df6a["meansCols"])
    g6_vals = {}
    for grp, gdf in df6a.groupby("Group", sort=False):
        vals = gdf["meansCols"].to_numpy()
        g6_vals[str(grp)] = vals
        print(f"  Figure 6A {str(grp):10s}: N = {len(vals):2d}, mean = {vals.mean():.3f}% +/- {vals.std(ddof=1):.3f}%")
    if len(g6_vals) == 2:
        k1, k2 = list(g6_vals.keys())
        _, p6 = stats.mannwhitneyu(g6_vals[k1], g6_vals[k2], alternative="two-sided")
        print(f"  Figure 6A MW p ({k1} vs {k2}) = {p6:.4f}")

    # GSE270454 aggregate WGBS composition (no raw IDs, no age min-max)
    titles, strats, char_rows = [], [], []
    with gzip.open(paths["GSE270454_series_matrix.txt.gz"], "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_library_strategy\t"):
                strats = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_rows.append([x.strip('"') for x in line.strip().split("\t")[1:]])
    wgbs_idx = [i for i, s in enumerate(strats) if s == "Bisulfite-Seq"]
    grp_counts = Counter()
    ages, sexes = [], []
    for i in wgbs_idx:
        t = titles[i]
        if "MCI patient" in t:
            grp_counts["MCI"] += 1
        elif "AD patient" in t:
            grp_counts["AD"] += 1
        elif "middle-aged/older adult" in t:
            grp_counts["Healthy_middle_aged"] += 1
        elif "older adult" in t:
            grp_counts["Healthy_older"] += 1
        else:
            grp_counts["Other"] += 1
        for cr in char_rows:
            v = cr[i]
            if v.lower().startswith("age:"):
                ages.append(float(v.split(":")[1].strip()))
            elif v.lower().startswith("sex:"):
                sexes.append(v.split(":")[1].strip().lower())
    n_cu = grp_counts["Healthy_middle_aged"] + grp_counts["Healthy_older"]
    print(
        f"  GSE270454 WGBS total N = {len(wgbs_idx)} (Healthy CU = {n_cu} [{grp_counts['Healthy_middle_aged']} mid + {grp_counts['Healthy_older']} older], "
        f"MCI = {grp_counts['MCI']}, AD = {grp_counts['AD']}; vs Methods N = 25, diff = {len(wgbs_idx) - 25})"
    )
    print(f"  GSE270454 WGBS aggregate demographics: mean age = {np.mean(ages):.2f} +/- {np.std(ages, ddof=1):.2f} yr, sex = {dict(Counter(sexes))}")

    # 2. Segmental duplication & centromere/telomere enrichment
    print("\n[2] UCSC HG38 SEGMENTAL DUPLICATION & PARALOGOUS CLUSTER AUDIT")
    autosomes, sd_merged, sd_edges, ct5_merged, bg = load_hg38_annotations(paths)
    bg_sd = bg["sd_frac_total"]
    bg_ct5 = bg["ct5_frac_total"]
    print(
        f"  hg38 autosomal background: SegDup = {100.0 * bg_sd:.3f}% total ({100.0 * bg['sd_frac_nongap']:.3f}% non-gap) | "
        f"<=5 Mb cen/telo = {100.0 * bg_ct5:.3f}%"
    )

    wb3 = openpyxl.load_workbook(paths["jci.insight.210824.sdd3.xlsx"], read_only=True, data_only=True)
    df_alb = read_sdd3_sheet(wb3, "PASC 2 vs Alb Ctrls")
    df_co = read_sdd3_sheet(wb3, "PASC 2 vs CO Ctrls")
    df_is = read_sdd3_sheet(wb3, "PASC 2 vs IS Ctrls")
    df_ov = read_sdd3_sheet(wb3, "Overlapping all")
    df_pppf = read_sdd3_sheet(wb3, "PASC 2 vs PPPF")
    wb3.close()

    alb_27 = df_alb[df_alb["overlap original 39"].astype(str).str.upper() == "YES"].copy()
    pppf_5 = df_pppf[df_pppf[df_pppf.columns[-1]].astype(str).str.upper() == "YES"].copy()

    wb6 = openpyxl.load_workbook(paths["jci.insight.210824.sdd6.xlsx"], read_only=True, data_only=True)
    sc_dfs: dict[str, pd.DataFrame] = {}
    for sh in wb6.sheetnames:
        rows = list(wb6[sh].iter_rows(values_only=True))
        sc_dfs[sh] = pd.DataFrame([r for r in rows[1:] if r and r[0] is not None], columns=list(rows[0]))
    wb6.close()

    region_sets = [
        ("Headline 16 conserved (Overlapping all)", df_ov, "chr", "intersection_start", "intersection_end", None),
        ("Albany 27 replicated (overlap orig 39)", alb_27, "chr", "start", "end", "beta"),
        ("PPPF 5 overlapping 16 DMRs", pppf_5, "chr", "start", "end", "beta"),
        ("PASC-2 vs PPPF (all q<0.05)", df_pppf, "chr", "start", "end", "beta"),
        ("PASC-2 vs Albany (all q<0.05)", df_alb, "chr", "start", "end", "beta"),
        ("PASC-2 vs Colorado (all q<0.05)", df_co, "chr", "start", "end", "beta"),
        ("PASC-2 vs Israeli (all q<0.05)", df_is, "chr", "start", "end", "beta"),
    ]
    for sh, sdf in sc_dfs.items():
        sdf_auto = sdf[sdf["chrom"].isin(autosomes)]
        region_sets.append((f"scDNAm {sh} (autosomal, same-platform)", sdf_auto, "chrom", "start", "end", "delta_beta"))

    for label, dfr, cc, sc, ec, bcol in region_sets:
        res = annotate_regions(dfr, cc, sc, ec, sd_merged, ct5_merged)
        enr = (res["sd_any"] / res["n"]) / bg_sd if res["n"] else np.nan
        p_sd = stats.binomtest(res["sd_any"], res["n"], bg_sd, alternative="greater").pvalue
        dir_txt = ""
        if bcol and bcol in dfr.columns:
            bv = pd.to_numeric(dfr[bcol], errors="coerce")
            pct_pos = 100.0 * (bv > 0).mean()
            dir_txt = f" | >0={pct_pos:5.1f}%"
        print(
            f"  {label:40s} N={res['n']:4d} | SD={res['sd_any']:4d} ({res['sd_any_pct']:5.1f}%, {enr:5.2f}x, p={p_sd:.2e}) | "
            f"SD_bp={res['sd_bp_pct']:5.1f}% | CT5={res['ct5_any_pct']:4.1f}% | SD|CT5={res['sd_or_ct5_pct']:5.1f}%{dir_txt}"
        )

    n_uniq_alb = df_ov["Alb_coords"].nunique()
    dup_alb = {k: v for k, v in Counter(df_ov["Alb_coords"]).items() if v > 1}
    ov_clusters = find_paralog_clusters(df_ov, "chr", "intersection_start", "intersection_end", sd_edges)
    max_ids = []
    for _, r in df_ov.iterrows():
        c, s, e = str(r["chr"]), int(r["intersection_start"]), int(r["intersection_end"])
        fms = [fm for a1, b1, _, _, _, fm in sd_edges.get(c, []) if s < b1 and e > a1]
        max_ids.append(max(fms) if fms else np.nan)
    print(
        f"  Headline 16 structure: {len(df_ov)} intersected rows from {n_uniq_alb} unique Albany intervals "
        f"(2 split intervals: {dup_alb}) -> merge into {len(ov_clusters)} independent paralogous clusters "
        f"(max SD sequence identity {100.0 * np.nanmin(max_ids):.1f}%-{100.0 * np.nanmax(max_ids):.1f}%)"
    )
    for ci, cl in enumerate(sorted(ov_clusters, key=lambda x: -len(x)), 1):
        syms = [f"{df_ov.iloc[idx]['chr']}({df_ov.iloc[idx]['SYMBOL']})" for idx in cl]
        print(f"    Cluster {ci} (size {len(cl)}): {', '.join(syms)}")

    # 3. GitHub R script audit
    print("\n[3] PUBLIC GITHUB R SCRIPT AUDIT (andymadrid/PASC_WGMS_Analysis)")
    wgms_lines = paths["WGMS_Analysis.R"].read_text(encoding="utf-8", errors="ignore").splitlines()
    l_sub_pre = [i + 1 for i, l in enumerate(wgms_lines) if "bs.sub <- bs[,-c(prepandemic)]" in l]
    l_pc_att = [i + 1 for i, l in enumerate(wgms_lines) if "pData(bs.sub) <- cbind(pData(bs.sub), pc2)" in l]
    l_pc_bs = [i + 1 for i, l in enumerate(wgms_lines) if "pData(bs) <- cbind(pData(bs), pc2)" in l]
    l_dmr_pc = [i + 1 for i, l in enumerate(wgms_lines) if "dmrseq(" in l and '"PC1"' in l]
    l_grp_all = [i + 1 for i, l in enumerate(wgms_lines) if 'group[!grepl("PASC", group)]' in l]
    print(f"  WGMS_Analysis.R: bs.sub drop prepandemic L{l_sub_pre}; PC1..10 attached to bs.sub L{l_pc_att} (to bs: {l_pc_bs})")
    print(f"  WGMS_Analysis.R: dmrseq(..., PC1/PC2) calls L{l_dmr_pc} after overwriting bs.sub from bs; Control recode L{l_grp_all}")

    sc_lines = paths["scdnam_analysis_updated.R"].read_text(encoding="utf-8", errors="ignore").splitlines()
    l_none = [i + 1 for i, l in enumerate(sc_lines) if "none, in any cell type or subset" in l]
    l_limma = [i + 1 for i, l in enumerate(sc_lines) if "donor (3 vs 3), limma" in l]
    print(f"  scdnam_analysis_updated.R: donor-level pseudobulk limma L{l_limma} (fair credit); hardcoded 'none, in any cell type or subset' L{l_none}")

    # 4. Single-cell DNA methylation (n = 3 vs 3) audit
    print("\n[4] scDNAm (n = 3 vs 3) POWER, FDR, GO, cCRE & FIGURE 5F BACKGROUND AUDIT")
    mde_05 = mde80_two_sample_t(3, 3, alpha=0.05)
    mde_bonf = mde80_two_sample_t(3, 3, alpha=0.05 / 1239)
    print(f"  Power (n = 3 vs 3, df = 4, two-sample t): MDE80(alpha=0.05) = {mde_05:.3f} SD | MDE80(Bonf 1,239) = {mde_bonf:.3f} SD")

    sc_summary = {}
    tot_sc_regions = tot_sc_fdr = 0
    for sh, sdf in sc_dfs.items():
        n = len(sdf)
        fcol = [c for c in sdf.columns if "fdr" in str(c).lower() or "adj" in str(c).lower()][0]
        dcol = [c for c in sdf.columns if "delta" in str(c).lower()][0]
        fvals = pd.to_numeric(sdf[fcol], errors="coerce")
        dvals = pd.to_numeric(sdf[dcol], errors="coerce")
        n_fdr = int((fvals < 0.05).sum())
        n_hyp = int((dvals > 0).sum())
        tot_sc_regions += n
        tot_sc_fdr += n_fdr
        sc_summary[sh] = {"n": n, "frac_hyper": n_hyp / n, "min_fdr": float(fvals.min()), "n_fdr": n_fdr}
        print(f"  sdd6 {sh:12s}: N={n:4d}, hyper={n_hyp:4d} ({100.0 * n_hyp / n:5.2f}%), min_FDR={fvals.min():.4f}, FDR<0.05={n_fdr}")
    print(f"  sdd6 Total across 6 lineages: {tot_sc_fdr} / {tot_sc_regions} pass FDR < 0.05")

    wb8 = openpyxl.load_workbook(paths["jci.insight.210824.sdd8.xlsx"], read_only=True, data_only=True)
    tot_sub = tot_sub_fdr = 0
    for sh in wb8.sheetnames:
        rows = list(wb8[sh].iter_rows(values_only=True))
        df8 = pd.DataFrame([r for r in rows[1:] if r and r[0] is not None], columns=list(rows[0]))
        fcol = [c for c in df8.columns if "fdr" in str(c).lower() or "adj" in str(c).lower()][0]
        fvals = pd.to_numeric(df8[fcol], errors="coerce")
        tot_sub += len(df8)
        tot_sub_fdr += int((fvals < 0.05).sum())
        print(f"  sdd8 {sh:16s}: N={len(df8):4d}, min_FDR={fvals.min():.4f}, FDR<0.05={int((fvals < 0.05).sum())}")
    wb8.close()
    print(f"  sdd8 Total across 5 subsets: {tot_sub_fdr} / {tot_sub} pass FDR < 0.05")

    # Bulk-to-scDNAm overlap (16 headline rows vs sdd6)
    ov_sc_tot = 0
    for sh, sdf in sc_dfs.items():
        hits = 0
        for _, r16 in df_ov.iterrows():
            c, s, e = str(r16["chr"]), int(r16["intersection_start"]), int(r16["intersection_end"])
            if ((sdf["chrom"] == c) & (sdf["start"] <= e) & (sdf["end"] >= s)).any():
                hits += 1
        ov_sc_tot += hits
    print(f"  Bulk 16 headline DMRs overlapping ANY sdd6 candidate DMR across 6 lineages: {ov_sc_tot} / {16 * len(sc_dfs)}")

    # sdd7 Surviving Length Bias GO
    wb7 = openpyxl.load_workbook(paths["jci.insight.210824.sdd7.xlsx"], read_only=True, data_only=True)
    r7 = [r for r in wb7["Surviving Length Bias"].iter_rows(values_only=True) if any(x is not None for x in r)]
    wb7.close()
    df7 = pd.DataFrame(r7[1:], columns=r7[0])
    efdr = pd.to_numeric(df7["emp_fdr_length_matched"], errors="coerce")
    print(
        f"  sdd7 Surviving Length Bias GO: {len(df7)} rows listed (emp_fdr < 0.20) | "
        f"emp_fdr < 0.05 = {int((efdr < 0.05).sum())} | min emp_fdr = {efdr.min():.4f} | cell types = {dict(Counter(df7['cell_type']))}"
    )

    # S. Figure 3 immune cCRE enrichment
    rsf3 = [r for r in wbv["S. Figure 3"].iter_rows(values_only=True) if any(x is not None for x in r)]
    df_sf3 = pd.DataFrame(rsf3[1:], columns=rsf3[0])
    print("  S. Figure 3 immune cCRE enrichment (PASC candidate DMRs vs positive controls):")
    for _, r in df_sf3.iterrows():
        print(
            f"    {str(r['Set']):30s} | {str(r['Cell Type']):11s}: "
            f"OR = {float(r['odds ratio']):6.3f}, Fisher p = {float(r['fisher p']):.2e}, emp p = {float(r['empirical p']):.4f}"
        )

    # Figure 5F exact binomial audit
    r5f = list(wbv["Figure 5F"].iter_rows(values_only=True))
    wbv.close()
    df5f = pd.DataFrame([r for r in r5f[1:] if r and r[0] is not None], columns=r5f[0])
    p50 = []
    pbg_2s = []
    pbg_1s = []
    bg_vec = []
    obs_vec = []
    for _, r in df5f.iterrows():
        ct = str(r["Cell Type"])
        nt, kh = int(r["n regions tested"]), int(r["n regions hypermethylated"])
        bg_f = sc_summary[ct]["frac_hyper"]
        bg_vec.append(bg_f)
        obs_vec.append(kh / nt)
        p50.append(stats.binomtest(kh, nt, 0.50, alternative="two-sided").pvalue)
        pbg_2s.append(stats.binomtest(kh, nt, bg_f, alternative="two-sided").pvalue)
        pbg_1s.append(stats.binomtest(kh, nt, bg_f, alternative="greater").pvalue)
    bh50 = bh_adjust(p50)
    bhbg = bh_adjust(pbg_2s)
    r_bg, p_r_bg = stats.pearsonr(obs_vec, bg_vec)
    rho_bg, p_rho_bg = stats.spearmanr(obs_vec, bg_vec)
    print(f"\n  Figure 5F cross-lineage correlation with sdd6 genome-wide hypermethylation: r = {r_bg:.4f} (p = {p_r_bg:.4f}), Spearman rho = {rho_bg:.4f} (p = {p_rho_bg:.4f})")
    for i, r in df5f.iterrows():
        ct = str(r["Cell Type"])
        nt, kh = int(r["n regions tested"]), int(r["n regions hypermethylated"])
        print(
            f"    {ct:12s}: {kh:2d}/{nt:2d} ({100.0 * kh / nt:5.1f}%) | pub_p={float(r['p']):.5f} | "
            f"vs50 raw={p50[i]:.5f} BH={bh50[i]:.5f} | sdd6_bg={100.0 * bg_vec[i]:5.2f}% | "
            f"vs_bg 2s={pbg_2s[i]:.4f} (1s={pbg_1s[i]:.4f}, BH={bhbg[i]:.4f})"
        )
    p_6cl = stats.binomtest(6, 6, 0.50, alternative="two-sided").pvalue
    print(f"  6-cluster independence bound (hypothetical 6/6 vs 50%): raw p = {p_6cl:.5f}, 6-lineage BH = {min(1.0, p_6cl * 6):.4f}")

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

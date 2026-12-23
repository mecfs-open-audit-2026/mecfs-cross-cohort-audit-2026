#!/usr/bin/env python3
"""
Standalone public XML audit of Azimi, Elremaly, Elbakry, Franco, Godbout, and
Moreau, International Journal of Molecular Sciences (Aug 8, 2025; vol. 26,
issue 16, 7670; DOI 10.3390/ijms26167670; PMID 40868993; PMCID PMC12386925).

Public source downloaded live:
  - PMC12386925 JATS XML full text (Methods and Tables 1-6; N = 304)

Verifies directly from the live PMC XML:
  1. Severe sex imbalance contradicting Methods Section 4.2's statement that
     healthy controls were frequency-matched on sex: 86.0% female among pooled
     patients (215/250; FM 80.9%, ME 83.8%, ME + FM 90.4%) versus 46.3% among
     healthy controls (25/54; Fisher OR = 7.13, p = 2.64e-9; 4x2 chi2 = 44.35,
     p = 1.27e-9).
  2. Inverted Benjamini-Hochberg (BH) calculation across all 102 correlation
     cells in Tables 2-6: printed p(adj) matches the unadjusted two-tailed
     Student-t p-value (55 of 60 cells = 91.7% in Tables 2, 3, 5, and 6, median
     error 0.0051; Table 4 matches unadjusted two-tailed p at smaller effective
     degrees of freedom corresponding to sample sizes 6, 11, and 8, median error
     0.0035-0.0061), while printed p(raw) matches p(adj) x (rank / m) within
     each column (85 of 102 = 83.3% within 0.01, r = 0.944; exact 0.0000 median
     error and r > 0.9999 in Tables 5 and 6; 22 of 24 and r = 0.991 in Table 3).
     Consequently, 60 of 102 cells print p(raw) below the exact two-tailed p,
     13 of 102 print p(raw) below even the one-tailed p, and 5 cells print
     p(adj) < p(raw).
  3. True BH 5% false-discovery rate (FDR): 13 of 23 (56.5%) claimed significant
     cells flip to null per table at printed header sample sizes (23 -> 10),
     16 of 23 (69.6%) flip per table using Table 4's effective DPEMQ sample
     sizes (0 of 6 in Table 4; 1 of 5 in Table 2), and 18 of 23 (78.3%) flip
     globally across all 102 tests (23 -> 5).
  4. Direct Table 2 vs Table 4 sign flip on ME + FM DPEMQ total (r = +0.36 vs
     r = -0.36) and Table 2 vs Table 3 discrepancies on identical variables.

Privacy & scope: Summary-table audit only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python azimi-2025-ijms-fgf21-mecfs-fm/reproduce.py
  OMP_NUM_THREADS=1 python azimi-2025-ijms-fgf21-mecfs-fm/reproduce.py --cache-dir /path/to/cache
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
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "azimi-2025-ijms-fgf21-mecfs-fm"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12386925&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12386925/fullTextXML",
]


def peak_memory_mib() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000 or data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"Unexpected response from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def text_of(el) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse_cell(cell_text: str):
    t = cell_text.replace("\u2212", "-").replace("\u2013", "-")
    if "n/a" in t.lower():
        return None
    m_r = re.search(r"r\s*=\s*([+-]?\d+(?:\.\d+)?)", t)
    m_raw = re.search(r"p\s*\(raw\)\s*=\s*([+-]?\d+(?:\.\d+)?)", t)
    m_adj = re.search(r"p\s*\(adj\)\s*=\s*([+-]?\d+(?:\.\d+)?)", t)
    if not (m_r and m_raw and m_adj):
        return None
    stars = "*" * t.count("*")
    return {
        "r": float(m_r.group(1)),
        "p_raw_printed": float(m_raw.group(1)),
        "p_adj_printed": float(m_adj.group(1)),
        "claimed_sig": ("*" in stars) or (float(m_adj.group(1)) < 0.05),
    }


def exact_p_from_r(r: float, df: int):
    if df <= 0 or abs(r) >= 1.0:
        return np.nan, np.nan
    t_val = abs(r) * math.sqrt(df / (1.0 - r * r))
    return float(2.0 * stats.t.sf(t_val, df=df)), float(stats.t.sf(t_val, df=df))


def mde80_corr(n: int) -> float:
    return math.tanh((stats.norm.ppf(0.975) + stats.norm.ppf(0.80)) / math.sqrt(max(n - 3, 1)))


def parse_table1_sex(tw1):
    rows = [[text_of(c) for c in list(tr)] for tr in tw1.findall(".//table//tr")]
    n_row = [r for r in rows if r and r[0].strip().lower() == "n"]
    fm_row = [r for r in rows if r and "female/male" in r[0].lower()]
    if not (n_row and fm_row):
        raise RuntimeError("Could not parse Table 1 sex counts from PMC12386925 XML")
    groups = [c.strip() for c in rows[0][1:5]]
    out = {}
    for i, g in enumerate(groups):
        n_val = int(re.match(r"(\d+)", n_row[0][i + 1]).group(1))
        m_fm = re.match(r"(\d+)\s*/\s*(\d+)", fm_row[0][i + 1])
        out[g] = {"n": n_val, "F": int(m_fm.group(1)), "M": int(m_fm.group(2))}
    return out


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit of Azimi, Moreau et al. (2025, IJMS) FGF-21 correlations.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    xml_path = download_with_fallback(XML_URLS, cache_dir / "PMC12386925.xml")
    root = ET.parse(xml_path).getroot()
    doi = root.findtext(".//article-meta/article-id[@pub-id-type='doi']", "")
    pmid = root.findtext(".//article-meta/article-id[@pub-id-type='pmid']", "")
    tables = root.findall(".//table-wrap")

    print("=== Azimi, Moreau et al. (2025, IJMS) FGF-21 Audit ===")
    print(f"Paper: PMC12386925 | PMID {pmid} | DOI {doi}")
    print("No small counts or range ends are printed.\n")

    # 1. Table 1 sex confounding
    t1 = parse_table1_sex(tables[0])
    total_n = sum(v["n"] for v in t1.values())
    sex_4x2 = np.array([[t1[g]["F"], t1[g]["M"]] for g in ["FM", "ME", "ME + FM", "HC"]])
    chi2_4, p_chi2_4, _, _ = stats.chi2_contingency(sex_4x2)
    pat_f = sum(t1[g]["F"] for g in ["FM", "ME", "ME + FM"])
    pat_m = sum(t1[g]["M"] for g in ["FM", "ME", "ME + FM"])
    pat_n = pat_f + pat_m
    hc_f, hc_m, hc_n = t1["HC"]["F"], t1["HC"]["M"], t1["HC"]["n"]
    or_pat, p_pat_fisher = stats.fisher_exact([[pat_f, pat_m], [hc_f, hc_m]])

    print(f"1. Cohort & Sex Confounding (Table 1, N = {total_n})")
    for g in ["FM", "ME", "ME + FM", "HC"]:
        v = t1[g]
        extra = ""
        if g != "HC":
            or_g, p_g = stats.fisher_exact([[v["F"], v["M"]], [hc_f, hc_m]])
            extra = f" | vs HC OR = {or_g:.2f}, Fisher p = {p_g:.2e}"
        print(f"   {g}: n = {v['n']} ({v['F']} female, {v['M']} male; {100.0 * v['F'] / v['n']:.1f}% female){extra}")
    print(f"   4x2 sex chi2 = {chi2_4:.2f}, p = {p_chi2_4:.2e}")
    print(f"   Pooled patients ({pat_f}/{pat_n} = {100.0 * pat_f / pat_n:.1f}% F) vs HC ({hc_f}/{hc_n} = {100.0 * hc_f / hc_n:.1f}% F): Fisher OR = {or_pat:.2f}, p = {p_pat_fisher:.2e}\n")

    # 2. Extract every correlation cell from Tables 2-6
    records = []
    for t_idx in range(1, 6):
        tw = tables[t_idx]
        t_label = text_of(tw.find("label"))
        rows = tw.findall(".//table//tr")
        header = [text_of(c) for c in list(rows[0])]
        col_meta = []
        for h in header[1:]:
            m_n = re.search(r"n\s*=\s*(\d+)", h)
            n_val = int(m_n.group(1)) if m_n else None
            g_name = re.sub(r"\(n\s*=\s*\d+\).*", "", h).strip()
            col_meta.append((g_name, n_val))

        for tr in rows[1:]:
            cells = [text_of(c) for c in list(tr)]
            if len(cells) < 2:
                continue
            var_name = cells[0]
            for c_idx, cell_txt in enumerate(cells[1:]):
                parsed = parse_cell(cell_txt)
                if parsed is None:
                    continue
                g_name, n_val = col_meta[c_idx]
                r = parsed["r"]
                p_raw = parsed["p_raw_printed"]
                p_adj = parsed["p_adj_printed"]
                p2, p1 = exact_p_from_r(r, n_val - 2)
                r_hi = min(abs(r) + 0.005, 0.9999)
                r_lo = max(abs(r) - 0.005, 0.0)
                p2_min, p1_min = exact_p_from_r(r_hi, n_val - 2)
                p2_max, _ = exact_p_from_r(r_lo, n_val - 2)
                tol_adj = 0.015 if p_adj >= 0.1 else 0.006
                adj_matches_2tail = (p2_min - tol_adj <= p_adj <= p2_max + tol_adj) or abs(p_adj - p2) <= 0.015
                records.append(
                    {
                        "table": t_label,
                        "group": g_name,
                        "n": n_val,
                        "variable": var_name,
                        "r": r,
                        "p_raw_printed": p_raw,
                        "p_adj_printed": p_adj,
                        "claimed_sig": parsed["claimed_sig"],
                        "exact_p_2tail": p2,
                        "exact_p_1tail": p1,
                        "abs_err_padj_2tail": abs(p_adj - p2),
                        "adj_matches_2tail": adj_matches_2tail,
                        "raw_below_2tail": p_raw < (p2_min - 0.005),
                        "raw_below_1tail": p_raw < (p1_min - 0.005),
                        "adj_lt_raw": p_adj < p_raw,
                    }
                )

    df = pd.DataFrame(records)
    for tbl, g in df.groupby("table"):
        df.loc[g.index, "bh_q_table"] = multipletests(g["exact_p_2tail"], method="fdr_bh")[1]
    for (tbl, grp), g in df.groupby(["table", "group"]):
        df.loc[g.index, "bh_q_col"] = multipletests(g["exact_p_2tail"], method="fdr_bh")[1]
    df["bh_q_global"] = multipletests(df["exact_p_2tail"], method="fdr_bh")[1]

    # 3. Effective df+2 fit for Table 4 DPEMQ rows
    t4 = df[df["table"] == "Table 4"]
    t4_neff = {}
    t4_neff_err = {}
    for grp, g in t4.groupby("group"):
        best_n, best_med = None, 1e9
        for nc in range(4, 25):
            med = float(np.median([abs(exact_p_from_r(r, nc - 2)[0] - pa) for r, pa in zip(g["r"], g["p_adj_printed"])]))
            if med < best_med:
                best_med, best_n = med, nc
        t4_neff[grp] = int(best_n)
        t4_neff_err[grp] = (round(best_med, 4), round(float(g["abs_err_padj_2tail"].median()), 4))

    # Recompute Table 4 & Table 2 true BH at effective DPEMQ sample sizes
    t4_p2_eff = [exact_p_from_r(row["r"], t4_neff[row["group"]] - 2)[0] for _, row in t4.iterrows()]
    t4_bh_eff = multipletests(t4_p2_eff, method="fdr_bh")[1]
    t2 = df[df["table"] == "Table 2"]
    t2_p2_eff = [
        exact_p_from_r(row["r"], t4_neff[row["group"]] - 2)[0] if "DPEMQ" in row["variable"] else row["exact_p_2tail"]
        for _, row in t2.iterrows()
    ]
    t2_bh_eff = multipletests(t2_p2_eff, method="fdr_bh")[1]

    # 4. Inverted-BH forensic test: p(raw) ~= p(adj) * (rank / m) within each (table, group) column
    inv_parts = []
    for (tbl, grp), g in df.groupby(["table", "group"], sort=False):
        gs = g.copy().sort_values(["p_adj_printed", "p_raw_printed"]).reset_index(drop=True)
        m_c = len(gs)
        gs["pred_praw"] = gs["p_adj_printed"] * (np.arange(1, m_c + 1) / m_c)
        gs["err"] = np.abs(gs["p_raw_printed"] - gs["pred_praw"])
        inv_parts.append(gs)
    inv_df = pd.concat(inv_parts, ignore_index=True)
    r_inv_all = stats.pearsonr(inv_df["p_raw_printed"], inv_df["pred_praw"])[0]

    non_t4 = df[df["table"] != "Table 4"]
    print(f"2. Inverted Benjamini-Hochberg Forensic Check (Tables 2-6, {len(df)} cells)")
    print(
        f"   Printed p(adj) matches unadjusted 2-tail p in Tables 2,3,5,6: "
        f"{int(non_t4['adj_matches_2tail'].sum())}/{len(non_t4)} ({100.0 * non_t4['adj_matches_2tail'].mean():.1f}%), "
        f"median abs error = {non_t4['abs_err_padj_2tail'].median():.4f}"
    )
    print("   Table 4 DPEMQ effective sample sizes (df + 2) matching printed p(adj) as unadjusted 2-tail p:")
    for grp in ["FM", "ME", "ME + FM"]:
        e_fit, e_hdr = t4_neff_err[grp]
        print(f"     {grp}: effective df+2 = {t4_neff[grp]} (median err {e_fit:.4f} vs {e_hdr:.4f} at header)")
    print(
        f"   Inverted-BH formula p(raw) = p(adj) * (rank / m) within column: "
        f"{int((inv_df['err'] <= 0.011).sum())}/{len(inv_df)} ({100.0 * (inv_df['err'] <= 0.011).mean():.1f}%) within 0.01, "
        f"median err = {inv_df['err'].median():.4f}, r = {r_inv_all:.5f}"
    )
    for tbl, g in inv_df.groupby("table", sort=False):
        rv = stats.pearsonr(g["p_raw_printed"], g["pred_praw"])[0]
        print(f"     {tbl}: {int((g['err'] <= 0.011).sum())}/{len(g)} within 0.01, median err = {g['err'].median():.4f}, r = {rv:.5f}")
    print(
        f"   Mathematical anomalies: {int(df['raw_below_2tail'].sum())}/{len(df)} have p(raw) below exact 2-tail p; "
        f"{int(df['raw_below_1tail'].sum())}/{len(df)} below exact 1-tail p; "
        f"{int(df['adj_lt_raw'].sum())}/{len(df)} literally have p(adj) < p(raw)\n"
    )

    # 5. True BH-FDR impact per table and globally
    total_claimed = int(df["claimed_sig"].sum())
    total_bh_tbl = int((df["bh_q_table"] < 0.05).sum())
    total_bh_eff = (
        int((t2_bh_eff < 0.05).sum())
        + int((df.loc[df["table"] == "Table 3", "bh_q_table"] < 0.05).sum())
        + int((t4_bh_eff < 0.05).sum())
        + int((df.loc[df["table"] == "Table 5", "bh_q_table"] < 0.05).sum())
        + int((df.loc[df["table"] == "Table 6", "bh_q_table"] < 0.05).sum())
    )
    total_bh_glob = int((df["bh_q_global"] < 0.05).sum())
    print("3. True Benjamini-Hochberg 5% FDR Re-Evaluation")
    for tbl, g in df.groupby("table", sort=False):
        cl = int(g["claimed_sig"].sum())
        bt = int((g["bh_q_table"] < 0.05).sum())
        bg = int((g["bh_q_global"] < 0.05).sum())
        extra = ""
        if tbl == "Table 2":
            extra = f" | effective DPEMQ n: {int((t2_bh_eff < 0.05).sum())}"
        elif tbl == "Table 4":
            extra = f" | effective DPEMQ n: {int((t4_bh_eff < 0.05).sum())}"
        print(f"   {tbl} ({len(g)} cells): claimed = {cl} | true BH per-table = {bt} ({cl - bt} flip){extra} | global BH = {bg}")
    print(
        f"   TOTAL ({len(df)} cells): claimed = {total_claimed} | true BH per-table = {total_bh_tbl} "
        f"({total_claimed - total_bh_tbl}/{total_claimed} = {100.0 * (total_claimed - total_bh_tbl) / total_claimed:.1f}% flip) | "
        f"effective DPEMQ n = {total_bh_eff} ({total_claimed - total_bh_eff}/{total_claimed} = {100.0 * (total_claimed - total_bh_eff) / total_claimed:.1f}% flip) | "
        f"global BH = {total_bh_glob} ({total_claimed - total_bh_glob}/{total_claimed} = {100.0 * (total_claimed - total_bh_glob) / total_claimed:.1f}% flip)\n"
    )

    # 6. Surviving larger-n correlations & internal Table 2 vs 4 / Table 2 vs 3 contradictions
    t2_mefm_dp = df[(df["table"] == "Table 2") & (df["group"] == "ME + FM") & (df["variable"].str.contains("DPEMQ"))].iloc[0]
    t4_mefm_dp = df[(df["table"] == "Table 4") & (df["group"] == "ME + FM") & (df["variable"].str.contains("DPEMQ total"))].iloc[0]
    t2_fm_pem = df[(df["table"] == "Table 2") & (df["group"] == "FM") & (df["variable"].str.contains("PEM"))].iloc[0]
    t3_fm_pem = df[(df["table"] == "Table 3") & (df["group"] == "FM") & (df["variable"].str.endswith("vs. PEM"))].iloc[0]
    print("4. Internal Table Contradictions & Surviving Larger-n Correlations")
    print(f"   ME + FM DPEMQ total sign flip: Table 2 prints r = {t2_mefm_dp['r']:+.2f} vs Table 4 prints r = {t4_mefm_dp['r']:+.2f} (both p_adj = {t2_mefm_dp['p_adj_printed']})")
    print(f"   FM DSQ PEM mismatch (same r = {t2_fm_pem['r']:.2f}): Table 2 p_adj = {t2_fm_pem['p_adj_printed']} vs Table 3 p_adj = {t3_fm_pem['p_adj_printed']}")
    for _, row in df[(df["table"].isin(["Table 5", "Table 6"])) & (df["bh_q_table"] < 0.05)].iterrows():
        print(f"   Survives per-table 5% BH: {row['table']} {row['group']} (n = {row['n']}) {row['variable']}: r = {row['r']:+.2f}, exact p = {row['exact_p_2tail']:.4f}, q_table = {row['bh_q_table']:.4f}")

    print(
        f"\nPower (two-sided 80% power for Pearson |r|): n = 8 -> {mde80_corr(8):.2f}, "
        f"n = 10 -> {mde80_corr(10):.2f}, n = 17 -> {mde80_corr(17):.2f}, n = 62 -> {mde80_corr(62):.2f}"
    )
    print(f"Runtime: {time.perf_counter() - t0:.1f} s | Peak memory: {peak_memory_mib():.1f} MiB")


if __name__ == "__main__":
    main()

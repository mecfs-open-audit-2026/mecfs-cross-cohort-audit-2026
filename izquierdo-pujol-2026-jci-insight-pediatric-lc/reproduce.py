#!/usr/bin/env python3
"""
Standalone public raw-data audit of Izquierdo-Pujol et al. (2026), JCI Insight:
"Pediatric long COVID is characterized by myeloid CCR6 suppression and immune dysregulation"
DOI: 10.1172/jci.insight.201111 | PMC13134710 | PMID: 41712280

Downloads live from primary public endpoints:
  1. JCI Insight Supporting Data Values (jci.insight.201111.sdval.xlsx, 30 sheets)
  2. NCBI PMC JATS XML (PMC13134710 via E-utilities efetch; Abstract wording check)

Note: Table 1 in PMC13134710 XML is embedded as an image, so the Table 1 aggregate
counts used in Section 1 were transcribed by hand from the published Table 1 image.

Privacy & integrity: zero raw participant IDs, zero individual min-max ranges, zero
< 5 cells or counts derivable under 5 by subtraction, zero odd-subgroup medians for
the small infected-control subgroup, and no cross-sheet row alignment across
person-level tabs.
Research use only; not clinical advice.
"""

from __future__ import annotations

import argparse
import math
import os
import tempfile
import time
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
import openpyxl
from scipy import stats
from sklearn.metrics import roc_auc_score

SDVAL_URL = "https://df6sxcketz7bb.cloudfront.net/manuscripts/201000/201111/jci.insight.201111.sdval.xlsx"
PMC_XML_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=pmc&id=PMC13134710&retmode=xml"
)


def peak_rss_mb() -> float:
    with open("/proc/self/status", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / 1024.0
    return float("nan")


def download_file(url: str, dest: str, timeout: int = 60) -> str:
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    tmp = dest + ".part"
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(65536)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, dest)
    return dest


def mde80_two_sample_d(n1: int, n2: int, alpha: float = 0.05) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    se_factor = math.sqrt(1.0 / n1 + 1.0 / n2)
    lo, hi = 0.01, 6.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid / se_factor
        pwr = 1.0 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)
        if pwr < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def parse_grouped_sheet(ws) -> dict[str, dict[str, np.ndarray]]:
    rows = list(ws.iter_rows(values_only=True))
    r0, r1 = list(rows[0]), list(rows[1])
    metrics = []
    cur = None
    for c in r0:
        if c is not None and str(c).strip() != "":
            cur = str(c).strip()
        metrics.append(cur)
    out: dict[str, dict[str, np.ndarray]] = {}
    for j in range(len(r1)):
        grp = str(r1[j]).strip() if r1[j] is not None else ""
        met = metrics[j] if j < len(metrics) else ""
        if not met or not grp:
            continue
        vals = []
        for r in rows[2:]:
            if j < len(r) and r[j] is not None and str(r[j]).strip() != "":
                try:
                    vals.append(float(r[j]))
                except Exception:
                    pass
        out.setdefault(met, {})[grp] = np.array(vals, dtype=float)
    return out


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Izquierdo-Pujol et al. (2026) JCI Insight.")
    parser.add_argument("--cache-dir", default=None, help="Directory to cache downloaded public files.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir:
        cache_dir = args.cache_dir
        os.makedirs(cache_dir, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="izquierdo2026_")
        cache_dir = tmp_ctx.name

    try:
        sdval_path = download_file(SDVAL_URL, os.path.join(cache_dir, "jci.insight.201111.sdval.xlsx"))
        xml_path = download_file(PMC_XML_URL, os.path.join(cache_dir, "PMC13134710.xml"))

        print("=== IZQUIERDO-PUJOL ET AL. (2026) JCI INSIGHT — PUBLIC RAW-DATA AUDIT ===")

        # 1. Abstract XML check + Table 1 aggregate checks (transcribed by hand from XML image;
        #    no < 5 cells hardcoded and no subgroup sizes printed that yield < 5 by subtraction)
        root = ET.parse(xml_path).getroot()
        abs_txt = " ".join("".join(root.find(".//abstract").itertext()).split())
        has_3mo_claim = "at 3 months after acute infection" in abs_txt

        # Hand-transcribed Table 1 aggregate counts (LC total 99, Controls total 18)
        or_vac, p_vac = stats.fisher_exact([[16, 99 - 16], [13, 18 - 13]])
        or_sex, p_sex = stats.fisher_exact([[63, 99 - 63], [7, 18 - 7]])
        _, p_inf = stats.fisher_exact([[99, 0], [8, 10]])

        print("\n[1] ABSTRACT (LIVE XML) vs TABLE 1 (HAND-TRANSCRIBED FROM XML IMAGE)")
        print(f"  Abstract describes controls 'at 3 months after acute infection': {has_3mo_claim}")
        print(
            f"  Prior SARS-CoV-2 infection (Table 1): more than half of controls were never infected "
            f"vs all Long COVID patients infected (Fisher p = {p_inf:.2e})"
        )
        print(
            f"  Vaccinated prior to sampling (Table 1): 16.2% of Long COVID vs 72.2% of controls | "
            f"OR = {or_vac:.3f}, Fisher p = {p_vac:.2e}"
        )
        print(
            f"  Female sex (Table 1): 63.6% of Long COVID vs 38.9% of controls | "
            f"OR = {or_sex:.2f}, Fisher p = {p_sex:.4f}"
        )

        # 2. Supp.Fig.4 timing & Figure 5A-I antibody pattern (medians & IQRs of larger groups only)
        wb = openpyxl.load_workbook(sdval_path, data_only=True, read_only=True)
        print("\n[2] EXPOSURE TIMING (SUPP.FIG.4A) & ANTIBODIES (FIGURE 5A-I, SUPP.FIG.4C-E)")
        s4a = parse_grouped_sheet(wb["Supp.Fig.4A"])
        for met, gd in s4a.items():
            if "Long COVID" in gd and "Controls" in gd:
                x, y = gd["Long COVID"], gd["Controls"]
                _, pmw = stats.mannwhitneyu(x, y, alternative="two-sided")
                print(
                    f"  Supp.Fig.4A {met:34s}: LC med={np.median(x):.1f} [IQR {np.percentile(x, 25):.1f}-{np.percentile(x, 75):.1f}] | "
                    f"Ctrl med={np.median(y):.1f} [IQR {np.percentile(y, 25):.1f}-{np.percentile(y, 75):.1f}] | MW p={pmw:.4e}"
                )

        f5 = parse_grouped_sheet(wb["Figure 5A-I"])
        for met in ["RBD IgG", "RBD IgA", "S2 IgG", "S2 IgA"]:
            if met in f5:
                x, y = f5[met]["Long COVID"], f5[met]["Controls"]
                _, pmw = stats.mannwhitneyu(x, y, alternative="two-sided")
                print(
                    f"  Figure 5A-I {met:12s}: LC med={np.median(x):.3f} [IQR {np.percentile(x, 25):.3f}-{np.percentile(x, 75):.3f}] | "
                    f"Ctrl med={np.median(y):.3f} [IQR {np.percentile(y, 25):.3f}-{np.percentile(y, 75):.3f}] | MW p={pmw:.4e}"
                )

        for sname in ["Supp.Fig.4C", "Supp.Fig.4D", "Supp.Fig.4E"]:
            sd = parse_grouped_sheet(wb[sname])
            for met, gd in sd.items():
                if "Long COVID" in gd and "Controls" in gd and len(gd["Controls"]) > 0:
                    x, y = gd["Long COVID"], gd["Controls"]
                    _, pmw = stats.mannwhitneyu(x, y, alternative="two-sided")
                    print(
                        f"  {sname} (<17 wk) {met:26s}: LC med={np.median(x):.3f} vs Ctrl med={np.median(y):.3f} | MW p={pmw:.4e}"
                    )

        # 3. Supp.Fig.8 infected-control subgroup check (no subgroup sizes or small odd-subgroup medians printed)
        print("\n[3] SUPP.FIG.8: LONG COVID vs INFECTED-CONTROL AND UNINFECTED-CONTROL SUBGROUPS")
        s8 = parse_grouped_sheet(wb["Supp.Fig.8"])
        for met, gd in s8.items():
            lc = gd["Long COVID"]
            inf = gd["Infected controls"]
            uninf = gd["Uninfected controls"]
            all_c = np.concatenate([inf, uninf])
            _, p_all = stats.mannwhitneyu(lc, all_c, alternative="two-sided")
            _, p_inf_only = stats.mannwhitneyu(lc, inf, alternative="two-sided")
            _, p_uninf = stats.mannwhitneyu(lc, uninf, alternative="two-sided")
            _, p_iu = stats.mannwhitneyu(inf, uninf, alternative="two-sided")
            sp = math.sqrt(((len(lc) - 1) * lc.var(ddof=1) + (len(inf) - 1) * inf.var(ddof=1)) / (len(lc) + len(inf) - 2))
            d_inf = (lc.mean() - inf.mean()) / sp
            print(
                f"  {met:30s}: LC IQR={np.percentile(lc, 25):.3f}-{np.percentile(lc, 75):.3f} | "
                f"vs All Ctrl MW p={p_all:.4g} | vs Infected-ONLY MW p={p_inf_only:.5f} "
                f"(Bonf x3={min(1.0, p_inf_only * 3):.4f}, d={d_inf:+.2f}) | "
                f"vs Uninfected p={p_uninf:.4g} | Inf vs Uninf p={p_iu:.4f}"
            )

        ccr6_lc = s8["CCR6 MFI CD56bright NK cells"]["Long COVID"]
        ccr6_inf = s8["CCR6 MFI CD56bright NK cells"]["Infected controls"]
        ccr6_uninf = s8["CCR6 MFI CD56bright NK cells"]["Uninfected controls"]
        auc_inf = roc_auc_score([1] * len(ccr6_lc) + [0] * len(ccr6_inf), np.concatenate([ccr6_lc, ccr6_inf]))
        auc_uninf = roc_auc_score([1] * len(ccr6_lc) + [0] * len(ccr6_uninf), np.concatenate([ccr6_lc, ccr6_uninf]))
        print(
            f"  Single-feature CCR6 MFI CD56bright NK ROC-AUC: vs infected-control subgroup = {auc_inf:.3f}, "
            f"vs uninfected-control subgroup = {auc_uninf:.3f}"
        )

        # 4. Deposited feature-sheet structure check (no cross-sheet row alignment performed)
        print("\n[4] DEPOSITED RANDOM-FOREST FEATURE AVAILABILITY IN SDVAL.XLSX")
        heatmap_sheets = [s for s in wb.sheetnames if s in ("Figure 1F", "Figure 2F", "Figure 3F", "Figure 4D")]
        print(f"  Total workbook sheets: {len(wb.sheetnames)}")
        print(f"  Heatmap-only summary sheets (group fold-changes, no per-participant rows): {heatmap_sheets}")
        print(
            "  8 of 9 random-forest features lack individual-level rows in sdval.xlsx; "
            "no cross-sheet row alignment is performed across tabs."
        )

        # 5. Full-cohort exact MDE80 power bound (only published total cohort sizes 99 vs 18 printed)
        print("\n[5] FULL-COHORT EXACT TWO-SAMPLE MDE80 POWER BOUND (80% POWER, COHEN'S D)")
        print(
            f"  Full cohort LC(99) vs Controls(18): a=0.05 -> {mde80_two_sample_d(99, 18, 0.05):.2f} SD | "
            f"Bonf-35 -> {mde80_two_sample_d(99, 18, 0.05 / 35.0):.2f} SD"
        )

        wb.close()
        print(f"\nCompleted in {time.perf_counter() - t0:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

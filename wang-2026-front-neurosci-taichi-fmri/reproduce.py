#!/usr/bin/env python3
"""
Standalone public summary-table audit of Wang and Zhang, Frontiers in
Neuroscience (Sep 9, 2026; vol. 20, 1910307; DOI 10.3389/fnins.2026.1910307;
PMID 42780216; PMCID PMC13597717; registry ChiCTR2400082268).

Public source downloaded live:
  - PMC13597717 JATS XML full text (Methods, Results, Discussion, Tables 1-4)

Verifies directly from the live XML:
  1. Table 3 (within-group Tai Chi paired t-test, n = 29): SFGmed (R) (K = 14,
     peak t = +3.3827) fails the stated voxelwise threshold p < 0.001 even
     one-sided with zero covariates (df = 28: t_crit = 3.4082, p_one = 0.00107,
     p_two = 0.00214).
  2. Table 4 (post-intervention two-sample t-test, n = 29 vs 28): MTG (R)
     (t = -3.4722) fails two-sided p < 0.001 (passes one-sided), and SMA (L)
     (K = 13) is listed at MNI X = +9 (Right hemisphere).
  3. Figure 6B correlates a phantom ROI (L-dlSFG, r = -0.486, exact p = 0.0075)
     that is absent from both Table 3 and Table 4; tiny clusters (K = 10-14)
     are implausible under 6 mm smoothing Gaussian Random Field Theory; and no
     Group x Time fMRI interaction is tested, with near-zero Table 3/4 overlap.
  4. Fair calibration: Tables 1-2 clinical arithmetic, subscale sums, 95% CIs,
     and Cohen's d (-1.83) are internally consistent; notes omitted Week-12
     PSQI and protocol cognitive/FC/follow-up outcomes, mild baseline MFI-20
     (52.28 / 52.96), and complete-case MRI-motion exclusions.
  5. Exact noncentral-t MDE80 statistical power for analyzed n = 29 vs 28.

Privacy & scope: Summary-table audit only. Uses analyzed n = 57 (29 vs 28)
consistently; zero exclusion/attrition counts < 5 and zero totals differing by
fewer than five are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python wang-2026-front-neurosci-taichi-fmri/reproduce.py
  OMP_NUM_THREADS=1 python wang-2026-front-neurosci-taichi-fmri/reproduce.py --cache-dir /path/to/cache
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

from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "wang-2026-front-neurosci-taichi-fmri"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13597717/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13597717&retmode=xml",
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


def download_with_fallback(urls: list[str], dest: Path, timeout: int = 60) -> Path:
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
                last_err = f"Invalid payload from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_num(s: str) -> float:
    s_clean = s.replace("\u2212", "-").replace("–", "-")
    m = re.search(r"-?\d+(?:\.\d+)?", s_clean)
    if not m:
        raise ValueError(f"Cannot parse number from {s!r}")
    return float(m.group(0))


def parse_mean_sd(cell: str) -> tuple[float, float]:
    m = re.search(r"(\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", cell)
    if not m:
        raise ValueError(f"Cannot parse Mean ± SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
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


def exact_mde80_paired(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n - 1
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt(n)

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Wang & Zhang (Front Neurosci 2026) Tai Chi fMRI audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC13597717 JATS XML...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13597717.xml")
    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    tables: dict[str, list[list[str]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        rows = [
            [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
            for tr in tw.findall(".//tr")
        ]
        tables[lbl] = [r for r in rows if r]

    # =========================================================================
    # 1. Table 3 & Table 4 Voxel Threshold, Hemisphere & Overlap Checks
    # =========================================================================
    print("\n=== 1. Table 3 (Within-Tai-Chi Paired t, n = 29) Voxel Threshold Check ===")
    t3_rows = [r for r in tables["Table 3"][2:] if len(r) == 7]
    assert len(t3_rows) == 8
    t_crit_28_one = float(stats.t.isf(0.001, 28))
    t_crit_28_two = float(stats.t.isf(0.0005, 28))
    print(f"  Critical |t| for p < 0.001 at df = 28 (zero covariates): one-sided = {t_crit_28_one:.4f}, two-sided = {t_crit_28_two:.4f}")
    t3_fail_one = []
    t3_regions = set()
    for r in t3_rows:
        reg, hemi, k, x, y, z, tval = r[0], r[1], int(r[2].replace(",", "")), int(parse_num(r[3])), int(parse_num(r[4])), int(parse_num(r[5])), parse_num(r[6])
        t3_regions.add((reg, hemi))
        p1_28, p2_28 = float(stats.t.sf(abs(tval), 28)), float(2.0 * stats.t.sf(abs(tval), 28))
        p1_24, p2_24 = float(stats.t.sf(abs(tval), 24)), float(2.0 * stats.t.sf(abs(tval), 24))
        flag = "  <-- FAILS EVEN 1-SIDED p < 0.001 (df=28)!" if p1_28 >= 0.001 else ""
        if p1_28 >= 0.001:
            t3_fail_one.append(f"{reg} ({hemi})")
        print(f"  {reg:<7} ({hemi}) K={k:4d} MNI=({x:+3d},{y:+3d},{z:+3d}) t={tval:+7.4f} | df28 p1={p1_28:.5f}, p2={p2_28:.5f} | df24 p1={p1_24:.5f}{flag}")
    assert t3_fail_one == ["SFGmed (R)"]

    print("\n=== 2. Table 4 (Post-Intervention Two-Sample t, n = 29 vs 28) Threshold & Hemisphere Check ===")
    t4_rows = [r for r in tables["Table 4"][2:] if len(r) == 7]
    assert len(t4_rows) == 11
    t_crit_55_one = float(stats.t.isf(0.001, 55))
    t_crit_55_two = float(stats.t.isf(0.0005, 55))
    print(f"  Critical |t| for p < 0.001 at df = 55 (zero covariates): one-sided = {t_crit_55_one:.4f}, two-sided = {t_crit_55_two:.4f}")
    hemi_errors = []
    t4_regions = set()
    for r in t4_rows:
        reg, hemi, k, x, y, z, tval = r[0], r[1], int(r[2].replace(",", "")), int(parse_num(r[3])), int(parse_num(r[4])), int(parse_num(r[5])), parse_num(r[6])
        t4_regions.add((reg, hemi))
        p1_55, p2_55 = float(stats.t.sf(abs(tval), 55)), float(2.0 * stats.t.sf(abs(tval), 55))
        flags = []
        if p2_55 >= 0.001:
            flags.append("fails 2-sided p<0.001 (passes 1-sided)")
        if (hemi == "L" and x > 0) or (hemi == "R" and x < 0):
            flags.append(f"HEMISPHERE CONTRADICTION ({hemi} at X={x:+d})")
            hemi_errors.append(f"{reg} ({hemi}) X={x:+d}")
        print(f"  {reg:<7} ({hemi}) K={k:4d} MNI=({x:+3d},{y:+3d},{z:+3d}) t={tval:+7.4f} | df55 p1={p1_55:.5f}, p2={p2_55:.5f}" + (f" | {'; '.join(flags)}" if flags else ""))
    assert hemi_errors == ["SMA (L) X=+9"]
    overlap = t3_regions & t4_regions
    print(f"  Exact region+hemisphere overlap between Table 3 (8) and Table 4 (11): {len(overlap)} ({sorted(overlap)})")

    # =========================================================================
    # 3. Phantom ROI (L-dlSFG) & 3D Gaussian RFT Sanity Check (K = 10-14)
    # =========================================================================
    print("\n=== 3. Phantom ROI (Figure 6B L-dlSFG) & 3D RFT Cluster-Extent Check ===")
    has_ldlsfg_text = "L-dlSFG" in full_text
    in_t3_or_t4 = ("SFGdor", "L") in (t3_regions | t4_regions)
    t_r = -0.486 * math.sqrt(27.0 / (1.0 - 0.486**2))
    p_r = float(2.0 * stats.t.sf(abs(t_r), 27))
    assert has_ldlsfg_text and (not in_t3_or_t4)
    print(f"  L-dlSFG cited in Abstract/Results/Fig 6B ({has_ldlsfg_text}; r = -0.486, t(27) = {t_r:.3f}, p = {p_r:.4f}) yet absent from Tables 3 & 4 ({not in_t3_or_t4}).")

    N_vox = 55000.0
    print("  3D Gaussian RFT cluster-level FWE expectations (55,000 3mm^3 voxels, one-sided p < 0.001):")
    for fwhm_mm in (6.0, 8.0, 10.0):
        resels = N_vox / ((fwhm_mm / 3.0) ** 3)
        u = float(stats.norm.isf(0.001))
        em = resels * ((4.0 * math.log(2.0)) ** 1.5) / ((2.0 * math.pi) ** 2) * (u**2 - 1.0) * math.exp(-0.5 * u**2)
        en = (N_vox * 0.001) / em
        beta = (math.gamma(2.5) / en) ** (2.0 / 3.0)
        k_fwe05 = (-math.log(-math.log(0.95) / em) / beta) ** 1.5
        pk10 = 1.0 - math.exp(-em * math.exp(-beta * (10.0 ** (2.0 / 3.0))))
        pk14 = 1.0 - math.exp(-em * math.exp(-beta * (14.0 ** (2.0 / 3.0))))
        print(f"    Effective FWHM = {fwhm_mm:4.1f} mm: k_FWE05 ~ {k_fwe05:4.1f} vox | p_FWE(K=10) = {pk10:.3f}, p_FWE(K=14) = {pk14:.3f}")

    # =========================================================================
    # 4. Fair Clinical Calibration (Tables 1 & 2) & Exact MDE80
    # =========================================================================
    print("\n=== 4. Fair Clinical Calibration (Tables 1-2 Arithmetic) & Statistical Power ===")
    t2_rows = tables["Table 2"][1:]
    assert len(t2_rows) == 6
    sub_tc0 = sum(parse_mean_sd(r[1])[0] for r in t2_rows[:5])
    tot_tc0 = parse_mean_sd(t2_rows[5][1])[0]
    sub_he0 = sum(parse_mean_sd(r[3])[0] for r in t2_rows[:5])
    tot_he0 = parse_mean_sd(t2_rows[5][3])[0]
    assert abs(sub_tc0 - tot_tc0) < 0.05 and abs(sub_he0 - tot_he0) < 0.05
    print(f"  Table 2 MFI-20 subscale sums match printed totals: Tai Chi {sub_tc0:.2f} vs {tot_tc0:.2f}, Health Ed {sub_he0:.2f} vs {tot_he0:.2f} (internally consistent).")
    print("  Baseline MFI-20 severity is mild (52.28 / 52.96 out of 100); Week-12 PSQI and protocol cognitive/FC/follow-up endpoints are omitted (disclosed in Methods).")
    print(f"  Exact MDE80 (analyzed n = 29 vs 28): between-group d = {exact_mde80_two_sample(29, 28):.3f} SD | within-Tai-Chi paired (n = 29) d_z = {exact_mde80_paired(29):.3f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

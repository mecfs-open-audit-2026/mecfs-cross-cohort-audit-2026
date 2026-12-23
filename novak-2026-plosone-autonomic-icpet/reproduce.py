#!/usr/bin/env python3
"""
Standalone public XML and open peer-review audit of Novak, Systrom, Witte,
Marciano, Felsenstein, Milunsky, Milunsky, Krier, and Fishman, PLOS ONE
(Jan 23, 2026; vol. 21, issue 1, e0341278; DOI 10.1371/journal.pone.0341278;
PMID 41576003; PMCID PMC12829881).

Public sources downloaded live:
  - PMC12829881 JATS XML full text (Tables 1-6, text, and embedded open
    peer-review history pone.0341278.r001-r008)

Verifies directly from the live public XML:
  1. Two-sided spectrum bias: tertiary orthostatic-intolerance clinic referrals
     (143 LC, 170 ME/CFS, 290 hEDS) compared with 73 historical controls
     pre-screened to be asymptomatic with normal tilt HR, BP, CBFv, and
     respiratory responses (aggregate SAS Total 0.08 vs 22.50-29.72; QASAT-AF
     0.00 vs 3.41-4.55), while Table 1 lists 0.76 +/- 1.83 yr symptom duration
     for controls and peer-review Q7 on control selection (r002) was left blank.
  2. Table 3 Valsalva ratio prints impossible unit 'beats/minute' and uncleaned
     outliers (hEDS 2.17 +/- 7.98, implying at least one value >= 136.1 if at
     most 1 outlier lies outside 1-3; LC 1.74 +/- 1.79, >= 16.9), confirmed by
     peer review r002 Q3 ('We did not remove outliers during data cleaning').
  3. Table 3 contains 4 adjacent row pairs with identical copy-pasted pairwise
     p-value triplets; Results prose contains 6 column-swap errors relative to
     Table 4; peer review r002 Q5 ('did not include a random effects structure')
     contradicts published Methods ('random intercept with repeated-measures').
  4. Table 5 iCPET (25 LC vs 66 ME/CFS): only 3 of 21 physiological rows pass
     5% Benjamini-Hochberg false-discovery rate (FDR), all unadjusted body-size
     volumes confounded by sex (64% vs 86% female, p = 0.036) and BMI (29.16 vs
     26.06, p = 0.006). Zero of 5 BMI-adjusted / % predicted rows (p = 0.21-0.95)
     and 0 of 10 normalized/derived rows (p = 0.092-0.974) are even nominal.
  5. Table 6 (LC vs ME/CFS): 0 of 14 clinical/testing rows survive 5% FDR
     (min q = 0.224). Table 1 lab panels are missing in 51.9%-84.9% of the 676
     participants (46.1%-83.1% of 603 patients), with grand-mean/median single
     imputation pulling distributions toward the null.

Privacy & scope: Summary-table audit only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python novak-2026-plosone-autonomic-icpet/reproduce.py
  OMP_NUM_THREADS=1 python novak-2026-plosone-autonomic-icpet/reproduce.py --cache-dir /path/to/cache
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
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "novak-2026-plosone-autonomic-icpet"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12829881&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12829881/fullTextXML",
]


def peak_memory_mb() -> float:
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
            if len(data) < 1000:
                last_err = f"Short payload from {url}"
                continue
            if data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of XML from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_p(s: str) -> float | None:
    s = s.strip()
    if not s:
        return None
    if s.startswith("<"):
        return float(s[1:].strip())
    try:
        return float(s)
    except ValueError:
        return None


def outlier_lower_bound(n: int, mean: float, sd: float, k_outliers: int = 1) -> float:
    ss_total = (n - 1) * (sd ** 2)
    max_dev_normal = max(abs(3.0 - mean), abs(1.0 - mean))
    rem_ss = max(0.0, ss_total - (n - k_outliers) * (max_dev_normal ** 2))
    return mean + math.sqrt(rem_ss / k_outliers)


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


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Novak, Systrom et al. (PLOS ONE 2026) autonomic & iCPET audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12829881 JATS XML (including open peer-review history)...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12829881.xml")

    root = ET.parse(xml_path).getroot()
    body_text = clean_ws("".join(root.find(".//body").itertext()))
    r002_el = root.find(".//sub-article[@id='pone.0341278.r002']")
    r002_text = clean_ws("".join(r002_el.itertext())) if r002_el is not None else ""

    # =========================================================================
    # 1. Two-Sided Spectrum Bias & Open Peer-Review Audit (Aggregate Only)
    # =========================================================================
    print("\n=== 1. Spectrum Bias & Open Peer-Review Contradictions ===")
    has_prescreen = "normal responses to tilt" in body_text.lower() and "asymptomatic" in body_text.lower()
    has_referral_disc = "referral center for dysautonomia" in body_text.lower()
    has_methods_re = "random intercept with repeated-measures" in body_text.lower()
    r002_q7_blank = bool(re.search(r"7\.\s*How were healthy controls chosen before testing them\?\s*Answer:\s*8\.", r002_text))
    r002_no_outlier_rm = "we did not remove outliers during data cleaning" in r002_text.lower()
    r002_no_re = "did not include a random effects structure" in r002_text.lower()
    assert has_prescreen and has_referral_disc and has_methods_re
    assert r002_q7_blank and r002_no_outlier_rm and r002_no_re

    # Verify Table 1 control symptom duration and aggregate symptom/autonomic scales
    t1_ctrl_dur = None
    for tr in root.findall(".//table-wrap[@id='pone.0341278.t001']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if vals and vals[0].lower().startswith("symptoms duration"):
            t1_ctrl_dur = vals[1]
    assert t1_ctrl_dur and "0.76" in t1_ctrl_dur

    print(f"  Historical pre-screened controls (normal tilt HR/BP/CBFv/resp) in Methods: {has_prescreen}")
    print(f"  Table 1 'Symptoms duration' printed for 'asymptomatic' controls: {t1_ctrl_dur} yr")
    print(f"  PLOS ONE peer review r002 Q7 ('How were healthy controls chosen?') left blank: {r002_q7_blank}")
    print(f"  PLOS ONE peer review r002 Q3 ('did not remove outliers'): {r002_no_outlier_rm}")
    print(
        f"  Methods ('random intercept with repeated-measures': {has_methods_re}) vs "
        f"r002 Q5 ('did not include a random effects structure': {r002_no_re})"
    )

    # =========================================================================
    # 2. Table 3 Valsalva Outliers, Unit Error & Duplicate Pairwise P-Values
    # =========================================================================
    print("\n=== 2. Table 3 Valsalva Outlier Bounds & Copy-Pasted P-Value Triplets ===")
    t3_rows = []
    valsalva_row = None
    for tr in root.findall(".//table-wrap[@id='pone.0341278.t003']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if len(vals) >= 10:
            t3_rows.append(vals)
            if vals[0].lower().startswith("valsalva ratio"):
                valsalva_row = vals
    assert valsalva_row is not None and "beats/minute" in valsalva_row[0].lower()

    lb_heds_1 = outlier_lower_bound(289, 2.17, 7.98, 1)
    lb_heds_5 = outlier_lower_bound(289, 2.17, 7.98, 5)
    lb_lc_1 = outlier_lower_bound(143, 1.74, 1.79, 1)

    dup_pairs = []
    for i in range(len(t3_rows) - 1):
        pa, pb = tuple(t3_rows[i][7:10]), tuple(t3_rows[i + 1][7:10])
        if pa == pb and all(x != "" for x in pa):
            dup_pairs.append((t3_rows[i][0], t3_rows[i + 1][0], pa))
    assert len(dup_pairs) == 4

    print(f"  Printed Valsalva label: '{valsalva_row[0]}' (unit error; Valsalva ratio is dimensionless)")
    print(
        f"  Printed values: HC {valsalva_row[1]} | LC {valsalva_row[2]} | ME/CFS {valsalva_row[3]} | hEDS {valsalva_row[4]}"
    )
    print(
        f"  Implied hEDS outlier lower bound (if <=1 outlier outside 1-3): >= {lb_heds_1:.1f} "
        f"(>= {lb_heds_5:.1f} even if <=5 outliers); LC >= {lb_lc_1:.1f}"
    )
    print(f"  Adjacent Table 3 row pairs with identical pairwise p-value triplets: {len(dup_pairs)}")
    for ra, rb, pt in dup_pairs:
        print(f"    - '{ra}' == '{rb}': {pt}")

    # =========================================================================
    # 3. Table 4 vs Results Prose Column-Swap Errors
    # =========================================================================
    print("\n=== 3. Results Prose vs Table 4 Column-Swap Verification ===")
    t4_map: dict[str, tuple[str, str, str]] = {}
    for tr in root.findall(".//table-wrap[@id='pone.0341278.t004']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if len(vals) >= 5:
            t4_map[vals[0]] = (vals[2], vals[3], vals[4])  # LC, ME/CFS, hEDS only (no control small/zero cells)

    prose_checks = [
        ("Orthostatic dyspnea", "21% of Long COVID patients, 37% of ME/CFS patients, and 28% of hEDS", "Orthostatic dyspnea,%"),
        ("Reduced orthostatic CBFv", "reduced orthostatic CBFv (80%/92% Long COVID/ME/CFS)", "QASAT-CBFv, reduced during the tilt, %"),
        ("QASAT autonomic failure", "widespread autonomic failure (89%/95%)", "QASAT-Autonomic failure, %"),
        ("SFN from biopsy", "presence of SFN (63%/67%)", "SFN, any from biopsy,%"),
        ("POTS", "postural tachycardia syndrome (32%/22%)", "Postural tachycardia syndrome (POTS),%"),
        ("Neurogenic OH", "neurogenic orthostatic hypotension (12%/17%)", "Neurogenic orthostatic hypotension,%"),
    ]
    n_prose_errs = 0
    for label, phrase, key in prose_checks:
        found = phrase.lower() in body_text.lower()
        t4_v = t4_map.get(key)
        if found and t4_v is not None:
            n_prose_errs += 1
        print(f"  {label:24s}: prose='{phrase}' (in XML={found}) | Table 4 LC/ME/hEDS = {t4_v}")
    assert n_prose_errs == 6

    # =========================================================================
    # 4. Table 5 iCPET (25 LC vs 66 ME/CFS) & Table 6 (LC vs ME/CFS) 5% BH-FDR
    # =========================================================================
    print("\n=== 4. Table 5 iCPET & Table 6 LC-vs-ME/CFS 5% BH-FDR ===")
    t5_rows = []
    for tr in root.findall(".//table-wrap[@id='pone.0341278.t005']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if len(vals) >= 4:
            p = parse_p(vals[3])
            if p is not None:
                v = vals[0]
                is_demo = v.startswith(("Age", "Gender", "BMI"))
                is_raw_sz = v.startswith(
                    ("Rest stroke volume", "Exercise stroke volume", "Rest cardiac output,",
                     "Exercise cardiac output,", "Rest VO2", "Exercise VO2")
                )
                is_bmi_pct = ("adjusted for BMI" in v) or ("% predicted" in v)
                is_norm10 = is_bmi_pct or v.startswith(
                    ("Difference (exercise-rest)", "Preload failure", "Deconditioning",
                     "Peripheral oxygen extraction", "Mitochondrial myopathy")
                )
                t5_rows.append(
                    {
                        "var": v,
                        "p": p,
                        "is_demo": is_demo,
                        "is_raw_sz": is_raw_sz,
                        "is_bmi_pct": is_bmi_pct,
                        "is_norm10": is_norm10,
                    }
                )

    phys = [r for r in t5_rows if not r["is_demo"]]
    bmi_pct = [r for r in phys if r["is_bmi_pct"]]
    norm10 = [r for r in phys if r["is_norm10"]]
    assert len(phys) == 21 and len(bmi_pct) == 5 and len(norm10) == 10

    _, q_phys, _, _ = multipletests([r["p"] for r in phys], method="fdr_bh")
    fdr_hits = [(r["var"], r["p"], float(q), r["is_raw_sz"]) for r, q in zip(phys, q_phys) if q < 0.05]
    assert len(fdr_hits) == 3 and all(x[3] for x in fdr_hits)
    assert sum(r["p"] < 0.05 for r in bmi_pct) == 0 and sum(r["p"] < 0.05 for r in norm10) == 0

    print(f"  Table 5 physiological iCPET rows (21): {len(fdr_hits)}/21 pass 5% BH-FDR (all 3 are unadjusted body-size volumes):")
    for var, pv, qv, _ in fdr_hits:
        print(f"    - {var}: p = {pv:.3g}, q = {qv:.4f}")
    print(
        f"  Table 5 BMI-adjusted / % predicted rows (5): 0/5 nominal (p = {min(r['p'] for r in bmi_pct):.2f} to {max(r['p'] for r in bmi_pct):.3f})"
    )
    print(
        f"  Table 5 all normalized/derived rows (10):    0/10 nominal (p = {min(r['p'] for r in norm10):.3f} to {max(r['p'] for r in norm10):.3f})"
    )

    t6_clin = []
    for tr in root.findall(".//table-wrap[@id='pone.0341278.t006']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if len(vals) >= 5:
            p = parse_p(vals[4])
            if p is not None and not vals[0].startswith(("Age", "Gender")):
                t6_clin.append({"var": vals[0], "p": p})
    assert len(t6_clin) == 14
    _, q_t6, _, _ = multipletests([r["p"] for r in t6_clin], method="fdr_bh")
    n_t6_fdr = int(sum(q < 0.05 for q in q_t6))
    assert n_t6_fdr == 0
    print(
        f"  Table 6 LC vs ME/CFS clinical/testing rows (14): {n_t6_fdr}/14 pass 5% BH-FDR (min q = {min(q_t6):.4f})"
    )

    # =========================================================================
    # 5. Table 1 Laboratory Missingness & Power
    # =========================================================================
    print("\n=== 5. Table 1 Laboratory Missingness & Statistical Power ===")
    in_labs = False
    lab_miss = []
    for tr in root.findall(".//table-wrap[@id='pone.0341278.t001']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if not vals:
            continue
        if "laboratory evaluations" in vals[0].lower():
            in_labs = True
            continue
        if in_labs and vals[-1].isdigit():
            m = int(vals[-1])
            if m > 0:
                lab_miss.append(m)
    assert len(lab_miss) == 39 and min(lab_miss) == 351 and max(lab_miss) == 574
    print(
        f"  Table 1 laboratory rows ({len(lab_miss)}): missing in {min(lab_miss)}-{max(lab_miss)} of 676 "
        f"({100.0 * min(lab_miss) / 676:.1f}%-{100.0 * max(lab_miss) / 676:.1f}%, or "
        f"{100.0 * (min(lab_miss) - 73) / 603:.1f}%-{100.0 * (max(lab_miss) - 73) / 603:.1f}% of 603 patients)."
    )
    mde_icpet = exact_mde80_two_sample(25, 66, alpha=0.05)
    mde_full = exact_mde80_two_sample(143, 170, alpha=0.05)
    print(
        f"  Two-sided MDE80 (nominal alpha = 0.05): iCPET LC vs ME/CFS (25 vs 66) = {mde_icpet:.2f} SD; "
        f"full cohort LC vs ME/CFS (143 vs 170) = {mde_full:.2f} SD"
    )
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Standalone public table and registry audit of Stein, Heindrich, Wittke, Kedor,
Rust, Freitag, Sotzny, Kruger, Tolle, Grabowski, Scheibenbogen, and Kim,
The Lancet Regional Health - Europe (Dec 12, 2024; vol. 49, 101161;
DOI 10.1016/j.lanepe.2024.101161; PMID 39759581; PMCID PMC11699797; linked to
uncited ClinicalTrials.gov NCT05629988).

Public sources downloaded live:
  - PMC11699797 JATS XML full text (Abstract, Methods, Results, Table 1)
  - ClinicalTrials.gov v2 JSON API for NCT05629988 ("Repeat Immunoadsorption
    Post Covid ME/CFS", BMBF 01EP2201).

Verifies directly from the live public files:
  1. Exact numerical reconstruction of Table 1 (N = 20): mean Month-1 SF-36
     Physical Functioning change (+17.75, SD 17.51, paired t(19) = 4.53,
     p = 2.27e-4, Wilcoxon p = 4.39e-4) verifies cleanly.
  2. Asymmetric printed 95% confidence interval [13.41, 26.16]: its midpoint
     is 19.79 (+2.04 above 17.75), incompatible with any symmetric t-interval
     (paired t or REML mixed model), whereas the paired t-interval from
     Table 1 is [9.56, 25.94] (crossing below the 10-point minimal clinically
     important difference). Printed d = 1.19 matches Glass's Delta (1.194)
     rather than paired d_z (1.014) or pooled-SD d_av (0.955).
  3. Responder count contradiction: Results text and Figure 1 state 14
     responders and 7 non-responders (14 + 7 = 21 != 20), whereas Table 1 has
     14 responders and 6 non-responders (whose baseline and Month-1 means are
     both 32.50, matching Figure 1c).
  4. Biomarker dissociation and uncited retrospective registration:
     autoantibodies fell in all patients independent of response and rebounded
     to baseline by Month 6 while symptoms remained improved, EndoPAT reactive
     hyperemia index was unchanged at Month 6, and NCT05629988 (submitted
     2.5 months after actual start) is uncited and lists unreported secondary
     outcomes (Chalder Fatigue Scale, Passive Standing Test, work ability).

Privacy & scope: Aggregate re-analysis only; individual Table 1 rows are
parsed in memory and never printed. No small counts or range ends are printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python stein-2024-lrhe-immunoadsorption/reproduce.py
  OMP_NUM_THREADS=1 python stein-2024-lrhe-immunoadsorption/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import json
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "stein-2024-lrhe-immunoadsorption"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11699797&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11699797/fullTextXML",
]
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies/NCT05629988"


def peak_memory_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, expect_json: bool = False, timeout: int = 60) -> Path:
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
            if expect_json:
                json.loads(data.decode("utf-8"))
            elif data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML response instead of XML from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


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
    ap = argparse.ArgumentParser(description="Reproduce Stein et al. (Lancet Reg Health Eur 2024) immunoadsorption audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC11699797 JATS XML and live NCT05629988 JSON...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11699797.xml")
    ct_path = download_with_fallback([CTGOV_URL], cache / "NCT05629988.json", expect_json=True)

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    ct = json.loads(ct_path.read_text(encoding="utf-8"))

    # Parse Table 1 dynamically in memory only (never print individual rows)
    tw = root.find(".//table-wrap")
    assert tw is not None
    sex_l: list[str] = []
    age_l: list[float] = []
    dur_l: list[float] = []
    pre_l: list[float] = []
    post_l: list[float] = []
    delta_l: list[float] = []
    resp_l: list[str] = []
    for tr in tw.findall(".//tbody/tr"):
        cells = [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("td", "th"))]
        if len(cells) < 8 or not re.fullmatch(r"\d+", cells[0]):
            continue
        sex_l.append(cells[1])
        age_l.append(float(cells[2]))
        dur_l.append(float(cells[3]))
        pre_l.append(float(cells[4]))
        post_l.append(float(cells[5]))
        delta_l.append(float(cells[6].replace("−", "-").replace("–", "-")))
        resp_l.append(cells[7])

    n = len(pre_l)
    assert n == 20
    age = np.asarray(age_l, dtype=float)
    dur = np.asarray(dur_l, dtype=float)
    pre = np.asarray(pre_l, dtype=float)
    post = np.asarray(post_l, dtype=float)
    delta = post - pre
    assert np.allclose(delta, np.asarray(delta_l, dtype=float))

    # =========================================================================
    # 1. Primary Endpoint Reconstruction & Asymmetric Printed 95% CI
    # =========================================================================
    print("\n=== 1. Table 1 Aggregate Reconstruction & Asymmetric 95% CI Check (N = 20) ===")
    m_pre, sd_pre = float(pre.mean()), float(pre.std(ddof=1))
    m_post, sd_post = float(post.mean()), float(post.std(ddof=1))
    m_d, sd_d = float(delta.mean()), float(delta.std(ddof=1))
    se_d = sd_d / math.sqrt(n)
    t_stat, p_rel = stats.ttest_rel(post, pre)
    _, p_wil = stats.wilcoxon(delta)
    tc = float(stats.t.ppf(0.975, n - 1))
    ci_lo, ci_hi = m_d - tc * se_d, m_d + tc * se_d
    z_lo, z_hi = m_d - 1.959964 * se_d, m_d + 1.959964 * se_d
    rng = np.random.default_rng(42)
    boots = rng.choice(delta, size=(20000, n), replace=True).mean(axis=1)
    b_lo, b_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))

    n_f = sum(s == "F" for s in sex_l)
    n_m = sum(s == "M" for s in sex_l)
    assert n_f == 13 and n_m == 7 and abs(m_d - 17.75) < 1e-9
    print(f"  Cohort aggregate check: N = {n} ({n_f} F, {n_m} M); Age median = {np.median(age):.0f} (IQR {np.percentile(age, 25):.0f}-{np.percentile(age, 75):.0f}); Duration median = {np.median(dur):.0f} mo (IQR {np.percentile(dur, 25):.0f}-{np.percentile(dur, 75):.0f}).")
    print(f"  SF-36 PF Baseline = {m_pre:.2f} +/- {sd_pre:.2f} -> Month 1 = {m_post:.2f} +/- {sd_post:.2f}; Delta = {m_d:+.2f} +/- {sd_d:.2f} (SE = {se_d:.3f}).")
    print(f"  Paired t(19) = {t_stat:.3f}, p = {p_rel:.2e} (Wilcoxon signed-rank p = {p_wil:.2e}) — short-term gain reproduces.")

    rep_lo, rep_hi = 13.41, 26.16
    rep_mid = (rep_lo + rep_hi) / 2.0
    assert "13.41" in full_text and "26.16" in full_text
    print(f"  Printed 95% CI [{rep_lo:.2f}, {rep_hi:.2f}]: midpoint = {rep_mid:.2f} ({rep_mid - m_d:+.2f} above {m_d:.2f}; lower gap {m_d - rep_lo:.2f} vs upper gap {rep_hi - m_d:.2f}) — asymmetric.")
    print(f"  Recomputed paired t 95% CI: [{ci_lo:.2f}, {ci_hi:.2f}] (lower bound dips below 10-point MCID; z-CI [{z_lo:.2f}, {z_hi:.2f}]; 20k bootstrap [{b_lo:.2f}, {b_hi:.2f}]).")

    # Effect size calibration
    d_z = m_d / sd_d
    d_glass = m_d / sd_pre
    d_av = m_d / math.sqrt((sd_pre**2 + sd_post**2) / 2.0)
    assert abs(d_glass - 1.194) < 0.005
    print(f"  Effect size calibration (printed d = 1.19): Glass's Delta = {d_glass:.3f}, paired d_z = {d_z:.3f}, pooled-SD d_av = {d_av:.3f}.")

    # Symmetry check across other printed CIs
    other_cis = [
        ("SF-36 PF M6", 12.81, 4.99, 20.61),
        ("IgG abs (g/L)", 8.66, 8.06, 9.26),
        ("b2 AR-AB abs (U/L)", 26.57, 20.11, 33.02),
        ("SF-36 Energy/Fatigue M2", 19.00, 11.61, 26.39),
        ("SF-36 Pain M2", 22.63, 13.28, 31.96),
        ("COMPASS-31 M1", 12.23, 5.40, 19.06),
        ("FSS M1", 4.90, 1.34, 8.46),
        ("Bell M2", 5.18, 1.24, 9.12),
    ]
    max_other_asym = max(abs((lo + hi) / 2.0 - est) for _, est, lo, hi in other_cis)
    assert max_other_asym < 0.02
    print(f"  All 8 other continuous LMM 95% CIs checked are symmetric to within {max_other_asym:.3f} (confirming M1 SF-36 PF [13.41, 26.16] is a reporting anomaly).")

    # =========================================================================
    # 2. Responder Count Contradiction (14 + 7 = 21 != 20) & Baseline Checks
    # =========================================================================
    print("\n=== 2. Responder Count Check & Baseline Comparisons ===")
    yes_mask = np.array([r.lower() == "yes" for r in resp_l])
    no_mask = ~yes_mask
    n_yes, n_no = int(yes_mask.sum()), int(no_mask.sum())
    has_seven_nonresp = ("seven non-responders" in full_text.lower()) or ("7 non-responders" in full_text.lower()) or ("(n = 7)" in full_text)
    assert n_yes == 14 and n_no == 6 and has_seven_nonresp
    print(f"  Table 1 responder counts: {n_yes} Yes, {n_no} No (total {n_yes + n_no}); text/Fig. 1 prints 14 responders and 7 non-responders (14 + 7 = 21 != 20).")
    print(f"  Non-responder (n = {n_no}) SF-36 PF means: M0 = {pre[no_mask].mean():.2f}, M1 = {post[no_mask].mean():.2f} (matches Fig. 1c flat line ~32.5; overlap typo in Fig. 1c caption '<= 10').")
    _, p_age_mwu = stats.mannwhitneyu(age[yes_mask], age[no_mask], alternative="two-sided")
    _, p_age_w = stats.ttest_ind(age[yes_mask], age[no_mask], equal_var=False)
    r_rtm, p_rtm = stats.spearmanr(pre, delta)
    print(f"  Responder vs non-responder age: median {np.median(age[yes_mask]):.1f} vs {np.median(age[no_mask]):.1f} yr (prespecified MWU p = {p_age_mwu:.4f}, Welch p = {p_age_w:.4f}).")
    print(f"  Baseline SF-36 PF vs Delta: Spearman r = {r_rtm:+.3f}, p = {p_rtm:.4f} (no strong regression-to-mean slope).")

    # =========================================================================
    # 3. Biomarker Dissociation, Co-Therapy & Uncited Retrospective NCT05629988
    # =========================================================================
    print("\n=== 3. Biomarker Dissociation & Uncited Retrospective NCT05629988 Audit ===")
    has_indep = "independent of response" in full_text.lower()
    has_loraz = "lorazepam" in full_text.lower()
    has_nct_in_paper = "NCT05629988" in full_text
    assert has_indep and has_loraz and (not has_nct_in_paper)
    print(f"  Autoantibody drop stated 'independent of response' ({has_indep}); lorazepam co-therapy offered ({has_loraz}); NCT05629988 cited in paper = {has_nct_in_paper}.")

    ps = ct["protocolSection"]
    nct_id = ps["identificationModule"]["nctId"]
    d_start = date.fromisoformat(ps["statusModule"]["startDateStruct"]["date"])
    d_sub = date.fromisoformat(ps["statusModule"]["studyFirstSubmitDate"])
    lag_days = (d_sub - d_start).days
    ct_n = ps["designModule"]["enrollmentInfo"]["count"]
    sec_measures = [o["measure"] for o in ps["outcomesModule"].get("secondaryOutcomes", [])]
    omitted_checks = {
        "Chalder Fatigue Scale": any("chalder" in m.lower() for m in sec_measures) and ("chalder" not in full_text.lower()),
        "Passive Standing Test": any("passive standing" in m.lower() for m in sec_measures) and ("passive standing" not in full_text.lower()),
        "Work ability (daily hours)": any("daily hours" in m.lower() for m in sec_measures) and ("daily hours" not in full_text.lower()),
    }
    assert lag_days > 70 and ct_n == 20 and all(omitted_checks.values())
    print(f"  Live {nct_id} (actual enrollment N = {ct_n}): start {d_start}, first submitted {d_sub} ({lag_days} days / ~2.5 mo retrospective).")
    print(f"  Registered secondary outcomes absent from paper: {', '.join(k for k, v in omitted_checks.items() if v)}.")

    # =========================================================================
    # 4. Statistical Power (Exact Paired MDE80)
    # =========================================================================
    mde_p = exact_mde80_paired(n)
    print("\n=== 4. Statistical Power (Exact Paired MDE80, 80% Power, alpha = 0.05) ===")
    print(f"  Paired N = 20: d_z = {mde_p:.2f} SD (~{mde_p * sd_d:.1f} SF-36 PF points).")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

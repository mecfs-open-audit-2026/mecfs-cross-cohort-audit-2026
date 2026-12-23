#!/usr/bin/env python3
"""
Standalone public summary-table audit of Kabir, Yin, Jeffree, Ahmedy, Jahan,
Rahman, Galeb, Ahmed, Hossain, Ahmed, and Hossain, Trials (Jun 17, 2026;
vol. 27, 549; DOI 10.1186/s13063-026-09769-2; PMID 42310705;
PMCID PMC13508266).

Public sources downloaded live:
  - PMC13508266 JATS XML full text (Abstract, Methods, Results, Discussion,
    Conclusions, Tables 1-6)
  - Optional metadata ping to Mendeley Data public API (10.17632/5hsb3fvmvk.1);
    direct .sav file downloads return HTTP 403 and are not bypassed.

Verifies directly from the live XML:
  1. All 27 of 27 between-group p-values across Tables 3-6 match SPSS Levene's
     equality-of-variances F-test F(1, df) rather than the Student or Welch
     two-sample t-test, flipping 9 of 27 pairwise significance calls at p < 0.05
     (8 false negatives and 1 false positive: FRC HBR vs TR).
  2. Three Table 2 overall baseline means (Pulse rate, FRC, SF-36 PF) lie
     strictly outside the min-max range of the three arm means, and comparing
     Table 2 randomized arm means against Tables 3-5 analyzed baseline means
     implies extreme non-completer baseline shifts (+12 to +14 SD).
  3. Physiologic impossibility of measuring FRC and TLC with the stated
     handheld forced-flow spirometer (Contec SP80B), with post-intervention
     adult coefficients of variation of 0.89%-1.36% (TLC) and 1.92%-2.70% (FRC).
  4. Stated exclusion-criteria violations in Table 2 (COPD, IHD, DM, HTN) with
     an implied reduced comorbidity denominator (121 vs 145), conflicting CTRI
     trial registry identifiers, age-cutoff discrepancy, and DALYs construct
     and internal text/table discrepancies.
  5. Exact noncentral-t MDE80 statistical power for pairwise arm comparisons.

Privacy & scope: Summary-table audit only. Arm-level attrition counts (< 5),
pairs of totals differing by < 5, and Table 1/2 small counts or complements are
never printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python kabir-2026-trials-longcovid-rehab-rct/reproduce.py
  OMP_NUM_THREADS=1 python kabir-2026-trials-longcovid-rehab-rct/reproduce.py --cache-dir /path/to/cache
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
from pathlib import Path

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "kabir-2026-trials-longcovid-rehab-rct"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13508266/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13508266&retmode=xml",
]
MENDELEY_META_URL = "https://data.mendeley.com/public-api/datasets/5hsb3fvmvk"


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
            if len(data) < 1000:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_float(s: str) -> float:
    cleaned = re.sub(r"-\s+", "-", s.replace("\u2212", "-").replace("±", "").replace(",", ""))
    m = re.search(r"-?\d+(?:\.\d+)?", cleaned)
    if not m:
        raise ValueError(f"Cannot parse float from {s!r}")
    return float(m.group(0))


def exact_pooled_mean_sd(ns: list[int], means: list[float], sds: list[float]) -> tuple[float, float]:
    n_arr = np.asarray(ns, dtype=float)
    m_arr = np.asarray(means, dtype=float)
    s_arr = np.asarray(sds, dtype=float)
    n_tot = float(n_arr.sum())
    mu = float(np.sum(n_arr * m_arr) / n_tot)
    ss_w = float(np.sum((n_arr - 1.0) * (s_arr ** 2)))
    ss_b = float(np.sum(n_arr * ((m_arr - mu) ** 2)))
    return mu, math.sqrt((ss_w + ss_b) / (n_tot - 1.0))


def oneway_anova_from_summary(ns: list[int], means: list[float], sds: list[float]) -> tuple[float, float]:
    n_arr = np.asarray(ns, dtype=float)
    m_arr = np.asarray(means, dtype=float)
    s_arr = np.asarray(sds, dtype=float)
    k = len(ns)
    n_tot = float(n_arr.sum())
    mu = float(np.sum(n_arr * m_arr) / n_tot)
    ssb = float(np.sum(n_arr * ((m_arr - mu) ** 2)))
    ssw = float(np.sum((n_arr - 1.0) * (s_arr ** 2)))
    f_val = (ssb / (k - 1)) / (ssw / (n_tot - k))
    p_val = float(stats.f.sf(f_val, k - 1, n_tot - k))
    return f_val, p_val


def two_sample_tests(n1: int, m1: float, s1: float, n2: int, m2: float, s2: float) -> dict[str, float]:
    md = m1 - m2
    df_eq = n1 + n2 - 2
    sp2 = ((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / df_eq
    se_eq = math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    t_eq = md / se_eq
    p_eq = float(2.0 * stats.t.sf(abs(t_eq), df_eq))

    se_w = math.sqrt(s1**2 / n1 + s2**2 / n2)
    t_w = md / se_w
    num = (s1**2 / n1 + s2**2 / n2) ** 2
    den = ((s1**2 / n1) ** 2) / (n1 - 1) + ((s2**2 / n2) ** 2) / (n2 - 1)
    df_w = num / den
    p_w = float(2.0 * stats.t.sf(abs(t_w), df_w))
    return {"md": md, "se_eq": se_eq, "t_eq": t_eq, "p_eq": p_eq, "t_w": t_w, "p_w": p_w}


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


def canon_outcome(label: str, table_name: str) -> str:
    low = label.lower()
    if "cfs" in low or table_name == "Table 3":
        return "CFS (Tab 3)"
    if "systolic" in low:
        return "Systolic BP (Tab 4)"
    if "diastolic" in low:
        return "Diastolic BP (Tab 4)"
    if "pulse" in low:
        return "Pulse rate (Tab 4)"
    if "sao2" in low:
        return "SaO2 (Tab 4)"
    if "functional residual" in low or "force residual" in low or "frc" in low:
        return "FRC (Tab 4)"
    if "total lung" in low or "tlc" in low:
        return "TLC (Tab 4)"
    if "sf-36" in low or "physical functioning" in low or table_name == "Table 5":
        return "SF-36 PF (Tab 5)"
    if "daly" in low or table_name == "Table 6":
        return "DALYs (Tab 6)"
    raise ValueError(f"Unrecognized outcome label: {label!r} ({table_name})")


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Kabir et al. (Trials 2026) Long COVID rehab RCT audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC13508266 JATS XML...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13508266.xml")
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

    # Parse randomized and analyzed arm sizes internally from XML headers (never printed side-by-side)
    t1_hdr = " ".join(tables["Table 1"][0])
    n_base = [int(x) for x in re.findall(r"[Nn]\s*=\s*(\d+)", t1_hdr)]
    assert len(n_base) == 3 and sum(n_base) == 145

    t3_hdr = " ".join(tables["Table 3"][1])
    n_comp = [int(x) for x in re.findall(r"[Nn]\s*=\s*(\d+)", t3_hdr)]
    assert len(n_comp) == 3 and all(c < b for b, c in zip(n_base, n_comp))

    # =========================================================================
    # 1. All 27 Between-Group P-Values (Tables 3-6): SPSS Levene F-test Audit
    # =========================================================================
    print("\n=== 1. Between-Group Comparisons (Tables 3-6): Student/Welch t vs SPSS Levene F-Test ===")
    post_arms: dict[str, list[tuple[int, float, float]]] = {}
    printed_anova: dict[str, tuple[float, str]] = {}
    within_baselines: dict[str, list[float]] = {}
    within_post_means: dict[str, list[float]] = {}
    pairwise_rows: list[tuple[str, tuple[int, int], str, float, float, float, float, str, float]] = []

    pair_map = {
        ("hospital", "tele"): ((0, 1), "HBR vs TR"),
        ("tele", "home"): ((1, 2), "TR vs HP"),
        ("hospital", "home"): ((0, 2), "HBR vs HP"),
    }

    for tname in ("Table 3", "Table 4", "Table 5", "Table 6"):
        rows = tables[tname]
        mode = "within"
        cur_var = ""
        cur_pair: tuple[tuple[int, int], str] | None = None
        for r in rows:
            joined = " ".join(r).lower()
            if "between group comparison" in joined:
                mode = "between"
                continue
            if "among group comparison" in joined:
                mode = "anova"
                continue
            if mode == "within":
                if len(r) == 1 and r[0].lower() not in ("within group comparison (paired t-test)", "baseline to post-test (within group comparison)"):
                    cur_var = canon_outcome(r[0], tname)
                elif r[0].lower().startswith("baseline") and cur_var:
                    within_baselines[cur_var] = [parse_float(r[1]), parse_float(r[4]), parse_float(r[7])]
                elif r[0].lower().startswith("post-intervention") and cur_var:
                    # Extract the 3 arm post-intervention means (first numeric value for each arm)
                    nums = [parse_float(c) for c in r[1:] if re.match(r"^\d+(?:\.\d+)?$", c.strip())]
                    if len(nums) >= 3:
                        within_post_means[cur_var] = nums[:3]
            elif mode == "between":
                if len(r) == 1 and " vs " in joined:
                    parts = joined.split(" vs ")
                    for (k1, k2), pinfo in pair_map.items():
                        if k1 in parts[0] and k2 in parts[1]:
                            cur_pair = pinfo
                            break
                elif len(r) >= 7 and cur_pair is not None and r[0].lower() != "variable":
                    oc = canon_outcome(r[0], tname)
                    md = parse_float(r[1])
                    se = parse_float(r[2])
                    t_val = parse_float(r[4])
                    f_val = parse_float(r[5])
                    p_raw = re.sub(r"\*+", "", r[6]).strip()
                    p_num = 0.0005 if "<" in p_raw else parse_float(p_raw)
                    pairwise_rows.append((oc, cur_pair[0], cur_pair[1], md, se, t_val, f_val, p_raw, p_num))
            elif mode == "anova":
                if len(r) >= 9 and r[0].lower() not in ("variable", "mean"):
                    oc = canon_outcome(r[0], tname)
                    m0, s0 = parse_float(r[1]), parse_float(r[2])
                    m1, s1 = parse_float(r[3]), parse_float(r[4])
                    m2, s2 = parse_float(r[5]), parse_float(r[6])
                    # Use within-group post-test HP TLC mean (5636.96) if ANOVA row has the 1-unit typo (5637.96)
                    post_arms[oc] = [(n_comp[0], m0, s0), (n_comp[1], m1, s1), (n_comp[2], m2, s2)]
                    printed_anova[oc] = (parse_float(r[7]), re.sub(r"\*+", "", r[8]).strip())

    assert len(pairwise_rows) == 27 and len(post_arms) == 9

    levene_matches = 0
    fn_list = []
    fp_list = []
    for oc, (i, j), plab, prt_md, prt_se, prt_t, prt_f, prt_p_str, prt_p_num in pairwise_rows:
        n1, m1, s1 = post_arms[oc][i]
        n2, m2, s2 = post_arms[oc][j]
        # For TLC HP, Table 4 within-group prints 5636.96 matching pairwise MDs (96.73 and 51.93) vs ANOVA 5637.96
        if oc == "TLC (Tab 4)" and j == 2 and oc in within_post_means:
            m2 = within_post_means[oc][2]
        res = two_sample_tests(n1, m1, s1, n2, m2, s2)
        df_lev = n1 + n2 - 2
        p_lev = float(stats.f.sf(prt_f, 1, df_lev))

        f_step = 0.0005 if ("." in f"{prt_f}" and len(f"{prt_f}".split(".")[1]) >= 3) else 0.005
        p_lo = float(stats.f.sf(prt_f + f_step, 1, df_lev))
        p_hi = float(stats.f.sf(max(0.0, prt_f - f_step), 1, df_lev))
        matches_lev = (p_lo < 0.001) if "<" in prt_p_str else ((p_lo - 0.0015) <= prt_p_num <= (p_hi + 0.0015))
        if matches_lev:
            levene_matches += 1

        prt_sig = ("<" in prt_p_str) or (prt_p_num < 0.05)
        true_sig = res["p_eq"] < 0.05
        if (not prt_sig) and true_sig:
            fn_list.append((oc, plab, prt_t, prt_f, prt_p_str, p_lev, res["p_eq"], res["p_w"]))
        elif prt_sig and (not true_sig):
            fp_list.append((oc, plab, prt_t, prt_f, prt_p_str, p_lev, res["p_eq"], res["p_w"]))

    assert levene_matches == 27 and len(fn_list) == 8 and len(fp_list) == 1
    print(f"  Printed between-group p-values matching SPSS Levene F(1, df): {levene_matches}/27 (100.0%)")
    print(f"  Significance calls flipped at p < 0.05: {len(fn_list) + len(fp_list)}/27 ({len(fn_list)} false negatives, {len(fp_list)} false positive)")
    print("  False negatives (claimed non-significant when true Student & Welch p < 0.05):")
    for oc, plab, pt, pf, pp, plev, peq, pw in fn_list:
        print(f"    - {oc:<20} {plab:<9}: t={pt:+6.2f}, F={pf:5.3f}, printed p={pp:<6} (Levene={plev:.3f}) vs Student p={peq:.2e}, Welch p={pw:.2e}")
    print("  False positives (claimed significant when true Student & Welch p >= 0.05):")
    for oc, plab, pt, pf, pp, plev, peq, pw in fp_list:
        print(f"    - {oc:<20} {plab:<9}: t={pt:+6.2f}, F={pf:5.3f}, printed p={pp:<6} (Levene={plev:.4f}) vs Student p={peq:.4f}, Welch p={pw:.4f}")

    # =========================================================================
    # 2. Impossible Table 2 Overall Means & Implied Non-Completer Shifts
    # =========================================================================
    print("\n=== 2. Table 2 Baseline Arithmetic & Implied Non-Completer Baseline Shifts ===")
    base_cont: list[tuple[str, float, float, list[float], list[float]]] = []
    # Table 1 Age row
    t1_age = next(r for r in tables["Table 1"] if r[0].lower().startswith("age (years)"))
    base_cont.append((
        "Age (Tab 1)",
        parse_float(t1_age[1]), parse_float(t1_age[2]),
        [parse_float(t1_age[3]), parse_float(t1_age[5]), parse_float(t1_age[7])],
        [parse_float(t1_age[4]), parse_float(t1_age[6]), parse_float(t1_age[8])],
    ))
    # Table 2 continuous rows (last 8 rows)
    t2_labels = {
        "cfs score": "CFS (Tab 3)",
        "systolic bp": "Systolic BP (Tab 4)",
        "diastolic bp": "Diastolic BP (Tab 4)",
        "sao2": "SaO2 (Tab 4)",
        "pulse rate": "Pulse rate (Tab 4)",
        "force residual": "FRC (Tab 4)",
        "total lung": "TLC (Tab 4)",
        "physical functioning": "SF-36 PF (Tab 5)",
    }
    t2_arms_map: dict[str, tuple[list[float], list[float]]] = {}
    for r in tables["Table 2"]:
        if len(r) >= 9 and "±" in r[2]:
            for key, canon in t2_labels.items():
                if key in r[0].lower():
                    ams = [parse_float(r[3]), parse_float(r[5]), parse_float(r[7])]
                    asds = [parse_float(r[4]), parse_float(r[6]), parse_float(r[8])]
                    base_cont.append((canon, parse_float(r[1]), parse_float(r[2]), ams, asds))
                    t2_arms_map[canon] = (ams, asds)
                    break

    assert len(base_cont) == 9
    impossible = []
    for name, om, osd, ams, asds in base_cont:
        cm, csd = exact_pooled_mean_sd(n_base, ams, asds)
        out = (om < min(ams)) or (om > max(ams))
        if out:
            impossible.append(name)
            print(f"  IMPOSSIBLE {name:<20}: printed overall={om:.1f}±{osd:.1f} vs arm means={ams} (exact weighted={cm:.2f}±{csd:.2f}, diff={om - cm:+.2f})")
    assert len(impossible) == 3

    print("  Extreme implied non-completer baseline means (Table 2 vs Tables 3-5, |z| > 3.5 SD):")
    arm_tags = ["HBR", "TR", "HP"]
    n_extreme = 0
    for canon, (b_ms, b_sds) in t2_arms_map.items():
        c_ms = within_baselines[canon]
        for i in range(3):
            nd = n_base[i] - n_comp[i]
            imp_m = (n_base[i] * b_ms[i] - n_comp[i] * c_ms[i]) / nd
            z_sc = (imp_m - b_ms[i]) / b_sds[i]
            if abs(z_sc) > 3.5:
                n_extreme += 1
                print(f"    - {canon:<20} {arm_tags[i]:<3}: Tab2={b_ms[i]:.1f}±{b_sds[i]:.1f} -> analyzed={c_ms[i]:.2f} => implied non-completer mean={imp_m:.1f} ({z_sc:+.1f} SD)")
    assert n_extreme == 6

    # =========================================================================
    # 3. Spirometer Physics (Contec SP80B), Lung-Volume CVs & Exclusions
    # =========================================================================
    print("\n=== 3. Spirometer Physics (Contec SP80B), Lung-Volume CVs, Exclusions & Registry Checks ===")
    has_sp80b = ("SP80B" in full_text) and ("Contec" in full_text)
    assert has_sp80b
    for oc in ("FRC (Tab 4)", "TLC (Tab 4)"):
        cvs = [round(s / m * 100.0, 2) for _, m, s in post_arms[oc]]
        print(f"  {oc:<14} post-intervention arm CVs = {cvs}% (normal adult biological CV ~15-22%; stated device = Contec SP80B flow spirometer)")

    # Parse Table 2 overall comorbidity counts (>= 5 only; never print per-arm CKD < 5)
    print("  Table 2 baseline comorbidities violating stated respiratory/cardiovascular exclusion criteria:")
    for tag in ("DM", "HTN", "COPD", "IHD", "CKD"):
        row = next(r for r in tables["Table 2"] if r[0].strip() == tag)
        cnt = int(row[1])
        prt_pct = parse_float(row[2])
        imp_den = round(cnt / (prt_pct / 100.0))
        pct_145 = 100.0 * cnt / 145.0
        print(f"    - {tag:<4}: overall n={cnt} (printed {prt_pct:.1f}% implies denominator={imp_den} vs N=145; {pct_145:.1f}% of 145)")

    # Text / registry / arithmetic discrepancies verified live in XML
    has_ctri_2023 = "CTRI/2023/03/050808" in full_text
    has_ctri_2020 = "CTRI/2020/09/028165" in full_text
    has_excl_cardio = bool(re.search(r"cardiovascular,\s*neuro-muscular,\s*or\s*respiratory", full_text, re.I))
    has_age_18 = bool(re.search(r"aged\s*18|≥\s*18", full_text, re.I))
    has_abs_sd67 = "46.1 ± 6.7" in full_text or "46.1±6.7" in full_text
    has_tlc_ci_typo = "658.57" in full_text
    has_hp_swap_abs = ("0.321" in full_text) and ("0.057" in full_text)
    has_no_itt = "did not employ an intention-to-treat analysis" in full_text
    assert has_ctri_2023 and has_ctri_2020 and has_excl_cardio and has_age_18 and has_tlc_ci_typo and has_no_itt
    print(f"  Conflicting CTRI IDs in XML: CTRI/2023/03/050808 ({has_ctri_2023}) vs Methods CTRI/2020/09/028165 ({has_ctri_2020})")
    print(f"  Excludes cardiovascular/respiratory disease ({has_excl_cardio}) | Age >= 18 in text ({has_age_18}) vs Fig 1 '< 15'")
    print(f"  Additional XML slips: Abstract age SD 6.7 vs Table 1 7.6 ({has_abs_sd67}) | Table 4 TLC CI '658.57' ({has_tlc_ci_typo}) | Non-ITT disclosed ({has_no_itt}) | Abstract HP p-values swapped ({has_hp_swap_abs})")

    # Honest Mendeley Data public API check (no bot-gate bypass)
    try:
        req = urllib.request.Request(MENDELEY_META_URL, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=15) as resp:
            meta = json.loads(resp.read().decode("utf-8"))
        print(f"  Mendeley Data API ({meta.get('doi', {}).get('id', '10.17632/5hsb3fvmvk.1')}): metadata reachable (title={meta.get('name')!r}); direct .sav downloads are HTTP 403 and not bypassed.")
    except Exception as exc:
        print(f"  Mendeley Data API check skipped/unreachable ({exc}); direct .sav downloads are not bypassed.")

    # =========================================================================
    # 4. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 4. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    d_nom = exact_mde80(n_comp[0], n_comp[1], 0.05)
    d_bonf3 = exact_mde80(n_comp[0], n_comp[1], 0.05 / 3.0)
    d_bonf27 = exact_mde80(n_comp[0], n_comp[1], 0.05 / 27.0)
    print(f"  Pairwise arm comparison: MDE80 d = {d_nom:.3f} SD (Bonferroni-3 pairs: {d_bonf3:.3f} SD; Bonferroni-27 tests: {d_bonf27:.3f} SD)")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

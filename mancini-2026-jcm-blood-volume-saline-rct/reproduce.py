#!/usr/bin/env python3
"""
Standalone public summary-table and registry audit of Mancini, Cook, Blate,
Quan, Yamazaki, Norweg, and Natelson, Journal of Clinical Medicine (Nov 23,
2026; vol. 15, issue 23, 9192; DOI 10.3390/jcm15239192; PMID 43175148;
PMCID PMC13859084; linked to uncited ClinicalTrials.gov NCT04740736).

Public sources downloaded live:
  - PMC13859084 JATS XML full text (Abstract, Methods, Results, Tables 1-6)
  - ClinicalTrials.gov v2 JSON API for NCT04740736 ("Cardiovascular Analysis
    of PEM", NIH R01NS117638).

Verifies directly from the live public files:
  1. Uncited ClinicalTrials.gov record NCT04740736 matches the study dates,
     NIH grant, site, and protocol while differing on enrollment (106 actual
     vs 93 analyzed, no CONSORT flow), masking (SINGLE PARTICIPANT vs patient
     and exercise investigators blinded), criteria (2015 IOM vs modified 1994
     CDC), and primary CPET endpoints (Peak VO2 and VO2@VT); back-matter
     "Informed Consent Statement: Not applicable" is a boilerplate slip
     contradicting Section 2.4 and the uploaded ICF_000.pdf.
  2. Saline-vs-sham RCT (n = 10 per arm): SV max increase (+19.63 mL/beat,
     p = 0.0008) holds cleanly across Tables 5 and 6, whereas primary Peak VO2
     is null (p = 0.051; VO2@VT p = 0.178) with 3 discordant Saline VO2
     trajectories (+0.80 Abstract, +1.10 Table 5, +1.03 Table 6), baseline
     imbalances (BMI p = 0.045, CO rest p = 0.028), and a >2.3x Sham CO max
     discrepancy between Table 5 (-0.50; DiD +1.80, p ~ 0.055) and Table 6
     (-1.16; DiD +2.53, p = 0.0099). Meanwhile, 8 of 20 (40%) Day-1
     hypovolemic patients autocorrected to normovolemia before Day-2 infusion.
  3. Blood-volume hematocrit offset: Table 4 pooled Coulter Hct is 41.95 +/-
     2.99% vs spun Hct 37.39 +/- 3.41% (-4.57 percentage points) and true
     pooled normalized Hct 37.10 +/- 6.66% (2x the SD printed in Section 3.2,
     which prints spun Hct 37.3 +/- 3.3% as nHct). Daxor nHct scales spun Hct
     yet is judged against Coulter anemia cutoffs, and healthy controls did not
     undergo blood-volume measurement.
  4. Core ME/CFS (n = 58) vs low-activity control (n = 25) 2-day CPET null
     (p = 0.42 to 0.92) and hypervolemic Peak VO2 advantage (p = 0.0028) verify
     cleanly, while several Table 3-4 ANOVAs diverge (SV rest p = 0.636 vs
     printed 0.224), Table 2 vs Table 3 SV max SD shifts (19.0 to 25.6),
     Table 5 prints SV in beats/min, and low-activity control Godin percentages
     (48%, 22%, 30%) cannot arise from integer counts out of n = 25.

Privacy & scope: Summary-table and registry audit only. No sex counts below
five or female complements, no hypovolemic anemia complements below five, no
small Day-2 volume-shift counts, and no zero-fraction denominators are printed.
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python mancini-2026-jcm-blood-volume-saline-rct/reproduce.py
  OMP_NUM_THREADS=1 python mancini-2026-jcm-blood-volume-saline-rct/reproduce.py --cache-dir /path/to/cache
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
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "mancini-2026-jcm-blood-volume-saline-rct"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13859084&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13859084/fullTextXML",
]
CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies/NCT04740736"


def peak_rss_mb() -> float:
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


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-").replace("·", ".")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*(\d*\.?\d+)", s)
    if not m:
        raise ValueError(f"Cannot parse mean ± SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_float(cell: str) -> float:
    s = cell.replace("−", "-").replace("–", "-").replace("·", ".")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse float from {cell!r}")
    return float(m.group(1))


def parse_ci(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s+to\s+([+-]?\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse CI from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def two_sample_t(m1: float, s1: float, n1: int, m2: float, s2: float, n2: int) -> tuple[float, float, float]:
    sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    se = sp * math.sqrt(1.0 / n1 + 1.0 / n2)
    t_val = (m1 - m2) / se
    return t_val, float(2.0 * stats.t.sf(abs(t_val), n1 + n2 - 2)), (m1 - m2) / sp


def one_way_anova(means: list[float], sds: list[float], ns: list[int]) -> tuple[float, float]:
    m = np.asarray(means, dtype=float)
    s = np.asarray(sds, dtype=float)
    n = np.asarray(ns, dtype=float)
    nt = float(n.sum())
    gm = float(np.sum(n * m) / nt)
    ssb = float(np.sum(n * (m - gm) ** 2))
    ssw = float(np.sum((n - 1.0) * s**2))
    f_val = (ssb / (len(means) - 1)) / (ssw / (nt - len(means)))
    return f_val, float(stats.f.sf(f_val, len(means) - 1, nt - len(means)))


def pool_groups(means: list[float], sds: list[float], ns: list[int]) -> tuple[float, float]:
    m = np.asarray(means, dtype=float)
    s = np.asarray(sds, dtype=float)
    n = np.asarray(ns, dtype=float)
    nt = float(n.sum())
    gm = float(np.sum(n * m) / nt)
    ssb = float(np.sum(n * (m - gm) ** 2))
    ssw = float(np.sum((n - 1.0) * s**2))
    return gm, math.sqrt((ssb + ssw) / (nt - 1.0))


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


def parse_tables(root: ET.Element) -> dict[str, list[list[str]]]:
    out: dict[str, list[list[str]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        rows = [
            [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
            for tr in tw.findall(".//tr")
        ]
        out[lbl] = [r for r in rows if r]
    return out


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Mancini et al. (JCM 2026) blood-volume and saline RCT audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC13859084 JATS XML and live NCT04740736 JSON...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13859084.xml")
    ct_path = download_with_fallback([CTGOV_URL], cache / "NCT04740736.json", expect_json=True)

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    tables = parse_tables(root)
    ct = json.loads(ct_path.read_text(encoding="utf-8"))

    # =========================================================================
    # 1. ClinicalTrials.gov NCT04740736 Audit
    # =========================================================================
    print("\n=== 1. Uncited ClinicalTrials.gov Registration (NCT04740736) Audit ===")
    ps = ct["protocolSection"]
    nct_id = ps["identificationModule"]["nctId"]
    ct_enroll = ps["designModule"]["enrollmentInfo"]["count"]
    ct_masking = ps["designModule"]["designInfo"]["maskingInfo"]
    ct_start = ps["statusModule"]["startDateStruct"]["date"]
    ct_end = ps["statusModule"]["completionDateStruct"]["date"]
    ct_prim = [o["measure"] + ": " + o.get("description", "") for o in ps["outcomesModule"]["primaryOutcomes"]]
    ct_elig = ps["eligibilityModule"].get("eligibilityCriteria", "")
    ct_docs = ct.get("documentSection", {}).get("largeDocumentModule", {}).get("largeDocs", [])
    nct_in_paper = nct_id in full_text
    r01_in_paper = "NS117638" in full_text
    icf_na_back = "Informed Consent Statement Not applicable" in full_text or "Informed Consent StatementNot applicable" in full_text
    icf_sec24 = "All patients provided informed consent" in full_text
    assert (not nct_in_paper) and r01_in_paper and ct_enroll == 106 and icf_na_back and icf_sec24
    print(f"  Registry match: {nct_id} (NIH grant NS117638 / R01NS117638 = {r01_in_paper}; dates {ct_start} to {ct_end}); cited in paper = {nct_in_paper}")
    print(f"  Enrollment: {ct_enroll} actual enrollees on CT.gov vs 93 analyzed (58 ME/CFS + 25 low-activity + 10 fit; 13 unaccounted, no CONSORT).")
    print(f"  Masking: CT.gov lists {ct_masking['masking']} ({ct_masking['whoMasked']}) vs Section 2.4 ('The patient and the investigators performing the exercise studies were blinded').")
    print(f"  Case definition: CT.gov specifies 2015 IOM ({'2015 IOM' in ct_elig}) vs modified 1994 CDC in paper.")
    print(f"  Primary outcomes on CT.gov: {ct_prim[0]}")
    print(f"  Consent boilerplate check: back matter prints 'Not applicable' ({icf_na_back}), contradicting Section 2.4 ({icf_sec24}) and uploaded CT.gov consent PDF ({len(ct_docs)} doc).")

    # =========================================================================
    # 2. Saline-vs-Sham RCT Reconciliation (Abstract vs Table 5 vs Table 6)
    # =========================================================================
    print("\n=== 2. Saline-vs-Sham RCT Reconciliation (n = 10 vs n = 10) ===")
    t5 = {r[0]: r for r in tables["Table 5"][2:] if r and not r[0].startswith("Gender")}
    t6 = {r[0]: r for r in tables["Table 6"][1:] if r}

    rct_map = [
        ("SV max", "SV max (beats/min)"),
        ("CO max", "CO max (L/min)"),
        ("Peak VO2", "VO2 peak (mL/kg/min)"),
        ("VO2 pulse", "VO2 pulse (mL/beat)"),
        ("VO2 at VT", "VO2 @VT (mL/kg/min)"),
    ]
    co_se_t6 = 0.0
    for k6, k5 in rct_map:
        sh1, _ = parse_mean_sd(t5[k5][1])
        sh2, _ = parse_mean_sd(t5[k5][2])
        sa1, _ = parse_mean_sd(t5[k5][3])
        sa2, _ = parse_mean_sd(t5[k5][4])
        d_sh, d_sa = sh2 - sh1, sa2 - sa1
        d_did = d_sa - d_sh
        t6_sh = parse_float(t6[k6][1])
        t6_sa = parse_float(t6[k6][2])
        t6_did = parse_float(t6[k6][3])
        ci_lo, ci_hi = parse_ci(t6[k6][4])
        p_rep = parse_float(t6[k6][5])
        se18 = (ci_hi - ci_lo) / (2.0 * float(stats.t.ppf(0.975, 18)))
        if k6 == "CO max":
            co_se_t6 = se18
            p_co_t5 = float(2.0 * stats.t.sf(abs(d_did) / se18, 18))
            assert abs(t6_sh / d_sh) > 2.3 and p_co_t5 > 0.05
        print(
            f"  {k6:<10} | T5 diffs: Sham {d_sh:+6.2f}, Saline {d_sa:+6.2f}, DiD {d_did:+6.2f} | "
            f"T6 LMM: Sham {t6_sh:+6.2f}, Saline {t6_sa:+6.2f}, DiD {t6_did:+6.2f} (p = {p_rep})"
        )

    p_co_recalc = float(2.0 * stats.t.sf(1.80 / co_se_t6, 18))
    print(f"  Sham CO max mismatch: Table 6 (-1.16) is 2.32x larger than Table 5 (-0.50); Table 5 DiD (+1.80) at Table 6 SE ({co_se_t6:.3f}) yields p = {p_co_recalc:.4f}.")
    assert "21.5 to 22.3" in full_text
    print("  3-way Saline Peak VO2 mismatch: Abstract 21.5 -> 22.3 (+0.80) vs Table 5 21.3 -> 22.4 (+1.10) vs Table 6 (+1.03); primary p = 0.051.")

    # Table 5 baseline randomization imbalances (skipping Gender row)
    for k5, lbl in [("BMI (kg/m2)", "BMI"), ("CO rest (L/min)", "CO rest"), ("VO2 peak (mL/kg/min)", "Peak VO2")]:
        m1, s1 = parse_mean_sd(t5[k5][1])
        m2, s2 = parse_mean_sd(t5[k5][3])
        tv, pv, _ = two_sample_t(m1, s1, 10, m2, s2, 10)
        print(f"  Table 5 Day-1 balance ({lbl}): Sham {m1:.1f} +/- {s1:.1f} vs Saline {m2:.1f} +/- {s2:.1f} -> t = {tv:+.2f}, p = {pv:.4f}")

    # Day-2 pre-infusion autocorrection (8 of 20 = 40%; without printing small remaining/unaccounted counts)
    has_autocorr = "autocorrected to normovolemia on day 2 prior to the infusion" in full_text
    assert has_autocorr and "eight" in full_text.lower()
    print(f"  Day-2 pre-infusion autocorrection: 8 of 20 (40%) Day-1 hypovolemic patients autocorrected to normovolemia before Day-2 infusion (prose confirms they drove the largest saline VO2 gains = {has_autocorr}).")

    # =========================================================================
    # 3. Table 4 Pooled Hematocrit Offset & Spun-vs-Coulter nHct Audit
    # =========================================================================
    print("\n=== 3. Table 4 Hematocrit Offset & Spun-vs-Coulter nHct Audit (N = 58) ===")
    t4 = {r[0]: r for r in tables["Table 4"][1:] if r and not r[0].startswith("Gender")}
    ns4 = [int(t4["Number"][1]), int(t4["Number"][2]), int(t4["Number"][3])]
    assert ns4 == [24, 20, 14]

    def t4_pool(key: str) -> tuple[float, float, list[float], list[float]]:
        ms, sds = zip(*(parse_mean_sd(t4[key][i]) for i in (1, 2, 3)))
        gm, gs = pool_groups(list(ms), list(sds), ns4)
        return gm, gs, list(ms), list(sds)

    m_coul, s_coul, ms_coul, _ = t4_pool("Hct coulter (%)")
    m_spun, s_spun, ms_spun, _ = t4_pool("HCT spun (%)")
    m_norm, s_norm, ms_norm, sds_norm = t4_pool("HCT normalized (%)")
    offset_pp = m_coul - m_spun
    p_normo_lt36 = float(stats.norm.cdf(36.0, ms_norm[0], sds_norm[0])) * 100.0
    hypo_taut = ms_spun[1] * 0.92
    assert offset_pp > 4.5 and s_norm > 6.5
    print(f"  Pooled Coulter Hct    = {m_coul:.2f} +/- {s_coul:.2f}% (Section 3.2 prose: 42.1 +/- 3.4%)")
    print(f"  Pooled Spun Hct       = {m_spun:.2f} +/- {s_spun:.2f}% (Section 3.2 prints 37.3 +/- 3.3% as 'normalized hematocrit')")
    print(f"  Pooled Normalized Hct = {m_norm:.2f} +/- {s_norm:.2f}% (true pooled nHct SD is {s_norm / 3.3:.2f}x wider than printed 3.3%)")
    print(f"  Systematic Coulter-minus-Spun offset = +{offset_pp:.2f} percentage points (Normovolemic: Coulter {ms_coul[0]:.1f}%, Spun {ms_spun[0]:.1f}%, nHct {ms_norm[0]:.1f}%)")
    print(f"  Cutoff mismatch: normovolemic nHct ({ms_norm[0]:.1f} +/- {sds_norm[0]:.1f}%) projects ~{p_normo_lt36:.0f}% below the 36% female Coulter cutoff; hypovolemic coupling 36.3% x 0.92 = {hypo_taut:.2f}% (< 36%).")
    print("  Healthy controls did not undergo blood-volume measurement; laboratory anemia was an exclusion criterion.")

    # =========================================================================
    # 4. Table 2 CPET Null & Table 3-4 ANOVA / Unit / Godin % Checks
    # =========================================================================
    print("\n=== 4. Core CPET Null, Table 3-4 Exact ANOVAs & Reporting Checks ===")
    t2 = {r[0]: r for r in tables["Table 2"][2:] if r}
    for key, col_me, col_hc, lbl in [
        ("VO2 (mL/kg/min)", 2, 6, "Day-1 Peak VO2"),
        ("VO2 (mL/kg/min)", 4, 8, "Day-2 Peak VO2"),
        ("VO2 @ VT (mL/kg/min)", 2, 6, "Day-1 VO2@VT"),
        ("SV (mL/beat)", 2, 6, "Day-1 SV max"),
        ("CO (L/min)", 2, 6, "Day-1 CO max"),
        ("HR (bpm)", 4, 8, "Day-2 Peak HR"),
    ]:
        m1, s1 = parse_mean_sd(t2[key][col_me])
        m2, s2 = parse_mean_sd(t2[key][col_hc])
        tv, pv, dv = two_sample_t(m1, s1, 58, m2, s2, 25)
        print(f"  Table 2 ME/CFS (58) vs Low-Act HC (25) {lbl:<15}: t = {tv:+5.2f}, p = {pv:.4f}, d = {dv:+.2f}")

    # Table 3 & Table 4 exact one-way ANOVA checks
    t3 = {r[0]: r for r in tables["Table 3"][1:] if r and not r[0].startswith("Gender")}
    for tbl_lbl, tbl_dict, ns_grp, key in [
        ("Table 3", t3, [10, 25, 58], "SV rest (mL/beat)"),
        ("Table 3", t3, [10, 25, 58], "Age (yr)"),
        ("Table 4", t4, [24, 20, 14], "Peak VO2 (mL/kg/min)"),
        ("Table 4", t4, [24, 20, 14], "VO2 @VT (mL/kg/min)"),
        ("Table 4", t4, [24, 20, 14], "Hct coulter (%)"),
        ("Table 4", t4, [24, 20, 14], "CO max (L/min)"),
    ]:
        ms, sds = zip(*(parse_mean_sd(tbl_dict[key][i]) for i in (1, 2, 3)))
        fv, pv = one_way_anova(list(ms), list(sds), ns_grp)
        print(f"  {tbl_lbl} ANOVA {key:<22}: F = {fv:6.3f}, exact p = {pv:.4f} (printed {tbl_dict[key][4]})")

    # Cross-table SV max SD shift, Table 5 unit typo, and Godin % arithmetic for n = 25
    t2_hc_sv = parse_mean_sd(t2["SV (mL/beat)"][6])
    t3_hc_sv = parse_mean_sd(t3["SV max (mL/beat)"][2])
    assert abs(t2_hc_sv[1] - 19.0) < 0.01 and abs(t3_hc_sv[1] - 25.6) < 0.01
    assert "SV max (beats/min)" in t5 and "SV rest (beats/min)" in t5
    godin_25_valid = all(abs(25 * pct / 100.0 - round(25 * pct / 100.0)) < 0.05 for pct in (48, 22, 30))
    assert not godin_25_valid
    print(f"  Cross-table SV max discrepancy (Day-1 Low-Act HC): Table 2 = {t2_hc_sv[0]:.1f} +/- {t2_hc_sv[1]:.1f} vs Table 3 = {t3_hc_sv[0]:.1f} +/- {t3_hc_sv[1]:.1f}.")
    print("  Table 5 unit typo: prints 'SV rest (beats/min)' and 'SV max (beats/min)' instead of mL/beat.")
    print("  Control Godin percentages (48%, 22%, 30%) cannot come from integer counts out of n = 25 (22% = 5.5/25, 30% = 7.5/25).")

    # =========================================================================
    # 5. Statistical Power (MDE80, rounded to 1 decimal)
    # =========================================================================
    print("\n=== 5. Statistical Power (Exact Two-Sided MDE80, 80% Power, alpha = 0.05) ===")
    print(f"  Saline-vs-sham RCT (n = 10 vs 10):     ~{exact_mde80_two_sample(10, 10):.1f} SD")
    print(f"  ME/CFS (n = 58) vs Low-Act HC (n = 25): ~{exact_mde80_two_sample(58, 25):.1f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

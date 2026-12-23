#!/usr/bin/env python3
"""
Standalone public XML and trial-registry audit of Mancini, Brunjes, Cook, Soto,
Blate, Quan, Yamazaki, Norweg, and Natelson, Frontiers in Medicine (Nov 10,
2025; vol. 12, 1669036; DOI 10.3389/fmed.2025.1669036; PMID 41293716;
PMCID PMC12640868; linked NIH grant R01NS117638 / NCT04740736).

Public sources downloaded live:
  - PMC12640868 JATS XML full text (Tables 1-2 and text)
  - ClinicalTrials.gov v2 API JSON for NCT04740736 (linked via R01NS117638)

Verifies directly from the live public files:
  1. Table 1 (57 ME/CFS vs 25 sedentary controls): 0 of 18 objective CPET
     variables pass 5% Benjamini-Hochberg false-discovery rate (FDR) under
     Student equal-variance (min q = 0.384) or Welch (min q = 0.158) t-tests;
     only Peak HR is nominal (p = 0.030). Only subjective Borg perceived
     exertion passes 5% FDR (VT p = 2.2e-5; Peak p = 2.9e-4).
  2. Table 2 ME/CFS weighted-mean arithmetic (All n = 57 vs 39 No-HV + 18 HV):
     three continuous rows fail exact weighted-mean arithmetic outside rounding
     bounds: VE/VCO2 slope (30.18 implied vs printed 29.2, min gap 0.88),
     25 W PetCO2 (37.75 vs 37.2, min gap 0.45), and RER at rest (0.943 vs 0.91,
     min gap 0.023; pooled SD 0.168 vs printed 0.12). Rest PetCO2 Table 2
     subgroups (33.71) also conflict with Table 1 (34.2) and Results prose
     (36.9 and 28.3 -> 34.18).
  3. Table 1 vs Table 2 cohort & prose contradictions: identical 25 controls
     print different Rest PetCO2 (34.3 +/- 6.0 vs 34.0 +/- 5.5) and VE/VCO2
     slope (27.2 +/- 3.7 vs 27.7 +/- 3.4); Abstract writes 40 non-HV (vs 39 in
     Table 2) and 17 DB (vs 16 in Table 2).
  4. Methodological & trial-reporting audit: circular HV-defining tests in
     Table 2, no assessor blinding or inter-rater reliability for visual
     dysfunctional-breathing scoring, omitted Day-2 numeric CPET tables, and
     uncited linked saline randomized trial NCT04740736 (actual N = 106).

Privacy & scope: Summary-table audit only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python mancini-2025-front-med-cpet-hyperventilation/reproduce.py
  OMP_NUM_THREADS=1 python mancini-2025-front-med-cpet-hyperventilation/reproduce.py --cache-dir /path/to/cache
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

from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "mancini-2025-front-med-cpet-hyperventilation"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12640868&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12640868/fullTextXML",
]
CTGOV_URLS = [
    "https://clinicaltrials.gov/api/v2/studies/NCT04740736",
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


def download_with_fallback(
    urls: list[str], dest: Path, expect_json: bool = False, timeout: int = 60
) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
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


def parse_mean_sd(cell: str) -> tuple[float, float | None, int]:
    cell_clean = cell.replace("^", "").replace("*", "").strip()
    m = re.match(r"(\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", cell_clean)
    if m:
        dec = len(m.group(1).split(".")[1]) if "." in m.group(1) else 0
        return float(m.group(1)), float(m.group(2)), dec
    m2 = re.match(r"(\d+(?:\.\d+)?)$", cell_clean)
    if m2:
        dec = len(m2.group(1).split(".")[1]) if "." in m2.group(1) else 0
        return float(m2.group(1)), None, dec
    raise ValueError(f"Cannot parse mean/SD from: {cell!r}")


def two_sample_t(m1: float, s1: float, n1: int, m2: float, s2: float, n2: int) -> tuple[float, float, float, float]:
    df_eq = n1 + n2 - 2
    sp2 = ((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / df_eq
    t_eq = (m1 - m2) / math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    p_eq = float(2.0 * stats.t.sf(abs(t_eq), df_eq))
    v1, v2 = (s1 * s1) / n1, (s2 * s2) / n2
    t_w = (m1 - m2) / math.sqrt(v1 + v2)
    df_w = ((v1 + v2) ** 2) / ((v1 * v1) / (n1 - 1) + (v2 * v2) / (n2 - 1))
    p_w = float(2.0 * stats.t.sf(abs(t_w), df_w))
    return t_eq, p_eq, t_w, p_w


def weighted_mean_check(
    all_m: float, all_d: int, nohv_m: float, nohv_d: int, hv_m: float, hv_d: int, n1: int = 39, n2: int = 18
) -> tuple[float, bool, float]:
    n = n1 + n2
    exact = (n1 * nohv_m + n2 * hv_m) / n
    e1 = 0.5 * (10 ** (-nohv_d))
    e2 = 0.5 * (10 ** (-hv_d))
    ea = 0.5 * (10 ** (-all_d))
    w_lo = (n1 * (nohv_m - e1) + n2 * (hv_m - e2)) / n
    w_hi = (n1 * (nohv_m + e1) + n2 * (hv_m + e2)) / n
    a_lo, a_hi = all_m - ea, all_m + ea
    compatible = not (w_hi < a_lo or w_lo > a_hi)
    gap = 0.0 if compatible else (w_lo - a_hi if w_lo > a_hi else a_lo - w_hi)
    return exact, compatible, gap


def pooled_sd(m1: float, s1: float, n1: int, m2: float, s2: float, n2: int) -> float:
    n = n1 + n2
    mw = (n1 * m1 + n2 * m2) / n
    ss = (n1 - 1) * (s1 ** 2) + (n2 - 1) * (s2 ** 2) + n1 * ((m1 - mw) ** 2) + n2 * ((m2 - mw) ** 2)
    return math.sqrt(ss / (n - 1))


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
        description="Reproduce Mancini et al. (Front Med 2025) 2-day CPET hyperventilation audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12640868 JATS XML and ClinicalTrials.gov NCT04740736 JSON...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12640868.xml")
    nct_path = download_with_fallback(CTGOV_URLS, cache / "NCT04740736.json", expect_json=True)

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    nct = json.loads(nct_path.read_text(encoding="utf-8"))

    # =========================================================================
    # 1. Live Table 1 Parse & 5% BH-FDR Across 18 Objective CPET Parameters
    # =========================================================================
    n_me, n_hc = 57, 25
    t1_items: list[dict] = []
    timepoints = ("Rest", "VT", "Peak")
    for tr in root.findall(".//table-wrap[@id='tab1']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if len(vals) < 7:
            continue
        param = vals[0]
        is_obj = not param.lower().startswith("borg")
        for idx_tp, tp in enumerate(timepoints):
            c_me = vals[1 + idx_tp]
            c_hc = vals[4 + idx_tp]
            if not c_me or not c_hc:
                continue
            m1, s1, _ = parse_mean_sd(c_me)
            m2, s2, _ = parse_mean_sd(c_hc)
            assert s1 is not None and s2 is not None
            t_eq, p_eq, t_w, p_w = two_sample_t(m1, s1, n_me, m2, s2, n_hc)
            t1_items.append(
                {
                    "label": f"{param} @ {tp}",
                    "is_objective": is_obj,
                    "me": (m1, s1),
                    "hc": (m2, s2),
                    "p_eq": p_eq,
                    "p_w": p_w,
                }
            )

    obj_items = [x for x in t1_items if x["is_objective"]]
    borg_items = [x for x in t1_items if not x["is_objective"]]
    assert len(obj_items) == 18 and len(borg_items) == 2

    _, q_obj_eq, _, _ = multipletests([x["p_eq"] for x in obj_items], method="fdr_bh")
    _, q_obj_w, _, _ = multipletests([x["p_w"] for x in obj_items], method="fdr_bh")
    _, q_all_eq, _, _ = multipletests([x["p_eq"] for x in t1_items], method="fdr_bh")

    n_obj_fdr_eq = int(sum(q < 0.05 for q in q_obj_eq))
    n_obj_fdr_w = int(sum(q < 0.05 for q in q_obj_w))
    n_obj_nom = int(sum(x["p_eq"] < 0.05 for x in obj_items))
    assert n_obj_fdr_eq == 0 and n_obj_fdr_w == 0 and n_obj_nom == 1

    print("\n=== 1. Table 1 CPET Audit (57 ME/CFS vs 25 Sedentary Controls) ===")
    print(
        f"  Objective CPET variables (18): {n_obj_nom}/18 nominal p < 0.05 (Peak HR only); "
        f"{n_obj_fdr_eq}/18 pass 5% BH-FDR (Student min q = {min(q_obj_eq):.4f}; Welch min q = {min(q_obj_w):.4f})"
    )
    peak_hr = [x for x in obj_items if "HR (bpm) @ Peak" in x["label"]][0]
    print(
        f"  Peak HR: ME/CFS {peak_hr['me'][0]:.0f} +/- {peak_hr['me'][1]:.0f} vs "
        f"HC {peak_hr['hc'][0]:.0f} +/- {peak_hr['hc'][1]:.0f} bpm "
        f"(Student p = {peak_hr['p_eq']:.4f}, Welch p = {peak_hr['p_w']:.4f})"
    )
    for b, qv in zip(borg_items, q_all_eq[-2:]):
        print(
            f"  Subjective {b['label']}: ME/CFS {b['me'][0]:.1f} vs HC {b['hc'][0]:.1f} "
            f"(Student p = {b['p_eq']:.2e}, q_all20 = {qv:.4f})"
        )

    # =========================================================================
    # 2. Live Table 2 ME/CFS Weighted-Mean & Pooled-SD Arithmetic Checks
    # =========================================================================
    t2_me: dict[str, list[str]] = {}
    t2_hc_cont: dict[str, str] = {}
    in_ctrl = False
    for tr in root.findall(".//table-wrap[@id='tab2']//tbody/tr"):
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
        if not vals:
            continue
        if "sedentary controls" in vals[0].lower():
            in_ctrl = True
            continue
        if not in_ctrl and len(vals) >= 4:
            t2_me[vals[0]] = vals[1:4]
        elif in_ctrl and len(vals) >= 2 and vals[0] in ("Rest PetCO2", "25 W PetCO2", "VE/VCO2 slope"):
            # Only store full-cohort (n=25) continuous means; never touch small control counts
            t2_hc_cont[vals[0]] = vals[1]

    n_all_me, n_nohv, n_hv = int(t2_me["Number"][0]), int(t2_me["Number"][1]), int(t2_me["Number"][2])
    assert (n_all_me, n_nohv, n_hv) == (57, 39, 18)

    print("\n=== 2. Table 2 ME/CFS Weighted-Mean Arithmetic (39 No-HV + 18 HV = 57) ===")
    n_fail = 0
    for row_key in ("VE/VCO2 slope", "25 W PetCO2", "RER @rest", "Rest PetCO2"):
        am, asd, ad = parse_mean_sd(t2_me[row_key][0])
        m1, s1, d1 = parse_mean_sd(t2_me[row_key][1])
        m2, s2, d2 = parse_mean_sd(t2_me[row_key][2])
        wm, compat, gap = weighted_mean_check(am, ad, m1, d1, m2, d2, n_nohv, n_hv)
        if not compat:
            n_fail += 1
        extra = ""
        if row_key == "RER @rest" and asd is not None and s1 is not None and s2 is not None:
            psd = pooled_sd(m1, s1, n_nohv, m2, s2, n_hv)
            extra = f" | pooled SD = {psd:.3f} vs printed {asd:.2f}"
        print(
            f"  {row_key:15s}: printed All = {am:6.2f} | implied (39*No-HV + 18*HV)/57 = {wm:7.3f} | "
            f"compatible = {compat} (min gap outside rounding = {gap:.3f}){extra}"
        )
    assert n_fail == 3

    # Cross-check Rest PetCO2 prose vs Table 1 (34.2) vs Table 2 subgroups (33.71)
    wm_t1_vs_t2, compat_t1, gap_t1 = weighted_mean_check(34.2, 1, 36.3, 1, 28.1, 1, 39, 18)
    wm_prose, compat_prose, _ = weighted_mean_check(34.2, 1, 36.9, 1, 28.3, 1, 39, 18)
    assert not compat_t1 and compat_prose
    print(
        f"  Rest PetCO2 cross-check: Table 1 (34.2) vs Table 2 subgroups -> {wm_t1_vs_t2:.2f} (gap {gap_t1:.2f}); "
        f"Results prose subgroups (36.9 & 28.3) -> {wm_prose:.2f} (matches Table 1)"
    )

    # =========================================================================
    # 3. Table 1 vs Table 2 Cohort Discrepancies & Prose Count Conflicts
    # =========================================================================
    print("\n=== 3. Table 1 vs Table 2 & Prose Contradictions ===")
    t1_hc_pet = [x for x in obj_items if "PetCO2 (mm Hg) @ Rest" in x["label"]][0]["hc"]
    t1_hc_ve = [x for x in obj_items if "VE/VCO2 slope @ Peak" in x["label"]][0]["hc"]
    print(
        f"  Controls (n = 25) Rest PetCO2: Table 1 = {t1_hc_pet[0]:.1f} +/- {t1_hc_pet[1]:.1f} "
        f"vs Table 2 = {t2_hc_cont['Rest PetCO2']}"
    )
    print(
        f"  Controls (n = 25) VE/VCO2:     Table 1 = {t1_hc_ve[0]:.1f} +/- {t1_hc_ve[1]:.1f} "
        f"vs Table 2 = {t2_hc_cont['VE/VCO2 slope']}"
    )
    has_abs_40 = "40 non-hyperventilators" in full_text
    has_abs_17 = "(n = 17) of the 40 non-hyperventilators" in full_text
    assert has_abs_40 and has_abs_17
    print(
        f"  Prose vs Table 2 ME/CFS counts: Abstract prints 40 non-HV (vs 39 in Table 2) and 17 DB (vs 16 in Table 2)."
    )
    _, p_godin_eq, _, p_godin_w = two_sample_t(27.7, 35.5, 57, 13.5, 14.4, 25)
    print(
        f"  Godin activity score (ME/CFS 27.7 +/- 35.5 vs HC 13.5 +/- 14.4): "
        f"printed p = 0.22 vs Student p = {p_godin_eq:.4f}, Welch p = {p_godin_w:.4f}"
    )

    # =========================================================================
    # 4. Methodological Audit & Linked Uncited RCT NCT04740736
    # =========================================================================
    print("\n=== 4. Methodological Audit & Linked ClinicalTrials.gov Record NCT04740736 ===")
    has_blinding = bool(re.search(r"\b(blind|blinded|blinding|masked|masking)\b", full_text, re.I))
    has_irr = bool(re.search(r"\b(inter-?rater|kappa|intraclass)\b", full_text, re.I))
    has_grant = "NS117638" in full_text
    cites_nct = "NCT04740736" in full_text
    cites_saline = bool(re.search(r"\b(saline|sham|blood volume|randomiz)\b", full_text, re.I))
    assert (not has_blinding) and (not has_irr) and has_grant and (not cites_nct) and (not cites_saline)

    id_mod = nct["protocolSection"]["identificationModule"]
    sec_ids = [s.get("id", "") for s in id_mod.get("secondaryIdInfos", [])]
    nct_enroll = nct["protocolSection"]["designModule"]["enrollmentInfo"]["count"]
    nct_type = nct["protocolSection"]["designModule"]["studyType"]
    nct_status = nct["protocolSection"]["statusModule"]["overallStatus"]
    assert any("NS117638" in s for s in sec_ids) and nct_enroll == 106

    print(
        f"  Visual DB scoring mentions blinding: {has_blinding} | inter-rater reliability: {has_irr}"
    )
    print(
        f"  Paper cites grant NS117638: {has_grant} | cites NCT04740736: {cites_nct} | mentions saline/sham/blood volume: {cites_saline}"
    )
    print(
        f"  Live NCT04740736: secondary IDs = {sec_ids} | type = {nct_type} | status = {nct_status} | actual enrollment = {nct_enroll}"
    )

    mde_nom = exact_mde80_two_sample(n_me, n_hc, alpha=0.05)
    mde_bonf = exact_mde80_two_sample(n_me, n_hc, alpha=0.05 / 18.0)
    print(
        f"  Statistical power (57 vs 25, two-sided MDE80): nominal alpha = 0.05 -> {mde_nom:.2f} SD; Bonferroni (18) -> {mde_bonf:.2f} SD"
    )
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

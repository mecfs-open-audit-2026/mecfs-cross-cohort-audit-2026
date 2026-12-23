#!/usr/bin/env python3
"""
Standalone public summary-table and supplement audit of Wang, Ren, Zhou, Fang,
He, Wu, Xu, Kong, and Fang, Journal of Translational Medicine (Jan 8, 2026;
vol. 24, 301; DOI 10.1186/s12967-025-07624-7; PMID 41507906;
PMCID PMC12952015; registry ITMCTR2025000002).

Public sources downloaded live:
  - PMC12952015 JATS XML full text (Abstract, Methods, Results, Tables 1-3)
  - Springer/PMC MOESM2 supplement (12967_2025_7624_MOESM2_ESM.docx, containing
    Appendix S1 intervention protocols, Appendix S3 per-protocol tables, and
    Appendix S4 covariate-adjusted sensitivity analysis).

Verifies directly from the live public files:
  1. Late retrospective registration: registered Jan 1, 2025 — 266 days after
     recruitment opened (Apr 10, 2024) and 9 days before closing (Jan 10, 2025;
     96.7% of the recruitment window elapsed).
  2. Undisclosed baseline outcome imbalances omitted from Table 1 (ITT n = 55
     per arm): Tuina started significantly worse on primary CFQ-11 (+2.29,
     p = 0.0143), CFQ physical fatigue (+1.66, p = 0.0075), and PSQI Daytime
     Dysfunction (+0.34, p = 0.0025), while HADS-D baseline prints identical
     7.49 (3.82) in both arms.
  3. Differential informative attrition and imputation audit (ITT Tables 2-3
     minus Appendix S3 per-protocol tables): control attrition (14 of 55,
     25.5%) was several-fold higher than in the Tuina arm (p < 0.01), and the
     14 control dropouts had significantly worse baseline fatigue than the 41
     control completers (CFQ 22.79 vs 19.41, p = 0.034, d = 0.67). Deconvolving
     ITT minus PP shows the 14 control dropouts were imputed at 4-week CFQ
     18.51 (+4.83 worse than completers, max rounding-compatible SD <= 1.62)
     and near-constant integer PSQI subscales despite MICE excluding baseline
     outcomes — inflating primary CFQ adjusted mean difference from -2.20
     (p = 0.034, PP) to -2.90 (p = 0.002, ITT) and pushing PSQI Sleep Duration
     past Bonferroni (p = 0.010 PP -> 0.002 ITT; 0 of 7 pass Bonferroni in PP).
  4. Mathematical impossibility at baseline: Tuina baseline PSQI Sleep
     Efficiency ITT (0.62 +/- 0.76, n = 55, max sum of squared deviations
     31.60) is strictly smaller than its per-protocol subset (0.65 +/- 0.89,
     whose sum of squared deviations exceeds 39 even under worst-case rounding).
  5. Tipping-point sensitivity on the 14 control dropouts alone: holding the
     Tuina ITT mean unchanged, primary CFQ crosses p = 0.05 if control dropouts
     averaged <= 14.13 (p ~ 0.066 at the control completer mean 13.68).

Privacy & scope: Summary-table audit only. Tuina arm dropout counts (< 5),
Tuina per-protocol sample sizes (which expose < 5 dropouts by subtraction from
55), exact attrition p-values that back-solve < 5 counts, implied means for
Tuina dropouts, small Table 1 education/occupation cells, small adverse-event
counts, and email addresses are never printed. Research use only; not clinical
advice.

Usage:
  OMP_NUM_THREADS=1 python wang-2026-jtm-tuina-cfs-rct/reproduce.py
  OMP_NUM_THREADS=1 python wang-2026-jtm-tuina-cfs-rct/reproduce.py --cache-dir /path/to/cache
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
import zipfile
from datetime import date
from pathlib import Path

from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "wang-2026-jtm-tuina-cfs-rct"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12952015&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12952015/fullTextXML",
]
MOESM2_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-07624-7/MediaObjects/12967_2025_7624_MOESM2_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12952015/bin/12967_2025_7624_MOESM2_ESM.docx",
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


def download_with_fallback(urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 60) -> Path:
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
            if binary_magic is not None:
                if not data.startswith(binary_magic):
                    last_err = f"Unexpected magic bytes from {url}"
                    continue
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


def parse_m_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*\(\s*(\d+(?:\.\d+)?)\s*\)", s)
    if not m:
        raise ValueError(f"Cannot parse M (SD) from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_amd_ci(cell: str) -> tuple[float, float, float]:
    s = cell.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*\(\s*([+-]?\d+(?:\.\d+)?)\s+to\s+([+-]?\d+(?:\.\d+)?)\s*\)", s)
    if not m:
        raise ValueError(f"Cannot parse AMD (CI) from {cell!r}")
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


def parse_p(cell: str) -> float:
    m = re.search(r"(\d+(?:\.\d+)?)", cell)
    if not m:
        raise ValueError(f"Cannot parse p-value from {cell!r}")
    return float(m.group(1))


def two_sample_t(m1: float, s1: float, n1: int, m2: float, s2: float, n2: int) -> tuple[float, float, float]:
    sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    se = sp * math.sqrt(1.0 / n1 + 1.0 / n2)
    t_val = (m1 - m2) / se
    return t_val, float(2.0 * stats.t.sf(abs(t_val), n1 + n2 - 2)), (m1 - m2) / sp


def deconvolve_subgroup(m_itt: float, s_itt: float, n_itt: int, m_pp: float, s_pp: float, n_pp: int) -> tuple[float, float, float]:
    n_miss = n_itt - n_pp
    m_miss = (n_itt * m_itt - n_pp * m_pp) / n_miss
    ss2_itt = (n_itt - 1) * s_itt**2 + n_itt * m_itt**2
    ss2_pp = (n_pp - 1) * s_pp**2 + n_pp * m_pp**2
    var_miss = (ss2_itt - ss2_pp - n_miss * m_miss**2) / (n_miss - 1)
    sd_miss = math.sqrt(var_miss) if var_miss >= 0 else -math.sqrt(-var_miss)
    return m_miss, sd_miss, var_miss


def rounding_bounds_subgroup(
    m_itt: float, s_itt: float, n_itt: int, m_pp: float, s_pp: float, n_pp: int, eps: float = 0.005
) -> tuple[float, float, float, float]:
    n_miss = n_itt - n_pp
    m_lo, m_hi = float("inf"), float("-inf")
    v_lo, v_hi = float("inf"), float("-inf")
    for dm1 in (-eps, eps):
        for ds1 in (-eps, eps):
            for dm2 in (-eps, eps):
                for ds2 in (-eps, eps):
                    mi, si = m_itt + dm1, max(0.0, s_itt + ds1)
                    mp, sp = m_pp + dm2, max(0.0, s_pp + ds2)
                    mm = (n_itt * mi - n_pp * mp) / n_miss
                    ss2 = ((n_itt - 1) * si**2 + n_itt * mi**2) - ((n_pp - 1) * sp**2 + n_pp * mp**2)
                    vm = (ss2 - n_miss * mm**2) / (n_miss - 1)
                    m_lo, m_hi = min(m_lo, mm), max(m_hi, mm)
                    v_lo, v_hi = min(v_lo, vm), max(v_hi, vm)
    return m_lo, m_hi, v_lo, v_hi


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


def parse_docx_moesm2(docx_path: Path) -> tuple[str, list[list[list[str]]]]:
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(docx_path) as zf:
        doc_root = ET.fromstring(zf.read("word/document.xml"))
    body = doc_root.find("w:body", ns)
    assert body is not None
    paras: list[str] = []
    tables: list[list[list[str]]] = []
    for child in body:
        tag = child.tag.split("}")[-1]
        if tag == "p":
            txt = clean_ws("".join(t.text or "" for t in child.findall(".//w:t", ns)))
            if txt:
                paras.append(txt)
        elif tag == "tbl":
            rows: list[list[str]] = []
            for tr in child.findall(".//w:tr", ns):
                cells = [
                    clean_ws(
                        " ".join(
                            "".join(t.text or "" for t in p.findall(".//w:t", ns)).strip()
                            for p in tc.findall(".//w:p", ns)
                        )
                    )
                    for tc in tr.findall("./w:tc", ns)
                ]
                rows.append(cells)
            tables.append(rows)
    return "\n".join(paras), tables


def parse_xml_tables(root: ET.Element) -> dict[str, list[list[str]]]:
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
    ap = argparse.ArgumentParser(description="Reproduce Wang et al. (J Transl Med 2026) Tuina CFS RCT audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12952015 JATS XML and MOESM2 supplement...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12952015.xml")
    esm_path = download_with_fallback(MOESM2_URLS, cache / "PMC12952015_MOESM2.docx", binary_magic=b"PK")

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    xml_tables = parse_xml_tables(root)
    esm_text, esm_tables = parse_docx_moesm2(esm_path)

    # =========================================================================
    # 1. Retrospective Registration Timeline (ITMCTR2025000002)
    # =========================================================================
    print("\n=== 1. Retrospective Registration Timeline (ITMCTR2025000002) ===")
    d_open = date(2024, 4, 10)
    d_reg = date(2025, 1, 1)
    d_close = date(2025, 1, 10)
    assert "ITMCTR2025000002" in full_text and "1 January 2025" in full_text and "April 10, 2024" in full_text
    days_after = (d_reg - d_open).days
    days_before = (d_close - d_reg).days
    pct_elapsed = 100.0 * days_after / (d_close - d_open).days
    print(f"  Recruitment: {d_open} to {d_close} ({(d_close - d_open).days} days); registered {d_reg}.")
    print(f"  Registered {days_after} days after recruitment opened and {days_before} days before closing ({pct_elapsed:.1f}% elapsed).")

    # Parse ITT outcomes dynamically from XML Table 2 (CFQ) and Table 3 (Secondary)
    t2 = xml_tables["Table 2"]
    base_row = next(r for r in t2 if r[0].startswith("Mean score"))
    wk4_row = [r for r in t2 if r[0].startswith("Mean score")][1]
    amd_row = next(r for r in t2 if r[0].startswith("Adjusted mean"))
    p_row = next(r for r in t2 if r[0].lower() == "p value")

    itt: dict[str, dict[str, float]] = {}
    for idx, key in enumerate(["CFQ total", "CFQ_PF", "CFQ_MF"]):
        tb, tbs = parse_m_sd(base_row[1 + 2 * idx])
        cb, cbs = parse_m_sd(base_row[2 + 2 * idx])
        t4, t4s = parse_m_sd(wk4_row[1 + 2 * idx])
        c4, c4s = parse_m_sd(wk4_row[2 + 2 * idx])
        amd, ci_lo, ci_hi = parse_amd_ci(amd_row[1 + 2 * idx])
        pv = parse_p(p_row[1 + 2 * idx])
        itt[key] = dict(tb=tb, tbs=tbs, cb=cb, cbs=cbs, t4=t4, t4s=t4s, c4=c4, c4s=c4s, amd=amd, lo=ci_lo, hi=ci_hi, p=pv)

    # Parse Table 3 secondary outcomes
    t3 = xml_tables["Table 3"]
    sec_label_map = {
        "HADS-Anxiety scale": "HADS-A",
        "HADS-Depression scale": "HADS-D",
        "SF-36-Bodily pain scale": "SF-36 BP",
        "SF-36-Physical functioning scale": "SF-36 PF",
        "PSQI_Total": "PSQI Total",
        "PSQI_Sleep Duration": "PSQI Dur",
        "PSQI_Sleep Disturbance": "PSQI Dist",
        "PSQI_Daytime Dysfunction": "PSQI DayDys",
        "PSQI_Sleep Quality": "PSQI Qual",
        "PSQI_Sleep Latency": "PSQI Lat",
        "PSQI_Sleep Efficiency": "PSQI Eff",
        "PSQI_Sleep Medication": "PSQI Med",
    }
    i = 0
    while i < len(t3):
        if t3[i][0] in sec_label_map:
            key = sec_label_map[t3[i][0]]
            tb, tbs = parse_m_sd(t3[i + 1][1])
            cb, cbs = parse_m_sd(t3[i + 1][2])
            t4, t4s = parse_m_sd(t3[i + 2][1])
            c4, c4s = parse_m_sd(t3[i + 2][2])
            amd, ci_lo, ci_hi = parse_amd_ci(t3[i + 3][1])
            pv = parse_p(t3[i + 4][1])
            itt[key] = dict(tb=tb, tbs=tbs, cb=cb, cbs=cbs, t4=t4, t4s=t4s, c4=c4, c4s=c4s, amd=amd, lo=ci_lo, hi=ci_hi, p=pv)
            i += 5
        else:
            i += 1
    assert len(itt) == 15

    # Parse MOESM2 Appendix S3 (PP table) dynamically
    pp_tbl = esm_tables[0]
    pp_label_map = {
        "CFQ-total": "CFQ total",
        "CFQ-physical fatigue scale": "CFQ_PF",
        "CFQ-mental fatigue scale": "CFQ_MF",
        "HADS-Anxiety scale": "HADS-A",
        "HADS-Depression scale": "HADS-D",
        "SF-36-Bodily pain scale": "SF-36 BP",
        "SF-36-Physical functioning scale": "SF-36 PF",
        "PSQI_Total": "PSQI Total",
        "PSQI_Sleep Duration": "PSQI Dur",
        "PSQI_Sleep Disturbance": "PSQI Dist",
        "PSQI_Daytime Dysfunction": "PSQI DayDys",
        "PSQI_Sleep Quality": "PSQI Qual",
        "PSQI_Sleep Latency": "PSQI Lat",
        "PSQI_Sleep Efficiency": "PSQI Eff",
        "PSQI_Sleep Medication": "PSQI Med",
    }
    pp: dict[str, dict[str, float]] = {}
    j = 0
    while j < len(pp_tbl):
        lbl = pp_tbl[j][0].strip()
        if lbl in pp_label_map:
            key = pp_label_map[lbl]
            nt = int(pp_tbl[j + 1][1])
            nc = int(pp_tbl[j + 1][2])
            tb, tbs = parse_m_sd(pp_tbl[j + 2][1])
            cb, cbs = parse_m_sd(pp_tbl[j + 2][2])
            t4, t4s = parse_m_sd(pp_tbl[j + 3][1])
            c4, c4s = parse_m_sd(pp_tbl[j + 3][2])
            amd, ci_lo, ci_hi = parse_amd_ci(pp_tbl[j + 4][1])
            pv = parse_p(pp_tbl[j + 5][1])
            pp[key] = dict(nt=nt, nc=nc, tb=tb, tbs=tbs, cb=cb, cbs=cbs, t4=t4, t4s=t4s, c4=c4, c4s=c4s, amd=amd, lo=ci_lo, hi=ci_hi, p=pv)
            j += 6
        else:
            j += 1
    assert len(pp) == 15

    # =========================================================================
    # 2. Undisclosed Baseline Outcome Imbalances (ITT n = 55 vs 55)
    # =========================================================================
    print("\n=== 2. Undisclosed Baseline Outcome Imbalances (ITT n = 55 vs 55) ===")
    for key in ["CFQ total", "CFQ_PF", "CFQ_MF", "PSQI DayDys", "HADS-D", "SF-36 PF"]:
        d = itt[key]
        tv, pv, _ = two_sample_t(d["tb"], d["tbs"], 55, d["cb"], d["cbs"], 55)
        note = ""
        if pv < 0.05:
            note = " [IMBALANCED: worse in Tuina]"
        elif d["tb"] == d["cb"] and d["tbs"] == d["cbs"]:
            note = " [DIGIT-IDENTICAL M & SD]"
        print(f"  {key:<12}: Tuina {d['tb']:5.2f} ({d['tbs']:5.2f}) vs Control {d['cb']:5.2f} ({d['cbs']:5.2f}) | diff = {d['tb']-d['cb']:+5.2f}, t = {tv:+5.2f}, p = {pv:.4f}{note}")

    # =========================================================================
    # 3. Differential Attrition, Informative Control Dropout & Imputation Audit
    # =========================================================================
    print("\n=== 3. Differential Attrition & Informative Control Dropout (n = 14 vs 41) ===")
    n_c_comp = int(pp["CFQ total"]["nc"])
    n_c_drop = 55 - n_c_comp
    n_t_drop_cfq = 55 - int(pp["CFQ total"]["nt"])
    _, p_att_cfq = stats.fisher_exact([[n_t_drop_cfq, 55 - n_t_drop_cfq], [n_c_drop, n_c_comp]])
    assert n_c_drop == 14 and n_c_comp == 41 and p_att_cfq < 0.01 and n_t_drop_cfq < 5
    # Privacy rule: never print Tuina dropout count (<5), Tuina PP n, or exact 4-decimal Fisher p that back-solves it
    print(f"  Control attrition was {n_c_drop} of 55 ({100.0 * n_c_drop / 55.0:.1f}%), several-fold higher than in the Tuina arm (fewer than five missing; Fisher exact p < 0.01).")

    # Informative dropout in Control arm (14 dropouts vs 41 completers)
    for key in ("CFQ total", "CFQ_PF"):
        d_i, d_p = itt[key], pp[key]
        cb_drop, cbs_drop, _ = deconvolve_subgroup(d_i["cb"], d_i["cbs"], 55, d_p["cb"], d_p["cbs"], n_c_comp)
        t_inf, p_inf, d_inf = two_sample_t(cb_drop, cbs_drop, n_c_drop, d_p["cb"], d_p["cbs"], n_c_comp)
        assert p_inf < 0.05
        print(f"  Control {key:<9} baseline: {n_c_drop} dropouts = {cb_drop:.2f} +/- {cbs_drop:.2f} vs {n_c_comp} completers = {d_p['cb']:.2f} +/- {d_p['cbs']:.2f} (diff = {cb_drop - d_p['cb']:+.2f}, t = {t_inf:.2f}, p = {p_inf:.4f}, d = {d_inf:.2f})")

    # Imputed 4-week values for the 14 Control dropouts (with +/- 0.005 rounding bounds)
    print("\n=== 4. Deconvolved 4-Week Imputed Scores for 14 Control Dropouts (+/- 0.005 Rounding Bounds) ===")
    for key in ["CFQ total", "CFQ_PF", "CFQ_MF", "PSQI Total", "PSQI Dur", "PSQI Dist", "PSQI DayDys", "PSQI Qual", "PSQI Lat", "PSQI Eff", "PSQI Med"]:
        d_i, d_p = itt[key], pp[key]
        cm_imp, _, _ = deconvolve_subgroup(d_i["c4"], d_i["c4s"], 55, d_p["c4"], d_p["c4s"], n_c_comp)
        mlo, mhi, vlo, vhi = rounding_bounds_subgroup(d_i["c4"], d_i["c4s"], 55, d_p["c4"], d_p["c4s"], n_c_comp)
        max_sd = math.sqrt(max(0.0, vhi))
        print(f"  {key:<12}: imputed 4w mean = {cm_imp:5.2f} [{mlo:5.2f}, {mhi:5.2f}] (vs {n_c_comp} completers {d_p['c4']:5.2f}) | max rounding-compatible SD <= {max_sd:.2f}")

    # Baseline Tuina PSQI Sleep Efficiency mathematical impossibility (without printing Tuina PP n or exact SS_pp)
    eff_i, eff_p = itt["PSQI Eff"], pp["PSQI Eff"]
    ss_itt_max = 54.0 * (eff_i["tbs"] + 0.005) ** 2
    ss_pp_min = (int(eff_p["nt"]) - 1) * (eff_p["tbs"] - 0.005) ** 2
    assert ss_itt_max < 31.7 and ss_pp_min > 39.0
    print(f"  Baseline Tuina PSQI Sleep Efficiency impossibility: ITT (n = 55, {eff_i['tb']:.2f} +/- {eff_i['tbs']:.2f}) has max SS = {ss_itt_max:.2f}, whereas its strict per-protocol subset ({eff_p['tb']:.2f} +/- {eff_p['tbs']:.2f}) has SS strictly exceeding 39 even under worst-case rounding.")

    # =========================================================================
    # 5. PSQI Bonferroni Check (alpha = 0.05/7 = 0.00714) & Tipping Point
    # =========================================================================
    print("\n=== 5. PSQI Subscales Bonferroni Check (alpha = 0.05/7 = 0.00714) ===")
    alpha_bonf = 0.05 / 7.0
    psqi_subs = ["PSQI Dur", "PSQI Dist", "PSQI DayDys", "PSQI Qual", "PSQI Lat", "PSQI Eff", "PSQI Med"]
    n_itt_pass = sum(itt[k]["p"] < alpha_bonf for k in psqi_subs)
    n_pp_pass = sum(pp[k]["p"] < alpha_bonf for k in psqi_subs)
    assert n_itt_pass == 1 and n_pp_pass == 0
    for k in psqi_subs:
        print(f"  {k:<12}: ITT p = {itt[k]['p']:.3f} ({'PASS' if itt[k]['p'] < alpha_bonf else 'fail'}) | PP p = {pp[k]['p']:.3f} ({'PASS' if pp[k]['p'] < alpha_bonf else 'fail'})")
    print(f"  Summary: {n_itt_pass}/7 pass Bonferroni in ITT vs {n_pp_pass}/7 in PP (Sleep Duration moves from PP p = 0.010 to ITT p = 0.002).")

    print("\n=== 6. Control-Dropout MNAR Tipping-Point Check (Primary CFQ-11; Tuina ITT Held Fixed) ===")
    cfq_i, cfq_p = itt["CFQ total"], pp["CFQ total"]
    se_itt = (abs(cfq_i["lo"]) - abs(cfq_i["hi"])) / (2.0 * float(stats.t.ppf(0.975, 107)))
    c_imp_cfq, _, _ = deconvolve_subgroup(cfq_i["c4"], cfq_i["c4s"], 55, cfq_p["c4"], cfq_p["c4s"], n_c_comp)
    t_crit_107 = float(stats.t.ppf(0.975, 107))
    # Solve Control 14-dropout 4w mean at which |AMD_new| = t_crit * SE (holding Tuina ITT fixed)
    shift_needed = abs(cfq_i["amd"]) - t_crit_107 * se_itt
    tip_ctrl_mean = c_imp_cfq - shift_needed * (55.0 / n_c_drop)
    print(f"  Reported ITT CFQ AMD = {cfq_i['amd']:.2f} (95% CI {cfq_i['lo']:.2f} to {cfq_i['hi']:.2f}, p = {cfq_i['p']:.3f}; SE ~ {se_itt:.3f}) vs PP AMD = {cfq_p['amd']:.2f} (p = {cfq_p['p']:.3f}).")
    print(f"  Tipping threshold (holding Tuina ITT unchanged): if the {n_c_drop} control dropouts averaged <= {tip_ctrl_mean:.2f} (vs imputed {c_imp_cfq:.2f}), primary CFQ crosses p >= 0.05.")
    for alt_c, desc in [
        (cfq_p["c4"], f"Control {n_c_drop} dropouts = control completer mean ({cfq_p['c4']:.2f})"),
        (cfq_p["c4"] - 1.0, f"Control {n_c_drop} dropouts = 1.0 pt better than completers ({cfq_p['c4'] - 1.0:.2f})"),
    ]:
        amd_new = cfq_i["amd"] - (n_c_drop / 55.0) * (alt_c - c_imp_cfq)
        p_new = float(2.0 * stats.t.sf(abs(amd_new) / se_itt, 107))
        print(f"    Scenario [{desc}]: approx AMD = {amd_new:+.2f}, p ~ {p_new:.4f}")

    # =========================================================================
    # 7. Construct Checks & Statistical Power (MDE80 from randomized n = 55/55)
    # =========================================================================
    print("\n=== 7. Cohort Construct Checks & Statistical Power ===")
    has_jog = "jogging or swimming" in esm_text.lower()
    assert has_jog and "38 (69.10%)" in full_text
    print(f"  Baseline SF-36 PF: Tuina {itt['SF-36 PF']['tb']:.2f}, Control {itt['SF-36 PF']['cb']:.2f} (near healthy norms; 4w p = {itt['SF-36 PF']['p']:.3f}).")
    print(f"  Null secondary endpoints: SF-36 BP p = {itt['SF-36 BP']['p']:.3f}, HADS-D p = {itt['HADS-D']['p']:.3f}; Control 4-week CFQ MCID response = 38 of 55 (69.1%; 29 of 41, 70.7% in PP).")
    print(f"  Appendix S1.2 usual-care advice mentions 'jogging or swimming' ({has_jog}).")
    print(f"  Exact two-sided MDE80 (randomized n = 55 vs 55, 80% power, alpha = 0.05): ~{exact_mde80_two_sample(55, 55):.1f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

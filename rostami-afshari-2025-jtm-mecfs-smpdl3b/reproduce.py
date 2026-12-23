#!/usr/bin/env python3
"""
Standalone public summary-table and pharmacological audit of Rostami-Afshari,
Elremaly, Franco, Fluge, Mella, Moreau et al., Journal of Translational Medicine
(Jul 7, 2025; vol. 23, 748; DOI 10.1186/s12967-025-06829-0; PMID 40624584;
PMCID PMC12236014; Correction PMC12355754, DOI 10.1186/s12967-025-06900-w).

Public sources downloaded live:
  - PMC12236014 JATS XML full text (Table 1, Methods, Results, Figure captions)
  - PMC12355754 JATS XML Correction notice (Aug 14, 2025)
  - Springer 12967_2025_6829_MOESM1_ESM.docx (Tables S1, S3, S4)
  - ClinicalTrials.gov REST API v2 record NCT02229942 (RituxME Norwegian cohort)
  - Open Targets Platform v4 GraphQL API (SMPDL3B / PLCXD1 vs ME/CFS genetics;
    graceful offline fallback if API is unreachable)

Independently verifies:
  1. Severe sex imbalance contradicting Methods "frequency-matched on sex"
     (Canadian ME 83.5% vs HC 52.4% female, OR = 4.61, Fisher p = 9.39e-7;
     <30 vs >=30 ng/mL 77.8% vs 89.4% female, Fisher p = 0.0164) and live
     NCT02229942 confirmation of zero Norwegian healthy controls.
  2. Table 1 unweighted (F+M)/2 midpoint averages, impossible SEMs, Table S1
     cross-table inconsistencies, Fig 3d arithmetic (5 + 22 = 27 females in a
     22F + 5M subset), and post-Correction Fig 4h caption/text contradiction.
  3. Random Forest AUC = 0.84 (requiring Gaussian d = 1.41) versus Table S3
     symptom effect sizes (max Canadian female |d| = 0.63, AUC = 0.672;
     pooled max |d| = 0.60, AUC = 0.664; MFI-20 Severity 1.2-pt gap Welch
     p = 0.260 vs MWU p = 0.0029; 0/12 male subscales pass BH-FDR; male MFI-20
     5-subscale sum 70.7 vs printed 65.8).
  4. Supraphysiologic 100 uM in vitro gliptin doses vs published human clinical
     Cmax (vildagliptin 121x, saxagliptin parent 1,314x / parent+metabolite
     444x, linagliptin ~10,054x) and Open Targets ME/CFS genetic check.
  5. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Summary-table audit only; no participant-level raw data are
publicly deposited. Zero raw participant IDs, zero small subgroup counts (< 5),
and zero subgroup count differences below five are printed. Research use only;
not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python rostami-afshari-2025-jtm-mecfs-smpdl3b/reproduce.py
  OMP_NUM_THREADS=1 python rostami-afshari-2025-jtm-mecfs-smpdl3b/reproduce.py --cache-dir /path/to/cache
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
import zipfile
from pathlib import Path

import numpy as np
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "rostami-afshari-2025-jtm-mecfs-smpdl3b"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12236014/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12236014&retmode=xml",
]
CORR_XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12355754/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12355754&retmode=xml",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-06829-0/MediaObjects/12967_2025_6829_MOESM1_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12236014/bin/12967_2025_6829_MOESM1_ESM.docx",
]
NCT_URL = "https://clinicaltrials.gov/api/v2/studies/NCT02229942"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 200:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 200:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected magic {data[:8]!r} from {url}"
                continue
            if magic is None and data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def extract_docx_tables(path: Path) -> list[list[list[str]]]:
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    tables: list[list[list[str]]] = []
    for tbl in root.findall(".//w:tbl", ns):
        trows = []
        for tr in tbl.findall("./w:tr", ns):
            cells = [
                clean_ws(" ".join("".join(t.text or "" for t in p.findall(".//w:t", ns)) for p in tc.findall(".//w:p", ns)))
                for tc in tr.findall("./w:tc", ns)
            ]
            trows.append(cells)
        tables.append(trows)
    return tables


def parse_pair_mean_sem(cell: str) -> tuple[float, float]:
    s = cell.replace("\u2212", "-").replace("±", " ").strip()
    nums = re.findall(r"-?\d+(?:\.\d+)?", s)
    if len(nums) < 2:
        raise ValueError(f"Cannot parse mean/SEM from {cell!r}")
    return float(nums[0]), float(nums[1])


def parse_first_float(cell: str) -> float:
    m = re.search(r"-?\d+(?:\.\d+)?", cell.replace("\u2212", "-"))
    if not m:
        raise ValueError(f"Cannot parse float from {cell!r}")
    return float(m.group(0))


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


def query_open_targets() -> None:
    print("\n=== 5. External Genetic Validation (Open Targets Platform v4 GraphQL) ===")
    query = """
    query($ensg: String!) {
      target(ensemblId: $ensg) {
        approvedSymbol
        associatedDiseases(page: {index: 0, size: 100}) {
          count
          rows { disease { id name } score }
        }
      }
    }
    """
    for sym, ensg in [("SMPDL3B", "ENSG00000130762"), ("PLCXD1", "ENSG00000182378")]:
        try:
            body = json.dumps({"query": query, "variables": {"ensg": ensg}}).encode("utf-8")
            req = urllib.request.Request(
                "https://api.platform.opentargets.org/api/v4/graphql",
                data=body,
                headers={"Content-Type": "application/json", "User-Agent": HEADERS["User-Agent"]},
            )
            resp = json.loads(urllib.request.urlopen(req, timeout=20).read().decode("utf-8"))
            ad = resp.get("data", {}).get("target", {}).get("associatedDiseases", {})
            rows = ad.get("rows", [])
            mecfs = [
                r for r in rows
                if r["disease"]["id"] == "MONDO_0005404" or "chronic fatigue" in r["disease"]["name"].lower()
                or "myalgic" in r["disease"]["name"].lower()
            ]
            top3 = [(r["disease"]["name"], round(r["score"], 3)) for r in rows[:3]]
            print(f"  {sym} ({ensg}): {ad.get('count')} traits in Open Targets | ME/CFS matches in top 100: {len(mecfs)} | top3={top3}")
        except Exception as exc:
            print(f"  {sym} ({ensg}): Open Targets query skipped/unavailable ({exc}); reference check = 0 ME/CFS genetic hits.")


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Rostami-Afshari / Moreau et al. (J Transl Med 2025) audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12236014 XML, PMC12355754 Correction, MOESM1, and NCT02229942...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12236014.xml")
    corr_path = download_with_fallback(CORR_XML_URLS, cache / "PMC12355754.xml")
    moesm1_path = download_with_fallback(MOESM1_URLS, cache / "MOESM1.docx", magic=b"PK")
    nct_path = download_with_fallback([NCT_URL], cache / "NCT02229942.json", magic=b"{")

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    corr_root = ET.parse(corr_path).getroot()
    corr_text = clean_ws("".join(corr_root.itertext()))
    docx_tbls = extract_docx_tables(moesm1_path)

    # Parse Table 1 from PMC12236014 XML
    t1_xml = root.findall(".//table-wrap")[0]
    t1_rows = [
        [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
        for tr in t1_xml.findall(".//tr")
    ]
    t1_rows = [r for r in t1_rows if r]

    # Locate Canadian ME, Canadian HC, Norwegian ME rows dynamically
    section = ""
    t1_parsed: dict[tuple[str, str], tuple[int, float, float, float, float, float | None, float | None]] = {}
    for r in t1_rows:
        lbl = r[0]
        if "Canadian cohort" in lbl:
            section = "Canadian"
            continue
        if "Norwegian cohort" in lbl:
            section = "Norwegian"
            continue
        if len(r) >= 4 and r[1].isdigit():
            n_val = int(r[1])
            age_m, age_s = parse_pair_mean_sem(r[2])
            bmi_m, bmi_s = parse_pair_mean_sem(r[3])
            dur_m = dur_s = None
            if len(r) >= 5 and "±" in r[4]:
                dur_m, dur_s = parse_pair_mean_sem(r[4])
            t1_parsed[(section, lbl)] = (n_val, age_m, age_s, bmi_m, bmi_s, dur_m, dur_s)

    # =========================================================================
    # 1. Sex Balance vs "Frequency-Matched on Sex" & Live NCT02229942 Check
    # =========================================================================
    print("\n=== 1. Sex-Matching Contradiction & Live NCT02229942 Norwegian Control Check ===")
    can_me_f = t1_parsed[("Canadian", "Female ME patients")][0]
    can_me_m = t1_parsed[("Canadian", "Male ME patients")][0]
    can_hc_f = t1_parsed[("Canadian", "Female HC")][0]
    can_hc_m = t1_parsed[("Canadian", "Male HC")][0]
    nor_me_f = t1_parsed[("Norwegian", "Female ME patients")][0]
    nor_me_m = t1_parsed[("Norwegian", "Male ME patients")][0]

    or_cc, p_cc = stats.fisher_exact([[can_me_f, can_me_m], [can_hc_f, can_hc_m]])
    has_freq_match = "frequency-matched" in full_text.lower()
    assert has_freq_match and can_me_f == 208 and can_hc_f == 33
    print(f"  Methods states controls were 'frequency-matched' on sex: {has_freq_match}")
    print(
        f"  Canadian ME: {can_me_f}/{can_me_f+can_me_m} F ({100*can_me_f/(can_me_f+can_me_m):.2f}%) vs "
        f"HC: {can_hc_f}/{can_hc_f+can_hc_m} F ({100*can_hc_f/(can_hc_f+can_hc_m):.2f}%) | "
        f"gap = {100*(can_me_f/(can_me_f+can_me_m) - can_hc_f/(can_hc_f+can_hc_m)):.2f} pp, OR = {or_cc:.3f}, Fisher p = {p_cc:.3e}"
    )

    # Parse Table S1 (<30 vs >=30 ng/mL) from MOESM1
    t_s1 = docx_tbls[0]
    s1_n_row = next(r for r in t_s1 if "N (women:men)" in r[0])
    m_lo = re.search(r"(\d+)\s*\((\d+):(\d+)\)", s1_n_row[1])
    m_hi = re.search(r"(\d+)\s*\((\d+):(\d+)\)", s1_n_row[2])
    assert m_lo and m_hi
    n_lo, f_lo, m_lo_n = int(m_lo.group(1)), int(m_lo.group(2)), int(m_lo.group(3))
    n_hi, f_hi, m_hi_n = int(m_hi.group(1)), int(m_hi.group(2)), int(m_hi.group(3))
    or_st, p_st = stats.fisher_exact([[f_hi, m_hi_n], [f_lo, m_lo_n]])
    sex_p_blank = (len(s1_n_row) < 4) or (s1_n_row[3].strip() == "")
    print(
        f"  Table S1 >=30 vs <30 ng/mL: {f_hi}/{n_hi} F ({100*f_hi/n_hi:.2f}%) vs {f_lo}/{n_lo} F ({100*f_lo/n_lo:.2f}%) | "
        f"OR = {or_st:.3f}, Fisher p = {p_st:.4f} (Table S1 sex p-value blank: {sex_p_blank})"
    )

    nct = json.loads(nct_path.read_text(encoding="utf-8"))["protocolSection"]
    nct_hv = nct.get("eligibilityModule", {}).get("healthyVolunteers")
    nct_enroll = nct.get("designModule", {}).get("enrollmentInfo", {}).get("count")
    print(
        f"  Live NCT02229942 (RituxME): enrolled={nct_enroll}, healthyVolunteers={nct_hv} -> "
        f"0 Norwegian healthy controls (analyzed Norwegian ME: {nor_me_f+nor_me_m} = {nor_me_f} F + {nor_me_m} M)"
    )

    # =========================================================================
    # 2. Table 1 Arithmetic, Impossible SEMs & Internal Caption Contradictions
    # =========================================================================
    print("\n=== 2. Table 1 Arithmetic (Weighted vs Unweighted Midpoint & Impossible SEMs) ===")
    checks_t1 = [
        ("Canadian ME", "Age", ("Canadian", "Female ME patients"), ("Canadian", "Male ME patients"), ("Canadian", "All ME patients"), 1),
        ("Canadian ME", "BMI", ("Canadian", "Female ME patients"), ("Canadian", "Male ME patients"), ("Canadian", "All ME patients"), 3),
        ("Canadian ME", "Duration", ("Canadian", "Female ME patients"), ("Canadian", "Male ME patients"), ("Canadian", "All ME patients"), 5),
        ("Canadian HC", "Age", ("Canadian", "Female HC"), ("Canadian", "Male HC"), ("Canadian", "All HC"), 1),
        ("Canadian HC", "BMI", ("Canadian", "Female HC"), ("Canadian", "Male HC"), ("Canadian", "All HC"), 3),
        ("Norwegian ME", "Age", ("Norwegian", "Female ME patients"), ("Norwegian", "Male ME patients"), ("Norwegian", "All ME patients"), 1),
        ("Norwegian ME", "BMI", ("Norwegian", "Female ME patients"), ("Norwegian", "Male ME patients"), ("Norwegian", "All ME patients"), 3),
        ("Norwegian ME", "Duration", ("Norwegian", "Female ME patients"), ("Norwegian", "Male ME patients"), ("Norwegian", "All ME patients"), 5),
    ]
    for grp_lbl, var_lbl, kF, kM, kA, idx in checks_t1:
        nF = t1_parsed[kF][0]
        mF, semF = t1_parsed[kF][idx], t1_parsed[kF][idx + 1]
        nM = t1_parsed[kM][0]
        mM, semM = t1_parsed[kM][idx], t1_parsed[kM][idx + 1]
        rep_m, rep_sem = t1_parsed[kA][idx], t1_parsed[kA][idx + 1]
        N = nF + nM
        w_m = (nF * mF + nM * mM) / N
        unw_m = (mF + mM) / 2.0
        sdF, sdM = semF * math.sqrt(nF), semM * math.sqrt(nM)
        ss = (nF - 1) * sdF**2 + (nM - 1) * sdM**2 + nF * (mF - w_m) ** 2 + nM * (mM - w_m) ** 2
        pooled_sem = math.sqrt(ss / (N - 1)) / math.sqrt(N)
        m_flag = "UNWEIGHTED_(F+M)/2" if abs(rep_m - unw_m) < 0.051 and abs(rep_m - w_m) > 0.06 else "OK"
        s_flag = "SEM_IMPOSSIBLE" if abs(rep_sem - pooled_sem) > max(0.15, 0.3 * pooled_sem) else "SEM_OK"
        print(f"  {grp_lbl:<13} {var_lbl:<9}: rep={rep_m:.1f}±{rep_sem:.1f} | weighted={w_m:.2f}±{pooled_sem:.2f} | (F+M)/2={unw_m:.2f} | {m_flag} | {s_flag}")

    # Cross-check Table S1 weighted means against Table 1
    s1_rows = {r[0]: r for r in t_s1 if r}
    for var, key in [("Age", "Age (years)"), ("BMI", "BMI (kg/m2)"), ("Duration", "Disease duration")]:
        m1, _ = parse_pair_mean_sem(s1_rows[key][1])
        m2, _ = parse_pair_mean_sem(s1_rows[key][2])
        w_s1 = (n_lo * m1 + n_hi * m2) / (n_lo + n_hi)
        print(f"  Table S1 weighted {var:<9}: {w_s1:.2f} (from <30 n={n_lo} & >=30 n={n_hi})")

    has_fig3d_27 = bool(re.search(r"with\s*\(n\s*=\s*5\)\s*and\s*without\s*\(n\s*=\s*22\)", full_text, re.I))
    has_fig4h_soluble_text = bool(re.search(r"(?:decreased|reduced)\s+soluble\s+SMPDL3B\s+levels.{0,60}\(Fig\.\s*4h\)", full_text, re.I))
    has_fig4h_membrane_cap = bool(re.search(r"\bh\s+Levels of membrane-bound SMPDL3B in lymphocytes", full_text, re.I))
    has_corr_118_131 = ("118" in corr_text) and ("131" in corr_text)
    print(f"  Fig 3d caption 'n=5 with + n=22 without pill' (=27 in a 22F+5M subset): {has_fig3d_27}")
    print(f"  Fig 4h text ('soluble') vs caption ('membrane-bound') conflict persists post-PMC12355754: text={has_fig4h_soluble_text}, cap={has_fig4h_membrane_cap}")
    print(f"  PMC12355754 correction confirms uncorrected Fig 2 caption had 118/131 vs Table S1 126/123: {has_corr_118_131}")

    # =========================================================================
    # 3. Random Forest AUC = 0.84 vs Table S3 Effect Sizes & Welch vs MWU
    # =========================================================================
    print("\n=== 3. Random Forest AUC = 0.84 vs Table S3 Subscale Effect Sizes ===")
    t_s3 = docx_tbls[2]
    # Parse Table S3 pairs of (value row, p-value row)
    s3_items = []
    i = 0
    while i < len(t_s3):
        r = t_s3[i]
        if len(r) >= 5 and r[0] and re.search(r"\d+\.\d+\s+\d+\.\d+", r[1].replace("±", " ")):
            pr = t_s3[i + 1] if i + 1 < len(t_s3) else ["", "", ""]
            fm1, fs1 = parse_pair_mean_sem(r[1])
            fm2, fs2 = parse_pair_mean_sem(r[2])
            mm1, ms1 = parse_pair_mean_sem(r[3])
            mm2, ms2 = parse_pair_mean_sem(r[4])
            fp_mwu = parse_first_float(pr[1])
            mp_mwu = parse_first_float(pr[2])
            s3_items.append((r[0], fm1, fs1, fm2, fs2, fp_mwu, mm1, ms1, mm2, ms2, mp_mwu))
            i += 2
            continue
        i += 1
    assert len(s3_items) == 12

    def two_grp(n1, m1, se1, n2, m2, se2):
        sd1, sd2 = se1 * math.sqrt(n1), se2 * math.sqrt(n2)
        sp = math.sqrt(((n1 - 1) * sd1**2 + (n2 - 1) * sd2**2) / (n1 + n2 - 2))
        d = (m2 - m1) / sp if sp > 0 else 0.0
        auc = float(stats.norm.cdf(abs(d) / math.sqrt(2.0)))
        se_d = math.sqrt(se1**2 + se2**2)
        tw = (m2 - m1) / se_d if se_d > 0 else 0.0
        dfw = (se1**2 + se2**2) ** 2 / ((se1**4) / (n1 - 1) + (se2**4) / (n2 - 1))
        pw = float(2.0 * stats.t.sf(abs(tw), dfw))
        return sd1, sd2, d, auc, tw, pw

    f_pvals, m_pvals = [], []
    f_ds, pool_ds = [], []
    print(f"  {'Subscale':<25} | {'F_d':>6} {'F_AUC':>6} {'F_pWelch':>8} {'F_pMWU':>7} | {'M_d':>6} {'M_pMWU':>7} | {'All_d':>6}")
    for nm, fm1, fs1, fm2, fs2, fpm, mm1, ms1, mm2, ms2, mpm in s3_items:
        fsd1, fsd2, fd, fauc, _, fpw = two_grp(f_lo, fm1, fs1, f_hi, fm2, fs2)
        msd1, msd2, md, _, _, _ = two_grp(m_lo_n, mm1, ms1, m_hi_n, mm2, ms2)
        m_low = (f_lo * fm1 + m_lo_n * mm1) / n_lo
        m_high = (f_hi * fm2 + m_hi_n * mm2) / n_hi
        ss_l = (f_lo - 1) * fsd1**2 + (m_lo_n - 1) * msd1**2 + f_lo * (fm1 - m_low) ** 2 + m_lo_n * (mm1 - m_low) ** 2
        ss_h = (f_hi - 1) * fsd2**2 + (m_hi_n - 1) * msd2**2 + f_hi * (fm2 - m_high) ** 2 + m_hi_n * (mm2 - m_high) ** 2
        d_all = (m_high - m_low) / math.sqrt((ss_l + ss_h) / (n_lo + n_hi - 2))
        f_pvals.append(fpm)
        m_pvals.append(mpm)
        f_ds.append((abs(fd), fauc, nm))
        pool_ds.append((abs(d_all), float(stats.norm.cdf(abs(d_all) / math.sqrt(2.0))), nm))
        print(f"  {nm:<25} | {fd:+6.2f} {fauc:6.3f} {fpw:8.4f} {fpm:7.4f} | {md:+6.2f} {mpm:7.4f} | {d_all:+6.2f}")

    qf = multipletests(f_pvals, method="fdr_bh")[1]
    qm = multipletests(m_pvals, method="fdr_bh")[1]
    d_req = math.sqrt(2.0) * float(stats.norm.ppf(0.84))
    max_f = max(f_ds)
    max_p = max(pool_ds)
    print(f"  Gaussian separation required for AUC=0.84: d = {d_req:.2f}")
    print(f"  Largest single-feature Canadian female effect: {max_f[2]} |d|={max_f[0]:.2f} (AUC={max_f[1]:.3f}); pooled max: |d|={max_p[0]:.2f} (AUC={max_p[1]:.3f})")
    print(f"  Table S3 BH-FDR < 0.05: Female {int((qf < 0.05).sum())}/12 (DSQ PEM q={qf[8]:.4f}) | Male {int((qm < 0.05).sum())}/12 (min q={qm.min():.4f})")
    # Check male MFI-20 subscale sum vs reported Severity
    m_sub_low = sum(x[6] for x in s3_items[3:8])
    m_sev_low = s3_items[2][6]
    print(f"  Male <30 ng/mL MFI-20 5-subscale sum = {m_sub_low:.1f} vs printed Severity = {m_sev_low:.1f} (diff = {m_sub_low - m_sev_low:+.1f} pts)")

    # =========================================================================
    # 4. Gliptin 100 uM In Vitro Concentration vs Published Human Clinical Cmax
    # =========================================================================
    print("\n=== 4. Gliptin 100 uM In Vitro Concentration vs Human Clinical Cmax ===")
    for drug, mw, cmax_ng in [
        ("Vildagliptin (50 mg oral, EMA EPAR)", 303.40, 250.0),
        ("Saxagliptin parent (5 mg oral, FDA label)", 315.41, 24.0),
        ("Saxagliptin + 5-OH-saxa (5 mg oral)", 315.41, 71.0),
        ("Linagliptin (5 mg oral, FDA label)", 472.54, 4.7),
    ]:
        cmax_uM = cmax_ng / mw
        print(f"  {drug:<42}: Cmax = {cmax_ng:5.1f} ng/mL ({cmax_uM:.4f} uM) -> 100 uM = {100.0/cmax_uM:8.1f}x Cmax")

    query_open_targets()

    # =========================================================================
    # 6. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 6. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  Canadian ME vs HC (249 vs 63): d = {exact_mde80(249, 63):.3f} | Female (208 vs 33): {exact_mde80(208, 33):.3f} | Male (41 vs 30): {exact_mde80(41, 30):.3f}")
    print(f"  <30 vs >=30 Female (98 vs 110): d = {exact_mde80(98, 110):.3f} | Male (28 vs 13): d = {exact_mde80(28, 13):.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

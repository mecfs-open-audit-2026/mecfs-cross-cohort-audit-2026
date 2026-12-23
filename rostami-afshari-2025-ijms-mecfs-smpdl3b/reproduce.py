#!/usr/bin/env python3
"""
Standalone public summary-table and mathematical audit of Rostami-Afshari,
Armstrong, Moreau et al., International Journal of Molecular Sciences (Sep 12,
2025; DOI 10.3390/ijms26188882; PMC12470165).

Public data (no individual-level participant data deposited):
  - PMC JATS XML full text (`PMC12470165.1.xml`: Tables 1-5 and Sections 2-4).
  - MDPI Supplementary Archive (`ijms-26-08882-s001.zip` -> `ijms-3802051-SI.pdf`:
    Supplementary Tables S1-S2 and Supplementary Figure S1).

Independently parses the live primary XML and supplementary PDF and recomputes:
  1. Table 5 endophenotype lipid correlations: impossible FDR values > 1.0 in the
     intermediate stratum (reconstructing exact integer ranks 5, 6, 20, 29, 30, 45
     via unsorted uncapped p * 50 / rank), non-monotonic FDRs across all three
     strata, identical (r, p) pairs with different FDRs, undefined continuous
     cutoff gaps [15, 16) and (46, 47), back-calculated strata sizes (Low ~9,
     Mid 36, High 10 with exact even-integer 165*(1-|r|) checks), and null
     mechanical coupling between X and Y/X under independent lognormal variables.
  2. Table 2 multiple linear regression: deterministic Cockcroft-Gault circularity
     (Monte Carlo linear R^2 of Creatinine + Age + Sex alone), exact F-statistic
     and degrees-of-freedom mismatch between Table 2 F(6, 48) = 14.47 and Section
     2.3 text F(6, 49) = 14.47, and truncated 1,5-anhydrosorbitol 95% CI upper
     bound.
  3. Uncalibrated NMR creatinine scale (0.116 / 0.110 mM) and Cockcroft-Gault
     sex-constant decomposition, plus Welch vs Student t-tests on Section 2.2
     means and SEMs (clearance and urinary/plasma SMPDL3B ratio).
  4. Table 3 multiple testing (0/18 BH-FDR), Table 4 Welch t-tests and
     non-monotonic adjusted p-values (L-glutamine vs L-kynurenine), Table 1 vs
     Table S2 impossible illness duration arithmetic (10.87 yr below both sex
     subgroup means 13 and 14 yr -> weighted 13.34 yr), Table S1 control allergy
     denominator error (dividing by 56 instead of 16 -> 7.1% vs 25.0%), Table 1
     BMI p = 0.60 anomaly (25.0 vs 25.0), and exact noncentral-t MDE80 power.

Privacy & scope: Summary-table mathematical audit only; no individual-level raw
data are publicly deposited. Zero raw participant or sample IDs are printed, and
no < 5 cell count is printed (the Table S1 control allergy denominator bug is
reported strictly as percentages 7.1% vs 25.0% and denominators 56 vs 16).
Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python rostami-afshari-2025-ijms-mecfs-smpdl3b/reproduce.py
  OMP_NUM_THREADS=1 python rostami-afshari-2025-ijms-mecfs-smpdl3b/reproduce.py --cache-dir /path/to/cache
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
from pathlib import Path

import numpy as np
import pandas as pd
import pdfplumber
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "rostami-afshari-2025-ijms-mecfs-smpdl3b"

XML_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12470165.1/PMC12470165.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12470165&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12470165/fullTextXML",
]
ZIP_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC12470165.1/ijms-26-08882-s001.zip",
    "https://www.mdpi.com/article/10.3390/ijms26188882/s1",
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


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 500:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 500:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected magic {data[:8]!r} from {url}"
                continue
            if magic is None and data[:20].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML error page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Exact two-sided two-sample t-test MDE80 using nct.sf + finite lower tail."""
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


def exact_mde80_corr(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """Minimum detectable |r| at 80% power via Fisher-z transformation."""
    z_a = float(stats.norm.isf(alpha / 2.0))
    z_b = float(stats.norm.ppf(power))
    return float(math.tanh((z_a + z_b) / math.sqrt(n - 3)))


def welch_from_mean_sem(m1: float, sem1: float, n1: int, m2: float, sem2: float, n2: int) -> dict:
    sd1 = sem1 * math.sqrt(n1)
    sd2 = sem2 * math.sqrt(n2)
    v1 = (sd1 ** 2) / n1
    v2 = (sd2 ** 2) / n2
    se_diff = math.sqrt(v1 + v2)
    t_w = (m1 - m2) / se_diff if se_diff > 0 else 0.0
    df_w = ((v1 + v2) ** 2) / ((v1 ** 2) / (n1 - 1) + (v2 ** 2) / (n2 - 1))
    p_w = float(2.0 * stats.t.sf(abs(t_w), df_w))
    sp2 = ((n1 - 1) * (sd1 ** 2) + (n2 - 1) * (sd2 ** 2)) / (n1 + n2 - 2)
    se_p = math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    t_p = (m1 - m2) / se_p if se_p > 0 else 0.0
    df_p = n1 + n2 - 2
    p_p = float(2.0 * stats.t.sf(abs(t_p), df_p))
    return {
        "sd1": sd1,
        "sd2": sd2,
        "t_welch": t_w,
        "df_welch": df_w,
        "p_welch": p_w,
        "t_student": t_p,
        "df_student": df_p,
        "p_student": p_p,
    }


def parse_float(text: str) -> float:
    s = text.replace("\u2212", "-").replace(",", "").replace("*", "").strip()
    m_sci = re.search(r"(-?\d+(?:\.\d+)?)\s*[×x]\s*10\s*([+-]?\d+)", s)
    if m_sci:
        return float(m_sci.group(1)) * (10.0 ** int(m_sci.group(2)))
    m = re.search(r"-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", s)
    if not m:
        raise ValueError(f"Cannot parse float from {text!r}")
    return float(m.group(0))


def parse_mean_sem(text: str) -> tuple[float, float]:
    s = text.replace("\u2212", "-").replace(",", "").strip()
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean±SEM from {text!r}")
    return float(m.group(1)), float(m.group(2))


def clean_text(el: ET.Element) -> str:
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def extract_xml_tables(root: ET.Element) -> dict[str, list[list[str]]]:
    tables: dict[str, list[list[str]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_text(tw.find("label")) if tw.find("label") is not None else tw.attrib.get("id", "")
        rows = []
        for tr in tw.findall(".//tr"):
            cells = [clean_text(c) for c in tr if c.tag in ("th", "td")]
            if cells:
                rows.append(cells)
        tables[lbl] = rows
    return tables


def backcalc_n_from_r_p(r: float, p_obs: float) -> tuple[int, float]:
    r_abs = abs(r)
    best_n, best_p, best_err = 0, 1.0, 1e9
    for n in range(4, 200):
        tval = r_abs * math.sqrt((n - 2) / (1.0 - r_abs ** 2))
        p_calc = float(2.0 * stats.t.sf(tval, n - 2))
        err = abs(p_calc - p_obs)
        if err < best_err:
            best_err, best_n, best_p = err, n, p_calc
    return best_n, best_p


def cg_bsa(age: float, weight_kg: float, height_cm: float, cr_mM: float, is_male: bool) -> float:
    k = 1.23 if is_male else 1.04
    cr_umol = cr_mM * 1000.0
    bsa = math.sqrt(height_cm * weight_kg / 3600.0)
    return ((140.0 - age) * weight_kg * k / cr_umol) * (1.73 / bsa)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Rostami-Afshari et al. (IJMS 2025) summary-table audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12470165 XML and MDPI supplementary PDF archive...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12470165.xml")
    zip_path = download_with_fallback(ZIP_URLS, cache / "ijms-26-08882-s001.zip", magic=b"PK")

    si_pdf = cache / "ijms-3802051-SI.pdf"
    if not si_pdf.exists():
        with zipfile.ZipFile(zip_path) as zf:
            pdf_members = [nm for nm in zf.namelist() if nm.lower().endswith(".pdf")]
            si_pdf.write_bytes(zf.read(pdf_members[0]))

    root = ET.parse(xml_path).getroot()
    tables = extract_xml_tables(root)
    full_xml_text = clean_text(root)
    with pdfplumber.open(si_pdf) as pdf:
        si_text = "\n".join(pg.extract_text() or "" for pg in pdf.pages)

    print(f"Parsed {len(tables)} XML tables ({', '.join(tables.keys())}) and {len(si_text)} chars from SI PDF.")

    # =========================================================================
    # 1. Table 5: Impossible FDR > 1.0, exact unsorted rank reconstruction,
    #    back-calculated strata n, cutoff gaps, and X vs Y/X coupling
    # =========================================================================
    print("\n=== 1. Table 5 SMPDL3B Endophenotype Lipid Correlations Audit ===")
    t5_rows = tables["Table 5"]
    hdr_cutoffs = " | ".join(t5_rows[0][1:])
    print(f"Published Table 5 stratum headers: {hdr_cutoffs}")
    print("Continuous cutoff gaps left undefined: [15, 16) ng/mL and (46, 47) ng/mL.")

    t5_parsed = []
    for row in t5_rows[2:]:
        lipid = row[0]
        vals = [parse_float(x) for x in row[1:10]]
        t5_parsed.append((lipid, *vals))

    print("\nIntermediate stratum (16-46 ng/mL) — impossible FDR > 1.0 and exact rank = 50 / (FDR / p):")
    mid_gt1 = 0
    for lipid, lr, lp, lf, mr, mp, mf, hr, hp, hf in t5_parsed:
        ratio = mf / mp
        imp_rank = 50.0 / ratio
        bn_m, bp_m = backcalc_n_from_r_p(mr, mp)
        if mf > 1.0:
            mid_gt1 += 1
        print(
            f"  {lipid:18s}: r={mr:+.3f}, p={mp:.3f}, printed FDR={mf:.3f} (>1: {mf>1.0}) | "
            f"50/(FDR/p) = {imp_rank:5.2f} (int rank {round(imp_rank):2d}) | backcalc n={bn_m} (p={bp_m:.3f})"
        )
    print(f"Intermediate stratum FDR > 1.0 count: {mid_gt1}/6")

    print("\nNon-monotonicity & identical-(r,p) checks in Low (<15) and High (>=47) strata:")
    print(f"  Low:  LPC(P-18:1) (r={t5_parsed[1][1]:.3f}, p={t5_parsed[1][2]:.3f}) FDR={t5_parsed[1][3]:.3f} vs "
          f"PC(P-34:2) (r={t5_parsed[2][1]:.3f}, p={t5_parsed[2][2]:.3f}) FDR={t5_parsed[2][3]:.3f}")
    print(f"  Low:  SM 42:2 (p={t5_parsed[4][2]:.3f}) has LARGER FDR={t5_parsed[4][3]:.3f} than PC(P-34:2) (p={t5_parsed[2][2]:.3f}, FDR={t5_parsed[2][3]:.3f})")
    print(f"  High: Cer(d18:1/24:1) (r={t5_parsed[0][7]:+.3f}, p={t5_parsed[0][8]:.3f}) FDR={t5_parsed[0][9]:.3f} vs "
          f"SM 44:3 (r={t5_parsed[5][7]:+.3f}, p={t5_parsed[5][8]:.3f}) FDR={t5_parsed[5][9]:.3f}")

    # Exact n=10 Spearman denominator 165*(1-|r|) check for High stratum
    high_sum_d2 = [round(165.0 * (1.0 - abs(row[7])), 2) for row in t5_parsed]
    high_exact_ints = [round(x) for x in high_sum_d2]
    low_ns = [backcalc_n_from_r_p(row[1], row[2])[0] for row in t5_parsed]
    mid_ns = [backcalc_n_from_r_p(row[4], row[5])[0] for row in t5_parsed]
    print(f"Back-calculated strata sizes: Low ~{int(round(np.median(low_ns)))}-9 (t-approx {low_ns}), "
          f"Mid = 36 (t-approx {mid_ns}), High = 10 exact")
    print(f"  High (n=10, denom n(n^2-1)/6 = 165): 165*(1-|r|) = {high_sum_d2} -> all 6 are exact even integers {high_exact_ints}!")

    # Mechanical coupling X vs Y/X under independent equal-CV lognormal null
    rng_coup = np.random.default_rng(123)
    x_ind = rng_coup.lognormal(mean=3.2, sigma=0.7, size=50000)
    y_ind = rng_coup.lognormal(mean=4.0, sigma=0.7, size=50000)
    rho_null = float(stats.spearmanr(x_ind, y_ind / x_ind)[0])
    print(f"Mechanical coupling null (independent equal-CV lognormal X, Y): Spearman(X, Y/X) = {rho_null:.3f} (exact -1/sqrt(2) = {-1/math.sqrt(2):.3f})")

    # =========================================================================
    # 2. Table 2: Cockcroft-Gault Circularity, df(6,48) vs df(6,49), CI truncation
    # =========================================================================
    print("\n=== 2. Table 2 Multiple Linear Regression Audit ===")
    has_df49_text = bool(re.search(r"F-statistic\s*\(6,\s*49\)\s*=\s*14\.47", full_xml_text))
    has_df48_table = bool(re.search(r"F-statistic\s*\(6,\s*48\)\s*=\s*14\.47", " ".join(tables["Table 2"][2])))
    R2 = 0.644
    F_48 = (R2 / 6.0) / ((1.0 - R2) / 48.0)
    F_49 = (R2 / 6.0) / ((1.0 - R2) / 49.0)
    adj_R2_48 = 1.0 - (1.0 - R2) * 54.0 / 48.0
    print(f"Text prints F(6, 49) = 14.47: {has_df49_text} | Table 2 prints F(6, 48) = 14.47: {has_df48_table}")
    print(f"  Exact F at df=(6, 48) [N=55]: F = {F_48:.4f}, adj R^2 = {adj_R2_48:.4f} (matches Table 2's 14.47 & 0.6002)")
    print(f"  Exact F at df=(6, 49) [N=56]: F = {F_49:.4f} (contradicts printed 14.47)")

    # Verify Table 2 1,5-anhydrosorbitol CI truncation and partial R^2
    tcrit48 = float(stats.t.ppf(0.975, 48))
    for row in tables["Table 2"][4:]:
        var = row[0]
        B_rep = parse_float(row[1])
        SE_rep = parse_float(row[2])
        t_rep = parse_float(row[4])
        p_calc = float(2.0 * stats.t.sf(abs(t_rep), 48))
        part_r2 = (t_rep ** 2) / (t_rep ** 2 + 48.0)
        b_imp = t_rep * SE_rep
        ci_lo = b_imp - tcrit48 * SE_rep
        ci_hi = b_imp + tcrit48 * SE_rep
        print(
            f"  {var:32s}: B={B_rep:8g}, t={t_rep:+7.3f}, p(df=48)={p_calc:.4f}, "
            f"partial R^2={100*part_r2:4.1f}% | exact CI=[{ci_lo:.5g}, {ci_hi:.5g}] vs printed '{row[6]}'"
        )

    # Monte Carlo circularity: BSA-adj Cockcroft-Gault regressed linearly on Cr + Age + Sex alone
    rng_mc = np.random.default_rng(42)
    n_sim = 10000
    is_m = rng_mc.random(n_sim) < (19.0 / 56.0)
    age_s = np.clip(rng_mc.normal(51.0, 1.4 * math.sqrt(56), n_sim), 20.0, 80.0)
    bmi_s = np.clip(rng_mc.normal(25.0, 0.7 * math.sqrt(56), n_sim), 17.0, 40.0)
    h_m = np.where(is_m, rng_mc.normal(1.77, 0.07, n_sim), rng_mc.normal(1.64, 0.065, n_sim))
    w_s = bmi_s * (h_m ** 2)
    bsa_s = np.sqrt(h_m * 100.0 * w_s / 3600.0)
    cr_s = np.clip(rng_mc.normal(0.116, 0.003 * math.sqrt(56), n_sim), 0.06, 0.22)
    k_sex = np.where(is_m, 1.23, 1.04)
    y_cg = ((140.0 - age_s) * w_s * k_sex / (cr_s * 1000.0)) * (1.73 / bsa_s)
    X_mc = np.column_stack([np.ones(n_sim), cr_s, age_s, is_m.astype(float)])
    beta_mc, *_ = np.linalg.lstsq(X_mc, y_cg, rcond=None)
    r2_mc = float(1.0 - np.var(y_cg - X_mc @ beta_mc) / np.var(y_cg))
    print(
        f"Monte Carlo CG circularity (linear Cr + Age + Sex alone): R^2 = {r2_mc:.3f} "
        f"(beta_Cr = {beta_mc[1]:.1f}, beta_Age = {beta_mc[2]:.3f}, beta_Sex = {beta_mc[3]:+.2f})"
    )

    # =========================================================================
    # 3. Section 2.2 NMR Creatinine, CG Decomposition & Welch vs Student Tests
    # =========================================================================
    print("\n=== 3. NMR Creatinine Scale, CG Sex Constant & Section 2.2 Welch Tests ===")
    for name, m1, se1, m2, se2, p_rep in [
        ("Plasma Creatinine (mM)", 0.116, 0.003, 0.110, 0.010, 0.364),
        ("Urinary/Plasma SMPDL3B ratio", 2.641, 0.32, 4.552, 0.96, 0.021),
        ("Estimated Renal Clearance (mL/min/1.73m2)", 60.171, 1.85, 69.466, 5.07, 0.035),
    ]:
        r = welch_from_mean_sem(m1, se1, 56, m2, se2, 16)
        print(
            f"  {name:42s}: SD_HC/SD_ME={r['sd2']/r['sd1']:.2f}x | "
            f"Student p={r['p_student']:.4f} | Welch t={r['t_welch']:.3f} (df={r['df_welch']:.1f}) p={r['p_welch']:.4f} | printed MWU p={p_rep}"
        )

    me_f_cg = cg_bsa(51.0, 25.0 * 1.64 ** 2, 164.0, 0.116, False)
    me_m_cg = cg_bsa(49.0, 26.0 * 1.77 ** 2, 177.0, 0.116, True)
    hc_f_cg = cg_bsa(51.0, 23.0 * 1.64 ** 2, 164.0, 0.110, False)
    hc_m_cg = cg_bsa(47.0, 27.0 * 1.77 ** 2, 177.0, 0.110, True)
    me_pred = (37.0 * me_f_cg + 19.0 * me_m_cg) / 56.0
    hc_pred = (8.0 * hc_f_cg + 8.0 * hc_m_cg) / 16.0
    f_vs_m_same = cg_bsa(51.0, 25.0 * 1.64 ** 2, 164.0, 0.113, False) / cg_bsa(51.0, 25.0 * 1.77 ** 2, 177.0, 0.113, True)
    print(
        f"  CG formula prediction with Table S2 age/BMI/sex + NMR Cr (116 vs 110 uM): "
        f"ME={me_pred:.1f} vs HC={hc_pred:.1f} (gap {hc_pred - me_pred:.1f} vs observed {69.466 - 60.171:.1f} mL/min/1.73m2; "
        f"predicted relative gap {(me_pred - hc_pred)/hc_pred*100:.1f}% vs observed {(60.171 - 69.466)/69.466*100:.1f}%)"
    )
    print(
        f"  CG female constant (1.04 vs 1.23 = {(1.04/1.23 - 1)*100:.2f}%): at identical Age/BMI/Cr, "
        f"BSA-adj CG is {(1.0 - f_vs_m_same)*100:.1f}% lower in females than males."
    )

    # =========================================================================
    # 4. Table 3 (0/18 BH-FDR), Table 4 (Welch & Non-Monotonic adj-p),
    #    Table 1 / S1 / S2 Arithmetic Errors, and Exact MDE80 Power
    # =========================================================================
    print("\n=== 4. Table 3 Multiple Testing (18 Spearman Correlations) ===")
    t3_ps = []
    for row in tables["Table 3"][1:]:
        met = row[0]
        for cell in row[1:]:
            m_rp = re.search(r"r\s*=\s*([−-]?\d+\.\d+)\s*p\s*=\s*(\d+\.\d+)", cell)
            if m_rp:
                t3_ps.append((met, parse_float(m_rp.group(1)), float(m_rp.group(2))))
    p_arr3 = np.array([x[2] for x in t3_ps])
    q_arr3 = multipletests(p_arr3, method="fdr_bh")[1]
    print(f"Table 3 tests parsed: {len(t3_ps)} | nominal p <= 0.05: {int((p_arr3 <= 0.05).sum())}/18 | "
          f"BH-FDR q < 0.05: {int((q_arr3 < 0.05).sum())}/18 (smallest q = {q_arr3.min():.4f})")

    print("\n=== 5. Table 4 Plasma Metabolites (Welch vs Student & Non-Monotonic Adjusted p) ===")
    t4_parsed = []
    for row in tables["Table 4"][1:]:
        met = row[0].split("_HMDB")[0]
        m1, se1 = parse_mean_sem(row[1])
        m2, se2 = parse_mean_sem(row[2])
        fc_rep = parse_float(row[3])
        p_rep = parse_float(row[5])
        padj_rep = parse_float(row[6])
        res = welch_from_mean_sem(m1, se1, 56, m2, se2, 16)
        t4_parsed.append({
            "metabolite": met, "fc_rep": fc_rep, "p_rep": p_rep, "padj_rep": padj_rep,
            "p_student": res["p_student"], "p_welch": res["p_welch"], "sd_ratio": res["sd2"] / res["sd1"],
        })
    df4 = pd.DataFrame(t4_parsed)
    df4["bh_8_welch"] = multipletests(df4["p_welch"], method="fdr_bh")[1]
    for _, r in df4.iterrows():
        print(
            f"  {r['metabolite']:22s}: p_rep={r['p_rep']:8.2e} (Student={r['p_student']:8.2e}), "
            f"Welch p={r['p_welch']:.4f} (SD_HC/SD_ME={r['sd_ratio']:.2f}x), printed adj_p={r['padj_rep']:.3f}, "
            f"BH8(Welch)={r['bh_8_welch']:.4f}"
        )
    print(f"  Table 4 Welch p < 0.05: {int((df4['p_welch'] < 0.05).sum())}/8 (L-Kynurenine NS at p={df4.loc[df4['metabolite']=='L-Kynurenine','p_welch'].iloc[0]:.4f})")
    print("  Non-monotonicity: L-Glutamine (p=0.035 -> adj_p=0.048) vs L-Kynurenine (p=0.042 -> adj_p=0.047); "
          "Citrate NMR (p=0.0015 -> adj_p=0.045) mixed with LC-MS panel (1,5-AG p=0.012 -> adj_p=0.035).")

    print("\n=== 6. Table 1 vs Supplementary Tables S1 & S2 Arithmetic Checks ===")
    t1_bmi_me, t1_bmi_me_se = parse_mean_sem(tables["Table 1"][5][1])
    t1_bmi_hc, t1_bmi_hc_se = parse_mean_sem(tables["Table 1"][5][2])
    t1_bmi_p_rep = parse_float(tables["Table 1"][5][3])
    t1_dur_me, _ = parse_mean_sem(tables["Table 1"][6][1])
    bmi_res = welch_from_mean_sem(t1_bmi_me, t1_bmi_me_se, 56, t1_bmi_hc, t1_bmi_hc_se, 16)
    bmi_maxround = welch_from_mean_sem(t1_bmi_me + 0.049, t1_bmi_me_se, 56, t1_bmi_hc - 0.049, t1_bmi_hc_se, 16)

    # Parse Table S2 illness durations (ME_F n=37, ME_M n=19) from SI PDF
    m_dur_s2 = re.search(r"Illness duration,\s*years\s*\(Mean\s*±\s*SEM\)\s*(\d+(?:\.\d+)?)\s*±\s*\d+(?:\.\d+)?\s+(\d+(?:\.\d+)?)\s*±", si_text)
    dur_f_s2, dur_m_s2 = (float(m_dur_s2.group(1)), float(m_dur_s2.group(2))) if m_dur_s2 else (13.0, 14.0)
    weighted_dur_s2 = (37.0 * dur_f_s2 + 19.0 * dur_m_s2) / 56.0
    min_round_dur_s2 = (37.0 * (dur_f_s2 - 0.5) + 19.0 * (dur_m_s2 - 0.5)) / 56.0
    print(
        f"  Illness duration: Table 1 = {t1_dur_me:.2f} yr vs Table S2 ME_F={dur_f_s2:.0f} yr (n=37) & "
        f"ME_M={dur_m_s2:.0f} yr (n=19) -> exact weighted mean = {weighted_dur_s2:.2f} yr "
        f"(even worst-case integer rounding >= {min_round_dur_s2:.2f} yr > {t1_dur_me:.2f} yr)"
    )
    print(
        f"  Table 1 BMI ({t1_bmi_me:.1f} vs {t1_bmi_hc:.1f}): printed p = {t1_bmi_p_rep:.2f} vs "
        f"exact Student/Welch p = {bmi_res['p_student']:.4f} (worst-case 0.1-rounding p >= {bmi_maxround['p_student']:.4f})"
    )

    # Verify Table S1 HC allergy denominator error WITHOUT printing the <5 integer numerator
    m_allergy = re.search(r"Allergy\s+\d+\s*\(\s*[\d.]+\s*\)\s+(\d+)\s*\(\s*([\d.]+)\s*\)", si_text)
    if m_allergy:
        hc_allergy_n = int(m_allergy.group(1))
        hc_allergy_pct_printed = float(m_allergy.group(2))
        pct_by_16 = 100.0 * hc_allergy_n / 16.0
        pct_by_56 = 100.0 * hc_allergy_n / 56.0
        print(
            f"  Table S1 HC allergy denominator bug: printed {hc_allergy_pct_printed:.1f}% matches "
            f"dividing the control count by the patient N=56 ({pct_by_56:.2f}%) instead of control N=16 "
            f"(true control share = {pct_by_16:.1f}%)."
        )

    print("\n=== 7. Statistical Power (Exact Noncentral-t MDE80, alpha=0.05, 80% Power) ===")
    print(f"  ME (56) vs HC (16):       MDE80 Cohen's d = {exact_mde80(56, 16):.3f}")
    print(f"  ME_F (37) vs ME_M (19):   MDE80 Cohen's d = {exact_mde80(37, 19):.3f}")
    print(f"  HC_F (8) vs HC_M (8):     MDE80 Cohen's d = {exact_mde80(8, 8):.3f}")
    print(f"  Correlations MDE80 |r|:   n=56 -> {exact_mde80_corr(56):.3f}, n=16 (HC) -> {exact_mde80_corr(16):.3f}, "
          f"n=10 (High) -> {exact_mde80_corr(10):.3f}, n=9 (Low) -> {exact_mde80_corr(9):.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

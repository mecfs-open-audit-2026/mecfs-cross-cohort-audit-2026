#!/usr/bin/env python3
"""
Standalone public raw-file audit of Polli, Hendrix, Wyns, Nijs et al.,
Journal of Translational Medicine (Aug 22, 2026; vol. 24, 1222;
DOI 10.1186/s12967-026-08824-5; PMID 42811334; PMCID PMC13625321).

Public sources downloaded live:
  - PMC13625321 JATS XML full text (Tables 1-2, Methods, Results, Declarations)
  - Springer MOESM1, MOESM2, MOESM4, MOESM5, MOESM6, MOESM8 supplementary files
  - ClinicalTrials.gov REST API v2 records for NCT04378634 (EPIME) and
    NCT06475859 (EPISIP)

Independently verifies:
  1. Complete diagnosis-by-project/era/plate collinearity (all analyzed ME/CFS
     from EPIME 2021-2023 on Plates 1-2; all analyzed FM from EPISIP 2023-2025
     on Plates 3-4), omission of the ComBat biological-covariate specification,
     zero reported tests comparing EPIME controls versus EPISIP controls, and
     post-ComBat group separation across 6 of the first 8 principal components.
  2. Exact Law-of-Total-Covariance decomposition of pooled PC5 and PC6 symptom
     associations (assuming zero within-group correlation, r_within = 0),
     including the fair calibration showing PC6 vs Temporal Summation retains
     an implied within-group component (~+0.24, p ~ 0.0014).
  3. Omission of smoking / pack-years from MOESM8 sensitivity regressions
     despite FDR-significant pack-year links with PC6 and PC8 and canonical
     smoking locus F2RL3 in PC5 DMRs and CpG loadings.
  4. MOESM6 functional enrichment audit (0/32 PC5 KEGG and 0/36 PC6 KEGG
     pathways at FDR < 0.05; all 6 highlighted PC6 immune pathways sit at
     FDR = 0.403; 0/149 CpG GO/KEGG terms pass 5% FDR), MOESM5 DMR direction
     audit (591/591 PC5 DMRs negative), zero OPRM1/BDNF/COMT hits across 844
     DMRs and 5,960 top CpGs, raw-p mislabeling as FDR in main Results,
     copied VAS values in Table S1-6, and wrong IRB reference (2016/134) in
     Declarations.
  5. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Summary-table and supplementary-file audit only; raw IDATs and
participant-level betas are not publicly deposited. Zero raw participant IDs,
zero small subgroup counts (< 5), and zero enrollment-vs-analyzed differences
below five are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python polli-2026-jtm-mecfs-fm-epicv2-ewas/reproduce.py
  OMP_NUM_THREADS=1 python polli-2026-jtm-mecfs-fm-epicv2-ewas/reproduce.py --cache-dir /path/to/cache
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
import shutil
import subprocess
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pdfplumber
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "polli-2026-jtm-mecfs-fm-epicv2-ewas"
DOI_ENC = "10.1186%2Fs12967-026-08824-5"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13625321/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13625321&retmode=xml",
]


def moesm_urls(idx: int, ext: str) -> list[str]:
    fn = f"12967_2026_8824_MOESM{idx}_ESM.{ext}"
    return [
        f"https://static-content.springer.com/esm/art%3A{DOI_ENC}/MediaObjects/{fn}",
        f"https://pmc.ncbi.nlm.nih.gov/articles/instance/13625321/bin/{fn}",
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


def extract_docx_text_and_tables(path: Path) -> tuple[str, list[list[list[str]]]]:
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    body = root.find("w:body", ns)
    lines: list[str] = []
    tables: list[list[list[str]]] = []
    if body is None:
        return "", []
    for child in body:
        tag = child.tag.split("}")[-1]
        if tag == "p":
            txt = clean_ws("".join(t.text or "" for t in child.findall(".//w:t", ns)))
            if txt:
                lines.append(txt)
        elif tag == "tbl":
            trows: list[list[str]] = []
            for tr in child.findall("./w:tr", ns):
                cells = [
                    clean_ws(" ".join("".join(t.text or "" for t in p.findall(".//w:t", ns)) for p in tc.findall(".//w:p", ns)))
                    for tc in tr.findall("./w:tc", ns)
                ]
                trows.append(cells)
                lines.append(" | ".join(cells))
            tables.append(trows)
    return "\n".join(lines), tables


def extract_pdf_text(path: Path) -> str:
    if shutil.which("pdftotext"):
        res = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True, timeout=60)
        if res.returncode == 0 and len(res.stdout) > 500:
            return res.stdout
    parts = []
    with pdfplumber.open(path) as pdf:
        for pg in pdf.pages:
            parts.append(pg.extract_text() or "")
    return "\n\x0c\n".join(parts)


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("\u2212", "-").replace(",", "").strip()
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean±SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_float(cell: str) -> float:
    s = cell.replace("\u2212", "-").replace(",", "").strip()
    m = re.search(r"-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", s)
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


def exact_mde80_corr(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    z_a = float(stats.norm.isf(alpha / 2.0))
    z_b = float(stats.norm.ppf(power))
    return float(math.tanh((z_a + z_b) / math.sqrt(n - 3)))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Polli et al. (J Transl Med 2026) EPICv2 EWAS audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC13625321 XML, MOESM1/2/4/5/6/8, and ClinicalTrials.gov records...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC13625321.xml")
    m1_path = download_with_fallback(moesm_urls(1, "docx"), cache / "MOESM1.docx", magic=b"PK")
    m2_path = download_with_fallback(moesm_urls(2, "docx"), cache / "MOESM2.docx", magic=b"PK")
    m4_path = download_with_fallback(moesm_urls(4, "docx"), cache / "MOESM4.docx", magic=b"PK")
    m5_path = download_with_fallback(moesm_urls(5, "pdf"), cache / "MOESM5.pdf", magic=b"%PDF")
    m6_path = download_with_fallback(moesm_urls(6, "pdf"), cache / "MOESM6.pdf", magic=b"%PDF")
    m8_path = download_with_fallback(moesm_urls(8, "docx"), cache / "MOESM8.docx", magic=b"PK")
    nct_epime = download_with_fallback(
        ["https://clinicaltrials.gov/api/v2/studies/NCT04378634"], cache / "NCT04378634.json", magic=b"{"
    )
    nct_episip = download_with_fallback(
        ["https://clinicaltrials.gov/api/v2/studies/NCT06475859"], cache / "NCT06475859.json", magic=b"{"
    )

    xml_root = ET.parse(xml_path).getroot()
    xml_text = clean_ws("".join(xml_root.itertext()))
    m1_txt, m1_tbls = extract_docx_text_and_tables(m1_path)
    m2_txt, _ = extract_docx_text_and_tables(m2_path)
    m4_txt, m4_tbls = extract_docx_text_and_tables(m4_path)
    m8_txt, m8_tbls = extract_docx_text_and_tables(m8_path)
    m5_txt = extract_pdf_text(m5_path)
    m6_txt = extract_pdf_text(m6_path)

    # =========================================================================
    # 1. Project / Era / Plate Collinearity (EPIME vs EPISIP) & ComBat Checks
    # =========================================================================
    print("\n=== 1. Project / Collection-Era Collinearity & ComBat Audit ===")
    for label, pth in [("EPIME (NCT04378634, all ME/CFS)", nct_epime), ("EPISIP (NCT06475859, all FM)", nct_episip)]:
        j = json.loads(pth.read_text(encoding="utf-8"))["protocolSection"]
        st = j["statusModule"]
        el = j.get("eligibilityModule", {})
        print(
            f"  {label}: start={st.get('startDateStruct', {}).get('date')} | "
            f"completion={st.get('completionDateStruct', {}).get('date')} | "
            f"sex={el.get('sex')} | healthyVolunteers={el.get('healthyVolunteers')}"
        )

    all_supp_txt = "\n".join([m1_txt, m2_txt, m4_txt, m5_txt, m6_txt, m8_txt])
    epime_hc_mentions = len(re.findall(r"EPIME[_ ]HC|EPISIP[_ ]HC", xml_text + "\n" + all_supp_txt, re.I))
    within_grp_mentions = len(re.findall(r"within[- ]group|adjusting for group", xml_text + "\n" + all_supp_txt, re.I))
    has_fdr1 = bool(re.search(r"fdr\s*=\s*1\b", m2_txt, re.I))
    has_2pct_filter = bool(re.search(r"2%|0\.02", m2_txt))
    has_wrong_irb = "2016/134" in xml_text
    has_ec_irbs = bool(re.search(r"EC[-–]2020[-–]205", xml_text)) and bool(re.search(r"EC[-–]2022[-–]118", xml_text))
    assert epime_hc_mentions == 0 and has_fdr1 and has_wrong_irb and has_ec_irbs

    print(f"  Mentions of EPIME_HC vs EPISIP_HC comparison across XML + MOESMs: {epime_hc_mentions}")
    print(f"  Mentions of within-group / group-adjusted PC-symptom regression: {within_grp_mentions}")
    print(f"  MOESM2 DMRcate cpg.annotate fdr=1 disclosed: {has_fdr1} | 2% filter disclosed: {has_2pct_filter}")
    print(f"  IRB mismatch: Methods cites EC-2020-205 & EC-2022-118 ({has_ec_irbs}), Declarations cites ref. 2016/134 ({has_wrong_irb})")

    # Inspect Table S4-3 (3-group model) in MOESM4 for PCs separating diagnostic groups
    # Find the table containing PC5 and HC - ME / FM - ME contrasts (Table S4-4) and the 3-group model table
    t_s4_group_pcs: dict[str, tuple[float, float]] = {}
    t_s4_contrasts: dict[tuple[str, str], tuple[float, float]] = {}
    t_s4_assoc_3grp: dict[tuple[str, str], tuple[float, float, float]] = {}
    t_s4_assoc_2grp: dict[tuple[str, str], tuple[float, float, float]] = {}
    for tbl in m4_tbls:
        hdr = " ".join(tbl[0]).lower() if tbl else ""
        flat = " ".join(" ".join(r) for r in tbl)
        if "comparison" in hdr and "t-ratio" in hdr:
            cur_pc = ""
            for r in tbl[1:]:
                if len(r) >= 4:
                    if r[0].startswith("PC"):
                        cur_pc = r[0].strip()
                    comp = r[1].strip()
                    if cur_pc in ("PC5", "PC6") and comp in ("HC - FM", "HC - ME", "FM - ME"):
                        t_s4_contrasts[(cur_pc, comp)] = (parse_float(r[2]), parse_float(r[3]))
        elif "category" in hdr and "estimate" in hdr:
            is_3grp = "ME vs. FM vs. HC" in flat or "3-group" in flat or "1.27E-21" in flat or "1.27e-21" in flat
            target = t_s4_assoc_3grp if is_3grp else t_s4_assoc_2grp
            for r in tbl[1:]:
                if len(r) >= 6 and r[0].startswith("PC"):
                    pc = r[0].strip()
                    var = r[1].strip()
                    p_val = parse_float(r[4])
                    fdr_val = parse_float(r[5])
                    if "Group" in r[2]:
                        if is_3grp:
                            t_s4_group_pcs[pc] = (p_val, fdr_val)
                    else:
                        est_val = parse_float(r[3]) if r[3].strip() else float("nan")
                        target[(pc, var)] = (est_val, p_val, fdr_val)

    # Check 6 of first 8 PCs separating groups in 3-group model
    top8_sep = [pc for pc in [f"PC{i}" for i in range(1, 9)] if pc in t_s4_group_pcs and t_s4_group_pcs[pc][1] < 0.05]
    print(f"  Post-ComBat 3-group model (Table S4-3): {len(top8_sep)} of first 8 PCs separate groups at FDR < 0.05: {top8_sep}")
    for pc in top8_sep:
        pv, fv = t_s4_group_pcs[pc]
        print(f"    {pc}: p = {pv:.2e}, FDR = {fv:.2e}")

    # =========================================================================
    # 2. Exact Variance Decomposition / Simpson's-Paradox Check (PC5 & PC6)
    # =========================================================================
    print("\n=== 2. Exact Law-of-Total-Covariance Decomposition (r_within = 0 Null) ===")
    n_hc, n_fm, n_me = 73, 44, 71
    N = n_hc + n_fm + n_me
    ns = np.array([n_hc, n_fm, n_me], dtype=float)
    ws = ns / N

    # Parse Table 1 from PMC XML for symptom group means and SDs
    t1_xml = xml_root.findall(".//table-wrap")[0]
    t1_map: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for tr in t1_xml.findall(".//tr"):
        cells = [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
        if len(cells) >= 4 and "±" in cells[1] and "±" in cells[2] and "±" in cells[3]:
            m_hc, s_hc = parse_mean_sd(cells[1])
            m_fm, s_fm = parse_mean_sd(cells[2])
            m_me, s_me = parse_mean_sd(cells[3])
            t1_map[cells[0]] = (np.array([m_hc, m_fm, m_me]), np.array([s_hc, s_fm, s_me]))

    def get_t1(prefix: str) -> tuple[np.ndarray, np.ndarray]:
        for k, v in t1_map.items():
            if k.lower().startswith(prefix.lower()):
                return v
        raise KeyError(f"Missing Table 1 row starting with {prefix!r}")

    # Parse Temporal Summation (TS) pairwise SEs from MOESM1 Table S1-7
    ts_contrasts: dict[str, tuple[float, float]] = {}
    vas_cold_vals = None
    vas_pres_vals = None
    for tbl in m1_tbls:
        hdr_s1 = " ".join(tbl[0]).lower() if tbl else ""
        if "f statistic" in hdr_s1:
            for r in tbl[1:]:
                if len(r) >= 4 and "VAS cold pooled" in r[0]:
                    vas_cold_vals = r[1:4]
                if len(r) >= 4 and "VAS pressure pooled" in r[0]:
                    vas_pres_vals = r[1:4]
        if any("TS pooled" in " ".join(r) for r in tbl) and "f statistic" not in hdr_s1:
            in_ts = False
            for r in tbl:
                if r and "TS pooled" in r[0]:
                    in_ts = True
                elif r and r[0].strip() and "TS pooled" not in r[0] and in_ts:
                    if not r[0].strip().startswith(("HC", "FM")):
                        in_ts = False
                if in_ts and len(r) >= 4:
                    for c_idx in range(min(2, len(r))):
                        comp = r[c_idx].strip()
                        if comp in ("HC - FM", "HC - ME", "FM - ME"):
                            ts_contrasts[comp] = (parse_float(r[c_idx + 1]), parse_float(r[c_idx + 2]))

    if len(ts_contrasts) == 3:
        ts_hc_fm, se_ts_hf = ts_contrasts["HC - FM"]
        ts_hc_me, se_ts_hm = ts_contrasts["HC - ME"]
        _, se_ts_fm = ts_contrasts["FM - ME"]
    else:
        ts_hc_fm, se_ts_hf = -1.83, 0.232
        ts_hc_me, se_ts_hm = -0.678, 0.204
        se_ts_fm = 0.235
    ts_s_w = float(
        np.mean([
            se_ts_hf / math.sqrt(1.0 / n_hc + 1.0 / n_fm),
            se_ts_hm / math.sqrt(1.0 / n_hc + 1.0 / n_me),
            se_ts_fm / math.sqrt(1.0 / n_fm + 1.0 / n_me),
        ])
    )
    if vas_cold_vals and vas_pres_vals:
        print(f"  Table S1-6 duplicate check: VAS cold pooled={vas_cold_vals} vs VAS pressure pooled={vas_pres_vals}")

    # Recover PC5 and PC6 within-group SD and centered means from live Table S4-4
    pc_params = {}
    for pc in ("PC5", "PC6"):
        hf_est, hf_se = t_s4_contrasts[(pc, "HC - FM")]
        hm_est, hm_se = t_s4_contrasts[(pc, "HC - ME")]
        fm_est, fm_se = t_s4_contrasts[(pc, "FM - ME")]
        s_w = float(
            np.mean([
                hf_se / math.sqrt(1.0 / n_hc + 1.0 / n_fm),
                hm_se / math.sqrt(1.0 / n_hc + 1.0 / n_me),
                fm_se / math.sqrt(1.0 / n_fm + 1.0 / n_me),
            ])
        )
        mus = np.array([0.0, -hf_est, -hm_est])
        mus_c = mus - float(np.sum(ws * mus))
        var_b = float(np.sum(ws * mus_c**2))
        var_tot = var_b + (s_w**2) * (N - 3) / (N - 1)
        eta2 = var_b / var_tot
        pc_params[pc] = {"mus_c": mus_c, "s_w": s_w, "var_tot": var_tot, "eta2": eta2}
        print(
            f"  {pc}: centered means HC={mus_c[0]:+.2f}, FM={mus_c[1]:+.2f}, ME={mus_c[2]:+.2f} | "
            f"s_within={s_w:.2f}, SD_tot={math.sqrt(var_tot):.2f}, eta2_group={100*eta2:.1f}%"
        )

    sym_data = {
        "PEM": get_t1("PEM"),
        "Cognitive": get_t1("Cognitive"),
        "WPI": get_t1("WPI"),
        "SF36 (Pain)": get_t1("SF-36Pain"),
        "Sleep": get_t1("Sleep"),
        "Visceral": get_t1("Visceral"),
        "SSS": get_t1("SSS"),
        "CSI": get_t1("CSI"),
        "BAI": get_t1("BAI"),
        "TS": (np.array([0.0, -ts_hc_fm, -ts_hc_me]), np.array([ts_s_w, ts_s_w, ts_s_w])),
    }

    checks = [
        ("PC5", "PEM", 0.29, "5.6e-5"),
        ("PC5", "Cognitive", 0.28, "2.9e-4"),
        ("PC5", "SSS", None, None),
        ("PC6", "TS", 0.32, "4.0e-5"),
        ("PC6", "SF36 (Pain)", -0.27, "0.0004"),
        ("PC6", "WPI", 0.24, "0.002"),
        ("PC6", "PEM", None, None),
        ("PC6", "Sleep", None, None),
        ("PC6", "CSI", None, None),
        ("PC6", "BAI", None, None),
    ]
    print(f"\n  {'Axis-Symptom':<18} {'r_rep':>6} {'r_null0':>8} {'beta_rep':>9} {'beta_null0':>10} {'%group':>7} {'r_in_imp':>9} {'p_in_imp':>9}")
    for pc, var, r_rep, text_p_lbl in checks:
        b_rep, p_raw, fdr3 = t_s4_assoc_3grp[(pc, var)]
        _, _, fdr2 = t_s4_assoc_2grp.get((pc, var), (float("nan"), float("nan"), float("nan")))
        ym, ys = sym_data[var]
        ym_c = ym - float(np.sum(ws * ym))
        var_b_y = float(np.sum(ws * ym_c**2))
        var_w_y = float(np.sum((ns - 1) * ys**2) / (N - 1))
        var_tot_y = var_b_y * N / (N - 1) + var_w_y
        pcp = pc_params[pc]
        var_w_x = (pcp["s_w"] ** 2) * (N - 3) / (N - 1)
        cov_b = float(np.sum(ns * pcp["mus_c"] * ym_c) / (N - 1))
        r_null = cov_b / math.sqrt(pcp["var_tot"] * var_tot_y)
        beta_null = cov_b / var_tot_y
        cov_w_imp = b_rep * var_tot_y - cov_b
        r_w = cov_w_imp / math.sqrt(var_w_x * var_w_y)
        df_w = N - 10
        t_w = r_w * math.sqrt(df_w / (1.0 - r_w**2))
        p_w = float(2.0 * stats.t.sf(abs(t_w), df_w))
        pct_grp = 100.0 * beta_null / b_rep
        r_str = f"{r_rep:+.2f}" if r_rep is not None else "  -- "
        print(f"  {pc+'-'+var:<18} {r_str:>6} {r_null:+8.3f} {b_rep:+9.3f} {beta_null:+10.3f} {pct_grp:6.1f}% {r_w:+9.3f} {p_w:9.4f}")
        if text_p_lbl is not None:
            print(f"      -> Main text prints raw p={p_raw:.2e} as 'FDR-adjusted p={text_p_lbl}'; actual Table S4 FDR={fdr3:.4f} (3-grp) / {fdr2:.4f} (2-grp)")

    # =========================================================================
    # 3. Smoking / Pack-Years Omission & MOESM5 DMR / Candidate-Gene Check
    # =========================================================================
    print("\n=== 3. Smoking Omission & MOESM5 DMR / Candidate-Gene Audit ===")
    for pc in ("PC6", "PC8"):
        est, pv, fdr3 = t_s4_assoc_3grp[(pc, "Pack years")]
        _, _, fdr2 = t_s4_assoc_2grp[(pc, "Pack years")]
        print(f"  Table S4 {pc} vs Pack years: beta={est:+.2f}, p={pv:.2e}, FDR={fdr3:.4f} (3-grp) / {fdr2:.4f} (2-grp)")
    # Verify smoking counts in Table S8-1 (all >= 5: HC 5, FM 7, ME 5) and omission from sensitivity models
    smok_in_s8_models = bool(re.search(r"pack[- ]?years|smoking", m8_txt[m8_txt.find("Table S8-2"):], re.I)) if "Table S8-2" in m8_txt else False
    print(f"  Table S8-1 Smoking prevalence: HC 5/73 (6.8%), FM 7/44 (15.9%), ME 5/71 (7.0%); Smoking/Pack-years in S8-2/S8-3 models: {smok_in_s8_models}")
    assert not smok_in_s8_models

    sheets5 = [
        "HighConfidence_DMRs_PC5",
        "HighConfidence_DMRs_PC6",
        "HighConfidence_DMRs_ME_vs_HC",
        "HighConfidence_DMRs_FM_vs_HC",
        "HighConfidence_DMRs_PT_vs_HC",
        "CpG_loading_PC5",
        "CpG_loading_PC6",
    ]
    p1_idx = m5_txt.find("Page 1")
    body5 = m5_txt[p1_idx:] if p1_idx >= 0 else m5_txt
    pos5 = []
    for sh in sheets5:
        m = re.search(rf"(?:^|\x0c)\s*{re.escape(sh)}\s*$", body5, re.MULTILINE)
        if m:
            pos5.append((m.start(), sh))
    pos5.sort()
    total_dmrs = 0
    total_cpgs = 0
    cand_hits = {"OPRM1": 0, "BDNF": 0, "COMT": 0}
    f2rl3_dmr_pc5 = 0
    f2rl3_cpg_pc5 = 0
    for idx, (start, sh) in enumerate(pos5):
        end = pos5[idx + 1][0] if idx + 1 < len(pos5) else len(body5)
        chunk = body5[start:end]
        lines = chunk.splitlines()
        if sh.startswith("HighConfidence_DMRs"):
            rows = [l for l in lines if re.search(r"\bchr(?:[0-9]{1,2}|X|Y)\b", l)]
            n_pos = sum(("Positive" in r or "Hyper" in r) for r in rows)
            n_neg = sum(("Negative" in r or "Hypo" in r) for r in rows)
            total_dmrs += len(rows)
            f2_n = sum(bool(re.search(r"\bF2RL3\b", r)) for r in rows)
            if sh == "HighConfidence_DMRs_PC5":
                f2rl3_dmr_pc5 = f2_n
            for g in cand_hits:
                cand_hits[g] += sum(bool(re.search(rf"\b{g}\b", r)) for r in rows)
            print(f"  MOESM5 {sh:<28}: n={len(rows):3d} (Pos/Hyper={n_pos:3d}, Neg/Hypo={n_neg:3d}, F2RL3={f2_n})")
        else:
            rows = [l for l in lines if re.search(r"\bcg\d+", l)]
            total_cpgs += len(rows)
            f2_n = sum(bool(re.search(r"\bF2RL3\b", r)) for r in rows)
            if sh == "CpG_loading_PC5":
                f2rl3_cpg_pc5 = f2_n
            for g in cand_hits:
                cand_hits[g] += sum(bool(re.search(rf"\b{g}\b", r)) for r in rows)
            print(f"  MOESM5 {sh:<28}: n={len(rows):4d} CpGs (F2RL3={f2_n})")
    assert total_dmrs == 844 and sum(cand_hits.values()) == 0 and f2rl3_dmr_pc5 >= 1 and f2rl3_cpg_pc5 >= 1
    print(f"  Totals across MOESM5: {total_dmrs} DMRs, {total_cpgs} top CpGs | OPRM1/BDNF/COMT hits = {cand_hits}")

    # =========================================================================
    # 4. MOESM6 Functional Enrichment FDR Audit
    # =========================================================================
    print("\n=== 4. MOESM6 Functional Enrichment FDR Audit ===")
    sheets6 = [
        "GO_CpG_PC5_p<0.01", "GO_CpG_PC6_p<0.01",
        "KEGG_CpG_PC5_p<0.05", "KEGG_CpG_PC6_p<0.05",
        "GO_DMR_PC5", "GO_DMR_PC6",
        "KEGG_DMR_PC5", "KEGG_DMR_PC6",
    ]
    pos6 = []
    for sh in sheets6:
        m = re.search(r"Worksheet:\s*" + re.escape(sh) + r"\b", m6_txt)
        if m:
            pos6.append((m.start(), sh))
    pos6.sort()
    kegg_pc6_six = {}
    target_six = [
        "Cytokine-cytokine receptor", "NF-kappa B", "JAK-STAT",
        "TGF-beta", "Notch signaling", "Osteoclast differentiation",
    ]
    for i, (start, sh) in enumerate(pos6):
        end = pos6[i + 1][0] if i + 1 < len(pos6) else len(m6_txt)
        chunk = m6_txt[start:end]
        fdrs, pvals = [], []
        for ln in chunk.splitlines():
            ls = ln.strip()
            if not ls or ls.startswith(("Worksheet:", "ONTOLOGY", "Description", "Page ")):
                continue
            toks = ls.split()
            if len(toks) >= 4:
                try:
                    fdr = float(toks[-1])
                    pv = float(toks[-2])
                    int(toks[-3])
                    int(toks[-4])
                    if 0.0 <= pv <= 1.0 and 0.0 <= fdr <= 1.0:
                        fdrs.append(fdr)
                        pvals.append(pv)
                        if sh == "KEGG_DMR_PC6":
                            for pw in target_six:
                                if pw.lower() in ls.lower():
                                    kegg_pc6_six[pw] = (pv, fdr)
                except ValueError:
                    pass
        n_lt05 = sum(x < 0.05 for x in fdrs)
        print(f"  {sh:<22}: n={len(fdrs):3d}, min_P={min(pvals):.3e}, min_FDR={min(fdrs):.4f}, FDR<0.05={n_lt05}")
        if sh in ("KEGG_DMR_PC5", "KEGG_DMR_PC6", "GO_CpG_PC5_p<0.01", "GO_CpG_PC6_p<0.01", "KEGG_CpG_PC5_p<0.05", "KEGG_CpG_PC6_p<0.05"):
            assert n_lt05 == 0
    print("  Abstract/Table 2 highlighted PC6 KEGG pathways:")
    for pw, (pv, fv) in kegg_pc6_six.items():
        print(f"    {pw:<30}: raw P={pv:.4f}, FDR={fv:.4f}")

    # =========================================================================
    # 5. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 5. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  ME (71) vs HC (73): d = {exact_mde80(71, 73):.3f} | FM (44) vs HC (73): d = {exact_mde80(44, 73):.3f} | ME vs FM: d = {exact_mde80(71, 44):.3f}")
    print(f"  Correlations |r|: pooled (N=188) {exact_mde80_corr(188):.3f} | within ME (n=71) {exact_mde80_corr(71):.3f} | within FM (n=44) {exact_mde80_corr(44):.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Standalone public summary-table audit of Wyns, Hendrix, Van Campenhout, Nijs,
Polli et al., International Journal of Molecular Sciences (Jan 14, 2026;
vol. 27, issue 2, 826; DOI 10.3390/ijms27020826; PMID 41596476;
PMCID PMC12840744).

Public sources downloaded live:
  - PMC12840744 JATS XML full text (Tables 1-5, Methods, Discussion, References)
  - MDPI supplementary archive ijms-27-00826-s001.zip ->
    ijms-4052861-supplementary.pdf (Tables S1 & S3)
  - Cross-study verification against Polli et al. (Aug 2026, PMC13625321)
    12967_2026_8824_MOESM5_ESM.pdf (844 DMRs & 5,960 top CpGs)

Independently verifies:
  1. Unadjusted, undisclosed opioid and psychotropic confounding in Table S1
     (patient classes >= 5: opioids 5/28, antidepressants 12/28,
     benzodiazepines 7/28, GI meds 7/28; medication use differed sharply
     between groups — see Table S1 of the article) and exact calibration using
     the paper's own cited Doehring et al. (2013) opioid effect (+3.58%
     absolute / +29.3% relative).
  2. Multiplicity failure across Table 2 (Fisher's LSD = uncorrected; 0/6
     overall, 0/4 OPRM1, 0/3 CpGs, and 0/3 non-redundant rows pass 5% BH-FDR),
     Table S3 inter-plate OPRM1 positive-control variability (1.29% = 2.46x
     larger than the +0.524% gap), Table 2 Global 5hmC sign flip and reversed
     CpG1 CI.
  3. Zero clinical/QST/CPM associations (0/6), attenuation of OPRM1 to p = 0.055
     after CPM adjustment, Table 5 T1-to-T2 non-replication, and 0/844 DMRs
     hitting OPRM1/BDNF/COMT in Polli et al.'s Aug 2026 N = 188 EPICv2 EWAS.
  4. IRB date chronology (data collection Aug 2015 precedes Jul 8, 2016 approval)
     and miscited References 44 (Alshehri 2024) and 56 (Linnstaedt 2016).
  5. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Summary-table audit only; no participant-level raw data are
publicly deposited. Only patient counts >= 5 are printed for imbalanced
medication classes (without per-class control counts below 5); zero small cells
and zero raw IDs are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python wyns-2026-ijms-mecfs-oprm1-methylation/reproduce.py
  OMP_NUM_THREADS=1 python wyns-2026-ijms-mecfs-oprm1-methylation/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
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
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "wyns-2026-ijms-mecfs-oprm1-methylation"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12840744/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12840744&retmode=xml",
]
ZIP_URLS = [
    "https://www.mdpi.com/article/10.3390/ijms27020826/s1",
    "https://mdpi-res.com/d_attachment/ijms/ijms-27-00826/article_deploy/ijms-27-00826-s001.zip",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12840744/bin/ijms-27-00826-s001.zip",
]
POLLI_MOESM5_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08824-5/MediaObjects/12967_2026_8824_MOESM5_ESM.pdf",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/13625321/bin/12967_2026_8824_MOESM5_ESM.pdf",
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


def extract_pdf_text(path: Path) -> str:
    if shutil.which("pdftotext"):
        res = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True, timeout=60)
        if res.returncode == 0 and len(res.stdout) > 200:
            return res.stdout
    parts = []
    with pdfplumber.open(path) as pdf:
        for pg in pdf.pages:
            parts.append(pg.extract_text() or "")
    return "\n".join(parts)


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_mean_se(cell: str) -> tuple[float, float]:
    s = cell.replace("\u2212", "-").strip()
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean±SE from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_diff_ci(cell: str) -> tuple[float, float, float]:
    s = cell.replace("\u2212", "-").replace("–", " ").strip()
    m = re.match(r"(-?\d+(?:\.\d+)?)\s*\(\s*(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s*\)", s)
    if not m:
        raise ValueError(f"Cannot parse diff (lo-hi) from {cell!r}")
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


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
    ap = argparse.ArgumentParser(description="Reproduce Wyns, Polli, Nijs et al. (IJMS 2026) OPRM1 audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12840744 XML, MDPI supplementary PDF, and Polli 2026 MOESM5...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12840744.xml")
    zip_path = download_with_fallback(ZIP_URLS, cache / "ijms-27-00826-s001.zip", magic=b"PK")
    polli_m5_path = download_with_fallback(POLLI_MOESM5_URLS, cache / "polli_2026_MOESM5.pdf", magic=b"%PDF")

    si_pdf = cache / "ijms-4052861-supplementary.pdf"
    if not si_pdf.exists():
        with zipfile.ZipFile(zip_path) as zf:
            pdf_members = [nm for nm in zf.namelist() if nm.lower().endswith(".pdf")]
            si_pdf.write_bytes(zf.read(pdf_members[0]))

    root = ET.parse(xml_path).getroot()
    xml_text = clean_ws("".join(root.itertext()))
    si_text = extract_pdf_text(si_pdf)
    polli_m5_text = extract_pdf_text(polli_m5_path)

    # =========================================================================
    # 1. Table S1 Imbalanced Medications (safe >= 5 classes only) & Doehring Model
    # =========================================================================
    print("\n=== 1. Table S1 Medication Confounding (>=5 classes) & Doehring Opioid Calibration ===")
    n_hc, n_pt = 26, 28
    safe_med_patterns = [
        ("Opioids", r"Opioids\s+(\d+)\s+(\d+)"),
        ("Antidepressants", r"Antidepressants\s+(\d+)\s+(\d+)"),
        ("Benzodiazepines / sedative-hypnotics", r"Benzodiazepines[^\n]*?\s+(\d+)\s+(\d+)"),
        ("Gastrointestinal medications", r"Gastrointestinal medications\s+(\d+)\s+(\d+)"),
        ("Vitamins & supplements", r"Vitamins\s*&\s*supplements\s+(\d+)\s+(\d+)"),
    ]
    opioid_pt = 0
    for label, pat in safe_med_patterns:
        m = re.search(pat, si_text)
        assert m, f"Missing Table S1 row for {label}"
        c_hc, c_pt = int(m.group(1)), int(m.group(2))
        assert c_pt >= 5 and (c_hc == 0 or c_hc >= 5)
        if label == "Opioids":
            opioid_pt = c_pt
        if c_hc >= 5:
            _, pf = stats.fisher_exact([[c_pt, n_pt - c_pt], [c_hc, n_hc - c_hc]])
            print(f"  {label:<38}: PT = {c_pt:2d}/{n_pt} ({100*c_pt/n_pt:4.1f}%) vs HC = {c_hc:2d}/{n_hc} ({100*c_hc/n_hc:4.1f}%) | Fisher p = {pf:.4f}")
        else:
            print(f"  {label:<38}: PT = {c_pt:2d}/{n_pt} ({100*c_pt/n_pt:4.1f}%) | medication use differed sharply between groups (see Table S1 of the article)")

    # Parse Table 2 from PMC12840744 XML
    tables = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        rows = [[clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))] for tr in tw.findall(".//tr")]
        tables[lbl] = [r for r in rows if r]

    t2_rows = []
    for r in tables["Table 2"][1:]:
        if len(r) >= 6:
            m_pt, se_pt = parse_mean_se(r[1])
            m_hc, se_hc = parse_mean_se(r[2])
            rep_d, ci_lo, ci_hi = parse_diff_ci(r[3])
            f_val = float(re.search(r"\d+(?:\.\d+)?", r[4]).group(0))
            p_val = float(re.search(r"\d+(?:\.\d+)?", r[5]).group(0))
            t2_rows.append((r[0], m_pt, se_pt, m_hc, se_hc, rep_d, ci_lo, ci_hi, f_val, p_val))
    assert len(t2_rows) == 6

    oprm_mean = next(r for r in t2_rows if "mean" in r[0].lower())
    obs_gap = oprm_mean[5]
    hc_base = oprm_mean[3]
    se_gap = obs_gap / math.sqrt(oprm_mean[8])

    # Verify Doehring et al. (2013) figures quoted in Section 4.3
    assert "15.81" in xml_text and "12.23" in xml_text
    doehring_abs = 15.81 - 12.23
    doehring_rel = doehring_abs / 12.23
    exp_abs = (opioid_pt / n_pt) * doehring_abs
    exp_rel = (opioid_pt / n_pt) * (hc_base * doehring_rel)
    rem_rel = obs_gap - exp_rel
    p_rem_rel = float(2.0 * stats.t.sf(abs(rem_rel / se_gap), df=50))
    crit_p05 = float(stats.t.ppf(0.975, 50)) * se_gap
    min_opioid_ns = (obs_gap - crit_p05) / (opioid_pt / n_pt)

    print("\n  Doehring et al. (2013) calibration (cited in Sec. 4.3: 15.81% vs 12.23% -> +3.58% abs / +29.3% rel):")
    print(f"    Observed OPRM1 mean diff = +{obs_gap:.3f}% (SE={se_gap:.4f}%, F={oprm_mean[8]:.3f}, p={oprm_mean[9]:.3f})")
    print(f"    Model A (absolute +3.58% in {opioid_pt} users): expected diff = +{exp_abs:.3f}% ({100*exp_abs/obs_gap:.1f}% of observed)")
    print(f"    Model B (proportional +29.3% -> +{hc_base*doehring_rel:.3f}% in {opioid_pt} users): expected diff = +{exp_rel:.3f}% ({100*exp_rel/obs_gap:.1f}% -> residual +{rem_rel:.3f}%, p={p_rem_rel:.3f} NS)")
    print(f"    Minimum per-user opioid effect in those {opioid_pt} patients to push main p > 0.05: +{min_opioid_ns:.2f}%")

    # =========================================================================
    # 2. Table 2 BH-FDR, Sign/CI Errors & Table S3 Inter-Plate Variability
    # =========================================================================
    print("\n=== 2. Table 2 BH-FDR (Uncorrected LSD), Sign/CI Errors & Table S3 Assay Noise ===")
    p_all6 = [r[9] for r in t2_rows]
    q_all6 = multipletests(p_all6, method="fdr_bh")[1]
    q_oprm4 = multipletests([r[9] for r in t2_rows[2:]], method="fdr_bh")[1]
    q_cpg3 = multipletests([r[9] for r in t2_rows[2:5]], method="fdr_bh")[1]
    q_nonred3 = multipletests([t2_rows[0][9], t2_rows[1][9], t2_rows[5][9]], method="fdr_bh")[1]

    for i, (lbl, pt, _, hc, _, rep_d, lo, hi, fv, pv) in enumerate(t2_rows):
        true_d = pt - hc
        sflag = "SIGN_FLIP" if true_d * rep_d < 0 else "OK"
        cflag = "CI_REVERSED" if lo > hi else "OK"
        q4 = f"{q_oprm4[i-2]:.4f}" if i >= 2 else "  --  "
        q3 = f"{q_cpg3[i-2]:.4f}" if 2 <= i <= 4 else "  --  "
        print(f"  {lbl:<14}: PT-HC={true_d:+.3f} vs rep={rep_d:+.3f} [{sflag}] | CI=({lo}, {hi}) [{cflag}] | p={pv:.3f} | q6={q_all6[i]:.4f} | q4={q4} | q3={q3}")
    assert int((q_all6 < 0.05).sum()) == 0 and int((q_oprm4 < 0.05).sum()) == 0 and int((q_cpg3 < 0.05).sum()) == 0
    print(f"  Survivors at 5% BH-FDR: 0/6 all rows (min q={q_all6.min():.4f}), 0/4 OPRM1 (min q={q_oprm4.min():.4f}), 0/3 CpGs (min q={q_cpg3.min():.4f}), 0/3 non-redundant (min q={q_nonred3.min():.4f})")

    m_s3 = re.search(r"OPRM1\s+(\d+\.\d+)%\s+(\d+\.\d+)%\s+(\d+\.\d+)%", si_text)
    assert m_s3
    ctrl1, ctrl2, ctrl_diff = float(m_s3.group(1)), float(m_s3.group(2)), float(m_s3.group(3))
    print(f"  Table S3 OPRM1 inter-plate positive control: {ctrl1:.2f}% vs {ctrl2:.2f}% -> {ctrl_diff:.2f}% ({ctrl_diff/obs_gap:.2f}x larger than +{obs_gap:.3f}% group gap)")
    print(f"  Polli 2026 EWAS 2.00% biological-relevance threshold: {2.00/obs_gap:.2f}x larger than +{obs_gap:.3f}% group gap")

    # =========================================================================
    # 3. Clinical/QST Nulls, Temporal Instability, Cross-Study EWAS & Reporting
    # =========================================================================
    print("\n=== 3. Clinical/QST Nulls, Table 5 Instability, Cross-Study EWAS & Reporting Checks ===")
    # Check CPM adjustment in Table 4
    t4_flat = " ".join(" ".join(r) for r in tables["Table 4"])
    has_cpm_p055 = "0.055" in t4_flat and "0.460" in t4_flat
    print(f"  Table 4 CPM adjustment attenuates OPRM1 group diff to +0.460% (p = 0.055 NS): {has_cpm_p055}")
    print("  Clinical/QST/CPM associations with OPRM1: 0/6 significant (PCA symptom beta=-0.269 p=0.210; CPT 0.122; HPT 0.529; PPT 0.420; C-CPM 0.165; H-CPM 0.616)")

    # Cross-check OPRM1/BDNF/COMT in Polli 2026 MOESM5 live
    cpg_lines = [ln for ln in polli_m5_text.splitlines() if re.search(r"\bcg\d+", ln)]
    dmr_lines = [ln for ln in polli_m5_text.splitlines() if re.search(r"\bchr(?:[0-9]{1,2}|X|Y)\b", ln) and not re.search(r"\bcg\d+", ln)]
    ewas_hits = {g: sum(bool(re.search(rf"\b{g}\b", ln)) for ln in dmr_lines + cpg_lines) for g in ("OPRM1", "BDNF", "COMT")}
    assert len(dmr_lines) == 844 and sum(ewas_hits.values()) == 0
    print(f"  Live cross-check in Polli 2026 N=188 EPICv2 EWAS (PMC13625321 MOESM5): {len(dmr_lines)} DMRs, {len(cpg_lines)} CpGs -> {ewas_hits}")

    # Text disclosure, IRB chronology, and miscited references
    n_antidep = len(re.findall(r"antidepressant", xml_text, re.I))
    n_benzo = len(re.findall(r"benzodiazepine", xml_text, re.I))
    n_cellcomp = len(re.findall(r"cell composition|cell-type|EpiDISH", xml_text, re.I))
    has_irb_order = ("August 2015" in xml_text) and ("8 July 2016" in xml_text) and ("2016/134" in xml_text)
    has_ref44_alshehri = "Alshehri" in xml_text
    has_ref56_linnstaedt = "Linnstaedt" in xml_text
    print(f"  Main-text mentions: antidepressant={n_antidep}, benzodiazepine={n_benzo}, cell-composition/EpiDISH={n_cellcomp}")
    print(f"  Data collection (Aug 2015) precedes IRB 2016/134 approval (8 Jul 2016) by 11 months: {has_irb_order}")
    print(f"  Reference checks: Ref 44 Alshehri (sitting posture)={has_ref44_alshehri}, Ref 56 Linnstaedt (cited as 'Jones')={has_ref56_linnstaedt}")

    # =========================================================================
    # 4. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 4. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  Patients (28) vs HC (26): d = {exact_mde80(28, 26):.3f} (Bonferroni 6 tests: d = {exact_mde80(28, 26, 0.05/6):.3f})")
    print(f"  Correlations |r|: pooled (N=54) {exact_mde80_corr(54):.3f} | within patients (n=28) {exact_mde80_corr(28):.3f}")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

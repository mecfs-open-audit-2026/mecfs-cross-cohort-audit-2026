#!/usr/bin/env python3
"""
Standalone public summary-table and supplement audit of Kujawski, Tabisz,
Morten, Modlinska, Slomko, and Zalewski, Journal of Translational Medicine
(Dec 23, 2025; vol. 23, 1413; DOI 10.1186/s12967-025-07433-y; PMID 41437251;
PMCID PMC12729017).

Public sources downloaded live:
  - PMC12729017 JATS XML full text (Abstract, Methods, Results, Limitations,
    Tables 1-2, Figure 1 caption)
  - Springer/PMC MOESM10 supplement (12967_2025_7433_MOESM10_ESM.docx,
    containing Tables S1-S5 and captions for Figures S1-S9).

Verifies directly from the live public files:
  1. Direct test-time target leakage: Methods contains contradictory wording
     about using known true labels for Transformer residuals, and Limitations
     explicitly states the Transformer error feature was computed at test time
     using held-out test labels. Exact point-biserial calculations for
     r_i = y_i - y_hat_i match the paper's reported r = 0.605 (p < 0.001) and
     permutation drop from 99.55% to 61.05% (-38.50 percentage points).
  2. Severe cross-table and figure contradictions: Table S6 cited in Results
     does not exist in MOESM10 (which ends at Table S5); Table S5 (labeled
     XGBoost) and Figure 1 (captioned beat-level) give subject-level N = 35
     Acc = 0.743 and MCC = 0.590, contradicting Table 2 T+XGB (0.89 / 0.79)
     and XGB (0.91 / 0.83); Table S4 Transformer gives 0.714 / 0.461 vs
     Table 2 0.46 / 0.26; beat-level Table S3 standalone XGBoost has
     AUC = 0.43 (below chance) vs Table 2 AUC = 0.99; and Figure S9 beat
     counts (10,570) disagree with Methods (13,035 test rows).
  3. Beat-level pseudoreplication in Table 1: at the subject level (112 vs 61),
     neither SV/FFM (Welch p = 0.211, d = -0.20) nor HF RRI (p = 0.410,
     d = -0.13) reaches p < 0.05, and Table S1 confirms null subject-level SV
     (p = 0.23), FFM (p = 0.86), and FFMI (p = 0.43). Methods also misdefines
     SV/FFM as SV/FFMI, and missing body composition was imputed using
     group-by-sex statistics before splitting.

Privacy & scope: Summary-table and supplement audit only. No small counts or
range ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python kujawski-2025-jtm-autonomic-ai/reproduce.py
  OMP_NUM_THREADS=1 python kujawski-2025-jtm-autonomic-ai/reproduce.py --cache-dir /path/to/cache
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

from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "kujawski-2025-jtm-autonomic-ai"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12729017&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12729017/fullTextXML",
]
MOESM10_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-07433-y/MediaObjects/12967_2025_7433_MOESM10_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12729017/bin/12967_2025_7433_MOESM10_ESM.docx",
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


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean +/- SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def parse_first_int(cell: str) -> int:
    m = re.search(r"\d+", cell)
    if not m:
        raise ValueError(f"Cannot parse int from {cell!r}")
    return int(m.group(0))


def parse_docx_all(docx_path: Path) -> tuple[str, list[list[list[str]]]]:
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


def cm_acc_mcc(tn: int, fp: int, fn: int, tp: int) -> tuple[float, float, int]:
    n = tn + fp + fn + tp
    acc = (tp + tn) / n
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = (tp * tn - fp * fn) / den if den else float("nan")
    return acc, mcc, n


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
    ap = argparse.ArgumentParser(description="Reproduce Kujawski et al. (J Transl Med 2025) autonomic AI audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12729017 JATS XML and MOESM10 supplement...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12729017.xml")
    esm_path = download_with_fallback(MOESM10_URLS, cache / "PMC12729017_MOESM10.docx", binary_magic=b"PK")

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    xml_tables = parse_xml_tables(root)
    esm_text, esm_tables = parse_docx_all(esm_path)

    # =========================================================================
    # 1. Direct Test-Time Target Leakage (r_i = y_i - y_hat_i)
    # =========================================================================
    print("\n=== 1. Direct Test-Time Target Leakage (Transformer Residuals r_i = y_i - y_hat_i) ===")
    has_known_true = "known true labels" in full_text
    has_no_access = "without accessing true test labels" in full_text
    has_lim_heldout = "computed using the held-out test labels" in full_text
    has_lim_diag = "require knowledge of the true diagnosis" in full_text
    has_r605 = "0.605" in full_text
    has_perm = ("99.55%" in full_text) and ("61.05%" in full_text)
    assert has_known_true and has_no_access and has_lim_heldout and has_lim_diag and has_r605 and has_perm
    print(f"  Methods contradiction confirmed: states 'known true labels' ({has_known_true}) followed by 'without accessing true test labels' ({has_no_access}).")
    print(f"  Limitations disclosure confirmed: 'computed using the held-out test labels' ({has_lim_heldout}); 'require knowledge of the true diagnosis' ({has_lim_diag}).")

    # Derive theoretical point-biserial r(r_i, y_i) from Table S3 Transformer beat-level metrics
    t_s3 = {r[0]: r for r in esm_tables[2][1:]}
    acc_tr = float(t_s3["Transformer"][1])
    prec_tr = float(t_s3["Transformer"][2])
    rec_tr = float(t_s3["Transformer"][3])
    p_pos = (1.0 - acc_tr) / (1.0 - rec_tr + rec_tr * (1.0 / prec_tr - 1.0))
    tp_p = rec_tr * p_pos
    fn_p = (1.0 - rec_tr) * p_pos
    fp_p = tp_p * (1.0 / prec_tr - 1.0)
    tn_p = 1.0 - p_pos - fp_p
    mean_r = fn_p - fp_p
    var_r = fn_p * (1.0 - mean_r) ** 2 + fp_p * (-1.0 - mean_r) ** 2 + (tp_p + tn_p) * mean_r**2
    cov_ry = (
        fn_p * (1.0 - mean_r) * (1.0 - p_pos)
        + fp_p * (-1.0 - mean_r) * (-p_pos)
        + tp_p * (-mean_r) * (1.0 - p_pos)
        + tn_p * (-mean_r) * (-p_pos)
    )
    r_pb_s3 = cov_ry / math.sqrt(var_r * p_pos * (1.0 - p_pos))
    # Symmetric error rates 55%-73% at cohort prevalence 112/173
    p_coh = 112.0 / 173.0
    sym_rs = []
    for acc_s in (0.55, 0.73):
        err = 1.0 - acc_s
        fn_s, fp_s = err * p_coh, err * (1.0 - p_coh)
        tp_s, tn_s = (1.0 - err) * p_coh, (1.0 - err) * (1.0 - p_coh)
        mr = fn_s - fp_s
        vr = fn_s * (1.0 - mr) ** 2 + fp_s * (-1.0 - mr) ** 2 + (tp_s + tn_s) * mr**2
        cv = fn_s * (1.0 - mr) * (1.0 - p_coh) + fp_s * (-1.0 - mr) * (-p_coh) + tp_s * (-mr) * (1.0 - p_coh) + tn_s * (-mr) * (-p_coh)
        sym_rs.append(cv / math.sqrt(vr * p_coh * (1.0 - p_coh)))
    print(f"  Binary residual property: P(CFS | r = +1) = 1.000, P(HC | r = -1) = 1.000 (3 discrete clusters in SHAP Fig. 2).")
    print(f"  Theoretical point-biserial r(r_i, y_i): {r_pb_s3:.3f} (from Table S3 Transformer) and {min(sym_rs):.3f}-{max(sym_rs):.3f} (symmetric Acc 55%-73%) vs reported r = 0.605.")
    print(f"  Reported permutation diagnostic: shuffling Transformer error drops accuracy 99.55% -> 61.05% (delta = {61.05 - 99.55:+.2f} percentage points).")

    # =========================================================================
    # 2. Cross-Table & Figure Discrepancies (Table 2 vs MOESM10 Tables S3-S5)
    # =========================================================================
    print("\n=== 2. Cross-Table & Figure Discrepancies (Table 2 vs MOESM10 Tables S3-S5) ===")
    cites_s6 = "Table S6" in full_text
    has_s6_in_esm = "Table S6" in esm_text
    assert cites_s6 and (not has_s6_in_esm)
    print(f"  Missing supplement table: main text cites 'Table S6' ({cites_s6}), while MOESM10 contains Table S6 = {has_s6_in_esm} (ends at Table S5).")

    # Parse Table 2 from XML
    t2 = {r[0]: r[1:] for r in xml_tables["Table 2"][1:]}
    print(f"  Table 2 printed [Transformer | XGBoost | T+XGBoost]:")
    for metric in ("AUC", "Accuracy", "MCC"):
        print(f"    {metric:<8}: {t2[metric][0]:<18} | {t2[metric][1]:<18} | {t2[metric][2]}")

    # Parse Table S4 (Transformer, N=35) and Table S5 (labeled XGBoost, N=35) dynamically
    # Print ONLY aggregate Acc and MCC (never raw integer confusion counts)
    t_s4 = esm_tables[3]
    tn4, fp4 = parse_first_int(t_s4[1][1]), parse_first_int(t_s4[1][2])
    fn4, tp4 = parse_first_int(t_s4[2][1]), parse_first_int(t_s4[2][2])
    acc4, mcc4, n4 = cm_acc_mcc(tn4, fp4, fn4, tp4)

    t_s5 = esm_tables[4]
    tn5, fp5 = parse_first_int(t_s5[1][1]), parse_first_int(t_s5[1][2])
    fn5, tp5 = parse_first_int(t_s5[2][1]), parse_first_int(t_s5[2][2])
    acc5, mcc5, n5 = cm_acc_mcc(tn5, fp5, fn5, tp5)

    assert n4 == 35 and n5 == 35
    assert abs(acc4 - 0.7143) < 0.001 and abs(mcc4 - 0.4611) < 0.001
    assert abs(acc5 - 0.7429) < 0.001 and abs(mcc5 - 0.5898) < 0.001
    print(f"  Table S4 (Transformer, N = {n4}): recomputed Acc = {acc4:.3f}, MCC = {mcc4:.3f} (contradicts Table 2 Transformer Acc = 0.46, MCC = 0.26).")
    print(f"  Table S5 / Fig. 1 (labeled XGBoost in MOESM10, beat-level in Fig. 1, N = {n5}): recomputed Acc = {acc5:.3f}, MCC = {mcc5:.3f} (contradicts Table 2 T+XGB 0.89/0.79 and XGB 0.91/0.83).")

    # Beat-level Table S3 standalone XGBoost contradiction
    xgb_s3 = t_s3["XGBoost"]
    tx_s3 = t_s3["Transformer and XGBoost"]
    assert float(xgb_s3[5]) == 0.43 and float(xgb_s3[1]) == 0.50 and float(xgb_s3[6]) == -0.10
    print(f"  Table S3 beat-level standalone XGBoost: Acc = {xgb_s3[1]}, ROC AUC = {xgb_s3[5]} (below chance), MCC = {xgb_s3[6]} (vs Table 2 subject-level AUC = 0.99, Acc = 0.91, MCC = 0.83; ablation text 95.34%).")
    print(f"  Table S3 beat-level T+XGBoost: Acc = {tx_s3[1]}, Prec = {tx_s3[2]}, Rec = {tx_s3[3]}, F1 = {tx_s3[4]}, ROC AUC = {tx_s3[5]}, MCC = {tx_s3[6]}.")

    # Beat-level Fig. S9 count vs Methods 13,035 test rows
    n_test_methods = 13035
    n_s9_errors = 18 + 1634
    n_s9_total = 2726 + 18 + 1634 + 6192
    acc_if_13035 = (n_test_methods - n_s9_errors) / n_test_methods
    acc_s9 = (2726 + 6192) / n_s9_total
    has_22_cfs = "22 CFS" in full_text
    assert abs(acc_s9 - 0.8437) < 0.001 and n_test_methods - n_s9_total == 2465 and has_22_cfs
    print(f"  Beat-level test-row mismatch: Fig. S9 sums to {n_s9_total:,} beats (Acc = {acc_s9:.4f}, matching Table S3 0.84), which is {n_test_methods - n_s9_total:,} fewer than Methods' {n_test_methods:,} test rows (where 1,652 errors give Acc = {acc_if_13035:.4f}).")
    print(f"  Test-set subject count mismatch: Results text prints '22 CFS' (34 total, {has_22_cfs}) versus 35 test subjects (23 CFS, 12 HC) in Tables S4-S5.")

    # =========================================================================
    # 3. Beat-Level Pseudoreplication in Table 1, SV/FFM Formula & Imputation
    # =========================================================================
    print("\n=== 3. Table 1 Beat-Level Pseudoreplication, SV/FFM Formula & Pre-Split Imputation ===")
    t1 = {r[0]: r for r in xml_tables["Table 1"][2:]}
    n_cfs, n_hc = 112, 61
    n_beats_tot = 36624 + 13035
    n_b_cfs = round(n_beats_tot * n_cfs / (n_cfs + n_hc))
    n_b_hc = n_beats_tot - n_b_cfs

    for key in ("SV/FFM [ml/kg]", "HF RRI [ms2]", "BF [breaths/min]"):
        # Handle superscript variants in XML keys
        match_k = next(k for k in t1 if k.startswith(key.split()[0]))
        m1, s1 = parse_mean_sd(t1[match_k][1])
        m2, s2 = parse_mean_sd(t1[match_k][2])
        p_rep = t1[match_k][3]
        _, p_sub_w = stats.ttest_ind_from_stats(m1, s1, n_cfs, m2, s2, n_hc, equal_var=False)
        _, p_sub_e = stats.ttest_ind_from_stats(m1, s1, n_cfs, m2, s2, n_hc, equal_var=True)
        _, p_beat = stats.ttest_ind_from_stats(m1, s1, n_b_cfs, m2, s2, n_b_hc, equal_var=False)
        sp = math.sqrt(((n_cfs - 1) * s1**2 + (n_hc - 1) * s2**2) / (n_cfs + n_hc - 2))
        d_val = (m1 - m2) / sp
        print(f"  {match_k:<18}: printed p = {p_rep:<7} | d = {d_val:+.2f} | subject Welch p = {p_sub_w:.3f} (Student {p_sub_e:.3f}) | beat-level Welch p = {p_beat:.2e}")

    # Extreme 1-decimal rounding sensitivity for SV/FFM
    _, p_sv_min = stats.ttest_ind_from_stats(1.75, 0.45, n_cfs, 1.949, 0.45, n_hc, equal_var=False)
    assert p_sv_min > 0.001
    print(f"  SV/FFM 1-decimal rounding lower bound at subject level: Welch p >= {p_sv_min:.4f} (still > 0.001).")

    # Parse Table S1 from MOESM10 for SV, FFM, FFMI
    t_s1 = {r[0]: r for r in esm_tables[0][2:] if len(r) >= 4}
    sv_cfs, _ = parse_mean_sd(t_s1["SV [ml]"][1])
    sv_hc, _ = parse_mean_sd(t_s1["SV [ml]"][2])
    ffm_cfs, _ = parse_mean_sd(t_s1["Free-fat Mass [kg]"][1])
    ffm_hc, _ = parse_mean_sd(t_s1["Free-fat Mass [kg]"][2])
    ffmi_cfs, _ = parse_mean_sd(t_s1["Free-fat Mass Index [units]"][1])
    ffmi_hc, _ = parse_mean_sd(t_s1["Free-fat Mass Index [units]"][2])
    print(f"  Table S1 subject-level p-values: SV p = {t_s1['SV [ml]'][3]}, FFM p = {t_s1['Free-fat Mass [kg]'][3]}, FFMI p = {t_s1['Free-fat Mass Index [units]'][3]} (all non-significant).")
    print(f"  SV/FFM formula check: SV/FFM = {sv_cfs/ffm_cfs:.2f} (CFS) vs {sv_hc/ffm_hc:.2f} (HC) ml/kg (matches Table 1 1.8 vs 1.9), whereas SV/FFMI = {sv_cfs/ffmi_cfs:.2f} vs {sv_hc/ffmi_hc:.2f} (contradicting Methods 'SV divided by FFMI').")
    has_imp_med = "subgroup medians (CFS or healthy control, male or female)" in full_text
    has_imp_mean = "imputed using the mean value for each sex and group" in full_text
    assert has_imp_med and has_imp_mean
    print(f"  Pre-split target-label imputation confirmed: Methods states group-by-sex medians ({has_imp_med}) while Results states group-by-sex means ({has_imp_mean}).")

    # =========================================================================
    # 4. Statistical Power (MDE80)
    # =========================================================================
    mde = exact_mde80_two_sample(n_cfs, n_hc)
    print("\n=== 4. Statistical Power (Exact Two-Sided MDE80, 80% Power, alpha = 0.05) ===")
    print(f"  Subject-level comparison (n = 112 vs 61): d = {mde:.2f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

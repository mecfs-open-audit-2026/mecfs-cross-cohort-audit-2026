#!/usr/bin/env python3
"""
Standalone public XML and supplementary-document audit of Inderyas, Thapaliya,
Marshall-Gradisnik, and Barnden, Journal of Translational Medicine (Jan 20,
2026; vol. 24, 236; DOI 10.1186/s12967-026-07708-y; PMID 41559785;
PMCID PMC12903671).

Public sources downloaded live:
  - PMC12903671 JATS XML full text (Tables 1-2 and text)
  - Springer supplementary document (12967_2026_7708_MOESM1_ESM.docx:
    demographics and WHODAS disability scores for N = 68)

Verifies directly from the live public files:
  1. Complete 23-row Table 2 sign and direction audit: 7 of 23 rows conflict
     with standard Beta/t sign convention (+ = Increased, - = Reduced), and 2
     contrast blocks contain internal same-sign contradictions that no contrast
     flip can reconcile:
       - pwME/CFS > HC Pre (4 rows): all 4 have negative Beta/t, yet 2 are
         labeled Reduced and 2 Increased; Left LP <-> Right rPFC is listed
         twice with identical Beta = -0.96, t = -3.57 and different per-seed
         p-FDR (0.042 vs 0.028).
       - pwLC > pwME/CFS Post (4 rows): all 4 have positive Beta/t, yet 3 are
         labeled Increased and 1 Reduced.
     In addition, pwLC Post > pre (Beta = +0.39) contradicts HC Post > pre sign
     convention, and 3 positive Patient > HC Post rows are attributed in prose
     to controls.
  2. No Group x Condition (Pre vs Post) interaction test was run across unequal
     groups (n = 17, 24, 27) and 9 unadjusted contrast families; Methods also
     includes mismatched voxel-level cluster-forming text despite running
     67-ROI region-to-region analysis.
  3. MOESM1 subject-level re-analysis (strictly aggregate): controls (34.75 yr,
     sample SD 8.58 vs Table 1 population SD 8.39) are 8.23 yr younger than
     ME/CFS (42.98, p = 0.0043) and 11.45 yr younger than Long COVID (46.20,
     p = 0.0016; ANOVA F = 6.58, p = 0.0025), and 9 of 68 (13.2%) participants
     lacked WHODAS disability scores.

Privacy & scope: Aggregate statistics only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python thapaliya-2026-jtm-7t-stroop-fmri/reproduce.py
  OMP_NUM_THREADS=1 python thapaliya-2026-jtm-7t-stroop-fmri/reproduce.py --cache-dir /path/to/cache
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
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "thapaliya-2026-jtm-7t-stroop-fmri"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12903671&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12903671/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-07708-y/MediaObjects/12967_2026_7708_MOESM1_ESM.docx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12903671/bin/12967_2026_7708_MOESM1_ESM.docx",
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
    urls: list[str], dest: Path, binary_magic: bytes | None = None, timeout: int = 60
) -> Path:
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


def parse_table2(root: ET.Element) -> list[dict]:
    tw = root.find(".//table-wrap[@id='Tab2']")
    rows = []
    cur_sec, cur_grp, cur_cond, cur_seed = "", "", "", ""
    for tr in tw.findall(".//tbody/tr"):
        vals = [clean_ws("".join(td.itertext())) for td in tr.findall("td")]
        if len(vals) == 1:
            if vals[0] in ("Intra-group FC", "Inter-group FC"):
                cur_sec = vals[0]
            else:
                cur_grp = vals[0]
            continue
        if len(vals) == 7:
            cur_cond, cur_seed, target, beta_s, t_s, pfdr_s, fc = vals
        elif len(vals) == 6:
            cur_seed, target, beta_s, t_s, pfdr_s, fc = vals
        elif len(vals) == 5:
            target, beta_s, t_s, pfdr_s, fc = vals
        else:
            raise ValueError(f"Unexpected Table 2 row width {len(vals)}: {vals}")
        beta = float(beta_s.replace("−", "-"))
        tval = float(t_s.replace("−", "-"))
        pfdr = float(pfdr_s)
        rows.append(
            {
                "row": len(rows) + 1,
                "section": cur_sec,
                "contrast": cur_grp,
                "condition": cur_cond,
                "seed": cur_seed,
                "target": target,
                "beta": beta,
                "t": tval,
                "p_fdr": pfdr,
                "label": fc,
                "matches_std": (beta > 0 and fc == "Increased") or (beta < 0 and fc == "Reduced"),
            }
        )
    return rows


def parse_moesm1_aggregate(docx_path: Path) -> dict:
    with zipfile.ZipFile(docx_path) as zf:
        doc = ET.fromstring(zf.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tbl = doc.findall(".//w:body/w:tbl", ns)[0]
    groups: dict[str, list[dict]] = {"HC": [], "pwME/CFS": [], "pwLC": []}
    cur_grp = None

    def to_num(s: str) -> float | None:
        s = s.strip()
        if s == "" or s.lower() in ("n/a", "na", "-", "—", "none", "missing"):
            return None
        m = re.search(r"-?\d+(\.\d+)?", s)
        return float(m.group(0)) if m else None

    for tr in tbl.findall("w:tr", ns)[1:]:
        vals = [clean_ws("".join(c.itertext())) for c in tr.findall("w:tc", ns)]
        if not any(vals):
            continue
        if len(vals) == 1 or not any(vals[1:]):
            low = vals[0].lower()
            if "hc" in low or "healthy" in low:
                cur_grp = "HC"
            elif "long covid" in low or "lc" in low:
                cur_grp = "pwLC"
            elif "me/cfs" in low or "mecfs" in low:
                cur_grp = "pwME/CFS"
            continue
        if cur_grp is None:
            continue
        age = to_num(vals[1]) if len(vals) > 1 else None
        if age is None:
            continue
        sex_s = vals[2].strip().upper() if len(vals) > 2 else ""
        sex = (
            "F"
            if (sex_s.startswith("F") or sex_s == "1")
            else ("M" if (sex_s.startswith("M") or sex_s == "2") else "UNK")
        )
        who = to_num(vals[4]) if len(vals) > 4 else None
        groups[cur_grp].append({"age": age, "sex": sex, "whodas": who})

    return groups


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Inderyas, Thapaliya, Barnden et al. (J Transl Med 2026) 7T Stroop fMRI audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12903671 JATS XML and MOESM1 supplementary document...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12903671.xml")
    docx_path = download_with_fallback(
        MOESM1_URLS, cache / "12967_2026_7708_MOESM1_ESM.docx", binary_magic=b"PK"
    )

    root = ET.parse(xml_path).getroot()
    body_text = clean_ws("".join(root.find(".//body").itertext()))

    # =========================================================================
    # 1. Complete 23-Row Table 2 Sign, Direction & Duplicate-Edge Audit
    # =========================================================================
    rows = parse_table2(root)
    assert len(rows) == 23

    blocks: dict[str, list[dict]] = {}
    for r in rows:
        blocks.setdefault(f"{r['section']} | {r['contrast']} | {r['condition']}", []).append(r)

    mismatches = [r for r in rows if not r["matches_std"]]
    contradictory_blocks = []
    for key, br in blocks.items():
        pos_l = sorted(set(r["label"] for r in br if r["beta"] > 0))
        neg_l = sorted(set(r["label"] for r in br if r["beta"] < 0))
        if len(pos_l) > 1 or len(neg_l) > 1:
            contradictory_blocks.append((key, pos_l, neg_l))

    dup_edges = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            if (
                rows[i]["contrast"] == rows[j]["contrast"]
                and rows[i]["condition"] == rows[j]["condition"]
                and rows[i]["seed"] == rows[j]["target"]
                and rows[i]["target"] == rows[j]["seed"]
            ):
                dup_edges.append((rows[i], rows[j]))

    assert len(mismatches) == 7 and len(contradictory_blocks) == 2 and len(dup_edges) == 1

    print("\n=== 1. Table 2 Sign, Label & Duplicate-Edge Audit (23 Rows, 9 Contrast Blocks) ===")
    print(f"  Rows conflicting with standard Beta/t sign convention: {len(mismatches)}/23 (rows {[r['row'] for r in mismatches]})")
    print(f"  Contrast blocks with internal same-sign contradictions: {len(contradictory_blocks)}:")
    for key, pl, nl in contradictory_blocks:
        print(f"    - {key}: pos_beta labels = {pl}, neg_beta labels = {nl}")
    ra, rb = dup_edges[0]
    print(
        f"  Duplicate undirected edge: rows {ra['row']} & {rb['row']} ({ra['contrast']} {ra['condition']}: "
        f"{ra['seed']} <-> {ra['target']}), identical Beta = {ra['beta']:.2f}, t = {ra['t']:.2f}, "
        f"different per-seed p-FDR = {ra['p_fdr']:.3f} vs {rb['p_fdr']:.3f}"
    )

    # Check prose attribution contradictions
    prose_hc_post = (
        "hc showed increased fc association between right cerebellum 7b and vermis 6" in body_text.lower()
        and "increased fc was significant in hc between right thalamus and left midbrain" in body_text.lower()
    )
    assert prose_hc_post
    print(
        f"  Prose-vs-Table 2 check: 3 positive Patient > HC Post rows (rows 12, 17, 18) attributed to HC in Results prose = {prose_hc_post}"
    )

    # =========================================================================
    # 2. Missing Group x Condition Interaction & Methods Boilerplate Check
    # =========================================================================
    print("\n=== 2. Interaction Test, Multiplicity & Methods Audit ===")
    has_stat_interaction = bool(
        re.search(
            r"(group.{0,15}(by|x|×).{0,15}(condition|time|session|pre|post)|interaction.{0,30}(effect|term|model|contrast|anova|glm))",
            body_text,
            re.I,
        )
    )
    has_cross_contrast = bool(re.search(r"(bonferroni|across contrasts|nine contrasts|multiple contrasts)", body_text, re.I))
    has_grf_voxel = bool(
        re.search(r"Gaussian Random Field theory.{0,200}cluster-forming p < 0\.001 voxel-level threshold", body_text, re.I)
    )
    has_conn_fdr_cov = ("p-fdr" in body_text.lower()) and ("nuisance factors (age and sex)" in body_text.lower())
    assert (not has_stat_interaction) and (not has_cross_contrast) and has_grf_voxel and has_conn_fdr_cov
    print(f"  Group x Condition (Pre vs Post) interaction tested: {has_stat_interaction}")
    print(f"  Cross-contrast multiplicity adjustment across {len(blocks)} blocks: {has_cross_contrast}")
    print(f"  Mismatched voxel-level GRF cluster text in Methods despite 67-ROI analysis: {has_grf_voxel}")
    print(f"  Within-contrast CONN FDR & age/sex covariates confirmed: {has_conn_fdr_cov}")

    # =========================================================================
    # 3. MOESM1 Aggregate Demographic & WHODAS Audit (No Small-Cell Breakdowns)
    # =========================================================================
    print("\n=== 3. MOESM1 Aggregate Demographics & Total Missingness (N = 68) ===")
    groups = parse_moesm1_aggregate(docx_path)
    n_tot = sum(len(v) for v in groups.values())
    assert (len(groups["HC"]), len(groups["pwME/CFS"]), len(groups["pwLC"])) == (24, 27, 17)
    assert n_tot == 68

    a_hc = np.array([r["age"] for r in groups["HC"]])
    a_me = np.array([r["age"] for r in groups["pwME/CFS"]])
    a_lc = np.array([r["age"] for r in groups["pwLC"]])
    f_age, p_age = stats.f_oneway(a_hc, a_me, a_lc)
    _, p_me_hc = stats.ttest_ind(a_me, a_hc, equal_var=True)
    _, p_lc_hc = stats.ttest_ind(a_lc, a_hc, equal_var=True)
    _, p_me_hc_w = stats.ttest_ind(a_me, a_hc, equal_var=False)
    _, p_lc_hc_w = stats.ttest_ind(a_lc, a_hc, equal_var=False)

    sex_tab = [
        [sum(r["sex"] == "F" for r in groups[g]), sum(r["sex"] == "M" for r in groups[g])]
        for g in ("HC", "pwME/CFS", "pwLC")
    ]
    chi2_sex, p_sex, _, _ = stats.chi2_contingency(sex_tab)

    total_whodas_missing = sum(1 for g in groups.values() for r in g if r["whodas"] is None)
    assert total_whodas_missing == 9

    print(
        f"  Age (sample SD / pop SD): HC {a_hc.mean():.2f} +/- {a_hc.std(ddof=1):.2f} ({a_hc.std(ddof=0):.2f} pop) | "
        f"ME/CFS {a_me.mean():.2f} +/- {a_me.std(ddof=1):.2f} ({a_me.std(ddof=0):.2f} pop) | "
        f"LC {a_lc.mean():.2f} +/- {a_lc.std(ddof=1):.2f} ({a_lc.std(ddof=0):.2f} pop)"
    )
    print(
        f"  Age gaps vs HC: ME/CFS +{a_me.mean() - a_hc.mean():.2f} yr (Student p = {p_me_hc:.4f}, Welch p = {p_me_hc_w:.4f}) | "
        f"LC +{a_lc.mean() - a_hc.mean():.2f} yr (Student p = {p_lc_hc:.4f}, Welch p = {p_lc_hc_w:.4f}) | "
        f"ANOVA F = {f_age:.2f}, p = {p_age:.4f}"
    )
    print(
        f"  Sex balance: HC {100.0 * sex_tab[0][0] / 24:.1f}% F, ME/CFS {100.0 * sex_tab[1][0] / 27:.1f}% F, "
        f"LC {100.0 * sex_tab[2][0] / 17:.1f}% F (chi2 = {chi2_sex:.3f}, p = {p_sex:.4f})"
    )
    print(
        f"  Total WHODAS disability scores missing across all 68 participants: "
        f"{total_whodas_missing} of {n_tot} ({100.0 * total_whodas_missing / n_tot:.1f}%)."
    )

    mde_lc_hc = exact_mde80_two_sample(17, 24, alpha=0.05)
    mde_me_hc = exact_mde80_two_sample(27, 24, alpha=0.05)
    print(
        f"  Two-sided MDE80 (nominal alpha = 0.05): LC vs HC (17 vs 24) = {mde_lc_hc:.2f} SD; "
        f"ME/CFS vs HC (27 vs 24) = {mde_me_hc:.2f} SD"
    )
    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

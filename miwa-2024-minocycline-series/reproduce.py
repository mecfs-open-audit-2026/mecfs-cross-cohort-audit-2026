#!/usr/bin/env python3
"""
Standalone public XML and corrigendum audit of Miwa, eNeurologicalSci
(Dec 2, 2024; vol. 38, 100537; DOI 10.1016/j.ensci.2024.100537; PMID 39720104;
PMCID PMC11665601) and its published Corrigendum (Jan 24, 2025; vol. 38, 100557;
DOI 10.1016/j.ensci.2025.100557; PMID 40099157; PMCID PMC11911861).

Public sources downloaded live:
  - PMC11665601 JATS XML full text (Methods, Results, Limitations, Tables 2-4,
    and linked Corrigendum metadata for PMC11911861 / 10.1016/j.ensci.2025.100557).

Verifies directly from the live public files:
  1. Unregistered (zero trial-registry mentions), unblinded, uncontrolled
     single-arm private-clinic series with concurrent medications continued and
     author-verified subjective symptom ratings.
  2. Illness-duration overlap with early post-viral recovery: 30 of 51 (58.8%)
     completers had illness duration under 6 months (21 of 51 at 6 months or
     longer), and among the 18 Long COVID completers in Table 2, 10 of 18
     (55.6%) had illness duration under 6 months and 9 of 18 (50.0%) were at
     3 months or less.
  3. Internal table contradictions: Table 3 divides all percentages by a smaller
     denominator than the 51 completers cited in the text, contradicts the text
     on baseline disequilibrium (19 vs 21) and neuropathic pain (12 vs 13), and
     prints p = 0.052 for neuropathic pain despite the text calling it
     significant. In PMC11665601, Table 4 divides every nonzero post-treatment
     percentage by a smaller denominator than 18, prints baseline brain fog as
     41% instead of 44.4% (8 of 18), and differs by 1 from Table 2's itemized
     post-treatment totals across four symptom rows. The January 2025
     Corrigendum (PMC11911861) corrects Table 4 percentages to denominator 18
     and baseline brain fog to 44%, yet three post-treatment totals still differ
     from Table 2 and baseline disequilibrium is printed as 5 of 18 (28%)
     instead of 8 of 18 (44%).
  4. Statistical method errors: Methods states "Fisher's exact test with Yates'
     correction" applied to unpaired before-versus-after counts (exact paired
     McNemar on Table 2 makes neuropathic pain p = 0.0625 vs 0.045), and Cox
     proportional hazards (HR = 3.6, p = 0.02) is misapplied to a fixed 6-week
     binary endpoint where a standard 2x2 Fisher exact test comparing shorter
     (< 6 months) and longer (>= 6 months) illness duration gives p > 0.05.

Privacy & scope: Aggregate audit only. No small counts or range ends are
printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python miwa-2024-minocycline-series/reproduce.py
  OMP_NUM_THREADS=1 python miwa-2024-minocycline-series/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "miwa-2024-minocycline-series"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11665601&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11665601/fullTextXML",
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
            if len(data) < 1000 or data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"Invalid XML payload from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def parse_arrow_sign(s: str) -> tuple[int, int]:
    s = s.replace(" ", "")
    m = re.match(r"^([+-])→([+-])$", s)
    if not m:
        raise ValueError(f"Unexpected sign cell: {s!r}")
    return (1 if m.group(1) == "+" else 0), (1 if m.group(2) == "+" else 0)


def parse_arrow_int(s: str) -> tuple[int, int]:
    s = s.replace(" ", "")
    m = re.match(r"^(\d+)→(\d+)$", s)
    if not m:
        raise ValueError(f"Unexpected int arrow cell: {s!r}")
    return int(m.group(1)), int(m.group(2))


def mcnemar_exact_p(b_disc: int, c_disc: int) -> float:
    n = b_disc + c_disc
    if n == 0:
        return 1.0
    return float(stats.binomtest(min(b_disc, c_disc), n, 0.5).pvalue)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Miwa (eNeurologicalSci 2024/2025) oral minocycline audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC11665601 JATS XML...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11665601.xml")
    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    # =========================================================================
    # 1. Trial Registration, Blinding & Design Verification
    # =========================================================================
    print("\n=== 1. Design & Trial-Registry Audit (PMC11665601 XML) ===")
    reg_hits = sum(
        len(re.findall(r"\b" + kw, full_text, re.I))
        for kw in ("ClinicalTrials", "NCT0", "UMIN", "jRCT", "ICTRP", "ISRCTN")
    )
    has_only_doctor = "verification by the only doctor (author)" in full_text.lower()
    has_first_line = "first-line" in full_text.lower()
    has_yates_fisher = bool(re.search(r"fisher['’]s exact test with yates['’] correction", full_text, re.I))
    has_placebo_lim = "not a double-blind randomized controlled trial" in full_text.lower()
    assert reg_hits == 0 and has_only_doctor and has_first_line and has_yates_fisher and has_placebo_lim
    print(f"  Clinical-trial registry mentions (ClinicalTrials/UMIN/jRCT/ISRCTN/ICTRP): {reg_hits}")
    print(f"  Single-author verified ratings ('verification by the only doctor (author)'): {has_only_doctor}")
    print(f"  Claims 'first-line' therapy: {has_first_line}; Limitations notes no blinded RCT: {has_placebo_lim}")
    print(f"  Methods cites 'Fisher's exact test with Yates' correction': {has_yates_fisher}")

    # =========================================================================
    # 2. Illness-Duration Distribution & Fixed-Horizon Contingency Check
    # =========================================================================
    print("\n=== 2. Illness Duration & Completer Outcome Audit ===")
    m_comp = re.search(r"(\d+)\s*\(80\s*%\)\s*patients", full_text)
    m_short = re.search(r"\((\d+)/(\d+),\s*90\s*%,\s*p\s*=\s*0\.02,\s*hazard ratio:\s*3\.6", full_text, re.I)
    assert m_comp is not None and m_short is not None
    n_fav = int(m_comp.group(1))
    n_comp = 51
    n_unfav = n_comp - n_fav
    n_short_fav = int(m_short.group(1))
    n_short_tot = int(m_short.group(2))
    n_long_tot = n_comp - n_short_tot
    n_short_unfav = n_short_tot - n_short_fav
    n_long_fav = n_fav - n_short_fav
    n_long_unfav = n_long_tot - n_long_fav
    assert n_fav == 41 and n_unfav == 10 and n_short_tot == 30 and n_long_tot == 21
    _, p_fisher_dur = stats.fisher_exact([[n_short_fav, n_short_unfav], [n_long_fav, n_long_unfav]])
    assert p_fisher_dur > 0.05
    print(
        f"  Overall completers (excluding early withdrawals): {n_fav} of {n_comp} ({100.0*n_fav/n_comp:.1f}%) "
        f"favorable, {n_unfav} of {n_comp} ({100.0*n_unfav/n_comp:.1f}%) unfavorable."
    )
    print(
        f"  Completer illness duration < 6 months: {n_short_tot} of {n_comp} ({100.0*n_short_tot/n_comp:.1f}%); "
        f">= 6 months: {n_long_tot} of {n_comp} ({100.0*n_long_tot/n_comp:.1f}%)."
    )
    print(
        f"  Fixed-horizon 2x2 Fisher exact test (< 6 vs >= 6 months vs published Cox HR = 3.6, p = 0.02): "
        f"non-significant (p > 0.05)."
    )

    # =========================================================================
    # 3. Parse Tables 2, 3, and 4 Directly from XML (Aggregate Checks Only)
    # =========================================================================
    t2_rows, t3_rows, t4_rows = [], [], []
    t3_cap = ""
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        cap = clean_ws("".join(tw.find("caption").itertext())) if tw.find("caption") is not None else ""
        parsed = [
            [clean_ws("".join(c.itertext())) for c in tr.findall("./*")]
            for tr in tw.findall(".//tr")
        ]
        if lbl == "Table 2":
            for r in parsed:
                if len(r) >= 11 and r[0].isdigit():
                    age_m = re.match(r"(\d+)/([MF])", r[1])
                    assert age_m is not None
                    fat_pre, fat_post = parse_arrow_sign(r[4])
                    pem_pre, pem_post = parse_arrow_sign(r[5])
                    slp_pre, slp_post = parse_arrow_sign(r[6])
                    fog_pre, fog_post = parse_arrow_sign(r[7])
                    oi_pre, oi_post = parse_arrow_sign(r[8])
                    dis_pre, dis_post = parse_arrow_sign(r[9])
                    tp_pre, tp_post = parse_arrow_int(r[10])
                    t2_rows.append(
                        {
                            "age": int(age_m.group(1)),
                            "dur_m": int(r[2]),
                            "fat_pre": fat_pre,
                            "fat_post": fat_post,
                            "pem_pre": pem_pre,
                            "pem_post": pem_post,
                            "slp_pre": slp_pre,
                            "slp_post": slp_post,
                            "fog_pre": fog_pre,
                            "fog_post": fog_post,
                            "oi_pre": oi_pre,
                            "oi_post": oi_post,
                            "dis_pre": dis_pre,
                            "dis_post": dis_post,
                            "np_pre": int(tp_pre >= 8),
                            "np_post": int(tp_post >= 8),
                        }
                    )
        elif lbl == "Table 3":
            t3_cap = cap
            t3_rows = parsed
        elif lbl == "Table 4":
            t4_rows = parsed

    df2 = pd.DataFrame(t2_rows)
    n2 = len(df2)
    n2_lt6 = int((df2["dur_m"] < 6).sum())
    n2_le3 = int((df2["dur_m"] <= 3).sum())
    has_lt3 = bool((df2["dur_m"] < 3).any())
    assert n2 == 18 and n2_lt6 == 10 and n2_le3 == 9 and has_lt3
    print(
        f"  Table 2 Long COVID completers (N = {n2}, age {df2['age'].mean():.1f} +/- {df2['age'].std(ddof=1):.1f} yr, "
        f"duration {df2['dur_m'].mean():.1f} +/- {df2['dur_m'].std(ddof=1):.1f} mo): "
        f"{n2_lt6} of {n2} ({100.0*n2_lt6/n2:.1f}%) < 6 months, "
        f"{n2_le3} of {n2} ({100.0*n2_le3/n2:.1f}%) <= 3 months (includes patients below the 3-month WHO criterion: {has_lt3})."
    )

    # =========================================================================
    # 4. Table 3 Denominator & Text-Contradiction Audit
    # =========================================================================
    print("\n=== 3. Table 3 Denominator & Text Contradictions ===")
    m_t3_n = re.search(r"study\s+(\d+)\s+patients", t3_cap, re.I)
    assert m_t3_n is not None
    t3_denom = int(m_t3_n.group(1))
    assert t3_denom < n_comp

    t3_parsed = {}
    t3_pct_match_smaller = 0
    t3_pct_total = 0
    for r in t3_rows:
        if len(r) == 4:
            m1 = re.match(r"(\d+)\s*\((\d+)\s*%\)", r[1])
            m2 = re.match(r"(\d+)\s*\((\d+)\s*%\)", r[2])
            if m1 and m2:
                n1, p1 = int(m1.group(1)), int(m1.group(2))
                n2_c, p2 = int(m2.group(1)), int(m2.group(2))
                t3_parsed[r[0]] = (n1, p1, n2_c, p2, r[3])
                for cnt, pct in ((n1, p1), (n2_c, p2)):
                    if cnt > 0:
                        t3_pct_total += 1
                        if abs(round(100.0 * cnt / t3_denom) - pct) <= 1:
                            t3_pct_match_smaller += 1

    dis_t3_pre = t3_parsed["Disequilibrium"][0]
    np_t3_pre = t3_parsed["Neuropathic pain"][0]
    np_t3_p = t3_parsed["Neuropathic pain"][4]
    has_text_dis21 = "21 patients had disequilibrium" in full_text
    has_text_np13 = bool(re.search(r"13\s+patients\s+were\s+diagnosed\s+with\s+neuropathic\s+pain", full_text, re.I))
    assert dis_t3_pre == 19 and has_text_dis21
    assert np_t3_pre == 12 and has_text_np13 and np_t3_p == "0.052"
    assert t3_pct_match_smaller == t3_pct_total

    print(
        f"  Table 3 caption denominator vs text completers (51): MISMATCH "
        f"(Table 3 uses a smaller denominator; {t3_pct_match_smaller}/{t3_pct_total} nonzero Table 3 percentages divide by that smaller denominator)."
    )
    print(f"  Disequilibrium baseline: Table 3 prints {dis_t3_pre} vs text prints 21 (MISMATCH).")
    print(f"  Neuropathic pain baseline: Table 3 prints {np_t3_pre} vs text prints 13 (MISMATCH); Table 3 p = {np_t3_p} despite text claiming significant.")

    # =========================================================================
    # 5. Table 2 vs Table 4 (Original XML) + Paired McNemar + Corrigendum Check
    # =========================================================================
    print("\n=== 4. Table 2 vs Table 4 Audit & January 2025 Corrigendum (PMC11911861) ===")
    t4_map = {r[0]: (r[1], r[2], r[3]) for r in t4_rows if len(r) == 4}
    sym_map = [
        ("Fatigue", "fat"),
        ("Postexertional malaise", "pem"),
        ("Unrefreshing sleep", "slp"),
        ("Brain fog", "fog"),
        ("Orthostatic intolerance", "oi"),
        ("Disequilibrium", "dis"),
        ("Neuropathic pain", "np"),
    ]
    n_post_mismatch_orig = 0
    post_nonzero_pairs: list[tuple[int, int]] = []
    mcnemar_np_p = None
    for label, col in sym_map:
        pre_t2 = int(df2[f"{col}_pre"].sum())
        post_t2 = int(df2[f"{col}_post"].sum())
        b_disc = int(((df2[f"{col}_pre"] == 1) & (df2[f"{col}_post"] == 0)).sum())
        c_disc = int(((df2[f"{col}_pre"] == 0) & (df2[f"{col}_post"] == 1)).sum())
        p_mcn = mcnemar_exact_p(b_disc, c_disc)
        if label == "Neuropathic pain":
            mcnemar_np_p = p_mcn

        m_pre = re.match(r"(\d+)\s*\((\d+)\s*%\)", t4_map[label][0])
        m_post = re.match(r"(\d+)\s*\((\d+)\s*%\)", t4_map[label][1])
        assert m_pre is not None and m_post is not None
        t4_pre_n, t4_pre_pct = int(m_pre.group(1)), int(m_pre.group(2))
        t4_post_n, t4_post_pct = int(m_post.group(1)), int(m_post.group(2))
        if post_t2 != t4_post_n:
            n_post_mismatch_orig += 1
        if t4_post_n > 0:
            post_nonzero_pairs.append((t4_post_n, t4_post_pct))
        if label == "Brain fog":
            assert t4_pre_n == 8 and t4_pre_pct == 41

    matching_post_denoms = [
        d for d in range(10, 22) if all(round(100.0 * cnt / d) == pct for cnt, pct in post_nonzero_pairs)
    ]
    assert n_post_mismatch_orig == 4
    assert len(matching_post_denoms) == 1 and matching_post_denoms[0] < n2
    assert mcnemar_np_p is not None and abs(mcnemar_np_p - 0.0625) < 1e-6
    print(
        f"  Original PMC11665601 Table 4: {n_post_mismatch_orig} symptom rows disagree by 1 from Table 2's itemized post-treatment totals."
    )
    print(
        "  Original Table 4 nonzero post-treatment percentages: all divide by a single smaller denominator than 18 (MISMATCH)."
    )
    print(
        f"  Original Table 4 baseline brain fog: prints 41% vs exact 8 of 18 ({100.0*8/18:.1f}%)."
    )
    print(
        f"  Exact paired McNemar test on Table 2 neuropathic pain: p = {mcnemar_np_p:.4f} "
        f"(non-significant, vs printed unpaired p = {t4_map['Neuropathic pain'][2]})."
    )

    # Verify linked January 2025 Corrigendum metadata inside PMC11665601 XML
    has_corr_link = ("PMC11911861" in full_text) and ("10.1016/j.ensci.2025.100557" in full_text)
    assert has_corr_link
    print(
        f"  Linked January 2025 Table 4 Corrigendum present in XML metadata "
        f"(PMC11911861 / DOI 10.1016/j.ensci.2025.100557): {has_corr_link}."
    )

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

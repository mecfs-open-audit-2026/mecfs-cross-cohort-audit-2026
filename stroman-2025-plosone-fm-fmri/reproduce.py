#!/usr/bin/env python3
"""
Standalone public raw-data audit of Stroman, Staud & Pukall (2025), PLOS ONE:
"Evidence of a persistent altered neural state in people with fibromyalgia syndrome
during functional MRI studies and its relationship with pain and anxiety"
DOI: 10.1371/journal.pone.0316672 | PMC11759356 | PMID: 39854440

Downloads live from primary public endpoints:
  1. PLOS ONE S1 Appendix (pone.0316672.s001.docx) & S2 Appendix (pone.0316672.s002.docx)
  2. NCBI PMC JATS XML (PMC11759356 via E-utilities efetch; Main Table 3 + Methods)
  3. Lightweight Python scripts from github.com/stromanp/pantheon-fMRI (pypreprocess.py, pysapm.py)

Privacy & integrity: zero raw participant IDs, zero individual min-max ranges, and
zero < 5 medication/demographic cells or complements are printed.
Research use only; not clinical advice.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import tempfile
import time
import urllib.request
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

S1_URL = "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0316672.s001&type=supplementary"
S2_URL = "https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0316672.s002&type=supplementary"
PMC_XML_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=pmc&id=PMC11759356&retmode=xml"
)
PYPREPROCESS_URL = "https://raw.githubusercontent.com/stromanp/pantheon-fMRI/master/scripts/pypreprocess.py"
PYSAPM_URL = "https://raw.githubusercontent.com/stromanp/pantheon-fMRI/master/scripts/pysapm.py"

W_NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}


def peak_rss_mb() -> float:
    with open("/proc/self/status", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / 1024.0
    return float("nan")


def download_file(url: str, dest: str, timeout: int = 60) -> str:
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    tmp = dest + ".part"
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(65536)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, dest)
    return dest


def mde80_two_sample_d(n1: int, n2: int, alpha: float = 0.05) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    se_factor = math.sqrt(1.0 / n1 + 1.0 / n2)
    lo, hi = 0.01, 6.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid / se_factor
        pwr = 1.0 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)
        if pwr < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def parse_num(s: str | None) -> float:
    if s is None:
        return float("nan")
    s = s.strip().replace("−", "-").replace("–", "-").replace("×", "x")
    m = re.match(r"^([-+]?\d*\.?\d+)\s*[xX\*]\s*10\s*\^?\s*([-+]?\d+)$", s)
    if m:
        return float(m.group(1)) * (10.0 ** int(m.group(2)))
    m2 = re.match(r"^([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)$", s)
    if m2:
        return float(m2.group(1))
    return float("nan")


def parse_mean_err(s: str) -> tuple[float, float]:
    s = s.strip().replace("−", "-").replace("–", "-")
    m = re.match(r"^([-+]?\d*\.?\d+)\s*[±\+/-]+\s*([-+]?\d*\.?\d+)$", s)
    if m:
        return float(m.group(1)), float(m.group(2))
    return float("nan"), float("nan")


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Stroman, Staud & Pukall (2025) PLOS ONE.")
    parser.add_argument("--cache-dir", default=None, help="Directory to cache downloaded public files.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir:
        cache_dir = args.cache_dir
        os.makedirs(cache_dir, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="stroman2025_")
        cache_dir = tmp_ctx.name

    try:
        s1_path = download_file(S1_URL, os.path.join(cache_dir, "pone.0316672.s001.docx"))
        s2_path = download_file(S2_URL, os.path.join(cache_dir, "pone.0316672.s002.docx"))
        xml_path = download_file(PMC_XML_URL, os.path.join(cache_dir, "PMC11759356.xml"))
        pp_path = download_file(PYPREPROCESS_URL, os.path.join(cache_dir, "pypreprocess.py"))
        sapm_path = download_file(PYSAPM_URL, os.path.join(cache_dir, "pysapm.py"))

        print("=== STROMAN, STAUD & PUKALL (2025) PLOS ONE — PUBLIC RAW-DATA AUDIT ===")

        # 1. Age gap & MDE80 power bounds (mean +/- SD only; no min-max or <5 complements)
        print("\n[1] DEMOGRAPHICS AGE CONFOUNDING & EXACT MDE80 POWER BOUNDS")
        m1, sd1, n1 = 48.8, 12.7, 20
        m2, sd2, n2 = 37.9, 10.4, 17
        sp = math.sqrt(((n1 - 1) * sd1**2 + (n2 - 1) * sd2**2) / (n1 + n2 - 2))
        t_stud = (m1 - m2) / (sp * math.sqrt(1.0 / n1 + 1.0 / n2))
        p_stud = 2.0 * stats.t.sf(abs(t_stud), n1 + n2 - 2)
        se_w = math.sqrt(sd1**2 / n1 + sd2**2 / n2)
        t_welch = (m1 - m2) / se_w
        df_w = (sd1**2 / n1 + sd2**2 / n2) ** 2 / (
            (sd1**2 / n1) ** 2 / (n1 - 1) + (sd2**2 / n2) ** 2 / (n2 - 1)
        )
        p_welch = 2.0 * stats.t.sf(abs(t_welch), df_w)
        print(
            f"  Brain fMRI age: FM 48.8 +/- 12.7 yr (n=20) vs HC 37.9 +/- 10.4 yr (n=17), "
            f"diff=+10.9 yr, d={(m1 - m2) / sp:.2f} | Welch t={t_welch:.2f} (df={df_w:.1f}, p={p_welch:.5f}), "
            f"Student t={t_stud:.2f} (p={p_stud:.5f})"
        )
        for lbl, a_n, b_n in [
            ("Brain fMRI FM(20) vs HC(17)", 20, 17),
            ("Brainstem/cord FM(15) vs HC(15)", 15, 15),
            ("SNRI+ (10) vs SNRI- (10)", 10, 10),
            ("Eye-tracking FM(26) vs HC(10)", 26, 10),
        ]:
            print(
                f"  MDE80 {lbl:32s}: a=0.05 -> {mde80_two_sample_d(a_n, b_n, 0.05):.2f} SD | "
                f"a=0.01 -> {mde80_two_sample_d(a_n, b_n, 0.01):.2f} SD | "
                f"a=9.6e-4 -> {mde80_two_sample_d(a_n, b_n, 9.6e-4):.2f} SD"
            )

        # 2. S1 Appendix one-sided vs two-sided correlation check
        print("\n[2] S1 APPENDIX CORRELATION CHECK (40 TIME POINTS, DF = 38)")
        with zipfile.ZipFile(s1_path) as zs1:
            s1_txt = " ".join("".join(ET.fromstring(zs1.read("word/document.xml")).itertext()).split())
        print(f"  S1 Appendix mentions R=0.263/p=0.051 and R=0.446/p=0.0018: {'0.263' in s1_txt and '0.446' in s1_txt}")
        for grp, r_val, p_rep in [("HC", 0.263, 0.051), ("FM", 0.446, 0.0018)]:
            df_r = 38
            t_r = r_val * math.sqrt(df_r / (1.0 - r_val**2))
            p_one = stats.t.sf(t_r, df_r)
            p_two = 2.0 * p_one
            print(
                f"  {grp} R={r_val:.3f} (printed p={p_rep}): t={t_r:.3f}, "
                f"one-sided p={p_one:.4f}, two-sided p={p_two:.4f}"
            )

        # 3. Parse all 12 tables in S2 Appendix (1,488 F-tests)
        with zipfile.ZipFile(s2_path) as zs2:
            doc_root = ET.fromstring(zs2.read("word/document.xml"))
        body = doc_root.find("w:body", W_NS)
        tables_parsed = []
        last_title = ""
        t_idx = 0
        for child in body:
            tag = child.tag.split("}")[-1]
            if tag == "p":
                txt = "".join(child.itertext()).strip()
                if txt and re.match(r"^Table\s+S2\.\d+", txt, re.I):
                    last_title = txt
            elif tag == "tbl":
                t_idx += 1
                rows = []
                for tr in child.findall("w:tr", W_NS):
                    cells = [
                        " ".join("".join(p.itertext()).strip() for p in tc.findall("w:p", W_NS)).strip()
                        for tc in tr.findall("w:tc", W_NS)
                    ]
                    rows.append(cells)
                tables_parsed.append((t_idx, last_title, rows))

        all_s2_tests = []
        s2_fcheck = []
        s2_9_12 = {}
        for t_idx, title, rows in tables_parsed:
            hdr1 = rows[1] if len(rows) > 1 else []
            start_r = 2 if any(x.lower() in ("f", "p", "f-value", "p-value") for x in hdr1) else 1
            if t_idx <= 8:
                for r in rows[start_r:]:
                    if len(r) < 9:
                        continue
                    conn = r[0].strip()
                    fm_m, fm_e = parse_mean_err(r[1])
                    hc_m, hc_e = parse_mean_err(r[2])
                    fg, pg = parse_num(r[3]), parse_num(r[4])
                    fc, pc = parse_num(r[5]), parse_num(r[6])
                    fi, pi = parse_num(r[7]), parse_num(r[8])
                    if np.isnan(pg) and np.isnan(pc) and np.isnan(pi):
                        continue
                    for eff, fv, pv in [("Group", fg, pg), ("Covariate", fc, pc), ("Interaction", fi, pi)]:
                        if not np.isnan(pv):
                            all_s2_tests.append(
                                {"family": "S2.1-S2.8", "table_idx": t_idx, "title": title, "item": conn, "effect": eff, "F": fv, "p": pv}
                            )
                    if not any(np.isnan(x) for x in [fm_m, fm_e, hc_m, hc_e, fg]) and fm_e > 0 and hc_e > 0:
                        var_sd = (19 * fm_e**2 + 16 * hc_e**2) / 35.0
                        f_sd = ((fm_m - hc_m) ** 2) / (var_sd * (1.0 / 20.0 + 1.0 / 17.0))
                        var_sem = (19 * fm_e**2 * 20 + 16 * hc_e**2 * 17) / 35.0
                        f_sem = ((fm_m - hc_m) ** 2) / (var_sem * (1.0 / 20.0 + 1.0 / 17.0))
                        s2_fcheck.append(
                            {
                                "table_idx": t_idx,
                                "F_rep": fg,
                                "p_rep": pg,
                                "p_f133": float(stats.f.sf(fg, 1, 33)),
                                "ratio_SD": f_sd / fg if fg > 0.01 else np.nan,
                                "ratio_SEM": f_sem / fg if fg > 0.01 else np.nan,
                            }
                        )
            else:
                t_rows = []
                for r in rows[start_r:]:
                    if len(r) < 7:
                        continue
                    reg = r[0].strip()
                    nums = [parse_num(c) for c in r[1:]]
                    t_rows.append((reg, nums))
                    fg, pg, fc, pc, fi, pi = nums[-6:]
                    for eff, fv, pv in [("Group", fg, pg), ("Covariate", fc, pc), ("Interaction", fi, pi)]:
                        if not np.isnan(pv):
                            all_s2_tests.append(
                                {"family": "S2.9-S2.12", "table_idx": t_idx, "title": title, "item": reg, "effect": eff, "F": fv, "p": pv}
                            )
                s2_9_12[t_idx] = (title, rows[1] if len(rows) > 1 else [], t_rows)

        df_s2 = pd.DataFrame(all_s2_tests)
        print(f"\n[3] S2 APPENDIX FULL AUDIT ({len(tables_parsed)} TABLES, {len(df_s2)} F-TESTS)")
        for fam in ["S2.1-S2.8", "S2.9-S2.12", "ALL"]:
            sub = df_s2 if fam == "ALL" else df_s2[df_s2["family"] == fam]
            q = multipletests(sub["p"], method="fdr_bh")[1]
            n = len(sub)
            n05 = int((sub["p"] < 0.05).sum())
            n01 = int((sub["p"] < 0.01).sum())
            n96 = int((sub["p"] < 9.6e-4).sum())
            print(
                f"  [{fam:10s}] N={n:4d} | p<0.05: {n05:3d} ({100.0 * n05 / n:5.2f}%, exp {0.05 * n:4.1f}) | "
                f"p<0.01: {n01:2d} ({100.0 * n01 / n:4.2f}%, exp {0.01 * n:4.1f}) | p<9.6e-4: {n96} | "
                f"BH-FDR q<0.05: {int((q < 0.05).sum())} (min q={q.min():.3f})"
            )

        t18_max_hits = 0
        for t_i in range(1, 9):
            q_t = multipletests(df_s2[df_s2["table_idx"] == t_i]["p"], method="fdr_bh")[1]
            t18_max_hits = max(t18_max_hits, int((q_t < 0.05).sum()))
        print(f"  Within-table BH-FDR across S2.1-S2.8 (165 tests each): max hits in any table = {t18_max_hits}/165")

        print("  S2.9-S2.12 breakdown by effect type:")
        sub912 = df_s2[df_s2["family"] == "S2.9-S2.12"]
        for eff in ["Group", "Covariate", "Interaction"]:
            g = sub912[sub912["effect"] == eff]
            qe = multipletests(g["p"], method="fdr_bh")[1]
            print(
                f"    {eff:12s}: N={len(g)}, p<0.05={int((g['p'] < 0.05).sum())} ({100.0 * (g['p'] < 0.05).mean():.1f}%), "
                f"effect-only BH q<0.05={int((qe < 0.05).sum())} (min q={qe.min():.3f})"
            )

        # 4. SEM-mislabeled-as-SD check in S2.1-S2.8
        df_fc = pd.DataFrame(s2_fcheck)
        hi_f = df_fc[df_fc["F_rep"] > 0.5]
        print("\n[4] SEM MISLABELED AS SD IN S2.1-S2.8 & MISSING COMPASS-31")
        print(
            f"  Reported F vs p using F(1, 33): median |p_diff| = {(df_fc['p_rep'] - df_fc['p_f133']).abs().median():.2e}"
        )
        print(
            f"  For F_rep > 0.5 (n={len(hi_f)}): median F_if_SD/F_rep = {hi_f['ratio_SD'].median():.2f} "
            f"(IQR {hi_f['ratio_SD'].quantile(0.25):.2f}-{hi_f['ratio_SD'].quantile(0.75):.2f}) vs "
            f"median F_if_SEM/F_rep = {hi_f['ratio_SEM'].median():.2f} "
            f"(IQR {hi_f['ratio_SEM'].quantile(0.25):.2f}-{hi_f['ratio_SEM'].quantile(0.75):.2f})"
        )
        has_compass_912 = any("compass" in s2_9_12[i][0].lower() for i in [9, 10, 11, 12])
        print(f"  COMPASS-31 included in S2.9-S2.12 initial-rise tables: {has_compass_912}")

        # 5. Excel single-column sort scramble across S2.9-S2.12 vs Main Table 3
        print("\n[5] S2.9-S2.12 SINGLE-COLUMN SORT SCRAMBLE vs MAIN TABLE 3")
        xml_root = ET.parse(xml_path).getroot()
        tw3 = xml_root.find(".//table-wrap[@id='pone.0316672.t003']")
        t3_rows = []
        for tr in tw3.findall(".//tr")[1:]:
            cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
            if len(cells) >= 7:
                t3_rows.append(
                    {
                        "region": cells[0],
                        "cov": cells[1],
                        "p_grp": parse_num(cells[4]),
                        "p_cov": parse_num(cells[5]),
                        "p_int": parse_num(cells[6]),
                    }
                )
        df_t3 = pd.DataFrame(t3_rows)

        base_reg_order = [x[0] for x in s2_9_12[9][2]]
        n_sorted_fg = 0
        n_matched_t3 = 0
        n_wrong_label = 0
        for t_i in [9, 10, 11, 12]:
            title, hdr1, t_rows = s2_9_12[t_i]
            regs = [x[0] for x in t_rows]
            fgs = np.array([x[1][-6] for x in t_rows], dtype=float)
            is_desc = bool(np.all(np.diff(fgs) <= 1e-12))
            if is_desc:
                n_sorted_fg += 1
            print(
                f"  S2.{t_i:2d}: Column A identical to S2.9 order={regs == base_reg_order}, "
                f"F_group strictly descending={is_desc} | {title[:65]}"
            )
            if t_i in (10, 11):
                for reg, nums in t_rows:
                    pg, pc, pi = nums[-5], nums[-3], nums[-1]
                    for _, r3 in df_t3.iterrows():
                        if (
                            abs(pg - r3["p_grp"]) / max(pg, 1e-9) < 0.02
                            and abs(pc - r3["p_cov"]) / max(pc, 1e-9) < 0.02
                            and abs(pi - r3["p_int"]) / max(pi, 1e-9) < 0.02
                        ):
                            n_matched_t3 += 1
                            norm_s2 = re.sub(r"[^a-z]", "", reg.lower())
                            norm_t3 = re.sub(r"[^a-z]", "", r3["region"].lower())
                            same = (norm_s2 == norm_t3) or (norm_s2 in norm_t3) or (norm_t3 in norm_s2)
                            if not same:
                                n_wrong_label += 1
                            print(
                                f"    S2.{t_i} label '{reg:10s}' (p={pg:.4g}, {pc:.4g}, {pi:.4g}) == "
                                f"Table 3 '{r3['region']}' ({r3['cov']}) | wrong_label={not same}"
                            )
        print(
            f"  Summary: {n_sorted_fg}/4 tables sorted descending by F_group with frozen Column A; "
            f"{n_wrong_label}/{n_matched_t3} Table 3 overlaps carry wrong region labels in S2.10-S2.11"
        )

        # 6. pantheon-fMRI code check (pypreprocess.py & pysapm.py)
        print("\n[6] PANTHEON-FMRI CODE AUDIT (pypreprocess.py & pysapm.py)")
        with open(pp_path, encoding="utf-8", errors="ignore") as fh:
            pp_lines = fh.readlines()
        ndrop_lines = [(i, l.strip()) for i, l in enumerate(pp_lines, 1) if "ndrop" in l]
        mot_lines = [(i, l.strip()) for i, l in enumerate(pp_lines, 1) if "'dx'" in l or '"dx"' in l]
        with open(sapm_path, encoding="utf-8", errors="ignore") as fh:
            sapm_txt = fh.read()
        has_bandpass = "def fft_bandpass_filter" in sapm_txt
        print(f"  pypreprocess.py ndrop assignments: {ndrop_lines[:3]}")
        print(f"  pypreprocess.py motion column list: {mot_lines[:2]}")
        print(f"  pysapm.py optional fft_bandpass_filter present (fair credit): {has_bandpass}")

        print(f"\nCompleted in {time.perf_counter() - t0:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

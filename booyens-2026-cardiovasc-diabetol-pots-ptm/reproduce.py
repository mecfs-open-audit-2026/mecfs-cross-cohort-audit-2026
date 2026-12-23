#!/usr/bin/env python3
"""
Standalone public raw-data audit of Booyens, Raj, Pretorius et al. (2026),
Cardiovascular Diabetology:
"Post-translational modifications in the insoluble fraction of platelet-poor plasma
distinguish pre-COVID-19 Postural Orthostatic Tachycardia Syndrome, Long COVID, and
Long COVID-POTS: a preliminary study"
DOI: 10.1186/s12933-026-03296-9 | PMC13679111 | PMID: 42897639

Downloads live from primary public endpoints:
  1. Springer Nature 12933_2026_3296_MOESM1_ESM.xlsx (Tables S1-S4)
  2. NCBI PMC JATS XML (PMC13679111 via E-utilities efetch; Fig. 1, Methods, Tables 1-2)

Privacy & integrity: zero raw patient numbers from Table S1, zero zero-count
sex cells, and zero < 5 clinical/medication subgroup counts are printed.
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
import xml.etree.ElementTree as ET
from collections import Counter

import openpyxl
import pandas as pd
from scipy import stats

MOESM1_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12933-026-03296-9/"
    "MediaObjects/12933_2026_3296_MOESM1_ESM.xlsx"
)
PMC_XML_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=pmc&id=PMC13679111&retmode=xml"
)

PREP_TAGS = {"Dea", "Oxi", "2Ox", "PYD"}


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


def welch_from_summary(m1: float, s1: float, n1: int, m2: float, s2: float, n2: int) -> tuple[float, float]:
    se = math.sqrt(s1**2 / n1 + s2**2 / n2)
    t_val = (m1 - m2) / se
    df = (s1**2 / n1 + s2**2 / n2) ** 2 / ((s1**2 / n1) ** 2 / (n1 - 1) + (s2**2 / n2) ** 2 / (n2 - 1))
    return t_val, float(2.0 * stats.t.sf(abs(t_val), df))


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Booyens, Raj & Pretorius et al. (2026) Cardiovasc Diabetol.")
    parser.add_argument("--cache-dir", default=None, help="Directory to cache downloaded public files.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir:
        cache_dir = args.cache_dir
        os.makedirs(cache_dir, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="booyens2026_")
        cache_dir = tmp_ctx.name

    try:
        xlsx_path = download_file(MOESM1_URL, os.path.join(cache_dir, "12933_2026_3296_MOESM1_ESM.xlsx"))
        xml_path = download_file(PMC_XML_URL, os.path.join(cache_dir, "PMC13679111.xml"))

        print("=== BOOYENS, RAJ & PRETORIUS ET AL. (2026) CARDIOVASC DIABETOL — PUBLIC AUDIT ===")

        # 1. Cohort confounding (Table 1 summary stats; zero zero-male cell printouts)
        print("\n[1] COHORT AGE, BMI, SEX & STORAGE-ERA CONFOUNDING (TABLE 1) + MDE80")
        groups = {
            "Healthy": {"n": 18, "fem": 11, "age_m": 47.33, "age_sd": 16.90, "bmi_m": 26.48, "bmi_sd": 3.17},
            "LC-IOH":  {"n": 19, "fem": 14, "age_m": 52.05, "age_sd": 11.08, "bmi_m": 31.13, "bmi_sd": 7.98},
            "LC-POTS": {"n": 18, "fem": 18, "age_m": 37.11, "age_sd": 11.79, "bmi_m": 24.16, "bmi_sd": 4.04},
            "PC-POTS": {"n": 20, "fem": 20, "age_m": 29.75, "age_sd": 7.61,  "bmi_m": 23.98, "bmi_sd": 5.49},
        }
        for g1, g2 in [
            ("Healthy", "PC-POTS"),
            ("LC-IOH", "PC-POTS"),
            ("LC-IOH", "LC-POTS"),
            ("Healthy", "LC-IOH"),
            ("Healthy", "LC-POTS"),
        ]:
            a, b = groups[g1], groups[g2]
            _, p_age = welch_from_summary(a["age_m"], a["age_sd"], a["n"], b["age_m"], b["age_sd"], b["n"])
            _, p_bmi = welch_from_summary(a["bmi_m"], a["bmi_sd"], a["n"], b["bmi_m"], b["bmi_sd"], b["n"])
            _, p_sex = stats.fisher_exact([[a["fem"], a["n"] - a["fem"]], [b["fem"], b["n"] - b["fem"]]])
            print(
                f"  {g1:8s} vs {g2:8s}: dAge={a['age_m'] - b['age_m']:+6.2f} yr (Welch p={p_age:.2e}) | "
                f"dBMI={a['bmi_m'] - b['bmi_m']:+5.2f} (Welch p={p_bmi:.4f}) | "
                f"sex Fisher p={p_sex:.4f} | MDE80(a=0.05)={mde80_two_sample_d(a['n'], b['n'], 0.05):.2f} SD"
            )

        # 2. PMC13679111 XML verbatim checks (manual RT adjustment, single-spin PPP, blinding, raw data)
        root = ET.parse(xml_path).getroot()
        body_parts = []
        for tag in (".//abstract", ".//body"):
            el = root.find(tag)
            if el is not None:
                body_parts.append(" ".join("".join(el.itertext()).split()))
        body_txt = " ".join(body_parts)
        full_txt = " ".join("".join(root.itertext()).split())
        has_rt_quote = "manually adjusting the retention time window" in body_txt.lower()
        has_single_spin = "3000 rpm for 10 min" in body_txt.lower()
        n_blind = len(re.findall(r"\bblind(?:ed|ing)?\b", body_txt, re.I))
        has_pride = bool(re.search(r"\b(?:PRIDE|PXD\d+|MassIVE|ProteomeXchange)\b", full_txt, re.I))
        print("\n[2] VERBATIM METHODS & DATA-AVAILABILITY CHECKS (PMC13679111.xml)")
        print(f"  Fig. 1 manual RT-window adjustment quote present: {has_rt_quote}")
        print(f"  Single-spin PPP ('3000 rpm for 10 min') present:  {has_single_spin}")
        print(f"  Mentions of blinding in manuscript body/abstract: {n_blind} | PRIDE/MassIVE/PXD accession present: {has_pride}")

        # 3. Parse MOESM1_ESM.xlsx (values AND formulas)
        wb_val = openpyxl.load_workbook(xlsx_path, data_only=True)
        wb_frm = openpyxl.load_workbook(xlsx_path, data_only=False)

        # Table S1 medication counts (suppress <5 exact counts)
        ws1 = wb_val["S1"]
        cur_grp = None
        s1_counts: dict[str, int] = {}
        for r in list(ws1.iter_rows(values_only=True))[2:]:
            if r[0] and r[1] is None:
                cur_grp = str(r[0]).strip()
                s1_counts[cur_grp] = 0
            elif r[0] and r[1] and cur_grp is not None:
                s1_counts[cur_grp] = s1_counts.get(cur_grp, 0) + 1
        print("\n[3] TABLE S1 MEDICATION ENTRIES & TABLE S2 PROTEIN-LEVEL HITS")
        for grp, cnt in s1_counts.items():
            cnt_str = str(cnt) if cnt >= 5 else "<5"
            print(f"  Table S1 {grp:12s}: {cnt_str} medication entries")

        ws2 = wb_val["S2"]
        s2_rows = list(ws2.iter_rows(values_only=True))
        df_s2 = pd.DataFrame(s2_rows[2:], columns=s2_rows[1]).dropna(how="all")
        print(f"  Table S2 total significant protein rows across all 6 comparisons: {len(df_s2)}")
        for _, r in df_s2.iterrows():
            print(
                f"    {r['Comparison']:22s} | {r['Protein']:22s} | FC={float(r['Fold Change']):6.2f} "
                f"(log2FC={float(r['log2FC']):+6.3f}, adj p={r['Adjusted P-Value']})"
            )

        # Table S4 full PTM, pseudoreplication, pre-pandemic PC-POTS & spreadsheet error audit
        ws4_val = wb_val["S4"]
        ws4_frm = wb_frm["S4"]
        s4_raw = list(ws4_val.iter_rows(values_only=True))
        hdr4 = list(s4_raw[1])
        df_all = pd.DataFrame(s4_raw[2:], columns=hdr4)
        empty_mask = df_all.isna().all(axis=1)
        orphan_mask = (~empty_mask) & (
            df_all["Comparison"].isna() | df_all["Protein"].isna() | df_all["Peptide Sequence"].isna()
        )
        df_s4 = df_all[~empty_mask & ~orphan_mask].copy()
        for col in ["log2FC", "Adjusted P-Value", "Control_N", "LC_N", "LC_POTS_N", "POTS_N"]:
            df_s4[col] = pd.to_numeric(df_s4[col], errors="coerce")

        df_s4["ptm_list"] = df_s4["Peptide Modified Sequence Three Letter Codes"].apply(
            lambda s: re.findall(r"\[([^\]]+)\]", s) if isinstance(s, str) else []
        )
        df_s4["is_unmod"] = df_s4["ptm_list"].apply(len) == 0
        df_s4["has_prep"] = df_s4["ptm_list"].apply(lambda lst: any(t in PREP_TAGS for t in lst))
        df_s4["only_prep"] = df_s4["ptm_list"].apply(lambda lst: len(lst) > 0 and all(t in PREP_TAGS for t in lst))
        df_s4["has_age"] = df_s4["ptm_list"].apply(lambda lst: any("AGE" in t for t in lst))

        n_all = len(df_s4)
        n_mod = int((~df_s4["is_unmod"]).sum())
        tag_counts = Counter(t for lst in df_s4["ptm_list"] for t in lst)

        print(f"\n[4] TABLE S4 AUDIT ({n_all} COMPLETE ROWS: {n_mod} MODIFIED, {n_all - n_mod} UNMODIFIED)")
        print("  PTM tag occurrences (sites / rows):")
        for tag, cnt in tag_counts.most_common():
            n_r = sum(tag in lst for lst in df_s4["ptm_list"])
            print(f"    [{tag:16s}]: {cnt:3d} sites across {n_r:3d}/{n_all} rows ({100.0 * n_r / n_all:4.1f}%)")
        print(
            f"  Storage/MS-prep-associated {{Dea,Oxi,2Ox,PYD}}: {int(df_s4['has_prep'].sum())}/{n_all} "
            f"({100.0 * df_s4['has_prep'].mean():.1f}% of all; {100.0 * df_s4['has_prep'].sum() / n_mod:.1f}% of modified)"
        )
        print(
            f"  Exclusively {{Dea,Oxi,2Ox,PYD}}: {int(df_s4['only_prep'].sum())}/{n_all} ({100.0 * df_s4['only_prep'].mean():.1f}%) | "
            f"Any AGE tag: {int(df_s4['has_age'].sum())}/{n_all} ({100.0 * df_s4['has_age'].mean():.1f}%) | "
            f"AGE without prep tags: {int((df_s4['has_age'] & ~df_s4['has_prep']).sum())}/{n_all}"
        )

        # Pairwise breakdown & pre-pandemic PC-POTS share
        pc_rows = df_s4[df_s4["Comparison"].str.contains("PC-POTS", case=False, na=False)]
        print(
            f"  Rows involving pre-pandemic PC-POTS (>6 yr frozen): {len(pc_rows)}/{n_all} ({100.0 * len(pc_rows) / n_all:.1f}%)"
        )
        for comp, grp in df_s4.groupby("Comparison"):
            print(
                f"    {comp:22s}: {len(grp):2d} rows, {grp['Protein'].nunique():2d} proteins, "
                f"{grp['Peptide Sequence'].nunique():2d} sequences, prep-PTM={int(grp['has_prep'].sum())}/{len(grp)}"
            )

        # Sequence pseudoreplication
        seq_counts = df_s4.groupby(["Protein", "Peptide Sequence"]).size().sort_values(ascending=False)
        top4 = int(seq_counts.head(4).sum())
        print(
            f"  Sequence pseudoreplication: {len(seq_counts)} unique (Protein, Sequence) pairs across {df_s4['Protein'].nunique()} proteins | "
            f"Top 4 sequences = {top4}/{n_all} ({100.0 * top4 / n_all:.1f}%), Top 1 (FIBG) = {int(seq_counts.iloc[0])}/{n_all} ({100.0 * seq_counts.iloc[0] / n_all:.1f}%)"
        )
        for i, ((prot, seq), cnt) in enumerate(seq_counts.head(4).items(), 1):
            print(f"    #{i}: {cnt:2d}/{n_all} ({100.0 * cnt / n_all:4.1f}%) | {prot} | {seq}")

        # Spreadsheet errors: half-integer sample counts + orphan formula row 136
        print("\n[5] TABLE S4 SPREADSHEET ARITHMETIC & FORMULA ERRORS")
        non_int_rows = set()
        for col in ["Control_N", "LC_N", "LC_POTS_N", "POTS_N"]:
            frac = df_s4[col].dropna()
            frac = frac[frac % 1 != 0]
            for idx, val in frac.items():
                non_int_rows.add(idx + 3)
                print(
                    f"  Excel row {idx + 3:3d}: {col} = {val} ({df_s4.loc[idx, 'Comparison']}, {df_s4.loc[idx, 'Protein']})"
                )
        print(f"  Unique rows with impossible half-integer sample counts: {len(non_int_rows)} (Excel rows {sorted(non_int_rows)})")

        for idx in df_all[orphan_mask].index:
            excel_row = idx + 3
            val_e = ws4_val.cell(excel_row, 5).value
            frm_e = ws4_frm.cell(excel_row, 5).value
            print(f"  Orphan blank metadata row (Excel row {excel_row}): formula='{frm_e}', evaluated log2FC={val_e}")

        wb_val.close()
        wb_frm.close()
        print(f"\nCompleted in {time.perf_counter() - t0:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

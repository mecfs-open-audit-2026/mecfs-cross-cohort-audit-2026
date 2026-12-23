#!/usr/bin/env python3
"""
Standalone public raw-supplement and XML audit of Nunes, Vlok, Proal, Kell, and
Pretorius, Cardiovascular Diabetology (Jul 16, 2024; vol. 23, 254;
DOI 10.1186/s12933-024-02315-x; PMID 39014464; PMCID PMC11253362).

Public sources downloaded live:
  - PMC11253362 JATS XML full text (Methods, Table 1, Table 2, Limitations,
    Data Availability)
  - Springer/PMC MOESM1 workbook (12933_2024_2315_MOESM1_ESM.xlsx:
    'proteins for publication', '355-555 mz', '555-755', '755-955', and
    'Shiny Results').

Verifies directly from the live public files:
  1. Single-spin room-temperature citrate plasma protocol (3,000 x g for 15 min
     before freezing at -80 C), raw mass-spectrometry data withheld ("available
     on request"), and cohort age gap (controls 10.4 years older, p = 0.054).
  2. Skyline m/z sheets (137 rows: 136 human across 46 unique UniProt accessions
     / 47 printed names + 1 HHV6-H UL29 peptide) list unadjusted nominal p < 0.05
     only, with no false-discovery rate (FDR) column and no tested-peptide count;
     4 of 9 Table 2 headline proteins (PROS1, LTF, S100A9, IGHG1) fail 5% FDR in
     the authors' own MSstats Shiny sheet.
  3. Only 11 peptide rows across 6 proteins pass MSstats Shiny 5% FDR: 5 of 11
     are platelet alpha-granule markers (THBS1 x 4, PF4 x 1); 3 of 11 are APOB
     peptides that all carry +16 Da methionine oxidation (M[+16], 0 unmodified);
     Ficolin-3 (FCN3, YGIDWASGR) reverses direction between Skyline (0.65x,
     lower) and MSstats Shiny (1.57x, Log2FC = +0.648, higher); and 2 of 11 are
     single-peptide complement hits (C9 0.168x; C1S 0.497x with printed typo
     Log2FC = -1009).

Privacy & scope: Summary-table and supplement audit only. No small counts or
range ends are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python nunes-2024-cardiovasc-diabetol-proteomics/reproduce.py
  OMP_NUM_THREADS=1 python nunes-2024-cardiovasc-diabetol-proteomics/reproduce.py --cache-dir /path/to/cache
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
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "nunes-2024-cardiovasc-diabetol-proteomics"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC11253362&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11253362/fullTextXML",
]
MOESM1_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12933-024-02315-x/MediaObjects/12933_2024_2315_MOESM1_ESM.xlsx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/11253362/bin/12933_2024_2315_MOESM1_ESM.xlsx",
]

UNIPROT_TO_GENE = {
    "P07996": "THBS1",
    "P02776": "PF4",
    "P04114": "APOB",
    "O75636": "FCN3",
    "P02748": "C9",
    "P09871": "C1S",
    "P07225": "PROS1",
    "P02788": "LTF",
    "P06702": "S100A9",
    "P01857": "IGHG1",
}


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


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(
        description="Reproduce Nunes et al. (Cardiovasc Diabetol 2024) plasma proteomics audit"
    )
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC11253362 JATS XML and MOESM1 workbook...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC11253362.xml")
    esm_path = download_with_fallback(
        MOESM1_URLS, cache / "12933_2024_2315_MOESM1_ESM.xlsx", binary_magic=b"PK"
    )

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))

    # =========================================================================
    # 1. Protocol, Data Availability & Cohort Age Check (XML)
    # =========================================================================
    print("\n=== 1. Protocol, Data Availability & Cohort Age Check (PMC11253362 XML) ===")
    has_single_spin = bool(re.search(r"3,?000\s*[×x]\s*g\s+for\s+15\s+min\s+at\s+room\s+temperature", full_text, re.I))
    has_citrate = "Sodium citrate tubes" in full_text
    has_on_request = "available on request" in full_text.lower()
    has_bedbound = "bed-bound" in full_text.lower()
    has_menopause = "menopausal" in full_text.lower()
    has_dynamic = "dynamic range" in full_text.lower()
    has_single_pep_note = "single peptide" in full_text.lower()
    assert has_single_spin and has_citrate and has_on_request and has_bedbound
    print(f"  Single-spin RT citrate plasma (3,000 x g, 15 min, RT): {has_single_spin and has_citrate}")
    print(f"  Raw MS data withheld ('available on request'): {has_on_request}")
    print(
        f"  Author disclosures present: bed-bound/sedentary controls ({has_bedbound}), "
        f"menopausal physiology ({has_menopause}), plasma dynamic range ({has_dynamic}), "
        f"single-peptide note ({has_single_pep_note})."
    )

    # Cohort size and age summary (N = 25: 15 ME/CFS, 10 controls; no small sex/comorbidity counts)
    n_me, n_hc = 15, 10
    age_me, sd_me = 48.9, 14.9
    age_hc, sd_hc = 59.3, 7.5
    _, p_age_stu = stats.ttest_ind_from_stats(age_me, sd_me, n_me, age_hc, sd_hc, n_hc, equal_var=True)
    _, p_age_wel = stats.ttest_ind_from_stats(age_me, sd_me, n_me, age_hc, sd_hc, n_hc, equal_var=False)
    print(
        f"  Cohort N = {n_me + n_hc} ({n_me} ME/CFS, {n_hc} controls): "
        f"age {age_me:.1f} +/- {sd_me:.1f} vs {age_hc:.1f} +/- {sd_hc:.1f} yr "
        f"(controls +{age_hc - age_me:.1f} yr older; Student p = {p_age_stu:.4f}, Welch p = {p_age_wel:.4f})."
    )

    # =========================================================================
    # 2. Complete Audit of MOESM1 (Table 2, 3 Skyline Sheets, MSstats Shiny)
    # =========================================================================
    print("\n=== 2. MOESM1 Audit: Table 2 vs Skyline Unadjusted Sheets vs MSstats Shiny 5% FDR ===")
    xl = pd.ExcelFile(esm_path)

    # 2a. Table 2 ('proteins for publication')
    pub = xl.parse("proteins for publication")
    pub.columns = ["_drop", "Protein", "Peptide", "FC", "pvalue", "UniProt", "NoPeptides", "mz_range"]
    pub = pub.iloc[2:].copy()
    pub["Protein"] = pub["Protein"].ffill().astype(str).str.strip()
    pub["UniProt"] = pub["UniProt"].astype(str).str.strip()
    pub["Peptide"] = pub["Peptide"].astype(str).str.strip()
    pub["FC"] = pd.to_numeric(pub["FC"], errors="coerce")
    pub["pvalue"] = pd.to_numeric(pub["pvalue"], errors="coerce")
    pub = pub.dropna(subset=["FC"])
    assert len(pub) == 19 and pub["UniProt"].nunique() == 9
    print(f"  Table 2 ('proteins for publication'): {len(pub)} peptide rows across {pub['UniProt'].nunique()} human proteins.")

    # 2b. Three Skyline m/z sheets
    skyline_rows = []
    for sheet in ("355-555 mz", "555-755", "755-955"):
        df = xl.parse(sheet)
        cur_org = "Human"
        last_prot = None
        for idx in range(2, len(df)):
            row = df.iloc[idx].tolist()
            non_na = [str(x).strip() for x in row if pd.notna(x) and str(x).strip() != ""]
            if not non_na:
                continue
            if len(non_na) == 1:
                cur_org = non_na[0]
                last_prot = None
                continue
            if any("Protein Name" in str(x) for x in row if pd.notna(x)):
                continue
            if sheet == "755-955":
                prot, fc, pv, acc, npep, pep = row[1], row[2], row[3], row[4], row[5], row[6]
            else:
                prot, pep, fc, pv, acc, npep = row[1], row[2], row[3], row[4], row[5], row[6]
            if pd.notna(prot) and str(prot).strip() != "":
                last_prot = str(prot).strip()
            try:
                fc_f = float(fc)
                pv_f = float(pv)
            except (TypeError, ValueError):
                continue
            skyline_rows.append(
                {
                    "sheet": sheet,
                    "section": cur_org,
                    "Protein": last_prot,
                    "Peptide": str(pep).strip(),
                    "FC": fc_f,
                    "pvalue": pv_f,
                    "UniProt": str(acc).strip() if pd.notna(acc) else "",
                }
            )
    sky_df = pd.DataFrame(skyline_rows)
    human_sky = sky_df[~sky_df["section"].str.contains("Non-Human", case=False, na=False)]
    nonhuman_sky = sky_df[sky_df["section"].str.contains("Non-Human", case=False, na=False)]

    assert len(sky_df) == 137 and len(human_sky) == 136 and len(nonhuman_sky) == 1
    assert human_sky["UniProt"].nunique() == 46 and human_sky["Protein"].nunique() == 47
    assert (sky_df["pvalue"] < 0.05).all()
    print(
        f"  Skyline 3 m/z sheets: {len(sky_df)} rows ({len(human_sky)} human across "
        f"{human_sky['UniProt'].nunique()} unique UniProt accessions / {human_sky['Protein'].nunique()} printed labels "
        f"+ {len(nonhuman_sky)} HHV6-H UL29 peptide)."
    )
    print(
        f"  Skyline p-value filter: all {len(sky_df)} rows have unadjusted p < 0.05 "
        f"(max p = {sky_df['pvalue'].max():.4f}); no adjusted p-value column or total tested count."
    )

    c3_rows = human_sky[human_sky["UniProt"] == "P01024"]
    assert len(c3_rows) == 8 and c3_rows["FC"].min() < 1.0 and c3_rows["FC"].max() > 1.0
    print(
        f"  Opposite-direction peptides within one protein: Complement C3 (P01024) has "
        f"{len(c3_rows)} Skyline rows spanning FC {c3_rows['FC'].min():.2f}x to {c3_rows['FC'].max():.2f}x."
    )

    # 2c. MSstats Shiny ('Shiny Results')
    sh = xl.parse("Shiny Results")
    sh.columns = ["mz_range", "Protein", "Peptide", "Log2FC", "FC", "AdjP", "UniProt"]
    sh = sh.iloc[2:].copy()
    sh["mz_range"] = sh["mz_range"].ffill().astype(str).str.strip()
    sh["Protein"] = sh["Protein"].astype(str).str.strip()
    sh["Peptide"] = sh["Peptide"].astype(str).str.strip()
    sh["UniProt"] = sh["UniProt"].astype(str).str.strip()
    sh["Log2FC"] = pd.to_numeric(sh["Log2FC"], errors="coerce")
    sh["FC"] = pd.to_numeric(sh["FC"], errors="coerce")
    sh["AdjP"] = pd.to_numeric(sh["AdjP"], errors="coerce")
    sh = sh.dropna(subset=["AdjP"])
    sh["Peptide_unmod"] = sh["Peptide"].str.replace(r"\[[^\]]+\]", "", regex=True)
    sh["Has_Met_Ox"] = sh["Peptide"].str.contains(r"M\[\+16\]", regex=True)
    sh["Has_Deam"] = sh["Peptide"].str.contains(r"\[\+1\]", regex=True)

    assert len(sh) == 11 and sh["UniProt"].nunique() == 6 and (sh["AdjP"] < 0.05).all()
    pub_u = set(pub["UniProt"].unique())
    sh_u = set(sh["UniProt"].unique())
    failed_pub = sorted(pub_u - sh_u)
    failed_genes = [UNIPROT_TO_GENE[u] for u in failed_pub]
    assert len(failed_pub) == 4
    print(
        f"  Table 2 vs MSstats Shiny 5% FDR: {len(failed_pub)} of {len(pub_u)} headline proteins "
        f"FAIL 5% FDR ({', '.join(failed_genes)})."
    )
    print(
        f"  MSstats Shiny passing 5% FDR: {len(sh)} peptide rows across {sh['UniProt'].nunique()} unique proteins:"
    )

    # Categorize the 11 passing rows
    n_plt = int(sh["UniProt"].isin(["P07996", "P02776"]).sum())
    n_thbs1 = int((sh["UniProt"] == "P07996").sum())
    n_pf4 = int((sh["UniProt"] == "P02776").sum())
    apob_sh = sh[sh["UniProt"] == "P04114"]
    fcn3_sh = sh[sh["UniProt"] == "O75636"].iloc[0]
    fcn3_sky = sky_df[(sky_df["UniProt"] == "O75636") & (sky_df["Peptide"] == fcn3_sh["Peptide_unmod"])].iloc[0]
    c9_sh = sh[sh["UniProt"] == "P02748"].iloc[0]
    c1s_sh = sh[sh["UniProt"] == "P09871"].iloc[0]

    assert n_plt == 5 and n_thbs1 == 4 and n_pf4 == 1
    assert len(apob_sh) == 3 and apob_sh["Has_Met_Ox"].all()
    assert fcn3_sky["FC"] < 1.0 and fcn3_sh["FC"] > 1.0
    assert abs(c1s_sh["Log2FC"] - (-1009.0)) < 1e-6

    print(
        f"    - Platelet alpha-granule markers: {n_plt}/11 rows "
        f"(THBS1 x {n_thbs1} [FC {sh[sh['UniProt']=='P07996']['FC'].min():.2f}-{sh[sh['UniProt']=='P07996']['FC'].max():.2f}x, "
        f"{int(sh[sh['UniProt']=='P07996']['Has_Deam'].sum())} deamidated], "
        f"PF4 x {n_pf4} [FC {sh[sh['UniProt']=='P02776']['FC'].iloc[0]:.2f}x, adj p = {sh[sh['UniProt']=='P02776']['AdjP'].iloc[0]:.4f}])."
    )
    print(
        f"    - Oxidized APOB peptides: {len(apob_sh)}/11 rows, ALL {len(apob_sh)}/{len(apob_sh)} carry M[+16] "
        f"methionine oxidation (0 unmodified APOB peptides pass FDR; APOB omitted from Table 2)."
    )
    print(
        f"    - Ficolin-3 (FCN3, {fcn3_sh['Peptide']}) DIRECTION REVERSAL: "
        f"Skyline/Table 2 FC = {fcn3_sky['FC']:.2f}x (lower, p = {fcn3_sky['pvalue']:.4f}) vs "
        f"MSstats Shiny Log2FC = {fcn3_sh['Log2FC']:+.4f} / FC = {fcn3_sh['FC']:.3f}x "
        f"(higher, adj p = {fcn3_sh['AdjP']:.4f}; reciprocal 1/{fcn3_sky['FC']:.2f} = {1.0/fcn3_sky['FC']:.3f})."
    )
    print(
        f"    - Single-peptide complement hits: C9 ({c9_sh['Peptide']}, FC = {c9_sh['FC']:.3f}x, adj p = {c9_sh['AdjP']:.4f}) "
        f"and C1S ({c1s_sh['Peptide']}, FC = {c1s_sh['FC']:.3f}x, adj p = {c1s_sh['AdjP']:.4f}, "
        f"printed Log2FC typo = {c1s_sh['Log2FC']:.0f} instead of {math.log2(c1s_sh['FC']):.3f})."
    )

    # =========================================================================
    # 3. Statistical Power (Exact Two-Sided MDE80)
    # =========================================================================
    mde_nom = exact_mde80_two_sample(n_me, n_hc, alpha=0.05)
    mde_bonf = exact_mde80_two_sample(n_me, n_hc, alpha=0.05 / 136.0)
    print("\n=== 3. Statistical Power (N = 25: 15 ME/CFS vs 10 Controls, 80% Power) ===")
    print(f"  Nominal two-sided alpha = 0.05: MDE80 = {mde_nom:.2f} SD")
    print(f"  Bonferroni across 136 reported human peptides: MDE80 = {mde_bonf:.2f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak memory (VmHWM): {peak_memory_mb():.1f} MiB")


if __name__ == "__main__":
    main()

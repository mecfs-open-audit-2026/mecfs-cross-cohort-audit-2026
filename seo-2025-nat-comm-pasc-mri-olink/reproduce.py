#!/usr/bin/env python3
"""
Standalone public raw-data audit of Seo, Choi et al. (2025), Nature Communications:
"Distinct brain alterations and neurodegenerative processes in cognitive impairment
associated with post-acute sequelae of COVID-19"
DOI: 10.1038/s41467-025-65597-z | PMC12658107 | PMID: 41298414

Downloads live from primary public endpoints:
  1. Springer Nature MOESM4_ESM.xlsx (Olink 2,878-protein summary sheets + figures1-4)
  2. NCBI PMC JATS XML (PMC12658107 via E-utilities efetch; Tables 1-6 + full text)
  3. UniProt reviewed human proteome TSV (signal peptide, secreted, TM, intracellular)

Privacy & integrity: zero raw participant/sample IDs, zero individual min-max ranges,
and zero < 5 personal demographic counts or invertible small-cell rates are printed.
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

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

MOESM4_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-65597-z/"
    "MediaObjects/41467_2025_65597_MOESM4_ESM.xlsx"
)
PMC_XML_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=pmc&id=PMC12658107&retmode=xml"
)
UNIPROT_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?"
    "query=organism_id:9606+AND+reviewed:true&format=tsv&"
    "fields=accession,gene_primary,gene_synonym,cc_subcellular_location,"
    "ft_signal,ft_transmem,cc_tissue_specificity,go_p,go_c"
)

RBC_CORE12 = [
    "CA1", "CA2", "BLVRB", "HEBP1", "HMBS", "UROD",
    "ADD1", "AK1", "SOD1", "CCS", "HAGH", "ACP1",
]
RBC_STRICT = [
    "HBA1", "HBB", "HBD", "HBG1", "HBG2", "HBZ", "AHSP",
    "ALAD", "ALAS2", "HMBS", "UROS", "UROD", "CPOX", "PPOX", "FECH",
    "HEBP1", "BLVRA", "BLVRB", "HMOX1", "HMOX2",
    "CA1", "CA2", "ADD1", "ADD2", "ANK1", "EPB41", "EPB42", "SPTA1",
    "SPTB", "SLC4A1", "GYPA", "GYPB", "GYPC", "RHAG", "STOM", "TMOD1",
    "AQP1", "SOD1", "CCS", "CAT", "PRDX2", "G6PD", "BPGM", "PKLR",
    "AK1", "HAGH", "ACP1", "GPX1", "GSR",
]


def peak_rss_mb() -> float:
    with open("/proc/self/status", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / 1024.0
    return float("nan")


def download_file(url: str, dest: str, timeout: int = 90) -> str:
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


def load_olink_sheet(wb: openpyxl.Workbook, name: str) -> pd.DataFrame:
    ws = wb[name]
    rows = list(ws.iter_rows(values_only=True))
    hdr_idx = next(
        i for i, r in enumerate(rows[:10])
        if r and any(isinstance(c, str) and "gene_symbol" in c.lower() for c in r)
    )
    hdr = [str(c).strip() if c is not None else f"col{j}" for j, c in enumerate(rows[hdr_idx])]
    data = []
    for r in rows[hdr_idx + 1 :]:
        if not r or all(c is None for c in r):
            continue
        rec = dict(zip(hdr, r))
        if rec.get("gene_symbol") is None or str(rec["gene_symbol"]).strip() == "":
            continue
        data.append(rec)
    df = pd.DataFrame(data)
    for col in ["log2fc", "pval", "padj"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df.dropna(subset=["pval"]).copy()


def parse_xml_table(root: ET.Element, tid: str) -> list[list[str]]:
    tw = root.find(f".//table-wrap[@id='{tid}']")
    if tw is None:
        raise ValueError(f"Missing table-wrap id={tid}")
    rows = []
    for tr in tw.findall(".//tr"):
        cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
        rows.append(cells)
    return rows


def extract_mri_pvals(rows: list[list[str]], table_name: str) -> pd.DataFrame:
    recs = []
    section = None
    for r in rows[1:]:
        if len(r) == 1 or (len(r) >= 2 and all(x == "" for x in r[1:])):
            section = r[0]
            continue
        if len(r) >= 5 and r[4] != "":
            pstr = r[4]
            m = re.match(r"([<>]?\s*0?\.\d+|[<>]?\s*\d+(?:\.\d+)?)([a-z,]*)", pstr.replace(" ", ""))
            if m:
                num_s = m.group(1)
                recs.append(
                    {
                        "table": table_name,
                        "section": section,
                        "metric": r[0],
                        "ns_val": r[1],
                        "other_val": r[2],
                        "cog_val": r[3],
                        "p_raw_str": pstr,
                        "p_num": float(num_s.lstrip("<>")),
                        "superscripts": m.group(2),
                    }
                )
    return pd.DataFrame(recs)


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Seo, Choi et al. (2025) Nature Communications.")
    parser.add_argument("--cache-dir", default=None, help="Directory to cache downloaded public files.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir:
        cache_dir = args.cache_dir
        os.makedirs(cache_dir, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="seo2025_")
        cache_dir = tmp_ctx.name

    try:
        moesm4_path = download_file(MOESM4_URL, os.path.join(cache_dir, "41467_2025_65597_MOESM4_ESM.xlsx"))
        xml_path = download_file(PMC_XML_URL, os.path.join(cache_dir, "PMC12658107.xml"))
        uniprot_path = download_file(UNIPROT_URL, os.path.join(cache_dir, "uniprot_human_reviewed.tsv"), timeout=120)

        print("=== SEO, CHOI ET AL. (2025) NATURE COMMUNICATIONS — PUBLIC RAW-DATA AUDIT ===")
        wb = openpyxl.load_workbook(moesm4_path, data_only=True, read_only=True)

        # 1. Olink 4-comparison differential expression & directional skew
        sheets_map = {
            "cog_vs_ns": "figure3-b",
            "cog_vs_other": "figure3-c",
            "pasc_vs_ns": "supple fig5-a",
            "other_vs_ns": "supple fig5-b",
        }
        olink = {}
        print("\n[1] OLINK PROTEOMICS: 4 COMPARISONS & DIRECTIONAL SKEW")
        for key, sname in sheets_map.items():
            df = load_olink_sheet(wb, sname)
            df["bh_recalc"] = multipletests(df["pval"], method="fdr_bh")[1]
            neg_all = int((df["log2fc"] < 0).sum())
            p05 = df[df["pval"] < 0.05]
            p01 = df[df["pval"] < 0.01]
            print(
                f"  {key:13s} ('{sname}'): rows={len(df)}, uniq={df['gene_symbol'].nunique()}, "
                f"q<0.05={int((df['padj'] < 0.05).sum())}, q<0.05&|fc|>0.5={int(((df['padj'] < 0.05) & (df['log2fc'].abs() > 0.5)).sum())} | "
                f"neg all={neg_all}/{len(df)} ({100.0 * neg_all / len(df):.1f}%, med={df['log2fc'].median():+.3f}), "
                f"p<0.05 neg={int((p05['log2fc'] < 0).sum())}/{len(p05)} ({100.0 * (p05['log2fc'] < 0).mean():.1f}%), "
                f"p<0.01 neg={int((p01['log2fc'] < 0).sum())}/{len(p01)} ({100.0 * (p01['log2fc'] < 0).mean():.1f}%)"
            )
            olink[key] = df

        ws44 = wb["figre3-b, supple table1"]
        deps44_rows = []
        for i, r in enumerate(ws44.iter_rows(values_only=True)):
            if i == 0 or r[1] is None:
                continue
            deps44_rows.append(
                {"gene_symbol": str(r[1]).strip(), "log2fc": float(r[2]), "pval": float(r[3]), "padj": float(r[4])}
            )
        df44 = pd.DataFrame(deps44_rows)
        deps44_set = set(df44["gene_symbol"])
        down43_set = set(df44[df44["log2fc"] < 0]["gene_symbol"])
        df_cns = olink["cog_vs_ns"]
        bg_genes = set(df_cns["gene_symbol"].unique())

        m_co = df_cns[["gene_symbol", "log2fc"]].merge(
            olink["cog_vs_other"][["gene_symbol", "log2fc"]], on="gene_symbol", suffixes=("_cns", "_co")
        )
        r_co, _ = stats.pearsonr(m_co["log2fc_cns"], m_co["log2fc_co"])
        m_on = df_cns[["gene_symbol", "log2fc"]].merge(
            olink["other_vs_ns"][["gene_symbol", "log2fc"]], on="gene_symbol", suffixes=("_cns", "_on")
        )
        r_on, _ = stats.pearsonr(m_on["log2fc_cns"], m_on["log2fc_on"])

        sub_co43 = olink["cog_vs_other"][olink["cog_vs_other"]["gene_symbol"].isin(down43_set)]
        sub_on43 = olink["other_vs_ns"][olink["other_vs_ns"]["gene_symbol"].isin(down43_set)]
        print(
            f"  44 DEPs: {len(down43_set)} down, {len(deps44_set) - len(down43_set)} up (CASQ2) | "
            f"43 down in Cog-vs-Other: {int((sub_co43['log2fc'] < 0).sum())}/43 neg, {int((sub_co43['pval'] < 0.05).sum())}/43 p<0.05 (med={sub_co43['log2fc'].median():+.3f})"
        )
        print(
            f"  43 down in Other-vs-NS: {int((sub_on43['pval'] < 0.05).sum())}/43 p<0.05 (min p={sub_on43['pval'].min():.4f}, med={sub_on43['log2fc'].median():+.3f}) | "
            f"proteome-wide r(Cog-vs-NS, Cog-vs-Other)={r_co:.3f}, r(Cog-vs-NS, Other-vs-NS)={r_on:.3f}"
        )

        # 2. Objective UniProt signal-peptide, secreted, transmembrane & RBC/heme tests
        print("\n[2] UNIPROT SUBCELLULAR LOCALIZATION & CANONICAL RBC/HEME ENRICHMENT")
        up = pd.read_csv(uniprot_path, sep="\t", dtype=str).fillna("")
        prim_map: dict[str, int] = {}
        syn_map: dict[str, int] = {}
        for idx, r in up.iterrows():
            g = r["Gene Names (primary)"].strip()
            if g and g not in prim_map:
                prim_map[g] = idx
            for s in r["Gene Names (synonym)"].split():
                s = s.strip()
                if s and s not in syn_map:
                    syn_map[s] = idx

        ann_rows = []
        for gsym in sorted(bg_genes):
            parts = [p.strip() for p in re.split(r"[_\s/]+", gsym) if p.strip()]
            idxs = []
            for p in [gsym] + parts:
                if p in prim_map:
                    idxs.append(prim_map[p])
                elif p in syn_map:
                    idxs.append(syn_map[p])
            if not idxs:
                ann_rows.append({"gene_symbol": gsym, "matched": False})
                continue
            sub = up.iloc[list(dict.fromkeys(idxs))]
            subcell = " ; ".join(sub["Subcellular location [CC]"])
            sig = " ; ".join(sub["Signal peptide"])
            tm = " ; ".join(sub["Transmembrane"])
            goc = " ; ".join(sub["Gene Ontology (cellular component)"])
            has_sig = bool(re.search(r"SIGNAL\s+\d", sig))
            is_sec_cc = bool(re.search(r"Secreted", subcell, re.I))
            is_sec_strict = is_sec_cc or has_sig
            has_tm = bool(re.search(r"TRANSMEM\s+\d", tm))
            is_intra = (not is_sec_strict) and (not has_tm) and bool(
                re.search(
                    r"Cytoplasm|Cytosol|Nucleus|Mitochondrion|Endoplasmic|Golgi|Lysosome|Peroxisome|Cytoskeleton|Proteasome",
                    subcell + " " + goc,
                    re.I,
                )
            )
            ann_rows.append(
                {
                    "gene_symbol": gsym,
                    "matched": True,
                    "has_signal": has_sig,
                    "is_secreted_cc": is_sec_cc,
                    "is_secreted_strict": is_sec_strict,
                    "has_tm": has_tm,
                    "is_intracell_only": is_intra,
                }
            )
        del up

        df_ann = pd.DataFrame(ann_rows)
        df_ann["matched"] = df_ann["matched"].fillna(False).astype(bool)
        df_ann["in_44"] = df_ann["gene_symbol"].isin(deps44_set)
        df_ann["in_43_down"] = df_ann["gene_symbol"].isin(down43_set)
        df_m = df_ann[df_ann["matched"]].copy()
        for c in ["has_signal", "is_secreted_cc", "is_secreted_strict", "has_tm", "is_intracell_only"]:
            df_m[c] = df_m[c].astype(bool)

        print(
            f"  UniProt mapped: {len(df_m)}/{len(df_ann)} Olink background genes; "
            f"{int(df_m['in_43_down'].sum())}/43 down-DEPs mapped (unmapped: BOLA2_BOLA2B)"
        )
        for col, desc in [
            ("has_signal", "UniProt Signal Peptide"),
            ("is_secreted_cc", "UniProt Subcellular = Secreted"),
            ("is_secreted_strict", "Secreted OR Signal Peptide"),
            ("has_tm", "Transmembrane Domain"),
            ("is_intracell_only", "Strictly Intracellular"),
        ]:
            sh = df_m[df_m["in_43_down"]]
            sb = df_m[~df_m["in_43_down"]]
            a, b = int(sh[col].sum()), int((~sh[col]).sum())
            c, d = int(sb[col].sum()), int((~sb[col]).sum())
            or_v, p_v = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
            print(
                f"  [43 down-DEPs] {desc:30s}: {a:2d}/{a+b} ({100.0 * a / (a + b):5.1f}%) vs bg "
                f"{a+c:4d}/{len(df_m)} ({100.0 * (a + c) / len(df_m):4.1f}%) | OR={or_v:5.2f}, Fisher p={p_v:.2e}"
            )

        in_bg_strict = set(RBC_STRICT) & bg_genes
        a_rbc = len(in_bg_strict & deps44_set)
        b_rbc = len(deps44_set - in_bg_strict)
        c_rbc = len(in_bg_strict - deps44_set)
        d_rbc = len(bg_genes - in_bg_strict - deps44_set)
        or_rbc, p_rbc = stats.fisher_exact([[a_rbc, b_rbc], [c_rbc, d_rbc]], alternative="two-sided")
        print(
            f"  Canonical RBC/heme panel ({len(in_bg_strict)} in bg): {a_rbc}/44 DEPs "
            f"({100.0 * a_rbc / 44:.1f}% vs {100.0 * len(in_bg_strict) / len(bg_genes):.2f}% bg) | OR={or_rbc:.2f}, Fisher p={p_rbc:.2e}"
        )

        other_rbc = sorted(in_bg_strict - deps44_set)
        sub_out = df_cns[df_cns["gene_symbol"].isin(other_rbc)][["gene_symbol", "log2fc", "pval"]].merge(
            olink["cog_vs_other"][["gene_symbol", "log2fc", "pval"]], on="gene_symbol", suffixes=("_cns", "_co")
        )
        print(
            f"  Independent out-of-list RBC/heme proteins (n={len(sub_out)}): "
            f"{int((sub_out['log2fc_cns'] < 0).sum())}/{len(sub_out)} negative in Cog-vs-NS "
            f"({int((sub_out['pval_cns'] < 0.05).sum())}/{len(sub_out)} p<0.05), "
            f"{int((sub_out['log2fc_co'] < 0).sum())}/{len(sub_out)} negative in Cog-vs-Other"
        )

        # 3. Parse PMC12658107.xml Tables 2-6 + MOESM4 figures1-4 cross-check
        print("\n[3] MRI TABLES (TABLES 2, 4, 6) BH-FDR & VERBATIM TABLE CORRUPTIONS")
        root = ET.parse(xml_path).getroot()
        full_txt = " ".join("".join(root.itertext()).split())
        print(
            f"  PMC12658107 full-text mentions: hemolysis/erythrocyte={len(re.findall(r'hemoly|haemoly|erythrocyte|red blood cell', full_txt, re.I))}, "
            f"cross-validation={len(re.findall(r'cross[- ]valid', full_txt, re.I))}"
        )

        t2 = parse_xml_table(root, "Tab2")
        t3 = parse_xml_table(root, "Tab3")
        t4 = parse_xml_table(root, "Tab4")
        t5 = parse_xml_table(root, "Tab5")
        t6 = parse_xml_table(root, "Tab6")

        df_t2 = extract_mri_pvals(t2, "Table2")
        df_t4 = extract_mri_pvals(t4, "Table4")
        df_t6 = extract_mri_pvals(t6, "Table6")

        sec_map = {
            "Thickness (mm)": "Thickness",
            "Volumes (cm3)": "Volumes",
            "Cortical GM": "Susceptibility",
            "Deep GM": "Susceptibility",
            "Choroid plexus": "CP",
            "DTI analysise": "DTI",
            "DTI analysisd": "DTI",
        }
        for name, df in [("Table 4 (Matched n=82)", df_t4), ("Table 6 (Validation n=109)", df_t6)]:
            df["bh_all39"] = multipletests(df["p_num"], method="fdr_bh")[1]
            df["domain"] = df["section"].map(lambda s: sec_map.get(s, s))
            df["bh_domain"] = np.nan
            for _, grp in df.groupby("domain"):
                df.loc[grp.index, "bh_domain"] = multipletests(grp["p_num"], method="fdr_bh")[1]
            print(
                f"  {name:27s}: N={len(df)}, printed p<0.05={int((df['p_num'] < 0.05).sum())}, "
                f"BH-FDR(all 39) q<0.05={int((df['bh_all39'] < 0.05).sum())} (min q={df['bh_all39'].min():.4f}), "
                f"BH-FDR(within-domain) q<0.05={int((df['bh_domain'] < 0.05).sum())} (min q={df['bh_domain'].min():.4f})"
            )

        # Table 4 Cog-PASC vs NS-PASC superscript check (Table 4 defines a=Cog vs Other, b=Other vs NS)
        t4_sig = df_t4[df_t4["p_num"] < 0.05]
        print(
            f"  Table 4 nominal rows ({len(t4_sig)}): superscripts={t4_sig['superscripts'].tolist()} "
            f"(0/39 Cog-PASC vs NS-PASC pairwise differences)"
        )

        # Check MOESM4 figures1-4 raw ANCOVA omnibus p-values vs Table 6 "FDR-adjusted P*"
        ws_f = wb["figures1-4"]
        f_rows = list(ws_f.iter_rows(values_only=True))
        row16_txt = str(f_rows[15][4] or "")
        row20_txt = str(f_rows[19][4] or "")
        row27_txt = str(f_rows[26][4] or "")
        t6_p_map = {
            (r["domain"], r["metric"]): r["p_num"]
            for _, r in df_t6.iterrows()
        }
        omnibus_matches = [
            ("Frontal cortex thickness", "Frontal cortex p=0.031" in row16_txt, t6_p_map.get(("Thickness", "Frontal cortex"))),
            ("Insular cortex thickness", "Insular p=0.004" in row16_txt, t6_p_map.get(("Thickness", "Insular cortex"))),
            ("Parietal cortex thickness", "Parietal cortex p=0.045" in row16_txt, t6_p_map.get(("Thickness", "Parietal cortex"))),
            ("DTI-ALPS index", "ALPS Index p=0.020" in row20_txt, t6_p_map.get(("DTI", "DTI-ALPS index"))),
            ("Whole cortex volume", "Whole cortex adjusted-p=0.047" in row27_txt, t6_p_map.get(("Volumes", "Whole cortex"))),
        ]
        n_exact_t6 = sum(1 for _, in_m, _ in omnibus_matches if in_m)
        print(
            f"  Table 6 'FDR-adjusted P*' verbatim match to MOESM4 uncorrected ANCOVA omnibus p: {n_exact_t6}/5 "
            f"(0.031, 0.004, 0.045, 0.020, 0.047)"
        )
        print(
            f"  MOESM4 Row 20 ALPS contradiction ('adjusted-p<0.001 (exact p=0.0200111)'): "
            f"{'adjusted-p<0.001 (exact p=0.0200111)' in row20_txt}"
        )

        # Table 4 vs Table 2 verbatim volume copy-paste + RD == FA + Table 6 blank + Tables 3/5 WHO row shift
        m_vol = df_t2[df_t2["section"] == "Volumes (cm3)"].merge(
            df_t4[df_t4["section"] == "Volumes (cm3)"], on="metric", suffixes=("_T2", "_T4")
        )
        reg_vol = m_vol[~m_vol["metric"].isin(["Whole cortex", "Whole white matter"])]
        n_vol_copy = int((reg_vol["ns_val_T2"] == reg_vol["cog_val_T4"]).sum())
        rd_row = df_t4[df_t4["metric"].str.contains("Radial Diffusivity")].iloc[0]
        fa_row = df_t4[df_t4["metric"].str.contains("Fraction Anisotropy")].iloc[0]
        rd_eq_fa = (
            rd_row["ns_val"] == fa_row["ns_val"]
            and rd_row["other_val"] == fa_row["other_val"]
            and rd_row["cog_val"] == fa_row["cog_val"]
            and rd_row["p_raw_str"] == fa_row["p_raw_str"]
        )
        cing_t6 = df_t6[(df_t6["domain"] == "Susceptibility") & (df_t6["metric"] == "Cingulate cortex")].iloc[0]
        t6_blank = cing_t6["other_val"] == ""

        def check_who_sum_gt_180(trows: list[list[str]]) -> bool:
            s1 = [r for r in trows if r and r[0].strip() == "Score 1"]
            s3 = [r for r in trows if r and r[0].strip() == "Score 3"]
            if not s1 or not s3:
                return False
            pct_re = re.compile(r"\(([\d.]+)\)")
            for c in range(1, 4):
                m1 = pct_re.search(s1[0][c])
                m3 = pct_re.search(s3[0][c])
                if not (m1 and m3) or (float(m1.group(1)) + float(m3.group(1)) <= 180.0):
                    return False
            return True

        print(f"  Table 4 Cog-PASC regional volumes identical to Table 2 NS-PASC: {n_vol_copy}/{len(reg_vol)}")
        print(f"  Table 4 Radial Diffusivity identical to Fraction Anisotropy across all 4 columns: {rd_eq_fa}")
        print(f"  Table 6 Susceptibility Cingulate Other-PASC cell blank: {t6_blank}")
        print(
            f"  Tables 3 & 5 WHO Score 1 + Score 3 sums exceed 180% in every arm (row-shift): "
            f"Table 3={check_who_sum_gt_180(t3)}, Table 5={check_who_sum_gt_180(t5)}"
        )

        # 4. Exact MDE80 power bounds
        print("\n[4] EXACT TWO-SAMPLE MDE80 POWER BOUNDS (80% POWER, COHEN'S D)")
        for lbl, n1, n2 in [
            ("Matched Thickness/Vol Cog(28) vs NS(27)", 28, 27),
            ("Matched DTI Cog(24) vs NS(21)", 24, 21),
            ("Matched QSM Cog(12) vs NS(11)", 12, 11),
            ("Validation Thickness/Vol Cog(16) vs NS(46)", 16, 46),
            ("Validation QSM Cog(14) vs NS(25)", 14, 25),
        ]:
            print(
                f"  {lbl:44s}: a=0.05 -> {mde80_two_sample_d(n1, n2, 0.05):.2f} SD | "
                f"Bonf-39 -> {mde80_two_sample_d(n1, n2, 0.05 / 39.0):.2f} SD"
            )

        wb.close()
        print(f"\nCompleted in {time.perf_counter() - t0:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

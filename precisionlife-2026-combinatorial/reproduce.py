#!/usr/bin/env python3
"""
Standalone live-download audit of PrecisionLife / DecodeME 2026 Combinatorial
Genetics (Sardell et al., J Transl Med 2026, PMC13235158,
doi:10.1186/s12967-026-08167-1).

Downloads directly from 100% open-access primary public sources (~2-5 seconds):
  1. Springer Nature MOESM1_ESM.docx (Tables S6, S9, S10 + Supplementary Results)
  2. Springer Nature MOESM2_ESM.xlsx (Ext T1 7,555 SNPs / 2,311 genes, Ext T3
     259 candidate core genes, Ext T6 22 TLR3 phenotypes, Ext T10 GO definitions,
     Ext T11 functional groups, Ext T12 functional group results)
  3. NCBI RefSeq GRCh38.p14 primary-assembly feature table (autosomal protein-
     coding gene spans, n = 18,970)
  4. Gene Ontology Consortium goa_human.gaf.gz + go-basic.obo (official human GO
     annotations + ontology descendant propagation)

Verifies:
  - Monotonic genomic-span inflation across ME (2,311), Core (259), LCxME (102),
    and All of Us LCxME (76) gene lists + decile hit-rate ratio (~27x).
  - Residual gene-length bias INSIDE all three bins of PrecisionLife's 3-bin
    permutation (<=50 kb, 50-250 kb, >250 kb), invalidating the Table S10 control.
  - Complete collapse of 259-core-gene GO enrichments after continuous cubic
    log10(length) adjustment (tested BOTH on PrecisionLife's own Ext T10 GO
    definitions with ontology descendants AND on broad GOA categories).
  - Pure zero-biology length-weighted Poisson null predicting A1∩A2 and LC∩ME
    overlaps + median spans, juxtaposed against 15/22,411 (0.067%) A1∩A2
    signature reproducibility.
  - Null TLR3 subgroup phenotypes (0/22 raw p < 0.05 in Ext T6).
"""

from __future__ import annotations

import argparse
import gzip
import re
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm

MOESM1_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1186%2Fs12967-026-08167-1/MediaObjects/12967_2026_8167_MOESM1_ESM.docx"
)
MOESM2_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1186%2Fs12967-026-08167-1/MediaObjects/12967_2026_8167_MOESM2_ESM.xlsx"
)
NCBI_FT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/"
    "GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_feature_table.txt.gz"
)
GOA_GAF_URL = "https://current.geneontology.org/annotations/goa_human.gaf.gz"
GO_OBO_URL = "https://current.geneontology.org/ontology/go-basic.obo"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(url: str, dest: Path, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as r:
        r.raise_for_status()
        with open(dest, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 16):
                if chunk:
                    fh.write(chunk)
    return dest


def parse_docx(path: Path) -> tuple[list[list[list[str]]], str]:
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        root = ET.fromstring(zf.read("word/document.xml"))
    tables = []
    for tbl in root.findall(".//w:tbl", ns):
        trows = []
        for tr in tbl.findall("./w:tr", ns):
            cells = []
            for tc in tr.findall("./w:tc", ns):
                txt = "".join(t.text or "" for t in tc.findall(".//w:t", ns)).strip()
                cells.append(re.sub(r"\s+", " ", txt))
            trows.append(cells)
        tables.append(trows)
    full_txt = re.sub(r"\s+", " ", "".join(t.text or "" for t in root.findall(".//w:t", ns)))
    return tables, full_txt


def load_ncbi_autosomal_protein_coding(ft_path: Path) -> pd.DataFrame:
    valid_chr = {str(k) for k in range(1, 23)}
    rows = []
    with gzip.open(ft_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().lstrip("#").strip().split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        i_feat, i_cls, i_unit = idx["feature"], idx["class"], idx["assembly_unit"]
        i_chr, i_start, i_end, i_sym = idx["chromosome"], idx["start"], idx["end"], idx["symbol"]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[i_feat] != "gene" or parts[i_cls] != "protein_coding":
                continue
            if parts[i_unit] != "Primary Assembly":
                continue
            chrom = parts[i_chr]
            if chrom not in valid_chr:
                continue
            sym = parts[i_sym].strip()
            if not sym:
                continue
            start, end = int(parts[i_start]), int(parts[i_end])
            rows.append((sym, int(chrom), abs(end - start) + 1))
    pc = pd.DataFrame(rows, columns=["Symbol", "chr", "span_bp"])
    pc = pc.sort_values("span_bp", ascending=False).drop_duplicates("Symbol").reset_index(drop=True)
    pc["log10_len"] = np.log10(pc["span_bp"].astype(float))
    return pc


def load_go_ontology_and_gaf(obo_path: Path, gaf_path: Path):
    go_name: dict[str, str] = {}
    children: dict[str, set[str]] = {}
    cur = None
    with open(obo_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s == "[Term]":
                cur = None
            elif s.startswith("id: GO:"):
                cur = s[4:]
            elif cur and s.startswith("name: "):
                go_name[cur] = s[6:]
            elif cur and s.startswith("is_a: GO:"):
                parent = s[6:].split()[0]
                children.setdefault(parent, set()).add(cur)
            elif cur and s.startswith("relationship: part_of GO:"):
                parent = s.split()[2]
                children.setdefault(parent, set()).add(cur)

    gene_go: dict[str, set[str]] = {}
    with gzip.open(gaf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or "NOT" in parts[3].split("|"):
                continue
            sym = parts[2].strip()
            gid = parts[4].strip()
            if sym and gid.startswith("GO:"):
                gene_go.setdefault(sym, set()).add(gid)
    return go_name, children, gene_go


def get_descendants(seeds: set[str], children: dict[str, set[str]]) -> set[str]:
    res = set(seeds)
    stack = list(seeds)
    while stack:
        x = stack.pop()
        for ch in children.get(x, ()):
            if ch not in res:
                res.add(ch)
                stack.append(ch)
    return res


def find_poisson_lambda(lengths: np.ndarray, target_n: float) -> float:
    lo, hi = 0.0, 1e-3
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if float(np.sum(1.0 - np.exp(-mid * lengths))) < target_n:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def weighted_median(vals: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(vals)
    cw = np.cumsum(weights[order]) / np.sum(weights)
    return float(vals[order][np.searchsorted(cw, 0.5)])


def cubic_length_logit(df: pd.DataFrame, target_col: str, feature_col: str) -> tuple[float, float, float, float, int]:
    a = int(((df[target_col] == 1) & (df[feature_col] == 1)).sum())
    b = int(((df[target_col] == 1) & (df[feature_col] == 0)).sum())
    c = int(((df[target_col] == 0) & (df[feature_col] == 1)).sum())
    d = int(((df[target_col] == 0) & (df[feature_col] == 0)).sum())
    or_raw, p_raw = stats.fisher_exact([[a, b], [c, d]])
    X = sm.add_constant(
        pd.DataFrame(
            {
                "feat": df[feature_col].astype(float),
                "L1": df["log10_len"],
                "L2": df["log10_len"] ** 2,
                "L3": df["log10_len"] ** 3,
            }
        )
    )
    fit = sm.Logit(df[target_col].astype(float), X).fit(disp=False)
    return float(or_raw), float(p_raw), float(np.exp(fit.params["feat"])), float(fit.pvalues["feat"]), a


def main() -> None:
    parser = argparse.ArgumentParser(description="Live public raw-data audit of PrecisionLife / DecodeME 2026 (PMC13235158).")
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_precisionlife_2026",
        help="Directory to cache downloaded public files.",
    )
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    print("Fetching public primary files (Springer MOESM1/MOESM2, NCBI GRCh38.p14, GOA human GAF, GO OBO)...")
    moesm1_p = fetch_cached(MOESM1_URL, cache_dir / "12967_2026_8167_MOESM1_ESM.docx")
    moesm2_p = fetch_cached(MOESM2_URL, cache_dir / "12967_2026_8167_MOESM2_ESM.xlsx")
    ft_p = fetch_cached(NCBI_FT_URL, cache_dir / "GRCh38.p14_feature_table.txt.gz")
    gaf_p = fetch_cached(GOA_GAF_URL, cache_dir / "goa_human.gaf.gz")
    obo_p = fetch_cached(GO_OBO_URL, cache_dir / "go-basic.obo")

    pc = load_ncbi_autosomal_protein_coding(ft_p)
    docx_tables, docx_txt = parse_docx(moesm1_p)
    wb = openpyxl.load_workbook(moesm2_p, data_only=True)

    # Parse Ext T1 (7,555 SNPs / 2,311 ME genes) & Ext T3 (259 core genes)
    me_genes: set[str] = set()
    n_snps = 0
    for i, r in enumerate(wb["Ext T1 - ME SNPs and Genes"].iter_rows(values_only=True)):
        if i >= 3 and r[0]:
            n_snps += 1
            if r[4]:
                for g in re.split(r"[,;\s]+", str(r[4]).strip()):
                    if g:
                        me_genes.add(g)
    core_genes = {
        str(r[0]).strip()
        for i, r in enumerate(wb["Ext T3 - Candidate core genes"].iter_rows(values_only=True))
        if i >= 3 and r[0]
    }

    # Parse Table S6 (A1 vs A2 counts), Table S9 (102 LCxME / 76 AoU), Table S10 (3-bin perm) from MOESM1_ESM.docx
    t_s6 = next(t for t in docx_tables if t and any("Analysis 1" in c for r in t for c in r))
    t_s9 = next(t for t in docx_tables if t and len(t) > 90 and "Gene" in t[0][0])
    t_s10 = next(t for t in docx_tables if t and any("Gene length bins" in c for c in t[0]))

    lc_all = {r[0].strip() for r in t_s9[1:] if r and r[0].strip()}
    lc_aou = {r[0].strip() for r in t_s9[1:] if len(r) >= 3 and r[2].strip().lower() == "yes"}

    def parse_sig_snp(cell: str) -> tuple[int, int]:
        m = re.search(r"([\d,]+)\s*\(\s*([\d,]+)\s*\)", cell)
        return int(m.group(1).replace(",", "")), int(m.group(2).replace(",", ""))

    a1_sig, a1_snp_t6 = parse_sig_snp(t_s6[1][3])
    a1_genes = int(t_s6[1][4].replace(",", ""))
    a2_sig, a2_snp_t6 = parse_sig_snp(t_s6[2][3])
    a2_genes = int(t_s6[2][4].replace(",", ""))
    comb_sig, comb_snp = parse_sig_snp(t_s6[3][3])
    comb_genes = int(t_s6[3][4].replace(",", ""))
    shared_sig = a1_sig + a2_sig - comb_sig
    shared_genes = a1_genes + a2_genes - comb_genes
    m_snp_ov = re.search(r"shared\s+(\d+)\s+SNPs", docx_txt, re.I)
    shared_snps_txt = int(m_snp_ov.group(1)) if m_snp_ov else None

    pc["in_me"] = pc["Symbol"].isin(me_genes).astype(int)
    pc["in_core"] = pc["Symbol"].isin(core_genes).astype(int)
    pc["in_lc"] = pc["Symbol"].isin(lc_all).astype(int)
    pc["in_aou"] = pc["Symbol"].isin(lc_aou).astype(int)

    print("\n" + "=" * 86)
    print("1. MONOTONIC GENOMIC-SPAN INFLATION (NCBI RefSeq GRCh38.p14 Primary Assembly)")
    print("=" * 86)
    print(
        f"Parsed live from supplements: {n_snps:,} SNPs, {len(me_genes):,} ME genes, "
        f"{len(core_genes)} core genes, {len(lc_all)} LCxME genes ({len(lc_aou)} All of Us)."
    )
    med_all = pc["span_bp"].median() / 1e3
    for lbl, mask in [
        ("Autosomal protein-coding (all)", np.ones(len(pc), dtype=bool)),
        ("Non-ME genes", pc["in_me"] == 0),
        ("PrecisionLife ME (2,311)", pc["in_me"] == 1),
        ("PrecisionLife Core (259)", pc["in_core"] == 1),
        ("LC x ME overlap (102)", pc["in_lc"] == 1),
        ("All of Us LC x ME (76)", pc["in_aou"] == 1),
    ]:
        s = pc.loc[mask, "span_bp"] / 1e3
        p_str = ""
        if lbl not in ("Autosomal protein-coding (all)", "Non-ME genes"):
            pv = stats.mannwhitneyu(pc.loc[mask, "span_bp"], pc.loc[~mask, "span_bp"]).pvalue
            p_str = f" | {s.median() / med_all:5.2f}x genome med | MWU p={pv:.2e}"
        print(
            f"  {lbl:30s} n={len(s):5d} | med={s.median():6.1f} kb | mean={s.mean():6.1f} kb | "
            f">250kb={(s > 250).mean() * 100:5.1f}% | >500kb={(s > 500).mean() * 100:5.1f}%{p_str}"
        )

    pc["decile"] = pd.qcut(pc["span_bp"], 10, labels=False)
    print("\nME / Core / LCxME hit rate by genomic-length decile:")
    dec_rates = []
    for d in range(10):
        sub = pc[pc["decile"] == d]
        r_me = sub["in_me"].mean() * 100
        dec_rates.append(r_me)
        print(
            f"  Decile {d + 1:2d} [{sub['span_bp'].min() / 1e3:6.1f}–{sub['span_bp'].max() / 1e3:7.1f} kb]: "
            f"ME={r_me:5.2f}% | Core={sub['in_core'].mean() * 100:4.2f}% | LCxME={sub['in_lc'].mean() * 100:4.2f}%"
        )
    print(f"  Decile 10 / Decile 1 ME hit-rate ratio: {dec_rates[-1] / dec_rates[0]:.2f}x")

    print("\n" + "=" * 86)
    print("2. AUDIT OF PRECISIONLIFE'S 3-BIN LENGTH PERMUTATION (TABLE S10)")
    print("=" * 86)
    print("Published Table S10 bins (parsed from MOESM1_ESM.docx):")
    for row in t_s10[1:]:
        print("  ", " | ".join(row))
    print("\nResidual genomic-length bias INSIDE each of PrecisionLife's 3 permutation bins:")
    for blbl, bmask in [
        ("<= 50 kb", pc["span_bp"] <= 50_000),
        ("50–250 kb", (pc["span_bp"] > 50_000) & (pc["span_bp"] <= 250_000)),
        ("> 250 kb", pc["span_bp"] > 250_000),
    ]:
        sub = pc[bmask]
        p_me = stats.mannwhitneyu(sub.loc[sub["in_me"] == 1, "span_bp"], sub.loc[sub["in_me"] == 0, "span_bp"]).pvalue
        p_lc = stats.mannwhitneyu(sub.loc[sub["in_lc"] == 1, "span_bp"], sub.loc[sub["in_lc"] == 0, "span_bp"]).pvalue
        print(
            f"  Bin {blbl:10s} (n={len(sub):5d}): non-ME med={sub.loc[sub['in_me'] == 0, 'span_bp'].median() / 1e3:5.1f} kb "
            f"vs ME med={sub.loc[sub['in_me'] == 1, 'span_bp'].median() / 1e3:5.1f} kb (p={p_me:.2e}) "
            f"| LCxME med={sub.loc[sub['in_lc'] == 1, 'span_bp'].median() / 1e3:5.1f} kb (p={p_lc:.2e})"
        )

    print("\n" + "=" * 86)
    print("3. A1 vs A2 REPRODUCIBILITY & PURE ZERO-BIOLOGY POISSON LENGTH NULL")
    print("=" * 86)
    print(
        f"Table S6 parsed: A1={a1_sig:,} sigs ({a1_genes:,} genes), A2={a2_sig:,} sigs ({a2_genes:,} genes), "
        f"Combined={comb_sig:,} sigs ({comb_snp:,} SNPs, {comb_genes:,} genes)"
    )
    print(
        f"  Identical signature overlap: {shared_sig}/{comb_sig:,} ({shared_sig / comb_sig * 100:.3f}%)"
    )
    print(
        f"  SNP overlap: {shared_snps_txt}/{comb_snp:,} ({shared_snps_txt / comb_snp * 100:.2f}%) per Supp Results text "
        f"(note internal Table S6 discrepancy: A1 SNPs listed as {a1_snp_t6:,} vs 2,748 in Supp Results text)"
    )
    print(f"  Gene overlap: {shared_genes}/{comb_genes:,} ({shared_genes / comb_genes * 100:.2f}%)")

    L = pc["span_bp"].to_numpy(dtype=float)
    p1 = 1.0 - np.exp(-find_poisson_lambda(L, a1_genes) * L)
    p2 = 1.0 - np.exp(-find_poisson_lambda(L, a2_genes) * L)
    p_union = 1.0 - (1.0 - p1) * (1.0 - p2)
    p_lc = 1.0 - np.exp(-find_poisson_lambda(L, 235) * L)

    exp_a12_unif = a1_genes * a2_genes / len(L)
    exp_a12_len = float(np.sum(p1 * p2))
    exp_lc_unif = comb_genes * 235 / len(L)
    exp_lc_len = float(np.sum(p_union * p_lc))
    pred_med_me = weighted_median(L, p_union) / 1e3
    pred_med_lc = weighted_median(L, p_union * p_lc) / 1e3
    print(
        f"  A1({a1_genes}) ∩ A2({a2_genes}): uniform null={exp_a12_unif:.1f} -> "
        f"length-Poisson null={exp_a12_len:.1f} vs {shared_genes} observed ({shared_genes / exp_a12_len:.2f}x)"
    )
    print(
        f"  LC(235) ∩ ME({comb_genes}): uniform null={exp_lc_unif:.1f} -> "
        f"length-Poisson null={exp_lc_len:.1f} vs {len(lc_all)} observed ({len(lc_all) / exp_lc_len:.2f}x)"
    )
    print(
        f"  Poisson-predicted median spans: ME={pred_med_me:.1f} kb (obs {pc.loc[pc['in_me'] == 1, 'span_bp'].median() / 1e3:.1f} kb), "
        f"LC∩ME={pred_med_lc:.1f} kb (obs {pc.loc[pc['in_lc'] == 1, 'span_bp'].median() / 1e3:.1f} kb)"
    )

    print("\n" + "=" * 86)
    print("4. 259 CORE GENES: GO ENRICHMENT COLLAPSE UNDER CUBIC log10(LENGTH) ADJUSTMENT")
    print("=" * 86)
    go_name, children, gene_go = load_go_ontology_and_gaf(obo_p, gaf_p)
    n_core_mapped = int(pc["in_core"].sum())

    # (A) PrecisionLife's OWN Ext T10 GO definitions (+ go-basic.obo descendants)
    fg_seeds: dict[str, set[str]] = {}
    for i, r in enumerate(wb["Ext T10-FunctionalGroup Defn. "].iter_rows(values_only=True)):
        if i >= 3 and r[1] and r[3]:
            fg_seeds.setdefault(str(r[3]).strip(), set()).add(str(r[1]).strip())

    print("A) PrecisionLife's OWN Ext T10 Functional Groups (GO seeds + ontology descendants):")
    for fg in [
        "Neurological processes",
        "Energy metabolism",
        "Inflammation & autoimmunity",
        "Mitochondrial dysfunction",
        "Innate immunity",
    ]:
        desc = get_descendants(fg_seeds[fg], children)
        pc["_has"] = pc["Symbol"].map(lambda g: int(bool(gene_go.get(g, set()) & desc)))
        or_raw, p_raw, or_adj, p_adj, n_hit = cubic_length_logit(pc, "in_core", "_has")
        bg_med = pc.loc[pc["_has"] == 1, "span_bp"].median() / 1e3
        print(
            f"  {fg:28s} | bg_med={bg_med:5.1f}kb | {n_hit:3d}/{n_core_mapped} | "
            f"RAW OR={or_raw:.2f} (p={p_raw:.2e}) ==> LEN-ADJ OR={or_adj:.2f} (p={p_adj:.4f})"
        )

    # (B) Broad official GOA human categories
    gene_go_txt = {g: " ".join(go_name.get(t, "") for t in ts) for g, ts in gene_go.items()}
    pc["go_txt"] = pc["Symbol"].map(gene_go_txt).fillna("")
    print("\nB) Broad Official GOA Human Categories (259 Core Genes):")
    broad_terms = {
        "Neurological / synapse / axon / neuron": r"nervous system|synap|axon|neuron|neurogenesis|dendrit",
        "Cell adhesion / cadherin": r"cell adhesion|cadherin",
        "Calcium / ion channel": r"calcium|ion channel|voltage-gated|potassium channel|cation channel",
        "Immune / inflammatory": r"immune response|inflammatory response|cytokine|interleukin|innate immune",
        "Mitochondria / OXPHOS / glycolysis": r"mitochondri|oxidative phosphorylation|tricarboxylic|glycoly",
    }
    for tname, pat in broad_terms.items():
        pc["_has"] = pc["go_txt"].str.contains(pat, case=False, regex=True).astype(int)
        or_raw, p_raw, or_adj, p_adj, n_hit = cubic_length_logit(pc, "in_core", "_has")
        print(
            f"  {tname:38s} | {n_hit:3d}/{n_core_mapped} | "
            f"RAW OR={or_raw:.2f} (p={p_raw:.2e}) ==> LEN-ADJ OR={or_adj:.2f} (p={p_adj:.4f})"
        )

    # (C) Paper's own Ext T12 table & Ext T11 median spans
    print("\nC) Paper's own Ext T12 Hypergeometric Results vs Ext T11 Core-Gene Median Spans:")
    fg_t11: dict[str, set[str]] = {}
    for i, r in enumerate(wb["Ext T11 FunctionalGroups"].iter_rows(values_only=True)):
        if i >= 3 and r[0] and r[1]:
            fg_t11.setdefault(str(r[1]).strip(), set()).add(str(r[0]).strip())
    for i, r in enumerate(wb["Ext T12 FunctionalGroup Results"].iter_rows(values_only=True)):
        if i >= 3 and r[0]:
            fg = str(r[0]).strip()
            med_t11 = pc.loc[pc["Symbol"].isin(fg_t11.get(fg, set())), "span_bp"].median() / 1e3
            print(
                f"  {fg:28s} | Core={r[1]:12s} | FE={r[3]:.2f} | raw p={r[4]:.3f} | "
                f"padj={r[5]:.3f} | Ext T11 med span={med_t11:5.1f} kb"
            )

    print("\n" + "=" * 86)
    print("5. NULL CLINICAL SUBTYPING CHECK (EXT T6 TLR3 SUBGROUP)")
    print("=" * 86)
    t6_rows = [
        r for i, r in enumerate(wb["Ext T6 - TLR3 Subgroup analysis"].iter_rows(values_only=True))
        if i >= 3 and r[0]
    ]
    raw_ps = [float(r[9]) for r in t6_rows if len(r) > 9 and r[9] is not None]
    bonf_ps = [float(r[10]) for r in t6_rows if len(r) > 10 and r[10] is not None]
    print(
        f"Ext T6 TLR3 phenotypes tested: n={len(raw_ps)} | "
        f"raw p < 0.05: {sum(p < 0.05 for p in raw_ps)}/{len(raw_ps)} (min raw p={min(raw_ps):.4f}) | "
        f"min Bonferroni p={min(bonf_ps):.4f}"
    )


if __name__ == "__main__":
    main()

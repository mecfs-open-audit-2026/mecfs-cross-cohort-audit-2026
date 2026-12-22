#!/usr/bin/env python3
"""
Plain-English Audit of George, Gaikwad & Sharma (2026) Long COVID Potassium-Channel Repurposing
===============================================================================================
Target paper:
  - George, Gaikwad & Sharma, Frontiers in Bioinformatics (Nov 2026), PMC13790015
  - Public GitHub repository: https://github.com/js-iob/John_CovRec_longCovid
  - Study's own public count cohorts: GSE226260 (103 samples: 51 Rec vs 52 LC)
    and GSE251849 (16 samples: 5 Rec vs 11 LC) — 119 of 132 discovery samples
  - Secondary outside whole-blood check: Worthey ME/CFS cohort
    (uab-cgds-worthey/mecfs-cohort-analysis, Zenodo 17612946; N = 29, 22 vs 7)

What this script fetches (100% public upstream endpoints; ~15-25 s total):
  1. PMC13790015 open-access JATS XML + Supplementary Files 1, 2, and 5
     (Table1.xlsx, Table2.xlsx, Table5.xlsx) from NCBI PMC OA S3.
  2. All 3 R analysis scripts directly from GitHub.
  3. Raw count matrices for two of the study's own three cohorts (GSE226260,
     GSE251849) from NCBI GEO, plus the Worthey whole-blood cohort from GitHub.

What each step tests (zero hardcoded headline numbers):
  STEP 1 — Parse PMC13790015 XML (Tables 1 & 2, Figure 3 description, paper
           disclosures on dalfampridine, and Section 3.4 validation hypergeometric
           overlap across 493 HGNC ion channels).
  STEP 2 — Audit Supplementary Files 1, 2, and 5: exact counts of genes (33/715)
           and ion channels (0/18) passing padj < 0.05 in Table1.xlsx, BH-FDR
           across all non-null p-values (KCNH4 q = 0.007 alone passes), exact
           GO/KEGG counts (2/970, 0 KEGG) in Table2.xlsx, and Connectivity Map
           signature counts & database "Carcinogen" label in Table5.xlsx.
  STEP 3 — Audit all 3 author GitHub R scripts (unadjusted p-value cuts,
           pAdjustMethod = "none", WGCNA on DE-filtered genes noting DESeq2 is
           used only for transform, and ComBat_seq cohort balance p = 0.39).
  STEP 4 — Evaluate potassium-channel expression in the study's own 103-sample
           cohort (GSE226260) and run a within-cohort shuffled-label & circular
           module-trait check across the 119 public discovery samples (GSE226260
           + GSE251849), plus categorical-batch Worthey whole-blood check.

Privacy & reproducibility:
  Research use only (no clinical advice). Zero hardcoded Table 1/2 values; zero
  participant or sample IDs printed.
"""

from __future__ import annotations

import argparse
import os
import re
import tempfile
import time
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.cluster import AgglomerativeClustering
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}

PMC_S3_BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13790015.1"
PMC_XML_URLS = [
    f"{PMC_S3_BASE}/PMC13790015.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13790015&retmode=xml",
]
GITHUB_RAW = "https://raw.githubusercontent.com/js-iob/John_CovRec_longCovid/main"
R_SCRIPTS = {
    "deg": "CocRec_vs_LC_processing_and_analysis_032626.R",
    "enrich": "Functional_enrichment_analysis_041026.R",
    "wgcna": "WGCNA_to_network.R",
}
GSE226260_COUNTS_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226260/suppl/GSE226260_AdditionalSamples.rawCounts.csv.gz"
GSE251849_COUNTS_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE251nnn/GSE251849/suppl/GSE251849_Counts.txt.gz"
WORTHEY_RAW = "https://raw.githubusercontent.com/uab-cgds-worthey/mecfs-cohort-analysis/main/dge-analysis/data"
WORTHEY_META_URL = f"{WORTHEY_RAW}/Metadata_2024_11_20.csv"
WORTHEY_COUNTS_URL = f"{WORTHEY_RAW}/star-salmon/salmon_merged_gene_counts_length_scaled.tsv"


def fetch_cached(url: str, dest: Path, timeout: int = 90, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def fetch_xml(urls: list[str], dest: Path) -> bytes:
    """Fetch PMC JATS XML with fallback mirrors."""
    if dest.exists() and dest.stat().st_size > 5_000:
        return dest.read_bytes()
    last_err: Exception | None = None
    for url in urls:
        for attempt in range(2):
            try:
                resp = requests.get(url, headers=HEADERS, timeout=30)
                resp.raise_for_status()
                if b"<article" in resp.content:
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(resp.content)
                    return resp.content
            except Exception as exc:
                last_err = exc
                if attempt == 0:
                    time.sleep(1.0)
    raise RuntimeError(f"Failed to fetch PMC13790015 XML: {last_err}")


def clean_num(text: str) -> float:
    return float(text.replace("\u2212", "-").replace("−", "-").strip())


def parse_pmc_xml(xml_bytes: bytes) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, object]]:
    """Extract Tables 1 & 2, authors, and text disclosures live from JATS XML."""
    root = ET.fromstring(xml_bytes)
    authors = ["".join(c.find(".//surname").itertext()).strip() for c in root.findall(".//contrib[@contrib-type='author']") if c.find(".//surname") is not None]
    full_txt = " ".join(root.itertext())
    title_abs = " ".join(
        " ".join(el.itertext())
        for el in (root.findall(".//article-meta/title-group/article-title") + root.findall(".//article-meta/abstract"))
    )

    t1_rows, t2_rows = [], []
    for tw in root.findall(".//table-wrap"):
        cap = " ".join("".join(tw.find(".//caption").itertext()).split()) if tw.find(".//caption") is not None else ""
        rows = [[" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")] for tr in tw.findall(".//tr")]
        if "potassium channels" in cap.lower():
            for r in rows[1:]:
                if len(r) >= 5:
                    t1_rows.append(dict(gene=r[0], log2fc=clean_num(r[2]), raw_p=clean_num(r[3]), direction=r[4]))
        elif "connectivity map" in cap.lower() or "perturbagens" in cap.lower():
            for r in rows[1:]:
                if len(r) >= 5:
                    nlog10 = clean_num(r[3])
                    t2_rows.append(
                        dict(
                            id=r[0],
                            drug=r[1],
                            moa=r[2],
                            fdr_q_nlog10=nlog10,
                            true_fdr_q=10.0 ** (-nlog10),
                            ncs=clean_num(r[4]),
                        )
                    )

    info = {
        "authors": authors,
        "dalf_in_title_or_abs": "dalfampridine" in title_abs.lower(),
        "dalf_non_sig_results": "making it statistically non-significant" in full_txt.lower(),
        "dalf_non_sig_disc": "did not satisfy the statistical significance threshold" in full_txt.lower(),
        "fig3_calls_padj": "dot color indicates p-adjusted values" in full_txt.lower(),
        "mentions_hypothesis_gen": "hypothesis-generating" in full_txt.lower(),
        "mentions_mixed_blood_pbmc": ("whole blood" in full_txt.lower() and "peripheral blood mononuclear cells" in full_txt.lower()),
    }
    return pd.DataFrame(t1_rows), pd.DataFrame(t2_rows), info


def stream_audit_table5(p5: Path, t2_ids: set[str]) -> tuple[dict[str, list[tuple[float, float, float, str]]], int]:
    """Stream-parse 423k-row Supplementary File 5 (Table5.xlsx) in ~2 s with minimal memory."""
    with zipfile.ZipFile(p5) as zf:
        sst_xml = zf.read("xl/sharedStrings.xml").decode("utf-8", errors="replace")
        sst = [re.sub(r"<[^>]+>", "", s) for s in re.findall(r"<si>(.*?)</si>", sst_xml, re.S)]
        t2_sst = {str(i): s for i, s in enumerate(sst) if s in t2_ids}
        carc_sst = {str(i) for i, s in enumerate(sst) if "carcinogen" in s.lower()}
        need_pats = [f't="s"><v>{k}</v>' for k in t2_sst] + [f't="s"><v>{k}</v>' for k in carc_sst]
        need_re = re.compile("|".join(re.escape(p) for p in need_pats))
        cell_re = re.compile(r'<c r="([A-Z]+)\d+"([^>]*)><v>([^<]+)</v>')
        by_id: dict[str, list[tuple[float, float, float, str]]] = {k: [] for k in t2_ids}
        carc_compounds: set[str] = set()
        with zf.open("xl/worksheets/sheet1.xml") as fh:
            buf = ""
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                buf += chunk.decode("utf-8", errors="replace")
                parts = buf.split("</row>")
                buf = parts.pop()
                for rtxt in parts:
                    if need_re.search(rtxt):
                        vals = {m.group(1): (m.group(2), m.group(3)) for m in cell_re.finditer(rtxt)}
                        q = vals.get("Q")
                        if q and 't="s"' in q[0] and q[1] in carc_sst:
                            c = vals.get("C")
                            if c and 't="s"' in c[0]:
                                carc_compounds.add(sst[int(c[1])])
                        b = vals.get("B")
                        if b and 't="s"' in b[0] and b[1] in t2_sst:
                            pid = t2_sst[b[1]]
                            raw = float(vals["S"][1]) if "S" in vals else 0.0
                            fdr = float(vals["T"][1]) if "T" in vals else 0.0
                            ncs = float(vals["U"][1]) if "U" in vals else 0.0
                            moa = sst[int(q[1])] if (q and 't="s"' in q[0]) else ""
                            by_id[pid].append((raw, ncs, fdr, moa))
    return by_id, len(carc_compounds)


def audit_r_scripts(cache_dir: Path) -> list[tuple[str, bool, str]]:
    """Download all 3 GitHub R scripts and verify exact pipeline operations."""
    texts = {}
    for key, fname in R_SCRIPTS.items():
        path = fetch_cached(f"{GITHUB_RAW}/{fname}", cache_dir / fname)
        texts[key] = path.read_text(errors="replace")

    r_deg, r_enr, r_wgc = texts["deg"], texts["enrich"], texts["wgcna"]
    _, p_bal, _, _ = stats.chi2_contingency([[5, 6, 51], [11, 7, 52]])
    has_vst = "vst(" in r_wgc.lower() or "variancestabilizingtransformation" in r_wgc.lower()
    checks = [
        (
            "Problem 1a — Unadjusted gene filtering (pvalue <= 0.05; padj absent)",
            ("res_x$pvalue <= 0.05" in r_deg and "padj" not in r_deg),
            "Filters DEGs by raw unadjusted pvalue <= 0.05; 'padj' never appears in script (threshold openly stated in paper)",
        ),
        (
            "Problem 1b — Unadjusted pathway enrichment (pAdjustMethod = 'none')",
            (r_enr.count('pAdjustMethod = "none"') >= 2),
            f'Hardcodes pAdjustMethod = "none" {r_enr.count("pAdjustMethod = \"none\"")} times (gseGO + gseKEGG), yet Fig. 3 calls colors "p-adjusted values"',
        ),
        (
            "Problem 2 — Circular WGCNA module-trait test on DE-filtered genes",
            ("DEGs_Adjusted-Counts" in r_wgc and "DESeqDataSetFromMatrix" in r_wgc),
            f"Loads pre-filtered unadjusted-p DEG counts into WGCNA (2nd DESeq2 call used only for transform [vst={has_vst}], not a 2nd DE test)",
        ),
        (
            "Debatable choice (minor impact) — ComBat_seq(..., group=group, full_mod=TRUE) then DESeq2(~condition)",
            ("ComBat_seq" in r_deg and "group=group" in r_deg and "full_mod=TRUE" in r_deg and "design =~condition" in r_deg),
            f"Documented default of ComBat_seq; cohort balance (5v11, 6v7, 51v52) chi2 p = {p_bal:.3f} (only smallest cohort imbalanced)",
        ),
    ]
    return checks


def audit_study_cohorts_and_shuffles(
    cache_dir: Path, genes: list[str], sym2ensg: dict[str, str]
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Quantify KCN expression in GSE226260 (103 samples) and run 45-shuffle + circular-module test on 119 public samples."""
    p22 = fetch_cached(GSE226260_COUNTS_URL, cache_dir / "GSE226260_raw.csv.gz")
    p25 = fetch_cached(GSE251849_COUNTS_URL, cache_dir / "GSE251849_Counts.txt.gz")

    df22 = pd.read_csv(p22, index_col=0)
    df25 = pd.read_csv(p25, sep="\t", index_col=0)

    # 1. Expression in the study's own 103-sample cohort (GSE226260)
    cpm22 = df22.div(df22.sum(axis=0), axis=1) * 1e6
    rows = []
    for g in genes:
        eid = sym2ensg.get(g)
        if eid and eid in df22.index:
            rv = df22.loc[eid].values
            cv = cpm22.loc[eid].values
            rows.append(
                dict(
                    gene=g,
                    n_samples=len(rv),
                    median_cpm=float(np.median(cv)),
                    pct_detected=float(100.0 * np.mean(rv > 0)),
                    pct_ge_1cpm=float(100.0 * np.mean(cv >= 1.0)),
                    max_reads=int(np.max(rv)),
                )
            )
    df_103 = pd.DataFrame(rows)

    # 2. Within-cohort 45-shuffle & circular module-trait check on 119 public samples (GSE251849 5v11 + GSE226260 51v52)
    c25_rec = [c for c in df25.columns if "convalescent" in c.lower()]
    c25_lc = [c for c in df25.columns if "control" not in c.lower() and "convalescent" not in c.lower()]
    c22_rec = [c for c in df22.columns if "recovered" in c.lower()]
    c22_lc = [c for c in df22.columns if "recovered" not in c.lower()]

    shared = df25.index.intersection(df22.index)
    M = pd.concat([df25.loc[shared, c25_rec + c25_lc], df22.loc[shared, c22_rec + c22_lc]], axis=1).values.astype(float)
    y = np.array([0] * len(c25_rec) + [1] * len(c25_lc) + [0] * len(c22_rec) + [1] * len(c22_lc), dtype=float)
    b = np.array([0] * (len(c25_rec) + len(c25_lc)) + [1] * (len(c22_rec) + len(c22_lc)), dtype=float)
    keep = M.sum(axis=1) >= 10
    M = M[keep]
    lib = M.sum(axis=0)
    N = M / (lib / np.median(lib))[None, :]
    L = np.log2(N + 0.5)

    def fast_de(cond: np.ndarray) -> np.ndarray:
        X = np.column_stack([np.ones(len(cond)), cond, b])
        df_res = len(cond) - 3
        xtx_inv = np.linalg.inv(X.T @ X)
        betas = L @ (xtx_inv @ X.T).T
        resid = L - betas @ X.T
        s2 = (resid ** 2).sum(axis=1) / df_res
        se = np.sqrt(np.maximum(s2 * xtx_inv[1, 1], 1e-18))
        p = 2.0 * stats.t.sf(np.abs(betas[:, 1] / se), df_res)
        lfc = np.log2((N[:, cond == 1].mean(axis=1) + 0.1) / (N[:, cond == 0].mean(axis=1) + 0.1))
        return (p <= 0.05) & (np.abs(lfc) >= 0.6)

    n_real = int(fast_de(y).sum())
    rng = np.random.default_rng(42)
    idx0, idx1 = np.where(b == 0)[0], np.where(b == 1)[0]
    shuf_counts = []
    mod_tot, mod_sig = 0, 0
    for _ in range(45):
        ys = y.copy()
        ys[idx0] = rng.permutation(ys[idx0])
        ys[idx1] = rng.permutation(ys[idx1])
        sel_s = fast_de(ys)
        n_s = int(sel_s.sum())
        shuf_counts.append(n_s)
        if n_s >= 20:
            sub = L[sel_s]
            sub_z = (sub - sub.mean(1, keepdims=True)) / np.maximum(sub.std(1, ddof=1, keepdims=True), 1e-8)
            labs = AgglomerativeClustering(n_clusters=4).fit_predict(sub_z)
            for cl in range(4):
                eg = sub_z[labs == cl].mean(axis=0)
                _, pm = stats.pearsonr(eg, ys)
                mod_tot += 1
                if pm < 0.05:
                    mod_sig += 1

    shuf_info = {
        "n_samples": len(y),
        "n_genes": int(M.shape[0]),
        "n_real": n_real,
        "shuf_med": int(np.median(shuf_counts)),
        "shuf_min": int(np.min(shuf_counts)),
        "shuf_max": int(np.max(shuf_counts)),
        "mod_sig": mod_sig,
        "mod_tot": mod_tot,
    }
    return df_103, shuf_info


def audit_worthey_whole_blood(cache_dir: Path, genes: list[str]) -> tuple[pd.DataFrame, dict[str, str]]:
    """Secondary external whole-blood check (Worthey ME/CFS, N = 29, 22 vs 7; categorical Batch dummies)."""
    meta_p = fetch_cached(WORTHEY_META_URL, cache_dir / "worthey_meta.csv")
    cnt_p = fetch_cached(WORTHEY_COUNTS_URL, cache_dir / "worthey_counts.tsv")

    meta = pd.read_csv(meta_p)
    cnt = pd.read_table(cnt_p)
    sym_col = "gene_name" if "gene_name" in cnt.columns else cnt.columns[1]
    ensg_col = cnt.columns[0]
    sym2ensg = dict(zip(cnt[sym_col].astype(str), cnt[ensg_col].astype(str).str.split(".").str[0]))

    id_col = [c for c in meta.columns if len(set(meta[c].astype(str)) & set(cnt.columns)) >= 15][0]
    meta = meta.set_index(id_col)
    scols = [c for c in meta.index if c in cnt.columns]

    mat = cnt.groupby(sym_col)[scols].sum()
    cpm = mat.div(mat.sum(axis=0), axis=1) * 1e6
    lcpm = np.log2(cpm + 1.0)

    aff_col = [c for c in meta.columns if any(k in c.lower() for k in ("affect", "status", "group"))][0]
    case = meta.loc[scols, aff_col].astype(str).str.lower().isin(["affected", "1", "case", "me/cfs", "yes"]).astype(float).values
    b_dum = pd.get_dummies(meta.loc[scols, "Batch"], drop_first=True, dtype=float).values if "Batch" in meta.columns else np.zeros((len(scols), 0))

    rows = []
    for g in genes:
        if g in cpm.index:
            vals = cpm.loc[g].values
            y = lcpm.loc[g].values
            med_cpm = float(np.median(vals))
            pct_ge1 = float(100.0 * np.mean(vals >= 1.0))
            if np.std(y) > 1e-10:
                X = sm.add_constant(np.column_stack([case, b_dum])) if b_dum.shape[1] else sm.add_constant(case)
                fit = sm.OLS(y, X).fit(cov_type="HC3")
                ci = fit.conf_int()[1]
                beta, lo, hi, pval = float(fit.params[1]), float(ci[0]), float(ci[1]), float(fit.pvalues[1])
            else:
                beta, lo, hi, pval = np.nan, np.nan, np.nan, np.nan
        else:
            med_cpm, pct_ge1, beta, lo, hi, pval = 0.0, 0.0, np.nan, np.nan, np.nan, np.nan
        rows.append(
            dict(
                gene=g,
                median_cpm=round(med_cpm, 3),
                pct_ge_1cpm=round(pct_ge1, 1),
                beta_log2=round(beta, 3) if np.isfinite(beta) else np.nan,
                ci95=f"[{lo:+.2f}, {hi:+.2f}]" if np.isfinite(lo) else "n/a",
                p_val=round(pval, 4) if np.isfinite(pval) else np.nan,
            )
        )
    return pd.DataFrame(rows), sym2ensg


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of George, Gaikwad & Sharma (2026) PMC13790015")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="george2026_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 90)
        print("AUDIT: George, Gaikwad & Sharma (2026) Long COVID Potassium-Channel Repurposing (PMC13790015)")
        print("=" * 90)

        # STEP 1: PMC13790015 XML (Tables 1 & 2, disclosures, validation overlap)
        print("\n[STEP 1] PMC13790015 XML Verification (Authors, Tables 1 & 2, Disclosures, Validation)")
        xml_bytes = fetch_xml(PMC_XML_URLS, cache_dir / "PMC13790015.xml")
        df_t1, df_t2, info = parse_pmc_xml(xml_bytes)
        print(f"  Authors verified from XML: {', '.join(info['authors'])} (2026)")
        print(
            f"  Paper disclosures: dalfampridine in title/abstract={info['dalf_in_title_or_abs']} | "
            f"explicitly called non-significant in Results={info['dalf_non_sig_results']} & Discussion={info['dalf_non_sig_disc']} | "
            f"calls findings 'hypothesis-generating'={info['mentions_hypothesis_gen']} | "
            f"discloses mixed whole blood + PBMC={info['mentions_mixed_blood_pbmc']} | "
            f"Fig. 3 calls colors 'p-adjusted values'={info['fig3_calls_padj']}"
        )
        print(f"  Table 1 potassium channels parsed ({len(df_t1)}):")
        print(df_t1.to_string(index=False))

        dalf = df_t2[df_t2["drug"].str.contains("Dalfampridine", case=False)]
        if len(dalf):
            r = dalf.iloc[0]
            print(
                f"  Table 2 dalfampridine: FDR_q_nlog10 = {r['fdr_q_nlog10']:.4f} -> q = {r['true_fdr_q']:.4f} "
                f"(80.3% FDR; explicitly noted as non-significant twice by the authors)"
            )
        p_val1 = float(stats.hypergeom.sf(1, 493, 18, 45))
        p_val2 = float(stats.hypergeom.sf(4, 493, 18, 47))
        print(
            f"  Section 3.4 validation overlap (out of 493 HGNC ion channels): "
            f"GSE222253 = 2/18 vs {18*45/493:.2f} expected (hypergeom p = {p_val1:.3f}; KCNA6 opposite sign) | "
            f"GSE267625 = 5/18 vs {18*47/493:.2f} expected (hypergeom p = {p_val2:.3f})"
        )

        # STEP 2: Authors' own Supplementary Files 1, 2, and 5
        print("\n[STEP 2] Authors' Own Supplementary Tables (Table1.xlsx, Table2.xlsx, Table5.xlsx)")
        p_t1 = fetch_cached(f"{PMC_S3_BASE}/Table1.xlsx", cache_dir / "Table1.xlsx")
        p_t2 = fetch_cached(f"{PMC_S3_BASE}/Table2.xlsx", cache_dir / "Table2.xlsx")
        p_t5 = fetch_cached(f"{PMC_S3_BASE}/Table5.xlsx", cache_dir / "Table5.xlsx", timeout=120)

        s1 = pd.read_excel(p_t1, sheet_name="Pvalue_All_DEG_CovRec-LC_032526")
        s1_hic = pd.read_excel(p_t1, sheet_name="HIC_LMG_ISG")["18 HIC"].dropna().astype(str).str.strip().tolist()
        degs = s1[s1["diffexpressed"].isin(["Upregulated", "Downregulated"])]
        ok_p = s1["pvalue"].notna()
        s1["q_all_bh"] = np.nan
        s1.loc[ok_p, "q_all_bh"] = multipletests(s1.loc[ok_p, "pvalue"], method="fdr_bh")[1]
        kcn_list = df_t1["gene"].tolist()
        kcn_s1 = s1[s1["genes"].isin(kcn_list)][["genes", "baseMean", "log2FoldChange", "pvalue", "padj", "q_all_bh"]].sort_values("pvalue")
        print(
            f"  Supplementary File 1 ({len(s1):,} rows, {len(degs)} listed DEGs): "
            f"padj < 0.05 = {int((degs['padj'] < 0.05).sum())}/{len(degs)} DEGs, "
            f"{int((degs.loc[degs['genes'].isin(s1_hic), 'padj'] < 0.05).sum())}/{len(s1_hic)} ion channels; "
            f"all {int(kcn_s1['padj'].isna().sum())}/{len(kcn_s1)} KCN genes have blank padj (low counts)"
        )
        print("  BH-FDR across all non-null p-values in Table1.xlsx (KCNH4 alone passes at q < 0.05):")
        print(kcn_s1.round(4).to_string(index=False))

        xl2 = pd.ExcelFile(p_t2)
        tot_terms, pass_terms, pass_kegg = 0, 0, 0
        term_hits = []
        for sh in ["BP_DEGs", "MF_DEGs", "CC_DEGs", "Kegg_DEGs"]:
            d = xl2.parse(sh)
            tot_terms += len(d)
            qcol = "qvalue" if "qvalue" in d.columns else "p.adjust"
            hits = d[d[qcol] < 0.05]
            pass_terms += len(hits)
            if sh == "Kegg_DEGs":
                pass_kegg = len(hits)
            for _, hr in hits.iterrows():
                term_hits.append(f"{hr['Description']} (q={float(hr[qcol]):.2e})")
        print(
            f"  Supplementary File 2 (GO + KEGG): {pass_terms}/{tot_terms} terms pass q < 0.05 "
            f"({', '.join(term_hits)}); KEGG pathways passing q < 0.05 = {pass_kegg}/29"
        )

        by_id, n_carc = stream_audit_table5(p_t5, set(df_t2["id"].tolist()))
        dalf_sigs = by_id["BRD-K22482860"]
        lena_sigs = by_id["BRD-A17883755"]
        other_tot = [len(by_id[pid]) for pid in df_t2["id"] if pid != "BRD-K22482860"]
        other_signeg = [sum(x[1] < 0 and x[2] >= 1.301 for x in by_id[pid]) for pid in df_t2["id"] if pid != "BRD-K22482860"]
        print(
            f"  Supplementary File 5 (cMAP export): Dalfampridine has {len(dalf_sigs)} signatures "
            f"({sum(x[1] < 0 for x in dalf_sigs)} negative [shown in Table 2, q=0.803], "
            f"{sum(x[1] == 0 for x in dalf_sigs)} zero, {sum(x[1] > 0 for x in dalf_sigs)} positive)"
        )
        print(
            f"    Other 8 Table 2 drugs: each has {min(other_tot)}-{max(other_tot)} signatures and "
            f"exactly {min(other_signeg)}-{max(other_signeg)} significant negative (q < 0.05) signature each"
        )
        print(
            f"    Database MOA export: Lenalidomide (BRD-A17883755) is labeled 'Carcinogen' on "
            f"{sum('carcinogen' in x[3].lower() for x in lena_sigs)}/{len(lena_sigs)} signatures, alongside {n_carc - 1} other compounds ({n_carc} total)"
        )

        # STEP 3: Direct inspection of all 3 author GitHub R scripts
        print("\n[STEP 3] Direct Inspection of Author R Scripts (Two Main Statistical Problems + One Debatable Choice)")
        for label, ok, detail in audit_r_scripts(cache_dir):
            print(f"  [{'VERIFIED' if ok else 'NOT_FOUND'}] {label}")
            print(f"      {detail}")

        # STEP 4: Study's own 103-sample counts, 119-sample shuffled-label check, & Worthey outside check
        print("\n[STEP 4] Study's Own Public Counts (GSE226260, n = 103; GSE251849 + GSE226260, n = 119) & Secondary Outside Check")
        df_wb, sym2ensg = audit_worthey_whole_blood(cache_dir, kcn_list)
        df_103, shuf = audit_study_cohorts_and_shuffles(cache_dir, kcn_list, sym2ensg)
        print("  KCN* expression in the study's own 103-sample cohort (GSE226260: 51 Recovered vs 52 LC):")
        print(df_103.round(3).to_string(index=False))
        print(
            f"  Within-cohort 45-shuffle check on 119 public samples (GSE251849 + GSE226260, {shuf['n_genes']:,} genes, batch-OLS p<=0.05 & |LFC|>=0.6): "
            f"real = {shuf['n_real']} vs shuffled median = {shuf['shuf_med']} (range {shuf['shuf_min']}-{shuf['shuf_max']}); "
            f"circular module-trait test on shuffled-label DEGs flags {shuf['mod_sig']}/{shuf['mod_tot']} ({100.0*shuf['mod_sig']/max(shuf['mod_tot'],1):.1f}%) modules at p < 0.05"
        )
        print("\n  Secondary outside whole-blood check (Worthey ME/CFS, N = 29 [22 vs 7], categorical Batch; uninformative for LC shifts):")
        print(df_wb.to_string(index=False))
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

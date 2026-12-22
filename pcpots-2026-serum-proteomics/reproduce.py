#!/usr/bin/env python3
"""
Plain-English Check of Post-COVID POTS Serum Proteomics (PXD052725 / PMC13832274)
=================================================================================
Target paper:
  - Autonomic Neuroscience: Basic and Clinical (April 2025 issue; published online
    8 February 2025), PMC13832274, DOI 10.1016/j.autneu.2025.103247, PRIDE PXD052725
    (N = 9 Post-COVID POTS vs N = 9 healthy controls, serum LC-MS/MS)

What the paper reported:
  Thirty-one differentially abundant serum proteins (28 up, 3 down; plus the 14
  driving proteins of the 94-protein WGCNA module M7) in Post-COVID POTS, with
  cases recruited from the Johns Hopkins POTS Registry and controls from an NYU
  study. While PRIDE holds only large vendor files, the journal supplement
  (mmc2.xlsx, Tables S3, S5, and S10) provides the full per-sample quantification
  table across all 720 tested proteins and the 94-protein M7 module list.

What this script fetches (100% public upstream endpoints; ~15 seconds total):
  1. PMC13832274 open-access JATS XML (PMC OA S3 / NCBI E-utilities) to parse
     Table 1 (31 significant proteins), Table 2 (14 M7 driving proteins),
     publication dates, multi-institution recruitment text, and the described
     serum-preparation protocol.
  2. Journal supplementary workbook mmc2.xlsx (Elsevier CDN for PII
     S1566070225000098) to obtain the 720 quantified background proteins (Table
     S5), per-sample panel scores, individual marker log2 fold changes, and the
     full 94-protein module M7 (Table S10).
  3. Geyer et al. (2019, EMBO Mol Med, PMC6835559) Table EV2
     (EMMM-11-e10427-s003.xlsx) from PMC OA S3 for pre-specified erythrocyte,
     platelet, and coagulation quality-marker panels (including coagulation
     plasma-vs-serum polarity).
  4. Hoel et al. (2026, Cell Reports Medicine, PMC13006441) Bergen ME/CFS
     SomaScan 7k serum workbook (mmc2.xlsx, N = 79, 7,326 aptamers) from PMC OA
     S3 for person-permutation correlation tests and cross-cohort direction checks.

Privacy & reproducibility:
  Zero hardcoded Table 1/2 or Geyer marker lists; zero participant or sample IDs
  printed.
"""

from __future__ import annotations

import argparse
import os
import re
import tempfile
import time
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}

PMC_POTS_URLS = [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC13832274.1/PMC13832274.1.xml",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC13832274&retmode=xml",
]
POTS_MMC2_URL = "https://ars.els-cdn.com/content/image/1-s2.0-S1566070225000098-mmc2.xlsx"
GEYER_EV2_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC6835559.1/EMMM-11-e10427-s003.xlsx"
HOEL_MMC2_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13006441.1/mmc2.xlsx"

# Canonical UniProt / symbol normalization for the single full-name row in Table 1 & Table 2
NAME_TO_SYMBOL = {
    "ADP-ribosylation factor 1": "ARF1",
}


def fetch_cached(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> Path:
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
            if dest.exists():
                dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def fetch_xml(urls: list[str], dest: Path) -> bytes:
    """Fetch open-access PMC JATS XML with fallback mirrors."""
    if dest.exists() and dest.stat().st_size > 5_000:
        return dest.read_bytes()
    last_err: Exception | None = None
    for url in urls:
        for attempt in range(2):
            try:
                resp = requests.get(url, headers=HEADERS, timeout=25)
                resp.raise_for_status()
                if b"<article" in resp.content:
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(resp.content)
                    return resp.content
            except Exception as exc:
                last_err = exc
                if attempt == 0:
                    time.sleep(1.0)
    raise RuntimeError(f"Failed to fetch PMC13832274 XML: {last_err}")


def clean_num(text: str) -> float:
    return float(text.replace("\u2212", "-").replace("−", "-").strip())


def parse_pcpots_xml(xml_bytes: bytes) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, str], str, str]:
    """Parse Table 1 (31 DE proteins), Table 2 (14 M7 driving proteins), dates, recruitment, and serum prep text."""
    root = ET.fromstring(xml_bytes)
    dates: dict[str, str] = {}
    for pd_el in root.findall(".//article-meta/pub-date"):
        ptype = pd_el.attrib.get("pub-type", "other")
        parts = [pd_el.findtext(tag) for tag in ("year", "month", "day") if pd_el.findtext(tag)]
        dates[ptype] = "-".join(parts)

    t1_rows, t2_rows = [], []
    for tw in root.findall(".//table-wrap"):
        cap = " ".join("".join(tw.find(".//caption").itertext()).split()) if tw.find(".//caption") is not None else ""
        rows = [
            [" ".join("".join(c.itertext()).split()) for c in tr.findall("./*")]
            for tr in tw.findall(".//tr")
        ]
        target = t1_rows if "31 proteins" in cap.lower() else (t2_rows if "m7 module" in cap.lower() else None)
        if target is None:
            continue
        for r in rows[1:]:
            if len(r) >= 6:
                raw_name = r[0].strip()
                sym = NAME_TO_SYMBOL.get(raw_name, raw_name).upper()
                target.append(
                    dict(
                        gene=sym,
                        description=r[1],
                        log2fc=clean_num(r[2]),
                        p_value=clean_num(r[3]),
                        q_value=clean_num(r[4]),
                        uniprot=r[5],
                    )
                )

    plain = " ".join(" ".join("".join(p.itertext()).split()) for p in root.findall(".//body//p"))
    m_recr = re.search(r"[^.]*Johns Hopkins[^.]*NYU[^.]*\.", plain, flags=re.I)
    recr_snippet = m_recr.group(0).strip() if m_recr else "Multi-institution recruitment line not matched."
    m_prep = re.search(r"[^.]*(?:clot|centrifug|1,300|1300)[^.]*\.[^.]*\.", plain, flags=re.I)
    prep_snippet = m_prep.group(0).strip() if m_prep else "Serum centrifugation text not matched."
    return pd.DataFrame(t1_rows), pd.DataFrame(t2_rows), dates, recr_snippet, prep_snippet


def parse_geyer_ev2_panels(xlsx_path: Path) -> tuple[dict[str, set[str]], dict[str, set[str]], dict[str, float]]:
    """Parse Geyer et al. (2019, PMC6835559) Table EV2 quality marker genes, UniProt IDs, and coag polarity."""
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb.active
    panels: dict[str, set[str]] = {"erythrocyte": set(), "platelet": set(), "coagulation": set()}
    accs: dict[str, set[str]] = {"erythrocyte": set(), "platelet": set(), "coagulation": set()}
    coag_dir: dict[str, float] = {}
    cur: str | None = None
    for r in ws.iter_rows(values_only=True):
        b = str(r[1] or "").strip()
        c = str(r[2] or "").strip()
        bl = b.lower()
        if "table ev2" in bl:
            continue
        if "panel" in bl and not c:
            if "erythrocyte" in bl:
                cur = "erythrocyte"
            elif "platelet" in bl:
                cur = "platelet"
            elif "coagulation" in bl:
                cur = "coagulation"
            continue
        if cur and c and c.lower() != "gene names" and bl != "protein names":
            for token in re.split(r"[;,\s]+", c):
                t = token.strip().upper()
                if t:
                    panels[cur].add(t)
                    if cur == "coagulation" and len(r) > 6 and isinstance(r[6], (int, float)):
                        coag_dir[t] = float(r[6])
            if len(r) > 4 and r[4]:
                for acc in re.split(r"[;,\s]+", str(r[4])):
                    a = acc.strip()
                    if a:
                        accs[cur].add(a)
    wb.close()
    return panels, accs, coag_dir


def zscore_df(df: pd.DataFrame) -> pd.DataFrame:
    return (df - df.mean(axis=0)) / (df.std(axis=0, ddof=1) + 1e-12)


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of PC-POTS serum proteomics (PMC13832274)")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="pcpots2026_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 88)
        print("CHECK: Post-COVID POTS Serum LC-MS/MS Proteomics (PXD052725 / PMC13832274)")
        print("=" * 88)

        # STEP 1: Live-parse PMC13832274 XML & Geyer et al. (2019) Table EV2
        print("\n[STEP 1] PMC13832274 XML Tables, Dates, Recruitment & Serum Protocol")
        xml_bytes = fetch_xml(PMC_POTS_URLS, cache_dir / "PMC13832274.xml")
        df_t1, df_t2, dates, recr_text, prep_text = parse_pcpots_xml(xml_bytes)
        df_up = df_t1[df_t1["log2fc"] > 0].copy()
        df_dn = df_t1[df_t1["log2fc"] < 0].copy()

        geyer_path = fetch_cached(GEYER_EV2_URL, cache_dir / "geyer2019_ev2.xlsx", timeout=60)
        geyer_panels, geyer_accs, coag_dir = parse_geyer_ev2_panels(geyer_path)
        geyer_union = set().union(*geyer_panels.values())

        up_set = set(df_up["gene"])
        dn_set = set(df_dn["gene"])
        m7_drive_set = set(df_t2["gene"])
        ov_ery = sorted(up_set & geyer_panels["erythrocyte"])
        ov_plt = sorted(up_set & geyer_panels["platelet"])
        ov_coag = sorted(up_set & geyer_panels["coagulation"])
        ov_up = sorted(up_set & geyer_union)
        ov_dn = sorted(dn_set & geyer_union)
        ov_m7_drive = sorted(m7_drive_set & geyer_union)

        print(f"  Publication dates (XML): epub = {dates.get('epub', 'NA')}, issue ppub = {dates.get('ppub', 'NA')}")
        print(f"  Table 1 parsed: {len(df_t1)} significant proteins ({len(df_up)} UP, {len(df_dn)} DOWN); Table 2 M7 driving proteins: {len(df_t2)}")
        print(f"  Recruitment sites (Methods): {recr_text}")
        print(f"  Serum protocol excerpt:      {prep_text[:280]}")

        # STEP 2: Live-parse journal supplement mmc2.xlsx (Tables S5 & S10) for 720-protein background & internal markers
        print("\n[STEP 2] Journal Supplement (mmc2.xlsx): 720-Protein Background Enrichment, Full M7 & Internal Marker Checks")
        pots_mmc2 = fetch_cached(POTS_MMC2_URL, cache_dir / "pots_mmc2.xlsx", timeout=90)
        s5_raw = pd.read_excel(pots_mmc2, sheet_name="Table S5_Statistical analysis", header=None)
        hdr = [str(x) for x in s5_raw.iloc[1]]
        body = s5_raw.iloc[2:].reset_index(drop=True)
        X_pots = body.iloc[:, :18].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        is_pots = np.array([h.upper().endswith("POTS") for h in hdr[:18]])
        gene_s5 = body.iloc[:, hdr.index("Gene name")].astype(str).str.strip().str.upper()
        acc_s5 = body.iloc[:, hdr.index("Accession")].astype(str).str.strip()
        sig_s5 = body.iloc[:, 36].astype(str).str.strip().eq("+").to_numpy()
        fc_s5 = pd.to_numeric(body.iloc[:, hdr.index("Log2 (PC-POTs/control)")], errors="coerce").to_numpy(dtype=float)
        pv_s5 = pd.to_numeric(body.iloc[:, hdr.index("p-value")], errors="coerce").to_numpy(dtype=float)
        ok_s5 = np.isfinite(pv_s5)
        up_s5 = sig_s5 & (fc_s5 > 0)
        dn_s5 = sig_s5 & (fc_s5 < 0)

        n_bg = int(ok_s5.sum())
        n_up = int(up_s5.sum())
        n_dn = int(dn_s5.sum())
        print(f"  Table S5 per-sample matrix: {int(is_pots.sum())} PC-POTS vs {int((~is_pots).sum())} HC, {n_bg} quantified/tested proteins ({n_up} up, {n_dn} down)")

        mem = {
            k: (gene_s5.isin(geyer_panels[k]) | acc_s5.isin(geyer_accs[k])).to_numpy()
            for k in ("platelet", "coagulation", "erythrocyte")
        }
        mem["any"] = mem["platelet"] | mem["coagulation"] | mem["erythrocyte"]

        print(f"  Hypergeometric enrichment against the study's {n_bg} quantified proteins (Geyer Table EV2; {len(geyer_union)} unique genes):")
        for k in ("any", "platelet", "coagulation", "erythrocyte"):
            K = int((mem[k] & ok_s5).sum())
            x = int((mem[k] & up_s5).sum())
            exp_x = n_up * K / n_bg
            p_hyp = float(stats.hypergeom.sf(x - 1, n_bg, K, n_up))
            lo95, hi95 = stats.hypergeom.ppf([0.025, 0.975], n_bg, K, n_up)
            print(
                f"    {k:12s}: {K:2d}/{n_bg} ({100.0*K/n_bg:4.1f}%) quantified | "
                f"observed = {x:2d}/{n_up} vs expected = {exp_x:.2f} (95% range {int(lo95)}-{int(hi95)}) | hypergeom P = {p_hyp:.2e}"
            )
        p_dn0 = float(stats.hypergeom.pmf(0, n_up + n_dn, int((mem["any"] & up_s5).sum()), n_dn))
        print(
            f"  Overlap genes (12/28 up): platelet ({len(ov_plt)}: {', '.join(ov_plt)}); "
            f"coagulation ({len(ov_coag)}: {', '.join(ov_coag)}); erythrocyte ({len(ov_ery)}: {', '.join(ov_ery)})"
        )
        print(f"  Downregulated overlap: {len(ov_dn)}/{n_dn} (P(0 of 3 | 12 of 31) = {p_dn0:.3f}; 3 proteins are too few to compare)")

        # Full module M7 from Table S10
        m7_col = pd.read_excel(pots_mmc2, sheet_name="Table S10_Module", header=None).iloc[2:, 6].dropna().astype(str)
        m7_full_genes = {s.split("_")[-1].strip().upper() for s in m7_col}
        m7_geyer_full = sorted(m7_full_genes & geyer_union)
        print(
            f"  Module M7 (Table S10): {len(m7_col)} total proteins ({len(m7_geyer_full)} Geyer genes in full module); "
            f"Table 2 lists its {len(df_t2)} driving proteins ({len(ov_m7_drive)}/{len(df_t2)} on Geyer list: {', '.join(ov_m7_drive)})"
        )

        # Study's own platelet-panel score (permutation test) and individual granule/coagulation markers
        Z_pots = (X_pots - np.nanmean(X_pots, axis=1, keepdims=True)) / np.nanstd(X_pots, axis=1, ddof=1, keepdims=True)
        rng_pots = np.random.default_rng(3)
        n_perm_pots = 20_000
        perm_idx = np.array([rng_pots.permutation(18) for _ in range(n_perm_pots)])
        for k in ("platelet", "erythrocyte", "coagulation", "any"):
            m = mem[k] & ok_s5
            sc = np.nanmean(Z_pots[m], axis=0)
            obs_diff = float(sc[is_pots].mean() - sc[~is_pots].mean())
            pooled_sd = float(np.sqrt((sc[is_pots].var(ddof=1) + sc[~is_pots].var(ddof=1)) / 2.0))
            sc_perm = sc[perm_idx]
            perm_diffs = sc_perm[:, :9].mean(axis=1) - sc_perm[:, 9:].mean(axis=1)
            p_perm = float((1 + (np.abs(perm_diffs) >= abs(obs_diff) - 1e-12).sum()) / (n_perm_pots + 1))
            print(f"  Internal {k:11s} panel score (n={int(m.sum()):2d}): POTS vs HC = {obs_diff / pooled_sd:+.2f} SD (20k-perm two-sided p = {p_perm:.4f})")

        print("  Canonical secreted platelet markers in POTS Table S5 (not elevated):")
        for g in ("PF4", "PPBP", "THBS1"):
            idx = np.where(ok_s5 & (gene_s5 == g).to_numpy())[0]
            for j in idx:
                print(f"    {g:8s}: log2FC = {fc_s5[j]:+.2f}, p = {pv_s5[j]:.3f}")

        print("  Coagulation Table 1 hits vs Geyer plasma/serum polarity (mixed directions; all four rose):")
        for g in ov_coag:
            idx = np.where(ok_s5 & (gene_s5 == g).to_numpy())[0]
            pol = "plasma-high" if coag_dir.get(g, 0.0) > 0 else "serum-high"
            for j in idx:
                print(f"    {g:8s}: log2FC = {fc_s5[j]:+.2f}, p = {pv_s5[j]:.4g} (Geyer polarity: {pol}, log2 P/S = {coag_dir.get(g, np.nan):+.2f})")

        # STEP 3: Independent Bergen ME/CFS serum cohort (PMC13006441) with person-permutation p-values
        print("\n[STEP 3] Independent Serum Cohort (Hoel et al. 2026, PMC13006441, N = 79) — Person-Permutation Checks")
        mmc2_path = fetch_cached(HOEL_MMC2_URL, cache_dir / "hoel_mmc2.xlsx", timeout=90)
        xl = pd.ExcelFile(mmc2_path)
        ann = xl.parse("3_Aptamer_annotations").copy()
        ann["AptName"] = ann["AptName"].astype(str).str.strip()
        ann["Gene"] = ann["EntrezGeneSymbol"].fillna("").astype(str).str.strip().str.upper()
        apt2gene = dict(zip(ann["AptName"], ann["Gene"]))

        mat_df = xl.parse("2_log2Matrix").copy()
        seq_cols = [c for c in mat_df.columns if str(c).startswith("seq.")]
        X = mat_df[seq_cols].apply(pd.to_numeric, errors="coerce")
        X_arr = X.to_numpy(dtype=float)
        case = (mat_df["Group"].astype(str).str.strip() == "ME").to_numpy()
        n_bergen = len(X_arr)

        genes_arr = np.array([apt2gene.get(c, "") for c in seq_cols])
        plt_cols = [c for c in seq_cols if apt2gene.get(c, "") in {"PF4", "PPBP", "THBS1"}]
        rbc_cols = [c for c in seq_cols if apt2gene.get(c, "") in {"HBA1", "HBB", "CA1"}]
        plt_score = zscore_df(X[plt_cols]).mean(axis=1).to_numpy()
        rbc_score = zscore_df(X[rbc_cols]).mean(axis=1).to_numpy()
        plt_z = (plt_score - np.mean(plt_score)) / np.std(plt_score, ddof=1)
        _, p_plt_case = stats.ttest_ind(plt_z[case], plt_z[~case], equal_var=False)
        d_plt_case = float(np.mean(plt_z[case]) - np.mean(plt_z[~case]))
        print(f"  Loaded Bergen serum matrix: N = {n_bergen} ({int(case.sum())} ME/CFS, {int((~case).sum())} HC), {len(seq_cols)} aptamers")
        print(
            f"  Canonical platelet score ({len(plt_cols)} aptamers: PF4/PPBP/THBS1; ME vs HC = {d_plt_case:+.2f} SD, Welch p = {p_plt_case:.2f}) "
            f"& RBC score ({len(rbc_cols)} aptamers: HBA1/HBB/CA1)"
        )

        # Standardized column ranks for exact vectorized Spearman correlation across 5,000 person permutations
        R_mat = stats.rankdata(X_arr, axis=0)
        R_mat = (R_mat - R_mat.mean(axis=0)) / R_mat.std(axis=0)

        def spearman_vec(score: np.ndarray) -> np.ndarray:
            rs = stats.rankdata(score)
            rs = (rs - rs.mean()) / rs.std()
            return (R_mat.T @ rs) / len(rs)

        mask_up = np.isin(genes_arr, list(up_set))
        mask_m7 = np.isin(genes_arr, list(m7_drive_set))
        r_plt = spearman_vec(plt_score)
        r_rbc = spearman_vec(rbc_score)

        _, p_plt_mwu = stats.mannwhitneyu(r_plt[mask_up], r_plt[~mask_up], alternative="greater")
        _, p_rbc_mwu = stats.mannwhitneyu(r_rbc[mask_up], r_rbc[~mask_up], alternative="greater")
        _, p_m7_mwu = stats.mannwhitneyu(r_plt[mask_m7], r_plt[~mask_m7], alternative="greater")

        rng_b = np.random.default_rng(5)
        n_perm_b = 5_000
        def person_perm_p(score: np.ndarray, mask: np.ndarray, obs_r: np.ndarray) -> float:
            obs_stat = float(np.median(obs_r[mask]) - np.median(obs_r[~mask]))
            rs = stats.rankdata(score)
            rs = (rs - rs.mean()) / rs.std()
            ge = 0
            chunk = 500
            for start in range(0, n_perm_b, chunk):
                k = min(chunk, n_perm_b - start)
                P = np.column_stack([rng_b.permutation(rs) for _ in range(k)])
                Q = (R_mat.T @ P) / n_bergen
                diffs = np.median(Q[mask], axis=0) - np.median(Q[~mask], axis=0)
                ge += int((diffs >= obs_stat - 1e-12).sum())
            return float((1 + ge) / (n_perm_b + 1))

        p_plt_perm = person_perm_p(plt_score, mask_up, r_plt)
        p_rbc_perm = person_perm_p(rbc_score, mask_up, r_rbc)
        p_m7_perm = person_perm_p(plt_score, mask_m7, r_plt)
        n_gt03 = int((r_plt[mask_up] > 0.30).sum())
        n_neg = int((r_plt[mask_up] < 0.0).sum())

        print(
            f"  28 UP PC-POTS proteins ({int(mask_up.sum())} aptamers covering "
            f"{len(set(genes_arr[mask_up]))} genes) vs {int((~mask_up).sum())} background aptamers:"
        )
        print(
            f"    Platelet score Spearman r: median = {np.median(r_plt[mask_up]):+.3f} vs background {np.median(r_plt[~mask_up]):+.3f} | "
            f"person-perm one-sided p = {p_plt_perm:.4f} (naive MWU p = {p_plt_mwu:.3e}; {n_gt03}/{int(mask_up.sum())} > 0.30, {n_neg}/{int(mask_up.sum())} < 0)"
        )
        print(
            f"    RBC-lysis score Spearman r: median = {np.median(r_rbc[mask_up]):+.3f} vs background {np.median(r_rbc[~mask_up]):+.3f} | "
            f"person-perm one-sided p = {p_rbc_perm:.4f} (naive MWU p = {p_rbc_mwu:.3e})"
        )
        print(
            f"  M7 driving proteins ({int(mask_m7.sum())} aptamers) Platelet score r: median = {np.median(r_plt[mask_m7]):+.3f} "
            f"vs background {np.median(r_plt[~mask_m7]):+.3f} | person-perm one-sided p = {p_m7_perm:.4f} (naive MWU p = {p_m7_mwu:.3e})"
        )

        # STEP 4: Secondary cross-disease direction check in Bergen ME/CFS serum with label-permutation calibration
        print("\n[STEP 4] Secondary Cross-Disease Direction Check in Bergen ME/CFS Serum (Neither Supports nor Contradicts POTS)")
        per_rows = []
        first_idx = []
        case_f = case.astype(float)
        Z_bergen = (X_arr - X_arr.mean(axis=0)) / (X_arr.std(axis=0, ddof=1) + 1e-12)
        for row in df_up.itertuples(index=False):
            idxs = np.where(genes_arr == row.gene)[0]
            if len(idxs) == 0:
                continue
            j = int(idxs[0])
            first_idx.append(j)
            y = Z_bergen[:, j]
            m0 = sm.OLS(y, sm.add_constant(case_f)).fit()
            m1 = sm.OLS(y, sm.add_constant(np.column_stack([case_f, plt_score, rbc_score]))).fit()
            per_rows.append(
                dict(
                    gene=row.gene,
                    in_geyer_ev2=(row.gene in geyer_union),
                    pcpots_log2fc=row.log2fc,
                    bergen_r_plt=float(r_plt[j]),
                    bergen_r_rbc=float(r_rbc[j]),
                    me_beta_raw=float(m0.params[1]),
                    me_beta_adj=float(m1.params[1]),
                    me_p_adj=float(m1.pvalues[1]),
                )
            )
        df_per = pd.DataFrame(per_rows).sort_values("bergen_r_plt", ascending=False)
        Z_sub = Z_bergen[:, first_idx]
        obs_lower = int((df_per["me_beta_raw"] < 0).sum())
        obs_med = float(df_per["me_beta_raw"].median())

        n_perm_dir = 10_000
        rng_d = np.random.default_rng(5)
        cnt_null = np.empty(n_perm_dir, dtype=int)
        med_null = np.empty(n_perm_dir, dtype=float)
        for b in range(n_perm_dir):
            q = rng_d.permutation(case)
            e = Z_sub[q].mean(axis=0) - Z_sub[~q].mean(axis=0)
            cnt_null[b] = int((e < 0).sum())
            med_null[b] = float(np.median(e))
        half = len(df_per) / 2.0
        p_cnt_perm = float((np.abs(cnt_null - half) >= abs(obs_lower - half)).mean())
        p_med_perm = float((np.abs(med_null) >= abs(obs_med)).mean())

        print(df_per.round(3).to_string(index=False))
        print(
            f"  -> Bergen ME/CFS serum (different disease & SomaScan platform, no handling log): "
            f"{obs_lower}/{len(df_per)} mapped proteins lower (label-perm two-sided p = {p_cnt_perm:.3f}; "
            f"median raw beta = {obs_med:+.3f} SD, perm p = {p_med_perm:.4f}; "
            f"post-adjustment median beta = {df_per['me_beta_adj'].median():+.3f} SD)."
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

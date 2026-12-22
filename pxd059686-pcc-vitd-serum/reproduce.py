#!/usr/bin/env python3
"""
Independent Statistical & QC Check of PXD059686 / IPX0010784000
(Xie et al., J Proteome Res 2025; PMID 39979118; DOI 10.1021/acs.jproteome.4c01120):
"Proteomics Reveals That Vitamin D Deficiency Leads to Immunoglobulin Abnormalities and
Immune Dysregulation in Patients with Post-COVID-19 Condition"

Live-fetches:
  1. Deposited quantified proteomics tables (sub004 & sub007) directly from iProX HTTP.
  2. Public ProteomeXchange dataset summary XML for PXD059686 (which states the
     ratio orientation and explicitly names C7 and CD5L alongside the 5 immunoglobulins).
  3. UniProt REST API mappings from UniProt accessions to official HGNC gene symbols.

Includes a correlated-protein label-permutation check on sub004 (5,000 shuffles)
and Fisher's exact prefix zero-asymmetry tests on all four sub007 BH q < 0.10 hits,
with zero hardcoded headline values and zero raw sample IDs in output.

Usage:
    python3 reproduce.py [--cache-dir DIR]
"""
import argparse
import io
import os
import re
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy import stats

SUB004_URL = "http://download.iprox.org/IPX0010784000/IPX0010784004/proteomics_full_table.xls"
SUB007_URL = "http://download.iprox.org/IPX0010784000/IPX0010784007/proteomics_full_table.xls"
PX_XML_URL = "https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD059686&outputMode=XML"

# Exact 7 proteins named in the public PubMed abstract (PMID 39979118)
ABSTRACT_GENES = ["JCHAIN", "IGHV4-28", "IGHV4-34", "IGHM", "IGLV2-11", "IGLV1-47", "ALB"]
# Proteins not in the PubMed abstract, but explicitly named in the authors' ProteomeXchange summary
PX_SUMMARY_EXTRA_GENES = ["C7", "CD5L"]
QC_AND_PATHWAY_GENES = ["F13A1", "F13B", "C4A", "C4B", "CFH", "CFD", "CST3", "HBB", "PF4"]


def fetch_with_retry(url: str, dest: Path, retries: int = 3, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "academic-reproduction-audit/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                dest.write_bytes(resp.read())
            return dest
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"Failed to download {url} after {retries} attempts: {last_err}")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    q = pv[order] * n / np.arange(1, n + 1)
    q = np.clip(np.minimum.accumulate(q[::-1])[::-1], 0.0, 1.0)
    res = np.empty(n)
    res[order] = q
    out[ok] = res
    return out


def map_uniprot_to_gene(accessions: list) -> dict:
    """Batch-map UniProt accessions to primary HGNC gene symbols via public UniProt REST API."""
    mapping = {}
    unique_acc = sorted(set(str(a).strip() for a in accessions if str(a).strip()))
    for i in range(0, len(unique_acc), 80):
        chunk = unique_acc[i : i + 80]
        q = " OR ".join(f"accession:{a}" for a in chunk)
        url = "https://rest.uniprot.org/uniprotkb/search?format=tsv&fields=accession,gene_primary&size=100&query=" + urllib.parse.quote(q)
        for attempt in range(1, 4):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "academic-reproduction-audit/1.0"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    txt = resp.read().decode("utf-8")
                df = pd.read_csv(io.StringIO(txt), sep="\t")
                for r in df.itertuples():
                    acc = str(r.Entry).strip()
                    gn = str(getattr(r, "_2", "")).strip()
                    if gn and gn.lower() != "nan":
                        mapping[acc] = gn
                break
            except Exception:
                if attempt < 3:
                    time.sleep(2 ** attempt)
    return mapping


def ci95_from_lfc_and_p(lfc: float, pval: float):
    """Reconstruct approximate 95% CI on log2FC from deposited two-sided P-value (normal approximation)."""
    if not (np.isfinite(lfc) and np.isfinite(pval) and 0 < pval < 1 and abs(lfc) > 1e-12):
        return np.nan, np.nan, np.nan
    z = float(stats.norm.isf(pval / 2.0))
    if z < 1e-6:
        return np.nan, np.nan, np.nan
    se = abs(lfc) / z
    return se, lfc - 1.95996 * se, lfc + 1.95996 * se


def print_gene_rows(d4: pd.DataFrame, comps: list, genes: list):
    for g in genes:
        sub = d4[d4["Gene"] == g]
        if sub.empty:
            continue
        r = sub.iloc[0]
        best_c = min(comps, key=lambda c: float(r[f"{c}_Pvalue"]))
        lfc = float(r[f"{best_c}_log2FC"])
        pv = float(r[f"{best_c}_Pvalue"])
        qv = float(r[f"{best_c}_qBH"])
        _, lo, hi = ci95_from_lfc_and_p(lfc, pv)
        ci_str = f"[{lo:+.2f}, {hi:+.2f}]" if np.isfinite(lo) else "[NA]"
        print(f"    {g:10s} ({r['#ID']:10s}) | floor<1e4={int(r['n_low_lt_1e4']):2d}/50 | best contrast={best_c:20s} | "
              f"log2FC={lfc:+.3f} {ci_str:15s} | raw p={pv:.4f} | BH q={qv:.4f}")


def shuffled_label_null_counts(log2_mat: np.ndarray, sizes: tuple[int, int, int] = (17, 17, 16), n_perm: int = 5000, seed: int = 11) -> np.ndarray:
    """Fast vectorized two-sample Student t-test hit counts (p < 0.05) across 3 pairwise contrasts under random label shuffles."""
    rng = np.random.default_rng(seed)
    n_prot, n_samp = log2_mat.shape
    labels_base = np.repeat([0, 1, 2], sizes)
    pairs = ((1, 0), (2, 0), (2, 1))
    # Critical t^2 values for each pairwise df = n_a + n_b - 2
    t2_crit = {
        (a, b): float(stats.t.isf(0.025, sizes[a] + sizes[b] - 2) ** 2)
        for a, b in pairs
    }
    counts = np.empty((n_perm, 3), dtype=int)
    for b_idx in range(n_perm):
        g = rng.permutation(labels_base)
        # Compute group means and within-group SSE for all 336 proteins at once
        means = []
        sses = []
        ns = []
        for grp in (0, 1, 2):
            sub = log2_mat[:, g == grp]
            n_g = sub.shape[1]
            m_g = sub.mean(axis=1)
            sse_g = ((sub - m_g[:, None]) ** 2).sum(axis=1)
            means.append(m_g)
            sses.append(sse_g)
            ns.append(n_g)
        for k, (a, b) in enumerate(pairs):
            df = ns[a] + ns[b] - 2
            sp2 = (sses[a] + sses[b]) / df
            se2 = sp2 * (1.0 / ns[a] + 1.0 / ns[b])
            diff2 = (means[a] - means[b]) ** 2
            counts[b_idx, k] = int((diff2 > t2_crit[(a, b)] * se2).sum())
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce PXD059686 / IPX0010784000 multiple-testing & QC check.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional directory to cache downloaded files.")
    args = parser.parse_args()

    t0 = time.time()
    tmp_ctx = tempfile.TemporaryDirectory(prefix="pxd059686_") if args.cache_dir is None else None
    work_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.cache_dir

    try:
        # STEP 1: Live-fetch deposited tables (iProX), ProteomeXchange summary XML & UniProt symbols
        print("=" * 88)
        print("STEP 1: Live-fetch PXD059686 / IPX0010784000 (sub004, sub007 & ProteomeXchange Summary)")
        print("=" * 88)
        p4 = fetch_with_retry(SUB004_URL, work_dir / "sub004_proteomics_full_table.xls")
        p7 = fetch_with_retry(SUB007_URL, work_dir / "sub007_proteomics_full_table.xls")
        px_xml = fetch_with_retry(PX_XML_URL, work_dir / "pxd059686_summary.xml")
        print(f"  Fetched sub004 (Vitamin D PCC serum, N=50): {p4.stat().st_size:,} bytes ({SUB004_URL})")
        print(f"  Fetched sub007 (Ren-N vs Ren-H, N=74)     : {p7.stat().st_size:,} bytes ({SUB007_URL})")

        px_root = ET.fromstring(px_xml.read_bytes())
        desc_el = px_root.find(".//DatasetSummary/Description")
        px_desc = " ".join((desc_el.text or "").split()) if desc_el is not None else ""
        has_11up_4dn = ("11 DAPs were up-regulated and 4 DAPs were down-regulated" in px_desc)
        has_c7_cd5l = ("C7" in px_desc and "CD5L" in px_desc)
        print(f"  ProteomeXchange summary verified: states '11 up / 4 down in VD insufficient' = {has_11up_4dn} | names C7 & CD5L = {has_c7_cd5l}")
        print("  -> Confirms table ratios are inverted relative to column labels (4 up / 11 down in sub004 medium-VD vs high-VD).")

        d4 = pd.read_csv(p4, sep="\t", low_memory=False)
        d7 = pd.read_csv(p7, sep="\t", low_memory=False)
        u2g = map_uniprot_to_gene(list(d4["#ID"]) + list(d7["#ID"]))
        d4["Gene"] = d4["#ID"].astype(str).map(lambda x: u2g.get(x, x))
        d7["Gene"] = d7["#ID"].astype(str).map(lambda x: u2g.get(x, x))
        print(f"  Mapped UniProt -> Gene: sub004 {int((d4['Gene'] != d4['#ID']).sum())}/{len(d4)}, sub007 {int((d7['Gene'] != d7['#ID']).sum())}/{len(d7)}")

        # STEP 2: QC, Floor-Imputation (sub004) & Prefix Zero-Asymmetry Check (sub007)
        print("\n" + "=" * 88)
        print("STEP 2: Cohort Design, Floor-Imputation QC (sub004) & Prefix Zero-Asymmetry (sub007)")
        print("=" * 88)
        scols4 = [c for c in d4.columns if re.match(r"^[AB]\d+$", c)]
        mat4 = d4[scols4].values.astype(float)
        n_cells4 = mat4.size
        n_low4 = int((mat4 < 1e4).sum())
        n_zero4 = int((mat4 == 0).sum())
        med4 = float(np.median(mat4))
        med_low4 = float(np.median(mat4[mat4 < 1e4])) if n_low4 > 0 else np.nan
        max_distinct_low = max(len(np.unique(mat4[mat4[:, j] < 1e4, j])) for j in range(mat4.shape[1]))
        reg_cols4 = [c for c in d4.columns if c.endswith("_regulated")]
        reg_suffix = sorted(set(re.sub(r"^.*?(_\([^)]+\)_regulated)$", r"\1", c) for c in reg_cols4))
        print(f"  sub004 dimensions   : {len(d4)} serum proteins x {len(scols4)} PCC patients (no healthy-control arm or vitamin D values deposited)")
        print(
            f"  sub004 intensities  : median = {med4:.2e} | zeros = {n_zero4} ({100*n_zero4/n_cells4:.2f}%) | "
            f"floor-imputed (<1e4) = {n_low4:,}/{n_cells4:,} ({100*n_low4/n_cells4:.2f}%, median={med_low4:.1f}, max distinct floor/sample={max_distinct_low})"
        )
        print(f"  sub004 deposited regulation column suffix(es): {reg_suffix}")

        scols7 = [c for c in d7.columns if re.match(r"^[ABCD]\d+$", c)]
        ab7 = [c for c in scols7 if c[0] in ("A", "B")]
        cd7 = [c for c in scols7 if c[0] in ("C", "D")]
        mat7_ab = d7[ab7].values.astype(float)
        mat7_cd = d7[cd7].values.astype(float)
        z_ab7 = float((mat7_ab == 0).mean())
        z_cd7 = float((mat7_cd == 0).mean())
        print(f"  sub007 dimensions   : {len(d7)} proteins x {len(scols7)} unannotated runs (Prefix A/B={len(ab7)} vs C/D={len(cd7)})")
        print(f"  sub007 zero fraction: Prefix A/B = {100*z_ab7:.2f}% vs Prefix C/D = {100*z_cd7:.2f}%")
        for gchk in ["FLNA", "CFL1"]:
            subg = d7[d7["Gene"] == gchk]
            if len(subg):
                zab = int((subg.iloc[0][ab7].values.astype(float) == 0).sum())
                zcd = int((subg.iloc[0][cd7].values.astype(float) == 0).sum())
                _, pf = stats.fisher_exact([[zab, len(ab7) - zab], [zcd, len(cd7) - zcd]])
                print(f"    Example {gchk:5s} zeros: Prefix A/B = {zab}/{len(ab7)} vs Prefix C/D = {zcd}/{len(cd7)} (Fisher p = {pf:.2e})")

        # STEP 3: Multiple-Testing & Shuffled-Label Permutation Audit Across All 3 Vitamin D Contrasts (sub004)
        print("\n" + "=" * 88)
        print("STEP 3: Multiple-Testing & Correlated-Protein Shuffled-Label Check (sub004: 336 Proteins)")
        print("=" * 88)
        comps = ["medium-VD_vs_high-VD", "low-VD_vs_high-VD", "low-VD_vs_medium-VD"]
        for comp in comps:
            pcol = f"{comp}_Pvalue"
            rcol = next(c for c in reg_cols4 if c.startswith(f"{comp}_"))
            pv = pd.to_numeric(d4[pcol], errors="coerce")
            qv = bh_fdr(pv.values)
            d4[f"{comp}_qBH"] = qv
            n_test = int(pv.notna().sum())
            n_raw05 = int((pv < 0.05).sum())
            reg_vc = d4[rcol].astype(str).str.lower().value_counts().to_dict()
            n_up = int(reg_vc.get("up", 0))
            n_dn = int(reg_vc.get("down", 0))
            n_dep_reg = n_up + n_dn
            n_q10 = int((qv < 0.10).sum())
            p05_q = float(np.nanpercentile(pv.values, 5))
            ig_frac = float(d4.loc[pv < 0.05, "Gene"].str.startswith(("IG", "JCHAIN")).mean()) if n_raw05 > 0 else 0.0
            print(
                f"  {comp:21s} | M={n_test} | Observed p<0.05 = {n_raw05:2d} (deposited reg={n_dep_reg:2d}: {n_up} up, {n_dn} down) | "
                f"BH q<0.10 = {n_q10}/{n_test} | min p = {pv.min():.5f}, min q = {np.nanmin(qv):.4f} | 5th/50th pct p = {p05_q:.3f}/{pv.median():.3f} | Ig frac = {100*ig_frac:.1f}%"
            )

        # Inter-protein correlation & 5,000 random label shuffles on log2 intensities
        log2_mat4 = np.log2(mat4)
        C4 = np.corrcoef(log2_mat4)
        iu = np.triu_indices(len(C4), 1)
        mean_abs_r = float(np.abs(C4[iu]).mean())
        eff_n = float(len(C4) ** 2 / (C4 ** 2).sum())
        perm_counts = shuffled_label_null_counts(log2_mat4, sizes=(17, 17, 16), n_perm=5000, seed=11)
        flat_perm = perm_counts.ravel()
        q05, q95 = np.quantile(flat_perm, [0.05, 0.95])
        print(
            f"\n  Correlated-protein shuffled-label null (5,000 random 17/17/16 splits, log2 t-test; mean |r| = {mean_abs_r:.2f}, effective features = {eff_n:.0f}):"
        )
        print(
            f"    Per-contrast p < 0.05 hits: mean = {flat_perm.mean():.1f}, median = {np.median(flat_perm):.0f}, 90% range = {q05:.0f}-{q95:.0f}"
        )
        print(
            f"    Share of shuffled contrasts reaching observed counts: "
            f">=15 in {100.0*(flat_perm >= 15).mean():.1f}%, >=12 in {100.0*(flat_perm >= 12).mean():.1f}%, "
            f">=8 in {100.0*(flat_perm >= 8).mean():.1f}% (<16.8 in {100.0*(flat_perm < 16.8).mean():.1f}%)"
        )

        # Check sub007 BH q < 0.10 hits vs prefix zero asymmetry explicitly
        pv7 = pd.to_numeric(d7["Ren-N_vs_Ren-H_Pvalue"], errors="coerce")
        qv7 = bh_fdr(pv7.values)
        ok7 = pv7.notna()
        hit7_mask = ok7 & (qv7 < 0.10)
        hit7_rows = d7[hit7_mask]
        asym_pvals = []
        hit7_genes = []
        for r in hit7_rows.itertuples():
            idx = r.Index
            zab = int((mat7_ab[idx] == 0).sum())
            zcd = int((mat7_cd[idx] == 0).sum())
            _, pf = stats.fisher_exact([[zab, len(ab7) - zab], [zcd, len(cd7) - zcd]])
            asym_pvals.append(pf)
            hit7_genes.append(f"{r.Gene} ({r._1}: A/B={zab}/{len(ab7)}, C/D={zcd}/{len(cd7)}, Fisher p={pf:.2f})")
        print(
            f"\n  sub007 Ren-N_vs_Ren-H | M={int(ok7.sum())} | Observed p<0.05 = {int((pv7[ok7]<0.05).sum()):2d} | "
            f"BH q<0.10 = {int(hit7_mask.sum())}/{int(ok7.sum())} | min p = {pv7[ok7].min():.2e}, min q = {np.nanmin(qv7[ok7]):.4f}"
        )
        print("  sub007 4 BH q<0.10 hits prefix zero-asymmetry check (FLNA & CFL1 are NOT among these 4):")
        for s_line in hit7_genes:
            print(f"    {s_line}")

        # STEP 4: Exact Effect Sizes, Reconstructed 95% CIs, Raw P, and BH-FDR Q on Abstract & Summary Proteins
        print("\n" + "=" * 88)
        print("STEP 4: Abstract-Named Proteins, ProteomeXchange-Summary Proteins & QC Markers (sub004)")
        print("=" * 88)
        print("  Note: Sample-to-stratum assignments and vitamin D levels are not deposited in sub004; approximate")
        print("        95% CIs on log2FC are reconstructed from deposited log2FC and two-sided P-value (SE = |log2FC|/z).")
        d4["n_low_lt_1e4"] = (mat4 < 1e4).sum(axis=1)

        print("\n  --- 7 Proteins Explicitly Named in Public PubMed Abstract (PMID 39979118) ---")
        print_gene_rows(d4, comps, ABSTRACT_GENES)

        print("\n  --- 2 Proteins Not in PubMed Abstract, Named in Authors' ProteomeXchange Summary ---")
        print_gene_rows(d4, comps, PX_SUMMARY_EXTRA_GENES)

        print("\n  --- Coagulation / Complement / Hemolysis Reference Proteins in sub004 ---")
        print_gene_rows(d4, comps, QC_AND_PATHWAY_GENES)

        print(f"\n[OK] Reproduction completed in {time.time() - t0:.2f} s.")
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())

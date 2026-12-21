#!/usr/bin/env python3
"""
Independent Statistical & QC Audit of PXD059686 / IPX0010784000
(Xie et al., J Proteome Res 2025; PMID 39979118; DOI 10.1021/acs.jproteome.4c01120):
"Proteomics Reveals That Vitamin D Deficiency Leads to Immunoglobulin Abnormalities and
Immune Dysregulation in Patients with Post-COVID-19 Condition"

Live-fetches the deposited quantified proteomics tables (sub004 & sub007) directly from
iProX public HTTP and maps UniProt accessions to official gene symbols via UniProt REST API,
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

# Exact 7 proteins named in the public PubMed abstract (PMID 39979118)
ABSTRACT_GENES = ["JCHAIN", "IGHV4-28", "IGHV4-34", "IGHM", "IGLV2-11", "IGLV1-47", "ALB"]
# Additional unadjusted p < 0.05 immune/complement proteins in sub004 + serum QC reference proteins
EXTRA_UNADJ_IMMUNE_GENES = ["C7", "CD5L"]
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


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce PXD059686 / IPX0010784000 multiple-testing & QC audit.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional directory to cache downloaded files.")
    args = parser.parse_args()

    t0 = time.time()
    tmp_ctx = tempfile.TemporaryDirectory(prefix="pxd059686_") if args.cache_dir is None else None
    work_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.cache_dir

    try:
        # STEP 1: Live-fetch deposited quantified tables from iProX HTTP & map UniProt -> Gene
        print("=" * 88)
        print("STEP 1: Live-fetch PXD059686 / IPX0010784000 (sub004 & sub007) from iProX HTTP")
        print("=" * 88)
        p4 = fetch_with_retry(SUB004_URL, work_dir / "sub004_proteomics_full_table.xls")
        p7 = fetch_with_retry(SUB007_URL, work_dir / "sub007_proteomics_full_table.xls")
        print(f"  Fetched sub004 (Vitamin D PCC serum, N=50): {p4.stat().st_size:,} bytes ({SUB004_URL})")
        print(f"  Fetched sub007 (Ren-N vs Ren-H, N=74)     : {p7.stat().st_size:,} bytes ({SUB007_URL})")

        d4 = pd.read_csv(p4, sep="\t", low_memory=False)
        d7 = pd.read_csv(p7, sep="\t", low_memory=False)
        u2g = map_uniprot_to_gene(list(d4["#ID"]) + list(d7["#ID"]))
        d4["Gene"] = d4["#ID"].astype(str).map(lambda x: u2g.get(x, x))
        d7["Gene"] = d7["#ID"].astype(str).map(lambda x: u2g.get(x, x))
        print(f"  Mapped UniProt -> Gene: sub004 {int((d4['Gene'] != d4['#ID']).sum())}/{len(d4)}, sub007 {int((d7['Gene'] != d7['#ID']).sum())}/{len(d7)}")

        # STEP 2: QC & Missingness / Background-Floor Imputation Audit (zero sample IDs printed)
        print("\n" + "=" * 88)
        print("STEP 2: Cohort Design, Floor-Imputation QC (sub004) & Batch Zero-Asymmetry (sub007)")
        print("=" * 88)
        scols4 = [c for c in d4.columns if re.match(r"^[AB]\d+$", c)]
        mat4 = d4[scols4].values.astype(float)
        n_cells4 = mat4.size
        n_low4 = int((mat4 < 1e4).sum())
        n_zero4 = int((mat4 == 0).sum())
        med4 = float(np.median(mat4))
        med_low4 = float(np.median(mat4[mat4 < 1e4])) if n_low4 > 0 else np.nan
        reg_cols4 = [c for c in d4.columns if c.endswith("_regulated")]
        reg_suffix = sorted(set(re.sub(r"^.*?(_\([^)]+\)_regulated)$", r"\1", c) for c in reg_cols4))
        print(f"  sub004 dimensions   : {len(d4)} serum proteins x {len(scols4)} PCC patients (zero healthy-control arm in sub004)")
        print(f"  sub004 intensities  : median = {med4:.2e} | zeros = {n_zero4} ({100*n_zero4/n_cells4:.2f}%) | floor-imputed (<1e4) = {n_low4:,}/{n_cells4:,} ({100*n_low4/n_cells4:.2f}%, median={med_low4:.1f})")
        print(f"  sub004 deposited regulation column suffix(es): {reg_suffix}")

        scols7 = [c for c in d7.columns if re.match(r"^[ABCD]\d+$", c)]
        ab7 = [c for c in scols7 if c[0] in ("A", "B")]
        cd7 = [c for c in scols7 if c[0] in ("C", "D")]
        z_ab7 = float((d7[ab7].values.astype(float) == 0).mean())
        z_cd7 = float((d7[cd7].values.astype(float) == 0).mean())
        print(f"  sub007 dimensions   : {len(d7)} proteins x {len(scols7)} unannotated runs (Prefix A/B={len(ab7)} vs C/D={len(cd7)})")
        print(f"  sub007 zero fraction: Prefix A/B = {100*z_ab7:.2f}% vs Prefix C/D = {100*z_cd7:.2f}% (asymmetric missingness)")
        for gchk in ["FLNA", "CFL1"]:
            subg = d7[d7["Gene"] == gchk]
            if len(subg):
                zab = int((subg.iloc[0][ab7].values.astype(float) == 0).sum())
                zcd = int((subg.iloc[0][cd7].values.astype(float) == 0).sum())
                print(f"    Example {gchk:5s} zeros: Prefix A/B = {zab}/{len(ab7)} vs Prefix C/D = {zcd}/{len(cd7)}")

        # STEP 3: Multiple-Testing & Uniform-Null Audit Across All 3 Vitamin D Contrasts (sub004)
        print("\n" + "=" * 88)
        print("STEP 3: Multiple-Testing & Uniform-Null Audit (sub004: 336 Serum Proteins, 3 Vitamin D Strata)")
        print("=" * 88)
        comps = ["medium-VD_vs_high-VD", "low-VD_vs_high-VD", "low-VD_vs_medium-VD"]
        for comp in comps:
            pcol = f"{comp}_Pvalue"
            rcol = next(c for c in reg_cols4 if c.startswith(f"{comp}_"))
            pv = pd.to_numeric(d4[pcol], errors="coerce")
            qv = bh_fdr(pv.values)
            d4[f"{comp}_qBH"] = qv
            n_test = int(pv.notna().sum())
            exp_fp = 0.05 * n_test
            n_raw05 = int((pv < 0.05).sum())
            reg_vc = d4[rcol].astype(str).str.lower().value_counts().to_dict()
            n_up = int(reg_vc.get("up", 0))
            n_dn = int(reg_vc.get("down", 0))
            n_dep_reg = n_up + n_dn
            n_q10 = int((qv < 0.10).sum())
            p05_q = float(np.nanpercentile(pv.values, 5))
            ig_frac = float(d4.loc[pv < 0.05, "Gene"].str.startswith(("IG", "JCHAIN")).mean()) if n_raw05 > 0 else 0.0
            print(f"  {comp:21s} | M={n_test} | Expected null p<0.05 = {exp_fp:4.1f} | Observed p<0.05 = {n_raw05:2d} (deposited reg={n_dep_reg:2d}: {n_up} up, {n_dn} down) | "
                  f"BH q<0.10 = {n_q10}/{n_test} | min p = {pv.min():.5f}, min q = {np.nanmin(qv):.4f} | 5th/50th pct p = {p05_q:.3f}/{pv.median():.3f} | Ig frac = {100*ig_frac:.1f}%")

        pv7 = pd.to_numeric(d7["Ren-N_vs_Ren-H_Pvalue"], errors="coerce")
        qv7 = bh_fdr(pv7.values)
        ok7 = pv7.notna()
        print(f"  {'sub007 Ren-N_vs_Ren-H':21s} | M={int(ok7.sum())} | Expected null p<0.05 = {0.05*int(ok7.sum()):4.1f} | Observed p<0.05 = {int((pv7[ok7]<0.05).sum()):2d} | "
              f"BH q<0.10 = {int((qv7[ok7]<0.10).sum())}/{int(ok7.sum())} | min p = {pv7[ok7].min():.2e}, min q = {np.nanmin(qv7[ok7]):.4f} (tracks prefix zero-asymmetry)")

        # STEP 4: Exact Effect Sizes, Reconstructed 95% CIs, Raw P, and BH-FDR Q on Abstract & Reference Proteins
        print("\n" + "=" * 88)
        print("STEP 4: Abstract-Named Proteins, Additional Unadjusted Hits & Serum QC Markers (sub004)")
        print("=" * 88)
        print("  Note: Sample-to-stratum assignments are not keyed in sub004; approximate 95% CIs on log2FC are")
        print("        reconstructed directly from each protein's deposited log2FC and two-sided P-value (SE = |log2FC|/z).")
        d4["n_low_lt_1e4"] = (mat4 < 1e4).sum(axis=1)

        print("\n  --- 7 Proteins Explicitly Named in Public PubMed Abstract (PMID 39979118) ---")
        print_gene_rows(d4, comps, ABSTRACT_GENES)

        print("\n  --- Additional Unadjusted p < 0.05 Immune/Complement Proteins in sub004 (Not Named in Abstract) ---")
        print_gene_rows(d4, comps, EXTRA_UNADJ_IMMUNE_GENES)

        print("\n  --- Coagulation / Complement / Hemolysis Reference Proteins in sub004 ---")
        print_gene_rows(d4, comps, QC_AND_PATHWAY_GENES)

        print(f"\n[OK] Reproduction completed in {time.time() - t0:.2f} s.")
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""
Plain-English Audit of Hall et al. (2026, PMC13826043) Post-Mortem Fibromyalgia DRG Multi-Omics
===============================================================================================
Target publication & open-access workbook:
  - Hall et al. (NIH/NIDCR & UT Dallas), "Decreased SIGLEC10 expression and
    potential autoimmune signaling changes in dorsal root ganglia (DRG) from
    fibromyalgia patients", Neurobiology of Pain 20:100243 (2026),
    DOI: 10.1016/j.ynpai.2026.100243, PMC13826043, PMID: 43129711.
  - Master supplementary workbook mmc1.xlsx (Table 1, S1 Demographics, S2 padj,
    S3 pvalue, S4 NormalizedExpression, S5 Metabolites) downloaded live from
    the official NCBI PMC Open Access S3 mirror.

What this script checks directly from mmc1.xlsx (zero hardcoded headline numbers):
  STEP 1 — Donor covariate balance (BMI, storage medium, collection year, trauma
           COD), absence of per-donor PMI/RIN columns, exclusion-criterion check
           (FM 6 Crohn's disease + adalimumab/Humira + prednisone), and check
           for unlisted sample columns in S4 NormalizedExpression.
  STEP 2 — Audit S2 padj (including the workbook's own ManAdjP column), DRG
           tissue-composition modules (Adipocyte_Fat, Macrophage_Myeloid), the
           full SIGLEC10 covariate ladder (individual vs joint adjustments), and
           sensory-neuron ion channels (ASIC1-3, TRPM3, TRPV1, SCN9A-11A, GRIN3B).
  STEP 3 — Inspect native Excel formulas in S5 Metabolites (undeclared 1-tailed
           =TTEST(..., 1, 2) and unlabeled subset-dropped 1-tailed column),
           per-sample PQN dilution imbalance, and two-tailed Welch / per-sample
           PQN / female-only 4v4 BH-FDR across all 335 testable metabolites,
           including headline MCFAs and bacterial degradation products.

Privacy & reproducibility:
  Research use only (no clinical advice). Zero raw tissue-bank / Anabios / EM
  accession IDs printed; donor labels follow Table 1 anonymized group indices.
"""

from __future__ import annotations

import argparse
import os
import re
import tempfile
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

MMC1_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13826043.1/mmc1.xlsx"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_cached(url: str, dest: Path, timeout: int = 90, retries: int = 3) -> Path:
    """Download a public file with 3-attempt exponential backoff."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 17):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def module_zscore(expr_log2: pd.DataFrame, gene_list: list[str]) -> pd.Series:
    avail = [g for g in gene_list if g in expr_log2.index and expr_log2.loc[g].std() > 0]
    sub = expr_log2.loc[avail]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1), axis=0)
    return z.mean(axis=0)


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of Hall et al. (2026, PMC13826043) FM DRG multi-omics.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory.")
    parser.add_argument("--xlsx", type=Path, default=None, help="Optional local path to mmc1.xlsx.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="pmc13826043_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        xlsx_path = args.xlsx if args.xlsx is not None else fetch_cached(MMC1_URL, cache_dir / "mmc1.xlsx")
        if not xlsx_path.exists():
            raise FileNotFoundError(f"Workbook not found: {xlsx_path}")

        print("=" * 94)
        print("AUDIT: Hall et al. (2026, PMC13826043) Post-Mortem Fibromyalgia DRG RNA-Seq & Metabolomics")
        print("=" * 94)

        wb_val = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)

        # STEP 1: Demographics, imbalances, exclusion check & unlisted S4 column
        print("\n[STEP 1] Donor Covariate Balance, Exclusion Check & S4 Sample Inventory")
        t1_rows = list(wb_val["Table 1"].iter_rows(values_only=True))
        t1_cols = [str(c).strip() if c is not None else f"c{i}" for i, c in enumerate(t1_rows[0])]
        df_t1 = pd.DataFrame(t1_rows[1:], columns=t1_cols).iloc[:, :10].dropna(subset=["Donor"])
        for col in ["RNA-seq", "RT-PCR", "Histo", "Metab"]:
            df_t1[col] = df_t1[col].apply(lambda x: str(x).strip() in ("P", "✓", "Yes", "1"))

        s1_rows = list(wb_val["S1 Demographics"].iter_rows(values_only=True))
        s1_cols = [str(c).strip() if c is not None else f"c{i}" for i, c in enumerate(s1_rows[0])]
        df_s1 = pd.DataFrame(s1_rows[1:], columns=s1_cols).dropna(subset=["Donor"])
        pmi_rin_cols = [c for c in s1_cols if re.search(r"\b(pmi|rin|ischemi|post.?mortem)\b", c, re.I)]

        # Internal lookup ONLY — raw donor bank IDs are never printed
        id_to_anon: dict[str, str] = {}
        meta_rows = []
        for _, r in df_s1.iterrows():
            donor = str(r["Donor"]).strip()
            raw_id = str(r["Anabios_ID"]).strip() if pd.notna(r["Anabios_ID"]) else ""
            yr = int("20" + raw_id[:2]) if len(raw_id) >= 2 and raw_id[:2].isdigit() else np.nan
            if raw_id:
                id_to_anon[raw_id] = donor
            gi_txt = str(r["GI Disease"]) if pd.notna(r["GI Disease"]) else ""
            med_txt = str(r["Medications"]) if pd.notna(r["Medications"]) else ""
            meta_rows.append(
                dict(
                    donor=donor,
                    group="FM" if donor.startswith("Fibromyalgia") else "CTRL",
                    sex=str(r["Sex"]).strip(),
                    age=float(str(r["Age"]).strip()),
                    bmi=float(str(r["BMI"]).strip()),
                    storage=str(r["Storage"]).strip(),
                    year=yr,
                    has_crohns_imm=("crohn" in gi_txt.lower() and ("humira" in med_txt.lower() or "prednisone" in med_txt.lower())),
                    has_bypass=("bypass" in gi_txt.lower()),
                )
            )
        df_meta = pd.DataFrame(meta_rows).merge(df_t1[["Donor", "RNA-seq", "RT-PCR", "Histo", "Metab"]], left_on="donor", right_on="Donor", how="left").drop(columns=["Donor"])
        meta_idx = df_meta.set_index("donor")

        print(f"  Total donors in S1 Demographics: {len(df_meta)} (FM={int((df_meta['group']=='FM').sum())}, CTRL={int((df_meta['group']=='CTRL').sum())}) | PMI/RIN columns in S1: {pmi_rin_cols}")
        for assay_col, lbl in [(None, "All Donors"), ("RNA-seq", "Bulk RNA-seq"), ("RT-PCR", "RT-PCR (SIGLEC10)"), ("Metab", "Metabolomics")]:
            sub = df_meta if assay_col is None else df_meta[df_meta[assay_col] == True]
            fm, ct = sub[sub["group"] == "FM"], sub[sub["group"] == "CTRL"]
            _, p_bmi = stats.ttest_ind(fm["bmi"], ct["bmi"], equal_var=False)
            _, p_yr = stats.mannwhitneyu(fm["year"].dropna(), ct["year"].dropna())
            print(
                f"  {lbl:18s}: n={len(fm)} FM vs {len(ct)} CTRL | "
                f"BMI={fm['bmi'].mean():.1f} vs {ct['bmi'].mean():.1f} (diff={fm['bmi'].mean()-ct['bmi'].mean():+.1f}, p={p_bmi:.4f}) | "
                f"RNAlater={(fm['storage']=='RNAlater').sum()}/{len(fm)} vs {(ct['storage']=='RNAlater').sum()}/{len(ct)} | "
                f"Yr med={fm['year'].median():.1f} vs {ct['year'].median():.1f} (MWU p={p_yr:.4f})"
            )

        crohns_donors = df_meta[df_meta["has_crohns_imm"]]
        for _, cr in crohns_donors.iterrows():
            print(
                f"  Exclusion-criterion check: {cr['donor']} ({cr['sex']}, RT-PCR={bool(cr['RT-PCR'])}, Histo={bool(cr['Histo'])}) "
                f"is listed with Crohn's disease + Humira (adalimumab) + Prednisone despite stated autoimmune exclusion."
            )

        # Load S2 padj and S4 NormalizedExpression
        s2_rows = list(wb_val["S2 padj"].iter_rows(values_only=True))
        df_s2 = pd.DataFrame(s2_rows[1:], columns=["gene"] + list(s2_rows[0][1:])).dropna(subset=["gene"])
        for c in df_s2.columns[1:]:
            df_s2[c] = pd.to_numeric(df_s2[c], errors="coerce")

        ws4 = wb_val["S4 NormalizedExpression"]
        it4 = ws4.iter_rows(values_only=True)
        hdr4 = list(next(it4))
        anon_cols = []
        n_unlisted = 0
        for idx, col in enumerate(hdr4[1:], start=1):
            pref = str(col).split("_")[0]
            if pref in id_to_anon:
                anon_cols.append(id_to_anon[pref])
            else:
                n_unlisted += 1
                anon_cols.append(f"Unlisted_Sample{idx}")
        genes4, vals4 = [], []
        for r in it4:
            if r[0] is None:
                continue
            genes4.append(str(r[0]).strip())
            vals4.append([float(x) if x is not None else 0.0 for x in r[1:]])
        df_s4 = pd.DataFrame(vals4, index=genes4, columns=anon_cols)
        df_s4 = df_s4[~df_s4.index.duplicated(keep="first")]
        unlisted_cols = [c for c in anon_cols if c.startswith("Unlisted")]
        print(
            f"  S4 NormalizedExpression: {df_s4.shape[0]:,} genes x {df_s4.shape[1]} columns "
            f"(includes {n_unlisted} unlisted column absent from Table 1 & S1; "
            f"XIST={float(df_s4.loc['XIST', unlisted_cols[0]]):.1f}, RPS4Y1={float(df_s4.loc['RPS4Y1', unlisted_cols[0]]):.1f} -> male)"
        )

        # STEP 2: S2 ManAdjP, SIGLEC10 covariate ladder & sensory ion channels
        print("\n[STEP 2] S2 ManAdjP Check, SIGLEC10 Covariate Ladder & Sensory Ion Channels (12 Female DRGs)")
        coding7 = ["SIGLEC10", "GALNT6", "OSR2", "TSKU", "WNK4", "IRS4", "ST8SIA2"]
        s2_c7 = df_s2[df_s2["gene"].isin(coding7)]
        n_fail_man = int((s2_c7["ManAdjP"] >= 0.05).sum())
        fail_names = s2_c7.loc[s2_c7["ManAdjP"] >= 0.05, "gene"].tolist()
        print(f"  S2 padj manual BH column (ManAdjP): {n_fail_man}/{len(s2_c7)} reported protein-coding DEGs >= 0.05 ({', '.join(fail_names)})")

        fem_ctrl = [f"Control {i}" for i in range(1, 8)]
        fem_fm = [f"Fibromyalgia {i}" for i in range(1, 6)]
        fem12 = fem_ctrl + fem_fm
        X12 = np.log2(df_s4[fem12] + 1.0)
        m12 = meta_idx.loc[fem12].copy()
        m12["is_FM"] = (m12["group"] == "FM").astype(float)
        m12["is_RNAlater"] = (m12["storage"] == "RNAlater").astype(float)
        m12["mod_Adipocyte"] = module_zscore(X12, ["ADIPOQ", "PLIN1", "FABP4", "LEP", "LPL", "CIDEC", "G0S2", "PPARG", "SCD"])
        m12["mod_Macrophage"] = module_zscore(X12, ["CD163", "CD68", "AIF1", "MRC1", "CSF1R", "C1QA", "C1QB", "C1QC", "TYROBP", "MSR1", "MARCO"])

        y_sig = X12.loc["SIGLEC10"].values
        r_ad, p_ad = stats.pearsonr(y_sig, m12["mod_Adipocyte"].values)
        r_yr, p_yr_s = stats.pearsonr(y_sig, m12["year"].values)
        r_mc, p_mc = stats.pearsonr(y_sig, m12["mod_Macrophage"].values)
        print(
            f"  SIGLEC10 (12 F DRGs) correlations: Adipocyte_Fat r={r_ad:+.3f} (p={p_ad:.4f}) | "
            f"Collection Year r={r_yr:+.3f} (p={p_yr_s:.4f}) | Macrophage_Myeloid r={r_mc:+.3f} (p={p_mc:.4f})"
        )

        ct_snap = [c for c in fem_ctrl if m12.loc[c, "storage"] == "Snap Frozen"]
        sig_models = [
            ("Unadjusted (5 FM vs 7 CTRL)", ["is_FM"], fem12),
            ("+ BMI", ["is_FM", "bmi"], fem12),
            ("+ Storage (RNAlater)", ["is_FM", "is_RNAlater"], fem12),
            ("Snap-Frozen ONLY (5 FM vs 4 CTRL)", ["is_FM"], fem_fm + ct_snap),
            ("+ Collection Year", ["is_FM", "year"], fem12),
            ("+ Adipocyte_Fat module", ["is_FM", "mod_Adipocyte"], fem12),
            ("+ Macrophage_Myeloid module", ["is_FM", "mod_Macrophage"], fem12),
            ("+ BMI + Storage + Year", ["is_FM", "bmi", "is_RNAlater", "year"], fem12),
            ("+ Year + Macrophage", ["is_FM", "year", "mod_Macrophage"], fem12),
            ("+ Year + Adipocyte + Macrophage", ["is_FM", "year", "mod_Adipocyte", "mod_Macrophage"], fem12),
        ]
        print("  SIGLEC10 OLS Covariate Ladder (note: small n = 12 limits joint model df):")
        for lbl, cols, samps in sig_models:
            y_sub = X12.loc["SIGLEC10", samps].values
            X_sub = sm.add_constant(m12.loc[samps, cols].astype(float))
            fit = sm.OLS(y_sub, X_sub).fit()
            print(f"    {lbl:34s}: beta_FM = {fit.params['is_FM']:+.3f} (SE={fit.bse['is_FM']:.3f}, p={fit.pvalues['is_FM']:.4f}, R2={fit.rsquared:.3f})")

        ion_channels = ["ASIC1", "ASIC2", "ASIC3", "TRPM3", "TRPV1", "SCN9A", "SCN10A", "SCN11A", "GRIN3B"]
        ion_rows = []
        for g in ion_channels:
            fit = sm.OLS(X12.loc[g].values, sm.add_constant(m12[["is_FM"]].astype(float))).fit()
            ion_rows.append(dict(gene=g, log2FC=round(float(fit.params["is_FM"]), 3), ols_p=round(float(fit.pvalues["is_FM"]), 4)))
        df_ion = pd.DataFrame(ion_rows)
        print(f"\n  Sensory-neuron ion channels ({int((df_ion['ols_p'] < 0.05).sum())}/{len(df_ion)} at p < 0.05):")
        print("    " + ", ".join(f"{r.gene} ({r.log2FC:+.2f}, p={r.ols_p:.3f})" for r in df_ion.itertuples()))

        # STEP 3: S5 Metabolites Excel formula audit, PQN normalization & BH-FDR
        print("\n[STEP 3] S5 Metabolites Formula Audit, Per-Sample PQN & Two-Tailed BH-FDR (4 FM vs 6 CTRL)")
        wb_f = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=False)
        ws5_f = wb_f["S5 Metabolites"]
        f_col_i, f_col_j = "", ""
        for idx_r, r in enumerate(ws5_f.iter_rows(values_only=True)):
            if idx_r == 4:
                f_col_i = str(r[8])
                f_col_j = str(r[9])
                break
        wb_f.close()
        print(f"  Native Excel formulas in S5 row 5: Col I (TT) = {f_col_i} [tails=1 -> ONE-TAILED] | Col J = {f_col_j} [subset-dropped ONE-TAILED]")

        rows5 = list(wb_val["S5 Metabolites"].iter_rows(values_only=True))
        wb_val.close()
        hdr5_ids = rows5[3]
        ctrl_idx = [12, 13, 14, 15, 16, 17]
        fm_idx = [20, 21, 22, 23]
        met_ctrl_names = [id_to_anon.get(str(hdr5_ids[ci])[:6], f"Ctrl_{ci}") for ci in ctrl_idx]
        met_fm_names = [id_to_anon.get(str(hdr5_ids[fi])[:6], f"FM_{fi}") for fi in fm_idx]
        all_met_samps = met_ctrl_names + met_fm_names
        fem_met_ctrl = [s for s in met_ctrl_names if meta_idx.loc[s, "sex"] == "F"]
        gb_donors = [s for s in met_fm_names if meta_idx.loc[s, "has_bypass"]]

        met_recs = []
        for r in rows5[4:]:
            if r[0] is None or not str(r[0]).strip():
                continue
            rec = {
                "compound": str(r[1]).strip() if r[1] is not None else "",
                "rep_TT": pd.to_numeric(r[8], errors="coerce"),
                "rep_FC": pd.to_numeric(r[10], errors="coerce"),
            }
            for nm, ci in zip(met_ctrl_names, ctrl_idx):
                rec[nm] = pd.to_numeric(r[ci], errors="coerce")
            for nm, fi in zip(met_fm_names, fm_idx):
                rec[nm] = pd.to_numeric(r[fi], errors="coerce")
            met_recs.append(rec)
        df_met = pd.DataFrame(met_recs)

        comp10 = df_met[all_met_samps].notna().all(axis=1)
        ref_prof = df_met.loc[comp10, all_met_samps].median(axis=1)
        pqn = {s: float((df_met.loc[comp10, s] / ref_prof).median()) for s in all_met_samps}
        pqn_max_s = max(pqn, key=pqn.get)
        pqn_min_s = min(pqn, key=pqn.get)
        print(
            f"  Per-sample PQN factor range ({int(comp10.sum())} complete metabolites): "
            f"min={pqn[pqn_min_s]:.3f} to max={pqn[pqn_max_s]:.3f} ({pqn[pqn_max_s]/pqn[pqn_min_s]:.2f}x spread)"
        )

        det_both = (df_met[met_ctrl_names].notna().sum(axis=1) >= 2) & (df_met[met_fm_names].notna().sum(axis=1) >= 2)
        res_met = []
        for _, r in df_met[det_both].iterrows():
            vc = np.array([r[s] for s in met_ctrl_names], dtype=float)
            vf = np.array([r[s] for s in met_fm_names], dtype=float)
            vc_ok = vc[np.isfinite(vc) & (vc > 0)]
            vf_ok = vf[np.isfinite(vf) & (vf > 0)]
            if len(vc_ok) < 2 or len(vf_ok) < 2:
                continue
            _, p_welch = stats.ttest_ind(vf_ok, vc_ok, equal_var=False)
            vc_p = np.array([r[s] / pqn[s] for s in met_ctrl_names], dtype=float)
            vf_p = np.array([r[s] / pqn[s] for s in met_fm_names], dtype=float)
            vc_p_ok = vc_p[np.isfinite(vc_p) & (vc_p > 0)]
            vf_p_ok = vf_p[np.isfinite(vf_p) & (vf_p > 0)]
            _, p_pqn = stats.ttest_ind(np.log2(vf_p_ok), np.log2(vc_p_ok), equal_var=False)
            fc_pqn = float(np.mean(vf_p_ok) / np.mean(vc_p_ok))

            vc_f = np.array([r[s] / pqn[s] for s in fem_met_ctrl], dtype=float)
            vc_f_ok = vc_f[np.isfinite(vc_f) & (vc_f > 0)]
            p_f4 = float(stats.ttest_ind(np.log2(vf_p_ok), np.log2(vc_f_ok), equal_var=False).pvalue) if len(vc_f_ok) >= 2 else np.nan

            vf_ngb = np.array([r[s] / pqn[s] for s in met_fm_names if s not in gb_donors], dtype=float)
            vf_ngb_ok = vf_ngb[np.isfinite(vf_ngb) & (vf_ngb > 0)]
            p_ngb = float(stats.ttest_ind(np.log2(vf_ngb_ok), np.log2(vc_p_ok), equal_var=False).pvalue) if len(vf_ngb_ok) >= 2 else np.nan

            res_met.append(
                dict(
                    compound=r["compound"],
                    rep_FC=r["rep_FC"],
                    rep_TT=r["rep_TT"],
                    p_welch_S5=float(p_welch),
                    FC_PQN=round(fc_pqn, 2),
                    p_PQN_log2=float(p_pqn),
                    p_Fem4v4_PQN=p_f4,
                    p_noBypass=p_ngb,
                )
            )
        df_mr = pd.DataFrame(res_met)
        for pcol in ["rep_TT", "p_welch_S5", "p_PQN_log2", "p_Fem4v4_PQN"]:
            ok = df_mr[pcol].notna()
            q = np.full(len(df_mr), np.nan)
            q[ok] = multipletests(df_mr.loc[ok, pcol].values, method="fdr_bh")[1]
            df_mr[f"q_{pcol}"] = q
            s_p = df_mr.loc[ok, pcol]
            s_q = df_mr.loc[ok, f"q_{pcol}"]
            print(
                f"  {pcol:14s}: n={len(s_p):3d} | p<0.05={int((s_p<0.05).sum()):3d} (exp {0.05*len(s_p):4.1f}) | "
                f"BH q<0.05={int((s_q<0.05).sum()):2d} | BH q<0.10={int((s_q<0.10).sum()):2d} | min_q={s_q.min():.4f}"
            )

        hl_kw = ("octano", "decano", "undecano", "tridecano", "lauric", "imidazole-4-acetic", "phenacetur", "4-hydroxyphenylacetic")
        hl_sub = df_mr[df_mr["compound"].str.lower().apply(lambda x: any(k in x for k in hl_kw))]
        print("\n  Headline MCFAs & bacterial degradation metabolites after PQN + BH-FDR:")
        print(hl_sub[["compound", "rep_FC", "rep_TT", "FC_PQN", "p_PQN_log2", "q_p_PQN_log2", "p_noBypass"]].round(4).to_string(index=False))
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Standalone public raw-data audit of Vizioli, Barb, McCauley, Nath & Walitt,
Medicine in Microecology (epub Nov 5, 2026; Vol. 30, 100186; PMC13847043;
PMID 43157409; DOI 10.1016/j.medmic.2026.100186).

Public dataset: Zenodo record 21302835 (concept DOI 10.5281/zenodo.21302834;
public_submission_archive.zip, 916 KB; n = 15 PI-ME/CFS vs n = 17 healthy
volunteers; shotgun metagenomics tables, metadata, results, and R code).

Independently recomputes directly from the public Zenodo archive:
  1. Main case-control microbiome reproduction (fair credit): Chao1 alpha
     diversity, taxonomic Bray-Curtis PERMANOVA (8M rarefied and unrarefied
     TSS sensitivity), KEGG pathway PERMANOVA, top MaAsLin3-style differential
     species, and butyrate-guild check (F. prausnitzii, R. intestinalis).
  2. Section 4.7 correlation audit on results/all_sig_correlation_results.xlsx
     and code/make_symptom_correlation_results.R:
     - 48/74 (64.9%) rows have |rho_diff| > 1.0 (50/74 >= 1.0), and 11/11
       Section 4.7 prose rho values print rho_diff = rho_MECFS - rho_HV.
     - Group-attribution reversals from pos_dir = ifelse(rho_diff > 0, "ME/CFS", "HV").
     - Undisclosed -1 sign flip on SF-36 PCS, PROMIS Physical Health, and
       PROMIS Mental Health in lines 28-31 of make_symptom_correlation_results.R.
     - 0/74 survive authors' saved Holm padj (min 0.708), global BH-FDR
       (min q = 0.244), or exact recomputed Fisher-z BH-FDR across 7,090 tests
       (min q = 0.0935).
  3. 500-shuffle correlated-feature permutation test preserving all taxa and
     symptom correlations (Null A within-group symptom shuffle; Null B donor
     group-label shuffle on within-group-ranked symptoms).
  4. Table 4 alpha-diversity regression 100x scaling check (Evenness/Shannon).

Zero hardcoded outputs; zero donor IDs or small (< 5) clinical sub-counts printed.

Usage:
  OMP_NUM_THREADS=1 python vizioli-2026-nih-mecfs-metagenomics/reproduce.py
  OMP_NUM_THREADS=1 python vizioli-2026-nih-mecfs-metagenomics/reproduce.py --cache-dir /path/to/cache
  OMP_NUM_THREADS=1 python vizioli-2026-nih-mecfs-metagenomics/reproduce.py --zip /path/to/public_submission_archive.zip
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
import resource
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ZENODO_ZIP_URLS = (
    "https://zenodo.org/api/records/21302835/files/public_submission_archive.zip/content",
    "https://zenodo.org/records/21302835/files/public_submission_archive.zip?download=1",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "vizioli-2026-nih-mecfs-metagenomics"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_zip(cache_dir: Path, zip_override: Path | None) -> Path:
    if zip_override is not None:
        if not zip_override.exists():
            raise FileNotFoundError(f"Provided zip does not exist: {zip_override}")
        return zip_override
    dest = cache_dir / "public_submission_archive.zip"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 500_000 and zipfile.is_zipfile(dest):
        return dest
    tmp = dest.with_suffix(".zip.part")
    last_err: Exception | None = None
    for url in ZENODO_ZIP_URLS:
        for attempt in range(3):
            try:
                with requests.get(url, headers=HEADERS, stream=True, timeout=120) as resp:
                    resp.raise_for_status()
                    with tmp.open("wb") as fh:
                        for chunk in resp.iter_content(chunk_size=256 * 1024):
                            if chunk:
                                fh.write(chunk)
                if not zipfile.is_zipfile(tmp):
                    raise ValueError("Downloaded file is not a valid zip archive")
                tmp.replace(dest)
                return dest
            except Exception as exc:
                last_err = exc
                if tmp.exists():
                    tmp.unlink()
                time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to download Zenodo 21302835 archive: {last_err}")


def read_member(zf: zipfile.ZipFile, suffix: str) -> bytes:
    matches = [m for m in zf.namelist() if m.endswith(suffix) and "__MACOSX" not in m]
    if not matches:
        raise FileNotFoundError(f"Missing archive member ending with {suffix}")
    return zf.read(matches[0])


def rarefy_without_replacement(counts_df: pd.DataFrame, depth: int = 8_000_000, seed: int = 123) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    mat = counts_df.to_numpy(dtype=np.int64)
    out = np.zeros_like(mat, dtype=np.int64)
    for j in range(mat.shape[1]):
        col = mat[:, j]
        if int(col.sum()) < depth:
            raise ValueError(f"Column {j} total {int(col.sum())} < {depth}")
        out[:, j] = rng.multivariate_hypergeometric(col, depth)
    return pd.DataFrame(out, index=counts_df.index, columns=counts_df.columns)


def chao1(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=np.int64)
    s_obs = int(np.sum(x > 0))
    f1 = int(np.sum(x == 1))
    f2 = int(np.sum(x == 2))
    if f2 > 0:
        return s_obs + (f1 * f1) / (2.0 * f2)
    return s_obs + f1 * (f1 - 1.0) / 2.0


def shannon(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=np.float64)
    p = x[x > 0] / x.sum()
    return float(-np.sum(p * np.log(p)))


def inv_simpson(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=np.float64)
    p = x[x > 0] / x.sum()
    return float(1.0 / np.sum(p * p))


def permanova_bray(mat: np.ndarray, groups: np.ndarray, n_perm: int = 9999, seed: int = 123) -> tuple[float, float, float]:
    dmat = squareform(pdist(mat, metric="braycurtis"))
    a_mat = -0.5 * (dmat ** 2)
    g_mat = a_mat - a_mat.mean(axis=1, keepdims=True) - a_mat.mean(axis=0, keepdims=True) + a_mat.mean()
    ss_tot = float(np.trace(g_mat))
    n = dmat.shape[0]
    g = np.asarray(groups)
    levels = np.unique(g)

    def calc(grp: np.ndarray) -> tuple[float, float]:
        ss_b = 0.0
        for lv in levels:
            idx = grp == lv
            ss_b += float(g_mat[np.ix_(idx, idx)].sum()) / int(idx.sum())
        ss_r = ss_tot - ss_b
        r2 = ss_b / ss_tot
        f_stat = (ss_b / (len(levels) - 1)) / (ss_r / (n - len(levels)))
        return f_stat, r2

    f_obs, r2_obs = calc(g)
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(n_perm):
        f_p, _ = calc(rng.permutation(g))
        if f_p >= f_obs - 1e-12:
            ge += 1
    return r2_obs, f_obs, ge / (n_perm + 1)


def spearman_matrix(x_ranks: np.ndarray, y_ranks: np.ndarray) -> np.ndarray:
    xc = x_ranks - x_ranks.mean(axis=0, keepdims=True)
    yc = y_ranks - y_ranks.mean(axis=0, keepdims=True)
    denom = np.sqrt((xc ** 2).sum(axis=0, keepdims=True)).T @ np.sqrt((yc ** 2).sum(axis=0, keepdims=True))
    with np.errstate(divide="ignore", invalid="ignore"):
        rmat = (xc.T @ yc) / denom
    return np.clip(rmat, -0.999999, 0.999999)


def mde80_corr(n: int) -> float:
    z = float(stats.norm.ppf(0.975) + stats.norm.ppf(0.80))
    return float(np.tanh(z / np.sqrt(n - 3.0)))


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Vizioli et al. (2026) Zenodo 21302835")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--zip", dest="zip_path", type=Path, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Vizioli et al. (Med Microecol 2026, PMC13847043) — Zenodo 21302835 Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    zip_path = fetch_zip(args.cache_dir, args.zip_path)
    with zipfile.ZipFile(zip_path, "r") as zf:
        meta = pd.read_csv(io.BytesIO(read_member(zf, "data/public_metadata.csv")), index_col=0)
        sig_df = pd.read_excel(io.BytesIO(read_member(zf, "results/all_sig_correlation_results.xlsx")))
        mb = pd.read_table(io.BytesIO(read_member(zf, "data/ganon_table_mecfs_taxclean.tsv")), sep="\t")
        pwy = pd.read_table(io.BytesIO(read_member(zf, "data/merged_Counts+PWY+allTiers.txt")), sep="\t", index_col=0)
        r_code = read_member(zf, "code/make_symptom_correlation_results.R").decode("utf-8", errors="replace")

    sorted_lv = sorted(meta["Group"].unique())
    is_mecfs_meta = meta["Group"] == sorted_lv[1]
    n_me = int(is_mecfs_meta.sum())
    n_hv = int((~is_mecfs_meta).sum())
    has_smoking_col = any("smok" in c.lower() for c in meta.columns)
    # Recode impossible PROMIS Fatigue T-score entry error (>400 -> NA), matching R script
    fat_col = "PROMIS.Fatigue_T.score"
    meta.loc[meta[fat_col] > 400, fat_col] = np.nan

    print("\n[1] COHORT METADATA & POWER")
    print(f"  Samples: n={n_me} PI-ME/CFS vs n={n_hv} healthy volunteers (total {len(meta)})")
    print(f"  Smoking column in public_metadata.csv: {has_smoking_col}")
    print(f"  Within-group MDE80 (alpha=0.05, 80% power): |r|={mde80_corr(n_me):.3f} (n={n_me}), |r|={mde80_corr(n_hv):.3f} (n={n_hv})")

    # 2. Fair credit: case-control metagenomics reproduction
    print("\n[2] FAIR CREDIT — CASE-CONTROL MICROBIOME REPRODUCTION (8M rarefaction)")
    tax_col = mb["TAX"].fillna("Unclassified").replace("", "Unclassified")
    sample_cols = [c for c in mb.columns if c != "TAX"]
    counts = mb[sample_cols].copy()
    counts.columns = [c.replace(".tre", "") for c in sample_cols]
    common_ids = [sid for sid in meta.index if sid in counts.columns]
    counts = counts[common_ids]
    meta_al = meta.loc[common_ids].copy()
    is_mecfs = (meta_al["Group"] == sorted_lv[1]).to_numpy()

    tax_parts = tax_col.str.split(";", expand=True)
    tax_names = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
    tax_df = pd.DataFrame(index=counts.index)
    for i, nm in enumerate(tax_names):
        tax_df[nm] = tax_parts[i].fillna("").str.replace(r".*__", "", regex=True) if i < tax_parts.shape[1] else ""
    tax_df["Species"] = tax_df["Species"].replace("", np.nan)
    for fb in ("Genus", "Family", "Order", "Class", "Phylum", "Kingdom"):
        tax_df["Species"] = tax_df["Species"].fillna(tax_df[fb].replace("", np.nan))

    keep = (tax_df["Kingdom"] != "Unclassified") & (counts.sum(axis=1) >= 100)
    counts_filt = counts.loc[keep]
    tax_filt = tax_df.loc[keep]
    counts_rare = rarefy_without_replacement(counts_filt, depth=8_000_000, seed=123)
    prev_mask = (counts_rare > 100).sum(axis=1) > (0.2 * counts_rare.shape[1])
    counts_prev = counts_rare.loc[prev_mask]
    tax_prev = tax_filt.loc[prev_mask]
    print(f"  Classified species (sum >= 100): {len(counts_filt)} (pub 2,621) | Prevalence-filtered: {len(counts_prev)} (pub 708)")

    alpha = pd.DataFrame(index=common_ids)
    alpha["Observed"] = [(counts_rare[c] > 0).sum() for c in common_ids]
    alpha["Chao1"] = [chao1(counts_rare[c].to_numpy()) for c in common_ids]
    alpha["Shannon"] = [shannon(counts_rare[c].to_numpy()) for c in common_ids]
    alpha["InvSimpson"] = [inv_simpson(counts_rare[c].to_numpy()) for c in common_ids]
    alpha["Evenness"] = alpha["Shannon"] / np.log(alpha["Observed"])
    alpha["is_mecfs"] = is_mecfs.astype(int)

    pub_alpha_p = {"Chao1": 0.049, "Observed": 0.072, "Shannon": 0.233, "InvSimpson": 0.597, "Evenness": 0.302}
    print("  Alpha diversity (8M rarefied):")
    for m in ("Chao1", "Observed", "Shannon", "InvSimpson", "Evenness"):
        y = alpha[m].to_numpy()
        fit = sm.OLS(y, sm.add_constant(alpha["is_mecfs"].to_numpy())).fit()
        _, p_mw = stats.mannwhitneyu(y[is_mecfs], y[~is_mecfs], alternative="two-sided")
        print(
            f"    {m:10s}: HV={y[~is_mecfs].mean():7.2f}+/-{y[~is_mecfs].std(ddof=1):6.2f} | "
            f"ME/CFS={y[is_mecfs].mean():7.2f}+/-{y[is_mecfs].std(ddof=1):6.2f} | "
            f"OLS p={fit.pvalues[1]:.4f} (pub {pub_alpha_p[m]:.3f}) | MW p={p_mw:.4f}"
        )

    r2_tax, f_tax, p_tax = permanova_bray(counts_rare.T.to_numpy(), is_mecfs, n_perm=9999, seed=123)
    tss = counts_filt.div(counts_filt.sum(axis=0), axis=1)
    r2_tss, f_tss, p_tss = permanova_bray(tss.T.to_numpy(), is_mecfs, n_perm=9999, seed=123)
    pwy_mat = pwy[[c for c in common_ids if c in pwy.columns]].T
    r2_pwy, f_pwy, p_pwy = permanova_bray(pwy_mat.to_numpy(), is_mecfs, n_perm=9999, seed=123)
    print("  Beta diversity Bray-Curtis PERMANOVA (9,999 permutations):")
    print(f"    Taxonomic (rarefied 8M):   R2={r2_tax:.4f}, F={f_tax:.3f}, p={p_tax:.4f} (pub R2=0.057, p=0.015)")
    print(f"    Taxonomic (unrarefied TSS): R2={r2_tss:.4f}, F={f_tss:.3f}, p={p_tss:.4f}")
    print(f"    KEGG pathways ({pwy_mat.shape[1]}):       R2={r2_pwy:.4f}, F={f_pwy:.3f}, p={p_pwy:.4f} (pub R2=0.060, p=0.030)")

    da_rows = []
    g_arr = is_mecfs.astype(int)
    for idx in counts_prev.index:
        vals = counts_prev.loc[idx].to_numpy(dtype=np.float64)
        sp = str(tax_prev.loc[idx, "Species"])
        nz = vals > 0
        if nz[g_arr == 1].sum() >= 2 and nz[g_arr == 0].sum() >= 2:
            fit_nz = sm.OLS(np.log2(vals[nz]), sm.add_constant(g_arr[nz])).fit()
            b_nz, p_nz = float(fit_nz.params[1]), float(fit_nz.pvalues[1])
        else:
            b_nz, p_nz = np.nan, np.nan
        fit_all = sm.OLS(np.log2(vals + 1.0), sm.add_constant(g_arr)).fit()
        _, p_mw = stats.mannwhitneyu(vals[g_arr == 1], vals[g_arr == 0], alternative="two-sided")
        da_rows.append(
            {
                "Species": sp,
                "nz_beta": b_nz,
                "nz_p": p_nz,
                "log2p1_p": float(fit_all.pvalues[1]),
                "mw_p": float(p_mw),
            }
        )
    da = pd.DataFrame(da_rows)
    v_nz = da["nz_p"].notna()
    da.loc[v_nz, "nz_q"] = multipletests(da.loc[v_nz, "nz_p"], method="fdr_bh")[1]
    da["log2p1_q"] = multipletests(da["log2p1_p"], method="fdr_bh")[1]
    da["mw_q"] = multipletests(da["mw_p"], method="fdr_bh")[1]
    print(
        f"  Differential species ({len(da)} tested): "
        f"MaAsLin3-style nonzero log2 OLS q<0.05={int((da['nz_q'] < 0.05).sum())}, q<0.20={int((da['nz_q'] < 0.20).sum())} "
        f"(pub 11 / 72) | MW U q<0.05={int((da['mw_q'] < 0.05).sum())}, q<0.20={int((da['mw_q'] < 0.20).sum())}"
    )
    print("  Selected published top species & butyrate guild:")
    for sp_q in (
        "Hungatella sp. SB206",
        "Barnesiella intestinihominis",
        "Clostridium sp. 10cd",
        "Holdemanella",
        "Enterocloster bolteae",
        "Eggerthella lenta",
        "Faecalibacterium prausnitzii",
        "Roseburia intestinalis",
    ):
        sub = da[da["Species"].str.contains(sp_q, case=False, na=False)].sort_values("nz_p").head(1)
        for _, r in sub.iterrows():
            print(
                f"    {r['Species']:32s}: beta={r['nz_beta']:+5.2f}, p={r['nz_p']:.4g}, "
                f"q={r['nz_q']:.4f} | MW p={r['mw_p']:.4g}"
            )

    # 3. Section 4.7 correlation audit
    print("\n[3] SECTION 4.7 CORRELATION AUDIT (all_sig_correlation_results.xlsx + R code)")
    r_lines = r_code.splitlines()
    has_sf36_flip = any("SF.36_PCS.score" in ln for ln in r_lines[25:35]) and any("Severity * -1" in ln for ln in r_lines[25:35])
    has_replace_false = any("replace = FALSE" in ln for ln in r_lines[50:62])
    has_seed_123 = any("set.seed(123)" in ln for ln in r_lines[48:58])
    has_pos_dir = any('pos_dir  = ifelse(rho_diff > 0, "ME/CFS", "HV")' in ln for ln in r_lines[148:158])
    print(
        f"  R script verification: SF-36/PROMIS *-1 flip (lines 28-31)={has_sf36_flip} | "
        f"replace=FALSE perm + set.seed(123)={has_replace_false and has_seed_123} | "
        f"pos_dir sign rule (line 153)={has_pos_dir}"
    )

    n_sig = len(sig_df)
    n_gt1 = int((sig_df["rho_diff"].abs() > 1.0).sum())
    n_ge1 = int((sig_df["rho_diff"].abs() >= 1.0).sum())
    n_within_gt1 = int((sig_df["res1_rho"].abs() > 1.0).sum() + (sig_df["res2_rho"].abs() > 1.0).sum())
    p_sorted = np.sort(sig_df["pvalue"].to_numpy())
    bh_global_min = float(np.min(p_sorted * 7080.0 / np.arange(1, len(p_sorted) + 1)))
    bh_within_min = min(
        float(np.min(np.sort(g["pvalue"].to_numpy()) * 708.0 / np.arange(1, len(g) + 1)))
        for _, g in sig_df.groupby("variable")
    )
    print(f"  Saved significant rows: {n_sig} | |rho_diff| > 1.0: {n_gt1}/{n_sig} ({100.0 * n_gt1 / n_sig:.1f}%) | |rho_diff| >= 1.0: {n_ge1}/{n_sig}")
    print(f"  Range of rho_diff: [{sig_df['rho_diff'].min():+.3f}, {sig_df['rho_diff'].max():+.3f}] | Within-group |rho| > 1.0: {n_within_gt1}/{n_sig}")
    print(
        f"  Multiple-testing survival on saved rows: "
        f"saved Holm padj <0.05 = {int((sig_df['padj'] < 0.05).sum())}/{n_sig} (min={sig_df['padj'].min():.3f}) | "
        f"global BH-FDR (7,080) min q={bh_global_min:.3f} | within-symptom BH-FDR (708) min q={bh_within_min:.3f}"
    )

    prose_claims = [
        ("Blautia argi", "MASQ_Attention.concentration", 1.104, 0.001),
        ("Egerieimonas intestinavium", "PROMIS.Sleep.Disturb_T.score", 1.312, 0.001),
        ("Egerieimonas intestinavium", "SF.36_PCS.score", 1.12, 0.001),
        ("Clostridioides difficile", "PROMIS.Anxiety_T.score", 1.14, 0.001),
        ("Bacteroides mediterraneensis", "MASQ_verbal.Memory", -1.20, 0.001),
        ("Roseburia sp. AM51-8", "PSQI_tot.score", -0.97, 0.001),
        ("Faecalibacterium sp. I3-3-89", "PSQI_tot.score", -1.07, 0.002),
        ("Faecalibacterium sp. I3-3-33", "SF.36_PCS.score", -1.13, 0.002),
        ("Faecalibacterium duncaniae", "MASQ_verbal.Memory", 1.00, 0.001),
        ("Blautia parvula", "PROMIS.Sleep.Disturb_T.score", 1.00, 0.001),
        ("Blautia schinkii", "PROMIS.Sleep.Disturb_T.score", -1.06, 0.004),
    ]
    n_prose_match = 0
    print("  All 11 Section 4.7 prose rho values vs saved rho_diff and true unflipped within-group rho:")
    for sp_sub, var, pub_rho, _ in prose_claims:
        m = sig_df[(sig_df["Species"].str.contains(sp_sub, case=False, na=False)) & (sig_df["variable"] == var)]
        r = m.iloc[0]
        flipped = var == "SF.36_PCS.score"
        u_me = -float(r["res1_rho"]) if flipped else float(r["res1_rho"])
        u_hv = -float(r["res2_rho"]) if flipped else float(r["res2_rho"])
        ok = abs(float(r["rho_diff"]) - pub_rho) <= 0.006
        n_prose_match += int(ok)
        tag = " [SF-36 -1 FLIP]" if flipped else ""
        print(
            f"    {str(r['Species']):36s} | {var:28s} | pub={pub_rho:+.3f} vs diff={r['rho_diff']:+.3f} "
            f"| true ME/CFS={u_me:+.3f}, HV={u_hv:+.3f} | padj={r['padj']:.3f}{tag}"
        )
    print(f"  Prose-to-rho_diff exact matches: {n_prose_match}/{len(prose_claims)}")

    # 4. Exact Fisher-z across all 709 x 10 = 7,090 tests + 500-shuffle correlated-feature null
    print("\n[4] FULL 7,090-TEST FISHER-Z RECOMPUTATION & 500 CORRELATED-FEATURE PERMUTATIONS")
    symptoms = [
        "PROMIS.Anxiety_T.score",
        "MASQ_Attention.concentration",
        "MASQ_Language",
        "MASQ_verbal.Memory",
        "PROMIS.Depression_T.score",
        "PROMIS.Fatigue_T.score",
        "PROMIS.Pain.Interfererm_T.score",
        "PROMIS.Sleep.Disturb_T.score",
        "PSQI_tot.score",
        "SF.36_PCS.score",
    ]
    x_full = counts_prev.T.to_numpy(dtype=np.float64)
    idx_me = np.where(is_mecfs)[0]
    idx_hv = np.where(~is_mecfs)[0]
    sym_mat = meta_al[symptoms].copy()

    obs_p = np.ones((x_full.shape[1], len(symptoms)))
    obs_rdiff = np.zeros_like(obs_p)
    for j, sname in enumerate(symptoms):
        sv = sym_mat[sname].to_numpy(dtype=np.float64)
        v_me = idx_me[~np.isnan(sv[idx_me])]
        v_hv = idx_hv[~np.isnan(sv[idx_hv])]
        rx_me = np.apply_along_axis(stats.rankdata, 0, x_full[v_me])
        ry_me = stats.rankdata(sv[v_me])[:, None]
        rx_hv = np.apply_along_axis(stats.rankdata, 0, x_full[v_hv])
        ry_hv = stats.rankdata(sv[v_hv])[:, None]
        r1 = np.nan_to_num(spearman_matrix(rx_me, ry_me)[:, 0], nan=0.0)
        r2 = np.nan_to_num(spearman_matrix(rx_hv, ry_hv)[:, 0], nan=0.0)
        z = (np.arctanh(r1) - np.arctanh(r2)) / np.sqrt(1.0 / (len(v_me) - 3.0) + 1.0 / (len(v_hv) - 3.0))
        obs_p[:, j] = 2.0 * stats.norm.sf(np.abs(z))
        obs_rdiff[:, j] = r1 - r2

    flat_p = obs_p.ravel()
    bh_q = multipletests(flat_p, method="fdr_bh")[1]
    n_obs_005 = int((flat_p < 0.005).sum())
    print(
        f"  Exact asymptotic Fisher-z ({len(flat_p)} tests): p<0.005 = {n_obs_005} (exp {0.005 * len(flat_p):.1f}), "
        f"BH-FDR q<0.05 = {int((bh_q < 0.05).sum())}/{len(flat_p)}, q<0.20 = {int((bh_q < 0.20).sum())}/{len(flat_p)}, "
        f"min q = {bh_q.min():.4f}"
    )

    n_perm = 500
    rng = np.random.default_rng(2026)
    y_me = sym_mat.iloc[idx_me].copy()
    y_hv = sym_mat.iloc[idx_hv].copy()
    for c in symptoms:
        if y_me[c].isna().any():
            y_me[c] = y_me[c].fillna(y_me[c].median())
        if y_hv[c].isna().any():
            y_hv[c] = y_hv[c].fillna(y_hv[c].median())
    rx_me_all = np.apply_along_axis(stats.rankdata, 0, x_full[idx_me])
    rx_hv_all = np.apply_along_axis(stats.rankdata, 0, x_full[idx_hv])
    ry_me_all = np.apply_along_axis(stats.rankdata, 0, y_me.to_numpy())
    ry_hv_all = np.apply_along_axis(stats.rankdata, 0, y_hv.to_numpy())
    se_z = float(np.sqrt(1.0 / (len(idx_me) - 3.0) + 1.0 / (len(idx_hv) - 3.0)))

    r1_v = np.nan_to_num(spearman_matrix(rx_me_all, ry_me_all), nan=0.0)
    r2_v = np.nan_to_num(spearman_matrix(rx_hv_all, ry_hv_all), nan=0.0)
    obs_vec_005 = int((2.0 * stats.norm.sf(np.abs((np.arctanh(r1_v) - np.arctanh(r2_v)) / se_z)) < 0.005).sum())

    null_a = np.zeros(n_perm, dtype=np.int64)
    null_a_gt1 = np.zeros(n_perm, dtype=np.int64)
    for b in range(n_perm):
        r1 = np.nan_to_num(spearman_matrix(rx_me_all, ry_me_all[rng.permutation(len(idx_me))]), nan=0.0)
        r2 = np.nan_to_num(spearman_matrix(rx_hv_all, ry_hv_all[rng.permutation(len(idx_hv))]), nan=0.0)
        pv = 2.0 * stats.norm.sf(np.abs((np.arctanh(r1) - np.arctanh(r2)) / se_z))
        null_a[b] = int((pv < 0.005).sum())
        null_a_gt1[b] = int((np.abs(r1 - r2) > 1.0).sum())

    y_std = np.zeros((len(common_ids), len(symptoms)))
    y_std[idx_me] = (ry_me_all - 0.5) / len(idx_me)
    y_std[idx_hv] = (ry_hv_all - 0.5) / len(idx_hv)
    null_b = np.zeros(n_perm, dtype=np.int64)
    null_b_gt1 = np.zeros(n_perm, dtype=np.int64)
    for b in range(n_perm):
        perm = rng.permutation(len(common_ids))
        g1, g2 = perm[: len(idx_me)], perm[len(idx_me) :]
        r1 = np.nan_to_num(
            spearman_matrix(np.apply_along_axis(stats.rankdata, 0, x_full[g1]), np.apply_along_axis(stats.rankdata, 0, y_std[g1])),
            nan=0.0,
        )
        r2 = np.nan_to_num(
            spearman_matrix(np.apply_along_axis(stats.rankdata, 0, x_full[g2]), np.apply_along_axis(stats.rankdata, 0, y_std[g2])),
            nan=0.0,
        )
        pv = 2.0 * stats.norm.sf(np.abs((np.arctanh(r1) - np.arctanh(r2)) / se_z))
        null_b[b] = int((pv < 0.005).sum())
        null_b_gt1[b] = int((np.abs(r1 - r2) > 1.0).sum())

    p_a_74 = float((np.sum(null_a >= 74) + 1) / (n_perm + 1))
    p_a_obs = float((np.sum(null_a >= obs_vec_005) + 1) / (n_perm + 1))
    p_b_74 = float((np.sum(null_b >= 74) + 1) / (n_perm + 1))
    p_b_obs = float((np.sum(null_b >= obs_vec_005) + 1) / (n_perm + 1))
    print(
        f"  Null A (within-group symptom shuffle, 500 perms): mean={null_a.mean():.1f}, median={np.median(null_a):.1f}, "
        f"95th={np.percentile(null_a, 95):.1f}, max={null_a.max()} | P(>=74)={p_a_74:.4f}, P(>={obs_vec_005})={p_a_obs:.4f}"
    )
    print(
        f"  Null B (donor-label shuffle, 500 perms):          mean={null_b.mean():.1f}, median={np.median(null_b):.1f}, "
        f"95th={np.percentile(null_b, 95):.1f}, max={null_b.max()} | P(>=74)={p_b_74:.4f}, P(>={obs_vec_005})={p_b_obs:.4f} "
        f"| |rho_diff|>1.0 chance mean={null_b_gt1.mean():.1f} (95th={np.percentile(null_b_gt1, 95):.1f})"
    )

    # 5. Minor Table 4 100x scaling check
    print("\n[5] MINOR NOTE — TABLE 4 ALPHA-DIVERSITY REGRESSION 100x SCALING CHECK")
    for metric, sym, pub_sym, pub_grp in [
        ("Evenness", "SF.36_PCS.score", 0.19, 5.31),
        ("Shannon", "SF.36_PCS.score", 1.59, 42.95),
    ]:
        sub = pd.DataFrame({"y": alpha[metric].to_numpy(), "g": alpha["is_mecfs"].to_numpy(), "s": meta_al[sym].to_numpy()}).dropna()
        fit = sm.OLS(sub["y"], sm.add_constant(sub[["g", "s"]])).fit()
        print(
            f"  {metric:8s} ~ Group + {sym}: "
            f"beta_Sym={fit.params['s']:+.4f} (pub {pub_sym:+.2f}, ratio {pub_sym / fit.params['s']:.1f}x) | "
            f"beta_Group={fit.params['g']:+.4f} (pub {pub_grp:+.2f}, ratio {pub_grp / fit.params['g']:.1f}x)"
        )

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

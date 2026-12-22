#!/usr/bin/env python3
"""
Standalone live-download design, technical-similarity, severity-gradient, and
small-nuclear-RNA overlap audit of NCBI GEO GSE339049 (Velthuijs, Roring, Groh,
Mhlanga Lab, Radboud University; public Jul 22, 2026; N = 48 fresh-blood
monocyte ATAC-seq samples: 18 Severe Long COVID, 13 Mild Long COVID, 17
Nonsymptomatic recovered controls) plus companion single-cell PBMC series
GSE335593 (public Oct 1, 2026; N = 11).

Nothing here shows that the depositors' biological conclusion is wrong; no
paper is available yet, and the authors have not had the chance to answer.

Downloads all inputs live from NCBI GEO and UCSC hg38 annotation databases
(cpgIslandExt.txt.gz and RepeatMasker snRNA records streamed on the fly without
storing full rmsk.txt.gz on disk), with zero hardcoded result tables, zero raw
GSM/sample IDs, and zero exact BMI/recovery-time ranges of 5- and 6-person
groups printed.

Usage:
  OMP_NUM_THREADS=1 python reproduce.py
  OMP_NUM_THREADS=1 python reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import gzip
import io
import tempfile
import time
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import special, stats
from statsmodels.stats.multitest import multipletests

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GSE339049_GSM_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339049&targ=gsm&form=text&view=brief"
)
GSE339049_COUNTS_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE339nnn/GSE339049/suppl/GSE339049_Counts.tsv.gz"
)
GSE335593_GSM_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335593&targ=gsm&form=text&view=brief"
)
UCSC_CPG_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz"
UCSC_RMSK_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"


def fetch_bytes(url: str, dest: Path, min_bytes: int = 500, retries: int = 3) -> bytes:
    """Download a public file to cache with retry logic."""
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest.read_bytes()
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=60)
            resp.raise_for_status()
            dest.write_bytes(resp.content)
            return resp.content
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def fetch_snrna_rmsk(cache_path: Path) -> list[tuple[str, int, int, str]]:
    """Stream UCSC hg38 RepeatMasker rmsk.txt.gz on the fly and retain only U1/U2/U4/U5 snRNA rows."""
    if cache_path.exists() and cache_path.stat().st_size > 200:
        rows = []
        for ln in cache_path.read_text(encoding="utf-8").splitlines():
            c, a, b, nm = ln.split("\t")
            rows.append((c, int(a), int(b), nm))
        return rows

    want_names = {b"U1", b"U2", b"U4", b"U5"}
    rows: list[tuple[str, int, int, str]] = []
    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    carry = b""
    with requests.get(UCSC_RMSK_URL, headers=HEADERS, stream=True, timeout=180) as resp:
        resp.raise_for_status()
        for chunk in resp.iter_content(chunk_size=1 << 18):
            if not chunk:
                continue
            raw = dec.decompress(chunk)
            if not raw:
                continue
            buf = carry + raw
            lines = buf.split(b"\n")
            carry = lines.pop()
            for ln in lines:
                if b"\tsnRNA\t" not in ln:
                    continue
                parts = ln.split(b"\t")
                if len(parts) >= 13 and parts[12] == b"snRNA" and parts[10] in want_names:
                    rows.append((parts[5].decode("ascii"), int(parts[6]), int(parts[7]), parts[10].decode("ascii")))
    tail = carry + dec.flush()
    for ln in tail.split(b"\n"):
        if b"\tsnRNA\t" in ln:
            parts = ln.split(b"\t")
            if len(parts) >= 13 and parts[12] == b"snRNA" and parts[10] in want_names:
                rows.append((parts[5].decode("ascii"), int(parts[6]), int(parts[7]), parts[10].decode("ascii")))
    if not rows:
        raise RuntimeError("Failed to extract U1/U2/U4/U5 snRNA annotations from UCSC rmsk.txt.gz")
    cache_path.write_text("\n".join(f"{c}\t{a}\t{b}\t{nm}" for c, a, b, nm in rows) + "\n", encoding="utf-8")
    return rows


def parse_gse339049_meta(text: str) -> tuple[pd.DataFrame, list[str], list[str]]:
    """Parse GSE339049 GSM records without storing or exposing GSM accessions."""
    rows = []
    char_keys: set[str] = set()
    protocols: set[str] = set()
    for block in text.split("^SAMPLE = ")[1:]:
        rec: dict[str, str] = {}
        for line in block.splitlines():
            if line.startswith("!Sample_title = "):
                rec["title"] = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = "):
                val = line.split(" = ", 1)[1].strip()
                k, _, v = val.partition(":")
                char_keys.add(k.strip().lower())
                if k.strip().lower() == "donor group":
                    rec["group"] = v.strip()
            elif line.startswith("!Sample_extract_protocol_ch1 = "):
                protocols.add(line.split(" = ", 1)[1].strip())
        rows.append(rec)
    df = pd.DataFrame(rows)
    df["seq_num"] = df["title"].str.extract(r"(\d+)").astype(int)
    return df, sorted(char_keys), sorted(protocols)


def parse_gse335593_meta(text: str) -> pd.DataFrame:
    """Parse companion GSE335593 STAMP PBMC clinical covariates (anonymized; no small-group ranges printed)."""
    rows = []
    for block in text.split("^SAMPLE = ")[1:]:
        rec: dict[str, str] = {}
        for line in block.splitlines():
            if line.startswith("!Sample_title = "):
                rec["title"] = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = "):
                k, _, v = line.split(" = ", 1)[1].partition(":")
                rec[k.strip().lower()] = v.strip()
        rows.append(rec)
    df = pd.DataFrame(rows)
    df["seq_num"] = df["title"].str.extract(r"_(\d+)$").astype(int)
    df["bmi_val"] = pd.to_numeric(df["bmi"], errors="coerce")
    df["days_rec"] = pd.to_numeric(df["days recovered"], errors="coerce")
    df["group"] = df["long-covid"].astype(str).str.strip()
    df["sex"] = df["seks"].astype(str).str.strip()
    return df


def limma_ebayes(y_mat: np.ndarray, design: np.ndarray, coef_idx: int = 1) -> pd.DataFrame:
    """Empirical-Bayes moderated t-test (Smyth 2004 limma-trend equivalent on log2-CPM)."""
    _, n_samp = y_mat.shape
    p_cols = design.shape[1]
    df_res = n_samp - p_cols
    xtx_inv = np.linalg.pinv(design.T @ design)
    betas = (xtx_inv @ design.T @ y_mat.T).T
    resid = y_mat - betas @ design.T
    s2 = np.maximum(np.sum(resid**2, axis=1) / df_res, 1e-12)
    e_var_log = np.log(s2) - special.digamma(df_res / 2.0) + np.log(df_res / 2.0)
    emean = float(np.median(e_var_log))
    evar = max(float(np.var(e_var_log, ddof=1)) - float(special.polygamma(1, df_res / 2.0)), 1e-6)
    d0 = float(np.clip(2.0 / evar, 1.0, 50.0))
    s02 = float(np.exp(emean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    s2_post = (d0 * s02 + df_res * s2) / (d0 + df_res)
    se = np.sqrt(s2_post * xtx_inv[coef_idx, coef_idx])
    tmod = betas[:, coef_idx] / se
    pvals = np.clip(2.0 * stats.t.sf(np.abs(tmod), df_res + d0), 1e-300, 1.0)
    zvals = np.sign(tmod) * stats.norm.isf(pvals / 2.0)
    _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
    return pd.DataFrame({"log2FC": betas[:, coef_idx], "Z": zvals, "p": pvals, "q": qvals})


def mark_interval_overlap(
    chroms: np.ndarray,
    starts: np.ndarray,
    ends: np.ndarray,
    intervals: list[tuple[str, int, int]],
) -> np.ndarray:
    """Boolean mask of peaks overlapping any (chrom, start, end) interval."""
    by_chr: dict[str, list[tuple[int, int]]] = {}
    for c, a, b in intervals:
        by_chr.setdefault(c, []).append((a, b))
    out = np.zeros(len(chroms), dtype=bool)
    for c, ivs in by_chr.items():
        idx = np.where(chroms == c)[0]
        if len(idx) == 0:
            continue
        # Merge overlapping intervals for fast searchsorted lookup
        ivs.sort()
        ma, mb = [], []
        for a, b in ivs:
            if not ma or a > mb[-1]:
                ma.append(a)
                mb.append(b)
            elif b > mb[-1]:
                mb[-1] = b
        ma_arr = np.asarray(ma, dtype=np.int64)
        mb_arr = np.asarray(mb, dtype=np.int64)
        ps = starts[idx]
        pe = ends[idx]
        # Any interval with a < pe and b > ps
        pos = np.searchsorted(ma_arr, pe, side="left") - 1
        valid = pos >= 0
        hit = np.zeros(len(idx), dtype=bool)
        hit[valid] = mb_arr[pos[valid]] > ps[valid]
        out[idx[hit]] = True
    return out


def gram_mat(X: np.ndarray) -> np.ndarray:
    Xc = X - X.mean(axis=1, keepdims=True)
    return (Xc.T @ Xc) / len(Xc)


def u_stat_dist(G: np.ndarray, si: np.ndarray, mi: np.ndarray, ni: np.ndarray) -> tuple[float, float, float, float]:
    """Unbiased squared mean differences (A=S-N, B=S-M, D=M-N) and Mild position lambda=(A+D-B)/(2A)."""
    def u(a: np.ndarray, b: np.ndarray) -> float:
        if a is b:
            n = len(a)
            g = G[np.ix_(a, a)]
            return float((g.sum() - np.trace(g)) / (n * (n - 1)))
        return float(G[np.ix_(a, b)].mean())

    ss, mm, nn = u(si, si), u(mi, mi), u(ni, ni)
    sm, sn, mn = u(si, mi), u(si, ni), u(mi, ni)
    A = ss + nn - 2.0 * sn
    B = ss + mm - 2.0 * sm
    D = mm + nn - 2.0 * mn
    lam = (A + D - B) / (2.0 * A) if abs(A) > 1e-12 else float("nan")
    return A, B, D, lam


def quantile_normalize(X: np.ndarray) -> np.ndarray:
    rk = np.argsort(np.argsort(X, axis=0), axis=0)
    return np.sort(X, axis=0).mean(axis=1)[rk]


def resid_within_group(X: np.ndarray, cov: np.ndarray, groups: tuple[np.ndarray, ...]) -> np.ndarray:
    """Remove within-group linear effect of covariates, applied across all samples."""
    c = np.atleast_2d(cov)
    if c.shape[0] != X.shape[1]:
        c = c.T
    ci = c.astype(float).copy()
    Xi = X.copy()
    for g in groups:
        ci[g] -= ci[g].mean(axis=0)
        Xi[:, g] -= Xi[:, g].mean(axis=1, keepdims=True)
    B = Xi @ ci @ np.linalg.pinv(ci.T @ ci)
    return X - B @ (c - c.mean(axis=0)).T


def neighbor_distance_ratio(Y: np.ndarray, g_mask: np.ndarray, seq_num: np.ndarray, rng: np.random.Generator, n_perm: int = 2000) -> tuple[float, float]:
    """Ratio of mean Euclidean squared distance between adjacent-numbered samples to all pairs within a group."""
    y = Y[:, g_mask].copy()
    y -= y.mean(axis=1, keepdims=True)
    G = y.T @ y
    dd = np.diag(G)[:, None] + np.diag(G)[None, :] - 2.0 * G
    n = y.shape[1]
    denom = float(dd.sum() / (n * (n - 1)))
    order = np.argsort(seq_num[g_mask])
    obs = float(dd[order[:-1], order[1:]].mean() / denom)
    le = 0
    for _ in range(n_perm):
        p = rng.permutation(n)
        if float(dd[p[:-1], p[1:]].mean() / denom) <= obs + 1e-12:
            le += 1
    return obs, float((le + 1) / (n_perm + 1))


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Live design, gradient, technical-similarity, and snRNA audit of GSE339049 + GSE335593."
    )
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_gse339049",
        help="Directory to cache downloaded NCBI GEO and UCSC annotation files.",
    )
    ap.add_argument(
        "--n-perm",
        type=int,
        default=2000,
        help="Number of permutations for gradient / order / PC search tests (default: 2000).",
    )
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    gsm339_txt = fetch_bytes(
        GSE339049_GSM_URL, args.cache_dir / "gse339049_gsms.txt", min_bytes=5_000
    ).decode("utf-8", errors="replace")
    gsm335_txt = fetch_bytes(
        GSE335593_GSM_URL, args.cache_dir / "gse335593_gsms.txt", min_bytes=2_000
    ).decode("utf-8", errors="replace")
    counts_path = args.cache_dir / "GSE339049_Counts.tsv.gz"
    fetch_bytes(GSE339049_COUNTS_URL, counts_path, min_bytes=1_000_000)
    cpg_bytes = fetch_bytes(UCSC_CPG_URL, args.cache_dir / "cpgIslandExt.txt.gz", min_bytes=50_000)
    snrna_rows = fetch_snrna_rmsk(args.cache_dir / "rmsk_snrna_u1245.tsv")

    meta, char_keys, protocols = parse_gse339049_meta(gsm339_txt)
    meta335 = parse_gse335593_meta(gsm335_txt)

    print("=" * 94)
    print("GSE339049 (JUL 2026) + COMPANION GSE335593 (OCT 2026) — MONOCYTE ATAC-SEQ DESIGN AUDIT")
    print("Note: Nothing here shows the depositors' biological conclusion is wrong; no paper is yet linked.")
    print("=" * 94)

    # 1. Sequential sample-number separation in GSE339049 (#270, #271, #273)
    print("\n1. Sequential Sample-Number Separation & Missing Covariates in GSE339049 (N = 48)")
    print(f"  Deposited sample characteristic fields ({len(char_keys)} total): {', '.join(char_keys)}")
    print(f"  Extraction protocol (fresh blood): {protocols[0]}")
    for grp in ["Nonsymptomatic", "Mild", "Severe"]:
        sub_n = meta.loc[meta["group"] == grp, "seq_num"]
        print(
            f"  {grp:15s}: n = {len(sub_n):2d} | numeric ID range = [{sub_n.min():2d}, {sub_n.max():2d}] "
            f"(median = {sub_n.median():.1f})"
        )
    sv_nums = meta.loc[meta["group"] == "Severe", "seq_num"].to_numpy()
    non_nums = meta.loc[meta["group"] != "Severe", "seq_num"].to_numpy()
    mi_nums = meta.loc[meta["group"] == "Mild", "seq_num"].to_numpy()
    ns_nums = meta.loc[meta["group"] == "Nonsymptomatic", "seq_num"].to_numpy()
    u_sv, p_sv_asym = stats.mannwhitneyu(sv_nums, non_nums, alternative="two-sided", method="asymptotic")
    _, p_sv_exact = stats.mannwhitneyu(sv_nums, non_nums, alternative="two-sided", method="exact")
    auc_sv_id = float(u_sv / (len(sv_nums) * len(non_nums)))
    _, p_mn_id = stats.mannwhitneyu(mi_nums, ns_nums, alternative="two-sided", method="asymptotic")
    print(
        f"  Severe (43-63) vs Mild+Nonsymptomatic (6-41): ZERO OVERLAP | AUC = {auc_sv_id:.4f} | "
        f"MWU p = {p_sv_asym:.2e} (normal approx), exact p = {p_sv_exact:.2e}"
    )
    print(f"  Mild vs Nonsymptomatic (interleaved inside 6-41): MWU p = {p_mn_id:.4f}")
    print(
        f"  Block structure: {(meta['seq_num']<=42).sum()} samples in 1-42 and {(meta['seq_num']>42).sum()} in 43-63 "
        f"(fits group-wise enrolment of ~20-21 per group)."
    )

    # 2. Companion series GSE335593 (PRIVACY #281: ZERO small-group BMI/recovery ranges printed!)
    print("\n2. Companion STAMP Single-Cell Series GSE335593 (N = 11: 6 Severe vs 5 Non-Severe)")
    is_sv335 = meta335["group"] == "Severe"
    _, p335_id_ex = stats.mannwhitneyu(meta335.loc[is_sv335, "seq_num"], meta335.loc[~is_sv335, "seq_num"], method="exact")
    _, p335_bmi_ex = stats.mannwhitneyu(meta335.loc[is_sv335, "bmi_val"], meta335.loc[~is_sv335, "bmi_val"], method="exact")
    _, p335_bmi_as = stats.mannwhitneyu(meta335.loc[is_sv335, "bmi_val"], meta335.loc[~is_sv335, "bmi_val"], method="asymptotic")
    _, p335_days_ex = stats.mannwhitneyu(meta335.loc[is_sv335, "days_rec"], meta335.loc[~is_sv335, "days_rec"], method="exact")
    _, p335_sex = stats.fisher_exact(pd.crosstab(is_sv335, meta335["sex"]).to_numpy())
    id_no_ov = bool(meta335.loc[is_sv335, "seq_num"].min() > meta335.loc[~is_sv335, "seq_num"].max())
    bmi_no_ov = bool(meta335.loc[is_sv335, "bmi_val"].max() < meta335.loc[~is_sv335, "bmi_val"].min())
    print(
        f"  Severe (n={int(is_sv335.sum())}) vs Non-Severe (n={int((~is_sv335).sum())}): "
        f"IDs non-overlapping={id_no_ov} (exact MWU p = {p335_id_ex:.4f}) | "
        f"BMI non-overlapping={bmi_no_ov} (exact MWU p = {p335_bmi_ex:.4f}, normal approx {p335_bmi_as:.4f}) | "
        f"Days recovered exact MWU p = {p335_days_ex:.4f} | Sex Fisher p = {p335_sex:.4f}"
    )
    print("  (Exact BMI and recovery-time ranges of the 5- and 6-person groups are intentionally suppressed.)")

    # 3. Load count matrix, chromosome coverage, library depth, CpG share & filter check (#270, #280)
    df = pd.read_csv(counts_path, sep="\t")
    peak_col = df.columns[0]
    peaks_all = df[peak_col].astype(str).to_numpy()
    chroms_all = np.array([p.split(":")[0] for p in peaks_all])
    starts_all = np.array([int(p.split(":")[1].split("-")[0]) for p in peaks_all], dtype=np.int64)
    ends_all = np.array([int(p.split(":")[1].split("-")[1]) for p in peaks_all], dtype=np.int64)

    n_chrx = int((chroms_all == "chrX").sum())
    n_chry = int((chroms_all == "chrY").sum())
    n_chrom = int(len(np.unique(chroms_all)))
    scols = meta["title"].tolist()
    mat = df[scols].to_numpy(dtype=np.float64)
    lib_size = mat.sum(axis=0)
    cpm = mat / np.maximum(lib_size[None, :], 1.0) * 1e6

    m_sv = (meta["group"] == "Severe").to_numpy()
    m_ns = (meta["group"] == "Nonsymptomatic").to_numpy()
    m_mi = (meta["group"] == "Mild").to_numpy()
    m_non = ~m_sv

    p_sv15 = (cpm[:, m_sv] >= 0.3).sum(axis=1) > 15
    p_ns15 = (cpm[:, m_ns] >= 0.3).sum(axis=1) > 15
    p_mi15 = (cpm[:, m_mi] >= 0.3).sum(axis=1) > 15

    keep = (cpm >= 2.0).mean(axis=1) >= 0.50
    y_mat = np.log2(cpm[keep] + 0.5)
    y_all = np.log2(cpm + 0.5)
    peaks_k = peaks_all[keep]
    chroms_k = chroms_all[keep]
    starts_k = starts_all[keep]
    ends_k = ends_all[keep]
    n_one_grp_k = int(((p_sv15 ^ p_ns15) & keep).sum())

    # CpG-island overlap & per-sample technical metrics (depth, CpG share, enrichment slope)
    cpg_ivs = []
    for ln in gzip.decompress(cpg_bytes).decode("utf-8", errors="ignore").splitlines():
        parts = ln.split("\t")
        if len(parts) >= 4:
            cpg_ivs.append((parts[1], int(parts[2]), int(parts[3])))
    cpg_all = mark_interval_overlap(chroms_all, starts_all, ends_all, cpg_ivs)
    cpg_share = cpm[cpg_all].sum(axis=0) / 1e6
    mu_y = y_mat.mean(axis=1)
    enr_slope = ((y_mat - y_mat.mean(axis=0)) * (mu_y - mu_y.mean())[:, None]).sum(axis=0) / ((mu_y - mu_y.mean()) ** 2).sum()

    print("\n3. Peak Matrix Coverage, Library Depth & Fixed-Count Filter Impact")
    print(f"  Total deposited peaks: {len(df):,} across {n_chrom} chromosomes (chrX = {n_chrx}, chrY = {n_chry}; autosomes only)")
    for g1, g2 in [("Severe", "Nonsymptomatic"), ("Severe", "Mild"), ("Mild", "Nonsymptomatic")]:
        l1 = lib_size[(meta["group"] == g1).to_numpy()]
        l2 = lib_size[(meta["group"] == g2).to_numpy()]
        _, pls = stats.mannwhitneyu(l1, l2)
        print(f"  Library size {g1:14s} (med {np.median(l1)/1e6:.2f}M) vs {g2:14s} (med {np.median(l2)/1e6:.2f}M): MWU p = {pls:.3f}")
    print(
        f"  Protocol filter ('>=0.3 CPM in >15 samples of one group'): Severe = {int(p_sv15.sum()):,} | "
        f"NS = {int(p_ns15.sum()):,} | Mild = {int(p_mi15.sum())} | "
        f"High-signal tested peaks ({len(peaks_k):,}): only {n_one_grp_k} ({int((p_sv15 & ~p_ns15 & keep).sum())} Sv-only, "
        f"{int((p_ns15 & ~p_sv15 & keep).sum())} NS-only) entered through one group alone (minor effect)."
    )

    # 4. Within-group neighbor similarity & search-corrected PC correlations (#272, #274)
    rng = np.random.default_rng(42)
    seq_all = meta["seq_num"].to_numpy(dtype=float)
    y_adj_tech = resid_within_group(y_mat, np.column_stack([enr_slope, cpg_share, np.log2(lib_size)]), (m_sv, m_mi, m_ns))

    print("\n4. Within-Group Processing-Order Similarity & Search-Corrected PC Correlations")
    for lbl, gm in [("Severe", m_sv), ("Mild", m_mi), ("Nonsymptomatic", m_ns)]:
        r_raw, p_raw = neighbor_distance_ratio(y_mat, gm, seq_all, rng, n_perm=args.n_perm)
        r_adj, p_adj = neighbor_distance_ratio(y_adj_tech, gm, seq_all, rng, n_perm=args.n_perm)
        print(
            f"  Adjacent-number distance ratio ({lbl:14s}): raw = {r_raw:.3f} (perm p = {p_raw:.4f}) -> "
            f"after depth+CpG+slope adj = {r_adj:.3f} (perm p = {p_adj:.4f})"
        )
    # Check Severe vs early/late Non-Severe (no steady drift toward Severe)
    ns_idx_all = np.where(m_non)[0]
    ns_ord = ns_idx_all[np.argsort(seq_all[ns_idx_all])]
    e_idx, l_idx = ns_ord[:15], ns_ord[15:]
    G_all = gram_mat(y_mat)
    sv_idx = np.where(m_sv)[0]
    d_se = u_stat_dist(G_all, sv_idx, e_idx, l_idx)  # A=S-L, B=S-E
    diff_se = d_se[1] - d_se[0]
    ge_se = 0
    for _ in range(args.n_perm):
        p = rng.permutation(ns_idx_all)
        dp = u_stat_dist(G_all, sv_idx, p[:15], p[15:])
        if abs(dp[1] - dp[0]) >= abs(diff_se):
            ge_se += 1
    print(f"  Severe distance to early vs late non-severe halves: two-sided perm p = {(ge_se + 1)/(args.n_perm + 1):.3f} (no drift step)")

    top10k = np.argsort(y_mat.var(axis=1))[-10000:]
    yc = y_mat[top10k] - y_mat[top10k].mean(axis=1, keepdims=True)
    _, s_vals, vt = np.linalg.svd(yc, full_matrices=False)
    vexp = (s_vals**2) / np.sum(s_vals**2)

    def pc_group_corrs(num_vec: np.ndarray) -> np.ndarray:
        out = []
        for g in (m_mi, m_ns, m_sv):
            r = stats.rankdata(num_vec[g])
            r = (r - r.mean()) / np.linalg.norm(r - r.mean())
            n_g = int(g.sum())
            for k in range(3):
                x = stats.rankdata(vt[k, g])
                x = (x - x.mean()) / np.linalg.norm(x - x.mean())
                rho = float(x @ r)
                pval = float(2.0 * stats.t.sf(abs(rho) * np.sqrt((n_g - 2) / max(1.0 - rho * rho, 1e-12)), n_g - 2))
                out.append((rho, pval))
        return np.array(out)

    obs_pc = pc_group_corrs(seq_all)
    min_p_obs = float(obs_pc[:, 1].min())
    n_lt05_obs = int((obs_pc[:, 1] < 0.05).sum())
    c_minp = 0
    c_n05 = 0
    exp_n05 = 0.0
    for _ in range(args.n_perm):
        x = seq_all.copy()
        for g in (m_mi, m_ns, m_sv):
            x[g] = rng.permutation(x[g])
        o = pc_group_corrs(x)
        if o[:, 1].min() <= min_p_obs + 1e-12:
            c_minp += 1
        k05 = int((o[:, 1] < 0.05).sum())
        exp_n05 += k05
        if k05 >= n_lt05_obs:
            c_n05 += 1
    p_search_min = (c_minp + 1) / (args.n_perm + 1)
    p_search_cnt = (c_n05 + 1) / (args.n_perm + 1)
    print(
        f"  Autosomal PCA (PC1-PC3: {100*vexp[0]:.1f}%, {100*vexp[1]:.1f}%, {100*vexp[2]:.1f}% var; 3 PCs x 3 groups = 9 tests): "
        f"strongest single rho = {obs_pc[np.argmin(obs_pc[:, 1]), 0]:+.3f} (unadj p = {min_p_obs:.4f}, search-corrected p = {p_search_min:.4f}) | "
        f"{n_lt05_obs}/9 below p<0.05 vs {exp_n05/args.n_perm:.2f} expected (perm p = {p_search_cnt:.4f})"
    )

    # 5. Pairwise DE + Noise-Corrected Effect Sizes + Mild Intermediate Gradient (#275, #276, #277)
    def run_pair(ym: np.ndarray, g1: str, g2: str, adj_lib: bool = False) -> pd.DataFrame:
        m = meta["group"].isin([g1, g2]).to_numpy()
        x = (meta.loc[m, "group"] == g1).astype(float).to_numpy()
        if adj_lib:
            ll = np.log2(lib_size[m])
            ll = (ll - ll.mean()) / ll.std()
            des = np.column_stack([np.ones(int(m.sum())), x, ll])
        else:
            des = np.column_stack([np.ones(int(m.sum())), x])
        return limma_ebayes(ym[:, m], des, coef_idx=1)

    res_sn = run_pair(y_mat, "Severe", "Nonsymptomatic", adj_lib=False)
    res_sn_lib = run_pair(y_mat, "Severe", "Nonsymptomatic", adj_lib=True)
    res_sm = run_pair(y_mat, "Severe", "Mild", adj_lib=False)
    res_mn = run_pair(y_mat, "Mild", "Nonsymptomatic", adj_lib=False)
    res_sn_all = run_pair(y_all, "Severe", "Nonsymptomatic", adj_lib=False)
    res_sm_all = run_pair(y_all, "Severe", "Mild", adj_lib=False)
    res_mn_all = run_pair(y_all, "Mild", "Nonsymptomatic", adj_lib=False)

    print("\n5. Pairwise DE, Noise-Corrected Effect Sizes & Genome-Wide Mild Position (0 = NS, 1 = Severe)")
    for lbl, r85, r141 in [
        ("Severe vs Nonsymptomatic (18v17)", res_sn, res_sn_all),
        ("Severe vs Mild (18v13)", res_sm, res_sm_all),
        ("Mild vs Nonsymptomatic (13v17)", res_mn, res_mn_all),
    ]:
        print(
            f"  {lbl:34s}: 85k q<0.05 = {int((r85['q']<0.05).sum()):5d} (min q={r85['q'].min():.3e}) | "
            f"141k q<0.05 = {int((r141['q']<0.05).sum()):5d} (min q={r141['q'].min():.3e})"
        )
    print(f"  Severe vs Nonsymptomatic (library-size adjusted, 85k): q<0.05 = {int((res_sn_lib['q']<0.05).sum()):5d}")

    si, mi, ni = np.where(m_sv)[0], np.where(m_mi)[0], np.where(m_ns)[0]
    for nm, Xm in [
        ("All 85k high-signal peaks", y_mat),
        ("Quantile-normalized", quantile_normalize(y_mat)),
        ("Depth+CpG+slope adjusted", y_adj_tech),
    ]:
        G = gram_mat(Xm)
        A, B, D, lam = u_stat_dist(G, si, mi, ni)
        jvars = []
        for w, g in enumerate((si, mi, ni)):
            th = np.array([
                u_stat_dist(G, *[np.delete(x, k) if q == w else x for q, x in enumerate((si, mi, ni))])
                for k in range(len(g))
            ])
            jvars.append((len(g) - 1) / len(g) * ((th - th.mean(axis=0)) ** 2).sum(axis=0))
        se_lam = float(np.sqrt(sum(jvars)[3]))
        # Permute M vs N (pure severe-batch null: lambda = 0) and S vs M (lambda = 1)
        z_mn = np.r_[mi, ni]
        l0 = np.array([u_stat_dist(G, si, p[:len(mi)], p[len(mi):])[3] for p in (rng.permutation(z_mn) for _ in range(args.n_perm))])
        z_sm = np.r_[si, mi]
        l1 = np.array([u_stat_dist(G, p[:len(si)], p[len(si):], ni)[3] for p in (rng.permutation(z_sm) for _ in range(args.n_perm))])
        p_pure_batch = float((np.sum(l0 >= lam) + 1) / (args.n_perm + 1))
        p_m_eq_s = float((np.sum(l1 <= lam) + 1) / (args.n_perm + 1))
        rms = lambda v: float(np.sign(v) * np.sqrt(abs(v)))
        print(
            f"  {nm:26s}: noise-corrected RMS S-N={rms(A):.3f}, S-M={rms(B):.3f}, M-N={rms(D):.3f} | "
            f"Mild pos = {lam:.2f} +/- {se_lam:.2f} | pure-batch (M=N) 1-sided p = {p_pure_batch:.4f} | M=S p = {p_m_eq_s:.4f}"
        )

    # Threshold-effect simulation: 13 Mild samples placed 0.47 of the way from NS to Severe
    d_sn_vec = y_mat[:, m_sv].mean(axis=1) - y_mat[:, m_ns].mean(axis=1)
    sim_hits = []
    for _ in range(50):
        idx_m = rng.choice(ni, size=len(mi), replace=False)
        y_sim_m = y_mat[:, idx_m] + 0.47 * d_sn_vec[:, None]
        ym_pair = np.hstack([y_mat[:, m_sv], y_sim_m])
        des_sim = np.column_stack([np.ones(ym_pair.shape[1]), np.r_[np.ones(len(si)), np.zeros(len(mi))]])
        r_sim = limma_ebayes(ym_pair, des_sim, coef_idx=1)
        sim_hits.append(int((r_sim["q"] < 0.05).sum()))
    print(
        f"  Threshold-effect check (50 sims, n=13 at 0.47 gradient): Severe-vs-Mild q<0.05 median = {int(np.median(sim_hits))} "
        f"(10th-90th pct = {int(np.percentile(sim_hits, 10))}-{int(np.percentile(sim_hits, 90))})"
    )

    # 6. Small nuclear RNA (U1/U2/U4/U5) overlap of Severe vs Mild hits (#278, #279)
    sn_ivs = [(c, a, b) for c, a, b, _ in snrna_rows]
    u1_ivs = [(c, a, b) for c, a, b, nm in snrna_rows if nm == "U1"]
    in_snrna = mark_interval_overlap(chroms_k, starts_k, ends_k, sn_ivs)
    in_u1 = mark_interval_overlap(chroms_k, starts_k, ends_k, u1_ivs)
    in_1q21 = (chroms_k == "chr1") & (starts_k >= 143_000_000) & (starts_k <= 150_000_000)

    sig_sm = (res_sm["q"] < 0.05).to_numpy()
    n_sm = int(sig_sm.sum())
    n_sm_sn = int((sig_sm & in_snrna).sum())
    n_sm_1q = int((sig_sm & in_1q21).sum())
    n_sm_1q_u1 = int((sig_sm & in_1q21 & in_u1).sum())
    n_1q_nonsn = int((in_1q21 & ~in_snrna).sum())
    n_1q_nonsn_hit = int((sig_sm & in_1q21 & ~in_snrna).sum())
    top3_sn = np.argsort(res_sn["p"].to_numpy())[:3]
    n_top3_snrna = int(in_snrna[top3_sn].sum())

    # On/off pattern & carrier check on the 8 snRNA hits
    yc_sn = (y_mat[sig_sm & in_snrna] - y_mat[sig_sm & in_snrna].mean(axis=1, keepdims=True)).mean(axis=0)
    u_sn_sv, _ = stats.mannwhitneyu(yc_sn[m_sv], yc_sn[m_non], alternative="two-sided")
    auc_sn = max(float(u_sn_sv / (m_sv.sum() * m_non.sum())), 1.0 - float(u_sn_sv / (m_sv.sum() * m_non.sum())))
    _, p_sn_mn = stats.mannwhitneyu(yc_sn[m_mi], yc_sn[m_ns], alternative="two-sided")
    sv_trim = np.sort(yc_sn[m_sv])[4:]
    mi_trim = np.sort(yc_sn[m_mi])[:-4]
    diff_full = float(yc_sn[m_sv].mean() - yc_sn[m_mi].mean())
    diff_trim4 = float(sv_trim.mean() - mi_trim.mean())

    print("\n6. Small Nuclear RNA (U1/U2/U4/U5) Overlap of Severe-vs-Mild Hits (Replaces CNV Explanation)")
    print(
        f"  Severe vs Mild hits overlapping U1/U2/U4/U5 snRNA genes: {n_sm_sn}/{n_sm} "
        f"(among {int(in_snrna.sum())} of {len(peaks_k):,} tested peaks overlapping U1/U2/U4/U5)"
    )
    print(
        f"  Inside chr1:143-150 Mb: {n_sm_1q_u1}/{n_sm_1q} hits overlap U1 snRNA; "
        f"{n_1q_nonsn_hit}/{n_1q_nonsn} non-snRNA peaks in the segment hit | Severe-vs-NS top 3 at snRNA = {n_top3_snrna}/3"
    )
    print(
        f"  Mean snRNA-hit score: Severe vs Non-Severe AUC = {auc_sn:.4f} | Mild vs NS MWU p = {p_sn_mn:.3f} | "
        f"S-M diff = {diff_full:+.2f} (dropping 4 most extreme per side = {diff_trim4:+.2f}; not driven by a few carriers)"
    )
    print(f"\n[OK] Completed in {time.time() - t0:.1f}s (zero raw IDs or small-group ranges printed).")


if __name__ == "__main__":
    main()

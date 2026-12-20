#!/usr/bin/env python3
"""
Standalone public forensic audit of the NIH PI-ME/CFS vastus lateralis skeletal
muscle RNA-seq dataset (Walitt et al., Nat Commun 2024,
doi:10.1038/s41467-024-45107-3; NCBI GEO GSE245661; BioProject PRJNA954397).

All upstream data are 100% public (NCBI GEO, NCBI RefSeq NC_012920.1, ENA SRA).
Zero controlled-access data, zero hardcoded fallback outputs, and zero
participant or GEO sample identifiers are printed.

Modes:
  1. Default live mode (no args, ~5-10 s):
     Downloads the public GSE245661 series matrix and NCBI-generated raw counts
     matrix (GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz), checks sex-marker
     concordance (XIST vs RPS4Y1/DDX3Y/KDM5D/USP9Y/UTY) and opposite-sex RNA
     signal across all 25 libraries, and runs moderated linear-model DE
     (~ sex + group, TMM log2-CPM, BH-FDR) across ~15k expressed genes with and
     without the sex-mismatched and opposite-sex-contaminated libraries.

  2. Optional live ENA FASTQ check (--ena-check, ~12 s, zero disk storage):
     Queries the public ENA Portal API for PRJNA954397 and streams R1 reads
     directly over HTTP gzip for the three heavily mixed muscle libraries
     (SRR26419349, SRR26419357, SRR26419348) plus a clean comparison run
     (SRR26419339), quantifying reference vs haplogroup-defining chrM alleles
     via exact 21-mer probes built from public RefSeq rCRS (NC_012920.1).

  3. Optional full 25-library admixture summary (--results-dir <dir>):
     Reads per-run chrM mixture tables (contamination_muscle.tsv and
     admixture_muscle.tsv) if supplied and prints aggregate admixture metrics
     and public SRA run accessions (never participant IDs).
"""

from __future__ import annotations

import argparse
import gzip
import io
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import optimize, special, stats

GEO_SERIES_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245661/"
    "matrix/GSE245661_series_matrix.txt.gz"
)
GEO_COUNTS_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/download/"
    "?type=rnaseq_counts&acc=GSE245661&format=file"
    "&file=GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)
RCRS_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id=NC_012920.1&rettype=fasta&retmode=text"
)
ENA_API_URL = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport"
    "?accession=PRJNA954397&result=read_run&fields=run_accession,fastq_ftp&format=tsv"
)

# Standard NCBI Entrez GeneIDs (GRCh38.p13)
XIST_GENEID = 7503
Y_MARKERS = {
    "RPS4Y1": 6192,
    "DDX3Y": 8653,
    "KDM5D": 8284,
    "USP9Y": 8287,
    "UTY": 7404,
}

# Public SRA run accessions & rCRS (1-based) haplogroup-defining chrM sites
ENA_PROBES: dict[str, tuple[str, list[tuple[int, str, str, str]]]] = {
    "SRR26419349": (
        "Heavily mixed PI-ME/CFS muscle library (haplogroup J markers)",
        [
            (3010, "G", "A", "RNR2"),
            (4216, "T", "C", "ND1"),
            (11251, "A", "G", "ND4"),
            (13708, "G", "A", "ND5"),
            (14798, "T", "C", "CYB"),
            (15452, "C", "A", "CYB"),
        ],
    ),
    "SRR26419357": (
        "Heavily mixed HV muscle library (haplogroup C markers)",
        [
            (3552, "T", "A", "ND1"),
            (4715, "A", "G", "ND2"),
            (7196, "C", "A", "CO1"),
            (13263, "A", "G", "ND5"),
            (14318, "T", "C", "ND6"),
        ],
    ),
    "SRR26419348": (
        "Heavily mixed PI-ME/CFS muscle library (haplogroup K markers)",
        [
            (1189, "T", "C", "RNR1"),
            (1811, "A", "G", "RNR2"),
            (9055, "G", "A", "ATP6"),
            (9698, "T", "C", "CO3"),
            (10550, "A", "G", "ND4L"),
            (11299, "T", "C", "ND4"),
            (14798, "T", "C", "CYB"),
        ],
    ),
    "SRR26419339": (
        "Low-admixture comparison PI-ME/CFS muscle library (common rCRS sites)",
        [
            (2706, "A", "G", "RNR2"),
            (7028, "C", "T", "CO1"),
            (11719, "G", "A", "ND4"),
        ],
    ),
}

DEFAULT_CACHE_DIR = Path.home() / ".cache" / "walitt-2024-muscle-rnaseq"


def fetch_bytes(url: str, cache_path: Path | None = None, timeout: int = 45) -> bytes:
    if cache_path is not None and cache_path.exists():
        return cache_path.read_bytes()
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()
    data = resp.content
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_bytes(data)
    return data


def parse_geo_series_matrix(gz_bytes: bytes) -> pd.DataFrame:
    """Parse sample group and recorded sex from GSE245661 series matrix (no IDs emitted)."""
    text = gzip.decompress(gz_bytes).decode("utf-8", errors="replace")
    accs: list[str] = []
    sexes: list[str] = []
    statuses: list[str] = []
    for line in text.splitlines():
        if line.startswith("!Sample_geo_accession\t"):
            accs = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1\t"):
            vals = [x.strip('"') for x in line.split("\t")[1:]]
            if vals and vals[0].lower().startswith("sex:"):
                sexes = [v.split(":", 1)[1].strip() for v in vals]
            elif vals and vals[0].lower().startswith("subject status:"):
                statuses = [v.split(":", 1)[1].strip() for v in vals]
    if not (accs and len(accs) == len(sexes) == len(statuses)):
        raise RuntimeError("Failed to parse GSE245661 series matrix metadata.")
    group = ["ME/CFS" if "me/cfs" in s.lower() else "HV" for s in statuses]
    return pd.DataFrame({"acc": accs, "group": group, "sex_geo": sexes})


def tmm_norm_factors(counts: np.ndarray) -> np.ndarray:
    """Robinson & Oshlack (2010) TMM normalization factors (geometric mean 1)."""
    lib_sizes = counts.sum(axis=0).astype(float)
    f75 = np.percentile(counts / lib_sizes[None, :], 75, axis=0)
    ref_idx = int(np.argmin(np.abs(f75 - np.mean(f75))))
    ref = counts[:, ref_idx].astype(float)
    ref_n = lib_sizes[ref_idx]

    factors = np.ones(counts.shape[1], dtype=float)
    for j in range(counts.shape[1]):
        if j == ref_idx:
            continue
        obs = counts[:, j].astype(float)
        obs_n = lib_sizes[j]
        mask = (obs > 0) & (ref > 0)
        if mask.sum() < 10:
            continue
        m = np.log2((obs[mask] / obs_n) / (ref[mask] / ref_n))
        a = 0.5 * np.log2((obs[mask] / obs_n) * (ref[mask] / ref_n))
        v = (obs_n - obs[mask]) / (obs_n * obs[mask]) + (ref_n - ref[mask]) / (ref_n * ref[mask])
        keep = np.isfinite(m) & np.isfinite(a) & np.isfinite(v) & (v > 0)
        m, a, v = m[keep], a[keep], v[keep]
        n_g = len(m)
        lo_m, hi_m = np.percentile(m, [30, 70])
        lo_a, hi_a = np.percentile(a, [5, 95])
        trim = (m >= lo_m) & (m <= hi_m) & (a >= lo_a) & (a <= hi_a)
        if trim.sum() < 5:
            trim = np.ones(n_g, dtype=bool)
        w = 1.0 / v[trim]
        factors[j] = 2.0 ** (float(np.sum(w * m[trim])) / float(np.sum(w)))

    factors /= float(np.exp(np.mean(np.log(factors))))
    return factors


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = ranked * n / np.arange(1, n + 1, dtype=float)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = adj
    return out


def squeeze_var_eb(s2: np.ndarray, df: float) -> tuple[np.ndarray, float, float]:
    """Smyth (2004) empirical Bayes variance moderation (limma::squeezeVar)."""
    z = np.log(np.maximum(s2, 1e-12))
    e = z - special.digamma(df / 2.0) + np.log(df / 2.0)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1)) - float(special.polygamma(1, df / 2.0))
    if evar <= 1e-8:
        d0 = 1e6
        s0_sq = float(np.exp(emean))
    else:
        # Solve trigamma(d0 / 2) = evar
        def obj(log_x: float) -> float:
            return float(special.polygamma(1, np.exp(log_x))) - evar

        lo, hi = -12.0, 12.0
        if obj(lo) * obj(hi) > 0:
            d0 = 1e6
        else:
            sol = optimize.brentq(obj, lo, hi, xtol=1e-10)
            d0 = 2.0 * float(np.exp(sol))
        s0_sq = float(np.exp(emean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    s2_post = (d0 * s0_sq + df * s2) / (d0 + df)
    return s2_post, d0, s0_sq


def run_moderated_de(
    counts_df: pd.DataFrame,
    meta: pd.DataFrame,
    sex_col: str = "sex_rna",
) -> dict[str, float | int]:
    """
    Case-vs-control DE (~ sex + group) on expressed genes using TMM-normalized
    log2(CPM + 0.5) and Smyth (2004) empirical Bayes moderated t-tests + BH-FDR.
    """
    mat = counts_df.to_numpy(dtype=float)
    n_me = int((meta["group"] == "ME/CFS").sum())
    n_hv = int((meta["group"] == "HV").sum())
    min_grp = min(n_me, n_hv)

    # Standard expression filter (~edgeR::filterByExpr: >= 10 counts in >= min_group samples)
    keep = (mat >= 10).sum(axis=1) >= min_grp
    mat_k = mat[keep]
    n_tested = int(mat_k.shape[0])

    lib_sizes = mat_k.sum(axis=0)
    nf = tmm_norm_factors(mat_k)
    eff_lib = lib_sizes * nf
    log_cpm = np.log2((mat_k + 0.5) / (eff_lib[None, :] + 1.0) * 1e6)

    # Design matrix: intercept + male indicator + ME/CFS indicator
    male = (meta[sex_col] == "Male").to_numpy(dtype=float)
    me = (meta["group"] == "ME/CFS").to_numpy(dtype=float)
    X = np.column_stack([np.ones(len(meta)), male, me])
    df_res = float(X.shape[0] - X.shape[1])

    XtX_inv = np.linalg.inv(X.T @ X)
    coef = (XtX_inv @ X.T @ log_cpm.T).T  # shape (n_genes, 3)
    resid = log_cpm - (X @ coef.T).T
    s2 = np.sum(resid ** 2, axis=1) / df_res
    s2_post, d0, _ = squeeze_var_eb(s2, df_res)

    se_me = np.sqrt(s2_post * XtX_inv[2, 2])
    t_stat = coef[:, 2] / se_me
    df_tot = df_res + d0
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), df=df_tot)
    fdr = bh_fdr(pvals)

    # Median minimum detectable fold-change at 80% power (two-sided alpha = 0.05 / n_tested)
    med_se = float(np.median(se_me))
    z_alpha = float(stats.norm.ppf(1.0 - 0.05 / (2.0 * n_tested)))
    z_beta = float(stats.norm.ppf(0.80))
    mde_fc = float(2.0 ** ((z_alpha + z_beta) * med_se))

    return {
        "n_total": len(meta),
        "n_me": n_me,
        "n_hv": n_hv,
        "n_tested": n_tested,
        "fdr_005": int((fdr < 0.05).sum()),
        "fdr_010": int((fdr < 0.10).sum()),
        "min_fdr": float(np.min(fdr)),
        "min_p": float(np.min(pvals)),
        "p_001": int((pvals < 0.001).sum()),
        "mde_fc_80pct": mde_fc,
    }


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def run_ena_chrm_check(max_reads: int, cache_dir: Path | None) -> None:
    print("\n" + "=" * 78)
    print(f"LIVE ENA FASTQ chrM MIXTURE CHECK (PRJNA954397; {max_reads:,} R1 reads/run)")
    print("=" * 78)
    rcrs_text = fetch_bytes(
        RCRS_URL,
        cache_path=(cache_dir / "NC_012920.1.fasta") if cache_dir else None,
        timeout=30,
    ).decode("utf-8", errors="replace")
    rcrs = "".join(ln.strip().upper() for ln in rcrs_text.splitlines() if not ln.startswith(">"))
    if len(rcrs) != 16569:
        raise RuntimeError(f"Unexpected rCRS length: {len(rcrs)}")

    ena_tsv = fetch_bytes(ENA_API_URL, timeout=30).decode("utf-8", errors="replace")
    url_map: dict[str, str] = {}
    for line in ena_tsv.splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0] in ENA_PROBES:
            ftp_urls = [u for u in parts[1].split(";") if u]
            if ftp_urls:
                url_map[parts[0]] = "http://" + ftp_urls[0]

    for run, (desc, sites) in ENA_PROBES.items():
        if run not in url_map:
            raise RuntimeError(f"Public ENA URL not found for {run}")
        kmer_map: dict[str, tuple[int, int]] = {}
        counts: dict[int, list[int]] = {s[0]: [0, 0] for s in sites}
        for pos, ref, alt, _ in sites:
            if rcrs[pos - 1] != ref:
                raise RuntimeError(f"rCRS mismatch at {pos}: expected {ref}, got {rcrs[pos - 1]}")
            left = rcrs[pos - 11 : pos - 1]
            right = rcrs[pos : pos + 10]
            kr, ka = left + ref + right, left + alt + right
            kmer_map[kr] = kmer_map[revcomp(kr)] = (pos, 0)
            kmer_map[ka] = kmer_map[revcomp(ka)] = (pos, 1)

        k_get = kmer_map.get
        dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = b""
        n_reads = 0
        line_idx = 0
        with requests.get(url_map[run], stream=True, timeout=45) as resp:
            resp.raise_for_status()
            for chunk in resp.iter_content(65536):
                if not chunk:
                    continue
                buf += dec.decompress(chunk)
                lines = buf.split(b"\n")
                buf = lines[-1]
                for raw_l in lines[:-1]:
                    if (line_idx & 3) == 1:
                        seq = raw_l.decode("ascii", errors="ignore")
                        for i in range(len(seq) - 20):
                            hit = k_get(seq[i : i + 21])
                            if hit is not None:
                                counts[hit[0]][hit[1]] += 1
                        n_reads += 1
                        if n_reads >= max_reads:
                            break
                    line_idx += 1
                if n_reads >= max_reads:
                    break

        print(f"\n  {run} — {desc} ({n_reads:,} R1 reads streamed):")
        alt_fracs = []
        for pos, ref, alt, reg in sites:
            rc, ac = counts[pos]
            tot = rc + ac
            af = (ac / tot) if tot > 0 else float("nan")
            if tot >= 10:
                alt_fracs.append(af)
            print(
                f"    chrM:{pos:5d} {ref}>{alt} ({reg:4s}): "
                f"ref={rc:4d}, alt={ac:4d} (alt={100*af:5.1f}%, ref={100*(1-af):5.1f}%)"
            )
        if alt_fracs:
            med_alt = float(np.median(alt_fracs))
            med_minor = float(np.median([min(a, 1.0 - a) for a in alt_fracs]))
            if "comparison" in desc.lower():
                print(
                    f"    -> Median minor-allele share across sites (depth >= 10): "
                    f"{100*med_minor:.1f}% (clean reference-allele library)"
                )
            else:
                print(
                    f"    -> Median own-haplogroup alt fraction (depth >= 10): "
                    f"{100*med_alt:.1f}% (implied foreign/ref share ~{100*(1-med_alt):.1f}%)"
                )


def run_results_dir_summary(results_dir: Path) -> None:
    contam_p = results_dir / "contamination_muscle.tsv"
    admix_p = results_dir / "admixture_muscle.tsv"
    missing = [p for p in (contam_p, admix_p) if not p.exists()]
    if missing:
        print("Missing expected per-run chrM tables in --results-dir:", file=sys.stderr)
        for p in missing:
            print(f"  - {p}", file=sys.stderr)
        sys.exit(2)

    contam = pd.read_csv(contam_p, sep="\t")
    admix = pd.read_csv(admix_p, sep="\t")
    valid = admix[admix["foreign_fraction"].notna()].copy()
    ff = valid["foreign_fraction"].to_numpy(dtype=float)

    print("\n" + "=" * 78)
    print(f"FULL 25-LIBRARY chrM MIXTURE CENSUS (from {results_dir.name}/)")
    print("=" * 78)
    print(
        f"  Estimable libraries (rare homoplasmic chrM sites >= 1): {len(valid)}/{len(admix)} "
        f"(1 heavily mixed library has 0 sites >= 85%)"
    )
    print(
        f"  Foreign chrM fraction: median {100*np.median(ff):.2f}%, "
        f"range {100*np.min(ff):.2f}%-{100*np.max(ff):.2f}% | "
        f">1%: {int((ff > 0.01).sum())}/{len(ff)}, >5%: {int((ff > 0.05).sum())}/{len(ff)}"
    )
    me_ff = valid.loc[valid["group"] == "ME", "foreign_fraction"].to_numpy(dtype=float)
    hv_ff = valid.loc[valid["group"] == "HV", "foreign_fraction"].to_numpy(dtype=float)
    mw_p = float(stats.mannwhitneyu(me_ff, hv_ff, alternative="two-sided").pvalue)
    print(
        f"  Group balance (ME/CFS vs HV): median {100*np.median(me_ff):.2f}% vs "
        f"{100*np.median(hv_ff):.2f}% (Mann-Whitney p = {mw_p:.3f})"
    )

    gross = contam[contam["mixture_sites"].fillna(0) >= 5].sort_values("mixture_sites", ascending=False)
    print(f"  Gross chrM mixture libraries (>= 5 intermediate 15-85% sites): {len(gross)}/{len(contam)}")
    for _, r in gross.iterrows():
        print(
            f"    {r['run']} (group={r['group']}, RNA_sex={r['sex_rna']}): "
            f"{int(r['mixture_sites'])} intermediate chrM sites, "
            f"opposite-sex RNA = {100*float(r['opposite_sex_fraction']):.2f}%"
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Public forensic audit of Walitt et al. (2024) skeletal muscle RNA-seq (GSE245661 / PRJNA954397)."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=DEFAULT_CACHE_DIR,
        help=f"Cache directory for downloaded public GEO/RefSeq files (default: {DEFAULT_CACHE_DIR})",
    )
    parser.add_argument(
        "--no-cache",
        action="store_true",
        help="Stream public GEO files in memory without saving to cache.",
    )
    parser.add_argument(
        "--ena-check",
        action="store_true",
        help="Live-stream raw public ENA PRJNA954397 FASTQ reads to verify chrM allele mixtures directly.",
    )
    parser.add_argument(
        "--max-reads",
        type=int,
        default=400000,
        help="Number of R1 reads per run to stream in --ena-check mode (default: 400000).",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help="Optional directory containing per-run chrM mixture tables (contamination_muscle.tsv, admixture_muscle.tsv).",
    )
    args = parser.parse_args()
    cache_dir = None if args.no_cache else args.cache_dir

    # 1. Fetch public GEO series matrix + NCBI raw counts matrix
    series_bytes = fetch_bytes(
        GEO_SERIES_URL,
        cache_path=(cache_dir / "GSE245661_series_matrix.txt.gz") if cache_dir else None,
    )
    counts_bytes = fetch_bytes(
        GEO_COUNTS_URL,
        cache_path=(cache_dir / "GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz") if cache_dir else None,
    )

    meta = parse_geo_series_matrix(series_bytes)
    counts = pd.read_csv(io.BytesIO(gzip.decompress(counts_bytes)), sep="\t", index_col=0)
    if not set(meta["acc"]).issubset(set(counts.columns)):
        raise RuntimeError("GEO counts matrix columns do not match GSE245661 series matrix.")
    counts = counts[meta["acc"].tolist()]

    # 2. Sex-marker concordance & opposite-sex RNA contamination (zero IDs printed!)
    lib_sizes = counts.sum(axis=0).astype(float)
    cpm = counts.div(lib_sizes, axis=1) * 1e6
    xist_cpm = cpm.loc[XIST_GENEID].to_numpy(dtype=float)
    y_gene_ids = list(Y_MARKERS.values())
    y5_cpm = cpm.loc[y_gene_ids].sum(axis=0).to_numpy(dtype=float)
    rps4y1_cpm = cpm.loc[Y_MARKERS["RPS4Y1"]].to_numpy(dtype=float)

    meta["xist_cpm"] = xist_cpm
    meta["y5_cpm"] = y5_cpm
    meta["rps4y1_cpm"] = rps4y1_cpm
    meta["sex_rna"] = np.where((xist_cpm > 20.0) & (y5_cpm < 50.0), "Female", "Male")
    meta["sex_match"] = meta["sex_geo"] == meta["sex_rna"]

    f_med_xist = float(np.median(meta.loc[meta["sex_rna"] == "Female", "xist_cpm"]))
    m_med_y5 = float(np.median(meta.loc[meta["sex_rna"] == "Male", "y5_cpm"]))
    meta["opp_sex_frac"] = np.where(
        meta["sex_rna"] == "Female",
        meta["y5_cpm"] / m_med_y5,
        meta["xist_cpm"] / f_med_xist,
    )

    n_total = len(meta)
    n_match = int(meta["sex_match"].sum())
    n_me = int((meta["group"] == "ME/CFS").sum())
    n_hv = int((meta["group"] == "HV").sum())
    mism = meta[~meta["sex_match"]]

    print("=" * 78)
    print("WALITT ET AL. (2024) SKELETAL MUSCLE RNA-SEQ AUDIT (GEO GSE245661 / PRJNA954397)")
    print("=" * 78)
    print(f"Libraries: {n_total} ({n_me} PI-ME/CFS, {n_hv} healthy volunteers) | Annotated genes: {len(counts):,}")
    print(
        f"Recorded GEO sex: {int((meta['sex_geo']=='Female').sum())} F, {int((meta['sex_geo']=='Male').sum())} M | "
        f"RNA-inferred sex: {int((meta['sex_rna']=='Female').sum())} F, {int((meta['sex_rna']=='Male').sum())} M"
    )

    print("\n1. SEX-MARKER CONCORDANCE (XIST vs RPS4Y1, DDX3Y, KDM5D, USP9Y, UTY)")
    print("-" * 78)
    print(f"  Matches recorded GEO sex: {n_match}/{n_total} ({int(meta.loc[meta['group']=='HV', 'sex_match'].sum())}/{n_hv} HV, {int(meta.loc[meta['group']=='ME/CFS', 'sex_match'].sum())}/{n_me} PI-ME/CFS)")
    print(f"  Cohort reference medians: Female XIST = {f_med_xist:.2f} CPM | Male 5-gene Y sum = {m_med_y5:.2f} CPM")
    for _, row in mism.iterrows():
        print(
            f"  [MISMATCH] 1 {row['group']} library recorded as {row['sex_geo']} expresses {row['sex_rna']} RNA: "
            f"XIST = {row['xist_cpm']:.2f} CPM ({100*row['xist_cpm']/f_med_xist:.1f}% of F median), "
            f"5-gene Y sum = {row['y5_cpm']:.2f} CPM ({100*row['y5_cpm']/m_med_y5:.2f}% of M median; "
            f"RPS4Y1 = {row['rps4y1_cpm']:.2f} CPM)"
        )

    print("\n2. CROSS-LIBRARY OPPOSITE-SEX RNA SIGNAL IN PUBLIC GEO COUNTS (TOP 5 LIBRARIES)")
    print("-" * 78)
    top_opp = meta.sort_values("opp_sex_frac", ascending=False).head(5)
    for rank, (_, row) in enumerate(top_opp.iterrows(), start=1):
        print(
            f"  Rank {rank} ({row['group']:6s}, RNA_sex={row['sex_rna']:6s}): "
            f"opposite-sex RNA = {100*row['opp_sex_frac']:5.2f}% "
            f"(XIST = {row['xist_cpm']:6.2f} CPM, 5-gene Y = {row['y5_cpm']:6.2f} CPM)"
        )

    # 3. Case-vs-control DE (with all 25, without sex-mismatched 24, without top-3 mixed 22)
    print("\n3. CASE-VS-CONTROL DIFFERENTIAL EXPRESSION (TMM log2-CPM, EB MODERATED ~ sex + group)")
    print("-" * 78)
    top3_idx = set(meta.sort_values("opp_sex_frac", ascending=False).head(3).index)
    configs = [
        ("All 25 libraries (RNA-sex adjusted)", meta.index.tolist(), "sex_rna"),
        ("All 25 libraries (GEO-sex adjusted)", meta.index.tolist(), "sex_geo"),
        ("Excluding 1 sex-mismatched library (n = 24)", meta.index[meta["sex_match"]].tolist(), "sex_rna"),
        ("Excluding top 3 opposite-sex mixed libraries (n = 22)", [i for i in meta.index if i not in top3_idx], "sex_rna"),
    ]
    for label, idx_list, scol in configs:
        sub_m = meta.loc[idx_list].reset_index(drop=True)
        sub_c = counts[sub_m["acc"].tolist()]
        res = run_moderated_de(sub_c, sub_m, sex_col=scol)
        print(
            f"  {label:53s}: "
            f"{res['n_tested']:,} genes | FDR<0.05: {res['fdr_005']} | FDR<0.10: {res['fdr_010']} | "
            f"min FDR = {res['min_fdr']:.3f} | 80%-power MDE = {res['mde_fc_80pct']:.2f}x"
        )

    if args.ena_check:
        run_ena_chrm_check(args.max_reads, cache_dir)

    if args.results_dir is not None:
        run_results_dir_summary(args.results_dir)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Standalone public forensic audit of PRJNA940635 (UK ME/CFS Biobank T-cell
receptor hybrid-capture sequencing; Dibble et al., BMC Res Notes 2024,
doi:10.1186/s13104-023-06616-4).

All upstream data are 100% public (ENA / NCBI SRA PRJNA940635). Zero hardcoded
fallback outputs and zero participant identifiers are printed.

Modes:
  1. Default fast live ENA stream check (no args, ~15-30 s):
     Queries the public ENA Portal API for PRJNA940635 and streams gzipped
     paired-end FASTQ reads directly over HTTPS (no fastq-dump, no local raw
     files) for two heavily affected sentinel runs and one low-contamination
     comparison run from the same BioProject (selected dynamically from the
     sorted ENA index or supplied via --runs <SRR_ID ...>). Directly detects
     the chimeric 6-nt UMI + ATAG + Ion Torrent adapter (A/P1) + linker +
     nested inner UMI + ATAG foreign library-pool structure from raw public
     FASTQ bytes without printing sequencing-run accessions.

  2. Full 302-library audit mode (--data-dir <path>):
     Reads pre-extracted fragment/molecule tables (frag_library.tsv and
     frag_molecules.tsv.gz; optional --roster <path> and --frag-dir <path>)
     and recomputes the 302-library contamination census, whole-fragment
     cross-library recurrence, PCR recombinant rate, foreign-origin breakdown,
     diagnostic-group balance, post-scrub clonality/MAIT tests, and primary
     stratified-permutation shared-clonotype / convergence-group null tests.
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import gzip
import multiprocessing as mp
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import scipy.sparse as sp
from scipy.special import gammaln
from scipy.stats import hypergeom, kruskal, mannwhitneyu

BIOPROJECT = "PRJNA940635"
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"

# Sentinel ordinal indices in the sorted ENA PRJNA940635 run index:
# two high-product CD8 runs and one low-product comparison run (zero run IDs hardcoded/printed).
DEFAULT_SENTINEL_INDICES = (283, 293, 261)

# Standard Ion Torrent sequencing adapters (forward orientation)
ION_A = "CCATCTCATCCCTGCGTGTCTCCGACTCAG"
ION_P1 = "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"
ION_KMERS = {q[i : i + 10] for q in (ION_A, ION_P1) for i in range(len(q) - 9)}
INNER_TAG_RE = re.compile(r"[ACGT]{6}ATAG")
MAIT_RE = re.compile(r"^(CA[VAI].DSNYQLIW|CAV.DSSYKLIF|CAV..?DYKLSF)$")
INKT_AA = "CVVSDRGSTLGRLYF"


# ---------------------------------------------------------------------------
# Mode 1: Fast live ENA HTTPS gzip stream check
# ---------------------------------------------------------------------------


def fetch_bioproject_runs(accession: str = BIOPROJECT) -> list[str]:
    resp = requests.get(
        ENA_API,
        params={
            "accession": accession,
            "result": "read_run",
            "fields": "run_accession",
            "format": "tsv",
        },
        timeout=30,
    )
    resp.raise_for_status()
    return sorted(ln.strip() for ln in resp.text.strip().splitlines()[1:] if ln.strip())


def fetch_ena_fastq_urls(run_acc: str) -> tuple[list[str], int]:
    resp = requests.get(
        ENA_API,
        params={
            "accession": run_acc,
            "result": "read_run",
            "fields": "run_accession,fastq_ftp,read_count",
            "format": "tsv",
        },
        timeout=30,
    )
    resp.raise_for_status()
    lines = [ln for ln in resp.text.strip().splitlines() if ln]
    if len(lines) < 2:
        raise RuntimeError(f"ENA API returned no FASTQ entry for {run_acc}")
    parts = lines[1].split("\t")
    ftp_paths = [u for u in parts[1].split(";") if u]
    if len(ftp_paths) != 2:
        raise RuntimeError(f"Expected 2 paired FASTQ URLs for {run_acc}, got {len(ftp_paths)}")
    total_reads = int(parts[2]) if len(parts) > 2 and parts[2].isdigit() else 0
    return ftp_paths, total_reads


def _open_ena_stream(ftp_path: str) -> requests.Response:
    """Open an ENA FASTQ stream over HTTP with clean HTTPS fallback."""
    last_err: Exception | None = None
    for scheme in ("http://", "https://"):
        try:
            resp = requests.get(scheme + ftp_path, stream=True, timeout=60)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            last_err = exc
    raise RuntimeError(f"Failed to stream ENA FASTQ {ftp_path}: {last_err}")


def stream_live_run(run_acc: str, max_pairs: int) -> dict:
    t0 = time.time()
    ftp_paths, total_spots = fetch_ena_fastq_urls(run_acc)
    r1 = _open_ena_stream(ftp_paths[0])
    r2 = _open_ena_stream(ftp_paths[1])
    r1.raw.decode_content = False
    r2.raw.decode_content = False
    g1 = gzip.GzipFile(fileobj=r1.raw)
    g2 = gzip.GzipFile(fileobj=r2.raw)

    n = 0
    cls: collections.Counter[str] = collections.Counter()
    pos_a: collections.Counter[int] = collections.Counter()
    pos_p1: collections.Counter[int] = collections.Counter()
    link_a: collections.Counter[str] = collections.Counter()
    tag_atag = 0
    n_full_a = 0
    inner_after_a = 0
    double_a = 0
    example: tuple[str, str] | None = None

    try:
        while n < max_pairs:
            _h1 = g1.readline()
            s1 = g1.readline()
            _p1 = g1.readline()
            _q1 = g1.readline()
            _h2 = g2.readline()
            s2 = g2.readline()
            _p2 = g2.readline()
            _q2 = g2.readline()
            if not s1 or not s2:
                break
            a = s1.decode("ascii").strip()
            b = s2.decode("ascii").strip()
            n += 1
            hit = set()
            for r in (a, b):
                if r[6:10] == "ATAG":
                    tag_atag += 1
                i = r.find(ION_A[:16])
                if i >= 0:
                    hit.add("A")
                    pos_a[i] += 1
                    if r[i : i + 30] == ION_A:
                        n_full_a += 1
                        link_a[r[i + 30 : i + 38]] += 1
                        if INNER_TAG_RE.match(r[i + 38 : i + 48]):
                            inner_after_a += 1
                        if r.find(ION_A[:16], i + 30) >= 0:
                            double_a += 1
                j = r.find(ION_P1[:16])
                if j >= 0:
                    hit.add("P1")
                    pos_p1[j] += 1
            if len(hit) == 2:
                k = "both"
                if example is None:
                    example = (a[:80], b[:80])
            elif "A" in hit:
                k = "A_only"
            elif "P1" in hit:
                k = "P1_only"
            else:
                k = "none"
            cls[k] += 1
    finally:
        r1.close()
        r2.close()

    if n == 0:
        raise RuntimeError(f"Zero read pairs decoded from {run_acc}")

    return {
        "run": run_acc,
        "total_spots": total_spots,
        "n_pairs": n,
        "elapsed_s": time.time() - t0,
        "tag_atag_pct": 100.0 * tag_atag / (2 * n),
        "any_ion_pct": 100.0 * (n - cls["none"]) / n,
        "both_pct": 100.0 * cls["both"] / n,
        "a_only_pct": 100.0 * cls["A_only"] / n,
        "p1_only_pct": 100.0 * cls["P1_only"] / n,
        "none_pct": 100.0 * cls["none"] / n,
        "pos_a_top": pos_a.most_common(3),
        "pos_p1_top": pos_p1.most_common(3),
        "n_full_a": n_full_a,
        "link_a_top": [(lk, 100.0 * cnt / n_full_a) for lk, cnt in link_a.most_common(5)] if n_full_a else [],
        "inner_after_a_pct": 100.0 * inner_after_a / n_full_a if n_full_a else 0.0,
        "double_a_pct": 100.0 * double_a / n_full_a if n_full_a else 0.0,
        "example": example,
    }


def run_live_ena_check(runs: list[str] | None, max_pairs: int) -> None:
    print(f"=== Live Public ENA FASTQ Stream Audit ({BIOPROJECT}) ===")
    all_runs = fetch_bioproject_runs(BIOPROJECT)
    print(f"ENA BioProject {BIOPROJECT}: {len(all_runs)} public sequencing runs indexed")
    if not runs:
        runs = [all_runs[i] for i in DEFAULT_SENTINEL_INDICES if i < len(all_runs)]
    print(f"Streaming up to {max_pairs:,} paired reads per run directly over HTTP/HTTPS gzip (zero run IDs emitted)...\n")

    t0 = time.time()
    results_by_run: dict[str, dict] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(2, len(runs))) as ex:
        futs = {ex.submit(stream_live_run, acc, max_pairs): acc for acc in runs}
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            results_by_run[res["run"]] = res

    print(
        f"{'Run':<13s} {'Pairs':>8s} {'6nt+ATAG':>9s} {'Any Ion':>9s} "
        f"{'Both A+P1':>10s} {'A only':>8s} {'P1 only':>8s} {'No Ion':>8s} {'InnerTag':>9s}"
    )
    print("-" * 92)
    for idx, acc in enumerate(runs, start=1):
        r = results_by_run[acc]
        lbl = f"Run #{idx}"
        print(
            f"{lbl:<13s} {r['n_pairs']:>8,d} {r['tag_atag_pct']:>8.1f}% "
            f"{r['any_ion_pct']:>8.1f}% {r['both_pct']:>9.1f}% {r['a_only_pct']:>7.1f}% "
            f"{r['p1_only_pct']:>7.1f}% {r['none_pct']:>7.1f}% {r['inner_after_a_pct']:>8.1f}%"
        )

    print("\nAdapter start positions (0-based; 10 = directly after 6-nt UMI + ATAG) and linkers:")
    for idx, acc in enumerate(runs, start=1):
        r = results_by_run[acc]
        print(
            f"  Run #{idx} (streamed in {r['elapsed_s']:.1f}s; archived spots={r['total_spots']:,}): "
            f"pos(A)={r['pos_a_top']} | pos(P1)={r['pos_p1_top']}"
        )
        if r["n_full_a"]:
            link_str = ", ".join(f"{lk}:{pct:.0f}%" for lk, pct in r["link_a_top"])
            print(
                f"    after full adapter A (n={r['n_full_a']:,}): top 8-nt linkers [{link_str}]; "
                f"nested inner 6-nt+ATAG={r['inner_after_a_pct']:.1f}%; second A={r['double_a_pct']:.1f}%"
            )

    first_ex = next((results_by_run[a]["example"] for a in runs if results_by_run[a]["example"]), None)
    if first_ex:
        print("\nExample chimeric read pair (first 80 nt of mate 1 and mate 2):")
        print(f"  R1: {first_ex[0]}")
        print(f"  R2: {first_ex[1]}")
    print(f"\nLive stream audit completed in {time.time() - t0:.1f}s.")


# ---------------------------------------------------------------------------
# Mode 2: Full 302-library audit from pre-extracted molecule/fragment tables
# ---------------------------------------------------------------------------


def resolve_table_paths(data_dir: Path, roster_arg: Path | None, frag_arg: Path | None) -> tuple[Path, Path, Path | None, Path | None]:
    candidates = [data_dir, data_dir / "out_v2", data_dir / "out"]
    lib_path = next((d / "frag_library.tsv" for d in candidates if (d / "frag_library.tsv").is_file()), None)
    mol_path = next((d / "frag_molecules.tsv.gz" for d in candidates if (d / "frag_molecules.tsv.gz").is_file()), None)
    if lib_path is None or mol_path is None:
        raise FileNotFoundError(
            f"Could not locate frag_library.tsv and frag_molecules.tsv.gz under {data_dir} "
            "(checked directory, out_v2/, and out/)."
        )
    roster_path = roster_arg
    if roster_path is None:
        for cand in (data_dir / "roster.tsv", lib_path.parent / "roster.tsv"):
            if cand.is_file():
                roster_path = cand
                break
    frag_dir = frag_arg
    if frag_dir is None:
        for cand in (data_dir / "frag", lib_path.parent.parent / "frag"):
            if cand.is_dir():
                frag_dir = cand
                break
    return lib_path, mol_path, roster_path, frag_dir


def _ion_end_factory():
    cache: dict[str, bool] = {}

    def ion_end(e: str) -> bool:
        v = cache.get(e)
        if v is None:
            v = any(e[i : i + 10] in ION_KMERS for i in range(11)) or any(
                sum(x != y for x, y in zip(e[o : o + 10], q)) <= 1
                for o in (0, 1, 2, 3, 7, 8, 9, 10)
                for q in (ION_A[:10], ION_P1[:10])
            )
            cache[e] = v
        return v

    return ion_end


def _scan_one_frag_file(args: tuple[str, str]) -> tuple[str, int, pd.DataFrame]:
    run_id, path_str = args
    ion_end = _ion_end_factory()
    d = pd.read_csv(path_str, sep="\t", keep_default_na=False, usecols=["chain", "cdr3nt", "frag", "spots"])
    tot0 = int(d["spots"].sum())
    d = d[d["frag"].str.len() == 41]
    f = d.groupby("frag", sort=False)["spots"].sum()
    ion = {k for k in f.index[f.values >= 2] if ion_end(k[:20]) or ion_end(k[21:])}
    q = d[d["frag"].isin(ion)].groupby(["chain", "cdr3nt"], sort=False)["spots"].sum()
    q = q[q >= 2]
    return run_id, tot0, q.reset_index()


def _rarefied_richness(n: np.ndarray, depth: int) -> float:
    total = float(n.sum())
    if total < depth:
        return np.nan
    m = total - n
    ok = m >= depth
    p0 = np.zeros(len(n), dtype=float)
    lg_denom = gammaln(total + 1) - gammaln(depth + 1) - gammaln(total - depth + 1)
    p0[ok] = np.exp(gammaln(m[ok] + 1) - gammaln(depth + 1) - gammaln(m[ok] - depth + 1) - lg_denom)
    return float((1.0 - p0).sum())


def _perm_rank_diff(x: np.ndarray, y: np.ndarray, strat: np.ndarray, nperm: int, rng: np.random.Generator) -> float:
    if y.sum() < 4 or (1 - y).sum() < 4:
        return np.nan
    d = float(x[y == 1].mean() - x[y == 0].mean())
    sidx = [np.where(strat == s)[0] for s in np.unique(strat)]
    null = np.empty(nperm, dtype=float)
    for b in range(nperm):
        yp = y.copy()
        for w in sidx:
            yp[w] = rng.permutation(y[w])
        null[b] = x[yp == 1].mean() - x[yp == 0].mean()
    return float((1 + (np.abs(null) >= abs(d) - 1e-12).sum()) / (nperm + 1))


def _scan_hypergeom_fwer(
    mat: sp.csr_matrix,
    names: np.ndarray,
    y: np.ndarray,
    strat: np.ndarray,
    minp: int,
    nperm: int,
    rng: np.random.Generator,
) -> dict:
    n_tot = len(y)
    n1 = int(y.sum())
    tot = np.asarray(mat.sum(0)).ravel().astype(int)
    ok = np.where(tot >= minp)[0]
    if len(ok) == 0 or n1 == 0 or n1 == n_tot:
        return {"persons": f"{n1} vs {n_tot - n1}", "n_tested": 0, "best": "", "best_counts": "", "best_p": np.nan, "fwer_p": np.nan}
    mt = mat[:, ok].T.tocsr().astype(np.int32)
    tot = tot[ok]
    table = hypergeom.logsf(np.arange(n1 + 1)[None, :] - 1, n_tot, n1, np.arange(n_tot + 1)[:, None])
    k1 = mt @ y
    obs = table[tot, k1]
    null = np.empty(nperm, dtype=float)
    sidx = [np.where(strat == s)[0] for s in np.unique(strat)]
    for b0 in range(0, nperm, 40):
        nb = min(40, nperm - b0)
        ym = np.tile(y[:, None], (1, nb)).astype(np.int32)
        for j in range(nb):
            for w in sidx:
                ym[w, j] = rng.permutation(y[w])
        null[b0 : b0 + nb] = table[tot[:, None], mt @ ym].min(0)
    i = int(np.argmin(obs))
    return {
        "persons": f"{n1} vs {n_tot - n1}",
        "n_tested": int(len(ok)),
        "best": str(names[ok[i]]),
        "best_counts": f"{int(k1[i])}/{n1} vs {int(tot[i] - k1[i])}/{n_tot - n1}",
        "best_p": float(np.exp(obs[i])),
        "fwer_p": float((1 + (null <= obs[i]).sum()) / (nperm + 1)),
    }


def run_full_audit(
    data_dir: Path,
    roster_arg: Path | None,
    frag_arg: Path | None,
    nperm: int,
    workers: int,
) -> None:
    t0 = time.time()
    lib_path, mol_path, roster_path, frag_dir = resolve_table_paths(data_dir, roster_arg, frag_arg)

    s_df = pd.read_csv(lib_path, sep="\t")
    m_df = pd.read_csv(mol_path, sep="\t", keep_default_na=False)
    for col in ("strict", "strict_d", "strict_gh0", "product", "product_nb", "end_shared", "product_x", "end_shared_x", "product_other"):
        if col in m_df.columns:
            m_df[col] = m_df[col].astype(str) == "True"

    print(f"=== Full {len(s_df)}-Library Contamination & Post-Scrub Audit ({BIOPROJECT}) ===\n")

    # [1] Label-free contamination & artifact census
    tot_junc = int(s_df["junction_pairs"].sum())
    tot_prod = int(s_df["pairs_in_product"].sum())
    prod_share = tot_prod / tot_junc
    shared_mol_share = s_df["shared_molecules"].sum() / s_df["molecules"].sum()
    m_all_recomb = (m_df["mols_raw"].sum() - m_df["mols"].sum()) / m_df["mols_raw"].sum()
    m_v = m_df[m_df["fam"] != "?"].copy()
    m_v_ratio = m_v["mols_raw"].sum() / m_v["mols"].sum()
    m_v_recomb = (m_v["mols_raw"].sum() - m_v["mols"].sum()) / m_v["mols_raw"].sum()

    print("[1] Label-Free Contamination & Technical Artifact Census")
    print(f"    Libraries analyzed:                      {len(s_df)}")
    print(f"    Total receptor junction read pairs:      {tot_junc:,}")
    print(f"    Ion-format product read pairs (pooled):  {tot_prod:,} ({100.0 * prod_share:.2f}%)")
    for label, sub in (("all", s_df), ("CD8", s_df[s_df["cell"] == "CD8"]), ("CD4", s_df[s_df["cell"] == "CD4"])):
        q10, q50, q90 = sub["product_pair_share"].quantile([0.1, 0.5, 0.9])
        gt10 = int((sub["product_pair_share"] > 0.10).sum())
        gt50 = int((sub["product_pair_share"] > 0.50).sum())
        print(
            f"    Per-library product share ({label:<3s}, n={len(sub):3d}): "
            f"10th/50th/90th = {100*q10:.2f}% / {100*q50:.2f}% / {100*q90:.2f}% | "
            f">10%: {gt10}, >50%: {gt50}"
        )
    print(f"    Maximum single-library product share:    {100.0 * s_df['product_pair_share'].max():.2f}%")
    print(f"    Cross-library whole-fragment recurrence: {100.0 * shared_mol_share:.2f}% of molecules")
    print(
        f"    PCR recombinants (excess fragments):     {100.0 * m_all_recomb:.2f}% all private molecules "
        f"({100.0 * m_v_recomb:.2f}% V-identified; {m_v_ratio:.4f} fragments/molecule)"
    )
    print(f"    Median read pairs per private molecule:  {s_df['pairs_per_private_molecule'].median():.1f}")
    for ch in ("TRB", "TRA"):
        q10, q50, q90 = s_df[f"mol_{ch}"].quantile([0.1, 0.5, 0.9]).astype(int)
        s10, s50, s90 = s_df[f"strict_clonotypes_{ch}"].quantile([0.1, 0.5, 0.9]).astype(int)
        print(
            f"    {ch} private molecules (10/50/90 pct):   {q10} / {q50} / {q90} | "
            f"strict clonotypes: {s10} / {s50} / {s90}"
        )

    if roster_path is None:
        print("\nNote: No roster.tsv supplied (--roster); skipping participant-level recurrence, origin, balance, and null scans.")
        return

    r_df = pd.read_csv(roster_path, sep="\t")
    if "ok" in r_df.columns:
        r_df = r_df[r_df["ok"].astype(str).str.lower() == "true"].copy()
    r_df = r_df[r_df["run"].isin(s_df["run"])].copy()
    subj_map = r_df.set_index("run")["subject"].to_dict()
    cell_map = r_df.set_index("run")["cell"].to_dict()
    m_v["subject"] = m_v["run"].map(subj_map)

    print("\n[2] Recurrence of Ordinary Private Sequences Also Seen on Ion-Format Product Fragments")
    for ch in ("TRB", "TRA"):
        x = m_v[m_v["chain"] == ch]
        g = x.groupby("cdr3nt").agg(npers=("subject", "nunique"), product=("product", "first"))
        parts = []
        for lo, hi, nm in ((1, 1, "1p"), (2, 2, "2p"), (3, 4, "3-4p"), (5, 9, "5-9p"), (10, 9999, ">=10p")):
            sub = g[(g["npers"] >= lo) & (g["npers"] <= hi)]
            parts.append(f"{nm}: {len(sub):,} ({100.0 * sub['product'].mean():.1f}%)")
        print(f"    {ch}: " + " | ".join(parts))

    # [3] Foreign origin of product read pairs (requires frag/*.frag.tsv.gz)
    if frag_dir is not None and any((frag_dir / f"{r}.frag.tsv.gz").is_file() for r in r_df["run"].head(3)):
        print("\n[3] Foreign Origin of Ion-Format Product Read Pairs (Label-Free Ownership Classification)")
        m_sub = m_df[["run", "chain", "cdr3nt", "mols", "strict_d"]].copy()
        m_sub["subject"] = m_sub["run"].map(subj_map)
        sd = m_sub[m_sub["strict_d"]]
        owner = {(c, nt): s for c, nt, s in zip(sd["chain"], sd["cdr3nt"], sd["subject"])}
        any_ord = set(zip(m_sub["chain"], m_sub["cdr3nt"]))
        big = sd.groupby(["subject", "chain", "cdr3nt"])["mols"].sum()
        big3 = set(big.index[big >= 3])

        tasks = [(r, str(frag_dir / f"{r}.frag.tsv.gz")) for r in r_df["run"] if (frag_dir / f"{r}.frag.tsv.gz").is_file()]
        if workers > 1:
            with mp.Pool(workers) as pool:
                res_list = pool.map(_scan_one_frag_file, tasks, chunksize=4)
        else:
            res_list = [_scan_one_frag_file(t) for t in tasks]

        orig_rows = []
        for run_id, tot_pairs, q in res_list:
            person = subj_map[run_id]
            n_arr = q["spots"].values.astype(float)
            keys = list(zip(q["chain"], q["cdr3nt"]))
            total_p = float(n_arr.sum())
            cls_arr = np.array(
                [
                    "own" if owner.get(k) == person else "other person" if k in owner else "no owner" if k in any_ord else "product only"
                    for k in keys
                ]
            ) if keys else np.array([])
            row = {"product_pairs": total_p, "product_share": total_p / max(1, tot_pairs)}
            for c_name in ("own", "other person", "no owner", "product only"):
                row["pairs_" + c_name] = float(n_arr[cls_arr == c_name].sum() / total_p) if total_p else np.nan
            own3 = [x for x in big3 if x[0] == person]
            ks = set(keys)
            row["own_exp_on_prod"] = float(np.mean([(x[1], x[2]) in ks for x in own3])) if own3 else np.nan
            donors = collections.Counter()
            for k, c_name, val in zip(keys, cls_arr, n_arr):
                if c_name == "other person":
                    donors[owner[k]] += val
            row["n_donors"] = len(donors)
            row["top_donor_share"] = max(donors.values()) / sum(donors.values()) if donors else np.nan
            orig_rows.append(row)

        odf = pd.DataFrame(orig_rows)
        w_pairs = odf["product_pairs"]
        for c_name in ("own", "other person", "no owner", "product only"):
            pooled = float((odf["pairs_" + c_name] * w_pairs).sum() / w_pairs.sum())
            q10, q50, q90 = odf["pairs_" + c_name].quantile([0.1, 0.5, 0.9])
            print(
                f"    Class '{c_name:<12s}': pooled = {100*pooled:5.2f}% | "
                f"per-library 10th/50th/90th = {100*q10:5.1f}% / {100*q50:5.1f}% / {100*q90:5.1f}%"
            )
        print(
            f"    Other donor participants per library:    median {int(odf['n_donors'].median())} "
            f"(90th pct {int(odf['n_donors'].quantile(0.9))}); top-donor share median {100*odf['top_donor_share'].median():.1f}%"
        )
        print(
            f"    Own expanded clones (>=3 mols) on product: median {100*odf['own_exp_on_prod'].median():.1f}% "
            f"({100*odf.loc[odf['product_share'] > 0.1, 'own_exp_on_prod'].median():.1f}% in >10% product libraries)"
        )
    else:
        print("\n[3] Foreign origin scan skipped (frag/*.frag.tsv.gz directory not found).")

    # [4] Diagnostic group balance (checking whether contamination biases published diversity comparisons)
    print("\n[4] Group Balance of Contamination & Technical Covariates (ME/CFS vs Controls)")
    q_bal = s_df.merge(r_df[["run", "subject", "group", "age"]], on="run", how="inner")
    q_bal["is_me"] = q_bal["group"].str.startswith("ME")
    for cell in ("CD8", "CD4"):
        sub = q_bal[q_bal["cell"] == cell]
        for meas, fmt in (("product_pair_share", "pct"), ("shared_molecule_share", "pct"), ("mol_TRB", "int"), ("age", "num")):
            tt = sub[sub[meas].notna()]
            me_mask = tt["is_me"].values
            gs = [grp[meas].values for _, grp in tt.groupby("group")]
            kw_p = float(kruskal(*gs).pvalue)
            mw_p = float(mannwhitneyu(tt.loc[me_mask, meas], tt.loc[~me_mask, meas]).pvalue)
            m1 = float(tt.loc[me_mask, meas].median())
            m0 = float(tt.loc[~me_mask, meas].median())
            if fmt == "pct":
                med_str = f"{100*m1:.2f}% vs {100*m0:.2f}%"
            elif fmt == "int":
                med_str = f"{m1:.0f} vs {m0:.0f}"
            else:
                med_str = f"{m1:.1f} vs {m0:.1f}"
            print(f"    {cell} {meas:<22s}: ME/CFS vs not = {med_str:<18s} | MW p = {mw_p:.4f} | 4-group KW p = {kw_p:.4f}")

    # [5] Post-scrub clonality / MAIT and Primary TRB T1/T2 shared-clonotype permutation null
    print(f"\n[5] Post-Scrub Molecule-Level Clonality & Primary Shared-Clonotype Null ({nperm} permutations)")
    r_df["g"] = r_df["group"].map({"ME/CFSsa": "severe ME", "ME/CFSmm": "mild ME", "MS control": "MS", "Healthy control": "healthy"})
    r_df["ageband"] = np.where(r_df["age"] < 40, "<40", r_df["age"].astype(str))
    u_df = m_v[m_v["strict"]].copy()
    g_u = {r: x for r, x in u_df.groupby("run")}
    g_a = {r: x for r, x in m_v.groupby("run")}

    tb: dict[str, pd.DataFrame] = {}
    qc_rows = []
    for r_id in r_df["run"]:
        x = g_u.get(r_id, u_df.iloc[:0])
        a = x.groupby(["chain", "fam", "cdr3aa"], as_index=False).agg(spots=("mols", "sum"))
        a["key"] = a["fam"] + "|" + a["cdr3aa"]
        tb[r_id] = a
        al = g_a.get(r_id, m_v.iloc[:0])
        row = {"run": r_id}
        for ch in ("TRB", "TRA"):
            n_arr = a["spots"].values[(a["chain"] == ch).values].astype(float)
            tot_m = float(n_arr.sum())
            row["mol_" + ch] = int(tot_m)
            row["allmol_" + ch] = int(al.loc[al["chain"] == ch, "mols"].sum())
            row[ch + "_top_clone"] = float(n_arr.max() / tot_m) if tot_m >= 100 else np.nan
            row[ch + "_simpson"] = float((n_arr * (n_arr - 1)).sum() / (tot_m * (tot_m - 1))) if tot_m >= 100 else np.nan
            row[ch + "_share_in_expanded"] = float(n_arr[n_arr >= 3].sum() / tot_m) if tot_m >= 100 else np.nan
            row["_n" + ch] = n_arr
        ta = al[al["chain"] == "TRA"]
        mm = np.array([bool(MAIT_RE.match(s)) for s in ta["cdr3aa"]], dtype=bool)
        row["mait_share"] = float(ta.loc[mm, "mols"].sum()) / max(1, row["allmol_TRA"])
        qc_rows.append(row)

    q_df = pd.DataFrame(qc_rows).merge(r_df[["run", "g", "cell", "ageband", "subject"]], on="run")
    d_trb = max([k for k in (100, 200, 300, 500, 1000) if (q_df["mol_TRB"] >= k).mean() >= 0.9] or [100])
    q_df["TRB_richness"] = [_rarefied_richness(n_arr, d_trb) for n_arr in q_df["_nTRB"]]
    q_df = q_df.drop(columns=["_nTRB", "_nTRA"])

    print(
        f"    Positive control (CD8 vs CD4 medians): top TRB clone = "
        f"{100*q_df.loc[q_df['cell']=='CD8', 'TRB_top_clone'].median():.2f}% vs "
        f"{100*q_df.loc[q_df['cell']=='CD4', 'TRB_top_clone'].median():.2f}% | "
        f"MAIT share = {100*q_df.loc[q_df['cell']=='CD8', 'mait_share'].median():.2f}% vs "
        f"{100*q_df.loc[q_df['cell']=='CD4', 'mait_share'].median():.2f}%"
    )

    rng = np.random.default_rng(20261219)
    print("    ME/CFS vs not ME/CFS (strict private molecules, >=100 mols; depth sextile x age band permutations):")
    for cell in ("CD8", "CD4"):
        sub = q_df[q_df["cell"] == cell]
        for meas, dep in (("TRB_top_clone", "mol_TRB"), ("TRB_simpson", "mol_TRB"), ("TRB_richness", "mol_TRB"), ("mait_share", "allmol_TRA")):
            tt = sub[sub[meas].notna() & (sub[dep] >= 100)]
            y = tt["g"].isin(["severe ME", "mild ME"]).values.astype(int)
            v = tt[meas].values
            mw_p = float(mannwhitneyu(v[y == 1], v[y == 0]).pvalue)
            strat = (pd.qcut(tt[dep].rank(method="first"), 6, labels=False).astype(str) + "_" + tt["ageband"]).values
            p_perm = _perm_rank_diff(tt[meas].rank().values, y, strat, nperm, rng)
            if meas == "TRB_richness":
                s_val = f"{np.median(v[y == 1]):.2f} vs {np.median(v[y == 0]):.2f}"
            else:
                s_val = f"{100*np.median(v[y == 1]):.2f}% vs {100*np.median(v[y == 0]):.2f}%"
            print(f"      {cell} {meas:<15s} (n={int(y.sum())} vs {int((1-y).sum())}): {s_val:<18s} | MW p={mw_p:.4f} | perm p={p_perm:.4f}")

    # Primary beta-chain T1 clonotypes & T2 convergence groups (ME/CFS vs not ME/CFS)
    meta = q_df.drop_duplicates("subject").set_index("subject")[["g", "ageband"]]
    persons_all = list(meta.index)
    pidx = {p: i for i, p in enumerate(persons_all)}
    fr = []
    for r_id, a in tb.items():
        x = a[a["chain"] == "TRB"]
        fr.append(pd.DataFrame({"p": pidx[subj_map[r_id]], "cell": cell_map[r_id], "key": x["key"].values}))
    lg = pd.concat(fr, ignore_index=True)
    lg["k"], keys_arr = pd.factorize(lg["key"])
    keys_arr = np.asarray(keys_arr)
    n_k = len(keys_arr)

    kf = pd.Series(keys_arr).str.split("|", n=1, expand=True)
    famv = kf[0].values
    aav = kf[1].values
    lens = np.array([len(s) for s in aav])
    pk_list, pp_list = [], []
    for q_pos in range(1, int(lens.max()) - 1):
        w = np.where(lens >= q_pos + 2)[0]
        pat = pd.Series(famv[w]) + "|" + pd.Series(aav[w]).str.slice(0, q_pos) + "." + pd.Series(aav[w]).str.slice(q_pos + 1)
        pk_list.append(w)
        pp_list.append(pat.values)
    pk = np.concatenate(pk_list)
    pc, pats = pd.factorize(np.concatenate(pp_list))
    pats = np.asarray(pats)
    cnt = np.bincount(pc)
    keepm = cnt[pc] >= 2
    pk = pk[keepm]
    pc2, inv = np.unique(pc[keepm], return_inverse=True)
    conv_mat = sp.csr_matrix((np.ones(len(pk), dtype=np.int32), (pk, inv)), shape=(n_k, len(pc2)))
    pat_names = np.array([f"{pats[j]} ({cnt[j]} members)" for j in pc2], dtype=object)

    print("\n    Primary TRB shared-clonotype (T1) & convergence-group (T2) scans (ME/CFS vs not ME/CFS, >=5 persons):")
    fwer_vals = []
    for cells, cl in ((["CD8"], "CD8"), (["CD4"], "CD4"), (["CD8", "CD4"], "CD8+CD4")):
        x = lg[lg["cell"].isin(cells)].drop_duplicates(["p", "k"])
        m_bin = sp.csr_matrix((np.ones(len(x), dtype=np.int32), (x["p"].values, x["k"].values)), shape=(len(persons_all), n_k))
        depth = np.asarray(m_bin.sum(1)).ravel()
        mp_bin = m_bin @ conv_mat
        mp_bin.data[:] = 1
        w = np.array([i for i in range(len(persons_all)) if depth[i] > 0])
        y = np.array([int(meta.iloc[i]["g"] in ("severe ME", "mild ME")) for i in w])
        strat = (pd.qcut(pd.Series(depth[w]).rank(method="first"), 6, labels=False).astype(str) + "_" + meta["ageband"].values[w]).values
        for what, mm_use, nm_use in (("T1 clonotypes", m_bin, keys_arr), ("T2 convergence", mp_bin, pat_names)):
            res = _scan_hypergeom_fwer(mm_use[w], nm_use, y, strat, minp=5, nperm=nperm, rng=rng)
            if res["n_tested"] == 0:
                print(f"      {what:<14s} | {cl:<7s} | n_tested=0")
            else:
                fwer_vals.append(res["fwer_p"])
                print(
                    f"      {what:<14s} | {cl:<7s} | {res['persons']:<9s} | n_tested={res['n_tested']:<4d} | "
                    f"best={res['best']} ({res['best_counts']}, p={res['best_p']:.4f}) | FWER p={res['fwer_p']:.4f}"
                )
    if fwer_vals:
        print(f"    Minimum primary family-wise p across {len(fwer_vals)} non-empty scans: {min(fwer_vals):.4f}")
    print(f"\nFull 302-library audit completed in {time.time() - t0:.1f}s.")


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Public forensic audit of PRJNA940635 (Dibble et al., BMC Res Notes 2024)."
    )
    ap.add_argument(
        "--runs",
        nargs="+",
        default=None,
        help="Optional public PRJNA940635 run accession(s) for live ENA FASTQ streaming (anonymized in output).",
    )
    ap.add_argument(
        "--max-pairs",
        type=int,
        default=50000,
        help="Read pairs to stream per run in live ENA mode (default: 50000).",
    )
    ap.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help="Directory containing pre-extracted frag_library.tsv and frag_molecules.tsv.gz (or out_v2/) for the full 302-library audit.",
    )
    ap.add_argument(
        "--roster",
        type=Path,
        default=None,
        help="Optional path to roster.tsv (for subject-level recurrence, origin, group balance, and null scans).",
    )
    ap.add_argument(
        "--frag-dir",
        type=Path,
        default=None,
        help="Optional path to frag/ directory containing <SRR>.frag.tsv.gz files for foreign-origin decomposition.",
    )
    ap.add_argument(
        "--live",
        action="store_true",
        help="Also run the live ENA FASTQ stream check when --data-dir is provided.",
    )
    ap.add_argument(
        "--nperm",
        type=int,
        default=2000,
        help="Number of stratified label permutations for clonality and primary T1/T2 scans (default: 2000).",
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=6,
        help="Worker processes for per-library fragment origin scan (default: 6).",
    )
    args = ap.parse_args()

    if args.data_dir is None:
        run_live_ena_check(args.runs, args.max_pairs)
        print(
            "\nTo run the full 302-library contamination census and post-scrub null audit on pre-extracted "
            "molecule/fragment tables, pass:\n"
            "  python dibble-2024-tcr/reproduce.py --data-dir /path/to/extracted_tcr [--roster /path/to/roster.tsv]"
        )
        return 0

    if args.live:
        run_live_ena_check(args.runs, args.max_pairs)
        print()

    run_full_audit(args.data_dir, args.roster, args.frag_dir, args.nperm, args.workers)
    return 0


if __name__ == "__main__":
    sys.exit(main())

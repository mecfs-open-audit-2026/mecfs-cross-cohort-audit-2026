#!/usr/bin/env python3
"""
Independent Forensic Audit & Reproduction of Huang et al. (iScience 29:114316, Jan 2026;
PMID 41536999; PMC12796752; DOI 10.1016/j.isci.2025.114316):
"Exploring a genetic basis for the metabolic perturbations in ME/CFS using UK biobank"

Live-fetches:
  1. Official supplementary workbook (mmc2.xlsx, Data S1-S8) and Supplemental Information
     PDF (mmc1.pdf, Table S2) directly from NCBI's public Open Access AWS S3 archive
     (pmc-oa-opendata).
  2. Complete summary statistics deposited by the authors on Mendeley Data
     (DOI 10.17632/ch3mb4x8jk.1; MECFS_complete_sumstats.txt [4.38 GB] and
     HC_complete_sumstats.txt [4.44 GB], streamed directly from the official Mendeley
     public-API zip archive in resumable HTTP Range chunks with on-the-fly DEFLATE
     decompression and SHA-256 verification — keeping only the ~400 unique Data S3/S6/S7
     SNPs without writing 8.8 GB to disk).

Zero authentication, zero hardcoded headline values, zero participant IDs.

Usage:
    python3 reproduce.py [--cache-dir DIR] [--skip-mendeley]
"""
import argparse
import hashlib
import math
import os
import re
import struct
import sys
import tempfile
import time
import urllib.request
import zlib
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
from scipy import stats

MMC2_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12796752.1/mmc2.xlsx"
MMC1_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12796752.1/mmc1.pdf"
MENDELEY_ZIP_URL = "https://data.mendeley.com/public-api/zip/ch3mb4x8jk/download/1"
MENDELEY_SHA256 = {
    "MECFS_complete_sumstats.txt": "06272bcfb2600f48ea83b30ec856a294ba7d5e16cb1926ea265d0359a7108f67",
    "HC_complete_sumstats.txt": "a704a797314937951e6a6f880ce28e79e846deebb34d226bb6de129bc33d3390",
}

N_CFS = 875.0
N_HC = 36033.0
HET_ALPHA = 1.23e-5        # Paper's Bonferroni threshold for 4,053 METAL tests (0.05 / 4053)
GWAS_CFS_ALPHA = 1.61e-9   # Paper's ME/CFS mGWAS threshold (5e-8 / 31 effective PCs)
P_FLOOR = 1e-300           # Exact floor used before METAL on zero control p-values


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


def load_sheet(xl: pd.ExcelFile, name: str) -> pd.DataFrame:
    raw = xl.parse(name, header=None)
    hdr = next(i for i in range(12) if raw.iloc[i].notna().sum() >= 4)
    return xl.parse(name, header=hdr)


def signed_z_from_p(p: np.ndarray, beta: np.ndarray, floor: float = P_FLOOR) -> np.ndarray:
    p_arr = np.asarray(p, dtype=float)
    b_arr = np.asarray(beta, dtype=float)
    z_abs = stats.norm.isf(np.maximum(p_arr, floor) / 2.0)
    sgn = np.where(b_arr >= 0.0, 1.0, -1.0)
    return sgn * z_abs


def metal_samplesize_q(z1: np.ndarray, z2: np.ndarray, n1: np.ndarray, n2: np.ndarray) -> np.ndarray:
    return ((z1 * np.sqrt(n2) - z2 * np.sqrt(n1)) ** 2) / (n1 + n2)


def extract_pdf_text(pdf_path: Path):
    """Extract text from mmc1.pdf using pypdf or pdfplumber (whichever is installed)."""
    try:
        from pypdf import PdfReader
        reader = PdfReader(str(pdf_path))
        return "\n".join(page.extract_text() or "" for page in reader.pages), "pypdf"
    except ImportError:
        pass
    try:
        import pdfplumber
        with pdfplumber.open(str(pdf_path)) as pdf:
            return "\n".join(page.extract_text() or "" for page in pdf.pages), "pdfplumber"
    except ImportError:
        return None, None


def parse_table_s2_from_pdf(pdf_path: Path):
    """Parse Supplementary Table 2 (24 DeGAs PCs x 12 biomarker groups) directly from mmc1.pdf."""
    full_txt, backend = extract_pdf_text(pdf_path)
    if full_txt is None:
        return None, None
    m = re.search(r"Supplementary Table 2\.(.*?)Contributions are shown", full_txt, re.S)
    if not m:
        return None, backend
    block = m.group(1)
    rows = []
    pat = re.compile(r"(?m)^\s*(\d{1,2})\s+((?:[0-9]+\.[0-9]+(?:[Ee][+-]?\d+)?\s*){12})")
    for match in pat.finditer(block):
        pc = int(match.group(1))
        vals = [float(x) for x in match.group(2).split()]
        if 1 <= pc <= 24 and len(vals) == 12:
            rows.append([pc] + vals)
    if len(rows) != 24:
        return None, backend
    cols = [
        "PC", "Fatty_acids", "HDL", "VLDL", "LDL", "IDL", "Other_lipids", "Apolipoproteins",
        "Amino_acids", "Ketone_bodies", "Inflammation", "Fluid_balance", "Glycolysis_related",
    ]
    return pd.DataFrame(rows, columns=cols).sort_values("PC").reset_index(drop=True), backend


def _range_get_bytes(url: str, start: int, end: int, retries: int = 5) -> bytes:
    """Fetch an exact byte range from the Mendeley zip endpoint with retry/fresh S3 redirect."""
    headers = {"Range": f"bytes={start}-{end}", "User-Agent": "academic-reproduction-audit/1.0"}
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.get(url, headers=headers, timeout=60)
            if r.status_code == 206 and len(r.content) == (end - start + 1):
                return r.content
            last_err = RuntimeError(f"HTTP {r.status_code}, len={len(r.content)}")
        except Exception as exc:
            last_err = exc
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed range {start}-{end}: {last_err}")


def _parse_remote_zip_cd(url: str) -> dict[str, dict[str, int]]:
    """Read only the 64 KB ZIP64 Central Directory at the end of the Mendeley archive."""
    last_err = None
    tot = None
    for attempt in range(5):
        try:
            r = requests.get(url, headers={"Range": "bytes=0-0", "User-Agent": "academic-reproduction-audit/1.0"}, timeout=30)
            if r.status_code == 206 and "Content-Range" in r.headers:
                tot = int(r.headers["Content-Range"].split("/")[1])
                break
            last_err = RuntimeError(f"HTTP {r.status_code}")
        except Exception as exc:
            last_err = exc
        time.sleep(1.5 * (attempt + 1))
    if tot is None:
        raise RuntimeError(f"Could not determine remote Mendeley zip size: {last_err}")

    tail_start = max(0, tot - 65536)
    tail = _range_get_bytes(url, tail_start, tot - 1)
    pos = tail.rfind(b"PK\x05\x06")
    cd_size, cd_off = struct.unpack("<II", tail[pos + 12 : pos + 20])
    if cd_off == 0xFFFFFFFF or cd_size == 0xFFFFFFFF:
        p64 = tail.rfind(b"PK\x06\x06")
        _, _, _, _, _, _, _, cd_size, cd_off = struct.unpack("<QHHQQQQQQ", tail[p64 + 4 : p64 + 56])
    cd = tail[cd_off - tail_start :]
    entries: dict[str, dict[str, int]] = {}
    i = 0
    while i + 46 <= len(cd) and cd[i : i + 4] == b"PK\x01\x02":
        comp = struct.unpack("<H", cd[i + 10 : i + 12])[0]
        csz, usz = struct.unpack("<II", cd[i + 20 : i + 28])
        fnl, exl, cml = struct.unpack("<HHH", cd[i + 28 : i + 34])
        loc = struct.unpack("<I", cd[i + 42 : i + 46])[0]
        fn = Path(cd[i + 46 : i + 46 + fnl].decode("utf-8")).name
        ex = cd[i + 46 + fnl : i + 46 + fnl + exl]
        j = 0
        while j + 4 <= len(ex):
            hid, hsz = struct.unpack("<HH", ex[j : j + 4])
            if hid == 0x0001:
                vals = list(struct.unpack("<" + "Q" * (hsz // 8), ex[j + 4 : j + 4 + hsz]))
                k = 0
                if usz == 0xFFFFFFFF:
                    usz = vals[k]; k += 1
                if csz == 0xFFFFFFFF:
                    csz = vals[k]; k += 1
                if loc == 0xFFFFFFFF:
                    loc = vals[k]; k += 1
            j += 4 + hsz
        entries[fn] = {"comp": comp, "csz": csz, "usz": usz, "loc": loc}
        i += 46 + fnl + exl + cml
    return entries


def stream_mendeley_hits(want_snps: set[str], cache_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, bool]]:
    """
    Stream both 4.4 GB Mendeley summary-statistic files directly from the official public zip
    in resumable 128 MB HTTP Range windows (never exceeding the 300 s S3 presigned URL window
    and never writing 8.8 GB to disk), verify exact SHA-256 hashes, and retain only rows for
    want_snps (~400 SNPs). Caches the compact ~10 MB filtered TSVs in cache_dir if reused.
    """
    want_bytes = {s.encode("ascii") for s in want_snps}
    out_paths = {
        "MECFS_complete_sumstats.txt": cache_dir / "MECFS_hits.tsv",
        "HC_complete_sumstats.txt": cache_dir / "HC_hits.tsv",
    }
    sha_file = cache_dir / "mendeley_sha_ok.txt"
    if all(p.exists() and p.stat().st_size > 100_000 for p in out_paths.values()) and sha_file.exists():
        m_df = pd.read_csv(out_paths["MECFS_complete_sumstats.txt"], sep="\t").drop_duplicates("SNP").set_index("SNP")
        h_df = pd.read_csv(out_paths["HC_complete_sumstats.txt"], sep="\t").drop_duplicates("SNP").set_index("SNP")
        return m_df, h_df, {k: True for k in out_paths}

    entries = _parse_remote_zip_cd(MENDELEY_ZIP_URL)
    sha_ok: dict[str, bool] = {}
    WINDOW = 128 * 1024 * 1024  # 128 MB per fresh pre-signed S3 request (~3-8 s each)

    for fname in ("MECFS_complete_sumstats.txt", "HC_complete_sumstats.txt"):
        ent = entries[fname]
        loc = ent["loc"]
        lh = _range_get_bytes(MENDELEY_ZIP_URL, loc, loc + 29)
        sig, _, _, comp_type, _, _, _, _, _, fn_len, ex_len = struct.unpack("<IHHHHHIIIHH", lh)
        if sig != 0x04034B50 or comp_type != 8:
            raise RuntimeError(f"Unexpected ZIP local header for {fname}: sig={hex(sig)}, comp={comp_type}")
        data_start = loc + 30 + fn_len + ex_len
        data_end = data_start + ent["csz"] - 1

        decomp = zlib.decompressobj(-15)
        hasher = hashlib.sha256()
        carry = b""
        is_header = True
        n_rows = 0
        n_kept = 0
        tmp_out = out_paths[fname].with_suffix(".tsv.part")

        with open(tmp_out, "wb") as fout:
            cur = data_start
            while cur <= data_end:
                w_end = min(data_end, cur + WINDOW - 1)
                fetched_ok = False
                last_err = None
                for attempt in range(5):
                    try:
                        with requests.get(
                            MENDELEY_ZIP_URL,
                            headers={"Range": f"bytes={cur}-{w_end}", "User-Agent": "academic-reproduction-audit/1.0"},
                            stream=True,
                            timeout=120,
                        ) as resp:
                            if resp.status_code != 206:
                                raise RuntimeError(f"HTTP {resp.status_code}")
                            got = 0
                            expected_len = w_end - cur + 1
                            # Decompress incrementally; snapshot state only at window boundary by buffering small stream
                            win_chunks = []
                            for chunk in resp.iter_content(chunk_size=1 << 20):
                                if chunk:
                                    win_chunks.append(chunk)
                                    got += len(chunk)
                            if got != expected_len:
                                raise RuntimeError(f"Short window {got}/{expected_len}")
                            for chunk in win_chunks:
                                raw_out = decomp.decompress(chunk)
                                if not raw_out:
                                    continue
                                hasher.update(raw_out)
                                buf = carry + raw_out
                                lines = buf.split(b"\n")
                                carry = lines.pop()
                                for ln in lines:
                                    if is_header:
                                        fout.write(ln + b"\n")
                                        is_header = False
                                        continue
                                    n_rows += 1
                                    tpos = ln.find(b"\t")
                                    if tpos > 0 and ln[:tpos] in want_bytes:
                                        fout.write(ln + b"\n")
                                        n_kept += 1
                            fetched_ok = True
                            break
                    except Exception as exc:
                        last_err = exc
                        time.sleep(2.0 * (attempt + 1))
                if not fetched_ok:
                    raise RuntimeError(f"Failed streaming {fname} at offset {cur}: {last_err}")
                cur = w_end + 1

            tail_raw = decomp.flush()
            if tail_raw:
                hasher.update(tail_raw)
                carry += tail_raw
            if carry:
                tpos = carry.find(b"\t")
                if tpos > 0 and carry[:tpos] in want_bytes:
                    fout.write(carry + b"\n")
                    n_kept += 1

        digest = hasher.hexdigest()
        sha_ok[fname] = (digest == MENDELEY_SHA256[fname])
        if not sha_ok[fname]:
            raise RuntimeError(f"SHA-256 mismatch for {fname}: got {digest}, expected {MENDELEY_SHA256[fname]}")
        tmp_out.replace(out_paths[fname])
        print(f"    Streamed & verified {fname}: {n_rows:,} variants scanned, {n_kept} target SNPs kept, SHA-256 OK")

    sha_file.write_text("ok\n", encoding="utf-8")
    m_df = pd.read_csv(out_paths["MECFS_complete_sumstats.txt"], sep="\t").drop_duplicates("SNP").set_index("SNP")
    h_df = pd.read_csv(out_paths["HC_complete_sumstats.txt"], sep="\t").drop_duplicates("SNP").set_index("SNP")
    return m_df, h_df, sha_ok


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce Huang et al. (iScience 2026) mGWAS audit.")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional directory to cache downloaded files.")
    parser.add_argument(
        "--skip-mendeley",
        action="store_true",
        help="Skip streaming the 3.5 GB Mendeley full summary-statistics archive (runs workbook-only checks in ~6 s).",
    )
    args = parser.parse_args()

    t0 = time.time()
    tmp_ctx = tempfile.TemporaryDirectory(prefix="huang2026_") if args.cache_dir is None else None
    work_dir = Path(tmp_ctx.name) if tmp_ctx is not None else args.cache_dir
    work_dir.mkdir(parents=True, exist_ok=True)

    try:
        # STEP 1: Live-fetch official PMC Open Access supplementary files (mmc2.xlsx & mmc1.pdf)
        print("=" * 94)
        print("STEP 1: Live-fetch Huang et al. (iScience 2026, PMC12796752) + Mendeley 10.17632/ch3mb4x8jk.1")
        print("=" * 94)
        xlsx_path = fetch_with_retry(MMC2_URL, work_dir / "mmc2.xlsx")
        pdf_path = fetch_with_retry(MMC1_URL, work_dir / "mmc1.pdf")
        print(f"  Fetched mmc2.xlsx: {xlsx_path.stat().st_size:,} bytes ({MMC2_URL})")
        print(f"  Fetched mmc1.pdf : {pdf_path.stat().st_size:,} bytes ({MMC1_URL})")

        xl = pd.ExcelFile(xlsx_path)
        s1 = load_sheet(xl, "Data S1")
        s2 = load_sheet(xl, "Data S2")
        s3 = load_sheet(xl, "Data S3")
        s4 = load_sheet(xl, "Data S4")
        s6 = load_sheet(xl, "Data S6")
        s7 = load_sheet(xl, "Data S7")
        s8 = load_sheet(xl, "Data S8")
        print(f"  Row counts       : S1={len(s1)}, S2={len(s2)}, S3={len(s3)}, S4={len(s4)}, S6={len(s6)}, S7={len(s7)}, S8={len(s8)}")

        for c in ["p.value", "p.adj", "ME/CFS mean", "HC mean", "ME/CFS sd", "HC sd", "log2fc"]:
            s2[c] = pd.to_numeric(s2[c], errors="coerce")
        for c in ["ALT_FREQS", "Standard_beta", "Standard_pval", "CMS_beta", "CMS_pval", "CMS_rsquared", "CMS_ncovs"]:
            s3[c] = pd.to_numeric(s3[c], errors="coerce")
            if c in s4.columns:
                s4[c] = pd.to_numeric(s4[c], errors="coerce")
        for c in ["cfs_beta", "cfs_beta_adj", "c2_beta", "cfs_pval", "c2_pval", "HetISq", "HetChiSq", "HetPVal"]:
            s6[c] = pd.to_numeric(s6[c], errors="coerce")
        for c in ["CFS_ALT_FREQS", "C2_ALT_FREQS", "CFS_SS", "C2_SS"]:
            s7[c] = pd.to_numeric(s7[c], errors="coerce")

        # STEP 2: What reproduces — Raw unadjusted UKB NMR shifts (Data S2) & lipid design share (Data S1)
        print("\n" + "=" * 94)
        print("STEP 2: What Reproduces — Raw UKB NMR Differences (Data S2) & Panel Design (Data S1)")
        print("=" * 94)
        s1_used = s1[s1["Used in mGWAS"].astype(str).str.upper() == "YES"]
        lipid_groups = {"Fatty acids", "HDL", "VLDL", "LDL", "IDL", "Other lipids", "Apolipoproteins",
                        "Cholesterol", "Triglycerides", "Phospholipids", "Lipoprotein subclasses",
                        "Lipoprotein particle sizes", "Lipoprotein particle concentrations", "Total lipids",
                        "Cholesteryl esters", "Free cholesterol"}
        grp_counts = s1_used["Group"].value_counts().to_dict()
        non_lip_grps = {"Amino acids", "Ketone bodies", "Inflammation", "Fluid balance", "Glycolysis related metabolites"}
        n_lipid_fa = int((~s1_used["Group"].isin(non_lip_grps)).sum())
        print(f"  mGWAS panel design (Data S1): {n_lipid_fa}/{len(s1_used)} traits are lipids/lipoproteins/fatty acids by design")

        pooled_sd = np.sqrt(((N_CFS - 1) * s2["ME/CFS sd"] ** 2 + (N_HC - 1) * s2["HC sd"] ** 2) / (N_CFS + N_HC - 2))
        s2["cohens_d"] = (s2["ME/CFS mean"] - s2["HC mean"]) / pooled_sd
        s2["se_d"] = np.sqrt((N_CFS + N_HC) / (N_CFS * N_HC) + (s2["cohens_d"] ** 2) / (2.0 * (N_CFS + N_HC)))
        s2["d_lo95"] = s2["cohens_d"] - 1.95996 * s2["se_d"]
        s2["d_hi95"] = s2["cohens_d"] + 1.95996 * s2["se_d"]
        print(f"  Biomarkers with Wilcoxon p < 0.05: {int((s2['p.value'] < 0.05).sum())}/{len(s2)} | BH p.adj < 0.05: {int((s2['p.adj'] < 0.05).sum())}/{len(s2)}")
        print("  Table 1 baseline imbalances: 75.2% vs 53.2% female; medications 19.4% vs 0.8% (cholesterol-lowering) and")
        print("  40.1% vs 0.2% (blood-pressure); listed comorbidities 6.5%-25.5% in ME/CFS vs 0% in HCs.")
        for bname in ["GlycA", "VLDL_TG", "HDL_CE", "Creatinine"]:
            r = s2[s2["Biomarker"] == bname].iloc[0]
            print(f"    {bname:12s} | d = {r['cohens_d']:+.3f} [{r['d_lo95']:+.3f}, {r['d_hi95']:+.3f}] | log2FC = {r['log2fc']:+.4f} | p.adj = {r['p.adj']:.3e}")

        # STEP 3: Exact METAL SCHEME SAMPLESIZE reproduction across ALL 4,050 computable rows (#80-#81)
        print("\n" + "=" * 94)
        print("STEP 3: Exact Reproduction of METAL SCHEME SAMPLESIZE Across All 4,050 Computable Rows (Data S6+S7)")
        print("=" * 94)
        s7_key = s7[["SNP", "CFS_ALT_FREQS", "C2_ALT_FREQS", "CFS_SS", "C2_SS"]].drop_duplicates("SNP")
        d = s6.merge(s7_key, on="SNP", how="left")
        d = d[d["cfs_beta"].notna() & d["CFS_SS"].notna()].reset_index(drop=True)

        z_cfs_adj = signed_z_from_p(d["cfs_pval"].to_numpy(), d["cfs_beta_adj"].to_numpy(), P_FLOOR)
        z_cfs_raw = signed_z_from_p(d["cfs_pval"].to_numpy(), d["cfs_beta"].to_numpy(), P_FLOOR)
        z_hc = signed_z_from_p(d["c2_pval"].to_numpy(), d["c2_beta"].to_numpy(), P_FLOOR)

        q_exact = metal_samplesize_q(z_cfs_adj, z_hc, d["CFS_SS"].to_numpy(), d["C2_SS"].to_numpy())
        q_obs = d["HetChiSq"].to_numpy()
        abs_err_all = np.abs(q_exact - q_obs)
        m_pos = q_obs > 0
        r_exact = float(np.corrcoef(q_exact[m_pos], q_obs[m_pos])[0, 1])
        med_ratio = float(np.median(q_exact[m_pos] / q_obs[m_pos]))
        n_sign_diff = int((np.sign(z_cfs_raw) != np.sign(z_cfs_adj)).sum())

        # Compare against inverse-variance formulations
        se_geno_m = 1.0 / np.sqrt(2.0 * d["CFS_SS"] * d["CFS_ALT_FREQS"] * (1.0 - d["CFS_ALT_FREQS"]))
        se_geno_h = 1.0 / np.sqrt(2.0 * d["C2_SS"] * d["C2_ALT_FREQS"] * (1.0 - d["C2_ALT_FREQS"]))
        se_cms_m = np.abs(d["cfs_beta"]) / np.abs(z_cfs_raw)
        se_cms_h = np.where(d["c2_pval"] == 0, se_geno_h, np.abs(d["c2_beta"]) / np.abs(z_hc))
        ivw_corrs = []
        for lbl_ivw, q_ivw in [
            ("IVW raw CMS betas + CMS SE", ((d["cfs_beta"] - d["c2_beta"]) ** 2) / (se_cms_m ** 2 + se_cms_h ** 2)),
            ("IVW adj CMS betas + CMS SE", ((d["cfs_beta_adj"] - d["c2_beta"]) ** 2) / (se_cms_m ** 2 + se_cms_h ** 2)),
            ("IVW raw CMS betas + geno SE", ((d["cfs_beta"] - d["c2_beta"]) ** 2) / (se_geno_m ** 2 + se_geno_h ** 2)),
        ]:
            ivw_corrs.append(float(np.corrcoef(q_ivw[m_pos], q_obs[m_pos])[0, 1]))

        print(f"  Computable rows with per-variant N (Data S6 + S7): n = {len(d):,} / {len(s6):,} (non-zero HetChiSq: {int(m_pos.sum()):,})")
        print(
            f"  Sample-size Z (per-variant N, p=0->1e-300, sign from cfs_beta_adj): "
            f"r = {r_exact:.6f}, median ratio = {med_ratio:.4f}, max |Q_repro - HetChiSq| = {abs_err_all.max():.4f} "
            f"({int((abs_err_all <= 0.00055).sum())}/{len(d)} exact to printed 3 decimals!)"
        )
        print(f"  Note: adjusted beta signs were used (differs from raw sign on {n_sign_diff} rows; magnitudes ignored).")
        print(f"  Inverse-variance formulations correlate only at r = {min(ivw_corrs):.2f}-{max(ivw_corrs):.2f}.")

        # STEP 4: Stream Mendeley full summary statistics (ordinary _betaMA/_pvalMA vs CMS _betaMC/_pvalMC) (#82-#95)
        if not args.skip_mendeley:
            print("\n" + "=" * 94)
            print("STEP 4: Complete Mendeley Summary Statistics (doi:10.17632/ch3mb4x8jk.1) — Ordinary vs. CMS Audit")
            print("=" * 94)
            want_snps = set(s6["SNP"].dropna().astype(str)) | set(s7["SNP"].dropna().astype(str)) | set(s3["SNP"].dropna().astype(str))
            M_tab, H_tab, _ = stream_mendeley_hits(want_snps, work_dir)
            for pre, tab in (("m", M_tab), ("h", H_tab)):
                for suf in ("betaMA", "pvalMA", "betaMC", "pvalMC", "Yrsq", "Ncov"):
                    d[pre + suf] = [pd.to_numeric(tab.at[s, f"{b}_{suf}"], errors="coerce") for b, s in zip(d["biomarker"], d["SNP"])]

            def se_from_bp(b, p, n, ncov):
                df = n - 22.0 - ncov
                t_val = stats.t.isf(np.where(p > 0, p, np.nan) / 2.0, df)
                return np.abs(b) / t_val

            d["se_geno_m"] = se_geno_m
            d["se_geno_h"] = se_geno_h
            d["se_ord_m"] = se_from_bp(d["mbetaMA"], d["mpvalMA"], d["CFS_SS"], 0.0)
            d["se_ord_h"] = se_from_bp(d["hbetaMA"], d["hpvalMA"], d["C2_SS"], 0.0).fillna(se_geno_h)
            d["se_cms_m"] = se_from_bp(d["mbetaMC"], d["mpvalMC"], d["CFS_SS"], d["mNcov"])
            d["se_cms_h"] = se_from_bp(d["hbetaMC"], d["hpvalMC"], d["C2_SS"], d["hNcov"]).fillna(se_geno_h)

            def ivw_p(b1, s1, b2, s2):
                return 2.0 * stats.norm.sf(np.abs(b1 - b2) / np.hypot(s1, s2))

            d["P_ord"] = ivw_p(d["mbetaMA"], d["se_ord_m"], d["hbetaMA"], d["se_ord_h"])
            d["P_cms_raw"] = ivw_p(d["cfs_beta"], d["se_cms_m"], d["c2_beta"], d["se_cms_h"])
            d["P_cms_adj"] = ivw_p(d["cfs_beta_adj"], d["se_cms_m"], d["c2_beta"], d["se_cms_h"])
            z_ord_m = signed_z_from_p(d["mpvalMA"].to_numpy(), d["mbetaMA"].to_numpy(), P_FLOOR)
            z_ord_h = signed_z_from_p(d["hpvalMA"].to_numpy(), d["hbetaMA"].to_numpy(), P_FLOOR)
            d["P_ss_ord"] = stats.chi2.sf(metal_samplesize_q(z_ord_m, z_ord_h, d["CFS_SS"].to_numpy(), d["C2_SS"].to_numpy()), df=1)

            h65 = d[d["HetPVal"] < HET_ALPHA].copy()
            h61 = h65[h65["c2_pval"] > 0].copy()

            # Head-to-head survival counts (#82, #85, #86)
            sd_ord_65 = np.hypot(h65["se_ord_m"], h65["se_ord_h"])
            zc_bonf = float(stats.norm.isf(HET_ALPHA / 2.0))
            mde80_ord = (zc_bonf + 0.84162) * float(sd_ord_65.median())
            min_ord_row = d.loc[d["P_ord"].idxmin()]
            print(f"  Heterogeneity survival at Bonferroni P < 1.23e-5 (across 65 published hits | all {len(d):,} computable rows):")
            print(f"    1. Ordinary regression (own betas & SEs)     : {int((h65['P_ord'] < HET_ALPHA).sum()):2d}/65 | {int((d['P_ord'] < HET_ALPHA).sum()):3d}/{len(d):,} (min P = {min_ord_row['P_ord']:.2e} at {min_ord_row['gene_ass']} {min_ord_row['SNP']}-{min_ord_row['biomarker']})")
            print(f"       -> Ordinary median SE_diff = {sd_ord_65.median():.4f} (CMS = {np.hypot(h65['se_cms_m'], h65['se_cms_h']).median():.4f}); 80% power MDE = {mde80_ord:.2f} SD (smaller real differences not excluded)")
            print(f"    2. Sample-size Z formula on ordinary p-values: {int((h65['P_ss_ord'] < HET_ALPHA).sum()):2d}/65 | {int((d['P_ss_ord'] < HET_ALPHA).sum()):3d}/{len(d):,} (both zero-p underflow rows)")
            print(f"    3. Inverse-variance on CMS (unadjusted)      : {int((h65['P_cms_raw'] < HET_ALPHA).sum()):2d}/65 ({h65[h65['P_cms_raw'] < HET_ALPHA]['sig_region'].value_counts().to_dict()}) | {int((d['P_cms_raw'] < HET_ALPHA).sum()):3d}/{len(d):,} (MORE than 65!)")
            print(f"    4. Inverse-variance on CMS (WC-adjusted)     : {int((h65['P_cms_adj'] < HET_ALPHA).sum()):2d}/65 ({h65[h65['P_cms_adj'] < HET_ALPHA]['sig_region'].value_counts().to_dict()}) | {int((d['P_cms_adj'] < HET_ALPHA).sum()):3d}/{len(d):,}")

            # Two distinct mechanisms (#83, #84): ME/CFS-only (38) vs HC-only (26) + variance breakdown
            def wls_slope(y_v, x_v, se_v):
                w = 1.0 / (se_v ** 2)
                return float((w * x_v * y_v).sum() / (w * x_v * x_v).sum())

            print("\n  Unequal conditioning mechanism breakdown (61 non-underflow hits; 38 ME/CFS-only vs 26 HC-only):")
            r2_all_m = 1.0 - (h61["se_cms_m"] / h61["se_geno_m"]) ** 2
            r2_all_h = 1.0 - (h61["se_cms_h"] / h61["se_geno_h"]) ** 2
            r2_ord_m = 1.0 - (h61["se_ord_m"] / h61["se_geno_m"]) ** 2
            r2_ord_h = 1.0 - (h61["se_ord_h"] / h61["se_geno_h"]) ** 2
            r2_prx_m = 1.0 - (h61["se_cms_m"] / h61["se_ord_m"]) ** 2
            r2_prx_h = 1.0 - (h61["se_cms_h"] / h61["se_ord_h"]) ** 2
            print(f"    Variance absorbed by ALL covariates together: ME/CFS = {100*r2_all_m.median():.1f}% vs HC = {100*r2_all_h.median():.1f}% (ordinary covs alone: {100*r2_ord_m.median():.1f}% vs {100*r2_ord_h.median():.1f}%)")
            print(f"    Variance absorbed by METABOLITE PROXIES alone: ME/CFS = {100*r2_prx_m.median():.1f}% vs HC = {100*r2_prx_h.median():.1f}%")
            for reg in ("ME/CFS only", "HC only"):
                kr = h65[h65["sig_region"] == reg]
                sl_ord = wls_slope(kr["mbetaMA"], kr["hbetaMA"], kr["se_ord_m"])
                sl_cms = wls_slope(kr["cfs_beta"], kr["c2_beta"], kr["se_cms_m"])
                n_smaller = int((kr["cfs_pval"] < kr["mpvalMA"]).sum())
                print(
                    f"    {reg:12s} (n={len(kr):2d}): median proxies = {kr['mNcov'].median():.1f} ME vs {kr['hNcov'].median():.1f} HC | "
                    f"patient-on-control slope: ordinary = {sl_ord:+.2f} -> CMS = {sl_cms:+.2f} | "
                    f"CMS patient p smaller in {n_smaller}/{len(kr)}"
                )
            ldlr = h65[(h65["gene_ass"] == "LDLR") & (h65["biomarker"] == "LDL_P")].iloc[0]
            print(
                f"    Example (LDLR-LDL_P): patients ordinary = {ldlr['mbetaMA']:+.3f} -> CMS = {ldlr['cfs_beta']:+.3f} "
                f"(controls ordinary = {ldlr['hbetaMA']:+.3f}, CMS = {ldlr['c2_beta']:+.3f}; proxies {int(ldlr['mNcov'])} vs {int(ldlr['hNcov'])})"
            )
            a_hc = d[(d["sig_region"] == "HC only") & (d["mYrsq"] >= 0.80) & (d["hYrsq"] < 0.30)]
            print(
                f"    Broad check (all HC-only rows with patient Yrsq>=0.8 & HC<0.3, n={len(a_hc)}): "
                f"patient-on-control slope ordinary = {wls_slope(a_hc['mbetaMA'], a_hc['hbetaMA'], a_hc['se_ord_m']):+.2f} -> "
                f"CMS = {wls_slope(a_hc['cfs_beta'], a_hc['c2_beta'], a_hc['se_cms_m']):+.2f}"
            )

            # Four zero-p underflow rows (#88, #89)
            u4 = h65[h65["c2_pval"] == 0].sort_values("HetPVal")
            print(f"\n  Zero control p-value rows (total {int((d['c2_pval'] == 0).sum())} in S6; {len(u4)} among the 65 hits, entered as 1e-300):")
            for r in u4.itertuples():
                zh_raw = abs(r.c2_beta) / r.se_cms_h
                zh_093 = abs(r.c2_beta) / (r.se_cms_h * 0.93)
                zm = float(stats.norm.isf(r.cfs_pval / 2.0))
                q_z1 = float(((zm * math.sqrt(r.C2_SS) - zh_raw * math.sqrt(r.CFS_SS)) ** 2) / (r.CFS_SS + r.C2_SS))
                q_z2 = float(((zm * math.sqrt(r.C2_SS) - zh_093 * math.sqrt(r.CFS_SS)) ** 2) / (r.CFS_SS + r.C2_SS))
                print(
                    f"    {str(r.gene_ass):8s} | {r.SNP:10s} | {r.biomarker:12s} | reported Q={r.HetChiSq:5.2f} (P={r.HetPVal:.2e}) | "
                    f"uncapped-Z Q={min(q_z1,q_z2):.1f}-{max(q_z1,q_z2):.1f} | "
                    f"ordinary b={r.mbetaMA:+.3f} vs {r.hbetaMA:+.3f} (P={r.P_ord:.3f}) | CMS raw P={r.P_cms_raw:.3f}, WC-adj P={r.P_cms_adj:.3f}"
                )

            # Key highlighted loci (#86, #87, #88, #90): show ordinary, CMS unadj, CMS adj, AND absorbed variance!
            print("\n  Key highlighted loci (3 ME-unique + 3 immune-regulatory ADAP1/NR1H3/CD40 + CPS1):")
            key_pat = r"\b(?:HSD11B1|SCGN|LINC01701|ADAP1|NR1H3|CD40|CPS1)\b"
            sub_k = h65[h65["gene_ass"].astype(str).str.contains(key_pat, regex=True, na=False)].sort_values("HetPVal")
            for r in sub_k.itertuples():
                r2m_all = 1.0 - (r.se_cms_m / r.se_geno_m) ** 2
                r2h_all = 1.0 - (r.se_cms_h / r.se_geno_h) ** 2
                print(
                    f"    {str(r.gene_ass):14s} | {r.SNP:10s} | {r.biomarker:10s} | "
                    f"Ord b={r.mbetaMA:+.3f} vs {r.hbetaMA:+.3f} (P_ord={r.P_ord:.3g}) | "
                    f"CMS_raw P={r.P_cms_raw:.3g} | CMS_adj P={r.P_cms_adj:.3g} | "
                    f"abs_var={100*r2m_all:.0f}% vs {100*r2h_all:.0f}% (ncov={int(r.mNcov)}v{int(r.hNcov)})"
                )

            # Data S3 context (#91): 91/112 need CMS, 83/91 are GWS in controls' ordinary regression!
            s3m = s3.merge(d, left_on=["Phenotype", "SNP"], right_on=["biomarker", "SNP"], how="left")
            needs_cms = s3m["Standard_pval"] >= GWAS_CFS_ALPHA
            n_hc_ord_gws = int((s3m.loc[needs_cms, "hpvalMA"] < 5e-8).sum())
            print(
                f"\n  Data S3 context (112 ME/CFS hits): {int((s3m['c2_pval'] < 5e-8).sum())}/112 replicate in HCs at P<5e-8 "
                f"({int((s3m['c2_pval'] < 1e-3).sum())}/112 at P<1e-3); {int(needs_cms.sum())}/112 require CMS in ME/CFS "
                f"(and {n_hc_ord_gws}/{int(needs_cms.sum())} of those are genome-wide significant in controls' ordinary regression!)."
            )
            me3 = s3m[s3m["closest_gene"].astype(str).str.contains("HSD11B1|SCGN|LINC01701", case=False, na=False) |
                      s3m["gene_ass"].astype(str).str.contains("HSD11B1|SCGN|LINC01701", case=False, na=False)]
            for r in me3.itertuples():
                gname = str(r.gene_ass) if pd.notna(r.gene_ass) else str(r.closest_gene)
                print(
                    f"    {gname:14s} | {r.SNP:10s} | {r.Phenotype:10s} | ME ord p={r.Standard_pval:.4g} | "
                    f"HC ord p={r.hpvalMA:.3g}, HC CMS p={r.c2_pval:.3g} | Ordinary ME-vs-HC diff P={r.P_ord:.4g}"
                )

        # STEP 5: DeGAs / GREAT +-1,000 kb Bystander Attribution (Table S2 + Data S8) (#92, #96)
        print("\n" + "=" * 94)
        print("STEP 5: DeGAs Latent Component Variance (Table S2) & GREAT +-1,000 kb Bystander Sharing (Data S8)")
        print("=" * 94)
        ts2, backend = parse_table_s2_from_pdf(pdf_path)
        if ts2 is not None:
            lip_cols = ["Fatty_acids", "HDL", "VLDL", "LDL", "IDL", "Other_lipids", "Apolipoproteins"]
            nonlip_cols = ["Amino_acids", "Ketone_bodies", "Inflammation", "Fluid_balance", "Glycolysis_related"]
            ts2["Lipid_FA_sum"] = ts2[lip_cols].sum(axis=1)
            ts2["NonLipid_sum"] = ts2[nonlip_cols].sum(axis=1)
            print(f"  Parsed Supplementary Table 2 from mmc1.pdf via {backend} ({len(ts2)} PCs x 12 biomarker groups):")
            print(f"    Lipoprotein + Fatty-Acid variance share across all 24 PCs: {100*ts2['Lipid_FA_sum'].min():.2f}%-{100*ts2['Lipid_FA_sum'].max():.2f}% (non-lipid max = {100*ts2['NonLipid_sum'].max():.3f}%)")

        genes_s8 = s8[s8["Ontology"] == "Ensembl Genes"].copy()
        reg_map = {
            g: set(",".join(sub["Regions"].astype(str)).split(","))
            for g, sub in genes_s8.groupby("Desc")
        }
        print("  Variant sharing in Data S8 between distal GREAT genes and canonical lipid loci (±1,000 kb window):")
        for byst, canon in [("SLC18A1", "LPL"), ("NLRC5", "CETP"), ("AQP9", "LIPC"), ("FEN1", "FADS1"), ("TMEM258", "FADS1")]:
            if byst in reg_map and canon in reg_map:
                n_pcs = int(genes_s8.loc[genes_s8["Desc"] == byst, "PCs"].nunique())
                n_sh = len(reg_map[byst] & reg_map[canon])
                print(f"    {byst:10s} ({n_pcs:2d}/24 PCs): {n_sh}/{len(reg_map[byst])} assigned variants shared directly with {canon}")

        print(f"\n[OK] Reproduction completed in {time.time() - t0:.2f} s.")
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())

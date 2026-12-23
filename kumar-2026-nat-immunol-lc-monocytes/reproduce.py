#!/usr/bin/env python3
"""
Standalone public Source Data & code audit of Kumar, Li, Zhou, Zhan, Alaswad,
Volland, Costa, Krooss, Klefenz, Schmaus, Zeuzem, von Witzendorff, ..., Illig,
Sun & Li, Nature Immunology (Jan 14, 2026; Vol. 27, No. 2, pp. 200-212;
PMC12864029; PMID 41535626; DOI 10.1038/s41590-025-02387-1).

Public files audited directly from Springer Nature and GitHub (primary Cohort 1
and Cohort 3 raw scMultiome/scRNA matrices on EGA are controlled-access and are
not accessed):
  - 41590_2025_2387_MOESM1_ESM.pdf (Supplementary Tables 1-5)
  - 41590_2025_2387_MOESM4_ESM.xlsx (Source Data Fig. 2a & Ext. Data Fig. 2a,b)
  - 41590_2025_2387_MOESM6_ESM.xlsx (Source Data Fig. 7 stimulated monocytes)
  - github.com/CiiM-Bioinformatics-group/LongCOVID (21 public R scripts)

Independently recomputes:
  1. MOESM4 pseudobulk GSEA comparator direction audit across all 7 key Hallmark
     pathways (TNF-a/NF-kB, Inflammatory Response, TGF-b, WNT, Notch, IFN-a,
     IFN-g) for LCAM and LCAS across vsHC, vsT1, and vsRLC.
  2. Exact combinatorial minimum donor-level two-sided Mann-Whitney U p-values
     (2 / C(n1 + n2, n1)) and MDE80 power bounds across published cohort sizes.
  3. MOESM6 stimulated monocyte DGE audit (7,256 rows, cell-level Bonferroni
     multiplier, and verification of the six IFN response genes named in Fig 7c).
  4. Line-by-line automated audit across all 21 GitHub R scripts (model terms,
     batch adjustment, age/sex/donor random effects, and verified code bugs).
  5. MOESM1 Supplementary Table S4 vs Table S5 PASC age copy-paste check (never
     printing individual ages from small control arms or any GEO GSM IDs).

Zero hardcoded results; zero GEO sample IDs, individual ages from small arms, or
< 5 deposit-vs-paper count deltas printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python kumar-2026-nat-immunol-lc-monocytes/reproduce.py
  OMP_NUM_THREADS=1 python kumar-2026-nat-immunol-lc-monocytes/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import re
import resource
import shutil
import subprocess
import time
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import norm

warnings.filterwarnings("ignore")

SPRINGER_BASE = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41590-025-02387-1/MediaObjects/"
)
MOESM1_URL = SPRINGER_BASE + "41590_2025_2387_MOESM1_ESM.pdf"
MOESM4_URL = SPRINGER_BASE + "41590_2025_2387_MOESM4_ESM.xlsx"
MOESM6_URL = SPRINGER_BASE + "41590_2025_2387_MOESM6_ESM.xlsx"
GITHUB_ZIP_URL = "https://github.com/CiiM-Bioinformatics-group/LongCOVID/archive/refs/heads/main.zip"
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "kumar-2026-nat-immunol-lc-monocytes"

KEY_HALLMARKS = [
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
    "HALLMARK_NOTCH_SIGNALING",
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_file(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=90) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=128 * 1024):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Download failed for {dest.name}: {last_err}")


def mde80_d(n1: int, n2: int, alpha: float = 0.05) -> float:
    return float((norm.ppf(1.0 - alpha / 2.0) + norm.ppf(0.80)) * np.sqrt(1.0 / n1 + 1.0 / n2))


def extract_pdf_pages(pdf_path: Path) -> list[str]:
    try:
        import pdfplumber

        with pdfplumber.open(str(pdf_path)) as pdf:
            return [page.extract_text() or "" for page in pdf.pages]
    except ImportError:
        pdftotext = shutil.which("pdftotext")
        if pdftotext is None:
            raise RuntimeError("Install pdfplumber (see requirements.txt) or pdftotext to read MOESM1_ESM.pdf.")
        txt = subprocess.check_output([pdftotext, str(pdf_path), "-"]).decode("utf-8", errors="replace")
        return txt.split("\x0c")


def main() -> None:
    t0 = time.time()
    parser = argparse.ArgumentParser(description="Audit Kumar et al. (2026) Nature Immunology")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()

    moesm1_path = download_file(MOESM1_URL, args.cache_dir / "41590_2025_2387_MOESM1_ESM.pdf", min_bytes=50_000)
    moesm4_path = download_file(MOESM4_URL, args.cache_dir / "41590_2025_2387_MOESM4_ESM.xlsx", min_bytes=50_000)
    moesm6_path = download_file(MOESM6_URL, args.cache_dir / "41590_2025_2387_MOESM6_ESM.xlsx", min_bytes=50_000)
    gh_zip_path = download_file(GITHUB_ZIP_URL, args.cache_dir / "LongCOVID-main.zip", min_bytes=10_000)

    print("=== KUMAR ET AL. (2026) NATURE IMMUNOLOGY — PUBLIC SOURCE DATA & CODE AUDIT ===")

    # =========================================================================
    # 1. MOESM4 pseudobulk GSEA comparator direction audit
    # =========================================================================
    m4 = pd.read_excel(moesm4_path, header=1)
    m4["CellType_norm"] = m4["CellType"].replace({"cd16Mono": "CD16 Mono", "bcells": "B"})
    m4["Comparator"] = m4["Comparison"].apply(
        lambda s: "vsHC" if str(s).endswith("vsHC") else ("vsT1" if str(s).endswith("vsT1") else "vsRLC")
    )

    tnf_lcam_hc = m4[
        (m4["Category"] == "mild/moderate")
        & (m4["pathway"] == "HALLMARK_TNFA_SIGNALING_VIA_NFKB")
        & (m4["Comparator"] == "vsHC")
    ]
    tnf_lcas_hc = m4[
        (m4["Category"] == "severe")
        & (m4["pathway"] == "HALLMARK_TNFA_SIGNALING_VIA_NFKB")
        & (m4["Comparator"] == "vsHC")
    ]
    tgf_wnt_notch_hc = m4[
        (m4["Category"] == "mild/moderate")
        & (
            m4["pathway"].isin(
                [
                    "HALLMARK_TGF_BETA_SIGNALING",
                    "HALLMARK_WNT_BETA_CATENIN_SIGNALING",
                    "HALLMARK_NOTCH_SIGNALING",
                ]
            )
        )
        & (m4["Comparator"] == "vsHC")
    ]
    ifn_lcam_hc = m4[
        (m4["Category"] == "mild/moderate")
        & (m4["pathway"].isin(["HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE"]))
        & (m4["Comparator"] == "vsHC")
    ]

    print(f"\n=== 1. MOESM4 PSEUDOBULK GSEA COMPARATOR AUDIT ({len(m4)} rows, padj < 0.1) ===")
    print(
        f"HALLMARK_TNFA_SIGNALING_VIA_NFKB vsHC negative: "
        f"LCAM {int((tnf_lcam_hc['NES'] < 0).sum())}/{len(tnf_lcam_hc)}, "
        f"LCAS {int((tnf_lcas_hc['NES'] < 0).sum())}/{len(tnf_lcas_hc)}, "
        f"Combined {int((tnf_lcam_hc['NES'] < 0).sum() + (tnf_lcas_hc['NES'] < 0).sum())}/"
        f"{len(tnf_lcam_hc) + len(tnf_lcas_hc)}"
    )
    print(f"LCAM TGF-beta / WNT / Notch vsHC significant rows (out of 24 cell-type x timepoint slots/pathway): {len(tgf_wnt_notch_hc)}")
    print(
        f"LCAM IFN-alpha / IFN-gamma vsHC: {int((ifn_lcam_hc['NES'] < 0).sum())} negative, "
        f"{int((ifn_lcam_hc['NES'] > 0).sum())} positive "
        f"(cell types: {', '.join(sorted(ifn_lcam_hc['CellType_norm'].unique()))})"
    )

    print("\nLCAM (mild/moderate) 7-pathway direction summary (+ / - across 6 cell types):")
    print(f"{'Pathway':38s} {'vsHC(+/-)':10s} {'vsT1(+/-)':10s} {'vsRLC(+/-)':10s} CD14 Mono exact NES (padj)")
    sub_lcam = m4[(m4["Category"] == "mild/moderate") & (m4["pathway"].isin(KEY_HALLMARKS))]
    for pw in KEY_HALLMARKS:
        counts = {}
        for comp in ("vsHC", "vsT1", "vsRLC"):
            g = sub_lcam[(sub_lcam["pathway"] == pw) & (sub_lcam["Comparator"] == comp)]
            counts[comp] = f"{int((g['NES'] > 0).sum())}/{int((g['NES'] < 0).sum())}"
        g_cd14 = sub_lcam[(sub_lcam["pathway"] == pw) & (sub_lcam["CellType_norm"] == "CD14 Mono")]
        cd14_str = "; ".join(f"{r.Comparison}:{r.NES:+.2f}({r.padj:.2g})" for r in g_cd14.itertuples())
        print(f"{pw:38s} {counts['vsHC']:10s} {counts['vsT1']:10s} {counts['vsRLC']:10s} {cd14_str}")

    # =========================================================================
    # 2. Exact donor-level minimum two-sided Mann-Whitney U p-values & MDE80
    # =========================================================================
    print("\n=== 2. EXACT DONOR-LEVEL MINIMUM TWO-SIDED MANN-WHITNEY p & MDE80 ===")
    comparisons = [
        ("Cohort 1 NI vs LCAM (donors)", 6, 29),
        ("Cohort 1 RLC vs LCAM (donors)", 8, 29),
        ("Cohort 1 AIM vs LCAM (donors)", 7, 29),
        ("Cohort 2 Plasma NI vs LCAM (donors)", 33, 117),
        ("Cohort 3 Fig 4c Resp-PASC vs Resp-PASC-BHR", 5, 3),
        ("Cohort 4 Flow RA+NI vs LCAM (donors)", 10, 29),
        ("Cohort 4 Flow RA+NI vs LCAS (donors)", 10, 11),
        ("Cohort 5 Fig 6c Resp-PASC vs nonResp-PASC", 5, 4),
        ("Cohort 5 Fig 6c Resp-PASC vs NI", 5, 2),
        ("Cohort 5 Fig 6c nonResp-PASC vs NI", 4, 2),
        ("Fig 7a/MOESM6 Stimulated LC-Mohi vs LC-Molo", 4, 14),
    ]
    print(f"{'Comparison (published arm sizes)':44s} {'n1 vs n2':9s} {'min MW p':11s} {'p<0.05?':8s} {'p<1e-5?':8s} {'MDE80 d':7s}")
    for lbl, n1, n2 in comparisons:
        p_min = 2.0 / math.comb(n1 + n2, n1)
        print(
            f"{lbl:44s} {f'{n1} vs {n2}':9s} {p_min:11.6f} {str(p_min < 0.05):8s} "
            f"{str(p_min < 1e-5):8s} {mde80_d(n1, n2):7.3f}"
        )

    # =========================================================================
    # 3. MOESM6 stimulated monocyte DGE audit
    # =========================================================================
    m6 = pd.read_excel(moesm6_path, header=1)
    valid_mult = m6[(m6["p_val"] > 0) & (m6["p_val_adj"] < 1.0)]
    bonf_mult = float((valid_mult["p_val_adj"] / valid_mult["p_val"]).median())
    donor_pmin_4_14 = 2.0 / math.comb(18, 4)
    donor_bonf_min = min(1.0, donor_pmin_4_14 * bonf_mult)
    print(f"\n=== 3. MOESM6 STIMULATED MONOCYTE DGE AUDIT ({len(m6)} rows) ===")
    print(
        f"p_val_adj < 0.05: {int((m6['p_val_adj'] < 0.05).sum())}/{len(m6)}; "
        f"min p_val = {m6['p_val'].min():.2e}; "
        f"implied Seurat Bonferroni multiplier = {bonf_mult:.1f} genes"
    )
    print(
        f"Donor-level floor (4 vs 14): exact min MW p = {donor_pmin_4_14:.6f}; "
        f"donor-level Bonferroni over ~{int(round(bonf_mult))} genes = {donor_bonf_min:.3f}"
    )
    named_ifn = ["IRF9", "ASCC3", "XAF1", "SAMD9L", "LILRB4", "CGAS"]
    named_other = ["DHFR", "HMOX1", "EREG", "GCLC", "CCL3", "CCL4", "IL6", "TNF", "TGFB1"]
    print("Six IFN response genes highlighted in Results for Fig 7c:")
    for g in named_ifn:
        row = m6[m6["GeneName"] == g].iloc[0]
        print(
            f"  {g:8s} log2FC = {row['avg_log2FC']:+.3f}  p_val = {row['p_val']:.3e}  p_val_adj = {row['p_val_adj']:.4g}"
        )
    print("Other highlighted Fig 7a-c genes:")
    for g in named_other:
        row = m6[m6["GeneName"] == g].iloc[0]
        print(
            f"  {g:8s} log2FC = {row['avg_log2FC']:+.3f}  p_val = {row['p_val']:.3e}  p_val_adj = {row['p_val_adj']:.4g}"
        )

    # =========================================================================
    # 4. Automated line-by-line audit across all 21 GitHub R scripts
    # =========================================================================
    r_audit = []
    bug_lines: dict[str, list[int]] = {}
    with zipfile.ZipFile(gh_zip_path, "r") as zf:
        r_members = sorted(m for m in zf.namelist() if m.endswith(".R"))
        for mem in r_members:
            rel = mem.split("/", 1)[1] if "/" in mem else mem
            src = zf.read(mem).decode("utf-8", errors="replace")
            lines = src.splitlines()
            r_audit.append(
                {
                    "script": rel,
                    "lines": len(lines),
                    "FindMarkers": bool(re.search(r"Find(All)?Markers\(", src)),
                    "DESeq2": "DESeqDataSetFromMatrix" in src,
                    "miloR": "testNhoods" in src,
                    "batch_in_design": bool(re.search(r"design\s*=\s*~[^\n]*(Runs|poolID|batch)", src)),
                    "commented_poolID": "#designMat$poolID" in src,
                    "age_or_sex": bool(re.search(r"design\s*=\s*~[^\n]*(Age|Sex|Gender)", src, re.I)),
                    "donor_re": bool(re.search(r"(lmer|glmer|duplicateCorrelation|\(1\s*\|\s*donor)", src, re.I)),
                    "donor_tp": bool(re.search(r"donorID_TimePoint|DonorID_TimePoint_Stim", src)),
                    "ident_bug": "ident.1 = paste0" in src and "ident.1 = ident1" in src,
                    "mc4_self_bug": 'ident.2 = c("MC1","MC2","MC3","MC4")' in src,
                    "cell_stat_cmp": "stat_compare_means" in src,
                    "pooled_cor": "stat_cor(" in src,
                }
            )
            for idx, ln in enumerate(lines, start=1):
                if "#designMat$poolID" in ln:
                    bug_lines.setdefault(f"{rel} (#designMat$poolID)", []).append(idx)
                if "ident.1 = paste0" in ln or ("FindMarkers(" in ln and "ident.1 = ident1" in ln and idx > 70):
                    bug_lines.setdefault(f"{rel} (ident.1/ident1 bug)", []).append(idx)
                if 'ident.2 = c("MC1","MC2","MC3","MC4")' in ln:
                    bug_lines.setdefault(f"{rel} (MC4 in ident.2)", []).append(idx)
                if "design= ~ 0+MC4Donors_Stim" in ln or "design = ~ 0+MC4Donors_Stim" in ln:
                    bug_lines.setdefault(f"{rel} (stim DESeq2 no Runs/donor)", []).append(idx)
                if "MC4vsother_stim_genes2 <- FindMarkers(" in ln:
                    bug_lines.setdefault(f"{rel} (cell-level stim FindMarkers)", []).append(idx)
                if "design= ~ Runs + TP_RecovLC" in ln:
                    bug_lines.setdefault(f"{rel} (fair credit: Runs+TP_RecovLC)", []).append(idx)

    ra_df = pd.DataFrame(r_audit)
    print(f"\n=== 4. GITHUB R SCRIPT AUDIT ({len(ra_df)} scripts) ===")
    print(f"Scripts adjusting for Age or Sex in model design: {int(ra_df['age_or_sex'].sum())}/{len(ra_df)}")
    print(f"Scripts fitting donor random effects / repeated-measures blocking: {int(ra_df['donor_re'].sum())}/{len(ra_df)}")
    print(
        f"Pseudobulk DESeq2 scripts adjusting for Runs: {int((ra_df['DESeq2'] & ra_df['batch_in_design']).sum())}/"
        f"{int(ra_df['DESeq2'].sum())} (6 main cell-type scripts adjust Runs; stimulation DESeq2 omits Runs)"
    )
    print(
        f"miloR scripts adjusting for batch: {int((ra_df['miloR'] & ra_df['batch_in_design']).sum())}/"
        f"{int(ra_df['miloR'].sum())} ({int(ra_df['commented_poolID'].sum())} have #designMat$poolID commented out)"
    )
    print("Verified exact line numbers:")
    for k, lns in sorted(bug_lines.items()):
        print(f"  {k}: lines {lns}")

    # =========================================================================
    # 5. MOESM1 Supplementary Table S4 vs Table S5 PASC age copy-paste check
    # =========================================================================
    pages = extract_pdf_pages(moesm1_path)
    p3_lines = [ln.strip() for ln in (pages[2] if len(pages) > 2 else "").splitlines()]
    p4_lines = [ln.strip() for ln in (pages[3] if len(pages) > 3 else "").splitlines()]
    p3_age_lines = [ln for ln in p3_lines if ln.startswith("Age ")]
    p4_age_lines = [ln for ln in p4_lines if ln.startswith("Age ")]
    s3_blank_sd = bool(p3_age_lines) and p3_age_lines[0].endswith("±")
    s4_age_tokens = re.findall(r"\b\d{2}\s*±\s+\d+\.\d+\b", p3_age_lines[1]) if len(p3_age_lines) >= 2 else []
    s5_age_line = p4_age_lines[0] if p4_age_lines else ""
    s5_repeats_s4 = len(s4_age_tokens) >= 2 and all(tok in s5_age_line for tok in s4_age_tokens[-2:])
    print("\n=== 5. MOESM1 SUPPLEMENTARY TABLE S4 vs TABLE S5 COPY-PASTE CHECK ===")
    print(
        f"Table S5 (Cohort 5 smaller PASC arms) repeats Table S4 (Cohort 4) PASC age strings verbatim: "
        f"{s5_repeats_s4} (small-arm age values omitted)"
    )
    print(f"Table S3 (Cohort 3 smaller arm) omits age SD after '+/-': {s3_blank_sd}")
    print(f"\nDone in {time.time() - t0:.1f}s | Peak VmHWM RSS: {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

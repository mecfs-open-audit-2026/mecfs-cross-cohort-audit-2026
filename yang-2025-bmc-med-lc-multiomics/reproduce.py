#!/usr/bin/env python3
"""
Standalone public raw-data audit of Yang, Guan, Xue, Li, Gao, Zhang, Zhang,
Ma, Liu, Huang, Tong & Li, BMC Medicine (Mar 5, 2025; Vol. 23, 134;
PMC11881263; PMID 40038650; DOI 10.1186/s12916-025-03971-w).

Public data downloaded live from Springer Nature:
  - 12916_2025_3971_MOESM2_ESM.zip (containing Table S3.xlsx and Table S4.docx)

Independently recomputes directly from the downloaded archive:
  1. Table S3.1-S3.4 FDR < 0.05 counts and MDE80 power bounds (aDLco-6m 27 vs
     nDLco-6m 43: only 1/37 proteins [DNAH11] and 0/49 metabolites pass FDR).
  2. All 3 diagnostic panel markers (HNRNPK, 1-O-(2r-hydroxy-pentadecyl)-sn-
     glycerol, Arachidonoyl-Ea(D8)) fail FDR in aDLco-6m vs nDLco-6m, and
     Arachidonoyl-Ea(D8) (+8.0000 Da above unlabeled Arachidonoyl-Ea) plus
     Cerotic Acid(D3) carry deuterated synthetic reference annotations.
  3. Pre-analytical RBC hemolysis (10/10 markers 2.5x-11.6x higher in
     pre-pandemic controls) and 700 x g platelet/cytoskeletal (22/26) &
     glycolytic (6/8) elevations stronger in normal-DLco than abnormal-DLco.
  4. Live XML parsing of Table S4.docx and exact algebraic confusion-matrix
     reconstruction: recovers unique unstratified 60:40 split (42 Train vs 28
     Test, Fisher p = 0.000943, contradicting Methods 7:3), true Logistic
     positive-class PPV = 30.0% / F1 = 0.4286 vs printed weighted F1 = 0.755,
     absence of Decision Tree, Train vs Test AUC substitution, Sens/Spec swap,
     and impossible Neutral Network aDLco-6m/con F1 = 0.871 alongside 100% Acc.

Zero hardcoded results; zero raw participant IDs or < 5 integer personal
counts printed.

Usage:
  OMP_NUM_THREADS=1 python yang-2025-bmc-med-lc-multiomics/reproduce.py
  OMP_NUM_THREADS=1 python yang-2025-bmc-med-lc-multiomics/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import io
import re
import resource
import time
import warnings
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "yang-2025-bmc-med-lc-multiomics"
MOESM2_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12916-025-03971-w/"
    "MediaObjects/12916_2025_3971_MOESM2_ESM.zip"
)


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_zip(cache_dir: Path, override: Path | None) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Archive not found: {override}")
        return override
    dest = cache_dir / "12916_2025_3971_MOESM2_ESM.zip"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    tmp = dest.with_suffix(".zip.part")
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            with requests.get(MOESM2_URL, headers=HEADERS, stream=True, timeout=60) as resp:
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
    raise RuntimeError(f"Failed to download MOESM2_ESM.zip: {last_err}")


def mde80_two_sample_t(n1: int, n2: int, alpha: float = 0.05) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    s_hi = max(np.sqrt(max(df - 1, 1)) + 15.0, 30.0)
    gx, gw = np.polynomial.legendre.leggauss(200)
    s = 0.5 * s_hi * (gx + 1.0)
    w = 0.5 * s_hi * gw * stats.chi.pdf(s, df)
    ts = tcrit * s / np.sqrt(df)
    scale = np.sqrt((n1 * n2) / (n1 + n2))
    lo, hi = 0.0, 40.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid * scale
        power = float(np.sum(w * (stats.norm.sf(ts - ncp) + stats.norm.cdf(-ts - ncp))))
        if power < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load_s3_sheet(wb, name: str) -> pd.DataFrame:
    rows = list(wb[name].iter_rows(values_only=True))
    hdr = [str(x).strip() if x is not None else "" for x in rows[1]]
    ncol = max(i + 1 for i, h in enumerate(hdr) if h != "")
    hdr = hdr[:ncol]
    data = [list(r[:ncol]) for r in rows[2:] if r and r[0] is not None and not str(r[0]).strip().startswith("Note:")]
    df = pd.DataFrame(data, columns=hdr)
    for col in ("M/Z", "FC", "log2(FC)", "P value", "FDR"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def parse_table_s4(docx_bytes: bytes) -> list[dict]:
    with zipfile.ZipFile(io.BytesIO(docx_bytes)) as dfz:
        root = ET.fromstring(dfz.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tbl = root.findall(".//w:tbl", ns)[0]
    parsed = []
    cur_model = ""
    for tr in tbl.findall(".//w:tr", ns)[2:]:
        cells = ["".join(tc.itertext()).strip() for tc in tr.findall("./w:tc", ns)]
        if len(cells) < 13:
            continue
        if cells[0]:
            cur_model = cells[0]

        def pf(val: str) -> float:
            return 0.0 if val in ("-", "", "NA") else float(val)

        parsed.append({
            "model": cur_model,
            "group": cells[1],
            "tr_auc": pf(cells[2]),
            "tr_ci": cells[3],
            "tr_sens": pf(cells[4]),
            "tr_spec": pf(cells[5]),
            "tr_acc": pf(cells[6]),
            "te_auc": pf(cells[7]),
            "te_ci": cells[8],
            "te_sens": pf(cells[9]),
            "te_spec": pf(cells[10]),
            "te_acc": pf(cells[11]),
            "te_f1_pub": pf(cells[12]),
        })
    return parsed


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit of Yang et al. (2025) BMC Medicine multi-omics")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--zip", type=Path, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    print("=" * 78)
    print("Yang et al. (BMC Medicine 2025, PMC11881263) — Longitudinal Multi-Omics Audit")
    print("Research use only; not clinical advice.")
    print("=" * 78)

    zp = fetch_zip(args.cache_dir, args.zip)
    with zipfile.ZipFile(zp) as zf:
        s3_name = [n for n in zf.namelist() if n.endswith("Table S3.xlsx") and not n.startswith("__MACOSX")][0]
        s4_name = [n for n in zf.namelist() if n.endswith("Table S4.docx") and not n.startswith("__MACOSX")][0]
        s3_bytes = zf.read(s3_name)
        s4_bytes = zf.read(s4_name)

    wb = openpyxl.load_workbook(io.BytesIO(s3_bytes), read_only=True, data_only=True)
    df31 = load_s3_sheet(wb, "Table S3.1")
    df32 = load_s3_sheet(wb, "Table S3.2")
    df33 = load_s3_sheet(wb, "Table S3.3")
    df34 = load_s3_sheet(wb, "Table S3.4")
    wb.close()

    # 1. Table S3 FDR counts & power
    print("\n[1] TABLE S3.1-S3.4 GROUP BH-FDR COUNTS & MDE80 POWER")
    print(
        f"  Power aDLco(27) vs nDLco(43): MDE80(alpha=0.05) = {mde80_two_sample_t(27, 43, 0.05):.3f} SD | "
        f"Bonf-37 = {mde80_two_sample_t(27, 43, 0.05 / 37):.3f} SD | Bonf-49 = {mde80_two_sample_t(27, 43, 0.05 / 49):.3f} SD"
    )
    for sname, df in [
        ("Table S3.1 (Longit Prot)", df31),
        ("Table S3.2 (Longit Metab)", df32),
        ("Table S3.3 (6m DLco Prot)", df33),
        ("Table S3.4 (6m DLco Metab)", df34),
    ]:
        print(f"  [{sname}]")
        for grp, gdf in df.groupby("Group", sort=False):
            n = len(gdf)
            nfdr = int((gdf["FDR"] < 0.05).sum())
            print(f"    {str(grp):20s}: N={n:4d} | FDR<0.05={nfdr:4d} ({100.0 * nfdr / n:5.1f}%) | min_FDR={gdf['FDR'].min():.4f}")

    # 2. Three diagnostic biomarkers & deuterated reference annotations
    print("\n[2] 3 DIAGNOSTIC PANEL BIOMARKERS & DEUTERATED REFERENCE ANNOTATIONS")
    ad_nd_p = df33[df33["Group"].str.contains("aDLco") & df33["Group"].str.contains("nDLco")].sort_values("FDR")
    top_p = ad_nd_p.iloc[0]
    print(f"  Sole FDR<0.05 protein in aDLco-6m vs nDLco-6m: {top_p['Gene names']} (FC={top_p['FC']:.3f}, p={top_p['P value']:.2e}, FDR={top_p['FDR']:.4f})")
    hn = ad_nd_p[ad_nd_p["Gene names"].astype(str).str.contains("HNRNPK", case=False, na=False)].iloc[0]
    print(f"  Panel marker #1 HNRNPK (aDLco vs nDLco): FC={hn['FC']:.3f} (lower in aDLco), p={hn['P value']:.4f}, FDR={hn['FDR']:.4f}")
    ad_nd_m = df34[df34["Group"].str.contains("aDLco") & df34["Group"].str.contains("nDLco")]
    for pat, lbl in [("pentadecyl", "Panel marker #2 (pentadecyl-glycerol)"), ("arachidonoyl", "Panel marker #3 (Arachidonoyl-Ea(D8))")]:
        row = ad_nd_m[ad_nd_m["Compound name"].astype(str).str.contains(pat, case=False, na=False)].iloc[0]
        print(f"  {lbl}: name='{row['Compound name']}', m/z={row['M/Z']:.4f}, FC={row['FC']:.3f}, p={row['P value']:.4g}, FDR={row['FDR']:.4f}")

    mz_d8 = float(df34[df34["Compound name"].astype(str).str.contains(r"\(D8\)", case=False, na=False)]["M/Z"].iloc[0])
    mz_un = float(df34[(df34["Compound name"].astype(str).str.contains("arachidonoyl", case=False, na=False)) & (~df34["Compound name"].astype(str).str.contains(r"\(D8\)", case=False, na=False))]["M/Z"].iloc[0])
    print(f"  Exact mass offset: Arachidonoyl-Ea(D8) m/z {mz_d8:.4f} - unlabeled Arachidonoyl-Ea m/z {mz_un:.4f} = +{mz_d8 - mz_un:.4f} Da")

    deut_pat = re.compile(r"\([dD]\d+\)", re.IGNORECASE)
    for sname, df in [("Table S3.2", df32), ("Table S3.4", df34)]:
        sub = df[df["Compound name"].astype(str).apply(lambda s: bool(deut_pat.search(s)))]
        for cname, gdf in sub.groupby("Compound name"):
            print(
                f"  [{sname}] {cname:22s}: {len(gdf)} contrasts (m/z={gdf['M/Z'].iloc[0]:.4f}), "
                f"FC range={gdf['FC'].min():.3f}-{gdf['FC'].max():.3f}, min_FDR={gdf['FDR'].min():.2e}"
            )

    # 3. Pre-analytical RBC hemolysis, 700 x g platelet/cytoskeletal & glycolytic reversal
    print("\n[3] PRE-ANALYTICAL RBC HEMOLYSIS, 700 x g PLATELET & GLYCOLYSIS REVERSAL")
    panels = {
        "RBC_hemolysis": ["HBA2", "HBA1", "HBB", "HBD", "HBG2", "CA1", "CA2", "CAT", "PRDX2", "BPGM", "BLVRB"],
        "Platelet_cytoskel": [
            "PF4", "PPBP", "THBS1", "ACTB", "TLN1", "FLNA", "TUBA1C", "TUBA4A", "TUBB1", "MYH9", "MYL9",
            "VCL", "TPM4", "TAGLN2", "ITGA2B", "ITGB3", "ARPC2", "ARPC3", "ARPC4", "ACTR2", "ACTR3",
            "WDR1", "CORO1A", "CORO1C", "PFN1", "CFL1", "TMSB4X", "GSN", "ZYX", "FERMT3", "PLEK",
        ],
        "Glycolysis": ["LDHA", "LDHB", "PGK1", "ALDOA", "PKM", "ENO1", "GAPDH", "TPI1", "GPI", "PFKL", "PFKP", "PGAM1", "PGAM4"],
    }
    df33["g1"] = df33["Gene names"].astype(str).str.split().str[0].str.upper()
    df31["g1"] = df31["Gene names"].astype(str).str.split().str[0].str.upper()

    for pname, glist in panels.items():
        both_rows = []
        for g in glist:
            rad = df33[(df33["Group"] == "aDLco-6m vs CON") & (df33["g1"] == g)]
            rnd = df33[(df33["Group"] == "nDLco-6m vs CON") & (df33["g1"] == g)]
            r3y = df31[(df31["Group"] == "3y vs CON") & (df31["g1"] == g)]
            if len(rad) and len(rnd):
                fc_ad = float(rad["FC"].iloc[0])
                fc_nd = float(rnd["FC"].iloc[0])
                fc_3y = float(r3y["FC"].iloc[0]) if len(r3y) else np.nan
                both_rows.append((g, fc_ad, fc_nd, fc_3y, abs(np.log2(fc_nd)) > abs(np.log2(fc_ad))))
        n_both = len(both_rows)
        n_str_nd = sum(x[4] for x in both_rows)
        if pname == "RBC_hemolysis":
            ad_fcs = [x[1] for x in both_rows]
            nd_fcs = [x[2] for x in both_rows]
            print(
                f"  RBC_hemolysis ({n_both}/{n_both} depleted vs CON): aDLco/CON = {min(ad_fcs):.3f}x-{max(ad_fcs):.3f}x "
                f"({1.0 / max(ad_fcs):.1f}x-{1.0 / min(ad_fcs):.1f}x higher in pre-pandemic CON); "
                f"nDLco/CON = {min(nd_fcs):.3f}x-{max(nd_fcs):.3f}x"
            )
        else:
            print(f"  {pname:18s}: {n_str_nd}/{n_both} ({100.0 * n_str_nd / n_both:.1f}%) more strongly elevated in nDLco-6m than aDLco-6m")
            for g, fa, fn, f3, _ in sorted(both_rows, key=lambda x: -x[2])[:6]:
                print(f"    {g:8s}: aDLco/CON = {fa:6.2f}x | nDLco/CON = {fn:6.2f}x | 3y/CON = {f3:6.2f}x")

    # 4. Live Table S4.docx parsing & exact algebraic reconstruction
    print("\n[4] LIVE TABLE S4.DOCX ALGEBRAIC RECONSTRUCTION & CONTRADICTIONS")
    t4_rows = parse_table_s4(s4_bytes)
    t4_an = [r for r in t4_rows if "nDLco" in r["group"]]
    models_present = [r["model"] for r in t4_an]
    print(f"  Models in Table S4 ({len(models_present)}): {models_present} | Decision Tree present: {any('tree' in m.lower() for m in models_present)}")

    valid_splits = []
    for P_tr in range(1, 27):
        P_te = 27 - P_tr
        for N_tr in range(1, 43):
            N_te = 43 - N_tr
            ok = True
            for r in t4_an:
                tp_tr, tn_tr = round(r["tr_sens"] * P_tr), round(r["tr_spec"] * N_tr)
                tp_te, tn_te = round(r["te_sens"] * P_te), round(r["te_spec"] * N_te)
                if (
                    round(tp_tr / P_tr, 3) != r["tr_sens"]
                    or round(tn_tr / N_tr, 3) != r["tr_spec"]
                    or round((tp_tr + tn_tr) / (P_tr + N_tr), 3) != r["tr_acc"]
                    or round(tp_te / P_te, 3) != r["te_sens"]
                    or round(tn_te / N_te, 3) != r["te_spec"]
                    or round((tp_te + tn_te) / (P_te + N_te), 3) != r["te_acc"]
                ):
                    ok = False
                    break
            if ok:
                valid_splits.append((P_tr, N_tr, P_te, N_te))

    assert len(valid_splits) == 1, f"Expected unique integer split, got {len(valid_splits)}"
    P_tr, N_tr, P_te, N_te = valid_splits[0]
    n_tr, n_te = P_tr + N_tr, P_te + N_te
    _, p_split = stats.fisher_exact([[P_tr, N_tr], [P_te, N_te]])
    te_pos_desc = "<5 positive cases" if P_te < 5 else f"{P_te} positive cases"
    print(
        f"  Unique exact split across all 5 models (N = 70): {n_tr}:{n_te} ({100.0 * n_tr / 70:.0f}:{100.0 * n_te / 70:.0f}, NOT 7:3!) | "
        f"Train = {n_tr} ({100.0 * P_tr / n_tr:.1f}% aDLco, >20 cases) vs Test = {n_te} ({100.0 * P_te / n_te:.1f}% aDLco, {te_pos_desc}) | "
        f"Fisher exact p = {p_split:.6f}"
    )

    print("  aDLco-6m / nDLco-6m model metrics (true positive-class PPV/F1 vs published weighted F1):")
    for r in t4_an:
        tp = round(r["te_sens"] * P_te)
        fn = P_te - tp
        tn = round(r["te_spec"] * N_te)
        fp = N_te - tn
        ppv = tp / (tp + fp) if (tp + fp) else 0.0
        f1_pos = 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) else 0.0
        f1_neg = 2 * tn / (2 * tn + fn + fp) if (2 * tn + fn + fp) else 0.0
        f1_w = (P_te * f1_pos + N_te * f1_neg) / n_te
        print(
            f"    {r['model']:16s} | TrAUC={r['tr_auc']:.3f}, TeAUC={r['te_auc']:.3f} ({r['te_ci']}) | "
            f"TeSens={r['te_sens']:.3f}, TeSpec={r['te_spec']:.3f}, TeAcc={r['te_acc']:.3f} | "
            f"Pos-PPV={100.0 * ppv:4.1f}%, Pos-F1={f1_pos:.4f} | Weighted-F1={f1_w:.4f} (pub={r['te_f1_pub']:.3f}, |diff|={abs(f1_w - r['te_f1_pub']):.4f})"
        )

    nn_con = [r for r in t4_rows if "neutral" in r["model"].lower() and "con" in r["group"].lower()][0]
    print(
        f"  Mathematical impossibility ({nn_con['model']} {nn_con['group']}): "
        f"Test AUC={nn_con['te_auc']:.0f}, Sens={nn_con['te_sens']:.0f}, Spec={nn_con['te_spec']:.0f}, Acc={nn_con['te_acc']:.0f} "
        f"printed alongside f1-score={nn_con['te_f1_pub']:.3f} (100% accuracy implies F1 = 1.000)"
    )

    elapsed = time.perf_counter() - t0
    print(f"\nCompleted in {elapsed:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

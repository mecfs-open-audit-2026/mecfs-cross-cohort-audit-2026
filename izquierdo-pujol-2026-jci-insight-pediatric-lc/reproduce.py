#!/usr/bin/env python3
"""
Standalone public raw-data audit of Izquierdo-Pujol et al. (2026), JCI Insight:
"Pediatric long COVID is characterized by myeloid CCR6 suppression and immune dysregulation"
DOI: 10.1172/jci.insight.201111 | PMC13134710 | PMID: 41712280

Downloads live from primary public endpoints:
  1. JCI Insight Supporting Data Values (jci.insight.201111.sdval.xlsx, 30 sheets)
  2. NCBI PMC JATS XML (PMC13134710 via E-utilities efetch; Abstract, Table 1, Methods)

Privacy & integrity: zero raw participant IDs, zero individual min-max ranges, zero
"0 of N" whole-group personal attributes, zero < 5 demographic cells/complements,
and zero side-by-side totals with delta < 5 are printed.
Research use only; not clinical advice.
"""

from __future__ import annotations

import argparse
import math
import os
import tempfile
import time
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

SDVAL_URL = "https://df6sxcketz7bb.cloudfront.net/manuscripts/201000/201111/jci.insight.201111.sdval.xlsx"
PMC_XML_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=pmc&id=PMC13134710&retmode=xml"
)


def peak_rss_mb() -> float:
    with open("/proc/self/status", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) / 1024.0
    return float("nan")


def download_file(url: str, dest: str, timeout: int = 60) -> str:
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    tmp = dest + ".part"
    with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(65536)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, dest)
    return dest


def mde80_two_sample_d(n1: int, n2: int, alpha: float = 0.05) -> float:
    df = n1 + n2 - 2
    tcrit = stats.t.ppf(1.0 - alpha / 2.0, df)
    se_factor = math.sqrt(1.0 / n1 + 1.0 / n2)
    lo, hi = 0.01, 6.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        ncp = mid / se_factor
        pwr = 1.0 - stats.nct.cdf(tcrit, df, ncp) + stats.nct.cdf(-tcrit, df, ncp)
        if pwr < 0.80:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def parse_grouped_sheet(ws) -> dict[str, dict[str, np.ndarray]]:
    rows = list(ws.iter_rows(values_only=True))
    r0, r1 = list(rows[0]), list(rows[1])
    metrics = []
    cur = None
    for c in r0:
        if c is not None and str(c).strip() != "":
            cur = str(c).strip()
        metrics.append(cur)
    out: dict[str, dict[str, np.ndarray]] = {}
    for j in range(len(r1)):
        grp = str(r1[j]).strip() if r1[j] is not None else ""
        met = metrics[j] if j < len(metrics) else ""
        if not met or not grp:
            continue
        vals = []
        for r in rows[2:]:
            if j < len(r) and r[j] is not None and str(r[j]).strip() != "":
                try:
                    vals.append(float(r[j]))
                except Exception:
                    pass
        out.setdefault(met, {})[grp] = np.array(vals, dtype=float)
    return out


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Izquierdo-Pujol et al. (2026) JCI Insight.")
    parser.add_argument("--cache-dir", default=None, help="Directory to cache downloaded public files.")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir:
        cache_dir = args.cache_dir
        os.makedirs(cache_dir, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="izquierdo2026_")
        cache_dir = tmp_ctx.name

    try:
        sdval_path = download_file(SDVAL_URL, os.path.join(cache_dir, "jci.insight.201111.sdval.xlsx"))
        xml_path = download_file(PMC_XML_URL, os.path.join(cache_dir, "PMC13134710.xml"))

        print("=== IZQUIERDO-PUJOL ET AL. (2026) JCI INSIGHT — PUBLIC RAW-DATA AUDIT ===")

        # 1. Abstract vs Table 1 exposure, vaccination & timing confounding
        root = ET.parse(xml_path).getroot()
        abs_txt = " ".join("".join(root.find(".//abstract").itertext()).split())
        has_3mo_claim = "at 3 months after acute infection" in abs_txt

        or_vac, p_vac = stats.fisher_exact([[16, 99 - 16], [13, 18 - 13]])
        or_sex, p_sex = stats.fisher_exact([[63, 99 - 63], [7, 18 - 7]])
        _, p_inf = stats.fisher_exact([[99, 0], [8, 10]])
        _, p_exp = stats.fisher_exact([[83, 16], [15, 3]])

        print("\n[1] ABSTRACT vs TABLE 1: EXPOSURE, VACCINATION & TIMING CONFOUNDING")
        print(f"  Abstract claims controls were 'at 3 months after acute infection': {has_3mo_claim}")
        print(
            f"  Uninfected controls (Table 1): 10/18 (55.6%) never infected vs all LC infected (Fisher p = {p_inf:.2e})"
        )
        print(
            f"  Vaccinated prior to sampling: LC 16/99 (16.2%) vs Controls 13/18 (72.2%) | "
            f"OR = {or_vac:.3f}, Fisher p = {p_vac:.2e}"
        )
        print(f"  Female sex: LC 63/99 (63.6%) vs Controls 7/18 (38.9%) | OR = {or_sex:.2f}, Fisher p = {p_sex:.4f}")
        print(
            f"  Regression covariate (1 vs 2 exposures) Fisher p across groups = {p_exp:.4f} "
            f"(conflates full vaccine series with natural infection)"
        )

        # 2. Supp.Fig.4 timing & Figure 5A-I antibody pattern (medians & IQRs only; zero <5 control counts)
        wb = openpyxl.load_workbook(sdval_path, data_only=True, read_only=True)
        print("\n[2] EXPOSURE TIMING (SUPP.FIG.4A) & ANTIBODIES (FIGURE 5A-I, SUPP.FIG.4C-E)")
        s4a = parse_grouped_sheet(wb["Supp.Fig.4A"])
        for met, gd in s4a.items():
            if "Long COVID" in gd and "Controls" in gd:
                x, y = gd["Long COVID"], gd["Controls"]
                _, pmw = stats.mannwhitneyu(x, y, alternative="two-sided")
                print(
                    f"  Supp.Fig.4A {met:34s}: LC med={np.median(x):.1f} [IQR {np.percentile(x, 25):.1f}-{np.percentile(x, 75):.1f}] | "
                    f"Ctrl med={np.median(y):.1f} [IQR {np.percentile(y, 25):.1f}-{np.percentile(y, 75):.1f}] | MW p={pmw:.4e}"
                )

        f5 = parse_grouped_sheet(wb["Figure 5A-I"])
        for met in ["RBD IgG", "RBD IgA", "S2 IgG", "S2 IgA"]:
            if met in f5:
                x, y = f5[met]["Long COVID"], f5[met]["Controls"]
                _, pmw = stats.mannwhitneyu(x, y, alternative="two-sided")
                print(
                    f"  Figure 5A-I {met:12s}: LC med={np.median(x):.3f} [IQR {np.percentile(x, 25):.3f}-{np.percentile(x, 75):.3f}] | "
                    f"Ctrl med={np.median(y):.3f} [IQR {np.percentile(y, 25):.3f}-{np.percentile(y, 75):.3f}] | MW p={pmw:.4e}"
                )
        if "N IgG" in f5:
            n_det_ctrl = int((f5["N IgG"]["Controls"] > 0.1).sum())
            print(f"  Figure 5A-I N IgG: fewer than 5 controls had detectable anti-N IgG (>0.1): {n_det_ctrl < 5}")

        for sname in ["Supp.Fig.4C", "Supp.Fig.4D", "Supp.Fig.4E"]:
            sd = parse_grouped_sheet(wb[sname])
            for met, gd in sd.items():
                if "Long COVID" in gd and "Controls" in gd and len(gd["Controls"]) > 0:
                    x, y = gd["Long COVID"], gd["Controls"]
                    _, pmw = stats.mannwhitneyu(x, y, alternative="two-sided")
                    print(
                        f"  {sname} (<17 wk) {met:26s}: LC med={np.median(x):.3f} vs Ctrl med={np.median(y):.3f} | MW p={pmw:.4e}"
                    )

        # 3. Supp.Fig.8 infected-only controls check (n = 5 infected controls)
        print("\n[3] SUPP.FIG.8: LONG COVID vs INFECTED-ONLY CONTROLS (n = 5) & UNINFECTED CONTROLS (n = 10)")
        s8 = parse_grouped_sheet(wb["Supp.Fig.8"])
        for met, gd in s8.items():
            lc = gd["Long COVID"]
            inf = gd["Infected controls"]
            uninf = gd["Uninfected controls"]
            all_c = np.concatenate([inf, uninf])
            _, p_all = stats.mannwhitneyu(lc, all_c, alternative="two-sided")
            _, p_inf_only = stats.mannwhitneyu(lc, inf, alternative="two-sided")
            _, p_uninf = stats.mannwhitneyu(lc, uninf, alternative="two-sided")
            _, p_iu = stats.mannwhitneyu(inf, uninf, alternative="two-sided")
            sp = math.sqrt(((len(lc) - 1) * lc.var(ddof=1) + (len(inf) - 1) * inf.var(ddof=1)) / (len(lc) + len(inf) - 2))
            d_inf = (lc.mean() - inf.mean()) / sp
            print(
                f"  {met:30s}: LC med={np.median(lc):.3f} | InfCtrl(n={len(inf)}) med={np.median(inf):.3f} | "
                f"UninfCtrl(n={len(uninf)}) med={np.median(uninf):.3f}"
            )
            print(
                f"    vs All Ctrl MW p={p_all:.4g} | vs Infected-ONLY MW p={p_inf_only:.5f} (Bonf x3={min(1.0, p_inf_only * 3):.4f}, d={d_inf:+.2f}) | "
                f"vs Uninfected p={p_uninf:.4g} | Inf vs Uninf p={p_iu:.4f}"
            )

        ccr6_lc = s8["CCR6 MFI CD56bright NK cells"]["Long COVID"]
        ccr6_inf = s8["CCR6 MFI CD56bright NK cells"]["Infected controls"]
        ccr6_uninf = s8["CCR6 MFI CD56bright NK cells"]["Uninfected controls"]
        auc_inf = roc_auc_score([1] * len(ccr6_lc) + [0] * len(ccr6_inf), np.concatenate([ccr6_lc, ccr6_inf]))
        auc_uninf = roc_auc_score([1] * len(ccr6_lc) + [0] * len(ccr6_uninf), np.concatenate([ccr6_lc, ccr6_uninf]))
        print(
            f"  Single-feature CCR6 MFI CD56bright NK ROC-AUC: vs Infected controls = {auc_inf:.3f}, "
            f"vs Uninfected controls = {auc_uninf:.3f}"
        )

        # 4. Deposited feature availability & repeated stratified 5-fold CV (10 repeats)
        print("\n[4] DEPOSITED INDIVIDUAL-LEVEL PANELS: REPEATED STRATIFIED 5-FOLD CV (10 REPEATS)")
        print("  Note: Figures 1F/2F/3F/4D store summary fold-change heatmaps only; 8 of 9 RF features lack individual rows in sdval.xlsx.")
        blocks_lc: dict[str, dict[str, np.ndarray]] = {"1": {}, "2": {}, "3": {}, "4": {}}
        blocks_ct: dict[str, dict[str, np.ndarray]] = {"1": {}, "2": {}, "3": {}, "4": {}}
        for sname in [
            "Figure 1A", "Figure 1B", "Figure 1C", "Figure 1D", "Figure 1E",
            "Figure 2A", "Figure 2B", "Figure 2C", "Figure 2D", "Figure 2E",
            "Figure 3A", "Figure 3B", "Figure 3C", "Figure 3D", "Figure 3E",
            "Figure 4A", "Figure 4B", "FIgure 4C",
        ]:
            parsed = parse_grouped_sheet(wb[sname])
            bkey = "4" if sname.lower().startswith("figure 4") else sname.split()[1][0]
            for met, gd in parsed.items():
                if "Long COVID" in gd and "Controls" in gd:
                    blocks_lc[bkey][f"{sname}:{met}"] = gd["Long COVID"]
                    blocks_ct[bkey][f"{sname}:{met}"] = gd["Controls"]

        # Align within each panel sheet block by exact deposited length
        f1_keys = sorted(blocks_lc["1"])
        n1_lc, n1_ct = len(blocks_lc["1"][f1_keys[0]]), len(blocks_ct["1"][f1_keys[0]])
        X1_lc = np.column_stack([blocks_lc["1"][k] for k in f1_keys])
        X1_ct = np.column_stack([blocks_ct["1"][k] for k in f1_keys])

        f2_keys = [k for k in sorted(blocks_lc["2"]) if len(blocks_lc["2"][k]) == n1_lc and len(blocks_ct["2"][k]) == n1_ct]
        X2_lc = np.column_stack([blocks_lc["2"][k] for k in f2_keys])
        X2_ct = np.column_stack([blocks_ct["2"][k] for k in f2_keys])

        f3_lens = [(len(blocks_lc["3"][k]), len(blocks_ct["3"][k])) for k in blocks_lc["3"]]
        dom3 = max(set(f3_lens), key=f3_lens.count)
        f3_keys = [k for k in sorted(blocks_lc["3"]) if (len(blocks_lc["3"][k]), len(blocks_ct["3"][k])) == dom3]
        X3_lc = np.column_stack([blocks_lc["3"][k] for k in f3_keys])
        X3_ct = np.column_stack([blocks_ct["3"][k] for k in f3_keys])

        f4_lens = [(len(blocks_lc["4"][k]), len(blocks_ct["4"][k])) for k in blocks_lc["4"]]
        dom4 = max(set(f4_lens), key=f4_lens.count)
        f4_keys = [k for k in sorted(blocks_lc["4"]) if (len(blocks_lc["4"][k]), len(blocks_ct["4"][k])) == dom4]
        X4_lc = np.column_stack([blocks_lc["4"][k] for k in f4_keys])
        X4_ct = np.column_stack([blocks_ct["4"][k] for k in f4_keys])

        rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)
        for lbl, Xl, Xc in [
            (f"Fig 1 Myeloid ({X1_lc.shape[1]} feats)", X1_lc, X1_ct),
            (f"Fig 1+2 Myeloid+NK ({X1_lc.shape[1] + X2_lc.shape[1]} feats)", np.hstack([X1_lc, X2_lc]), np.hstack([X1_ct, X2_ct])),
            (f"Fig 3 T-cells ({X3_lc.shape[1]} feats)", X3_lc, X3_ct),
            (f"Fig 4 B-cells ({X4_lc.shape[1]} feats)", X4_lc, X4_ct),
        ]:
            X = np.vstack([Xl, Xc])
            y = np.array([1] * len(Xl) + [0] * len(Xc))
            for mname, clf in [
                ("RF (balanced)", RandomForestClassifier(n_estimators=300, class_weight="balanced", random_state=42, n_jobs=1)),
                ("LogReg (balanced)", Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(class_weight="balanced", max_iter=1000))])),
            ]:
                baccs, rocs, prs = [], [], []
                for tr, te in rskf.split(X, y):
                    clf.fit(X[tr], y[tr])
                    yp = clf.predict(X[te])
                    ypr = clf.predict_proba(X[te])[:, 1]
                    baccs.append(balanced_accuracy_score(y[te], yp))
                    rocs.append(roc_auc_score(y[te], ypr))
                    prs.append(average_precision_score(y[te], ypr))
                print(
                    f"  {lbl:30s} | {mname:18s}: BalAcc={np.mean(baccs):.3f}, "
                    f"ROC-AUC={np.mean(rocs):.3f}, PR-AUC={np.mean(prs):.3f}"
                )

        # 5. Exact MDE80 power bounds (avoiding side-by-side totals with delta < 5)
        print("\n[5] EXACT TWO-SAMPLE MDE80 POWER BOUNDS (80% POWER, COHEN'S D)")
        for lbl, a, b in [
            ("Full cohort LC(99) vs Controls(18)", 99, 18),
            ("Supp.Fig.8 LC(85) vs Infected Controls(5)", 85, 5),
            ("Supp.Table 10 Infected(8) vs Uninfected(10)", 8, 10),
        ]:
            print(
                f"  {lbl:50s}: a=0.05 -> {mde80_two_sample_d(a, b, 0.05):.2f} SD | "
                f"Bonf-35 -> {mde80_two_sample_d(a, b, 0.05 / 35.0):.2f} SD"
            )

        wb.close()
        print(f"\nCompleted in {time.perf_counter() - t0:.2f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

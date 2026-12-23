#!/usr/bin/env python3
"""
Standalone public raw-data audit of Lee, Lacerda, Kingdon, Abken, Susannini,
Dockrell, Nacul, and Cliff (UKMEB), Journal of Translational Medicine
(Dec 10, 2025; vol. 24, 68; DOI 10.1186/s12967-025-07507-x; PMID 41373029;
PMCID PMC12801500).

Public sources downloaded live:
  - PMC12801500 JATS XML full text (Methods, Tables 1-3, Figure 4 caption,
    Data Availability Statement, Limitations)
  - Supplementary flow-cytometry workbook linked from the article

Verifies:
  1. What holds up: 21/70 main-figure features (27/137 total) genuinely survive
     Age+Sex-adjusted normal-scores rank regression and 5% BH-FDR (led by MAIT
     TNF+, PD-1 MFI, Prf+ DN, CD4+ proportion, T-bet MFI, NK PD-1 MFI, MAIT
     stimulated CD69+, CD38+CD69+, and IFN-gamma+), and strictly nested 5-fold
     cross-validation (20 repeats, zero leakage) reaches AUC = 0.745 +/- 0.029
     (in-fold Top-8/15: 0.706-0.714) vs Age+Sex alone (0.471).
  2. Major caveats: unadjusted 5.1-6.2 kg/m^2 BMI gap (Table 1 p = 0.001) is
     completely absent from the deposited workbook (and Data Availability cites
     a non-existent Additional File 14), alongside home-vs-clinic phlebotomy,
     unequal repeat-visit depth (52.8% vs 14.0% with 5 visits, p = 8.9e-5), and
     no healthy controls.
  3. Multiple-testing attrition: 16-21 nominal main-figure claims fail 5%
     BH-FDR across all 137 features, weakening the mild/moderate early
     senescence and cytotoxicity narrative.
  4. Table 1 Sex P = 0.235 prints the Pearson Chi-square statistic (0.2346)
     rather than the p-value (0.628; Fisher p = 0.801).
  5. Longitudinal pseudoreplication (298-335 repeated visits from 87-96 donors;
     DEFF = 1.9-3.3x) plus Fig 4 caption self-contradiction: Fig 4d ME-SA drops
     to donor-level p = 0.086, while Fig 5a and Fig 4a remain strongly
     significant at donor level (p <= 8.2e-8) and within-donor (p <= 2.7e-9).
  6. Fig 8b / Fig 8f spreadsheet mismatches: Fig 8b column D (labeled CD8+ ex
     vivo CD69+) duplicates CD4+ ex vivo CD69+ for 87/87 donors (0/87 match
     CD8+), and Fig 8f column C disagrees with Fig 8b column L for 87/87 donors.
  7. Exact noncentral-t MDE80 statistical power.

Privacy & scope: Zero raw participant or visit IDs, zero < 5 Age x Group x Sex
cells, zero 4-visit counts (< 5), zero per-feature missingness counts differing
from cohort totals by < 5, and zero CMV min-max ranges are printed. Research
use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python lee-2025-jtm-ukmeb-mait-tcells/reproduce.py
  OMP_NUM_THREADS=1 python lee-2025-jtm-ukmeb-mait-tcells/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import optimize, stats
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "lee-2025-jtm-ukmeb-mait-tcells"

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12801500/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12801500&retmode=xml",
]
XLSX_URLS = [
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-025-07507-x/MediaObjects/12967_2025_7507_MOESM12_ESM.xlsx",
    "https://pmc.ncbi.nlm.nih.gov/articles/instance/12801500/bin/12967_2025_7507_MOESM12_ESM.xlsx",
]


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, magic: bytes | None = None, timeout: int = 90) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        if magic is None or dest.read_bytes()[: len(magic)] == magic:
            return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000:
                last_err = f"Short payload ({len(data)} B) from {url}"
                continue
            if magic is not None and not data.startswith(magic):
                last_err = f"Unexpected magic {data[:8]!r} from {url}"
                continue
            if magic is None and data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"HTML page from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def is_donor_id(val: object) -> bool:
    return isinstance(val, str) and bool(re.match(r"^ME\d+$", val.strip()))


def is_visit_id(val: object) -> bool:
    return isinstance(val, str) and bool(re.match(r"^ME\d+_T\d+$", val.strip()))


def to_float(v: object) -> float:
    if v is None:
        return float("nan")
    if isinstance(v, (int, float)):
        return float(v)
    s = str(v).strip()
    if s in ("", "*", "NA", "N/A", "-", "ND"):
        return float("nan")
    try:
        return float(s)
    except ValueError:
        return float("nan")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return q
    order = np.argsort(pv)
    ps = pv[order]
    ranks = np.arange(1, m + 1, dtype=float)
    qs = np.minimum(np.minimum.accumulate((ps * m / ranks)[::-1])[::-1], 1.0)
    out = np.empty(m)
    out[order] = qs
    q[ok] = out
    return q


def exact_mde80(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
    df = n1 + n2 - 2
    tc = float(stats.t.isf(alpha / 2.0, df))
    scale = math.sqrt((n1 * n2) / (n1 + n2))

    def obj(d: float) -> float:
        nc = d * scale
        pos = float(stats.nct.sf(tc, df, nc))
        neg = float(stats.nct.cdf(-tc, df, nc))
        if not math.isfinite(neg):
            neg = 0.0
        return (pos + neg) - power

    return float(optimize.brentq(obj, 1e-6, 50.0))


def exact_mde80_corr(n: int, alpha: float = 0.05, power: float = 0.80) -> float:
    z_a = float(stats.norm.isf(alpha / 2.0))
    z_b = float(stats.norm.ppf(power))
    return float(math.tanh((z_a + z_b) / math.sqrt(n - 3)))


def parse_demographics(wb: openpyxl.Workbook) -> pd.DataFrame:
    rows = list(wb["Gender_Age information"].iter_rows(values_only=True))
    recs = []
    for r in rows[4:]:
        if len(r) > 3 and is_donor_id(r[1]):
            recs.append((r[1].strip(), "ME-MM", str(r[2]).strip(), str(r[3]).strip()))
        if len(r) > 8 and is_donor_id(r[6]):
            recs.append((r[6].strip(), "ME-SA", str(r[7]).strip(), str(r[8]).strip()))
    df = pd.DataFrame(recs, columns=["donor_id", "group", "sex", "age_group"]).drop_duplicates("donor_id")
    df["severe"] = (df["group"] == "ME-SA").astype(int)
    df["sex_male"] = (df["sex"].str.lower() == "male").astype(int)

    def age_mid(s: str) -> float:
        m = re.match(r"(\d+)\s*[-–]\s*(\d+)", str(s))
        if m:
            return 0.5 * (int(m.group(1)) + int(m.group(2)))
        m2 = re.search(r"(\d+)", str(s))
        return float(m2.group(1)) if m2 else float("nan")

    df["age_mid"] = df["age_group"].map(age_mid)
    return df.set_index("donor_id")


def extract_donor_features_from_sheet(ws, sheet_name: str, demo_df: pd.DataFrame) -> dict[str, dict[str, float]]:
    if sheet_name == "Fig3d":
        return {}
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    if not rows:
        return {}
    nrow = len(rows)
    ncol = max(len(r) for r in rows)
    for r in rows:
        r.extend([None] * (ncol - len(r)))

    first_data_row = None
    for ri, r in enumerate(rows):
        if len([ci for ci, v in enumerate(r) if is_donor_id(v)]) >= 2:
            first_data_row = ri
            break
    if first_data_row is None:
        return {}

    mm_ids = set(demo_df[demo_df["group"] == "ME-MM"].index)
    sa_ids = set(demo_df[demo_df["group"] == "ME-SA"].index)

    def col_group(ci: int) -> str | None:
        vals = [str(rows[ri][ci]).strip() for ri in range(first_data_row, min(nrow, first_data_row + 55)) if is_donor_id(rows[ri][ci])]
        n_mm = sum(v in mm_ids for v in vals)
        n_sa = sum(v in sa_ids for v in vals)
        if n_mm > n_sa and n_mm >= 10:
            return "MM"
        if n_sa > n_mm and n_sa >= 10:
            return "SA"
        return None

    def col_header(ci: int) -> str:
        parts = []
        for ri in range(max(0, first_data_row - 5), first_data_row):
            v = rows[ri][ci]
            if v is not None:
                s = clean_ws(str(v))
                if s and s.lower() not in ("mm", "sa", "me-mm", "me-sa", "participant's id", "a", "b", "c", "d", "e", "f", "g", "h"):
                    parts.append(s)
        if not parts and ci > 0:
            for ri in range(max(0, first_data_row - 4), first_data_row):
                v = rows[ri][ci - 1]
                if v is not None:
                    s = clean_ws(str(v))
                    if s and s.lower() not in ("mm", "sa", "me-mm", "me-sa", "participant's id"):
                        parts.append(s)
        return " | ".join(dict.fromkeys(parts)) if parts else f"col_{ci}"

    def panel_context(ci: int) -> str:
        ctx = []
        for ri in range(1, max(2, first_data_row - 1)):
            for offset in range(0, 4):
                if ci - offset < 0:
                    break
                v = rows[ri][ci - offset]
                if v is not None:
                    s = clean_ws(str(v))
                    if any(k in s.lower() for k in ("panel", "ex vivo", "growth", "pma", "in vitro", "granzyme", "perforin", "cd4+", "cd8+", "mait", "nk")):
                        ctx.append(s)
                    break
        return " :: ".join(dict.fromkeys(ctx))

    feats: dict[str, dict[str, float]] = {}
    col_roles = {ci: col_group(ci) for ci in range(ncol)}
    id_cols = [ci for ci, g in col_roles.items() if g is not None]

    if id_cols == [0, 1]:
        mm_rows = [str(rows[ri][0]).strip() if is_donor_id(rows[ri][0]) else None for ri in range(first_data_row, nrow)]
        sa_rows = [str(rows[ri][1]).strip() if is_donor_id(rows[ri][1]) else None for ri in range(first_data_row, nrow)]
        ci = 2
        while ci < ncol - 1:
            if sum(np.isfinite([to_float(rows[ri][ci]) for ri in range(first_data_row, nrow)])) < 15:
                ci += 1
                continue
            if sheet_name == "Fig5d" and ci + 3 < ncol:
                for sub_off in (0, 1):
                    c_mm, c_sa = ci + sub_off, ci + 2 + sub_off
                    s_dict = {}
                    for idx_r, ri in enumerate(range(first_data_row, nrow)):
                        if mm_rows[idx_r]:
                            s_dict[mm_rows[idx_r]] = to_float(rows[ri][c_mm])
                        if sa_rows[idx_r]:
                            s_dict[sa_rows[idx_r]] = to_float(rows[ri][c_sa])
                    feats[f"{sheet_name} :: {col_header(c_mm)} [c{c_mm}]"] = s_dict
                ci += 4
                continue
            if sum(np.isfinite([to_float(rows[ri][ci + 1]) for ri in range(first_data_row, nrow)])) >= 15:
                s_dict = {}
                for idx_r, ri in enumerate(range(first_data_row, nrow)):
                    if mm_rows[idx_r]:
                        s_dict[mm_rows[idx_r]] = to_float(rows[ri][ci])
                    if sa_rows[idx_r]:
                        s_dict[sa_rows[idx_r]] = to_float(rows[ri][ci + 1])
                ctx = panel_context(ci)
                hdr = col_header(ci)
                feats[f"{sheet_name} :: {ctx + ' | ' if ctx else ''}{hdr} [c{ci}]"] = s_dict
                ci += 2
            else:
                ci += 1
    else:
        i = 0
        while i < len(id_cols) - 1:
            c_mm_id, c_sa_id = id_cols[i], id_cols[i + 1]
            if col_roles[c_mm_id] == "MM" and col_roles[c_sa_id] == "SA":
                mm_vcols = [c for c in range(c_mm_id + 1, c_sa_id) if sum(np.isfinite([to_float(rows[ri][c]) for ri in range(first_data_row, nrow)])) >= 15]
                next_id = id_cols[i + 2] if (i + 2) < len(id_cols) else ncol
                sa_vcols = [c for c in range(c_sa_id + 1, next_id) if sum(np.isfinite([to_float(rows[ri][c]) for ri in range(first_data_row, nrow)])) >= 15]
                for c_m, c_s in zip(mm_vcols, sa_vcols):
                    s_dict = {}
                    for ri in range(first_data_row, nrow):
                        id_m = rows[ri][c_mm_id]
                        if is_donor_id(id_m):
                            s_dict[id_m.strip()] = to_float(rows[ri][c_m])
                        id_s = rows[ri][c_sa_id]
                        if is_donor_id(id_s):
                            s_dict[id_s.strip()] = to_float(rows[ri][c_s])
                    ctx = panel_context(c_m)
                    hdr = col_header(c_m)
                    feats[f"{sheet_name} :: {ctx + ' | ' if ctx else ''}{hdr} [c{c_m}]"] = s_dict
                i += 2
            else:
                i += 1
    return feats


def compute_icc_oneway(df: pd.DataFrame, group_col: str, val_col: str) -> tuple[float, int, int, float]:
    sub = df[[group_col, val_col]].dropna()
    groups = [g[val_col].values for _, g in sub.groupby(group_col)]
    k = len(groups)
    ns = np.array([len(g) for g in groups], dtype=float)
    n_tot = float(ns.sum())
    gm = float(sub[val_col].mean())
    ssb = sum(len(g) * (g.mean() - gm) ** 2 for g in groups)
    ssw = sum(((g - g.mean()) ** 2).sum() for g in groups)
    msb = ssb / (k - 1)
    msw = ssw / (n_tot - k)
    k0 = (n_tot - float(np.sum(ns ** 2)) / n_tot) / (k - 1)
    icc = (msb - msw) / (msb + (k0 - 1) * msw)
    return float(icc), int(n_tot), int(k), float(k0)


def audit_longitudinal(ws, sheet_name: str, specs: list[tuple[str, int, int, int, str]]) -> list[dict]:
    rows = list(ws.iter_rows(values_only=True))
    start_r = next((ri for ri, r in enumerate(rows) if any(is_visit_id(v) for v in r)), None)
    if start_r is None:
        return []
    out = []
    for label, id_c, x_c, y_c, grp_lbl in specs:
        recs = []
        for r in rows[start_r:]:
            if len(r) <= max(id_c, x_c, y_c) or not is_visit_id(r[id_c]):
                continue
            vid = r[id_c].strip()
            did = vid.split("_")[0]
            xv, yv = to_float(r[x_c]), to_float(r[y_c])
            if np.isfinite(xv) and np.isfinite(yv):
                recs.append((did, xv, yv))
        df = pd.DataFrame(recs, columns=["donor_id", "x", "y"])
        r_pool, p_pool = stats.spearmanr(df["x"], df["y"])
        ddf = df.groupby("donor_id")[["x", "y"]].mean()
        r_don, p_don = stats.spearmanr(ddf["x"], ddf["y"])
        icc_x, n_vis, n_don, k0 = compute_icc_oneway(df, "donor_id", "x")
        icc_y, _, _, _ = compute_icc_oneway(df, "donor_id", "y")
        df["x_w"] = df["x"] - df.groupby("donor_id")["x"].transform("mean")
        df["y_w"] = df["y"] - df.groupby("donor_id")["y"].transform("mean")
        lmm_w = smf.mixedlm("y_w ~ x_w", df, groups=df["donor_id"]).fit(reml=True)
        deff = 1.0 + (k0 - 1.0) * math.sqrt(max(0.0, icc_x) * max(0.0, icc_y))
        out.append({
            "sheet": sheet_name,
            "pair": label,
            "subset": grp_lbl,
            "n_visits": n_vis,
            "n_donors": n_don,
            "deff": deff,
            "r_pool": float(r_pool),
            "p_pool": float(p_pool),
            "r_don": float(r_don),
            "p_don": float(p_don),
            "r_w": float(np.corrcoef(df["x_w"], df["y_w"])[0, 1]),
            "p_w": float(lmm_w.pvalues["x_w"]),
        })
    return out


def run_nested_cv(x_mat: np.ndarray, y_vec: np.ndarray, select_k: int | None = None, n_repeats: int = 20) -> tuple[float, float]:
    aucs = []
    c_grid = [0.01, 0.05, 0.1, 0.5, 1.0, 5.0]
    for seed in range(n_repeats):
        outer = StratifiedKFold(n_splits=5, shuffle=True, random_state=100 + seed)
        oof = np.zeros(len(y_vec))
        for tr, te in outer.split(x_mat, y_vec):
            xtr, xte, ytr = x_mat[tr], x_mat[te], y_vec[tr]
            inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=200 + seed)
            best_c, best_sc = 0.1, -1.0
            for c_val in c_grid:
                in_preds = np.zeros(len(ytr))
                for itr, iva in inner.split(xtr, ytr):
                    imp = SimpleImputer(strategy="median")
                    xitr = imp.fit_transform(xtr[itr])
                    xiva = imp.transform(xtr[iva])
                    if select_k is not None and select_k < xitr.shape[1]:
                        m0, m1 = ytr[itr] == 0, ytr[itr] == 1
                        s0 = xitr[m0].std(axis=0) + 1e-9
                        s1 = xitr[m1].std(axis=0) + 1e-9
                        tsc = np.abs(xitr[m1].mean(axis=0) - xitr[m0].mean(axis=0)) / np.sqrt(s0**2 / m0.sum() + s1**2 / m1.sum())
                        keep = np.argsort(tsc)[-select_k:]
                        xitr, xiva = xitr[:, keep], xiva[:, keep]
                    sc = StandardScaler()
                    clf = LogisticRegression(C=c_val, max_iter=500)
                    clf.fit(sc.fit_transform(xitr), ytr[itr])
                    in_preds[iva] = clf.predict_proba(sc.transform(xiva))[:, 1]
                sc_in = float(roc_auc_score(ytr, in_preds))
                if sc_in > best_sc:
                    best_sc, best_c = sc_in, c_val
            imp = SimpleImputer(strategy="median")
            xtr_i = imp.fit_transform(xtr)
            xte_i = imp.transform(xte)
            if select_k is not None and select_k < xtr_i.shape[1]:
                m0, m1 = ytr == 0, ytr == 1
                s0 = xtr_i[m0].std(axis=0) + 1e-9
                s1 = xtr_i[m1].std(axis=0) + 1e-9
                tsc = np.abs(xtr_i[m1].mean(axis=0) - xtr_i[m0].mean(axis=0)) / np.sqrt(s0**2 / m0.sum() + s1**2 / m1.sum())
                keep = np.argsort(tsc)[-select_k:]
                xtr_i, xte_i = xtr_i[:, keep], xte_i[:, keep]
            sc = StandardScaler()
            clf = LogisticRegression(C=best_c, max_iter=500)
            clf.fit(sc.fit_transform(xtr_i), ytr)
            oof[te] = clf.predict_proba(sc.transform(xte_i))[:, 1]
        aucs.append(float(roc_auc_score(y_vec, oof)))
    return float(np.mean(aucs)), float(np.std(aucs))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Lee, Cliff, Nacul et al. (J Transl Med 2025) UKMEB MAIT audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12801500 JATS XML and supplementary cytometry workbook...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12801500.xml")
    xlsx_path = download_with_fallback(XLSX_URLS, cache / "supplementary_workbook.xlsx", magic=b"PK")

    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    demo = parse_demographics(wb)

    # =========================================================================
    # 1. Baseline Covariates, Table 1 Sex Bug, BMI Gap & Visit Depth
    # =========================================================================
    print("\n=== 1. Baseline Covariates, Table 1 Sex P=0.235 Bug, Missing BMI & Visit Depth ===")
    n_mm_tot = int((demo["severe"] == 0).sum())
    n_sa_tot = int((demo["severe"] == 1).sum())
    assert len(demo) == 96 and n_mm_tot == 43 and n_sa_tot == 53
    print(f"  Cohort size: N = {len(demo)} (ME-MM = {n_mm_tot}, ME-SA = {n_sa_tot}; zero healthy controls in longitudinal dataset)")

    ct_sex = np.array([
        [int(((demo["severe"] == 0) & (demo["sex_male"] == 1)).sum()), int(((demo["severe"] == 0) & (demo["sex_male"] == 0)).sum())],
        [int(((demo["severe"] == 1) & (demo["sex_male"] == 1)).sum()), int(((demo["severe"] == 1) & (demo["sex_male"] == 0)).sum())],
    ])
    chi2_sex, p_chi2, _, _ = stats.chi2_contingency(ct_sex, correction=False)
    _, p_fisher_sex = stats.fisher_exact(ct_sex)
    assert abs(chi2_sex - 0.2346) < 0.001
    print(f"  Table 1 Sex ({ct_sex[0,0]}/{ct_sex[0,1]} vs {ct_sex[1,0]}/{ct_sex[1,1]}): Pearson Chi-square = {chi2_sex:.4f} (matches printed P = 0.235!), true p = {p_chi2:.4f}, Fisher p = {p_fisher_sex:.4f}")

    # Visit-count imbalance computed directly from 'Number of visit' sheet (never print 4-visit counts < 5)
    vis_rows = list(wb["Number of visit"].iter_rows(values_only=True))
    v_mm_counts, v_sa_counts = [], []
    for r in vis_rows:
        if len(r) > 2 and is_donor_id(r[0]):
            v_mm_counts.append(int(to_float(r[1])))
        if len(r) > 4 and is_donor_id(r[3]):
            v_sa_counts.append(int(to_float(r[4])))
    if len(v_mm_counts) != n_mm_tot or len(v_sa_counts) != n_sa_tot:
        # Derive exact visit counts per donor from Fig4a longitudinal sheet (335 visits across all 96 donors)
        v_map: dict[str, int] = {}
        for r in wb["Fig4a"].iter_rows(values_only=True):
            if r and is_visit_id(r[0]):
                did = r[0].strip().split("_")[0]
                v_map[did] = v_map.get(did, 0) + 1
        v_mm_counts = [v_map[d] for d in demo.index if demo.loc[d, "severe"] == 0]
        v_sa_counts = [v_map[d] for d in demo.index if demo.loc[d, "severe"] == 1]
    n5_mm = sum(v == 5 for v in v_mm_counts)
    n5_sa = sum(v == 5 for v in v_sa_counts)
    _, p_vis5 = stats.fisher_exact([[n5_mm, n_mm_tot - n5_mm], [n5_sa, n_sa_tot - n5_sa]])
    _, p_vis_u = stats.mannwhitneyu(v_mm_counts, v_sa_counts)
    print(f"  Repeat-visit depth: 5 visits in {100*n5_sa/n_sa_tot:.1f}% ME-SA vs {100*n5_mm/n_mm_tot:.1f}% ME-MM (Fisher p = {p_vis5:.2e}; mean {np.mean(v_sa_counts):.2f} vs {np.mean(v_mm_counts):.2f}, MWU p = {p_vis_u:.4f})")

    has_af14 = "Additional File 14" in full_text
    supp_count = len(set(el.attrib.get("{http://www.w3.org/1999/xlink}href", "") for el in root.findall(".//supplementary-material//*[@{http://www.w3.org/1999/xlink}href]") if "MOESM" in el.attrib.get("{http://www.w3.org/1999/xlink}href", "")))
    has_bmi_sheet = any("bmi" in s.lower() for s in wb.sheetnames)
    assert has_af14 and (not has_bmi_sheet)
    print(f"  Table 1 BMI gap (5.1-6.2 kg/m^2, p = 0.001): BMI present in workbook = {has_bmi_sheet} | DAS cites 'Additional File 14' ({has_af14}) while XML lists {supp_count} supplementary files.")

    # =========================================================================
    # 2. Full 137-Feature Age+Sex-Adjusted Rank Regression & BH-FDR (5%)
    # =========================================================================
    print("\n=== 2. Donor-Level Re-Analysis Across All 137 Cytometry Features (70 Main, 67 Supp) ===")
    main_sheets = [
        "Fig1a", "Fig1b", "Fig1c", "Fig2a", "Fig2b", "Fig2c",
        "Fig3a", "Fig3b", "Fig3c", "Fig3e",
        "Fig5b", "Fig5c", "Fig5d", "Fig5e",
        "Fig6a", "Fig6b", "Fig6c", "Fig6d", "Fig6e",
        "Fig7a", "Fig7b", "Fig7c",
    ]
    supp_sheets = ["Fig S2", "Fig S3", "Fig S4", "Fig S5", "Fig S6", "Fig S7", "Fig S8", "Fig S9"]
    all_feats: dict[str, pd.Series] = {}
    feat_meta: list[tuple[str, str, str]] = []
    for fam, slist in (("Main", main_sheets), ("Supp", supp_sheets)):
        for sn in slist:
            if sn not in wb.sheetnames:
                continue
            for fname, dmap in extract_donor_features_from_sheet(wb[sn], sn, demo).items():
                s = pd.Series(dmap, dtype=float).reindex(demo.index)
                if int(s[demo["severe"] == 0].notna().sum()) >= 15 and int(s[demo["severe"] == 1].notna().sum()) >= 15:
                    all_feats[fname] = s
                    feat_meta.append((fname, fam, sn))

    feat_df = pd.DataFrame(all_feats, index=demo.index)
    rows = []
    for fname, fam, sn in feat_meta:
        sub = pd.DataFrame({
            "y": feat_df[fname],
            "severe": demo["severe"],
            "age_mid": demo["age_mid"],
            "sex_male": demo["sex_male"],
        }).dropna()
        y_mm = sub.loc[sub["severe"] == 0, "y"]
        y_sa = sub.loc[sub["severe"] == 1, "y"]
        _, p_mwu = stats.mannwhitneyu(y_mm, y_sa, alternative="two-sided")
        r_rb = (2.0 * stats.mannwhitneyu(y_sa, y_mm).statistic / (len(y_sa) * len(y_mm))) - 1.0
        x_mat = sm.add_constant(sub[["severe", "age_mid", "sex_male"]])
        p_lin = float(sm.OLS(sub["y"], x_mat).fit().pvalues["severe"])
        z_rk = stats.norm.ppf(stats.rankdata(sub["y"]) / (len(sub) + 1.0))
        p_rk = float(sm.OLS(z_rk, x_mat).fit().pvalues["severe"])
        rows.append({
            "feature": fname, "family": fam, "sheet": sn,
            "mean_mm": float(y_mm.mean()), "mean_sa": float(y_sa.mean()),
            "r_rb": float(r_rb), "p_mwu": float(p_mwu), "p_lin": p_lin, "p_rk": p_rk,
        })
    res_df = pd.DataFrame(rows)
    for pcol, qa, qm in (("p_mwu", "q_all_mwu", "q_main_mwu"), ("p_lin", "q_all_lin", "q_main_lin"), ("p_rk", "q_all_rk", "q_main_rk")):
        res_df[qa] = bh_fdr(res_df[pcol].values)
        res_df[qm] = np.nan
        mask = res_df["family"] == "Main"
        res_df.loc[mask, qm] = bh_fdr(res_df.loc[mask, pcol].values)

    m_df = res_df[res_df["family"] == "Main"].sort_values("p_rk")
    assert len(res_df) == 137 and len(m_df) == 70
    n_main_surv = int((m_df["q_main_rk"] < 0.05).sum())
    n_all_surv = int((res_df["q_all_rk"] < 0.05).sum())
    n_main_nom = int((m_df["p_mwu"] < 0.05).sum())
    n_main_drop_all = int(((m_df["p_mwu"] < 0.05) & (m_df["q_all_rk"] >= 0.05)).sum())
    n_main_drop_main = int(((m_df["p_mwu"] < 0.05) & (m_df["q_main_rk"] >= 0.05)).sum())
    assert n_main_surv == 21 and n_all_surv == 27
    print(f"  Main (70 features): nominal p<0.05 MWU={n_main_nom} | Age+Sex Rank BH-FDR 5% survivors = {n_main_surv}/70 (MWU FDR={(m_df['q_main_mwu']<0.05).sum()}/70, Linear FDR={(m_df['q_main_lin']<0.05).sum()}/70)")
    print(f"  All (137 features): Age+Sex Rank BH-FDR 5% survivors = {n_all_surv}/137 (MWU FDR={(res_df['q_all_mwu']<0.05).sum()}/137, Linear FDR={(res_df['q_all_lin']<0.05).sum()}/137)")
    print(f"  Nominal main-figure claims failing 5% BH-FDR: {n_main_drop_main}/{n_main_nom} (main family) to {n_main_drop_all}/{n_main_nom} (all-137 family)")
    print("  Top 10 surviving main-figure features (Age+Sex rank BH-FDR 5%):")
    for _, r in m_df.head(10).iterrows():
        print(f"    - {r['sheet']:<6} | r_rb={r['r_rb']:+.3f} | p_rk={r['p_rk']:.2e} | q_main={r['q_main_rk']:.4f} | q_all={r['q_all_rk']:.4f} | {r['feature'][:58]}")

    # =========================================================================
    # 3. Longitudinal Pseudoreplication & Fig 4 Caption Contradiction
    # =========================================================================
    print("\n=== 3. Longitudinal Pseudoreplication (298-335 Visits from 87-96 Donors) ===")
    long_rows = []
    long_rows += audit_longitudinal(wb["Fig5a"], "Fig5a", [
        ("CD69+ MAIT vs CD69+ NK", 0, 1, 2, "All"),
        ("CD69+ MAIT vs CD69+ CD4", 0, 1, 3, "All"),
        ("CD69+ MAIT vs CD69+ CD8", 0, 1, 4, "All"),
    ])
    long_rows += audit_longitudinal(wb["Fig4a"], "Fig4a", [
        ("CD57+CD28- CD8 vs GrzB+ CD8", 0, 1, 2, "All"),
        ("CD57+CD28- CD8 vs Prf+ CD8", 0, 1, 3, "All"),
    ])
    long_rows += audit_longitudinal(wb["Fig4d"], "Fig4d", [
        ("DN MAIT vs Prf+ MAIT", 0, 1, 3, "All"),
        ("DN MAIT vs Prf+ MAIT", 5, 6, 8, "ME-MM"),
        ("DN MAIT vs Prf+ MAIT", 10, 11, 13, "ME-SA"),
    ])
    for lr in long_rows:
        print(f"  {lr['sheet']:<5} {lr['subset']:<5} {lr['pair']:<28}: visits={lr['n_visits']:3d} ({lr['n_donors']:2d} donors, DEFF={lr['deff']:.2f}x) | pool p={lr['p_pool']:.2e} -> donor p={lr['p_don']:.2e} | within p={lr['p_w']:.2e}")
    fig4_contradict = ("n = 335" in full_text) and ("average value across all the samples collected at different time points" in full_text)
    assert fig4_contradict
    print(f"  Fig 4 caption self-contradiction ('n = 335' vs 'average value across all the samples'): {fig4_contradict}")

    # =========================================================================
    # 4. Fig 8b / Fig 8f Integrity Audit & Strictly Nested 5-Fold CV
    # =========================================================================
    print("\n=== 4. Fig 8b/8f Spreadsheet Audit & Strictly Nested 5-Fold CV (20 Repeats) ===")
    ws5b = list(wb["Fig5b"].iter_rows(values_only=True))
    cd4_map, cd8_map = {}, {}
    for r in ws5b[5:]:
        for ic, iv, mp in ((0, 1, cd4_map), (2, 3, cd4_map), (5, 6, cd8_map), (7, 8, cd8_map)):
            if len(r) > iv and is_donor_id(r[ic]) and np.isfinite(to_float(r[iv])):
                mp[r[ic].strip()] = to_float(r[iv])
    ws8b = list(wb["Fig8b"].iter_rows(values_only=True))
    m_cd4 = m_cd8 = n_8b_col = 0
    for r in ws8b[1:]:
        if is_donor_id(r[0]) and np.isfinite(to_float(r[3])):
            did, v = r[0].strip(), to_float(r[3])
            n_8b_col += 1
            if did in cd4_map and abs(v - cd4_map[did]) < 1e-6:
                m_cd4 += 1
            if did in cd8_map and abs(v - cd8_map[did]) < 1e-6:
                m_cd8 += 1
    assert n_8b_col == 87 and m_cd4 == 87 and m_cd8 == 0
    print(f"  Fig 8b col D ('CD8+ T cell ex vivo CD69+'): matches CD4+ CD69+ = {m_cd4}/{n_8b_col} donors; matches CD8+ CD69+ = {m_cd8}/{n_8b_col} donors")

    def load_fig8(name: str) -> pd.DataFrame:
        rows_s = list(wb[name].iter_rows(values_only=True))
        hdr = [str(c).strip() if c is not None else f"c{i}" for i, c in enumerate(rows_s[0])]
        data = [r[: len(hdr)] for r in rows_s[1:] if is_donor_id(r[0])]
        df = pd.DataFrame(data, columns=hdr).rename(columns={hdr[0]: "donor_id", hdr[1]: "Diagnosis"})
        df["donor_id"] = df["donor_id"].str.strip()
        df["severe"] = df["Diagnosis"].astype(str).str.lower().str.contains("severe").astype(int)
        return df.set_index("donor_id")

    f8b, f8d, f8f = load_fig8("Fig8b"), load_fig8("Fig8d"), load_fig8("Fig8f")
    c8b = next(c for c in f8b.columns if "Ratio" in c)
    c8d = next(c for c in f8d.columns if "Ratio" in c)
    c8f_cd8 = next(c for c in f8f.columns if "CD8+" in c and "Ratio" in c)
    c8f_prod = next(c for c in f8f.columns if "CD8+ x MAIT" in c)
    for df_x, col in ((f8b, c8b), (f8d, c8d), (f8f, c8f_cd8), (f8f, c8f_prod)):
        df_x[col] = pd.to_numeric(df_x[col], errors="coerce")

    s8b = f8b[["severe", c8b]].dropna()
    s8f = f8f[["severe", c8f_cd8, c8f_prod]].dropna()
    both_bd = f8b[["severe", c8b]].join(f8d[[c8d]], how="inner").dropna()
    n_diff_cd8 = int(((f8b[c8b] - f8f[c8f_cd8]).dropna().abs() > 1e-4).sum())
    auc_8b = float(roc_auc_score(s8b["severe"], s8b[c8b]))
    auc_8f_cd8 = float(roc_auc_score(s8f["severe"], s8f[c8f_cd8]))
    auc_8f_prod = float(roc_auc_score(s8f["severe"], s8f[c8f_prod]))
    auc_recalc = float(roc_auc_score(both_bd["severe"], both_bd[c8b] * both_bd[c8d]))
    assert n_diff_cd8 == 87
    print(f"  Fig 8f col C vs Fig 8b col L mismatch: {n_diff_cd8}/{len(s8b)} complete donors (Fig 8f CD8 AUC={auc_8f_cd8:.4f} vs Fig 8b={auc_8b:.4f}; product AUC={auc_8f_prod:.4f} vs recalculated {auc_recalc:.4f})")

    main_cols = [c for c in feat_df.columns if c in set(m_df["feature"])]
    x_full = feat_df[main_cols]
    x_full = x_full.loc[:, x_full.isna().mean() <= 0.35].values
    y_all = demo["severe"].values
    cv_all = run_nested_cv(x_full, y_all, select_k=None, n_repeats=20)
    cv_top8 = run_nested_cv(x_full, y_all, select_k=8, n_repeats=20)
    cv_top15 = run_nested_cv(x_full, y_all, select_k=15, n_repeats=20)
    cv_agesex = run_nested_cv(demo[["age_mid", "sex_male"]].values, y_all, select_k=None, n_repeats=20)
    wb.close()

    print(f"  Strictly nested 5-fold CV (20 repeats, zero leakage, N = 96):")
    print(f"    Full 70-feature main pool (L2 logistic): AUC = {cv_all[0]:.4f} +/- {cv_all[1]:.4f}")
    print(f"    In-fold Top-8 + L2 logistic:             AUC = {cv_top8[0]:.4f} +/- {cv_top8[1]:.4f}")
    print(f"    In-fold Top-15 + L2 logistic:            AUC = {cv_top15[0]:.4f} +/- {cv_top15[1]:.4f}")
    print(f"    Age + Sex alone:                         AUC = {cv_agesex[0]:.4f} +/- {cv_agesex[1]:.4f}")

    # =========================================================================
    # 5. Statistical Power (Exact Noncentral-t MDE80)
    # =========================================================================
    print("\n=== 5. Statistical Power (Exact MDE80, 80% Power, two-sided alpha=0.05) ===")
    print(f"  ME-MM (43) vs ME-SA (53): d = {exact_mde80(43, 53):.3f} SD (Bonf 70 main: {exact_mde80(43, 53, 0.05/70):.3f} SD; Bonf 137 all: {exact_mde80(43, 53, 0.05/137):.3f} SD)")
    print(f"  Donor-level correlation |r| (N = 96): {exact_mde80_corr(96):.3f} (ME-SA n = 53: {exact_mde80_corr(53):.3f}; ME-MM n = 43: {exact_mde80_corr(43):.3f})")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

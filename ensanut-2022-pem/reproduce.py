#!/usr/bin/env python3
"""
Standalone public forensic audit of the ENSANUT 2022 adapted PASC/PEM score
(Bello-Chavolla et al., Lancet Reg Health Am 2024; PMC10847769; public R code
at github.com/oyaxbell/pasc_ensanut).

Every number is computed directly from the two public Mexican National Health
and Nutrition Survey (ENSANUT 2022) CSV archives published by INSP:
  - integrantes_ensanut2022_w.csv.csv.zip  (household-member questionnaire)
  - ensadul2022_entrega_w.csv.csv.zip      (adult health questionnaire)

Upstream public portal:
  https://ensanut.insp.mx/encuestas/ensanutcontinua2022/descargas.php

Published scoring & regression code audited:
  https://github.com/oyaxbell/pasc_ensanut/blob/d01f78e0d3bcb7b08b7cc6a5df16234caa610826/PACS_Omar.R#L260-L271
  https://github.com/oyaxbell/pasc_ensanut/blob/d01f78e0d3bcb7b08b7cc6a5df16234caa610826/PACS_Omar.R#L1796-L1797

Zero controlled-access data, zero hardcoded fallback outputs, zero participant
identifiers printed.
"""

from __future__ import annotations

import argparse
import io
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

INSP_PORTAL_URL = "https://ensanut.insp.mx/encuestas/ensanutcontinua2022/descargas.php"
REQUIRED_FILES = [
    "integrantes_ensanut2022_w.csv.csv.zip",
    "ensadul2022_entrega_w.csv.csv.zip",
]
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "ensanut-2022-pem"
Z975 = float(stats.norm.ppf(0.975))


def download_ensanut_files(dest_dir: Path, missing: list[str]) -> None:
    """Download official ENSANUT 2022 CSV archives directly from the INSP portal."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    print(f"Fetching INSP ENSANUT 2022 portal index: {INSP_PORTAL_URL}")
    resp = requests.get(INSP_PORTAL_URL, timeout=45, headers={"User-Agent": "Mozilla/5.0"})
    resp.raise_for_status()
    matches = dict(
        (fname, aid)
        for aid, fname in re.findall(
            r"name='(ArchId[^']+)'[^>]*?title='Descargar archivo: ([^']*)'",
            resp.text,
        )
    )
    for fname in missing:
        if fname not in matches:
            raise RuntimeError(f"Could not locate {fname} in INSP portal HTML.")
        aid = matches[fname]
        print(f"Downloading {fname} via INSP form POST ...")
        r = requests.post(
            INSP_PORTAL_URL,
            data={aid: ""},
            timeout=120,
            headers={"User-Agent": "Mozilla/5.0"},
        )
        r.raise_for_status()
        if not r.content.startswith(b"PK"):
            raise RuntimeError(
                f"Download for {fname} did not return a ZIP archive "
                f"(status={r.status_code}, content-type={r.headers.get('Content-Type')})."
            )
        out = dest_dir / fname
        out.write_bytes(r.content)
        print(f"  Saved {out} ({len(r.content):,} bytes)")


def resolve_inputs(data_dir: Path, allow_download: bool) -> tuple[Path, Path]:
    missing = [f for f in REQUIRED_FILES if not (data_dir / f).exists()]
    if missing and allow_download:
        try:
            download_ensanut_files(data_dir, missing)
        except Exception as exc:
            print(f"[ERROR] Automated download from INSP failed: {exc}", file=sys.stderr)
            missing = [f for f in REQUIRED_FILES if not (data_dir / f).exists()]
        else:
            missing = [f for f in REQUIRED_FILES if not (data_dir / f).exists()]

    if missing:
        print("Missing public ENSANUT 2022 survey archives:", file=sys.stderr)
        for fname in missing:
            print(f"  - {data_dir / fname}", file=sys.stderr)
        print("\nPublic upstream source (no registration required):", file=sys.stderr)
        print(f"  {INSP_PORTAL_URL}", file=sys.stderr)
        print(
            "Download 'integrantes_ensanut2022_w.csv.csv.zip' (Cuestionario de hogar) and\n"
            "'ensadul2022_entrega_w.csv.csv.zip' (Cuestionario de salud de adultos), or run:\n"
            "  python reproduce.py --download",
            file=sys.stderr,
        )
        sys.exit(2)
    return data_dir / REQUIRED_FILES[0], data_dir / REQUIRED_FILES[1]


def read_zipped_csv(zip_path: Path, usecols: list[str], str_cols: set[str]) -> pd.DataFrame:
    with zipfile.ZipFile(zip_path) as zf:
        csv_names = [n for n in zf.namelist() if n.lower().endswith(".csv")]
        if not csv_names:
            raise ValueError(f"No CSV file inside {zip_path}")
        with zf.open(csv_names[0]) as fh:
            raw = fh.read()
    # Read strictly required columns as strings first, strip whitespace, then coerce numeric
    df = pd.read_csv(
        io.BytesIO(raw),
        usecols=usecols,
        dtype=str,
        keep_default_na=True,
        na_values=["NA", " ", ""],
    )
    for col in df.columns:
        df[col] = df[col].astype("string").str.strip()
        df.loc[df[col] == "", col] = pd.NA
        if col not in str_cols:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def svy_stratified_var(
    u: np.ndarray,
    strata: np.ndarray,
    clusters: np.ndarray,
) -> np.ndarray:
    """
    Stratified multi-stage PSU variance (exact match to R survey::svyrecvar
    with nest=TRUE, lonely.psu='adjust', no finite-population correction).

    u: shape (N, K) matrix of observation-level linearized influence scores
       (already multiplied by survey weights).
    Returns K x K covariance matrix.
    """
    u = np.asarray(u, dtype=float)
    if u.ndim == 1:
        u = u[:, None]
    k = u.shape[1]

    # Sum influence scores to PSU level nested within strata
    df_u = pd.DataFrame(u)
    df_u["_s"] = strata
    df_u["_c"] = clusters
    psu = df_u.groupby(["_s", "_c"], sort=False).sum()
    psu_s = psu.index.get_level_values(0).to_numpy()
    psu_vals = psu.to_numpy(dtype=float)

    # Grand mean across all PSUs (used for lonely.psu='adjust')
    grand_mean = psu_vals.mean(axis=0)
    cov = np.zeros((k, k), dtype=float)

    # Group PSUs by stratum
    order = np.argsort(psu_s, kind="mergesort")
    psu_s_sorted = psu_s[order]
    psu_vals_sorted = psu_vals[order]
    _, starts, counts = np.unique(psu_s_sorted, return_index=True, return_counts=True)

    for st, cnt in zip(starts, counts):
        block = psu_vals_sorted[st : st + cnt]
        if cnt == 1:
            diff = block - grand_mean
            cov += diff.T @ diff
        else:
            diff = block - block.mean(axis=0)
            cov += (cnt / (cnt - 1.0)) * (diff.T @ diff)
    return cov


def svy_domain_proportion(
    y: np.ndarray,
    domain: np.ndarray,
    w: np.ndarray,
    strata: np.ndarray,
    clusters: np.ndarray,
) -> tuple[float, float, float, float]:
    """Survey-weighted domain proportion with stratified PSU linearization CI."""
    dom = domain.astype(bool)
    wd = np.where(dom, w, 0.0)
    wsum = float(wd.sum())
    est = float(np.sum(wd * y) / wsum)
    u = wd * (y - est) / wsum
    var = float(svy_stratified_var(u, strata, clusters)[0, 0])
    se = float(np.sqrt(max(var, 0.0)))
    return est, se, est - Z975 * se, est + Z975 * se


def build_design_matrix(df: pd.DataFrame, covars: list[str], extra: str | None = None) -> tuple[np.ndarray, list[str]]:
    """Build exact R-style dummy-coded design matrix with intercept."""
    cols: list[np.ndarray] = [np.ones(len(df), dtype=float)]
    names: list[str] = ["(Intercept)"]
    all_vars = list(covars) + ([extra] if extra is not None else [])
    for col in all_vars:
        s = df[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            cats = list(s.cat.categories)
            for lvl in cats[1:]:
                cols.append((s == lvl).to_numpy(dtype=float))
                names.append(f"{col}{lvl}")
        else:
            cols.append(s.to_numpy(dtype=float))
            names.append(col)
    return np.column_stack(cols), names


def fit_log_binomial_irls(
    X: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    maxit: int = 25,
    eps: float = 1e-8,
    start_val: float = -0.0001,
) -> dict[str, object]:
    """
    Exact replication of R's glm(..., family=binomial(link='log'),
    start=rep(-0.0001, p), control=glm.control(epsilon=eps, maxit=maxit)).
    """
    # Exact replication of R's stats::glm.fit (QR-based IRLS, step-halving on
    # non-finite deviance or out-of-bounds mu, vcov from final iteration QR).
    eps_mach = np.finfo(float).eps

    def linkinv(eta_v: np.ndarray) -> np.ndarray:
        return np.maximum(np.exp(np.minimum(eta_v, 700.0)), eps_mach)

    def validmu(mu_v: np.ndarray) -> bool:
        return bool(np.all(np.isfinite(mu_v)) and np.all((mu_v > 0.0) & (mu_v < 1.0)))

    def deviance(mu_v: np.ndarray) -> float:
        if not np.all(np.isfinite(mu_v)) or np.any(mu_v <= 0.0) or np.any(mu_v >= 1.0):
            return float("inf")
        t1 = np.where(y > 0, y * np.log(np.maximum(y, 1e-300) / mu_v), 0.0)
        t2 = np.where(y < 1, (1.0 - y) * np.log(np.maximum(1.0 - y, 1e-300) / (1.0 - mu_v)), 0.0)
        return float(2.0 * np.sum(w * (t1 + t2)))

    n, p = X.shape
    beta = np.full(p, start_val, dtype=float)
    eta = X @ beta
    mu = linkinv(eta)
    dev_old = deviance(mu)
    converged = False
    it = 0
    R_mat = None

    for it in range(1, maxit + 1):
        mu_eta = linkinv(eta)
        varmu = mu * (1.0 - mu)
        sqrt_W = np.sqrt((w * (mu_eta ** 2)) / varmu)
        z = eta + (y - mu) / mu_eta

        # QR solve on X * sqrt(W) (avoids squaring condition number near p -> 1)
        Q, R_mat = np.linalg.qr(X * sqrt_W[:, None], mode="reduced")
        beta_new = np.linalg.solve(R_mat, Q.T @ (z * sqrt_W))
        eta_new = X @ beta_new
        mu_new = linkinv(eta_new)
        dev_new = deviance(mu_new)

        inner = 1
        while not np.isfinite(dev_new) and inner <= maxit:
            inner += 1
            beta_new = 0.5 * (beta_new + beta)
            eta_new = X @ beta_new
            mu_new = linkinv(eta_new)
            dev_new = deviance(mu_new)

        inner = 1
        while not validmu(mu_new) and inner <= maxit:
            inner += 1
            beta_new = 0.5 * (beta_new + beta)
            eta_new = X @ beta_new
            mu_new = linkinv(eta_new)
            dev_new = deviance(mu_new)

        if abs(dev_new - dev_old) / (0.1 + abs(dev_new)) < eps:
            converged = True
            beta, eta, mu = beta_new, eta_new, mu_new
            dev_old = dev_new
            break
        beta, eta, mu, dev_old = beta_new, eta_new, mu_new, dev_new

    R_inv = np.linalg.inv(R_mat)
    vcov = R_inv @ R_inv.T
    se = np.sqrt(np.diag(vcov))
    return {
        "beta": beta,
        "se": se,
        "mu": mu,
        "maxfit": float(np.max(mu)),
        "converged": converged,
        "iter": it,
    }


def fit_log_binomial_constrained(X: np.ndarray, y: np.ndarray, w: np.ndarray) -> dict[str, float]:
    """
    Active-set Newton maximization of the concave weighted log-binomial
    likelihood subject to linear constraints X @ beta <= 0 (fitted risk <= 1),
    verified with explicit KKT optimality conditions.
    """
    n, p = X.shape
    b = np.zeros(p, dtype=float)
    b[0] = -2.0
    y1 = y == 1
    y0 = ~y1

    def loss(bv: np.ndarray) -> float:
        eta = X @ bv
        if np.any(eta[y0] >= -1e-8):
            return float("inf")
        return float(-np.sum(w[y1] * eta[y1]) - np.sum(w[y0] * np.log(-np.expm1(eta[y0]))))

    active: list[int] = []
    kkt = float("inf")
    lm = np.array([], dtype=float)
    step_i = 0

    for step_i in range(1, 301):
        eta = X @ b
        prob = np.exp(eta)
        denom = np.where(y1, 1.0, -np.expm1(eta))
        grad = X.T @ (w * np.where(y1, -1.0, prob / denom))
        hess_w = w * np.where(y1, 0.0, prob / (denom ** 2))
        H = (X.T * hess_w) @ X

        if active:
            A = X[active, :]
            m = len(active)
            K = np.block([[H, A.T], [A, np.zeros((m, m))]])
            rhs = np.concatenate([-grad, -eta[active]])
            sol = np.linalg.solve(K, rhs)
            step = sol[:p]
            lm = sol[p:]
            kkt = float(np.max(np.abs(grad + A.T @ lm)))
        else:
            step = np.linalg.solve(H, -grad)
            lm = np.array([], dtype=float)
            kkt = float(np.max(np.abs(grad)))

        if kkt < 1e-8 and (not active or float(np.max(np.abs(eta[active]))) < 1e-10):
            if len(lm) > 0 and float(np.min(lm)) < -1e-9:
                active.pop(int(np.argmin(lm)))
                continue
            break

        h = X @ step
        cand = [idx for idx in np.where((h > 0.0) & y1)[0] if idx not in active]
        scale = 1.0
        next_i = -1
        if cand:
            sizes = -eta[cand] / h[cand]
            j_min = int(np.argmin(sizes))
            if float(sizes[j_min]) < 1.0:
                scale = float(sizes[j_min])
                next_i = int(cand[j_min])

        append_active = scale < 1.0
        cur_loss = loss(b)
        slope = float(np.dot(step, grad))
        while loss(b + scale * step) > cur_loss + 1e-11 + scale * 1e-4 * slope:
            scale *= 0.5
            append_active = False
            if scale <= 1e-14:
                raise RuntimeError("Constrained log-binomial line search failed.")
        b = b + scale * step
        if append_active and next_i >= 0:
            active.append(next_i)

    eta = X @ b
    if not (kkt < 1e-7 and (len(lm) == 0 or float(np.min(lm)) >= -1e-8) and float(np.max(eta)) < 1e-10):
        raise RuntimeError(f"KKT check failed: kkt={kkt}, max_eta={np.max(eta)}")

    return {
        "rr": float(np.exp(b[-1])),
        "saturated": len(active),
        "steps": step_i,
        "kkt": kkt,
        "maxlogrisk": float(np.max(eta)),
        "min_multiplier": float(np.min(lm)) if len(lm) else float("nan"),
    }


def fit_poisson_log(X: np.ndarray, y: np.ndarray, w: np.ndarray, maxit: int = 100, tol: float = 1e-12) -> tuple[np.ndarray, np.ndarray]:
    """Weighted Poisson log-link IRLS (QR solve + deviance line search) returning (beta, mu)."""
    n, p = X.shape
    wn = w / float(np.mean(w))
    beta = np.zeros(p, dtype=float)
    beta[0] = np.log(max(float(np.average(y, weights=wn)), 1e-6))

    def pois_dev(eta_v: np.ndarray) -> float:
        if np.any(eta_v > 30.0) or not np.all(np.isfinite(eta_v)):
            return float("inf")
        mu_v = np.exp(eta_v)
        t1 = np.where(y > 0, y * np.log(np.maximum(y, 1e-300) / np.maximum(mu_v, 1e-300)), 0.0)
        return float(2.0 * np.sum(wn * (t1 - (y - mu_v))))

    eta = X @ beta
    dev_old = pois_dev(eta)
    for _ in range(maxit):
        mu = np.exp(eta)
        sqrt_W = np.sqrt(wn * mu)
        z = eta + (y - mu) / np.maximum(mu, 1e-300)
        Q, R = np.linalg.qr(X * sqrt_W[:, None], mode="reduced")
        beta_new = np.linalg.solve(R, Q.T @ (z * sqrt_W))

        eta_new = X @ beta_new
        dev_new = pois_dev(eta_new)
        step = 0
        while (not np.isfinite(dev_new) or dev_new > dev_old + 1e-9) and step < 60:
            step += 1
            beta_new = 0.5 * (beta_new + beta)
            eta_new = X @ beta_new
            dev_new = pois_dev(eta_new)

        if abs(dev_new - dev_old) / (0.1 + abs(dev_new)) < tol and np.max(np.abs(beta_new - beta)) < 1e-9:
            beta, eta = beta_new, eta_new
            break
        beta, eta, dev_old = beta_new, eta_new, dev_new

    mu = np.exp(eta)
    return beta, mu


def weighted_auc_influence(
    score: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    keep: np.ndarray,
) -> tuple[float, np.ndarray]:
    """Survey-weighted ROC AUC (ties = 0.5) and full-sample linearization vector."""
    s = score[keep]
    yk = y[keep]
    wk = w[keep]
    uniq, inv = np.unique(s, return_inverse=True)
    wy = wk * yk
    w0 = wk * (1.0 - yk)
    a = np.bincount(inv, weights=wy, minlength=len(uniq)) / float(wy.sum())
    b = np.bincount(inv, weights=w0, minlength=len(uniq)) / float(w0.sum())
    win = np.cumsum(b) - 0.5 * b
    loss = 1.0 - np.cumsum(a) + 0.5 * a
    val = float(np.sum(a * win))
    u = np.zeros(len(score), dtype=float)
    u[keep] = (
        wy * (win[inv] - val) / float(wy.sum())
        + w0 * (loss[inv] - val) / float(w0.sum())
    )
    return val, u


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Public forensic audit of the ENSANUT 2022 PASC/PEM score (Bello-Chavolla et al. 2024)."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=DEFAULT_CACHE_DIR,
        help=f"Directory containing the two ENSANUT 2022 CSV zip archives (default: {DEFAULT_CACHE_DIR})",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download official ENSANUT 2022 CSV zip archives directly from INSP if missing.",
    )
    args = parser.parse_args()

    house_zip, adult_zip = resolve_inputs(args.data_dir, args.download)

    q_cols = [f"H1213{c}" for c in list("ABCD") + ["E1"] + list("FGHIJKLMNOPQRST")]
    house_cols = [
        "FOLIO_INT", "entidad", "h0303", "h0302", "h0317a",
        "h1205", "h1207a", "h1207b", "h1215", "h1216", "h1602",
        "ponde_f", "estrato", "est_sel", "upm",
    ] + q_cols
    adult_cols = [
        "FOLIO_INT", "a0301", "a0401", "upm",
        "a0211", "a0212", "a0213", "a0214", "a0215", "a0216", "a0217",
        "ponde_f", "est_sel",
    ]

    house = read_zipped_csv(house_zip, house_cols, str_cols={"FOLIO_INT", "upm"} | set(q_cols))
    adult = read_zipped_csv(adult_zip, adult_cols, str_cols={"FOLIO_INT", "upm"})
    assert not house["FOLIO_INT"].duplicated().any()
    assert not adult["FOLIO_INT"].duplicated().any()

    d = house.merge(adult, on="FOLIO_INT", how="left", suffixes=("_house", "_adult"))
    n_house, n_adult = len(d), len(adult)

    # Normalized adult weights (PACS_Omar.R lines 107-121): mean 1 within entidad x est_sel_adult
    key_ent = d["entidad"].astype("Int64").astype(str)
    key_est = d["est_sel_adult"].astype("Int64").astype(str)
    grp_key = key_ent + "_" + key_est
    grp_cnt = grp_key.map(grp_key.value_counts())
    grp_wsum = d.groupby(grp_key)["ponde_f_adult"].transform("sum")
    d["w_adult_norm"] = d["ponde_f_adult"] * (grp_cnt / grp_wsum)

    # Symptom coding matching PACS_Omar.R lines 256-271
    mat = d[q_cols].fillna("").to_numpy(dtype=str)
    letters = list("ABCDEFGHIJKLMNOPQRST")

    def has_letter(ch: str, upto: int | None = None) -> np.ndarray:
        k = (letters.index(ch) + 1) if upto is None else upto
        return (mat[:, :k] == ch).any(axis=1).astype(int)

    sym_b = has_letter("B")  # fatigue (slots 1..2)
    sym_s = has_letter("S")  # thinking / concentration difficulty (slots 1..19)
    sym_smell = np.maximum(has_letter("R"), (mat[:, :18] == "Q").any(axis=1).astype(int))
    sym_rest = (
        8 * sym_smell
        + 4 * has_letter("A")
        + 3 * sym_s
        + 2 * has_letter("O")
        + 1 * sym_b
        + 1 * has_letter("K")
        + 1 * has_letter("P")
    )
    fc = sym_b * sym_s  # fatigue AND concentration difficulty
    y_care = (d["h1216"] == 1).fillna(False).to_numpy(dtype=int)
    proxy = np.maximum(y_care, fc)

    d["sym_rest"] = sym_rest
    d["fc"] = fc
    d["y"] = y_care
    d["proxy"] = proxy
    d["score_orig"] = sym_rest + 7 * proxy
    d["score_clean"] = sym_rest + 7 * fc
    d["score_drop"] = sym_rest
    d["orig"] = (d["score_orig"] >= 12).astype(int)
    d["clean"] = (d["score_clean"] >= 12).astype(int)
    d["drop"] = (d["score_drop"] >= 12).astype(int)
    d["sym_count"] = (mat != "").sum(axis=1)

    # Covariates matching PACS_Omar.R
    d["age"] = pd.cut(d["h0303"], [-np.inf, 29, 39, 49, 59, 69, np.inf])
    d["male"] = (d["h0302"] == 1).astype(float)
    d.loc[d["h0302"].isna(), "male"] = np.nan
    d["vac"] = (d["h1602"] == 1).astype(float)
    d.loc[d["h1602"].isna(), "vac"] = np.nan
    d["reinf"] = d["h1205"].isin([2, 3, 4, 8]).astype(float)
    d["diab"] = (d["a0301"] == 1).astype(float)
    d.loc[d["a0301"].isna(), "diab"] = np.nan
    d["htn"] = (d["a0401"] == 1).astype(float)
    d.loc[d["a0401"].isna(), "htn"] = np.nan
    ces_cols = [f"a021{i}" for i in range(1, 8)]
    ces = d[ces_cols].sum(axis=1, min_count=7) - 7.0
    d["dep"] = (ces >= np.where(d["h0303"] <= 60, 9.0, 5.0)).astype(float)
    d.loc[ces.isna() | d["h0303"].isna(), "dep"] = np.nan
    d["rural"] = (d["estrato"] == 1).astype(float)
    d.loc[d["estrato"].isna(), "rural"] = np.nan
    d["urban"] = (d["estrato"] >= 2).astype(float)
    d.loc[d["estrato"].isna(), "urban"] = np.nan
    d["edu"] = pd.cut(d["h0317a"], [-1, 2, 3, 8, 12])
    d["om"] = (
        d["h1207b"].isin([2022, 9999])
        | d["h1207b"].isna()
        | ((d["h1207b"] == 2021) & (d["h1207a"] == 12))
    ).astype(float)
    d["yr"] = pd.Categorical(
        np.where(d["h1207b"].isin([2020, 2021, 2022]), d["h1207b"].fillna(0).astype(int), 0),
        categories=[0, 2020, 2021, 2022],
    )

    # =========================================================================
    # SECTION 1: Adult Survey Cohort & Proxy / Classification Decomposition
    # =========================================================================
    ad = d[(d["h0303"] >= 20) & d["ponde_f_house"].notna()].copy()
    n_adults = len(ad)
    ad_dx = ad["h1205"].isin([1, 2, 3, 4, 8]).to_numpy()
    ad_dur = ad["h1215"].isin([3, 4, 5]).to_numpy()
    ad_known = ad["h1216"].isin([1, 2]).to_numpy()
    w_h = ad["ponde_f_house"].to_numpy(dtype=float)
    st_h = ad["est_sel_house"].to_numpy()
    cl_h = ad["upm_house"].to_numpy()

    proxy_ad = ad["proxy"].to_numpy(dtype=int)
    care_ad = ad["y"].to_numpy(dtype=int)
    fc_ad = ad["fc"].to_numpy(dtype=int)
    orig_ad = ad["orig"].to_numpy(dtype=int)
    clean_ad = ad["clean"].to_numpy(dtype=int)
    drop_ad = ad["drop"].to_numpy(dtype=int)
    lost_care = orig_ad - clean_ad
    lost_seven = orig_ad - drop_ad

    only_care = int(((care_ad == 1) & (fc_ad == 0)).sum())
    only_fc = int(((care_ad == 0) & (fc_ad == 1)).sum())
    both_cf = int(((care_ad == 1) & (fc_ad == 1)).sum())
    n_proxy = int(proxy_ad.sum())
    proxy_care_wt = svy_domain_proportion(care_ad.astype(float), ad_dx & (proxy_ad == 1), w_h, st_h, cl_h)
    lost_pos_wt = svy_domain_proportion(lost_care.astype(float), ad_dx & (orig_ad == 1), w_h, st_h, cl_h)
    lost_pos_care_wt = svy_domain_proportion(lost_care.astype(float), ad_dx & (orig_ad == 1) & (care_ad == 1), w_h, st_h, cl_h)
    lost_seven_wt = svy_domain_proportion(lost_seven.astype(float), ad_dx & (orig_ad == 1), w_h, st_h, cl_h)

    print("=" * 78)
    print("ENSANUT 2022 PASC/PEM SCORE AUDIT (Bello-Chavolla et al. 2024; PMC10847769)")
    print("=" * 78)
    print(f"Household records: {n_house:,} | Adult records: {n_adult:,}")
    print(f"Adults (age >= 20, valid household weight): {n_adults:,}")
    print(f"Reported professional COVID-19 diagnosis:   {int(ad_dx.sum()):,}")
    print(f"Longer or ongoing symptoms (h1215 in 3-5):  {int((ad_dx & ad_dur).sum()):,}")
    print(f"Known self-care answer (h1216 in 1-2):      {int((ad_dx & ad_known).sum()):,}")

    print("\n1. PROXY COMPOSITION & SCORE CLASSIFICATION SHIFT (n = 24,434 adults)")
    print("-" * 78)
    print(
        f"  7-pt proxy positives: {n_proxy} total "
        f"({only_care} self-care Q12.16 alone, {only_fc} fatigue+fog alone, {both_cf} both; "
        f"{100*proxy_care_wt[0]:.1f}% weighted via Q12.16)"
    )
    print(
        f"  Score >= 12 positives: {int(orig_ad.sum())} published -> {int(clean_ad.sum())} without Q12.16 entry "
        f"(-{int(lost_care.sum())}/{int(orig_ad.sum())}, weighted {100*lost_pos_wt[0]:.1f}% "
        f"[{100*lost_pos_wt[2]:.1f}%, {100*lost_pos_wt[3]:.1f}%])"
    )
    n_pos_care = int(((orig_ad == 1) & (care_ad == 1)).sum())
    print(
        f"  Disabled + score >= 12: {int(lost_care.sum())}/{n_pos_care} qualified ONLY via Q12.16 "
        f"(weighted {100*lost_pos_care_wt[0]:.1f}% [{100*lost_pos_care_wt[2]:.1f}%, {100*lost_pos_care_wt[3]:.1f}%])"
    )
    print(
        f"  Without entire 7-pt proxy: -{int(lost_seven.sum())}/{int(orig_ad.sum())} "
        f"(weighted {100*lost_seven_wt[0]:.1f}% [{100*lost_seven_wt[2]:.1f}%, {100*lost_seven_wt[3]:.1f}%])"
    )

    for label, dom in [
        ("All adults (n = 24,434)", np.ones(n_adults, dtype=bool)),
        ("Diagnosed COVID-19 (n = 5,211)", ad_dx),
        ("Longer/ongoing symptoms (n = 1,050)", ad_dx & ad_dur),
    ]:
        p_orig = svy_domain_proportion(orig_ad.astype(float), dom, w_h, st_h, cl_h)[0]
        p_clean = svy_domain_proportion(clean_ad.astype(float), dom, w_h, st_h, cl_h)[0]
        p_drop = svy_domain_proportion(drop_ad.astype(float), dom, w_h, st_h, cl_h)[0]
        print(
            f"  Weighted score >= 12 [{label}]: "
            f"orig {100*p_orig:.2f}% | without Q12.16 {100*p_clean:.2f}% | without 7-pt proxy {100*p_drop:.2f}%"
        )

    # =========================================================================
    # SECTION 2: Exact Published Disability Model Reconstruction (n = 574)
    # =========================================================================
    elig = (d["h0303"] >= 20) & d["ponde_f_house"].notna() & (~d["h1205"].isin([98, 99]))
    pasc_dur = d["h1215"].isin([3, 4, 5])
    covars_pub = ["om", "age", "male", "vac", "reinf", "diab", "htn", "dep", "rural", "edu"]
    req_cols = ["y", "orig", "clean", "drop", "w_adult_norm"] + covars_pub
    sel = elig & pasc_dur & d[req_cols].notna().all(axis=1)
    x = d[sel].copy().reset_index(drop=True)

    orig0 = x["clean"].to_numpy(dtype=int)
    orig1 = (x["sym_rest"].to_numpy(dtype=int) + 7 >= 12).astype(int)
    zone = orig1 - orig0
    yx = x["y"].to_numpy(dtype=int)
    wx = x["w_adult_norm"].to_numpy(dtype=float)

    n_always_hi = int((orig0 == 1).sum())
    e_always_hi = int(((orig0 == 1) & (yx == 1)).sum())
    n_always_lo = int(((orig0 == 0) & (zone == 0)).sum())
    e_always_lo = int(((orig0 == 0) & (zone == 0) & (yx == 1)).sum())
    n_dep = int((zone == 1).sum())
    e_dep = int(((zone == 1) & (yx == 1)).sum())
    n_orig_hi = int((x["orig"] == 1).sum())
    e_orig_hi = int(((x["orig"] == 1) & (yx == 1)).sum())

    print(f"\n2. PUBLISHED DISABILITY REGRESSION RECONSTRUCTION (n = {len(x)}, events = {int(yx.sum())})")
    print("-" * 78)
    print("  Threshold dependence on self-care outcome (h1216) within n = 574:")
    print(f"    Always >= 12 (independent of Q12.16):     {n_always_hi:3d} respondents ({e_always_hi:2d} with incapacity)")
    print(f"    Always <  12 (independent of Q12.16):     {n_always_lo:3d} respondents ({e_always_lo:2d} with incapacity)")
    print(f"    >= 12 IFF incapacity reported (circular): {n_dep:3d} respondents ({e_dep:2d} with incapacity)")
    print(
        f"    -> {e_dep}/{e_orig_hi} disabled+score-positive respondents crossed >= 12 ONLY via Q12.16 "
        f"(score-positive group: {n_orig_hi} -> {n_always_hi})"
    )

    print("\n  (a) Weighted Log-Binomial GLM (exact R default 25-iter IRLS & constrained KKT MLE):")
    for pred, label in [
        ("orig", "Published score (orig)"),
        ("clean", "Without Q12.16 entry (clean)"),
        ("drop", "Without entire 7-pt proxy (drop)"),
    ]:
        X, names = build_design_matrix(x, covars_pub, extra=pred)
        irls = fit_log_binomial_irls(X, yx, wx, maxit=25, eps=1e-8)
        b_p = float(irls["beta"][-1])
        se_p = float(irls["se"][-1])
        rr_p = float(np.exp(b_p))
        lo_p = float(np.exp(b_p - Z975 * se_p))
        hi_p = float(np.exp(b_p + Z975 * se_p))
        con = fit_log_binomial_constrained(X, yx, wx)
        print(
            f"    {label:33s}: "
            f"IRLS RR = {rr_p:.2f} [{lo_p:.2f}, {hi_p:.2f}] "
            f"(conv={irls['converged']}, iter={irls['iter']}, max_p={irls['maxfit']:.4f}) | "
            f"Constrained MLE RR = {con['rr']:.3f} (active={con['saturated']}, kkt={con['kkt']:.1e})"
        )

    # (b) Modified Poisson with PSU-clustered sandwich SEs (exact match to robust.R)
    clusters_x = (
        x["entidad"].astype("Int64").astype(str)
        + "_"
        + x["est_sel_adult"].astype("Int64").astype(str)
        + "_"
        + x["upm_adult"].astype(str)
    )
    n_psus_x = int(clusters_x.nunique())
    wx_norm = wx / float(np.mean(wx))
    infl_psu: dict[str, pd.Series] = {}
    eff_pois: dict[str, float] = {}
    print(f"\n  (b) Modified Poisson (log link, normalized adult weights, {n_psus_x} PSU clusters):")
    for pred, label in [
        ("orig", "Published score (orig)"),
        ("clean", "Without Q12.16 entry (clean)"),
        ("drop", "Without entire 7-pt proxy (drop)"),
    ]:
        X, names = build_design_matrix(x, covars_pub, extra=pred)
        beta, mu = fit_poisson_log(X, yx, wx_norm)
        bread = np.linalg.inv((X.T * (mu * wx_norm)) @ X)
        idx_p = names.index(pred)
        h_obs = (yx - mu) * wx_norm * (X @ bread[:, idx_p])
        h_psu = pd.Series(h_obs).groupby(clusters_x).sum()
        infl_psu[pred] = h_psu
        eff_pois[pred] = float(beta[idx_p])
        se = float(np.sqrt(np.sum(h_psu.to_numpy() ** 2)))
        rr = float(np.exp(eff_pois[pred]))
        lo = float(np.exp(eff_pois[pred] - Z975 * se))
        hi = float(np.exp(eff_pois[pred] + Z975 * se))
        print(f"    {label:33s}: RR = {rr:.2f} [{lo:.2f}, {hi:.2f}] (exact {rr:.3f} [{lo:.3f}, {hi:.3f}])")

    diff_b = eff_pois["orig"] - eff_pois["clean"]
    diff_se = float(np.sqrt(np.sum((infl_psu["orig"] - infl_psu["clean"]).to_numpy() ** 2)))
    print(
        f"    Paired ratio (orig / clean)      : "
        f"{np.exp(diff_b):.2f} [{np.exp(diff_b - Z975 * diff_se):.2f}, {np.exp(diff_b + Z975 * diff_se):.2f}] "
        f"(exact {np.exp(diff_b):.3f} [{np.exp(diff_b - Z975 * diff_se):.3f}, {np.exp(diff_b + Z975 * diff_se):.3f}])"
    )

    # =========================================================================
    # SECTION 3: Broader Samples (n = 2,890 & n = 1,050) & Threshold-Free AUC
    # =========================================================================
    print("\n3. BROADER SAMPLES (MODIFIED POISSON, HOUSEHOLD SURVEY DESIGN) & THRESHOLD-FREE AUC")
    print("-" * 78)
    covars_small = ["reinf", "male", "age", "urban", "yr"]
    for panel_name, mask_dom in [
        ("Known self-care answer (n = 2,890)", ad_dx & ad_known),
        ("Longer or ongoing symptoms (n = 1,050)", ad_dx & ad_known & ad_dur),
    ]:
        sub_mask = mask_dom & ad[covars_small + ["y", "orig", "clean"]].notna().all(axis=1).to_numpy()
        sub = ad[sub_mask].copy().reset_index(drop=True)
        ys = sub["y"].to_numpy(dtype=float)
        ws = sub["ponde_f_house"].to_numpy(dtype=float)
        U_mat = np.zeros((n_adults, 2), dtype=float)
        betas_s = np.zeros(2, dtype=float)
        for j, pred in enumerate(["orig", "clean"]):
            Xs, names_s = build_design_matrix(sub, covars_small, extra=pred)
            beta_s, mu_s = fit_poisson_log(Xs, ys, ws)
            bread_s = np.linalg.inv((Xs.T * (mu_s * ws)) @ Xs)
            idx_p = names_s.index(pred)
            U_mat[sub_mask, j] = (ys - mu_s) * ws * (Xs @ bread_s[:, idx_p])
            betas_s[j] = float(beta_s[idx_p])

        U_all = np.column_stack([U_mat, U_mat[:, 0] - U_mat[:, 1]])
        b_all = np.array([betas_s[0], betas_s[1], betas_s[0] - betas_s[1]])
        cov_s = svy_stratified_var(U_all, st_h, cl_h)
        se_s = np.sqrt(np.diag(cov_s))
        print(f"  {panel_name} (actual N = {int(sub_mask.sum())}):")
        for idx_k, lbl in [(0, "Published score (orig)"), (1, "Without Q12.16 (clean)"), (2, "Paired ratio orig/clean")]:
            rr = float(np.exp(b_all[idx_k]))
            lo = float(np.exp(b_all[idx_k] - Z975 * se_s[idx_k]))
            hi = float(np.exp(b_all[idx_k] + Z975 * se_s[idx_k]))
            print(f"    {lbl:28s}: RR = {rr:.2f} [{lo:.2f}, {hi:.2f}]")

        # Survey-weighted continuous-score AUC (rank concordance, ties = 0.5)
        auc_orig, u_orig = weighted_auc_influence(ad["score_orig"].to_numpy(dtype=float), care_ad.astype(float), w_h, mask_dom)
        auc_clean, u_clean = weighted_auc_influence(ad["score_clean"].to_numpy(dtype=float), care_ad.astype(float), w_h, mask_dom)
        auc_cnt, u_cnt = weighted_auc_influence(ad["sym_count"].to_numpy(dtype=float), care_ad.astype(float), w_h, mask_dom)
        u_auc = np.column_stack([u_orig, u_clean, u_cnt, u_orig - u_clean])
        se_auc = np.sqrt(np.diag(svy_stratified_var(u_auc, st_h, cl_h)))
        drop_pp = 100.0 * (auc_orig - auc_clean)
        drop_lo = 100.0 * ((auc_orig - auc_clean) - Z975 * se_auc[3])
        drop_hi = 100.0 * ((auc_orig - auc_clean) + Z975 * se_auc[3])
        print(
            f"    Continuous-score AUC        : orig {auc_orig:.3f} -> clean {auc_clean:.3f} "
            f"(drop {drop_pp:.1f} pp [{drop_lo:.1f}, {drop_hi:.1f}]; equal symptom count {auc_cnt:.3f})"
        )


if __name__ == "__main__":
    main()

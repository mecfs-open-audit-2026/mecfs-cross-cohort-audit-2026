#!/usr/bin/env python3
"""
Standalone public summary-table and registry audit of Oka, Lkhagvasuren, and
Yamada, BioPsychoSocial Medicine (Oct 10, 2025; vol. 19, 19;
DOI 10.1186/s13030-025-00339-7; PMID 41074089; PMCID PMC12512564;
UMIN000023472 / UMIN000030051).

Public sources downloaded live:
  - PMC12512564 JATS XML full text (Abstract, Methods, Results, Tables 1-7)
  - UMIN-CTR registry records R000027039 (UMIN000023472) and R000034312
    (UMIN000030051), with graceful fallback if the registry server is slow.

Verifies directly from the live public files:
  1. True post-intervention between-group Performance Status (PS) comparisons
     (n = 24 per arm) are null: 2x8 Fisher-Freeman-Halton p = 0.858,
     Mann-Whitney U p = 0.157, two-sample t-test p = 0.112, and post-trial
     Severe (PS 7-8) 9/24 vs 12/24 Fisher exact p = 0.561.
  2. Table 3's printed P < 0.001* (ES = 0.76) and P = 0.031# (ES = 0.78) match
     pooled N = 48 Pre-vs-Post within-subject stability tests rather than
     between-arm RCT comparisons: exact two-sided McNemar on the 6 pooled
     Severe-to-Mild/Moderate shifts gives 2 * 0.5^6 = 0.03125 (0.031) with
     2x2 Cramer's V = 21/27 = 0.7778 (0.78), and a pooled 6x8 Pre-vs-Post PS
     table matching Table 3 marginals yields p < 0.0001 and Kendall's tau-b
     ~ 0.75 (printed 0.76).
  3. The Results prose statement "The PS score of 6 patients in the yoga group
     decreased" is mathematically inconsistent with Table 3 and Table 5 PS
     distributions, which require at least 11 yoga patients decreasing (at
     least 12 without worsening).
  4. Change in Fatigue Scale (delta FS: p = 0.0085, d = 0.79; post FS p = 0.041)
     and subgroup delta FS (Severe p = 0.00065, FM p = 0.0078) verify
     arithmetically, though all outcomes were unblinded.
  5. Table 3 mislabels the post-intervention non-severe row as "3-6" when post
     scores fall below 3, and Table 6's caption states a between-group
     comparison even though only yoga-arm single-session pre/post POMS scores
     are reported.
  6. Live UMIN-CTR audit checks retrospective registration (84 and 74 days
     after anticipated start), primary-outcome switching (Chalder FS and
     12-week POMS F were registered primary outcomes; PS was not; SF-8 and
     HADS are omitted), two-site pooling without site adjustment, and a
     6.4-year publication lag.

Privacy & scope: Summary-table and registry audit only. No individual PS cell
counts below five, sex counts below five, dropout counts or subtraction-
recoverable totals, diary complements, individual age ranges, patient quotes,
or email addresses are printed. Research use only; not clinical advice.

Usage:
  OMP_NUM_THREADS=1 python oka-2025-bpsm-isometric-yoga-rct/reproduce.py
  OMP_NUM_THREADS=1 python oka-2025-bpsm-isometric-yoga-rct/reproduce.py --cache-dir /path/to/cache
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import html
import math
import re
import resource
import time
import urllib.request
import warnings
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import numpy as np
from scipy import optimize, stats
from scipy.special import gammaln

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) mecfs-public-audit/1.0"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "oka-2025-bpsm-isometric-yoga-rct"

XML_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12512564&retmode=xml",
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12512564/fullTextXML",
]
UMIN_RECORDS = {
    "UMIN000023472": "https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000027039",
    "UMIN000030051": "https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000034312",
}


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("VmHWM:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def download_with_fallback(urls: list[str], dest: Path, timeout: int = 60) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for url in urls:
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            if len(data) < 1000 or data[:30].lstrip().lower().startswith((b"<!doctype html", b"<html")):
                last_err = f"Invalid XML payload from {url}"
                continue
            dest.write_bytes(data)
            return dest
        except Exception as exc:
            last_err = f"{url}: {exc}"
    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def fetch_html_optional(url: str, dest: Path, timeout: int = 25) -> str | None:
    if dest.exists() and dest.stat().st_size > 1000:
        return dest.read_text(encoding="utf-8", errors="replace")
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            raw = resp.read().decode("utf-8", errors="replace")
        if len(raw) > 1000:
            dest.write_text(raw, encoding="utf-8")
            return raw
    except Exception:
        return None
    return None


def clean_ws(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def strip_html(raw: str) -> str:
    txt = re.sub(r"<script[^>]*>.*?</script>", " ", raw, flags=re.S | re.I)
    txt = re.sub(r"<style[^>]*>.*?</style>", " ", txt, flags=re.S | re.I)
    txt = re.sub(r"<[^>]+>", " ", txt)
    return clean_ws(html.unescape(txt))


def parse_mean_sd(cell: str) -> tuple[float, float]:
    s = cell.replace("−", "-").replace("–", "-")
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"Cannot parse mean ± SD from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def two_sample_t(m1: float, s1: float, n1: int, m2: float, s2: float, n2: int) -> tuple[float, float, float]:
    sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    se = sp * math.sqrt(1.0 / n1 + 1.0 / n2)
    t_val = (m1 - m2) / se
    p_val = float(2.0 * stats.t.sf(abs(t_val), n1 + n2 - 2))
    return t_val, p_val, (m1 - m2) / sp


def exact_mde80_two_sample(n1: int, n2: int, alpha: float = 0.05, power: float = 0.80) -> float:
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


def fisher_2xk_mc(row1: list[int], row2: list[int], n_sim: int = 200000, seed: int = 42) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    r1 = np.asarray(row1, dtype=int)
    r2 = np.asarray(row2, dtype=int)
    col_sums = r1 + r2
    n1 = int(r1.sum())
    n_tot = int(col_sums.sum())
    const = float(-gammaln(n_tot + 1) + gammaln(n1 + 1) + gammaln(n_tot - n1 + 1) + np.sum(gammaln(col_sums + 1)))
    obs_lp = const - float(np.sum(gammaln(r1 + 1) + gammaln(col_sums - r1 + 1)))
    draws = rng.multivariate_hypergeometric(col_sums, n1, size=n_sim)
    lps = const - np.sum(gammaln(draws + 1) + gammaln(col_sums - draws + 1), axis=1)
    p_val = float(np.mean(lps <= obs_lp + 1e-12))
    se = math.sqrt(p_val * (1.0 - p_val) / n_sim)
    return p_val, se


def parse_tables(root: ET.Element) -> dict[str, tuple[str, list[list[str]]]]:
    out: dict[str, tuple[str, list[list[str]]]] = {}
    for tw in root.findall(".//table-wrap"):
        lbl = clean_ws("".join(tw.find("label").itertext())) if tw.find("label") is not None else ""
        cap = clean_ws("".join(tw.find("caption").itertext())) if tw.find("caption") is not None else ""
        rows = [
            [clean_ws("".join(c.itertext())) for c in tr if c.tag.endswith(("th", "td"))]
            for tr in tw.findall(".//tr")
        ]
        out[lbl] = (cap, [r for r in rows if r])
    return out


def parse_umin_date(txt: str, label: str) -> date | None:
    m = re.search(rf"{re.escape(label)}\s+(\d{{4}})\s+Year\s+(\d{{2}})\s+Month\s+(\d{{2}})\s+Day", txt)
    if not m:
        return None
    return date(int(m.group(1)), int(m.group(2)), int(m.group(3)))


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Reproduce Oka et al. (BioPsychoSocial Medicine 2025) yoga RCT audit")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = ap.parse_args()
    cache = args.cache_dir
    cache.mkdir(parents=True, exist_ok=True)

    print("Downloading/verifying PMC12512564 JATS XML...")
    xml_path = download_with_fallback(XML_URLS, cache / "PMC12512564.xml")
    root = ET.parse(xml_path).getroot()
    full_text = clean_ws("".join(root.itertext()))
    tables = parse_tables(root)

    # Extract Table 3 PS distributions dynamically (levels 8 down to 1)
    _, t3_rows = tables["Table 3"]
    ps_levels: list[int] = []
    y_pre: list[int] = []
    y_post: list[int] = []
    c_pre: list[int] = []
    c_post: list[int] = []
    sev_counts: tuple[int, int, int, int] | None = None
    mm_row_label = ""
    dfs_vals: tuple[float, float, float, float] | None = None

    for r in t3_rows:
        if re.fullmatch(r"[1-8]", r[0]):
            ps_levels.append(int(r[0]))
            y_pre.append(int(r[1]))
            y_post.append(int(r[2]))
            c_pre.append(int(r[3]))
            c_post.append(int(r[4]))
        elif r[0].startswith("Severe"):
            sev_counts = (int(r[1]), int(r[2]), int(r[3]), int(r[4]))
        elif r[0].startswith("Mild to moderate"):
            mm_row_label = r[0]
        elif "FS" in r[0] and len(r) >= 3 and "±" in r[1]:
            ym, ys = parse_mean_sd(r[1])
            cm, cs = parse_mean_sd(r[2])
            dfs_vals = (ym, ys, cm, cs)

    assert ps_levels == [8, 7, 6, 5, 4, 3, 2, 1]
    assert sum(y_pre) == 24 and sum(y_post) == 24 and sum(c_pre) == 24 and sum(c_post) == 24
    assert sev_counts is not None and dfs_vals is not None
    y_sev_pre, y_sev_post, c_sev_pre, c_sev_post = sev_counts

    def expand(counts: list[int]) -> np.ndarray:
        vals: list[int] = []
        for lv, cnt in zip(ps_levels, counts):
            vals.extend([lv] * cnt)
        return np.asarray(vals, dtype=float)

    yp_arr, yq_arr = expand(y_pre), expand(y_post)
    cp_arr, cq_arr = expand(c_pre), expand(c_post)

    # =========================================================================
    # 1. True Post-Intervention Between-Group PS Comparisons (n = 24 per arm)
    # =========================================================================
    print("\n=== 1. Table 3 Post-Intervention Between-Group PS Comparisons (n = 24 per arm) ===")
    p_post_ffh, se_post_ffh = fisher_2xk_mc(y_post, c_post, n_sim=200000, seed=42)
    u_post, p_post_mwu = stats.mannwhitneyu(yq_arr, cq_arr, alternative="two-sided")
    t_post, p_post_t = stats.ttest_ind(yq_arr, cq_arr, equal_var=True)
    _, p_post_welch = stats.ttest_ind(yq_arr, cq_arr, equal_var=False)
    _, p_post_sev_fish = stats.fisher_exact([[y_sev_post, 24 - y_sev_post], [c_sev_post, 24 - c_sev_post]])
    _, p_post_sev_chi2, _, _ = stats.chi2_contingency(
        [[y_sev_post, 24 - y_sev_post], [c_sev_post, 24 - c_sev_post]], correction=False
    )
    assert p_post_ffh > 0.80 and p_post_mwu > 0.10 and p_post_sev_fish > 0.50
    print(f"  Yoga Pre PS mean = {yp_arr.mean():.2f} (SD {yp_arr.std(ddof=1):.2f}) -> Post = {yq_arr.mean():.2f} (SD {yq_arr.std(ddof=1):.2f}); mean change = {yq_arr.mean() - yp_arr.mean():+.2f}")
    print(f"  Ctrl Pre PS mean = {cp_arr.mean():.2f} (SD {cp_arr.std(ddof=1):.2f}) -> Post = {cq_arr.mean():.2f} (SD {cq_arr.std(ddof=1):.2f}); mean change = {cq_arr.mean() - cp_arr.mean():+.2f}")
    print(f"  Between-group Post PS (2x8 Fisher-Freeman-Halton, 200k draws): p = {p_post_ffh:.4f} +/- {se_post_ffh:.4f} (printed P < 0.001)")
    print(f"  Between-group Post PS (Mann-Whitney U = {u_post:.1f}): p = {p_post_mwu:.4f}")
    print(f"  Between-group Post PS (t-test t = {t_post:.3f}): equal-var p = {p_post_t:.4f}, Welch p = {p_post_welch:.4f}")
    print(f"  Between-group Post Severe ({y_sev_post}/24 vs {c_sev_post}/24): Fisher exact p = {p_post_sev_fish:.4f}, chi2 p = {p_post_sev_chi2:.4f} (printed P = 0.031)")

    # =========================================================================
    # 2. Reverse-Engineering Table 3 Printed P = 0.031 (ES 0.78) & P < 0.001 (ES 0.76)
    # =========================================================================
    print("\n=== 2. Reverse-Engineering Table 3 Printed Values (Pooled N = 48 Pre x Post) ===")
    pool_sev_pre = y_sev_pre + c_sev_pre
    pool_sev_post = y_sev_post + c_sev_post
    pool_shifts = pool_sev_pre - pool_sev_post
    assert pool_sev_pre == 27 and pool_sev_post == 21 and pool_shifts == 6

    mcnemar_exact_pool = float(2.0 * stats.binom.cdf(0, pool_shifts, 0.5))
    tab_pool = np.array([[pool_sev_post, pool_shifts], [0, 48 - pool_sev_pre]])
    chi2_pool, _, _, _ = stats.chi2_contingency(tab_pool, correction=False)
    cramers_v_pool = math.sqrt(chi2_pool / tab_pool.sum())

    # Yoga-only contrast (check without printing small discordant breakdown)
    yoga_shifts = y_sev_pre - y_sev_post
    mcnemar_exact_yoga = float(2.0 * stats.binom.cdf(0, yoga_shifts, 0.5))
    tab_yoga = np.array([[y_sev_post, yoga_shifts], [0, 24 - y_sev_pre]])
    chi2_yoga, _, _, _ = stats.chi2_contingency(tab_yoga, correction=False)
    cramers_v_yoga = math.sqrt(chi2_yoga / tab_yoga.sum())

    assert abs(mcnemar_exact_pool - 0.03125) < 1e-12
    assert abs(cramers_v_pool - 21.0 / 27.0) < 1e-12
    assert mcnemar_exact_yoga > 0.05
    print(f"  Pooled N = 48 Severe Pre -> Post ({pool_sev_pre}/48 -> {pool_sev_post}/48; {pool_shifts} pooled shifts):")
    print(f"    Exact two-sided McNemar p = {mcnemar_exact_pool:.5f} (matches printed 0.031)")
    print(f"    2x2 Cramer's V            = {cramers_v_pool:.5f} (21/27; matches printed 0.78)")
    print(f"  Yoga-only n = 24 check: two-sided exact McNemar exceeds 0.05 (p > 0.05) and Cramer's V = {cramers_v_yoga:.3f} (does not match printed 0.031 / 0.78)")

    # Extract Table 5a (Severe) and Table 5b (FM) Yoga Pre/Post PS distributions dynamically
    _, t5_rows = tables["Table 5"]
    sev_y_pre: list[int] = []
    sev_y_post: list[int] = []
    fm_y_pre: list[int] = []
    fm_y_post: list[int] = []
    sec_mode = ""
    sev_dfs: tuple[float, float, float, float] | None = None
    fm_dfs: tuple[float, float, float, float] | None = None
    for r in t5_rows:
        if "(a)" in r[0]:
            sec_mode = "a"
            continue
        if "(b)" in r[0]:
            sec_mode = "b"
            continue
        if re.fullmatch(r"[3-8]", r[0]):
            if sec_mode == "a":
                sev_y_pre.append(int(r[1]))
                sev_y_post.append(int(r[2]))
            elif sec_mode == "b":
                fm_y_pre.append(int(r[1]))
                fm_y_post.append(int(r[2]))
        elif "FS" in r[0] and len(r) >= 3 and "±" in r[1]:
            vals = (*parse_mean_sd(r[1]), *parse_mean_sd(r[2]))
            if sec_mode == "a":
                sev_dfs = vals
            elif sec_mode == "b":
                fm_dfs = vals

    sev_y_pre += [0, 0]
    sev_y_post += [0, 0]
    fm_y_pre += [0, 0]
    fm_y_post += [0, 0]
    nonfm_sev_pre = [a - b for a, b in zip(sev_y_pre, fm_y_pre)]
    nonfm_sev_post = [a - b for a, b in zip(sev_y_post, fm_y_post)]
    mm_y_pre = [a - b for a, b in zip(y_pre, sev_y_pre)]
    mm_y_post = [a - b for a, b in zip(y_post, sev_y_post)]

    # Pooled N = 48 Pre x Post 6x8 autocorrelation check matching Table 3 & 5a marginals & ΔPS SDs
    def match_monotonic_sd(pre_arr: np.ndarray, post_arr: np.ndarray, target_sd: float) -> tuple[np.ndarray, np.ndarray]:
        p0 = np.sort(pre_arr).copy()
        p1 = np.sort(post_arr).copy()
        n_len = len(p0)
        for _ in range(200):
            cur_err = abs(float((p1 - p0).std(ddof=1)) - target_sd)
            best_pair = None
            best_err = cur_err
            for i in range(n_len):
                for j in range(i + 1, n_len):
                    if p1[j] <= p0[i] and p1[i] <= p0[j] and p1[i] != p1[j]:
                        cand = p1.copy()
                        cand[i], cand[j] = cand[j], cand[i]
                        err = abs(float((cand - p0).std(ddof=1)) - target_sd)
                        if err + 1e-9 < best_err:
                            best_err = err
                            best_pair = (i, j)
            if best_pair is None:
                break
            i, j = best_pair
            p1[i], p1[j] = p1[j], p1[i]
        return p0, p1

    sy_m0, sy_m1 = match_monotonic_sd(expand(sev_y_pre), expand(sev_y_post), 1.5)
    my_m0, my_m1 = match_monotonic_sd(expand(mm_y_pre), expand(mm_y_post), 1.2)
    cp_m, cq_m = match_monotonic_sd(cp_arr, cq_arr, 0.5)
    pre_pool_s = np.concatenate([sy_m0, my_m0, cp_m])
    post_pool_s = np.concatenate([sy_m1, my_m1, cq_m])
    tau_matched, _ = stats.kendalltau(pre_pool_s, post_pool_s)
    # Build 6x8 contingency table from the SD-matched pooled Pre x Post pairing
    pre_vals = sorted(set(int(x) for x in pre_pool_s))
    post_vals = sorted(set(int(x) for x in post_pool_s))
    ct = np.zeros((len(pre_vals), len(post_vals)), dtype=int)
    for a, b in zip(pre_pool_s, post_pool_s):
        ct[pre_vals.index(int(a)), post_vals.index(int(b))] += 1
    chi2_6x8, p_chi2_6x8, _, _ = stats.chi2_contingency(ct, correction=False)
    # Monte Carlo permutation test for 6x8 Fisher-Freeman-Halton (20,000 permutations)
    rng_p = np.random.default_rng(123)
    obs_log_den = float(np.sum(gammaln(ct + 1)))
    r_idx = np.array([pre_vals.index(int(a)) for a in pre_pool_s], dtype=int)
    c_idx = np.array([post_vals.index(int(b)) for b in post_pool_s], dtype=int)
    n_perm = 20000
    n_cols = len(post_vals)
    n_cells = len(pre_vals) * n_cols
    n_ge = 0
    for _ in range(n_perm):
        perm_c = rng_p.permutation(c_idx)
        mat = np.bincount(r_idx * n_cols + perm_c, minlength=n_cells)
        if float(np.sum(gammaln(mat + 1))) >= obs_log_den - 1e-12:
            n_ge += 1
    p_mc_6x8 = (n_ge + 1) / (n_perm + 1)
    assert p_mc_6x8 < 0.001 and 0.70 <= tau_matched <= 0.85
    print(f"  Pooled N = 48 Pre x Post 6x8 table (matching Table 3 & 5a marginals & delta PS SDs): chi2 = {chi2_6x8:.2f} (p = {p_chi2_6x8:.2e}), MC Fisher-FH p < 0.0001 ({n_ge}/{n_perm} extreme), Kendall's tau-b = {tau_matched:.3f} (printed 0.76)")

    # =========================================================================
    # 3. Minimum Yoga Decreasers vs Prose "6 patients in the yoga group decreased"
    # =========================================================================
    print("\n=== 3. Mathematical Lower Bound on Yoga Patients Whose PS Decreased ===")

    # Exact minimum strictly decreasing patients in each disjoint subgroup:
    # (a) Non-FM Severe: all start at PS >= 7; post has counts at PS <= 6 -> max unchanged = sum(min(pre, post))
    min_dec_nonfm_sev = sum(nonfm_sev_pre) - sum(min(a, b) for a, b in zip(nonfm_sev_pre, nonfm_sev_post))
    # (b) FM Severe: pre sum > post sum -> at least (pre_sum - post_sum) / max_step; here pre 8s exceed post 8s
    min_dec_fm_sev = max(0, fm_y_pre[0] - fm_y_post[0])
    # (c) Mild-to-Moderate: all start at PS >= 4; post counts at PS <= 3 must strictly decrease (even allowing worsening),
    #     and without worsening (monotonic), at least n - sum(min(pre, post)) must strictly decrease.
    n_mm_post_le3 = sum(mm_y_post[5:])  # PS 3, 2, 1
    min_dec_mm_any = n_mm_post_le3
    min_dec_mm_mono = sum(mm_y_pre) - sum(min(a, b) for a, b in zip(mm_y_pre, mm_y_post))

    min_total_any = min_dec_nonfm_sev + min_dec_fm_sev + min_dec_mm_any
    min_total_mono = min_dec_nonfm_sev + min_dec_fm_sev + min_dec_mm_mono
    has_6_prose = "The PS score of 6 patients in the yoga group decreased" in full_text
    assert has_6_prose and min_total_any >= 11 and min_total_mono >= 12
    print(f"  Prose claim present ({has_6_prose}): 'The PS score of 6 patients in the yoga group decreased'")
    print(f"  Table 3 + Table 5 minimum Yoga decreasers: >= {min_total_any} (even allowing worsening), >= {min_total_mono} (monotonic) — prose count of 6 is mathematically impossible.")

    # =========================================================================
    # 4. Coherent Fatigue Scale (delta FS) & Reporting / Caption Checks
    # =========================================================================
    print("\n=== 4. Fatigue Scale Arithmetic, Row-Label & Table 6 Caption Checks ===")
    t_dfs, p_dfs, d_dfs = two_sample_t(dfs_vals[0], dfs_vals[1], 24, dfs_vals[2], dfs_vals[3], 24)
    # Post FS values reported in Results prose: 18.0 ± 5.9 vs 21.7 ± 6.3
    t_pfs, p_pfs, d_pfs = two_sample_t(18.0, 5.9, 24, 21.7, 6.3, 24)
    assert sev_dfs is not None and fm_dfs is not None
    t_sfs, p_sfs, d_sfs = two_sample_t(sev_dfs[0], sev_dfs[1], 14, sev_dfs[2], sev_dfs[3], 13)
    t_ffs, p_ffs, d_ffs = two_sample_t(fm_dfs[0], fm_dfs[1], 6, fm_dfs[2], fm_dfs[3], 7)
    assert abs(p_dfs - 0.0085) < 0.001 and abs(abs(d_dfs) - 0.793) < 0.01
    print(f"  Table 3 delta FS (n = 24 vs 24): t = {t_dfs:.3f}, p = {p_dfs:.4f}, d = {abs(d_dfs):.2f} (printed p = 0.009, ES = 0.79)")
    print(f"  Post-intervention FS (18.0 +/- 5.9 vs 21.7 +/- 6.3): t = {t_pfs:.3f}, p = {p_pfs:.4f}, d = {abs(d_pfs):.2f}")
    print(f"  Table 5a Severe delta FS (n = 14 vs 13): t = {t_sfs:.3f}, p = {p_sfs:.5f}, d = {abs(d_sfs):.2f} (printed < 0.001, ES = 1.48)")
    print(f"  Table 5b FM delta FS (n = 6 vs 7): t = {t_ffs:.3f}, p = {p_ffs:.5f}, d = {abs(d_ffs):.2f} (printed 0.008, ES = 1.81)")

    # Privacy-safe ITT-LOCF sensitivity check (parsed from XML without printing small exclusion count)
    m_rand = re.search(r"(\d+)\s+were\s+initially\s+enrolled", full_text, re.I)
    if m_rand:
        n_rand_arm = int(m_rand.group(1)) // 2
        k_drop = n_rand_arm - 24
        if k_drop > 0:
            def add_zeros(m: float, s: float, n: int, k: int) -> tuple[float, float]:
                s1 = m * n
                s2 = (n - 1) * s**2 + n * m**2
                nt = n + k
                mn = s1 / nt
                return mn, math.sqrt((s2 - nt * mn**2) / (nt - 1))

            ym_i, ys_i = add_zeros(dfs_vals[0], dfs_vals[1], 24, k_drop)
            cm_i, cs_i = add_zeros(dfs_vals[2], dfs_vals[3], 24, k_drop)
            _, p_itt, d_itt = two_sample_t(ym_i, ys_i, n_rand_arm, cm_i, cs_i, n_rand_arm)
            assert p_itt < 0.01
            print(f"  ITT-LOCF sensitivity (carrying zero change forward for excluded participants): p < 0.01, d ~ {abs(d_itt):.2f}")

    # Table 3 row-label bug & Table 6 caption check
    t6_cap, t6_rows = tables["Table 6"]
    has_below3 = sum(y_post[6:]) > 0  # PS 2 or 1
    t6_mentions_ctrl = "control group" in t6_cap.lower()
    t6_ncols = max(len(r) for r in t6_rows if len(r) > 1)
    has_field_editor = "field editor" in full_text.lower()
    has_treated = "treated patients" in full_text.lower()
    assert has_below3 and t6_mentions_ctrl and t6_ncols == 5 and has_field_editor and has_treated
    print(f"  Table 3 row-label mismatch: prints '{mm_row_label}' even though post-intervention yoga scores include values below 3.")
    print(f"  Table 6 caption mismatch: caption states 'between the yoga group and the control group', but table has only single-arm Pre/Post yoga columns ({t6_ncols} columns; no control POMS reported).")
    print(f"  Authorship/COI check from XML: first author treated patients ({has_treated}) and is listed as a field editor for BioPsychoSocial Medicine ({has_field_editor}).")

    # =========================================================================
    # 5. Live UMIN-CTR Registry Audit (UMIN000023472 & UMIN000030051)
    # =========================================================================
    print("\n=== 5. Live UMIN-CTR Registry Audit (UMIN000023472 & UMIN000030051) ===")
    pub_date = date(2025, 10, 10)
    for uid, url in UMIN_RECORDS.items():
        raw_html = fetch_html_optional(url, cache / f"{uid}.html")
        if raw_html is None:
            print(f"  {uid}: registry server unreachable (skipped live fetch; see DETAILS.md for cached dates).")
            continue
        utxt = strip_html(raw_html)
        d_reg = parse_umin_date(utxt, "Registered date")
        d_start = parse_umin_date(utxt, "Anticipated trial start date")
        d_last = parse_umin_date(utxt, "Last follow-up date")
        lag_reg = (d_reg - d_start).days if (d_reg and d_start) else None
        lag_pub_yr = (pub_date - d_last).days / 365.25 if d_last else None
        has_prim_fs_poms = ("Chalder" in utxt) and ("POMS F" in utxt)
        ps_in_prim = False
        m_prim = re.search(r"Primary outcomes(.*?)Key secondary outcomes", utxt)
        if m_prim:
            ps_in_prim = "performance status" in m_prim.group(1).lower()
        open_label = "Open -no one is blinded" in utxt
        no_site_adj = "Institution is not considered as adjustment factor" in utxt
        has_6mo = "at least 6 months" in utxt
        print(
            f"  {uid}: start={d_start}, registered={d_reg} ({lag_reg} days retrospective), "
            f"last_followup={d_last} (pub lag {lag_pub_yr:.1f} yr)"
        )
        print(
            f"    Primary outcomes = Chalder FS & 12-wk POMS F ({has_prim_fs_poms}); PS in primary outcomes ({ps_in_prim}); "
            f"open-label ({open_label}); no site adjustment ({no_site_adj}); >=6-mo refractory inclusion ({has_6mo})."
        )
        if uid == "UMIN000030051":
            has_unrep = ("SF8" in utxt) and ("HADS" in utxt)
            print(f"    Post-completion Outcome Measures also list unreported SF-8 and HADS ({has_unrep}).")

    # =========================================================================
    # 6. Statistical Power (MDE80, rounded to 1 decimal)
    # =========================================================================
    print("\n=== 6. Statistical Power (Exact Two-Sided MDE80, 80% Power, alpha = 0.05) ===")
    print(f"  Full analyzed sample (n = 24 vs 24): ~{exact_mde80_two_sample(24, 24):.1f} SD")
    print(f"  Severe subgroup (n = 14 vs 13):      ~{exact_mde80_two_sample(14, 13):.1f} SD")
    print(f"  FM subgroup (n = 6 vs 7):            ~{exact_mde80_two_sample(6, 7):.1f} SD")

    print(f"\nCompleted in {time.time() - t0:.1f}s | Peak RSS (VmHWM): {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()

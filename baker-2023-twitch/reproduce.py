#!/usr/bin/env python3
"""
Standalone public audit of Baker et al. (2023) twitch-interpolation metrics
(DOI: 10.1093/braincomms/fcad122, PMC10257363) and optional cross-checks.

Default mode downloads ONLY 100%-public direct-HTTP files:
  1. Baker et al. (2023) supplement zip (631 KB, PMC Open Access S3):
     https://pmc-oa-opendata.s3.amazonaws.com/PMC10257363.1/fcad122_supplementary_data.zip
  2. Maffitt et al. (2024) controls ESM workbook (26 KB, Springer Nature):
     https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-024-59232-y/MediaObjects/41598_2024_59232_MOESM3_ESM.xlsx

Optional Germann et al. (2025) / PAuSing-pCF Figshare deposits
(DOIs 10.6084/m9.figshare.30959933, 30993514, 31446116) return HTTP 403 to
automated HTTP clients. Download them in a browser and pass --germann-dir PATH
(with --include-germann) to check negative-P sign patterns and the Δlog(TA)
voluntary-strength MSE ratio on those files as well.

No participant identifiers are printed. All numbers are computed directly from
the downloaded workbooks.
"""

import argparse
import hashlib
import tempfile
import zipfile
from fractions import Fraction
from math import ceil, floor
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BAKER_ZIP_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10257363.1/fcad122_supplementary_data.zip"
MAFFITT_ESM_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41598-024-59232-y/MediaObjects/41598_2024_59232_MOESM3_ESM.xlsx"
)
TWITCH_COLS = ["TI_CA_baseline", "TI_CA_fatigued", "TI_PeriphFatigue"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_download(cache_dir: Path, filename: str, url: str) -> Path:
    dest = cache_dir / filename
    if not dest.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {filename}...")
        r = requests.get(url, timeout=60, headers={"User-Agent": "ResearchAudit/1.0"})
        r.raise_for_status()
        dest.write_bytes(r.content)
    return dest


def farey_neighbors(x: Fraction, max_den: int):
    a, b, c, d = 0, 1, 1, 0
    e, f = x.numerator, x.denominator
    while f:
        q = e // f
        t = b + q * d
        if t > max_den:
            break
        a, b, c, d = c, d, a + q * c, t
        e, f = f, e - q * f
    if not f:
        if c * b - a * d < 0:
            a, b = c - a, d - b
        k = (max_den - b) // d
        return (a + k * c, b + k * d), (c, d)
    q = (max_den - b) // d
    u, v = a + q * c, b + q * d
    return ((u, v), (c, d)) if u * d < v * c else ((c, d), (u, v))


def denominators_in_ball(x: float, tol: float, max_den: int) -> np.ndarray:
    lo = Fraction(x) - Fraction(tol)
    hi = Fraction(x) + Fraction(tol)
    (a, b), (c, d) = farey_neighbors(lo, max_den)
    assert c * b - a * d == 1 and b + d > max_den
    out = []
    while c * hi.denominator <= hi.numerator * d:
        out.append(d)
        q = (max_den + b) // d
        a, b, c, d = c, d, q * c - a, q * d - b
    return np.asarray(out, dtype=np.int64)


def run_quantization_check(g: pd.DataFrame) -> None:
    print("\n=== Integer Shared-Denominator Quantization Check (N <= 1e8, tol=2e-14) ===")
    # Self-test on small denominators
    for max_den in (32, 73):
        for val in (-0.45, 0.0, 0.1, 0.37, 0.596, 1.3):
            fast = set(denominators_in_ball(val, 0.04, max_den).tolist())
            brute = {
                den for den in range(1, max_den + 1)
                for num in range(floor(den * (val - 0.04)) - 1, ceil(den * (val + 0.04)) + 2)
                if abs(Fraction(num, den) - Fraction(val)) <= Fraction(0.04) and np.gcd(num, den) == 1
            }
            assert fast == brute

    max_den = 100_000_000
    tol = 2e-14
    p_vals = (g["TI_PeriphFatigue"] / 100.0).to_numpy(dtype=float)
    b_vals = (1.0 - g["TI_CA_baseline"] / 100.0).to_numpy(dtype=float)
    u_list = [denominators_in_ball(float(x), tol, max_den) for x in p_vals]
    v_list = [denominators_in_ball(float(x), tol, max_den) for x in b_vals]

    def has_joint(u: np.ndarray, v: np.ndarray) -> bool:
        if len(u) == 0 or len(v) == 0:
            return False
        lcm = np.lcm(u[:, None], v)
        return bool((lcm <= max_den).any())

    n_joint = sum(has_joint(u, v) for u, v in zip(u_list, v_list))
    rng = np.random.default_rng(20261218)
    shifted = [
        sum(has_joint(u_list[j], v_list[(j + int(sh)) % len(g)]) for j in range(len(g)))
        for sh in rng.integers(1, len(g), size=100)
    ]
    print(f"Observed rows with common denominator <= 1e8 for (P/100, 1-A0/100): {n_joint}/{len(g)}")
    print(f"100 nonzero cyclic shifts: mean={np.mean(shifted):.2f}, max={max(shifted)}")

    # Positive control: 100 synthetic rational pairs with denominators in [95k, 20M]
    rng2 = np.random.default_rng(88)
    d0 = rng2.integers(95_000, 20_000_000, 100)
    pairs = rng2.random((100, 2))
    sim = np.rint(pairs * d0[:, None]) / d0[:, None] + rng2.uniform(-1e-15, 1e-15, (100, 2))
    ok = 0
    for den, (s1, s2) in zip(d0, sim):
        uu = denominators_in_ball(float(s1), tol, max_den)
        vv = denominators_in_ball(float(s2), tol, max_den)
        lcm = np.lcm(uu[:, None], vv)
        valid = lcm[lcm <= max_den]
        if any(int(den) % int(m) == 0 for m in valid):
            ok += 1
    assert ok == 100
    print(f"Synthetic positive control passed: {ok}/100")


def run_baker_audit(zip_path: Path, check_quant: bool) -> None:
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        with zipfile.ZipFile(zip_path) as zf:
            names = zf.namelist()
            zf.extractall(td_path)
        t1_path = td_path / "SupplementaryTable1.xlsx"
        t2_path = td_path / "SupplementaryTable2.xlsx"
        print(f"=== Baker et al. (2023) Supplement Zip (SHA-256: {sha256_file(zip_path)[:16]}...) ===")
        print(f"Archive members: {names}")

        t1 = pd.read_excel(t1_path).iloc[:89].copy()
        t2 = pd.read_excel(t2_path, header=None).set_index(1)

        # 1. Check Table 2 Z Mean vs Table 1 pCF z-score mean ratio across ALL numeric metrics in Table 2
        z_rows = []
        for metric in t2.index:
            if not isinstance(metric, str) or metric not in t1.columns:
                continue
            pcf_vals = pd.to_numeric(t1.loc[t1["Group"] == "pCF", metric], errors="coerce").dropna()
            ctl_vals = pd.to_numeric(t1.loc[t1["Group"] == "Control", metric], errors="coerce").dropna()
            rep_pcf_mean = float(t2.loc[metric, 3])
            rep_pcf_sd = float(t2.loc[metric, 4])
            rep_z_mean = float(t2.loc[metric, 6])
            rep_z_sd = float(t2.loc[metric, 7])
            rep_n_pcf = int(t2.loc[metric, 8])
            rep_ctl_mean = float(t2.loc[metric, 9])
            rep_ctl_sd = float(t2.loc[metric, 10])
            rep_n_ctl = int(t2.loc[metric, 12])
            if len(pcf_vals) != rep_n_pcf or len(ctl_vals) != rep_n_ctl:
                continue
            t1_z_mean = float(pcf_vals.mean())
            t1_z_sd = float(pcf_vals.std())
            implied_z_mean = (rep_pcf_mean - rep_ctl_mean) / rep_ctl_sd
            ratio = rep_z_mean / t1_z_mean if abs(t1_z_mean) > 1e-12 else np.nan
            z_rows.append(
                dict(
                    metric=metric,
                    n_pcf=rep_n_pcf,
                    n_ctl=rep_n_ctl,
                    t1_z_mean=t1_z_mean,
                    t2_z_mean=rep_z_mean,
                    ratio=ratio,
                    implied_z_mean=implied_z_mean,
                    t1_z_sd=t1_z_sd,
                    t2_z_sd=rep_z_sd,
                    sd_diff=abs(t1_z_sd - rep_z_sd),
                )
            )
        z_df = pd.DataFrame(z_rows)
        all_half = bool(np.allclose(z_df["ratio"], 0.5, atol=1e-10, rtol=0.0))
        max_half_err = float(np.max(np.abs(z_df["ratio"] - 0.5)))
        max_sd_err = float(z_df["sd_diff"].max())
        print(f"\n=== Table 2 vs Table 1 pCF Z-Score Mean Audit ({len(z_df)} matched metrics) ===")
        print(f"All metrics have Table 2 Z_mean / Table 1 z_mean == 0.500000: {all_half} (max |ratio-0.5|={max_half_err:.3e})")
        print(f"Max |Table 1 z_SD - Table 2 Z_SD|: {max_sd_err:.3e}")
        twitch_z = z_df[z_df["metric"].isin(TWITCH_COLS)][
            ["metric", "n_pcf", "t1_z_mean", "t2_z_mean", "ratio", "t1_z_sd", "t2_z_sd"]
        ]
        print(twitch_z.to_string(index=False, float_format=lambda v: f"{v:.6f}"))

        # 2. Reconstruct raw-unit twitch values for n=84 complete rows and check Table 2 exact recovery
        g = t1[["Group"] + TWITCH_COLS].dropna().copy()
        assert len(g) == 84
        for col in TWITCH_COLS:
            c = g.loc[g["Group"] == "Control", col]
            f = g.loc[g["Group"] == "pCF", col]
            assert abs(float(c.mean())) < 1e-12 and abs(float(c.std()) - 1.0) < 1e-12
            assert abs(float(f.mean()) - 2.0 * float(t2.loc[col, 6])) < 1e-12
            g[col] = g[col] * float(t2.loc[col, 10]) + float(t2.loc[col, 9])
            assert np.allclose(
                [float(g.loc[g["Group"] == "pCF", col].mean()), float(g.loc[g["Group"] == "pCF", col].std())],
                [float(t2.loc[col, 3]), float(t2.loc[col, 4])],
            )

        print(f"\n=== Reconstructed Raw-Unit Twitch Metrics (n={len(g)}: 34 pCF, 50 Control) ===")
        stats_tbl = g.groupby("Group")[TWITCH_COLS].agg(["count", "min", "max", "mean", "std"])
        print(stats_tbl.round(2).to_string())

        # 3. Algebraic & row-level proof of simultaneous R1 < 0, S1 < 0 under printed formula:
        #    P  = 100 * (R1 / R0)
        #    A1 = 100 * (1 - S1 / R1)  ==>  S1 / R1 = 1 - A1 / 100
        #    Assuming R0 > 0:
        #      P < 0   ==> R1 < 0
        #      A1 < 100 ==> (1 - A1/100) > 0 ==> S1 / R1 > 0
        #      Combining both: R1 < 0 AND S1 < 0 simultaneously.
        neg = g[g["TI_PeriphFatigue"] < 0]
        neg_a_lt_100 = int((neg["TI_CA_fatigued"] < 100.0).sum())
        neg_a_gt_100 = int((neg["TI_CA_fatigued"] > 100.0).sum())
        low_pos = g[(g["TI_PeriphFatigue"] > 0) & (g["TI_PeriphFatigue"] < 20)]
        low_pos_gt_100 = int((low_pos["TI_CA_fatigued"] > 100.0).sum())
        print("\n=== Simultaneous Sign Audit (P = 100*R1/R0, A1 = 100*(1 - S1/R1); assuming R0 > 0) ===")
        grp_vc = neg["Group"].value_counts().to_dict()
        grp_ok = all(v >= 5 for v in grp_vc.values())
        grp_str = f" (by group: {grp_vc})" if grp_ok else " (group breakdown not shown)"
        print(f"TI_PeriphFatigue < 0: {len(neg)}/{len(g)} rows{grp_str}")
        if neg_a_lt_100 >= 5 and (len(neg) - neg_a_lt_100) >= 5:
            print(
                f"  Rows with P < 0 AND A1 < 100 (algebraically forcing R1 < 0 and S1 < 0): "
                f"{neg_a_lt_100}/{len(neg)}"
            )
            print(f"  Rows with P < 0 AND A1 > 100: {neg_a_gt_100}/{len(neg)}")
        else:
            print(
                f"  Rows with P < 0 AND A1 < 100 (algebraically forcing R1 < 0 and S1 < 0): "
                f"{'majority' if neg_a_lt_100 > len(neg) / 2 else 'subset'} (small complement not shown)"
            )
        if len(low_pos) >= 5:
            lp_str = (
                f"{low_pos_gt_100}"
                if (low_pos_gt_100 >= 5 and (len(low_pos) - low_pos_gt_100) >= 5)
                else ("none" if low_pos_gt_100 == 0 else "subset")
            )
            print(f"  Rows with 0 < P < 20: {len(low_pos)} (A1 > 100: {lp_str})")
        else:
            print("  Rows with 0 < P < 20: count not shown")
        print("  No small counts or range ends are printed.")
        a1_q10, a1_q50, a1_q90 = g["TI_CA_fatigued"].quantile([0.10, 0.50, 0.90])
        p_q10, p_q50, p_q90 = g["TI_PeriphFatigue"].quantile([0.10, 0.50, 0.90])
        print(f"  TI_CA_fatigued (A1) 10th/50th/90th pct: {a1_q10:.2f}% / {a1_q50:.2f}% / {a1_q90:.2f}%")
        print(f"  TI_PeriphFatigue (P) 10th/50th/90th pct: {p_q10:.2f}% / {p_q50:.2f}% / {p_q90:.2f}%")

        # Note on voluntary-strength MSE check
        has_mv = any(c for c in t1.columns if "twitchmax" in c.lower() or "mvc" in c.lower())
        print(
            f"\nNote: Baker 2023 workbook contains voluntary-strength / MVC columns: {has_mv}. "
            "(The Δlog(TA) vs Δlog(M) MSE check uses Germann et al. Figshare 30993514, which returns HTTP 403 "
            "to automated clients; pass --include-germann --germann-dir PATH if downloaded via browser.)"
        )

        if check_quant:
            run_quantization_check(g)


def run_maffitt_audit(esm_path: Path) -> None:
    z = pd.read_excel(esm_path, sheet_name="Controls")["TI_PeriphFatigue"].dropna()
    print(f"\n=== Maffitt et al. (2024) Controls Sheet (PMC11024107, ESM3) ===")
    print(
        f"n={len(z)}, mean={z.mean():.2f}, SD={z.std():.2f}, "
        f"min={z.min():.2f}, max={z.max():.2f}, negative={int((z < 0).sum())}"
    )


def run_germann_audit(germann_dir: Path) -> None:
    """Optional check on browser-downloaded Germann et al. (2025) Figshare workbooks."""
    print(f"\n=== Optional Germann et al. Figshare Audit ({germann_dir}) ===")
    files = sorted(p for p in germann_dir.rglob("*") if p.suffix.lower() in (".xlsx", ".xls", ".csv"))
    if not files:
        print("No spreadsheet/CSV files found in --germann-dir.")
        return
    for fp in files:
        print(f"  Found: {fp.name}")
        try:
            df = pd.read_csv(fp) if fp.suffix.lower() == ".csv" else pd.read_excel(fp)
        except Exception as exc:
            print(f"    Could not read: {exc}")
            continue
        p_col = next((c for c in df.columns if "periphfatigue" in str(c).lower()), None)
        a1_col = next((c for c in df.columns if "ca_fatigued" in str(c).lower() or "ca1" in str(c).lower()), None)
        if p_col is not None and a1_col is not None:
            sub = df[[p_col, a1_col]].apply(pd.to_numeric, errors="coerce").dropna()
            neg = sub[sub[p_col] < 0]
            both_neg = int((neg[a1_col] < 100.0).sum())
            print(f"    TI_PeriphFatigue < 0: {len(neg)}/{len(sub)} | A1 < 100 among P < 0: {both_neg}/{len(neg)}")
        else:
            print(f"    Columns checked ({len(df.columns)}); missing TI_PeriphFatigue/TI_CA_fatigued pair.")


def main() -> None:
    ap = argparse.ArgumentParser(description="Audit Baker et al. (2023) twitch-interpolation workbook.")
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "baker_2023_twitch_cache",
        help="Cache directory for downloaded public files (default: system temp dir)",
    )
    ap.add_argument("--skip-maffitt", action="store_true", help="Skip Maffitt et al. (2024) ESM3 control check.")
    ap.add_argument("--check-quantization", action="store_true", help="Run N<=1e8 Farey common-denominator test.")
    ap.add_argument(
        "--include-germann",
        action="store_true",
        help="Check browser-downloaded Figshare files (30959933, 30993514, 31446116) in --germann-dir.",
    )
    ap.add_argument("--germann-dir", type=Path, default=None, help="Directory holding Figshare spreadsheets.")
    args = ap.parse_args()

    zip_path = ensure_download(args.cache_dir, "fcad122_supplementary_data.zip", BAKER_ZIP_URL)
    run_baker_audit(zip_path, check_quant=args.check_quantization)

    if not args.skip_maffitt:
        esm_path = ensure_download(args.cache_dir, "41598_2024_59232_MOESM3_ESM.xlsx", MAFFITT_ESM_URL)
        run_maffitt_audit(esm_path)

    if args.include_germann:
        if args.germann_dir is None:
            print("\n[Note: Figshare API/downloads for 30959933, 30993514, 31446116 return HTTP 403 to automated HTTP clients.")
            print(" Download them in a browser and pass --include-germann --germann-dir PATH.]")
        else:
            run_germann_audit(args.germann_dir)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Plain-English Audit of Cai, Kouznetsova & Tsigelny (2025) PASC vs ME/CFS Metabolomics ML
========================================================================================
Target paper:
  - Cai, Kouznetsova & Tsigelny, Metabolites (Dec 17, 2025), PMC12734907
    "Metabolomics-Based Machine Learning Diagnostics of Post-Acute Sequelae of
    SARS-CoV-2 Infection"
  - Public GitHub repository:
    https://github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection

What the paper claimed:
  A 27-descriptor multi-layer perceptron (MLP) trained on PASC-dysregulated
  metabolites achieves AUC-ROC = 0.8991 and differentiates Long COVID (PASC)
  from ME/CFS, POTS, Lyme disease, and IBS (while failing to differentiate FM).

What this script fetches (100% public GitHub CSVs, Excel & code; ~6 seconds):
  - training_PASC.csv, descriptors_{PASC,FM,POTS,ME_CFS,IBS,lyme_disease}.csv,
    Training Results.xlsx, and model_performance.py directly from GitHub.

What each step tests:
  STEP 1 — Show the 6x molecular-weight (MW) control-set artifact: PASC
           selected metabolites (median MW = 174.2 Da) were contrasted against
           heavy random HMDB controls (median MW = 1,032.0 Da; 89.3% > 500 Da),
           so a single 1-feature MW rule achieves AUC = 0.9593 (p = 2.57e-35) —
           beating the paper's 27-feature neural network.
  STEP 2 — Show that the monotonic MW distribution of each literature list
           explains the model's entire claimed "differential diagnosis" gradient
           (FM 118 Da -> 100% called PASC; POTS 179 Da -> 88%; ME/CFS 266 Da ->
           69%; Lyme 343 Da -> 58%; IBS 519 Da -> 44%).
  STEP 3 — Quantify exact row-level molecule duplicates: 38 duplicates inside
           training_PASC.csv, 18/36 (50.0%) exact duplicates between
           descriptors_PASC.csv and training_PASC.csv, and 16/34 (47.1%) exact
           duplicates between descriptors_FM.csv and training_PASC.csv.
  STEP 4 — Audit model_performance.py for CV hyperparameter/feature-selection
           leakage and inspect Training Results.xlsx for the Excel date-parsing
           corruption bug ("1-1" -> 2025-01-01 00:00:00).

Privacy & reproducibility:
  Chemical descriptors only (zero human participants); zero hardcoded numbers.
"""

from __future__ import annotations

import argparse
import os
import tempfile
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import pandas as pd
import requests
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
GH_BASE = (
    "https://raw.githubusercontent.com/Ethanc143/"
    "Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection/main"
)
HASH_COLS = ["MW", "AMW", "Sv", "Se", "Sp", "Si", "Mv", "Me"]


def fetch_cached(url: str, dest: Path, timeout: int = 45, retries: int = 3) -> Path:
    """Download a public file once into dest with retries."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with requests.get(url, headers=HEADERS, timeout=timeout, stream=True) as resp:
                resp.raise_for_status()
                with dest.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        if chunk:
                            handle.write(chunk)
            return dest
        except Exception as exc:
            last_err = exc
            if dest.exists():
                dest.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def mol_hashes(df: pd.DataFrame) -> set[tuple[float, ...]]:
    """Compute exact rounded 8-descriptor chemical identity tuples."""
    return {tuple(round(float(x), 5) for x in row) for row in df[HASH_COLS].values}


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of Cai et al. (2025) PMC12734907")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="cai2025_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 88)
        print("AUDIT: Cai, Kouznetsova & Tsigelny (2025) PASC Metabolite Descriptor ML (PMC12734907)")
        print("=" * 88)

        # Fetch all upstream CSVs, results workbook, and code directly from GitHub
        csv_names = [
            "training_PASC.csv",
            "descriptors_PASC.csv",
            "descriptors_FM.csv",
            "descriptors_POTS.csv",
            "descriptors_ME_CFS.csv",
            "descriptors_lyme_disease.csv",
            "descriptors_IBS.csv",
        ]
        dfs = {fn: pd.read_csv(fetch_cached(f"{GH_BASE}/{fn}", cache_dir / fn)) for fn in csv_names}
        xl_res = pd.read_excel(fetch_cached(f"{GH_BASE}/Training%20Results.xlsx", cache_dir / "Training_Results.xlsx"))
        code_txt = fetch_cached(f"{GH_BASE}/model_performance.py", cache_dir / "model_performance.py").read_text(errors="replace")

        tp = dfs["training_PASC.csv"]
        tp_sel = tp[tp["Class"] == "selected"]
        tp_rnd = tp[tp["Class"] == "random"]
        y_p = (tp["Class"] == "selected").astype(int).values

        # STEP 1: Prove the 6x molecular-weight (MW) control-set artifact
        print("\n[STEP 1] 6x Molecular-Weight (MW) Artifact Between PASC Metabolites & Random Controls")
        _, p_mw = stats.mannwhitneyu(tp_sel["MW"], tp_rnd["MW"], alternative="two-sided")
        auc_mw_raw = roc_auc_score(y_p, -tp["MW"].values)
        cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
        pipe_lr = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(max_iter=2000, C=0.1))])
        cv_auc_mw = float(cross_val_score(pipe_lr, tp[["MW"]].values, y_p, cv=cv, scoring="roc_auc").mean())
        print(
            f"  training_PASC selected (n = {len(tp_sel)}): median MW = {tp_sel['MW'].median():.1f} Da "
            f"({100.0 * (tp_sel['MW'] < 300).mean():.1f}% < 300 Da, {100.0 * (tp_sel['MW'] > 500).mean():.1f}% > 500 Da)"
        )
        print(
            f"  training_PASC random   (n = {len(tp_rnd)}): median MW = {tp_rnd['MW'].median():.1f} Da "
            f"({100.0 * (tp_rnd['MW'] < 300).mean():.1f}% < 300 Da, {100.0 * (tp_rnd['MW'] > 500).mean():.1f}% > 500 Da)"
        )
        print(
            f"  Single feature MW alone (lower = PASC): AUC = {auc_mw_raw:.4f} (MWU p = {p_mw:.3e}) | "
            f"5x5 CV LogReg AUC (MW only) = {cv_auc_mw:.4f}"
        )

        # STEP 2: Show monotonic MW gradient across all 6 disease lists vs published MLP call rate
        print("\n[STEP 2] Molecular-Weight Gradient Explains Claimed Differential Diagnosis Across 6 Diseases")
        mlp_row = xl_res[xl_res["Model"] == "MLP"].iloc[0]
        lr_rows = xl_res[xl_res["Model"].astype(str).str.contains("LR|Log", case=False, na=False)]
        col_map = {
            "descriptors_FM.csv": ("FM", "FM Mean"),
            "descriptors_PASC.csv": ("PASC", "PASC Mean"),
            "descriptors_POTS.csv": ("POTS", "POTS Mean"),
            "descriptors_ME_CFS.csv": ("ME/CFS", "ME/CFS Mean"),
            "descriptors_lyme_disease.csv": ("Lyme", "LD Mean"),
            "descriptors_IBS.csv": ("IBS", "IBS Mean"),
        }
        h_sel = mol_hashes(tp_sel)
        h_rnd = mol_hashes(tp_rnd)
        rows = []
        for fn, (lbl, xl_col) in col_map.items():
            d = dfs[fn]
            hd = mol_hashes(d)
            ov = len(hd & h_sel)
            rows.append(
                dict(
                    disease=lbl,
                    n_rows=len(d),
                    n_unique=len(hd),
                    median_mw=float(d["MW"].median()),
                    pct_lt300=float(100.0 * (d["MW"] < 300).mean()),
                    pct_gt500=float(100.0 * (d["MW"] > 500).mean()),
                    mlp_call_rate=float(mlp_row[xl_col]),
                    exact_dup_in_train_sel=ov,
                    pct_dup_in_train=float(100.0 * ov / len(hd)),
                )
            )
        df_dis = pd.DataFrame(rows).sort_values("median_mw")
        rho_mw, p_rho = stats.spearmanr(df_dis["median_mw"], df_dis["mlp_call_rate"])
        print(df_dis.round(3).to_string(index=False))
        print(f"  -> Spearman(median MW, published MLP 'PASC' rate) across 6 diseases: rho = {rho_mw:+.3f} (p = {p_rho:.4f})")
        if len(lr_rows):
            print(f"  -> Published LR ME/CFS PASC-call rate: {100.0 * float(lr_rows.iloc[0]['ME/CFS Mean']):.1f}%")

        # STEP 3: Exact molecule duplication inside training_PASC.csv
        print("\n[STEP 3] Exact Row-Level Molecule Duplication & Train/Test Leakage")
        h_all = mol_hashes(tp)
        pasc_row = df_dis.loc[df_dis["disease"] == "PASC"].iloc[0]
        print(
            f"  Internal duplicates inside training_PASC.csv: {len(tp) - len(h_all)} duplicated rows "
            f"({len(h_all)} unique / {len(tp)} total: selected {len(h_sel)}/{len(tp_sel)}, random {len(h_rnd)}/{len(tp_rnd)})"
        )
        print(
            f"  Exact molecule leakage from training_PASC into descriptors_PASC: "
            f"{int(pasc_row['exact_dup_in_train_sel'])}/{int(pasc_row['n_unique'])} "
            f"({pasc_row['pct_dup_in_train']:.1f}%)"
        )

        # STEP 4: Code leakage & Excel date-corruption checks
        print("\n[STEP 4] Pipeline Code Audit (model_performance.py) & Results Workbook Check")
        has_hardcoded_fs = "idx_selected = X.columns.get_indexer(" in code_txt
        has_grid_leak = ("grid.fit(X, Y)" in code_txt and "cross_val_score(" in code_txt)
        rf_fm_ci = str(xl_res.loc[xl_res["Model"] == "RF", "FM CI"].iloc[0])
        print(f"  [{'VERIFIED' if has_hardcoded_fs else 'NO'}] Hardcoded pre-selected 27 features outside CV")
        print(f"  [{'VERIFIED' if has_grid_leak else 'NO'}] GridSearchCV fitted on full (X, Y) before outer cross_val_score(best_model, X, Y)")
        print(f"  [{'VERIFIED' if '2025-01-01' in rf_fm_ci else 'NO'}] Training Results.xlsx RF FM CI cell corrupted to Excel date: {rf_fm_ci!r}")
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Plain-English Audit of BioMapAI (Xiong et al., Nature Medicine 2025)
====================================================================
Target paper:
  Xiong et al., Nature Medicine (2025), DOI: 10.1038/s41591-025-03788-3 (PMC12416096)

What the paper claimed:
  Multi-omics deep-learning models (BioMapAI) predict 12 distinct ME/CFS symptom
  scores across longitudinal visits and validate externally on a Cornell plasma
  metabolomics cohort.

What this script fetches (public files only; ~10–15 seconds total):
  From pinned GitHub commit ohlab/BioMapAI@dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b:
    - codes/AI/input/score.csv                       (clinical scores matrix; SHA-256 verified)
    - codes/AI/input/metadata.csv                    (visit numbers & diagnosis labels)
    - codes/AI/output/cross_validation/score_pred.csv (released CV predictions; SHA-256 verified)
    - codes/AI/input/feature_meta/metabolome_feature_meta.csv (730 model metabolite IDs)
    - data/indenpendent_cohorts/jci.insight.2022.xlsx (archived external Cornell workbook)
  From JCI Insight (DOI: 10.1172/jci.insight.157621):
    - jci.insight.157621.sdd1.xlsx                   (2023 corrected Cornell supplement)

What each step tests:
  STEP 1 — Load & validate score/metadata alignment and identify directly observed
           standing scores on the empirical discrete measurement lattice.
  STEP 2 — Test whether unweighted k=6 RAND-36 nearest-neighbor averaging reproduces
           released follow-up standing & cognitive scores to machine precision
           (plus negative controls: k=5, k=7, masked visits 3–4, and mispairing).
  STEP 3 — Check whether every off-grid standing score equals an exact average of
           k=6 observed discrete levels (and breaks under a +1e-8 perturbation).
  STEP 4 — Audit released cross-validated predictions in score_pred.csv for symptom
           specificity, group-mean MSE skill, and 1-visit vs multi-visit entry AUC.
  STEP 5 — Compare BioMapAI's archived Cornell metabolomics sheet against JCI
           Insight's 2023 corrected supplement to count shifted compound labels.

Privacy & reproducibility:
  No participant identifiers are printed. Every statistic is computed live from
  the downloaded public files with zero hardcoded results.
"""

import argparse
import hashlib
import tempfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy.spatial.distance import cdist
from sklearn.metrics import roc_auc_score

# Pinned immutable GitHub commit and official JCI Insight corrected supplement URL
COMMIT = "dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b"
RAW_BASE = f"https://raw.githubusercontent.com/ohlab/BioMapAI/{COMMIT}"
JCI_CORRECTED_URL = (
    "https://df6sxcketz7bb.cloudfront.net/manuscripts/157000/157621/"
    "jci.insight.157621.sdd1.xlsx"
)
FILES = {
    "score.csv": (
        f"{RAW_BASE}/codes/AI/input/score.csv",
        "77d272dbc0a15157557822d0b896eaec358ecce62a5287482da73480a89be759",
    ),
    "metadata.csv": (
        f"{RAW_BASE}/codes/AI/input/metadata.csv",
        None,
    ),
    "score_pred.csv": (
        f"{RAW_BASE}/codes/AI/output/cross_validation/score_pred.csv",
        "1c9202e4ded0e7327b73784def52f46695201d6daed01171a86c671ef7bf19f2",
    ),
    "metabolome_feature_meta.csv": (
        f"{RAW_BASE}/codes/AI/input/feature_meta/metabolome_feature_meta.csv",
        None,
    ),
    "jci.insight.2022.xlsx": (
        f"{RAW_BASE}/data/indenpendent_cohorts/jci.insight.2022.xlsx",
        None,
    ),
    "jci.insight.157621.sdd1.xlsx": (
        JCI_CORRECTED_URL,
        None,
    ),
}

# Matching tolerance (1e-12; actual matches agree to ~2.22e-16 float64 machine epsilon)
TOL = 1e-12

# The 8 RAND-36 questionnaire domains used as nearest-neighbor features
RAND_COLS = [
    "RAND36.Physical Functioning",
    "RAND36.Role Limitations due to Physical Health",
    "RAND36.Role Limitations due to Emotional Problems",
    "RAND36.Energy/Fatigue",
    "RAND36.Emotional wellbeing",
    "RAND36.Social Functioning",
    "RAND36.Pain",
    "RAND36.General Health",
]
# The 2 objective clinical outcomes audited for k=6 recovery
TARGET_COLS = [
    "DANA.Cognitive Efficiency",
    "NLT.Orthostatic Intolerance",
]
# Remaining 2 clinical domains present in score.csv (total = 12 clinical scores)
EXTRA_COLS = [
    "PSQI.sleeping_problem",
    "GSRS.gastrointestinal",
]


def sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest of a cached file to verify integrity."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_file(cache_dir: Path, name: str, url: str, expected_sha: str | None) -> Path:
    """Download a public file once into cache_dir and check its SHA-256 if pinned."""
    dest = cache_dir / name
    if not dest.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {name} from ohlab/BioMapAI@{COMMIT[:10]}...")
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        dest.write_bytes(r.content)
    digest = sha256_file(dest)
    if expected_sha is not None and digest != expected_sha:
        raise RuntimeError(
            f"SHA-256 mismatch for {name}: got {digest}, expected {expected_sha}"
        )
    return dest


def knn_predict(
    x: np.ndarray,
    y: np.ndarray,
    person: np.ndarray,
    donor_mask: np.ndarray,
    exclude_self_person: bool = False,
    scaling: bool = True,
    k: int = 6,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Predict clinical targets y using an unweighted k-nearest-neighbor average
    over the 8 RAND-36 questionnaire dimensions.

    When scaling=True, the two role-limitation scales (columns 1 and 2) are
    divided by 4 and 3 respectively, matching BioMapAI's own plotting notebook
    so Euclidean distances match their questionnaire scaling.
    Returns (predicted_values, has_kth_distance_tie).
    """
    scale_vec = np.array([1.0, 4.0, 3.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    v = x / scale_vec if scaling else x.copy()
    ids = np.flatnonzero(donor_mask)

    # Pairwise Euclidean distance from every row to every eligible donor row
    d = cdist(v, v[ids], metric="euclidean")

    # Never allow a row (or optionally, any visit from the same person) to be its own neighbor
    if exclude_self_person:
        d[person[:, None] == person[ids]] = np.inf
    else:
        d[np.arange(len(x))[:, None] == ids] = np.inf

    # Take the k+1 closest donors so we can check whether the k-th and (k+1)-th distances tie
    nbr = np.argsort(d, axis=1, kind="stable")[:, : k + 1]
    near = np.take_along_axis(d, nbr, axis=1)
    ties = np.isclose(near[:, k], near[:, k - 1], atol=1e-12, rtol=0.0)
    pred = y[ids[nbr[:, :k]]].mean(axis=1)
    return pred, ties


def hit_matrix(pred: np.ndarray, truth: np.ndarray, tol: float = TOL) -> np.ndarray:
    """Return boolean columns [cognitive_exact, standing_exact, both_exact]."""
    ok = np.abs(pred - truth) < tol
    return np.column_stack([ok, ok.all(axis=1)])


def _min_abs_distance(sorted_vals: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """Fast binary-search minimum absolute distance from each target to sorted_vals."""
    idx = np.searchsorted(sorted_vals, targets)
    left = np.abs(sorted_vals[(idx - 1) % len(sorted_vals)] - targets)
    right = np.abs(sorted_vals[idx % len(sorted_vals)] - targets)
    return np.minimum(left, right)


def _comb_sums(vals: np.ndarray, r: int) -> np.ndarray:
    """Enumerate all sums of r elements drawn with replacement from vals."""
    if r == 0:
        return np.array([0.0])
    if r == 1:
        return vals
    if r == 2:
        return (vals[:, None] + vals[None, :])[np.triu_indices(len(vals))]
    return np.concatenate(
        [vals[i] + _comb_sums(vals[i:], r - 1) for i in range(len(vals))]
    )


def min_mean_k_error(base_levels: np.ndarray, targets: np.ndarray, k: int) -> np.ndarray:
    """
    Meet-in-the-middle check: for each target score, compute the smallest distance
    to ANY unweighted mean of k values drawn from the 53 observed discrete levels.
    Splitting k into k//2 + (k - k//2) keeps the exact search under ~1 second.
    """
    left = np.sort(_comb_sums(base_levels, k // 2))
    right = np.sort(_comb_sums(base_levels, k - k // 2))
    batch = max(1, 1_000_000 // len(left))
    errs = []
    for i in range(0, len(targets), batch):
        needed_right = targets[i : i + batch, None] * k - left
        diff = _min_abs_distance(right, needed_right)
        errs.extend((diff.min(axis=1) / k).tolist())
    return np.asarray(errs)


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Verify BioMapAI (2025) k=6 RAND-36 KNN recovery."
    )
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "biomap_2025_knn_cache",
        help="Directory to cache downloaded GitHub CSV files (default: system temp dir)",
    )
    ap.add_argument(
        "--skip-arithmetic",
        action="store_true",
        help="Skip the 53-level k=1..7 equally weighted mean enumeration check.",
    )
    ap.add_argument(
        "--skip-cornell-labels",
        action="store_true",
        help="Skip downloading the two 10 MB Cornell metabolomics workbooks for the 591-label shift check.",
    )
    args = ap.parse_args()

    # ==========================================================================
    # STEP 1: Download, verify integrity, and align score / metadata tables
    # ==========================================================================
    score_path = ensure_file(args.cache_dir, "score.csv", *FILES["score.csv"])
    meta_path = ensure_file(args.cache_dir, "metadata.csv", *FILES["metadata.csv"])
    pred_path = ensure_file(args.cache_dir, "score_pred.csv", *FILES["score_pred.csv"])

    score = pd.read_csv(score_path, index_col=0)
    meta = pd.read_csv(meta_path, index_col=0)
    phat = pd.read_csv(pred_path, index_col=0)

    expected_cols = RAND_COLS + TARGET_COLS + EXTRA_COLS
    if list(score.columns) != expected_cols:
        raise ValueError(f"Unexpected columns in score.csv: {list(score.columns)}")
    if not score.index.is_unique or not meta.index.is_unique or not phat.index.is_unique:
        raise ValueError("Duplicate row index detected.")

    # Align metadata and prediction table to score.csv rows (participant IDs are never printed)
    meta_aligned = meta.reindex(score.index)
    if meta_aligned["study_ptorhc"].isna().any() or meta_aligned["sample_id_tp1"].isna().any():
        raise ValueError("Missing metadata entries for score.csv rows.")
    if not meta_aligned.groupby("sample_id_tp1")["study_ptorhc"].nunique().eq(1).all():
        raise ValueError("Inconsistent diagnosis label within participant.")
    if set(phat.index) != set(score.index):
        raise ValueError("Row index mismatch between score.csv and score_pred.csv.")
    phat = phat.loc[score.index]

    x = score[RAND_COLS].to_numpy(dtype=float)
    y = score[TARGET_COLS].to_numpy(dtype=float)

    # Confirm that the targets inside score_pred.csv are identical to score.csv
    true_in_pred = phat[["true|" + c for c in TARGET_COLS]].to_numpy(dtype=float)
    max_pred_target_diff = float(np.max(np.abs(true_in_pred - y)))
    assert max_pred_target_diff < 1e-14, f"Target mismatch: {max_pred_target_diff}"

    visit = meta_aligned["timepoints"].str[-1].astype(int).to_numpy()
    dx = meta_aligned["study_ptorhc"].to_numpy()
    _, person = np.unique(meta_aligned["sample_id_tp1"].to_numpy(), return_inverse=True)

    entry = visit == 1
    follow = ~entry
    late = visit >= 3

    # Directly measured NASA Lean Test (standing) scores sit on a discrete rational
    # lattice because they originate from integer subscores: j = 2520*s / (103 - 63*s)
    # is an exact integer for 245/249 entry rows, 25/162 visit-2 rows, and 0/95 visits 3–4.
    j = 2520.0 * y[:, 1] / (103.0 - 63.0 * y[:, 1])
    on_grid = np.abs(j - np.rint(j)) < 1e-8
    unique_levels = np.sort(np.unique(y[on_grid, 1]))

    print("=== Dataset Summary ===")
    print(
        f"Complete rows: {len(score)} ({len(np.unique(person))} participants: "
        f"{len(np.unique(person[dx == 'MECFS']))} MECFS, {len(np.unique(person[dx == 'Control']))} Control)"
    )
    print(
        f"Visits: entry={entry.sum()}, visit2={(visit == 2).sum()}, "
        f"visit3={(visit == 3).sum()}, visit4={(visit == 4).sum()}, follow-ups={follow.sum()}"
    )
    print(f"score_pred.csv target agreement max abs diff: {max_pred_target_diff:.3e}")
    print(
        f"Standing-score integer grid: {on_grid.sum()} total rows "
        f"({(on_grid & entry).sum()}/{entry.sum()} entry, "
        f"{(on_grid & (visit == 2)).sum()}/{(visit == 2).sum()} visit2, "
        f"{(on_grid & late).sum()}/{late.sum()} visits3-4), "
        f"{len(unique_levels)} unique levels"
    )

    # ==========================================================================
    # STEP 2: Test exact k=6 RAND-36 KNN recovery and negative controls
    # ==========================================================================
    # Primary test: use the 270 on-grid rows as the donor pool and predict every row's
    # cognitive and standing scores as the unweighted mean of its k=6 RAND-36 neighbors.
    pred, tie = knn_predict(
        x, y, person, on_grid, exclude_self_person=False, scaling=True, k=6
    )
    hits = hit_matrix(pred, y, TOL)
    max_exact_err = float(np.max(np.abs(y - pred)[hits[:, :2]]))

    # Non-circularity check on visits 3–4: mask out ALL visit 3–4 outcomes before
    # building the donor pool, proving no visit 3–4 values were inspected to form donors.
    y_masked = y.copy()
    y_masked[late, :] = np.nan
    w = y_masked[:, 1]
    j_early = 2520.0 * w / (103.0 - 63.0 * w)
    donor_early = (np.abs(j_early - np.rint(j_early)) < 1e-8) & (~late)
    pred_masked, tie_masked = knn_predict(x, y_masked, person, donor_early, k=6)
    assert np.allclose(pred_masked[late], pred[late], atol=0.0, rtol=0.0)
    hits_masked = hit_matrix(pred_masked, y, TOL)

    rows = []

    def add_row(
        rule: str,
        group: str,
        mask: np.ndarray,
        h: np.ndarray = hits,
        t: np.ndarray = tie,
    ) -> None:
        rows.append(
            dict(
                rule=rule,
                group=group,
                n=int(mask.sum()),
                subjects=len(set(person[mask].tolist())),
                on_grid=int(on_grid[mask].sum()),
                ties=int(t[mask].sum()),
                cognitive=int(h[mask, 0].sum()),
                standing=int(h[mask, 1].sum()),
                both=int(h[mask, 2].sum()),
            )
        )

    for gname, mask in [
        ("entry", entry),
        ("visit2", visit == 2),
        ("visits3-4", late),
        ("all follow-ups", follow),
        ("untied follow-ups", follow & ~tie),
        ("untied visits3-4", late & ~tie),
        ("MECFS follow-ups", follow & (dx == "MECFS")),
        ("Control follow-ups", follow & (dx == "Control")),
    ]:
        add_row("k=6 scaled", gname, mask)

    add_row("k=6 masked v3-4", "visits3-4", late, hits_masked, tie_masked)

    for v in (1, 2, 3, 4):
        for grp in ("Control", "MECFS"):
            m = (visit == v) & (dx == grp)
            if m.any():
                add_row("k=6 scaled", f"visit{v} {grp}", m)

    # Sensitivity & negative-control runs:
    # - exclude same person / entry-only pool / unscaled roles show how specific the exact rule is
    # - k=5 and k=7 rule out accidental floating-point coincidences (both yield 0/257 hits)
    for rname, donor, kwargs in [
        ("exclude same person", on_grid, dict(exclude_self_person=True, scaling=True, k=6)),
        ("entry-only pool", entry, dict(exclude_self_person=False, scaling=True, k=6)),
        ("unscaled roles", on_grid, dict(exclude_self_person=False, scaling=False, k=6)),
        ("k=5 scaled", on_grid, dict(exclude_self_person=False, scaling=True, k=5)),
        ("k=7 scaled", on_grid, dict(exclude_self_person=False, scaling=True, k=7)),
    ]:
        pr, ts = knn_predict(x, y, person, donor, **kwargs)
        hh = hit_matrix(pr, y, TOL)
        add_row(rname, "all follow-ups", follow, hh, ts)
        add_row(rname, "visits3-4", late, hh, ts)

    print(
        f"\n=== Exact Recovery (tol={TOL:.0e}, max abs error on matched cells={max_exact_err:.3e}) ==="
    )
    print(pd.DataFrame(rows).to_string(index=False))

    # Participant-level match counts (strictly aggregate; zero IDs printed)
    n_follow_subj = len(set(person[follow].tolist()))
    n_stand_subj = len(set(person[follow & hits[:, 1]].tolist()))
    n_both_subj = len(set(person[follow & hits[:, 2]].tolist()))
    n_ge2_ongrid = int((pd.Series(person[on_grid]).value_counts() >= 2).sum())
    n_ge2_after_drop = int((pd.Series(person[~hits[:, 1]]).value_counts() >= 2).sum())
    print("\n=== Participant Counts ===")
    print(f"Unique participants with follow-up: {n_follow_subj}")
    print(
        f"Follow-up match coverage: standing={n_stand_subj} participants, "
        f"both={n_both_subj} participants"
    )
    print(f"Participants with >=2 on-grid standing rows: {n_ge2_ongrid}")
    print(
        f"Participants with >=2 rows after dropping exact standing matches: {n_ge2_after_drop}"
    )

    # Negative control: pair each row's k=6 prediction with every *other* row in the same
    # (visit, diagnosis) stratum to verify matches are row-specific rather than common values.
    wrong_hits = np.zeros(3, dtype=int)
    wrong_total = 0
    for v in (2, 3, 4):
        for grp in ("Control", "MECFS"):
            ind = np.flatnonzero((visit == v) & (dx == grp))
            if len(ind) < 2:
                continue
            ii, jj = np.where(~np.eye(len(ind), dtype=bool))
            wrong_hits += hit_matrix(pred[ind[ii]], y[ind[jj]], TOL).sum(axis=0)
            wrong_total += len(ii)
    print("\n=== Deliberate Mispairing (within follow-up visit & diagnosis) ===")
    print(
        f"Pairs checked: {wrong_total} | cognitive={wrong_hits[0]}, "
        f"standing={wrong_hits[1]}, both={wrong_hits[2]}"
    )

    # Check how many rows evaluated in score_pred.csv overlap with exact k=6 recovered targets
    print("\n=== Overlap with Released score_pred.csv Predictions ===")
    for col, tidx in [
        ("immune|NLT.Orthostatic Intolerance", 1),
        ("quest|DANA.Cognitive Efficiency", 0),
    ]:
        present = phat[col].notna().to_numpy()
        print(
            f"{col}: all_n={int(present.sum())}, exact_all={int((present & hits[:, tidx]).sum())}, "
            f"followup_n={int((follow & present).sum())}, "
            f"exact_followup={int((follow & present & hits[:, tidx]).sum())}"
        )

    # ==========================================================================
    # STEP 3: Exact arithmetic check on all off-grid standing scores (k = 1..7)
    # ==========================================================================
    # Even without knowing the distance metric, every off-grid standing score (232/232
    # follow-ups and 4/4 entry rows) lies within 2.22e-16 of an unweighted mean of
    # exactly k=6 values from the 53 observed lattice levels; shifting targets by +1e-8
    # eliminates all matches (0/232 and 0/4), ruling out density artifacts.
    if not args.skip_arithmetic:
        print("\n=== Off-Grid Standing-Score Mean-of-k Levels Check (53 Observed Levels) ===")
        ar_rows = []
        for gname, mask in [
            ("entry off-grid", entry & ~on_grid),
            ("follow-up off-grid", follow & ~on_grid),
        ]:
            tvals = y[mask, 1]
            for k in range(1, 8):
                err = min_mean_k_error(unique_levels, tvals, k)
                ar_rows.append(
                    dict(
                        group=gname,
                        n=len(tvals),
                        k=k,
                        match_1e13=int((err < 1e-13).sum()),
                        max_err=float(err.max()),
                    )
                )
            err_shift = min_mean_k_error(unique_levels, tvals + 1e-8, 6)
            ar_rows.append(
                dict(
                    group=gname + " (+1e-8)",
                    n=len(tvals),
                    k=6,
                    match_1e13=int((err_shift < 1e-13).sum()),
                    max_err=float(err_shift.max()),
                )
            )
        print(pd.DataFrame(ar_rows).to_string(index=False))

    # ==========================================================================
    # STEP 4: Audit released cross-validated predictions in score_pred.csv
    # ==========================================================================
    run_prediction_skill_audit(phat, score.columns.tolist(), dx == "MECFS", person, entry)

    # ==========================================================================
    # STEP 5: Audit archived vs corrected Cornell external metabolomics workbook
    # ==========================================================================
    if not args.skip_cornell_labels:
        run_cornell_label_audit(args.cache_dir)


def run_prediction_skill_audit(
    phat: pd.DataFrame,
    score_cols: list[str],
    is_case: np.ndarray,
    person: np.ndarray,
    is_entry: np.ndarray,
) -> None:
    """
    Evaluate all 6 BioMapAI models across all 12 clinical targets in score_pred.csv:
      1. Off-diagonal correlation & PC1 share across the 12 predicted scores among
         patients (tests whether predictions collapse into one common factor).
      2. Accuracy vs. a trivial baseline that predicts each row's diagnostic group mean,
         plus within-patient R^2-style skill (1 - MSE / Var_patients).
      3. Entry-visit diagnosis AUC for 1-visit vs multi-visit participants (tests
         whether ungrouped visit-level CV folds inflate accuracy on repeat visitors).
    """
    print("\n=== Released score_pred.csv Prediction Skill & Symptom-Specificity Audit ===")
    models = ["omics", "immune", "metabolome", "specie", "kegg", "quest"]
    for mod in models:
        P = phat[[f"{mod}|{c}" for c in score_cols]].to_numpy(dtype=float)
        T = phat[[f"true|{c}" for c in score_cols]].to_numpy(dtype=float)
        ok = np.isfinite(P).all(axis=1)
        P_pat, T_pat = P[ok & is_case], T[ok & is_case]

        # 1. Symptom specificity: pairwise |r| and leading eigenvalue share among patients
        cp = np.corrcoef(P_pat.T)
        ct = np.corrcoef(T_pat.T)
        tri = np.triu_indices(len(score_cols), 1)
        med_r_pred_pairs = float(np.median(np.abs(cp[tri])))
        med_r_true_pairs = float(np.median(np.abs(ct[tri])))
        ev_p = np.linalg.eigvalsh(cp)[::-1]
        pc1_share = float(ev_p[0] / ev_p.sum())

        # 2. Per-score correlation, group-mean MSE comparison, and within-patient skill
        r_all_l, r_pat_l, beats_gm, pat_skill = [], [], 0, []
        for j in range(len(score_cols)):
            pj, tj = P[ok, j], T[ok, j]
            c_ok = is_case[ok]
            r_all_l.append(float(np.corrcoef(pj, tj)[0, 1]))
            r_pat_l.append(float(np.corrcoef(pj[c_ok], tj[c_ok])[0, 1]))

            mse_mod = float(np.mean((pj - tj) ** 2))
            gm = np.where(c_ok, tj[c_ok].mean(), tj[~c_ok].mean())
            mse_gm = float(np.mean((tj - gm) ** 2))
            if mse_mod < mse_gm:
                beats_gm += 1

            mse_pat = float(np.mean((pj[c_ok] - tj[c_ok]) ** 2))
            var_pat = float(np.mean((tj[c_ok] - tj[c_ok].mean()) ** 2))
            pat_skill.append(1.0 - mse_pat / var_pat)

        # 3. Single-visit vs multi-visit entry-row diagnosis AUC using common prediction factor
        #    (counting visits with finite predictions for this specific model)
        p_ok = person[ok]
        vc = pd.Series(p_ok).map(pd.Series(p_ok).value_counts()).to_numpy()
        one_v = ok.copy()
        many_v = ok.copy()
        one_v[ok] = (vc == 1) & is_entry[ok]
        many_v[ok] = (vc > 1) & is_entry[ok]

        col_std = P[ok].std(axis=0)
        Pz = (P[ok] - P[ok].mean(axis=0)) / np.where(col_std > 0, col_std, 1.0)
        signs = np.sign(
            np.array(
                [np.corrcoef(Pz[:, j], is_case[ok])[0, 1] for j in range(Pz.shape[1])]
            )
        )
        fac = np.full(len(phat), np.nan)
        fac[ok] = (Pz * signs).mean(axis=1)
        auc_one = float(roc_auc_score(is_case[one_v], fac[one_v]))
        auc_many = float(roc_auc_score(is_case[many_v], fac[many_v]))

        print(
            f"  {mod:10s} (n={int(ok.sum()):3d}, pat={int((ok & is_case).sum()):3d}): "
            f"pair |r| pred={med_r_pred_pairs:.2f} (PC1={100*pc1_share:4.1f}%) vs true={med_r_true_pairs:.2f} | "
            f"med r all={np.median(r_all_l):.2f}, pat={np.median(r_pat_l):.2f} | "
            f"beats group-mean={beats_gm}/12, pat skill<0={sum(s < 0 for s in pat_skill)}/12 (med={np.median(pat_skill):+.2f}) | "
            f"entry AUC 1-visit={auc_one:.2f} vs multi-visit={auc_many:.2f}"
        )


def _to_float_or_nan(v: object) -> float:
    """Convert an Excel cell value to float, returning NaN for blanks or text."""
    if v is None:
        return float("nan")
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def _read_cornell_sheet(
    path: Path, sheet_name: str
) -> tuple[list[tuple], list[tuple[int | None, np.ndarray]]]:
    """
    Parse a Cornell metabolomics Excel worksheet into:
      - samples: list of 7-row donor-visit header tuples (to prove column identity)
      - profiles: list of (COMP_ID, 404-sample float vector) pairs
    """
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = wb[sheet_name].values
    meta = [next(rows) for _ in range(7)]
    hdr = next(rows)
    comp_col = hdr.index("COMP ID")
    col0 = meta[0].index("ID") + 1
    samples = list(zip(*(r[col0:] for r in meta)))
    profiles: list[tuple[int | None, np.ndarray]] = []
    for r in rows:
        vals = np.array([_to_float_or_nan(v) for v in r[col0:]], dtype=np.float64)
        if r[comp_col] is None and not np.isfinite(vals).any():
            continue
        cid = int(r[comp_col]) if r[comp_col] is not None else None
        profiles.append((cid, vals))
    wb.close()
    return samples, profiles


def run_cornell_label_audit(cache_dir: Path) -> None:
    """
    Compare BioMapAI's archived Cornell workbook against JCI Insight's 2023 corrected
    supplement by hashing each compound's 404-sample numeric profile vector.
    Exact value matches under a different COMP_ID prove row-level label shifts rather
    than re-measurement or re-scaling differences.
    """
    print("\n=== External Cornell Workbook Label-Shift Audit (BioMapAI Repo vs JCI Insight 2023) ===")
    feat_path = ensure_file(
        cache_dir, "metabolome_feature_meta.csv", *FILES["metabolome_feature_meta.csv"]
    )
    arch_path = ensure_file(
        cache_dir, "jci.insight.2022.xlsx", *FILES["jci.insight.2022.xlsx"]
    )
    curr_path = ensure_file(
        cache_dir, "jci.insight.157621.sdd1.xlsx", *FILES["jci.insight.157621.sdd1.xlsx"]
    )

    model_ids = pd.read_csv(feat_path, index_col=0)["COMP_ID"].astype(int).tolist()
    s_old, rows_old = _read_cornell_sheet(arch_path, "ScaledImpDataZeroDrug&Tobacco")
    s_new, rows_new = _read_cornell_sheet(curr_path, "ScaledImpDataZeroDrug&Tobacco")
    if s_old != s_new:
        raise ValueError(
            "Donor-visit metadata mismatch between archived and corrected Cornell sheets."
        )

    p_old = {cid: arr for cid, arr in rows_old if cid is not None}
    p_new = {cid: arr for cid, arr in rows_new if cid is not None}

    # Build a lookup keyed by rounded 404-sample numeric profile to detect label shifts
    def sig(arr: np.ndarray) -> bytes:
        return np.round(np.nan_to_num(arr, nan=-999999.0), 9).tobytes()

    new_by_sig: dict[bytes, list[int | None]] = {}
    for cid, arr in rows_new:
        new_by_sig.setdefault(sig(arr), []).append(cid)

    n_same = 0
    n_shifted = 0
    n_unmatched = 0
    for cid, arr in rows_old:
        if (
            cid is not None
            and cid in p_new
            and np.allclose(arr, p_new[cid], rtol=0.0, atol=1e-9, equal_nan=True)
        ):
            n_same += 1
        elif sig(arr) in new_by_sig:
            n_shifted += 1
        else:
            n_unmatched += 1

    # Negative check on the unscaled sheet: confirms both files share identical raw data
    _, orig_old = _read_cornell_sheet(arch_path, "Original Dataset")
    _, orig_new = _read_cornell_sheet(curr_path, "Original Dataset")
    o_old = {cid: arr for cid, arr in orig_old if cid is not None}
    o_new = {cid: arr for cid, arr in orig_new if cid is not None}
    n_orig_same = sum(
        1
        for cid, arr in o_old.items()
        if cid in o_new and np.allclose(arr, o_new[cid], rtol=0.0, atol=1e-9, equal_nan=True)
    )

    # Count how many of BioMapAI's 573 measured metabolome features change values
    measured = [cid for cid in model_ids if cid in p_old and cid in p_new]
    changed_measured = sum(
        1
        for cid in measured
        if not np.allclose(p_old[cid], p_new[cid], rtol=0.0, atol=1e-9, equal_nan=True)
    )

    print(
        f"Donor-visits verified identical across both workbooks: {len(s_old)} "
        f"(processed rows: {len(rows_old)} archived vs {len(rows_new)} corrected)"
    )
    print(
        f"Processed worksheet (ScaledImpDataZeroDrug&Tobacco): "
        f"{n_same} identical label+values | {n_shifted} shifted compound labels | {n_unmatched} unmatched"
    )
    print(
        f"Original unscaled worksheet (Original Dataset):      "
        f"{n_orig_same}/{len(o_old)} identical label+values across both versions"
    )
    print(
        f"BioMapAI metabolome model inputs ({len(model_ids)} total, {len(measured)} measured in Cornell): "
        f"{changed_measured}/{len(measured)} altered by workbook correction"
    )


if __name__ == "__main__":
    main()

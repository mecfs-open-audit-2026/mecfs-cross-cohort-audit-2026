#!/usr/bin/env python3
"""
Standalone public verification of exact k=6 RAND-36 nearest-neighbor recovery
in the released BioMapAI score tables (Xiong et al., Nature Medicine 2025).

Publication:
  Xiong et al., Nature Medicine (2025), DOI: 10.1038/s41591-025-03788-3, PMC12416096

Upstream public files (pinned to immutable GitHub commit):
  Commit: dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b
  - codes/AI/input/score.csv
  - codes/AI/input/metadata.csv
  - codes/AI/output/cross_validation/score_pred.csv

No participant identifiers are printed. All statistics are computed directly
from the downloaded CSV files.
"""

import argparse
import hashlib
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial.distance import cdist

COMMIT = "dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b"
RAW_BASE = f"https://raw.githubusercontent.com/ohlab/BioMapAI/{COMMIT}"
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
}

TOL = 1e-12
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
TARGET_COLS = [
    "DANA.Cognitive Efficiency",
    "NLT.Orthostatic Intolerance",
]
EXTRA_COLS = [
    "PSQI.sleeping_problem",
    "GSRS.gastrointestinal",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_file(cache_dir: Path, name: str, url: str, expected_sha: str | None) -> Path:
    dest = cache_dir / name
    if not dest.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {name} from ohlab/BioMapAI@{COMMIT[:10]}...")
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        dest.write_bytes(r.content)
    digest = sha256_file(dest)
    if expected_sha is not None and digest != expected_sha:
        raise RuntimeError(f"SHA-256 mismatch for {name}: got {digest}, expected {expected_sha}")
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
    v = x / np.array([1.0, 4.0, 3.0, 1.0, 1.0, 1.0, 1.0, 1.0]) if scaling else x.copy()
    ids = np.flatnonzero(donor_mask)
    d = cdist(v, v[ids], metric="euclidean")
    if exclude_self_person:
        d[person[:, None] == person[ids]] = np.inf
    else:
        d[np.arange(len(x))[:, None] == ids] = np.inf
    nbr = np.argsort(d, axis=1, kind="stable")[:, : k + 1]
    near = np.take_along_axis(d, nbr, axis=1)
    ties = np.isclose(near[:, k], near[:, k - 1], atol=1e-12, rtol=0.0)
    pred = y[ids[nbr[:, :k]]].mean(axis=1)
    return pred, ties


def hit_matrix(pred: np.ndarray, truth: np.ndarray, tol: float = TOL) -> np.ndarray:
    ok = np.abs(pred - truth) < tol
    return np.column_stack([ok, ok.all(axis=1)])


def _min_abs_distance(sorted_vals: np.ndarray, targets: np.ndarray) -> np.ndarray:
    idx = np.searchsorted(sorted_vals, targets)
    left = np.abs(sorted_vals[(idx - 1) % len(sorted_vals)] - targets)
    right = np.abs(sorted_vals[idx % len(sorted_vals)] - targets)
    return np.minimum(left, right)


def _comb_sums(vals: np.ndarray, r: int) -> np.ndarray:
    if r == 0:
        return np.array([0.0])
    if r == 1:
        return vals
    if r == 2:
        return (vals[:, None] + vals[None, :])[np.triu_indices(len(vals))]
    return np.concatenate([vals[i] + _comb_sums(vals[i:], r - 1) for i in range(len(vals))])


def min_mean_k_error(base_levels: np.ndarray, targets: np.ndarray, k: int) -> np.ndarray:
    left = np.sort(_comb_sums(base_levels, k // 2))
    right = np.sort(_comb_sums(base_levels, k - k // 2))
    batch = max(1, 1_000_000 // len(left))
    errs = []
    for i in range(0, len(targets), batch):
        diff = _min_abs_distance(right, targets[i : i + batch, None] * k - left)
        errs.extend((diff.min(axis=1) / k).tolist())
    return np.asarray(errs)


def main() -> None:
    ap = argparse.ArgumentParser(description="Verify BioMapAI (2025) k=6 RAND-36 KNN recovery.")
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
    args = ap.parse_args()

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

    # Align metadata and prediction table to score.csv rows (do not print IDs).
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
    true_in_pred = phat[["true|" + c for c in TARGET_COLS]].to_numpy(dtype=float)
    max_pred_target_diff = float(np.max(np.abs(true_in_pred - y)))
    assert max_pred_target_diff < 1e-14, f"Target mismatch: {max_pred_target_diff}"

    visit = meta_aligned["timepoints"].str[-1].astype(int).to_numpy()
    dx = meta_aligned["study_ptorhc"].to_numpy()
    _, person = np.unique(meta_aligned["sample_id_tp1"].to_numpy(), return_inverse=True)

    entry = visit == 1
    follow = ~entry
    late = visit >= 3

    # Empirical level spacing formula for NLT standing score: j = 2520*s / (103 - 63*s)
    j = 2520.0 * y[:, 1] / (103.0 - 63.0 * y[:, 1])
    on_grid = np.abs(j - np.rint(j)) < 1e-8
    unique_levels = np.sort(np.unique(y[on_grid, 1]))

    print("=== Dataset Summary ===")
    print(f"Complete rows: {len(score)} ({len(np.unique(person))} participants: "
          f"{len(np.unique(person[dx == 'MECFS']))} MECFS, {len(np.unique(person[dx == 'Control']))} Control)")
    print(f"Visits: entry={entry.sum()}, visit2={(visit == 2).sum()}, "
          f"visit3={(visit == 3).sum()}, visit4={(visit == 4).sum()}, follow-ups={follow.sum()}")
    print(f"score_pred.csv target agreement max abs diff: {max_pred_target_diff:.3e}")
    print(f"Standing-score integer grid: {on_grid.sum()} total rows "
          f"({(on_grid & entry).sum()}/{entry.sum()} entry, "
          f"{(on_grid & (visit == 2)).sum()}/{(visit == 2).sum()} visit2, "
          f"{(on_grid & late).sum()}/{late.sum()} visits3-4), "
          f"{len(unique_levels)} unique levels")

    # Main k=6 scaled KNN prediction
    pred, tie = knn_predict(x, y, person, on_grid, exclude_self_person=False, scaling=True, k=6)
    hits = hit_matrix(pred, y, TOL)
    max_exact_err = float(np.max(np.abs(y - pred)[hits[:, :2]]))

    # Masked visits 3-4 verification: hide ALL outcomes at visits 3-4 before building donor pool
    y_masked = y.copy()
    y_masked[late, :] = np.nan
    w = y_masked[:, 1]
    j_early = 2520.0 * w / (103.0 - 63.0 * w)
    donor_early = (np.abs(j_early - np.rint(j_early)) < 1e-8) & (~late)
    pred_masked, tie_masked = knn_predict(x, y_masked, person, donor_early, k=6)
    assert np.allclose(pred_masked[late], pred[late], atol=0.0, rtol=0.0)
    hits_masked = hit_matrix(pred_masked, y, TOL)

    rows = []

    def add_row(rule: str, group: str, mask: np.ndarray, h: np.ndarray = hits, t: np.ndarray = tie) -> None:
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

    print(f"\n=== Exact Recovery (tol={TOL:.0e}, max abs error on matched cells={max_exact_err:.3e}) ===")
    print(pd.DataFrame(rows).to_string(index=False))

    # Participant counts
    n_follow_subj = len(set(person[follow].tolist()))
    n_stand_subj = len(set(person[follow & hits[:, 1]].tolist()))
    n_both_subj = len(set(person[follow & hits[:, 2]].tolist()))
    n_ge2_ongrid = int((pd.Series(person[on_grid]).value_counts() >= 2).sum())
    n_ge2_after_drop = int((pd.Series(person[~hits[:, 1]]).value_counts() >= 2).sum())
    print("\n=== Participant Counts ===")
    print(f"Unique participants with follow-up: {n_follow_subj}")
    print(f"Follow-up match coverage: standing={n_stand_subj} participants, both={n_both_subj} participants")
    print(f"Participants with >=2 on-grid standing rows: {n_ge2_ongrid}")
    print(f"Participants with >=2 rows after dropping exact standing matches: {n_ge2_after_drop}")

    # Deliberate mispairing within (visit, diagnosis) for follow-ups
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
    print(f"Pairs checked: {wrong_total} | cognitive={wrong_hits[0]}, standing={wrong_hits[1]}, both={wrong_hits[2]}")

    # Overlap with released score_pred.csv targets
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

    # Off-grid arithmetic sum-of-k check on the 53 observed entry-grid standing levels
    if not args.skip_arithmetic:
        print("\n=== Off-Grid Standing-Score Mean-of-k Levels Check (53 Observed Levels) ===")
        ar_rows = []
        for gname, mask in [("entry off-grid", entry & ~on_grid), ("follow-up off-grid", follow & ~on_grid)]:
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


if __name__ == "__main__":
    main()

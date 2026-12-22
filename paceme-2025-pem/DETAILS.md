# UK Pace Me (2025) DSQ-PEM Audit — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) from `PEM_stacked_FOR_SHARING.xlsx`
(Figshare DOI `10.6084/m9.figshare.30053614`) with no controlled-access data or
hardcoded results. Research use only; not medical advice.

## 1. Discordant "PEM-Recovered" Transitions (Pooled Arms)

A DSQ-PEM screen is positive when >= 1 of 5 symptoms has both frequency >= 2
("about half the time" or more) and severity >= 2 (0 = absent):
- **Baseline to Month 6 (n = 161 complete pairs; 31 positive-to-negative, 12
  negative-to-positive):** 13 of 31 (41.9%, 95% Wilson CI 26.4%–59.2%) had all
  5 severity ratings recorded as 0 while >= 1 symptom had frequency >= 2.
  Over 80% of those 13 had nonzero frequency on all 5 items, and about 70% reported usual
  worsening duration >= 14 h (vs 6 of 18 in other negative screens).
- **Marginal and entry counts:** Marginal negative screens rose from 19 (13
  discordant, 6 other) at baseline to 38 (16 discordant, 22 other) at Month 6.
  Baseline entry prevalence of this pattern was 14 of 193 (7.3%: 14 of 24
  all-row baseline negative screens vs 13 of 19 complete-pair baseline negative
  screens). At Month 6, counts were balanced between arms (7 vs 9).
- **Consecutive-survey first positive-to-negative switches:** Across all
  consecutive pairs (entry through M6), 30 of 54 (55.6%, 95% Wilson CI
  42.4%–68.0%) showed the same mismatch (20 of 30 also reported both duration
  >= 14 h and exercise restriction). Restricting to follow-up pairs only (M1
  through M6) gave 16 of 34 (47.1%, CI 31.5%–63.3%).

## 2. Monthly-Swing Asymmetry and Window Sensitivity (0–80 Scale, Equal Person Weight)

Across 432 post-baseline follow-up pairs (M1 through M6; 91 app vs 77 control
participants; 12 completed all 7 surveys):
- **Mean absolute change:** 13.51 vs 15.66 (diff -2.15, 95% bootstrap CI -5.61
  to +1.26).
- **Worsening component (improvements set to 0):** 7.53 vs 7.15 (+0.38, -2.54
  to +3.16).
- **Improvement component (worsening set to 0):** 5.98 vs 8.51 (-2.53, -4.82 to
  -0.23).
- **Reversals across 221 consecutive triples (n = 131):** 6.47 vs 6.49 (-0.02,
  Welch CI -3.43 to +3.39).
- **Full window sensitivity (all 598 consecutive pairs, baseline through M6):**
  The improvement difference drops to -0.95 (-3.09 to +1.17), because Month 1
  shows a dip in the app arm (47.4 to 40.7 vs 47.4 to 46.3 in controls) that
  drifts back toward baseline by Month 6 (46.1 vs 44.1).

# UK Pace Me (2025) DSQ-PEM Transition & Monthly-Swing Audit

Standalone secondary reanalysis of the public UK Pace Me long COVID trial workbook (Sanal-Hayes et al., *Nature Communications* 2025, DOI [`10.1038/s41467-025-64831-y`](https://doi.org/10.1038/s41467-025-64831-y); Figshare DOI [`10.6084/m9.figshare.30053614`](https://doi.org/10.6084/m9.figshare.30053614)).

1. **Discordant "PEM-recovered" transitions:** Both arms pooled, a DSQ-PEM screen is positive when ≥1 of 5 symptoms has both frequency ≥ 2 and severity ≥ 2 (`0` = absent).
   - **Baseline → Month 6** (`n = 161` complete pairs; `31` positive→negative, `12` negative→positive): **`13/31`** (**`41.9%`**, 95% Wilson CI `26.4–59.2%`) had all 5 severity ratings recorded as `0` while at least one symptom had frequency ≥ 2 ("about half the time" or more). Eleven of 13 had nonzero frequency on all 5 items; `9/13` reported usual worsening duration ≥ 14 h (vs. `6/18` in the other negative screens). Marginal negative screens rose from `19` (`13` discordant, `6` other) to `38` (`16` discordant, `22` other). Baseline entry prevalence of this pattern was `14/193` (`7.3%`; **`14/24` all-row baseline negative screens**, vs. **`13/19` complete-pair baseline negative screens**), and it remained balanced between arms at Month 6 (`7` vs. `9`), reading as an item-recording issue across surveys rather than an effect of either arm.
   - **Consecutive-survey first positive→negative switches:** Across all consecutive pairs (entry through M6), **`30/54`** (**`55.6%`**, 95% Wilson CI `42.4–68.0%`) showed the same mismatch (`20/30` also reported both duration ≥ 14 h and exercise restriction). Restricting to follow-up pairs only (M1 through M6) gave **`16/34`** (`47.1%`, CI `31.5–63.3%`).
   - This audit does not attribute fault, reclassify participants, or infer trial efficacy from pooled transitions.
2. **Monthly-swing asymmetry (follow-up window M1→M6 only — baseline-to-M1 excluded):** On the reconstructed 0–80 scale with equal person weight across **`432` post-baseline follow-up pairs** (Month 1 through Month 6; `91` app vs. `77` control participants; `12` completed all 7 surveys):
   - Mean absolute change: **`13.51` vs. `15.66`** (`-2.15`, 95% bootstrap CI `-5.61` to `+1.26`).
   - Worsening component (improvements set to 0): **`7.53` vs. `7.15`** (`+0.38`, `-2.54` to `+3.16`).
   - Improvement component (worsening set to 0): **`5.98` vs. `8.51`** (`-2.53`, `-4.82` to `-0.23`).
   - Reversals across `221` consecutive triples (`n = 131`): **`6.47` vs. `6.49`** (`-0.02`, Welch CI `-3.43` to `+3.39`).
   - **Window sensitivity (important caveat):** The `-2.53` improvement asymmetry depends on excluding the baseline-to-Month-1 transition. Across **all `598` consecutive pairs (baseline through Month 6)**, the improvement difference is **`-0.95` (`-3.09` to `+1.17`)**, because Month 1 contains a dip in the app arm (`47.4 → 40.7` vs. `47.4 → 46.3` in controls) that drifts back toward baseline by Month 6 (`46.1` vs. `44.1`). Thus the M1→M6 asymmetry reflects that return rather than a uniform suppression of monthly recovery.

## Usage

```bash
python reproduce.py
# If Figshare blocks automated API download (HTTP 403), download
# PEM_stacked_FOR_SHARING.xlsx from https://doi.org/10.6084/m9.figshare.30053614:
python reproduce.py --xlsx /path/to/PEM_stacked_FOR_SHARING.xlsx
```

No controlled-access data or hardcoded outputs are included. The external Canadian cohort comparison referenced in the parent analysis is omitted from this single-file script.

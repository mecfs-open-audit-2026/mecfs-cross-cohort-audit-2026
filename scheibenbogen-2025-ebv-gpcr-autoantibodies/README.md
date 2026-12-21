# Hoheisel, Sotzny, Scheibenbogen et al. (2025) — EBV Poly-R & Alpha-Adrenergic GPCR Autoantibody Audit (`PMC12491002`)

- **Publication:** Hoheisel, Fleischer, Rubarth, Sepúlveda, Sotzny, Scheibenbogen et al., *Frontiers in Immunology* (Sep 19, 2025), DOI [`10.3389/fimmu.2025.1650948`](https://doi.org/10.3389/fimmu.2025.1650948) ([`PMC12491002`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12491002/)).
- **Companion Code Repository:** [`github.com/KerstinRubarth/IMMME_SP4`](https://github.com/KerstinRubarth/IMMME_SP4).
- **Public Upstream Data (Auto-Downloaded Live, `~10 s`):** `DataSheet1.xlsx` (`88 KB`, open-access PMC S3 supplement containing individual-level `peptide-IgG` [`N = 106`] and `protein-IgG` [`N = 95`] sheets). Zero sample IDs or personal dates are printed.

---

## Plain-English Summary

Hoheisel, Sotzny, Scheibenbogen et al. (*Frontiers in Immunology*, Sep 2025) conducted an exploratory, hypothesis-generating study measuring IgG autoantibodies against arginine-rich EBV peptides and homologous human proteins — including three alpha-adrenergic GPCRs (`ADRA1B`, `ADRA1D`, `ADRA2C`) — in women with post-COVID syndrome (`PCS`), post-COVID ME/CFS (`pcCFS`), non-COVID post-infectious ME/CFS (`piCFS`), and healthy controls (`HC`), reporting unadjusted Kruskal–Wallis and Mann–Whitney tests without an FDR claim. Inspecting the paper's public Excel dataset (`DataSheet1.xlsx`) reveals **near-complete confounding of case-control status by both laboratory assay run date and blood-collection year**: in the `protein-IgG` dataset (`N = 95`), **`24 / 25` (`96.0%`) healthy controls were assayed on `June 7–13, 2024` whereas `0 / 70` (`0.0%`) patients were assayed on those dates (`70 / 70` patients were assayed `June 14–28, 2024`; exact Fisher `p = 1.28e-21`)**. Crucially, **among the `70` patients alone (zero HCs), assay run date across the `9` patient run days explains significant variance beyond diagnosis for `7 of 14` proteins (`5` at `BH q < 0.05`, smallest `p = 0.0006` [`BLRF2`], `ADRA1B p = 0.037`, `ADRA2C p = 0.068`), and for `ADRA2C` the spread of patient means across run dates (`SD = 0.230 log2`) is as large as the unadjusted patient–control difference (`+0.210 log2`)**. Because `24/25` controls vs `0/70` patients were assayed on `June 7–13`, the batch-adjusted group difference is **essentially unestimable** (wide 95% CIs of roughly `±0.3` to `±0.9 log2` under `<= Jun 14`, identified by just `7` patients on `June 14` and `1` control on `June 28`, and wider still under a strict `June 13` cut-off). In `peptide-IgG` (`N = 106`), **collection year is also almost fully confounded with group (`26/30` controls vs `3/76` patients collected in `2023`, `Fisher p = 2.17e-17`)**, though adding collection year does **not** shrink the leading `TSPYL5` peptide difference (`+3.89` to `+4.26 log2`, 95% CI `0.80–7.71`, `p = 0.0157`, `q = 0.188`) and the year term itself is not significant for any of the `12` peptides (`0/12`, `min p = 0.097`). Even unadjusted, `0 / 42` pairwise `protein-IgG` tests pass BH-FDR (`11/42` nominal `p < 0.05`, `31/42` trending higher in patients; the paper reports unadjusted tests and describes itself as exploratory), none of the GPCR markers correlate with Bell disability or fatigue severity, and comparing the two patient subgroups (`pcCFS vs PCS`, which tests subgroup separation rather than patient-vs-control separation) yields chance CV AUC (`0.383–0.493` for the 3 GPCRs; `0.523–0.572` for all 14 proteins).

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - In `DataSheet1.xlsx` (`protein-IgG`, `N = 95`), `24 / 25` (`96.0%`) HC samples were measured on `2024-06-07` through `2024-06-13`, whereas `0 / 70` (`0.0%`) patients (`16` PCS, `22` pcCFS, `32` piCFS) were measured on those dates (`70 / 71 = 98.6%` of `2024-06-14` through `2024-06-28` runs were patients; exact Fisher `p = 1.28e-21`).
  - **Within-patient-only run-date check (`n = 70` patients across `9` run dates, zero HCs):** In nested OLS F-tests adding run date on top of patient diagnosis (`PCS` / `pcCFS` / `piCFS`), run date explains significant variance beyond diagnosis for **`7 / 14` proteins (`p < 0.05`)**, with **`5 / 14` passing `BH q < 0.05`** (`BLRF2 p = 0.0006, q = 0.0078`; `EBNA3C p = 0.0034`; `BFRF3 p = 0.0064`; `BMRF1 p = 0.0110`; `SLC24A3 p = 0.0161`; `ADRA1B p = 0.0369`; `TSPYL5 p = 0.0428`; `ADRA2C p = 0.0682`). For `ADRA2C`, the SD of patient means across run dates (`0.230 log2`) equals or exceeds the unadjusted patient–control difference (`+0.210 log2`).
  - **Unestimability of adjusted `protein-IgG` group differences:** Under `Age + 2023 + Assay Block <= Jun 14` (identified by `7` patients on `Jun 14` and `1` control on `Jun 28`), `0 / 14` pass BH-FDR (`min q = 0.6414`) with wide 95% CIs (`ADRA1B -0.362 [-1.28, +0.56]`, `ADRA1D -0.404 [-1.31, +0.51]`, `ADRA2C -0.155 [-0.42, +0.11]`, the first two still containing the unadjusted estimates); under the strict `<= Jun 13` cut-off, CIs blow up further (`ADRA1B [-7.56, +5.81]`, `ADRA1D [-1.68, +0.81]`, `ADRA2C [-1.99, +1.48]`, `min q = 0.9979`).
  - **Peptide-IgG (`N = 106`) collection-year confounding and `TSPYL5`:** `26 / 30` (`86.7%`) HC samples were collected in `2023` vs `3 / 76` (`3.9%`) patients (`Fisher p = 2.17e-17`). However, adding `Age + 2023` does **not** reduce the leading `TSPYL5` peptide difference (`+3.89` unadjusted to `+4.26 log2`, 95% CI `0.80–7.71`, `p = 0.0157`, `q = 0.1882`), and the `2023` collection-year term is not significant for any of the `12` peptides (`0 / 12` at `p < 0.05`, `min p = 0.097`).
  - **Unadjusted pairwise context & clinical correlations:** The paper describes itself as exploratory and reports unadjusted Kruskal–Wallis / Mann–Whitney tests (no FDR claim). Across `42` pairwise `protein-IgG` tests (`11 / 42` nominal `p < 0.05`, `31 / 42` trending higher in patients), `0 / 42` pass BH-FDR `q < 0.05` (within-contrast `min q = 0.1236`, panel-wide `0.1723`; `0 / 9` GPCRs). Across `36` `peptide-IgG` tests, `0 / 36` pass panel-wide BH-FDR (`3 / 36` within-contrast). No GPCR autoantibody correlates with Bell disability (`|r| <= 0.202, p >= 0.103`) or fatigue (`|r| <= 0.155, p >= 0.223`), and comparing the two patient subgroups `pcCFS` (`n = 22`) vs `PCS` (`n = 16`) (which tests patient-subgroup separation rather than patient-vs-control separation) yields `5×5` CV AUC `0.383–0.493` (3 GPCRs) and `0.523–0.572` (all 14 proteins).
- **Remains open (not established by this check):**
  - Because `24/25` healthy controls and `0/70` patients were assayed on `June 7–13`, regression adjustment cannot cleanly estimate the true patient–control difference for `protein-IgG`; only randomized, blinded same-plate re-assay of balanced case/control aliquots with matched storage duration can resolve whether genuine case–control differences exist (for example for `BLRF2`, `ADRA2C`, or `TSPYL5`).
  - The `peptide-IgG` sheet does not include an assay run-date column, so plate/batch randomization in the bead array cannot be verified from `DataSheet1.xlsx` alone.

## Specific Questions for Authors / Reviewers

1. **Assay run-date randomization (`p = 1.28e-21`) and within-patient day drift (`7/14` proteins, `5` at `q < 0.05`):** Why were `24 / 25` healthy control sera assayed sequentially during `June 7–13, 2024` and `70 / 70` patient sera assayed during `June 14–28, 2024`, and were inter-day bridging controls applied given the significant day-to-day drift observed within patients alone (`BLRF2 p = 0.0006`, `ADRA1B p = 0.037`, `ADRA2C` day-mean `SD = 0.230` vs group gap `0.210`)?
2. **Storage-time confounding (`p = 2.17e-17`):** Because `86.7%` of healthy controls in `peptide-IgG` were collected in `2023` versus `3.9%` of patients (`2020–2022`), does the leading `TSPYL5` peptide difference (`+3.89` unadjusted / `+4.26` adjusted, `95% CI 0.80–7.71`) replicate when cases and controls are matched on collection year and randomized across bead-array plates?
3. **Lack of GPCR clinical correlation:** Given that none of `ADRA1B`, `ADRA1D`, or `ADRA2C` correlate with Bell disability or fatigue severity or distinguish `pcCFS` from `PCS` (`AUC = 0.38–0.49`), what evidence links these GPCR reactivities to symptom severity?

---

## Exact Numbers & Reproduction

| Audit Check (`PMC12491002` `DataSheet1.xlsx`) | Observed Result |
|---|---|
| Munich `protein-IgG` `Jun 7–13` vs `Jun 14–28, 2024` split | **`24/25` (`96.0%`) HC vs `0/70` (`0.0%`) Patients (`Fisher p = 1.28e-21`)** |
| **Within-patients-only (`n = 70`, `9` run dates) run-date ANOVA beyond diagnosis** | **`7 / 14` proteins `p < 0.05` (`5 / 14` `q < 0.05`; `BLRF2 p = 0.0006`, `ADRA1B p = 0.037`, `ADRA2C` day-mean `SD = 0.230` vs gap `+0.210`)** |
| Adjusted `protein-IgG` (`Age + 2023 + Block <= Jun 14` / strict `<= Jun 13`) | Essentially unestimable (`0/14` FDR): `ADRA1B [-1.28, +0.56]` (`[-7.56, +5.81]`), `ADRA1D [-1.31, +0.51]`, `ADRA2C [-0.42, +0.11]` (`[-1.99, +1.48]`) |
| `peptide-IgG` collection-year `2023` split & `TSPYL5` adjustment | `26/30` HC vs `3/76` Patients (`p = 2.17e-17`); **`TSPYL5` unshrunk (`+3.89 → +4.26`, 95% CI `0.80–7.71`, `q = 0.188`)**; year term `0/12` `p < 0.05` |
| Unadjusted pairwise `protein-IgG` (`42` tests; exploratory paper, no FDR claim) | `11/42` nominal `p < 0.05` (`31/42` higher in patients); `0/42` BH-FDR `q < 0.05` (within-contrast `min q = 0.1236`) |
| Patient-subgroup `pcCFS vs PCS` `5×5` CV AUC (does not test patient vs HC) | All 14 proteins: **`0.523 / 0.572`**; 3 GPCRs: **`0.383 / 0.493`** |

### Run

```bash
python scheibenbogen-2025-ebv-gpcr-autoantibodies/reproduce.py
# Optional: --cache-dir /path/to/cache
```

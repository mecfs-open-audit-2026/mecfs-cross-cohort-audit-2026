# Hoheisel, Sotzny, Scheibenbogen et al. (2025) — EBV Poly-R & Alpha-Adrenergic GPCR Autoantibody Audit (`PMC12491002`)

- **Publication:** Hoheisel, Fleischer, Rubarth, Sepúlveda, Sotzny, Scheibenbogen et al., *Frontiers in Immunology* (Sep 19, 2025), DOI [`10.3389/fimmu.2025.1650948`](https://doi.org/10.3389/fimmu.2025.1650948) ([`PMC12491002`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12491002/)).
- **Companion Code Repository:** [`github.com/KerstinRubarth/IMMME_SP4`](https://github.com/KerstinRubarth/IMMME_SP4).
- **Public Upstream Data (Auto-Downloaded Live, `~10 s`):** `DataSheet1.xlsx` (`88 KB`, open-access PMC S3 supplement containing individual-level `peptide-IgG` [`N = 106`] and `protein-IgG` [`N = 95`] sheets). Zero sample IDs or personal dates are printed.

---

## Plain-English Summary

Hoheisel, Sotzny, Scheibenbogen et al. (*Frontiers in Immunology*, Sep 2025) measured IgG autoantibodies against arginine-rich EBV peptides and homologous human proteins—including three alpha-adrenergic GPCR autoantibodies (`ADRA1B`, `ADRA1D`, `ADRA2C`)—in women with post-COVID syndrome (`PCS`), post-COVID ME/CFS (`pcCFS`), non-COVID post-infectious ME/CFS (`piCFS`), and healthy controls (`HC`). Inspecting the paper's own public Excel dataset (`DataSheet1.xlsx`) reveals **near-complete confounding of case-control status by both laboratory assay run date and blood-collection year**: in the `protein-IgG` dataset (`N = 95`), **`24 / 25` (`96.0%`) healthy controls were assayed on `June 7–13, 2024` whereas `0 / 70` (`0.0%`) patients were assayed on those dates (`70 / 70` patients were assayed `June 14–28, 2024`; exact Fisher `p = 1.28e-21`)**, and **`86.7%` (`26/30`) of controls in `peptide-IgG` (`88.0%` in `protein-IgG`) were collected in `2023` versus `3.9%` (`3/76`) of patients (`Fisher p = 2.17e-17`)**. Even before batch adjustment, **zero (`0 / 42`) pairwise full-length protein-IgG tests pass Benjamini–Hochberg FDR (`q < 0.05`)**; after adjusting for age, collection year, and the pre-weekend assay block (`Jun 7–14` vs `Jun 18–28`, which includes the `7` patients run on Friday `Jun 14` so batch effects remain estimable; exact `Jun 7–13` cutoff also gives `0/14` FDR, `min q = 0.998`), **`0 / 14` protein-IgG (`min q = 0.641`) and `0 / 12` peptide-IgG (`min q = 0.188`) markers pass FDR**, all three alpha-adrenergic GPCR autoantibodies **flip sign to negative** (`ADRA2C` carries a significant assay-block shift, `p = 0.0032`), none correlate with Bell disability or fatigue severity, and within patients (`pcCFS vs PCS`, free of the control batch confound) the autoantibodies classify at **pure chance (`5×5` CV `AUC = 0.383–0.493` for the 3 GPCRs; `0.523–0.572` for all 14 proteins)**.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - In `DataSheet1.xlsx` (`protein-IgG`, `N = 95`), `24 / 25` (`96.0%`) HC samples were measured on `2024-06-07` through `2024-06-13`, whereas `0 / 70` (`0.0%`) patients (`16` PCS, `22` pcCFS, `32` piCFS) were measured on those dates (`70 / 71 = 98.6%` of `2024-06-14` through `2024-06-28` runs were patients; exact Fisher `p = 1.28e-21`).
  - In `peptide-IgG` (`N = 106`), `26 / 30` (`86.7%`) HC samples were collected in `2023` vs `0 / 19` PCS, `0 / 25` pcCFS, and `3 / 32` piCFS (`3 / 76 = 3.9%` patients; exact Fisher `p = 2.17e-17`).
  - Even unadjusted, `0 / 42` pairwise `protein-IgG` tests (`0 / 9` GPCR tests: `ADRA1B`, `ADRA1D`, `ADRA2C`) pass BH-FDR `q < 0.05` (`min q = 0.1236`), and `0 / 36` `peptide-IgG` tests pass panel-wide BH-FDR (`3 / 36` within-contrast: `TSPYL5` and downregulated `PLD6`).
  - Adjusting for `Age + Collection Year (2023) + Pre-Weekend Assay Block (<= 2024-06-14)` leaves **`0 / 14` protein-IgG (`min q_adj = 0.6414`)** and **`0 / 12` peptide-IgG (`min q_adj = 0.1882`)** surviving BH-FDR; all three GPCRs reverse sign (`ADRA1B -0.362`, `ADRA1D -0.404`, `ADRA2C -0.155`), while `ADRA2C` (`p_batch = 0.0032`) and `EBNA1` (`p_batch = 0.0027`, also shifting within patients alone `Jun 14` vs `Jun 18–28`, `MWU p = 0.0244`) show assay-block shifts. Under the strict `<= 2024-06-13` cutoff, `0 / 14` pass (`min q_adj = 0.9979`) and all three GPCRs remain negative (`-0.872`, `-0.432`, `-0.257`).
  - Within patients (`pcCFS n = 22` vs `PCS n = 16`, free of HC batch separation), `5×5` CV AUC is at chance (`0.383–0.493` for the 3 GPCRs; `0.523–0.572` for all 14 proteins), and no GPCR or `TSPYL5` autoantibody correlates with Bell disability (`|r| <= 0.202, p >= 0.103`) or fatigue (`|r| <= 0.155, p >= 0.223`).
- **Remains open (not established by this check):**
  - Because case-control status and Munich `Jun 7–13` assay dates are `99%` collinear (`1` overlapping HC sample in `Jun 14–28`), regression adjustment cannot cleanly separate true disease effects from assay-week drift; only randomized, blinded same-plate re-assay of balanced case/control aliquots with matched storage duration can resolve whether a modest difference exists for `BLRF2` or `TSPYL5`.
  - The `peptide-IgG` sheet does not include an assay run-date column, so plate/batch randomization in the bead array cannot be verified from `DataSheet1.xlsx` alone.

## Specific Questions for Authors / Reviewers

1. **Assay run-date randomization (`p = 1.28e-21`):** Why were `24 / 25` healthy control sera assayed sequentially during `June 7–13, 2024` and `70 / 70` patient sera assayed during `June 14–28, 2024` rather than randomized across plates, and were inter-day bridging controls or plate-normalization factors applied?
2. **Storage-time confounding (`p = 2.17e-17`):** Because `87%–88%` of healthy controls were collected in `2023` versus `0%` of `PCS`/`pcCFS` patients (`2020–2022`), could serum storage duration or freeze-thaw differences contribute to apparent IgG binding shifts?
3. **Lack of GPCR FDR survival & clinical correlation:** Given that `0 / 9` `ADRA1B`/`ADRA1D`/`ADRA2C` pairwise tests survive BH-FDR, `ADRA2C` carries a strong assay-block shift (`p = 0.0032`), and none of the alpha-adrenergic autoantibodies correlate with Bell disability or fatigue severity or separate `pcCFS` from `PCS` (`AUC = 0.38–0.49`), what evidence supports clinical relevance of these GPCR reactivities?

---

## Exact Numbers & Reproduction

| Audit Check (`PMC12491002` `DataSheet1.xlsx`) | Observed Result |
|---|---|
| Munich `protein-IgG` `Jun 7–13` vs `Jun 14–28, 2024` split | **`24/25` (`96.0%`) HC vs `0/70` (`0.0%`) Patients (`Fisher p = 1.28e-21`)** |
| `peptide-IgG` collection-year `2023` vs `<=2022` split | **`26/30` (`86.7%`) HC vs `3/76` (`3.9%`) Patients (`Fisher p = 2.17e-17`)** |
| Pairwise unadjusted BH-FDR `q < 0.05` (`protein-IgG` / GPCRs) | **`0 / 42` (`0 / 9` GPCRs `ADRA1B`, `ADRA1D`, `ADRA2C`)** |
| Adjusted (`Age + 2023 + Assay Block <= Jun 14`) BH-FDR `q < 0.05` | **`0 / 14` (`min q = 0.641`)** `protein-IgG` / **`0 / 12` (`min q = 0.188`)** `peptide-IgG` |
| `ADRA2C` unadjusted vs adjusted + assay-block term | `+0.210 (p = 0.0044)` → **`-0.155 (p = 0.258)`**; **`b_batch = -0.250 (p = 0.0032)`** |
| Within-patient `pcCFS vs PCS` `5×5` CV AUC (zero HC batch confound) | All 14 proteins: **`0.523 / 0.572`**; 3 GPCRs: **`0.383 / 0.493`** |

### Run

```bash
python scheibenbogen-2025-ebv-gpcr-autoantibodies/reproduce.py
# Optional: --cache-dir /path/to/cache
```

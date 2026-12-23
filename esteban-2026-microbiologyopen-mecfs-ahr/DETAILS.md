# Esteban et al. (2026, *MicrobiologyOpen*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13284739` JATS XML (`DOI 10.1002/mbo3.70333`). Public Figshare API (`10.6084/m9.figshare.30278434`) and Wiley/PMC supplementary tables (`Tables A1–A7`) returned HTTP 403 and were not bypassed. Zero Table 1 cells below five or `0/N`, zero small-cell complements, zero `0/N` or `100%` neurocognitive subgroup counts, and zero individual illness-duration ranges are printed.

## 1. Primary AhR Nulls, Culture Dependency & Post-Hoc Neurocognitive Nesting

- **Primary ME/CFS vs Control AhR assays (3 of 3 null):**
  - `H1L6.1c3` luciferase reporter (`n = 50`: 23 ME/CFS, 27 Controls): `F = 0.62, p = 0.42`.
  - Caco-2 `AHRR` qPCR (`n = 46`: 21 ME/CFS, 25 Controls): `F = 0.64, p = 0.43`.
  - Caco-2 `CYP1A1` qPCR (`n = 46`): `F = 0.95, p = 0.34`.
- **Native stool activity:** Methods/Results states *"We were unable to detect AHR agonist activity in either assay using uncultured homogenized and saline-suspended stool samples."* All positive AhR responses came after 24-hour aerobic shaking ex vivo culture in `1% glucose + 1 mM supplemental tryptophan`.
- **Structural nesting of diagnosis inside post-hoc neurocognitive grouping:** Because nearly all or all ME/CFS participants fell in the neurocognitive-symptom subgroup while controls were split across both subgroups (`10` vs `17` in luciferase; `9` vs `16` in qPCR), adding both `Disease` and `Neurocog` to `Y ~ Disease + Neurocog + StorageTime` (whether Type I sequential or Type III partial OLS) estimates `β_Neurocog` almost entirely from symptomatic versus asymptomatic controls, while an unadjusted marginal neurocognitive comparison pools ME/CFS patients with symptomatic controls despite null case–control AhR assays. Stool metabolomics also yielded `0` FDR-significant differences by neurocognitive symptoms (only 4 of 61 uncorrected `p < 0.05` vs 3.05 expected), and alpha/beta microbiome diversity showed no neurocognitive shift.

## 2. Complete Statcheck of Printed `F(df1, df2)` Statistics (8 Discrepancies)

| Reported test (`PMC13284739` XML) | Printed `F(df1, df2)` | Printed `p` | Exact `p` at printed df | Exact `p` if `df1 = 1` | Audit note |
|---|---:|---:|---:|---:|---|
| **`Trp-sub Shannon full LM`** | `F(9, 44) = 3.161` | **`0.0005`** | **`0.00501`** | — | **Exact 10× decimal-shift error** |
| `AhR Luciferase Disease` | `F(3, 46) = 0.62` | `0.42` | `0.6056` | `0.4351` | Model `df1 = 3` printed beside 1-df `p` |
| `AhR AHRR qPCR Disease` | `F(3, 42) = 0.64` | `0.43` | `0.5935` | `0.4282` | Model `df1 = 3` printed beside 1-df `p` |
| `AhR CYP1A1 qPCR Disease` | `F(3, 42) = 0.95` | `0.34` | `0.4252` | `0.3353` | Model `df1 = 3` printed beside 1-df `p` |
| `AhR Luciferase Neurocog` | `F(3, 46) = 5.68` | `0.022` | `0.00214` | `0.0213` | Model `df1 = 3` printed beside 1-df `p` |
| `AhR AHRR qPCR Neurocog` | `F(3, 42) = 5.38` | `0.025` | `0.00317` | `0.0253` | Model `df1 = 3` printed beside 1-df `p` |
| `AhR CYP1A1 Neurocog` | `F(1, 44) = 4.32` | `0.045` | `0.0435` | `0.0435` | `df2 = 44` vs `42` on same `n = 46` Caco-2 set |
| `Trp-sub BC / Jaccard betadisper` | `F(1, 61) = 1.16 / 0.24` | `0.29 / 0.62` | `0.286 / 0.626` | — | Impossible `df2 = 61` for `N = 61` (`df2 = 59`) |
| `Dead cell count full LM` | `F(8, 39) = 1.22` | `0.27` | `0.3133` | — | Minor non-significant discrepancy |

Twelve other printed whole-microbiome and metabolomics F-statistics (`Whole Shannon`, `Pielou`, `Dominance`, `Faith PD`, `Firmicutes:Bacteroidetes`, `Whole Bray–Curtis betadisper`, `Live cell count`, `Phenyllactate`, `Trp-sub Dominance`, `Trp-sub Pielou`) match their printed p-values cleanly.

## 3. Table 1 Arithmetic, Circular ASV Selection & Storage-Time Confounding

- **Table 1 `Female (%)` row-sum error (`n = 32` ME/CFS, `n = 35` Control, `N = 67`):** Prints `47.8%` (ME/CFS) and `52.2%` (Control), which sum to `100.0%` across groups. No integer out of `32` rounds to `47.8%` (`15/32 = 46.88%`, `16/32 = 50.00%`) and no integer out of `35` rounds to `52.2%` (`18/35 = 51.43%`, `19/35 = 54.29%`); the cohort split itself is `32/67 = 47.8%` and `35/67 = 52.2%`.
- **Table 1 denominator mismatches:** Control race percentages divide by `37` rather than `35` (consistent with multi-race entries), and ME/CFS Non-Hispanic (`79.4%`) divides by `34` rather than `32` (`27/34`, yielding a different Fisher exact test from the printed `0.246`).
- **Circular ASV selection & internal text/caption mismatches:** Methods selects 7 tryptophan metabolites based on uncorrected case–control `p < 0.05`, selects 373 ASVs correlated with those 7 metabolites, and tests whether that ASV subcommunity separates cases from controls on the same sample. Methods states `>= 0.01%` relative abundance while Figure 4 caption states `>= 0.1%` (10× difference); Methods retains `77 - 12 = 65` detected metabolites (`61` after variance filtering) while Figure 3 caption states `67` detected.
- **Unpreserved stool storage-time confounding:** Samples were shipped on cold packs for 48 hours without stabilizers, and `storage time` significantly shifted Shannon diversity and all four beta-diversity metrics (`Bray–Curtis p = 0.007`, `Jaccard p = 0.003`, `Weighted UniFrac p = 0.016`, `Unweighted UniFrac p = 0.013`).

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC13284739`:
- Null primary AhR (*Abstract & Discussion*): *"AHR activation did not differ between people with ME/CFS and controls... While this finding does not reveal a feature specific to ME/CFS disease..."*
- Unadjusted diet & medications (*Discussion*): *"we were not able to include diet and medications in our analyses, both of which are likely to vary between patient and control groups."*
- Self-reported diagnosis & symptoms (*Limitations*): *"Participants were assigned status as ME/CFS or controls based on self-report and a symptom survey... our participants were not evaluated by study physician... All symptoms were self-reported, including neurocognitive symptoms..."*
- Unpreserved stool storage effect (*Limitations*): *"Stool samples were collected and shipped without addition of stabilizers or other preservatives... we did find that time between collection and processing (storage time) had an effect on the community."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):
- Enrolled (`32` vs `35`): `MDE80 d = 0.696 SD` | Luciferase (`23` vs `27`): `0.811 SD` | qPCR (`21` vs `25`): `0.848 SD` | Within-control neurocognitive (`10` vs `17`): `1.162 SD`.

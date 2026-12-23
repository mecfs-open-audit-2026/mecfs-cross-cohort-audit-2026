# Choudhury et al. (2026): Early Herpesvirus Peptide IgG and IgA Antibodies in Long COVID

Paper: Choudhury, Burry, Kwon, Yin, Utz, Prestwood et al., *eBioMedicine*
(Aug 27, 2026),
[DOI 10.1016/j.ebiom.2026.106455](https://doi.org/10.1016/j.ebiom.2026.106455)
(`PMC13544345`; N = 207 NIH RECOVER early cohort: 124 Long COVID vs 83
recovered).
Public data: [Zenodo 20821345](https://zenodo.org/records/20821345) (`Figure 4
- IgG data.csv` and `Figure 4 - IgA data.csv`, 207 samples x 87 herpesvirus
and 3 scrambled negative-control peptides). Research use only; not clinical
advice.

**Verdict:** **Confounded** (early `HHV-6` IgA and individual peptide associations with Long COVID) — Long COVID sera bind scrambled negative-control peptides more strongly for IgA (p = 0.019), and minimum-scrambled subtraction leaves background correlated with `HHV-6` and rare `HHV-8` (rho = 0.530).

Median subtraction plus two-sided adjustment drops `HHV-6` IgA to false-discovery rate (FDR) = 0.057, and 0 of 63 IgA peptides pass full-panel Fisher correction; virus-family clustering and borderline `HHV-4` IgA / `HHV-1–3` IgG shifts remain.

## Summary

Choudhury et al. measured serum IgG and IgA binding across linear herpesvirus
peptides in 207 NIH RECOVER participants within 30 days of infection, reporting
elevated early `HHV-6` IgA in people who developed Long COVID. Re-analyzing the
open Zenodo dataset shows that Long COVID samples already have higher IgA
binding to scrambled negative-control peptides (median scrambled p = 0.019;
`IRR 4 5` p = 0.0093). Subtracting only the lowest of the three scrambled
controls leaves residual nonspecific IgA stickiness correlated with `HHV-6`,
`HHV-4`, and rare `HHV-8` (rho = 0.530 with `HHV-6`). Switching to median
scrambled subtraction and two-sided false-discovery correction moves `HHV-6`
IgA above 5% (FDR = 0.057; mean signal Mann-Whitney p = 0.115), and 0 of 63
filtered IgA peptides pass even one-sided Fisher correction once adjusted across
all 63 tested peptides rather than only the 5 plotted in Figure 4F.

## Main findings

Raw IgG binding to the three scrambled controls (`IRR 1 6`, `IRR 4 5`, `IRR 5
11`) does not differ by group (median p = 0.507), but raw IgA is elevated in
Long COVID on `IRR 4 5` (median 1,752 vs 1,402 fluorescence units, p = 0.0093)
and across the median of all three scrambled controls (903 vs 792, p = 0.0191).
After the authors' minimum-scrambled subtraction, sample median scrambled IgA
still correlates with post-subtraction `HHV-6` (Spearman rho = 0.344,
p = 4.0e-7), `HHV-4` (rho = 0.375, p = 2.5e-8), and rare `HHV-8` (rho = 0.380,
p = 1.7e-8), while `HHV-6` tracks `HHV-8` at rho = 0.530 (p = 2.2e-16) and
`HHV-8` itself was detected in the upper tail only in the case group — matching broad IgA
polyreactivity rather than selective viral reactivation.

| Audit check (Zenodo 20821345, N = 207) | Authors' setup (`min_IRR`, 1-sided) | Sensitivity check (`median_IRR`, 2-sided / full panel) |
|---|---|---|
| Scrambled negative controls (IgA) | Subtracted `min_IRR` (p = 0.144) | `IRR 4 5` p = 0.0093; `median_IRR` p = 0.0191 higher in LC+ |
| Residual IgA background (`min_IRR`) | No further adjustment | `median_IRR` vs `HHV-6` rho = 0.344; `HHV-6` vs `HHV-8` rho = 0.530 |
| Virus-level `HHV-6` IgA (63 filtered) | 1-sided perm FDR = 0.012 | `median_IRR` 2-sided FDR = 0.057; mean log-MFI MWU p = 0.115 |
| `HHV-4` IgA / `HHV-1–3` IgG | `HHV-4` IgA 1s FDR = 0.012; IgG = 0.050 | `median_IRR` 2-sided FDR: `HHV-4` IgA 0.039; `HHV-1–3` IgG 0.048 |
| Peptide-level (all 87 / 63 filtered) | Fig 4E–F corrected across 5 plotted only | 0/87 pass 2-sided MWU or Fisher FDR; 0/87 pass `median_IRR` log1p Welch |
| Top IgA peptide (`HHV 6 7`, 1s Fisher) | Top-5 only FDR = 0.039 | Full 63-peptide 1-sided FDR = 0.071 (2-sided FDR = 0.092) |

In Figure 4E–F, false-discovery adjustment ran across only the top five
displayed peptides per isotype. Testing all 87 peptides (and the 63
dispersion-filtered peptides) gives 0 of 87 passing two-sided Mann-Whitney or
upper-tail Fisher correction, 0 of 87 passing `log1p` Welch testing under
median scrambled subtraction, and 0 of 63 IgA peptides passing even one-sided
Fisher correction across the full filtered set. Three disclosed assay limits
also bear on viral attribution: median HPLC peptide purity was 50.1% (mean
51.4%), 8 of 9 `HHV-6` epitopes derive from one protein (`U47`), and RECOVER
tests omitted age adjustment despite sharp age differences between high `HHV-6`
IgG (median 41 yr) and high `HHV-6` IgA responders (median 55 yr).

## What holds up and limits

The authors deserve credit for releasing Zenodo matrices, reporting peptide
HPLC purities, and noting the lack of pre-infection baselines or direct viral
nucleic-acid testing. Unsupervised factorization groups peptides cleanly by
virus family, and `HHV-4` IgA (2-sided `median_IRR` FDR = 0.039) and
`HHV-1/2/3` IgG (FDR = 0.048; 0.094 under `min_IRR`) remain borderline in the
upper tail. Because RECOVER age, sex, and total serum IgA sit under controlled
access, we cannot run age- or IgA-adjusted models, and modest antibody shifts in
a patient subset are not ruled out. No small counts or range ends are printed.

## Questions for the authors

1. Do `HHV-6` IgA and `HHV-1/2/3` IgG upper-tail signals persist after
   adjusting for age, sex, and total serum IgA or median scrambled binding?
2. How many peptides survive false-discovery correction when the Figure 4E–F
   Anderson-Darling test is corrected across all 63 filtered peptides?
3. Why does rare `HHV-8` (KSHV) IgA co-vary so closely with `HHV-6` IgA
   (rho = 0.530) if the signal reflects specific `HHV-6` reactivation?

## Reproduce

Runs in ~4–25 seconds cold (~210 MB peak memory) directly on Zenodo `20821345`. Full
tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python choudhury-2026-recover-hhv6-iga/reproduce.py
# Optional: --cache-dir /path/to/cache  --igg-csv <csv>  --iga-csv <csv>
```

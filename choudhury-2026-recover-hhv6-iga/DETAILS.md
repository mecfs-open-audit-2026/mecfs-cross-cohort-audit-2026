# Detailed Verification Notes: Choudhury et al. (*eBioMedicine*, 2026)

This document records the complete numerical tables recomputed live by
[reproduce.py](reproduce.py) from the open Zenodo `20821345` deposit
(`Figure 4 - IgG data.csv` and `Figure 4 - IgA data.csv`, N = 207 NIH RECOVER
samples: 124 LC+ vs 83 LC-; 87 herpesvirus peptides + 3 scrambled negative
controls `IRR 1 6`, `IRR 4 5`, `IRR 5 11`) for Choudhury et al., *eBioMedicine*
(Aug 27, 2026; `PMC13544345`, DOI `10.1016/j.ebiom.2026.106455`). Zero
participant IDs are printed, and counts between 1 and 4 are masked as `<5`.
Research use only; not clinical advice.

---

## 1. Scrambled Negative Controls and Residual IgA Polyreactivity (`N = 207`)

### Raw Scrambled Control Binding (LC+ n = 124 vs LC- n = 83)

| Control metric | IgG LC+ median | IgG LC- median | IgG MWU p | IgA LC+ median | IgA LC- median | IgA MWU p |
|---|---:|---:|---:|---:|---:|---:|
| `IRR 1 6` | 690.0 | 670.0 | 0.4601 | 768.0 | 718.7 | 0.0740 |
| `IRR 4 5` | 1,551.5 | 1,301.0 | 0.2894 | 1,752.0 | 1,401.5 | 0.0093 |
| `IRR 5 11` | 554.5 | 527.0 | 0.2964 | 650.8 | 558.0 | 0.1095 |
| `min_IRR` (authors' subtraction) | 525.2 | 527.0 | 0.3025 | 554.5 | 512.5 | 0.1441 |
| `median_IRR` (robust control) | 735.0 | 720.0 | 0.5074 | 902.8 | 792.0 | 0.0191 |

### Residual IgA Correlations After Authors' `min_IRR` Subtraction (`N = 207`)

| Pair | Spearman rho | p-value |
|---|---:|---:|
| `median_IRR` vs `HHV-6` (`min_IRR`-subtracted mean) | +0.3437 | 3.96e-07 |
| `median_IRR` vs `HHV-4` (`min_IRR`-subtracted mean) | +0.3753 | 2.53e-08 |
| `median_IRR` vs `HHV-8/KSHV` (`min_IRR`-subtracted) | +0.3797 | 1.67e-08 |
| `median_IRR` vs all-HHV median (`min_IRR`-subtracted) | +0.3361 | 7.37e-07 |
| `HHV-6` vs `HHV-8/KSHV` (`min_IRR`-subtracted) | +0.5299 | 2.20e-16 |
| `HHV-6` vs `HHV-4/EBV` (`min_IRR`-subtracted) | +0.5318 | 1.65e-16 |

---

## 2. Virus-Level Upper-Tail Enrichment (`63` Dispersion-Filtered Peptides, `20,000` Permutations)

Replicating the authors' IgG dispersion filter (`floor = 3,000 MFI`,
`n_pos >= 4`, `Neff >= 20`, `top_share <= 0.15`) retains `63 of 87` peptides
(`HHV-1: 9`, `HHV-2: 6`, `HHV-3: 3`, `HHV-4: 18`, `HHV-5: 17`, `HHV-6: 8`,
`HHV-7: 1`, `HHV-8: 1`). Subject-level scores equal the fraction of retained
peptides exceeding both the pooled 90th percentile and 3,000 MFI.

### IgA Virus-Level Comparison (`MinIRR` Authors vs `MedIRR` Robust)

| Virus (peptides) | `MinIRR` diff (pp) | `MinIRR` any hit (LC+ vs LC-) | `MinIRR` 1s p (FDR) | `MinIRR` 2s p (FDR) | `MedIRR` 1s p (FDR) | `MedIRR` 2s p (FDR) | `MedIRR` mean-log MWU p |
|---|---:|---|---:|---:|---:|---:|---:|
| `HHV_1` (9) | +2.41 | 50/124 vs 28/83 | 0.1760 (0.2011) | 0.3439 (0.3930) | 0.1615 (0.1846) | 0.2999 (0.3427) | 0.4174 |
| `HHV_2` (6) | +6.27 | 37/124 vs 15/83 | 0.0088 (0.0142) | 0.0163 (0.0262) | 0.0168 (0.0337) | 0.0388 (0.0686) | 0.0385 |
| `HHV_3` (3) | +3.53 | 34/124 vs 16/83 | 0.1312 (0.1749) | 0.2368 (0.3157) | 0.1304 (0.1739) | 0.2379 (0.3173) | 0.1090 |
| `HHV_4` (18) | +5.89 | 67/124 vs 34/83 | 0.0025 (0.0116) | 0.0066 (0.0262) | 0.0015 (0.0120) | 0.0049 (0.0392) | 0.0362 |
| `HHV_5` (17) | +4.07 | 56/124 vs 27/83 | 0.0048 (0.0116) | 0.0135 (0.0262) | 0.0142 (0.0337) | 0.0297 (0.0686) | 0.1288 |
| `HHV_6` (8) | +6.38 | 52/124 vs 21/83 | 0.0058 (0.0116) | 0.0129 (0.0262) | 0.0063 (0.0252) | 0.0143 (0.0572) | 0.1146 |
| `HHV_7` (1) | +1.64 | 11/124 vs 6/83 | 0.4434 (0.4434) | 0.7991 (0.7991) | 0.6912 (0.6912) | 1.0000 (1.0000) | 0.2029 |
| `HHV_8` (1) | +8.06 | 10/124 vs 0/83 | 0.0049 (0.0116) | 0.0061 (0.0262) | 0.0256 (0.0410) | 0.0428 (0.0686) | 0.0623 |

### IgG Virus-Level Comparison (`MinIRR` Authors vs `MedIRR` Robust)

| Virus (peptides) | `MinIRR` diff (pp) | `MinIRR` any hit (LC+ vs LC-) | `MinIRR` 1s p (FDR) | `MinIRR` 2s p (FDR) | `MedIRR` 1s p (FDR) | `MedIRR` 2s p (FDR) | `MedIRR` mean-log MWU p |
|---|---:|---|---:|---:|---:|---:|---:|
| `HHV_1` (9) | +6.43 | 43/124 vs 19/83 | 0.0095 (0.0497) | 0.0207 (0.0937) | 0.0073 (0.0272) | 0.0155 (0.0483) | 0.0932 |
| `HHV_2` (6) | +6.54 | 40/124 vs 18/83 | 0.0142 (0.0497) | 0.0272 (0.0937) | 0.0102 (0.0272) | 0.0181 (0.0483) | 0.1424 |
| `HHV_3` (3) | +6.21 | 35/124 vs 13/83 | 0.0186 (0.0497) | 0.0351 (0.0937) | 0.0086 (0.0272) | 0.0167 (0.0483) | 0.1490 |
| `HHV_4` (18) | +3.30 | 58/124 vs 33/83 | 0.0958 (0.1916) | 0.1859 (0.3719) | 0.1273 (0.2547) | 0.2456 (0.3929) | 0.2798 |
| `HHV_5` (17) | +1.91 | 45/124 vs 29/83 | 0.2508 (0.4013) | 0.4865 (0.6486) | 0.2940 (0.4456) | 0.5727 (0.7335) | 0.6537 |
| `HHV_6` (8) | -0.16 | 37/124 vs 29/83 | 0.5404 (0.6176) | 0.9654 (0.9654) | 0.5082 (0.5808) | 1.0000 (1.0000) | 0.3070 |
| `HHV_7` (1) | -5.19 | 10/124 vs 11/83 | 0.9254 (0.9254) | 0.2437 (0.3899) | 0.9254 (0.9254) | 0.2443 (0.3929) | 0.1116 |
| `HHV_8` (1) | +2.86 | 14/124 vs 7/83 | 0.3353 (0.4470) | 0.6421 (0.7338) | 0.3342 (0.4456) | 0.6418 (0.7335) | 0.3143 |

---

## 3. Peptide-Level Full-Panel (`87` & `63`) vs Top-5 Displayed-Only BH-FDR

- **Full-panel IgG (`min_IRR`):** `0/87` pass 2-sided MWU, `log1p` Welch,
  2-sided upper-tail Fisher, or 1-sided Fisher FDR < 0.05 (`2/63` pass 1-sided
  Fisher across the 63 filtered peptides; `0/87` pass MWU or `log1p` Welch
  under `MedIRR`).
- **Full-panel IgA (`min_IRR`):** `0/87` (and `0/63`) pass 2-sided MWU, 2-sided
  upper-tail Fisher, or 1-sided upper-tail Fisher FDR < 0.05 (`4/87` and `3/63`
  non-HHV-6 peptides pass `log1p` Welch under `min_IRR`, dropping to **`0/87`**
  under `MedIRR` subtraction).

### Top 5 Dispersion-Filtered Peptides by `iDeltaQ` (80–97% Quantiles, Counts 1–4 Masked)

| Isotype & rank | Peptide (virus) | Top 10% & >3k hits (LC+ vs LC-) | 2-sided MWU p (FDR63) | 1-sided Fisher p | Displayed-5 1s FDR | Proper 63-pep 1s FDR | Proper 63-pep 2s FDR |
|---|---|---|---:|---:|---:|---:|---:|
| IgG #1 | `HHV 2 3` (`HHV_2`) | 16 vs 5 | 0.2436 (0.6807) | 0.0826 | 0.0826 | 0.3062 | 0.5847 |
| IgG #2 | `HHV 2 4` (`HHV_2`) | 19 vs <5 | 0.0953 (0.6665) | 0.0015 | 0.0075 | 0.0471 | 0.0618 |
| IgG #3 | `HHV 1 5` (`HHV_1`) | 17 vs <5 | 0.1787 (0.6665) | 0.0293 | 0.0488 | 0.2308 | 0.4569 |
| IgG #4 | `HHV 5 19` (`HHV_5`) | 17 vs <5 | 0.6267 (0.7887) | 0.0293 | 0.0488 | 0.2308 | 0.4569 |
| IgG #5 | `HHV 1 6` (`HHV_1`) | 16 vs 5 | 0.2403 (0.6807) | 0.0826 | 0.0826 | 0.3062 | 0.5847 |
| IgA #1 | `HHV 6 6` (`HHV_6`) | 16 vs 5 | 0.0707 (0.1385) | 0.0826 | 0.1377 | 0.1866 | 0.3428 |
| IgA #2 | `HHV 6 7` (`HHV_6`) | 18 vs <5 | 0.0232 (0.0766) | 0.0079 | 0.0393 | 0.0708 | 0.0921 |
| IgA #3 | `HHV 6 2` (`HHV_6`) | 15 vs 6 | 0.1865 (0.2610) | 0.1844 | 0.2305 | 0.3057 | 0.5779 |
| IgA #4 | `HHV 4 19` (`HHV_4`) | 16 vs 5 | 0.0725 (0.1385) | 0.0826 | 0.1377 | 0.1866 | 0.3428 |
| IgA #5 | `HHV 4 11` (`HHV_4`) | 14 vs 7 | 0.0264 (0.0793) | 0.3370 | 0.3370 | 0.4621 | 0.8039 |

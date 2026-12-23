# Petrov, Murdjeva, Maes et al. (2025, *Biomedicines*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` from `PMC12730569` JATS XML (`DOI 10.3390/biomedicines13123001`) and MDPI supplementary PDF (`biomedicines-13-03001-s001.zip` -> `biomedicines-3962999-supplementary.pdf`, Table S1). No participant-level measurements are deposited. No small counts or range ends are printed.

## 1. Cytokine Assay Detection-Limit Audit (`Table S1`, BD CBA Kit `#560484`)

Methods 2.6 states *"All values below the OOR were calculated as LOD/2."* Comparing Section 3.2 ME/CFS medians/IQRs and Abstract Long COVID medians directly against `Table S1` manufacturer LODs:

| Cytokine | `Table S1` LOD (pg/mL) | `LOD / 2` | CFS median (`Q1–Q3`) | CFS median `< LOD`? | `Q1 == LOD/2`? | `Q3 <= LOD`? | LC median (Abstract) |
|---|---:|---:|---:|:---:|:---:|:---:|---|
| `IL-2` | `2.6` | `1.30` | `1.38` (`1.30–2.65`) | **Yes** | **Yes** | No | Unreported |
| `IL-4` | `4.9` | `2.45` | `3.72` (`2.45–5.57`) | **Yes** | **Yes** | No | **`3.45` (`< LOD`)** |
| `IL-6` | `2.4` | `1.20` | `3.35` (`2.36–6.77`) | No | No (`Q1 < LOD`) | No | `4.04` (`>= LOD`) |
| `IL-10` | `4.5` | `2.25` | `2.29` (`2.05–3.01`) | **Yes** | No (**`Q1 < LOD/2`**) | **Yes (`>= 75% <= LOD`)** | **`2.25` (`== LOD/2`)** |
| `TNF` | `3.8` | `1.90` | `2.64` (`1.90–7.47`) | **Yes** | **Yes** | No | **`2.50` (`< LOD`)** |
| `IFN-γ` | `3.7` | `1.85` | `2.55` (`1.85–3.70`) | **Yes** | **Yes** | **Yes (`>= 75% <= LOD`)** | Unreported |
| `IL-17A` | `18.9` | `9.45` | `13.75` (`10.19–36.51`) | **Yes** | No | No | Unreported |

Healthy-control pg/mL medians are not given as numbers in tables or text (Figure 2 shows individual values as points). Medians below the detection limit weaken statements about concentration without excluding a rank difference, which would require the numeric control values. Table 4 reports MFI-based composite z-scores, which remain continuous below LOD yet still reflect fluorescence below the theoretical LOD (`mean + 2 SD` of `0 pg/mL` blank).

## 2. Impossible Table 2 Mean Ages, Age/Sex Confounding & Prism Confidence-Level Check

In every group (`HC = 70`, `CFS = 65`, `LC = 54`), Table 2's overall mean age exceeds **both** the male and female subgroup means reported in Section 2.1:

| Group (`N`) | Section 2.1 Male (`n`, mean ± err) | Section 2.1 Female (`n`, mean ± err) | Exact weighted mean (yr) | Max subgroup mean (yr) | Table 2 printed (`Mean ± SD`) | Excess above BOTH subgroups |
|---|---:|---:|---:|---:|---:|---:|
| `HC` (`70`) | `27`, `25.41 ± 1.68` | `43`, `30.69 ± 2.12` | `28.65` | `30.69` | **`31.60 ± 9.6`** | **`+0.91 yr`** (`+2.95` above weighted) |
| `CFS` (`65`) | `20`, `39.94 ± 2.80` | `45`, `42.33 ± 1.79` | `41.59` | `42.33` | **`45.19 ± 13.4`** | **`+2.86 yr`** (`+3.60` above weighted) |
| `LC` (`54`) | `11`, `41.94 ± 2.39` | `43`, `48.61 ± 1.84` | `47.25` | `48.61` | **`51.20 ± 10.6`** | **`+2.59 yr`** (`+3.95` above weighted) |

- **Age & sex confounding (`Table 2`):** `CFS - HC = +13.59 yr` (`d = 1.17`) and `LC - HC = +19.60 yr` (`d = 1.95`), as the authors state; `LC - CFS = +6.01 yr` (`Welch t = 2.73, p = 0.0073`, contradicting Section 3 `"comparable"`). In our own two-group test, `LC (79.6% F) vs HC (61.4% F)` gives `OR = 2.45, exact Fisher p = 0.0325` (the article writes *"Distribution in terms of sex between the three groups was comparable"*) and sex is omitted from ANCOVA.

**GraphPad Prism `Actual Confidence Level` check (`Tables 3–5`):**
Comparing each table's printed median confidence level against the exact nonparametric coverage expected for the stated group sizes (`70`, `65`, `54`) gives **8 of 9 mismatches**:

| Table | Group (printed `N`) | Match to expected nonparametric coverage for stated `N`? | Note |
|---|---|---|---|
| `Table 3` (Flow) | `HC` (`70`) | **Mismatch** | Printed level is identical to `CFS` despite different group sizes |
| `Table 3` (Flow) | `CFS` (`65`) | **Mismatch** | Printed level is identical to `HC` despite different group sizes |
| `Table 3` (Flow) | `LC` (`54`) | Exact match | Consistent with stated `N` |
| `Table 4` (Cytokine MFI) | `HC` (`70`) | **Mismatch** | Printed level does not fit stated `N` |
| `Table 4` (Cytokine MFI) | `CFS` (`65`) | **Mismatch** | Requires an analyzed size strictly larger than stated `N` |
| `Table 4` (Cytokine MFI) | `LC` (`54`) | **Mismatch** | Printed level does not fit stated `N` |
| `Table 5` (Scales) | `HC` (`70`) | **Mismatch** | Printed level does not fit stated `N` |
| `Table 5` (Scales) | `CFS` (`65`) | **Mismatch** | Printed level does not fit stated `N` |
| `Table 5` (Scales) | `LC` (`54`) | **Mismatch** | Requires an analyzed size strictly larger than stated `N` |

## 3. Contradictions, Opposite-Sign Correlations & Table 7 BH-FDR (`0 / 18`)

- **`IFN-γ` self-contradiction (`Section 3.2`):** Reports ME/CFS `IFN-γ` *"was significantly lower compared to LC"*, followed one sentence later by *"Again, no significant differences were found between CFS and LC patients."*
- **Opposite-sign correlations between ME/CFS (`n = 65`) and Long COVID (`n = 54`):**
  - `CD8+ vs IL-6`: `r = +0.28` (`Table 6`) vs `r = -0.31` (`Table 9`) -> Fisher `Z = +3.22`, `p = 0.00129`.
  - `B cells vs HAMA`: `r = -0.17` (`Table 7`) vs `r = +0.28` (`Table 8`) -> Fisher `Z = -2.43`, `p = 0.0151`.
  - `B cells vs HAMD`: `r = -0.13` (`Table 7`) vs `r = +0.32` (`Table 8`) -> Fisher `Z = -2.45`, `p = 0.0145`.
- **Missing p-values & `BH-FDR` sensitivity (`Tables 7–8`):** Tables 6–9 omit all p-values and FDR q-values. Across all 18 cells of `Table 7` (`CFS, n = 65`), 8 cells are marked significant (`-0.25` to `-0.33`), yet **0 of 18 survive 5% BH-FDR when all 18 are pooled**: `NK–FF (-0.33, p = 0.0073 -> q = 0.0762)`, `Lymphocytes–FF (-0.31, p = 0.0119 -> q = 0.0762)`, `T cells–FF (-0.29, p = 0.0191 -> q = 0.0762)`, `NK–HAMA (-0.29, p = 0.0191 -> q = 0.0762)`, `CD4–FF (-0.28, p = 0.0239 -> q = 0.0762)`, `CD8–HAMD (-0.27, p = 0.0296 -> q = 0.0762)`, `B cells–FF (-0.27, p = 0.0296 -> q = 0.0762)`, `T cells–HAMD (-0.25, p = 0.0446 -> q = 0.1003)`. Methods specifies adjusting *"separately for each family of related tests"* without naming a family for Table 7; taking the fatigue scale's 6 tests as one family instead leaves 5 of 6 passing (`q = 0.036`\* across those 5). In `Table 8` (`LC, n = 54`), `IL-2 vs HAMA` (`r = -0.27`) has raw `p = 0.0483`, which fails BH-FDR for any `m >= 2`.
- **Additional reporting slips:** Section 2.2 states HC absence of SARS-CoV-2 was *"confirmed by positive PCR/anti-SARS-CoV-2 IgG"*; Section 3.4 gives HAMD `p = 0.037` vs Table 5 `0.038`; Discussion discusses `"increased CD4+/CD8+ ratio"` and `"qSUM z-score"` correlations absent from Results.

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC12730569`:
- Younger controls, cross-sectional design, subgroup power & assay variability: *"First, the control group was younger than the patient groups, which may have influenced immune parameters despite statistical adjustments for age. Second, the cross-sectional design precludes any conclusions about causality... Third, although most comparisons were adequately powered, the sample sizes for some subgroup analyses, such as ME/CFS versus LC, were relatively small... We also acknowledge that laboratory assay variability may have influenced some biomarker measurements."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`):
- `CFS (65) vs HC (70)`: `MDE80 d = 0.486 SD` | `LC (54) vs HC (70)`: `0.511 SD` | `CFS (65) vs LC (54)`: `0.520 SD`.
- Correlations `|r|`: `CFS (n = 65)` -> `0.342` (`0.452` Bonf-18) | `LC (n = 54)` -> `0.373`.

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.

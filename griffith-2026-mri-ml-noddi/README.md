# Griffith University / NCNED (Dec 2026) — Structural MRI ML (`PMC13873781`) & NODDI MRI Audit

- **Publications:**
  - **Part A (Dec 2, 2026):** Huynh et al., *Frontiers in Neurology* 2026, DOI [`10.3389/fneur.2026.1906190`](https://doi.org/10.3389/fneur.2026.1906190) ([`PMC13873781`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13873781/)) — *"Assessment of supervised machine learning approaches for distinguishing ME/CFS from healthy controls using MRI-derived brain features"* (`AUC = 0.86`).
  - **Part B (Dec 18, 2026):** Singh et al., *Frontiers in Neuroscience* 2026, DOI [`10.3389/fnins.2026.1986467`](https://doi.org/10.3389/fnins.2026.1986467) — *"Neurite orientation dispersion and density imaging reveals brain microstructural alterations in ME/CFS and long COVID"*.
- **Public Upstream Data (Live-Downloaded by `reproduce.py`):** Full-text JATS XML + `Data_Sheet_1.docx` of `PMC13873781` (NCBI PMC OA S3 / E-utilities) and Frontiers NLM XML of Singh et al. (`10.3389/fnins.2026.1986467/xml/nlm`). Neither study deposited raw MRI features or analysis code.

**Bottom line:**
- **Part A (`Huynh`, `PMC13873781`):** Severe baseline Sex (`71.7%` vs `34.3%` F, **`OR = 4.85, p = 1.74 × 10⁻⁶`**) and Age (`45.12` vs `39.85 y`, **`p = 0.0065`**) imbalance alone yields **Zero-Biology `Sex + Age AUC = 0.738 [0.665–0.811]`** (`Sex` alone `0.687`, `Age` alone `0.620`; Scanner `p = 0.533` is minor) — and passing `age` and `sex` as biological covariates (`mod`) to **CovBat *preserves* rather than removes** demographic morphology! Compounding this, running 3-stage supervised feature selection (`279 → 26`) across all 10 outer folds leaks 100% of labels: simulating their exact pipeline (`N = 173, p = 279`) on **pure white noise** yields **`Leaked LR AUC = 0.867` / `SVM = 0.857`** vs leak-free **`0.489` / `0.492`** (**`+0.37` pure leakage inflation, matching their published `0.86` with zero biological signal!**), and adding CovBat-preserved Table 1 Sex+Age morphology hits **`0.898` / `0.892`**. `Data_Sheet_1.docx` also discloses post-hoc hyperparameter search-space narrowing (`SVM C ∈ [10⁻¹·⁸, 10⁻¹·⁷]`, a `0.10` log₁₀-decade sliver), while Table 5 exhibits a `Testing > Validation` AUC paradox across 4/5 models.
- **Part B (`Singh`, `10.3389/fnins.2026.1986467`):** Exact 4-decimal recomputation confirms they applied Benjamini–Hochberg FDR **only to the `m = 11` pre-filtered `p < 0.05` clusters** — an adjustment applied solely to rows already filtered at `p < 0.05` cannot reject any. The two ME/CFS vs HC clusters are **fragile under broader family-size correction across maps**: BH over the `18` directional maps named in the paper keeps both (`q = 0.013` and `0.036`), the first drops at `m = 25` (`q = 0.050`), and both drop at `m = 70` (`q = 0.050` / `0.140`), `m = 100` (`q = 0.071` / `0.200`), or Bonferroni over `18` maps (`0.090` / `0.288`). Unsmoothed (`FWHM = 0 mm`) `2 mm³ → 1 mm³` trilinear resampling violates SPM12 RFT smoothness assumptions and inflates voxel counts **`8×`** (`69–99` `1 mm³` voxels = **`8.6–12.4` native acquisition voxels** on the cortical CSF boundary where HC `FWF` reaches `0.51`). Tables contain **impossible 95% CIs** (`Right amygdala` mean `0.54 ± 0.04` sitting on its own upper CI bound `[0.50, 0.54]`, `Left pons` `0.70` on `[0.67, 0.70]`), **`0` mentions of BMI or head motion**, `+9.42 y` older LC (`p = 0.0136`), and `0` FDR-surviving clinical correlations.

---

## Live-Reproduced Findings (`python griffith-2026-mri-ml-noddi/reproduce.py`)

### Part A — Huynh et al. (`PMC13873781`): Confounding, CovBat Reversal & `+0.37` Selection Leakage

| Zero-Biology / Simulation Scenario (`N = 173`: `106` ME/CFS vs `67` HC) | Key Live-Computed Metric |
|---|---|
| **Table 1 Sex alone** (`76/106` vs `23/67` F; `OR = 4.85, p = 1.74e-6`) | Zero-biology `AUC = 0.6868 [0.6084–0.7653]` |
| **Table 1 Age alone** (`45.12 ± 12.39` vs `39.85 ± 12.11 y`; `p = 0.0065`) | Zero-biology `AUC = 0.6195 [0.5356–0.7034]` |
| **Table 1 `Sex + Age` combined** (preserved by CovBat `mod`!) | Zero-biology **`AUC = 0.7381 [0.6652–0.8110]`** |
| **Pure White Noise (`p = 279`, 10 MC reps, exact 3-stage leakage)** | **Leaked `LR = 0.8674 ± 0.0237`, `SVM = 0.8572`** vs Leak-free `0.4889` / `0.4920` (**`+0.3785` / `+0.3652` bias**) |
| **Zero ME/CFS + CovBat-Preserved Sex & Age MRI Proxy (`p = 279`)** | **Leaked `LR = 0.8978 ± 0.0156`, `SVM = 0.8922`** vs Leak-free `0.5983` / `0.6021` (**`+0.2994` / `+0.2900` bias**) |
| **Data_Sheet_1.docx hyperparameter narrowing** | Verbatim `"narrower, feature-specific search ranges"` + SVM `C ∈ [10⁻¹·⁸, 10⁻¹·⁷]` (`0.10` log₁₀-decade) |

### Part B — Singh et al. (`10.3389/fnins.2026.1986467`): Pre-Filtered BH-FDR, `8×` Voxel Inflation & Impossible CIs

| Family Size / Correction Applied to All `11` Reported Clusters | Total Survivors (`< 0.05`) | `ME/CFS vs HC` Survivors |
|---|---:|---:|
| **Published Pre-Filtered BH (`m = 11` only)** — *exact 4-decimal reproduction* | `11 / 11` *(cannot remove `p < 0.05` rows)* | `2 / 2` (`q = 0.008, 0.022`) |
| **BH across `m = 18` directional maps** (`3` NODDI metrics × `6` contrasts) | `8 / 11` | `2 / 2` (`q = 0.013, 0.036`) |
| **BH across `m = 25` (first breakpoint)** / `m = 36` (`2` clusters/map) | `7 / 11` (`R Precentral q = 0.050 / 0.072`) | `1 / 2` |
| **BH across `m = 70` (second breakpoint)** / `m = 100` / Bonferroni (`m = 18`) | **`4 / 11`** | **`0 / 2`** (`L SMA q = 0.050 / 0.071 / 0.090`; `R Precentral q = 0.140 / 0.200 / 0.288`) |

*(Note: The three Long COVID brainstem NDI clusters survive all family sizes tested above; the two ME/CFS vs HC clusters are fragile under broader family-size correction across maps rather than universally eliminated at `m = 18`.)*

- **Voxel inflation & unsmoothed RFT:** `69–99` reported `1 mm³` voxels correspond to **`8.6–12.4` native `2 mm³` acquisition voxels** with `"No additional spatial smoothing"` (`FWHM = 0 mm`).
- **Impossible 95% CIs:** `Right amygdala` ME/CFS (`0.54 ± 0.04`) reports CI `[0.50, 0.54]` (exact parametric 95% CI `[0.527, 0.553]`); `Left pons` ME/CFS (`0.70 ± 0.03`) reports `[0.67, 0.70]` (exact `[0.690, 0.710]`).
- **Winner's-curse simulation (`n = 19 vs 32`, `M = 2,000` independent loci, `p < 0.001`):** pure null (`true d = 0.0`) yields `mean selected d = 1.04` (`95th pct peak = 1.27`), and modest `true d = 0.4–0.6` yields `median peak d = 1.53–1.77` (`95th pct = 1.79–1.98`).

---

## Run

```bash
python griffith-2026-mri-ml-noddi/reproduce.py
# Optional: --n-rep 25  (default 10 runs in ~45 seconds)
```

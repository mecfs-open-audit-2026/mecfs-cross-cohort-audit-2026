# ENSANUT 2022 Adapted PASC / PEM Score Audit

Standalone public forensic audit of the post-exertional malaise (PEM) proxy and disability regression in the Mexican National Health and Nutrition Survey (ENSANUT 2022) Long COVID study (Bello-Chavolla et al., *Lancet Regional Health – Americas* 2024, [`PMC10847769`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10847769/); public analysis script [`oyaxbell/pasc_ensanut`](https://github.com/oyaxbell/pasc_ensanut/blob/d01f78e0d3bcb7b08b7cc6a5df16234caa610826/PACS_Omar.R); raw survey tables from the public [INSP ENSANUT 2022 portal](https://ensanut.insp.mx/encuestas/ensanutcontinua2022/descargas.php)).

> **Honest Scope Note:** This audit concerns **only** the circular ENSANUT 2022 PEM proxy adaptation and its validation regression against self-care incapacity (`Q12.16`). It does **not** evaluate the original RECOVER instrument, does **not** claim symptoms are unrelated to disability, and leaves a **real residual association** in the broader sample with known self-care answers (`n = 2,890`, adjusted modified Poisson **`RR = 1.67 [1.29, 2.18]`** after removing the direct self-care entry). Note also that the published `RR = 3.16 [2.09, 4.79]` appears in the Results text accompanying Figure 5 (additional model with the score predictor); Figure 5B itself plotted the separate model without that predictor.

## Mechanism

The ENSANUT 2022 household questionnaire ([`Cuestionario_Hogar_ENSANUT_2022.Cuestionarios.pdf#page=24`](https://datos-abiertos.insp.mx/encuestas/ENSANUT_2022/SALUD/Cuestionario_Hogar_ENSANUT_2022.Cuestionarios.pdf#page=24)) lists lingering symptoms (`Q12.13`), asks duration (`Q12.15`), and asks whether symptoms prevented independent self-care such as bathing or dressing (`Q12.16`); it contains **no question about exertional worsening**. In [`PACS_Omar.R#L260-L271`](https://github.com/oyaxbell/pasc_ensanut/blob/d01f78e0d3bcb7b08b7cc6a5df16234caa610826/PACS_Omar.R#L260-L271), the 7-point PEM proxy in a 12-point score is set to `1` if the respondent answered yes to self-care incapacity (`Q12.16 == 1`) **or** reported both fatigue and difficulty concentrating (`B` and `S`). The resulting `score >= 12` indicator is then regressed back onto the same `Q12.16` self-care outcome ([`PACS_Omar.R#L1796-L1797`](https://github.com/oyaxbell/pasc_ensanut/blob/d01f78e0d3bcb7b08b7cc6a5df16234caa610826/PACS_Omar.R#L1796-L1797)).

## Key Reproduced Findings

1. **Classification dependence across `24,434` adults (`5,211` diagnosed COVID-19):**
   - Of **`541`** adults positive on the 7-point proxy, **`424`** qualified via `Q12.16` self-care incapacity alone, **`84`** via fatigue + cognitive symptoms alone, and **`33`** via both (**`81.8%`** survey-weighted via `Q12.16`).
   - Removing only the direct `Q12.16 -> 7 pts` route (retaining all symptom weights including 7 points for fatigue + cognitive symptoms) drops **`133/445`** score-positive classifications (**`28.3% [22.5%, 34.1%]`** survey-weighted; adult prevalence `1.91% -> 1.37%`; diagnosed `8.68% -> 6.22%`; longer/ongoing `9.63% -> 7.33%`), including **`133/212`** (**`62.3% [54.0%, 70.6%]`** weighted) of disabled score-positives.

2. **Published disability regression collapse (`n = 574`, `82` events):**
   - Within the exact `n = 574` adult-interview regression subset, **`120`** respondents have subtotals `5–11` without fatigue+cognitive symptoms, so crossing `>= 12` is algebraically identical to having the outcome (`Q12.16 == 1`). Consequently, **`14/21`** disabled score-positive respondents qualified **only** via disability itself (score-positive group falls from `54` to `40`).
   - **Weighted log-binomial GLM** (10 published covariates, normalized adult weights):
     - Published score: **`RR = 3.16 [2.09, 4.79]`** in R default 25-iteration IRLS (`3.15 [2.08, 4.77]` in Python QR-IRLS; non-converged at boundary `max p = 1.0000`), exact KKT-verified constrained MLE **`RR = 3.191`** (`1` active boundary constraint).
     - Without direct `Q12.16` entry: **`RR = 1.19 [0.55, 2.59]`** (converged in 9 iterations; constrained MLE **`1.192`**, `0` active constraints). Without the entire 7-point proxy: **`RR = 1.36 [0.62, 2.97]`** (constrained MLE **`1.361`**).
   - **Modified Poisson (log link, `296` PSU clusters):** **`RR = 3.13 [1.87, 5.25]`** -> **`1.22 [0.52, 2.86]`** (paired ratio **`2.57 [1.29, 5.14]`**; without entire proxy **`1.40 [0.58, 3.36]`**).

3. **Broader survey samples & threshold-free discrimination (AUC):**
   - **Known self-care answer (`n = 2,890`, household survey design):** adjusted modified Poisson drops from **`4.53 [3.65, 5.63]`** to **`1.67 [1.29, 2.18]`** (paired ratio **`2.71 [2.20, 3.33]`**); continuous-score weighted AUC drops from **`0.878`** to **`0.554`** (`-32.4 pp [29.4, 35.3]`; simple equal symptom count `0.624`).
   - **Longer or ongoing symptoms (`n = 1,050`):** adjusted modified Poisson drops from **`3.42 [2.29, 5.09]`** to **`1.54 [0.84, 2.82]`** (paired ratio **`2.22 [1.44, 3.44]`**); continuous-score weighted AUC drops from **`0.858`** to **`0.481`** (`-37.7 pp [32.1, 43.4]`; equal symptom count `0.555`).

## Usage

```bash
# Download official INSP ENSANUT 2022 CSV archives (~3 MB total) and run audit (~5 s):
python reproduce.py --download

# Or run offline against previously downloaded official archives:
python reproduce.py --data-dir /path/to/ensanut2022_zips
```

All outputs are computed directly from the two official INSP CSV zip files (`integrantes_ensanut2022_w.csv.csv.zip` and `ensadul2022_entrega_w.csv.csv.zip`) with zero hardcoded fallback results and zero participant identifiers printed.

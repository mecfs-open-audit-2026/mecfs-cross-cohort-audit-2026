# Kodama, Nakata, Teramukai, Fukushima et al. (2026, *Nutrients*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC12899809` XML (`DOI 10.3390/nu18030521`), the MDPI supplementary tables PDF (`nutrients-18-00521-s001.zip`), and the live Japan MHLW/NIPH clinical-trial registry record (`jRCTs041240135`). No individual-level participant data are deposited. Zero raw IDs, zero per-clinic or arm-by-clinic `< 5` counts (or subtraction pairs), zero `< 5` event/discontinuation numerators, and zero rare adverse-event or symptom cells are printed.

## 1. Author Disclosures vs. Independent Registry & Trial Audit

| Audit item | Paper (`PMC12899809`) statement or disclosure | Independent verification (`reproduce.py` + `jRCTs041240135`) | Assessment |
|---|---|---|---|
| Prospective registration & summary math | Registered `jRCTs041240135`; CMH `p < 0.001`; 8 Table 3 Fisher tests; `739`/`638` screening symptoms | Registered `2024-12-02` vs first enrollment `2024-12-06`; planned power `80.70%` at `n = 40/arm`; CMH `p = 0.00011` (`0.00033` CC); all 8 Table 3 Fisher tests (`6/8` `BH q < 0.05`) and Table S2 sums (`739`/`638`, `61.3%`/`90.0%` persistence) verify cleanly | Prospective registration and printed arithmetic verify cleanly |
| Week-12 secondary endpoints (`jRCTs041240135`) | Methods 2.1 lists Week-12 Performance Status and serum albumin and promises *"the secondary endpoints evaluable at 12 weeks"*; Limitations defers PS to Week 24 | Live `jRCTs041240135` lists both `(5) Change from screening in Performance status at 12 weeks` and `(6) Change from screening in serum albumin level at 12 weeks`; neither appears in Results, Tables 1–4, or SI | Two pre-registered Week-12 secondary endpoints omitted |
| Multi-component bundle & comparator | Framed as vitamin D replacement therapy | Active arm bundled `alfacalcidol 1 µg/d + cholecalciferol 25 µg/d + diet + sun exposure + physician-directed exercise therapy` vs `alfacalcidol 1 µg/d` + general advice (`alfacalcidol` bypasses hepatic 25-hydroxylation and does not raise `25(OH)D`) | Cannot isolate vitamin D3 from behavioral co-interventions |
| Single-site dominance & open-label bias | Section 5 discloses open-label observer/expectancy bias, `83.5%` Kodama Clinic share, external-site `-3.3 (-12.4, +5.7)`, simple symptom-count limit, and JSVRC crowdfunding | `71 / 85` (`83.5%`) enrolled at lead author's clinic vs `14 / 85` (`16.5%`, fewer than five controls) across 4 external sites combined (null `-3.3`, `95% CI -12.4 to +5.7`, implied `t ~ -0.79, p ~ 0.44`; implied lead-clinic diff `~ -6.05`) | Unblinded subjective checklist dominated by one clinic; external sites null |
| Eligibility, attrition & Table 4 Cox model | CCC ME/CFS cohort; `91` randomized -> `85` FAS -> `80` W12; 6-predictor stepwise Cox model | Table 1 control `"Days since onset"` minimum is **`3 days`** (`3–1490` vs `211–1284`), violating 6-month CCC and 3-month PASC criteria; registry lists only one generic investigator-discretion exclusion; `6` post-randomization exclusions (`9.3%` Ctrl vs `4.2%` Int); baseline IBS `23.9%` vs `48.7%` (`p = 0.023`); Cox fits `6` predictors to `17` total events (`EPV = 2.83`, fewer than five control events) | Eligibility violation, post-randomization exclusions, and severe Cox overfitting |

Verbatim author disclosures credited:
- Open-label bias (Section 5): *"Because this study employed an open-label design, the effects of placebo response, observer bias, expectancy effects, and reporting bias cannot be completely excluded, and these factors may have influenced the results, potentially inflating perceived benefits."*
- Single-site dominance & external-site sensitivity (Section 5): *"Furthermore, with 83.5% of participants enrolled from a single site (Kodama Hospital/Kodama Clinic), the effects of enrollment bias and site-specific observer bias cannot be completely excluded. ... Although no statistically significant difference was observed in this subgroup (n = 14), a trend toward improvement was noted (between-group difference −3.3 [95% CI: −12.4, 5.7])."*
- Symptom-count limit & exploratory secondary tests (Sections 2.6 & 5): *"All p-values, except for the primary analysis of the primary endpoint, are exploratory in nature."* / *"Another limitation of this study is the use of a simple symptom count as the primary endpoint, which does not directly reflect symptom severity or quality of life (QOL)."*
- Funding (`<funding-group>`): *"This study was funded by the Japanese Society for Vaccine Related Complications, which raised funds through crowdfunding via Congrant (Campaign ID: 14267)."*

## 2. Live Registry `jRCTs041240135` Endpoint Reconciliation

| Pre-registered `jRCTs041240135` Outcome | Evaluable at Week 12? | Status in `PMC12899809` |
|---|:---:|---|
| Primary: Change from screening in number of ME/CFS symptoms at 12 weeks | Yes | Reported (Section 3.3, Figure 2: `-6.7` vs `-1.2`, diff `-5.6`) |
| Secondary (1): `<8` ME/CFS symptoms at 12 weeks | Yes | Reported (Table 2; CMH `p = 0.00011` / `0.00033` CC) |
| Secondary (2): Change in ME/CFS symptoms at 24 weeks | No (Week 24) | Deferred to Week-24 report |
| Secondary (3–4): `25(OH)D` change (Week 12 / 24) | Yes (Week 12) | Reported (Figures 3 and 7) |
| **Secondary (5): Change in Performance Status at 12 weeks** | **Yes** | **Omitted from Results/Tables** (Limitations defers PS to Week 24) |
| **Secondary (6): Change in serum albumin level at 12 weeks** | **Yes** | **Completely omitted** from Results, Tables, SI, and Limitations |

Registry dates confirmed live from `rctportal.mhlw.go.jp`: registered `2024-12-02`, first enrollment `2024-12-06` (prospective registration verified; manuscript text lists enrollment start as `2 December 2024`).

## 3. Table 2 CMH, Sensitivity Analyses, and Table 3 Verification

- **Table 2 (`N = 80` completers):** Stratified CMH `chi2 = 14.88, p = 0.00011` (continuity-corrected `chi2 = 12.87, p = 0.00033`, Mantel–Haenszel pooled `OR = 21.82`). Non-responder imputation sensitivity: `FAS (N = 85)` Fisher `p = 0.00021`; `SAF (N = 91)` Fisher `p = 9.95e-5`; extreme worst-case `SAF` (all missing intervention = non-responder, all missing controls = responder) Fisher `p = 0.0486`.
- **Table 3 (`8` ME/CFS diagnostic criteria; percentages and exact Fisher + BH-FDR `q`):**

| Diagnostic Criterion | Intervention Improved (%) | Control Improved (%) | Exact Fisher `p` | Printed `p` | `BH q` (`8` tests) |
|---|---:|---:|---:|---:|---:|
| Pathological fatigue | `23.9%` | `2.6%` | `0.00487` | `0.005` | `0.0195` |
| Post-exertional malaise | `30.4%` | `0.0%` | `0.00007` | `<0.001` | `0.00054` |
| Sleep problems | `37.0%` | `15.4%` | `0.02982` | `0.03` | `0.0398` |
| Pain | `39.1%` | `13.2%` | `0.01301` | `0.01` | `0.0279` |
| Neurocognitive symptoms | `10.9%` | `0.0%` | `0.05934` | `0.06` | `0.0678` |
| Autonomic symptoms | `19.6%` | `2.6%` | `0.01835` | `0.02` | `0.0294` |
| Neuroendocrine symptoms | `15.2%` | `0.0%` | `0.01396` | `0.01` | `0.0279` |
| Immune symptoms | `45.5%` | `24.0%` | `0.10724` | `0.11` | `0.1072` |

## 4. Attrition, Cox Regression Overfitting, and Exact Power (`MDE80`)

- **Attrition flow:** `91` randomized -> `6` excluded post-randomization (`9.3%` Ctrl vs `4.2%` Int) -> `85` FAS (`46` Int vs `39` Ctrl) -> `5` discontinued by Week 12 (`8.7%` Int vs `2.6%` Ctrl) -> `80` Week-12 completers.
- **Baseline IBS imbalance (Table S2):** `23.9%` (`11/46`) in intervention versus `48.7%` (`19/39`) in control (Fisher `p = 0.0230`).
- **Table 4 stepwise Cox overfitting:** `6` final covariates retained after univariable (`p < 0.2`) and backward stepwise (`p < 0.1`) selection on `17` total `<8 symptom` events (fewer than five control events) -> **`EPV = 2.83`** (minimum recommended `>= 10`).
- **Exact noncentral-t `MDE80` (`alpha = 0.05`, 80% power):** `FAS (46 vs 39)` `d = 0.617` SD; Week-12 completers (`N = 80`) `d = 0.635` SD.

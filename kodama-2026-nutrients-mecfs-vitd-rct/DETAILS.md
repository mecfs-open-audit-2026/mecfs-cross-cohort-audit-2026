# Kodama, Nakata, Teramukai, Fukushima et al. (2026, *Nutrients*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC12899809` XML (`DOI 10.3390/nu18030521`), the MDPI supplementary tables PDF (`nutrients-18-00521-s001.zip`), and the live Japan MHLW/NIPH clinical-trial registry record (`jRCTs041240135`). No individual-level participant data are deposited. Zero raw IDs, zero single-participant range ends, zero per-clinic or arm-by-clinic small counts (or subtraction pairs), zero small event/exclusion/discontinuation numerators or indirect test values, and zero rare adverse-event or symptom cells are printed.

## 1. Author Disclosures vs. Independent Registry & Trial Audit

| Audit item | Paper (`PMC12899809`) statement or disclosure | Independent verification (`reproduce.py` + `jRCTs041240135`) | Assessment |
|---|---|---|---|
| Prospective registration & summary math | Registered `jRCTs041240135`; CMH `p < 0.001`; 8 Table 3 Fisher tests; `739`/`638` screening symptoms | Live registry dates `2024-12-02` vs first enrollment `2024-12-06`; planned power `80.70%` at `n = 40/arm`; Table 2 CMH reproduces printed `p < 0.001` (with and without continuity correction); all 8 Table 3 Fisher tests (`6/8` `BH q < 0.05`) and supplementary Table S2 sums (`739`/`638` across 36 symptoms, `61.3%`/`90.0%` persistence) verify cleanly | Prospective registration and printed arithmetic verify cleanly |
| Week-12 secondary endpoints (`jRCTs041240135`) | Methods 2.1 lists Week-12 Performance Status and serum albumin and promises *"the secondary endpoints evaluable at 12 weeks"*; article notes *"Performance Status outcomes, will be reported in a separate publication"* | Live `jRCTs041240135` lists both `(5) Change from screening in Performance status at 12 weeks` and `(6) Change from screening in serum albumin level at 12 weeks`; neither appears in Results, Tables 1–4, or SI | Two pre-registered Week-12 secondary endpoints omitted |
| Multi-component bundle & comparator | Framed as vitamin D replacement therapy | Active arm bundled `alfacalcidol 1 µg/d + cholecalciferol 25 µg/d + diet + sun exposure + physician-directed exercise therapy` vs `alfacalcidol 1 µg/d` + general advice (`alfacalcidol` bypasses hepatic 25-hydroxylation and does not raise `25(OH)D`) | Cannot isolate vitamin D3 from behavioral co-interventions |
| Single-site dominance & open-label bias | Section 5 discloses open-label observer/expectancy bias, `83.5%` Kodama Clinic share, external-site `-3.3 (-12.4, +5.7)`, simple symptom-count limit, and JSVRC crowdfunding | `71 / 85` (`83.5%`) enrolled at lead author's clinic vs `14 / 85` (`16.5%`, fewer than five controls) across 4 external sites combined (null `-3.3`, `95% CI -12.4 to +5.7`, implied `t ~ -0.79, p ~ 0.44`; implied lead-clinic diff `~ -6.05`) | Unblinded subjective checklist dominated by one clinic; external sites null |
| Eligibility, attrition & Table 4 Cox model | CCC ME/CFS cohort; `91` randomized -> `85` FAS -> `80` W12; 6-predictor stepwise Cox model (Table 4 prints no event total) | The onset-duration range in Table 1 extends below 6-month CCC and 3-month PASC criteria; live `jRCTs041240135` registry lists only one generic investigator-discretion exclusion; `6` of `91` randomized participants excluded post-randomization; supplementary Table S2 baseline IBS `11/46` vs `19/39` (`p = 0.023`); our sum from Table 2 gives fewer than `20` total events for `6` Cox predictors (under `3` events per predictor; fewer than five control events) | Eligibility concern, post-randomization exclusions, and severe Cox overfitting |

Verbatim author disclosures credited:
- Open-label bias (Section 5): *"Because this study employed an open-label design, the effects of placebo response, observer bias, expectancy effects, and reporting bias cannot be completely excluded, and these factors may have influenced the results, potentially inflating perceived benefits."*
- Single-site dominance & external-site sensitivity (Section 5): *"Furthermore, with 83.5% of participants enrolled from a single site (Kodama Hospital/Kodama Clinic), the effects of enrollment bias and site-specific observer bias cannot be completely excluded. ... Although no statistically significant difference was observed in this subgroup (n = 14), a trend toward improvement was noted (between-group difference −3.3 [95% CI: −12.4, 5.7])."*
- Symptom-count limit & exploratory secondary tests (Sections 2.6 & 5): *"All p-values, except for the primary analysis of the primary endpoint, are exploratory in nature."* / *"Another limitation of this study is the use of a simple symptom count as the primary endpoint, which does not directly reflect symptom severity or quality of life (QOL)."*
- Funding (`<funding-group>`): *"This study was funded by the Japanese Society for Vaccine Related Complications, which raised funds through crowdfunding via Congrant (Campaign ID: 14267)."*

## 2. Live Registry `jRCTs041240135` Endpoint Reconciliation

| Pre-registered `jRCTs041240135` Outcome | Evaluable at Week 12? | Status in `PMC12899809` |
|---|:---:|---|
| Primary: Change from screening in number of ME/CFS symptoms at 12 weeks | Yes | Reported (Section 3.3, *"Figure 6 shows the primary endpoint"*: `-6.7` vs `-1.2`, diff `-5.6`) |
| Secondary (1): `<8` ME/CFS symptoms at 12 weeks | Yes | Reported (Table 2; reproduces printed `p < 0.001`) |
| Secondary (2): Change in ME/CFS symptoms at 24 weeks | No (Week 24) | Deferred to Week-24 report |
| Secondary (3–4): `25(OH)D` change (Week 12 / 24) | Yes (Week 12) | Reported (Figures 3 and 7) |
| **Secondary (5): Change in Performance Status at 12 weeks** | **Yes** | **Omitted from Results/Tables** (article notes *"Performance Status outcomes, will be reported in a separate publication"*) |
| **Secondary (6): Change in serum albumin level at 12 weeks** | **Yes** | **Completely omitted** from Results, Tables, SI, and Limitations |

Registry dates confirmed live from `rctportal.mhlw.go.jp`: registered `2024-12-02`, first enrollment `2024-12-06` (prospective registration verified; manuscript text lists enrollment start as `2 December 2024`).

## 3. Table 2 CMH, Sensitivity Analyses, and Table 3 Verification

- **Table 2 (`N = 80` completers):** Stratified CMH reproduces the printed `p < 0.001` both with and without continuity correction. Non-responder imputation (`FAS N = 85` and `SAF N = 91`) and extreme worst-case `SAF` sensitivity tests all remain below `p = 0.05` (exact test statistics and event subtotals are omitted to avoid exposing the control-arm count under five).
- **Table 3 (`8` ME/CFS diagnostic criteria; all 8 printed Fisher exact tests match; `6 / 8` pass `BH q < 0.05`; control cells with fewer than five responders are stated in words):**

| Diagnostic Criterion | Intervention Improved | Control Improved | Matches printed `p` | `BH q < 0.05` (`8` tests) |
|---|---|---|:---:|:---:|
| Pathological fatigue | `24%` | Fewer than five | Yes (`0.005`) | Yes |
| Post-exertional malaise | `30%` | None | Yes (`<0.001`) | Yes |
| Sleep problems | `37%` | `15%` | Yes (`0.03`) | Yes |
| Pain | `39%` | `13%` | Yes (`0.01`) | Yes |
| Neurocognitive symptoms | `11%` | None | Yes (`0.06`) | No |
| Autonomic symptoms | `20%` | Fewer than five | Yes (`0.02`) | Yes |
| Neuroendocrine symptoms | `15%` | None | Yes (`0.01`) | Yes |
| Immune symptoms | `45%` | `24%` | Yes (`0.11`) | No |

## 4. Attrition, Cox Regression Overfitting, and Exact Power (`MDE80`)

- **Attrition flow (totals only):** `91` randomized -> `6` excluded post-randomization -> `85` FAS (`46` Int vs `39` Ctrl) -> `5` discontinued by Week 12 -> `80` Week-12 completers.
- **Baseline IBS imbalance (Supplementary Table S2):** `11 / 46` in intervention versus `19 / 39` in control (Fisher `p = 0.0230`).
- **Table 4 stepwise Cox overfitting:** `6` final covariates retained after univariable (`p < 0.2`) and backward stepwise (`p < 0.1`) selection; Table 4 prints no event total, and our sum from Table 2 gives fewer than `20` total `<8 symptom` events (fewer than five control events) -> **under `3` events per predictor** (minimum recommended `>= 10`).
- **Exact noncentral-t `MDE80` (`alpha = 0.05`, 80% power):** `FAS (46 vs 39)` `d = 0.617` SD; Week-12 completers (`N = 80`) `d = 0.635` SD.

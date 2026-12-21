# Niagen / Nicotinamide Riboside Long COVID RCT Audit (`NCT04809974`) & 6-Trial 2025–2026 CT.gov v2 Context

- **Registry Record:** [`NCT04809974`](https://clinicaltrials.gov/study/NCT04809974) (ClinicalTrials.gov v2 API; `N = 72` screened / `58` randomized `2:1` to `37` Niagen NR-NR [2,000 mg/d for 20 wk] vs `21` Placebo→NR [10 wk placebo, then 10 wk NR])
- **Companion Publication:** Wu et al., *eClinicalMedicine* (2025), [`PMC12675013`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675013/)
- **Context Trials (Live CT.gov v2 API):** `NCT05965726` (RECOVER-VITAL), `NCT05999435` (LAU-7b ESSOR), `NCT06161688` (Ensitrelvir PREVAIL-LC), `NCT05965739` / `NCT05965752` (RECOVER-NEURO), `NCT05092516` (Home tDCS) — `N = 1,707` total enrolled.

**Bottom line:** Although 2,000 mg/d nicotinamide riboside (NR) raised blood NAD⁺ 2.6–3.1×, **all `14/14` primary cognitive endpoints (`ECog`, `RBANS`, `TMT-B`) and all randomized symptom endpoints (`FSS`, `BDI`, `BAI`) were cleanly null at Week 10 (`ECog Total g = +0.292, p = 0.343`, placebo numerically better on `6/7` ECog scales; `FSS g = -0.369, p = 0.239`, published MMRM `p = 0.59`)**. Cross-checking ClinicalTrials.gov v2 against `PMC12675013` exposes two major issues hidden behind the paper's positive post-hoc within-group fatigue/mood framing:
1. **`3.12×`–`3.59×` higher dropout on Niagen (`22/37 = 59.5%` vs `4/21 = 19.0%` overall CT.gov `NOT COMPLETED`, `Fisher p = 0.0054`; `51.4%` vs `14.3%` at Visit 4 / Week 20, `p = 0.0057`; already `21.6%` vs `0.0%` by Visit 1 / Week 5, `p = 0.0413`)**, contradicting the Discussion statement that *"most of these dropouts appeared random rather than systematically related to treatment"*. *(Note: "Week 5" and "Week 20" correspond to registry Visits 1 and 4.)*
2. **Week 10–20 divergence consistent with an open-label / expectation effect:** While blood NAD⁺ stayed elevated at Visit 4 (Week 20), the `NR-NR` arm **worsened numerically by `+3.44 ± 9.08` FSS points (`95% CI -1.07 to +7.96, p = 0.13`, `n = 18` of `25` completers)** during Weeks 10–20 (offsetting its Week 0–10 `-3.40` arm mean, though the within-arm CI crosses zero and reflects attrition from `25` to `18`), whereas the arm **newly starting NR in Weeks 10–20** improved (`-4.28 ± 4.78`, between-arm difference **`+7.72, Welch p = 0.0037`**) — the characteristic pattern of an open-label / expectation effect. `PMC12675013`'s positive post-hoc *"first 10 weeks of NR"* result (`FSS Δ = -3.77`, `BDI Δ = -1.67`, `ECog Δ = -0.12`, `n = 43`) is algebraically the weighted average of `NR-NR` Weeks 0–10 (`n = 25`) + `PBO-NR` Weeks 10–20 (`n = 18`), omitting both the concurrent placebo arm and the `NR-NR` Week 10–20 trajectory.

---

## Live-Reproduced Findings (ClinicalTrials.gov v2 API & `PMC12675013` JATS XML)

### 1. Treatment-Asymmetric Dropout Across Every Study Milestone (`NCT04809974`)

| Milestone (`N = 58` Randomized) | Niagen `NR-NR` (`N = 37`) | Placebo `PBO-NR` (`N = 21`) | Risk Ratio (`95% CI`) | Exact Fisher `p` |
|---|---:|---:|---:|---:|
| **Visit 1 (Week 5)** | `8 / 37` (`21.6%`) | `0 / 21` (`0.0%`) | `9.84 [0.60, 162.4]` | **`0.0413`** |
| **Visit 2 (Week 10, end of RCT)** | `12 / 37` (`32.4%`) | `3 / 21` (`14.3%`) | `2.27 [0.72, 7.14]` | `0.2120` |
| **Visit 4 (Week 20, paper endpoint)** | **`19 / 37` (`51.4%`)** | **`3 / 21` (`14.3%`)** | **`3.59 [1.20, 10.73]`** | **`0.0057`** |
| **Overall CT.gov `NOT COMPLETED`** | **`22 / 37` (`59.5%`)** | **`4 / 21` (`19.0%`)** | **`3.12 [1.24, 7.84]`** | **`0.0054`** |

CT.gov drop reasons (`NR-NR` vs `PBO-NR`): Met exclusion criteria `8 vs 2`, Withdrawal by subject `5 vs 0`, Lost to follow-up `5 vs 1`, Adverse event `4 vs 1`.

### 2. Null Randomized Endpoints (Weeks 0–10), Week 10–20 Rebound, & Exact Reconstruction of Post-Hoc Pooling

| Outcome (`NCT04809974` CT.gov v2) | Period | Niagen `NR-NR` Mean ± SD (`n`) | Placebo `PBO-NR` Mean ± SD (`n`) | Hedges' `g` (`95% CI`) | Welch `p` |
|---|---|---:|---:|---:|---:|
| **`ECog Total`** (Primary; lower = better) | Wk 0 → 10 | `-0.104 ± 0.370` (`25`) | **`-0.214 ± 0.370`** (`18`) | `+0.292 [-0.32, +0.90]` | `0.3425` *(PBO better)* |
| **`RBANS Sum of Index Scores`** (Primary; higher = better) | Wk 0 → 10 | `+10.600 ± 29.819` (`25`) | `+10.000 ± 23.314` (`18`) | `+0.022 [-0.58, +0.63]` | `0.9414` |
| **`Trail-Making-Test B`** (Primary; lower = better) | Wk 0 → 10 | `-10.164 ± 21.456` (`25`) | `-6.574 ± 14.272` (`18`) | `-0.187 [-0.79, +0.42]` | `0.5140` |
| **`FSS Total Fatigue`** (Secondary; lower = better) | **Wk 0 → 10 (RCT)** | `-3.400 ± 7.708` (`25`) | `-0.389 ± 8.417` (`18`) | **`-0.369 [-0.98, +0.24]`** | **`0.2389`** *(pub MMRM `0.59`)* |
| **`FSS Total Fatigue`** (Continued NR vs PBO→NR) | **Wk 10 → 20** | **`+3.444 ± 9.083`** (`18`) *(CI `-1.07` to `+7.96`, `p = 0.13`)* | `-4.278 ± 4.775` (`18`) | **`+1.041 [+0.34, +1.74]`** | **`0.0037`** *(between-arm `+7.7`)* |
| **`BDI` Depression / `BAI` Anxiety** | Wk 0 → 10 | `-1.360` / `-0.840` (`25`) | `+0.167` / `-1.333` (`18`) | `-0.268` / `+0.069` | `0.3839` / `0.8183` |

- **Exact algebraic reconstruction of `PMC12675013`'s pooled *"first 10 weeks of NR"* (`n = 43` = `25` `NR-NR` Wk 0–10 + `18` `PBO-NR` Wk 10–20):**
  - `FSS`: `(25 × -3.400 + 18 × -4.278) / 43 = -3.768` → matches published `Δ = -3.77` (while omitting `NR-NR` Wk 10–20 `+3.444` rebound and concurrent placebo).
  - `BDI`: `(25 × -1.360 + 18 × -2.111) / 43 = -1.674` → matches published `Δ = -1.67`.
  - `ECog Total`: `(25 × -0.104 + 18 × -0.147) / 43 = -0.122` → matches published `Δ = -0.12` (smaller than Placebo's own `-0.214`!).
- *Fairness note:* `PMC12675013` accurately states in its Abstract and Results that all between-group comparisons were non-significant (`ECog/RBANS/TMT-B p = 0.47–0.74`, `FSS p = 0.59`, `PSQI p = 0.69`, `BAI p = 0.84`, `BDI p = 0.20`), that within-`PBO-NR` crossover differences were non-significant (`FSS p = 0.11`), and that the pooled within-group analysis was post-hoc and unadjusted. This audit documents the additional CT.gov dropout asymmetry (`p = 0.0054`) and Week 10–20 continued-NR fatigue rebound (`+3.444`) omitted from single-arm interpretations.

### 3. Broader 2025–2026 ClinicalTrials.gov v2 Long COVID RCT Context (`6-for-6` Primary NULL, `N = 1,707`)

| Trial (`NCT`, Enrolled `N`) | Intervention | Live CT.gov v2 Primary Outcome Result | Key Forensic Catch |
|---|---|---|---|
| **RECOVER-VITAL** (`NCT05965726`, `N = 964`) | Paxlovid 25d / 15d vs Ritonavir+PBO | **3/3 clusters NULL** (pooled 25d `RD = -4.28 pp, p = 0.244`; 15d `-0.38 pp, p = 0.919`) | 25d Paxlovid trends *worse* on exercise intolerance / autonomic clusters |
| **LAU-7b ESSOR** (`NCT05999435`, `N = 272`) | Fenretinide 3-cyc / 1-cyc vs PBO | **NULL** (`SF-36 PCS Δ Wk 12`: `g = -0.102, p = 0.501`); **`0/268` sustained recovery at Wk 12** | **CT.gov Outcome #15 denominator bug:** lists full ITT `N = 91 vs 90` instead of Outcome #14's `n = 8 vs 9` responders (producing an apparent `p = 1.04e-5` vs true `p = 0.191`) |
| **Ensitrelvir PREVAIL-LC** (`NCT06161688`, `N = 40`) | Ensitrelvir 5d vs PBO | **NULL** (`PROMIS-29 Phys Day 10`: `g = +0.496, p = 0.118`) | Clean null across physical, quality-of-life, and walk endpoints |
| **Niagen / NR** (`NCT04809974`, `N = 72` / `58` rand) | Nicotinamide riboside 2,000 mg/d vs PBO | **NULL** (`ECog Total g = +0.292, p = 0.343`; `FSS g = -0.369, p = 0.239`) | `3.12×` dropout (`p = 0.0054`) + Wk 10–20 continued-NR vs new-NR divergence (`+7.7`, `p = 0.004`) |
| **RECOVER-NEURO** (`NCT05965739` / `5752`, `N = 328`) | BrainHQ ± CoRE / tDCS vs Active Ctrl | **NULL** (`ECog2`: BrainHQ `g = 0.000`, CoRE `+0.323 p = 0.073`, tDCS `0.000`) | 1-decimal CT.gov rounding on `CogState` can create spurious `g` artifacts if parsed uncritically |
| **Home tDCS** (`NCT05092516`, `N = 31`) | Home active vs sham tDCS | **NULL** (`Inhibitory Control Post`: `g = +0.201, p = 0.635`) | Clean null across all post-treatment cognitive & EEG endpoints |

---

## Run

```bash
python niagen-2025-nr-rct/reproduce.py
# Optional: --cache-dir /path/to/cache
```

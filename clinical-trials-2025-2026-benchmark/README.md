# 2025–2026 Blinded ME/CFS & Long COVID Interventional RCT Benchmark (`18 / 18` CT.gov v2 + `3` Benchmarks = `21 / 21` Primary NULL, `N = 3,011`)

- **Inclusion & Selection Rule:** Interventional, randomized, double-, triple-, or quadruple-masked clinical efficacy trials targeting ME/CFS, Long COVID, or PASC whose primary results were first posted to ClinicalTrials.gov from January 1, 2025 onward (`18` trials, `N = 2,731` enrolled; excludes feasibility-only `NCT05946551`, platform master records `NCT05595369` and `NCT06305780`, and non-target conditions), plus `3` major 2025–2026 blinded/sham-controlled benchmark RCTs whose primary results were published in journals or preprints rather than posted to CT.gov (`Naik/Nacul` LDN, `Stortz` IAMPOCO immunoadsorption, and `HOT-LoCO` HBOT; `N = 280` enrolled). Companion module [`niagen-2025-nr-rct/`](../niagen-2025-nr-rct/) provides deeper visit-level dropout and crossover arithmetic on `NCT04809974`.
- **Upstream Public Sources (Auto-Downloaded Live, `~4 s` cold):**
  - ClinicalTrials.gov v2 REST API (`NCT05965726`, `NCT05965739`, `NCT05965752`, `NCT05999435`, `NCT05874037`, `NCT04652518`, `NCT06305806`, `NCT05047952`, `NCT05592418`, `NCT04809974`, `NCT05633407`, `NCT05618587`, `NCT06253806`, `NCT06161688`, `NCT05877508`, `NCT05092516`, `NCT05618574`, `NCT06524739`, `NCT05970731`, `NCT05430152`, `NCT05841498`, `NCT04842448`).
  - **Benchmark #1:** Naik, Nacul et al. (*medRxiv*, Oct 26, 2026, DOI [`10.64898/2026.10.22.26363582v1`](https://doi.org/10.64898/2026.10.22.26363582v1), `NCT05430152`, `N = 160`) — live-parsed from `full.pdf` and `media-2.docx`.
  - **Benchmark #2:** Stortz et al. (`IAMPOCO`, *Lancet Reg Health Eur*, Jun 11, 2026, [`PMC13272180`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13272180/), `NCT05841498`, `N = 40`) — live-parsed from JATS XML.
  - **Benchmark #3:** Kjellberg et al. (`HOT-LoCO`, *BMJ Open*, Apr 2025, [`PMC11997836`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11997836/), `NCT04842448`, `N = 80`) — live-parsed from JATS XML.

**Bottom line:** Every blinded randomized efficacy trial in this 2025–2026 benchmark (**`18 / 18` ClinicalTrials.gov v2 registry-posted trials, `N = 2,731`; `21 / 21` combined including `Naik/Nacul`, `IAMPOCO`, and `HOT-LoCO`, `N = 3,011` enrolled**) missed its primary efficacy endpoint. Live re-analysis exposes concrete registry/reporting traps (`RECOVER-AUTONOMIC` Ivabradine's crossover cell anomaly where **`Placebo + Usual Care` matched or outperformed `Ivabradine + Coordinated Care`**; `LAU-7b` Outcome #15's denominator mismatch producing `p = 1.04e-5` vs true `0.191`) and documents **two well-controlled benchmark RCTs** (`Naik/Nacul` LDN TOST equivalence; `Stortz IAMPOCO` sham-controlled immunoadsorption refuting clinical benefit despite GPCR-autoantibody clearance).

*Scope & precision caveat:* Several included trials are small (`N = 16–53`), so null primary endpoints and wide confidence intervals do **not** rule out modest or subgroup clinical effects; conversely, trials reported solely in journals outside these `21` records are not exhaustively indexed.

---

## Live-Reproduced Findings

### 1. NIH `RECOVER-AUTONOMIC` Ivabradine Exact 2×2 Factorial (`NCT06305806`, `N = 181`)

| Endpoint (`NCT06305806`) | `Iva + CoordCare` | `Pla + CoordCare` | `Iva + UsualCare` | **`Pla + UsualCare`** | Ivabradine Main (`p`) | Interaction (`p`) |
|---|---:|---:|---:|---:|---:|---:|
| **OHQ Composite (Primary)** | `-1.60` | `-0.50` | `-1.20` | **`-1.80`** | `-0.250` (`0.3852`) **NULL** | `0.0032` |
| **COMPASS-31** | `-11.69` | `-4.72` | `-6.41` | **`-11.69`** | `-0.845` (`0.7040`) **NULL** | `0.0059` |
| **Malmö POTS Score** | `-18.18` | `-5.92` | `-10.75` | **`-17.00`** | `-3.005` (`0.3220`) **NULL** | `0.0023` |
| **PROMIS-29 + 2** | `+0.09` | `+0.03` | `+0.03` | **`+0.08`** | `+0.005` (`0.8095`) **NULL** | `0.0080` |
| **Standing Heart Rate (bpm)** | `-11.46` | `-11.30` | `-15.76` | `-10.74` | `-2.590` (`0.1119`) **NULL** | `0.1358` |
| **6-Minute Walk Test (m)** | `+1.16` | `+15.24` | `+22.73` | `-1.59` | `+5.120` (`0.6734`) **NULL** | `0.1140` |

**Key catch:** Ivabradine's main effect is null on **`0 / 6` endpoints** (`p = 0.1119–0.8095`). The apparent `p = 0.0023–0.0080` interactions arise solely because `Placebo + Coordinated Care` performed poorly, while **`Placebo + Usual Care` matched or outperformed `Ivabradine + Coordinated Care` on every symptom and QoL scale**.

### 2. Well-Controlled Published / Preprint Benchmark RCTs

1. **Naik / Nacul et al. (Oct 2026, `NCT05430152`, `N = 160` Canadian Double-Blind LDN RCT):**
   - **Formal TOST equivalence rules out clinically meaningful overall LDN benefit on `5 / 5` primary + secondary outcomes and `PEM`:**
     - `FSS` (primary, MCID `±4.7`): `AMD = -0.76 [-4.18, +2.67]`, **`TOST p = 0.01208`**
     - `Pain VAS` (MCID `±1.2`): `+0.03 [-0.50, +0.57]`, **`TOST p = 0.00001`**
     - `PQSymp-12` (MCID `±3.0`): `-0.70 [-2.57, +1.17]`, **`TOST p = 0.00796`**
     - `Daily steps` (MCID `±1000`): `+5.00 [-720, +729]`, **`TOST p = 0.00355`**
     - `EQ-5D-5L` (MCID `±0.074`): `+0.02 [-0.03, +0.06]`, **`TOST p = 0.00934`**
     - `PEM subscore` (MCID `±0.40`): `+0.10 [-0.17, +0.37]` *(favors placebo)*, **`TOST p = 0.01471`**
   - **Subgroup multiplicity & tolerability:** The nominal sex LRT interaction (`p = 0.006`) fails BH-FDR across the `24` Table S3 subgroup tests (**`q = 0.1440`**; Week-16 Wald `p = 0.0740`). Fewer LDN patients reached the `4.5 mg` target (**`56/73 [76.7%]` vs `69/76 [90.8%]`, Fisher `p = 0.0254`**) with higher total AEs (**`405` vs `300`, `IRR = 1.317, p = 0.00030`**). *(Nuance: the wide female CI `[-9.26, +2.26]` leaves a modest female-only hypothesis statistically open, not established.)*
2. **Stortz et al. (`IAMPOCO`, Jun 2026, `PMC13272180`, `NCT05841498`, `N = 40` Sham-Controlled Crossover Immunoadsorption RCT):**
   - Verified **`56.4%` vs `8.2%`** GPCR-autoantibody clearance across all 9 targets (**`8 / 9` targets `p < 0.001`** vs sham), yet **`0 / 6` clinical endpoints improve**: `PCFS OR = 1.17 (p = 0.771)`, `MFI-20 +2.4 (p = 0.437, futility p = 0.0002; sham beat IA -5.6 vs -3.1)`, `Bell -2.6 (p = 0.246, futility p < 0.0001; sham beat IA +2.6 vs 0.0)`, `CFS +0.09 (p = 0.970)`, `MoCA -0.01 (p = 0.993, futility p = 0.0003)`, `Handgrip +1.3 (p = 0.234, futility p = 0.0004)`.

### 3. Complete 2025–2026 Blinded Interventional RCT Ledger (`21 / 21` Primary NULL)

#### A. All `18` Blinded Efficacy RCTs With CT.gov v2 Results Posted Since Jan 1, 2025 (`18 / 18` NULL, `N = 2,731`)

| # | Trial (`NCT`, Enrolled `N`) | Intervention | Live Primary Result |
|---:|---|---|---|
| 1 | **RECOVER-VITAL** (`NCT05965726`, `N = 964`) | Paxlovid 25d / 15d vs Ritonavir+PBO | **NULL** (`3/3` clusters; 25d `RD = -4.28 pp, p = 0.244`; 15d `-0.38 pp, p = 0.919`) |
| 2 | **RECOVER-NEURO** (`NCT05965739` / `5752`, `N = 328`) | BrainHQ ± CoRE / tDCS vs Active Ctrl | **NULL** (`ECog2`: BrainHQ `g = 0.000`, CoRE `+0.323 p = 0.073`, tDCS `0.000`) |
| 3 | **LAU-7b ESSOR** (`NCT05999435`, `N = 272`) | Fenretinide vs Placebo | **NULL** (`SF-36 PCS g = -0.102, p = 0.501`); `0/268` Wk-12 recoveries; Out #15 denom mismatch (`p = 1.04e-5` vs true `0.191`) |
| 4 | **Fluvoxamine** (`NCT05874037`, `N = 191`) | Fluvoxamine vs Placebo | **NULL** (`Total Symptom Δ -47.3 ± 8.1` vs `-31.1 ± 7.0 SE`, `p = 0.1302`) |
| 5 | **Deupirfenidone (LYT-100)** (`NCT04652518`, `N = 185`) | LYT-100 vs Placebo (Post-COVID resp.) | **NULL** (`6MWT Day 91 LS mean 44.28` vs `48.77 m`, posted `MMRM p = 0.698`) |
| 6 | **RECOVER-AUTONOMIC** (`NCT06305806`, `N = 181`) | Ivabradine 2×2 vs Placebo | **NULL** (`0/6` main effects, `OHQ p = 0.3852`; `Pla+UC` matched/beat `Iva+CC`) |
| 7 | **Vortioxetine** (`NCT05047952`, `N = 149`) | Vortioxetine vs Placebo | **NULL** (`Cog Z-score 0.332` vs `0.184`, `p = 0.2171`) |
| 8 | **Rintatolimod / Ampligen** (`NCT05592418`, `N = 80`) | Ampligen vs Saline (Post-COVID fatigue) | **NULL** (`PROMIS Fatigue Wk 13 LS diff +0.03 [-3.04, +3.10]`, posted `ANCOVA p = 0.9851`) |
| 9 | **Niagen / NR** (`NCT04809974`, `N = 72` / `58` rand) | NR 2,000 mg/d vs Placebo | **NULL** (`14/14` cog null, `ECog g = +0.292 p = 0.342`; see [`niagen-2025-nr-rct/`](../niagen-2025-nr-rct/)) |
| 10 | **Efgartigimod** (`NCT05633407`, `N = 53`) | Efgartigimod vs Placebo (Post-COVID POTS) | **NULL** (Wk 24, no reg test: `COMPASS-31 -14.37` vs `-15.96`, Welch `p = 0.776`; `MaPS -23.50` vs `-19.80`, `p = 0.685`) |
| 11 | **Lithium** (`NCT05618587`, `N = 52`) | Lithium vs Placebo (Long COVID) | **NULL** (Day 21 posted 2-sided t-test: `FSS p = 0.46`, `Brain Fog p = 0.79`) |
| 12 | **Stellate Ganglion Block** (`NCT06253806`, `N = 48`) | SGB vs Sham Injection (Parosmia) | **NULL** (ODOR scale, no reg test: `1-mo med 9` vs `9`, `3-mo med 14` vs `11`) |
| 13 | **Ensitrelvir PREVAIL-LC** (`NCT06161688`, `N = 40`) | Ensitrelvir 5d vs Placebo | **NULL** (`PROMIS-29 Phys Day 10 g = +0.496, p = 0.118`) |
| 14 | **AER002** (`NCT05877508`, `N = 36`) | Anti-SARS-CoV-2 mAb vs Placebo | **NULL** (`PROMIS-29 Phys 40.9` vs `45.0`, `p = 0.0729`, favors placebo) |
| 15 | **Home tDCS** (`NCT05092516`, `N = 31`) | Active vs Sham Home tDCS | **NULL** (`Inhibitory Control Post g = +0.201, p = 0.635`) |
| 16 | **Beet-It Nitrite** (`NCT05618574`, `N = 17`) | Nitrate-rich juice vs Placebo | **NULL** (posted ANCOVA: `Fatigability p = 0.9461`, `Walking Efficiency p = 0.4566`) |
| 17 | **IgPro20** (`NCT06524739`, `N = 16`) | SubQ IgG vs Placebo | **NULL (Terminated early)** (`3/11` IgPro20 vs `0/5` Placebo Period-1 completers) |
| 18 | **Topical Beclomethasone** (`NCT05970731`, `N = 16`) | Topical steroid vs Placebo (Hyposmia) | **NULL** (`SIT MCID 1-mo 66.7% [4/6]` vs `28.6% [2/7]`, Fisher `p = 0.286`; posted est `2.14 [0.73, 7.29]`) |

#### B. Published / Preprint Blinded Benchmark RCTs (`3 / 3` NULL, `N = 280`)

| # | Trial (`NCT`, Enrolled `N`) | Intervention | Live Primary Result |
|---:|---|---|---|
| 19 | **Naik / Nacul LDN** (`NCT05430152`, `N = 160`) | Low-Dose Naltrexone vs Placebo | **NULL — Benchmark** (`5/5` primary+sec + PEM pass TOST `p = 0.00001–0.0147`; sex `q = 0.1440`) |
| 20 | **`HOT-LoCO` HBOT** (`NCT04842448`, `PMC11997836`, `N = 80`) | Hyperbaric Oxygen vs Sham (10 sessions) | **NULL (Sham-Controlled)** (`RAND-36 PF LSD = 0.63, p = 0.87`; `RP LSD = 2.35, p = 0.57`) |
| 21 | **Stortz `IAMPOCO`** (`NCT05841498`, `PMC13272180`, `N = 40`) | Immunoadsorption vs Sham Crossover | **NULL — Benchmark** (`56.4% vs 8.2%` GPCR-Ab drop, `0/6` clinical gains, sham beat IA) |
| — | **Combined 21-Trial Blinded Ledger** | **`18` CT.gov v2 + `3` Published/Preprint** | **`21 / 21` primary NULL (`N = 3,011` enrolled)** |

---

## Run

```bash
python clinical-trials-2025-2026-benchmark/reproduce.py
# Optional: --cache-dir /path/to/cache
```

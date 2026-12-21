# 2025–2026 Blinded ME/CFS & Long COVID Interventional RCT Benchmark (`18 / 18` CT.gov v2 + `4` Benchmarks = `22 / 22` Primary NULL, `N = 3,061`)

- **Inclusion & Selection Rule:** Interventional, randomized, double-, triple-, or quadruple-masked clinical efficacy trials targeting ME/CFS, Long COVID, or PASC whose primary results were first posted to ClinicalTrials.gov from January 1, 2025 onward (`18` trials, `N = 2,731` enrolled; excludes feasibility-only `NCT05946551`, platform master records `NCT05595369` and `NCT06305780`, open-label trials such as `NCT06404073` audited separately below, and non-target conditions), plus `4` major 2025–2026 blinded/sham-controlled benchmark RCTs whose primary results were published in journals or preprints rather than posted to CT.gov (`Naik/Nacul` LDN, `Stortz` IAMPOCO immunoadsorption, `HOT-LoCO` HBOT, and `España-Cueto` sham-controlled plasma exchange `PLEX`; `N = 330` enrolled).
- **Companion Deep-Audit Modules:**
  - [`efgartigimod-2025-pcpots-rct/`](../efgartigimod-2025-pcpots-rct/) — deep audit of `NCT05633407` (`-75.21 pp` IgG drop, `0/7` clinical benefit, placebo beat drug on COMPASS-31 `-15.96 vs -14.37`, `3.3×` primary missingness), terminated open-label extension `NCT05918978` (worsened on all 4 continuous scales), and companion blinded POTS IgG trials (`NCT03919773` IVIG, `NCT06524739` IgPro20).
  - [`niagen-2025-nr-rct/`](../niagen-2025-nr-rct/) — visit-level dropout (`3.12×`) and open-label crossover arithmetic on `NCT04809974`.
- **Upstream Public Sources (Auto-Downloaded Live, `~6 s` cold):**
  - ClinicalTrials.gov v2 REST API (`18` blinded posted RCTs + `NCT05430152`, `NCT05841498`, `NCT04842448`, `NCT05445674`, and open-label comparator `NCT06404073`).
  - **Benchmark #1:** Naik, Nacul et al. (*medRxiv*, Oct 26, 2026, DOI [`10.64898/2026.10.22.26363582v1`](https://doi.org/10.64898/2026.10.22.26363582v1), `NCT05430152`, `N = 160`) — live-parsed from `full.pdf` and `media-2.docx`.
  - **Benchmark #2:** Stortz et al. (`IAMPOCO`, *Lancet Reg Health Eur*, Jun 11, 2026, [`PMC13272180`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13272180/), `NCT05841498`, `N = 40`) — live-parsed from JATS XML.
  - **Benchmark #3:** Kjellberg et al. (`HOT-LoCO`, *BMJ Open*, Apr 2025, [`PMC11997836`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11997836/), `NCT04842448`, `N = 80`) — live-parsed from JATS XML.
  - **Benchmark #4:** España-Cueto et al. (`PLEX` Sham-Controlled RCT, *Nat Commun*, Feb 24, 2025, [`PMC11850642`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11850642/), `NCT05445674`, `N = 50`) — live-parsed from JATS XML.

**Bottom line:** Every blinded randomized efficacy trial in this 2025–2026 benchmark (**`18 / 18` ClinicalTrials.gov v2 registry-posted trials, `N = 2,731`; `22 / 22` combined including `Naik/Nacul`, `IAMPOCO`, `HOT-LoCO`, and `PLEX`, `N = 3,061` enrolled**) missed its primary efficacy endpoint. Live re-analysis exposes concrete registry/reporting traps (`RECOVER-AUTONOMIC` Ivabradine's crossover cell anomaly where **`Placebo + Usual Care` matched or outperformed `Ivabradine + Coordinated Care`**; `LAU-7b` Outcome #15's denominator mismatch producing `p = 1.04e-5` vs true `0.191`; **`Fluvoxamine` `NCT05874037`** staying null across every ITT sensitivity bound alongside a baseline depression imbalance `p = 0.0273` and a **`2.1×` non-serious AE excess `37.9% vs 18.3%, Fisher p = 0.0131`**), contrasts them with open-label **`RECOVER-ENERGIZE` Structured Pacing (`NCT06404073`, `N = 300`, `masking = NONE`)**—where unblinded subjective Week-12 frequency/severity gains accompany a **null Primary #3 PEM Duration (`OR = 0.66 [0.42, 1.03]`, `>= 24h` crashes `53.2% vs 57.1%, Fisher p = 0.549`)** and **null objective Fitbit steps at `3/3` timepoints (`p = 0.323–0.934`, `36%–47%` missingness)**—and documents four well-controlled published/preprint benchmark RCTs (`Naik/Nacul` LDN TOST equivalence; `IAMPOCO` immunoadsorption; `HOT-LoCO` HBOT; and `PLEX` sham-controlled plasma exchange). *(Methodological review only — not clinical or medical advice.)*

*Scope & precision caveat:* Several included trials are small (`N = 16–53`), so null primary endpoints and wide confidence intervals do **not** rule out modest or subgroup clinical effects; conversely, trials reported solely in journals outside these `22` records are not exhaustively indexed.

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

### 2. Deep Registry Checks on `Fluvoxamine` (`NCT05874037`) & Open-Label `RECOVER-ENERGIZE` Pacing (`NCT06404073`)

1. **`NCT05874037` (`Fluvoxamine` Long COVID Blinded RCT, `N = 191` enrolled / `149` randomized `74 vs 75` / `137` analyzed `66 vs 71`):**
   - **Null primary across completers and EVERY randomized ITT bound (`74 vs 75`):** Completers `-16.20 [-37.38, +4.98]` (`Welch p = 0.1326`); `BOCF` `-12.75 (p = 0.223)`; `Copy-Reference` `-14.45 (p = 0.161)`; `Jump-to-Reference / AE-Dropout` `-11.09 (p = 0.287)`; even extreme `Best-Case` (`Fluv=-47.3, Pbo=0`) remains null (`-17.86, p = 0.084`).
   - **Baseline imbalance & `2.1×` AE excess:** Baseline `"feeling sad or depressed"` was `+9.90 pts` higher in Fluvoxamine (`39.8 ± 25.8` vs `29.9 ± 26.1`, `Welch p = 0.0273`, with a registry Total typo `39.8` vs true `34.7`); post-randomization dropout was `2.03×` higher (`8/74 [10.8%]` vs `4/75 [5.3%]`), and **non-serious adverse events more than doubled (`25/66 [37.9%]` vs `13/71 [18.3%]`, `OR = 2.72, Fisher p = 0.0131`)** alongside `5/66` vs `2/71` SAEs (`p = 0.262`).
2. **`NCT06404073` (`RECOVER-ENERGIZE` Appendix B — Structured Pacing, `N = 300`, OPEN-LABEL `masking = NONE`; tracked separately from the `22` blinded RCTs):**
   - Unblinded subjective Week-12 `mDSQ-PEM Frequency` (posted net `-0.46 [-0.65, -0.27]`) and `Severity` (`-0.47 [-0.65, -0.30]`) improved, **but Primary #3 `mDSQ-PEM Duration` was NULL (`posted OR = 0.66 [0.42, 1.03]`, CI crosses `1.0`; `>= 24h` crashes `75/141 [53.2%]` vs `80/140 [57.1%], Fisher p = 0.549`)**.
   - **Objective Fitbit Actigraphy Step Count was NULL at `3 / 3` timepoints with `27%–47%` missingness:** Week 6 `+18.8 steps/day (p = 0.934)`, Week 12 `+229.8 (p = 0.447, 36.2% missing)`, Month 6 `+317.0 (p = 0.323, 46.6% missing)`.

### 3. Well-Controlled Published / Preprint Benchmark RCTs (`4 / 4` NULL, `N = 330`)

1. **Naik / Nacul et al. (Oct 2026, `NCT05430152`, `N = 160` Canadian Double-Blind LDN RCT):**
   - **Formal TOST equivalence rules out clinically meaningful overall LDN benefit on `5 / 5` primary + secondary outcomes and `PEM`:** `FSS` (`AMD = -0.76 [-4.18, +2.67]`, `TOST p = 0.01208`), `Pain VAS` (`+0.03`, `p = 0.00001`), `PQSymp-12` (`-0.70`, `p = 0.00796`), `Daily steps` (`+5.00`, `p = 0.00355`), `EQ-5D-5L` (`+0.02`, `p = 0.00934`), and `PEM subscore` (`+0.10`, favors placebo, `p = 0.01471`).
   - **Subgroup multiplicity & tolerability:** The nominal sex LRT interaction (`p = 0.006`) fails BH-FDR across the `24` Table S3 subgroup tests (**`q = 0.1440`**; Week-16 Wald `p = 0.0740`). Fewer LDN participants reached `4.5 mg` (**`56/73 [76.7%]` vs `69/76 [90.8%]`, Fisher `p = 0.0254`**) with higher total AEs (**`405` vs `300`, `IRR = 1.317, p = 0.00030`**).
2. **Stortz et al. (`IAMPOCO`, Jun 2026, `PMC13272180`, `NCT05841498`, `N = 40` Sham-Controlled Crossover Immunoadsorption RCT):**
   - Verified **`56.4%` vs `8.2%`** GPCR-autoantibody clearance across all 9 targets (**`8 / 9` targets `p < 0.001`** vs sham), yet **`0 / 6` clinical endpoints improve** (`MFI-20` sham beat IA `-5.6 vs -3.1`, `futility p = 0.0002`; `Bell` sham beat IA `+2.6 vs 0.0`, `futility p < 0.0001`).
3. **Kjellberg et al. (`HOT-LoCO`, Apr 2025, `PMC11997836`, `NCT04842448`, `N = 80` Sham-Controlled HBOT RCT):**
   - Null on `RAND-36 PF` (`LSD = 0.63, p = 0.87`) and `RP` (`LSD = 2.35, p = 0.57`).
4. **España-Cueto et al. (`PLEX`, Feb 2025, `PMC11850642`, `NCT05445674`, `N = 50` Double-Blind Sham-Controlled Plasma Exchange RCT):**
   - **Zero clinical efficacy across all functional, symptom, QoL, and neurocognitive outcomes** (6 TPE vs 6 sham sessions, 90-day follow-up), with **`236` vs `189` total AEs** and significantly more study-related AEs (**`24/25 [96%]` vs `16/25 [64%]`, exact Fisher `p = 0.0106`**; likely plasmapheresis-related `14/25 [56%]` vs `6/25 [24%]`).

### 4. Complete 2025–2026 Blinded Interventional RCT Ledger (`22 / 22` Primary NULL, `N = 3,061`)

#### A. All `18` Blinded Efficacy RCTs With CT.gov v2 Results Posted Since Jan 1, 2025 (`18 / 18` NULL, `N = 2,731`)

| # | Trial (`NCT`, Enrolled `N`) | Intervention | Live Primary Result |
|---:|---|---|---|
| 1 | **RECOVER-VITAL** (`NCT05965726`, `N = 964`) | Paxlovid 25d / 15d vs Ritonavir+PBO | **NULL** (`3/3` clusters; 25d `RD = -4.28 pp, p = 0.244`; 15d `-0.38 pp, p = 0.919`) |
| 2 | **RECOVER-NEURO** (`NCT05965739` / `5752`, `N = 328`) | BrainHQ ± CoRE / tDCS vs Active Ctrl | **NULL** (`ECog2`: BrainHQ `g = 0.000`, CoRE `+0.323 p = 0.073`, tDCS `0.000`) |
| 3 | **LAU-7b ESSOR** (`NCT05999435`, `N = 272`) | Fenretinide vs Placebo | **NULL** (`SF-36 PCS g = -0.102, p = 0.501`); `0/268` Wk-12 recoveries; Out #15 denom mismatch (`p = 1.04e-5` vs true `0.191`) |
| 4 | **Fluvoxamine** (`NCT05874037`, `N = 191`) | Fluvoxamine vs Placebo | **NULL** (`Δ -47.3 ± 8.1` vs `-31.1 ± 7.0 SE, p = 0.1326`; all ITT bounds null `p = 0.084–0.287`; `2.1×` AEs `p = 0.0131`) |
| 5 | **Deupirfenidone (LYT-100)** (`NCT04652518`, `N = 185`) | LYT-100 vs Placebo (Post-COVID resp.) | **NULL** (`6MWT Day 91 LS mean 44.28` vs `48.77 m`, posted `MMRM p = 0.698`) |
| 6 | **RECOVER-AUTONOMIC** (`NCT06305806`, `N = 181`) | Ivabradine 2×2 vs Placebo | **NULL** (`0/6` main effects, `OHQ p = 0.3852`; `Pla+UC` matched/beat `Iva+CC`) |
| 7 | **Vortioxetine** (`NCT05047952`, `N = 149`) | Vortioxetine vs Placebo | **NULL** (`Cog Z-score 0.332` vs `0.184`, `p = 0.2171`) |
| 8 | **Rintatolimod / Ampligen** (`NCT05592418`, `N = 80`) | Ampligen vs Saline (Post-COVID fatigue) | **NULL** (`PROMIS Fatigue Wk 13 LS diff +0.03 [-3.04, +3.10]`, posted `ANCOVA p = 0.9851`) |
| 9 | **Niagen / NR** (`NCT04809974`, `N = 72` / `58` rand) | NR 2,000 mg/d vs Placebo | **NULL** (`14/14` cog null, `ECog g = +0.292 p = 0.342`; see [`niagen-2025-nr-rct/`](../niagen-2025-nr-rct/)) |
| 10 | **Efgartigimod** (`NCT05633407`, `N = 53`) | Efgartigimod vs Placebo (Post-COVID POTS) | **NULL** (`-75.21 pp` IgG drop, `0/7` gains, `COMPASS-31 -14.37` vs `-15.96`, `p = 0.776`; see [`efgartigimod-2025-pcpots-rct/`](../efgartigimod-2025-pcpots-rct/)) |
| 11 | **Lithium** (`NCT05618587`, `N = 52`) | Lithium vs Placebo (Long COVID) | **NULL** (Day 21 posted 2-sided t-test: `FSS p = 0.46`, `Brain Fog p = 0.79`) |
| 12 | **Stellate Ganglion Block** (`NCT06253806`, `N = 48`) | SGB vs Sham Injection (Parosmia) | **NULL** (ODOR scale, no reg test: `1-mo med 9` vs `9`, `3-mo med 14` vs `11`) |
| 13 | **Ensitrelvir PREVAIL-LC** (`NCT06161688`, `N = 40`) | Ensitrelvir 5d vs Placebo | **NULL** (`PROMIS-29 Phys Day 10 g = +0.496, p = 0.118`) |
| 14 | **AER002** (`NCT05877508`, `N = 36`) | Anti-SARS-CoV-2 mAb vs Placebo | **NULL** (`PROMIS-29 Phys 40.9` vs `45.0`, `p = 0.0729`, favors placebo) |
| 15 | **Home tDCS** (`NCT05092516`, `N = 31`) | Active vs Sham Home tDCS | **NULL** (`Inhibitory Control Post g = +0.201, p = 0.635`) |
| 16 | **Beet-It Nitrite** (`NCT05618574`, `N = 17`) | Nitrate-rich juice vs Placebo | **NULL** (posted ANCOVA: `Fatigability p = 0.9461`, `Walking Efficiency p = 0.4566`) |
| 17 | **IgPro20** (`NCT06524739`, `N = 16`) | SubQ IgG vs Placebo | **NULL (Terminated early)** (`3/11` IgPro20 vs `0/5` Placebo Period-1 completers) |
| 18 | **Topical Beclomethasone** (`NCT05970731`, `N = 16`) | Topical steroid vs Placebo (Hyposmia) | **NULL** (`SIT MCID 1-mo 66.7% [4/6]` vs `28.6% [2/7]`, Fisher `p = 0.286`; posted est `2.14 [0.73, 7.29]`) |

#### B. Published / Preprint Blinded Benchmark RCTs (`4 / 4` NULL, `N = 330`)

| # | Trial (`NCT`, Enrolled `N`) | Intervention | Live Primary Result |
|---:|---|---|---|
| 19 | **Naik / Nacul LDN** (`NCT05430152`, `N = 160`) | Low-Dose Naltrexone vs Placebo | **NULL — Benchmark** (`5/5` primary+sec + PEM pass TOST `p = 0.00001–0.0147`; sex `q = 0.1440`) |
| 20 | **`HOT-LoCO` HBOT** (`NCT04842448`, `PMC11997836`, `N = 80`) | Hyperbaric Oxygen vs Sham (10 sessions) | **NULL (Sham-Controlled)** (`RAND-36 PF LSD = 0.63, p = 0.87`; `RP LSD = 2.35, p = 0.57`) |
| 21 | **España-Cueto `PLEX`** (`NCT05445674`, `PMC11850642`, `N = 50`) | Plasma Exchange vs Sham (6 sessions) | **NULL (Sham-Controlled)** (null on all efficacy outcomes; study-related AEs `96% vs 64%, Fisher p = 0.0106`) |
| 22 | **Stortz `IAMPOCO`** (`NCT05841498`, `PMC13272180`, `N = 40`) | Immunoadsorption vs Sham Crossover | **NULL — Benchmark** (`56.4% vs 8.2%` GPCR-Ab drop, `0/6` clinical gains, sham beat IA) |
| — | **Combined 22-Trial Blinded Ledger** | **`18` CT.gov v2 + `4` Published/Preprint** | **`22 / 22` primary NULL (`N = 3,061` enrolled)** |

---

## Run

```bash
python clinical-trials-2025-2026-benchmark/reproduce.py
# Optional: --cache-dir /path/to/cache
```

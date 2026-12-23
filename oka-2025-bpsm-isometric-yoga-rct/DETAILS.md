# Oka, Lkhagvasuren & Yamada (2025, *BioPsychoSocial Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC12512564` JATS XML (`DOI 10.1186/s13030-025-00339-7`) and live `UMIN-CTR` registry records (`R000027039`, `R000034312`). No individual-level participant data are deposited. Zero sex counts below five, individual Performance Status (`PS`) cells below five, dropout counts or subtraction-recoverable totals, diary complements, individual age endpoints, patient vignettes, or email addresses are printed.

## 1. Table 3 Post-Intervention Between-Group vs Pooled Pre-by-Post Audit (`n = 24` per arm, `N = 48`)

| Comparison | Printed in Table 3 / Abstract | Recomputed from Table 3 distributions | Interpretation |
|---|---|---|---|
| Post-intervention PS across arms (`2×8` contingency table) | `P < 0.001*`, `ES = 0.76` | Monte Carlo Fisher–Freeman–Halton (`200,000` draws) `p = 0.8584 ± 0.0008` | Null between arms |
| Post-intervention PS ordinal & mean shift (Yoga `5.33 ± 2.10` vs Control `6.21 ± 1.61`) | Claimed *"significantly lower than that of the control group (P < 0.001)"* | Mann–Whitney `U = 220.0`, `p = 0.1572`; Student `t = -1.619`, `p = 0.1123` (Welch `p = 0.1128`) | Null between arms |
| Post-intervention Severe (`PS 7–8`: `9/24` vs `12/24`) | `P = 0.031#`, `ES = 0.78` | Two-sided Fisher exact `p = 0.5612`; Pearson `χ²` `p = 0.3827` | Null between arms |
| Pooled `N = 48` Pre-vs-Post Severe (`27/48` to `21/48`, `6` pooled shifts) | Footnote: `#paired samples McNemar's test`, `Cramer's V` | Exact two-sided McNemar `2 × 0.5^6 = 0.03125` (`0.031`); `2×2` Cramer's `V = 21/27 = 0.77778` (`0.78`) | Exact match to printed `0.031` and `0.78` |
| Yoga-only `n = 24` Pre-vs-Post Severe alternative check | Methods states *"all tests were two-tailed"* | Two-sided exact McNemar `p > 0.05`; Cramer's `V = 0.655` | Ruled out as source of `0.031` / `0.78` |
| Pooled `N = 48` Pre-by-Post `6×8` autocorrelation (matching Table 3 & 5a marginals and `ΔPS` SDs) | Footnote: `*Fisher's exact probability test`, `Kendall's tau-b` | `χ² = 103.43` (`p = 1.1e-8`), Monte Carlo permutation Fisher–Freeman–Halton `p < 0.0001` (`0/20,000`), Kendall's `τ_b = 0.760` | Exact match to printed `< 0.001` and `0.76` (tests baseline–follow-up correlation, not treatment effect) |

## 2. Minimum Yoga Decreasers, Fatigue Scale Arithmetic & Table/Caption Checks

- **Prose count impossibility:** Results states *"The PS score of 6 patients in the yoga group decreased, whereas it was almost unchanged in the control group."* Combining Table 3 (overall Yoga `Pre` mean `6.46` to `Post` `5.33`, total shift `-27` points) with Table 5a (Severe Yoga) and Table 5b (Fibromyalgia Yoga) decomposes the Yoga arm into three disjoint strata: non-FM Severe, FM Severe, and Mild-to-Moderate. Even allowing worsening in other patients, multiset intersection bounds across those three strata require at least `11` Yoga patients whose PS strictly decreased (and at least `12` under monotonic non-worsening), contradicting the prose count of `6` (which equals the `6` pooled Severe-to-Mild/Moderate transitions).
- **Fatigue Scale (`FS`) arithmetic (coherent but unblinded):**
  - Overall `ΔFS` (`-5.1 ± 4.8` vs `-1.8 ± 3.4`, `n = 24` per arm): `t = -2.748`, `p = 0.0085`, `d = 0.79` (printed `p = 0.009`, `ES = 0.79`).
  - Direct Post `FS` (`18.0 ± 5.9` vs `21.7 ± 6.3`): `t = -2.100`, `p = 0.0412`, `d = 0.61`.
  - Intention-to-treat last-observation-carried-forward (`ITT-LOCF`) sensitivity carrying zero change forward for excluded participants in this non-ITT complete-case analysis: `p < 0.01`, `d ≈ 0.76`.
  - Table 5a Severe `ΔFS` (`n = 14` vs `13`, `-6.6 ± 3.9` vs `-1.1 ± 3.4`): `t = -3.892`, `p = 0.00065`, `d = 1.50` (printed `< 0.001`, `ES = 1.48`).
  - Table 5b Comorbid FM `ΔFS` (`n = 6` vs `7`, `-6.3 ± 3.6` vs `+0.3 ± 3.7`): `t = -3.246`, `p = 0.00779`, `d = 1.81` (printed `0.008`, `ES = 1.81`).
- **Table 3 & Table 6 labeling discrepancies:** Table 3 labels the post-intervention non-severe row `"Mild to moderate (3–6)"` even though post-intervention Yoga scores include values below `3` (range `1–6`). Table 6's caption reads *"Differences in POMS F (fatigue) and V (vigor) scores in (a) severe patients and (b) those with comorbid fibromyalgia between the yoga group and the control group before (Pre) and after (Post) the intervention period"*, yet Table 6 contains only five columns (`Pre`, `Post`, `P`, `ES` for a single-session paired t-test inside the yoga arm) and no control-arm POMS data are reported anywhere in the paper.

## 3. Live `UMIN-CTR` Registry Comparison (`UMIN000023472` & `UMIN000030051`)

| Registry field | `UMIN000023472` (`R000027039`, Kyushu Univ.) | `UMIN000030051` (`R000034312`, IUHW) | Published article (`PMC12512564`) |
|---|---|---|---|
| Anticipated trial start date | `2016-05-12` | `2017-09-07` | Merged two-site sample without site adjustment |
| Registered date (retrospective lag) | `2016-08-04` (`84` days late) | `2017-11-20` (`74` days late) | Both records retrospectively registered |
| Last follow-up date (publication lag) | `2018-01-31` (`7.7` years to epub) | `2019-04-30` (`6.4` years to epub) | Published `2025-10-10` |
| Registered Primary Outcomes | 12-week `1) Chalder's fatigue scale score` and `2) POMS F score` | 12-week `1) Chalder's fatigue scale score` and `2) POMS F score` | Abstract leads with post-trial `PS` (not a registered primary); 12-week control POMS omitted, replaced by uncontrolled single-session yoga POMS |
| Blinding & site adjustment | `Open - no one is blinded`; `Institution is not considered as adjustment factor` | `Open - no one is blinded`; `Institution is not considered as adjustment factor` | Attending physician/first author scored PS, treated patients, collected data, and is a field editor for the journal |
| Inclusion refractory period & secondary scales | Refractory `>= 6 months`; secondary biomarkers / autonomic / fMRI | Refractory `>= 6 months`; post-completion Outcome Measures add `PS`, `SF-8`, `HADS` | Paper states `>= 3 months`; `SF-8`, `HADS`, and biomarkers omitted |

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC12512564`):** Limitations note that *"the PS scores of some patients did not change"*, that mechanisms are speculative, and that effects beyond 12 weeks are unknown. Contributions & Competing Interests disclose that the first author *"designed the study protocol, treated patients, collected data, and drafted the manuscript"* and *"is a field editor for Biopsychosocial Medicine."*
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, exact noncentral-t, rounded to 1 decimal):** Analyzed trial (`24` vs `24`) `MDE80 ≈ 0.8 SD`; Severe subgroup (`14` vs `13`) `≈ 1.1 SD`; Comorbid FM subgroup (`6` vs `7`) `≈ 1.7 SD`.

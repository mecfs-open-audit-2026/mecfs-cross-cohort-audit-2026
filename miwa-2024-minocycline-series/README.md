# Miwa (2024/2025): Oral Minocycline Pilot Series in ME/CFS & Long COVID Audit

Paper: Kunihisa Miwa, *eNeurologicalSci* (Dec 2, 2024; vol. 38, 100537), [DOI 10.1016/j.ensci.2024.100537](https://doi.org/10.1016/j.ensci.2024.100537) (`PMC11665601`, PMID 39720104), with published Table 4 Corrigendum (Jan 24, 2025; vol. 38, 100557; [DOI 10.1016/j.ensci.2025.100557](https://doi.org/10.1016/j.ensci.2025.100557), `PMC11911861`).  
Public data: `PMC11665601` XML (full text and Tables 1–4) and `PMC11911861` Corrigendum. No individual dataset outside Table 2 or trial protocol is publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — the claim that oral minocycline is an effective first-line treatment for ME/CFS and Long COVID rests on an unregistered, uncontrolled single-clinic series in which most patients were in the early post-viral window under 6 months, alongside unresolved table contradictions and statistical errors.

## Summary

Miwa reported a 6-week, single-author, unblinded, single-arm clinic series of oral minocycline (100 mg daily after a 200 mg loading day, with concurrent medications continued), rating 41 of 51 completers (80.4%, excluding early withdrawals; 10 of 51 unfavorable) as having a favorable symptom response verified by the sole physician-author. Auditing the published XML shows zero mentions of any clinical-trial registry and shows that 30 of 51 completers (58.8%, versus 21 of 51 at 6 months or longer) had illness duration under 6 months, short of standard 6-month ME/CFS diagnostic criteria; among the 18 Long COVID completers in Table 2, 10 of 18 (55.6%) had illness duration under 6 months and 9 of 18 (50.0%) were at 3 months or less, overlapping with natural early post-viral recovery. Across Tables 2, 3, and 4, multiple denominators, baseline counts, and p-values contradict one another (only partly addressed by a January 2025 corrigendum), and key hypothesis tests misapply unpaired and survival statistics to paired and fixed-horizon data.

## Main findings

| Check (`PMC11665601` XML & `PMC11911861`) | Paper reported | Public-file audit |
|---|---|---|
| Trial registration, controls & blinding | Concludes minocycline *"represents an effective first-line therapeutic option"* | Zero trial-registry mentions (`ClinicalTrials`, `UMIN`, `jRCT`, `ISRCTN`, `ICTRP`); single-arm, unblinded, no placebo or usual-care control; concurrent medications continued; outcomes *"after verification by the only doctor (author)"* |
| Illness-duration & early-recovery confound | Patients diagnosed with ME/CFS and Long COVID (WHO >= 3-month rule cited) | 30 of 51 completers (58.8%) had illness duration < 6 months; in Table 2 (18 Long COVID completers, duration 6.4 ± 4.7 months), 10 of 18 (55.6%) were < 6 months and 9 of 18 (50.0%) were <= 3 months, including patients below the 3-month WHO threshold |
| Table 3 denominator & text contradictions | Results states Table 3 covers the 51 completers; text cites 21 disequilibrium, 13 neuropathic pain (called significant) | Table 3 uses a smaller denominator than 51 across every nonzero percentage, lists lower baseline counts for disequilibrium (19 vs 21) and neuropathic pain (12 vs 13), and prints p = 0.052 for neuropathic pain; untouched by the 2025 corrigendum |
| Table 2 vs Table 4 & 2025 Corrigendum | Table 4 summarizes the 18 Long COVID completers from Table 2 | Original `PMC11665601` Table 4 divides every nonzero post-treatment percentage by a smaller denominator than 18, prints baseline brain fog as 41% instead of 44.4% (8 of 18), and differs by 1 from Table 2 across four post-treatment rows; Corrigendum `PMC11911861` fixes the denominator to 18 and brain fog to 44%, yet three post-treatment rows still disagree with Table 2 and baseline disequilibrium is printed as 5 of 18 (28%) instead of 8 of 18 (44%) |
| Statistical method errors | *"Fisher's exact test with Yates' correction"*; Cox hazard ratio 3.6 (95% CI 1.2–10.6, p = 0.02) for duration < 6 months | Yates' correction does not apply to Fisher's exact test, and paired before/after data were tested as unpaired (exact paired McNemar on Table 2 neuropathic pain gives p = 0.0625 vs printed 0.045); Cox regression is misapplied to a fixed 6-week binary outcome where a standard 2×2 Fisher exact test comparing < 6 vs >= 6 months is non-significant (p > 0.05) |

## What holds up and limits

In the Limitations section, the author transparently acknowledges that the study was not a double-blind randomized controlled trial (so placebo effects cannot be excluded), that many patients had illness duration under 6 months (so natural early-stage recovery cannot be excluded), and that a large-scale controlled trial is needed. The author also issued a prompt January 2025 corrigendum (`PMC11911861`) attempting to fix Table 4's percentages. However, the Abstract and Conclusions still present minocycline as an effective first-line treatment despite those acknowledged design limits. This audit evaluates the published numbers, design, and statistics only; it is not medical advice and does not test whether minocycline could help a defined subgroup in a properly blinded, randomized trial.

## Questions for the authors

1. Which version of the overall completer symptom table is right — the 51 completers and baseline counts (21 disequilibrium, 13 neuropathic pain) described in Results text, or the smaller denominator, lower baseline counts (19 and 12), and p = 0.052 printed in Table 3?
2. Why do three post-treatment symptom rows in the January 2025 Table 4 Corrigendum (`PMC11911861`) still differ from Table 2's itemized rows, and can the baseline disequilibrium entry (printed as 5 of 18 rather than 8 of 18 in the corrigendum) be clarified?
3. How do the symptom and illness-duration results change when analyzed strictly among patients meeting the 6-month ME/CFS criterion using paired McNemar tests and a fixed-horizon logistic or 2×2 contingency model rather than unpaired tests and Cox regression?
4. Could the de-identified individual-level dataset for the full completer cohort (including all baseline durations, concurrent therapies, and pre/post symptom ratings) be shared under controlled access?

## Reproduce

Runs cold in under 1 second (~167 MiB peak memory), downloading `PMC11665601` XML live from NCBI E-utilities / Europe PMC. No small counts or range ends are printed. Full verification notes are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python miwa-2024-minocycline-series/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

# Miwa (2024/2025, *eNeurologicalSci*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is verified directly from `PMC11665601` JATS XML (`DOI 10.1016/j.ensci.2024.100537`) and its linked January 2025 Corrigendum (`PMC11911861`, `DOI 10.1016/j.ensci.2025.100557`). No small counts or range ends are printed.

## 1. Study Design, Registration & Duration Audit

| Audit item | Published text (`PMC11665601`) | Verification result |
|---|---|---|
| Trial registration | None reported | Zero mentions of `ClinicalTrials`, `NCT0`, `UMIN`, `jRCT`, `ISRCTN`, or `ICTRP` anywhere in XML |
| Control arm & blinding | Single-arm consecutive private-clinic series; concurrent medications continued | Unblinded, uncontrolled; ethics approval from clinic's own committee (2020-001); ratings *"after verification by the only doctor (author)"* |
| Overall completer outcome | 41 of 51 (80.4%) favorable (PS drop >= 2 points) | 41 of 51 (80.4%) favorable, 10 of 51 (19.6%) unfavorable (excluding early withdrawals) |
| Completer illness duration | Inclusion allowed illness duration >= 2 months (none had illness duration of 3 years or longer) | 30 of 51 completers (58.8%) had duration < 6 months; 21 of 51 (41.2%) had duration >= 6 months |
| Table 2 Long COVID completers (N = 18) | Mean age 35.8 ± 18.2 yr (printed 36 ± 18), duration 6.4 ± 4.7 months | 10 of 18 (55.6%) had duration < 6 months; 9 of 18 (50.0%) were <= 3 months, including patients below the WHO >= 3-month definition cited in Methods |

## 2. Internal Table & Corrigendum Contradictions (Aggregate Verification Only)

| Comparison | Printed in `PMC11665601` (or `PMC11911861`) | Audit finding |
|---|---|---|
| Text completer N vs Table 3 denominator | Results states Table 3 shows the 51 completers | Table 3's caption uses a smaller denominator than 51, and every nonzero Table 3 percentage divides by that smaller denominator (unchanged by the 2025 corrigendum) |
| Disequilibrium baseline (Text vs Table 3) | Text Section 3.3 states 21 patients had disequilibrium | Table 3 prints 19 at baseline (mismatch) |
| Neuropathic pain baseline & p-value (Text vs Table 3) | Text Section 3.5 states 13 patients had neuropathic pain; Section 3.6 calls post-treatment reduction significant | Table 3 prints 12 at baseline (mismatch) and prints p = 0.052 (non-significant at alpha = 0.05) |
| Original Table 4 vs Table 2 (`PMC11665601`) | Table 4 summarizes the 18 Long COVID completers from Table 2 | All nonzero Table 4 post-treatment percentages divide by a single smaller denominator than 18; baseline brain fog prints 41% instead of exact 8 of 18 (44.4%); four post-treatment symptom rows are 1 lower than Table 2's itemized sums |
| January 2025 Corrigendum (`PMC11911861`) | Issued Jan 24, 2025 to correct Table 4 percentages | Fixes Table 4 percentages to denominator 18 and corrects baseline brain fog to 44% (8 of 18), yet three post-treatment symptom rows (fatigue, post-exertional malaise, unrefreshing sleep) still remain 1 lower than Table 2, and baseline disequilibrium is printed as 5 of 18 (28%) — neuropathic pain's baseline — instead of 8 of 18 (44%) |

## 3. Statistical Method Audits

- **Unpaired "Fisher's exact test with Yates' correction" on paired before/after counts:** Yates' continuity correction applies to Pearson's chi-square test, not Fisher's exact test, and before-versus-after measurements on the same patients are paired. Applying the exact paired two-sided McNemar test directly to Table 2's 18 paired Long COVID patients yields p = 0.0625 for neuropathic pain (non-significant, versus printed unpaired p = 0.045).
- **Cox proportional hazards on a fixed 6-week binary outcome:** Abstract and Results report HR = 3.6 (95% CI 1.2–10.6, p = 0.02) for shorter illness duration (< 6 months) predicting favorable 6-week response. Because treatment response was evaluated at a fixed 6-week endpoint rather than as a time-to-event survival outcome, a standard two-sided 2×2 Fisher exact test comparing < 6 months versus >= 6 months among the 51 completers is non-significant (p > 0.05).

## 4. Author Disclosures Credited

In Limitations, Miwa explicitly noted that the study was not a double-blind randomized controlled trial (so placebo effects could not be excluded), that many participants had illness duration under 6 months (so natural spontaneous early-stage recovery could not be excluded), and that a large-scale controlled trial is warranted.

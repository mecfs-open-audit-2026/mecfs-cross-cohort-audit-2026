# Peluso et al. (2026): AER002 Anti-Spike Antibody Long COVID Trial

Paper: Peluso, Ryder, Henrich, Deeks et al., *Nature Communications* (Sep 30, 2026),
[DOI 10.1038/s41467-026-77925-y](https://doi.org/10.1038/s41467-026-77925-y)
(`PMC13720204`, `NCT05877508`; N = 36, 24 AER002 vs 12 placebo).
Public data: Springer Nature Source Data (`41467_2026_77925_MOESM4_ESM.xlsx`, 205
KB) and ClinicalTrials.gov v2 API (`NCT05877508`). Research use only; not clinical
advice.

**Verdict:** **Main result holds** (secondary claim affected) — the paper's main null clinical trial result holds (`WHO-DAS` p = 0.051 reproduces).

Three exploratory biomarker analyses (pooled 6,204-term proteomics q-values, an imaging sub-study too small to decide either way with flat spinal-cord change scores alongside lower baseline-adjusted uptake across all four regions, none passing correction, and a Figure 8 placebo-responder coding discrepancy) need correction or clarification.

## Summary

Peluso et al. ran the first double-blind, placebo-controlled trial of a monoclonal
anti-SARS-CoV-2 antibody (`AER002`) in 36 Long COVID patients (58% meeting ME/CFS
criteria) and candidly reported no benefit across symptom, walking, cognitive,
autonomic, or routine inflammatory outcomes. Using the open Source Data workbook, a
random-intercept model reproduces Table 2 closely (`WHO-DAS 2.0` +3.99, p = 0.051),
and permutation testing shows all 11 Day-90 clinical estimates leaning toward
placebo occurs about 1 in 18 times by chance when outcomes correlate (not evidence
of harm). Checking the three exploratory biomarker analyses identifies three issues
not addressed in peer review: Figure 5 proteomics q-values pooled 6,204 p-values
across six model terms (0 of 1,034 pass per contrast), the 10-person PET sub-study
has flat spinal-cord change scores alongside nominally lower baseline-adjusted
uptake (0 of 4 corrected), and Figure 8 codes placebo responders differently from
Figure 2f and the Results text.

## Main findings

A random-intercept REML model (`arm * visit + base_avg + (1 | PID)`) reproduces
Table 2 closely (`PROMIS-29 PHSS` -4.06, p = 0.078; `WHO-DAS 2.0` +3.99, p = 0.051;
6-minute walk -31.28 m, p = 0.158). Although all 11 Day-90 outcomes numerically
leaned toward placebo, their median pairwise correlation is 0.47; across 200,000
random allocations, all 11 lean toward placebo in 5.5% (~1 in 18; 10.7% either arm).

| Analysis in Source Data (`MOESM4`) | Paper highlight | Direct audit from deposited data |
|---|---|---|
| Table 2 clinical outcomes (N = 36) | Null primary and secondary endpoints | REML reproduces Table 2 (`WHO-DAS` +3.99, p = 0.051); 11 of 11 placebo lean occurs ~1 in 18 by chance |
| Fig. 5 Olink proteomics (1,034 proteins) | 3 proteins flagged at q < 0.05 (`RET`, `PTPN14`, `GBP2`) | Exact Storey fit over 6,204 pooled p-values (6 terms x 1,034); 0 of 1,034 pass per contrast (min q = 0.559–0.998) |
| Fig. 7 `[18F]F-AraG` PET (10-person sub-study) | Possible blunting in submandibular gland | Spinal-cord change scores flat (+/-35% CIs); baseline-adjusted ANCOVA lower in all 4 regions (p = 0.028–0.114, 0 of 4 corrected; 37%–57% 80% minimum detectable effect, MDE80) |
| Fig. 8b low-Ab drug exposure (`AUCinf`) | Exposure linked to response in low-Ab group | Active-only p = 0.085–0.310 (n = 13–15); deposited `AUCinf` gives Hi-v-Lo OR 40.8 vs printed 116.14; placebo responder rate coded as 50% in Fig. 8 vs 67% (Fig. 2f) and 75% (text) |

In Figure 5, recomputing integer ranks from the deposited `p` and `q` columns
reconstructs one Storey calculation over 6,204 p-values (`pi0 = 0.7614`, matching
723 ranks within 1.8e-12), placing `PTPN14` at pooled rank #534 and `RET` at #567;
testing each contrast alone gives 0 of 1,034 hits. In Figure 7 (10-person PET
sub-study), change comparisons need 37%–57% baseline shifts for 80% power: paired
`Post - Pre` change scores are flat in both spinal regions where pre-infusion gaps
already existed (-33.5% and -38.3%; p = 0.815 and 0.999), while baseline-adjusted
ANCOVA points downward in all four regions (p = 0.028–0.114, 0 of 4 after 4-region
BH correction), with submandibular uptake falling in about half of active
patients and rising in most placebo patients.

## What holds up and limits

The authors deserve real credit for transparent null clinical reporting, open Source
Data, a Transparent Peer Review file, disclosure of baseline antibody and Cauda
Equina PET imbalances, and explicit underpowered framing. At N = 36 (and n = 10 in
PET), the primary `PROMIS-29 PHSS` 95% interval spans -8.6 to +0.5 points (80% power
needs 6.36 points), leaving modest or subgroup effects, repeated dosing, and
next-generation antibodies open. Because Day-180 `PGIC` scores are absent from
`MOESM4`, the reason for the 50% vs 75% placebo responder discrepancy in Figure 8
remains open.

## Questions for the authors

1. Because Figure 5 q-values match one Storey call over 6,204 p-values while 0 of
   1,034 interaction tests pass per contrast, which p-values entered `qvalue()`, and
   should the Figure 5 highlights be updated?
2. Why does Placebo show 67% responders at Day 90 (Fig. 2f) and 75% in the
   text (`"D90 and/or D180"`), yet 50% in Fig. 8 (`"both time points"`), while
   Active stays 42% (10 of 24)?
3. Why does fitting on the deposited Fig. 8b `AUCinf` column yield different odds
   ratios and p-values than Supplementary Table 8 (High-vs-Low OR 40.8 vs printed
   116.14)?
4. Given pre-infusion PET differences in thoracic spinal cord (-33.5%) and cauda
   equina (-38.3%), how should readers weigh flat paired change scores (+/-35% CIs)
   alongside baseline-adjusted estimates (0 of 4 corrected)?
5. Table 2 prints constant interval widths across days 30, 90, and 180 (matching
   random-intercept REML) while Methods state unstructured covariance; which
   structure generated Table 2?

## Reproduce

Runtime is about 4 seconds (downloads `MOESM4` and ClinicalTrials.gov v2 JSON live).
Full 11-endpoint Table 2 comparisons, Olink Storey tables, PET region tables, and
Figure 8 sensitivity checks are in [DETAILS.md](DETAILS.md).

```bash
python aer002-2026-natcommun-rct/reproduce.py
# Optional: --cache-dir /path/to/cache
```

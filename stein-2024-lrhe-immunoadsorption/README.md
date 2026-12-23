# Stein, Scheibenbogen et al. (2024): Repeated Immunoadsorption Open-Label Pilot in Post-COVID ME/CFS Audit

Paper: Elisa Stein, Cornelia Heindrich, Kirsten Wittke, Claudia Kedor, Rebekka Rust, Helma Freitag, Franziska Sotzny, Anne Krüger, Markus Tölle, Patricia Grabowski, Carmen Scheibenbogen, and Laura Kim, *The Lancet Regional Health – Europe* (Dec 12, 2024; vol. 49, 101161), [DOI 10.1016/j.lanepe.2024.101161](https://doi.org/10.1016/j.lanepe.2024.101161) (`PMC11699797`, PMID 39759581; uncited registry [`NCT05629988`](https://clinicaltrials.gov/study/NCT05629988)).  
Public data: `PMC11699797` XML (Table 1 and text), Europe PMC supplementary files (`mmc1.docx`, `mmc2.docx`), and ClinicalTrials.gov v2 API (`NCT05629988`).  
Research use only; not clinical advice.

**Verdict:** **Partial** — Month-1 physical-functioning gains reproduce from Table 1 (+17.75 points, p = 2.27e-4) in this openly exploratory pilot, but the printed 95% confidence interval is asymmetric, responder counts sum to 21 of 20, and autoantibodies rebound by Month 6.

The article also omits its retrospective ClinicalTrials.gov registration (`NCT05629988`) and several registered secondary outcomes, while uncontrolled open-label delivery with lorazepam co-therapy leaves efficacy unresolved pending blinded randomized trials.

## Summary

Stein and colleagues performed five sessions of IgG immunoadsorption (IA) in 20 adults with post-COVID myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) and elevated beta-2 adrenergic receptor autoantibodies (`β2 AR-AB`), reporting a Month-1 Short Form-36 Physical Functioning (`SF-36 PF`) increase of 17.75 points (95% CI 13.41 to 26.16, d = 1.19) and 14 responders. Reconstructing Table 1 confirms the +17.75 mean gain (paired t(19) = 4.53, p = 2.27e-4; Wilcoxon p = 4.39e-4), yet the printed 95% CI [13.41, 26.16] is asymmetric around 17.75 (midpoint 19.79 vs paired t-interval [9.56, 25.94], whose lower bound dips below the 10-point minimal clinically important difference). Text and Figure 1 print 14 responders plus 7 non-responders (21 for 20 patients; Table 1 has 14 vs 6), all seven immunoglobulins and autoantibodies rebounded to baseline by Month 6 while symptom improvements persisted alongside null EndoPAT vascular testing, and the retrospective registration `NCT05629988` is uncited.

## Main findings

| Check (`PMC11699797` XML & `NCT05629988`) | Paper reported | Public-file audit |
|---|---|---|
| Primary Month-1 `SF-36 PF` & 95% CI (N = 20) | +17.75 (95% CI 13.41 to 26.16, p < 0.0001, d = 1.19) | Mean +17.75 (SD 17.51, paired t(19) = 4.53, p = 2.27e-4, Wilcoxon 4.39e-4) holds; [13.41, 26.16] has midpoint 19.79 (+2.04 above 17.75, incompatible with a symmetric t or linear mixed model, LMM, CI; paired t-CI [9.56, 25.94]); d = 1.19 matches Glass's Delta (1.194) vs paired `d_z` = 1.014 |
| Responder counts (Table 1 vs text & Fig. 1) | 14 responders (`>= 10` pts) and 7 non-responders (`<= 10` pts in Fig. 1c) | 14 + 7 = 21 != 20; Table 1 has 14 Yes and 6 No with identical M0 and M1 means (32.50, matching Fig. 1c's flat curve, pointing to a label typo); age gap is null on prespecified Mann–Whitney U (p = 0.075; Welch 0.0088) |
| Autoantibody rebound & objective endpoints | Elevated `β2 AR-AB` selected; Month-6 `SF-36 PF` +12.81 (p = 0.002) | `β2 AR-AB` fell in all patients regardless of response, and Figure 2 shows all 7 immunoglobulins and autoantibodies returned to baseline (`ns`) by Month 6 while symptoms stayed improved; EndoPAT reactive hyperemia index (RHI) was unchanged; repeat handgrip reached unadjusted p = 0.042 in women only |
| Uncited `NCT05629988` & protocol gaps | No registry ID cited; open-label with optional lorazepam (3 days) | `NCT05629988` (BMBF `01EP2201`, N = 20) was submitted 78 days (~2.5 mo) after start and lists unreported Chalder Fatigue, Passive Standing, and work hours (`mmc1` also lists SDMT and Month 3/6 repeats); `mmc2` Fig. S2 inverts the Bell scale |

## What holds up and limits

The short-term pre-to-post `SF-36 PF` gain (+17.75, p = 2.27e-4), cohort age and duration medians (40 years, 22 months), and baseline-to-change check (Spearman r = -0.14, p = 0.55) reproduce cleanly from Table 1, and all eight other continuous LMM 95% CIs checked are symmetric within 0.01. The authors candidly disclose the small uncontrolled design, reliance on subjective outcomes, acute lorazepam co-therapy, that autoantibody reductions occurred *"independent of response"*, that a catheter-related internal jugular vein thrombosis occurred, that severe homebound patients were excluded, and patent/consulting ties involving Charité, CellTrend, and Miltenyi Biotec, while noting ongoing randomized controlled trials (RCTs). At 80% power (two-sided alpha = 0.05), the 80% minimum detectable effect (MDE80) for a paired sample of 20 is `d_z` = 0.66 standard deviations (SD, ~11.6 `SF-36 PF` points).

## Questions for the authors

1. Which version of the Month-1 `SF-36 PF` 95% confidence interval is right — printed [13.41, 26.16] (midpoint 19.79) or a symmetric interval around 17.75 (paired t-interval [9.56, 25.94])?
2. Can you confirm that the non-responder count in text and Figure 1 should be 6 rather than 7 (matching Table 1's 14 Yes and 6 No)?
3. Why was `NCT05629988` omitted from the article, and what were the 4-week and 6-month results for the registered Chalder Fatigue Scale, Passive Standing Test, and cognitive outcomes?
4. Could the full longitudinal outcome and autoantibody tables be shared under controlled access?

## Reproduce

Runs in ~1 s (~111 MiB peak memory), downloading `PMC11699797` XML and `NCT05629988` JSON directly. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python stein-2024-lrhe-immunoadsorption/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

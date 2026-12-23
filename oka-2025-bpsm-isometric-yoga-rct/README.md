# Oka, Lkhagvasuren & Yamada (2025): Recumbent Isometric Yoga RCT in ME/CFS Audit

Paper: Takakazu Oka, Battuvshin Lkhagvasuren, and Yu Yamada, *BioPsychoSocial Medicine* (Oct 10, 2025; vol. 19, 19), [DOI 10.1186/s13030-025-00339-7](https://doi.org/10.1186/s13030-025-00339-7) (`PMC12512564`, PMID 41074089; [`UMIN000023472`](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000027039), [`UMIN000030051`](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000034312)).  
Public data: `PMC12512564` XML (Tables 1–7) and live University Hospital Medical Information Network Clinical Trials Registry (`UMIN-CTR`) records. No individual-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — for the Abstract's primary claim that post-trial Performance Status (PS) was *"significantly lower than that of the control group (P < 0.001)"*, between-arm tests are null (p = 0.858, 0.157, and 0.112; severe p = 0.561); both printed Table 3 values match pooled pre-versus-post tests rather than arm comparisons, and both registries were filed late with switched primary outcomes, while unblinded fatigue-change arithmetic verifies.

## Summary

Oka and colleagues ran a 12-week open-label randomized controlled trial (RCT) of recumbent isometric yoga plus pharmacotherapy versus pharmacotherapy alone in myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS; non-intention-to-treat complete-case analysis, 24 per arm, 48 total), stating post-trial Performance Status (PS) was *"significantly lower than that of the control group (P < 0.001)"*. Between-arm tests on Table 3's post-trial counts show no clear difference across the eight PS levels or in severe PS 7–8 status. Both printed Table 3 values match pooled 48-patient pre-versus-post tests instead (two-sided McNemar p = 0.03125, Cramer's V = 0.778 on 6 pooled severe shifts; pooled pre-by-post Kendall's tau-b = 0.760). Both `UMIN-CTR` records were retrospectively registered, merged across two sites without adjustment after a 6.4-year lag, and registered 12-week Chalder Fatigue Scale (FS) and Profile of Mood States (POMS) Fatigue rather than PS as primary outcomes.

## Main findings

| Check (`PMC12512564` XML & live `UMIN-CTR`) | Paper reported | Public-file audit |
|---|---|---|
| Post-trial between-arm PS (Table 3, 24 vs 24) | *"significantly lower than that of the control group (P < 0.001)"*; severe P = 0.031 | Null between arms: 2x8 Fisher–Freeman–Halton p = 0.858, Mann–Whitney U p = 0.157, t-test p = 0.112; post severe (9 of 24 vs 12 of 24) Fisher exact p = 0.561 |
| Source of Table 3 P < 0.001 (0.76) & 0.031 (0.78) | Printed beside post-trial counts | Pooled 48-patient Pre-by-Post tests: McNemar on 6 pooled shifts gives p = 0.03125, Cramer's V = 21/27 = 0.778 (yoga-only p > 0.05, V = 0.655); pooled 6x8 table gives p < 0.0001, Kendall's tau-b = 0.760 |
| Prose count of yoga PS improvers | *"The PS score of 6 patients in the yoga group decreased"* | Inconsistent with Tables 3 and 5, which require at least 11 yoga patients decreasing (at least 12 without worsening) |
| Live `UMIN-CTR` & caption audit | Registered RCT; Table 6 states *"between the yoga group and the control group"* | Retrospectively registered (84 and 74 days late), merged across two sites without adjustment, 6.4-year lag; registered primaries were 12-week Chalder FS and POMS Fatigue (PS not primary; SF-8, HADS, and control POMS omitted); Table 3 labels post non-severe scores 3–6 despite scores below 3 |

## What holds up and limits

Chalder Fatigue Scale (FS) change arithmetic verifies: between-arm change (-5.1 ± 4.8 vs -1.8 ± 3.4) gives t = -2.748, p = 0.0085, Cohen's d = 0.79 (post FS p = 0.041, d = 0.61; carrying zero change forward keeps p < 0.01, d ~ 0.76), and Table 5 subgroup FS changes verify in severe (14 vs 13, p = 0.00065, d = 1.50) and fibromyalgia (FM, 6 vs 7, p = 0.0078, d = 1.81) groups. Change in PS (-1.1 ± 1.3 vs -0.3 ± 0.5, p = 0.005) is coherent, though unblinded. Authors note *"the PS scores of some patients did not change"*, speculative mechanisms, and unknown durability beyond 12 weeks, and disclose that the first author *"treated patients, collected data, and drafted the manuscript"* and *"is a field editor for Biopsychosocial Medicine."* Without raw data, paired transitions cannot be checked, and this note assesses reported statistics rather than efficacy. At 80% power (two-sided alpha = 0.05), minimum detectable effects (MDE80) are about 0.8 standard deviations (SD) overall, 1.1 SD in severe ME/CFS, and 1.7 SD in comorbid FM.

## Questions for the authors

1. Were Table 3's P < 0.001 (0.76) and P = 0.031 (0.78) run on pooled pre-versus-post PS tables across all 48 patients rather than between post-trial arms?
2. Why does Results state *"The PS score of 6 patients in the yoga group decreased"* when Tables 3 and 5 require at least 11 yoga decreasers?
3. Why were the registered 12-week control POMS Fatigue primary outcome, Short Form-8 (`SF-8`), and Hospital Anxiety and Depression Scale (`HADS`) omitted, and how does site adjustment alter results?
4. Could the de-identified trial dataset be shared under controlled access?

## Reproduce

Runs cold in ~5 s (~155 MiB peak memory), downloading `PMC12512564` XML and live `UMIN-CTR` records (with fallback). Zero small cells below five, dropout totals, diary complements, age ranges, vignettes, or emails are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python oka-2025-bpsm-isometric-yoga-rct/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

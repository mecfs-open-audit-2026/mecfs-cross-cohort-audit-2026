# Inderyas, Thapaliya, Barnden et al. (2026): 7T Stroop Task-fMRI Connectivity in ME/CFS and Long COVID Audit

Paper: Maira Inderyas, Kiran Thapaliya, Sonya Marshall-Gradisnik, and Leighton Barnden, *Journal of Translational Medicine* (Jan 20, 2026; vol. 24, 236), [DOI 10.1186/s12967-026-07708-y](https://doi.org/10.1186/s12967-026-07708-y) (`PMC12903671`, PMID 41559785).  
Public data: `PMC12903671` XML (Tables 1–2 and text) and Springer supplementary document `12967_2026_7708_MOESM1_ESM.docx` (demographics and disability scores for N = 68). Connectivity matrices and CONN outputs are not publicly deposited (*"available by the authors upon reasonable request"*).  
Research use only; not clinical advice.

**Verdict:** **Partial** — within-contrast region-to-region connectivity tests applied age and sex adjustment, yet no group-by-condition interaction was tested and 7 of 23 Table 2 rows conflict with their effect signs, including two blocks with internal same-sign contradictions.

## Summary

Inderyas, Thapaliya, Barnden, and colleagues used 7-Tesla functional magnetic resonance imaging (fMRI) before and after a Stroop cognitive-fatigue task in 27 ME/CFS patients, 17 Long COVID patients, and 24 healthy controls (68 analyzed after excluding 10 of 78 scanned participants for quality control). Auditing all 23 rows of Table 2 shows that 7 of 23 conflict with standard Beta and t-value sign conventions, and two contrast blocks assign both Increased and Reduced to identically signed rows — an internal contradiction no contrast flip can reconcile. One undirected edge (Left LP to Right rPFC) is listed twice with identical Beta = -0.96 and t = -3.57 under different per-seed false-discovery rate (FDR) values (0.042 vs 0.028), three positive Patient > HC Post rows are attributed in Results prose to controls, and no formal group-by-condition interaction test was performed across nine separate contrast families. Re-analyzing `MOESM1` confirms controls (34.75 years) are 8.23 years younger than ME/CFS (42.98, p = 0.0043) and 11.45 years younger than Long COVID (46.20, p = 0.0016; ANOVA p = 0.0025), and 9 of 68 participants (13.2%) lacked WHODAS disability scores.

## Main findings

| Check (`PMC12903671` XML & `MOESM1`) | Paper reported | Public-file audit |
|---|---|---|
| Table 2 sign vs direction labels (23 rows) | 23 connectivity hits across 9 contrast blocks | 7 of 23 conflict with standard Beta/t sign (rows 5, 6, 7, 14, 15, 19, 23); 2 blocks have internal same-sign contradictions: in `pwME/CFS > HC Pre`, all 4 rows are negative yet 2 are labeled Reduced and 2 Increased; in `pwLC > pwME/CFS Post`, all 4 are positive yet 3 are labeled Increased and 1 Reduced |
| Duplicate edge & prose-vs-table flips | Distinct edges summarized in Table 2 and Results | Rows 13 and 16 (`pwME/CFS > HC Pre`) list Left LP <-> Right rPFC twice (Beta = -0.96, t = -3.57; per-seed p-FDR 0.042 vs 0.028); `pwLC Post > pre` (Beta = +0.39) reverses HC's sign convention; 3 positive Patient > HC Post rows (12, 17, 18) are attributed in prose to controls |
| Missing interaction & Methods mismatch | Concludes distinct pre-to-post patterns across groups | Zero Group × Condition (Pre vs Post) interaction tests appear in the paper; 9 contrast families were run across unequal groups (17, 24, 27; 1.59× ratio) with no cross-contrast adjustment; Methods contains mismatched voxel-level cluster text despite 67-ROI analysis |
| `MOESM1` demographics & missingness (N = 68) | Table 1 prints means and population SDs | Controls (34.75 ± 8.58 sample SD / 8.39 pop SD) are 8.23 yr younger than ME/CFS (42.98, p = 0.0043) and 11.45 yr younger than LC (46.20, p = 0.0016; ANOVA F = 6.58, p = 0.0025); sex is balanced (p = 0.799); 9 of 68 (13.2%) lack WHODAS scores |

## What holds up and limits

The authors deserve credit for applying CONN within-contrast region-to-region FDR (p-FDR < 0.05), including age and sex covariates in between-group models, applying CompCor and ART denoising, sharing `MOESM1` demographics, and noting small sample sizes, missing clinical scores, and unmeasured prior COVID-19 history. Because baseline correlation signs and CONN contrast matrices are unpublished, we cannot determine whether Table 2's same-sign contradictions reflect undocumented anti-correlation re-labeling, flipped contrasts, or transcription errors. At these group sizes, two-sided minimum detectable effect at 80% power (MDE80, nominal alpha = 0.05) is 0.91 standard deviations (SD) for Long COVID versus controls (17 vs 24) and 0.80 SD for ME/CFS versus controls (27 vs 24).

## Questions for the authors

1. Within `pwME/CFS > HC Pre` (four negative rows) and `pwLC > pwME/CFS Post` (four positive rows), why do identically signed rows carry opposite Increased and Reduced labels, and which direction is right for rows 5, 6, 7, 12, 14, 15, 17, 18, 19, and 23?
2. Was Left LP <-> Right rPFC listed twice (rows 13 and 16) due to per-seed CONN FDR, and how many unique edges survive symmetric whole-matrix FDR?
3. When a formal Group × Condition (Pre vs Post) interaction model is fitted adjusting for age, sex, and cross-contrast multiplicity, which edges remain significant?
4. Could the de-identified 67 × 67 connectivity matrices and CONN contrast definitions be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~111 MiB peak memory), downloading `PMC12903671` XML and Springer `MOESM1` live. No small counts or range ends are printed. The full 23-row Table 2 audit is in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python thapaliya-2026-jtm-7t-stroop-fmri/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```

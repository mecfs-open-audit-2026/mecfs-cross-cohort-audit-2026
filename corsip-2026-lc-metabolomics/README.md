# CORSIP Long COVID Multi-Omics Audit (`PMC13275656`)

Espín E, Yang C, Shannon CP, et al. (Tebbutt SJ). *Frontiers in Cellular and Infection
Microbiology* (2026), PMID 42328163,
[`PMC13275656`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13275656/), DOI
[`10.3389/fcimb.2026.1808564`](https://doi.org/10.3389/fcimb.2026.1808564). Public
data: [`estefespin/CORSIP_omics`](https://github.com/estefespin/CORSIP_omics) on
GitHub (NanoString tables and all 6 unfiltered LC-MS metabolomics matrices).

**Verdict:** Main claim affected (metabolomics) — the 24 highlighted metabolites were screened and retested on the same 12 people (shuffled labels match ~1 in 8 times, p = 0.12); the NanoString blood-gene signal reproduces on the deposited matrix (63 genes at 10% FDR) though it is fragile to single participants.

## Summary

Espín et al. profiled non-hospitalized healthcare workers with Long COVID versus
recovered colleagues using a 750-gene whole-blood RNA panel (8 Long COVID, 29
controls) and blood metabolomics before and after infection (6 vs 6). Reanalyzing
their public GitHub files confirms that the blood-gene signal reproduces from the
deposited matrix (63 genes at 10% false-discovery rate) but is fragile to single
participants and did not replicate in two external cohorts the authors tested. In the
metabolomics arm, the 24 highlighted molecules were screened from 37,642 features on
the same 12 people and then statistically retested on those same samples; repeating
that entire workflow with randomly shuffled disease labels yields results at least
this strong about 1 time in 8 (p = 0.120).

## Main findings

In the 37-person NanoString arm, the overall 750-gene group test reproduces the paper
(F = 2.337, R² = 0.0626, p = 0.0170), as does the paper's unadjusted `limma` list (63
genes at 10% false-discovery rate; 35 at 5%). One extreme record drives much of the
750-gene multivariate test (omitting it shifts p to 0.0949, though excluding 222
background-floor genes restores p = 0.0107). An age-, sex-, and BMI-adjusted model
finds 34 genes below 5% FDR, but leave-one-out counts swing from 4 to 60 across
individual Long COVID participants (only 4 of 34 remain significant in all 37 fits).
All 5 viral probes sit at the background floor in 95%–100% of samples (unreported by
the paper), and one record in `Joined_BMI.csv` holds an implausible body-mass index
entry that slightly shifts Table 1's median but is unused in the paper's gene model.

In the 12-person metabolomics arm, Methods 2.5.9 notes no multiple-testing adjustment
during screening, but does not state that downstream group-separation, `limma`, and
24-metabolite change tests reuse the exact same 6-vs-6 samples already filtered for
post-infection p < 0.05. Across all 37,642 raw features, 856 reach unadjusted
post-infection p < 0.05 — sitting at the 12th percentile of all 462 exact label
shuffles (median 1,332). None of the six deposited within-mode hit lists passes 5%
FDR (minima 0.088–0.9999), and global correction yields 0 of 37,642 hits.

On the 31,966 unfiltered detected post-infection features, overall group separation
is null (F = 0.790, R² = 0.0732, exact p = 0.944). Restricting to the 24 already-
selected metabolites on their native log2 scale jumps post-infection separation to
F = 7.34, R² = 0.423, exact p = 0.0022 — largely forced by screening, since any
features passing p < 0.05 on 6 vs 6 samples guarantee R² >= 0.332. Moreover, the
paper's reported R² = 0.181 pools both visits together (24 rows treated as
independent; exact reproduction 0.1811). Under shuffled labels across the full
workflow, change-over-time hits are partly circular (5.0-fold enrichment), and a
calibrated combined score at least this strong appears roughly 1 time in 8
(p = 0.120).

| Analysis (`CORSIP_omics`) | Unfiltered / sensitivity result | Published / post-selection comparison |
|---|---|---|
| NanoString PERMANOVA (750 genes, N = 37) | F = 2.337, R² = 0.0626, p = 0.0170 (0.0949 excl. 1 record) | Paper: F = 2.337, R² = 0.063, p = 0.016 |
| NanoString DEGs (N = 37) | Paper `limma`: 63 at FDR < 0.10 (35 < 0.05); adj: 34 (4–60 LOO) | External cohorts null (`GSE224615`, `GSE275334`) |
| LC-MS unfiltered `T1` (37,642 features) | 856 p < 0.05 (12th pct of shuffles; med 1,332); 0 global FDR | Within-mode FDR 0.088–0.9999; 22/24 post-selection |
| LC-MS PERMANOVA (`T1` & both visits) | Unfiltered `T1` (31,966): F = 0.790, R² = 0.0732, p = 0.944 | Curated 24 native log2 `T1`: F = 7.34, R² = 0.423, p = 0.0022; both visits 0.1811 |
| Full-pipeline shuffled calibration | 41% both-visit p <= 0.001; 22% `limma` >= 22/24; 29% change FDR | Combined calibrated score p = 0.120 (~1 in 8) |

## What holds up and limits

The authors transparently framed the study as an exploratory pilot, noted overfitting
and unadjusted screening as limits, and reported null external RNA replication. A
gene-expression difference exists in the deposited 37-person matrix (Freedman–Lane
permutations match 34+ hits in only 1.3% of runs), though exact genes are unstable and
cell-count shifts cannot be ruled out without blood counts. In metabolomics, 6 vs 6
samples across > 30,000 features have low power, so targeted replication is needed to
test leads like `oxoglutarate` (paired change g = +2.45, p = 0.00097; ~0.14
full-pipeline).

## Questions for the authors

1. Were cross-mode FDR corrections or an unfiltered post-infection multivariate test
   (p = 0.944) checked before screening down to the 24 metabolites?
2. Since the 24 metabolites were screened on the same 12 people and R² = 0.181 pools
   both visits, should downstream multivariate, `limma`, and longitudinal FDR values
   be labeled as exploratory post-selection summaries?
3. Could the authors check the implausible BMI entry in `Joined_BMI.csv` and why
   deposited `Metabolites_ttest_T1.csv` is byte-identical to `Metabolites_ttest_T0.csv`?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~80 s cold, live GitHub fetch, zero participant
IDs or extreme values printed). Full sensitivity ladders and top-6 metabolite
trajectories are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python reproduce.py
```

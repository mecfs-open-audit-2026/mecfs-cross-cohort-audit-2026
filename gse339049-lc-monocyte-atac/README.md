# Velthuijs, Röring, Groh, Mhlanga Lab (`GSE339049`, Jul 2026) — Monocyte ATAC-seq Design, Severity-Gradient & Small-Nuclear-RNA Audit

> **Research use only — not clinical advice.** This audit evaluates technical, statistical, and reproducibility properties of public NCBI GEO deposits; it does not diagnose, treat, or provide medical guidance for any individual.
>
> **Fairness Note:** **Nothing here shows that the depositors' biological conclusion is wrong; no paper is available yet, and the depositors have not had the chance to answer.**

- **Public GEO Deposits:**
  - **Primary ATAC-seq Series:** [`GSE339049`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339049) (Velthuijs, Röring, Groh, Mhlanga Lab, Radboud University, Nijmegen, Netherlands; public `2026-07-22`; `BioProject PRJNA1496874`; `N = 48` fresh-blood monocyte ATAC-seq libraries: `18` Severe Long COVID, `13` Mild Long COVID, `17` Nonsymptomatic recovered controls).
  - **Companion Single-Cell Series (Same Study):** [`GSE335593`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335593) (public `2026-10-01`; `N = 11` STAMP-CosMx PBMC libraries: `6` Severe, `2` Mild, `3` Nonsymptomatic).
  - **Publication Status:** No linked journal publication or indexed preprint is attached to `GSE339049` or `GSE335593` (`pmids = []` as of Dec 2026); all study-design descriptions below come verbatim from the public NCBI GEO series summaries and sample protocols.
- **Public Upstream Data (Auto-Downloaded Live, `~26 s` cold):** `GSE339049` sample metadata, `GSE339049_Counts.tsv.gz` (`10.5 MB`, `141,471` peaks × `48` samples), `GSE335593` sample metadata, plus UCSC `hg38` `cpgIslandExt.txt.gz` and RepeatMasker `snRNA` (`U1/U2/U4/U5`, streamed on the fly). Zero raw GSM accessions, sample IDs, or small-group BMI/recovery ranges are printed.

---

## Plain-English Summary

The `GSE339049` GEO series summary reports an ATAC-seq chromatin-accessibility profile of monocytes isolated from **fresh blood** (`"Ficoll PBMC isolation followed by MACS pan-monocyte isolation kit on fresh blood"`) across Severe Long COVID (`n = 18`), Mild Long COVID (`n = 13`), and Nonsymptomatic SARS-CoV-2-recovered controls (`n = 17`), concluding that severe Long COVID exhibits epigenetic monocyte reprogramming. Re-analyzing the deposited peak-count matrix and GEO metadata identifies four key technical and statistical properties — including important counter-evidence against a pure batch explanation:

1. **Complete sequential sample-number separation (`43–63` vs `6–41`) — likely reflecting processing order and group-wise enrolment, not proof of distinct severe conditions:**
   - All `18` Severe samples carry strictly higher sequential integers (`43–63`, median `52.0`) than all `30` Mild (`6–39`, median `21.0`) and Nonsymptomatic (`7–41`, median `19.0`) samples (`AUC = 1.000`, Mann–Whitney `p = 9.51e-9` [normal approximation]; exact `p = 2.74e-13`), whereas Mild and Nonsymptomatic are interleaved (`MWU p = 0.645`). The two blocks (`30` samples in `1–42` and `18` in `43–63`) fit group-wise enrolment of `~20–21` per group.
   - **Sample numbers track technical similarity within every group, so they probably follow processing order:** adjacent-number samples are more alike than chance inside each group separately (squared-distance ratio `0.876` Severe [`p = 0.0005`], `0.829` Mild [`p = 0.0005`], `0.928` Nonsymptomatic [`p = 0.0025`]), and that similarity largely vanishes after adjusting for library depth, CpG-island read share, and enrichment slope (`0.960–0.967`, `p = 0.034–0.169`). Similarly, across `9` within-group correlations (`3` PCs × `3` groups), `3/9` reach `p < 0.05` versus `0.46` expected (`perm p = 0.0165`), although the single largest correlation (`rho = -0.714`, unadjusted `p = 0.0061`) has search-corrected `p = 0.0565` (about `0.065` at 5,000 permutations).
   - **However, this does not show that severe samples were processed under different conditions from the others:** average library depth does not differ between groups (`MWU p >= 0.207`), and Severe samples are no closer to late-numbered than early-numbered non-severe samples (`two-sided perm p = 0.311`).
   - In the companion single-cell series `GSE335593` (`6` Severe vs `5` Non-Severe), sample numbers also do not overlap (`exact MWU p = 0.0043`), and **the two groups do not overlap in body-mass index (`exact MWU p = 0.0043`, normal approx `0.0080`; days recovered exact `p = 0.0823`)**. In `GSE339049`, `0` clinical, demographic, batch, date, or QC covariates are deposited, and the matrix contains `141,471` autosomal peaks (`0` `chrX`, `0` `chrY`).
2. **A pure severe-batch explanation fits poorly — Mild sits halfway between Nonsymptomatic and Severe genome-wide:**
   - Across `85,096` high-signal autosomal peaks (`CPM >= 2` in `>= 50%` of samples), pairwise `limma-eBayes` yields `4,029` FDR peaks for `Severe vs Nonsymptomatic` (`3,811` library-size adjusted), `10` for `Severe vs Mild`, and `0` for `Mild vs Nonsymptomatic`.
   - **The 400-fold ratio (`4,029` vs `10`) is largely a threshold effect, not proof that Mild equals Nonsymptomatic:** removing sampling noise gives typical RMS log2 differences of **`0.138` (`Severe–NS`), `0.063` (`Severe–Mild`), and `0.053` (`Mild–NS`)**, placing **Mild about halfway between Nonsymptomatic and Severe (`position = 0.47 ± 0.18`)**. A pure severe-batch effect (which predicts `Mild = Nonsymptomatic`, position `0`) fits poorly (**one-sided `p = 0.0085`**; `0.0100` after quantile normalization, `0.0025` after adjusting for depth, CpG share, and enrichment slope; `~0.016` across permutation seeds), while `Mild = Severe` (position `1`) also fits poorly (`p = 0.0100`). A halved effect with `13` Mild samples naturally drops FDR hit counts from thousands to a handful (`0–1` in our draw, `~2–20` across shrinkage/noise models). **A batch effect on top of a real severity gradient remains possible**, and deposited counts alone cannot separate the two.
3. **Eight of the ten `Severe vs Mild` hits lie at small nuclear RNA genes (`U1`, `U2`, or `U5`):**
   - Although `6 / 10` `Severe vs Mild` hits sit in `chr1:143–150 Mb` (as do the top `3` `Severe vs Nonsymptomatic` peaks), **all `6 / 6` overlap `U1` small nuclear RNA gene sequences**, while `0 / 151` non-snRNA peaks in that segment hit. Across the genome, **`8 / 10` `Severe vs Mild` hits overlap `U1`, `U2`, or `U5` snRNA sequences** (among only `31 / 85,096` tested peaks overlapping `U1/U2/U4/U5`), so the ten hits are closer to **one finding than to ten** (post-hoc observation — treat as a lead).
   - No few carriers drive this pattern: dropping the `4` most extreme samples on each side leaves the `Severe − Mild` difference at `-0.69` (from `-0.84`). On their average, Severe separates completely from Non-Severe (`AUC = 1.0000`) while Mild equals Nonsymptomatic (`MWU p = 0.770`). **This on/off pattern is what a severe-block effect would look like, but it could also be biology; read length and sequencing run metadata would help decide.**
4. **Fixed-count peak filter (`>15` samples of one group) has little effect on the main comparison:**
   - Although `Mild` (`n = 13`) cannot satisfy the stated `>= 0.3 CPM in > 15 samples of a single group` filter alone (`137,553` Severe, `129,485` NS, `0` Mild), this is ordinary behavior for a fixed count with unequal group sizes: only `170 / 85,096` high-signal tested peaks (`142` Severe-only, `28` NS-only) entered through one group alone, and omitting Mild-only open peaks would under-count (not inflate) regions lower in Severe than Mild (all `10/10` hits are lower in Severe).

---

## What Is Verified vs. What Remains Open

- **Verified directly from public NCBI GEO & UCSC `hg38` files:**
  - Complete sequential sample-number split (`43–63` vs `6–41`, `AUC = 1.000`, `MWU p = 9.51e-9` normal approx / `2.74e-13` exact; Mild vs NS `p = 0.645`), fitting group-wise enrolment (`30` in `1–42`, `18` in `43–63`).
  - Adjacent-number technical similarity within every group (`distance ratios 0.876 / 0.829 / 0.928`, `p = 0.0005–0.0025`), largely explained by depth, CpG share, and enrichment slope (`0.960–0.967`), plus search-corrected `3 PC × 3 group` check (`strongest rho = -0.714`, search-corrected `p = 0.0565`; `3/9` `< 0.05` vs `0.46` expected, `p = 0.0165`).
  - Companion `GSE335593` (`6` vs `5`): non-overlapping sample IDs (`exact p = 0.0043`) and non-overlapping body-mass index (`exact p = 0.0043`; days recovered `p = 0.0823`).
  - Genome-wide intermediate position of Mild (`0.47 ± 0.18`, noise-corrected RMS `S–N = 0.138`, `S–M = 0.063`, `M–N = 0.053`), arguing against a pure severe-only batch (`one-sided p = 0.0085`; `0.0025–0.0100` normalized/adjusted).
  - `8 / 10` `Severe vs Mild` hits (and `3/3` top `Severe vs NS` peaks) overlap `U1/U2/U5` snRNA sequences (`31 / 85,096` tested peaks), with `6/6` chr1 hits at `U1` and `0/151` non-snRNA peaks in `chr1:143–150 Mb` hitting.
- **Remains open (not established by this audit):**
  - Whether Severe samples were processed or sequenced in the same batches/runs as Mild and Nonsymptomatic controls, or whether a batch component sits on top of a true severity gradient.
  - Whether the `U1/U2/U5` snRNA accessibility difference reflects read-length/sequencing-run handling or a biological feature of severe disease.
  - Clinical covariate matching (BMI, sex, age, recovery duration) in the `N = 48` ATAC-seq cohort, as well as the orthogonal LPS cytokine, plasma proteomics, and HHV-6 assays described in the GEO summary.

---

## Specific Questions for Authors / Reviewers

1. **Sequencing runs and within-run replication:** Were severe samples prepared and sequenced in the same runs as the others? If any run contained both, does the severe difference hold within it?
2. **Sequential numbering (`6–41` vs `43–63`) and fresh-blood processing:** Do the sample integers reflect fresh-blood collection/processing order, and do the reported monocyte chromatin differences persist after adjusting for collection date, processing batch, sequencing run, and per-sample QC metrics (FRiP, TSSE, fragment size)?
3. **Clinical covariate matching:** In the full `N = 48` ATAC-seq cohort, do Severe Long COVID donors differ from Mild and Nonsymptomatic controls in BMI, sex, age, or recovery duration (given the non-overlapping BMI in companion `GSE335593`, `exact p = 0.0043`), and do conclusions hold after covariate adjustment?
4. **Small nuclear RNA (`U1/U2/U5`) concentration (`8/10` `Severe vs Mild` hits):** Were all `48` libraries sequenced with identical read length and alignment/MAPQ settings, and what drives the sharp on/off accessibility drop specifically over `U1/U2/U5` snRNA loci (`AUC = 1.000`, `Mild = Nonsymptomatic`)?

---

## Exact Numbers & Reproduction

| Audit Check (`GSE339049`, `N = 48` + Companion `GSE335593`, `N = 11`) | Observed Result |
|---|---|
| `GSE339049` sequential sample numbers: `Severe` (`18`) vs `Mild+NS` (`30`) | `43–63` vs `6–41` (`AUC = 1.000`, MWU `p = 9.51e-9` normal approx, exact `2.74e-13`; Mild vs NS `p = 0.645`) |
| Companion `GSE335593` (`6` Severe vs `5` Non-Severe) | Non-overlapping IDs (`exact p = 0.0043`); **non-overlapping BMI (`exact p = 0.0043`)**; days recovered `exact p = 0.0823` |
| Deposited covariates, sex chromosomes & filter | `3` fields (`cell type, donor group, tissue`); `0` `chrX/Y`; `170 / 85,096` high-signal peaks entered via one group alone (minor effect) |
| Within-group adjacent-number technical similarity | Raw distance ratios `0.876 / 0.829 / 0.928` (`p = 0.0005–0.0025`) → `0.960–0.967` (`p = 0.034–0.169`) after depth+CpG+slope adj; early vs late NS to Severe `p = 0.311` |
| Search-corrected within-group PC correlations (`3 PCs × 3 groups`) | Strongest single `rho = -0.714` (`unadj p = 0.0061`, **search-corrected `p = 0.0565`**); `3/9` `< 0.05` vs `0.46` expected (`perm p = 0.0165`) |
| Pairwise `limma-eBayes` (`85,096` high-signal peaks) | `Severe vs NS`: `4,029` (`3,811` lib-adj); `Severe vs Mild`: `10`; `Mild vs NS`: `0` (`min q = 0.329`) |
| **Noise-corrected RMS & Mild intermediate position (`0=NS, 1=Severe`)** | **RMS `S–N = 0.138`, `S–M = 0.063`, `M–N = 0.053`; Mild position `0.47 ± 0.18`** (pure-batch `M=N` 1-sided `p = 0.0085`; `0.0025–0.0100` norm/adj; `M=S p = 0.0100`) |
| **Small nuclear RNA (`U1/U2/U4/U5`) overlap of `Severe vs Mild` hits** | **`8 / 10` hits overlap `U1/U2/U5` snRNA** (`31 / 85,096` tested peaks); `6/6` chr1 hits at `U1`, `0/151` non-snRNA segment peaks hit; `3/3` top `S–N` peaks at snRNA; mean-score `AUC = 1.000`, `M vs NS p = 0.770`, trimmed `S–M = -0.69` |

### Run

```bash
OMP_NUM_THREADS=1 python gse339049-lc-monocyte-atac/reproduce.py
# Optional: --cache-dir /path/to/cache --n-perm 2000
```

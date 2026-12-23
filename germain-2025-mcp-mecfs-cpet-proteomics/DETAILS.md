# Germain et al. (2025, *Mol Cell Proteomics*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below (except `*`-marked independent re-derivation figures) is recomputed live by `reproduce.py` directly from Elsevier Supplementary Data `mmc1.xlsx`, `mmc2.xlsx`, `mmc3.xlsx`, and `mmc6.xlsx` (`DOI 10.1016/j.mcpro.2025.101467`, `PMC12757482`), normalizing `SeqId` trailing-zero differences between sheets so all 7,288 probes match cleanly. Zero raw participant or sample IDs are printed. Some three-way cells are under five, so none are shown (two-way `Sex x Site` counts and per-arm paired counts are also omitted).

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12757482`) statement or disclosure | Independent verification (`mmc1`–`mmc3`, `mmc6`) | Assessment |
|---|---|---|---|
| Baseline (`D1PRE`) single-protein tests | *"In our current analysis, no proteins were significantly different at baseline after stringent statistical FDR correction (Figs. 2 and 3)."*; also states *"As with all observational proteomic studies, our results represent associations rather than causal mechanisms."* | `mmc2.xlsx` `TOTAL` `t1_CFSvsControl_q < 0.05`: `0 / 7,288` (`min q = 0.3339`); `FEMALE`: `0` (`0.3134`); `MALE`: `0` (`1.0000`) | Matches paper transparently |
| Post-exercise recovery (`D1POST -> D2PRE`) & sex divergence | Fig. 5 legend cites *"testing for interactions between disease status (controls and ME/CFS) and some of the timepoints"*; highlights `3,425` F-ME vs `21` F-HC and `2,544` M-HC vs `3` M-ME (text prints no interaction counts); cautions in four places on small male sample size | `mmc2.xlsx` `Dx x Time` columns: `0 / 7,288` across all 6 intervals in `TOTAL` (`t3-t2 min q = 0.9997`, perm asymmetry `p = 0.91*`) and `FEMALE` (`min q = 0.8222`, perm `p = 0.26–0.27*`, MDE `~0.6 SD*`), vs **`1,911`** in `MALE`; Female ME/CFS and Male HC recovery vectors correlate `r = +0.9246` (`2,034 / 2,035` same sign); `+ Site` raises Male to `2,937`, blood-cell adjustment is unstable (`3,272` 3-way hits with both scores vs `0` with platelet alone*), and `+ dPC1 + dPC2` drops Male & 3-way to `0` (`min q = 0.162, 0.353`) — yet random-probe scores (`83%` of 300*) and injected `PC1` effects (`1,477 -> 73*`) also vanish under `dPC1` | Women/whole-cohort contrast unsupported by direct test; men's `1,911` hits lie on one shared axis whose cause (technical vs biological) is not established by the deposit |
| Figure 4 KEGG GSEA (`mmc3.xlsx`) | Discloses selecting the single SOMAmer per protein with largest `|log2FC|`; ranks on unadjusted median `log2FC` (`"47 pathways"` is from `mmc3`, not article text) | Across all `47` significant pathways (`padj < 0.05`, `|NES| > 1.5`), `NES` correlates `r = +0.9794` (`p = 6.63e-33`) with leading-edge `PC1` loadings (mainly separating 5 positive vs 42 negative scores; `r = 0.22*` within negatives); `781` multi-probe UniProt IDs reduced by max `|log2FC|`; `D2PRE` unadjusted `PC1` gap (`+8.87`, `p = 0.0585`) attenuates 38% to `+5.51` (`p = 0.223`) after `Site + Sex` | Pathway scores follow the dominant axis; not independent evidence for separate pathways |
| t-SNE intra-subject stability (`mmc6.xlsx`) | Discloses Los Angeles site effect (`OR = 3.14` at `ΔDay1`, `3.67` at Recovery); one Results sentence briefly states `OR > 1` indicates `_HS` contrary to Methods (`1 = _LS`) and the next paragraph | `Phenotype` is null across all 3 intervals (`p = 0.331, 0.387, 0.107`); `LA vs Ithaca` `OR = 3.14` (`p = 0.024`) at `ΔDay1` and `3.67` (`p = 0.015`) at Recovery; `NYC vs LA` Recovery `OR = 0.31` (`p = 0.047`) | Associated with the Los Angeles site; minor text sign contradiction |
| Five headline `D2PRE` proteins & validation cohort | Methods states *"with fixed effects of disease status, age, BMI, site and sex, and a random effect of subject"*; equal `50/50` sex weighting (`emmeans`) is our reading of `mmc2`; notes cohort could not be split for validation | `0 / 5` pass `Dx x Time` (`q = 0.58–1.00`); `4 / 5` fall above `q = 0.05` under cohort-weighted OLS because the gap is larger in men*; `AHSG (3581-53)` already elevated at `D1PRE` (`p = 7.05e-4`) while sibling `PASS` probe `10966-1` is null (`p = 0.707`); `MYBPC1` strengthens with `PC1 + PC2` (`emmeans q = 0.00052`, cohort-wt `q = 0.060`) | Depend on equal sex weighting (a modeling choice) and baseline differences; `MYBPC1` stays a candidate |

## 2. Authors' `mmc2.xlsx` Hit Counts Across All Six `Dx x Time` Transitions (`7,288` SOMAmers)

| Sheet | `D1PRE` `q<0.05` | `D2PRE` `q<0.05` | Within-HC `t2->t3` | Within-ME `t2->t3` | `Dx x Time` (`t3-t2`) `q<0.05` (`min q`) | Other 5 `Dx x Time` transitions (`q<0.05`, `min q` range) |
|---|---:|---:|---:|---:|---:|---|
| `TOTAL` (`79` ME, `53` HC) | `0` | `5` | `988` | `351` | **`0`** (`0.9997`) | **`0`** (`0.2642–0.9999`) |
| `FEMALE` (`60` ME, `36` HC) | `0` | `0` | `21` | `3,425` | **`0`** (`0.8222`) | **`0`** (`0.1633–0.9999`) |
| `MALE` (`19` ME, `17` HC) | `0` | `0` | `2,544` | `3` | `1,911` (`0.0281`) | **`0`** (`0.1559–0.9930`) |

- **Recovery-vector correlations (`D2PRE - D1POST` across all `7,288` matched probes in `mmc2.xlsx`):** Female ME/CFS vs Male HC Pearson `r = +0.9246`, Spearman `rho = +0.9005`; among `2,035` overlapping significant probes, `2,034 / 2,035` (`99.95%`) move in the same direction. Female ME/CFS vs Female HC Pearson `r = +0.7829`, Spearman `rho = +0.8203`.
- **Within-sex person-level permutation checks*:** Re-dealing diagnosis labels among people within sex (keeping each person's repeated draws together) produces within-group count splits as uneven as `21` vs `3,425` commonly (`p = 0.26` and `0.27*` across two independent derivations; `p = 0.91*` for `988` vs `351` overall). Re-dealt labels give about `155` raw `p < 0.05` in `TOTAL` `Dx x Time` (`95%` range `29` to `2,634*`), so the observed `48` raw `p < 0.05` (`lambda = 0.505`) is not unusual and should not be interpreted as deflation.

## 3. Cohort Distribution, Global Variance (`PC1`/`PC2`), and Site Structure (`mmc1.xlsx`, `500 x 7,288`)

- **Aggregate cohort counts (all printed cells `>= 9`):** `132` participants total (`79` ME/CFS: `60` female, `19` male; `53` sedentary HC: `36` female, `17` male). By site: Ithaca (`Site 1`) `31` ME/CFS, `32` HC; Los Angeles (`Site 2`) `27` ME/CFS, `9` HC; NYC (`Site 3`) `21` ME/CFS, `12` HC (`Site x Diagnosis` chi-square `= 6.605, p = 0.0368`).
- **`PC1` (`39.96%` of centered variance; `4,065 / 7,288` probes with `|r| > 0.50`):** Tracks 20%-dilution mean (`n = 6,001`, `r = -0.9166`), 0.5%-dilution mean (`n = 1,100`, `r = +0.6717`), overall sample mean (`r = -0.7602`), and red-cell/hemolysis score (`r = +0.5008`). Person-level mean `PC1` varies across sites (`N = 132`, Type II ANOVA `Site p = 1.08e-6`, `~1e-6*`; sample-level `Site R² = 11.2%`, `10%*` in independent check; sample-level `Site p = 1.46e-12`: Ithaca `-9.90`, LA `+7.53`, NYC `+10.10`), as do sample-level red-cell (`Site p = 2.44e-13`) and 4-gene platelet (`Site p = 0.0069`) scores. Within-subject longitudinal `PC1` SD across draws varies by site (Kruskal–Wallis `H = 12.65, p = 0.00179`: LA median `27.33` = `2.61x` Ithaca `10.46`; NYC `13.00`).
- **`PC2` (`12.97%` of variance; `PC1 + PC2 = 52.93%`):** Correlates `r = +0.8852` with the 4-gene platelet score (`PF4`, `PPBP`, `THBS1`, `PDGFB`) and `r = +0.9154` across all 17 matched platelet probes. (Platelets, red cells, hemolysis, batches, and sample handling are not mentioned in the article text.)
- **Paired `D2PRE - D1POST` drift (`N = 120` paired participants overall, covering nearly all of each arm):** Female ME/CFS: `dPC1 = -13.76` (`p = 0.0026`); Male HC: `dPC1 = -20.55` (`p = 0.0233`), `dPC2 = -13.00` (`p = 0.0305`), `dPlt4 = -0.728` (`p = 0.0140`); Female HC: `dPC1 = -7.52` (`p = 0.2057`); Male ME/CFS: `dPC1 = +10.73` (`p = 0.2230`).

## 4. Paired Recovery (`D2PRE - D1POST`, `N = 120` Overall) Across All `7,288` SOMAmers (`BH q < 0.05`)

| Adjustment | `F_CFS` | `F_HC` | `M_HC` | `M_CFS` | `TOT_CFS` | `TOT_HC` | `Dx x Time` TOTAL | `Dx x Time` FEMALE | `Dx x Time` MALE | `Dx x Time x Sex` 3-way (`min q`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Unadjusted | `3,537` | `5` | `1,838` | `1` | `184` | `101` | `0` | `0` | `1,400` | `2,890` (`0.013`) |
| `+ Site` | `3,495` | `6` | `2,528` | `1` | `167` | `165` | `0` | `0` | `2,937` | `3,058` (`0.011`) |
| `+ dPlt4 + dRBC` | `3,482` | `15` | **`0`** | `1` | `212` | `72` | `0` | `0` | **`0`** | `3,272` (`0.020`) |
| `+ dPC1` | `184` | `13` | **`0`** | `1` | `354` | `57` | `0` | `0` | **`0`** | **`0`** (`0.082`) |
| **`+ dPC1 + dPC2`** | `285` | `70` | **`0`** | `4` | **`551`** | **`185`** | **`0`** | **`0`** | **`0`** (`0.162`) | **`0`** (`0.353`) |
| `+ dPC1 + dPC2 + Site` | `276` | `64` | **`0`** | `4` | `573` | `175` | `0` | `0` | `0` | **`0`** (`0.498`) |

- **Why the cause of the men's shared axis stays open (independent sensitivity checks*):**
  - *Site:* `+ Site` increases Male `Dx x Time` (`1,400 -> 2,937`), and `dPC1` does not clearly differ by site (`p = 0.30`; men `0.28*`).
  - *Blood cells:* `+ dPlt4 + dRBC` retains `3,272` 3-way hits (`2,702` in the earlier subset) yet platelet score alone drops 3-way hits to `0*`; men's groups do not clearly differ in `dPlt` (`p = 0.08*`) or `dRBC` (`p = 0.62*`); with `dRBC` alone the typical effect shrinks by only `6%*` while hits cross from `1,400` to `0` (`min q = 0.051*`).
  - *PCA cannot separate confounding from a real biological shift along `PC1`:* scores built from random probes drop the men's count to `0` in `83%` of `300` draws*, and injecting a real effect of the observed size along `PC1` into shuffled male labels drops from median `1,477` hits to `73` across `40` runs*. Under `+ dPC1 + dPC2`, `F_CFS` falls `3,537 -> 285` while `551` ME/CFS (`min q = 1.22e-17`) and `185` HC (`min q = 1.85e-15`) shared recovery hits remain (with no exercise-free control day).
  - *Sample scaling:* men's groups differ in mean intensity at one of SomaScan's three dilutions (`p = 0.011*`) — compatible with scaling, not proven.

## 5. Five Headline `D2PRE` Proteins (+ Sibling `AHSG` Probe) & Baseline Muscle/Unloading Context

| SeqId | Gene (`Dilution`, `ColCheck`) | `mmc2` `D1PRE p` | `mmc2` `D2PRE q` | `mmc2` `t3-t1 q` | Equal-sex `emmeans q` | Cohort-wt OLS `q` | Equal-sex `+ PC1+PC2 q` | Cohort-wt `+ PC1+PC2 q` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `3581-53` | `AHSG` (`0.005%`, `PASS`) | `7.05e-4` | `0.0243` | `0.9989` | `0.0064` | **`0.0129`** | `0.0272` | **`0.0380`** |
| `10966-1` | `AHSG` sibling (`0.5%`, `PASS`) | `0.910` | `0.9436` | `0.9544` | `0.8043` | `0.9892` | `0.9767` | `0.9434` |
| `7648-9` | `MYBPC1` (`20%`, `PASS`) | `0.0142` | `0.0047` | `0.5819` | `0.0064` | `0.2215` | **`0.00052`** | `0.0603` |
| `23660-112` | `KLHL41` (`20%`, `PASS`) | `0.153` | `0.0047` | `0.8382` | `0.0630` | `0.6500` | `0.0890` | `0.4345` |
| `18376-19` | `MYL3` (`20%`, `PASS`) | `0.00271` | `0.0242` | `0.9544` | `0.0201` | `0.4953` | `0.0803` | `0.2815` |
| `5688-65` | `CBLN4` (`0.5%`, `PASS`) | `2.30e-4` | `0.0373` | `0.9544` | `0.0170` | `0.2215` | `0.0329` | `0.1452` |

- **Baseline (`D1PRE`) cross-sectional muscle/unloading markers (cohort-weighted OLS):** `ANTXR2` `-0.495 SD` (`p = 0.0035`), `COMP` `-0.512 SD` (`p = 0.0036`), `MYOC` `-0.457 SD` (`p = 0.0088`), `NOTCH3` `-0.476 SD` (`p = 0.0097`), `MYL3` `-0.340 SD` (`p = 0.0480`), `MYBPC1` `-0.263 SD` (`p = 0.138`), `KLHL41` `-0.023 SD` (`p = 0.900`).
- **Figure 4 GSEA (`mmc3.xlsx`) timepoint `PC1` tracking:** Unadjusted median `log2FC` correlates with `PC1` at `r = +0.531` (`D1PRE`), `+0.589` (`D1POST`), `+0.670` (`D2PRE`), and `+0.600` (`D2POST`), while unadjusted `PC1` group differences shrink after `Site + Sex` adjustment (`D1PRE +6.12 -> +2.13`, `D1POST +6.42 -> +1.16`, `D2PRE +8.87 -> +5.51`, `D2POST +5.99 -> +3.03`).
- **Exact two-sample noncentral-t `MDE80` (`80%` power, two-sided `alpha = 0.05` / Bonferroni-7,288):** Full cohort (`79 vs 53`) `0.50 SD` / `0.99 SD`; Female (`60 vs 36`) `0.60 SD` (`~0.6 SD*` of recovery change) / `1.19 SD`; Male (`19 vs 17`) `0.96 SD` / `2.09 SD`.

*Figure from a separate independent re-derivation on the same public deposit; not printed by `reproduce.py`.

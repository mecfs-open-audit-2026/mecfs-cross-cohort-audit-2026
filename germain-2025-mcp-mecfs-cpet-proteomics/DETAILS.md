# Germain et al. (2025, *Mol Cell Proteomics*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from Elsevier Supplementary Data `mmc1.xlsx`, `mmc2.xlsx`, `mmc3.xlsx`, and `mmc6.xlsx` (`DOI 10.1016/j.mcpro.2025.101467`, `PMC12757482`). Zero raw participant or sample IDs are printed; three-way `Phenotype x Sex x Site` and two-way `Sex x Site` cross-tabulations are omitted because one `Phenotype x Sex x Site` cell holds fewer than five participants.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12757482`) statement or disclosure | Independent verification (`mmc1`–`mmc3`, `mmc6`) | Assessment |
|---|---|---|---|
| Baseline (`D1PRE`) single-protein tests | *"In our current analysis, no proteins were significantly different at baseline after stringent statistical FDR correction (Figs. 2 and 3)."* | `mmc2.xlsx` `TOTAL` `t1_CFSvsControl_q < 0.05`: `0 / 7,288` (`min q = 0.3339`); `FEMALE`: `0` (`0.3134`); `MALE`: `0` (`1.0000`) | Matches paper transparently |
| Post-exercise recovery (`D1POST -> D2PRE`) & sex divergence | Fig. 5 highlights `3,425` F-ME vs `21` F-HC and `2,544` M-HC vs `3` M-ME; cautions twice on small male sample size | Authors' own `mmc2.xlsx` `Dx x Time` columns: `0 / 7,288` across all 6 intervals in `TOTAL` (`t3-t2 min q = 0.9997`, `lambda = 0.505`) and `FEMALE` (`min q = 0.8222`); Female ME/CFS and Male HC recovery vectors correlate `r = +0.9257` (`1,848 / 1,849` same sign); adjusting paired recovery (`N = 120`) for `dPC1 + dPC2` drops M-HC (`1,838 -> 0`), Male `Dx x Time` (`1,400 -> 0`), and 3-way `Dx x Time x Sex` (`2,890 -> 0`, `min q = 0.353`) | Confounded by global dilution, blood-cell/platelet, and site variation |
| Figure 4 KEGG GSEA (`mmc3.xlsx`) | Discloses selecting the single SOMAmer per protein with largest `|log2FC|`; ranks on unadjusted median `log2FC` | Across all `47` significant pathways (`padj < 0.05`, `|NES| > 1.5`), `NES` correlates `r = +0.9787` (`p = 1.45e-32`) with leading-edge `PC1` loadings; `781` multi-probe UniProt IDs reduced by max `|log2FC|`; `D2PRE` unadjusted `PC1` gap (`+8.87`, `p = 0.0585`) attenuates 38% to `+5.51` (`p = 0.223`) after `Site + Sex` | Pathway scores track unadjusted `PC1` drift |
| t-SNE intra-subject stability (`mmc6.xlsx`) | Discloses Los Angeles site effect (`OR = 3.14` at `ΔDay1`, `3.67` at Recovery); one Results sentence briefly states `OR > 1` indicates `_HS` contrary to Methods (`1 = _LS`) and the next paragraph | `Phenotype` is null across all 3 intervals (`p = 0.331, 0.387, 0.107`); `LA vs Ithaca` `OR = 3.14` (`p = 0.024`) at `ΔDay1` and `3.67` (`p = 0.015`) at Recovery; `NYC vs LA` Recovery `OR = 0.31` (`p = 0.047`) | Site-driven instability confirmed; minor text sign contradiction |
| Five headline `D2PRE` proteins & validation cohort | Notes cohort was not large enough to split into discovery and validation subsets | `0 / 5` pass `Dx x Time` (`q = 0.58–1.00`); `4 / 5` fall above `q = 0.05` under cohort-weighted OLS; sole survivor `AHSG (3581-53)` already elevated at `D1PRE` (`p = 7.05e-4`) while sibling `PASS` probe `10966-1` is null (`p = 0.707`); `MYBPC1` strengthens with `PC1 + PC2` (`emmeans q = 0.00052`, cohort-wt `q = 0.060`) | Equal-sex weighting drives 4 of 5; `MYBPC1` stays a modest candidate |

## 2. Authors' `mmc2.xlsx` Hit Counts Across All Six `Dx x Time` Transitions (`7,288` SOMAmers)

| Sheet | `D1PRE` `q<0.05` | `D2PRE` `q<0.05` | Within-HC `t2->t3` | Within-ME `t2->t3` | `Dx x Time` (`t3-t2`) `q<0.05` (`min q`) | Other 5 `Dx x Time` transitions (`q<0.05`, `min q` range) |
|---|---:|---:|---:|---:|---:|---|
| `TOTAL` (`79` ME, `53` HC) | `0` | `5` | `988` | `351` | **`0`** (`0.9997`) | **`0`** (`0.2642–0.9999`) |
| `FEMALE` (`60` ME, `36` HC) | `0` | `0` | `21` | `3,425` | **`0`** (`0.8222`) | **`0`** (`0.1633–0.9999`) |
| `MALE` (`19` ME, `17` HC) | `0` | `0` | `2,544` | `3` | `1,911` (`0.0281`) | **`0`** (`0.1559–0.9930`) |

- **Recovery-vector correlations (`D2PRE - D1POST` from `mmc2.xlsx`):** Female ME/CFS vs Male HC Pearson `r = +0.9257`, Spearman `rho = +0.9001`; among `1,849` overlapping significant probes, `1,848 / 1,849` (`99.95%`) move in the same direction. Female ME/CFS vs Female HC Pearson `r = +0.7884`, Spearman `rho = +0.8220`.

## 3. Cohort Distribution, Global Variance (`PC1`/`PC2`), and Site Structure (`mmc1.xlsx`, `500 x 7,288`)

- **Aggregate cohort counts (all printed cells `>= 9`):** `132` participants total (`79` ME/CFS: `60` female, `19` male; `53` sedentary HC: `36` female, `17` male). By site: Ithaca (`Site 1`) `31` ME/CFS, `32` HC; Los Angeles (`Site 2`) `27` ME/CFS, `9` HC; NYC (`Site 3`) `21` ME/CFS, `12` HC (`Site x Diagnosis` chi-square `= 6.605, p = 0.0368`).
- **`PC1` (`39.96%` of centered variance; `4,065 / 7,288` probes with `|r| > 0.50`):** Tracks 20%-dilution mean (`n = 5,476`, `r = -0.9155`), 0.5%-dilution mean (`n = 994`, `r = +0.6683`), overall sample mean (`r = -0.7602`), and 11-gene red-cell/hemolysis score (`r = +0.4682`). Varies strongly across sites (`Type II ANOVA Site p = 1.46e-12`: Ithaca `-9.90`, LA `+7.53`, NYC `+10.10`), as do red-cell score (`Site p = 1.04e-12`) and 4-gene platelet score (`Site p = 0.0069`). Within-subject longitudinal `PC1` SD across draws varies by site (Kruskal–Wallis `H = 12.65, p = 0.00179`: LA median `27.33` = `2.61x` Ithaca `10.46`; NYC `13.00`).
- **`PC2` (`12.97%` of variance; `PC1 + PC2 = 52.93%`):** Correlates `r = +0.8852` with the 4-gene platelet score (`PF4`, `PPBP`, `THBS1`, `PDGFB`) and `r = +0.9066` across all 16 platelet probes.
- **Paired `D2PRE - D1POST` drift (`N = 120` paired participants):** Female ME/CFS (`n = 54`): `dPC1 = -13.76` (`p = 0.0026`); Male HC (`n = 15`): `dPC1 = -20.55` (`p = 0.0233`), `dPC2 = -13.00` (`p = 0.0305`), `dPlt4 = -0.728` (`p = 0.0140`); Female HC (`n = 34`): `dPC1 = -7.52` (`p = 0.2057`); Male ME/CFS (`n = 17`): `dPC1 = +10.73` (`p = 0.2230`).

## 4. Paired Recovery (`D2PRE - D1POST`, `N = 120`) Across All `7,288` SOMAmers (`BH q < 0.05`)

| Adjustment | `F_CFS` (`54`) | `F_HC` (`34`) | `M_HC` (`15`) | `M_CFS` (`17`) | `TOT_CFS` | `TOT_HC` | `Dx x Time` TOTAL | `Dx x Time` FEMALE | `Dx x Time` MALE | `Dx x Time x Sex` 3-way (`min q`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Unadjusted | `3,537` | `5` | `1,838` | `1` | `184` | `101` | `0` | `0` | `1,400` | `2,890` (`0.013`) |
| `+ Site` | `3,495` | `6` | `2,528` | `1` | `167` | `165` | `0` | `0` | `2,937` | `3,058` (`0.011`) |
| `+ dPlt4 + dRBC` | `3,885` | `16` | **`0`** | `1` | `214` | `68` | `0` | `0` | **`0`** | `2,702` (`0.030`) |
| `+ dPC1` | `184` | `13` | **`0`** | `1` | `354` | `57` | `0` | `0` | **`0`** | **`0`** (`0.082`) |
| **`+ dPC1 + dPC2`** | `285` | `70` | **`0`** | `4` | **`551`** | **`185`** | **`0`** | **`0`** | **`0`** (`0.162`) | **`0`** (`0.353`) |
| `+ dPC1 + dPC2 + Site` | `276` | `64` | **`0`** | `4` | `573` | `175` | `0` | `0` | `0` | **`0`** (`0.498`) |

Under `+ dPC1 + dPC2`, shared physiological recovery reaches `min q = 1.22e-17` in ME/CFS (`551` hits) and `min q = 1.85e-15` in controls (`185` hits), while `M_HC` (`min q = 0.167`), `MALE Dx x Time` (`min q = 0.162`), and 3-way `Dx x Time x Sex` (`min q = 0.353`) all drop to `0 / 7,288`.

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
- **Exact two-sample noncentral-t `MDE80` (`80%` power, two-sided `alpha = 0.05` / Bonferroni-7,288):** Full cohort (`79 vs 53`) `0.50 SD` / `0.99 SD`; Female (`60 vs 36`) `0.60 SD` / `1.19 SD`; Male (`19 vs 17`) `0.96 SD` / `2.09 SD`; Paired male recovery (`17 vs 15`) `1.03 SD` / `2.27 SD`.

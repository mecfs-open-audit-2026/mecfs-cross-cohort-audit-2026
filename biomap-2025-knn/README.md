# Xiong et al. (2025) — BioMapAI `k=6` Imputation, Prediction-Skill Audit & Cornell Label-Shift Check

- **Publication:** Xiong et al., *Nature Medicine* (2025), DOI [`10.1038/s41591-025-03788-3`](https://doi.org/10.1038/s41591-025-03788-3), [`PMC12416096`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12416096/)
- **Upstream Public Files (Auto-Downloaded Live, `~9–13 s` cold):**
  - [`ohlab/BioMapAI`](https://github.com/ohlab/BioMapAI/tree/dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b) commit `dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b`:
    - `codes/AI/input/score.csv`, `codes/AI/input/metadata.csv`, `codes/AI/output/cross_validation/score_pred.csv`
    - `codes/AI/input/feature_meta/metabolome_feature_meta.csv`
    - `data/indenpendent_cohorts/jci.insight.2022.xlsx`
  - JCI Insight 2023 corrected Germain et al. supplement (DOI [`10.1172/jci.insight.157621`](https://doi.org/10.1172/jci.insight.157621)): `jci.insight.157621.sdd1.xlsx`

---

## Plain-English Summary

BioMapAI (*Nature Medicine*, 2025) trained multi-omics machine-learning models to predict **12 distinct ME/CFS symptom scores** across longitudinal visits and reported external validation on a Cornell metabolomics cohort. Checking the authors' own public GitHub files directly reveals three concrete data-pipeline issues: (1) most follow-up standing-test (`213/257`) and cognitive-test (`167/257`) outcomes in the training table match an **exact unweighted average of the 6 nearest participants' RAND-36 questionnaires** to 16 decimal places, even though the open-access text only mentions imputing external features; (2) across all 6 models, the 12 predicted symptom scores behave like **one single case-vs-control score** (`median |r| = 0.93` among patients, vs `0.20` for real clinical scores) and fail to beat simply guessing the group average on `0/12` scores; and (3) the archived external Cornell spreadsheet used for metabolomics validation carries **`591` row-shifted compound labels** compared to JCI Insight's 2023 corrected file, altering **`306/573` (`53.4%`)** of the model's measured metabolite inputs. Together, these findings mean the released tables do not yet demonstrate symptom-specific longitudinal prediction or clean external metabolomics replication, while leaving open what a re-run on non-imputed clinical visits, participant-grouped cross-validation folds, and the corrected Cornell file would show.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Unweighted `k=6` RAND-36 nearest-neighbor averaging reproduces `213/257` follow-up standing scores and `167/257` joint cognitive + standing scores to `2.220e-16` (`k=5` and `k=7`: `0/257`); every off-grid follow-up standing score (`232/232`) equals an unweighted mean of `6` observed entry levels (`0/232` after a `+1e-8` shift).
  - In `score_pred.csv`, all `6/6` models yield `0/12` scores beating group-mean MSE, negative within-patient prediction skill on `12/12` scores (`median -0.53` to `-1.12`), strong cross-score collinearity (`|r| = 0.93–0.95`), and lower single-visit than multi-visit entry diagnosis AUC (`immune` `0.61` vs `0.90`).
  - Comparing BioMapAI's archived Cornell workbook against JCI Insight's 2023 corrected workbook across the exact same `404` donor–visits confirms `591` shifted compound labels on the processed sheet (`1,156/1,156` identical on `Original Dataset`), changing `306/573` measured model features.
- **Remains open (not established by this check):**
  - This audit does **not** establish intent, identify which preprocessing script or analyst introduced the `k=6` values, or discard the underlying biological cohorts.
  - An unmatched row in Section 1 is not proof of direct observation; the open-access supplement was not audited for imputation mentions beyond the main text; and the 1-visit vs multi-visit entry AUC gap could partly reflect clinical differences between single-visit and returning participants alongside ungrouped visit-level cross-validation folds.

## Specific Questions for Authors / Reviewers

1. **Follow-up clinical outcome imputation:** Were missing follow-up NASA Lean Test (standing) and DANA (cognitive) outcomes in `codes/AI/input/score.csv` imputed via `k=6` nearest-neighbor averaging on RAND-36 scores, and if so, what are the model metrics when evaluated strictly on directly measured visits?
2. **Participant-grouped cross-validation & within-patient skill:** Were cross-validation folds split by visit rather than by participant ID, and when re-evaluated with strict participant-level splits, do any of the 12 predicted symptom scores beat the diagnostic group mean or separate distinct symptom domains within ME/CFS patients?
3. **External Cornell metabolomics re-evaluation:** How do the external metabolomics validation performance and top metabolite importances change when `data/indenpendent_cohorts/jci.insight.2022.xlsx` is replaced by JCI Insight's 2023 corrected supplement (`jci.insight.157621.sdd1.xlsx`)?

---

## Exact Numbers & Reproduction

### 1. Exact `k=6` RAND-36 Nearest-Neighbor Recovery in Released Follow-Up Scores

Applying a single unweighted `k=6` Euclidean nearest-neighbor average across the eight RAND-36 scores (dividing the two role-limitation scales by `4` and `3`, matching the repository's plotting notebook) over the `270` rows whose standing score lies on the empirical entry lattice (`j = 2520s / (103 - 63s)` within `1e-8` of an integer; `53` unique levels; `245/249` entry, `25/162` visit 2, `0/95` visits 3–4) recovers the released follow-up clinical scores to floating-point precision (maximum absolute error `2.220e-16` across all matched cells; `tol = 1e-12`). Note that the paper's open-access text mentions imputation only for features of external datasets, never for clinical outcome scores (supplement not audited here):

| Subset | Visits | Standing exact | Cognitive exact | Both exact |
|---|---:|---:|---:|---:|
| Entry (visit 1) | 249 | 3 | 3 | 3 |
| Visit 2 | 162 | 127 | 92 | 92 |
| Visits 3–4 (also verified with all v3–4 outcomes masked jointly) | 95 | 86 | 75 | 75 |
| All follow-ups | 257 | **213** | **167** | **167** |
| All follow-ups (no distance ties) | 256 | 212 | 166 | 166 |
| ME/CFS follow-ups | 189 | **154** | **147** | **147** |
| Control follow-ups | 68 | 59 | 20 | 20 |
| All follow-ups, excluding same person from pool | 257 | 155 | 107 | 107 |
| All follow-ups, entry rows only as pool | 257 | 90 | 84 | 84 |
| All follow-ups, `k=5` or `k=7` | 257 | 0 | 0 | 0 |

- `score_pred.csv` targets agree with `score.csv` (`max abs diff = 0.000e+00`), overlapping **200/242** follow-up rows with `immune|NLT.Orthostatic Intolerance` predictions (`202/481` overall) and **165/253** follow-up rows with `quest|DANA.Cognitive Efficiency` predictions (`167/495` overall).
- Deliberately mispairing predictions within follow-up visit and diagnosis yields `42` standing and `4` joint matches across `20,554` pairs.
- Every off-grid follow-up standing score (**232/232**) lies within `2.220e-16` of an equally weighted mean of `6` of the `53` observed lattice levels (`0/232` after shifting targets by `+1e-8`). Off-grid entry rows are `4/4` within `7.401e-17` of a mean of `6`.

### 2. Released Cross-Validated Predictions (`score_pred.csv`): Single Common Output & Negative Within-Patient Skill

Auditing all `6` models × `12` clinical scores directly inside `codes/AI/output/cross_validation/score_pred.csv` shows that the twelve predicted symptom scores behave predominantly as **one common diagnosis-driven output** rather than twelve symptom-specific reconstructions:

| BioMapAI Model (`score_pred.csv`) | Rows (`Patients`) | Patient Pairwise `\|r\|` Pred (`PC1`) vs True | Median `r` All / Patients | Scores Beating Group-Mean MSE | Patient Skill `< 0` (`Median`) | Entry-Row Diagnosis AUC: 1-Visit vs Multi-Visit |
|---|---:|---:|---:|---:|---:|---:|
| **`omics` (Combined)** | `376` (`240`) | **`0.93`** (`86.6%`) vs `0.20` | `0.55` / **`0.13`** | **`0 / 12`** | **`12 / 12`** (`-0.53`) | `0.85` vs `0.94` |
| **`immune`** | `481` (`323`) | **`0.93`** (`84.9%`) vs `0.19` | `0.45` / **`0.05`** | **`0 / 12`** | **`12 / 12`** (`-0.62`) | **`0.61` vs `0.90`** |
| **`metabolome`** | `407` (`265`) | **`0.94`** (`88.3%`) vs `0.20` | `0.40` / **`0.15`** | **`0 / 12`** | **`12 / 12`** (`-0.90`) | **`0.70` vs `0.85`** |
| **`specie`** | `474` (`316`) | **`0.94`** (`87.2%`) vs `0.19` | `0.39` / **`0.02`** | **`0 / 12`** | **`12 / 12`** (`-0.83`) | `0.76` vs `0.80` |
| **`kegg`** | `474` (`316`) | **`0.95`** (`86.6%`) vs `0.19` | `0.34` / **`0.03`** | **`0 / 12`** | **`12 / 12`** (`-0.90`) | `0.71` vs `0.78` |
| **`quest`** | `495` (`336`) | **`0.95`** (`89.5%`) vs `0.20` | `0.27` / **`0.06`** | **`0 / 12`** | **`12 / 12`** (`-1.12`) | **`0.60` vs `0.76`** |

- Across **every model (`6/6`)**, **`0 / 12`** predicted scores achieve lower MSE than simply predicting each row's diagnostic group mean, and within-patient prediction skill (`1 - MSE / Var_patients`) is **negative on all `12 / 12` scores** (`median -0.53` to `-1.12`).
- Separating patients from controls at entry is notably weaker for participants observed at a single visit than for multi-visit participants (`immune` `0.61` vs `0.90`, `metabolome` `0.70` vs `0.85`, `quest` `0.60` vs `0.76`), consistent with visit-level cross-validation folds allowing a participant's other visits into training.

### 3. `591` Shifted Compound Labels in BioMapAI's Archived External Cornell Workbook

Comparing BioMapAI's archived external validation sheet (`ohlab/BioMapAI@dd6ac30`: `data/indenpendent_cohorts/jci.insight.2022.xlsx`) directly against JCI Insight's 2023 corrected Germain et al. supplement (`jci.insight.157621.sdd1.xlsx`) across the exact same **`404` donor–visits** shows:
- **Original unscaled worksheet (`Original Dataset`):** **`1,156 / 1,156`** compound profiles agree identically in label and values across both files.
- **Processed worksheet (`ScaledImpDataZeroDrug&Tobacco`, read by BioMapAI's validation code):** Only **`564`** rows match in both label and values, **`591`** profiles carry **shifted compound labels** (including `1` orphaned bottom row with blank `COMP ID`), and **`2`** archived profiles have no exact current match (`1,157` archived vs `1,156` corrected rows).
- **Direct impact on BioMapAI's metabolome model inputs:** Out of `730` accepted `COMP_ID` features (`573` measured in Cornell), **`306 / 573` (`53.4%`)** measured input features change when switching to JCI Insight's corrected workbook.

### Run

```bash
python biomap-2025-knn/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache   (default: system temp directory)
#   --skip-arithmetic            (skip the k=1..7 53-level sum enumeration)
#   --skip-cornell-labels        (skip the two 10 MB Cornell workbook downloads)
```

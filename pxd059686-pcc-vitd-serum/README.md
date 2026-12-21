# Xie et al. (2025, `PXD059686` / `IPX0010784000`) — Post-COVID-19 Condition Serum Proteomics Across Vitamin D Strata: Multiple-Testing & Floor-Imputation Audit

- **Publication:** Xie X et al., *Journal of Proteome Research* (2025): *Proteomics Reveals That Vitamin D Deficiency Leads to Immunoglobulin Abnormalities and Immune Dysregulation in Patients with Post-COVID-19 Condition.* PMID: `39979118` | DOI: [`10.1021/acs.jproteome.4c01120`](https://doi.org/10.1021/acs.jproteome.4c01120) *(Note: full manuscript text is paywalled behind ACS; this audit verifies the public PubMed abstract and directly audits the authors' open ProteomeXchange/iProX quantification tables without asserting unverified text from the paywalled Methods section).*
- **Public Data Audited:** iProX `IPX0010784000` (`sub004`: `N = 50` PCC serum samples × `336` proteins across 3 Vitamin D strata; `sub007`: `N = 74` unannotated runs × `248` proteins), live-fetched directly from `download.iprox.org`.
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (live-verified end-to-end in `~24 s`, `0 B` stderr, zero raw sample IDs printed).

---

## Plain-English Summary

Xie et al. (2025) performed label-free LC-MS/MS serum proteomics (`336` quantified proteins) in `N = 50` post-COVID-19 condition (PCC) patients stratified into three Vitamin D groups — VD sufficient (`>= 30 ng/mL`, `high-VD`), VD insufficient (`20–30 ng/mL`, `medium-VD`), and VD deficiency (`< 20 ng/mL`, `low-VD`) — with **no healthy-control arm** in the deposited `sub004` Vitamin D table. The public PubMed abstract highlights `15` differentially abundant proteins (DAPs) between VD sufficient and VD insufficient groups and `12` DAPs (`4` upregulated, `8` downregulated) between VD deficiency and VD insufficient groups, explicitly naming **`7` proteins**: five immunoglobulin chains (`JCHAIN` [printed `JCHAJN` in abstract], `IGHV4-28`, `IGHV4-34` [printed `GHV4-34`], `IGHM`, `IGLV2-11`), `IGLV1-47`, and albumin (`ALB`).

Directly auditing the deposited quantification table (`sub004`) from iProX shows:

1. **Exact match to deposited threshold — unadjusted `p < 0.05` with `FC > 1.0` (no FDR claim in deposited file):** The deposited regulation columns are transparently labeled `_(Pvalue_0.05_FC_1)_regulated`, confirming that the `15` (`medium-VD vs high-VD`: `4 up, 11 down`), `8` (`low-VD vs high-VD`: `4 up, 4 down`), and `12` (`low-VD vs medium-VD`: `8 up, 4 down`) DAP calls reproduce identically using unadjusted `p < 0.05` and any fold change `FC > 1.0`. *(Note: `sub004` labels `low-VD_vs_medium-VD` as `8 up, 4 down`, matching the exact sign inversion of the abstract's `4 upregulated, 8 downregulated` for VD deficiency vs VD insufficiency — consistent with a `second / first` ratio orientation in the deposited table, unverifiable directly without sample-to-stratum keys.)*
2. **Observed unadjusted hits are FEWER than uniform-null chance expectation (`16.8`):** Across `336` proteins tested at `alpha = 0.05`, pure random noise under a uniform global null produces **`16.8`** false-positive hits per contrast. All three Vitamin D contrasts observe **fewer** than `16.8` raw `p < 0.05` hits (`15`, `8`, and `12` observed; 5th-percentile p-values `0.054`, `0.108`, and `0.073`, all `> 0.05`).
3. **`0 / 336` proteins survive Benjamini–Hochberg FDR `< 0.10` in any Vitamin D contrast:** Applying standard BH-FDR across the `336` tested proteins leaves **`0 / 336`** significant proteins in `medium-VD vs high-VD` (`min q = 0.8345`), **`0 / 336`** in `low-VD vs high-VD` (`min q = 0.9986`), and **`0 / 336`** in `low-VD vs medium-VD` (`min q = 0.7848`). Every abstract-named protein carries `BH q = 0.7848–0.8345` (`JCHAIN`, `IGHV4-28`, `IGHV4-34`, `IGHM`, `IGLV2-11` all `q = 0.8345`; `IGLV1-47` and `ALB` `q = 0.7848`; additional unadjusted `sub004` hits `C7` and `CD5L` likewise `q = 0.8345`), with wide approximate 95% CIs on `log2FC`.
4. **QC & metadata gaps (`7.56%` `< 1e4` floor imputation in `sub004`; unannotated zero-asymmetry in `sub007`):** In `sub004`, `1,270 / 16,800` cells (`7.56%`) sit at a low background floor (`< 1e4`, median `5,597.9` vs overall median `1.32e7`, `>2,300×` lower), including `6/50` samples for `JCHAIN` and `5/50` for `IGLV1-47`, and sample-to-VD-stratum keys are not deposited. The companion `sub007` table (`N = 74`, `Ren-N vs Ren-H`) lacks clinical group keys and exhibits sharp prefix-level zero-asymmetry (`FLNA`: `29/30` zeros in prefix A/B vs `5/44` in prefix C/D; `CFL1`: `25/30` vs `0/44`), tracking its `4/207` `BH q < 0.10` hits.

---

## What Is Verified vs. What Remains Open

| Aspect | Verified Directly from Deposited iProX Data (`IPX0010784000`) | What Remains Open |
|---|---|---|
| **Exact reproduction of deposited DAP counts** | **Reproduces:** Using the deposited column criteria `_(Pvalue_0.05_FC_1)_regulated` (`Pvalue < 0.05`, `FC > 1.0`), `sub004` yields exactly `15` (`medium vs high`), `8` (`low vs high`), and `12` (`low vs medium`) regulated proteins. | Full-text wording inside the paywalled *J Proteome Res* article regarding whether FDR was discussed or omitted was not inspected directly. |
| **BH-FDR & null expectation across `336` proteins** | **`0 / 336` survive BH-FDR `< 0.10`:** Observed raw `p < 0.05` counts (`15`, `8`, `12`) fall below the `16.8` uniform-null expectation (`min q = 0.7848–0.9986` across all 3 contrasts). | Because `N = 50` split across 3 strata (`~16–17` per stratum) cannot exclude moderate true effects, this audit shows only that the deposited table does not separate any protein from multiple-testing noise. |
| **Floor imputation & sample key completeness** | **Verified:** `7.56%` (`1,270/16,800`) cells in `sub004` sit `< 1e4` (vs median `1.32e7`); sample columns are not linked to Vitamin D stratum labels; `sub007` shows severe prefix A/B vs C/D zero-asymmetry (`FLNA 29/30 vs 5/44`, `CFL1 25/30 vs 0/44`). | Depositing the sample-to-group metadata table would permit direct verification of contrast ratio orientation, exact Welch/non-parametric CIs, and non-imputed sensitivity checks for `JCHAIN` (`6/50` floor) and `IGLV1-47` (`5/50` floor). |

---

## Specific Questions for Authors / Reviewers

1. **Multiple-testing control:** Given that `15`, `8`, and `12` proteins at unadjusted `p < 0.05` across `336` tested proteins are fewer than the `16.8` expected by chance (`0/336` at `BH-FDR < 0.10`, `min q = 0.7848–0.9986`), could the authors clarify whether FDR-adjusted p-values were evaluated and whether the immunoglobulin findings should be framed as unadjusted exploratory leads?
2. **Sample-to-group metadata & imputation sensitivity:** Could the authors deposit the sample-to-Vitamin-D stratum key (and `sub007` `Ren-N`/`Ren-H` key) so independent analysts can check sensitivity to the `7.56%` `< 1e4` floor-imputed values (e.g., `6/50` cells for `JCHAIN`, `5/50` for `IGLV1-47`), confirm contrast ratio orientation, and check age/sex/BMI balance across strata?
3. **Absence of healthy controls:** Since `sub004` compares Vitamin D strata strictly within `N = 50` PCC patients, can immunoglobulin shifts between VD strata be attributed specifically to PCC without a Vitamin-D-stratified non-PCC control group?

---

## Exact Numbers & Reproduction

Run [`reproduce.py`](reproduce.py) (tested with Python 3.12, `numpy`, `pandas`, `scipy`):

```bash
python3 reproduce.py
```

### Multiple-Testing & Uniform-Null Audit (`sub004`, `N = 50` PCC Serum, `336` Proteins; Reproduced Live by [`reproduce.py`](reproduce.py))

| Contrast | Proteins (`M`) | Null Expected `p < 0.05` | Observed Raw `p < 0.05` (`Up / Down`) | BH-FDR `q < 0.10` | Min Raw `p` | Min BH `q` | `5th / 50th` Pct `p` |
|---|---|---|---|---|---|---|---|
| `medium-VD vs high-VD` | `336` | `16.8` | `15` (`4 / 11`) | **`0 / 336`** | `0.00326` | **`0.8345`** | `0.054 / 0.436` |
| `low-VD vs high-VD` | `336` | `16.8` | `8` (`4 / 4`) | **`0 / 336`** | `0.00530` | **`0.9986`** | `0.108 / 0.552` |
| `low-VD vs medium-VD` | `336` | `16.8` | `12` (`8 / 4`) | **`0 / 336`** | `0.00692` | **`0.7848`** | `0.073 / 0.420` |

### Abstract-Named Proteins (`7`) & Additional Unadjusted `sub004` Immune Hits (`2`)

*Note: Approximate 95% CIs on `log2FC` are reconstructed directly from each protein's deposited `log2FC` and two-sided `Pvalue` (`SE = |log2FC| / z`), because sample-to-stratum keys are not deposited in `sub004`.*

| Group | Gene | UniProt | Floor `< 1e4` (`/50`) | Best Vitamin D Contrast | Deposited `log2FC` | Reconstructed 95% CI | Raw `p` | BH-FDR `q` |
|---|---|---|---|---|---|---|---|---|
| Abstract | `JCHAIN` | `P01591` | `6 / 50` | `medium-VD vs high-VD` | `-1.814` | `[-3.12, -0.50]` | `0.0067` | **`0.8345`** |
| Abstract | `ALB` | `P02768` | `0 / 50` | `low-VD vs medium-VD` | `+0.349` | `[+0.07, +0.63]` | `0.0142` | **`0.7848`** |
| Abstract | `IGHV4-34` | `P06331` | `0 / 50` | `medium-VD vs high-VD` | `-1.089` | `[-2.02, -0.16]` | `0.0222` | **`0.8345`** |
| Abstract | `IGLV1-47` | `P01700` | `5 / 50` | `low-VD vs medium-VD` | `+0.943` | `[+0.12, +1.77]` | `0.0249` | **`0.7848`** |
| Abstract | `IGLV2-11` | `P01706` | `0 / 50` | `medium-VD vs high-VD` | `-0.888` | `[-1.73, -0.04]` | `0.0396` | **`0.8345`** |
| Abstract | `IGHV4-28` | `A0A0C4DH34` | `1 / 50` | `medium-VD vs high-VD` | `-1.115` | `[-2.20, -0.03]` | `0.0435` | **`0.8345`** |
| Abstract | `IGHM` | `P01871` | `0 / 50` | `medium-VD vs high-VD` | `-1.275` | `[-2.53, -0.02]` | `0.0471` | **`0.8345`** |
| `sub004` (`p<0.05`) | `C7` | `P10643` | `0 / 50` | `medium-VD vs high-VD` | `+0.431` | `[+0.04, +0.83]` | `0.0326` | **`0.8345`** |
| `sub004` (`p<0.05`) | `CD5L` | `O43866` | `0 / 50` | `medium-VD vs high-VD` | `-1.995` | `[-3.85, -0.14]` | `0.0350` | **`0.8345`** |

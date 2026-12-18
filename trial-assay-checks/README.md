# Public Trial-Endpoint, DSQ-SF Screening-Syntax, and Assay-Specificity Checks

Three standalone checks reproduced directly from open public supplements and datasets (no controlled-access data, no hardcoded outputs):

1. **Continuous vs. dichotomized SF-36 PF (`RituxME`, `n = 112`):** From Fluge et al., *PLOS ONE* (2024), DOI [`10.1371/journal.pone.0307484`](https://doi.org/10.1371/journal.pone.0307484) (S4 Dataset), leave-one-arm-out prediction of concurrent 18-month daily step change cuts MSE by **`29.80%`** for continuous `ΔSF-36 PF` versus **`6.72%`** for binary `≥10`-point gain and **`2.57%`** for signed `-1/0/+1` (`23.33%` vs `5.79%` / `6.12%` across held-out centers). Concurrent MSE reduction is not equivalent to randomized trial power.
2. **DePaul `DSQ-SF` SPSS syntax vs. written prose (`n = 499`):** In Jason & Sunnquist, *Front Pediatr* (2018), DOI [`10.3389/fped.2018.00330`](https://doi.org/10.3389/fped.2018.00330) (`Data_Sheet_3.docx`), the text specifies frequency and severity ratings `≥ 2`, whereas the embedded SPSS syntax codes `> 0` on all `14/14` items. Applied to Froehlich et al., *Medicina* (2021), DOI [`10.3390/medicina57070646`](https://doi.org/10.3390/medicina57070646) (`OSF qkrwz`), `499` meet the `> 0` SPSS rule (matching released `SF_Canadian` exactly) versus **`403`** under the 2018 `≥ 2` prose (**`19.24 pp`** pure threshold gap), **`371`** under the 2019 two-domain rule (Sunnquist et al., *Front Pediatr* 2019), and **`331`** under the 2026 revised prose.
3. **`SomaScan 5412-53` (`CD27`) cross-mapping (`Eldjarn et al., Nature 2023`):** From DOI [`10.1038/s41586-023-06563-x`](https://doi.org/10.1038/s41586-023-06563-x) (`ST6`, `ST19`), `SeqId.5412-53` (annotated `CD27`) correlates at Spearman **`ρ = −0.031`** (`SMP-norm`; `-0.025` non-SMP) with Olink `CD27` and maps all **`14/14`** pQTLs in `trans` to `chr3_395` (`HRG`), indicating off-target binding rather than soluble `CD27`.

```bash
python reproduce.py
# Include the 144 MB Eldjarn et al. (2023) Nature supplement:
python reproduce.py --download-eldjarn
```

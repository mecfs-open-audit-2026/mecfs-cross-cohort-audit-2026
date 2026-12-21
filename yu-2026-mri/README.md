# Yu et al. (2026) — Diffusion MRI image-grid orientation

- **Publication:** Yu et al., *Human Brain Mapping* (2026), DOI [`10.1002/hbm.70505`](https://doi.org/10.1002/hbm.70505); published correction [`PMC13239124`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13239124/) (which revised the biological interpretation)
- **Data:** [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (`NII_Data_sharing_MECFS.zip`, `134` scans: `67` ME/CFS, `67` sedentary controls)

**Bottom line:** In the `134` public Zenodo diffusion scans, the white-matter Restricted Fraction (`RF`) case–control difference (`-0.387 SD`) attenuates to null after adjusting for image-grid orientation — including in a **non-circular check** that classifies scans strictly from the NIfTI header's 2nd-axis angle before reading any image intensities (**`-0.085 SD`**, 95% HC3 CI **`[-0.414, +0.245]`**, paired shift **`+0.302 SD`**). Note that the `95%` confidence interval still does not exclude a residual deficit of up to **`0.41 SD`** (`-0.414 SD`).

`reproduce.py` reads all `134` native NIfTI scans directly from the Zenodo archive (no external atlas or registration required) and reproduces four aggregate checks:

1. **Non-circular NIfTI header-only check (blind to voxel intensities):** Fitting two groups to the NIfTI header's 2nd-axis angle alone — before reading any image values, diagnosis, or covariates — yields a cutoff of **`15.59°`** that agrees with **`131/134`** anatomy-based orientation labels (`28/67` ME/CFS cases vs `15/67` controls in the high-angle header group).

2. **Six-covariate OLS across all four orientation models (same global white-matter mean `RF`, mask `0.35 < FA < 1` and `0.00012 < MD < 0.0025`; covariates: `age`, `sex`, `BMI`, `MET`, `anxiety`, `depression`; HC3 95% CI in SD units):**

| Model for global mean `RF` | ME/CFS minus controls (`SD`, 95% HC3 CI) | Paired shift vs. 6 covariates (`SD`, 95% HC3 CI) |
|---|---:|---:|
| Six covariates only | **`-0.387 [-0.750, -0.024]`** | — |
| `+` Header-only group (`> 15.59°`, blind to intensities) | **`-0.085 [-0.414, +0.245]`** | **`+0.302 [+0.065, +0.539]`** |
| `+` Continuous header angle | **`-0.072 [-0.406, +0.263]`** | **`+0.315 [+0.055, +0.575]`** |
| `+` Anatomy-to-array group (`native pitch < 0°`) | **`+0.003 [-0.313, +0.320]`** | **`+0.390 [+0.130, +0.650]`** |

   - Refitting both the header split and the OLS models across `5,000` diagnosis-stratified bootstraps gives a 95% percentile interval of **`[+0.081, +0.527]` SD** for the paired shift. The interaction between within-group case contrasts is highly uncertain (`+0.041 [-0.633, +0.716]`).
   - Results are consistent across the MD-defined whole-brain mask (`RFmd`, `0.00012 < MD < 0.0025`): `-0.460 [-0.865, -0.055]` → `-0.173 [-0.500, +0.154]` (`+` header group; paired shift `+0.287 [+0.062, +0.512]`), `-0.158 [-0.477, +0.160]` (`+` continuous header angle), and `-0.101 [-0.431, +0.229]` (`+` anatomy-to-array group), as well as `0.30 < FA < 1` and `0.40 < FA < 1`.

3. **Exact geometry (voxel-array axis vs. NIfTI header angle vs. world coordinates):**
   - The non-overlapping ranges are for the **estimated white-matter principal axis relative to the voxel array** (`0.35 < FA < 1` and `0.00012 < MD < 0.0025`): `-22.23°` to `-3.35°` (mean `-14.26°`; `29/67` ME/CFS vs `15/67` controls) vs `+2.85°` to `+30.38°` (mean `+14.41°`), a **`28.67°` mean difference** with a **`6.20°` empty gap**.
   - By contrast, the **NIfTI header 2nd-axis angles overlap** between those two groups from **`12.04°` to `19.03°`** (full ranges `-11.32°` to `19.03°` vs `12.04°` to `48.92°`).
   - Transforming the same white-matter mask axis into scanner world coordinates gives a **`0.68°`** mean difference between orientation groups (`+17.26°` vs `+16.58°`), an estimate from the mask rather than an independent measurement of head position.

4. **Unadjusted four-group means (whole-brain white-matter `RF`, `0.35 < FA < 1` and `0.00012 < MD < 0.0025`):**

| Anatomy-to-array orientation | ME/CFS (`n`) | Controls (`n`) |
|---|---:|---:|
| Negative | `0.081570` (`29`) | `0.081192` (`15`) |
| Positive | `0.084268` (`38`) | `0.084245` (`52`) |
| Combined (unadjusted) | `0.083101` (`67`) | `0.083562` (`67`) |

   - Exact decomposition: overall raw difference **`-0.000461`** = within-orientation term **`+0.000140`** + group-composition term **`-0.000601`** (the two small positive within-group differences are descriptive).
   - **Additional independent checks:** (1) In **controls alone**, the image-grid orientation effect on white-matter `RF` is **`-1.3 SD`**; (2) ordered by participant number, **`38 / 45`** of the earliest scans are high-tilt versus **`1 / 67`** of the last scans (and patients comprise `18 / 23` of the first scans vs `3 / 23` of the last — indicating both orientation and diagnosis trend along participant number, though the deposit contains no scan dates to prove enrollment sequence); (3) with orientation adjusted, the `95%` CI (`[-0.414, +0.245] SD`) does not exclude a residual deficit of up to **`0.41 SD`**.

*Scope note:* This audit applies only to the diffusion-grid NII metrics (not `1H-MRS` brain spectroscopy) and preserves the distinction that Yu et al.'s published correction ([`PMC13239124`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13239124/)) revised the biological interpretation. Global-mask sensitivity analyses justify re-running Yu et al.'s original voxelwise Figure 3 analysis with header geometry and acquisition/reconstruction history accounted for, but cannot by themselves decide what survives the original spatial model.

```bash
python reproduce.py
# Or reuse an existing local download:
python reproduce.py --zip /path/to/NII_Data_sharing_MECFS.zip
```

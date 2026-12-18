# Yu et al. (2026) — Diffusion MRI image-grid orientation

- **Publication:** Yu et al., *Human Brain Mapping* (2026), DOI [`10.1002/hbm.70505`](https://doi.org/10.1002/hbm.70505); Correction [`PMC13239124`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13239124/)
- **Data:** [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (`NII_Data_sharing_MECFS.zip`, `134` scans: `67` ME/CFS, `67` sedentary controls)

`reproduce.py` reads all `134` native NIfTI scans directly from the Zenodo archive (no external atlas or registration required) and reproduces three aggregate findings:

1. **Bimodal `~29°` image-grid orientation split vs `<0.7°` physical head pitch:** In native voxel coordinates (`DTI_FA > 0.35`), scans split cleanly into two non-overlapping pitch orientations separated by a `6.2°` empty gap (`-22.23°` to `-3.35°`, mean `-14.26°` vs `+2.85°` to `+30.38°`, mean `+14.41°`), imbalanced across groups (`29/67` ME/CFS vs `15/67` controls in the negative orientation). In physical scanner world coordinates, mean head pitch differs by less than `0.7°` (`+17.26°` vs `+16.58°`).
2. **Whole-brain white-matter Simpson's paradox (`DTI_FA > 0.35`, no selected regions):**

| Image orientation | ME/CFS (`n`) | Controls (`n`) |
|---|---:|---:|
| Negative | `0.081570` (`29`) | `0.081192` (`15`) |
| Positive | `0.084268` (`38`) | `0.084245` (`52`) |
| Combined (unadjusted) | `0.083101` (`67`) | `0.083562` (`67`) |

3. **Six-covariate OLS attenuation (`age`, `sex`, `bmi`, `met`, `anxiety`, `depression`, HC3 95% CI):** Across all four whole-brain / white-matter masks, adding the single binary orientation indicator removes the apparent ME/CFS restricted-fraction deficit:
   - `RF (FA > 0.35)`: **`-0.387 SD [-0.750, -0.024]`** → **`+0.003 SD [-0.313, +0.320]`**
   - `RF30 (FA > 0.30)`: **`-0.362 SD [-0.718, -0.006]`** → **`+0.028 SD [-0.283, +0.340]`**
   - `RF40 (FA > 0.40)`: **`-0.384 SD [-0.756, -0.013]`** → **`+0.013 SD [-0.312, +0.337]`**
   - `RFmd (whole-brain MD)`: **`-0.460 SD [-0.865, -0.055]`** → **`-0.101 SD [-0.431, +0.229]`**

*Scope note:* This affects diffusion-grid NII metrics only, not `1H-MRS` brain spectroscopy, and the authors' original voxel-wise analysis still needs to be re-tested within each orientation separately. (`grid.png` illustrates the orientation split alongside companion approximate Figure 2–4 coordinate checks.)

![Grid orientation split](grid.png)

```bash
python reproduce.py
# Or reuse an existing local download:
python reproduce.py --zip /path/to/NII_Data_sharing_MECFS.zip
```

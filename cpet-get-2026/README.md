# `get_GET` Parallel-Tangent Gas Exchange Threshold Audit

Standalone public verification of a mathematical property of the parallel-tangent GET rule in [`vj-sarthy/get_GET`](https://github.com/vj-sarthy/get_GET/blob/fab0bae12e635aec45e82e7c4eab3e8eb3bf2c98/gas_exchange_threshold.py) (commit `fab0bae12e635aec45e82e7c4eab3e8eb3bf2c98`) and endpoint-truncation sensitivity on open CPET ramps.

1. **Exact `VCO2` invariance of the first tangent candidate:** Under least-squares linear and quadratic fits of `VCO2` on `VO2` with intercepts (full rank, nonzero curvature), the parallel-tangent candidate satisfies:

$$
X = \frac{m - b}{2a} = \frac{\operatorname{Cov}(x, x^2)}{2\operatorname{Var}(x)} = \bar{x} + \frac{\operatorname{mean}\!\left((x - \bar{x})^3\right)}{2\operatorname{Var}(x)} = \frac{\sum_{i,j}(x_i - x_j)^2\,\frac{x_i + x_j}{2}}{\sum_{i,j}(x_i - x_j)^2}.
$$

   Once the retained `VO2` readings are fixed, the initial candidate `X` does not depend on `VCO2`. (`VCO2` still enters preprocessing, the slope-jump gate `Δslope > 0.1`, and fallback selection.) Across `2,000` irregular simulated ramps (including duplicate `VO2` values and both signs of curvature), the three expressions agree to within **`1.48e-11` mL/min**. On noiseless ramps with true knots at `1,200` and `1,600` mL/min and identical endpoints (`400–2,400`), both tangent estimates return **`1,400.0`** mL/min (slope jumps `0.531` and `0.549`); cutting the final `100 s` of the second ramp drops its estimate to **`1,200.0`** mL/min (slope jump `0.323`).

2. **Real-record 60 s truncation test:** Deleting the final minute (six 10 s bins) while keeping every earlier bin unchanged shifts estimated thresholds earlier on open CPET recordings:
   - **`pyoxynet` ramps** (`88/88` passing both versions, commit `9113d9dca8b54eb0bd5822f611d83f0bfb48f8b7`): tangent **`21.5 s`** earlier (95% CI `14.7–28.3`; `41/88` = **`46.6%`** lost ≥`100` mL/min `VO2`), continuous two-line hinge **`15.8 s`** earlier (`5.1–26.5`; `26/88` = `29.5%`).
   - **Málaga treadmill v1.0.1** (optional local archive, DOI [`10.13026/7ezk-j442`](https://doi.org/10.13026/7ezk-j442)): tangent **`18.1 s`** earlier (`772/807`, CI `15.6–20.6`; `187/772` = **`24.2%`** lost ≥`100` mL/min), hinge **`26.1 s`** earlier (`789/807`, CI `21.3–30.9`; `246/789` = `31.2%`).
   - **Brno BUT CGM v1.0.0** (optional local archive, DOI [`10.13026/hv8f-3w60`](https://doi.org/10.13026/hv8f-3w60), cycling-type step grid): tangent **`20.0 s`** earlier (`39/42`, CI `10.8–29.2`; `7/39` = **`17.9%`** lost ≥`100` mL/min), hinge **`35.1 s`** earlier (`39/42`, CI `-1.1–71.4`; `12/39` = `30.8%`).

## Usage

```bash
python reproduce.py
# Optional local PhysioNet archives:
python reproduce.py --malaga-dir /path/to/malaga --brno-dir /path/to/brno
```

Downloads are cached in the system temp directory (`--cache-dir` overrides it), not inside the repository. Controlled-access clinical datasets (such as the Cornell 2-day CPET release) are omitted. This audit characterizes sensitivity to the recording endpoint and does not evaluate clinical accuracy or disease mechanisms.

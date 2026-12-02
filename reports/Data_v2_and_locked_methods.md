# Data v2 screening and locked tendon model

## Release audit

The public Figshare v2 release covers nine participant IDs in the data descriptor and provides eight processed participant archives. The available intact-side MAT files contain 70 rises. Fifty-three met the hand-use and knee-signal criteria. Five of those had nonpositive summed vertical foot force at one or more samples, giving 48 rises from six participants for paired analysis. The batch writes the full local audit to `results/data_v2_screen/`. [Figshare v2](https://doi.org/10.6084/m9.figshare.26282872.v2) · [Hunt et al., Tables 1–3](https://doi.org/10.1038/s41597-025-04695-5)

All 70 released intact-side rises passed the no-padding checks. The filenames and internal metadata identify `intact_side`, `zoom_percent = 0`, original 0% and 100% at samples 1 and 1001, and a strictly increasing 0–100% phase. The timestamp duration matches the author-reported source frame indices at 200 Hz for every rise. The MATLAB time slice runs from `start + 1` through `stop` inclusive, giving `(stop - start - 1) / 200` seconds between endpoints. The published MATLAB code sets an 8 Hz cutoff at a 200 Hz source rate and applies a second-order Butterworth filter in both directions. The authors interpolate each window to 1,001 samples. [Hunt et al., MATLAB Steps 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11903848/) · [Author code, Figshare v2](https://doi.org/10.6084/m9.figshare.26282872.v2)

## Kinetic unit audit

The data descriptor lists all knee moments in N·m/kg. The TF01 and TF02 exports instead appear to contain absolute knee moments in N·m. Their secondary MAT vertical force peaks also match the independent combined force-plate export in N (TF01 1192.01 vs 1192.02 N, TF02 622.08 vs 622.11 N). The other six MAT archives have peak summed vertical force of roughly 1.06–1.32 in release units, consistent with body-weight scaling. The foot-force share and the time of the total force peak are invariant to a common positive scale applied to both feet. [Data descriptor](https://pmc.ncbi.nlm.nih.gov/articles/PMC11903848/) · [Visual3D default scaling conventions](https://www.wiki.has-motion.com/doku.php?id=visual3d%3Adocumentation%3Apipeline%3Amodel_based_data_commands%3Adefault_normalization_scaling_factors)

To check the knee channel independently, we compared sagittal moment times sagittal knee angular velocity with published knee power during positive-power samples (published power above 0.4 W/kg and positive sagittal projection). The ratio is approximate because power uses 3D joint motion. Median ratios were 99.43 for TF01 and 58.98 for TF02, close to participant mass in kg, and 0.96–1.00 for the other archives. Together these checks support treating the two moments as absolute. This interpretation is based on the released signals. The data descriptor gives no participant-specific exception. See the kinetic unit fields in the [native verification receipt](../results/data_v2_screen/native_verification.json).

## Locked model `reference-patellar-tendon-v2`

Let `M_X(t)` be the absolute sagittal intact-knee net moment in N·m, positive in extension. Use the released moment directly for TF01 and TF02. Multiply the other released moments by body mass to obtain N·m. Set `θ = clip(-knee_angle_X, 0°, 100°)`, using degrees in the polynomial. Record how many samples fall outside that range. The clamp carries forward the original TF03 model convention. [Hunt et al., knee variable definitions](https://pmc.ncbi.nlm.nih.gov/articles/PMC11903848/) · [Zheng et al., Table 1](https://doi.org/10.1016/S0021-9290(98)00056-6) · [Herzog and Read](https://pmc.ncbi.nlm.nih.gov/articles/PMC1259832/)

```text
r(θ) [m] = 0.0471 + 0.000420 θ − 0.00000896 θ² + 0.0000000447 θ³
M_ext(t) [N·m] = max(M_X(t), 0)
F_PT(t) [N] = M_ext(t) / r(θ(t))
σ_PT(t) [MPa] = F_PT(t) / 120 mm²
```

Use `subject_info.weight_kg` from the author files for the primary conversion where the released moment is mass-normalized. Repeat that conversion with the published Table 1 mass for sensitivity. TF01 and TF02 already have absolute moments, so their stress estimates are invariant in this scenario. For TF03 the two masses are 92.00 and 88.64 kg. Common reference CSA is 120 mm², guided by adult MRI group values. CSA sensitivities use 90 and 150 mm², with 100 and 140 mm² retained for the original pilot comparison. Also report a fixed 50 mm arm and tendon force divided by MAT metadata mass. This estimates nominal axial stress under reference geometry. The model omits participant-specific geometry and co-contraction. [Carroll et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2612460/#T2) · [Hunt et al., Table 1](https://doi.org/10.1038/s41597-025-04695-5)

Compute whole-rise support share by integrating `100 × F_intact / (F_intact + F_prosthesis)` against the actual seconds array and dividing by the rise duration. Use finite force channels and a strictly positive bilateral denominator at each sample. The same force scale appears in numerator and denominator. Compute the two global peaks independently and use the first sample in a tie. Record share at the total-foot-force peak and the signed lag `t_stress_peak − t_total_foot_force_peak`. A positive lag places peak stress later in the rise. Use participant means as the units of the planned Spearman correlation. Show individual rises and leave-one-participant-out sensitivity.

As a supplementary check on whether foot-force share can estimate stress by itself, fit a line to the training participant means separately for each share definition, then predict the held-out participant mean. Compare the pooled held-out RMSE with the mean of the training outcomes as a baseline. The correlation table also shows the four-participant subset whose released moments required no unit correction.

## TF03 reproduction

The batch reproduces the archived tendon pilot on all six rises under each segmentation. The intact-side mean peak stress is 28.42 ± 0.72 MPa and the mean time-averaged intact foot-force share is 82.43%. Counts are repeated rises for one participant. The original descriptive pilot's rise-level duration, support share, range of motion, knee moment and knee work also match the batch. Run `python -m unittest discover -s tests` after obtaining Data v2.

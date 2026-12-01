# Data v2 screening and locked tendon model

## Release audit

The public Figshare v2 release covers nine participant IDs in the data descriptor and provides eight processed participant archives. The available intact-side MAT files contain 70 rises. Fifty-three met the hand-use and knee-signal criteria. Five of those had nonpositive summed vertical foot force at one or more samples, giving 48 rises from six participants for paired analysis. The batch writes the full local audit to `results/data_v2_screen/`. [Figshare v2](https://doi.org/10.6084/m9.figshare.26282872.v2) · [Hunt et al., Tables 1–3](https://doi.org/10.1038/s41597-025-04695-5)

All 70 released intact-side rises passed the no-padding checks. The filenames and internal metadata identify `intact_side`, `zoom_percent = 0`, original 0% and 100% at samples 1 and 1001, and a strictly increasing 0–100% phase. The timestamp duration matches the author-reported source frame indices at 200 Hz for every rise. The MATLAB time slice runs from `start + 1` through `stop` inclusive, giving `(stop - start - 1) / 200` seconds between endpoints. The published MATLAB code sets an 8 Hz cutoff at a 200 Hz source rate and applies a second-order Butterworth filter in both directions. The authors interpolate each window to 1,001 samples. [Hunt et al., MATLAB Steps 3–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11903848/) · [Author code, Figshare v2](https://doi.org/10.6084/m9.figshare.26282872.v2)

## Locked model `reference-patellar-tendon-v1`

Let `M_X(t)` be the published sagittal intact-knee net moment in N·m/kg, positive in extension. Set `θ = clip(-knee_angle_X, 0°, 100°)`, using degrees in the polynomial. Record how many samples fall outside that range. The clamp carries forward the original TF03 model convention. [Hunt et al., knee variable definitions](https://pmc.ncbi.nlm.nih.gov/articles/PMC11903848/) · [Zheng et al., Table 1](https://doi.org/10.1016/S0021-9290(98)00056-6) · [Herzog and Read](https://pmc.ncbi.nlm.nih.gov/articles/PMC1259832/)

```text
r(θ) [m] = 0.0471 + 0.000420 θ − 0.00000896 θ² + 0.0000000447 θ³
M_ext(t) [N·m] = mass_kg × max(M_X(t), 0)
F_PT(t) [N] = M_ext(t) / r(θ(t))
σ_PT(t) [MPa] = F_PT(t) / 120 mm²
```

Use `subject_info.weight_kg` from the author files for the primary conversion. Record the published Table 1 mass and recompute stress with it as a sensitivity. For TF03 those values are 92.00 and 88.64 kg. Body mass is a normalization/conversion input and the MATLAB and paper values are carried separately. Common reference CSA is 120 mm², guided by adult MRI group values. CSA sensitivities use 90 and 150 mm², with 100 and 140 mm² retained for the original pilot comparison. Also report a fixed 50 mm arm and mass-normalized tendon force. This estimates nominal axial stress under reference geometry. The model omits participant-specific geometry and co-contraction. [Carroll et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2612460/#T2) · [Hunt et al., Table 1](https://doi.org/10.1038/s41597-025-04695-5)

Compute whole-rise support share by integrating `100 × F_intact / (F_intact + F_prosthesis)` against the actual seconds array and dividing by the rise duration. Use finite force channels and a strictly positive bilateral denominator at each sample. The same force scale appears in numerator and denominator. Compute the two global peaks independently and use the first sample in a tie. Record share at the total-foot-force peak and the signed lag `t_stress_peak − t_total_foot_force_peak`. A positive lag places peak stress later in the rise. Use participant means as the units of the planned Spearman correlation. Show individual rises and leave-one-participant-out sensitivity.

## TF03 reproduction

The batch reproduces the archived tendon pilot on all six rises under each segmentation. The intact-side mean peak stress is 28.42 ± 0.72 MPa and the mean time-averaged intact foot-force share is 82.43%. Counts are repeated rises for one participant. The original descriptive pilot's rise-level duration, support share, range of motion, knee moment and knee work also match the batch. Run `python -m unittest discover -s tests` after obtaining Data v2.

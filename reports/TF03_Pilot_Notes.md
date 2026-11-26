# TF03 feasibility pilot

This is a descriptive check of one participant. It supports the feasibility of the proposal, without selecting the final research question or estimating population effects.

## Data and provenance

Source: Hunt et al., *Scientific Data* (2025), [data descriptor](https://doi.org/10.1038/s41597-025-04695-5). The [Figshare release, version 2](https://doi.org/10.6084/m9.figshare.26282872.v2), is licensed CC BY 4.0. TF03 was selected because its participant archive was the smallest available, before inspecting results. This was a convenience choice, not a representative sampling procedure.

Downloaded: the TF03 author-processed MAT files for intact-side segmentation with 0% and 30% padding, prosthesis-side segmentation with 0% padding, the TF03 processing script and subject metadata, and the authors' helper functions and examples. The other eight participants, raw motion-capture exports, and videos were not downloaded. Each selected archive member passed ZIP CRC verification; the provenance manifest also records SHA-256 hashes. The full 458 MB archive download was stopped after partial transfer, once selective download was confirmed to work; no claim is made that the full archive was downloaded or verified.

Primary file: `TF03_STS_01_intact_seg_zoom00.mat`. This provides six rises and five sitting movements, each resampled by the authors to 1,001 points. These are repeated movements from **one person**, not eleven independent participants. The intact limb is right and the prosthesis limb is left. No additional smoothing, reconstruction, or mass normalization was applied.

## Descriptive findings

Values below are means ± sample standard deviations across repetitions. A single valid repetition has no estimated repetition SD.

| Measure | Rising | Sitting |
|---|---:|---:|
| Available movement repetitions | 6 | 5 |
| Author-identified hand-assisted repetitions | 0 | 4: repetitions 2-5 |
| Repetitions with fully finite intact-knee moment and power | 6 | 1 |
| Author-defined movement-window duration | 1.7025 ± 0.0708 s | 2.5670 ± 0.2291 s |
| Mean intact foot-force share, all available repetitions | 82.43 ± 3.74% | 66.35 ± 7.51% |
| Mean intact foot-force share, unassisted repetitions only | 82.43 ± 3.74%, 6 repetitions | 59.70%, 1 repetition |
| Intact-knee angular excursion | 91.78 ± 3.83 degrees | 89.26 ± 5.96 degrees |

The sitting averages pool assisted and unassisted movements and should **not** be interpreted as a controlled rising-versus-sitting effect. Kinematic values can be described for all movements, with assistance status retained as context.

The screening confirms that basic support and motion analysis is possible. It also shows why the project should retain a broad title: the final sample and comparison must be chosen separately for each outcome. Lack of a valid sitting moment cannot be solved by filling missing values or treating a missing value as zero.

## Calculations

For each repetition, let `FI(t)` and `FP(t)` be the published intact-side and prosthesis-side `GRF_Z` signals. The instantaneous intact foot-force share is `100 × FI(t) / [FI(t) + FP(t)]`. Its time average is the trapezoidal integral of that ratio divided by the author-defined duration. Both limbs must have finite measurements and a positive summed denominator. All analyzed TF03 repetitions met these checks.

This is the distribution **between the two recorded foot forces**. It is neither the percentage of total body weight supported by the intact leg nor an internal knee contact-force estimate. Chair and hand forces are absent from its denominator. A 50% share denotes equal recorded vertical foot forces. A window-average ratio is also different from the ratio of integrated vertical forces.

Duration is the last minus first value of the published time vector. Knee excursion is maximum minus minimum `knee_angle_X`; flexion is plotted as the negative of that variable, following the authors' extension-positive convention. Figure 1 uses the six unassisted rises; shading is within-participant repetition SD, not a confidence interval or variation across patients.

Exploratory joint-moment and work calculations are retained in `pilot_metrics.json` and `pilot_trial_metrics.csv`. They use only fully finite moments and powers. Positive and negative work are integrated separately over the actual seconds vector, rather than over percentage completion. The supplied `knee_power` is scalar joint power; its integral must not be described as a strictly sagittal-plane component or as individual-muscle work. Moment/power labels retain the authors' Nm/kg and W/kg conventions and remain provisional pending the normalization audit below. These values are not numerical claims in the proposal.

## Segmentation sensitivity

Using the alternative prosthesis-side, zero-padding segmentation of the same recordings gives a rising duration of 1.6325 ± 0.1420 s and mean intact foot-force share of 83.74 ± 2.50%. The rising share differs by approximately 1.31 percentage points from the intact-side definition. This illustrates that movement boundaries influence the numerical summaries. These alternative representations are not additional trials, and the cross-segmentation means are not a paired repetition-level comparison.

For sitting, the alternative segmentation gives 2.1310 ± 0.3061 s and 71.01 ± 5.52% foot-force share across all five movements. The mixture of assistance conditions remains. Larger changes in sitting summaries reinforce the need to agree on movement boundaries before the main analysis. The 30%-padding file is available for visual review but was not used in the quoted statistics or proposal figure.

## Data-quality issues to resolve

1. The MAT metadata and TF03 processing script specify a mass of 92 kg, whereas Table 1 of the data descriptor reports 88.64 kg. No replacement value or additional normalization was imposed. This discrepancy matters for absolute mass-normalized interpretation, but a common scale factor cancels from the bilateral foot-force ratio.
2. The paper and helper-label function describe GRF as N/kg, whereas the downloaded vertical values are approximately on a body-weight-fraction scale, with bilateral standing values near one rather than gravitational acceleration. The pilot therefore uses a dimensionless share and makes no claim about absolute force or a corrected force unit. The Visual3D normalization pipeline and upstream metadata would need checking before reporting absolute GRF or deriving forces in newtons.
3. Four sitting movements have author-flagged hand use and NaN joint moments, powers, and COP. Their foot forces remain available but do not include support from the hands. Preserve these masks and report valid sample counts by outcome.
4. No new control group, powered-prosthesis condition, chair-height intervention, or wheelchair design was introduced. This pilot cannot establish treatment efficacy, a causal effect of asymmetry, osteoarthritis risk, or clinical superiority of a device.

## Implications for the proposal

Keep the proposed scope as sit-to-stand and stand-to-sit biomechanics after unilateral transfemoral amputation. Candidate directions are bilateral support distribution, joint movement, intact-limb mechanical demands, and differences between transfer tasks. Select the primary question after auditing all participants and reviewing the clinical rationale; do not select it solely because one association looks strong. Reserve EMG for an optional later extension.

For the main analysis, use participant-level summaries, show individual participants, document outcome-specific exclusions, and retain separate descriptions of hand-assisted movements. Any correlations should be explicitly exploratory given the small participant sample. No hypothesis tests were performed in this pilot.

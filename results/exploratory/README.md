# Exploratory analyses of intact-limb sit-to-stand loading

The analyses reuse the Data v2 intact-side, unpadded rise windows and the locked reference tendon model. The release contains 70 rises, of which 53 are knee-eligible and 48 have the original paired exposure and outcome. The 48 paired rises are repeated observations from six participants. Associations and prediction use participant means and hold out one whole participant at a time. [Locked methods](../../reports/Data_v2_and_locked_methods.md) · [Data descriptor](https://doi.org/10.1038/s41597-025-04695-5) · [Public release](https://doi.org/10.6084/m9.figshare.26282872.v2)

## TF02 and TF03 had similar vertical loading and different knee moments

| Participant mean | TF02, 10 rises | TF03, 6 rises |
|---|---:|---:|
| Whole-rise intact-foot force share (%) | 82.27 | 82.43 |
| Intact vertical GRF at modeled stress peak (BW) | 0.901 | 0.888 |
| Knee flexion at modeled stress peak (°) | 77.2 | 88.1 |
| Net knee extension moment there (N·m/kg) | 1.22 | 1.67 |
| Net knee extension moment there (N·m) | 68.8 | 153.9 |
| Modeled tendon moment arm there (mm) | 46.7 | 45.1 |
| Modeled peak stress at 120 mm² (MPa) | 12.28 | 28.42 |

At the independently defined bilateral foot-force peak, the net extension moments were already 1.20 and 1.66 N·m/kg, respectively. The locked model maps TF03's higher absolute extension moment and slightly shorter reference moment arm to higher modeled stress. This provides a concrete example for the paper of how similar force share or vertical GRF in BW can coexist with different knee extensor demand. [Aligned rises and participant means](mechanics_force_peak_aligned.png) · [Event values by rise](mechanics_events.csv) · [Participant event means](mechanics_participant_events.csv)

The unit audit used all eight available participant archives. TF01 and TF02 exported vertical GRF in N and sagittal net moment in N·m. TF03, TF04, TF05, TF06, TF07 and TF09 exported GRF in BW and moment in N·m/kg. TF08 has no corresponding processed archive. TF02's bilateral peak was 622.079 in the secondary MAT versus 622.107 N on the combined plate. Its median sagittal projected-power to reported knee-power ratio was 58.98, close to its 56.6 kg MAT mass. For TF03 the force conversion ratio was 902.54 N per release unit, close to 92.0 kg × 9.81 m/s², and the power ratio was 0.988. The sagittal power check is approximate because the reported joint power is three-dimensional. [Per-participant unit checks](unit_verification.csv)

The Visual3D model defines the functional knee landmark at the shank proximal and thigh distal ends. The exported dynamic endpoints can diverge because segments are tracked without inverse-kinematic constraints. For these right intact limbs, toe-to-heel geometry confirmed laboratory +X forward, with +Z up. Frame counts and rise endpoints matched the 200 Hz clock. The intact lab-frame COP and GRF agreed with the FP2 export during checked contact, with zero COP RMSE to export precision and a maximum force-component RMSE of 0.003 N. We formed the laboratory +Y component of (COP − knee center) × GRF at the native motion frames and interpolated it to the rise timestamps. Positive values represent external flexion. The plotted net moment is the released, filtered inverse-dynamics moment, resolved in the thigh frame and positive in extension. [Geometry and force checks](geometry_verification.csv) · [Author model and lab-frame definitions](https://doi.org/10.1038/s41597-025-04695-5)

At stress peak, the shank-based center was 10.8 cm anterior to the COP for TF02 and 14.1 cm for TF03. The respective vertical-force moment terms were 0.95 and 1.23 N·m/kg, and the fore–aft-force terms were 0.34 and 0.54 N·m/kg. The resulting external flexion moments were 1.29 and 1.77 N·m/kg. Using the thigh endpoint gave 1.23 and 1.44 N·m/kg. The mean endpoint disagreement at stress peak was 1.4 cm for TF02 and 5.8 cm for TF03. The larger external flexion moment for TF03 is a candidate mechanical explanation. Its size depends on the model-based center, and the lab-frame force term alone cannot apportion the thigh-frame net moment among external forces, segment gravity and inertia, or muscle contributions. Individual anatomy and independent knee-center accuracy could not be verified from these exports. [Rise and event mechanics](mechanics_events.csv)

## The force peak located a high-stress period more reliably than share predicted peak magnitude

Stress peaked a median **6.5 ms after** bilateral foot-force peak across the 48 paired rises. The middle half spanned −17.3 to +51.1 ms and the full range was −100.0 to +143.8 ms. Stress peaked earlier in 19 rises and later in 29. The force peak captured a median **99.2%** of the modeled stress peak, with an interquartile range of 95.8–99.8% and a full range of 83.2–99.99%. Participant median lags ranged from −38.3 ms (TF02) to +88.6 ms (TF04), and median capture ranged from 92.7% (TF04) to 99.9% (TF09). Peak samples were chosen separately using the first maximum of each series. The 1,001-point interpolation places events on a finer grid than the 5 ms native sampling interval. The timing comparison uses a force-defined event within each measured rise, and the inverse-dynamics stress input also depends on GRF. It does not establish external validation of the stress model. [Timing and magnitude figure](timing_and_magnitude.png) · [Rise-level timing](rise_timing.csv) · [Pooled and participant summaries](timing_summary.csv)

| Exposure and sample | Participant Spearman ρ | Held-out linear RMSE (MPa) | Training-mean baseline RMSE (MPa) |
|---|---:|---:|---:|
| Whole-rise mean share, 48 rises | +0.43 | 7.31 | 6.84 |
| Share at bilateral force peak, 48 rises | −0.09 | 17.71 | 6.84 |
| Integrated impulse share, 48 rises | +0.14 | 7.32 | 6.84 |
| Integrated impulse share, 53 rises | +0.14 | 7.41 | 6.85 |

The whole-rise measure averages the instantaneous intact-to-bilateral ratio over time. The impulse measure divides integrated intact vertical force by integrated bilateral vertical force across the same window, giving high-force samples more weight. On the matched 48, impulse share exceeded whole-rise share by a median 0.83 percentage points, with an interquartile range of +0.28 to +1.42 and a range of −0.71 to +9.94 points. In the 53-rise check the five additional rises were TF04 rise 8 and TF07 rises 4, 5, 8 and 10. They had 11, 47, 34, 1 and 80 samples, respectively, with nonpositive summed vertical foot force. All five still had finite forces and positive integrated bilateral impulse. No sample-level ratios were calculated for those rises and no force samples were clipped or dropped for the impulse check. The paper can distinguish a practical timing marker from a share-only stress-magnitude predictor. The six-participant results support neither a general prediction rule nor a causal relationship. [Prediction results](magnitude_prediction.csv) · [Participant means](share_participant_means.csv) · [Share differences](share_robustness_summary.csv) · [Rise-level denominator audit](share_robustness_rises.csv)

## Participant-specific area scenarios change most rank comparisons

For each participant we divided the mean of their paired rise-level peak tendon forces by one area assigned to that participant. We allowed each area to vary independently from 90 to 150 mm². Stress decreases monotonically with area, so opposite endpoints bound each pair's difference over the full interval. The 64 endpoint assignments also give each participant's best and worst achievable ranks. The common 120 mm² setting supplies the reference ranking. [Scenario figure](csa_stress_bounds.png) · [Stress and rank bounds](csa_stress_bounds.csv) · [All 15 pairwise comparisons](csa_pairwise_ranks.csv)

**Three of 15 comparisons retained direction across all assignments.** TF03 stayed above TF02 and TF09, and TF01 stayed above TF02. The smallest guaranteed differences were 6.37, 0.23 and 5.14 MPa, respectively. The other 12 comparisons could reverse. TF03's mean peak stress spanned 22.74–37.90 MPa and TF02's spanned 9.82–16.37 MPa. The paper can report which reference rankings survive this particular geometry sensitivity. The bounds describe hypothetical areas, with no measured participant anatomy, confidence levels, or implications for injury risk.

## Reproduction

From the project root, run `python scripts/analyze_exploratory.py` with the full local Data v2 participant archives and the existing locked screen and cohort tables. The entry point writes this directory's figures, tidy CSVs, and verification receipt. The report is stored alongside those generated files. Run `python -m unittest discover -s tests` for the existing model and pilot checks. The verification receipt records agreement with the archived screen IDs, rise metrics, participant means, and prediction checks. [Entry point](../../scripts/analyze_exploratory.py) · [Verification receipt](verification.json)

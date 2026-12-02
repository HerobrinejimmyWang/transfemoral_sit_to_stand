"""Screen published rises and estimate reference-geometry patellar tendon loading."""

import argparse
import csv
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat


ROOT = Path(__file__).resolve().parents[1]
SUBJECTS = tuple(f"TF{i:02}" for i in range(1, 10))
DOI = "10.6084/m9.figshare.26282872.v2"
MODEL = "reference-patellar-tendon-v2"
N_POINTS = 1001
SOURCE_HZ = 200
REFERENCE_AREA_MM2 = 120.0
# The v2 exports for these participants contain absolute knee moments.
ABSOLUTE_MOMENT_SUBJECTS = frozenset(("TF01", "TF02"))
PAPER_MASSES_KG = dict(zip(SUBJECTS, (102.27, 58.64, 88.64, 68.18, 99.8, 77.27, 59.09, 90.45, 65.14)))
# Hunt et al., Table 3, stand-up rows. These are documentary counts for comparison.
PAPER_RISES = dict(zip(SUBJECTS, (8, 10, 6, 9, 9, 8, 10, 8, 10)))
PAPER_HANDS = {subject: (9 if subject == "TF05" else 0) for subject in SUBJECTS}


def estimate_tendon(flexion_deg, moment_nm_kg, mass_kg):
    theta = np.clip(flexion_deg, 0.0, 100.0)
    arm_m = (4.71 + theta * (0.042 + theta * (-0.000896 + 0.00000447 * theta))) / 100
    force_n_kg = np.maximum(moment_nm_kg, 0.0) / arm_m
    force_n = force_n_kg * mass_kg
    return arm_m, force_n_kg, force_n, force_n / REFERENCE_AREA_MM2


def find_segment(data_dir, subject, segmentation):
    matches = list(data_dir.rglob(f"{subject}_STS_01_{segmentation}_seg_zoom00.mat"))
    if len(matches) > 1:
        raise ValueError(f"Multiple {segmentation} zoom00 files for {subject}: {matches}")
    return matches[0] if matches else None


def load_segment(path, subject, segmentation):
    data = loadmat(path, simplify_cells=True)["data"]
    info = data["segmentation_info"]
    if (info["segmentation_type"] != f"{segmentation}_side" or info["zoom_percent"] != 0
            or data["subject_info"]["subjectcode"] != subject):
        raise ValueError(f"Unexpected identity, segmentation or padding in {path}")
    return data


def rise_matrix(values, repetitions):
    array = np.asarray(values, dtype=float)
    if repetitions == 1 and array.ndim == 1:
        array = array[:, None]
    if array.shape != (N_POINTS, repetitions):
        raise ValueError(f"Expected {(N_POINTS, repetitions)} rise matrix, got {array.shape}")
    return array


def screen_segment(data, subject, segmentation):
    info = data["segmentation_info"]
    rise = data["up"]
    count = int(info["n_reps_included"]["up"])
    flags = np.atleast_1d(info["reps_with_nans"]["up"]["hands"])
    hand_ids = set(flags.astype(int))
    if not np.array_equal(flags, flags.astype(int)) or not hand_ids <= set(range(1, count + 1)):
        raise ValueError(f"Invalid 1-based hand-use flags for {subject}")
    if count == 0:
        return [], []
    if (np.any(np.asarray(rise["index_0_percent"]) != 1)
            or np.any(np.asarray(rise["index_100_percent"]) != N_POINTS)):
        raise ValueError(f"{subject} {segmentation} rise endpoints show padding")
    time = rise_matrix(rise["time"], count)
    phase_published = rise_matrix(rise["percent_completion"], count)
    intact = rise["intact_side"]
    clock_frames = np.asarray(info["index_zoomed"]["up"], dtype=int).reshape(2, count)
    fi = rise_matrix(intact["GRF_Z"], count)
    fp = rise_matrix(rise["prosthesis_side"]["GRF_Z"], count)
    angle = -rise_matrix(intact["knee_angle_X"], count)
    moment = rise_matrix(intact["knee_torque_X"], count)
    power = rise_matrix(intact["knee_power"], count)
    prosthesis_angle = rise_matrix(rise["prosthesis_side"]["knee_angle_X"], count)
    mass = float(data["subject_info"]["weight_kg"])
    if not np.isfinite(mass) or mass <= 0:
        raise ValueError(f"Invalid author processing mass for {subject}")
    paper_mass = PAPER_MASSES_KG[subject]
    absolute_moment = subject in ABSOLUTE_MOMENT_SUBJECTS
    moment_unit = "N m" if absolute_moment else "N m/kg"
    normalized_moment = moment / mass if absolute_moment else moment
    # An already absolute moment is independent of the body-mass conversion.
    paper_mass_scale = 1.0 if absolute_moment else paper_mass / mass

    audit, metrics = [], []
    for i, clock in enumerate(time.T):
        repetition = i + 1
        hands = repetition in hand_ids
        t = clock - clock[0]
        published_phase = phase_published[:, i]
        start, stop = clock_frames[:, i]
        # The author constructs the slice with one endpoint omitted (MATLAB colon indexing).
        duration_matches = bool(np.isclose(t[-1], (stop - start - 1) / SOURCE_HZ, atol=1e-6, rtol=0))
        valid_time = bool(np.isfinite(clock).all() and np.all(np.diff(clock) > 0))
        unpadded = bool(np.allclose(published_phase[[0, -1]], [0, 100], atol=1e-8)
                        and np.all(np.diff(published_phase) > 0))
        moment_masked = bool(np.isnan(moment[:, i]).all())
        finite_knee = bool(np.isfinite(moment[:, i]).all() and np.isfinite(angle[:, i]).all())
        total = fi[:, i] + fp[:, i]
        finite_grf = bool(np.isfinite([fi[:, i], fp[:, i], total]).all())
        nonpositive_grf_samples = int(np.count_nonzero(total <= 0))
        valid_grf = finite_grf and nonpositive_grf_samples == 0
        eligible_knee = not hands and valid_time and unpadded and duration_matches and finite_knee
        failed = [label for passed, label in (
            (not hands, "author_hand_use"), (valid_time, "invalid_time"), (unpadded, "invalid_phase"),
            (duration_matches, "source_duration_mismatch"), (finite_knee, "nonfinite_knee"),
            (valid_grf, "invalid_foot_force"),
        ) if not passed]
        audit.append({"subject": subject, "segmentation": segmentation, "repetition": repetition,
                      "author_hands": hands, "moment_all_nan": moment_masked,
                      "valid_time": valid_time, "unpadded_0_to_100": unpadded,
                      "source_start_frame": int(start), "source_stop_frame": int(stop),
                      "duration_matches_200hz_frames": duration_matches, "valid_grf": valid_grf,
                      "nonpositive_summed_grf_samples": nonpositive_grf_samples,
                      "finite_knee": finite_knee, "eligible_knee_only": eligible_knee,
                      "eligible": not failed, "exclusions": ";".join(failed)})
        if failed:
            continue
        flexion = angle[:, i]
        sagittal_moment = normalized_moment[:, i]
        share = 100 * fi[:, i] / total
        early_end = 0.30 * t[-1]
        early_time = np.r_[t[t < early_end], early_end]
        arm_m, force_n_kg, force_n, stress = estimate_tendon(flexion, sagittal_moment, mass)
        stress_peak = int(np.argmax(stress))
        grf_peak = int(np.argmax(total))
        peak_force = force_n[stress_peak]
        knee_power = power[:, i]
        finite_power = np.isfinite(knee_power).all()
        phase = 100 * t / t[-1]
        metrics.append({
            "subject": subject, "segmentation": segmentation, "repetition": repetition,
            "mass_kg": mass, "paper_mass_kg": paper_mass, "duration_s": t[-1],
            "source_knee_moment_unit": moment_unit,
            "mean_intact_foot_force_share_pct": np.trapezoid(share, t) / t[-1],
            "early_intact_foot_force_share_pct": np.trapezoid(np.interp(early_time, t, share), early_time) / early_end,
            "share_at_total_foot_force_peak_pct": share[grf_peak],
            "share_at_stress_peak_pct": share[stress_peak],
            "total_foot_force_peak_phase_pct": 100 * t[grf_peak] / t[-1],
            "stress_peak_minus_total_foot_force_peak_s": t[stress_peak] - t[grf_peak],
            "peak_stress_mpa": stress[stress_peak], "peak_force_n": peak_force,
            "peak_force_n_kg": force_n_kg[stress_peak],
            "peak_with_paper_mass_mpa": stress[stress_peak] * paper_mass_scale,
            **{f"peak_with_{area}_mm2_mpa": peak_force / area for area in (90, 100, 140, 150)},
            "peak_with_constant_50_mm_arm_mpa": np.maximum(sagittal_moment, 0).max() * mass / 0.05 / REFERENCE_AREA_MM2,
            "peak_phase_pct": phase[stress_peak], "peak_source_time_s": clock[stress_peak],
            "peak_flexion_deg": flexion[stress_peak], "peak_moment_arm_mm": arm_m[stress_peak] * 1000,
            "knee_extension_moment_at_stress_peak_nm": sagittal_moment[stress_peak] * mass,
            "peak_intact_knee_extension_moment_nm_kg": sagittal_moment.max(),
            "intact_knee_rom_deg": np.ptp(flexion),
            "prosthesis_knee_rom_deg": np.ptp(prosthesis_angle[:, i]) if np.isfinite(prosthesis_angle[:, i]).all() else None,
            "intact_knee_positive_work_j_kg": np.trapezoid(np.maximum(knee_power, 0), t) if finite_power else None,
            "intact_knee_negative_work_j_kg": np.trapezoid(np.minimum(knee_power, 0), t) if finite_power else None,
            "flexion_min_deg": flexion.min(), "flexion_max_deg": flexion.max(),
            "clipped_angle_samples": int(np.count_nonzero((flexion < 0) | (flexion > 100))),
            "stress_curve_mpa": np.interp(np.linspace(0, 100, N_POINTS), phase, stress),
        })
    return audit, metrics


def filter_provenance(data_dir):
    candidates = (data_dir / "figshare_v2" / "functions_STS_DB.zip",
                  ROOT / "sources" / "author_code" / "functions_STS_DB.zip")
    for path in candidates:
        if path.is_file():
            with ZipFile(path) as archive:
                secondary = archive.read("functions_STS_DB/secondary_filter.m").decode("latin-1")
                helper = archive.read("functions_STS_DB/filter_DB.m").decode("latin-1")
            confirmed = all((re.search(r"\bfilter_cutoff\s*=\s*8\s*;", secondary),
                             re.search(r"\bf_mocap\s*=\s*200\s*;", secondary),
                             "filter_DB(data_secondary, filter_cutoff, f_mocap)" in secondary,
                             "butter(2,F/(fs/2))" in helper, "filtfilt(b, a," in helper))
            return {"verified": confirmed, "cutoff_hz": 8 if confirmed else None, "archive": path.name,
                    "method": "author MATLAB source, 2nd order Butterworth per pass, forward-backward"}
    return {"verified": None, "cutoff_hz": None, "archive": None, "method": "author MATLAB source unavailable"}


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        if rows:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def run(data_dir, output_dir, subjects=SUBJECTS, include_prosthesis=False):
    audit, metrics, participants = [], [], []
    filtering = filter_provenance(data_dir)
    segmentations = ("intact", "prosthesis") if include_prosthesis else ("intact",)
    for subject in subjects:
        for segmentation in segmentations:
            path = find_segment(data_dir, subject, segmentation)
            row = {"subject": subject, "segmentation": segmentation,
                   "source": path.relative_to(data_dir).as_posix() if path else "",
                   "paper_rises": PAPER_RISES[subject], "paper_hand_assisted": PAPER_HANDS[subject],
                   "mat_rises": None, "mat_hand_assisted": None, "valid_knee_rises": None, "valid_rises": None,
                   "unpadded_rises": None, "frame_duration_verified_rises": None,
                   "table_3_agrees": None, "status": "missing_segment"}
            participants.append(row)
            if path is None:
                continue
            segment = load_segment(path, subject, segmentation)
            screened, measured = screen_segment(segment, subject, segmentation)
            hands = sum(trial["author_hands"] for trial in screened)
            row.update(mat_rises=len(screened), mat_hand_assisted=hands, valid_rises=len(measured),
                       valid_knee_rises=sum(trial["eligible_knee_only"] for trial in screened),
                       unpadded_rises=sum(trial["unpadded_0_to_100"] for trial in screened),
                       frame_duration_verified_rises=sum(trial["duration_matches_200hz_frames"] for trial in screened),
                       table_3_agrees=(len(screened) == PAPER_RISES[subject] and hands == PAPER_HANDS[subject]),
                       status="included" if measured else "no_eligible_rises")
            audit.extend(screened)
            metrics.extend({key: value for key, value in trial.items() if key != "stress_curve_mpa"}
                           for trial in measured)
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / "participants.csv", participants)
    write_csv(output_dir / "rise_screen.csv", audit)
    write_csv(output_dir / "rise_metrics.csv", metrics)
    manifest = {"doi": DOI, "model": MODEL, "reference_csa_mm2": REFERENCE_AREA_MM2,
                "absolute_moment_subjects": sorted(ABSOLUTE_MOMENT_SUBJECTS),
                "native_frame_rate_hz": SOURCE_HZ, "interpolated_points_per_rise": N_POINTS,
                "filter_provenance": filtering, "participants": participants}
    (output_dir / "screen.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return participants


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results" / "data_v2_screen")
    parser.add_argument("--subjects", nargs="+", choices=SUBJECTS, default=SUBJECTS)
    parser.add_argument("--include-prosthesis", action="store_true")
    args = parser.parse_args()
    rows = run(args.data_dir, args.output_dir, args.subjects, args.include_prosthesis)
    for row in rows:
        print(row["subject"], row["segmentation"], row["status"], row["valid_rises"])


if __name__ == "__main__":
    main()

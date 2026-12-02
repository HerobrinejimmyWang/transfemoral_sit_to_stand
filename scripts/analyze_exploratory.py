"""Reproduce three exploratory checks alongside the locked tendon analysis."""

import argparse
import csv
from itertools import combinations, product
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from analyze_cohort import column, leave_one_out_prediction, plt, read_rises, rho
from sts_batch import (
    ABSOLUTE_MOMENT_SUBJECTS, MODEL, REFERENCE_AREA_MM2, ROOT, SOURCE_HZ, SUBJECTS,
    estimate_tendon, find_segment, load_segment, rise_matrix, screen_segment, write_csv,
)
from verify_native_segments import load_native, unit_evidence


FOCUS = ("TF02", "TF03")
GRAVITY = 9.81  # Visual3D BW normalization, checked against the plate export.
AREA_LOW, AREA_HIGH = 90, 150
PEAK_STRESS = "peak_stress_mpa"
WHOLE_SHARE = "mean_intact_foot_force_share_pct"
PEAK_SHARE = "share_at_total_foot_force_peak_pct"
IMPULSE_SHARE = "intact_impulse_share_pct"
LAG = "stress_minus_force_peak_ms"
CAPTURE = "peak_stress_at_force_peak_pct"
CURVES = {
    "intact_grf_bw": "Vertical GRF (BW)",
    "flexion_deg": "Knee flexion (deg)",
    "net_extension_nm_kg": "Net extension\nmoment (N·m/kg)",
    "external_flexion_nm_kg": "External GRF flexion\nmoment (N·m/kg)",
}
COLORS = {"TF02": "#176a86", "TF03": "#b34e22"}
SEGMENT = "LINK_MODEL_BASED"


def csv_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return row["subject"], int(row["repetition"])


def close(observed, expected, *, atol=1e-9, rtol=1e-10):
    np.testing.assert_allclose(observed, expected, atol=atol, rtol=rtol, equal_nan=False)


def vector(channels, prefix):
    return np.column_stack([channels[f"{prefix}_{axis}"] for axis in "XYZ"])


def export_vectors(archive, suffix, signals):
    """Read selected XYZ vectors from an author Visual3D text export."""
    member, = (name for name in archive.namelist() if name.endswith(suffix))
    with archive.open(member) as stream:
        headers = [stream.readline().decode("latin-1").rstrip("\r\n").split("\t") for _ in range(5)]
        fields = list(zip(headers[1], headers[2], headers[4]))
        indices = [fields.index((signal, kind, axis)) for signal, kind in signals for axis in "XYZ"]
        rows = np.loadtxt(stream, delimiter="\t", usecols=[0, *indices])
    np.testing.assert_array_equal(rows[:, 0], np.arange(1, len(rows) + 1))
    return rows[:, 1:].reshape(len(rows), len(signals), 3)


def audit_units(archive, secondary, subject, mass):
    evidence = unit_evidence(archive, secondary)
    peak_n = evidence["combined_force_plate_peak_n"]
    release_peak = evidence["secondary_mat_summed_foot_force_peak_in_release_units"]
    ratio = peak_n / release_peak
    candidates = {"N": 1.0, "BW": mass * GRAVITY}
    force_unit = min(candidates, key=lambda unit: abs(np.log(ratio / candidates[unit])))
    force_to_n = candidates[force_unit]
    close(ratio, force_to_n, rtol=0.005)
    p10, p50, p90 = evidence["projected_sagittal_power_to_published_knee_power_p10_p50_p90"]
    moment_candidates = {"N m": mass, "N m/kg": 1.0}
    moment_unit = min(moment_candidates, key=lambda unit: abs(np.log(p50 / moment_candidates[unit])))
    close(p50, moment_candidates[moment_unit], rtol=0.15)
    expected_unit = "N m" if subject in ABSOLUTE_MOMENT_SUBJECTS else "N m/kg"
    if moment_unit != expected_unit:
        raise ValueError(f"Power cross-check disagrees with locked moment units for {subject}")
    return {"subject": subject, "metadata_mass_kg": mass, "release_grf_unit": force_unit,
            "grf_release_to_n": force_to_n, "release_net_moment_unit": moment_unit,
            "plate_peak_n": peak_n, "mat_summed_foot_force_peak": release_peak,
            "plate_to_mat_peak_ratio": ratio, "power_ratio_p10": p10, "power_ratio_p50": p50,
            "power_ratio_p90": p90, "positive_power_samples": evidence["positive_power_samples"]}


def external_geometry(archive, secondary, unit, side):
    """Validate the laboratory frame and compute the GRF torque about two knee endpoints."""
    if side != "R":
        raise ValueError("The TF02/TF03 lab-axis and FP2 assignment was verified for right intact legs.")
    shank, thigh = f"{side}_shank_proximal_position", f"{side}_thigh_distal_position"
    joints = export_vectors(archive, "_segment_positions.txt", [(shank, SEGMENT), (thigh, SEGMENT)])
    markers = export_vectors(archive, "_target_filtered.txt", [(f"{side}TOE", "TARGET"), (f"{side}HEE", "TARGET")])
    clock = secondary["time"]
    close(clock, np.arange(1, len(clock) + 1) / SOURCE_HZ)
    if len(joints) != len(clock) or len(markers) != len(clock):
        raise ValueError("200 Hz position and secondary exports have different frame counts")

    plate = export_vectors(archive, "_force_cofp_freemoment.txt", [("FP2", "FORCE"), ("FP2", "COFP")])
    rate_ratio, remainder = divmod(len(plate), len(clock))
    if rate_ratio != 10 or remainder:
        raise ValueError("Expected ten force-plate samples per 200 Hz motion frame")
    plate = plate[::rate_ratio]
    cop = vector(secondary["intact_side"], "COP")
    grf = vector(secondary["intact_side"], "GRF") * unit["grf_release_to_n"]
    contact = (plate[:, 0, 2] > 50) & np.isfinite(cop).all(axis=1) & np.isfinite(plate).all(axis=(1, 2))
    if not contact.any():
        raise ValueError("No shared contact samples for laboratory axes and units check")
    grf_rmse = np.sqrt(np.mean((grf[contact] - plate[contact, 0]) ** 2, axis=0))
    cop_rmse = np.sqrt(np.mean((cop[contact] - plate[contact, 1]) ** 2, axis=0))
    toe_forward = np.nanmedian((markers[:, 0] - markers[:, 1])[contact], axis=0)
    if np.any(grf_rmse > 1.0) or np.any(cop_rmse > 0.002) or toe_forward[0] < 0.10:
        raise ValueError("Intact GRF/COP do not match signed lab-frame FP2, or +X is not forward")

    offset = cop[:, None, :] - joints
    # +X anterior and +Z up. Positive lab Y rotation moves the distal shank
    # posteriorly relative to the knee, so the lab Y component is flexion-positive.
    vertical_nm = -offset[:, :, 0] * grf[:, None, 2]
    fore_aft_nm = offset[:, :, 2] * grf[:, None, 0]
    total_nm = vertical_nm + fore_aft_nm
    valid = np.isfinite(total_nm).all(axis=1)
    close(total_nm[valid], np.cross(offset[valid], grf[valid, None, :])[:, :, 1])
    mass = unit["metadata_mass_kg"]
    return ({
        "external_flexion_nm_kg": total_nm[:, 0] / mass,
        "external_flexion_thigh_endpoint_nm_kg": total_nm[:, 1] / mass,
        "external_vertical_term_nm_kg": vertical_nm[:, 0] / mass,
        "external_fore_aft_term_nm_kg": fore_aft_nm[:, 0] / mass,
        "knee_anterior_to_cop_m": -offset[:, 0, 0],
        "knee_height_above_cop_m": -offset[:, 0, 2],
        "knee_endpoint_separation_m": np.linalg.norm(joints[:, 0] - joints[:, 1], axis=1),
    }, {
        "subject": unit["subject"], "clock_frames": len(clock), "fp2_contact_frames_checked": int(contact.sum()),
        "toe_minus_heel_lab_x_m": toe_forward[0],
        **{f"fp2_grf_rmse_{axis}_n": value for axis, value in zip("xyz", grf_rmse)},
        **{f"fp2_cop_rmse_{axis}_m": value for axis, value in zip("xyz", cop_rmse)},
    })


def measure_subject(data, subject, archive_path):
    audits, locked = screen_segment(data, subject, "intact")
    locked = {key(row): row for row in locked}
    mass = float(data["subject_info"]["weight_kg"])
    with ZipFile(archive_path) as archive:
        secondary = load_native(archive, subject, "secondary")
        units = audit_units(archive, secondary, subject, mass)
        geometry, geometry_check = ({}, {})
        if subject in FOCUS:
            geometry, geometry_check = external_geometry(archive, secondary, units,
                                                         data["subject_info"]["intact_side"])

    up = data["up"]
    count = len(audits)
    intact, prosthesis = up["intact_side"], up["prosthesis_side"]
    grf_factor = units["grf_release_to_n"] / (mass * GRAVITY)
    moment_factor = 1 / mass if units["release_net_moment_unit"] == "N m" else 1
    arrays = {"clock": rise_matrix(up["time"], count),
              "intact_grf_bw": grf_factor * rise_matrix(intact["GRF_Z"], count),
              "prosthesis_grf_bw": grf_factor * rise_matrix(prosthesis["GRF_Z"], count),
              "flexion_deg": -rise_matrix(intact["knee_angle_X"], count),
              "net_extension_nm_kg": moment_factor * rise_matrix(intact["knee_torque_X"], count)}
    rows, curves = [], []
    for i, audit in enumerate(audits):
        if not audit["eligible_knee_only"]:
            continue
        v = {name: array[:, i] for name, array in arrays.items()}
        clock = v["clock"]
        time = clock - clock[0]
        fi = v["intact_grf_bw"]
        total = fi + v["prosthesis_grf_bw"]
        finite_force = np.isfinite([fi, total]).all()
        impulse_i, impulse_sum = [np.trapezoid(y, time) if finite_force else np.nan for y in (fi, total)]
        flexion, moment = v["flexion_deg"], v["net_extension_nm_kg"]
        arm, _, tendon_force, stress = estimate_tendon(flexion, moment, mass)
        si = int(np.argmax(stress))
        row = {"subject": subject, "repetition": i + 1, "paired_eligible": audit["eligible"],
               "locked_exclusions": audit["exclusions"],
               "nonpositive_total_force_samples": audit["nonpositive_summed_grf_samples"],
               "min_total_force_bw": total.min(),
               "intact_vertical_impulse_bw_s": impulse_i, "bilateral_vertical_impulse_bw_s": impulse_sum,
               IMPULSE_SHARE: 100 * impulse_i / impulse_sum if impulse_sum > 0 else np.nan,
               WHOLE_SHARE: np.nan, PEAK_SHARE: np.nan, LAG: np.nan, CAPTURE: np.nan,
               "force_peak_source_s": np.nan, "stress_peak_source_s": clock[si],
               "stress_at_force_peak_mpa": np.nan, PEAK_STRESS: stress[si],
               "peak_tendon_force_n": tendon_force[si], "mass_kg": mass}
        if audit["eligible"]:
            gi = int(np.argmax(total))
            if stress[si] <= 0:
                raise ValueError(f"Peak stress must be positive to calculate capture for {key(row)}")
            row.update({WHOLE_SHARE: np.trapezoid(100 * fi / total, time) / time[-1],
                        PEAK_SHARE: 100 * fi[gi] / total[gi],
                        LAG: 1000 * (time[si] - time[gi]),
                        CAPTURE: 100 * stress[gi] / stress[si],
                        "force_peak_source_s": clock[gi], "stress_at_force_peak_mpa": stress[gi]})
            reference = locked[key(row)]
            for field in (WHOLE_SHARE, PEAK_SHARE, PEAK_STRESS):
                close(row[field], reference[field])
            close(row[LAG] / 1000, reference["stress_peak_minus_total_foot_force_peak_s"])
            close(row["peak_tendon_force_n"], reference["peak_force_n"])

            if subject in FOCUS:
                native_time = secondary["time"]
                start, stop = audit["source_start_frame"], audit["source_stop_frame"]
                close(clock[[0, -1]], native_time[[start, stop - 1]])
                # Compute the cross product at native frames before interpolating the resulting moment.
                v.update({field: np.interp(clock, native_time[start:stop], signal[start:stop])
                          for field, signal in geometry.items()})
                v.update({"net_extension_nm": moment * mass, "moment_arm_m": arm, "stress_mpa": stress})
                v["external_flexion_nm"] = v["external_flexion_nm_kg"] * mass
                curve = {field: values for field, values in v.items() if field != "clock"}
                curves.append({"subject": subject, "repetition": i + 1,
                               "relative_ms": 1000 * (clock - clock[gi]), "signals": curve,
                               "events": {"force_peak": gi, "stress_peak": si}, WHOLE_SHARE: row[WHOLE_SHARE]})
                if not np.isfinite([values[[gi, si]] for values in curve.values()]).all():
                    raise ValueError(f"Missing synchronized channels at an event for {key(row)}")
        rows.append(row)
    return audits, rows, curves, units, geometry_check


def verify_existing(screen_dir, cohort_dir, audits, paired):
    audit_fields = ("eligible", "eligible_knee_only", "nonpositive_summed_grf_samples", "exclusions")
    existing_audit = {key(row): row for row in csv_rows(screen_dir / "rise_screen.csv")
                      if row["segmentation"] == "intact"}
    if existing_audit.keys() != {key(row) for row in audits}:
        raise ValueError("Recomputed and archived screen rise identities differ")
    for row in audits:
        if any(str(row[field]) != existing_audit[key(row)][field] for field in audit_fields):
            raise ValueError(f"Archived and recomputed screen differ for {key(row)}")
    read_rises(screen_dir)  # Also validate model ID, units and archived participant counts.
    archived_rises = {key(row): row for row in csv_rows(screen_dir / "rise_metrics.csv")
                      if row["segmentation"] == "intact"}
    if archived_rises.keys() != {key(row) for row in paired}:
        raise ValueError("Recomputed and archived paired rise identities differ")
    errors = {}
    for field in (WHOLE_SHARE, PEAK_SHARE, PEAK_STRESS, LAG, "peak_tendon_force_n"):
        source_field = {LAG: "stress_peak_minus_total_foot_force_peak_s",
                        "peak_tendon_force_n": "peak_force_n"}.get(field, field)
        archived = np.array([float(archived_rises[key(row)][source_field]) for row in paired])
        if field == LAG:
            archived *= 1000
        current = column(paired, field)
        close(current, archived)
        errors[field] = float(np.max(np.abs(current - archived)))

    archived_means = {row["subject"]: row for row in csv_rows(cohort_dir / "participant_means.csv")}
    means = participant_rows(paired)
    if archived_means.keys() != {row["subject"] for row in means}:
        raise ValueError("Recomputed and archived participants differ")
    for row in means:
        previous = archived_means[row["subject"]]
        close([row[field] for field in ("rises", WHOLE_SHARE, PEAK_SHARE, PEAK_STRESS)],
              [float(previous[field]) for field in ("rises", WHOLE_SHARE, PEAK_SHARE, PEAK_STRESS)])
    return errors


def by_subject(rows):
    return [(subject, [row for row in rows if row["subject"] == subject])
            for subject in sorted({row["subject"] for row in rows})]


def participant_rows(rows):
    return [{"subject": subject, "rises": len(group),
             **{field: np.mean(column(group, field)) for field in
                (WHOLE_SHARE, PEAK_SHARE, IMPULSE_SHARE, PEAK_STRESS, "peak_tendon_force_n")}}
            for subject, group in by_subject(rows)]


def distribution(rows, label, field):
    values = column(rows, field)
    low, q1, median, q3, high = np.quantile(values, [0, 0.25, 0.50, 0.75, 1])
    return {"group": label, "metric": field, "rises": len(values), "min": low, "q1": q1,
            "median": median, "q3": q3, "max": high, "mean": np.mean(values),
            "sd": np.std(values, ddof=1) if len(values) > 1 else np.nan}


def summarize_timing(paired):
    return [
        {**distribution(group, label, field),
         "participants": len(by_subject(group)),
         "stress_peak_before": int(np.count_nonzero(column(group, LAG) < 0)),
         "stress_peak_same_sample": int(np.count_nonzero(column(group, LAG) == 0)),
         "stress_peak_after": int(np.count_nonzero(column(group, LAG) > 0))}
        for label, group in [("pooled_rises", paired), *by_subject(paired)] for field in (LAG, CAPTURE)
    ]


def magnitude_results(knee, paired, cohort_dir):
    samples = {"matched_paired": paired, "all_knee_eligible": knee}
    means, comparisons = [], []
    archived = {row["comparison"]: row for row in csv_rows(cohort_dir / "associations.csv")
                if row["sample"] == "all"}
    definitions = {WHOLE_SHARE: "whole_rise", PEAK_SHARE: "at_total_force_peak", IMPULSE_SHARE: "impulse"}
    for sample, rows in samples.items():
        matched = sample == "matched_paired"
        participants = participant_rows(rows)
        for row in participants:
            if not matched:
                row.update({WHOLE_SHARE: None, PEAK_SHARE: None})
            means.append({"sample": sample, **row,
                          "impulse_minus_whole_share_pp": row[IMPULSE_SHARE] - row[WHOLE_SHARE] if matched else None})
        y = column(participants, PEAK_STRESS)
        for field in definitions if matched else (IMPULSE_SHARE,):
            x = column(participants, field)
            if not np.isfinite(x).all():
                raise ValueError(f"Missing exposure for {sample}: {field}")
            association = rho(x, y)
            fit_error, baseline_error = leave_one_out_prediction(x, y)
            name = definitions[field]
            comparisons.append({"sample": sample, "exposure": field, "rises": len(rows),
                                "participants": len(y), "spearman_rho": association,
                                "lopo_linear_rmse_mpa": fit_error, "lopo_training_mean_rmse_mpa": baseline_error})
            if matched and name in archived:
                past = archived[name]
                close([association, fit_error, baseline_error],
                      [float(past[f]) for f in ("spearman_rho", "share_model_rmse_mpa", "mean_only_rmse_mpa")])
    return means, comparisons


def area_results(paired, cohort_dir):
    means = participant_rows(paired)
    archived = {row["subject"]: row for row in csv_rows(cohort_dir / "participant_means.csv")}
    spans = []
    for row in sorted(means, key=lambda row: row[PEAK_STRESS], reverse=True):
        force = row["peak_tendon_force_n"]
        low, reference, high = (force / area for area in (AREA_HIGH, REFERENCE_AREA_MM2, AREA_LOW))
        close([low, reference, high], [float(archived[row["subject"]][field]) for field in
                                     ("peak_with_150_mm2_mpa", PEAK_STRESS, "peak_with_90_mm2_mpa")])
        spans.append({"subject": row["subject"], "rises": row["rises"], "mean_peak_force_n": force,
                      "stress_at_150_mm2_mpa": low, "stress_at_120_mm2_mpa": reference,
                      "stress_at_90_mm2_mpa": high, "reference_rank": len(spans) + 1})
    force = column(spans, "mean_peak_force_n")
    # Every pairwise stress difference is monotone in each of its two areas.
    # Assigning all others opposite extremes also attains each person's best/worst rank.
    endpoint_stress = force / np.array(list(product((AREA_LOW, AREA_HIGH), repeat=len(spans))))
    ranks = 1 + (endpoint_stress[:, None, :] > endpoint_stress[:, :, None]).sum(axis=-1)
    for i, span in enumerate(spans):
        span.update(best_rank=int(ranks[:, i].min()), worst_rank=int(ranks[:, i].max()))
    pairs = []
    for i, j in combinations(range(len(spans)), 2):
        diff = endpoint_stress[:, i] - endpoint_stress[:, j]
        lo, hi = diff.min(), diff.max()
        status = "robust" if lo > 0 else "reversible" if lo < 0 < hi else "tie_possible"
        pairs.append({"higher_at_120_mm2": spans[i]["subject"], "lower_at_120_mm2": spans[j]["subject"],
                      "min_stress_difference_mpa": lo, "max_stress_difference_mpa": hi,
                      "status": status})
    return spans, pairs


def write_mechanics(output, curves):
    event_rows = []
    samples = []
    for curve in curves:
        common = {field: curve[field] for field in ("subject", "repetition", WHOLE_SHARE)}
        for event, i in curve["events"].items():
            event_rows.append({**common, "event": event, "time_from_force_peak_ms": curve["relative_ms"][i],
                               **{field: values[i] for field, values in curve["signals"].items()}})
        for i, relative_ms in enumerate(curve["relative_ms"]):
            samples.append({"subject": curve["subject"], "repetition": curve["repetition"],
                            "time_from_force_peak_ms": relative_ms,
                            **{field: values[i] for field, values in curve["signals"].items()}})
    write_csv(output / "mechanics_events.csv", event_rows)
    write_csv(output / "mechanics_aligned_rises.csv", samples)

    means, trajectories = [], []
    fig, axes = plt.subplots(4, 2, figsize=(10, 9), sharex=True, sharey="row", layout="constrained")
    for j, (subject, group) in enumerate(by_subject(curves)):
        color = COLORS[subject]
        # Average only where all of this participant's rises have temporal support.
        start = max(row["relative_ms"][0] for row in group)
        stop = min(row["relative_ms"][-1] for row in group)
        grid = np.arange(np.ceil(start / 5) * 5, stop + 1e-9, 5)
        fields = list(group[0]["signals"])
        aligned = {}
        for field in fields:
            traces = [np.interp(grid, row["relative_ms"], row["signals"][field]) for row in group]
            aligned[field] = np.mean(traces, axis=0)
        trajectories.extend({"subject": subject, "rises": len(group), "time_from_force_peak_ms": ms,
                             **{field: values[i] for field, values in aligned.items()}}
                            for i, ms in enumerate(grid))
        for event in ("force_peak", "stress_peak"):
            rows = [r for r in event_rows if r["subject"] == subject and r["event"] == event]
            means.append({"subject": subject, "event": event, "rises": len(rows),
                          **{f"mean_{field}": np.mean(column(rows, field)) for field in
                             ("time_from_force_peak_ms", WHOLE_SHARE, *fields)}})

        for i, (field, label) in enumerate(CURVES.items()):
            ax = axes[i, j]
            for row in group:
                ax.plot(row["relative_ms"], row["signals"][field], color=color, alpha=0.24, lw=0.8)
            ax.plot(grid, aligned[field], color=color, lw=2.4, label="Participant mean")
            ax.axvline(0, color="#4f5661", lw=0.8, ls="--")
            style(ax)
            if j == 0:
                ax.set_ylabel(label)
        axes[0, j].set_title(f"{subject}  |  {len(group)} rises", loc="left")
        axes[-1, j].set_xlabel("Time from bilateral foot-force peak (ms)")
    fig.suptitle("Intact-limb mechanics aligned at peak bilateral foot force", fontsize=14)
    fig.supxlabel("Thin traces show individual rises. Bold traces show means where all rises overlap.", fontsize=9)
    save(fig, output / "mechanics_force_peak_aligned.png")
    write_csv(output / "mechanics_participant_events.csv", means)
    write_csv(output / "mechanics_aligned_means.csv", trajectories)


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e1e7ec", linewidth=0.65)
    ax.set_axisbelow(True)


def save(fig, path):
    fig.savefig(path, dpi=220, facecolor="white")
    plt.close(fig)


def plot_timing(path, paired, means):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), layout="constrained")
    groups = by_subject(paired)
    for ax, field, label, line in zip(
            axes[:2], (LAG, CAPTURE), ("Stress peak − force peak (ms)", "Fraction of peak stress (%)"), (0, 100)):
        for i, (_, rows) in enumerate(groups):
            values = column(rows, field)
            offsets = np.linspace(-0.16, 0.16, len(rows))
            ax.scatter(values, i + offsets, s=22, alpha=0.62, color="#547b95", edgecolors="none")
            ax.scatter(np.median(values), i, marker="D", s=43, color="#182f43", edgecolors="white", zorder=4)
        ax.set_yticks(range(len(groups)), [f"{s}  ({len(rows)})" for s, rows in groups])
        ax.invert_yaxis()
        ax.axvline(line, color="#4f5661", ls="--", lw=0.8)
        ax.set_xlabel(label)
        style(ax)
    axes[0].set_title("Timing by rise", loc="left")
    axes[1].set_title("Stress captured at force peak", loc="left")
    ax = axes[2]
    ax.scatter(column(means, WHOLE_SHARE), column(means, PEAK_STRESS), s=44,
               marker="D", color="#182f43", edgecolors="white", zorder=4)
    for row in means:
        ax.annotate(row["subject"], (row[WHOLE_SHARE], row[PEAK_STRESS]), textcoords="offset points",
                    xytext=(-7, -1 if row["subject"] == "TF01" else 6), ha="right", fontsize=8)
    ax.set_title("Peak magnitude by participant", loc="left")
    ax.set_xlabel("Whole-rise intact-foot share (%)")
    ax.set_ylabel("Mean peak modeled stress (MPa)")
    ax.margins(x=0.18, y=0.12)
    style(ax)
    fig.supxlabel("Left and center show individual rises and median diamonds. Right shows participant means.",
                  fontsize=9)
    save(fig, path)


def plot_area(path, spans):
    fig, ax = plt.subplots(figsize=(7.4, 4.5), layout="constrained")
    for i, row in enumerate(spans):
        low, ref, high = (row[f"stress_at_{area}_mm2_mpa"] for area in (150, 120, 90))
        ax.hlines(i, low, high, color="#466f86", lw=2.5)
        ax.scatter([low, high], [i, i], marker="|", s=95, color="#466f86")
        ax.scatter(ref, i, s=45, color="#173a50", zorder=3)
        ax.annotate(f"Rank {row['best_rank']}–{row['worst_rank']}", (high, i),
                    xytext=(9, 0), textcoords="offset points", va="center", fontsize=9)
    ax.set_yticks(range(len(spans)), [row["subject"] for row in spans])
    ax.invert_yaxis()
    ax.set_xlim(right=max(column(spans, "stress_at_90_mm2_mpa")) + 7)
    ax.set_xlabel("Participant mean peak modeled stress (MPa)")
    ax.set_title("Independent tendon area scenarios", loc="left", fontsize=14)
    fig.supxlabel("Dots show 120 mm². Line endpoints show 150 and 90 mm².", fontsize=9)
    style(ax)
    save(fig, path)


def run(data_dir, screen_dir, cohort_dir, output):
    if (output.resolve() == ROOT.resolve() or
            any(output.resolve().is_relative_to(path.resolve()) for path in
                (data_dir, screen_dir, cohort_dir, ROOT / "data", ROOT / "paper", ROOT / "scripts",
                 ROOT / "results" / "data_v2_screen", ROOT / "results" / "cohort_model"))):
        raise ValueError("Choose a separate exploratory output directory.")
    audits, knee, curves, units, geometry = [], [], [], [], []
    for subject in SUBJECTS:
        path = find_segment(data_dir, subject, "intact")
        if path is None:
            continue
        data = load_segment(path, subject, "intact")
        archive = data_dir / "figshare_v2" / f"{subject}_MATLAB.zip"
        a, rows, c, unit, g = measure_subject(data, subject, archive)
        audits.extend(a)
        knee.extend(rows)
        curves.extend(c)
        units.append(unit)
        if g:
            geometry.append(g)
    paired = [row for row in knee if row["paired_eligible"]]
    close([len(audits), len(knee), len(paired), len(by_subject(paired))], [70, 53, 48, 6])
    errors = verify_existing(screen_dir, cohort_dir, audits, paired)
    timing = summarize_timing(paired)
    means, magnitude = magnitude_results(knee, paired, cohort_dir)
    spans, pairs = area_results(paired, cohort_dir)
    comparison = []
    for row in knee:
        comparison.append({**row, "impulse_minus_whole_share_pp": row[IMPULSE_SHARE] - row[WHOLE_SHARE]})

    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "rise_timing.csv", paired)
    write_csv(output / "timing_summary.csv", timing)
    write_csv(output / "share_robustness_rises.csv", comparison)
    matched = [row for row in comparison if row["paired_eligible"]]
    share_summary = [distribution(group, sample, field)
                     for sample, group in (("matched_paired", matched), ("all_knee_eligible", comparison))
                     for field in ((WHOLE_SHARE, IMPULSE_SHARE, "impulse_minus_whole_share_pp")
                                   if sample == "matched_paired" else (IMPULSE_SHARE,))]
    write_csv(output / "share_robustness_summary.csv", share_summary)
    write_csv(output / "share_participant_means.csv", means)
    write_csv(output / "magnitude_prediction.csv", magnitude)
    write_csv(output / "unit_verification.csv", units)
    write_csv(output / "geometry_verification.csv", geometry)
    write_csv(output / "csa_stress_bounds.csv", spans)
    write_csv(output / "csa_pairwise_ranks.csv", pairs)
    write_mechanics(output, curves)
    plot_timing(output / "timing_and_magnitude.png", paired, participant_rows(paired))
    plot_area(output / "csa_stress_bounds.png", spans)
    receipt = {
        "locked_model": MODEL, "released_rises": len(audits), "knee_eligible_rises": len(knee),
        "paired_rises": len(paired), "paired_participants": len(by_subject(paired)),
        "max_absolute_difference_vs_archived_rise_metrics": errors,
        "participant_means_and_locked_prediction_reproduced": True,
        "unit_audit_archives": len(units), "geometry_audit_participants": [r["subject"] for r in geometry],
        "csa_independent_endpoint_assignments": 2 ** len(spans),
        "csa_robust_pairs": sum(row["status"] == "robust" for row in pairs),
        "csa_reversible_pairs": sum(row["status"] == "reversible" for row in pairs),
    }
    (output / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--screen-dir", type=Path, default=ROOT / "results" / "data_v2_screen")
    parser.add_argument("--cohort-dir", type=Path, default=ROOT / "results" / "cohort_model")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results" / "exploratory")
    args = parser.parse_args()
    print(json.dumps(run(args.data_dir, args.screen_dir, args.cohort_dir, args.output_dir), indent=2))


if __name__ == "__main__":
    main()

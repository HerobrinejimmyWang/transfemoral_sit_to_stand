"""Recompute the 8 Hz filter and unpadded intact-knee slices from full v2 archives."""

import argparse
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.io import loadmat
from scipy.signal import butter, filtfilt

from sts_batch import N_POINTS, ROOT, SOURCE_HZ, SUBJECTS, find_segment, load_segment


KNEE_CHANNELS = ("knee_angle_X", "knee_torque_X")
TOLERANCE = 1e-8


def load_native(archive, subject, stage):
    member = next(name for name in archive.namelist() if name.endswith(f"/{subject}_STS_01_{stage}.mat"))
    return loadmat(io.BytesIO(archive.read(member)), simplify_cells=True)[f"data_{stage}"]


def max_error(observed, expected):
    np.testing.assert_allclose(observed, expected, atol=TOLERANCE, rtol=0, equal_nan=False)
    return float(np.max(np.abs(observed - expected)))


def unit_evidence(archive, secondary):
    # Sagittal M times angular velocity approximates the full 3D joint power.
    intact = secondary["intact_side"]
    angular_velocity = np.deg2rad(np.gradient(intact["knee_angle_X"], secondary["time"]))
    projected_power = intact["knee_torque_X"] * angular_velocity
    power = intact["knee_power"]
    positive = (power > 0.4) & (projected_power > 0)
    ratio = projected_power[positive] / power[positive]
    ratios = np.percentile(ratio, (10, 50, 90)).tolist() if ratio.size else None

    member = next(name for name in archive.namelist() if name.endswith("01.c3d_force_cofp_freemoment.txt"))
    with archive.open(member) as stream:
        header = [stream.readline().decode("latin-1").rstrip("\r\n").split("\t") for _ in range(5)]
        plate_z = next(i for i, entry in enumerate(zip(header[1], header[2], header[4]))
                       if entry == ("FS1_1", "FORCE", "Z"))
        combined_plate_force_n = np.loadtxt(stream, delimiter="\t", usecols=plate_z)
    summed_foot_force = intact["GRF_Z"] + secondary["prosthesis_side"]["GRF_Z"]
    return {
        "projected_sagittal_power_to_published_knee_power_p10_p50_p90": ratios,
        "positive_power_samples": int(ratio.size),
        "combined_force_plate_peak_n": float(np.nanmax(combined_plate_force_n)),
        "secondary_mat_summed_foot_force_peak_in_release_units": float(np.nanmax(summed_foot_force)),
    }


def verify_subject(data_dir, path, subject):
    with ZipFile(data_dir / "figshare_v2" / f"{subject}_MATLAB.zip") as archive:
        secondary = load_native(archive, subject, "secondary")
        filtered = load_native(archive, subject, "filtered")
        units = unit_evidence(archive, secondary)
    b, a = butter(2, 8, fs=SOURCE_HZ)
    filter_error = {}
    for channel in KNEE_CHANNELS:
        recomputed = filtfilt(b, a, secondary["intact_side"][channel], padlen=6)
        filter_error[channel] = max_error(filtered["intact_side"][channel], recomputed)

    data = load_segment(path, subject, "intact")
    info = data["segmentation_info"]
    rise = data["up"]
    count = int(info["n_reps_included"]["up"])
    starts, stops = np.asarray(info["index_zoomed"]["up"], dtype=int).reshape(2, count)
    hands = set(np.atleast_1d(info["reps_with_nans"]["up"]["hands"]).astype(int))
    segments = {"time": rise["time"], **{channel: rise["intact_side"][channel] for channel in KNEE_CHANNELS}}
    native = {"time": filtered["time"], **filtered["intact_side"]}
    segment_error = {key: None for key in segments}
    for i, (start, stop) in enumerate(zip(starts, stops)):
        frame = np.arange(stop - start)
        phase = np.linspace(0, frame[-1], N_POINTS)
        for channel, segmented in segments.items():
            values = np.asarray(segmented).reshape(N_POINTS, count)[:, i]
            if channel == "knee_torque_X" and i + 1 in hands:
                if not np.isnan(values).all():
                    raise ValueError(f"{subject} rise {i + 1} is missing the published torque mask")
                continue
            expected = PchipInterpolator(frame, native[channel][start:stop])(phase)
            segment_error[channel] = max(segment_error[channel] or 0, max_error(values, expected))
    return {"subject": subject, "status": "verified", "rises": count, "torque_masked_rises": len(hands),
            "kinetic_unit_evidence": units,
            "max_filter_absolute_error": filter_error, "max_resampling_absolute_error": segment_error}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "data_v2_screen" / "native_verification.json")
    parser.add_argument("--subjects", nargs="+", choices=SUBJECTS, default=SUBJECTS)
    args = parser.parse_args()
    rows = []
    for subject in args.subjects:
        path = find_segment(args.data_dir, subject, "intact")
        archive = args.data_dir / "figshare_v2" / f"{subject}_MATLAB.zip"
        if path is None or not archive.is_file():
            row = {"subject": subject, "status": "missing_input"}
        else:
            row = verify_subject(args.data_dir, path, subject)
        rows.append(row)
        print(subject, row["status"], row.get("rises", ""), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"cutoff_hz": 8, "source_hz": SOURCE_HZ,
                                       "absolute_tolerance_in_channel_units": TOLERANCE,
                                       "participants": rows}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

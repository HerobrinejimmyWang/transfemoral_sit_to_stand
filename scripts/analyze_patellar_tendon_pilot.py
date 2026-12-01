"""Estimate reference-geometry patellar tendon stress in the local TF03 pilot."""
import argparse
import csv
from pathlib import Path

import matplotlib
import numpy as np
from sts_batch import ROOT, find_segment, load_segment, screen_segment

matplotlib.use("Agg")
import matplotlib.pyplot as plt

LEGACY_COLUMNS = (
    "segmentation", "repetition", "mass_kg", "mean_intact_foot_force_share_pct",
    "peak_stress_mpa", "peak_with_paper_mass_mpa", "peak_with_100_mm2_mpa",
    "peak_with_140_mm2_mpa", "peak_with_constant_50_mm_arm_mpa", "peak_phase_pct",
    "peak_flexion_deg", "peak_moment_arm_mm", "flexion_min_deg", "flexion_max_deg",
)


def analyze(segmentation, data_dir=ROOT / "data"):
    path = find_segment(data_dir, "TF03", segmentation)
    if path is None:
        raise FileNotFoundError(f"TF03 {segmentation} zoom00 file in {data_dir}")
    data = load_segment(path, "TF03", segmentation)
    _, metrics = screen_segment(data, "TF03", segmentation)
    rows = [{key: trial[key] for key in LEGACY_COLUMNS} for trial in metrics]
    return rows, np.asarray([trial["stress_curve_mpa"] for trial in metrics])


def plot(rows, curves, output):
    plt.rcParams.update({
        "font.family": "Times New Roman", "font.size": 12, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, axes = plt.subplots(1, 2, figsize=(7.02, 2.05))
    phase = np.linspace(0, 100, curves.shape[1])
    time_ax, share_ax = axes
    for curve in curves:
        time_ax.plot(phase, curve, color="#a8c1ca", lw=0.8)
    time_ax.plot(phase, curves.mean(axis=0), color="#16596d", lw=1.8)
    time_ax.set(xlim=(0, 100), ylim=(0, 32), xticks=[0, 25, 50, 75, 100],
                yticks=[0, 10, 20, 30], xlabel="Rise completion (%)",
                ylabel="Estimated stress (MPa)")
    time_ax.set_title("(a) Stress during each rise", loc="left", pad=4)
    share_ax.scatter([r["mean_intact_foot_force_share_pct"] for r in rows],
                     [r["peak_stress_mpa"] for r in rows],
                     color="#16596d", s=24)
    share_ax.set(xlim=(75, 90), xticks=[75, 80, 85, 90], xlabel="Mean intact foot-force share (%)",
                 ylabel="Peak stress (MPa)")
    share_ax.set_title("(b) TF03 pilot (6 rises)", loc="left", pad=4)
    for ax in axes:
        ax.grid(axis="y", color="#dbe3e7", lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, pad=2)
    fig.subplots_adjust(left=0.084, right=0.974, bottom=0.25, top=0.83, wspace=0.39)
    fig.savefig(output / "patellar_tendon_pilot.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results" / "pilot_patellar_tendon")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows, curves = analyze("intact", args.data_dir)
    alternate, _ = analyze("prosthesis", args.data_dir)
    with (args.output_dir / "TF03_patellar_tendon_trials.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows + alternate)
    plot(rows, curves, args.output_dir)
    for result in (rows, alternate):
        print(result[0]["segmentation"], len(result))
        for key in list(result[0])[3:]:
            values = np.array([r[key] for r in result])
            print(f"{key}: {values.mean():.3f} +/- {values.std(ddof=1):.3f}; "
                  f"range {values.min():.3f} to {values.max():.3f}")


if __name__ == "__main__":
    main()


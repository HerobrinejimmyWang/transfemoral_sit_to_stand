"""Estimate reference-geometry patellar tendon stress in the local TF03 pilot."""
import csv
from pathlib import Path

import matplotlib
import numpy as np
from scipy.io import loadmat

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT = Path(__file__).resolve().parents[1]
DATA = PROJECT / "data" / "TF03_MATLAB" / "TF03_05_segmented"
OUTPUT = PROJECT / "results" / "pilot_patellar_tendon"
REFERENCE_AREA_MM2 = 120.0
TABLE_MASS_KG = 88.64


def analyze(segmentation):
    path = DATA / f"TF03_STS_01_{segmentation}_seg_zoom00.mat"
    data = loadmat(path, simplify_cells=True)["data"]
    rise = data["up"]
    limb = rise["intact_side"]
    mass = float(data["subject_info"]["weight_kg"])
    hand_ids = np.atleast_1d(data["segmentation_info"]["reps_with_nans"]["up"]["hands"])
    rows, curves = [], []
    for i, time in enumerate(rise["time"].T):
        moment = limb["knee_torque_X"][:, i]
        flexion = -limb["knee_angle_X"][:, i]
        intact_force = limb["GRF_Z"][:, i]
        total_force = intact_force + rise["prosthesis_side"]["GRF_Z"][:, i]
        if i + 1 in hand_ids or not np.isfinite(
            [time, moment, flexion, intact_force, total_force]
        ).all():
            continue
        if np.any(total_force <= 0) or np.any(np.diff(time) <= 0):
            continue
        phase = 100 * (time - time[0]) / (time[-1] - time[0])
        share = 100 * intact_force / total_force
        mean_share = np.trapezoid(share, time) / (time[-1] - time[0])
        # Herzog & Read polynomial as reproduced by Vermeulen et al., Appendix 1.
        theta = np.clip(flexion, 0, 100)
        moment_arm_m = (4.71 + theta * (0.042 + theta * (-0.000896 + 0.00000447 * theta))) / 100
        force_n = np.maximum(moment, 0) * mass / moment_arm_m
        stress_mpa = force_n / REFERENCE_AREA_MM2
        peak = int(np.argmax(stress_mpa))
        curves.append(np.interp(np.linspace(0, 100, 1001), phase, stress_mpa))
        rows.append({
            "segmentation": segmentation,
            "repetition": i + 1,
            "mass_kg": mass,
            "mean_intact_foot_force_share_pct": mean_share,
            "peak_stress_mpa": stress_mpa[peak],
            "peak_with_paper_mass_mpa": stress_mpa[peak] * TABLE_MASS_KG / mass,
            "peak_with_100_mm2_mpa": force_n[peak] / 100,
            "peak_with_140_mm2_mpa": force_n[peak] / 140,
            "peak_with_constant_50_mm_arm_mpa": np.maximum(moment, 0).max() * mass / 0.05 / REFERENCE_AREA_MM2,
            "peak_phase_pct": phase[peak],
            "peak_flexion_deg": flexion[peak],
            "peak_moment_arm_mm": moment_arm_m[peak] * 1000,
            "flexion_min_deg": flexion.min(),
            "flexion_max_deg": flexion.max(),
        })
    return rows, np.asarray(curves)


def plot(rows, curves):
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
    fig.savefig(OUTPUT / "patellar_tendon_pilot.pdf")
    plt.close(fig)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    rows, curves = analyze("intact")
    alternate, _ = analyze("prosthesis")
    with (OUTPUT / "TF03_patellar_tendon_trials.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows + alternate)
    plot(rows, curves)
    for result in (rows, alternate):
        print(result[0]["segmentation"], len(result))
        for key in list(result[0])[3:]:
            values = np.array([r[key] for r in result])
            print(f"{key}: {values.mean():.3f} +/- {values.std(ddof=1):.3f}; "
                  f"range {values.min():.3f} to {values.max():.3f}")


if __name__ == "__main__":
    main()


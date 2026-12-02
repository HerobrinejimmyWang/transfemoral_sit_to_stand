"""Evaluate intact-foot support share against the reference tendon-stress model."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import rankdata, spearmanr

from sts_batch import ABSOLUTE_MOMENT_SUBJECTS, MODEL, REFERENCE_AREA_MM2, ROOT, write_csv


SHARES = {
    "whole_rise": "mean_intact_foot_force_share_pct",
    "at_total_force_peak": "share_at_total_foot_force_peak_pct",
}
STRESS = "peak_stress_mpa"
MODEL_OUTCOMES = {
    "reference": STRESS,
    "area_90_mm2": "peak_with_90_mm2_mpa",
    "area_150_mm2": "peak_with_150_mm2_mpa",
    "fixed_arm_50_mm": "peak_with_constant_50_mm_arm_mpa",
    "data_descriptor_mass": "peak_with_paper_mass_mpa",
    "mass_normalized_tendon_force": "peak_force_n_kg",
}
LAG = "stress_peak_minus_total_foot_force_peak_s"
FIELDS = (*SHARES.values(), *MODEL_OUTCOMES.values(), LAG, "duration_s", "peak_phase_pct",
          "peak_flexion_deg", "peak_moment_arm_mm", "knee_extension_moment_at_stress_peak_nm")


def read_rises(screen_dir):
    manifest = json.loads((screen_dir / "screen.json").read_text(encoding="utf-8"))
    if (manifest["model"] != MODEL or manifest["reference_csa_mm2"] != REFERENCE_AREA_MM2
            or manifest.get("absolute_moment_subjects") != sorted(ABSOLUTE_MOMENT_SUBJECTS)):
        raise ValueError("Rerun sts_batch.py to generate metrics with the current tendon model.")
    expected = {row["subject"]: row["valid_rises"] for row in manifest["participants"]
                if row["segmentation"] == "intact" and row["valid_rises"]}
    with (screen_dir / "rise_metrics.csv").open(encoding="utf-8", newline="") as stream:
        source = [row for row in csv.DictReader(stream) if row["segmentation"] == "intact"]
    if Counter(row["subject"] for row in source) != expected:
        raise ValueError("Rise counts differ from screen.json. Regenerate the batch results.")
    seen = set()
    rises = []
    for row in source:
        subject = row["subject"]
        key = (subject, int(row["repetition"]))
        unit = "N m" if subject in ABSOLUTE_MOMENT_SUBJECTS else "N m/kg"
        if key in seen or row.get("source_knee_moment_unit") != unit:
            raise ValueError(f"Duplicate rise or incompatible knee moment unit: {key}")
        seen.add(key)
        values = {field: float(row[field]) for field in FIELDS}
        if not np.isfinite(list(values.values())).all():
            raise ValueError(f"Nonfinite model input for {key}")
        rises.append({"subject": subject, **values})
    return rises


def participant_means(rises):
    grouped = defaultdict(list)
    for row in rises:
        grouped[row["subject"]].append(row)
    return [
        {"subject": subject, "rises": len(rows),
         **{field: np.mean([row[field] for row in rows]) for field in FIELDS}}
        for subject, rows in sorted(grouped.items())
    ]


def column(rows, field):
    return np.array([row[field] for row in rows])


def rho(x, y):
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    return float(spearmanr(x, y).statistic)


def leave_one_out_prediction(x, y):
    """Fit on participant means and predict each held-out participant once."""
    predicted, intercept_only = [], []
    for i in range(len(y)):
        train = np.arange(len(y)) != i
        x_centered = x[train] - x[train].mean()
        variance = x_centered @ x_centered
        if variance == 0:
            return None, None
        baseline = y[train].mean()
        slope = (x_centered @ (y[train] - baseline)) / variance
        predicted.append(baseline + slope * (x[i] - x[train].mean()))
        intercept_only.append(baseline)
    return (float(np.sqrt(np.mean((y - predicted) ** 2))),
            float(np.sqrt(np.mean((y - intercept_only) ** 2))))


def associations(means):
    y = column(means, STRESS)
    rows = []
    mass_normalized_exports = np.array([row["subject"] not in ABSOLUTE_MOMENT_SUBJECTS for row in means])
    for name, field in SHARES.items():
        x = column(means, field)
        fit_rmse, baseline_rmse = leave_one_out_prediction(x, y)
        rows.append({"comparison": name, "sample": "all", "participants": len(means),
                     "spearman_rho": rho(x, y), "share_model_rmse_mpa": fit_rmse,
                     "mean_only_rmse_mpa": baseline_rmse})
        subsets = [(f"omit_{row['subject']}", np.arange(len(y)) != i) for i, row in enumerate(means)]
        if 3 <= mass_normalized_exports.sum() < len(means):
            subsets.append(("omit_absolute_moment_exports", mass_normalized_exports))
        for sample, keep in subsets:
            rows.append({"comparison": name, "sample": sample, "participants": int(keep.sum()),
                         "spearman_rho": rho(x[keep], y[keep]), "share_model_rmse_mpa": None,
                         "mean_only_rmse_mpa": None})
    return rows


def model_sensitivity(means):
    reference_ranks = rankdata(column(means, STRESS))
    rows = []
    for scenario, field in MODEL_OUTCOMES.items():
        values = column(means, field)
        rows.append({
            "scenario": scenario, "unit": "N/kg" if scenario == "mass_normalized_tendon_force" else "MPa",
            "mean": values.mean(), "min_participant_mean": values.min(), "max_participant_mean": values.max(),
            "spearman_vs_reference": rho(reference_ranks, values),
            "same_participant_ranks": bool(np.array_equal(reference_ranks, rankdata(values))),
            **{f"{name}_spearman_rho": rho(column(means, share), values) for name, share in SHARES.items()},
        })
    return rows


def plot_associations(path, rises, means, comparisons):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharex=True, sharey=True, layout="constrained")
    titles = ("A   Whole-rise mean share", "B   Share at peak combined foot force")
    for ax, title, (name, field) in zip(axes, titles, SHARES.items()):
        ax.scatter(column(rises, field), column(rises, STRESS), s=19, color="#7893aa",
                   alpha=0.5, edgecolors="none", label="Individual rise")
        ax.scatter(column(means, field), column(means, STRESS), s=54, marker="D",
                   color="#133e5a", edgecolors="white", linewidths=0.8,
                   label="Participant mean", zorder=3)
        result = next(row for row in comparisons if row["comparison"] == name and row["sample"] == "all")
        value = result["spearman_rho"]
        annotation = f"Spearman ρ = {value:+.2f}" if value is not None else "Spearman ρ undefined"
        ax.text(0.03, 0.95, annotation, transform=ax.transAxes, va="top", color="#133e5a")
        ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
        ax.set_xlabel("Intact-foot share of vertical force (%)")
        ax.grid(axis="y", color="#dce4e9")
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.margins(y=0.18)
    axes[0].set_ylabel("Estimated peak tendon stress (MPa)")
    for row in means:
        if row["subject"] in ("TF02", "TF03"):
            axes[0].annotate(row["subject"], (row[SHARES["whole_rise"]], row[STRESS]),
                             xytext=(-12, -7), textcoords="offset points", ha="right",
                             va="center", fontsize=9, color="#133e5a")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=2, frameon=False)
    fig.savefig(path, dpi=240, facecolor="white")
    plt.close(fig)


def run(screen_dir, output_dir):
    rises = read_rises(screen_dir)
    means = participant_means(rises)
    if len(means) < 4:
        raise ValueError("At least four participants are needed for leave-one-out correlations.")
    comparisons = associations(means)
    sensitivity = model_sensitivity(means)
    lag_ms = 1000 * column(rises, LAG)
    summary = {
        "tendon_model": MODEL, "reference_area_mm2": REFERENCE_AREA_MM2,
        "rises": len(rises), "participants": len(means),
        "stress_peak_minus_total_force_peak_ms": {
            "median": float(np.median(lag_ms)), "min": float(lag_ms.min()), "max": float(lag_ms.max()),
            "stress_peak_after": int(np.count_nonzero(lag_ms > 0)),
        },
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / "participant_means.csv", means)
    write_csv(output_dir / "associations.csv", comparisons)
    write_csv(output_dir / "model_sensitivity.csv", sensitivity)
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    plot_associations(output_dir / "support_share_vs_stress.png", rises, means, comparisons)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screen-dir", type=Path, default=ROOT / "results" / "data_v2_screen")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results" / "cohort_model")
    args = parser.parse_args()
    print(json.dumps(run(args.screen_dir, args.output_dir), indent=2))


if __name__ == "__main__":
    main()

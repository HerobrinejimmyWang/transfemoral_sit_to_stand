"""Compare the batch path against the archived, pre-refactor pilot measurements."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from scripts.sts_batch import ROOT, estimate_tendon, find_segment, load_segment, run


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class BatchTests(unittest.TestCase):
    def test_tendon_model_sign_units_and_clamp(self):
        arm, normalized_force, force, stress = estimate_tendon(
            np.array([-3, 0, 40, 100, 105]), np.array([2, 2, -2, 1, 1]), 60,
        )
        np.testing.assert_allclose(arm[[0, 1, 3, 4]], [0.0471, 0.0471, 0.0442, 0.0442])
        self.assertEqual(force[2], 0)
        self.assertAlmostEqual(force[0], 120 / 0.0471)
        np.testing.assert_allclose(force, 60 * normalized_force)
        np.testing.assert_allclose(stress, force / 120)

    @unittest.skipUnless(all(find_segment(ROOT / "data", s, "intact") for s in ("TF01", "TF02")),
                         "download the TF01 and TF02 v2 inputs to check their moment units")
    def test_absolute_moment_exports_are_not_multiplied_by_body_mass(self):
        with TemporaryDirectory(dir=ROOT / "work" if (ROOT / "work").exists() else ROOT) as tmp:
            run(ROOT / "data", Path(tmp), ("TF01", "TF02"))
            measured = csv_rows(Path(tmp) / "rise_metrics.csv")
        self.assertEqual(len(measured), 18)
        for subject in ("TF01", "TF02"):
            source = load_segment(find_segment(ROOT / "data", subject, "intact"), subject, "intact")
            knee = source["up"]["intact_side"]
            for row in (row for row in measured if row["subject"] == subject):
                repetition = int(row["repetition"]) - 1
                absolute_moment = knee["knee_torque_X"][:, repetition]
                arm, _, _, _ = estimate_tendon(-knee["knee_angle_X"][:, repetition], absolute_moment, 1)
                expected = np.max(np.maximum(absolute_moment, 0) / arm) / 120
                self.assertEqual(row["source_knee_moment_unit"], "N m")
                self.assertAlmostEqual(float(row["peak_stress_mpa"]), expected)
                self.assertAlmostEqual(float(row["peak_with_paper_mass_mpa"]), expected)

    @unittest.skipUnless(all(find_segment(ROOT / "data", "TF03", side) for side in ("intact", "prosthesis")),
                         "download the TF03 v2 inputs to run the archive comparison")
    def test_tf03_reproduces_both_pilots(self):
        with TemporaryDirectory(dir=ROOT / "work" if (ROOT / "work").exists() else ROOT) as tmp:
            output = Path(tmp)
            summary = run(ROOT / "data", output, ("TF03",), include_prosthesis=True)
            measured = csv_rows(output / "rise_metrics.csv")
        self.assertEqual([row["valid_rises"] for row in summary], [6, 6])
        keyed = {(row["segmentation"], row["repetition"]): row for row in measured}
        legacy = csv_rows(ROOT / "results" / "pilot_patellar_tendon" / "TF03_patellar_tendon_trials.csv")
        self.assertEqual(len(legacy), len(keyed))
        for old in legacy:
            new = keyed[(old["segmentation"], old["repetition"])]
            for field in old.keys() - {"segmentation", "repetition"}:
                self.assertAlmostEqual(float(old[field]), float(new[field]), places=10, msg=field)

        field_pairs = {
            "peak_intact_knee_extension_moment_Nm_kg": "peak_intact_knee_extension_moment_nm_kg",
            "intact_knee_positive_work_J_kg": "intact_knee_positive_work_j_kg",
            "intact_knee_negative_work_J_kg": "intact_knee_negative_work_j_kg",
        }
        legacy = csv_rows(ROOT / "results" / "pilot_TF03" / "pilot_trial_metrics.csv")
        for old in (row for row in legacy if row["task"] == "up"):
            new = keyed[("intact", old["repetition"])]
            for field in ("duration_s", "mean_intact_foot_force_share_pct", "intact_knee_rom_deg", "prosthesis_knee_rom_deg"):
                self.assertAlmostEqual(float(old[field]), float(new[field]), places=10, msg=field)
            for before, after in field_pairs.items():
                self.assertAlmostEqual(float(old[before]), float(new[after]), places=10, msg=before)

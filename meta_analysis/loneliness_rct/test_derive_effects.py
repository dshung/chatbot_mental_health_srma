"""Tests for derive_effects.py.

Run from this directory:

    python -m unittest test_derive_effects.py -v

The Borenstein 2009 variance formula is the single source of truth; each
unit test asserts the closed-form expected value computed from the formula
itself, plus a worked example. The acceptance test runs the full dispatch
pipeline and diffs the regenerated CSVs against the documented reference
deltas table from the plan.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import unittest
from pathlib import Path

import pandas as pd

import derive_effects as de

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent

# Reference Borenstein vi values from the project plan ("Reference deltas
# vs current CSV (under Borenstein)").
REFERENCE_BORENSTEIN_VI = {
    "freitas_2012_s3": 0.038826,
    "freitas_2012_s4": 0.005949,
    "freitas_2012_s5": 0.004391,
    "freitas_2012_s6": 0.005711,
    "guingrich_2024":  0.025555,
    "ho_2361":         0.020408,
}


def _closed_form_path_a(d: float, n1: int, n2: int) -> dict[str, float]:
    """Independent re-derivation of Borenstein 2009 for cross-check."""
    df = n1 + n2 - 2
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    var_d = (n1 + n2) / (n1 * n2) + d * d / (2.0 * (n1 + n2))
    g = J * d
    var_g = J * J * var_d
    return {"g": g, "vi": var_g, "se": math.sqrt(var_g)}


class TestHedgesGBorensteinCore(unittest.TestCase):
    def test_balanced_textbook_example(self):
        """Worked example: d=0.5, n1=n2=50. Closed-form check of every
        intermediate quantity against the Borenstein 2009 formula."""
        out = de.hedges_g_borenstein(0.5, 50, 50)
        expected_J = 1.0 - 3.0 / (4.0 * 98 - 1.0)
        expected_var_d = 100.0 / 2500.0 + 0.25 / 200.0
        expected_g = expected_J * 0.5
        expected_var_g = expected_J ** 2 * expected_var_d
        self.assertAlmostEqual(out["J"], expected_J, places=12)
        self.assertAlmostEqual(out["var_d"], expected_var_d, places=12)
        self.assertAlmostEqual(out["g"], expected_g, places=12)
        self.assertAlmostEqual(out["var_g"], expected_var_g, places=12)

    def test_rejects_nonpositive_sample_sizes(self):
        with self.assertRaises(ValueError):
            de.hedges_g_borenstein(0.5, 0, 50)
        with self.assertRaises(ValueError):
            de.hedges_g_borenstein(0.5, 50, -1)


class TestPathAReportedD(unittest.TestCase):
    def test_freitas_s5_canonical(self):
        """Freitas Study 5 inputs (d=0.50, n=492/448) reproduce the
        documented Borenstein vi=0.004391 to within 1e-5."""
        rec = de.derive_path_a_reported_d(0.50, 492, 448)
        expected = _closed_form_path_a(0.50, 492, 448)
        self.assertAlmostEqual(rec.g_source_sign, expected["g"], places=10)
        self.assertAlmostEqual(rec.vi, expected["vi"], places=10)
        self.assertAlmostEqual(rec.se, expected["se"], places=10)
        self.assertAlmostEqual(rec.vi, REFERENCE_BORENSTEIN_VI["freitas_2012_s5"], places=5)

    def test_freitas_s4_canonical(self):
        rec = de.derive_path_a_reported_d(0.14, 314, 362)
        self.assertAlmostEqual(rec.vi, REFERENCE_BORENSTEIN_VI["freitas_2012_s4"], places=5)

    def test_freitas_s6_canonical(self):
        rec = de.derive_path_a_reported_d(0.40, 357, 356)
        self.assertAlmostEqual(rec.vi, REFERENCE_BORENSTEIN_VI["freitas_2012_s6"], places=5)

    def test_inputs_json_is_machine_checkable(self):
        rec = de.derive_path_a_reported_d(0.50, 492, 448)
        payload = json.loads(rec.derivation_inputs_json)
        self.assertEqual(payload["path"], "a_reported_d")
        self.assertEqual(payload["d"], 0.50)
        self.assertEqual(payload["n1"], 492)
        self.assertEqual(payload["n2"], 448)


class TestPathBPairedT(unittest.TestCase):
    def test_freitas_s3_canonical(self):
        """Study 3 paired-t back-derivation reproduces the documented
        Borenstein vi=0.038826 to within 1e-5."""
        rec = de.derive_path_b_paired_t(
            m_pre_int=33.51, m_post_int=26.75, t_int=3.85, n_int=54,
            m_pre_ctrl=41.19, m_post_ctrl=46.10, t_ctrl=2.86, n_ctrl=58,
        )
        # Closed-form expected values, computed inline from the formula.
        change_int = 33.51 - 26.75
        change_ctrl = 41.19 - 46.10
        sd_int = abs(change_int) * math.sqrt(54) / 3.85
        sd_ctrl = abs(change_ctrl) * math.sqrt(58) / 2.86
        sp = math.sqrt((53 * sd_int**2 + 57 * sd_ctrl**2) / 110)
        d_expected = (change_int - change_ctrl) / sp
        expected = _closed_form_path_a(d_expected, 54, 58)
        self.assertAlmostEqual(rec.g_source_sign, expected["g"], places=10)
        self.assertAlmostEqual(rec.vi, expected["vi"], places=10)
        self.assertAlmostEqual(rec.se, expected["se"], places=10)
        self.assertAlmostEqual(rec.vi, REFERENCE_BORENSTEIN_VI["freitas_2012_s3"], places=5)
        # The natural sign is positive (intervention reduced more than control).
        self.assertGreater(rec.g_source_sign, 0)

    def test_rejects_zero_paired_t(self):
        with self.assertRaises(ValueError):
            de.derive_path_b_paired_t(
                m_pre_int=10, m_post_int=8, t_int=0, n_int=20,
                m_pre_ctrl=10, m_post_ctrl=9, t_ctrl=1.5, n_ctrl=20,
            )


class TestPathCRawData(unittest.TestCase):
    DATA_PATH = REPO_ROOT / "osf_data" / "guingrich_2024" / "dat.csv"
    EXPECTED_SHA = (
        "5ae0a4ed279a2c3aea28c67f04d9b45499ab62019a3f430e402c591946993174"
    )

    @unittest.skipUnless(
        DATA_PATH.exists(), "Guingrich OSF data not present in this checkout"
    )
    def test_guingrich_canonical(self):
        rec = de.derive_path_c_raw_data(
            data_path=str(self.DATA_PATH),
            scoring_type="item_sum",
            item_prefix="lonely_", item_suffix="-t-21",
            condition_column="condition",
            intervention_code=1, comparator_code=0,
        )
        self.assertAlmostEqual(
            rec.vi, REFERENCE_BORENSTEIN_VI["guingrich_2024"], places=5
        )
        # Independent closed-form check using the intermediate descriptive stats.
        d_expected = (
            (rec.intermediate["m_int"] - rec.intermediate["m_ctrl"]) /
            rec.intermediate["sp"]
        )
        expected = _closed_form_path_a(
            d_expected, rec.intermediate["n_int"], rec.intermediate["n_ctrl"]
        )
        self.assertAlmostEqual(rec.g_source_sign, expected["g"], places=10)
        self.assertAlmostEqual(rec.vi, expected["vi"], places=10)
        # SHA-256 of the input is recorded verbatim in the derivation trace.
        self.assertEqual(
            rec.intermediate["data_sha256_at_derivation"], self.EXPECTED_SHA
        )
        # Sign is negative (chatbot M < control M on UCLA-20 sum), which
        # is already the TARGET (neg_favors_intervention) convention.
        self.assertLess(rec.g_source_sign, 0)


class TestPathDReportedGCI(unittest.TestCase):
    def test_ho_canonical(self):
        rec = de.derive_path_d_reported_g_ci(
            g=0.01, ci_lo=-0.27, ci_hi=0.29,
            n1=52, n2=52,
            design_subtype="counterbalanced_within_subject_crossover",
        )
        self.assertAlmostEqual(rec.g_source_sign, 0.01, places=10)
        self.assertAlmostEqual(rec.se, 0.28 / 1.96, places=10)
        self.assertAlmostEqual(rec.vi, (0.28 / 1.96) ** 2, places=10)
        self.assertAlmostEqual(rec.vi, REFERENCE_BORENSTEIN_VI["ho_2361"], places=5)

    def test_rejects_g_outside_ci(self):
        with self.assertRaises(ValueError):
            de.derive_path_d_reported_g_ci(
                g=0.5, ci_lo=-0.27, ci_hi=0.29,
                n1=52, n2=52,
                design_subtype="counterbalanced_within_subject_crossover",
            )


class TestCrossoverViForRho(unittest.TestCase):
    """The Borenstein within-subject vi formula is used in the README's
    sensitivity analysis for Ho 2025."""

    def test_known_values(self):
        d, n = 0.01, 52
        for rho in (0.3, 0.5, 0.7):
            vi = de.crossover_vi_for_rho(d, n, rho)
            expected = (2.0 * (1 - rho) / n) * (1 + d * d / (2 * n))
            self.assertAlmostEqual(vi, expected, places=12)

    def test_rejects_invalid_rho(self):
        with self.assertRaises(ValueError):
            de.crossover_vi_for_rho(0.01, 52, 0.0)
        with self.assertRaises(ValueError):
            de.crossover_vi_for_rho(0.01, 52, 1.0)


class TestSignFlip(unittest.TestCase):
    def test_round_trip_identity(self):
        rec = de.derive_path_a_reported_d(0.50, 492, 448)
        # Flip then un-flip via the dispatcher contract.
        g1, lo1, hi1, flipped1 = de.apply_sign_flip(rec, "pos_favors_intervention")
        self.assertTrue(flipped1)
        flipped_rec = de.DerivationRecord(
            study_id="round_trip",
            g_source_sign=g1, vi=rec.vi, se=rec.se, ci_lo=lo1, ci_hi=hi1,
        )
        g2, lo2, hi2, flipped2 = de.apply_sign_flip(
            flipped_rec, "pos_favors_intervention"
        )
        self.assertTrue(flipped2)
        self.assertAlmostEqual(g2, rec.g_source_sign, places=12)
        self.assertAlmostEqual(lo2, rec.ci_lo, places=12)
        self.assertAlmostEqual(hi2, rec.ci_hi, places=12)

    def test_no_flip_when_source_equals_target(self):
        rec = de.derive_path_d_reported_g_ci(
            g=0.01, ci_lo=-0.27, ci_hi=0.29,
            n1=52, n2=52,
            design_subtype="counterbalanced_within_subject_crossover",
        )
        g, lo, hi, flipped = de.apply_sign_flip(rec, "neg_favors_intervention")
        self.assertFalse(flipped)
        self.assertEqual(g, rec.g_source_sign)
        self.assertEqual(lo, rec.ci_lo)
        self.assertEqual(hi, rec.ci_hi)


class TestAnalysisN(unittest.TestCase):
    def test_crossover_uses_intervention_only(self):
        self.assertEqual(
            de.compute_analysis_n("counterbalanced_within_subject_crossover", 52, 52),
            52,
        )

    def test_parallel_sums_arms(self):
        self.assertEqual(de.compute_analysis_n("parallel_rct", 50, 60), 110)
        self.assertEqual(de.compute_analysis_n("longitudinal_rct", 314, 362), 676)


class TestAcceptanceFullPipeline(unittest.TestCase):
    """End-to-end: run `python derive_effects.py` and diff the regenerated
    CSVs against the documented reference Borenstein vi values."""

    def test_full_pipeline_against_reference_deltas(self):
        result = subprocess.run(
            [sys.executable, str(HERE / "derive_effects.py")],
            cwd=HERE, capture_output=True, text=True,
        )
        self.assertEqual(
            result.returncode, 0,
            msg=f"derive_effects.py failed:\nstdout={result.stdout}\nstderr={result.stderr}",
        )
        primary = pd.read_csv(HERE / "primary_effects.csv")
        audit = pd.read_csv(HERE / "effect_audit.csv")
        for sid, ref_vi in REFERENCE_BORENSTEIN_VI.items():
            row = primary[primary["study_id"] == sid]
            self.assertEqual(len(row), 1, msg=f"missing study {sid}")
            self.assertAlmostEqual(
                float(row.iloc[0]["vi"]), ref_vi, places=5,
                msg=f"{sid} vi {row.iloc[0]['vi']:.6f} != reference {ref_vi:.6f}",
            )
        # Sign-flip column is populated correctly: S3/S4/S5/S6 flip;
        # Guingrich and Ho do not.
        flips = audit.set_index("study_id")["sign_flipped"].to_dict()
        self.assertTrue(flips["freitas_2012_s3"])
        self.assertTrue(flips["freitas_2012_s4"])
        self.assertTrue(flips["freitas_2012_s5"])
        self.assertTrue(flips["freitas_2012_s6"])
        self.assertFalse(flips["guingrich_2024"])
        self.assertFalse(flips["ho_2361"])
        # SHA-256 of Guingrich data is recorded.
        sha = audit.set_index("study_id").loc["guingrich_2024", "data_sha256_at_derivation"]
        self.assertEqual(
            sha,
            "5ae0a4ed279a2c3aea28c67f04d9b45499ab62019a3f430e402c591946993174",
        )
        # S6 reproduces under Borenstein (the prior CSV used this same formula).
        s6_vi = float(primary.set_index("study_id").loc["freitas_2012_s6", "vi"])
        self.assertAlmostEqual(s6_vi, 0.005708, places=4)


if __name__ == "__main__":
    unittest.main()

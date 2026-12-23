"""Regression tests for convergence fits with unidentifiable slopes."""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from crosscap_lab.statistical_analysis import fit_ols_convergence_order


class ConvergenceTests(unittest.TestCase):
    def test_identical_mesh_widths_do_not_define_slope(self):
        with self.assertRaisesRegex(ValueError, "distinct"):
            fit_ols_convergence_order([0.1, 0.1, 0.1], [0.03, 0.02, 0.01])

    def test_nonfinite_inputs_rejected(self):
        for h, e in [([0.1, 0.05, math.inf], [1, 2, 3]),
                     ([0.1, 0.05, 0.025], [1, math.nan, 3])]:
            with self.subTest(h=h, e=e), self.assertRaisesRegex(ValueError, "finite"):
                fit_ols_convergence_order(h, e)

    def test_quadratic_convergence_unchanged(self):
        h = [0.5, 0.25, 0.125]
        result = fit_ols_convergence_order(h, [3 * x*x for x in h])
        self.assertAlmostEqual(result.slope_order, 2)
        self.assertAlmostEqual(result.r_squared, 1)


if __name__ == "__main__":
    unittest.main()

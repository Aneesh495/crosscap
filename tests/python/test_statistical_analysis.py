"""Regression tests for convergence fits with unidentifiable slopes."""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from crosscap_lab.statistical_analysis import fit_ols_convergence_order, jackknife_mean_and_error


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


class BlockJackknifeTests(unittest.TestCase):
    def test_equal_blocks_use_deleted_estimates_not_block_means(self):
        mean,error=jackknife_mean_and_error([1.,1.,3.,3.],2)
        self.assertAlmostEqual(mean,2.)
        self.assertAlmostEqual(error,1.)
        mean,error=jackknife_mean_and_error([1.,1.,3.,3.,5.,5.],3)
        self.assertAlmostEqual(mean,3.)
        self.assertAlmostEqual(error,2/math.sqrt(3))

    def test_remainder_is_included_in_balanced_delete_block_estimates(self):
        values=[1.,2.,3.,4.,100.]
        mean,error=jackknife_mean_and_error(values,2)
        self.assertAlmostEqual(mean,22.)
        expected=math.sqrt((1-3/5)*(52-22)**2+(1-2/5)*(2-22)**2)
        self.assertAlmostEqual(error,expected)
        with self.assertRaises(ValueError):
            jackknife_mean_and_error([1.,math.nan,3.],2)


if __name__ == "__main__":
    unittest.main()

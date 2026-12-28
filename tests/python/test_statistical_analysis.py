"""Regression tests for convergence fits with unidentifiable slopes."""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from crosscap_lab.statistical_analysis import fit_ols_convergence_order, jackknife_mean_and_error, compute_level_spacing_ratio_r


class ConvergenceTests(unittest.TestCase):
    def test_identical_mesh_widths_do_not_define_slope(self):
        with self.assertRaisesRegex(ValueError, "distinct"):
            fit_ols_convergence_order([0.1, 0.1, 0.1], [0.03, 0.02, 0.01])

    def test_nonfinite_inputs_rejected(self):
        for h, e in [([0.1, 0.05, math.inf], [1, 2, 3]),
                     ([0.1, 0.05, 0.025], [1, math.nan, 3])]:
            with self.subTest(h=h, e=e), self.assertRaisesRegex(ValueError, "finite"):
                fit_ols_convergence_order(h, e)

    def test_order_invariant_under_positive_error_rescaling(self):
        h = [0.5, 0.25, 0.125, 0.0625]
        for scale in (1., 1e-12, 1e-30, 1e-100):
            with self.subTest(scale=scale):
                result = fit_ols_convergence_order(h, [scale * x*x for x in h])
                self.assertAlmostEqual(result.slope_order, 2., places=11)
                self.assertAlmostEqual(result.r_squared, 1., places=11)

    def test_nearly_equal_large_mesh_widths_preserve_identifiable_log_slope(self):
        x=1.e200
        h=[x,math.nextafter(x,math.inf),math.nextafter(math.nextafter(x,math.inf),math.inf)]
        self.assertEqual(len(set(h)),3)
        result=fit_ols_convergence_order(h,h)
        self.assertAlmostEqual(result.slope_order,1.,places=12)
        self.assertAlmostEqual(result.intercept_log10,0.,places=12)
        self.assertAlmostEqual(result.r_squared,1.,places=12)
        self.assertAlmostEqual(result.standard_error,0.,places=12)

    def test_zero_error_has_no_logarithmic_support(self):
        with self.assertRaisesRegex(ValueError, "positive"):
            fit_ols_convergence_order([.5, .25, .125], [1., .25, 0.])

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

class SpacingEvidenceTests(unittest.TestCase):
    def test_no_ratio_does_not_classify_spectrum(self):
        for values in ([], [1.0], [1., 2.], [1., 1., 1.]):
            with self.subTest(values=values):
                result = compute_level_spacing_ratio_r(values)
                self.assertEqual(result.num_spacings, 0)
                self.assertEqual(result.classification, "insufficient_spacing_data")
        self.assertEqual(compute_level_spacing_ratio_r([1.,2.,4.]).mean_ratio_r, .5)

    def test_rejects_nonfinite_eigenvalues_and_invalid_tolerance(self):
        for values, tolerance in (([1.,2.,math.nan],1e-9),([1.,2.,math.inf],1e-9),
                                  ([1.,2.,3.],math.nan),([1.,2.,3.],-1.)):
            with self.subTest(values=values,tolerance=tolerance), self.assertRaises(ValueError):
                compute_level_spacing_ratio_r(values,tolerance)


if __name__ == "__main__":
    unittest.main()

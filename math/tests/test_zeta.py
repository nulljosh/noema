import unittest
from zeta import Z, gram_point, gram_failures_from_zeros, scan, z_complex

# Odlyzko, zeros1 (fetched 2026-12-10), first ten zeros.
ODLYZKO = (14.134725142, 21.022039639, 25.010857580, 30.424876126, 32.935061588,
           37.586178159, 40.918719012, 43.327073281, 48.005150881, 49.773832478)


class ZetaTests(unittest.TestCase):
    def test_first_ten_zeros_match_odlyzko(self):
        zeros, _, worst, _ = scan(10, 50.5)
        self.assertEqual(len(zeros), 10)
        for ours, ref in zip(zeros, ODLYZKO):
            self.assertAlmostEqual(ours, ref, delta=1e-9)
        self.assertLess(worst, 1e-10)

    def test_gram_point_zero(self):
        self.assertAlmostEqual(gram_point(0), 17.8455995404, places=9)

    def test_first_bad_gram_points_are_126_and_134(self):
        zeros, grams, _, _ = scan(0, 300.0)
        bad = [n for n, _, z in grams if (z > 0) == (n % 2 == 1)]
        self.assertEqual(bad, [126, 134])  # OEIS A114856
        self.assertEqual(gram_failures_from_zeros(grams, zeros), bad)

    def test_lehmer_pair_inside_one_grid_step(self):
        # Odlyzko zeros 6709 and 6710 sit 0.038 apart near t = 7005; a 2-point grid steps over both.
        from zeta import dip
        tm, fm = dip(7004.9, 7005.08, 7005.3, 1 if Z(7004.9) > 0 else -1)
        self.assertLess(fm, 0)
        self.assertTrue(7005.062866175 < tm < 7005.100564674)

    def test_turing_count_below_300_is_exact(self):
        from zeta import turing
        zeros, grams, _, _ = scan(0, 300.0)
        tu = turing(zeros, grams, 300.0)
        self.assertTrue(tu['exact'])
        self.assertEqual(tu['zeros_found_below'], tu['m'] + 1)

    def test_error_bound_covers_observed_error(self):
        from zeta import z_error_bound
        for t in (100.3, 1000.7, 5000.1):
            self.assertGreater(z_error_bound(t), abs(z_complex(t).imag))
            self.assertLess(z_error_bound(t), 1e-7)

    def test_z_is_real(self):
        self.assertLess(abs(z_complex(1000.0).imag), 1e-10)
        self.assertGreater(Z(17.8455995404), 0)


if __name__ == '__main__':
    unittest.main()

import unittest
from zeta import Z, gram_point, gram_failures_from_zeros, scan, z_complex

# Odlyzko, zeros1 (fetched 2026-12-10), first ten zeros.
ODLYZKO = (14.134725142, 21.022039639, 25.010857580, 30.424876126, 32.935061588,
           37.586178159, 40.918719012, 43.327073281, 48.005150881, 49.773832478)


class ZetaTests(unittest.TestCase):
    def test_first_ten_zeros_match_odlyzko(self):
        zeros, _, worst = scan(10, 50.5)
        self.assertEqual(len(zeros), 10)
        for ours, ref in zip(zeros, ODLYZKO):
            self.assertAlmostEqual(ours, ref, delta=1e-9)
        self.assertLess(worst, 1e-10)

    def test_gram_point_zero(self):
        self.assertAlmostEqual(gram_point(0), 17.8455995404, places=9)

    def test_first_bad_gram_points_are_126_and_134(self):
        zeros, grams, _ = scan(0, 300.0)
        bad = [n for n, _, z in grams if (z > 0) == (n % 2 == 1)]
        self.assertEqual(bad, [126, 134])  # OEIS A114856
        self.assertEqual(gram_failures_from_zeros(grams, zeros), bad)

    def test_z_is_real(self):
        self.assertLess(abs(z_complex(1000.0).imag), 1e-10)
        self.assertGreater(Z(17.8455995404), 0)


if __name__ == '__main__':
    unittest.main()

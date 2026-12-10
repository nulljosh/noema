import unittest
from fractions import Fraction
from lagarias import check, decimal_harmonics, harmonic_exact, harmonic_float

# OEIS A057641, first 24 terms (fetched 2026-12-10): floor(H_n + exp(H_n) log H_n) - sigma(n).
A057641 = (0, 0, 1, 0, 4, 0, 7, 2, 7, 5, 13, 0, 17, 9, 12, 8, 23, 5, 27, 8, 21, 20, 34, 1)


class LagariasTests(unittest.TestCase):
    def test_gaps_match_oeis(self):
        gaps = check(30)['gaps']
        self.assertEqual(tuple(gaps[1:25]), A057641)

    def test_no_violation_and_zeros_to_20000(self):
        result = check(20000)
        self.assertEqual(result['violations'], [])
        self.assertEqual(result['zeros'], [1, 2, 4, 6, 12])
        self.assertEqual(result['closest'][0][0], 12)

    def test_asymptotic_harmonic_agrees_with_direct_sum(self):
        hs = decimal_harmonics([64, 100, 5040, 10080])
        for k, h in hs.items():
            self.assertAlmostEqual(harmonic_float(k), float(h), places=12)
        self.assertEqual(harmonic_exact(4), Fraction(25, 12))


if __name__ == '__main__':
    unittest.main()

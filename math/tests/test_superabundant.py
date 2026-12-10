import unittest

from superabundant import robin_ratio, superabundant


class SuperabundantTests(unittest.TestCase):
    def test_first_terms_match_A004394(self):
        sa = [n for n, _ in superabundant(10 ** 4)]
        self.assertEqual(sa, [1, 2, 4, 6, 12, 24, 36, 48, 60, 120, 180, 240, 360, 720, 840, 1260, 1680, 2520, 5040])

    def test_robin_tightest_past_5040_is_10080(self):
        sa = [(n, s) for n, s in superabundant(10 ** 6) if n > 5040]
        n, s = max(sa, key=lambda x: robin_ratio(*x))
        self.assertEqual(n, 10080)
        self.assertLess(robin_ratio(n, s), 1)
        self.assertGreater(robin_ratio(5040, 19344), 1)  # 5040 is the last failure


if __name__ == '__main__':
    unittest.main()

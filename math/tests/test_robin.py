import unittest
from robin import A067698, A004394, check, exact_ratio, sigma_table, sigma_trial


class RobinTests(unittest.TestCase):
    def test_sieve_matches_trial_division(self):
        sig = sigma_table(5000)
        for k in range(1, 5001):
            self.assertEqual(sig[k], sigma_trial(k), k)

    def test_exceptions_are_A067698_and_none_past_5040(self):
        result = check(100000)
        self.assertEqual(tuple(result['exceptions']), A067698)
        self.assertEqual(result['violations'], [])
        self.assertEqual(result['near_ties'], [])

    def test_closest_past_5040_is_10080(self):
        result = check(100000)
        self.assertEqual(result['records'][-1][0], 10080)
        self.assertIn(10080, A004394)

    def test_decimal_agrees_on_both_sides_of_5040(self):
        self.assertGreaterEqual(exact_ratio(5040, sigma_trial(5040)), 1)
        self.assertLess(exact_ratio(10080, sigma_trial(10080)), 1)


if __name__ == '__main__':
    unittest.main()

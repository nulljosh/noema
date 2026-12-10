import unittest

from lehmer import lehmer_pairs
from zeta import scan


class LehmerTests(unittest.TestCase):
    def test_prefilter_agrees_with_brute_force(self):
        zeros = scan(0, 400.0)[0]
        k = 100
        pairs, _, _ = lehmer_pairs(zeros, k)
        brute = 0
        for i in range(k - 1):
            a, b = zeros[i], zeros[i + 1]
            s = sum(1 / (a - c) ** 2 + 1 / (b - c) ** 2 for j, c in enumerate(zeros) if j not in (i, i + 1))
            s += sum(1 / (a + c) ** 2 + 1 / (b + c) ** 2 for c in zeros)
            brute += (b - a) ** 2 * s < 0.8
        self.assertEqual(len([p for p in pairs if p[3] != 'undecided']), brute)
        self.assertGreater(brute, 0)


if __name__ == '__main__':
    unittest.main()

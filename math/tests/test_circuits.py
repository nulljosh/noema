import os
import subprocess
import sys
import unittest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class CircuitTests(unittest.TestCase):
    def test_three_inputs(self):
        out = subprocess.run([sys.executable, os.path.join(HERE, 'circuits.py'), '3', '4'],
                             capture_output=True, text=True, check=True).stdout
        self.assertIn('functions by cost [(0, 8), (1, 30), (2, 114), (3, 80), (4, 24)]', out)
        self.assertIn('NPN classes by cost [(0, 2), (1, 2), (2, 5), (3, 3), (4, 2)]', out)


if __name__ == '__main__':
    unittest.main()

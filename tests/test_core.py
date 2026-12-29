import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

from fractions import Fraction as F
from collections import defaultdict
import math
from distribution_check import exact_digit, G, PEAK, MU, VAR
from orbits_check import orbit


class ArithmeticTests(unittest.TestCase):
    def test_floor_ties(self):
        self.assertEqual(exact_digit(6, 16, 1, 0), 3)
        for m in range(4, 19):
            for s in range(1, m // 2 + 1):
                self.assertEqual(exact_digit(2 * s, m, 1, 0), s)

    def test_profiles(self):
        self.assertAlmostEqual(G(0), 0)
        self.assertAlmostEqual(G(1), 0)
        self.assertTrue(0 < MU < PEAK and VAR > 0)
        _, _, q, gain, _ = orbit(338, 2)
        self.assertAlmostEqual(math.exp(gain(q - 1)), 1.27251577582054, places=9)
        self.assertAlmostEqual(math.exp(gain(q + 1)), 17635.3135204174, places=6)

    def test_two_state_partition(self):
        for m in (4, 5, 7):
            Q = [1]
            R = [0]
            for j in range(3):
                Q.append((2 * m + 1) * Q[j] + R[j])
                R.append(2 * m * Q[j] + R[j])

            def mass(i, size):
                if i == 0:
                    self.assertEqual(size, 1)
                    yield 0, F(1)
                    return
                width = Q[i - 1]
                count, rest = divmod(size, width)
                self.assertIn(count, (2 * m, 2 * m + 1))
                self.assertEqual(rest, R[i - 1])
                for digit in range(count + int(rest > 0)):
                    w = width if digit < count else rest
                    for z, p in mass(i - 1, w):
                        yield digit * width + z, p * F(w, size)

            for h in (1, 2, 3):
                atoms = list(mass(h, Q[h]))
                self.assertEqual([z for z, _ in atoms], list(range(Q[h])))
                self.assertEqual(set(p for _, p in atoms), {F(1, Q[h])})
                counts = defaultdict(int)
                for z, p in atoms[1:]:
                    counts[z + z % 2] += 1
                self.assertEqual(set(counts.values()), {2})
                self.assertEqual(len(counts), (Q[h] - 1) // 2)

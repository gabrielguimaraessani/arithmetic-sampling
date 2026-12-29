#!/usr/bin/env python3
"""Diagnostics for anchored harmonic reconstruction. No continuum certification.

Requires numpy and mpmath. Writes orbits_checks.csv in the working directory.
All logarithms are natural. Uses log weights to handle very large noise gains.
"""

import csv
from itertools import product
import math
from pathlib import Path
import mpmath as mp
import numpy as np

mp.mp.dps = 70
LD = np.longdouble
PI = LD(str(mp.pi))


def profile(t):
    """G(t)=Clausen_2(pi*t)/pi, from the Fourier integral of the log sine."""
    return float(mp.im(mp.polylog(2, mp.exp(1j * mp.pi * t))) / mp.pi)


def orbit(m, index):
    assert index in (2, 4)
    if index == 2:
        p, q = 2, 2 * m + 1
    else:
        p, q = 4 * m + 4, 4 * m * m + 6 * m + 1
    alpha = 2 / (m + mp.sqrt(m * (m + 2)))
    fine = LD(str(alpha - mp.mpf(p) / q))
    j = np.arange(q + m + 1, dtype=np.int64)
    # Exact modular phases of the grid plus the small, positive displacement.
    u = (j * p % q).astype(LD) / q + j * fine
    u -= np.floor(u)
    angle = PI * np.minimum(u, 1 - u)
    sine = np.sin(angle)
    logP = np.r_[LD(0), np.cumsum(np.log(2 * sine[1:]))]
    zz = np.asarray(
        np.where(u < 0.5, np.cos(angle), -np.cos(angle)), dtype=np.float64
    ) + 1j * np.asarray(sine, dtype=np.float64)
    order = 1 + np.argsort(u[1:])

    def gain(n):
        log_mags = np.log(LD(2)) - logP[1 : n + 1] - logP[n - 1 :: -1]
        top = np.max(log_mags)
        vectors = np.asarray(np.exp(log_mags - top), dtype=float) * zz[1 : n + 1]
        partial = np.cumsum(vectors[order[order <= n] - 1])
        # Sweep the vertices of the error polygon in angular order.
        return float(top + np.log(np.max(abs(2 * partial - partial[-1]))))

    def main_term(r):
        terms = -logP[: r + 1] - logP[r::-1]
        top = np.max(terms)
        scaled = np.exp(terms - top)
        value = (2 * (m + np.log(LD(q) / m)) * np.sum(scaled) - m * scaled[0]) / PI
        return float(top + np.log(value))

    return alpha, p, q, gain, main_term


def small_checks():
    # Compare the angular sweep with complex Lagrange interpolation and all signs.
    for m in (2, 3, 4, 5):
        alpha, p, q, gain, _ = orbit(m, 2)
        for n in (q - 1, q + 1):
            z = np.exp(2j * np.pi * float(alpha) * np.arange(n + 1))
            coeff = [
                2 * z[j] ** (n // 2) / np.prod(z[j] - np.delete(z, j))
                for j in range(1, n + 1)
            ]
            brute = max(abs(np.dot(sign, coeff)) for sign in product((-1, 1), repeat=n))
            assert math.isclose(math.exp(gain(n)), brute, rel_tol=3e-11)


def panel():
    for m in (8, 16, 32, 64, 84, 128, 256, 338, 512, 1024, 2048, 4096):
        for index in ((2, 4) if m <= 128 else (2,)):
            alpha, p, q, gain, main_term = orbit(m, index)
            shifts = {1, 3}
            for a, b in ((1, 3), (1, 2), (2, 3), (4, 5)):
                shifts.add(2 * ((a * m) // (2 * b)) + 1)
            for r in sorted(shifts):
                if r >= m:
                    continue
                t = mp.mpf(r) / m
                upper, lower = gain(q + r), gain(q - r)
                lead = main_term(r)
                y_plus = (upper - math.log(m + math.log(q / m))) / m
                y_minus = lower / m
                if m == 338 and index == 2 and r == 1:
                    assert abs(math.exp(upper) - 17635.3135204174) < 1e-6
                    assert abs(math.exp(lower) - 1.27251577582054) < 1e-9
                yield [
                    m,
                    index,
                    p,
                    q,
                    r,
                    lower,
                    upper,
                    lead,
                    math.expm1(upper - lead),
                    y_minus,
                    profile(1 - t),
                    y_plus,
                    profile(t),
                ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization.")
    small_checks()
    rows = list(panel())
    with Path("orbits_checks.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "m",
                "index",
                "p",
                "q",
                "r",
                "log_B_minus",
                "log_B_plus",
                "log_main_plus",
                "relative_difference_plus",
                "y_minus",
                "G_one_minus_t",
                "y_plus",
                "G_t",
            ]
        )
        writer.writerows(rows)
    print(
        "Orbit diagnostics passed for 8 exhaustive sign tests and",
        len(rows),
        "paired gain examples.",
    )

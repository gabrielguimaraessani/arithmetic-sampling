"""Finite diagnostics for the multiscale law. No assertion of a certified approximation."""

import numpy as np
import mpmath as mp
from scipy.special import spence, zeta
from scipy.optimize import brentq
from scipy.signal import fftconvolve
import math
import csv
from pathlib import Path

mp.mp.dps = 70
ROOT = Path.cwd()
LD = np.longdouble
PI = LD(str(mp.pi))


def G(x):
    return spence(1 - np.exp(1j * np.pi * np.asarray(x, dtype=float))).imag / np.pi


PEAK = G(1 / 3)
MU = 7 * zeta(3) / (4 * np.pi**2)
VAR = np.pi**2 / 180 - MU**2


def law_cdf(x):
    if x <= 0:
        return 0.0
    if x >= PEAK:
        return 1.0
    left = brentq(lambda t: G(t) - x, 0, 1 / 3)
    right = brentq(lambda t: G(t) - x, 1 / 3, 1)
    return 1 - (right - left)


def theoretical(n=8192):
    dx = PEAK / n
    edges = np.arange(n + 1) * dx
    prob = np.diff([law_cdf(x) for x in edges])
    assert abs(prob @ ((edges[:-1] + edges[1:]) / 2) - MU) < 2e-6
    out = {}
    mass = np.array([1.0])
    for h in range(1, 4):
        mass = fftconvolve(mass, prob)
        out[h] = (
            dx * (np.arange(len(mass) + 1) + (h - 1) / 2),
            np.r_[0.0, np.cumsum(mass)],
        )
    return out


def exact_digit(N, m, Q, p):
    """Exact floor of {N rho}/(2 Q rho), with rho = Q alpha - p > 0."""

    def floor_res(s):
        # All inputs to floor_res are nonnegative integers.
        return math.isqrt((s * Q) ** 2 * m * (m + 2)) // m - s * (Q + p)

    target = floor_res(N)
    lo, hi = 0, N // (2 * Q) + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if floor_res(N - 2 * mid * Q) >= target:
            lo = mid
        else:
            hi = mid
    return lo


def run(m, h, reference):
    ps = [0]
    qs = [1]
    pp, qq = 1, 0
    for digit in [m, 2] * h:
        ps.append(ps[-1] * digit + pp)
        qs.append(qs[-1] * digit + qq)
        pp, qq = ps[-2], qs[-2]
    Q = qs[-1]
    aa = 2 / (mp.mpf(m) + mp.sqrt(m * (m + 2)))
    residual = [LD(str(aa * q - p)) for q, p in zip(qs[::2], ps[::2])]
    assert Q < 1000000
    j = np.arange(Q, dtype=np.int64)
    u = (j * ps[-1] % Q).astype(LD) / Q + j * residual[-1] / Q
    u %= 1
    sine = np.sin(PI * np.minimum(u, 1 - u))
    lp = np.r_[LD(0), np.cumsum(np.log(2 * sine[1:]))]
    vectors = np.asarray(np.exp(np.clongdouble(1j) * PI * u), dtype=complex)
    order = np.argsort(u[1:]) + 1
    # Every positive even N for small runs; deterministic strided subset for larger checks.
    count = (Q - 1) // 2
    sample = (
        2 * (np.arange(count) + 1)
        if count <= 5500
        else 2 * np.linspace(1, count, 401).round().astype(int)
    )
    out = []
    for N in sample:
        vals = -lp[1 : N + 1] - lp[N - 1 :: -1]
        top = np.max(vals)
        chain = vectors[1 : N + 1] * np.exp(np.asarray(vals - top, dtype=float))
        partial = np.cumsum(chain[order[order <= N] - 1])
        log_gain = float(top + np.log(2 * np.max(np.abs(2 * partial - partial[-1]))))
        phases = [float((N * r) % 1) for r in residual[:-1]]
        split = max(
            1,
            sum(
                exact_digit(int(N), m, q, p) * q
                for q, p in zip(qs[::2], ps[::2])
                if q <= N
            ),
        )

        assert split <= N
        single = float(np.log(2) - lp[split] - lp[N - split])
        assert single <= log_gain + 1e-9
        out.append((N, log_gain / m, sum(G(phases)), (log_gain - single) / m, split))
    data = np.asarray(out)
    obs, pred = data[:, 1], data[:, 2]
    a = np.sort(obs)
    cdf = np.interp(a, *reference[h])
    d = max(
        np.max(np.arange(1, len(a) + 1) / len(a) - cdf),
        np.max(cdf - np.arange(len(a)) / len(a)),
    )
    desc = [
        m,
        h,
        Q,
        len(a),
        len(a) == count,
        np.mean(obs),
        h * MU,
        np.var(obs),
        h * VAR,
        np.max(abs(obs - pred)),
        np.max(data[:, 3]),
        d,
    ]
    return desc, data


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization.")
    assert exact_digit(6, 16, 1, 0) == 3
    theory = theoretical()
    rows = []
    with (ROOT / "distribution_samples.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "m",
                "h",
                "N",
                "log_gain_over_m",
                "phase_sum",
                "split_gap_over_m",
                "split_index",
            ]
        )
        for h, ms in [
            (1, [16, 32, 64, 84, 128, 256, 338, 512, 1024, 2048, 4096]),
            (2, [8, 16, 32, 48, 64, 128, 256]),
            (3, [4, 6, 8, 10, 16, 24]),
        ]:
            for m in ms:
                desc, data = run(m, h, theory)
                rows.append(desc)
                for n, x, y, z, idx in data:
                    writer.writerow([m, h, int(n), x, y, z, int(idx)])
                print(
                    m,
                    h,
                    len(data),
                    "max dev %.6g  CDF diagnostic %.6g"
                    % tuple(desc[i] for i in (-3, -1)),
                    flush=True,
                )
    with (ROOT / "distribution_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "m",
                "h",
                "Q_h",
                "cases",
                "all_even",
                "mean",
                "limiting_mean",
                "variance",
                "limiting_variance",
                "max_phase_deviation",
                "max_split_gap",
                "estimated_CDF_distance",
            ]
        )
        writer.writerows(rows)
    with (ROOT / "limit_cdf.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["h", "gain", "probability"])
        for h, (x, y) in theory.items():
            for t, s in zip(x[::8], y[::8]):
                writer.writerow([h, t, s])
    print(
        "Total",
        sum(r[3] for r in rows),
        "including",
        sum(r[3] for r in rows if r[4]),
        "across complete ranges.",
    )


if __name__ == "__main__":
    main()

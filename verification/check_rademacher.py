"""Numerical checks of the exact formula (Theorem 1.1) and of the tail bound.

Part A (floating point, numpy):
  Truncate the series (1.4) at c <= CMAX and compare with the exact integers
  a(n) for 1 <= n <= NMAX.  Also check the asymptotic expansion (1.6).

Part B (80-digit decimal arithmetic):
  E(n) = a(n) - M(n), with M(n) = 4 pi/(9 sqrt n) cos(2 pi (n-1)/9) I_1(4 pi sqrt(n)/9).
  Check |E(n)| < 33 exp(2 pi sqrt(n)/9)            (Proposition 4.1)
  and   |M(n)| > |E(n)| for n >= 324               (Section 5)
  for every n up to NB.

Usage: python3 check_rademacher.py [NMAX] [CMAX] [NB]
"""

import math
import sys
from decimal import Decimal, getcontext
from math import gcd

import numpy as np
from scipy.special import iv

from common import a_coeffs


# ---------------------------------------------------------------- Part A
def truncated_rademacher(NMAX, CMAX):
    ns = np.arange(1, NMAX + 1, dtype=float)
    total = np.zeros(NMAX)
    for c in range(9, CMAX + 1, 9):
        d = np.array([x for x in range(c) if x % 9 in (1, 8) and gcd(x, c) == 1])
        dbar = np.array([pow(int(x), -1, c) for x in d])
        phase = (np.outer(np.arange(1, NMAX + 1), d) - dbar[None, :]) % c
        K = np.cos(2 * np.pi * phase / c).sum(axis=1)
        total += K / c * iv(1, 4 * np.pi * np.sqrt(ns) / c)
    return 2 * np.pi / np.sqrt(ns) * total


def part_a(NMAX=150, CMAX=2700):
    a = a_coeffs(NMAX)
    approx = truncated_rademacher(NMAX, CMAX)
    worst = max(abs(approx[n - 1] - a[n]) for n in range(1, NMAX + 1))
    for n in range(1, NMAX + 1):
        assert round(approx[n - 1]) == a[n], (n, approx[n - 1], a[n])
    print(f"[ok] series (1.4) truncated at c <= {CMAX} rounds to a(n) "
          f"for 1 <= n <= {NMAX} (max abs error {worst:.3f})")
    big = a_coeffs(3001)
    for n in (1001, 2003, 3001):
        x = 4 * math.pi * math.sqrt(n) / 9
        lead = (math.sqrt(2) / 3 * math.cos(2 * math.pi * (n - 1) / 9) * n ** -0.75
                * math.exp(x)
                * (1 - 27 / (32 * math.pi * math.sqrt(n))
                   - 1215 / (2048 * math.pi ** 2 * n)))
        rel = abs(big[n] / lead - 1)
        print(f"     n = {n}: a(n)/asymptotic - 1 = {rel:.2e}  (n^-3/2 = {n ** -1.5:.2e})")
        assert rel < 10 * n ** -1.5


# ---------------------------------------------------------------- Part B
def dec_pi():
    def arctan_inv(x):
        x = Decimal(x)
        s, term, k, x2 = Decimal(0), 1 / x, 1, x * x
        while term != 0:
            s += term / k if (k // 2) % 2 == 0 else -term / k
            term /= x2
            k += 2
        return s
    return 4 * (4 * arctan_inv(5) - arctan_inv(239))


def dec_cos(x):
    s, term, k = Decimal(0), Decimal(1), 0
    while abs(term) > Decimal(10) ** (-getcontext().prec - 5):
        s += term
        term = -term * x * x / ((k + 1) * (k + 2))
        k += 2
    return s


def dec_I1(x):
    half = x / 2
    term = s = half
    j = 0
    while True:
        j += 1
        term = term * half * half / (j * (j + 1))
        s += term
        if term < s * Decimal(10) ** (-getcontext().prec):
            return s


def part_b(NB=4000):
    getcontext().prec = 90
    PI = dec_pi()
    COS = [dec_cos(2 * PI * k / 9) for k in range(9)]
    a = a_coeffs(NB)
    worst = Decimal(0)
    for n in range(1, NB + 1):
        sn = Decimal(n).sqrt()
        x = 4 * PI * sn / 9
        M = 4 * PI / (9 * sn) * COS[(n - 1) % 9] * dec_I1(x)
        E = Decimal(a[n]) - M
        ratio = abs(E) / (x / 2).exp()          # |E| / exp(2 pi sqrt n / 9)
        worst = max(worst, ratio)
        assert ratio < 33, n
        if n >= 324:
            assert abs(M) > abs(E), n
    print(f"[ok] |E(n)| < 33 exp(2 pi sqrt n/9) for 1 <= n <= {NB} "
          f"(largest observed ratio {float(worst):.4f})")
    print(f"[ok] |M(n)| > |E(n)| for 324 <= n <= {NB}")


if __name__ == "__main__":
    args = [int(x) for x in sys.argv[1:]]
    part_a(args[0] if len(args) > 0 else 150, args[1] if len(args) > 1 else 2700)
    part_b(args[2] if len(args) > 2 else 4000)

"""Numerical check that T is invariant under Gamma_1(9) (and -I), but not under
elements of Gamma_0(9) with d = +-2, +-4 (mod 9); and that T has no pole at
any cusp other than infinity.

T(tau) = q^{-1} prod_{m>=0} (1-q^{9m+2})(1-q^{9m+4})(1-q^{9m+5})(1-q^{9m+7})
                           / ((1-q^{9m+1})(1-q^{9m+8}))^2.

Usage: python3 check_modularity.py
"""

import cmath
import math
from math import gcd


def T(tau, tol=1e-16):
    q = cmath.exp(2j * math.pi * tau)
    val = 1 / q
    m = 0
    while True:
        b = 9 * m
        num = (1 - q ** (b + 2)) * (1 - q ** (b + 4)) * (1 - q ** (b + 5)) * (1 - q ** (b + 7))
        den = ((1 - q ** (b + 1)) * (1 - q ** (b + 8))) ** 2
        val *= num / den
        if abs(q ** (b + 1)) < tol:
            return val
        m += 1


def act(g, tau):
    a, b, c, d = g
    return (a * tau + b) / (c * tau + d)


MATRICES = [
    (1, 1, 0, 1), (1, 0, 9, 1), (-1, 0, 9, -1), (10, 1, 9, 1), (8, -1, 9, -1),
    (19, 2, 9, 1), (1, 0, 18, 1), (28, 3, 9, 1), (1, 0, 27, 1), (17, -2, 9, -1),
    (-8, 1, -9, 1),
    # not in +-Gamma_1(9): d = +-2, +-4 (mod 9)
    (5, 1, 9, 2), (7, 3, 9, 4), (2, 1, 9, 5), (4, 3, 9, 7),
]
POINTS = [0.1 + 0.9j, -0.23 + 0.6j, 0.37 + 1.3j]


def main():
    for g in MATRICES:
        a, b, c, d = g
        assert a * d - b * c == 1 and c % 9 == 0
        expected = d % 9 in (1, 8)
        for z in POINTS:
            lhs, rhs = T(act(g, z)), T(z)
            same = abs(lhs - rhs) < 1e-8 * max(1, abs(rhs))
            assert same == expected, (g, z, lhs, rhs)
        print(f"  {g}: {'invariant' if expected else 'not invariant (as expected)'}")
    print("[ok] T is invariant exactly under the tested elements with d = +-1 (mod 9)")
    cusps()


def cusps():
    """T(gamma(iy)) stays bounded as y grows for every cusp a/c with c | 9, c < 9.

    A pole of width w <= 9 would multiply |T| by at least exp(2 pi 16/9) > 70000
    between y = 16 and y = 32.
    """
    count = 0
    for c in (1, 3):
        for a in range(9):
            if gcd(a, c) != 1:
                continue
            d = next(d for d in range(1, 10 * c + 1) if (a * d - 1) % c == 0)
            b = (a * d - 1) // c
            g = (a, b, c, d)
            vals = [abs(T(act(g, 1j * y))) for y in (8.0, 16.0, 32.0)]
            assert vals[2] < 2 * max(vals[0], 1.0), (g, vals)
            count += 1
    print(f"[ok] T stays bounded at all {count} tested cusps a/c with c | 9, c < 9 "
          "(so its only pole is at infinity)")


if __name__ == "__main__":
    main()

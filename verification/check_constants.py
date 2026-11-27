"""Checks of every numerical constant used in Sections 3-5.

Rational inequalities are checked exactly with fractions.Fraction; facts
about special functions are checked on fine grids as a sanity check of the
analytic arguments in the manuscript.

Usage: python3 check_constants.py
"""

import math
from fractions import Fraction as F

from scipy.integrate import quad
from scipy.special import ive

from common import tau


def ok(msg):
    print("[ok]", msg)


def main():
    # ---- Lemma 3.1:  C = (4/9)(1 + 2 cos(pi/9)) < 1.28
    s = sum(abs(math.cos(2 * math.pi * h / 9)) for h in range(9))
    assert abs(s - (2 + 4 * math.cos(math.pi / 9))) < 1e-12
    # cos 20 deg = cos 40 deg + cos 80 deg  (sum-to-product)
    assert abs(math.cos(math.pi / 9) - math.cos(2 * math.pi / 9) - math.cos(4 * math.pi / 9)) < 1e-12
    assert math.cos(math.pi / 9) < 0.94
    assert F(4, 9) * (1 + 2 * F(94, 100)) == F(128, 100)
    ok("sum_h |cos(2 pi h/9)| = 2 + 4 cos(pi/9); C = (4/9)(1+2cos(pi/9)) < (4/9)(2.88) = 1.28")

    # ---- Proposition 4.1:  (4 pi^2 C / 9)(zeta(3/2)^2 - 1) < 33
    assert F(31416, 10000) ** 2 < F(987, 100) and math.pi < 3.1416
    K = 10 ** 6
    zeta_upper = sum(k ** -1.5 for k in range(1, K)) + K ** -1.5 + 2 / math.sqrt(K)
    assert zeta_upper < 2.62
    const = 4 * F(987, 100) * F(128, 100) / 9 * (F(262, 100) ** 2 - 1)
    assert const < 33
    true_const = (4 * math.pi ** 2 * 4 / 9 * (1 + 2 * math.cos(math.pi / 9)) / 9
                  * (2.6123753486854883 ** 2 - 1))
    ok(f"tail constant < {float(const):.3f} < 33 (actual value {true_const:.3f})")
    assert all(tau(9 * m) <= 3 * tau(m) for m in range(1, 20001))
    ok("tau(9m) <= 3 tau(m) for m <= 20000 (tau is submultiplicative)")

    # ---- Bessel facts
    for k in range(1, 20001):
        x = k / 100
        I = ive(1, x)
        assert I <= x / 2 + 1e-15
        if x >= 1:
            assert I > 2 / (9 * math.pi * math.sqrt(x))
    ok("I_1(x) <= (x/2) e^x on (0,200] and I_1(x) > 2 e^x/(9 pi sqrt x) on [1,200]")
    J, _ = quad(lambda v: math.exp(-v) * math.sqrt(v), 0, 1)
    assert J > 2 / (3 * math.e) > 2 / 9
    ok(f"int_0^1 e^-v sqrt v dv = {J:.5f} > 2/(3e) > 2/9")
    worst = 0.0
    for x in (20, 40, 80, 160, 320, 640):
        br = ive(1, x) * math.sqrt(2 * math.pi * x)
        worst = max(worst, abs(br - (1 - 3 / (8 * x) - 15 / (128 * x * x))) * x ** 3)
    assert worst < 1
    ok(f"I_1 asymptotic bracket error * x^3 <= {worst:.3f} on [20, 640]")
    # (1.6) constants from x = 4 pi sqrt(n)/9
    x_coef = 4 * math.pi / 9
    assert abs(3 / (8 * x_coef) - 27 / (32 * math.pi)) < 1e-15
    assert abs(15 / (128 * x_coef ** 2) - 1215 / (2048 * math.pi ** 2)) < 1e-15
    assert abs((4 * math.pi / 9) / math.sqrt(2 * math.pi * x_coef) - math.sqrt(2) / 3) < 1e-15
    ok("constants sqrt2/3, 27/(32 pi), 1215/(2048 pi^2) in (1.6) are correct")

    # ---- Section 5
    # min |cos(2 pi k/9)| = sin(pi/18) > 1/6, via sin x > x - x^3/6 and pi > 3.14
    xlo = F(314, 100) / 18
    assert xlo - xlo ** 3 / 6 > F(1, 6)
    assert min(abs(math.cos(2 * math.pi * k / 9)) for k in range(9)) == math.sin(math.pi / 18) or \
        abs(min(abs(math.cos(2 * math.pi * k / 9)) for k in range(9)) - math.sin(math.pi / 18)) < 1e-15
    ok("min_k |cos(2 pi k/9)| = sin(pi/18) > 1/6")
    # x = 4 pi sqrt(n)/9 >= 1 for n >= 1
    assert 4 * F(3) / 9 > 1
    # |M(n)| > 2/(81 sqrt pi) n^{-3/4} e^x > (1/72) ...:  81 sqrt(pi) < 144 <=> pi < (144/81)^2
    assert F(31416, 10000) < F(144, 81) ** 2
    ok("|M(n)| > (1/72) n^{-3/4} exp(4 pi sqrt n/9), since pi < (16/9)^2")
    # dominance threshold: exp(2 pi sqrt n / 9) > 72 * 33 n^{3/4} = 2376 n^{3/4} for n >= 324
    assert 72 * 33 == 2376
    assert F(425, 100) ** 2 > 18                         # sqrt 18 < 4.25
    rhs = 2376 * 18 * F(425, 100)                         # > 2376 * 324^{3/4}
    assert F(164, 100) ** 2 < math.e                      # e^{1/2} > 1.64
    lhs_lower = F(2718, 1000) ** 12 * F(164, 100)         # < e^{12.5} < e^{4 pi}
    assert 4 * math.pi > 12.5 and lhs_lower > rhs
    ok(f"e^(4 pi) > e^12.5 > {float(lhs_lower):.0f} > {float(rhs):.0f} > 2376 * 324^(3/4)")
    assert all(math.pi / (9 * math.sqrt(n)) - 3 / (4 * n) > 0 for n in range(5, 100000))
    ok("exp(2 pi sqrt n/9)/n^{3/4} is increasing for n >= 5")
    first = next(n for n in range(1, 10 ** 5)
                 if all(math.exp(2 * math.pi * math.sqrt(m) / 9) > 2376 * m ** 0.75
                        for m in range(n, n + 2000)))
    ok(f"(5.4) in fact holds from n = {first} on; the manuscript uses n >= 324")


if __name__ == "__main__":
    main()

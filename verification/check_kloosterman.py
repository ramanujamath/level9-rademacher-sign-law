"""Checks on the restricted Kloosterman sums.

For 9 | c:
    K9(n; c)   = sum_{d mod c, (d,c)=1, d = +-1 (9)} e((n d - dbar)/c)
    S(A, B; c) = sum_{d mod c, (d,c)=1} e((A d + B dbar)/c)

Checked for every c = 9, 18, ..., CMAX and every n mod c:
  (a) K9(n;9) = 2 cos(2 pi (n-1)/9)                              (eq. (1.5))
  (b) K9 = (2/9) sum_h cos(2 pi h/9) S(n + h c/9, -1; c)          (eq. (3.2))
  (c) |S(m,-1;c)| <= tau(c) sqrt(c)                                (Weil bound)
  (d) |K9(n;c)| <= (4/9)(1 + 2 cos(pi/9)) tau(c) sqrt(c)           (Lemma 3.1)
  (e) cubic-character splitting K9 = (S + S_chi + S_chibar)/3     (Remark 6.2)
  (f) for c = 9m with 3 not dividing m:
      K9(n;9m) = 2 cos(2 pi mbar (n-1)/9) S(-n * inv(81), 1; m)    (Remark 6.2)
Also: sum_{h mod 9} |cos(2 pi h/9)| = 2 + 4 cos(pi/9).

Floating point is used for the exponential sums; tolerance 1e-8.

Usage: python3 check_kloosterman.py [CMAX]
"""

import cmath
import math
import sys

from common import tau, units

TOL = 1e-8
OMEGA = cmath.exp(2j * math.pi / 3)
# cubic character mod 9 with chi(2) = omega; 2 generates (Z/9)^*
CHI = {}
g = 1
for k in range(6):
    CHI[g] = OMEGA ** k
    g = g * 2 % 9


def e(x):
    return cmath.exp(2j * math.pi * x)


def S(A, B, c, U, inv, w=lambda d: 1):
    return sum(w(d) * e(((A * d + B * inv[d]) % c) / c) for d in U)


def main(CMAX=360):
    C_const = 4 / 9 * (1 + 2 * math.cos(math.pi / 9))
    s = sum(abs(math.cos(2 * math.pi * h / 9)) for h in range(9))
    assert abs(s - (2 + 4 * math.cos(math.pi / 9))) < 1e-12
    worst_weil = worst_K = 0.0
    for c in range(9, CMAX + 1, 9):
        U = units(c)
        inv = {d: pow(d, -1, c) for d in U}
        t = tau(c)
        m = c // 9
        for n in range(c):
            K = sum(e(((n * d - inv[d]) % c) / c) for d in U if d % 9 in (1, 8))
            assert abs(K.imag) < TOL
            if c == 9:
                assert abs(K - 2 * math.cos(2 * math.pi * (n - 1) / 9)) < TOL
            g_ = 2 / 9 * sum(math.cos(2 * math.pi * h / 9) * S(n + h * m, -1, c, U, inv)
                             for h in range(9))
            assert abs(K - g_) < 1e-7, ("additive", c, n)
            s0 = S(n, -1, c, U, inv)
            s1 = S(n, -1, c, U, inv, lambda d: CHI[d % 9])
            s2 = S(n, -1, c, U, inv, lambda d: CHI[d % 9].conjugate())
            assert abs(K - (s0 + s1 + s2) / 3) < 1e-7, ("cubic", c, n)
            if m % 3 != 0:
                mbar = pow(m, -1, 9)
                if m == 1:
                    Sm = 1
                else:
                    Um = units(m)
                    i81 = pow(81, -1, m)
                    Sm = sum(e(((-n * i81 * x + pow(x, -1, m)) % m) / m) for x in Um)
                rhs = 2 * math.cos(2 * math.pi * mbar * (n - 1) / 9) * Sm
                assert abs(K - rhs) < 1e-7, ("CRT", c, n)
            worst_weil = max(worst_weil, abs(s0) / (t * math.sqrt(c)))
            worst_K = max(worst_K, abs(K) / (t * math.sqrt(c)))
        print(f"  c = {c:4d}: all identities hold for every n mod c")
    assert worst_weil <= 1 + TOL and worst_K <= C_const + TOL
    print(f"[ok] (1.5), (3.2), Remark 6.2 identities verified for 9 | c <= {CMAX}")
    print(f"[ok] max |S(n,-1;c)|/(tau(c) sqrt c) = {worst_weil:.4f} <= 1")
    print(f"[ok] max |K9(n;c)|/(tau(c) sqrt c)   = {worst_K:.4f} "
          f"<= (4/9)(1+2cos(pi/9)) = {C_const:.4f}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 360)

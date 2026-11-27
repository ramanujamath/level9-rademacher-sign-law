"""Exact checks on the coefficients a(n).

1. The recurrence (5.7) agrees with direct expansion of the product.
2. The first terms agree with OEIS A245421.
3. For 1 <= n <= N (default 10000), a(n) != 0 and
       sgn a(n) = sgn cos(2 pi (n-1)/9),
   i.e. a(n) > 0 for n = 0,1,2,3,8 (mod 9) and a(n) < 0 for n = 4,5,6,7 (mod 9).
   The manuscript needs this only for n <= 323 (Lemma 5.1); the larger
   range is a safety margin.
4. The cosine predictor computed from (n-1) mod 9 agrees with floating-point
   cos(2 pi (n-1)/9), which never vanishes.

Integer arithmetic only (except item 4).

Usage: python3 check_coefficients.py [N]
"""

import math
import sys

from common import a_coeffs, p_by_product, p_by_recurrence, predicted_sign

# OEIS A245421, offset -1: a(-1), a(0), a(1), ...
OEIS = [1, 2, 2, 2, 1, -1, -2, -3, -2, 1, 4, 6, 5, 1, -5, -11, -12, -7, 3, 15,
        22, 19, 5, -15, -32, -36, -22, 8, 40, 58, 50, 12, -41, -84, -93, -54,
        22, 103, 148, 124, 32, -96, -200, -219, -128, 46, 231, 330, 275, 67,
        -216, -439, -477, -275, 107, 501, 708, 590, 146]


def main(N=10000):
    M = 1500
    assert p_by_recurrence(M) == p_by_product(M), "recurrence != product"
    print(f"[ok] recurrence agrees with direct product expansion up to q^{M}")

    p = p_by_recurrence(len(OEIS))
    assert p[:len(OEIS)] == OEIS
    print(f"[ok] first {len(OEIS)} terms match OEIS A245421")

    for k in range(9):
        c = math.cos(2 * math.pi * k / 9)
        assert abs(c) > 0.17 and (c > 0) == (predicted_sign(k + 1) > 0)
    print("[ok] cos(2 pi k/9) != 0 for all k, min |cos| = sin(pi/18) = "
          f"{math.sin(math.pi / 18):.5f}; sign set {{0,1,2,3,8}} mod 9 is correct")

    a = a_coeffs(N)
    for n in range(1, N + 1):
        assert a[n] != 0, n
        assert (a[n] > 0) == (predicted_sign(n) > 0), n
    print(f"[ok] sign law of Theorem 1.3 holds for 1 <= n <= {N} (no zeros)")
    print(f"     a({N}) has {len(str(abs(a[N])))} digits")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10000)

"""Shared helpers for the verification scripts.

Notation follows the manuscript:

    T(tau) = q^{-1} (q^2, q^4, q^5, q^7; q^9)_inf / (q, q^8; q^9)_inf^2
           = q^{-1} + 2 + sum_{n >= 1} a(n) q^n,
    P(q)   = q T = prod_{j >= 1} (1 - q^j)^{rho(j)} = sum_{r >= 0} p(r) q^r,
    a(n)   = p(n + 1).

Everything that produces coefficients uses exact integer arithmetic.
"""

from math import gcd

RHO = {0: 0, 1: -2, 2: 1, 3: 0, 4: 1, 5: 1, 6: 0, 7: 1, 8: -2}


def rho(j):
    """Exponent of (1 - q^j) in P(q)."""
    return RHO[j % 9]


def p_by_recurrence(N):
    """p(0..N) from r p(r) = sum_{k=1}^r B(k) p(r-k), B(k) = -sum_{d|k} d rho(d)."""
    B = [0] * (N + 1)
    for d in range(1, N + 1):
        w = d * rho(d)
        if w:
            for k in range(d, N + 1, d):
                B[k] -= w
    p = [0] * (N + 1)
    p[0] = 1
    for r in range(1, N + 1):
        s = 0
        for k in range(1, r + 1):
            s += B[k] * p[r - k]
        if s % r:
            raise AssertionError(f"non-exact division at r={r}")
        p[r] = s // r
    return p


def p_by_product(N):
    """p(0..N) by multiplying out the product directly (independent check)."""
    c = [0] * (N + 1)
    c[0] = 1
    for j in range(1, N + 1):
        e = rho(j)
        for _ in range(abs(e)):
            if e > 0:   # multiply by (1 - q^j)
                for i in range(N, j - 1, -1):
                    c[i] -= c[i - j]
            else:       # multiply by 1/(1 - q^j)
                for i in range(j, N + 1):
                    c[i] += c[i - j]
    return c


def a_coeffs(N):
    """a(1..N) as a dict, via the recurrence."""
    p = p_by_recurrence(N + 1)
    return {n: p[n + 1] for n in range(1, N + 1)}


def predicted_sign(n):
    """Sign of cos(2 pi (n-1)/9); never zero.  Positive iff n = 0,1,2,3,8 (mod 9)."""
    return 1 if n % 9 in (0, 1, 2, 3, 8) else -1


def units(c):
    return [d for d in range(c) if gcd(d, c) == 1]


def tau(n):
    """Number of divisors."""
    t, m, p = 1, n, 2
    while p * p <= m:
        e = 0
        while m % p == 0:
            m //= p
            e += 1
        t *= e + 1
        p += 1
    if m > 1:
        t *= 2
    return t

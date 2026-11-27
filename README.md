# Rademacher expansions and a period-nine sign law for a generalized eta Hauptmodul


This repository contains a paper and its verification code. The paper studies
the coefficients a(n) of the Γ1(9) Hauptmodul

$$T=q^{-1}\frac{(q^2,q^4,q^5,q^7;q^9)_\infty}{(q,q^8;q^9)_\infty^2}=q^{-1}+2+\sum_{n\ge1}a(n)q^n
\qquad(\text{OEIS A245421}).$$

**Main result:** for every n ≥ 1, a(n) ≠ 0 and sgn a(n) = sgn cos(2π(n−1)/9).
Concretely, a(n) > 0 when n ≡ 0,1,2,3,8 (mod 9), and a(n) < 0 when
n ≡ 4,5,6,7 (mod 9).

The main ingredients are:

- an exact convergent Rademacher-type series for a(n), whose terms involve
  Kloosterman sums restricted to d ≡ ±1 (mod 9);
- an explicit bound on all terms after the first, using only the classical
  Weil bound, which shows that the first term decides the sign for n ≥ 324;
- an exact integer computation of a(1), …, a(323).

## Contents

| Path | What it is |
|---|---|
| `paper/level9_rademacher_sign_law.tex`, `.pdf` | Revised manuscript |
| `paper/original/` | The original draft, kept for reference |
| `AUDIT.md` | What was checked and changed, and why |
| `verification/` | Verification scripts |

## Running the checks

```bash
pip install -r requirements.txt
cd verification
python3 run_all.py        # about 15 s
```

| Script | Checks |
|---|---|
| `check_coefficients.py [N]` | Exact a(n) by recurrence and by direct expansion, against OEIS; the sign law (Lemma 5.1, Thm 1.3) up to N = 10 000 |
| `check_modularity.py` | Γ1(9)-invariance of T; boundedness at the other cusps |
| `check_kloosterman.py [C]` | (1.5), (3.2), the Weil bound, Lemma 3.1 and the identities of Remark 6.2, for all 9 \| c ≤ C and all n mod c |
| `check_rademacher.py` | The truncated exact formula (1.4) against a(n); the asymptotic (1.6); with 90-digit precision, Prop. 4.1 and main-term dominance for 324 ≤ n ≤ 4000 |
| `check_constants.py` | Every numerical inequality in Sections 3–5 |

To build the PDF, run `cd paper && latexmk -pdf level9_rademacher_sign_law.tex`.

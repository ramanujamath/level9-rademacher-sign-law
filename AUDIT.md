# Audit of the original manuscript

This file records what was checked in the original draft
(`paper/original/level9_rademacher_sign_original.pdf`) and what changed in the
revised manuscript (`paper/level9_rademacher_sign_law.tex`). Numbers refer to
the revised version unless stated.

## 1. Verdict

The main theorem is **correct**: every a(n), n ≥ 1, has the sign of
cos(2π(n−1)/9), and no a(n) vanishes. I checked every step and every constant
in the draft. The only genuine weakness is the twisted Kloosterman bound
(item 3.1 below), which has been replaced by an argument that needs only the
classical Weil bound.

**Novelty.** A literature search (OEIS A245421; recent work on sign patterns
of theta and eta quotients, including Banerjee–Bringmann–Heim–Kane,
arXiv:2610.41569, and Chan–Yesilyurt, Pacific J. Math. 2006) found no earlier
proof of this sign law. Banerjee et al. treat only quotients of the form
(q,q^{m−1};q^m)^ℓ/(q²,q^{m−2};q^m)^ℓ, which does not include this product.
Before submitting, it is still worth checking the general sign-periodicity
theorems of Chan–Yesilyurt and of Richmond–Szekeres type asymptotics.

## 2. What was checked

| Item | Status |
|---|---|
| Product (1.1), ρ = (−2,1,0,1,1,0,1,−2,0), and the first 59 terms against OEIS A245421 | ✔ exact |
| T is Γ1(9)-invariant, and not invariant for d ≡ ±2, ±4 (mod 9) | ✔ numerical |
| T is bounded at all cusps a/c with c ∈ {1, 3}, so its only pole is at ∞ | ✔ numerical |
| Double-coset parametrisation (Lemma 2.1) | ✔ |
| Exact formula (1.4), including its normalisation | ✔ truncated series reproduces a(n), n ≤ 150, to within 0.013 |
| K9(n;9) = 2cos(2π(n−1)/9); the cosine never vanishes; positive classes {0,1,2,3,8} | ✔ |
| Asymptotic (1.6): constants √2/3, 27/(32π), 1215/(2048π²) | ✔ re-derived; relative error 2·10⁻⁷ at n = 3001 |
| Draft's Proposition 3.1 (CRT reduction for c = 9m, 3 ∤ m) | ✔ correct (numerically, for all c ≤ 360) but **unused** in the proof; moved to Remark 6.2 |
| Cubic-character decomposition (draft eq. (10)) | ✔ correct; now Remark 6.2 |
| Draft constants: 178, 1/9 cosine bound, 2/243, threshold n ≥ 625 | ✔ all valid, given the draft's Lemma 3.2 |
| Recurrence (5.7) | ✔ agrees with direct product expansion |
| Sign law | ✔ exact, up to n = 10 000 |

## 3. Changes to the argument

1. **Twisted Kloosterman bound replaced.** The draft bounded the χ-twisted sums
   by citing Carmichael–Kimmel (Mathematika 2026, Lemma 2.5), with g(9) = √3,
   to get |K9| < 5τ(c)√c. I could not verify that citation or its
   hypotheses. The revised Lemma 3.1 instead detects d ≡ ±1 (mod 9) with
   additive characters, using identity (3.2), and applies only the classical
   Weil bound for ordinary Kloosterman sums. This gives the sharper constant
   C = (4/9)(1 + 2cos(π/9)) ≈ 1.28. The Carmichael–Kimmel reference is
   dropped.
2. **New constants:** the tail bound is |E(n)| < 33 e^{2π√n/9} (was 178).
   The cosine lower bound is sin(π/18) > 1/6 (was 1/9). The main term
   satisfies |M(n)| > n^{−3/4}e^{4π√n/9}/72. Together these move the
   dominance threshold to **n ≥ 324** (was 625), so the finite check is now
   n ≤ 323. Every inequality is verified in `check_constants.py`, with the
   rational ones checked exactly.
3. The section on the cubic character is now a remark, because the proof no
   longer needs it. The abstract no longer mentions it.

## 4. Minor issues fixed

- The draft's abstract and introduction said the "cubic-character
  decomposition gives an effective bound". In the draft, the bound actually
  came from the cited twisted Weil bound. That is now moot.
- The draft's sentence "The cosine in (5) never vanishes on integral n" now
  has a reason attached.
- In the draft's proof of the main-term bound, "Since π < 4" was used to pass
  from 4/(243√π) to 2/243. This is valid, but the step is now explicit, with
  new constants.
- The ChatGPT story was moved out of the introduction. It now sits only in
  the Acknowledgments, together with a sentence on Claude's role, which the
  author should confirm.
- Defined everything the draft assumed: modular function, cusp, Hauptmodul,
  Kloosterman sum, I₁, and τ(c) as opposed to τ.
- Added a "Relation to other work" paragraph, references for sign periodicity
  of products, a data-availability statement, and kept the JIS-style
  "Sequences" line.

## 5. Items relying on citation (not re-proved here)

- T is a Hauptmodul for Γ1(9): Yang 2004, Table 1, no. 11; also stated in OEIS.
  This is supported numerically.
- The Niebur/Zuckerman exact-formula framework. This is supported by the
  numerical agreement in item 2.
- The Weil bound for composite moduli. The corollary number in
  Iwaniec–Kowalski should be checked against the printed book.
- DLMF section numbers: §10.40 for the asymptotic expansion and §10.32 for
  the integral representation.

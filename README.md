# Six congruences for a Rogers–Ramanujan quotient and its reciprocal

Anonymous. Submitted to the *Bulletin of the Belgian Mathematical Society – Simon Stevin*
(manuscript 261105-anon, version 1, 5 November 2026).

Let R(q) = (q;q⁵)∞(q⁴;q⁵)∞ / ((q²;q⁵)∞(q³;q⁵)∞) be the Rogers–Ramanujan continued fraction, and

    F(q) = R(q)⁵ / R(q⁵) = Σ C(n) qⁿ,    F(q)⁻¹ = Σ D(n) qⁿ.

**Theorem** (Baruah–Sarma, Ramanujan J. 67 (2025), Conjecture 8.2). For all n ≥ 0 and E ∈ {C, D},

    E(27n + 18) ≡ 0 (mod 3),   E(16n + 12) ≡ 0 (mod 4),   E(32n + 28) ≡ 0 (mod 8).

**Method.** Exact formulas for F + F⁻¹ and F − F⁻¹ in terms of eta products and the unary theta
series Σ χ₆₀(r) q^{r²}; eta multipliers give holomorphic forms of weight 27 (mod 3) and 64 (mod 4, 8)
at level 14400; level-preserving residue projections (a quadratic twist for mod 3, rational translates on
an index-2 subgroup for mod 4 and 8); Sturm's theorem reduces everything to finite exact certificates.

## Contents
- `paper/261105-anon-v1.pdf` — the submitted manuscript (18 pages).
- `verification/verify_mod3.py` — Appendix A.1: the mod-3 Sturm certificate (Sturm bound 77760,
  q-degree 174948, 2 × 6479 coefficients). About 1 s.
- `verification/verify_mod4_mod8.py` — Appendix A.2: the mod-4 and mod-8 certificates (Sturm bound 368640,
  q-degree 491493). About 8 s.
- `verification/direct_check.py` — an independent check that expands F and 1/F directly from the
  product, without using any identity from the paper, and tests all six congruences up to n = 30000
  (about 45 s).

The two certificate programs are transcribed from the appendix of the PDF; the only change is the
header comment naming the journal. Requires Python 3 and NumPy. Run without `-O`, since the programs
rely on `assert`.

# Merca's partition congruences

Manuscript and verification code for *Modular proofs of Merca's partition congruences and
quadratic-character proportionalities*.

For m ≥ 1 let A_m(n) = Σ_{r≥1} σ₁(r) p(n − mr): this is 1/m times the sum of all parts divisible by m,
taken over all partitions of n. The paper proves Merca's Conjectures 9–12 (RACSAM 2024):
A_m(ℓmn + r) ≡ 0 (mod ℓ) for ℓ ∈ {5, 7, 11, 13} and r in an explicit set of residues R_{ℓ,m}, for
nineteen prime pairs (ℓ, m), plus the exceptional pairs (5,2) and (13,13). It corrects one residue
(44, not 22, for (5,11)) and proves the proportionalities
24m A_m(n) ≡ (m + 24n − 1) p(n) (mod ℓ) on quadratic-character classes.

**Method:** a holomorphic eta-quotient lift, a weight-two Eisenstein series E₂(24τ) − mE₂(24mτ),
quadratic-character projections, and explicit Sturm bounds.

## Layout

```
manuscript/main.tex, sections/   rewritten manuscript (latexmk -pdf main.tex)
manuscript/main.pdf              compiled manuscript
manuscript/original/             the October 2026 draft (.doc and a PDF rendering)
verification/mlib.py             partitions, sigma_1, eta quotients, Ligozat cusp orders, F_p series
verification/check_*.py          the checks (see Section 7 of the manuscript)
verification/run_all.py          runs everything; logs in verification/logs/
AUDIT.md                         audit of the draft and summary of changes
```

## Reproducing the computations

Requirements: Python ≥ 3.9 and numpy.

```
cd verification && python3 run_all.py     # about 50 seconds
```

Last run: 179 checks passed, 0 failed.

| script | covers |
|---|---|
| `check_certificates.py` | all 19 pairs: eta-quotient data, the lift, Sturm data, every row of Table 1, Theorems 1.2–1.3, the all-class pairs |
| `check_residue_sets.py` | sizes of R_{ℓ,m}; the correction; completeness of the vanishing classes up to n ≤ 10⁶ |
| `check_exceptional.py` | the (5,2) certificate, Zuckerman's congruence and (13,13), Corollary 1.4 |

# Audit of "Modular proofs of Merca's partition congruences and quadratic-character proportionalities"

Draft audited: `manuscript/original/Modular_Proofs_Merca_With_MSC_2020.doc`, dated October 2026, 15 pages
when rendered. Rewrite: `manuscript/main.tex` (11 pages).

## 1. Summary

* **The mathematics holds up, and every number in the paper reproduces exactly.** That includes all
  nineteen rows of Table 1 (a, Sturm bound, cutoff J, and both counts), every finite hypothesis, the
  (5,2) certificate (index 9216, bound 25344, 633 checks) and the two all-class certificates (bounds
  22176 and 344448, with 412 and 6799 checks). 179 checks, 0 failures; see `verification/logs/SUMMARY.txt`.
* **The correction (44, not 22, in the (5,11) list) is right.** A₁₁(22) = 59 ≢ 0 (mod 5), while
  A₁₁(44) = 13380 ≡ 0.
* **The character description is complete.** This goes beyond the paper. For every pair, the residues
  r mod ℓm with A_m(ℓmn + r) ≡ 0 for all ℓmn + r ≤ 10⁶ are *exactly* the set R_{ℓ,m}: no class is
  missing and no extra class vanishes.
* **No mathematical error was found.** The main problems were presentation (§3), the broken
  reference numbering, and a few points of rigour to firm up (§2).

## 2. Mathematical review

**M1. Twisting levels.** Lemma 3.1 of the draft relies on the bound lcm(N, r·c_χ, r²) for the level
of a twist. The draft cites "[9, Proposition 3.1]" (Atkin–Li, but see M5) and the SageMath online
documentation. A software manual is not an acceptable citation for a theorem; the rewrite cites
Atkin–Li, Prop. 3.1 only. **Please confirm** that Atkin–Li's Proposition 3.1 is stated for all
forms in M_k(N, χ) and not only for newforms. This matters: the cruder bound N·r² (Shimura's book,
Prop. 3.64) would enlarge every Sturm bound and every finite range in Table 1.

**M2. Lemma 2.1 (cusp orders).** The draft's formula (14) was hard to follow. The rewrite replaces it
with a direct computation from Ligozat's formula: the bracket ℓ − 1 − h²/ℓ + a·d²h²/(ℓm) is ≥ 0 because
a ≥ m/ℓ. It also gives a short parity proof that (−1)^k m is a fundamental discriminant. All 32 cusp
orders were checked for each of the 19 pairs, and every one is ≥ 0.

**M3. An incorrect remark in the (5,2) section.** The draft says F₂ "can have Fourier exponents outside
43 + 8ℤ≥0 before reduction". This is false: K₂ ∈ q⁴³ℤ[[q⁸]] and Y₂, B₂ ∈ ℤ[[q⁸]], so every exponent is
43 + 8n. The remark was harmless and has been removed.

**M4. Theorem 1.2 is purely certificate-based.** The proportionality on the classes
(D/ℓ) ∈ {0, (−m/ℓ)} is proved class by class through Sturm bounds; the paper gives no structural reason
why exactly these classes work. The computations show that the restriction is essential: the
congruence fails at 78–92% of indices outside the allowed classes. A conceptual explanation would
strengthen the paper but is not needed for correctness.

**M5. Reference numbering is broken.** The printed list restarts at "1." after the first entry, so
every in-text citation from [2] on points to the wrong item. For example, "[9, Proposition 3.1]" (twisting)
lands on Sturm instead of Atkin–Li, and "[11, Theorem 9.18]" lands on Zhang–Liu–Yao instead of Stein.
The rewrite uses a single bibliography with labelled keys.

**M6. Missing standard inputs.** The eta-quotient criterion (holomorphy via Ligozat's cusp formula) was
used without a reference. The rewrite cites Ono, *The Web of Modularity*, Thms. 1.64–1.65.

## 3. Presentation problems fixed

* **Broken formulas.** The draft's equations are MathType images. In the .doc several render with "¿" in
  place of =, ≡ or floor brackets: in (14), in "Σδr_δ ¿ 24(aℓm−1)", in J := ⌊(B−s)/24⌋, in (31), and in
  "¿(r = 6, 32)" in Corollary 1.3. Merca's notation a*_{m,1}(n) appears as "a^{*¿(n¿}". All are fixed
  in LaTeX.
* **Unnumbered results cited by number.** "Proposition (Projected generating-function identity)" was cited
  as Prop 3.3 and "Proposition (Short certificates)" as Prop 5.1. Section headings were unnumbered but
  cited as "Section 3". Everything is now numbered with cross-references.
* **Overloaded symbols.** The draft used:
  - D for both q d/dq and 24n−1 (now ϑ for the derivative);
  - P for the partition series, P_{ℓ,m,ε,t}, P₀/P₁ and P₆;
  - R_m(n) next to R_{ℓ,m} (now c_m(n) and ℛ_{ℓ,m});
  - B_m, B_{ℓ,m} and B₂ (now ℰ_m, St_{ℓ,m}, and 𝓑 for the (5,2) case);
  - F_{ℓ,m}, the field F_ℓ and F₂ (now G_{ℓ,m}, 𝔽_ℓ, 𝓕);
  - W(t) (now Ω);
  - ε both as a generic sign and as ε_{ℓ,m}.
* **Table 1** had a duplicated header row.
* **New observation added.** A_m(n) is 1/m times the total of the parts divisible by m. This is the
  form of the statistic in the titles of Zhang–Liu–Yao and Xu–Liu–Yao, and it now appears in the
  abstract and introduction.
* **Theorem 1.2 now explicitly contains Theorem 1.1** for the nineteen pairs (through the classes
  D ≡ −m and, for ℓ ≤ 11, D ≡ 0).
* **Code availability.** The proof of Theorem 1.2 referred to an "archived complete C++17 certificate",
  and the data statement said code "may be supplied". Both now point to `verification/` in this repository.
* **AI-use statement.** It now mentions both ChatGPT (as in your draft) and Claude, which revised the
  exposition and wrote the verification programs. **Please check that the wording is accurate.**

## 4. Things I could not check

* **Merca's printed residue lists** (RACSAM 118 (2024), article 115) are behind a paywall, so I could not
  compare them line by line. Instead the code shows that R_{ℓ,m} is exactly the set of vanishing classes
  (§1), which pins down what a correct list must be.
* **Zuckerman's seven-term identity.** The congruence (6.2) that follows from it was verified directly
  through q^76922; the identity itself was not.

## 5. Draft → rewrite map

| Draft | Rewrite |
|---|---|
| Thm 1.1, Thm 1.2, Cor 1.3, Rem 1.4, Prop 1.5 | Thm 1.2, Thm 1.3, Cor 1.4, Rem 1.5, Prop 1.1 |
| Lemma 2.2 (partition–Eisenstein) | Lemma 2.1 |
| Lemma 2.1 (eta quotient), Lemma 2.3 (lift) | Lemma 3.1, Lemma 3.2 |
| Lemmas 3.1, 3.2; unnumbered Prop "3.3"; Prop 3.4; Thm 3.5 | Lemmas 4.1, 4.2; Prop 4.3; Thm 4.4 |
| Table 1, proofs, unnumbered Prop "5.1", Cor 5.2 | §5: Table 1, Prop 5.1, Cor 5.2 |
| (5,2), (13,13) | §6 (Lemma 6.1, Prop 6.2) |

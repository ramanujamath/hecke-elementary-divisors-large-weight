# Elementary divisors of Hecke operators in large weight at inert primes

**Author:** Sumit Kumar Jha

A manuscript, with verification scripts, on how far a Hecke operator at an inert prime is from
being onto, for algebraic modular forms on GL_k in very large parallel weight.

- [`paper/main.pdf`](paper/main.pdf): the manuscript, 9 pages
- [`paper/main.tex`](paper/main.tex): its source
- [`verification/`](verification): four scripts that check the ingredients by exact or exhaustive
  computation

## The result

Let ℓ have residue degree ν, let P be a power of ℓ, and let q = P^ν. Consider forms of parallel weight
a, with values in ⊗ Sym^a twisted by Frobenius powers. Take the Hecke operator for edges of type e,
normalised to the *halfway lattice*. Assume the size conditions

    0 < 2e ≤ k,   a⁴ ≤ q,   (νk log q/θ)⁵ P^{3e} ≤ a.

Then for every j₀ the operator maps the lattice of integral forms onto itself modulo ℓ^{j₀}, up to a
colength of (3 c_div + θ j₀) per basis vector, where c_div = ν a (P^{−2e} + e²/(kP)). So only a
proportion of order 1/P of the elementary divisors can be large.

The ingredients:

1. a **colength calculus**, which makes losses add under composition;
2. a Stepanov-type **root lemma**: an extreme monomial among all SL₂-translates has defect ≤ 0. The
   proof counts zeros against degree along a Frobenius-twisted line;
3. **deep forms**: forms all of whose translates are deep have total dimension at most c_div |B|,
   by the combinatorial Nullstellensatz with multiplicity;
4. **bounded defect**: these forms are counted against the volume of the cone cut out by
   Pieri-type inequalities, which is exactly one over the number of flags of GL_k(F_q);
5. an **averaging map** built from traces in Schur algebras.

## Status

This is a draft. It has not been refereed.

- **Proved in full:**
  - the colength calculus;
  - the pairing and the factorisation of the operator;
  - the two propositions on the ends and the middle, given the ingredients;
  - the assembly of the main theorem;
  - Stepanov's count;
  - the cone volume for k = 2, ν = 2.
- **Given in outline:** the root lemma, the deep-forms bound, the bounded-defect count and the
  averaging map. Their complete proofs are machine-checked in Lean, in the development cited below.
- **Checked by computation** (`verification/`, plain Python 3; numpy for Monte Carlo):
  - `check_root_lemma.py`: the root lemma, exhaustively over all SL₂(F_q)-translates, for
    q = 9, 25. It checks 135,504 extreme monomials and finds no exception. As a control, with
    weights outside the hypothesis the conclusion fails often.
  - `check_deep_forms.py`: exact dimensions of the spaces of deep forms over F_9 and F_25 for
    a ≤ 7. Both the intermediate bound and the total bound hold, and the intermediate bound is fairly
    sharp.
  - `check_cone_volume.py`: the defect-cone volume. It is exact for k = 2, ν = 2, and Monte Carlo
    for k = 2, ν ≤ 6, and for k = 3.
  - `check_colength.py`: the colength calculus on random integer matrices.

```sh
cd verification
python3 check_colength.py && python3 check_cone_volume.py
python3 check_deep_forms.py && python3 check_root_lemma.py   # about 20 s and 50 s
cd ../paper && latexmk -pdf main.tex
```

## Provenance

The theorem and its proof come from one section of a Lean 4 development
([lsernau/grh-lean](https://github.com/lsernau/grh-lean), theorem
`New.FrobeniusCycle.elementary_divisors`). That development implements a method of Levent Alpöge,
and its documents say the Lean text was written by Claude (Anthropic). The exposition this draft
starts from is `paper/GRH-reading.pdf` in
[gmailbob/verify-RH-Lean](https://github.com/gmailbob/verify-RH-Lean), Section 9. The manuscript and
scripts were written with Claude. The method and the formal proofs are due to those sources and are
credited in the paper.

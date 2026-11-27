#!/usr/bin/env python3
"""The root lemma (Theorem 5.2) over a finite field, by exhaustive search.

Set-up: nu = 2 letters, q = P^2, k = 2, root (u, u') = (0, 1); letter 0 even (z^+_0 = z_{1,0},
z^-_0 = z_{0,0}), letter 1 odd (z^+_1 = z_{0,1}, z^-_1 = z_{1,1}).  SL_2(F_q) acts on letter 0
by g and on letter 1 by Frob(g^{-t}).  For real weights lambda with
lambda(z^+_j) - lambda(z^-_j) in [1/2, 1], Theorem 5.2 (over a field, l = 0) says:

   if a monomial alpha of F has the least lambda-weight among all monomials of all
   SL_2-translates of F, then def_i(alpha) <= 0 for every letter i,

where def_i(alpha) = alpha(z^+_i) + 1/(q-1) sum_j P^[j-i] (alpha(z^+_j) - alpha(z^-_j)).

For random forms F (and random admissible weights) the script computes all translates,
the least weight m, and checks the conclusion for every translate G and every monomial
alpha of G of weight m (each translate satisfies the hypothesis, as the set of translates
is the same).  It also checks that the hypothesis [1/2, 1] matters: with weights outside
that range the conclusion can fail.
Usage: python3 check_root_lemma.py
"""
import random
from fractions import Fraction as Fr
from check_deep_forms import GF, sym_matrix, kron

def all_SL2(F):
    els = F.elems; one = (1, 0); zero = (0, 0)
    out = []
    for a_ in els:
        for b_ in els:
            for c_ in els:
                for d_ in els:
                    if F.add(F.mul(a_, d_), F.neg(F.mul(b_, c_))) == one:
                        out.append(((a_, b_), (c_, d_)))
    return out

def run(p, a, nforms, rng, lam_range=(Fr(1, 2), Fr(1)), verbose=True):
    F = GF(p); P = p; q = p * p; zero = (0, 0)
    G = all_SL2(F)
    def letter1(g):
        (a_, b_), (c_, d_) = g          # det = 1: g^{-t} = [[d, -c], [-b, a]]
        return tuple(tuple(F.frob(x) for x in row) for row in ((d_, F.neg(c_)), (F.neg(b_), a_)))
    mats = [kron(F, sym_matrix(F, g, a), sym_matrix(F, letter1(g), a)) for g in G]
    n = (a + 1) ** 2
    # index i = b0*(a+1) + b1, b0 = exp of z_{0,0}, b1 = exp of z_{0,1}
    def expo(i):
        b0, b1 = divmod(i, a + 1)
        return {"z00": b0, "z10": a - b0, "z01": b1, "z11": a - b1}
    plus = {0: "z10", 1: "z01"}; minus = {0: "z00", 1: "z11"}
    def defect(i, letter):
        ex = expo(i); s = Fr(0)
        for j in (0, 1):
            s += Fr(P ** ((j - letter) % 2)) * (ex[plus[j]] - ex[minus[j]])
        return ex[plus[letter]] + s / (q - 1)
    checked = 0; bad = 0
    for _ in range(nforms):
        # random weights
        lam = {}
        for j in (0, 1):
            base = Fr(rng.randint(0, 20), 7)
            lam[minus[j]] = base
            lam[plus[j]] = base + lam_range[0] + (lam_range[1] - lam_range[0]) * Fr(rng.randint(0, 10), 10)
        weight = lambda i: sum(lam[v] * e for v, e in expo(i).items())
        # random sparse form
        f = [zero] * n
        for i in rng.sample(range(n), rng.randint(1, 3)):
            f[i] = F.elems[rng.randint(1, len(F.elems) - 1)]
        translates = []
        for M in mats:
            gf = [zero] * n
            for j in range(n):
                if f[j] == zero: continue
                for i in range(n):
                    if M[i][j] != zero: gf[i] = F.add(gf[i], F.mul(M[i][j], f[j]))
            translates.append(gf)
        m = min(weight(i) for t in translates for i in range(n) if t[i] != zero)
        for t in translates:
            for i in range(n):
                if t[i] != zero and weight(i) == m:
                    checked += 1
                    if any(defect(i, L) > 0 for L in (0, 1)): bad += 1
    if verbose:
        print(f"P={P}, a={a}, weights gap in [{lam_range[0]}, {lam_range[1]}]: {nforms} forms, "
              f"{checked} extreme monomials checked, {bad} with positive defect")
    return checked, bad

if __name__ == "__main__":
    rng = random.Random(7)
    ok = True
    for p, a, nf in ((3, 3, 40), (3, 5, 30), (3, 7, 20), (5, 3, 6)):
        c, b = run(p, a, nf, rng)
        ok &= (c > 0 and b == 0)
    # control: a weight gap far outside [1/2, 1] can break the conclusion
    c, b = run(3, 5, 30, rng, (Fr(0), Fr(1, 10)))
    print("control (gap in [0, 1/10]):", "conclusion fails somewhere, as expected" if b > 0 else "no failure found")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")

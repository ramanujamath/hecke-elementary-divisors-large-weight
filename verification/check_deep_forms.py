#!/usr/bin/env python3
"""Forms with only deep translates (Proposition 6.2) in the smallest cases.

Frobenius cycle: P = l = 5 (and 3), nu = 2 letters, residue field F_q, q = P^2,
letters phi_0 = id (even) and phi_1 = Frobenius x -> x^P (odd), rank k = 2, e = 1.
Forms: h = sum_beta h_beta z^beta, beta = (beta_0, beta_1) with beta_i of degree a in
the two variables z_{0,i}, z_{1,i}; so |B| = (a+1)^2.  g in GL_2(F_q) acts on letter 0
by g and on letter 1 by phi_1(g^{-t}).  Deep variables: z_{1,0} (even letter, u >= e)
and z_{0,1} (odd letter, u < e); depth(beta) = beta_0(z_1) + beta_1(z_0).

For delta >= 1 let D_delta be the forms over F_q all of whose translates involve only
monomials of depth >= delta (the largest GL_2(F_q)-stable subspace of the span of those
monomials).  The proof of Proposition 6.2 shows

    dim D_delta <= #{beta : cost(beta) >= delta},  cost = depth / P   (here k = 2e),

and hence sum_delta dim D_delta <= total cost <= c_div |B|,  c_div = nu a (P^{-2e} + e^2/(kP)).

The script computes dim D_delta exactly by linear algebra over F_q (D_delta is the
annihilator of the GL_2-span of the coordinate functionals of the shallow monomials),
and checks both inequalities.
Usage: python3 check_deep_forms.py
"""
from functools import reduce
from fractions import Fraction as Fr

class GF:
    """F_{p^2} = F_p[t]/(t^2 - n), n a non-residue; elements are pairs (x, y) = x + y t."""
    def __init__(self, p):
        self.p = p
        self.n = next(n for n in range(2, p) if pow(n, (p - 1) // 2, p) == p - 1)
        self.elems = [(x, y) for x in range(p) for y in range(p)]
    def add(self, a, b): return ((a[0] + b[0]) % self.p, (a[1] + b[1]) % self.p)
    def neg(self, a): return ((-a[0]) % self.p, (-a[1]) % self.p)
    def mul(self, a, b):
        p = self.p
        return ((a[0] * b[0] + self.n * a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)
    def pw(self, a, e):
        r = (1, 0)
        while e:
            if e & 1: r = self.mul(r, a)
            a = self.mul(a, a); e >>= 1
        return r
    def inv(self, a): return self.pw(a, self.p * self.p - 2)
    def frob(self, a): return self.pw(a, self.p)
    def generator(self):
        q = self.p ** 2
        fac = [r for r in range(2, q) if (q - 1) % r == 0 and all(r % s for s in range(2, r))]
        for a in self.elems:
            if a == (0, 0): continue
            if all(self.pw(a, (q - 1) // r) != (1, 0) for r in fac): return a

def sym_matrix(F, g, a):
    """Matrix of h(z) -> h(g z) on homogeneous degree-a polynomials in 2 variables,
    basis z0^b z1^(a-b), b = 0..a.  Column b = image of z0^b z1^(a-b)."""
    (g00, g01), (g10, g11) = g
    M = [[(0, 0)] * (a + 1) for _ in range(a + 1)]
    for b in range(a + 1):
        # (g00 z0 + g01 z1)^b (g10 z0 + g11 z1)^(a-b)
        poly = {0: (1, 0)}   # exponent of z0 -> coefficient
        for lin, times in (((g00, g01), b), ((g10, g11), a - b)):
            for _ in range(times):
                new = {}
                for e0, c in poly.items():
                    for de, coef in ((1, lin[0]), (0, lin[1])):
                        new[e0 + de] = F.add(new.get(e0 + de, (0, 0)), F.mul(c, coef))
                poly = new
        for e0, c in poly.items(): M[e0][b] = c
    return M

def kron(F, A, B):
    n, m = len(A), len(B)
    return [[F.mul(A[i // m][j // m], B[i % m][j % m]) for j in range(n * m)] for i in range(n * m)]

def rank_and_basis(F, rows):
    """Row-reduce a list of vectors over F_q; return an echelon basis."""
    basis = []; pivots = []
    for v in rows:
        v = list(v)
        for (piv, bv) in zip(pivots, basis):
            if v[piv] != (0, 0):
                c = v[piv]
                v = [F.add(x, F.neg(F.mul(c, y))) for x, y in zip(v, bv)]
        nz = next((i for i, x in enumerate(v) if x != (0, 0)), None)
        if nz is None: continue
        c = F.inv(v[nz]); v = [F.mul(c, x) for x in v]
        # keep basis reduced at the new pivot
        for k in range(len(basis)):
            if basis[k][nz] != (0, 0):
                cc = basis[k][nz]
                basis[k] = [F.add(x, F.neg(F.mul(cc, y))) for x, y in zip(basis[k], v)]
        basis.append(v); pivots.append(nz)
    return basis

def run(p, amax):
    F = GF(p); P = p; q = p * p; nu = 2; k = 2; e = 1
    gam = F.generator(); one, zero = (1, 0), (0, 0)
    gens = [((gam, zero), (zero, one)), ((one, zero), (zero, gam)),
            ((one, one), (zero, one)), ((one, zero), (one, one))]
    def letter1(g):
        (a_, b_), (c_, d_) = g
        det = F.add(F.mul(a_, d_), F.neg(F.mul(b_, c_))); di = F.inv(det)
        ginv = ((F.mul(d_, di), F.mul(F.neg(b_), di)), (F.mul(F.neg(c_), di), F.mul(a_, di)))
        gt = ((ginv[0][0], ginv[1][0]), (ginv[0][1], ginv[1][1]))      # transpose of inverse
        return tuple(tuple(F.frob(x) for x in row) for row in gt)
    ok = True
    cdiv = Fr(nu) * (Fr(1, P ** (2 * e)) + Fr(e * e, k * P))
    for a in range(1, amax + 1):
        mats = [kron(F, sym_matrix(F, g, a), sym_matrix(F, letter1(g), a)) for g in gens]
        n = (a + 1) ** 2
        # index (b0, b1): b0 = exponent of z_{0,0}, b1 = exponent of z_{0,1}
        depth = [(a - (i // (a + 1))) + (i % (a + 1)) for i in range(n)]
        total = 0; line = []
        for delta in range(1, 2 * a + 1):
            # functionals e_beta^* for depth < delta, closed under transposes of generators
            start = [[one if j == i else zero for j in range(n)] for i in range(n) if depth[i] < delta]
            span = rank_and_basis(F, start)
            while True:
                new = []
                for M in mats:
                    for v in span:
                        new.append([reduce(F.add, (F.mul(v[i], M[i][j]) for i in range(n)), zero)
                                    for j in range(n)])
                bigger = rank_and_basis(F, span + new)
                if len(bigger) == len(span): break
                span = bigger
            dimD = n - len(span)
            costcount = sum(1 for i in range(n) if Fr(depth[i], P) >= delta)
            ok &= dimD <= costcount
            total += dimD
            if dimD or costcount: line.append(f"d{delta}:{dimD}<={costcount}")
        bound = cdiv * a * n
        ok &= total <= bound
        print(f"P={P}, a={a}: sum dim D_delta = {total} <= c_div|B| = {float(bound):.2f}; " + " ".join(line))
    return ok

if __name__ == "__main__":
    ok = run(3, 7) & run(5, 7)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")

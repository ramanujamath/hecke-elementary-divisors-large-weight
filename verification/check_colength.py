#!/usr/bin/env python3
"""Colength bookkeeping (Section 2), checked on random integer matrices.

For an endomorphism F of L = Z_l^n with elementary divisors l^{eta_i},
length L/(F L + l^j L) = sum_i min(eta_i, j)  (Lemma 2.3).  We check:
 (a) subadditivity under composition (Lemma 2.2(d)):
     colength_j(F1 F2) <= colength_j(F1) + colength_j(F2);
 (b) the product bound used in the proof of Theorem A (Lemma 2.4): for square Xi', Xi,
     colength_j(Xi'^t B Xi) <= v(det Xi') + v(det Xi) + colength_j(B);
 (c) the length formula, by counting |L/(F L + l^j L)| directly for small l^j.
Plain Python 3, exact arithmetic.  Usage: python3 check_colength.py
"""
import random, itertools
from fractions import Fraction as Fr

def vint(x, l):
    x = abs(x)
    if x == 0: return 10 ** 9
    c = 0
    while x % l == 0: x //= l; c += 1
    return c

def det(M):
    A = [[Fr(x) for x in r] for r in M]; n = len(A); d = Fr(1)
    for i in range(n):
        p = next((r for r in range(i, n) if A[r][i] != 0), None)
        if p is None: return 0
        if p != i: A[i], A[p] = A[p], A[i]; d = -d
        d *= A[i][i]
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for c in range(i, n): A[r][c] -= f * A[i][c]
    return d

def eldiv(M, l):
    """l-adic valuations of the elementary divisors via determinantal divisors."""
    n = len(M); D = [0]
    for k in range(1, n + 1):
        D.append(min(vint(det([[M[r][c] for c in cs] for r in rs]), l)
                     for rs in itertools.combinations(range(n), k)
                     for cs in itertools.combinations(range(n), k)))
    return [min(D[k] - D[k - 1], 10 ** 6) for k in range(1, n + 1)]

def col(M, l, j): return sum(min(e, j) for e in eldiv(M, l))
def mul(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(r) for r in zip(*A)]

def brute_length(M, l, j):
    """log_l |Z^n / (M Z^n + l^j Z^n)| by enumerating the image modulo l^j."""
    n = len(M); mod = l ** j
    img = {tuple([0] * n)}
    frontier = list(img)
    cols = [tuple(M[r][c] % mod for r in range(n)) for c in range(n)]
    while frontier:
        new = []
        for v in frontier:
            for cvec in cols:
                w = tuple((a + b) % mod for a, b in zip(v, cvec))
                if w not in img: img.add(w); new.append(w)
        frontier = new
    size = len(img); L = 0; tot = mod ** n
    while tot > size: tot //= l; L += 1
    return L

rng = random.Random(3)
def rmat(n, l):
    return [[rng.choice([0, 1, l, l * l, rng.randint(-9, 9)]) for _ in range(n)] for _ in range(n)]

ok = True; cnt = 0
for _ in range(120):
    l = rng.choice([2, 3, 5]); n = 3; j = rng.randint(1, 4)
    A, B, X, Y = rmat(n, l), rmat(n, l), rmat(n, l), rmat(n, l)
    ok &= col(mul(A, B), l, j) <= col(A, l, j) + col(B, l, j)
    if det(X) != 0 and det(Y) != 0:
        ok &= col(mul(mul(tr(Y), B), X), l, j) <= vint(det(Y), l) + vint(det(X), l) + col(B, l, j)
    cnt += 1
for _ in range(40):
    l = rng.choice([2, 3]); n = 2; j = rng.randint(1, 3)
    A = rmat(n, l)
    ok &= brute_length(A, l, j) == col(A, l, j)
print(f"{cnt} random compositions and products, 40 direct length counts:", "ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")

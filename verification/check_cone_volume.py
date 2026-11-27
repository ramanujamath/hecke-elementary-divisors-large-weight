#!/usr/bin/env python3
"""The volume of the defect cone (Section 7, Lemma 7.3).

For k = 2 the exponents of one letter are (beta(z_0), beta(z_1)) with sum a, so a
point of the normalised slab is x in [0,1]^nu, x_i = beta(z^+_i)/a.  The defect
along the root (0,1) at the letter i is, after dividing by a,

    D_i(x) = x_i + 1/(q-1) * sum_j P^[j-i] (x_j - (1 - x_j)),   q = P^nu.

The paper (after Forrester-Zhang, Dixon, Anderson) asserts that the cone
{D_i <= 0 for all i} fills exactly the fraction (q-1)/(q^2-1) = 1/(q+1) of the
cube, one over the number of flags of GL_2(F_q).  For k = 3 (two simple roots,
x in a product of triangles) the predicted fraction is
(q-1)^2/((q^2-1)(q^3-1)).

 * nu = 2, k = 2: exact computation of the polygon area with rational arithmetic.
 * nu = 2, 4, 6, k = 2 and nu = 2, k = 3: Monte Carlo with numpy, sampling a box
   that contains the cone; the observed fraction must agree with the prediction
   within 4 standard errors.

Usage: python3 check_cone_volume.py
"""
import itertools
from fractions import Fraction as Fr
import numpy as np

def area_nu2(P):
    """Exact area of {x in [0,1]^2 : D_0 <= 0, D_1 <= 0} by clipping the square."""
    q = P * P
    # constraints a.x <= b (multiplied by q-1)
    cons = [((q + 1, 2 * P), P + 1), ((2 * P, q + 1), P + 1),
            ((-1, 0), 0), ((0, -1), 0), ((1, 0), 1), ((0, 1), 1)]
    poly = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), Fr(1)), (Fr(0), Fr(1))]
    for (a1, a2), b in cons:
        out = []
        for i in range(len(poly)):
            p, r = poly[i], poly[(i + 1) % len(poly)]
            fp = a1 * p[0] + a2 * p[1] - b; fr = a1 * r[0] + a2 * r[1] - b
            if fp <= 0: out.append(p)
            if (fp < 0 < fr) or (fr < 0 < fp):
                t = fp / (fp - fr)
                out.append((p[0] + t * (r[0] - p[0]), p[1] + t * (r[1] - p[1])))
        poly = out
    A = Fr(0)
    for i in range(len(poly)):
        p, r = poly[i], poly[(i + 1) % len(poly)]
        A += p[0] * r[1] - r[0] * p[1]
    return abs(A) / 2

def mc_k2(P, nu, n, rng):
    q = P ** nu
    C = np.array([[P ** ((j - i) % nu) for j in range(nu)] for i in range(nu)], dtype=float)
    box = 1.0 / (P - 1)          # every point of the cone has x_i < 1/(P-1)
    hits = 0; tot = 0
    while tot < n:
        m = min(2_000_000, n - tot)
        x = rng.random((m, nu)) * box
        D = x + ((2 * x - 1) @ C.T) / (q - 1)
        hits += int(np.all(D <= 0, axis=1).sum()); tot += m
    p = hits / tot
    return p * box ** nu, np.sqrt(p * (1 - p) / tot) * box ** nu, Fr(1, q + 1)

def mc_k3(P, nu, n, rng):
    """k = 3: per letter a point of the triangle {y0 + y1 + y2 = 1}; roots (0,1), (1,2)."""
    q = P ** nu
    C = np.array([[P ** ((j - i) % nu) for j in range(nu)] for i in range(nu)], dtype=float)
    box = 1.0 / (P - 1)
    hits = 0; tot = 0
    while tot < n:
        m = min(1_000_000, n - tot)
        # sample y_{u,j} for u = 0,1,2 on the simplex via Dirichlet(1,1,1)
        Y = rng.dirichlet([1, 1, 1], size=(m, nu))            # shape m x nu x 3
        ok = np.ones(m, dtype=bool)
        for u in (0, 1):
            plus = np.where(np.arange(nu) % 2 == 0, u + 1, u)   # z^+_j: (u+1) for even j, u for odd j
            minus = np.where(np.arange(nu) % 2 == 0, u, u + 1)
            yp = Y[:, np.arange(nu), plus]; ym = Y[:, np.arange(nu), minus]
            D = yp + ((yp - ym) @ C.T) / (q - 1)
            ok &= np.all(D <= 0, axis=1)
        hits += int(ok.sum()); tot += m
    p = hits / tot
    pred = Fr((q - 1) ** 2, (q * q - 1) * (q ** 3 - 1))
    return p, np.sqrt(max(p * (1 - p), 1e-300) / tot), pred

def main():
    ok = True
    for P in (3, 5, 7, 11):
        A = area_nu2(P)
        good = (A == Fr(1, P * P + 1))
        ok &= good
        print(f"k=2, nu=2, P={P}: exact area {A} vs 1/(q+1) = {Fr(1, P*P+1)} -> {'OK' if good else 'FAIL'}")
    rng = np.random.default_rng(2026)
    for P, nu, n in ((5, 2, 4_000_000), (3, 4, 20_000_000), (5, 4, 20_000_000), (3, 6, 20_000_000)):
        est, se, pred = mc_k2(P, nu, n, rng)
        good = abs(est - float(pred)) <= 4 * se
        ok &= good
        print(f"k=2, nu={nu}, P={P}: Monte Carlo {est:.6e} +- {se:.1e} vs 1/(q+1) = {float(pred):.6e} -> {'OK' if good else 'FAIL'}")
    for P, nu, n in ((3, 2, 40_000_000),):
        est, se, pred = mc_k3(P, nu, n, rng)
        good = abs(est - float(pred)) <= 4 * se
        ok &= good
        print(f"k=3, nu={nu}, P={P}: Monte Carlo {est:.4e} +- {se:.1e} vs (q-1)^2/((q^2-1)(q^3-1)) = {float(pred):.4e} -> {'OK' if good else 'FAIL'}")
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")

if __name__ == "__main__":
    main()

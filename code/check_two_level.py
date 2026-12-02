"""Checks for the paper on simplices in a cube with a two-valued coordinate. Standard library only.

1. Exact projector norms and absorption indices (Fractions, all cube corners) of the extremal simplices S* and S41 in
   dimension four, of the six-dimensional 0/1-simplex of Nevskii and Ukhalov, and of a triangle in the square.
2. The lower bounds 3 - 2/m and 1 + (d+1)(m-1)/m on perturbations of S* and S41 that keep one coordinate two-valued
   (floating point; the slack should approach zero but never become negative).
3. The separation fractions from the published upper bounds for theta_4 and xi_4 (exact rational comparison).
"""
import random
from fractions import Fraction as Fr
from itertools import product
from math import isqrt


def bary(nodes):
    """Inverse of the augmented node matrix: lambda_i(x) = sum_k L[k][i] x_k + L[d][i]."""
    n = len(nodes)
    A = [[Fr(v) for v in p] + [Fr(1)] + [Fr(int(i == j)) for j in range(n)] for i, p in enumerate(nodes)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                A[r] = [a - A[r][c] * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]


def lam(L, x):
    y = list(x) + [1]
    return [sum(y[k] * L[k][i] for k in range(len(y))) for i in range(len(y))]


def norm_and_xi(nodes, lo, hi):
    L = bary(nodes)
    d = len(nodes) - 1
    T = Fr(0)
    neg = Fr(0)
    for x in product((lo, hi), repeat=d):
        l = lam(L, x)
        T = max(T, sum(abs(v) for v in l))
        neg = max(neg, -min(l))
    return T, (d + 1) * neg + 1


S32 = [(0, 0, 0, 0), (0, 1, 1, 1), (1, 0, 1, 1), (1, 1, 0, 1), (1, 1, 1, 0)]
S41 = [(1, 1, 1, -1), (1, -1, -1, -1), (-1, 1, -1, -1), (-1, -1, 1, -1), (0, 0, 0, 1)]
T, X = norm_and_xi(S32, 0, 1)
print("3+2 simplex in [0,1]^4: norm", T, " absorption", X)
assert (T, X) == (Fr(7, 3), Fr(13, 3))
T, X = norm_and_xi(S41, -1, 1)
print("4+1 simplex in [-1,1]^4: norm", T, " absorption", X)
assert (T, X) == (Fr(5, 2), Fr(19, 4))

# The six-dimensional 0/1-simplex given by Nevskii and Ukhalov (Izv. Saratov Univ. 18 (2018), Theorem 3) as the minimizer of xi.
# Every coordinate is two-valued with split 4+3, so the bound 1 + 7*3/4 = 6 + 2/8 = 25/4 applies; it is attained.
S6 = [(0, 0, 0, 0, 1, 1), (0, 0, 0, 1, 0, 1), (0, 1, 1, 1, 1, 0), (1, 0, 1, 1, 1, 0),
      (1, 1, 0, 1, 1, 0), (1, 1, 1, 0, 0, 1), (0, 0, 0, 0, 0, 0)]
splits = sorted(max(s, 7 - s) for s in (sum(v[j] for v in S6) for j in range(6)))
T, X = norm_and_xi(S6, 0, 1)
print("six-dimensional 0/1 simplex: splits", splits, " norm", T, " absorption", X)
assert splits == [4] * 6 and (T, X) == (Fr(3), Fr(25, 4)) and X == 6 + Fr(2, 8)

# Dimension two: the triangle (0,0), (1,0), (1/2,1) has a two-valued second coordinate with split 2+1, so m = 2 and the
# bounds are 1 + 3/2 = 5/2 and 3 - 2/2 = 2.  Both are attained, by a simplex that is not a 0/1-simplex.
S2 = [(0, 0), (1, 0), (Fr(1, 2), 1)]
T, X = norm_and_xi(S2, 0, 1)
print("triangle (0,0),(1,0),(1/2,1) in [0,1]^2: norm", T, " absorption", X)
assert (T, X) == (Fr(2), Fr(5, 2))


def inv(M):
    n = len(M)
    A = [list(M[i]) + [float(i == j) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [v / piv for v in A[c]]
        for r in range(n):
            if r != c:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]


def float_norm_xi(nodes, lo, hi):
    Li = inv([list(p) + [1.0] for p in nodes])
    T = 0.0
    neg = 0.0
    for x in product((lo, hi), repeat=4):
        y = list(x) + [1.0]
        l = [sum(y[r] * Li[r][i] for r in range(5)) for i in range(5)]
        T = max(T, sum(abs(v) for v in l))
        neg = max(neg, -min(l))
    return T, 5 * neg + 1


# Perturbations inside the class: the last coordinate keeps exactly two values (both heights move too),
# every other coordinate moves freely inside the cube.  Radii from 1e-6 to 1e-1.
rng = random.Random(20261201)
worst = {}
worst_x = {}
for base, lo, hi, m in ((S32, 0.0, 1.0, 3), (S41, -1.0, 1.0, 4)):
    heights = sorted(set(p[3] for p in base))
    worst[m] = worst_x[m] = float("inf")
    for trial in range(20000):
        r = 10 ** rng.uniform(-6, -1)
        hmap = {h: min(hi, max(lo, h + rng.uniform(-r, r))) for h in heights}
        nodes = [[min(hi, max(lo, v + rng.uniform(-r, r))) for v in p[:3]] + [hmap[p[3]]] for p in base]
        try:
            T, X = float_norm_xi(nodes, lo, hi)
        except ZeroDivisionError:
            continue
        worst[m] = min(worst[m], T - (3 - 2 / m))
        worst_x[m] = min(worst_x[m], X - (1 + 5 * (m - 1) / m))
print("perturbations near S32 (split 3+2, m=3) and near S41 (split 4+1, m=4):")
print("  min of norm - (3-2/m):            ", {k: "%.2e" % v for k, v in worst.items()})
print("  min of absorption - (1+5(m-1)/m): ", {k: "%.2e" % v for k, v in worst_x.items()})
assert min(worst.values()) > -1e-9 and min(worst_x.values()) > -1e-9

# Exact comparisons.  The square roots are enclosed from above with integer square roots.  The fraction decreases
# as xi grows and 1 + 5(T-1)/2 grows with T, so the upper enclosures give rigorous lower bounds for the fractions.
SC = 10 ** 30


def sqrt_hi(n):
    return Fr(isqrt(n * SC * SC) + 1, SC)


theta4 = 3 * (4 + sqrt_hi(2)) / 7
xi4 = (19 + 5 * sqrt_hi(13)) / 9
assert theta4 < Fr(7, 3) and xi4 < Fr(13, 3)
print("3(4+sqrt2)/7 < %.6f < 7/3;  (19+5sqrt13)/9 < %.6f < 13/3" % (float(theta4), float(xi4)))


def fraction(xi, k=2):
    eps = xi - 2 * k
    return (1 - (k + 1) * eps) / (k * (1 - eps / 2)) / 2


f_xi = fraction(xi4)
f_th = fraction(1 + Fr(5, 2) * (theta4 - 1))
print("separation fraction from the xi_4 bound    >= %.6f, exceeds 1/6 by more than %.3e" % (float(f_xi), float(f_xi - Fr(1, 6))))
print("separation fraction from the theta_4 bound >= %.6f, exceeds 1/35 by more than %.3e" % (float(f_th), float(f_th - Fr(1, 35))))
assert f_xi > Fr(1, 6) and f_th > Fr(1, 35)
print("PASS")

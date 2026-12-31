# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 5, step 1: from the cost function to the polynomial W.
#
# Derives, by exact algebra, the polynomial W of Lemma 5.13, whose sign on the
# optimal branch gives the sign of the angular curvature.
#
# Variables: t = sqrt(R), w = sqrt(p), z = cot^2(phi/2) and
# rho = (sqrt(S1) - sqrt(S2)) / (sqrt(S1) + sqrt(S2)).
#
# The change of variable gives
#   V''(phi) = (1 + z)/2 * [2 z (1 + z) V_zz + (1 + 3 z) V_z].
# On a stationary point this becomes sign V''(phi) = -sign W(t, w, rho), where
# W has degree 3 in rho.
#
# Output: W.txt, one monomial per line (exponents of t, w, rho, coefficient).
# Requires: sympy, python-flint.
# Usage: python3 theorem5_01_build_W.py [output_dir]

import sys
import os
import time
import sympy as sp
import flint

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
T0 = time.time()


def log(*a):
    print("[%6.1fs]" % (time.time() - T0), *a, flush=True)


t, w, r = sp.symbols("t w rho")
G = (t, w, r)
ctx = flint.fmpz_mpoly_ctx.get(("t", "w", "rho"), "lex")


def fl(e):
    P = sp.Poly(e, *G)
    assert P.domain.is_ZZ
    return ctx.from_dict({m_: int(c) for m_, c in P.terms()})


def frac(e):
    n, d = sp.fraction(sp.together(sp.sympify(e)))
    n, d = sp.Poly(n, *G), sp.Poly(d, *G)
    cn, n = n.clear_denoms(convert=True)
    cd, d = d.clear_denoms(convert=True)
    return Fr(
        ctx.from_dict({m_: int(c) * int(cd) for m_, c in n.terms()}),
        ctx.from_dict({m_: int(c) * int(cn) for m_, c in d.terms()}),
    )


class Fr:  # reduced fraction of integer polynomials
    def __init__(s, n, d):
        g = n.gcd(d)
        s.n, s.d = n // g, d // g

    def __add__(a, b):
        return Fr(a.n * b.d + b.n * a.d, a.d * b.d)

    def __sub__(a, b):
        return Fr(a.n * b.d - b.n * a.d, a.d * b.d)

    def __mul__(a, b):
        return Fr(a.n * b.n, a.d * b.d)


# cost function: S_k = z*al + be_k + ga/z   (Sections 2.7 and 3.13)
a = 1 - 1 / t**2
b = 1 + 1 / t**2
m = 1 - 1 / t**3
f = 1 - b * w**2 / 2
al = f**2 / w**2
ga = a**2 * w**2 / 4
be1 = a * f + (w - 1) ** 2
be2 = -a * f + (w / t - 1) ** 2 / t**2
u = sp.Symbol("u")  # check against the original formulas, u=z^(1/2)
c = (u**2 - 1) / (u**2 + 1)
s = 2 * u / (u**2 + 1)
R = t**2
p = w**2
vr1 = (R * (1 + c) - (1 + R * c) * p) / (R * s * w)
vr2 = ((R + c) * p - R * (1 + c)) / (R * s * w)
assert (
    sp.simplify(vr1**2 + (w - 1) ** 2 - (u**2 * al + be1 + ga / u**2)) == 0
    and sp.simplify(vr2**2 + (w / R - 1 / t) ** 2 - (u**2 * al + be2 + ga / u**2)) == 0
)
log("cost function in (w,z): checked")
lam = (1 - r) / (1 + r)
D = 2 * t**2 - (t**2 + 1) * w**2
L = 2 * t**2 * w - 3 * t**2 + 2 * t * w - 3 * t + 2 * w
Nr = 3 * t * (t - 1) * (t + 1) * r**2 + 2 * (t**3 * (w - 1) + (w - t)) * r - (t - 1) * L
z = w**2 * Nr / (4 * r * t * D)
S1 = (be1 - be2) / (1 - lam**2)
s1w = -2 * m / (1 + lam)
s2w = 2 * m * lam / (1 + lam)  # from S1-S2=be1-be2, S2_w-S1_w=2m, lam S1_w+S2_w=0
B4 = (
    3 * t**3 * w**2
    - 8 * t**3 * w
    + 6 * t**3
    + 3 * t**2 * w**2
    - 8 * t**2 * w
    + 6 * t**2
    + 3 * t * w**2
    - 8 * t * w
    + 3 * w**2
)
F4 = 3 * t**4 * (t - 1) ** 2 * (t + 1) * B4
F3 = (
    4
    * t**3
    * (t - 1)
    * (
        3 * t**6 * w**3
        - 13 * t**6 * w**2
        + 16 * t**6 * w
        - 6 * t**6
        + 3 * t**5 * w**3
        - 13 * t**5 * w**2
        + 16 * t**5 * w
        - 6 * t**5
        + 3 * t**4 * w**3
        - 10 * t**4 * w**2
        + 8 * t**4 * w
        - 6 * t**4
        + 6 * t**3 * w**3
        - 10 * t**3 * w**2
        + 16 * t**3 * w
        - 6 * t**3
        + 3 * t**2 * w**3
        - 13 * t**2 * w**2
        + 16 * t**2 * w
        + 3 * t * w**3
        - 13 * t * w**2
        + 3 * w**3
    )
)
F2 = (
    2
    * t**2
    * (
        2 * t**8 * w**4
        - 18 * t**8 * w**3
        + 47 * t**8 * w**2
        - 40 * t**8 * w
        + 6 * t**8
        + 2 * t**6 * w**4
        - 8 * t**6 * w**3
        - 3 * t**6 * w**2
        + 8 * t**6 * w
        + 4 * t**6
        + 4 * t**5 * w**4
        - 6 * t**5 * w**3
        + 8 * t**5 * w**2
        + 8 * t**5 * w
        - 6 * t**4 * w**3
        - 3 * t**4 * w**2
        + 6 * t**4
        + 4 * t**3 * w**4
        - 8 * t**3 * w**3
        - 40 * t**3 * w
        + 2 * t**2 * w**4
        + 47 * t**2 * w**2
        - 18 * t * w**3
        + 2 * w**4
    )
)
F1 = (
    -4
    * t**2
    * (t - 1)
    * L
    * (
        t**5 * w**3
        - 3 * t**5 * w**2
        + 4 * t**5 * w
        - 2 * t**5
        + t**3 * w**3
        - 2 * t**3 * w**2
        - 2 * t**3
        + t**2 * w**3
        + 4 * t**2 * w
        - 3 * t * w**2
        + w**3
    )
)
F0 = t**2 * (t - 1) ** 2 * (t**2 * w**2 + 2 * t**2 + w**2) * L**2
F = sp.expand(F4 * r**4 + F3 * r**3 + F2 * r**2 + F1 * r + F0)
Ff = fl(F)
Ft = fl(sp.expand(F / t**2))  # F = t^2 * (irreducible quartic)
# (i): the two stationarity relations hold at z iff F=0
for name, e in (
    ("S1", z * al + be1 + ga / z - S1),
    ("dS1/dw", z * sp.diff(al, w) + sp.diff(be1, w) + sp.diff(ga, w) / z - s1w),
):
    n = frac(e).n
    q, rem = divmod(n, Ft)
    assert len(rem.to_dict()) == 0
    log(name, "relation: numerator = (F/t^2) *", q.factor())
# (ii): 4 lam^3 S1^(3/2) C_ij = E_ij
fz = frac(z)
fzi = Fr(fz.d, fz.n)
X = lambda e: frac(e)
Sz = X(al) - X(ga) * fzi * fzi
Szz = X(2 * ga) * fzi * fzi * fzi
Swz = X(sp.diff(al, w)) - X(sp.diff(ga, w)) * fzi * fzi
S1ww = X(sp.diff(al, w, 2)) * fz + X(sp.diff(ga, w, 2)) * fzi + X(sp.diff(be1, w, 2))
S2ww = S1ww + X(sp.diff(be2 - be1, w, 2))
A_ = X(2 * lam**3 * S1)
B_ = X(2 * lam**2 * S1)
l3 = X(lam**3)
p1, p2 = X(s1w), X(s2w)
Eww = A_ * S1ww + B_ * S2ww - l3 * p1 * p1 - p2 * p2
Ezz = (A_ + B_) * Szz - (l3 + X(1)) * Sz * Sz
Ewz = (A_ + B_) * Swz - (l3 * p1 + p2) * Sz
det = Eww * Ezz - Ewz * Ewz
log(
    "Hessian determinant: numerator %d terms, degrees %s"
    % (len(det.n.to_dict()), det.n.degrees())
)


def show(P):
    c_, fs = P.factor()
    return c_, [
        (
            (
                str(g)
                if len(str(g)) < 70
                else "polynomial(%d terms, degrees %s)"
                % (len(g.to_dict()), g.degrees())
            ),
            e,
        )
        for g, e in fs
    ]


# V_phiphi = (1+z)/2 * [ 2 z(1+z) V'' + (1+3z) V' ],  V''=det(D2C)/C_ww, V'=C_z=S_z(1+lam)/(2 lam S1^(1/2)); times 16 lam^6 S1^3 C_ww:
K = (
    X(sp.Integer(2)) * fz * (X(sp.Integer(1)) + fz) * det
    + X(2 * (1 + lam) * lam**2 * S1)
    * (X(sp.Integer(1)) + X(sp.Integer(3)) * fz)
    * Sz
    * Eww
)
log("K numerator  =", show(K.n))
log("K denominator=", show(K.d))
c_, fs = K.n.factor()
big = max(fs, key=lambda x: len(x[0].to_dict()))[0]
gr = ctx.gens()[2]
F4f = fl(F4)


def lc(P):
    k = P.degrees()[2]
    return k, ctx.from_dict(
        {(i, j, 0): v for (i, j, l), v in P.to_dict().items() if l == k}
    )


P = big
n4 = 0
while P.degrees()[2] >= 4:
    k, h = lc(P)
    P = F4f * P - h * gr ** (k - 4) * Ff
    n4 += 1
c0 = [
    ctx.from_dict({(i, j, 0): v for (i, j, l), v in P.to_dict().items() if l == kk})
    for kk in range(4)
]
g = c0[0]
for x in c0[1:]:
    g = g.gcd(x)
W = P // g
log("F4^%d * (that factor) = G*W mod F, G =" % n4, show(g))
log("W: %d terms, degrees %s" % (len(W.to_dict()), W.degrees()))
open(os.path.join(OUT, "W.txt"), "w").write(
    "\n".join(
        "%d %d %d %d" % (i, j, l, int(v))
        for (i, j, l), v in sorted(W.to_dict().items())
    )
)

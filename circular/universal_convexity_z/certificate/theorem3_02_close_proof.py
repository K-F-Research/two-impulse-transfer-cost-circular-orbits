# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 3, step 2: Q does not vanish on the physical branch.
#
# Certifies the computations of Section 5.4 of the article, for every R > 1.
# Resultants are exact; real roots are isolated and signs are determined in
# ball arithmetic, with rigorous error bounds.
#
# The script:
#   1. factorizes Res_rho(F, N_rho) and Res_rho(F, Q);
#   2. isolates the values of t at which the number of zeros of the factor Big
#      in 0 < w < m(t) can change, and counts these zeros on each interval;
#   3. shows that N_rho < 0 at the common root of F and Q on both arcs, so
#      that this root is not physical;
#   4. treats the line w = 1 separately (Lemma 5.4a);
#   5. determines the sign of Q at one point of the physical branch.
#
# Input: Q.txt, written by theorem3_01_build_Q.py.
# Output: Big.txt, disc_Big.txt.
# Requires: python-flint.
# Usage: python3 theorem3_02_close_proof.py [dir containing Q.txt]

import sys
import os
import time
import flint
from flint import fmpz, fmpq, fmpz_poly, fmpq_poly, arb, acb, arb_poly

D_ = sys.argv[1] if len(sys.argv) > 1 else "."
T0 = time.time()


def log(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


ctx = flint.fmpz_mpoly_ctx.get(("t", "w", "rho"), "lex")
t, w, r = ctx.gens()
one = t**0
Q = ctx.from_dict(
    {
        tuple(map(int, l.split()[:3])): int(l.split()[3])
        for l in open(os.path.join(D_, "Q.txt"))
    }
)
D = 2 * t**2 - (t**2 + 1) * w**2
L = 2 * t**2 * w - 3 * t**2 + 2 * t * w - 3 * t + 2 * w
Nr = 3 * t * (t - 1) * (t + 1) * r**2 + 2 * (t**3 * (w - 1) + (w - t)) * r - (t - 1) * L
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
F = F4 * r**4 + F3 * r**3 + F2 * r**2 + F1 * r + F0


def show(fs):
    return [
        (
            (
                str(g)
                if len(str(g)) < 75
                else "poly(%d terms, degrees %s)" % (len(g.to_dict()), g.degrees())
            ),
            e,
        )
        for g, e in fs
    ]


RN = F.resultant(Nr, "rho")
log("Res_rho(F,N_rho) =", RN.factor()[0], show(RN.factor()[1]))
Res = F.resultant(Q, "rho")
log("Res_rho(F,Q): %d terms, degrees %s" % (len(Res.to_dict()), Res.degrees()))
cst, fs = Res.factor()
log("Res_rho(F,Q) =", cst, show(fs))
Big = max(fs, key=lambda x: len(x[0].to_dict()))[0]
assert [e for g, e in fs if g == Big] == [1]
log("Big: %d terms, degrees %s" % (len(Big.to_dict()), Big.degrees()))
open(os.path.join(D_, "Big.txt"), "w").write(
    "\n".join(
        "%d %d %d" % (i, j, int(v)) for (i, j, l), v in sorted(Big.to_dict().items())
    )
)


def uni(P):  # polynomial in t alone
    d = P.to_dict()
    c = [0] * (P.degrees()[0] + 1)
    for (i, j, l), v in d.items():
        assert j == l == 0
        c[i] = int(v)
    return fmpz_poly(c)


def real_roots_gt1(P, name):
    """certified isolation of the real roots >1 of each irreducible factor"""
    out = []
    for g, e in P.factor()[1]:
        flint.ctx.prec = 200
        if g.degree() == 0:
            continue
        for z, mult in g.complex_roots():
            if z.imag.contains(0) and z.imag == 0 or z.imag.is_zero():
                if z.real > 1:
                    out.append((z.real, e, g))
                else:
                    assert z.real < 1 or (g(1) == 0), (name, z)
            else:
                assert not z.imag.contains(0)
    out.sort(key=lambda x: float(x[0].mid()))
    return out


dBig = Big.derivative(1)
disc = uni(Big.resultant(dBig, "w"))
log("disc = Res_w(Big, dBig/dw): degree", disc.degree())
open(os.path.join(D_, "disc_Big.txt"), "w").write(
    " ".join(str(int(disc[i])) for i in range(disc.degree() + 1))
)
crit = []
R1 = real_roots_gt1(disc, "disc")
log(
    "multiplicity of t=1 in disc:",
    [e for g, e in disc.factor()[1] if g == fmpz_poly([-1, 1])],
    "; real roots t>1:",
    [(x[0].str(12, radius=False), x[1], "deg %d" % x[2].degree()) for x in R1],
)
B0 = uni(ctx.from_dict({k: v for k, v in Big.to_dict().items() if k[1] == 0}))
R2 = real_roots_gt1(B0, "w=0")
log(
    "Big(t,0): degree",
    B0.degree(),
    "roots t>1:",
    [(x[0].str(12, radius=False), x[1]) for x in R2],
)
RD = uni(Big.resultant(D, "w"))
R3 = real_roots_gt1(RD, "w=m")
log(
    "Res_w(Big,Delta): degree",
    RD.degree(),
    "roots t>1:",
    [(x[0].str(12, radius=False), x[1]) for x in R3],
)
# ---- at each critical t other than sqrt(3/2): Big has no zero with 0<=w<=m(t) (ball arithmetic, neighbourhood of t)
cols = {}
for (i, j, l), v in Big.to_dict().items():
    cols.setdefault(j, {})[i] = int(v)
colp = [
    fmpz_poly([cols.get(j, {}).get(i, 0) for i in range(Big.degrees()[0] + 1)])
    for j in range(Big.degrees()[1] + 1)
]


def bigT(tb):
    return arb_poly([p(tb) for p in colp])


def m_of(tb):
    return (2 * tb * tb / (tb * tb + 1)).sqrt()


def nonzero(tb, lo, hi, depth=0):  # certified: Big(tb,.) has no zero on [lo,hi]
    P = bigT(tb)
    stack = [(lo, hi, 0)]
    n = 0
    signs = set()
    while stack:
        a, b, k = stack.pop()
        n += 1
        c = (a + b) / 2
        x = arb(0, arb((b - a) / 2).upper())
        q = P(arb_poly([arb(c), 1]))
        v = arb(0)
        cc = [q[i] for i in range(q.degree() + 1)]
        h = arb((b - a) / 2)
        rest = sum((abs(cc[i]) * h**i for i in range(1, len(cc))), arb(0))
        if (abs(cc[0]) - rest) > 0:
            signs.add(1 if cc[0] > 0 else -1)
            continue
        if k > 40:
            return None
        stack += [(a, c, k + 1), (c, b, k + 1)]
    return n, signs


flint.ctx.prec = 300
s32 = (arb(3) / 2).sqrt()
allc = []
for z, e, g in R1 + R2 + R3:
    if g(fmpz(0)) != 0 and g == fmpz_poly([-3, 0, 2]):
        continue
    allc.append(z)
for z in allc:
    tb = arb(z.mid(), arb(2) ** -60)
    mh = fmpq(int((m_of(tb) * 2**40).upper().floor().unique_fmpz()) + 1, 2**40)
    lo = fmpq(0)
    res = nonzero(tb, lo, mh)
    log("t near", z.str(10, radius=False), ": Big != 0 on 0<=w<=m(t):", res)
# ---- number of zeros of Big(t0,.) in (0,m(t0)) on every open interval between critical values
vals = sorted([float(z.mid()) for z in allc] + [1.0, float(s32.mid())])


def count(t0):
    P = fmpq_poly([p(t0) for p in colp])
    num = P.numer()
    m = m_of(arb(t0))
    n = []
    for z, mu in num.complex_roots():
        if z.imag.is_zero():
            if z.real > 0 and z.real < m:
                assert mu == 1
                n.append(z.real)
            else:
                assert z.real < 0 or z.real > m or z.real.is_zero()
    return n


arcs = None
for i, aa in enumerate(vals):
    bb = vals[i + 1] if i + 1 < len(vals) else aa + 2
    if bb - aa < 1e-9:
        continue
    t0 = fmpq(int(round((aa + bb) / 2 * 1000)), 1000)
    rr = count(t0)
    log(
        "interval (%.6f, %s): at t0=%s, zeros of Big in (0,m):"
        % (aa, "%.6f" % bb if i + 1 < len(vals) else "inf", t0),
        len(rr),
        [x.str(8, radius=False) for x in rr],
    )
    if len(rr):
        arcs = (t0, rr)
# ---- double root at t=sqrt(3/2) is w=0 only
flint.ctx.prec = 300
P = bigT(s32)
log(
    "t=sqrt(3/2): Big(t,0), dBig/dw(t,0) contain 0:",
    P[0].contains(0),
    P[1].contains(0),
    "; coefficient of w^2:",
    P[2].str(8, radius=False),
)
q = arb_poly([P[i] for i in range(2, P.degree() + 1)])


def nz(q, lo, hi):
    st = [(lo, hi, 0)]
    sg = set()
    while st:
        a, b, k = st.pop()
        c = (a + b) / 2
        h = arb((b - a) / 2)
        cc = q(arb_poly([arb(c), 1]))
        cc = [cc[i] for i in range(cc.degree() + 1)]
        if (
            abs(cc[0]) - sum((abs(cc[i]) * h**i for i in range(1, len(cc))), arb(0))
        ) > 0:
            sg.add(1 if cc[0] > 0 else -1)
            continue
        if k > 40:
            return None
        st += [(a, c, k + 1), (c, b, k + 1)]
    return sg


log(
    "   Big(t,w)/w^2 has constant sign on 0<=w<=m(t):", nz(q, fmpq(0), fmpq(1096, 1000))
)


# ---- sign of N_rho at the common root of F and Q on each arc
def at(Pm, tb, wb):
    d = Pm.to_dict()
    k = Pm.degrees()[2]
    c = [arb(0)] * (k + 1)
    for (i, j, l), v in d.items():
        c[l] = c[l] + arb(int(v)) * tb**i * wb**j
    return arb_poly(c)


def refine(t0, x):  # exact bisection of a simple zero of Big(t0,.) to 2^-1500
    P = fmpq_poly([p(t0) for p in colp])
    lo = fmpq(int((x * 2**60).floor().unique_fmpz()) - 2**20, 2**60)
    hi = lo + fmpq(2**21, 2**60)
    sl = P(lo) > 0
    assert (P(hi) > 0) != sl
    for _ in range(1500):
        c = (lo + hi) / 2
        if (P(c) > 0) == sl:
            lo = c
        else:
            hi = c
    return arb(lo).union(arb(hi))


t0, _ = arcs
pts = count(t0)
flint.ctx.prec = 1800
tb = arb(t0)
for ww in pts:
    ww = refine(t0, ww)
    f = at(F, tb, ww)
    qq = at(Q, tb, ww)
    nn = at(Nr, tb, ww)
    roots = flint.acb_poly(f).roots(tol=arb(2) ** -900, maxprec=1800)
    zero = [z for z in roots if flint.acb_poly(qq)(z).contains(0)]
    assert len(roots) == 4 and len(zero) == 1 and zero[0].imag.contains(0)
    rc = zero[0].real
    log(
        "t0=%s, w=%s: unique common root rho_c=%s, N_rho(rho_c)=%s"
        % (
            t0,
            ww.str(8, radius=False),
            rc.str(10, radius=False),
            nn(rc).str(8, radius=False),
        )
    )
    assert nn(rc) < 0
flint.ctx.prec = 300


# ---- the line w=1 (factor (w-1)^6 of the resultant)
def at_w1(P):
    d = {}
    for (i, j, l), v in P.to_dict().items():
        d[(i, 0, l)] = d.get((i, 0, l), 0) + v
    return ctx.from_dict(d)


f1 = at_w1(F)
q1 = at_w1(Q)
for name, P in (("F", f1), ("Q", q1)):
    log(name + "(t,1,rho) =", P.factor()[0], show(P.factor()[1]))
f1r = f1 // (r + 1) ** 2
q1r = q1 // (r + 1) ** 2
assert f1r * (r + 1) ** 2 == f1 and q1r * (r + 1) ** 2 == q1
rr = uni(f1r.resultant(q1r, "rho"))
log(
    "w=1: common roots other than rho=-1 require t in",
    [x[0].str(8, radius=False) for x in real_roots_gt1(rr, "w1")],
    "(t>1)",
)
assert not real_roots_gt1(rr, "w1")
b1 = uni(at_w1(Big))
log(
    "Big(t,1)=0 for t>1:",
    [x[0].str(8, radius=False) for x in real_roots_gt1(b1, "Big(t,1)")],
)
# ---- sign witness on the physical branch, t^2=R=4, i.e. t=2, w=1/2
flint.ctx.prec = 300
tb, wb = arb(2), arb(1) / 2
n = 0
for z in flint.acb_poly(at(F, tb, wb)).roots():
    if z.imag.contains(0) and z.real > 0 and z.real < 1 and at(Nr, tb, wb)(z.real) > 0:
        n += 1
        log(
            "witness t=2, w=1/2: rho*=%s, Q=%s"
            % (z.real.str(10, radius=False), at(Q, tb, wb)(z.real).str(6, radius=False))
        )
        assert at(Q, tb, wb)(z.real) < 0
assert n == 1
log("DONE")

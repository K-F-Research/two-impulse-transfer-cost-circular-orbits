# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 5, step 2: every zero of the angular curvature is simple.
#
# Certifies the computations of Lemma 5.14 of the article. Resultants are
# exact; real roots are isolated and signs are determined in ball arithmetic,
# with rigorous error bounds.
#
# On the optimal branch F = 0, 0 < rho < 1, N_rho > 0, 0 < w < m(t), and
# sign V''(phi) = -sign W, with t = sqrt(R), w = sqrt(p), m(t)^2 = p_H.
#
# The script certifies:
#   1. the factorization of Res_rho(F, W), with its factor Gamma(t, w);
#   2. at every t > 1 where Gamma(t, .) has a double zero in (0, m(t)), that
#      the zero of W along F = 0 is simple (nonzero Jacobian);
#   3. the same property on the lines w = 1 and L = 0;
#   4. that W has exactly one zero on the optimal branch at R = 2 and R = 4.
# The argument that leads from these facts to Theorem 5 is in Section 5.8.
#
# Input: W.txt, written by theorem5_01_build_W.py.
# Output: F.txt, Gamma.txt, disc_Gamma_factors.txt, eliminant_w1.txt,
# eliminant_L0.txt.
# Requires: python-flint.
# Usage: python3 theorem5_02_unique_sign_change.py [dir containing W.txt]

import sys
import os
import time
import flint
from flint import fmpz, fmpq, fmpz_poly, fmpq_poly, arb, acb, arb_poly, acb_poly

D_ = sys.argv[1] if len(sys.argv) > 1 else "."
T0 = time.time()


def log(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


ctx = flint.fmpz_mpoly_ctx.get(("t", "w", "rho"), "lex")
t, w, r = ctx.gens()
W = ctx.from_dict(
    {
        tuple(map(int, l.split()[:3])): int(l.split()[3])
        for l in open(os.path.join(D_, "W.txt"))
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


def uni(P):
    d = P.to_dict()
    c = [0] * (max([k[0] for k in d]) + 1)
    for (i, j, l), v in d.items():
        assert j == l == 0
        c[i] = int(v)
    return fmpz_poly(c)


def rr(P):
    """certified enclosures of the real roots >1"""
    out = []
    flint.ctx.prec = 6000
    for g, e in P.factor()[1]:
        if g.degree() < 1:
            continue
        for z, mu in g.complex_roots():
            if z.imag.is_zero():
                if z.real > 1:
                    out.append(z.real)
                else:
                    assert z.real < 1 or g(1) == 0
            else:
                assert not z.imag.contains(0)
    return sorted(out, key=lambda x: float(x.mid()))


def sub(P, a, b, val):  # t=a, w=b (balls) -> polynomial in rho
    c = [arb(0)] * (P.degrees()[2] + 1)
    pa = [arb(1)]
    pb = [arb(1)]
    for _ in range(P.degrees()[0]):
        pa.append(pa[-1] * a)
    for _ in range(P.degrees()[1]):
        pb.append(pb[-1] * b)
    for (i, j, l), v in P.to_dict().items():
        c[l] = c[l] + arb(fmpz(int(v))) * pa[i] * pb[j]
    return arb_poly(c)


S = lambda x, n=12: x.str(n, radius=False)
# --- 0. B4>0 (hence F4 != 0): discriminant in w is -8 t^2 (t-1)^2 (t^2+4t+1)
a2, a1, a0 = 3 * (t**3 + t**2 + t + 1), -8 * (t**3 + t**2 + t), 6 * (t**3 + t**2)
assert a2 * w**2 + a1 * w + a0 == B4
assert a1**2 - 4 * a2 * a0 == -8 * t**2 * (t - 1) ** 2 * (t**2 + 4 * t + 1)
log("B4>0: checked")
# --- 1. resultant
Res = F.resultant(W, "rho")
cst, fs = Res.factor()
log("Res_rho(F,W) =", cst, show(fs))
GA = max(fs, key=lambda x: len(x[0].to_dict()))[0]
known = [w - 1, t - w, -D, D, L, B4, t, t + 1, t - 1, t**2 + 2, 2 * t**2 + 1, w - t]
for g, e in fs:
    assert (g == GA and e == 1) or g in known, (g, e)
# on 0<w<m(t), t>1 only w-1, L and Gamma can vanish (t-w>0 since m(t)<t)
Bw = GA.derivative(1)
disc = uni(GA.resultant(Bw, "w"))
log(
    "Gamma: %d terms, degrees (t,w)=(%d,%d); Res_w(Gamma,dGamma/dw): degree"
    % ((len(GA.to_dict()),) + tuple(GA.degrees()[:2])),
    disc.degree(),
)
EX = sys.argv[2] if len(sys.argv) > 2 else D_
open(os.path.join(EX, "F.txt"), "w").write(
    "\n".join(
        "%d %d %d %d" % (i, j, l, int(v))
        for (i, j, l), v in sorted(F.to_dict().items())
    )
)
open(os.path.join(EX, "Gamma.txt"), "w").write(
    "\n".join(
        "%d %d %d" % (i, j, int(v)) for (i, j, l), v in sorted(GA.to_dict().items())
    )
)
c0_, fd = disc.factor()
open(os.path.join(EX, "disc_Gamma_factors.txt"), "w").write(
    "constant %s\n" % c0_
    + "\n".join(
        "exponent %d ; coefficients from degree 0: " % e
        + " ".join(str(int(g[i])) for i in range(g.degree() + 1))
        for g, e in fd
    )
)
dt = rr(disc)
log("real roots t>1:", [S(x) for x in dt])
cols = [{} for _ in range(GA.degrees()[1] + 1)]
for (i, j, l), v in GA.to_dict().items():
    cols[j][i] = int(v)
colp = [fmpz_poly([c.get(i, 0) for i in range(GA.degrees()[0] + 1)]) for c in cols]


def m_of(tb):
    return (2 * tb * tb / (tb * tb + 1)).sqrt()


def phys(tb, wb, who, f=None):
    """roots rho in (0,1) of F(t,w,.) with N_rho>0 ; returns list of (rho, W(rho))"""
    out = []
    f = sub(F if f is None else f, tb, wb, 0)
    n = sub(Nr, tb, wb, 0)
    q = sub(W, tb, wb, 0)
    rts = acb_poly(f).roots(tol=arb(2) ** -60, maxprec=flint.ctx.prec)
    assert len(rts) == f.degree()
    for z in rts:
        if not z.imag.contains(0):
            continue
        x = z.real
        if x < 0 or x > 1:
            continue
        if x > 0 and x < 1:
            nv = n(x)
            assert not nv.contains(0), (who, x, nv)
            if nv > 0:
                out.append((x, acb_poly(q)(z)))
        else:
            raise AssertionError((who, x))
    return out


def nondeg(tb, wb, x):
    f = lambda P: sub(P, tb, wb, 0)(x)
    return f(W.derivative(1)) * f(F.derivative(2)) - f(W.derivative(2)) * f(
        F.derivative(1)
    )


# --- 2. double zeros of Gamma(t*,.) in [0,m]: at the branch point there, the zero of W along F=0 is simple
for ts in dt:
    flint.ctx.prec = 6000
    P = arb_poly([p(ts) for p in colp])
    d = P.derivative()
    mm = m_of(ts)
    nb = 0
    for z in acb_poly(d).roots(tol=arb(2) ** -1500, maxprec=6000):
        if not z.imag.contains(0):
            continue
        x = z.real
        if x < 0 or x > mm:
            continue
        if not P(x).contains(0):
            continue
        assert x > 0 and x < mm
        nb += 1
        ph = phys(ts, x, ts)
        assert len(ph) == 1
        rho, v = ph[0]
        if v.contains(0):
            nd = nondeg(ts, x, rho)
            log(
                "double zero t=%s, w=%s: physical rho=%s is a zero of W, transversality %s"
                % (S(ts), S(x), S(rho), nd.str(5, radius=False))
            )
            assert not nd.contains(0)
        else:
            log(
                "double zero t=%s, w=%s: physical rho=%s, W=%s -> not a zero"
                % (S(ts), S(x), S(rho), v.real.str(5, radius=False))
            )
    if nb == 0:
        log("t=%s: the double zero is not in [0,m]" % S(ts))


# --- 3. the exceptional lines w=1 and L=0
def at_w1(P):
    d = {}
    for (i, j, l), v in P.to_dict().items():
        d[(i, 0, l)] = d.get((i, 0, l), 0) + int(v)
    return ctx.from_dict(d)


def at_L(P):  # w = 3t(t+1)/(2(t^2+t+1)), denominators cleared
    k = P.degrees()[1]
    o = ctx.from_dict({})
    nu = 3 * t * (t + 1)
    de = 2 * (t**2 + t + 1)
    by = {}
    for (i, j, l), v in P.to_dict().items():
        by.setdefault(j, {})[(i, 0, l)] = int(v)
    for j, d in by.items():
        o = o + ctx.from_dict(d) * nu**j * de ** (k - j)
    return o


for name, ev, div, wf in (
    ("w=1", at_w1, r + 1, lambda T: arb(1)),
    ("L=0", at_L, r, lambda T: 3 * T * (T + 1) / (2 * (T * T + T + 1))),
):
    f1, q1 = ev(F), ev(W)
    kf = kq = 0
    while (g := divmod(f1, div))[1] == 0:
        f1 = g[0]
        kf += 1
    while (g := divmod(q1, div))[1] == 0:
        q1 = g[0]
        kq += 1
    R_ = f1.resultant(q1, "rho")
    assert R_ != 0
    open(os.path.join(EX, "eliminant_%s.txt" % name.replace("=", "")), "w").write(
        " ".join(str(int(c)) for c in uni(R_).coeffs())
    )
    ro = rr(uni(R_))
    log(
        "%s: F divisible by (%s)^%d, W by ^%d; other common roots need t in"
        % (name, div, kf, kq),
        [S(x) for x in ro],
    )
    for ts in ro:
        flint.ctx.prec = 6000
        wb = wf(ts)
        if not wb < m_of(ts):
            log("   t=%s: outside w<m" % S(ts))
            assert wb > m_of(ts)
            continue
        for x, v in phys(ts, wb, name, f1):
            if v.contains(0):
                nd = nondeg(ts, wb, x)
                log(
                    "   t=%s: physical zero, rho=%s, transversality" % (S(ts), S(x)),
                    nd.str(5, radius=False),
                )
                assert not nd.contains(0)
            else:
                log(
                    "   t=%s: physical point is not a zero (W=%s)"
                    % (S(ts), v.real.str(5, radius=False))
                )


# --- 4. zeros of W on the optimal branch at R=2 and R=4
def count(ts):
    flint.ctx.prec = 6000
    P = arb_poly([p(ts) for p in colp])
    o = []
    for z in acb_poly(P).roots(tol=arb(2) ** -1500, maxprec=6000):
        if not z.imag.contains(0):
            continue
        x = z.real
        if x < 0 or x > m_of(ts):
            continue
        assert x > 0 and x < m_of(ts)
        ph = phys(ts, x, ts)
        assert len(ph) == 1
        o.append((S(x, 20), S(ph[0][0]), "ZERO" if ph[0][1].contains(0) else "no"))
    return o


for name, ts in (("R=2", arb(2).sqrt()), ("R=4", arb(2))):
    c = count(ts)
    log(name + ": zeros w of Gamma in (0,m), physical rho there, W=0 there?", c)
    assert [x[2] for x in c].count("ZERO") == 1
# --- 5. sign convention: near phi=0 (V''>0) W<0; tested on the branch at t=2, w=1.2 (m=1.2649) and w=0.2 (near phi=pi)
flint.ctx.prec = 300
for wv, sg in ((arb(6) / 5, -1), (arb(1) / 5, 1)):
    ph = phys(arb(2), wv, "sign")
    assert len(ph) == 1
    v = ph[0][1].real
    log("R=4, w=%s: rho=%s, W=%s" % (S(wv), S(ph[0][0]), v.str(5, radius=False)))
    assert (v < 0) if sg < 0 else (v > 0)
log("DONE")

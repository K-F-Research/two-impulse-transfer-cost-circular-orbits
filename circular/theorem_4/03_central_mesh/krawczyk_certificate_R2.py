# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 4 (R = 2): Krawczyk certificates of Section 5.6.3 of the article.
#
# Certifies existence and uniqueness of a zero of F = (C_p, H) in two boxes:
#   (A) coordinates (p, x), x = cos(phi), half-width 1e-8;
#   (B) coordinates (p, phi), half-width 1e-9.
# The Jacobians are interval evaluations of closed-form derivatives on the whole
# box (no finite differences). Interval arithmetic: mpmath iv, 60 digits,
# outward rounding. Ordinary arithmetic (Newton refinement, preconditioner):
# 70 digits; it certifies nothing by itself.
#
# Written on 2026-12-29 from the formulas of the article. Independent of
# mesh_certificate_R2.py, which uses a box of half-width 1e-7 in (p, phi).
#
# Requires: sympy, mpmath.   Usage: python3 krawczyk_certificate_R2.py

import mpmath as mp
import sympy as sp

mp.iv.dps = 60
mp.mp.dps = 70
iv = mp.iv

p, x, u1, u2 = sp.symbols("p x u1 u2")
A = p - 1
B = p / 2 - 1
e2 = A**2 + (A * x + B) ** 2 / (1 - x**2)
S1 = 3 + (e2 - 1) / p - 2 * sp.sqrt(p)
S2 = sp.Rational(3, 2) + (e2 - 1) / p - sp.sqrt(p / 2)
# partial derivatives S_i^(j,k) are kept as separate small expressions
idx = [(j, k) for j in range(4) for k in range(4) if j + k <= 3]
dS = {(i, j, k): sp.together(sp.diff(S, p, j, x, k)) for i, S in ((1, S1), (2, S2)) for j, k in idx}
sym = {key: sp.Symbol("s%d_%d%d" % key) for key in dS}


def D(expr, v):
    """Total derivative of an expression in p, x and the symbols s_i_jk."""
    out = sp.diff(expr, v)
    for (i, j, k), s in sym.items():
        if expr.has(s):
            out += sp.diff(expr, s) * sym[(i, j + 1, k) if v is p else (i, j, k + 1)]
    return out


C = sp.sqrt(sym[1, 0, 0]) + sp.sqrt(sym[2, 0, 0])
Cp, Cx = D(C, p), D(C, x)
Cpp, Cpx, Cxx = D(Cp, p), D(Cp, x), D(Cx, x)
H = ((1 - x**2) * Cxx - x * Cx) * Cpp - (1 - x**2) * Cpx**2
quantities = [Cp, H, Cpp, Cpx, D(H, p), D(H, x)]

keys = list(dS)


def compile_for(ctx):
    m = [{"sqrt": ctx.sqrt, "Rational": lambda a, b: ctx.mpf(a) / b, "mpf": ctx.mpf}]
    fS = [sp.lambdify((p, x), dS[k], modules=m) for k in keys]
    fQ = sp.lambdify([p, x] + [sym[k] for k in keys], quantities, modules=m)

    def ev(pv, xv):
        s = [ctx.mpf(1) * f(pv, xv) for f in fS]
        return fQ(pv, xv, *s), s[keys.index((1, 0, 0))], s[keys.index((2, 0, 0))]

    return ev


ev_mp, ev_iv = compile_for(mp.mp), compile_for(iv)

# --- Newton refinement (seed only) ------------------------------------------
pc, xc = mp.mpf("0.0942372201038"), mp.cos(mp.mpf("164.3710517") * mp.pi / 180)
for _ in range(8):
    (cp, h, cpp, cpx, hp, hx), _, _ = ev_mp(pc, xc)
    det = cpp * hx - cpx * hp
    pc, xc = pc - (hx * cp - cpx * h) / det, xc - (cpp * h - hp * cp) / det
phic = mp.acos(xc)
print("p_c   =", mp.nstr(pc, 41))
print("w_c   =", mp.nstr(mp.sqrt(pc), 35))
print("x_c   =", mp.nstr(xc, 25))
print("phi_c =", mp.nstr(phic * 180 / mp.pi, 41), "deg")


def strictly_inside(inner, outer):
    return inner.a > outer.a and inner.b < outer.b


def krawczyk(name, z0, r, polar):
    """Krawczyk test on the box z0 +- r; second coordinate x or phi (polar)."""
    r = iv.mpf(r)
    c = [iv.mpf(z0[0]), iv.mpf(z0[1])]
    box = [t + r * iv.mpf([-1, 1]) for t in c]

    def F_and_J(a, b, ctx, ev):
        xv = ctx.cos(b) if polar else b
        (cp, h, cpp, cpx, hp, hx), s1, s2 = ev(a, xv)
        f = -ctx.sin(b) if polar else ctx.mpf(1)
        return (cp, h), ((cpp, cpx * f), (hp, hx * f)), s1, s2

    _, J0, _, _ = F_and_J(z0[0], z0[1], mp.mp, ev_mp)
    det = J0[0][0] * J0[1][1] - J0[0][1] * J0[1][0]
    Y = [[iv.mpf(J0[1][1] / det), iv.mpf(-J0[0][1] / det)], [iv.mpf(-J0[1][0] / det), iv.mpf(J0[0][0] / det)]]
    detY = Y[0][0] * Y[1][1] - Y[0][1] * Y[1][0]
    F0, _, _, _ = F_and_J(c[0], c[1], iv, ev_iv)
    _, J, s1, s2 = F_and_J(box[0], box[1], iv, ev_iv)
    K = []
    for i in range(2):
        k = c[i] - (Y[i][0] * F0[0] + Y[i][1] * F0[1])
        for j in range(2):
            m = (1 if i == j else 0) - (Y[i][0] * J[0][j] + Y[i][1] * J[1][j])
            k += m * (box[j] - c[j])
        K.append(k)
    checks = {
        "K(box) strictly inside box, coordinate 1": strictly_inside(K[0], box[0]),
        "K(box) strictly inside box, coordinate 2": strictly_inside(K[1], box[1]),
        "preconditioner non-singular": detY.a > 0 or detY.b < 0,
        "S1 > 0 on the box": s1.a > 0,
        "S2 > 0 on the box": s2.a > 0,
        "C_pp > 0 on the box": J[0][0].a > 0,
    }
    print("\n" + name)
    for i in range(2):
        rad = max(abs(mp.mpf(K[i].a) - z0[i]), abs(mp.mpf(K[i].b) - z0[i]))
        print("  radius of K(box), coordinate %d: %s" % (i + 1, mp.nstr(rad, 5)))
    for label, ok in checks.items():
        print("  %-45s %s" % (label, "PASS" if ok else "FAIL"))
    return all(checks.values())


ok = krawczyk("(A) coordinates (p, cos phi), half-width 1e-8", (pc, xc), "1e-8", False)
ok &= krawczyk("(B) coordinates (p, phi), half-width 1e-9", (pc, phic), "1e-9", True)
print("\n" + ("ALL CHECKS PASSED" if ok else "CERTIFICATION FAILED"))
raise SystemExit(0 if ok else 1)

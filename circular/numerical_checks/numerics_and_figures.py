# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Numerical values and figures of the article.
#
# Computes Tables 4 and 6, the balance of identity (dagger) of Section 5.7, the
# limit of Proposition 5.11, the dimensional examples of Section 7.2, and
# Figures 1, 3 and 4. High-precision numerics; nothing here is certified.
#
# Requires: mpmath, numpy, matplotlib.
# Usage: python3 numerics_and_figures.py [output_dir]

import sys
import logging
import os
import mpmath as mp
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
mp.mp.dps = 40
m = mp.mpf


def Cf(X, q, K):
    a = 1 - K**2
    b = 1 + K**2
    U = q / X
    A = U * (1 - b * X * X / 2)
    B = a / (2 * U)
    return mp.sqrt((A + B) ** 2 + (X - 1) ** 2) + mp.sqrt(
        (B - A) ** 2 + K**2 * (K * X - 1) ** 2
    )


def ws(ph, r):
    """sqrt(p*) from the unique stationary point; bracket = (p2*, p_H) (Theorem 3.12, Corollary 3.25)"""
    q = mp.cot(ph / 2)
    K = 1 / mp.sqrt(r)
    c = mp.cos(ph)
    f = lambda X: mp.diff(lambda z: Cf(z, q, K), X)
    return mp.findroot(
        f,
        (mp.sqrt(r * (1 + c) / (r + c)), mp.sqrt(2 * r / (r + 1))),
        solver="anderson",
        tol=1e-50,
        maxsteps=200,
        verify=False,
    )


def V(ph, r):
    return Cf(ws(ph, r), mp.cot(ph / 2), 1 / mp.sqrt(r))


def V2(ph, r, h=m("1e-7")):
    return (V(ph + h, r) - 2 * V(ph, r) + V(ph - h, r)) / h**2


def lim(r):
    y = 1 / r
    D = mp.sqrt(3 - 2 * y)
    return (
        -(
            2 * (1 - y) * (1 + 2 * y) / D**3
            + (y + 1 / D) ** 2 / ((1 - y) ** 2 * (1 / D + 1 / mp.sqrt(y)))
        )
        / 4
    )


def terms(ph, r):
    h = m("1e-8")
    v = [V(ph + j * h, r) for j in (-1, 0, 1)]
    d1 = (v[2] - v[0]) / (2 * h)
    d2 = (v[2] - 2 * v[1] + v[0]) / h**2
    z = mp.cot(ph / 2) ** 2
    Vz = -d1 / (mp.sqrt(z) * (1 + z))
    t2 = (1 + z) * (1 + 3 * z) / 2 * Vz
    return z, Vz, (d2 - t2) / (z * (1 + z) ** 2), d2 - t2, t2, d2


print("--- Table 4")
g = [mp.pi * j / 180 for j in list(range(2, 179, 4)) + [179, m("179.5"), m("179.9")]]
for r in map(m, ("1.05", "1.2", "1.5", "2", "3", "5", "10", "20", "100", "1000")):
    v = [V2(x, r) for x in g]
    ch = [i for i in range(len(g) - 1) if v[i] * v[i + 1] < 0]
    pc = mp.findroot(
        lambda x: V2(x, r),
        (g[ch[0]], g[ch[0] + 1]),
        solver="anderson",
        tol=1e-24,
        verify=False,
    )
    print(
        mp.nstr(r, 6),
        "sign changes",
        len(ch),
        "phi_c",
        mp.nstr(pc * 180 / mp.pi, 9),
        "p*",
        mp.nstr(ws(pc, r) ** 2, 8),
        "V''(pi-)",
        mp.nstr(lim(r), 7),
    )
print("--- identity (dagger), R=2: z, V_z, V_zz, term1, term2, sum")
for d in ("1", "90", "164.371051653747", "179"):
    print(d, [mp.nstr(x, 8) for x in terms(m(d) * mp.pi / 180, m(2))])
print("--- Table 6")


def comp(p, th, R=m(2)):
    c = -mp.cos(th)
    s = mp.sin(th)
    a = (R * (1 + c) - (1 + R * c) * p) / (R * s * mp.sqrt(p))
    b = ((R + c) * p - R * (1 + c)) / (R * s * mp.sqrt(p))
    return (
        mp.sqrt(a * a + (mp.sqrt(p) - 1) ** 2)
        + mp.sqrt(b * b + (mp.sqrt(p) / R - 1 / mp.sqrt(R)) ** 2),
        a,
        b,
    )


def SC(z):
    if abs(z) < 1e-6:
        return [
            sum((-z) ** k / mp.factorial(2 * k + j) for k in range(8)) for j in (3, 2)
        ]
    if z > 0:
        q = mp.sqrt(z)
        return (q - mp.sin(q)) / q**3, (1 - mp.cos(q)) / z
    q = mp.sqrt(-z)
    return (mp.sinh(q) - q) / q**3, (mp.cosh(q) - 1) / (-z)


def lam(th, T, z0, R=m(2)):
    A = mp.sin(th) * mp.sqrt(R / (1 - mp.cos(th)))
    Y = lambda z: 1 + R + A * (z * SC(z)[0] - 1) / mp.sqrt(SC(z)[1])
    z = mp.findroot(
        lambda z: (Y(z) / SC(z)[1]) ** 1.5 * SC(z)[0] + A * mp.sqrt(Y(z)) - T,
        z0,
        tol=1e-26,
    )
    y = Y(z)
    F = 1 - y
    G = A * mp.sqrt(y)
    r2 = mp.matrix([R * mp.cos(th), R * mp.sin(th)])
    r1 = mp.matrix([1, 0])
    a = (r2 - F * r1) / G
    b = ((1 - y / R) * r2 - r1) / G
    vc = mp.matrix([-mp.sin(th), mp.cos(th)]) / mp.sqrt(R)
    return (
        mp.norm(a - mp.matrix([0, 1])) + mp.norm(b - vc),
        a[1] ** 2,
        a[0],
        b[0] * mp.cos(th) + b[1] * mp.sin(th),
        z,
    )


mp.mp.dps = 30
for d, T0, p0 in (
    (m(179), 5.73756, 1.3333276),
    (m(90), 3.0968, 1.1978),
    (m("15.628948346252781"), 2.12962, 0.0942372),
):
    th = d * mp.pi / 180
    ps = mp.findroot(lambda q: mp.diff(lambda r: comp(r, th)[0], q), p0)
    dv, a, b = comp(ps, th)
    zz = None
    for s in (9, 3, 1, 2, 4, 6, 8):
        try:
            L = lam(th, T0, s)
            if -1 < L[4] < 39:
                zz = L[4]
                break
        except Exception:
            pass
    Ts = mp.findroot(
        lambda T: mp.diff(lambda q: lam(th, q, zz)[0], T, h=m("1e-9")), T0, tol=1e-14
    )
    L = lam(th, Ts, zz)
    # method 1: p from the minimization over p, T from Kepler's equation in
    # integral form; method 2: T from the minimization over T, p = h^2
    nu1 = mp.atan2(a * mp.sqrt(ps), ps - 1)
    e = mp.hypot(a * mp.sqrt(ps), ps - 1)
    Tp = ps**1.5 * mp.quad(
        lambda nu: (1 + e * mp.cos(nu)) ** -2, mp.linspace(nu1, nu1 + th, 9)
    )
    print("theta =", mp.nstr(d, 11), "deg")
    for name, x, y in (
        ("T   ", Tp, Ts),
        ("p   ", ps, L[1]),
        ("dv  ", dv, L[0]),
        ("vr1 ", a, L[2]),
        ("vr2 ", b, L[3]),
    ):
        print(
            " ",
            name,
            "min over p",
            mp.nstr(x, 12, strip_zeros=False),
            "| min over T",
            mp.nstr(y, 12, strip_zeros=False),
            "| abs diff",
            mp.nstr(abs(x - y), 2),
        )
print("--- dimensional examples, R=1.5")
for d in (15, 5):
    ph = d * mp.pi / 180
    K = m("0.0910629897") * ph**2
    ex = V(ph, m("1.5")) - V(m("1e-9"), m("1.5"))
    print(
        d,
        "deg: K phi^2",
        mp.nstr(K, 6),
        "exact",
        mp.nstr(ex, 6),
        "| m/s: 6678 km",
        mp.nstr(K * 7725.84, 4),
        " 1 au",
        mp.nstr(K * 29784.7, 4),
    )
print("--- Table 7: relative error of the quadratic surrogate, R=1.5 (percent)")
for d in (5, 10, 15, 20, 25, 30):
    ph = d * mp.pi / 180
    exact = V(ph, m("1.5"))
    model = V(m("1e-9"), m("1.5")) + m("0.0910629897") * ph**2
    print(d, "deg:", mp.nstr(100 * abs(model - exact) / exact, 3))
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update(
    {
        "font.family": ["Liberation Sans", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 9,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "savefig.dpi": 400,
        "savefig.bbox": "tight",
    }
)
red, blu, grn, gry = "#B2182B", "#2166AC", "#1B7837", "#6B6B6B"
R = 2.2
th = np.radians(115)
ph = np.pi - th
ps = float(ws(m(ph), m("2.2")) ** 2)
c, s = np.cos(ph), np.sin(ph)
e1 = (R * (1 + c) - (1 + R * c) * ps) / (R * s)
e = np.hypot(e1, ps - 1)
nu = np.arctan2(e1, ps - 1)
fig, ax = plt.subplots(figsize=(3.9, 3.6))
tt = np.linspace(0, 2 * np.pi, 400)
for r in (1, R):
    ax.plot(r * np.cos(tt), r * np.sin(tt), color=gry, lw=1)
a = np.linspace(0, th, 200)
r = ps / (1 + e * np.cos(nu + a))
ax.plot(r * np.cos(a), r * np.sin(a), color=red, lw=2)
a = np.linspace(0, np.pi, 200)
r = 2 * R / (R + 1) / (1 + (R - 1) / (R + 1) * np.cos(a))
ax.plot(r * np.cos(a), r * np.sin(a), color=blu, lw=1.5, ls=(0, (5, 2)))
ax.plot(0, 0, "ko", ms=5)
ax.plot([0, 1], [0, 0], "k", lw=0.7)
ax.plot([0, R * np.cos(th)], [0, R * np.sin(th)], "k", lw=0.7)
ax.plot([0, -R], [0, 0], "k:", lw=0.7)
ax.add_patch(Arc((0, 0), 0.8, 0.8, theta1=0, theta2=115, color="k"))
ax.add_patch(Arc((0, 0), 1.1, 1.1, theta1=115, theta2=180, color=red))
ax.text(0.2, 0.45, "θ", fontsize=9)
ax.text(-0.62, 0.36, "φ", fontsize=9, color=red, ha="center")
ax.text(0, -2.75, "φ = π − θ", fontsize=9, color=red, ha="center")
ax.plot(1, 0, "ko", ms=4)
ax.plot(R * np.cos(th), R * np.sin(th), "o", color=red, ms=5)
ax.plot(-R, 0, "s", color=blu, ms=5)
ax.text(1.12, -0.12, "Δv₁", va="top")
ax.text(R * np.cos(th) - 0.15, R * np.sin(th) + 0.14, "Δv₂", color=red, ha="right")
ax.text(-R - 0.15, 0, "Hohmann\narrival\n(θ = π)", color=blu, va="center", ha="right")
ax.text(0.42, -0.62, "r₁", fontsize=9)
ax.text(1.05, -1.65, "r₂", fontsize=9)
ax.set_aspect("equal")
ax.set_xlim(-3.4, 2.4)
ax.set_ylim(-2.9, 2.5)
ax.axis("off")
fig.savefig(os.path.join(OUT, "fig1_geometry.png"))
plt.close(fig)
fig, ax = plt.subplots(figsize=(3.5, 2.6))
mp.mp.dps = 30
gm = np.concatenate([np.linspace(0.1, 170, 86), np.linspace(171, 179.9, 30)])
for R2, col, style in (("1.5", blu, "-"), ("2", red, (0, (5, 2))), ("5", grn, (0, (1, 1)))):
    y = [float(V(m(float(d)) * mp.pi / 180, m(R2))) for d in gm]
    assert all(b > a for a, b in zip(y, y[1:]))
    ax.plot(gm, y, color=col, lw=1.8, ls=style, label="R = " + R2)
ax.legend(loc="upper left")
ax.set(
    xlim=(-3, 183),
    ylim=(0, 2.25),
    xticks=range(0, 181, 30),
    xlabel="Deviation from Hohmann, φ (degrees)",
    ylabel="Normalized cost V$_R$(φ)",
)
fig.savefig(os.path.join(OUT, "fig2_monotonicity.png"))
plt.close(fig)
mp.mp.dps = 40
two = m(2)
g = np.concatenate([np.linspace(1, 170, 86), np.linspace(171, 179.5, 35)])
D = [terms(m(float(d)) * mp.pi / 180, two) for d in g]
t1, t2, d2 = (np.array([float(x[i]) for x in D]) for i in (3, 4, 5))
zz = np.logspace(-3, 1.3, 120)
Vz = [float(V(2 * mp.acot(mp.sqrt(m(float(q)))), two)) for q in zz]
VH = 0.2844570503761732
fig, (A1, A2) = plt.subplots(2, 1, figsize=(3.4, 5), layout="constrained")
A1.plot(zz, Vz, color=grn, lw=1.8)
A1.axhline(VH, color=gry, lw=0.8, ls=":")
A1.text(19.5, 0.46, "dotted: Hohmann cost V₂(0)", ha="right", color="#4d4d4d")
A1.plot(0.018834909, 1.767905, "o", color=red, ms=4)
A1.annotate(
    "φ = φc",
    (0.0188, 1.768),
    (2, 1.70),
    color=red,
    arrowprops=dict(arrowstyle="-", color=red, lw=0.7),
)
A1.set(
    xlim=(-0.6, 20.5),
    ylim=(0.2, 2.2),
    xticks=range(0, 21, 5),
    xlabel="z = cot²(φ/2)",
    ylabel="Optimal cost V(z)",
)
A1.set_title("a", loc="left", fontweight="bold", x=-0.18)
A2.axhline(0, color="k", lw=0.7)
A2.plot(g, t1, color=grn, lw=1.3, ls=(0, (5, 2)))
A2.plot(g, t2, color=blu, lw=1.3, ls=(0, (1, 1)))
A2.plot(g, d2, color=red, lw=2)
A2.axvline(164.3710517, color=gry, lw=0.8, ls=":")
A2.text(4, 1.45, "z(1+z)²V″(z), always > 0", color=grn)
A2.text(4, -1.45, "½(1+z)(1+3z)V′(z)", color=blu)
A2.text(6, 0.5, "sum = d²V₂/dφ²", color=red)
A2.set_title("φc = 164.37°", loc="right", fontsize=8)
A2.set_title("b", loc="left", fontweight="bold", x=-0.18)
A2.set(
    xlim=(0, 180),
    ylim=(-3, 3),
    xticks=range(0, 181, 30),
    xlabel="Deviation from Hohmann, φ (degrees)",
    ylabel="Contribution to d²V₂/dφ²",
)
fig.savefig(os.path.join(OUT, "fig3_curvatures.png"))
plt.close(fig)
g = np.linspace(0.05, 40, 81)
fig, ax = plt.subplots(figsize=(3.5, 2.7))
ax.plot(
    g,
    [float(V(m(float(d)) * mp.pi / 180, two)) for d in g],
    color=red,
    lw=2,
    label="V₂(φ), numerical minimization",
)
ax.plot(
    g,
    VH + 0.143388287774 * np.radians(g) ** 2,
    color=blu,
    lw=1.4,
    ls=(0, (5, 2)),
    label="V₂(0) + Kφ² (Theorem 2)",
)
ax.legend(loc="upper left")
ax.set(
    xlim=(-1, 41.5),
    ylim=(0.28, 0.36),
    xlabel="Deviation from Hohmann, φ (degrees)",
    ylabel="Normalized cost",
)
fig.savefig(os.path.join(OUT, "fig4_surrogate.png"))

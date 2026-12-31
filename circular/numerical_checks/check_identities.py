# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Exact symbolic checks of identities used in the proofs of the article.
#
# Covers Lemma 2.1, the boundary case of Section 3.7, Theorem 3.24,
# Corollary 3.25, Sections 4.2-4.3 and Proposition 5.11. Each identity is
# reduced to zero by sympy; the script stops at the first failure.
#
# Requires: sympy.
# Usage: python3 check_identities.py

import sympy as sp

x, Q, k, Y, v, t, tau, R, q, u, chi = sp.symbols(
    "x Q k Y v t tau R q u chi", positive=True
)
P = sp.symbols("P")


def ok(name, e):
    assert sp.simplify(e) == 0, name
    print("PASS", name)


Rk = 1 / k**2
a = 1 - k**2
b = 1 + k**2
c = (Q**2 - 1) / (Q**2 + 1)
s = 2 * Q / (Q**2 + 1)
p = x**2
U = Q / x
A = U * (1 - b * x**2 / 2)
B = a / (2 * U)
ok("2.7/3.24 v_r1 = B+A", (Rk * (1 + c) - (1 + Rk * c) * p) / (Rk * s * x) - (A + B))
ok("v_r2 = B-A", ((Rk + c) * p - Rk * (1 + c)) / (Rk * s * x) - (B - A))
S1 = (A + B) ** 2 + (x - 1) ** 2
S2 = (B - A) ** 2 + k**2 * (k * x - 1) ** 2
half = U**2 * (3 / x**2 + b**2 * x**2 / 4) + (1 + k**4) / 2 + a**2 / (4 * U**2 * x**2)
ok("3.24 S1''=k", sp.diff(S1, x, 2) - 2 * half)
ok("S2''=k", sp.diff(S2, x, 2) - 2 * half)
ok("S2'-S1'=2m", sp.diff(S2 - S1, x) - 2 * (1 - k**3))
ok(
    "S1+S2",
    S1
    + S2
    - (
        2 * U**2 * (1 - b * x**2 / 2) ** 2
        + (x - 1) ** 2
        + k**2 * (k * x - 1) ** 2
        + a**2 / (2 * U**2)
    ),
)
y = v**2 / 2
ok("lemma Y<=2", y**2 + 12 - (2 * v - (2 - y)) ** 2 - 2 * (1 + v) * (4 - v**2))
ok("lemma Y>=2", y**2 + 12 - (2 * v - (y - 2)) ** 2 - 2 * (v - 1) * (v**2 - 4))
ok("T0", (1 + k**2) - (1 + k**3) ** 2 / (1 + k**4) - k**2 * (1 - k) ** 2 / (1 + k**4))
ok("final", (1 + k + k**2) ** 2 - (1 + k) ** 2 * (1 + k**2) - k**2)
pH = 2 * R / (R + 1)
cc = 1 - 2 * tau
D = (R**2 + 2 * R * cc + 1) / (R**2 * (1 - cc**2)) - (1 + cc) / (1 - cc) / pH**2
ok("3.25 D(p_H)", D - ((R + 1) ** 2 * (2 - tau) - 4 * R) / (4 * R**2 * (1 - tau)))
ok(
    "3.25 polynomial",
    2 * (t**4 + 1) ** 2
    - (t**3 + 1) ** 2 * (t**2 + 1)
    - (t - 1) ** 2 * (t**6 + 2 * t**5 + 2 * t**4 + 2 * t**2 + 2 * t + 1),
)
cb = -1 / R
ok(
    "3.7 boundary g",
    ((P - 1) * cb + P / R - 1) * ((P - 1) + (P / R - 1) * cb)
    + (R - 1) ** 2 * ((R + 1) * P - R) / R**3,
)
eH = (R - 1) / (R + 1)
sg = (R + 1) / R
pp = pH + 4 * q * tau
X = pp - 1
Z = pp / R - 1
ct = -1 + 2 * tau
e2 = (
    eH**2 + 4 * tau * (sg**2 * q**2 + eH**2 * sg * q) - 16 * q**2 * tau**2 / R
) / (1 - tau)
ok("4.2 e^2", (X**2 + Z**2 - 2 * X * Z * ct) / (4 * tau * (1 - tau)) - e2)
for n, xi, vc, vt in ((1, X, 1, sp.sqrt(pp)), (2, Z, 1 / sp.sqrt(R), sp.sqrt(pp) / R)):
    S = (e2 - xi**2) / pp + (vt - vc) ** 2
    v0 = vt.subs(tau, 0)
    ok(
        f"4.3 dS{n}/dtau",
        sp.diff(S, tau).subs(tau, 0) / 4
        - (
            (sg**2 * q**2 + eH**2 * sg * q + eH**2 / 4) / pH
            - ((eH**2 - 1) / pH**2 + vc * v0 / pH) * q
        ),
    )
w = k**2
ok("5.11 sign", w**2 * (3 - 2 * w) - 1 + (1 - w) ** 2 * (1 + 2 * w))
print("ALL PASSED")

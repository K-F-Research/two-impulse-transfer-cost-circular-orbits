# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
"""Build /tmp/F0_dummy_cancelled.pkl, the input of build_P.py (run this first).

It is the curvature determinant H of Theorem 4 (R = 2) near phi = pi,
    F0(w, Y) = w^4 * H(p, x),   p = w^2,   x = cos(phi) = -1 + w^2*Y,
with the square roots sqrt(S1), sqrt(S2) replaced by independent symbols
u1, u2, and the resulting rational fraction reduced to lowest terms. The
formulas are those of F0_full_pipeline.py, which computes F0 but does not
save it. The result is compared with a direct evaluation of w^4*H.
"""
import pickle

import mpmath as mp
import sympy as sp

p, x, w, Y, u1, u2 = sp.symbols('p x w Y u1 u2', positive=True)
RT2 = sp.sqrt(2)

A = p - 1
B = p/2 - 1
E = A**2 + (A*x + B)**2/(1 - x**2)
# 2*v_c1*v_theta1 = 2*sqrt(p); 2*v_c2*v_theta2 = sqrt(p/2): only sqrt(p) = w occurs
S1 = 3 + (E - 1)/p - 2*sp.sqrt(p)
S2 = sp.Rational(3, 2) + (E - 1)/p - sp.sqrt(p)/RT2


def C_derivative(q, r=None):
    result = 0
    for Si, u in ((S1, u1), (S2, u2)):
        Si_q = sp.diff(Si, q)
        if r is None:
            result += Si_q/(2*u)
        else:
            result += sp.diff(Si, q, r)/(2*u) - Si_q*sp.diff(Si, r)/(4*u**3)
    return result


Cpp, Cx, Cxx, Cpx = (C_derivative(p, p), C_derivative(x),
                     C_derivative(x, x), C_derivative(p, x))
sub = {p: w**2, x: -1 + w**2*Y}
parts = [sp.cancel(sp.together(e.subs(sub, simultaneous=True)))
         for e in (Cpp, Cx, Cxx, Cpx)]
Cpp, Cx, Cxx, Cpx = parts
X = -1 + w**2*Y
F0 = sp.cancel(sp.together(w**4*(((1 - X**2)*Cxx - X*Cx)*Cpp - (1 - X**2)*Cpx**2)))

# --- check against the primitive cost function, differentiated in (p, phi) ---
mp.mp.dps = 60
q, f = sp.symbols('q f', positive=True)
C = sum(sp.sqrt(s.subs({p: q, x: sp.cos(f)}, simultaneous=True)) for s in (S1, S2))
H = sp.diff(C, f, 2)*sp.diff(C, q, 2) - sp.diff(C, q, f)**2
H_mp = sp.lambdify((q, f), H, 'mpmath', cse=True)
S_mp = sp.lambdify((q, f), [s.subs({p: q, x: sp.cos(f)}, simultaneous=True) for s in (S1, S2)], 'mpmath')
F0_mp = sp.lambdify((w, Y, u1, u2), F0, 'mpmath', cse=True)
worst = mp.mpf(0)
for wv, Yv in (('0.01', '0.49'), ('0.05', '0.47'), ('0.15', '0.43'), ('0.3', '0.4')):
    wv, Yv = mp.mpf(wv), mp.mpf(Yv)
    phi = mp.acos(-1 + wv**2*Yv)
    s1, s2 = S_mp(wv**2, phi)
    ref = wv**4*H_mp(wv**2, phi)
    worst = max(worst, abs(F0_mp(wv, Yv, mp.sqrt(s1), mp.sqrt(s2))/ref - 1))
print("max relative difference with w^4*H from the primitive cost:", mp.nstr(worst, 3))
assert worst < mp.mpf('1e-40')

with open('/tmp/F0_dummy_cancelled.pkl', 'wb') as fh:
    pickle.dump(F0, fh)
print("written: /tmp/F0_dummy_cancelled.pkl")

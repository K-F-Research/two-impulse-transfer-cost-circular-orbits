# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
"""Build the symbolic expressions of the Hohmann side of Theorem 4 (R = 2).
Run this first. It writes
    /tmp/hohmann_regular_exprs.pkl   (Ghat, tCpphat, tHhat, S1_hat, S2_hat)
    /tmp/hohmann_FROZEN_v1.pkl       (Ghat, Ghat_a, Ghat_t, tHhat, S1_hat, S2_hat)
which the scripts of 04_hohmann_endpoint, 05_upper_bridge and 06_global_audit read.

Variables: t = sin(phi/2)^2, p = 4/3 + a*t. After cancellation every
expression except Ghat_t is regular at t = 0 (Ghat_t is used only for
t >= 1e-4).

The script makes two checks before writing:
  1. the SHA-256 fingerprint of the six expressions is the one recorded in
     05_upper_bridge/hohmann_full_mesh_archive.json, so they are, character
     for character, the expressions used for the archived mesh (the printed
     form depends on the sympy version: 1.14.0 was used);
  2. their values agree with C_p, C_pp and H differentiated directly from the
     primitive cost function.
"""
import hashlib
import json
import os
import pickle

import mpmath as mp
import sympy as sp

p, t, a = sp.symbols('p t a')
p_of_t_a = sp.Rational(4, 3) + a*t
c = 1 - 2*t                                    # cos(phi)

x, y = p - 1, p/2 - 1
e2 = x**2 + (x*c + y)**2/(1 - c**2)
S1 = sp.cancel(sp.together(3 + (e2 - 1)/p - 2*sp.sqrt(p)))
S2 = sp.cancel(sp.together(sp.Rational(3, 2) + (e2 - 1)/p - sp.sqrt(p/2)))


def reg(expr):
    """Substitute p = 4/3 + a*t and cancel the powers of t."""
    return sp.cancel(expr.subs(p, p_of_t_a))


S = [S1, S2]
Sh = [reg(s) for s in S]
Sp = [reg(sp.diff(s, p)) for s in S]
St = [reg(sp.diff(s, t)) for s in S]
tSpp = [reg(t*sp.diff(s, p, 2)) for s in S]
tSpt = [reg(t*sp.diff(s, p, t)) for s in S]
tStt = [reg(t*sp.diff(s, t, 2)) for s in S]


def second(tSqr, Sq, Sr):
    """t * C_qr from t*S_qr, S_q and S_r."""
    return sum(tSqr[k]/(2*sp.sqrt(Sh[k])) - t*Sq[k]*Sr[k]/(4*Sh[k]**sp.Rational(3, 2))
               for k in (0, 1))


Ghat = sum(Sp[k]/(2*sp.sqrt(Sh[k])) for k in (0, 1))     # C_p
Cthat = sum(St[k]/(2*sp.sqrt(Sh[k])) for k in (0, 1))    # C_t
tCpphat = second(tSpp, Sp, Sp)                           # t*C_pp = d(Ghat)/da
tCpthat = second(tSpt, Sp, St)
tCtthat = second(tStt, St, St)
Ghat_t = (a*tCpphat + tCpthat)/t                         # d(Ghat)/dt at fixed a
# t*H, with d/dphi = sqrt(t(1-t)) d/dt
tHhat = (1 - t)*tCtthat*tCpphat + (1 - 2*t)/2*Cthat*tCpphat - (1 - t)*tCpthat**2

FROZEN = {'Ghat': Ghat, 'Ghat_a': tCpphat, 'Ghat_t': Ghat_t, 'tHhat': tHhat,
          'S1_hat': Sh[0], 'S2_hat': Sh[1]}


def fingerprint(exprs):
    h = hashlib.sha256()
    for k in sorted(exprs):
        h.update(k.encode())
        h.update(str(exprs[k]).encode())
    return h.hexdigest()


def max_difference_with_primitive():
    mp.mp.dps = 60
    q, f = sp.symbols('q f', positive=True)
    co, si = sp.cos(f), sp.sin(f)
    ex = (q - 1)**2 + ((q - 1)*co + q/2 - 1)**2/si**2
    C = (sp.sqrt(3 + (ex - 1)/q - 2*sp.sqrt(q))
         + sp.sqrt(sp.Rational(3, 2) + (ex - 1)/q - sp.sqrt(q/2)))
    Cp = sp.diff(C, q)
    H = sp.diff(C, f, 2)*sp.diff(C, q, 2) - sp.diff(C, q, f)**2
    prim = sp.lambdify((q, f), [Cp, sp.diff(C, q, 2), H], 'mpmath', cse=True)
    regular = sp.lambdify((t, a), [Ghat, tCpphat, tHhat, Ghat_t], 'mpmath', cse=True)
    worst = mp.mpf(0)
    for tv, av in (('0.001', '-0.07'), ('0.05', '-0.1'), ('0.19', '-0.12'), ('0.2', '0.1')):
        tv, av = mp.mpf(tv), mp.mpf(av)
        g, gpp, h = prim(mp.mpf(4)/3 + av*tv, 2*mp.asin(mp.sqrt(tv)))
        r = regular(tv, av)
        slope = mp.diff(lambda s: regular(s, av)[0], tv)
        worst = max(worst, abs(r[0] - g), abs(r[1]/tv - gpp), abs(r[2]/tv/h - 1))
        assert abs(r[3] - slope) < mp.mpf('1e-15')*(1 + abs(slope))
    return worst


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, '..', '05_upper_bridge', 'hohmann_full_mesh_archive.json')) as fh:
        recorded = json.load(fh)['frozen_sha256']
    current = fingerprint(FROZEN)
    print('fingerprint recorded in the archive:', recorded)
    print('fingerprint of these expressions:   ', current)
    if current != recorded:
        raise SystemExit('FAIL: the printed expressions differ (sympy '
                         + sp.__version__ + '; the archive was made with 1.14.0)')
    worst = max_difference_with_primitive()
    print('max difference with the primitive cost function:', mp.nstr(worst, 3))
    assert worst < mp.mpf('1e-40')
    with open('/tmp/hohmann_FROZEN_v1.pkl', 'wb') as fh:
        pickle.dump(FROZEN, fh)
    with open('/tmp/hohmann_regular_exprs.pkl', 'wb') as fh:
        pickle.dump({'Ghat': Ghat, 'tCpphat': tCpphat, 'tHhat': tHhat,
                     'S1_hat': Sh[0], 'S2_hat': Sh[1]}, fh)
    print('PASS -- written: /tmp/hohmann_FROZEN_v1.pkl, /tmp/hohmann_regular_exprs.pkl')

# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
"""Junction at w = 0.15 between the lower bridge (02_lower_bridge, w <= 0.15)
and the central mesh (03_central_mesh, w >= 0.15), R = 2, Theorem 4.

Both regions are certified up to and including w = 0.15, each on its own
enclosure of the stationary branch C_p(p, phi) = 0. This script certifies, in
60-digit interval arithmetic, that the two enclosures hold the same root:
  1. at p0 = 0.15^2, C_p changes sign across an interval of half-width 1e-30
     in phi, so it holds a root;
  2. this root lies in the archived box of the last tile of the lower bridge
     (box YB, with cos(phi) = -1 + w^2 Y);
  3. a central tile starting at w = 0.15, certified by the interval Newton
     step of the central mesh, encloses the same interval;
  4. C_pphi > 0 at p0 on the hull of all these boxes, so that C_p(p0, .) has
     only one root there.
H < 0 is also evaluated at the junction point.
"""
import json
import os
import sys

import mpmath as mp
import sympy as sp

mp.iv.dps = 60
mp.mp.dps = 70

p, phi = sp.symbols('p phi', positive=True)
c, s = sp.cos(phi), sp.sin(phi)
x, y = p - 1, p/2 - 1
e2 = x**2 + (x*c + y)**2/s**2
S1 = 3 + (e2 - 1)/p - 2*sp.sqrt(p)
S2 = sp.Rational(3, 2) + (e2 - 1)/p - sp.sqrt(p/2)
C = sp.sqrt(S1) + sp.sqrt(S2)
Cp, Cphi = sp.diff(C, p), sp.diff(C, phi)
Cpp, Cpphi, Cphiphi = sp.diff(Cp, p), sp.diff(Cp, phi), sp.diff(Cphi, phi)
f = sp.lambdify((p, phi), Cp, 'mpmath')
iCp, iCpp, iCpphi = (sp.lambdify((p, phi), e, mp.iv) for e in (Cp, Cpp, Cpphi))
iH = sp.lambdify((p, phi), Cphiphi*Cpp - Cpphi**2, mp.iv)
lo, hi = (lambda z: mp.mpf(z.a)), (lambda z: mp.mpf(z.b))
ok = True


def check(name, cond, detail=""):
    global ok
    ok = ok and bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


w0 = mp.iv.mpf('0.15')
p0 = w0**2
root = mp.findroot(lambda t: f(mp.mpf('0.0225'), t), mp.acos(-1 + mp.mpf('0.0225')*mp.mpf('0.4322')))
d = mp.mpf(10)**-30
left, right = iCp(p0, mp.iv.mpf(root - d)), iCp(p0, mp.iv.mpf(root + d))
check("C_p has opposite signs at phi = root -/+ 1e-30", hi(left) < 0 < lo(right),
      f"phi = {mp.nstr(root, 25)} rad")

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, '..', '02_lower_bridge', 'lower_bridge_archive.json')) as fh:
    tile = max(json.load(fh)['tiles'], key=lambda r: mp.mpf(r['w_hi']))
check("last tile of the lower bridge ends at w = 0.15", mp.mpf(tile['w_hi']) == mp.mpf('0.15'))
eps = mp.mpf(10)**-38  # outward margin for the decimal rounding of the archive
Y = mp.iv.mpf([mp.mpf(tile['YB'][0]) + eps, mp.mpf(tile['YB'][1]) - eps])
cos_root = mp.iv.cos(mp.iv.mpf([root - d, root + d]))
Yr = (cos_root + 1)/p0
check("the root lies in the archived bridge box", lo(Y) < lo(Yr) and hi(Yr) < hi(Y),
      f"Y = {mp.nstr(lo(Yr), 15)} in [{mp.nstr(lo(Y), 8)}, {mp.nstr(hi(Y), 8)}]")
bridge_lo = mp.acos(-1 + mp.mpf('0.0225')*mp.mpf(tile['YB'][1])) - mp.mpf(10)**-20
bridge_hi = mp.acos(-1 + mp.mpf('0.0225')*mp.mpf(tile['YB'][0])) + mp.mpf(10)**-20

# central tile on [0.15, 0.1501]: interval Newton in phi, uniformly in p
P = mp.iv.mpf(['0.15', '0.1501'])**2
pm = (lo(P) + hi(P))/2
start = mp.iv.mpf([root - mp.mpf('2e-3'), root + mp.mpf('2e-3')])
box = start
for _ in range(20):
    m = (lo(box) + hi(box))/2
    num = iCp(mp.iv.mpf(pm), mp.iv.mpf(m)) + iCpp(P, mp.iv.mpf(m))*(P - mp.iv.mpf(pm))
    new = mp.iv.mpf(m) - num/iCpphi(P, box)
    box = mp.iv.mpf([max(lo(box), lo(new)), min(hi(box), hi(new))])
check("central tile [0.15, 0.1501]: interval Newton maps the bracket into its interior",
      lo(start) < lo(box) and hi(box) < hi(start), f"phi in [{mp.nstr(lo(box), 12)}, {mp.nstr(hi(box), 12)}]")
check("the same root lies in the central tile", lo(box) < root - d and root + d < hi(box))

hull = mp.iv.mpf([min(bridge_lo, lo(start)), max(bridge_hi, hi(start))])
n, edges = 64, None
edges = [lo(hull) + (hi(hull) - lo(hull))*k/n for k in range(n + 1)]
worst = min(lo(iCpphi(p0, mp.iv.mpf([edges[k], edges[k + 1]]))) for k in range(n))
check("C_pphi > 0 on the hull at p0: the root is unique there", worst > 0, f"lower bound {mp.nstr(worst, 8)}")
h = iH(p0, mp.iv.mpf([root - d, root + d]))
check("H < 0 at the junction point", hi(h) < 0, f"H = {mp.nstr(hi(h), 12)}")
print("\nALL CHECKS PASSED: the two regions describe the same branch at w = 0.15." if ok else "\nFAILED")
sys.exit(0 if ok else 1)

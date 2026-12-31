# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 4 (R = 2): junction of the central mesh and the Hohmann bridge.
#
# Extends the certified central mesh beyond w = 1.144701, up to w = 1.147101,
# so that it overlaps the Hohmann bridge on a macroscopic interval.
#
# Each of the 26 added tiles is certified by certify_tile() of
# hohmann_central_join.py: interval-Newton enclosure of the stationary branch,
# C_pp > 0, and mean-value enclosure of H. At the bridge abscissae contained in
# the overlap, the bridge root p is enclosed by certified opposite signs of
# C_p and is shown to lie inside a central tile.
#
# Input: hohmann_central_join.py and hohmann_full_mesh_archive.json, in the
# same folder.
# Requires: sympy, mpmath.
# Usage: python3 junction_wide_overlap_R2.py

import sys
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(
    sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "hohmann_central_join.py")
).read()
i = src.index("# 3. Fresh, independent certification")
i = src.rindex("# ----", 0, i)
exec(compile(src[:i], "hohmann_central_join.py[part 1-2]", "exec"))
iv = mp.iv
tiles = []
lo = mp.mpf("1.144501")
END = mp.mpf("1.147101")
step = mp.mpf("1e-4")
guess = phi_c
prev = None
while lo < END:
    hi = lo + step
    guess = newton_phi(((lo + hi) / 2) ** 2, guess)
    ok, B, H0, rem, sg = certify_tile(lo, hi, guess, mp.mpf("5e-4"))
    if not ok:
        step /= 2
        if step < mp.mpf("1e-7"):
            sys.exit("FAILED at s=%s" % lo)
        continue
    assert sg == 1
    a_, b_ = mp.mpf(B.a), mp.mpf(B.b)
    if prev:
        assert max(a_, prev[0]) <= min(b_, prev[1]), "branch discontinuity"
    cpp = iv_Cpp(iv.mpf([lo, hi]) ** 2, B)
    assert mp.mpf(cpp.a) > 0
    prev = (a_, b_)
    tiles.append((lo, hi, a_, b_, mp.mpf(H0.a) - rem))
    lo = hi
print(
    len(tiles),
    "tiles; s from",
    mp.nstr(tiles[0][0], 8),
    "to",
    mp.nstr(tiles[-1][1], 8),
    "; min certified H >",
    mp.nstr(min(t[4] for t in tiles), 6),
)
# common points: at archived bridge abscissae t_k inside the extension, enclose the root p(t_k)
arch = sorted(
    json.load(
        open(
            sys.argv[2]
            if len(sys.argv) > 2
            else os.path.join(HERE, "hohmann_full_mesh_archive.json")
        )
    )["tiles"],
    key=lambda r: mp.mpf(r["t_lo"]),
)
pts = []
for T in arch[::-1]:
    t = mp.mpf(T["t_lo"])
    tq = iv.mpf([t - mp.mpf("1e-45"), t + mp.mpf("1e-45")])
    ph0 = 2 * mp.asin(mp.sqrt(t))
    ph = iv.mpf([ph0 - mp.mpf("1e-40"), ph0 + mp.mpf("1e-40")])
    pr = mp.findroot(lambda q: f_Cp(q, ph0), mp.mpf(4) / 3 + mp.mpf(T["a_m"]) * t)
    d = mp.mpf("1e-12")
    L = iv_Cp(iv.mpf(pr - d), ph)
    U = iv_Cp(iv.mpf(pr + d), ph)
    assert mp.mpf(L.b) < 0 < mp.mpf(U.a)
    a0, r0 = mp.mpf(T["a_m"]), mp.mpf(T["r"])
    assert (
        mp.mpf(4) / 3 + (a0 - r0) * t < pr - d
        and pr + d < mp.mpf(4) / 3 + (a0 + r0) * t
    )  # same root as the archived bridge tile
    hit = [
        x
        for x in tiles
        if x[0] ** 2 < pr - d
        and pr + d < x[1] ** 2
        and x[2] < ph0 - mp.mpf("1e-40")
        and ph0 + mp.mpf("1e-40") < x[3]
    ]
    if not hit:
        break
    pts.append((t, pr, ph0))
    print(
        "common point: t=%s p=%s phi=%s deg"
        % (mp.nstr(t, 8), mp.nstr(pr, 14), mp.nstr(ph0 * 180 / mp.pi, 10))
    )
assert pts
t_star = mp.mpf(arch[-1]["t_hi"])
print("bridge lower end p(t*) = 1.144701^2 =", mp.nstr(mp.mpf("1.144701") ** 2, 14))
print(
    "certified overlap in p: width",
    mp.nstr(tiles[-1][1] ** 2 - mp.mpf("1.144701") ** 2, 8),
)
phend = 2 * mp.asin(mp.sqrt(t_star))
print(
    "certified overlap in phi (deg): from",
    mp.nstr(tiles[-1][3] * 180 / mp.pi, 8),
    "to",
    mp.nstr(phend * 180 / mp.pi, 8),
)
print("ALL CHECKS PASSED")

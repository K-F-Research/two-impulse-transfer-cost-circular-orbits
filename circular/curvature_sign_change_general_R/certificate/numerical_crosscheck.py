# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 5: direct numerical check, without the polynomials F, W and Gamma.
#
# This check is not part of the proof.
#
# For each ratio R, the cost is minimized over p in 60-digit arithmetic and
# V''(phi) is evaluated on 160 angles, refined near both ends. The sign changes
# are counted and located by bisection. The slope of V'' at each of them is
# then computed: a nonzero slope means a simple zero.
#
# Prints R, phi_c in degrees, w = sqrt(p) at phi_c, and the slope of V''.
# Requires: mpmath.
# Usage: python3 numerical_crosscheck.py [R1 R2 ...]

import sys
from mpmath import mp, mpf, pi, sqrt, cos, sin, nstr, log, exp

mp.dps = 60


def S(
    R, p, ph
):  # squared impulses from the radial and transverse velocities, theta=pi-phi
    c = -cos(ph)
    s = sin(ph)
    w = sqrt(p)
    return ((R * (1 - c) - (1 - R * c) * p) / (R * s * w)) ** 2 + (w - 1) ** 2, (
        ((R - c) * p - R * (1 - c)) / (R * s * w)
    ) ** 2 + (w / R - 1 / sqrt(R)) ** 2


def C(R, p, ph):
    a, b = S(R, p, ph)
    return sqrt(a) + sqrt(b)


def pmin(R, ph):
    # localization interval of Theorem 3.12, then golden section in log p, then Newton on C_p
    c = cos(ph)
    lo = R * (1 + c) / (R + c)
    hi = R * (1 + c) / (1 + R * c) if 1 + R * c > 0 else None
    if hi is None or hi > 50 * R:
        hi = 50 * R
    a, b = log(lo), log(hi)
    g = (sqrt(mpf(5)) - 1) / 2
    x1 = b - g * (b - a)
    x2 = a + g * (b - a)
    f1 = C(R, exp(x1), ph)
    f2 = C(R, exp(x2), ph)
    for _ in range(70):
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - g * (b - a)
            f1 = C(R, exp(x1), ph)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + g * (b - a)
            f2 = C(R, exp(x2), ph)
    p = exp((a + b) / 2)
    for _ in range(4):
        h = p * mpf(10) ** -15
        m, z, q = C(R, p - h, ph), C(R, p, ph), C(R, p + h, ph)
        p -= (q - m) / 2 * h / (q - 2 * z + m)
    return p


def V2(R, ph):
    p = pmin(R, ph)
    h = p * mpf(10) ** -13
    k = min(ph, pi - ph) * mpf(10) ** -13
    f = lambda i, j: C(R, p + i * h, ph + j * k)
    z = f(0, 0)
    pp = (f(1, 0) - 2 * z + f(-1, 0)) / h**2
    ff = (f(0, 1) - 2 * z + f(0, -1)) / k**2
    pf = (f(1, 1) - f(1, -1) - f(-1, 1) + f(-1, -1)) / (4 * h * k)
    return ff - pf**2 / pp, p


Rs = sys.argv[1:] or [
    "1.0001",
    "1.001",
    "1.01",
    "1.1557",
    "1.1558",
    "2",
    "4",
    "30",
    "172.12",
    "172.13",
    "1375.1",
    "1375.2",
    "10000",
    "1000000",
]
grid = [pi * mpf(10) ** (-6 + mpf(k) * 6 / 50) / 4 for k in range(50)]
grid = (
    grid
    + [pi / 4 + pi / 2 * k / 60 for k in range(60)]
    + [pi - x for x in reversed(grid)]
)
for Rt in Rs:
    R = mpf(Rt)
    prev = None
    ch = []
    for ph in grid:
        v, _ = V2(R, ph)
        if prev and (v > 0) != (prev[0] > 0):
            ch.append((prev[1], ph, prev[0] > 0))
        prev = (v, ph)
    for a, b, s in ch:
        for _ in range(50):
            m = (a + b) / 2
            if (V2(R, m)[0] > 0) == s:
                a = m
            else:
                b = m
        ph = (a + b) / 2
        d = min(ph, pi - ph) * mpf(10) ** -6
        sl = (V2(R, ph + d)[0] - V2(R, ph - d)[0]) / (2 * d)
        print(
            "R=%s: %d sign change(s) on %d angles; phi_c=%s deg, w=%s, slope of V''=%s"
            % (
                Rt,
                len(ch),
                len(grid),
                nstr(ph * 180 / pi, 11),
                nstr(sqrt(V2(R, ph)[1]), 12),
                nstr(sl, 6),
            ),
            flush=True,
        )

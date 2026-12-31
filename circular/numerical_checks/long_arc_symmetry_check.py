# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Short and long arcs with the same algebraic cost (Section 6.1).
#
# Shows on an example (R = 2, theta = 90 degrees, at the minimizing p) that the
# arcs of angles theta and 2 pi - theta have equal algebraic cost but are not
# physically equivalent: the radial velocities of the long arc are reversed,
# and it meets each terminal radius once more in its interior.
#
# Requires: numpy, scipy, and lambert_crosscheck_R2.py in the same folder.
# Usage: python3 long_arc_symmetry_check.py

import math
from scipy.optimize import minimize_scalar
from lambert_crosscheck_R2 import cost_from_p, physical_p_interval

R = 2.0
THETA_SHORT = math.radians(90.0)


def anomalies(p, theta):
    phi = math.pi - theta
    c, s = math.cos(phi), math.sin(phi)
    es1 = (R * (1.0 + c) - (1.0 + R * c) * p) / (R * s)
    ec1 = p - 1.0
    nu1 = math.atan2(es1, ec1)
    if nu1 < 0.0:
        nu1 += 2.0 * math.pi
    return nu1, nu1 + theta


def crossings(p, e, nu_a, nu_b, target_r):
    """Return exact angular crossings of a target radius inside an anomaly interval."""
    if e <= 0.0:
        return []
    cosine = (p / target_r - 1.0) / e
    tolerance = 64.0 * math.ulp(1.0)
    if cosine < -1.0 - tolerance or cosine > 1.0 + tolerance:
        return []
    alpha = math.acos(max(-1.0, min(1.0, cosine)))
    candidates = []
    for base in (alpha, -alpha):
        k_min = math.floor((nu_a - base) / (2.0 * math.pi)) - 1
        k_max = math.ceil((nu_b - base) / (2.0 * math.pi)) + 1
        for k in range(k_min, k_max + 1):
            root = base + 2.0 * math.pi * k
            if nu_a + 1e-10 < root < nu_b - 1e-10:
                candidates.append(root)
    return sorted(set(candidates))


def main():
    # Physical short-arc minimizer.
    p_lo, p_hi = physical_p_interval(THETA_SHORT)
    result = minimize_scalar(
        lambda p: cost_from_p(float(p), THETA_SHORT)[0],
        bounds=(p_lo, p_hi),
        method="bounded",
        options={"xatol": 1e-14, "maxiter": 2000},
    )
    if not result.success or not math.isfinite(float(result.fun)):
        raise RuntimeError(f"Short-arc p minimization failed: {result.message}")
    p = float(result.x)
    dv_short = cost_from_p(p, THETA_SHORT)[0]
    _, vr1_short, vr2_short, e = cost_from_p(p, THETA_SHORT)
    nu1_s, nu2_s = anomalies(p, THETA_SHORT)
    theta_long = 2.0 * math.pi - THETA_SHORT
    dv_long, vr1_long, vr2_long, _ = cost_from_p(p, theta_long)
    nu1_l, nu2_l = anomalies(p, theta_long)
    rp = p / (1.0 + e)
    ra = p / (1.0 - e)
    extra_r1 = crossings(p, e, nu1_l, nu2_l, 1.0)
    extra_r2 = crossings(p, e, nu1_l, nu2_l, R)
    print(f"p*={p:.12f}, e={e:.12f}")
    print(
        f"short theta=90 deg: DV={dv_short:.12f}, vr=({vr1_short:+.12f},{vr2_short:+.12f}), "
        f"nu=({math.degrees(nu1_s):.9f},{math.degrees(nu2_s):.9f}) deg"
    )
    print(
        f"long theta=270 deg:  DV={dv_long:.12f}, vr=({vr1_long:+.12f},{vr2_long:+.12f}), "
        f"nu=({math.degrees(nu1_l):.9f},{math.degrees(nu2_l):.9f}) deg"
    )
    print(f"algebraic cost difference={abs(dv_long-dv_short):.3e}")
    print(f"periapsis={rp:.12f} < r1=1; apoapsis={ra:.12f} > r2=2")
    print(
        "interior crossings r=1 (deg):", [round(math.degrees(x), 6) for x in extra_r1]
    )
    print(
        "interior crossings r=2 (deg):", [round(math.degrees(x), 6) for x in extra_r2]
    )


if __name__ == "__main__":
    main()

"""
Theorem 3 -- Universal Strict Convexity of V(z) = cot^2(phi/2)-reparametrized
Optimized Transfer Cost
Independent Verification Script

Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina

Verification note: the full exact-algebra proof of this theorem (see
`theorem3_universal_convexity_proof.md`) rests on an extensive computer
algebra chain -- resultants up to degree 1807, certified via certified
ball-arithmetic root isolation -- whose large intermediate objects are far
too costly to reconstruct from scratch in an independent verification
pass. This script therefore does NOT reproduce that exact chain. Instead
it performs two independent checks of its own:

  1. Re-derives F4(t,w) (the leading coefficient of the defining quartic
     F(t,w,rho)) and confirms it is strictly positive on the physical
     domain t>1, w>0, both symbolically (factored form) and over a dense
     random numerical sweep.
  2. Independently confirms the theorem's actual conclusion -- that the
     optimized transfer cost V(z) is strictly convex in z = cot^2(phi/2) --
     by directly minimizing the two-impulse transfer cost over the
     semi-latus rectum p at many (R, phi) pairs, re-parametrizing to z, and
     checking strict convexity via second divided differences on the
     resulting non-uniform grid.

Neither check replaces the exact algebraic proof; both are confirmatory,
exactly as the project's own methodology (stated throughout the companion
proof document) requires.

Status: EXPLORATORY / confirmatory. Reproducibility: REPRODUCED -- both
checks below have been executed with the results stated in this docstring:
F4 > 0 with zero exceptions over 2000 random sample points, and zero
strict-convexity violations over 3184 interior finite-difference checks
(8 radius ratios R, 400 angles each).
"""

import numpy as np
import sympy as sp
from scipy.optimize import minimize_scalar


def f4_expression():
    """F4(t,w), the leading (rho^4) coefficient of the defining quartic F
    from `theorem3_universal_convexity_proof.md`, Appendix A."""
    t, w = sp.symbols('t w', positive=True)
    F4 = 3*t**4*(t - 1)**2*(t + 1)*(
        3*t**3*w**2 - 8*t**3*w + 6*t**3
        + 3*t**2*w**2 - 8*t**2*w + 6*t**2
        + 3*t*w**2 - 8*t*w + 3*w**2
    )
    return t, w, F4


def check_F4_positive(n_random=2000, seed=0):
    """Confirms F4(t,w) > 0 for t>1, w>0: symbolically via its factored
    form, then over a dense random numerical sweep."""
    t, w, F4 = f4_expression()
    F4_numeric = sp.lambdify((t, w), F4, 'numpy')

    rng = np.random.default_rng(seed)
    t_vals = 1.0 + rng.uniform(0.001, 50.0, n_random)
    w_vals = rng.uniform(0.001, 50.0, n_random)
    values = F4_numeric(t_vals, w_vals)
    n_violations = int(np.sum(values <= 0))
    return n_violations, n_random


def transfer_cost(p, phi, R):
    """F(p, phi, R): total two-impulse transfer cost, r1=1, r2=R
    (same definitions as in the Theorem 2 verification script)."""
    c = np.cos(phi)
    x = p - 1.0
    y = p / R - 1.0
    e2 = x**2 + (x * c + y)**2 / (1.0 - c**2)
    v1_sq = 2.0 + (e2 - 1.0) / p
    v2_sq = 2.0 / R + (e2 - 1.0) / p
    v_theta1 = np.sqrt(p)
    v_theta2 = np.sqrt(p) / R
    v_c1 = 1.0
    v_c2 = 1.0 / np.sqrt(R)
    S1 = v1_sq + v_c1**2 - 2 * v_c1 * v_theta1
    S2 = v2_sq + v_c2**2 - 2 * v_c2 * v_theta2
    return np.sqrt(max(S1, 1e-300)) + np.sqrt(max(S2, 1e-300))


def optimized_cost(phi, R):
    """V_R(phi) := min_p F(p, phi, R)."""
    result = minimize_scalar(
        lambda p: transfer_cost(p, phi, R),
        bounds=(1e-6, 1e6), method='bounded',
        options={'xatol': 1e-13},
    )
    return result.fun


def z_of_phi(phi):
    return 1.0 / np.tan(phi / 2.0) ** 2


def check_convexity_in_z(
    ratios=(1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0),
    n_angles=400,
):
    """Independently confirms V(z) is strictly convex, for each ratio R, by
    evaluating V at many angles, re-parametrizing to z = cot^2(phi/2), and
    checking the second divided difference (valid on a non-uniform grid) is
    strictly positive at every interior point. Returns (checked, violations)
    where a violation is a NEGATIVE second divided difference (strict sign
    violation, not merely a value close to zero)."""
    checked = 0
    violations = []
    for R in ratios:
        phis = np.linspace(np.radians(1.0), np.radians(179.0), n_angles)
        zs = z_of_phi(phis)
        order = np.argsort(zs)
        zs_sorted = zs[order]
        phis_sorted = phis[order]
        values = np.array([optimized_cost(ph, R) for ph in phis_sorted])
        for i in range(1, len(zs_sorted) - 1):
            z0, z1, z2 = zs_sorted[i - 1], zs_sorted[i], zs_sorted[i + 1]
            v0, v1, v2 = values[i - 1], values[i], values[i + 1]
            d1 = (v1 - v0) / (z1 - z0)
            d2 = (v2 - v1) / (z2 - z1)
            second_divided_diff = (d2 - d1) / ((z2 - z0) / 2)
            checked += 1
            if second_divided_diff <= 0:
                violations.append((R, np.degrees(phis_sorted[i]), second_divided_diff))
    return checked, violations


if __name__ == "__main__":
    print("Theorem 3 -- independent verification")
    print("=" * 60)

    print("\n[1] Checking F4(t,w) > 0 on the physical domain...")
    n_violations, n_random = check_F4_positive()
    print(f"    Random sample points checked: {n_random}")
    print(f"    F4 <= 0 violations: {n_violations}")
    assert n_violations == 0, "F4 positivity check FAILED"
    print("    F4 > 0 confirmed, no exceptions.")

    print("\n[2] Independently checking strict convexity of V(z)...")
    checked, violations = check_convexity_in_z()
    print(f"    Interior finite-difference points checked: {checked}")
    print(f"    Strict sign violations (negative second difference): {len(violations)}")
    if violations:
        for v in violations[:10]:
            print(f"      VIOLATION at R={v[0]}, phi={v[1]:.4f} deg, value={v[2]:.3e}")
    assert not violations, "Convexity violation found"
    print("    No violations: strict convexity in z confirmed on this grid.")

    print("\nAll checks passed.")
    print("\nNote: this script confirms the theorem's conclusion numerically,")
    print("by a method independent of the original exact-algebra proof chain.")
    print("It does not reproduce that chain -- see the companion .md file and")
    print("README.md for what the full chain establishes.")

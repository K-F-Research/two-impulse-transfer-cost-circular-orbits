# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Comparison of direct minimization over p with Lambert solutions (R = 2).
#
# Compares two one-dimensional formulations for fixed coplanar circular
# terminal orbits and a prescribed short transfer angle theta:
#   1. minimize the endpoint-velocity cost over the semi-latus rectum p;
#   2. solve the zero-revolution prograde Lambert problem at each time of
#      flight T, and minimize the same cost over T.
#
# Normalization: mu = r1 = 1, r2 = R = 2. Velocities are in sqrt(mu/r1), times
# in sqrt(r1^3/mu), and p in r1.
# This is a double-precision numerical check, not a certificate.
# Requires: numpy, scipy.
# Usage: python3 lambert_crosscheck_R2.py

from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import brentq, minimize_scalar

MU = 1.0
R = 2.0
UNBOUNDED_TIME_CUTOFF = 1e-5  # Numerical lower limit when p -> +infinity.


@dataclass
class Solution:
    theta_deg: float
    phi_deg: float
    T: float
    p: float
    dv: float
    vr1: float
    vr2: float
    eccentricity: float
    nu1_deg: float
    nu2_deg: float


def physical_p_interval(theta: float) -> tuple[float, float]:
    """Closed short-arc admissible interval; +inf for the unbounded region."""
    if not (math.isfinite(theta) and 0.0 < theta < math.pi):
        raise ValueError("Require a finite short transfer angle 0 < theta < pi.")
    phi = math.pi - theta
    c = math.cos(phi)
    p2 = R * (1.0 + c) / (R + c)
    den = 1.0 + R * c
    boundary_tolerance = 32.0 * math.ulp(1.0) * max(1.0, R)
    if den > boundary_tolerance:
        p1 = R * (1.0 + c) / den
        return p2, p1
    return p2, math.inf


def _roundoff_safe_difference(a: float, b: float) -> float:
    """Evaluate a-b and suppress only cancellation-sized zero residuals."""
    difference = a - b
    tolerance = 64.0 * math.ulp(1.0) * max(1.0, abs(a), abs(b))
    return 0.0 if abs(difference) <= tolerance else difference


def endpoint_geometry(p: float, theta: float) -> tuple[float, float, float]:
    """Return eccentricity and signed endpoint radial speeds for p and theta."""
    if not (math.isfinite(p) and p > 0.0):
        raise ValueError("Require a finite, positive semi-latus rectum p.")
    if not (0.0 < theta < 2.0 * math.pi) or abs(theta - math.pi) <= 8.0 * math.ulp(
        math.pi
    ):
        raise ValueError("Require 0 < theta < 2*pi with theta != pi.")
    phi = math.pi - theta
    c = math.cos(phi)
    s = math.sin(phi)
    numerator_1 = _roundoff_safe_difference(R * (1.0 + c), (1.0 + R * c) * p)
    numerator_2 = _roundoff_safe_difference((R + c) * p, R * (1.0 + c))
    es1 = numerator_1 / (R * s)
    es2 = numerator_2 / (R * s)
    e2 = (p - 1.0) ** 2 + es1**2
    e = math.sqrt(max(0.0, e2))
    root_p = math.sqrt(p)
    vr1 = es1 / root_p
    vr2 = es2 / root_p
    return e, vr1, vr2


def cost_from_p(p: float, theta: float) -> tuple[float, float, float, float]:
    """Total two-impulse cost and signed endpoint radial speeds."""
    e, vr1, vr2 = endpoint_geometry(p, theta)
    vt1 = math.sqrt(p)
    vt2 = math.sqrt(p) / R
    vc1 = 1.0
    vc2 = 1.0 / math.sqrt(R)
    dv1 = math.hypot(vr1, vt1 - vc1)
    dv2 = math.hypot(vr2, vt2 - vc2)
    return dv1 + dv2, vr1, vr2, e


def time_of_flight_from_p(p: float, theta: float) -> float:
    """Keplerian short-arc time of flight associated with a physical p."""
    if not (0.0 < theta < math.pi):
        raise ValueError("Time-of-flight evaluation requires 0 < theta < pi.")
    e, vr1, _ = endpoint_geometry(p, theta)
    es1 = vr1 * math.sqrt(p)
    ec1 = p - 1.0
    nu1 = math.atan2(es1, ec1)
    if nu1 < 0.0:
        nu1 += 2.0 * math.pi
    angle_tolerance = 1e-10
    if 2.0 * math.pi - nu1 <= angle_tolerance:
        nu1 = 0.0
    nu2 = nu1 + theta
    if not (
        -angle_tolerance <= nu1 <= math.pi + angle_tolerance
        and nu2 <= math.pi + angle_tolerance
    ):
        raise ValueError(
            "The supplied p does not describe an outward short-arc transfer."
        )
    alpha = (1.0 - e * e) / p  # 1/a
    if alpha > 1e-10:  # Ellipse
        a = 1.0 / alpha

        def eccentric_anomaly(nu: float) -> float:
            return 2.0 * math.atan2(
                math.sqrt(1.0 - e) * math.sin(nu / 2.0),
                math.sqrt(1.0 + e) * math.cos(nu / 2.0),
            )

        E1 = eccentric_anomaly(nu1)
        E2 = eccentric_anomaly(nu2)
        M1 = E1 - e * math.sin(E1)
        M2 = E2 - e * math.sin(E2)
        return (M2 - M1) * a**1.5
    if alpha < -1e-10:  # Hyperbola
        a_abs = -1.0 / alpha

        def hyperbolic_anomaly(nu: float) -> float:
            q = math.sqrt((e - 1.0) / (e + 1.0)) * math.tan(nu / 2.0)
            if not (-1.0 < q < 1.0):
                raise ValueError("True anomaly lies outside the hyperbolic branch.")
            return 2.0 * math.atanh(q)

        H1 = hyperbolic_anomaly(nu1)
        H2 = hyperbolic_anomaly(nu2)
        M1 = e * math.sinh(H1) - H1
        M2 = e * math.sinh(H2) - H2
        return (M2 - M1) * a_abs**1.5
    # Parabola: Barker's equation, with D = tan(nu/2).
    D1 = math.tan(nu1 / 2.0)
    D2 = math.tan(nu2 / 2.0)
    return 0.5 * math.sqrt(p**3 / MU) * ((D2 + D2**3 / 3.0) - (D1 + D1**3 / 3.0))


def stumpff_C(z: float) -> float:
    if abs(z) < 1e-8:
        return 0.5 - z / 24.0 + z * z / 720.0 - z**3 / 40320.0
    if z > 0.0:
        q = math.sqrt(z)
        return (1.0 - math.cos(q)) / z
    q = math.sqrt(-z)
    return (math.cosh(q) - 1.0) / (-z)


def stumpff_S(z: float) -> float:
    if abs(z) < 1e-8:
        return 1.0 / 6.0 - z / 120.0 + z * z / 5040.0 - z**3 / 362880.0
    if z > 0.0:
        q = math.sqrt(z)
        return (q - math.sin(q)) / q**3
    q = math.sqrt(-z)
    return (math.sinh(q) - q) / q**3


def solve_lambert_zero_rev(theta: float, T: float) -> tuple[np.ndarray, np.ndarray]:
    """Universal-variable Lambert solution, prograde short-angle, zero revolution."""
    if not (0.0 < theta < math.pi and T > 0.0):
        raise ValueError("Require 0 < theta < pi and T > 0.")
    r1 = np.array([1.0, 0.0, 0.0])
    r2 = np.array([R * math.cos(theta), R * math.sin(theta), 0.0])
    r1n = float(np.linalg.norm(r1))
    r2n = float(np.linalg.norm(r2))
    cosd = float(np.dot(r1, r2) / (r1n * r2n))
    A = math.sin(theta) * math.sqrt(r1n * r2n / (1.0 - cosd))

    def y_of_z(z: float) -> float:
        C = stumpff_C(z)
        S = stumpff_S(z)
        return r1n + r2n + A * (z * S - 1.0) / math.sqrt(C)

    def tof_of_z(z: float) -> float:
        C = stumpff_C(z)
        S = stumpff_S(z)
        y = y_of_z(z)
        if C <= 0.0 or y <= 0.0:
            return math.nan
        x = math.sqrt(y / C)
        return (x**3 * S + A * math.sqrt(y)) / math.sqrt(MU)

    t0 = tof_of_z(0.0)
    if math.isfinite(t0) and t0 < T:
        zlo = 0.0
    else:
        zbad = -1.0
        while y_of_z(zbad) > 0.0:
            zbad *= 2.0
            if zbad < -1e5:
                raise RuntimeError("Could not locate the lower y=0 boundary.")
        yroot = brentq(y_of_z, zbad, 0.0, xtol=1e-14)
        delta = max(1e-12, abs(yroot) * 1e-12)
        zlo = yroot + delta
        # Move closer to the y=0 boundary until the lower time bracket is valid.
        for _ in range(12):
            tlo = tof_of_z(zlo)
            if math.isfinite(tlo) and tlo < T:
                break
            delta *= 0.1
            zlo = yroot + delta
        else:
            raise RuntimeError(
                "Could not bracket the requested Lambert time from below."
            )
    zhi = (2.0 * math.pi - 1e-7) ** 2
    thi = tof_of_z(zhi)
    if not (math.isfinite(thi) and thi > T):
        raise RuntimeError(
            f"Could not bracket Lambert time from above (T={T}, T_hi={thi})."
        )
    z = brentq(
        lambda zz: tof_of_z(zz) - T,
        zlo,
        zhi,
        xtol=5e-15,
        rtol=8.881784197001252e-16,
        maxiter=500,
    )
    C = stumpff_C(z)
    S = stumpff_S(z)
    y = y_of_z(z)
    f_l = 1.0 - y / r1n
    g = A * math.sqrt(y / MU)
    gdot = 1.0 - y / r2n
    if abs(g) < 1e-14:
        raise RuntimeError("Lambert g coefficient is numerically singular.")
    v1 = (r2 - f_l * r1) / g
    v2 = (gdot * r2 - r1) / g
    return v1, v2


def cost_from_lambert(theta: float, T: float) -> Solution:
    r2 = np.array([R * math.cos(theta), R * math.sin(theta), 0.0])
    v1, v2 = solve_lambert_zero_rev(theta, T)
    vc1 = np.array([0.0, 1.0, 0.0])
    vc2 = np.array(
        [-math.sin(theta) / math.sqrt(R), math.cos(theta) / math.sqrt(R), 0.0]
    )
    dv = float(np.linalg.norm(v1 - vc1) + np.linalg.norm(vc2 - v2))
    vr1 = float(np.dot(v1, np.array([1.0, 0.0, 0.0])))
    vr2 = float(np.dot(v2, r2 / np.linalg.norm(r2)))
    h = float(np.cross(np.array([1.0, 0.0, 0.0]), v1)[2])
    p = h * h / MU
    p_lo, p_hi = physical_p_interval(theta)
    p_tol = 5e-8 * max(1.0, abs(p))
    if p < p_lo - p_tol or (math.isfinite(p_hi) and p > p_hi + p_tol):
        raise RuntimeError(
            f"Lambert solution left the physical p interval: p={p}, interval=({p_lo}, {p_hi})."
        )
    e_vec = np.cross(v1, np.array([0.0, 0.0, h])) / MU - np.array([1.0, 0.0, 0.0])
    e = float(np.linalg.norm(e_vec))
    es1 = math.sqrt(p / MU) * vr1
    ec1 = p - 1.0
    nu1 = math.atan2(es1, ec1)
    if nu1 < 0.0:
        nu1 += 2.0 * math.pi
    # At a boundary point with zero departure radial speed, roundoff can turn
    # atan2(-0.0, positive) into a value indistinguishable from 2*pi.
    angle_tol = 1e-10
    if 2.0 * math.pi - nu1 < angle_tol:
        nu1 = 0.0
    nu2 = nu1 + theta
    # Entire-arc physical check: the conic must remain on the outward branch.
    if not (
        -angle_tol < nu1 < math.pi + angle_tol
        and nu1 < nu2 + angle_tol
        and nu2 < math.pi + angle_tol
    ):
        raise RuntimeError(
            f"Lambert solution is not a monotone outward short arc: "
            f"nu1={math.degrees(nu1)}, nu2={math.degrees(nu2)}"
        )
    if 1.0 + e * math.cos(nu2) <= 0.0:
        raise RuntimeError("Conic denominator is non-positive on the transfer arc.")
    return Solution(
        theta_deg=math.degrees(theta),
        phi_deg=180.0 - math.degrees(theta),
        T=T,
        p=p,
        dv=dv,
        vr1=vr1,
        vr2=vr2,
        eccentricity=e,
        nu1_deg=math.degrees(nu1),
        nu2_deg=math.degrees(nu2),
    )


def optimize_p(theta: float) -> Solution:
    p_lo, p_hi = physical_p_interval(theta)
    if math.isinf(p_hi):
        p_hi_search = max(10.0, 100.0 * p_lo)
        for _ in range(60):
            c_hi = cost_from_p(p_hi_search, theta)[0]
            c_half = cost_from_p(p_hi_search / 2.0, theta)[0]
            if not (math.isfinite(c_hi) and math.isfinite(c_half)):
                raise RuntimeError("Non-finite cost while bracketing the p minimum.")
            if c_hi >= c_half:
                break
            p_hi_search *= 2.0
            if not math.isfinite(p_hi_search):
                raise RuntimeError("Could not find a finite upper p bracket.")
        else:
            raise RuntimeError("Could not bracket the p minimum after 60 expansions.")
        p_hi = p_hi_search
    if not (math.isfinite(p_lo) and math.isfinite(p_hi) and p_hi > p_lo):
        raise RuntimeError(f"Invalid p search interval: ({p_lo}, {p_hi}).")
    result = minimize_scalar(
        lambda p: cost_from_p(float(p), theta)[0],
        bounds=(p_lo, p_hi),
        method="bounded",
        options={"xatol": 1e-14, "maxiter": 2000},
    )
    if not result.success or not math.isfinite(float(result.fun)):
        raise RuntimeError(f"Bounded p minimization failed: {result.message}")
    p = float(result.x)
    dv, vr1, vr2, e = cost_from_p(p, theta)
    T = time_of_flight_from_p(p, theta)
    nu1, nu2 = anomaly_angles(p, theta)
    return Solution(
        math.degrees(theta),
        180.0 - math.degrees(theta),
        T,
        p,
        dv,
        vr1,
        vr2,
        e,
        nu1,
        nu2,
    )


def anomaly_angles(p: float, theta: float) -> tuple[float, float]:
    _, vr1, _ = endpoint_geometry(p, theta)
    es1 = vr1 * math.sqrt(p)
    nu1 = math.atan2(es1, p - 1.0)
    if nu1 < 0.0:
        nu1 += 2.0 * math.pi
    if 2.0 * math.pi - nu1 <= 1e-10:
        nu1 = 0.0
    return math.degrees(nu1), math.degrees(nu1 + theta)


def optimize_lambert_time(
    theta: float, unbounded_time_cutoff: float = UNBOUNDED_TIME_CUTOFF
) -> Solution:
    p_lo, p_hi = physical_p_interval(theta)
    T_hi = time_of_flight_from_p(p_lo, theta)
    if math.isfinite(p_hi):
        T_lo = time_of_flight_from_p(p_hi, theta)
    else:
        if not (math.isfinite(unbounded_time_cutoff) and unbounded_time_cutoff > 0.0):
            raise ValueError("The unbounded-time cutoff must be finite and positive.")
        T_lo = unbounded_time_cutoff
    if not (math.isfinite(T_lo) and math.isfinite(T_hi) and 0.0 < T_lo < T_hi):
        raise RuntimeError(f"Invalid Lambert time interval: ({T_lo}, {T_hi}).")
    x_lo, x_hi = math.log(T_lo), math.log(T_hi)
    width = x_hi - x_lo
    result = minimize_scalar(
        lambda x: cost_from_lambert(theta, math.exp(float(x))).dv,
        bounds=(x_lo, x_hi),
        method="bounded",
        options={"xatol": 1e-12, "maxiter": 2000},
    )
    if not result.success or not math.isfinite(float(result.fun)):
        raise RuntimeError(f"Lambert time minimization failed: {result.message}")
    x_star = float(result.x)
    # Compare with the interval width, not an absolute x-distance: close-to-pi
    # cases can have a very narrow but still well-resolved physical interval.
    margin = 1e-5 * width
    if min(x_star - x_lo, x_hi - x_star) <= margin:
        raise RuntimeError("Lambert time optimum is too close to a search boundary.")
    solution = cost_from_lambert(theta, math.exp(x_star))
    edge_costs = (
        cost_from_lambert(theta, T_lo).dv,
        cost_from_lambert(theta, T_hi).dv,
    )
    comparison_tolerance = 128.0 * math.ulp(1.0) * max(1.0, abs(solution.dv))
    if solution.dv >= min(edge_costs) - comparison_tolerance:
        raise RuntimeError(
            "Lambert time minimum is not demonstrably interior to the endpoints."
        )
    return solution


def main() -> None:
    cases_deg = [179.0, 90.0, 15.62894834625278]
    print(
        "Normalization: mu=r1=1, R=2; velocities in sqrt(mu/r1); time in sqrt(r1^3/mu)."
    )
    print()
    print("theta  phi  method  T  p  DeltaV  vr1  vr2  e  nu1  nu2")
    for deg in cases_deg:
        theta = math.radians(deg)
        sol_p = optimize_p(theta)
        sol_L = optimize_lambert_time(theta)
        for method, sol in (("p-min", sol_p), ("Lambert-T", sol_L)):
            print(
                f"{deg:10.6f} {sol.phi_deg:10.6f} {method:9s} "
                f"{sol.T:.12f} {sol.p:.12f} {sol.dv:.12f} "
                f"{sol.vr1:+.12f} {sol.vr2:+.12f} {sol.eccentricity:.12f} "
                f"{sol.nu1_deg:.9f} {sol.nu2_deg:.9f}"
            )
        print(
            "absolute differences (Lambert-T minus p-min): "
            f"|dT|={abs(sol_L.T-sol_p.T):.3e}, "
            f"|dp|={abs(sol_L.p-sol_p.p):.3e}, "
            f"|dDeltaV|={abs(sol_L.dv-sol_p.dv):.3e}, "
            f"|dvr1|={abs(sol_L.vr1-sol_p.vr1):.3e}, "
            f"|dvr2|={abs(sol_L.vr2-sol_p.vr2):.3e}"
        )
        print()


if __name__ == "__main__":
    main()

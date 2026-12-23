"""Solve the elliptic Kepler equation; angles are radians, lengths metres."""
from dataclasses import dataclass
import numpy as np
from .constants import MAX_E, TAU


@dataclass(frozen=True)
class KeplerResult:
    eccentric_anomaly: float
    iterations: int
    bisections: int


def solve_kepler(mean_anomaly: float, e: float, tol: float = 1e-12,
                 max_iter: int = 100) -> KeplerResult:
    """Return unwrapped E, iteration count and number of bisection steps.

    tol bounds angular error via the bracket or Newton residual/derivative bound.
    Newton proposals outside the bracket are replaced by its midpoint.
    """
    if not np.isfinite(mean_anomaly) or not 0 <= e <= MAX_E:
        raise ValueError("M must be finite and 0 <= e <= 0.99")
    if not np.isfinite(tol) or tol <= 0 or max_iter < 1:
        raise ValueError("positive tolerance and iteration limit required")
    if e == 0:
        return KeplerResult(float(mean_anomaly), 0, 0)
    # Symmetric wrapping keeps small anomalies near zero, not near 2*pi.
    m = float(np.fmod(mean_anomaly, TAU))
    if m > np.pi:
        m -= TAU
    elif m < -np.pi:
        m += TAU
    offset = mean_anomaly - m
    lo, hi = m - e, m + e  # E-M = e*sin(E)
    E = m
    bisections = 0
    for iteration in range(1, max_iter + 1):
        f = E - e * np.sin(E) - m
        if abs(f) <= tol * (1 - e) or (hi - lo) / 2 <= tol:
            value = E if abs(f) <= tol * (1 - e) else (lo + hi) / 2
            return KeplerResult(float(value + offset), iteration, bisections)
        if f > 0:
            hi = E
        else:
            lo = E
        candidate = E - f / (1 - e * np.cos(E))
        if not lo < candidate < hi:
            candidate = (lo + hi) / 2
            bisections += 1
        E = candidate
    raise RuntimeError("Kepler solver did not converge")


def true_anomaly(E: float, e: float) -> float:
    """Return true anomaly in [-pi, pi] using quadrant-aware atan2."""
    if not 0 <= e <= MAX_E or not np.isfinite(E):
        raise ValueError("invalid eccentricity or anomaly")
    return float(np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e))


def position(a: float, e: float, E: float, omega: float = 0.0) -> np.ndarray:
    """Convert E to planar Cartesian position in metres, rotated by omega."""
    if not np.isfinite(a) or a <= 0 or not np.isfinite(omega):
        raise ValueError("positive finite a and finite omega required")
    nu = true_anomaly(E, e)
    radius = a * (1 - e * np.cos(E))
    return radius * np.array([np.cos(nu + omega), np.sin(nu + omega)])

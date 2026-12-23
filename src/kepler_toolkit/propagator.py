"""Numerical propagation of relative two-body motion in SI units."""
import numpy as np
from scipy.integrate import solve_ivp
from .constants import TAU, MAX_E


def period(a: float, mu: float) -> float:
    """Return the Keplerian period in seconds."""
    if not np.isfinite([a, mu]).all() or min(a, mu) <= 0:
        raise ValueError("a and mu must be positive and finite")
    return float(TAU * np.sqrt(a**3 / mu))


def periapsis_state(a: float, e: float, mu: float) -> np.ndarray:
    """Return [x, y, vx, vy] at periapsis, counterclockwise."""
    period(a, mu)
    if not 0 <= e <= MAX_E:
        raise ValueError("invalid eccentricity")
    return np.array([a * (1 - e), 0, 0, np.sqrt(mu * (1 + e) / (a * (1 - e)))])


def rhs(t: float, state: np.ndarray, mu: float) -> np.ndarray:
    """Return velocity and central inverse-square acceleration."""
    r = state[:2]
    distance = np.linalg.norm(r)
    if distance == 0:
        raise ValueError("collision: singular acceleration")
    return np.concatenate((state[2:], -mu * r / distance**3))


def rk4_step(t: float, state: np.ndarray, dt: float, mu: float) -> np.ndarray:
    """Advance one step with classical fourth-order Runge-Kutta."""
    k1 = rhs(t, state, mu)
    k2 = rhs(t + dt / 2, state + dt * k1 / 2, mu)
    k3 = rhs(t + dt / 2, state + dt * k2 / 2, mu)
    k4 = rhs(t + dt, state + dt * k3, mu)
    return state + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6


def propagate(initial: np.ndarray, duration: float, steps: int, mu: float,
              method: str = "rk4") -> tuple[np.ndarray, np.ndarray]:
    """Return common time grid and states (N+1, 4) for RK4 or DOP853.

    DOP853 uses adaptive internal steps; max_step is the requested grid spacing.
    """
    initial = np.asarray(initial, dtype=float)
    if initial.shape != (4,) or not np.isfinite(initial).all():
        raise ValueError("initial state must have four finite components")
    if not np.isfinite([duration, mu]).all() or min(duration, mu) <= 0 or steps < 1:
        raise ValueError("positive duration, mu and steps required")
    times = np.linspace(0, duration, steps + 1)
    dt = duration / steps
    if method == "rk4":
        states = np.empty((steps + 1, 4))
        states[0] = initial
        for i in range(steps):
            states[i + 1] = rk4_step(times[i], states[i], dt, mu)
        return times, states
    if method == "dop853":
        # Separate absolute tolerances for position (m) and velocity (m/s).
        sol = solve_ivp(rhs, (0, duration), initial, args=(mu,), method="DOP853",
                        t_eval=times, max_step=dt, rtol=1e-12,
                        atol=np.array([1e-3, 1e-3, 1e-9, 1e-9]))
        if not sol.success:
            raise RuntimeError(sol.message)
        return times, sol.y.T
    raise ValueError("method must be rk4 or dop853")


def invariants(states: np.ndarray, mu: float) -> tuple[np.ndarray, np.ndarray]:
    """Return specific energy (J/kg) and signed specific angular momentum."""
    r, v = states[:, :2], states[:, 2:]
    energy = np.sum(v**2, axis=1) / 2 - mu / np.linalg.norm(r, axis=1)
    momentum = r[:, 0] * v[:, 1] - r[:, 1] * v[:, 0]
    return energy, momentum


def max_relative_drift(values: np.ndarray) -> float:
    """Return maximum absolute fractional departure from the initial value."""
    if values[0] == 0:
        raise ValueError("relative drift undefined for zero initial value")
    return float(np.max(np.abs(values - values[0])) / abs(values[0]))

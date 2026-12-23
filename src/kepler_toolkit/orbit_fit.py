"""Fit planar synthetic astrometry with a known central gravitational parameter."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares
from .constants import AU, DAY, MAX_E, MU_SUN
from .kepler_solver import solve_kepler, position
from .propagator import period

# Scale parameters only for optimizer conditioning; public values remain SI.
SCALE = np.array([AU, 1.0, 1.0, DAY])
SEED = 2027
TRUE = np.array([1.2 * AU, 0.35, 0.6, 12 * DAY])
GUESS = np.array([1.1 * AU, 0.25, 0.4, 5 * DAY])


@dataclass
class FitResult:
    parameters: np.ndarray
    covariance: np.ndarray
    residuals: np.ndarray

    @property
    def uncertainty(self) -> np.ndarray:
        """One-standard-deviation local covariance estimates in SI."""
        return np.sqrt(np.diag(self.covariance))


def positions(times: np.ndarray, parameters: np.ndarray,
              mu: float = MU_SUN) -> np.ndarray:
    """Predict face-on positions for [a (m), e, omega (rad), T0 (s)]."""
    a, e, omega, t0 = parameters
    mean = 2 * np.pi * (np.asarray(times) - t0) / period(a, mu)
    return np.array([position(a, e, solve_kepler(float(m), e).eccentric_anomaly, omega)
                     for m in mean])


def synthetic(noise: float, seed: int = SEED) -> tuple[np.ndarray, np.ndarray]:
    """Return 60 observations spanning 1.3 periods with Gaussian noise (m)."""
    if noise < 0 or not np.isfinite(noise):
        raise ValueError("noise must be finite and nonnegative")
    times = np.linspace(0, 1.3 * period(TRUE[0], MU_SUN), 60)
    rng = np.random.default_rng(seed)
    return times, positions(times, TRUE) + rng.normal(0, noise, (len(times), 2))


def fit_orbit(times: np.ndarray, observed: np.ndarray, noise: float,
              guess: np.ndarray = GUESS, mu: float = MU_SUN) -> FitResult:
    """Fit with known Gaussian coordinate sigma; return local covariance.

    T0 and omega are periodic; use a nearby initial guess to select a branch.
    A rank-deficient Jacobian is rejected rather than hiding degeneracy.
    """
    times, observed = np.asarray(times), np.asarray(observed)
    if (noise <= 0 or not np.isfinite(noise) or times.ndim != 1
            or observed.shape != (len(times), 2) or len(times) < 3
            or not np.isfinite(times).all() or not np.isfinite(observed).all()):
        raise ValueError("finite paired observations and positive noise required")

    def residual(scaled: np.ndarray) -> np.ndarray:
        return ((positions(times, scaled * SCALE, mu) - observed) / noise).ravel()

    lower = [0.01, 0, -np.inf, -np.inf]
    upper = [np.inf, MAX_E, np.inf, np.inf]
    result = least_squares(residual, np.asarray(guess) / SCALE,
                           bounds=(lower, upper), x_scale="jac")
    if not result.success:
        raise RuntimeError(result.message)
    _, singular, vt = np.linalg.svd(result.jac, full_matrices=False)
    if singular[-1] <= singular[0] * 1e-10:
        raise ValueError("parameters are not locally identifiable")
    scaled_cov = (vt.T / singular**2) @ vt
    covariance = SCALE[:, None] * scaled_cov * SCALE[None, :]
    params = result.x * SCALE
    return FitResult(params, covariance, positions(times, params, mu) - observed)


def bootstrap(times: np.ndarray, fit: FitResult, noise: float,
              draws: int = 100, seed: int = SEED + 1,
              mu: float = MU_SUN) -> np.ndarray:
    """Parametric bootstrap: simulate new data from fit and refit each draw."""
    if draws < 2:
        raise ValueError("at least two draws required")
    rng = np.random.default_rng(seed)
    predicted = positions(times, fit.parameters, mu)
    samples = []
    for _ in range(draws):
        obs = predicted + rng.normal(0, noise, predicted.shape)
        samples.append(fit_orbit(times, obs, noise, fit.parameters, mu).parameters)
    samples = np.asarray(samples)
    # Express periodic solutions on the local branch of the original fit.
    for col, cycle in [(2, 2 * np.pi), (3, period(fit.parameters[0], mu))]:
        delta = samples[:, col] - fit.parameters[col]
        samples[:, col] = fit.parameters[col] + (delta + cycle / 2) % cycle - cycle / 2
    return samples

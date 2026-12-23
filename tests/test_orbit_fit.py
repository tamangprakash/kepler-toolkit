import numpy as np
import pytest
from kepler_toolkit.constants import AU, DAY
from kepler_toolkit.orbit_fit import TRUE, synthetic, fit_orbit, bootstrap, positions

def test_fit_within_uncertainty():
    sigma = 0.005*AU
    t, obs = synthetic(sigma)
    fit = fit_orbit(t, obs, sigma)
    assert np.all(np.abs(fit.parameters-TRUE) < 3*fit.uncertainty)
    assert np.all(np.linalg.eigvalsh(fit.covariance / np.outer([AU,1,1,DAY],[AU,1,1,DAY])) > 0)
    assert 0.7 < np.sqrt(np.mean(fit.residuals**2))/sigma < 1.3

def test_bootstrap_agreement():
    t, obs = synthetic(0.005*AU)
    fit = fit_orbit(t, obs, 0.005*AU)
    samples = bootstrap(t, fit, 0.005*AU, draws=30)
    ratio = samples.std(axis=0, ddof=1)/fit.uncertainty
    assert np.all((ratio > 0.5) & (ratio < 1.6))

def test_time_origin():
    a,e,omega,t0 = TRUE
    expected = a*(1-e)*np.array([np.cos(omega), np.sin(omega)])
    assert np.allclose(positions(np.array([t0]), TRUE)[0], expected)

def test_invalid_noise():
    t, obs = synthetic(0)
    with pytest.raises(ValueError):
        fit_orbit(t, obs, 0)

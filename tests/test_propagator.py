import numpy as np
import pytest
from kepler_toolkit.constants import AU, MU_SUN
from kepler_toolkit.propagator import (period, periapsis_state, propagate,
                                      invariants, max_relative_drift, rhs)

def test_circular_period():
    a, mu = AU, MU_SUN
    t = period(a, mu)
    assert t == pytest.approx(2*np.pi*np.sqrt(a**3/mu))
    y0 = periapsis_state(a, 0, mu)
    _, y = propagate(y0, t, 400, mu)
    assert np.linalg.norm(y[-1, :2]-y0[:2])/a < 1e-6
    assert np.allclose(y[100, :2]/a, [0, 1], atol=1e-7)

@pytest.mark.parametrize("method,tolerance", [("rk4", 1e-7), ("dop853", 1e-9)])
def test_conservation(method, tolerance):
    y0 = periapsis_state(AU, 0.3, MU_SUN)
    _, y = propagate(y0, period(AU, MU_SUN), 640, MU_SUN, method)
    energy, momentum = invariants(y, MU_SUN)
    assert energy[0] == pytest.approx(-MU_SUN/(2*AU))
    assert momentum[0] == pytest.approx(np.sqrt(MU_SUN*AU*(1-0.3**2)))
    assert max_relative_drift(energy) < tolerance
    assert max_relative_drift(momentum) < tolerance

def test_fourth_order():
    y0 = periapsis_state(AU, 0.3, MU_SUN)
    errors = []
    for n in [160, 320]:
        _, y = propagate(y0, period(AU, MU_SUN), n, MU_SUN)
        errors.append(np.linalg.norm(y[-1,:2]-y0[:2]))
    assert 3.7 < np.log2(errors[0]/errors[1]) < 4.5

def test_gravity_direction():
    assert rhs(0, np.array([AU,0,0,1]), MU_SUN)[2] < 0

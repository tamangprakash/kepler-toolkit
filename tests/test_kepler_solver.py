import numpy as np
import pytest
from kepler_toolkit.kepler_solver import solve_kepler, true_anomaly, position

@pytest.mark.parametrize("m", [-7.0, 0.0, 1e-10, np.pi, 2*np.pi-1e-10, 2*np.pi, 17.0])
def test_circular(m):
    assert solve_kepler(m, 0).eccentric_anomaly == m

@pytest.mark.parametrize("e", [0.2, 0.9, 0.99])
@pytest.mark.parametrize("m", [-1e-8, 0.0, 0.1, 2*np.pi-1e-8, 8.0])
def test_equation(e, m):
    E = solve_kepler(m, e).eccentric_anomaly
    assert abs(E - e*np.sin(E) - m) < 2e-12

def test_bisection():
    assert solve_kepler(0.1, 0.99).bisections > 0

def test_geometry():
    assert np.allclose(position(10, 0.4, 0), [6, 0])
    assert np.allclose(position(10, 0.4, np.pi), [-14, 0])
    assert true_anomaly(-np.pi/2, 0.5) < 0
    assert np.allclose(position(10, 0.4, 0, np.pi/2), [0, 6])

def test_invalid():
    with pytest.raises(ValueError):
        solve_kepler(1, 1)
    with pytest.raises(RuntimeError):
        solve_kepler(1, 0.99, max_iter=1)

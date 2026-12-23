import numpy as np
from kepler_toolkit.constants import AU, DAY, TAU, G, M_SUN, MU_SUN, MAX_E

def test_unit_conversions():
    assert AU == 149_597_870_700
    assert DAY == 86_400

def test_solar_parameter():
    assert abs(G*M_SUN/MU_SUN - 1) < 1e-15
    assert 1.32e20 < MU_SUN < 1.34e20

def test_angle_and_domain():
    assert TAU == 2*np.pi
    assert MAX_E == 0.99

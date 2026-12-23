"""Physical constants and unit conversions (SI)."""
import numpy as np

AU = 149_597_870_700.0  # IAU 2012 Resolution B2, exact astronomical unit, m
DAY = 86_400.0
YEAR = 365.25 * DAY
G = 6.67430e-11  # CODATA 2022, m^3 kg^-1 s^-2
MU_SUN = 1.3271244e20  # IAU 2015 Resolution B3, nominal solar GM, m^3 s^-2
M_SUN = MU_SUN / G  # consistent nominal mass scale, kg
TAU = 2 * np.pi
MAX_E = 0.99

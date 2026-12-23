"""Kepler's third law for rounded planetary data and archive CSV exports."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd
from .constants import AU, DAY, M_SUN, G

COLUMNS = ["pl_name", "pl_orbper", "pl_orbsmax", "st_mass"]
MASS_RANGE = (0.8, 1.2)
THEORY = 4 * np.pi**2 / G

# NASA NSSDCA metric planet fact sheet: distance in million km, period days.
PLANETS = [
    ("Mercury", 57.9, 88.0), ("Venus", 108.2, 224.7),
    ("Earth", 149.6, 365.2), ("Mars", 228.0, 687.0),
    ("Jupiter", 778.5, 4331), ("Saturn", 1432.0, 10747),
    ("Uranus", 2867.0, 30589), ("Neptune", 4515.0, 59800),
]

@dataclass
class ThirdLawResult:
    coefficient: float
    fractional_residuals: np.ndarray
    rms_fraction: float
    median_fraction: float


def solar_system() -> pd.DataFrame:
    """Return the eight planets with distances in m and periods in s."""
    df = pd.DataFrame(PLANETS, columns=["name", "distance_million_km", "days"])
    return pd.DataFrame({"name": df.name, "a_m": df.distance_million_km * 1e9,
                         "period_s": df.days * DAY})


def solar_slope() -> tuple[float, float]:
    """Fit ln(T/day) versus ln(a/AU); return slope and intercept."""
    df = solar_system()
    slope, intercept = np.polyfit(np.log(df.a_m / AU), np.log(df.period_s / DAY), 1)
    return float(slope), float(intercept)


def load_exoplanets(path: Path) -> tuple[pd.DataFrame, str]:
    """Filter a supplied archive CSV. Missing files are errors."""
    raw = pd.read_csv(path, comment="#")
    missing = set(COLUMNS) - set(raw.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")
    df = raw[COLUMNS].copy()
    for col in COLUMNS[1:]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    valid = np.isfinite(df[COLUMNS[1:]]).all(axis=1)
    valid &= (df.pl_orbper > 0) & (df.pl_orbsmax > 0)
    valid &= df.st_mass.between(*MASS_RANGE)
    valid &= df.pl_name.notna()
    df = df.loc[valid].copy()
    if df.pl_name.duplicated().any():
        raise ValueError("Duplicate planet names: download one default row per planet")
    if len(df) < 3:
        raise ValueError("Need at least three valid planets")
    print(f"Rows kept: {len(df)}/{len(raw)}")
    source = f"Archive CSV: {path.name}"
    return pd.DataFrame({"name": df.pl_name, "a_m": df.pl_orbsmax * AU,
                         "period_s": df.pl_orbper * DAY,
                         "mass_kg": df.st_mass * M_SUN}).reset_index(drop=True), source


def fit_third_law(df: pd.DataFrame) -> ThirdLawResult:
    """Fit T^2 = C a^3/M through origin; summarize scatter relative to theory."""
    x = (df.a_m**3 / df.mass_kg).to_numpy()
    y = (df.period_s**2).to_numpy()
    # Scale x and y to improve conditioning without changing the SI slope.
    scale = np.max(x)
    coefficient = float(np.dot(x / scale, y / scale) / np.dot(x / scale, x / scale))
    fractional = y / (THEORY * x) - 1
    return ThirdLawResult(coefficient, fractional,
                          float(np.sqrt(np.mean(fractional**2))),
                          float(np.median(fractional)))

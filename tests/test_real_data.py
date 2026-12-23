from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from kepler_toolkit.real_data import solar_slope, load_exoplanets, fit_third_law, THEORY
from kepler_toolkit.constants import AU, M_SUN

def test_planet_slope():
    assert abs(solar_slope()[0]-1.5) < 0.005

def test_exact_third_law():
    a = AU*np.array([0.1, 0.5, 2])
    mass = M_SUN*np.array([0.9, 1, 1.1])
    df = pd.DataFrame({"a_m":a,"mass_kg":mass,"period_s":np.sqrt(THEORY*a**3/mass)})
    result = fit_third_law(df)
    assert result.coefficient == pytest.approx(THEORY)
    assert result.rms_fraction < 1e-12

def test_snapshot():
    path = Path(__file__).resolve().parents[1] / "data/nasa_snapshot_2026-12-22.csv"
    df, source = load_exoplanets(path)
    assert source == f"Archive CSV: {path.name}"
    assert len(df) == 1204
    assert fit_third_law(df).rms_fraction == pytest.approx(0.122234, rel=1e-5)

def test_local_filter(tmp_path):
    path = tmp_path/"planets.csv"
    path.write_text("pl_name,pl_orbper,pl_orbsmax,st_mass\na,10,.1,1\nb,20,.2,1.1\nc,30,.3,.8\nd,0,.4,1\ne,4,.1,2\nf,,.2,1\n")
    df, _ = load_exoplanets(path)
    assert list(df.name) == ["a","b","c"]
    assert df.a_m.iloc[0] == pytest.approx(0.1*AU)

def test_bad_csv(tmp_path):
    path = tmp_path/"bad.csv"
    path.write_text("name,period\na,10\n")
    with pytest.raises(ValueError, match="Missing columns"):
        load_exoplanets(path)

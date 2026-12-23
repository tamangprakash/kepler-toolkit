# Kepler Toolkit: solving, simulating, and fitting orbits

An educational computational-physics project exploring elliptic two-body motion,
numerical accuracy, parameter estimation, and Kepler's third law. This is not
original research. It is designed as a learning exercise for an undergraduate
with calculus, mechanics, linear algebra, differential equations, and introductory Python.

## Getting started

Python 3.11 or newer. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate     # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pip install -e .
python -m pytest -q
python scripts/run_all.py
```

All five PNGs are written to `figures/`. No network access is needed for this
command: the rounded Solar System values and bundled NASA Exoplanet Archive snapshot are available locally. To use fresh Archive data,
see [data/README.md](data/README.md). All public physics functions use metres,
seconds, kilograms, m/s and radians. AU, days and solar masses appear only in
input conversion, plots, optimizer scaling and reporting.

## What the code does

| Module | Method | What is checked |
|---|---|---|
| kepler_solver | Safeguarded Newton iteration, bisection | Equation residual, circular limit, high e, wrapping, periapsis |
| propagator | Classical RK4 versus adaptive DOP853 | Closed circular orbit, specific energy, angular momentum, convergence order |
| orbit_fit | Weighted nonlinear least squares | Recovery of known parameters, covariance and parametric bootstrap |
| real_data | Log-linear and through-origin least squares | Eight planets, exact synthetic law, CSV filters and bundled snapshot |
| constants | SI conversion factors and nominal solar GM | Independent conversion and nominal GM checks |

### Kepler equation
For mean anomaly M, solve E - e sin(E) = M for elliptic orbits. The derivative
1 - e cos(E) is strictly positive for e < 1; the root lies in [M-e,M+e].
If a Newton step leaves the bracket, replace it by the midpoint. Convert E to
true anomaly with atan2, then use r = a(1-e cos E) and rotate by omega.

![Kepler solver and orbit geometry](figures/01_kepler.png)

### Numerical propagation
The state is (x,y,vx,vy), with acceleration -GM r/|r|³. Both methods start
at periapsis. We integrate one orbital period at e=0.3, evaluate the final
position against the exact initial position, and measure maximum fractional
drifts in specific energy and angular momentum along the sampled trajectory.
The DOP853 line uses tight adaptive tolerances and max_step equal to the
grid interval; it is not a fixed-step eighth-order convergence experiment.

![Integrator errors and conservation](figures/02_propagation.png)

### Orbit fitting
Generate 60 face-on Cartesian observations spanning 1.3 periods with independent
Gaussian noise, known coordinate sigma, fixed seed and known solar GM. Estimate
a, e, omega and T0. Fit in scaled coordinates; convert parameters and covariance
back to SI. Local one-sigma uncertainties come from the weighted Jacobian; compare
with standard deviations of 100 parametric bootstrap refits. A separate experiment
uses ten noise realizations at each noise level, not a single lucky draw.
The plotted RMSE is normalized by the respective true parameter value;
stdout also reports absolute RMSE in AU, radians, days or dimensionless e.

![Synthetic orbit fit, residuals and noise experiment](figures/03_fit.png)

### Kepler's third law
For eight planets, regress ln(T/day) against ln(a/AU). The predicted slope is
1.5. For exoplanets, compare T² to a³/M_star with a zero-intercept fit and
the theoretical coefficient 4pi²/G. Report fractional residuals relative to
the theoretical line, RMS, median and the three largest absolute departures.
No valid outliers are removed. The unweighted linear fit emphasizes large axes
and periods; relative residuals provide a complementary view.

Eight planets using rounded NASA Planetary Fact Sheet values:

![Solar System third-law fit](figures/04_third_law.png)

NASA Exoplanet Archive snapshot (downloaded 22 December 2026; 1,204 rows):

![NASA Archive snapshot](figures/05_third_law_archive.png)

## Reproducible results

These numbers come from a Python 3.12.16 run and may differ slightly by platform.
Full stdout: [run-output.txt](docs/run-output.txt); test summary: [pytest-output.txt](docs/pytest-output.txt).

| Metric | Reference run |
|---|---|
| pytest count | 42 passed |
| maximum solver iterations at 1e-12 rad | 15 |
| RK4 final position error / a, N=640 | 1.01571e-8 |
| RK4 maximum energy drift, N=640 | 7.85252e-10 |
| RK4 maximum angular momentum drift, N=640 | 3.97777e-11 |
| RK4 observed order | 4.244320 |
| DOP853 final position error / a, N=640 | 7.20852e-15 |
| DOP853 maximum energy / angular momentum drift | 4.03130e-15 / 1.41160e-15 |
| Fitted parameters and Jacobian / bootstrap SDs | See parameter table below |
| coordinate residual RMS | 0.0052779 AU |
| Parameter RMSE versus noise | See noise table below |
| solar slope | 1.49780812 |
| archive n, coefficient ratio, RMS, median | 1204; 0.98752994; 0.122234; -0.000531813 |
| largest archive departures | K2-413 b +147.733%; EPIC 201841433 b +143.783%; K2-273 b +136.501% |

| Parameter | Truth | Fitted | Jacobian SD | Bootstrap SD |
|---|---:|---:|---:|---:|
| a (AU) | 1.2 | 1.199993 | 0.0001504139 | 0.0001395401 |
| e | 0.35 | 0.3499407 | 0.0003417714 | 0.000322522 |
| omega (rad) | 0.6 | 0.6011727 | 0.001003953 | 0.001004592 |
| T0 (day) | 12 | 12.08448 | 0.09666583 | 0.0851103 |

| Coordinate noise (AU) | a RMSE (AU) | e RMSE | omega RMSE (rad) | T0 RMSE (day) |
|---:|---:|---:|---:|---:|
| 0.001 | 2.22227e-05 | 8.64683e-05 | 0.000220656 | 0.0175275 |
| 0.003 | 6.66743e-05 | 0.000259362 | 0.000662142 | 0.0525984 |
| 0.01 | 0.00022232 | 0.000864045 | 0.00220917 | 0.175514 |
| 0.03 | 0.000667582 | 0.00258788 | 0.00664505 | 0.528141 |

The RK4 slope is close to four, not exactly four: finite resolution and the
chosen endpoint affect the estimate. DOP853 reaches near floating-point error
at the finest grid here; this is not proof of exact conservation. Covariance
and bootstrap agree reasonably in the selected, low-noise, identifiable case.
The recovery test checks truth within three local standard deviations, rather
than claiming one realization must lie within one SD.

The Archive fit is within about 1.25% of the theoretical coefficient but
the RMS fractional departure is about 12.2%. The largest discrepancies exceed
100%; they warrant checking original references, units, and stellar parameters,
not automatic deletion or a claim of new physics. The fit and scatter describe
the selected sample only.

## Limitations

- Two-dimensional, bound elliptic point-mass orbits only (0 <= e <= 0.99).
  No collisions, relativistic effects, inclination, perturbations or N-body dynamics.
- Extremely eccentric orbits may require much smaller integration steps near
  periapsis. RK4 is not symplectic and can drift over long times.
- Floating-point arithmetic limits solver accuracy; huge unwrapped anomalies
  lose phase precision. The convergence grid is not an exhaustive guarantee.
- Fitting uses synthetic positions, known GM, independent Gaussian errors and
  a nearby initial guess. Near-circular or poorly sampled orbits can make
  omega/T0 poorly identified; covariance is local and bootstrap is model-based.
  No claim of observational orbit determination or global optimization.
- Real data have selection effects (especially transit and radial-velocity
  discovery biases), incomplete values, rounding and heterogeneous literature
  measurements. Some published a values may have been calculated using period
  and stellar mass, making the comparison partly circular. We neglect planet
  mass, do not weight by observational errors or model their correlations, and
  cannot interpret scatter as independent evidence against gravity.

## References

- Murray, C. D. & Dermott, S. F. (1999). [*Solar System Dynamics*](https://www.cambridge.org/core/books/solar-system-dynamics/108745217E4A18190CBA340ED5E477A2). Cambridge
  University Press. Elliptic motion and orbital elements.
- Press, W. H. et al. (2007). [*Numerical Recipes*](https://assets.cambridge.org/97805218/80688/frontmatter/9780521880688_frontmatter.pdf), 3rd edition. Cambridge
  University Press. Root finding, Runge-Kutta integration and least squares.
- SciPy documentation: [solve_ivp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html)
  and [least_squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html).
- NASA NSSDCA [Planetary Fact Sheet](https://nssdc.gsfc.nasa.gov/planetary/factsheet/),
  rounded eight-planet distances and periods.
- NASA Exoplanet Archive [column definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html)
  and [TAP query examples](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html).
- IAU [2012 Resolution B2](https://www.iau.org/static/resolutions/IAU2012_English.pdf)
  (astronomical unit) and [2015 Resolution B3](https://arxiv.org/abs/1510.07674)
  (nominal solar mass parameter).
- NIST [2022 CODATA recommended values](https://physics.nist.gov/cuu/pdf/wall_2022.pdf)
  (Newtonian gravitational constant).

## License

MIT. See [LICENSE](LICENSE).

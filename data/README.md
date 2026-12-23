# Data provenance and NASA Archive instructions

## Offline datasets

- The eight Solar System values are hard-coded in real_data.py from NASA's
  metric Planetary Fact Sheet (distance from Sun in million km and orbital
  period in days). The distances are rounded approximations to semi-major axes.
  Moon and Pluto are excluded.
- nasa_snapshot_2026-12-22.csv is the actual 1,204-row response retrieved on
  22 December 2026 from the following NASA Exoplanet Archive TAP query. It was
  validated without dropping any rows. Cite the Archive when reusing it.
  It is provided unchanged (except filename) for reproducibility. A repeat
  download on 22 December 2026 matched the bundled CSV byte for byte.
  SHA-256: `0095ca2f5db78f1ec332a5ce2248b4f1c77bce927b6f2379ac8ef0a71fef0524`.

## Option 1: Use the included Archive snapshot or solar-only plot

```bash
python scripts/figure_third_law.py --csv data/nasa_snapshot_2026-12-22.csv
python scripts/figure_third_law.py
```

## Option 2: Download a fresh table directly

```bash
python scripts/download_exoplanets.py --download
python scripts/figure_third_law.py --csv data/exoplanets.csv
```

The downloader uses Python's standard library and does not overwrite an existing
CSV. Move the old CSV elsewhere or use --csv with a new path. The default
output is gitignored. The endpoint and column names were checked against the
official docs and the exact query returned a valid CSV in the reference run.

## Option 3: Manually obtain a CSV

Use the NASA Exoplanet Archive **Planetary Systems (PS)** table, not PSCompPars.
The latter may join parameters from different literature sources. PS default
rows give one selected parameter set per planet. The query filters are:

```sql
select pl_name,pl_orbper,pl_orbsmax,st_mass from ps
where default_flag=1 and st_mass between 0.8 and 1.2
and pl_orbper>0 and pl_orbsmax>0
and (discoverymethod='Transit' or discoverymethod='Radial Velocity')
and sy_snum=1 and cb_flag=0
```

Open the following exact URL in a browser (or copy into a download manager):
https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select%20pl_name%2Cpl_orbper%2Cpl_orbsmax%2Cst_mass%20from%20ps%20where%20default_flag%3D1%20and%20st_mass%20between%200.8%20and%201.2%20and%20pl_orbper%3E0%20and%20pl_orbsmax%3E0%20and%20%28discoverymethod%3D%27Transit%27%20or%20discoverymethod%3D%27Radial%20Velocity%27%29%20and%20sy_snum%3D1%20and%20cb_flag%3D0&format=csv

Save the response as data/exoplanets.csv. Headers must be exactly:

| Column | Unit |
|---|---|
| pl_name | planet identifier |
| pl_orbper | days |
| pl_orbsmax | AU |
| st_mass | solar masses |

If using the interactive PS table instead, select the same columns and filters
(including Default Parameter Set = 1, one star, not circumbinary, discovery
method Transit or Radial Velocity, finite positive period and axis, stellar mass
0.8–1.2). Export CSV with database column names; rename headers if necessary.

```bash
python scripts/download_exoplanets.py --csv data/exoplanets.csv
python scripts/run_all.py --csv data/exoplanets.csv
```

The local reader reapplies numeric/mass filters and rejects duplicates, but
cannot verify the discovery method, multiplicity and default flags after
export because those columns are not in the result. Preserve query provenance.
Invalid or missing rows are counted and excluded. Valid large residuals remain.

Official docs:
- https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html
- https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html

A new query may return different rows and numerical results. Record retrieval
date and query for any new CSV you publish.

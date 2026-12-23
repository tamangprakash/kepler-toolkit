"""Optionally download the documented NASA Archive query or check a local CSV."""
import argparse
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from kepler_toolkit.real_data import load_exoplanets

ROOT = Path(__file__).resolve().parents[1]
URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
QUERY = """select pl_name,pl_orbper,pl_orbsmax,st_mass from ps
where default_flag=1 and st_mass between 0.8 and 1.2
and pl_orbper>0 and pl_orbsmax>0
and (discoverymethod='Transit' or discoverymethod='Radial Velocity')
and sy_snum=1 and cb_flag=0"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--csv", type=Path, help="CSV to validate or new destination for --download")
    args = parser.parse_args()
    if args.csv is None:
        args.csv = ROOT / "data" / ("exoplanets.csv" if args.download
                                  else "nasa_snapshot_2026-12-22.csv")
    if args.download:
        if args.csv.exists():
            raise FileExistsError(f"Refusing to overwrite {args.csv}")
        url = URL + "?" + urlencode({"query": QUERY, "format": "csv"})
        with urlopen(url, timeout=60) as response:
            payload = response.read()
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        temp = args.csv.with_suffix(".tmp")
        try:
            temp.write_bytes(payload)
            load_exoplanets(temp)
            temp.rename(args.csv)
        finally:
            temp.unlink(missing_ok=True)
    df, source = load_exoplanets(args.csv)
    print(f"Validated {len(df)} rows from {source}")


if __name__ == "__main__":
    main()

"""Generate every figure; prefer a user CSV for the archive figure."""
import argparse
from pathlib import Path
from figure_kepler import main as kepler
from figure_propagation import main as propagation
from figure_fit import main as fitting
from figure_third_law import main as third_law
from figure_archive import main as archive

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    default = ROOT / "data/exoplanets.csv"
    snapshot = ROOT / "data/nasa_snapshot_2026-12-22.csv"
    csv = args.csv if args.csv is not None else (default if default.exists() else snapshot)
    kepler()
    propagation()
    fitting()
    third_law()
    archive(csv)


if __name__ == "__main__":
    main()

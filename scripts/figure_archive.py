"""Generate the Archive third-law figure from the snapshot or a user CSV."""
import argparse
from pathlib import Path
from figure_third_law import main as third_law

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "data/nasa_snapshot_2026-12-22.csv"


def main(path: Path = SNAPSHOT) -> None:
    third_law(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=SNAPSHOT)
    main(parser.parse_args().csv)

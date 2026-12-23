"""Fit and visualize solar-system and exoplanet third-law data."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from kepler_toolkit.constants import AU, DAY, M_SUN
from kepler_toolkit.real_data import solar_system, solar_slope, load_exoplanets, fit_third_law, THEORY

ROOT = Path(__file__).resolve().parents[1]


def main(path: Path | None = None) -> None:
    (ROOT / "figures").mkdir(exist_ok=True)
    solar = solar_system()
    slope, intercept = solar_slope()
    print(f"Solar-system log slope: {slope:.8f} (theory 1.5)")
    if path is None:
        fig, ax = plt.subplots(figsize=(7, 5))
        x = solar.a_m / AU
        y = solar.period_s / DAY
        ax.loglog(x, y, "o", label="Eight planets")
        ax.loglog(x, np.exp(intercept) * x**slope, label=f"Fit: {slope:.4f}")
        for name, a, period in zip(solar.name, x, y):
            ax.annotate(name, (a, period), xytext=(5, -10), textcoords="offset points", fontsize=8)
        ax.set(xlabel="Semi-major axis (AU)", ylabel="Orbital period (day)",
               title="Solar System: Kepler's third law")
        ax.legend()
        fig.tight_layout()
        fig.savefig(ROOT / "figures" / "04_third_law.png", dpi=160)
        plt.close(fig)
        return
    df, source = load_exoplanets(path)
    result = fit_third_law(df)
    print(f"{source}, n={len(df)}; fitted/theory coefficient={result.coefficient / THEORY:.8f}")
    print(f"RMS fractional theory residual={result.rms_fraction:.6g}; median={result.median_fraction:.6g}")
    order = np.argsort(np.abs(result.fractional_residuals))[::-1]
    print("Largest absolute fractional departures (not removed):")
    for i in order[:3]:
        print(f"  {df.name.iloc[i]}: {result.fractional_residuals[i]:+.3%}")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    x = solar.a_m / AU
    axes[0].loglog(x, solar.period_s / DAY, "o", label="Planets")
    axes[0].loglog(x, np.exp(intercept) * x**slope, label=f"Fit: {slope:.4f}")
    axes[0].set(xlabel="a (AU)", ylabel="Period (day)")
    axes[0].legend()
    x_si = df.a_m**3 / df.mass_kg
    x = x_si / (AU**3 / M_SUN)
    y = (df.period_s / DAY)**2
    grid = np.geomspace(x.min(), x.max(), 100)
    axes[1].loglog(x, y, "o", markersize=3, alpha=0.5, label="Planets")
    for coefficient, label in [(THEORY, "Theory"), (result.coefficient, "Fit")]:
        axes[1].loglog(grid, coefficient * grid * AU**3 / M_SUN / DAY**2,
                       linestyle="--" if label == "Fit" else "-", label=label)
    axes[1].set(xlabel="a³/M (AU³ / solar mass)", ylabel="Period² (day²)")
    axes[1].legend()
    axes[2].semilogx(x, 100 * result.fractional_residuals, "o", markersize=4, alpha=0.6)
    axes[2].axhline(0, color="black")
    for rank, i in enumerate(order[:3]):
        axes[2].annotate(df.name.iloc[i], (x.iloc[i], 100 * result.fractional_residuals[i]),
                         fontsize=7, xytext=(12, (12 + rank * 6) if result.fractional_residuals[i] < 0
                                               else -12 - rank * 13),
                         textcoords="offset points", arrowprops={"arrowstyle": "-", "lw": 0.6})
    axes[2].set(xlabel="a³/M (AU³ / solar mass)", ylabel="Theory residual (%)")
    fig.suptitle(source)
    fig.tight_layout()
    filename = "05_third_law_archive.png"
    fig.savefig(ROOT / "figures" / filename, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path)
    main(parser.parse_args().csv)

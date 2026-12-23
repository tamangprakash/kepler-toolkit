"""Plot convergence effort and demonstrate the orbit geometry."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from kepler_toolkit.constants import AU, TAU
from kepler_toolkit.kepler_solver import solve_kepler, position

OUT = Path(__file__).resolve().parents[1] / "figures"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    eccentricities = np.linspace(0, 0.99, 50)
    anomalies = np.linspace(0, TAU, 201)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for tolerance in [1e-6, 1e-9, 1e-12]:
        results = [[solve_kepler(float(m), float(e), tolerance) for m in anomalies]
                   for e in eccentricities]
        worst = [max(r.iterations for r in row) for row in results]
        axes[0].plot(eccentricities, worst, label=f"{tolerance:.0e}")
        print(f"tol={tolerance:.0e}: max iterations={max(worst)}, "
              f"bisections={sum(r.bisections for row in results for r in row)}")
    axes[0].set(xlabel="Eccentricity", ylabel="Maximum iterations")
    axes[0].legend(title="Tolerance (rad)")
    for e in [0, 0.5, 0.99]:
        xy = np.array([position(AU, e, solve_kepler(m, e).eccentric_anomaly) / AU
                       for m in anomalies])
        axes[1].plot(*xy.T, label=f"e={e}")
    axes[1].scatter(0, 0, color="black", marker="*", label="Focus")
    axes[1].set(xlabel="x (AU)", ylabel="y (AU)", aspect="equal")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(OUT / "01_kepler.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

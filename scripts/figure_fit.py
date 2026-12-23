"""Fit synthetic astrometry, check uncertainty, and compare noise levels."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from kepler_toolkit.constants import AU, DAY
from kepler_toolkit.orbit_fit import TRUE, SCALE, synthetic, fit_orbit, bootstrap, positions

OUT = Path(__file__).resolve().parents[1] / "figures"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    sigma = 0.005 * AU
    times, observed = synthetic(sigma)
    fit = fit_orbit(times, observed, sigma)
    boot = bootstrap(times, fit, sigma)
    boot_std = boot.std(axis=0, ddof=1)
    print("parameter [AU, dimensionless, rad, day]: truth / fit / Jacobian SD / bootstrap SD")
    for name, row in zip(["a", "e", "omega", "T0"],
                         np.column_stack((TRUE, fit.parameters, fit.uncertainty, boot_std)) / SCALE[:, None]):
        print(f"{name}: " + " / ".join(f"{x:.7g}" for x in row))
    print(f"coordinate residual RMS / AU: {np.sqrt(np.mean(fit.residuals**2)) / AU:.6g}")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    dense = np.linspace(times.min(), times.max(), 400)
    axes[0].scatter(*(observed / AU).T, s=13, color="tab:orange", label="Noisy observations")
    axes[0].plot(*(positions(dense, fit.parameters) / AU).T, label="Fit")
    axes[0].set(xlabel="x (AU)", ylabel="y (AU)", aspect="equal")
    axes[0].legend()
    for j, label in enumerate(["x", "y"]):
        axes[1].scatter(times / DAY, fit.residuals[:, j] / sigma, s=10, label=label)
    axes[1].axhline(0, color="black", linewidth=1)
    axes[1].set(xlabel="Time (day)", ylabel="Residual / coordinate sigma")
    axes[1].legend()
    levels = np.array([0.001, 0.003, 0.01, 0.03])
    rms = []
    for level in levels:
        errors = []
        for seed in range(2040, 2050):
            t, obs = synthetic(level * AU, seed)
            trial = fit_orbit(t, obs, level * AU)
            errors.append((trial.parameters - TRUE) / SCALE)
        rms.append(np.sqrt(np.mean(np.array(errors)**2, axis=0)))
    rms = np.array(rms)
    for j, name in enumerate(["a (AU)", "e", "omega (rad)", "T0 (day)"]):
        axes[2].loglog(levels, rms[:, j] / (TRUE[j] / SCALE[j]), "o-", label=name.split(" (")[0])
    axes[2].set(xlabel="Coordinate noise (AU)", ylabel="Parameter RMSE / true value")
    axes[2].legend()
    print("Noise levels (AU), parameter RMSE [AU, e, rad, day]:")
    for level, row in zip(levels, rms):
        print(f"{level:g}: " + ", ".join(f"{x:.6g}" for x in row))
    fig.tight_layout()
    fig.savefig(OUT / "03_fit.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

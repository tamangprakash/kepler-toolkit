"""Compare conservation and convergence over one eccentric orbit."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from kepler_toolkit.constants import AU, MU_SUN
from kepler_toolkit.propagator import (period, periapsis_state, propagate,
                                      invariants, max_relative_drift)

OUT = Path(__file__).resolve().parents[1] / "figures"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    a, e, mu = AU, 0.3, MU_SUN
    duration = period(a, mu)
    initial = periapsis_state(a, e, mu)
    steps = np.array([40, 80, 160, 320, 640])
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for method in ["rk4", "dop853"]:
        errors, energy, momentum = [], [], []
        for n in steps:
            _, states = propagate(initial, duration, int(n), mu, method)
            en, h = invariants(states, mu)
            errors.append(np.linalg.norm(states[-1, :2] - initial[:2]) / a)
            energy.append(max_relative_drift(en))
            momentum.append(max_relative_drift(h))
        dt = 1 / steps  # step/grid interval as fraction of period
        for ax, values in zip(axes, [errors, energy, momentum]):
            ax.loglog(dt, values, "o-", color="tab:blue" if method == "rk4" else "tab:orange",
                      label=method.upper())
        print(f"{method}: N={steps[-1]}, position error/a={errors[-1]:.6g}, "
              f"energy drift={energy[-1]:.6g}, angular momentum drift={momentum[-1]:.6g}")
        if method == "rk4":
            order = np.polyfit(np.log(dt[-4:]), np.log(errors[-4:]), 1)[0]
            print(f"RK4 observed order (last four grids): {order:.6f}")
            axes[0].loglog(dt, errors[-1] * (dt / dt[-1])**4, "--", color="gray", label="order 4")
    for ax, label in zip(axes, ["Final position error / a", "Max relative energy drift",
                                "Max relative angular momentum drift"]):
        ax.set(xlabel="Grid interval / period", ylabel=label)
        ax.legend()
        ax.grid(True, which="both", alpha=0.2)
    fig.tight_layout()
    fig.savefig(OUT / "02_propagation.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

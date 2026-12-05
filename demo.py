# Self-contained demo: power curves and a replicate table for typical RNA-seq settings.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from power import simulate_power, replicates_needed

NS = [2, 3, 4, 6, 8, 12, 20]


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
    for fc, c in zip([1.5, 2.0, 4.0], ["#c0504d", "#ff7f0e", "#2a7f62"]):
        for alpha, ls in [(0.05, "-"), (0.001, "--")]:
            pw = [simulate_power(100, fc, n, 0.1, alpha) for n in NS]
            axes[0].plot(NS, pw, ls, marker="o", ms=3, color=c,
                         label=f"{fc}x, alpha={alpha}")
    axes[0].axhline(0.8, color="k", lw=1, ls=":")
    axes[0].set_xlabel("replicates per group")
    axes[0].set_ylabel("power")
    axes[0].set_title("Mean count 100, dispersion 0.1")
    axes[0].legend(fontsize=7, ncol=2)

    for mu, c in zip([5, 20, 100, 1000], ["#9467bd", "#1f77b4", "#ff7f0e", "#2a7f62"]):
        axes[1].plot(NS, [simulate_power(mu, 2.0, n, 0.1, 0.001) for n in NS], marker="o", ms=3, color=c, label=f"mean count {mu}")
    axes[1].axhline(0.8, color="k", lw=1, ls=":")
    axes[1].set_xlabel("replicates per group")
    axes[1].set_title("2x change, alpha 0.001: depth helps, up to a point")
    axes[1].legend(fontsize=8)

    for disp, c in zip([0.02, 0.1, 0.4], ["#2a7f62", "#ff7f0e", "#c0504d"]):
        axes[2].plot(NS, [simulate_power(1000, 2.0, n, disp, 0.001) for n in NS], marker="o", ms=3, color=c,
                     label=f"dispersion {disp}")
    axes[2].axhline(0.8, color="k", lw=1, ls=":")
    axes[2].set_xlabel("replicates per group")
    axes[2].set_title("2x change, highly expressed: variability rules")
    axes[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=120)

    rows = []
    for disp, label in [(0.02, "cell lines"), (0.1, "inbred mice"), (0.4, "human tissue")]:
        for fc in (1.5, 2.0, 4.0):
            rows.append({"setting": label, "dispersion": disp, "fold_change": fc, "mean_count": 100,
                         "replicates_for_80pct_power_alpha_0.001": replicates_needed(100, fc, disp, alpha=0.001) or ">40"})
    table = pd.DataFrame(rows)
    table.to_csv("results/summary.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()

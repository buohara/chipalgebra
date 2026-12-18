"""Figure for run.py: tension error per coil for each learner."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Categorical colours, assigned in fixed order.
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"


def plot(out, path):
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=150)
    coils = range(1, len(next(iter(out["traces"].values()))) + 1)
    for (name, trace), color in zip(out["traces"].items(), COLORS):
        ax.plot(coils, trace, color=color, lw=2, label=name, marker="o", ms=3.5)
    ax.set_yscale("log")
    ax.set_yticks([0.5, 1, 2, 5, 10])
    ax.set_yticklabels(["0.5", "1", "2", "5", "10"])
    ax.minorticks_off()
    ax.axvline(out["switch_coil"] + 0.5, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(out["switch_coil"] + 0.7, 13, "wire changed", color=MUTED, fontsize=9, va="top")
    ax.axhline(out["retuned_for_wire_b"], xmin=0.6, color=MUTED, lw=1, ls=(0, (1, 2)))
    ax.text(len(coils) + 0.3, out["retuned_for_wire_b"], "conventional,\nretuned by hand",
            color=MUTED, fontsize=8, va="center")
    ax.set_ylim(0.4, 14)
    ax.set_xlim(0.5, len(coils) + 0.5)
    ax.set_xlabel("coil wound", color=MUTED)
    ax.set_ylabel("tension error, % of target (log scale)", color=MUTED)
    ax.set_title(f"Tension error per coil (simulated winder, mean of {out['seeds']} runs)",
                 color=INK, loc="left", fontsize=12)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.tick_params(colors=MUTED, length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#c2c2c2")
    ax.legend(frameon=False, fontsize=9, labelcolor=INK, loc="upper left", ncol=2,
              bbox_to_anchor=(0.0, 0.99))
    fig.tight_layout()
    fig.savefig(path)

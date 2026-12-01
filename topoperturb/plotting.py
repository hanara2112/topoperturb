import matplotlib

matplotlib.use("Agg")       # write files only; no interactive display
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})


def heatmap(ax, matrix, row_labels, col_labels, title, marks=None):
    ax.imshow(matrix, cmap="Greys", vmin=0, vmax=1, aspect="auto")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            text = f"{value * 100:.0f}" + (" *" if marks is not None and marks[i, j] else "")
            ax.text(j, i, text, ha="center", va="center", fontsize=7,
                    color="white" if value > 0.55 else "black")
    ax.set_xticks(range(len(col_labels)), col_labels, rotation=40, ha="right")
    ax.set_yticks(range(len(row_labels)), row_labels)
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold")


def persistence_diagram(ax, h0, h1, title=""):
    high = 1.0
    for dgm in (h0, h1):
        if len(dgm):
            high = max(high, float(dgm[:, 1].max()))
    ax.plot([0, high], [0, high], color="0.7", linewidth=0.8)
    if len(h0):
        ax.scatter(h0[:, 0], h0[:, 1], s=12, color="#4477aa", label="H0")
    if len(h1):
        ax.scatter(h1[:, 0], h1[:, 1], s=16, color="#cc6677", marker="^", label="H1")
    ax.set_xlabel("birth")
    ax.set_ylabel("death")
    ax.set_title(title, fontsize=8)
    ax.legend(fontsize=7, loc="lower right")


def calibration_curve(ax, sizes, rates, lows, highs, label):
    sizes, rates = np.asarray(sizes), np.asarray(rates)
    line, = ax.plot(sizes, rates, marker="o", label=label)
    ax.fill_between(sizes, lows, highs, color=line.get_color(), alpha=0.15)
    ax.set_xlabel("cells per group")
    ax.set_ylabel("false-positive rate")


def null_histogram(ax, null_values, observed, title="", xlabel="statistic"):
    """Histogram of permutation null with observed value marked."""
    null_values = np.asarray(null_values, float)
    ax.hist(null_values, bins=20, color="0.75", edgecolor="0.45",
            density=True, label="permutation null")
    ax.axvline(observed, color="#a13920", linewidth=1.6, label=f"observed = {observed:.3f}")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("density")
    ax.set_title(title, fontsize=8)
    ax.legend(fontsize=7, loc="upper right")


def lifetime_histograms(ax, control_life, perturbed_life, labels=("Control", "Knockdown"), title=""):
    """Overlay longest-to-shortest H1 lifetime histograms for two groups."""
    control_life = np.asarray(control_life, float)
    perturbed_life = np.asarray(perturbed_life, float)
    high = max(
        float(control_life.max()) if control_life.size else 0.0,
        float(perturbed_life.max()) if perturbed_life.size else 0.0,
        1e-3,
    )
    bins = np.linspace(0.0, high, 16)
    ax.hist(control_life, bins=bins, alpha=0.55, color="#4477aa",
            edgecolor="0.35", label=f"{labels[0]} (n={len(control_life)})")
    ax.hist(perturbed_life, bins=bins, alpha=0.55, color="#cc6677",
            edgecolor="0.35", label=f"{labels[1]} (n={len(perturbed_life)})")
    ax.set_xlabel("H1 lifetime")
    ax.set_ylabel("count")
    ax.set_title(title, fontsize=8)
    ax.legend(fontsize=7, loc="upper right")


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=220, bbox_inches="tight")
    print("saved", path)

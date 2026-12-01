"""Rebuild calibration.png and synthetic.png from official genes CSVs.

The archive PNGs were from the 30-PC run; the report default is all genes.
Reads keep_default_na=False so the synthetic condition name ``null`` is preserved.

Usage:
    python experiments/remake_figures.py
    python experiments/remake_figures.py --copy-overleaf
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import config
from topoperturb import plotting, twosample

# Same condition order as experiments/synthetic.py
CONDITION_ORDER = [
    "null", "translation", "scaling", "anisotropy", "heavy_tails", "partial_kd",
    "ring", "bimodal", "ring_noise_0.1", "ring_noise_0.2", "ring_noise_0.3", "ring_noise_0.5",
]


def load_csv(path):
    return pd.read_csv(path, keep_default_na=False, na_values=[""])


def save_calibration(csv_path, out):
    table = load_csv(csv_path)
    rep = table.representation.iloc[0]
    fig, axes = plotting.plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, cell_line in zip(axes, ("k562", "rpe1")):
        subset = table[table.cell_line == cell_line]
        for method in twosample.METHODS:
            rows = subset[subset.method == method].sort_values("size")
            plotting.calibration_curve(
                ax, rows["size"], rows["false_positive_rate"],
                rows["ci_low"], rows["ci_high"], method,
            )
        ax.axhline(0.045, color="0.4", linestyle="--", linewidth=0.9,
                   label="reference 4.5%")
        ax.set_title(f"{cell_line}: control–control FPR ({rep})", loc="left", fontsize=9)
        ax.set_ylim(0, 0.12)
        ax.set_xticks([75, 100, 150])
    axes[1].legend(fontsize=6, loc="upper right", ncol=2)
    path = out / "calibration.png"
    plotting.save(fig, path)
    plotting.plt.close(fig)
    return path


def save_synthetic(csv_path, out):
    table = load_csv(csv_path)
    rep = table.representation.iloc[0]
    # readable row labels: condition (what changed)
    label_map = {}
    for _, row in table.drop_duplicates("condition").iterrows():
        label_map[row["condition"]] = f"{row['condition']} ({row['changed']})"
    matrix = table.pivot(index="condition", columns="method", values="detection_rate")
    matrix = matrix.loc[CONDITION_ORDER, twosample.METHODS]
    row_labels = [label_map[c] for c in CONDITION_ORDER]
    fig, ax = plotting.plt.subplots(figsize=(7.5, 5.8))
    plotting.heatmap(
        ax, matrix.values, row_labels, list(matrix.columns),
        f"Synthetic benchmark: % of replicates with p < 0.05  ({rep})",
    )
    path = out / "synthetic.png"
    plotting.save(fig, path)
    plotting.plt.close(fig)
    return path


def copy_to_overleaf(paths):
    dest = config.ROOT / "overleaf_upload"
    dest.mkdir(exist_ok=True)
    for path in paths:
        target = dest / path.name
        target.write_bytes(path.read_bytes())
        print("copied", target)


def main(results, representation, copy_overleaf):
    folder = Path(results) / representation
    saved = [
        save_calibration(folder / "calibration.csv", folder),
        save_synthetic(folder / "synthetic.csv", folder),
    ]
    if copy_overleaf:
        copy_to_overleaf(saved)
    return saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=config.RESULTS)
    parser.add_argument("--representation", default="genes",
                        help="Subfolder under results/ (default: genes)")
    parser.add_argument("--copy-overleaf", action="store_true")
    args = parser.parse_args()
    main(args.results, args.representation, args.copy_overleaf)

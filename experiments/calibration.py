"""Estimate false-positive rates by comparing two groups of control cells."""
import argparse
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import config
from topoperturb import data, twosample

SEED = config.SEED
SIZES = [75, 100, 150]


def run(task):
    cell_line, size, draw, n_pcs = task
    Z, labels, _rows, reference = config.clouds(cell_line, n_pcs)
    control_idx = data.testing_controls(labels, reference)
    rng = np.random.default_rng([SEED, 13, SIZES.index(size), draw])
    pick = rng.choice(control_idx, 2 * size, replace=False)
    row = {"cell_line": cell_line, "size": size, "draw": draw, "representation": config.representation(n_pcs)}
    for method, (p, _obs) in twosample.permutation_test(
            twosample.all_statistics, Z[pick[:size]], Z[pick[size:]], rng=rng).items():
        row[f"p_{method}"] = p
    return row


def summarise(draws):
    rows = []
    for (cell_line, size), subset in draws.groupby(["cell_line", "size"]):
        for method in twosample.METHODS:
            p = subset[f"p_{method}"].to_numpy()
            k = int((p < 0.05).sum())
            lo, hi = twosample.wilson_interval(k, len(p))
            rows.append({"cell_line": cell_line, "size": size, "method": method,
                         "representation": subset.representation.iloc[0], "n_rejections": k,
                         "false_positive_rate": k / len(p), "ci_low": lo, "ci_high": hi,
                         "n_draws": len(p)})
    return pd.DataFrame(rows)


def main(draws_per_cell, out, n_pcs):
    out = out / config.representation(n_pcs)
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(cl, size, d, n_pcs)
             for cl in config.TARGETS for size in SIZES for d in range(draws_per_cell)]
    with Pool(8) as pool:
        draws = pd.DataFrame(pool.map(run, tasks, chunksize=1))
    table = summarise(draws)
    table.to_csv(out / "calibration.csv", index=False)
    print(table.to_string(index=False))

    from topoperturb import plotting
    rep = config.representation(n_pcs)
    fig, axes = plotting.plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, cell_line in zip(axes, ("k562", "rpe1")):
        subset = table[table.cell_line == cell_line]
        for method in twosample.METHODS:
            rows = subset[subset.method == method].sort_values("size")
            plotting.calibration_curve(
                ax, rows["size"], rows["false_positive_rate"],
                rows["ci_low"], rows["ci_high"], method,
            )
        ax.axhline(0.045, color="0.4", linestyle="--", linewidth=0.9, label="reference 4.5%")
        ax.set_title(f"{cell_line}: control–control FPR ({rep})", loc="left", fontsize=9)
        ax.set_ylim(0, 0.12)
        ax.set_xticks([75, 100, 150])
    axes[1].legend(fontsize=6, loc="upper right", ncol=2)
    plotting.save(fig, out / "calibration.png")
    plotting.plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--draws", type=int, default=200, help="control-vs-control pairs per size")
    parser.add_argument("--output", type=Path, default=config.RESULTS)
    config.add_representation_option(parser)
    args = parser.parse_args()
    t = time.time()
    main(args.draws, args.output, args.n_pcs)
    print(f"{time.time() - t:.0f}s")

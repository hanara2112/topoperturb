"""Extra talk figures: CPSF3 diagrams, Diff-H1 null W1, lifetime histograms.

Runs on primary draw (draw 0) only; does not re-run the full knockdown screen.

Usage (from repo root, with venv active):
    python experiments/extra_figures.py
    python experiments/extra_figures.py --output results --copy-overleaf
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

import config
import knockdowns
from topoperturb import homology, plotting, twosample

# RPE1 genes with BH hits under diffusion H1 in the primary analysis
FOCUS = (
    ("rpe1", "ENSG00000146007"),  # ZMAT2
    ("rpe1", "ENSG00000119203"),  # CPSF3
)
METRIC = "diffusion"
DIM = "H1"
FEATURE = f"{METRIC}_{DIM}"


def diffusion_h1_w1(A, B):
    """1-Wasserstein distance between diffusion H1 diagrams only."""
    sA = homology.summarize(A, (METRIC,))
    sB = homology.summarize(B, (METRIC,))
    return homology.diagram_distance(sA[METRIC][DIM], sB[METRIC][DIM])


def permutation_null(A, B, rng, n=twosample.P_PERM):
    """Observed Diff-H1 W1 and null values under label permutation."""
    observed = diffusion_h1_w1(A, B)
    pool, n_a = np.vstack([A, B]), len(A)
    null = np.empty(n, float)
    for i in range(n):
        order = rng.permutation(len(pool))
        null[i] = diffusion_h1_w1(pool[order[:n_a]], pool[order[n_a:]])
    p = (1 + np.sum(null >= observed)) / (1 + n)
    return observed, null, p


def save_null_figure(out, results, n_pcs=None):
    fig, axes = plotting.plt.subplots(1, len(results), figsize=(4.2 * len(results), 3.6),
                                      sharey=True)
    if len(results) == 1:
        axes = [axes]
    for ax, row in zip(axes, results):
        plotting.null_histogram(
            ax, row["null"], row["observed"],
            title=f"{row['cell_line'].upper()} {row['symbol']}  (p = {row['p']:.3f})",
            xlabel=r"diffusion $H_1$  1-Wasserstein",
        )
    fig.suptitle(
        f"Permutation null vs observed · draw 0 · {config.representation(n_pcs)}",
        fontsize=12,
    )
    path = out / "rpe1_diff_h1_null.png"
    plotting.save(fig, path)
    plotting.plt.close(fig)
    return path


def save_lifetime_figure(out, results, n_pcs=None):
    fig, axes = plotting.plt.subplots(1, len(results), figsize=(4.2 * len(results), 3.6),
                                      sharey=False)
    if len(results) == 1:
        axes = [axes]
    for ax, row in zip(axes, results):
        plotting.lifetime_histograms(
            ax, row["life_control"], row["life_perturbed"],
            labels=("Control", row["symbol"]),
            title=f"{row['cell_line'].upper()} {row['symbol']} · diffusion",
        )
    fig.suptitle(
        f"H1 lifetime distributions · draw 0 · {config.representation(n_pcs)}",
        fontsize=12,
    )
    path = out / "rpe1_diff_h1_lifetimes.png"
    plotting.save(fig, path)
    plotting.plt.close(fig)
    return path


def analyse_gene(cell_line, gene, draw=0, n_pcs=None):
    control, perturbed, rng = knockdowns.sample(cell_line, gene, draw, n_pcs)
    observed, null, p = permutation_null(control, perturbed, rng)
    life_c = homology.lifetimes(homology.summarize(control, (METRIC,))[METRIC][DIM])
    life_p = homology.lifetimes(homology.summarize(perturbed, (METRIC,))[METRIC][DIM])
    return {
        "cell_line": cell_line,
        "gene": gene,
        "symbol": config.symbol(gene),
        "observed": observed,
        "null": null,
        "p": p,
        "life_control": life_c,
        "life_perturbed": life_p,
        "n_h1_control": int(len(life_c)),
        "n_h1_perturbed": int(len(life_p)),
        "max_life_control": float(life_c[0]) if len(life_c) else 0.0,
        "max_life_perturbed": float(life_p[0]) if len(life_p) else 0.0,
    }


def copy_to_overleaf(paths):
    dest = config.ROOT / "overleaf_upload"
    dest.mkdir(exist_ok=True)
    for path in paths:
        target = dest / path.name
        target.write_bytes(path.read_bytes())
        print("copied", target)


def main(out, n_pcs=None, copy_overleaf=False):
    out = Path(out) / config.representation(n_pcs)
    out.mkdir(parents=True, exist_ok=True)
    saved = []

    for cell_line, gene in FOCUS:
        path = knockdowns.save_metric_h1_figure(out, cell_line, gene, 0, n_pcs)
        saved.append(path)

    rows = [analyse_gene(cl, g, 0, n_pcs) for cl, g in FOCUS]
    saved.append(save_null_figure(out, rows, n_pcs))
    saved.append(save_lifetime_figure(out, rows, n_pcs))

    summary = pd.DataFrame([{
        "cell_line": r["cell_line"],
        "group": r["symbol"],
        "method": FEATURE,
        "obs_W1": r["observed"],
        "p_perm": r["p"],
        "n_h1_control": r["n_h1_control"],
        "n_h1_perturbed": r["n_h1_perturbed"],
        "max_life_control": r["max_life_control"],
        "max_life_perturbed": r["max_life_perturbed"],
    } for r in rows])
    csv_path = out / "extra_figures_summary.csv"
    summary.to_csv(csv_path, index=False)
    print(summary.to_string(index=False))
    print("saved", csv_path)

    # store null draws for reproducibility
    null_df = pd.DataFrame({
        f"{r['symbol']}_null_W1": r["null"] for r in rows
    })
    null_path = out / "rpe1_diff_h1_null_draws.csv"
    null_df.to_csv(null_path, index=False)
    print("saved", null_path)

    if copy_overleaf:
        copy_to_overleaf(saved)
    return saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, default=config.RESULTS)
    config.add_representation_option(parser)
    parser.add_argument("--copy-overleaf", action="store_true",
                        help="Copy PNGs into overleaf_upload/")
    args = parser.parse_args()
    t = time.time()
    main(args.output, args.n_pcs, args.copy_overleaf)
    print(f"{time.time() - t:.0f}s")

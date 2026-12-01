"""Compare K562 and RPE1 knockdowns with controls across repeated cell samples."""
import argparse
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import config
from topoperturb import data, homology, plotting, twosample

N, SEED = config.N_CELLS, config.SEED
# (cell_line, group) in display order; a control-vs-control null per line
GROUPS = [(cl, g) for cl in config.TARGETS for g in config.TARGETS[cl] + ["control_vs_control"]]


def sample(cell_line, group, draw, n_pcs=None):
    """Return two cell groups and the RNG used for their permutation test."""
    Z, labels, _rows, reference = config.clouds(cell_line, n_pcs)
    control_idx = data.testing_controls(labels, reference)
    rng = np.random.default_rng([SEED, 77, GROUPS.index((cell_line, group)), draw])
    if group == "control_vs_control":
        pick = rng.choice(control_idx, 2 * N, replace=False)
        return Z[pick[:N]], Z[pick[N:]], rng
    control = rng.choice(control_idx, N, replace=False)
    perturbed = rng.choice(np.where(labels == group)[0], N, replace=False)
    return Z[control], Z[perturbed], rng


def run(task):
    """One draw: p-values/stats plus leading diffusion-H1 lifetimes."""
    cell_line, group, draw, n_pcs = task
    control, perturbed, rng = sample(cell_line, group, draw, n_pcs)
    row = {"cell_line": cell_line, "group": config.symbol(group), "draw": draw,
           **twosample.compare(control, perturbed, rng)}
    before, after = homology.leading_h1(control), homology.leading_h1(perturbed)
    row.update(leading_H1_control=before, leading_H1_perturbed=after,
               leading_H1_change=after - before)
    return row


def benjamini_hochberg(pvalues):
    p = np.asarray(pvalues, float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out


def summarise(draws):
    """Per-group detection rates and BH-adjusted primary p-values."""
    rows = []
    for (cell_line, group), subset in draws.groupby(["cell_line", "group"], sort=False):
        primary = subset.loc[subset.draw == 0].iloc[0]
        for method in twosample.METHODS:
            p = subset[f"p_{method}"]
            rows.append({"cell_line": cell_line, "group": group, "method": method,
                         "detect_frac": (p < 0.05).mean(), "median_p": p.median(),
                         "stat_primary": primary[f"obs_{method}"], "p_primary": primary[f"p_{method}"]})
    table = pd.DataFrame(rows)
    is_gene = ~table.group.str.startswith(("control", "pos."))
    for (_cl, _m), idx in table[is_gene].groupby(["cell_line", "method"]).groups.items():
        table.loc[idx, "q_primary"] = benjamini_hochberg(table.loc[idx, "p_primary"])
    return table


def save_metric_h1_figure(out, cell_line, gene, draw=0, n_pcs=None,
                          metrics=("euclidean", "diffusion")):
    """Compare H1 diagrams under two metrics on the same cell draw."""
    control, knockdown, _ = sample(cell_line, gene, draw, n_pcs)
    symbol = config.symbol(gene)
    summaries = [homology.summarize(cloud, metrics) for cloud in (control, knockdown)]
    fig, axes = plotting.plt.subplots(len(metrics), 2, figsize=(8, 3.5 * len(metrics)))
    if len(metrics) == 1:
        axes = np.asarray([axes])
    fig.suptitle(
        f"{cell_line.upper()} {symbol} · H1 persistence · {config.representation(n_pcs)}",
        fontsize=14,
    )

    for metric, row in zip(metrics, axes):
        diagrams = [summary[metric]["H1"] for summary in summaries]
        points = np.concatenate([d for d in diagrams if len(d)]) if any(len(d) for d in diagrams) else np.empty((0, 2))
        low, high = (points.min(), points.max()) if points.size else (0.0, 1.0)
        pad = max((high - low) * 0.08, 0.005)
        limits = (max(0, low - pad), high + pad)
        for ax, diagram, group in zip(row, diagrams, ("Control", f"{symbol} knockdown")):
            ax.plot(limits, limits, color="0.7", linewidth=1)
            ax.set(xlim=limits, ylim=limits, aspect="equal", xlabel="Birth", ylabel="Death")
            ax.set_title(f"{metric.capitalize()} · {group} ({len(diagram)} loops)")
            if not len(diagram):
                ax.text(0.05, 0.9, "No H1 features", transform=ax.transAxes)
                continue
            birth, death = diagram.T
            ax.scatter(birth, death, s=20, color="#4477aa", alpha=0.8)
            longest = np.argmax(death - birth)
            point = diagram[longest]
            ax.scatter(*point, s=54, facecolors="none", edgecolors="#a13920", zorder=3)
            ax.annotate(f"Longest lifetime {(death - birth)[longest]:.3f}",
                        xy=point, xytext=(0.04, 0.78), textcoords="axes fraction",
                        arrowprops={"arrowstyle": "->", "color": "#a13920"},
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9})
    name = f"{cell_line}_{symbol.lower()}_h1.png"
    plotting.save(fig, out / name)
    plotting.plt.close(fig)
    return out / name


def save_zmat2_figure(out, n_pcs=None):
    """Backward-compatible wrapper for the primary ZMAT2 diagram panel."""
    return save_metric_h1_figure(out, "rpe1", "ENSG00000146007", 0, n_pcs)


def save_diagrams(out, n_pcs=None):
    """Diffusion diagrams for each group’s primary draw."""
    (out / "diagrams").mkdir(parents=True, exist_ok=True)
    for cell_line, group in GROUPS:
        if group == "control_vs_control":
            continue
        control, perturbed, _rng = sample(cell_line, group, 0, n_pcs)
        h0c, h1c = homology.summarize(control, ("diffusion",))["diffusion"].values()
        h0p, h1p = homology.summarize(perturbed, ("diffusion",))["diffusion"].values()
        fig, (ax1, ax2) = plotting.plt.subplots(1, 2, figsize=(7, 3.4), sharex=True, sharey=True)
        plotting.persistence_diagram(ax1, h0c, h1c, f"{cell_line} control")
        plotting.persistence_diagram(ax2, h0p, h1p, f"{cell_line} {config.symbol(group)}")
        name = config.symbol(group).replace(". ", "_")      # "pos. control" -> "pos_control"
        plotting.save(fig, out / "diagrams" / f"{cell_line}_{name}.png")


def main(repeats, out, n_pcs=None, details=False):
    out = out / config.representation(n_pcs)
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(cl, g, d, n_pcs) for d in range(repeats) for cl, g in GROUPS]
    with Pool(8) as pool:
        draws = pd.DataFrame(pool.map(run, tasks, chunksize=1))
    if details:
        detail_dir = out / "details"
        detail_dir.mkdir(exist_ok=True)
        draws.to_csv(detail_dir / "real_draws.csv", index=False)
        save_diagrams(detail_dir, n_pcs)
    table = summarise(draws)
    table["representation"] = config.representation(n_pcs)
    table["n_draws"] = repeats
    table.to_csv(out / "real.csv", index=False)

    order = list(dict.fromkeys(zip(table.cell_line, table.group)))
    detect = table.pivot_table(index=["cell_line", "group"], columns="method",
                               values="detect_frac", sort=False).reindex(order)[twosample.METHODS]
    q = table.pivot_table(index=["cell_line", "group"], columns="method",
                          values="q_primary", sort=False).reindex(order)[twosample.METHODS]
    fig, ax = plotting.plt.subplots(figsize=(7.5, 5.5))
    plotting.heatmap(ax, detect.values, [f"{cl}  {g}" for cl, g in order], twosample.METHODS,
                     "Real knockdowns: % of draws with p < 0.05   (* BH q < 0.05 on primary draw)",
                     marks=np.nan_to_num(q.values, nan=1) < 0.05)
    plotting.save(fig, out / "real.png")
    save_metric_h1_figure(out, "rpe1", "ENSG00000146007", 0, n_pcs)  # ZMAT2
    save_metric_h1_figure(out, "rpe1", "ENSG00000119203", 0, n_pcs)  # CPSF3
    print(detect.round(2).to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repeats", type=int, nargs="?", default=15)
    parser.add_argument("--output", type=Path, default=config.RESULTS)
    config.add_representation_option(parser)
    parser.add_argument("--details", action="store_true", help="Also save individual draws and diagrams.")
    args = parser.parse_args()
    t = time.time()
    main(args.repeats, args.output, args.n_pcs, args.details)
    print(f"{time.time() - t:.0f}s")

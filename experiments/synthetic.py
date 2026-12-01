"""Synthetic detection rates for each two-sample statistic."""
import argparse
import json
import time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

import config
from topoperturb import twosample

N, SEED = config.N_CELLS, config.SEED
SIGMAS = [0.1, 0.2, 0.3, 0.5]

# condition -> (family, what-changed); order fixes the figure rows and the seeds
CONDITIONS = {
    "null": ("geometry", "nothing"),
    "translation": ("geometry", "mean"),
    "scaling": ("geometry", "scale"),
    "anisotropy": ("geometry", "covariance shape"),
    "heavy_tails": ("geometry", "tails (non-Gaussian)"),
    "partial_kd": ("heterogeneity", "mixture"),
    "ring": ("topology", "loop (H1)"),
    "bimodal": ("topology", "two clusters (H0)"),
    **{f"ring_noise_{s}": ("topology", "loop (H1)") for s in SIGMAS},
}


def participation_ratio(values):
    return values.sum() ** 2 / (values ** 2).sum()


def sharpen(values, target_pr):
    weights = values / values.max()
    upper = 5.0
    while participation_ratio(weights ** upper) > target_pr:
        upper *= 2
        if upper > 1024:
            raise ValueError("Cannot reach the target anisotropy for this spectrum")
    power = brentq(lambda g: participation_ratio(weights ** g) - target_pr, 1.0, upper)
    out = weights ** power
    return out * values.sum() / out.sum()


@lru_cache(maxsize=None)
def benchmark_parameters(n_pcs):
    meta = json.loads(config.cloud_path("k562", n_pcs).with_suffix(".json").read_text())
    spectrum = meta["control_spectrum"]
    variances = np.maximum(spectrum["eigenvalues"], 0)
    if len(variances) < 2:
        raise ValueError("The ring benchmark requires at least two dimensions")
    effective_dim = participation_ratio(variances)
    target = 10.0 if effective_dim > 10 else (1 + effective_dim) / 2
    return variances, sharpen(variances, target), spectrum["median_centroid_shift"]


def gaussian(rng, variances, n=N):
    return rng.normal(size=(n, len(variances))) * np.sqrt(variances)


def make(condition, rng, n_pcs=None):
    variances, anisotropic, shift = benchmark_parameters(n_pcs)
    dim = len(variances)
    if condition.startswith("ring_noise_"):
        sigma = float(condition.split("_")[-1])
        angle = rng.uniform(0, 2 * np.pi, N)
        perturbed = rng.normal(scale=sigma, size=(N, dim))
        perturbed[:, 0] += np.cos(angle)
        perturbed[:, 1] += np.sin(angle)
        base = np.full(dim, sigma ** 2)
        base[:2] += 0.5
        return gaussian(rng, base), perturbed
    control = gaussian(rng, variances)
    if condition == "null":
        perturbed = gaussian(rng, variances)
    elif condition == "translation":
        direction = rng.normal(size=dim)
        perturbed = gaussian(rng, variances) + shift * direction / np.linalg.norm(direction)
    elif condition == "scaling":
        perturbed = 1.3 * gaussian(rng, variances)
    elif condition == "anisotropy":
        perturbed = gaussian(rng, anisotropic)
    elif condition == "heavy_tails":
        df = 5
        weight = rng.chisquare(df, N) / df
        perturbed = gaussian(rng, variances) * np.sqrt((df - 2) / df) / np.sqrt(weight)[:, None]
    elif condition == "ring":
        angle = rng.uniform(0, 2 * np.pi, N)
        perturbed = gaussian(rng, variances)
        perturbed[:, 0] = np.sqrt(2 * variances[0]) * np.cos(angle)
        perturbed[:, 1] = np.sqrt(2 * variances[1]) * np.sin(angle)
    elif condition == "bimodal":
        gap = 0.9 * np.sqrt(variances[0])
        perturbed = gaussian(rng, variances)
        perturbed[:, 0] = rng.choice([-gap, gap], N) + rng.normal(scale=np.sqrt(variances[0] - gap ** 2), size=N)
    elif condition == "partial_kd":
        direction = rng.normal(size=dim)
        perturbed = gaussian(rng, variances)
        perturbed[: int(0.7 * N)] += shift * direction / np.linalg.norm(direction)
    return control, perturbed


def run(task):
    index, condition, rep, n_pcs = task
    rng = np.random.default_rng([SEED, index, rep])
    control, perturbed = make(condition, rng, n_pcs)
    return {"condition": condition, "rep": rep, **twosample.compare(control, perturbed, rng)}


def summarise(draws):
    rows = []
    for condition, (family, changed) in CONDITIONS.items():
        subset = draws[draws.condition == condition]
        for method in twosample.METHODS:
            k = int((subset[f"p_{method}"] < 0.05).sum())
            lo, hi = twosample.wilson_interval(k, len(subset))
            rows.append({"condition": condition, "family": family, "changed": changed,
                         "method": method, "detection_rate": k / len(subset),
                         "ci_low": lo, "ci_high": hi, "n_reps": len(subset)})
    return pd.DataFrame(rows)


def main(repeats, out, n_pcs=None):
    benchmark_parameters(n_pcs)
    out = out / config.representation(n_pcs)
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(i, c, r, n_pcs) for i, c in enumerate(CONDITIONS) for r in range(repeats)]
    with Pool(8) as pool:
        draws = pd.DataFrame(pool.map(run, tasks, chunksize=1))
    table = summarise(draws)
    table["representation"] = config.representation(n_pcs)
    table.to_csv(out / "synthetic.csv", index=False)

    matrix = table.pivot(index="condition", columns="method", values="detection_rate")
    matrix = matrix.loc[list(CONDITIONS), twosample.METHODS]
    print(matrix.round(2).to_string())

    # Keep PNG aligned with this CSV (same condition order / genes or PCs label)
    from topoperturb import plotting
    label_map = {c: f"{c} ({changed})" for c, (_fam, changed) in CONDITIONS.items()}
    fig, ax = plotting.plt.subplots(figsize=(7.5, 5.8))
    plotting.heatmap(
        ax, matrix.values, [label_map[c] for c in CONDITIONS], twosample.METHODS,
        f"Synthetic benchmark: % of replicates with p < 0.05  ({config.representation(n_pcs)})",
    )
    plotting.save(fig, out / "synthetic.png")
    plotting.plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repeats", type=int, nargs="?", default=40)
    parser.add_argument("--output", type=Path, default=config.RESULTS)
    config.add_representation_option(parser)
    args = parser.parse_args()
    t = time.time()
    main(args.repeats, args.output, args.n_pcs)
    print(f"{time.time() - t:.0f}s")

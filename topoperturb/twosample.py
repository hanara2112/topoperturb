"""Compare two cell populations using label permutations."""
import numpy as np
from scipy.spatial.distance import cdist, pdist

from . import homology

P_PERM = 199      # label shuffles; p-value resolution is 1 / (P_PERM + 1)

# Each persistent-homology feature is one (representation, dimension) pair.
PH_FEATURES = [("euclidean", "H0"), ("euclidean", "H1"),
               ("diffusion", "H1"), ("effres", "H1")]
PH_NAMES = [f"{rep}_{dim}" for rep, dim in PH_FEATURES]
METHODS = ["energy", "covariance"] + PH_NAMES


def energy_distance(A, B):
    return 2 * cdist(A, B).mean() - pdist(A).mean() - pdist(B).mean()


def cov_frobenius(A, B):
    return float(np.linalg.norm(np.cov(A.T) - np.cov(B.T)))


def ph_statistics(A, B):
    sA, sB = homology.summarize(A), homology.summarize(B)
    return {f"{rep}_{dim}": homology.diagram_distance(sA[rep][dim], sB[rep][dim])
            for rep, dim in PH_FEATURES}


def all_statistics(A, B):
    return {"energy": energy_distance(A, B), "covariance": cov_frobenius(A, B),
            **ph_statistics(A, B)}


def wilson_interval(k, n, z=1.96):
    if n == 0:
        return 0.0, 1.0
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def permutation_test(statistics, A, B, rng, n=P_PERM):
    """Shared shuffles → {name: (p, observed)}."""
    observed = statistics(A, B)
    for name, value in observed.items():
        if not np.isfinite(value):
            raise ValueError(f"Non-finite observed statistic: {name}")
    pool, n_a = np.vstack([A, B]), len(A)
    exceed = dict.fromkeys(observed, 0)
    for _ in range(n):
        order = rng.permutation(len(pool))
        values = statistics(pool[order[:n_a]], pool[order[n_a:]])
        for name in observed:
            value = values[name]
            if not np.isfinite(value):
                raise ValueError(f"Non-finite permuted statistic: {name}")
            exceed[name] += value >= observed[name]
    return {name: ((1 + exceed[name]) / (1 + n), observed[name]) for name in observed}


def compare(A, B, rng):
    """Flat dict with p_* and obs_* for each method."""
    row = {}
    for name, (p, obs) in permutation_test(all_statistics, A, B, rng).items():
        row[f"p_{name}"], row[f"obs_{name}"] = p, obs
    return row

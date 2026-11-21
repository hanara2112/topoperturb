"""Measure connected components (H0) and loops (H1) in point clouds."""
import numpy as np
from persim import wasserstein
from ripser import ripser
from scipy.spatial.distance import pdist, squareform

from . import distances

REPRESENTATIONS = ("euclidean", "diffusion", "effres")


def representation(P, name):
    """Distance matrix scaled to mean off-diagonal 1."""
    if name == "euclidean":
        D = squareform(pdist(P))
    elif name == "diffusion":
        D = distances.diffusion_distance(P)
    elif name == "effres":
        D = distances.effective_resistance(P)
    else:
        raise ValueError(f"unknown representation {name!r}")
    scale = squareform(D, checks=False).mean()
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError(f"Cannot scale {name} distances with mean {scale}")
    return D / scale


def diagrams(D):
    """Finite H0 bars and all H1 bars (Vietoris–Rips)."""
    h0, h1 = ripser(D, maxdim=1, distance_matrix=True)["dgms"]
    return h0[np.isfinite(h0[:, 1])], h1


def diagram_distance(a, b):
    """1-Wasserstein distance between diagrams."""
    return float(wasserstein(a, b))


def lifetimes(diagram):
    """Lifetimes, longest first."""
    return np.sort(diagram[:, 1] - diagram[:, 0])[::-1]


def leading_h1(P, rep="diffusion"):
    """Longest H1 lifetime (0 if none)."""
    life = lifetimes(diagrams(representation(P, rep))[1])
    return float(life[0]) if len(life) else 0.0


def summarize(P, reps=REPRESENTATIONS):
    """{rep: {H0, H1}} for each distance."""
    out = {}
    for name in reps:
        h0, h1 = diagrams(representation(P, name))
        out[name] = {"H0": h0, "H1": h1}
    return out

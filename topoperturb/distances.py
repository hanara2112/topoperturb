"""Compute spectral distances on a symmetric nearest-neighbour graph."""
import numpy as np
from scipy.linalg import pinvh
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import pdist, squareform
from sklearn.neighbors import kneighbors_graph

K_NN = 15        # neighbours in the graph
T_DIFF = 8       # diffusion time (random-walk steps)


def knn_graph(P, k=K_NN):
    """Symmetric k-NN adjacency; error if disconnected."""
    A = kneighbors_graph(P, k, include_self=False).toarray()
    A = np.maximum(A, A.T)
    if connected_components(A, directed=False)[0] != 1:
        raise ValueError(f"the {k}-NN graph is disconnected; spectral distances need one component")
    return A


def effective_resistance(P, k=K_NN):
    """Corrected effective resistance (Damrich et al., Eq. 69)."""
    A = knn_graph(P, k)
    deg = A.sum(1)
    laplacian = np.diag(deg) - A
    Lp = pinvh(laplacian)  # drops the constant mode of a connected Laplacian
    diag = np.diag(Lp)
    R = diag[:, None] + diag[None, :] - 2 * Lp
    R = R - 1 / deg[:, None] - 1 / deg[None, :] + 2 * A / np.outer(deg, deg)
    np.fill_diagonal(R, 0)
    return R


def diffusion_distance(P, k=K_NN, t=T_DIFF):
    """Pairwise diffusion distance after t random-walk steps."""
    A = knn_graph(P, k)
    s = 1 / np.sqrt(A.sum(1))
    values, vectors = np.linalg.eigh(s[:, None] * A * s[None, :])
    values, vectors = values[::-1], vectors[:, ::-1]  # eigenvalue 1 first
    coords = (s[:, None] * vectors)[:, 1:] * values[1:] ** t
    return squareform(pdist(coords))

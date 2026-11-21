"""Knockdown vs control comparisons with persistent homology."""
import warnings

# NumPy 2 + Accelerate can set spurious matmul flags; results are unaffected.
warnings.filterwarnings("ignore", r".* encountered in matmul", RuntimeWarning)

from . import data, distances, homology, plotting, twosample  # noqa: E402

__all__ = ["data", "distances", "homology", "plotting", "twosample"]

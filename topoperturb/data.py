"""Load prepared CausalBench expression profiles and optionally fit PCA."""
import gzip
import hashlib
import json
import shutil
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

# Pinned CausalBench revision + checksums.
REPO = "huggingbahl21/causalbench"
REVISION = "068c7902f1740b8d653033c3decfed2c7156fa3d"
SHA256 = {
    "k562": "455024efc9f40b877f7f9c1d55f9eaaf957c7995c6289ffbcd65251fc856fee5",
    "rpe1": "6ddd100eff9dbcab65ff94b662a87e9eb50de6401b5242c0f0108692c92cc408",
}
CONTROL = "non-targeting"
CACHE = Path(__file__).resolve().parents[1] / "data" / "cache"


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(cell_line, cache=CACHE):
    """Return the checksum-verified table, downloading it if needed."""
    cache.mkdir(parents=True, exist_ok=True)
    name = f"causalbench_{cell_line}.tsv.gz"
    path = cache / name
    if not path.exists():
        url = f"https://huggingface.co/datasets/{REPO}/resolve/{REVISION}/data/prepared/{name}"
        partial = path.with_suffix(path.suffix + ".part")
        with urlopen(url, timeout=120) as response, partial.open("wb") as out:
            shutil.copyfileobj(response, out)
        if sha256(partial) != SHA256[cell_line]:
            partial.unlink()
            raise ValueError(f"Downloaded {name} does not match the pinned checksum")
        partial.replace(path)
    if sha256(path) != SHA256[cell_line]:
        raise ValueError(f"Cached {name} does not match the pinned checksum")
    return path


def gene_columns(path):
    with gzip.open(path, "rt") as handle:
        names = handle.readline().rstrip("\r\n").split("\t")
    if len(names) < 2 or names[-1] != "intervention" or len(set(names)) != len(names):
        raise ValueError("Expected unique gene columns followed by 'intervention'")
    return names[:-1]


def _chunks(path, genes):
    types = {gene: np.float32 for gene in genes}
    types["intervention"] = "string"
    return pd.read_csv(path, sep="\t", compression="gzip", dtype=types, chunksize=10_000)


def select_cells(path, targets, min_cells=150, min_controls=300):
    """Expression matrix, labels, and source rows for controls + targets."""
    genes = gene_columns(path)
    targets = list(dict.fromkeys(targets))
    keep = set(targets) | {CONTROL}
    counts, blocks, labels, rows = Counter(), [], [], []
    for chunk in _chunks(path, genes):
        if chunk.intervention.isna().any() or chunk.intervention.str.strip().eq("").any():
            raise ValueError("Missing intervention label")
        X = chunk[genes].to_numpy()
        if not np.isfinite(X).all() or (X < 0).any():
            raise ValueError("Prepared expression must be finite and non-negative")
        counts.update(chunk.intervention.tolist())
        mask = chunk.intervention.isin(keep)
        if not mask.any():
            continue
        blocks.append(X[mask])
        labels.extend(chunk.intervention[mask].tolist())
        rows.extend(chunk.index[mask].tolist())
    if counts[CONTROL] < min_controls:
        raise ValueError(f"Need {min_controls} controls; found {counts[CONTROL]}")
    for gene in targets:
        if gene in {CONTROL, "excluded"} or counts.get(gene, 0) < min_cells:
            raise ValueError(f"Target {gene}: needs >= {min_cells} cells; found {counts.get(gene, 0)}")
    return np.concatenate(blocks), np.asarray(labels), np.asarray(rows, dtype=np.int64)


def reference_split(labels, frac=0.5, seed=42, min_testing=300):
    """Mask of controls reserved for PCA (≥ min_testing left for tests)."""
    control_idx = np.flatnonzero(labels == CONTROL)
    n_reference = int(round(frac * len(control_idx)))
    if len(control_idx) - n_reference < min_testing:
        raise ValueError(f"Reserving {n_reference} of {len(control_idx)} controls for the PCA "
                         f"leaves fewer than {min_testing} for testing")
    rng = np.random.default_rng([seed, 101])
    mask = np.zeros(len(labels), dtype=bool)
    mask[rng.choice(control_idx, n_reference, replace=False)] = True
    return mask


def testing_controls(labels, reference):
    """Control indices not used in the PCA fit."""
    return np.flatnonzero((labels == CONTROL) & ~np.asarray(reference, dtype=bool))


def embed(X, reference, n_pcs=30, seed=42):
    """PCA on reference cells; transform all cells."""
    fit_idx = np.flatnonzero(reference)
    variable = X[fit_idx].var(axis=0) > 0  # drop constant genes
    pca = PCA(n_components=n_pcs, svd_solver="randomized", random_state=seed)
    pca.fit(X[np.ix_(fit_idx, np.flatnonzero(variable))])
    Z = pca.transform(X[:, variable]).astype(np.float64)
    if not np.isfinite(Z).all():
        raise ValueError("PCA produced non-finite coordinates")
    return Z, pca


def control_spectrum(Z, labels, reference):
    """Testing-control eigenvalues and median perturbation centroid shift."""
    control = Z[testing_controls(labels, reference)]
    eigenvalues = np.sort(np.linalg.eigvalsh(np.cov(control.T)))[::-1]
    shifts = [np.linalg.norm(Z[labels == g].mean(0) - control.mean(0))
              for g in sorted(set(labels)) if g != CONTROL]
    return {"eigenvalues": eigenvalues.tolist(),
            "participation_ratio": float(eigenvalues.sum() ** 2 / (eigenvalues ** 2).sum()),
            "top2_var_frac": float(eigenvalues[:2].sum() / eigenvalues.sum()),
            "median_centroid_shift": float(np.median(shifts)) if shifts else 0.0}


def save_clouds(path, Z, labels, rows, meta, reference):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, Z=Z, labels=labels, source_rows=rows,
                        pca_reference=np.asarray(reference, dtype=bool))
    path.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")


def load_clouds(path):
    """((Z, labels, rows, pca_mask), meta)."""
    path = Path(path)
    with np.load(path, allow_pickle=False) as z:
        clouds = z["Z"], z["labels"].astype(str), z["source_rows"], z["pca_reference"]
    return clouds, json.loads(path.with_suffix(".json").read_text())

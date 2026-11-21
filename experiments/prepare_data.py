"""Prepare cell expression profiles, optionally projected onto control-fitted PCs."""
import argparse

import numpy as np
import pandas as pd

import config
from topoperturb import data


def prepare(cell_line, n_pcs):
    targets = config.TARGETS[cell_line]
    path = data.fetch(cell_line)
    X, labels, rows = data.select_cells(path, targets)
    reference = np.zeros(len(labels), dtype=bool)
    Z = X
    genes = data.gene_columns(path)
    projection = {}
    if n_pcs is not None:
        reference = data.reference_split(labels, seed=config.SEED)
        Z, pca = data.embed(X, reference, n_pcs=n_pcs, seed=config.SEED)
        projection["explained_variance_ratio"] = pca.explained_variance_ratio_.tolist()
    spectrum = data.control_spectrum(Z, labels, reference)
    meta = {"cell_line": cell_line,
            "source": f"huggingface.co/datasets/{data.REPO} @ {data.REVISION}",
            "sha256": data.SHA256[cell_line],
            "n_cells": len(Z), "n_genes": X.shape[1],
            "targets": {g: config.symbol(g) for g in targets},
            "n_pcs": n_pcs,
            "n_reference_controls": int(reference.sum()),
            "n_testing_controls": int(data.testing_controls(labels, reference).size),
            "representation": config.representation(n_pcs), "input_genes": genes, **projection,
            "control_spectrum": spectrum,
            "provenance": "prepared CausalBench (log1p, efficacy-filtered); labels only, no batch"}
    meta["group_counts"] = pd.Series(labels).value_counts().to_dict()
    output = config.cloud_path(cell_line, n_pcs)
    data.save_clouds(output, Z, labels, rows, meta, reference)
    print(f"{cell_line}: {len(Z)} cells, {Z.shape[1]} coordinates -> {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cell-line", choices=["k562", "rpe1"], help="default: both")
    config.add_representation_option(parser)
    args = parser.parse_args()
    for cell_line in ([args.cell_line] if args.cell_line else config.TARGETS):
        prepare(cell_line, args.n_pcs)

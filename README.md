# TopoPerturb

We compare knockdown cells to non-targeting controls on CausalBench K562 and RPE1.  
We look at persistence diagrams under three distances (Euclidean, diffusion, corrected effective resistance), and we also run energy distance and a covariance difference as simple baselines.

[Data](docs/DATA.md) · [Methods](docs/METHODS.md) · [Results](docs/RESULTS.md)

## Run

Python 3.9+, from the repo root:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[verify]"
python experiments/verify_methods.py
python experiments/run_pipeline.py
```

Default run uses all genes and writes to [results/genes/](results/genes/).  
For a PCA version: add `--n-pcs 30` ([older 30-PC notes](results/archive/RESULTS_30PC.md)).

## References

- Replogle et al. (2022). Perturb-seq screens. [Cell](https://doi.org/10.1016/j.cell.2022.05.013)
- Chevalley et al. (2025). CausalBench tables. [Communications Biology](https://doi.org/10.1038/s42003-025-07764-y)
- Damrich, Berens and Kobak (2024). Diffusion and corrected effective resistance for PH. [NeurIPS](https://proceedings.neurips.cc/paper_files/paper/2024/hash/4a32a646254d2e37fc74a38d65796552-Abstract-Conference.html) · [code](https://github.com/berenslab/eff-ph/tree/neurips2024)
- Peidli et al. (2024). Energy distance for single-cell perturbations. [Nature Methods](https://doi.org/10.1038/s41592-023-02144-y)
- Bauer (2021). Ripser (`ripser`). [JACT](https://doi.org/10.1007/s41468-021-00071-5)
- Benjamini and Hochberg (1995). FDR across knockdowns within cell line × method. [JRSS-B](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

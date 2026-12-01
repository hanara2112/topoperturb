# TopoPerturb

We compared gene-knockdown cells to controls on CausalBench Perturb-seq (K562, RPE1) using standard two-sample tests (energy distance, covariance) and persistent homology under Euclidean, diffusion, and effective-resistance distances.

On 12 knockdown genes, energy distance rejects almost everything; diffusion \(H_1\) rejects only RPE1 ZMAT2 and CPSF3, and Euclidean \(H_1\) rejects neither. Control-vs-control checks stay near the expected false-positive rate, and synthetic rings vs heavy tails show that an \(H_1\) hit can come from non-loop geometry too. Distance choice changes which topological differences we see, but a significant diagram difference alone is not evidence of a biological cycle.

A real next step is a topology-specific test: nulls or summaries that match mean, covariance, and density.

Details: [`docs/DATA.md`](docs/DATA.md), [`docs/METHODS.md`](docs/METHODS.md), [`docs/RESULTS.md`](docs/RESULTS.md).  
Data tables download from Hugging Face ([`huggingbahl21/causalbench`](https://huggingface.co/datasets/huggingbahl21/causalbench)) on first run. Python >= 3.9.

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[verify]"
python experiments/verify_methods.py
python experiments/run_pipeline.py
```

Outputs go to [`results/genes/`](results/genes/).

## References

- Replogle et al. (2022). Perturb-seq screens. [Cell](https://doi.org/10.1016/j.cell.2022.05.013)
- Chevalley et al. (2025). CausalBench. [Communications Biology](https://doi.org/10.1038/s42003-025-07764-y)
- Peidli et al. (2024). Energy distance for single-cell perturbations. [Nature Methods](https://doi.org/10.1038/s41592-023-02144-y)
- Damrich, Berens & Kobak (2024). Diffusion and corrected effective resistance for PH. [NeurIPS](https://proceedings.neurips.cc/paper_files/paper/2024/hash/4a32a646254d2e37fc74a38d65796552-Abstract-Conference.html)

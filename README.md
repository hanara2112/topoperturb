# TopoPerturb

We compared gene-knockdown cells to controls on CausalBench Perturb-seq (K562, RPE1) using standard two-sample tests (energy distance, covariance) and persistent homology under Euclidean, diffusion, and effective-resistance distances.

On 12 knockdown genes, energy distance rejects almost everything; diffusion \(H_1\) rejects only RPE1 ZMAT2 and CPSF3, and Euclidean \(H_1\) rejects neither. Control-vs-control checks stay near the expected false-positive rate, and synthetic rings vs heavy tails show that an \(H_1\) hit can come from non-loop geometry too. Distance choice changes which topological differences we see, but a significant diagram difference alone is not evidence of a biological cycle.

A real next step is a topology-specific test: nulls or summaries that match mean, covariance, and density.

Details: [`docs/DATA.md`](docs/DATA.md), [`docs/METHODS.md`](docs/METHODS.md), [`docs/RESULTS.md`](docs/RESULTS.md).  
Data tables download from Hugging Face on first run. Python >= 3.9.

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[verify]"
python experiments/verify_methods.py
python experiments/run_pipeline.py
```

Outputs go to [`results/genes/`](results/genes/).

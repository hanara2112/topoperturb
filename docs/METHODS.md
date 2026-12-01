# Methods

How we turn the selected cells in [DATA.md](DATA.md) into tests.  
Cohorts, gene IDs, and table provenance live there — not here.

## Questions

1. **Distributional:** for a selected knockdown, do 150 knockdown cells differ from 150 non-targeting controls from the same line under energy distance or a covariance difference?
2. **Topological:** on the same cells, do persistence diagrams ($H_0$ / $H_1$) under Euclidean, diffusion, or corrected effective-resistance distance differ by 1-Wasserstein?

K562 and RPE1 are never mixed in one comparison.

## Sampling

For each selected knockdown ([DATA.md](DATA.md)):

- draw **150** knockdown cells and **150** controls from that line (`N_CELLS` in [`config.py`](../experiments/config.py))
- run all six statistics below on **those same cells**
- repeat the draw **15** times; **draw 0** is primary

Code: [twosample.py](../topoperturb/twosample.py) · [distances.py](../topoperturb/distances.py) · [homology.py](../topoperturb/homology.py) · [knockdowns.py](../experiments/knockdowns.py)

## 1. Two baselines (no topology)

- **Energy distance** (Peidli et al. / scPerturb): between-group vs within-group distances.
- **Covariance difference:** Frobenius norm of (knockdown sample covariance − control sample covariance).

Both use the expression coordinates directly (default: all prepared genes; optional `--n-pcs`).

## 2. Distances inside each group (for persistent homology)

One distance matrix on the 150 knockdown cells, one on the 150 controls.

- **Euclidean:** ordinary distance in expression space.
- **Diffusion** and **corrected effective resistance:** following Damrich et al., connect cells if either is among the other’s 15 nearest neighbours; diffusion uses 8 random-walk steps; corrected effective resistance uses the same graph as a network.

Scale each matrix so its mean off-diagonal entry is 1 (same average distance scale in both groups).

## 3. Persistence diagrams

Vietoris–Rips (Ripser) on each scaled matrix.

- $H_0$: components; $H_1$: loops.
- Compare diagrams with **1-Wasserstein** (features may match the diagonal).

We report: Euclidean $H_0$, Euclidean $H_1$, diffusion $H_1$, corrected effective-resistance $H_1$, plus energy and covariance → **six tests per draw**.

## 4. Pipeline

```text
same 150 + 150 cells
  ├─ energy
  ├─ covariance difference
  └─ distance (Euclidean / diffusion / eff. res.)
        → scale mean off-diagonal to 1
        → Vietoris–Rips → H0 / H1
        → 1-Wasserstein between groups
              ↓
        shuffle labels 199 times (same shuffles for all six tests)
              ↓
        p = (b + 1) / 200
```

$b$ = number of shuffles with statistic ≥ the observed value.

## 5. Multiple testing

Within each cell line and each method, Benjamini–Hochberg on **draw-0** p-values across selected knockdowns.  
Leave out the RPE1 positive control and control-vs-control rows.  
Also count how often unadjusted $p < 0.05$ across the 15 draws.

## 6. Checks before real knockdowns

**Synthetic** ([synthetic.py](../experiments/synthetic.py))  
12 known changes (mean shift, scaling, heavy tails, rings, …), 40 replicates each, in 622 dimensions. Main Gaussian variances from the K562 control spectrum. Shows which tests reject under which change.

**Control vs control** ([calibration.py](../experiments/calibration.py))  
Two disjoint real control groups at 75, 100, and 150 cells; 200 repeats per size and line. With 199 shuffles and $p < 0.05$, 9 of 200 ranks reject → **4.5%** reference rate. Rates near that on real controls support a sane false-alarm level.

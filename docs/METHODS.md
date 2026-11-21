# Methods

This note follows the order of the pipeline.  
For every comparison we take **150 knockdown cells** and **150 non-targeting controls** from the same cell line ([DATA.md](DATA.md)).  
All six statistics below use the **same** cells. For the persistent-homology tests, the only change is how we measure distance inside each group.

Code: [twosample.py](../topoperturb/twosample.py) · [distances.py](../topoperturb/distances.py) · [homology.py](../topoperturb/homology.py) · [knockdowns.py](../experiments/knockdowns.py)

## 1. Two simple baselines (no topology)

We first check whether the two groups differ in a plain way.

- **Energy distance** (Peidli et al. / scPerturb): compares average between-group distances with average within-group distances.
- **Covariance difference**: Frobenius norm of (sample covariance of knockdown − sample covariance of control). This reacts to changes in variance and how genes covary.

Both use the expression coordinates directly.

## 2. Distances inside each group (for persistent homology)

We build a distance matrix for the 150 knockdown cells, and another for the 150 controls.

- **Euclidean**: ordinary distance in expression space.
- **Diffusion** and **corrected effective resistance**: following Damrich et al., we join two cells if either is among the other’s 15 nearest neighbours. Diffusion uses 8 steps of a random walk on that graph. Corrected effective resistance uses the same graph as an electrical network.

We then divide each distance matrix by its mean off-diagonal value so both groups have the same average distance scale.

## 3. Persistence diagrams

On each scaled distance matrix we run a Vietoris–Rips filtration with Ripser.

- **H0** tracks connected components as the distance threshold grows.
- **H1** tracks loops.

Each feature is a point (birth, death). Lifetime = death − birth.  
We compare two diagrams with the **1-Wasserstein** distance (features may match the diagonal).

We run:

- Euclidean H0 and Euclidean H1  
- diffusion H1  
- corrected effective-resistance H1  

Together with energy and covariance, that is **six tests per draw**.

## 4. How the pipeline fits together

```text
same 150 + 150 cells
  ├─ energy
  ├─ covariance difference
  └─ distance inside each group (Euclidean / diffusion / eff. res.)
        → scale mean off-diagonal to 1
        → Vietoris–Rips → H0 / H1 diagrams
        → 1-Wasserstein between the two groups
              ↓
        shuffle labels 199 times (same shuffles for all six tests)
              ↓
        p = (b + 1) / 200
```

Here *b* is how many shuffled runs were at least as large as the real statistic.

## 5. Repeats and multiple testing

We repeat the random cell draw **15 times** per knockdown.  
**Draw 0** is the primary test, reported with a corrected p-value.  
Within each cell line and each method, we adjust the primary p-values across knockdowns with Benjamini–Hochberg, leaving out the positive control and the control-vs-control rows.  
We also count how often the unadjusted p-value is below 0.05 across the 15 draws.

## 6. Two checks before the real knockdowns

**Synthetic clouds** ([synthetic.py](../experiments/synthetic.py))  
We make 12 known changes (mean shift, scaling, heavy tails, rings, …), 40 times each, in 622 dimensions.  
The main Gaussian variances come from the K562 control spectrum.  
This shows which tests reject under which kind of change.

**Control vs control** ([calibration.py](../experiments/calibration.py))  
We compare two disjoint groups of real controls at 75, 100, and 150 cells, 200 times per size and cell line.  
With 199 shuffles and a strict p < 0.05 cutoff, 9 of 200 possible ranks count as a rejection, so the reference rate is 4.5%.  
If the methods sit near that rate on real controls, the false-alarm level looks reasonable.

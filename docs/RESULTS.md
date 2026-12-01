# Results

These numbers are from the default run that uses all genes in each panel.  
Files: [results/genes/](../results/genes/).

We report results in the same order as the experiment: calibration → synthetic → real knockdowns → one diagram figure.

## 1. Control vs control (false alarms)

We ran 1,200 control-vs-control draws. Across six methods that is 7,200 tests.  
**312** of them rejected (4.33%).  
By method, cell line, and sample size the rate sat between **2.0%** and **7.5%**.  
That is close to the 4.5% reference from the permutation setup.  
Table: [calibration.csv](../results/genes/calibration.csv)

## 2. Synthetic checks (what diffusion H1 can see)

On the ring placed in a background that matches K562 control variances, diffusion H1 rejected in **8 / 40** replicates.  
On a clean ring with small noise (σ = 0.1), it rejected in **40 / 40**.  
On heavy-tailed samples with no ring, it also rejected in **40 / 40**.  

So a diagram difference can come from a ring when the background is quiet, and it can also come from heavy tails alone.  
Table: [synthetic.csv](../results/genes/synthetic.csv)

## 3. Real knockdowns

Full numbers: [real.csv](../results/genes/real.csv)

**Energy distance**  
- K562: all eight knockdowns on the primary draw after BH, and in every one of the 15 draws.  
- RPE1: ZMAT2, CPSF3, and GFM1 on the primary draw after BH.

**Covariance** (primary draw, BH): K562 RPL21 and POLR2B.  
**Euclidean H0** (primary draw, BH): K562 POLR2B.

**Diffusion H1** (primary draw, BH across genes in that line): only **RPE1 ZMAT2** and **RPE1 CPSF3** (both 15/15 draws, primary q = 0.02).  
**Euclidean H1** did not call those two after the same correction.  
Energy also rejected both.

We do not read the diagrams as a biological “cycle.”  
Each draw resamples from a small pool (192 ZMAT2 cells, 173 CPSF3 cells), so the 15 draws are not independent biological replicates.

### Heatmap

Shade = fraction of draws with unadjusted p < 0.05.  
Star = primary-draw BH q < 0.05.

![Knockdown heatmap](../results/genes/real.png)

## 4. ZMAT2 diagrams (draw 0)

We plotted the same 150 control cells and the same 150 ZMAT2 cells under Euclidean and under diffusion.

| Distance | Control H1 features | ZMAT2 H1 features | Longest lifetime |
|---|---:|---:|---|
| Euclidean | 0 | 5 (short) | — |
| Diffusion | 27 | 20 | control 0.404 vs ZMAT2 0.038 |

The diffusion diagram distance was 0.724. The single largest matching cost was about 39% of that. Several features moved, not only one bar.

![RPE1 ZMAT2 H1](../results/genes/rpe1_zmat2_h1.png)

### Extra figures (talk)

Calibration / synthetic PNGs must come from the **genes** CSVs
(`python experiments/remake_figures.py --copy-overleaf`), not `results/archive/`
(those titles say 30 PCs).

Extra talk figures: `python experiments/extra_figures.py --copy-overleaf` (primary draw only).

| Figure | File |
|---|---|
| CPSF3 Euclidean vs diffusion $H_1$ | [rpe1_cpsf3_h1.png](../results/genes/rpe1_cpsf3_h1.png) |
| Diff-$H_1$ $W_1$ vs permutation null | [rpe1_diff_h1_null.png](../results/genes/rpe1_diff_h1_null.png) |
| Diff-$H_1$ lifetime histograms | [rpe1_diff_h1_lifetimes.png](../results/genes/rpe1_diff_h1_lifetimes.png) |

Summary table: [extra_figures_summary.csv](../results/genes/extra_figures_summary.csv).

On draw 0, diffusion $H_1$ $W_1$ is 0.724 for both ZMAT2 ($p=0.005$) and CPSF3 ($p=0.010$).  
ZMAT2 shortens the longest bar (0.404 → 0.038); CPSF3 does not (0.325 → 0.397), so the CPSF3 signal is not a single-bar story.

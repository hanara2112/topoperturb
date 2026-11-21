# Earlier 30-PC results (archive)

Not the default genes run. Current write-up: `docs/RESULTS.md`. Numbers below match `results/archive/` for `--n-pcs 30` (150 cells/group, 199 permutations; PCA on reserved controls).

## 1. Data used

| Cell line | cells | genes | controls (PCA reference / testing) | perturbations |
|---|---|---|---|---|
| K562 | 13,534 | 622 | 10,691 (5,346 / 5,345) | 8 knockdowns |
| RPE1 | 13,899 | 383 | 11,485 (5,742 / 5,743) | 4 shared knockdowns + 1 positive control |

Cells per knockdown (`results/archive/data_summary.csv`):

- K562: NCBP2 765, CPSF3 575, ZMAT2 348, DLD 283, POLR2B 234, GFM1 230, POLRMT 208, RPL21 200.
- RPE1: GFM1 1,669, POLRMT 212, ZMAT2 192, CPSF3 173, positive control (ENSG00000174243) 168.

Our 30 PCs explain 15.1% (K562) and 20.9% (RPE1) of the variance. That sounds low, but
it is normal for sparse single-cell counts. The control eigenvalues flatten out after
about PC 10. In K562 they go 2.60, 1.55, 0.80 (PC 5), 0.38 (PC 10), 0.28 (PC 20),
0.25 (PC 30), 0.20 (PC 50). We also built 20- and 50-PC versions
(`results/archive/data_summary_{20,50}pc.csv`). Their participation ratio rises roughly linearly
with the number of PCs (K562: 10.8, 15.0, 24.4), but the median perturbation centroid
shift barely changes (K562: 1.74, 1.78, 1.86; RPE1: 2.98, 3.00, 3.05). This shows that median
centroid shifts are similar across the three spaces. Whether loop measurements
are stable requires comparing the diagrams on the same cell draws.

## 2. Calibration: do the tests hold 5%? (`results/archive/calibration.csv`)

We ran 200 control-vs-control draws for each cell line and each group size (75, 100,
150 cells), for 1,200 draws in total. Cells came only from the testing controls. There
were no missing p-values.

- Mean false-positive rate at p < 0.05: **0.042**, with a range of 0.015–0.075 over
  the 36 (cell line × size × method) rows.
- **0 of 36** rows have a Wilson interval that lies entirely above 0.05.
- 2 of 36 lie entirely below it. Both are RPE1 at n = 100 (euclidean_H0 and
  euclidean_H1, 0.015 each), so they are slightly conservative.
- Mean rate per method: energy 0.044, covariance 0.048, euclidean_H0 0.042,
  euclidean_H1 0.032, diffusion_H1 0.043, effres_H1 0.042.
- KS test of p-value uniformity: 1 of 36 rows has p < 0.05 (covariance, K562, n = 75,
  p = 0.034). Chance alone would give about 1.8.

![Calibration](calibration.png)

All six methods are calibrated in this representation. One caveat: all the draws come
from the same pool of control cells, so they are not independent. The Wilson intervals
therefore understate the true uncertainty and are best read as lower bounds.

## 3. Synthetic benchmark (`results/archive/synthetic.csv`)

Each of 12 conditions had 40 replicates (480 draws). The base cloud is a Gaussian with
the K562 control covariance. Each entry is the fraction of replicates with permutation
p < 0.05.

| Condition (what changed) | energy | covariance | euclidean_H0 | euclidean_H1 | diffusion_H1 | effres_H1 |
|---|---|---|---|---|---|---|
| null (nothing) | 0.05 | 0.02 | 0.00 | 0.00 | 0.08 | 0.05 |
| translation (mean) | **1.00** | 0.00 | 0.08 | 0.00 | 0.00 | 0.02 |
| scaling (scale) | **1.00** | **1.00** | 0.05 | 0.20 | 0.05 | 0.12 |
| anisotropy (covariance shape) | 0.02 | 0.50 | **0.98** | 0.57 | 0.05 | 0.38 |
| heavy_tails (tails) | 0.45 | 0.05 | **1.00** | **1.00** | 0.10 | 0.85 |
| partial_kd (70/30 mixture) | **1.00** | 0.12 | 0.05 | 0.00 | 0.05 | 0.00 |
| ring (loop) | 0.02 | 0.02 | 0.38 | 0.02 | **0.75** | **0.85** |
| bimodal (two clusters) | 0.02 | 0.02 | 0.10 | 0.05 | 0.30 | 0.18 |
| ring, noise 0.1 | 0.22 | 0.05 | 0.82 | 0.90 | **1.00** | **1.00** |
| ring, noise 0.2 | 0.08 | 0.05 | 0.30 | 0.02 | **1.00** | **1.00** |
| ring, noise 0.3 | 0.10 | 0.05 | 0.12 | 0.05 | **0.88** | 0.32 |
| ring, noise 0.5 | 0.08 | 0.05 | 0.02 | 0.05 | 0.08 | 0.05 |

![Synthetic benchmark](synthetic.png)

Spectral H1 picks up a ring that energy distance almost never sees (0.75 and 0.85 vs
0.02), and it ignores a pure shift in the mean that energy always detects (0.00 vs
1.00). That is the division of labour we hoped for. Diffusion H1 is also the more
specific of the two spectral features: it stays near 5% for scaling, anisotropy, heavy
tails and the partial knockdown. Euclidean PH does not, and effective-resistance H1
reacts to heavy tails (0.85) and partly to anisotropy (0.38). Both spectral features
handle ring noise up to 0.2, diffusion still works at 0.3, and both fail at 0.5.
Two clusters (bimodal) are hard for every method at this separation.

We therefore treat `diffusion_H1` as the main shape statistic and `effres_H1` as a
supporting one.

## 4. Real knockdowns (`results/archive/real.csv`, `results/archive/real_draws.csv`)

Each group got 15 draws of 150 control vs 150 perturbed cells (225 tests). Draw 0 is
the primary test, Benjamini–Hochberg corrected across the knockdowns within each cell
line. The positive control and the control-vs-control rows are left out of the
correction. Each entry is the fraction of the 15 draws with p < 0.05.

The draws are not independent replicates. Controls come from a pool of over 5,000
cells, but most knockdowns have only 168–348 cells (`results/archive/data_summary.csv`), so
each draw reuses most of the same knocked-down cells. A high fraction means a result
is robust to which cells are sampled, mostly on the control side.

| Cell line | group | energy | covariance | euclidean_H0 | euclidean_H1 | diffusion_H1 | effres_H1 |
|---|---|---|---|---|---|---|---|
| K562 | POLRMT | **1.00** | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| K562 | GFM1 | **1.00** | 0.00 | 0.07 | 0.00 | 0.00 | 0.00 |
| K562 | ZMAT2 | **1.00** | 0.33 | 0.00 | 0.00 | 0.00 | 0.00 |
| K562 | CPSF3 | **1.00** | 0.33 | 0.00 | 0.00 | 0.13 | 0.13 |
| K562 | RPL21 | **1.00** | **0.93** | 0.73 | 0.47 | 0.13 | 0.07 |
| K562 | POLR2B | **1.00** | **1.00** | 0.73 | 0.20 | 0.27 | 0.67 |
| K562 | DLD | **1.00** | 0.47 | 0.00 | 0.00 | 0.13 | 0.00 |
| K562 | NCBP2 | **1.00** | **0.87** | 0.33 | 0.20 | 0.40 | 0.00 |
| K562 | control vs control | 0.00 | 0.13 | 0.13 | 0.07 | 0.07 | 0.07 |
| RPE1 | ZMAT2 | **1.00** | **0.87** | 0.73 | 0.60 | **0.93** | 0.67 |
| RPE1 | CPSF3 | **1.00** | **1.00** | 0.67 | 0.33 | **1.00** | **0.80** |
| RPE1 | POLRMT | 0.33 | 0.13 | 0.00 | 0.13 | 0.00 | 0.07 |
| RPE1 | GFM1 | 0.33 | 0.07 | 0.13 | 0.13 | 0.00 | 0.07 |
| RPE1 | positive control | **1.00** | **1.00** | 0.40 | 0.60 | **1.00** | 0.67 |
| RPE1 | control vs control | 0.00 | 0.00 | 0.00 | 0.07 | 0.00 | 0.00 |

![Real knockdowns](real.png)

Primary-draw hits at BH q < 0.05:

- **energy:** all 8 K562 knockdowns (q = 0.005); RPE1 ZMAT2 and CPSF3 (q = 0.010) and
  GFM1 (q = 0.020). RPE1 POLRMT is not significant (p = 0.070).
- **covariance:** K562 RPL21 and POLR2B; RPE1 ZMAT2 and CPSF3 (all q = 0.020).
- **euclidean_H0:** K562 POLR2B and RPE1 ZMAT2 (q = 0.040).
- **diffusion_H1:** RPE1 ZMAT2 and CPSF3 (q = 0.010). K562 RPL21 also passes
  (q = 0.040), but only 2 of its 15 draws reject, so it is not robust.
- **effres_H1:** RPE1 ZMAT2 (q = 0.020). K562 POLR2B rejects in 67% of draws but its
  primary q is 0.120.

We answer three questions:

1. **Do the clouds differ?** Yes, for every K562 knockdown and for RPE1 ZMAT2, CPSF3,
   GFM1 and the positive control. Energy distance does most of the work, and the
   control-vs-control rows stay at or near zero.
2. **Is it a change of shape or of spread?** We cannot tell. The three robust
   `diffusion_H1` hits (RPE1 ZMAT2, CPSF3 and the positive control) are also
   covariance hits (in 87%, 100% and 100% of draws). We have no test that separates
   the two, so these hits fit a change in spread as well as a change in shape.
3. **Did the main loop get stronger or weaker?** (`leading_H1_*` columns of
   `results/archive/real_draws.csv`.) Across the 15 draws, the median change in the leading
   diffusion-H1 lifetime (perturbed minus control) lies between −0.04 and +0.06 for
   every group, and for most knockdowns its sign flips between draws. The
   control-vs-control rows vary by a similar amount (−0.11 to +0.13 in K562, −0.05 to
   +0.16 in RPE1). Two groups are consistent in direction: the K562 NCBP2 loop is
   longer in 13 of 15 draws and the RPE1 positive-control loop is shorter in 14 of 15.
   We have not tested whether either is larger than chance.

**Bottom line.** The RPE1 ZMAT2, CPSF3 and positive-control `diffusion_H1` signals are
calibrated and repeat across draws, but they come with covariance differences, so we
cannot call them changes of shape. In K562 the spectral PH hits are mostly not
reproducible. In every group where `diffusion_H1` fires robustly, energy distance and
the covariance test fire too, so on this data spectral persistent homology did not
find a difference that the conventional tests miss.

### Does the primary diffusion-H1 result depend on PCA?

We repeated draw 0 for every group using 20, 30 and 50 PCs and all prepared
expression columns. Each comparison used the same cells, graph settings and
199 label shuffles. For the full-expression check, we selected the configured
groups from the archived expression matrices in their original order and
verified that fitting the existing reference PCA reproduced every saved 30-PC
coordinate. The 30-PC rerun also reproduced every saved primary diffusion-H1
distance and p-value.

The table shows every gene that passed q < 0.05 in any representation.
Values are Benjamini–Hochberg adjusted across the tested genes in the same
cell line, separately in each representation. The positive control was excluded
from adjustment and had p = 0.005 throughout.

| Cell line and target | 20 PCs | 30 PCs | 50 PCs | All expression columns |
|---|---:|---:|---:|---:|
| RPE1 ZMAT2 | 0.020 | 0.010 | 0.010 | 0.020 |
| RPE1 CPSF3 | 0.020 | 0.010 | 0.010 | 0.020 |
| RPE1 GFM1 | 0.033 | 0.645 | 0.267 | 0.785 |
| K562 RPL21 | 0.040 | 0.040 | 0.040 | 1.000 |

ZMAT2 and CPSF3 survive all four choices on this draw. GFM1 depends on PC
count, and RPL21 depends on projection. These are paired sensitivity checks
on one draw. The repeated-draw and control calibration results above apply to
30 PCs. The full-expression check still uses the upstream filtered gene panel.

## 5. Limitations and open work

- **No guide or batch labels.** The prepared tables only carry `intervention`, so
  permutations cannot be stratified and calibration cannot account for batch effects.
- **Responder selection.** The upstream efficacy filter keeps strongly responding
  cells. Our control-vs-control calibration cannot reproduce that selection.
- **Calibration intervals are optimistic** because the draws reuse one control pool.
- **We have not run the Damrich et al. code side by side.** Our spectral distances
  follow the same formulas as their `utils/dist_utils.py` and are checked against
  independent definitions (networkx, a direct transition-matrix computation; see
  `METHODS.md`). `k = 15, t = 8` is one of the settings they ran, but on their
  single-cell data they used `t = 64` for diffusion; we have not tried it.
- **No test separates shape from spread.** A diagram difference that comes with a
  covariance difference stays ambiguous.
- **The PCA keeps only directions in which controls vary.** Variation that appears
  only in knocked-down cells is projected out before any test sees it.
- **Saved clouds predate the checksum-verified download path.** Their
  `source` field still points at offline expression caches. Re-running
  `prepare_data.py` rebuilds them from the pinned Hugging Face tables.
- **Not yet run:** calibration at 20 and 50 PCs.

Note for readers using pandas: `synthetic.csv` contains a condition called `null`,
which `pd.read_csv` turns into NaN by default. Pass `keep_default_na=False`.

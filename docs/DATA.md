# Data

We use the K562 and RPE1 CRISPRi screens from Replogle et al. (2022).  
We do not start from raw counts. We use the prepared tables from CausalBench (Chevalley et al., 2025).

Links: [Replogle / Cell](https://doi.org/10.1016/j.cell.2022.05.013) · [CausalBench](https://doi.org/10.1038/s42003-025-07764-y)

## What one row is

Each row is one cell.  
The columns are gene expression values, plus one label for the knockdown (or `non-targeting` for a control).  
We treat K562 and RPE1 as separate experiments and do not mix cells from the two lines in one test.

## Cells we keep

We keep non-targeting controls and the knockdowns listed below.  
A knockdown group needs at least 150 cells so we can sample a balanced comparison.

| Cell line | Cells kept | Controls | Genes in the table | Knockdowns tested |
|---|---:|---:|---:|---|
| K562 | 13,534 | 10,691 | 622 | POLRMT, GFM1, ZMAT2, CPSF3, RPL21, POLR2B, DLD, NCBP2 |
| RPE1 | 13,899 | 11,485 | 383 | ZMAT2, CPSF3, POLRMT, GFM1, and one positive control |

The RPE1 positive control is `ENSG00000174243`. We only use it to check that the pipeline responds to a large mean shift. It is not a main result.

## How we use the numbers

CausalBench already normalized and log-transformed the values and filtered for knockdown efficacy.  
We use those values as they are.  
By default we keep every gene column (no PCA).  
For a PCA run we pass `--n-pcs` (older 30-PC notes: [RESULTS_30PC.md](../results/archive/RESULTS_30PC.md)).

## Limits of these tables

CausalBench already dropped some cells with efficacy filters (partly using the targeted gene), so results apply only to the cells that remain.  
The tables have no guide ID, batch ID, or cell barcode, so we cannot split a knockdown by guide or batch from these files alone.  
We keep the source row index for each cell so we can see which rows entered a given draw.

## Pinned revision

Revision: `068c7902f1740b8d653033c3decfed2c7156fa3d`  
Prep checks the SHA-256 of each download and keeps gene order, labels, and source rows.  
[Pinned files](https://huggingface.co/datasets/huggingbahl21/causalbench/tree/068c7902f1740b8d653033c3decfed2c7156fa3d) · [prepare_data.py](../experiments/prepare_data.py)

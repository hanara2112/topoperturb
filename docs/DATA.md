# Data

I started from the K562 and RPE1 CRISPRi screens in Replogle et al. (2022).  
I did not process the raw counts myself. I used the prepared tables from CausalBench (Chevalley et al., 2025).

Links: [Replogle / Cell](https://doi.org/10.1016/j.cell.2022.05.013) · [CausalBench](https://doi.org/10.1038/s42003-025-07764-y)

## What one row is

Each row is one cell.  
The columns are gene expression values, plus one label saying which gene was knocked down (or `non-targeting` for a control).  
I treat K562 and RPE1 as two separate experiments. I never mix cells from the two lines in one test.

## Which cells I kept

I kept non-targeting controls and the knockdowns listed below.  
I need at least 150 cells in a knockdown group to sample a balanced comparison.

| Cell line | Cells kept | Controls | Genes in the table | Knockdowns I tested |
|---|---:|---:|---:|---|
| K562 | 13,534 | 10,691 | 622 | POLRMT, GFM1, ZMAT2, CPSF3, RPL21, POLR2B, DLD, NCBP2 |
| RPE1 | 13,899 | 11,485 | 383 | ZMAT2, CPSF3, POLRMT, GFM1, and one positive control |

The RPE1 positive control is `ENSG00000174243`. I only use it to check that the pipeline fires on a large mean shift. I do not treat it as a main result.

## How I use the numbers

CausalBench already normalized and log-transformed the values and filtered for knockdown efficacy.  
I use those values as they are.  
By default I keep every gene column in the table (no PCA).  
If I want a PCA run instead, I pass `--n-pcs` (older 30-PC notes: [RESULTS_30PC.md](../results/archive/RESULTS_30PC.md)).

## Things the tables do not tell me

CausalBench already dropped some cells using efficacy filters (partly using the targeted gene). So my results only apply to the cells that remain.  
The tables have no guide ID, batch ID, or cell barcode. I cannot split the same knockdown by guide or batch with these files alone.  
I do keep the source row index for each cell, so I can see which rows entered a given draw.

## Exact file I pinned

Revision: `068c7902f1740b8d653033c3decfed2c7156fa3d`  
Prep code checks the SHA-256 of each download and keeps gene order, labels, and source rows.  
[Pinned files](https://huggingface.co/datasets/huggingbahl21/causalbench/tree/068c7902f1740b8d653033c3decfed2c7156fa3d) · [prepare_data.py](../experiments/prepare_data.py)

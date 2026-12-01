# Data

What is in the prepared tables, which cells we keep, and why.  
How we sample and test those cells: [METHODS.md](METHODS.md).

## Source

| Claim | Basis |
|---|---|
| Cells are from the K562 and RPE1 CRISPRi Perturb-seq experiments | [Replogle et al. (2022)](https://doi.org/10.1016/j.cell.2022.05.013) |
| Tables are log1p-normalised and efficacy-filtered | CausalBench preprocessing ([Chevalley et al., 2025](https://doi.org/10.1038/s42003-025-07764-y)); we ran that script on the raw counts and reproduced the matrices |
| This repo loads a pinned copy of those matrices | Hugging Face [`huggingbahl21/causalbench`](https://huggingface.co/datasets/huggingbahl21/causalbench) revision below; loader [`data.py`](../topoperturb/data.py) |

We do not start from raw counts in this repository.

## Tables

Files: `causalbench_k562.tsv.gz`, `causalbench_rpe1.tsv.gz`.

- One row = one cell.
- Gene columns = expression (Ensembl IDs).
- Last column `intervention` = `non-targeting` (control), an Ensembl knockdown ID, or `excluded`.

```text
ENSG00000116809  ENSG00000142676  ...  ENSG00000071553  intervention
0.0              3.9229732        ...  ...              ENSG00000198258
```

Counts below were measured on the pinned files (full tables, before our subset):

| Line | Cells | Gene columns | Distinct `intervention` values | `non-targeting` |
|---|---:|---:|---:|---:|
| K562 | 162,751 | 622 | 624 | 10,691 |
| RPE1 | 162,733 | 383 | 385 | 11,485 |

## Selection

**Design choice.** we analyse a small case set, not every knockdown label in the tables.

We keep all `non-targeting` controls and the knockdowns in the table below.  
Each listed knockdown has at least 150 cells in the pinned table. 

Other interventions are unused.

| Keep | Reason |
|---|---|
| ZMAT2, CPSF3, POLRMT, GFM1 in both lines | same knockdown labels in two cell lines |
| RPL21, POLR2B, DLD, NCBP2 in K562 only | extra K562 cases for the pilot |
| RPE1 `ENSG00000174243` (pos. control) | large mean-shift check only; not treated as a main biological result |

Selection picks **rows** (which cells). Gene **columns** stay the full prepared
profile (622 in K562, 383 in RPE1). Default representation uses those columns
as prepared; optional PCA is a METHODS / run flag (`--n-pcs`).

IDs and symbols: [`experiments/config.py`](../experiments/config.py).

| Line | Gene         | Ensembl ID        | Cells |
| ---- | ------------ | ----------------- | ----: |
| K562 | POLRMT       | `ENSG00000099821` | 208   |
| K562 | GFM1         | `ENSG00000168827` | 230   |
| K562 | ZMAT2        | `ENSG00000146007` | 348   |
| K562 | CPSF3        | `ENSG00000119203` | 575   |
| K562 | RPL21        | `ENSG00000122026` | 200   |
| K562 | POLR2B       | `ENSG00000047315` | 234   |
| K562 | DLD          | `ENSG00000091140` | 283   |
| K562 | NCBP2        | `ENSG00000114503` | 765   |
| RPE1 | ZMAT2        | `ENSG00000146007` | 192   |
| RPE1 | CPSF3        | `ENSG00000119203` | 173   |
| RPE1 | POLRMT       | `ENSG00000099821` | 212   |
| RPE1 | GFM1         | `ENSG00000168827` | 1,669 |
| RPE1 | pos. control | `ENSG00000174243` | 168   |

Cell counts in this table were counted from the pinned TSVs for these labels.

## Limits

- Efficacy filtering already removed some cells; we only see what remains in the prepared tables.
- These files have no guide, batch, or barcode columns (so we cannot split a knockdown that way here).
- Results in this project apply only to the selected knockdowns above — not to the rest of the labels in the tables.
- We did not re-derive a biology-first gene panel from the Replogle paper for this list; the list is a pilot set hardcoded in `config.py`.

## Pin and links

Revision `068c7902f1740b8d653033c3decfed2c7156fa3d` (SHA-256 checked on download in [`data.py`](../topoperturb/data.py)).

- [Replogle et al. (2022)](https://doi.org/10.1016/j.cell.2022.05.013)
- [CausalBench / Chevalley et al. (2025)](https://doi.org/10.1038/s42003-025-07764-y)
- [HF dataset](https://huggingface.co/datasets/huggingbahl21/causalbench) · [this revision](https://huggingface.co/datasets/huggingbahl21/causalbench/tree/068c7902f1740b8d653033c3decfed2c7156fa3d)
- [`prepare_data.py`](../experiments/prepare_data.py)

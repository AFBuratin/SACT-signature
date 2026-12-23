# SACT signature

Code to score the SACT (stress-associated cytotoxic T cell) signature in CAR-T single-cell data
and to test it against outcome at the patient level.

**Direction:** high SACT means worse outcome (relapse, progression, non-response).

## Definition

| | |
|---|---|
| Genes | `signature/SACT_genes.csv`, 36 genes, v1.0 (origin: `signature/README.md`) |
| Cells scored | CD8+ cytotoxic T cells, post-infusion timepoints only |
| Score | AUCell (`method: aucell`); UCell available (`method: ucell`) |
| SACT-high | above the 75th percentile of the cohort's own post-infusion cytotoxic CD8 cells |
| Unit of analysis | patient x timepoint: % SACT-high cells and mean score (groups with < 20 cells dropped) |

The cut-off is set **within each cohort**, not carried over from the discovery patient. 10x chemistry and
depth shift the absolute score between cohorts, so one fixed value would not mean the same thing
everywhere. `results/cutoffs.csv` records each cohort's frozen value.

## Run

```bash
cp config/cohorts.example.yml config/cohorts.yml   # then fill in local paths
Rscript scripts/01_score.R            # per-cell scores        -> results/cells_<cohort>.csv.gz
Rscript scripts/02_patient_level.R    # cut-offs + per patient -> results/cutoffs.csv, patient_level.csv
Rscript scripts/03_outcome.R          # outcome tests          -> results/outcome_tests.csv
Rscript scripts/04_shinycell.R <cohort>            # private viewer app -> shiny/<cohort>/
Rscript scripts/05_export_h5ad.R <cohort> <python> # CELLxGENE-style h5ad -> results/<cohort>_SACT.h5ad
```

Run from the repository root. `config/config.yml` holds the analysis settings. `config/cohorts.yml` holds
local paths and is never committed.

Requires R >= 4.4, Seurat 5, AUCell, UCell, data.table, yaml. The export also needs ensembldb,
EnsDb.Hsapiens.v86 and org.Hs.eg.db, plus Python with anndata and scanpy. The viewer needs ShinyCell.
Run `renv::init()` and commit `renv.lock` before release.

## Reproducing the manuscript

- **Myeloma, day 30** (Rade et al. 2024): % SACT-high AUC 0.83 for progression, n = 38 (11 events).
  The manuscript reports 0.845 from the same cells. Per-cell scores agree at r = 0.986. The gap comes from
  AUCell breaking tied gene ranks at random. Runs of this repository are bit-identical (`seed` in config).
- **Atlas.** The manuscript centres each time window and then averages windows per patient. `03_outcome.R`
  tests one timepoint per cohort, so atlas and pooled numbers differ from the paper.

## Data

No expression data, patient identifiers or clinical tables are stored here. Exports replace donor IDs
with `D01, D02, ...`; the key (`results/donor_key_*.csv`) stays local.

- B-ALL cohort: [accession TBC]
- Myeloma: Rade et al., Nat Cancer 2024 ([accession])
- LBCL: Haradhvala et al., Nat Med 2022 ([accession])

Exports of published cohorts must set `is_primary_data: false`.

## Before sharing any export

1. Consent and ethics: confirm that consent covers public release of processed single-cell data.
   With few patients, response + timepoint + age can identify a person.
2. `cellxgene-schema validate results/<cohort>_SACT.h5ad`. The ontology terms in `cohorts.yml`
   are placeholders until checked.
3. Ensembl IDs come from Ensembl 86 when Cell Ranger's `features.tsv` is not given. Give
   `features_tsv:` where available.

## Licence

Code: MIT (see `LICENSE`).

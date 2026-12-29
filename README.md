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
Rscript scripts/04_shinycell.R <cohort>            # private viewer app -> shiny/<cohort>/, plus
                                                   # shiny/<cohort>/explore: colour by one variable,
                                                   # names of another on the map (viewer/app.R)
Rscript scripts/05_export_h5ad.R <cohort> <python> # CELLxGENE h5ad, validated -> results/<cohort>_SACT.h5ad
Rscript scripts/06_survival.R         # optional KM + Cox      -> results/survival_tests.csv, km_<cohort>.png
```

Run from the repository root. `config/config.yml` holds the analysis settings. `config/cohorts.yml` holds
local paths and is never committed.

Requires R >= 4.4, Seurat 5, AUCell, UCell, data.table, yaml; 06_survival.R also needs survival and ggplot2. The export also needs ensembldb,
EnsDb.Hsapiens.v86, org.Hs.eg.db and jsonlite, plus a Python with the validator
(`conda create -n cellxgene python=3.11`, then `pip install cellxgene-schema scanpy`).
The viewer needs ShinyCell (`remotes::install_github("SGDDNB/ShinyCell")`), shinyhelper and shinythemes.
Run `renv::init()` and commit `renv.lock` before release.

## Reproducing the manuscript

- **Myeloma, day 30** (Rade et al. 2024): % SACT-high AUC 0.83 for progression, n = 38 (11 events).
  The manuscript reports 0.845 from the same cells. Per-cell scores agree at r = 0.986. The gap comes from
  AUCell breaking tied gene ranks at random. Runs of this repository are bit-identical (`seed` in config).
- **Myeloma, day-30 KM** (`06_survival.R`, landmark day 30, median split): log-rank p = 0.0048,
  HR 2.01 per SD (95% CI 1.19-3.39), n = 38, 11 events, as in the manuscript.
  It needs PFS (days) and progression in the clinical csv as `time` and `event`.
- **Atlas.** The manuscript centres each time window and then averages windows per patient. `03_outcome.R`
  tests one timepoint per cohort, so atlas and pooled numbers differ from the paper.

## Data

No expression data, patient identifiers or clinical tables are stored here. Exports replace donor IDs
with `D01, D02, ...`; the key (`results/donor_key_*.csv`) stays local. A cohort can set
`keep_donor_ids: true` to keep study IDs that are already public (e.g. to match an existing
CELLxGENE or GEO dataset).

- B-ALL cohort: [accession TBC]
- Myeloma: Rade et al., Nat Cancer 2024 ([accession])
- LBCL: Haradhvala et al., Nat Med 2022 ([accession])

Exports of published cohorts must set `is_primary_data: false`.

## Before sharing any export

1. Consent and ethics: confirm that consent covers public release of processed single-cell data.
   With few patients, response + timepoint + age can identify a person.
2. The export targets CELLxGENE schema 7.1 and runs `cellxgene-schema validate` itself. Passing means
   the terms are valid IDs, not that they are the right ones: check assay, disease, tissue and the
   cell-type map in `cohorts.yml` by hand.
3. Gene IDs come from CELLxGENE's own GENCODE v48 list (shipped with the validator), with Ensembl 86 as
   a fallback for renamed genes. Genes without a valid ID (about 2.5% of counts, plus CAR transgenes)
   are dropped. Give `features_tsv:` (Cell Ranger) where available.
4. CELLxGENE prefers unfiltered genes. Objects already filtered during analysis (B-ALL: 14,536 genes)
   pass with a warning; export from the Cell Ranger matrices to avoid it.

## Licence

Code: MIT (see `LICENSE`).


# From Taxa to Function: diet-related microbiome signatures in Crohn's disease

Code for the Master thesis of Luana da Silva do Aido (ZHAW, Applied Computational Life Sciences, 2026/27).
Supervision: Dr. Tugçe Bilgin Sonay, Prof. Dr. Maria Anisimova.

**Question:** do fibre-associated bacteria and their butyrate metabolism differ between people with Crohn's disease (CD) and controls?

| Hypothesis | Content | Script |
|---|---|---|
| H1 | CD microbiome is more dysbiotic (MD-index, Bray-Curtis) | `08_dysbiosis.R` |
| H2a/b | Fewer fibre-associated and butyrate-producing taxa in CD | `09_fibre_taxa.R`, `10_species_cd_diet.R` |
| H3b | Fewer butyrate genes in CD (propionate exploratory) | `12_butyrate_genes.R` |
| H3a | Less measured butyrate in CD (HMP2, propionate exploratory) | `13_butyrate_measured.R` |
| Exploratory | Disease severity; diet score (LASSO trained on De Filippis 2019) | `11_severity_taxa.R`, `14_diet_score.R` |

## Data
All data are public. They are not stored in this repository (`data/` keeps only empty folders).

| Cohort | Source | Put into |
|---|---|---|
| Franzosa 2019 | Supplementary Datasets 1, 2, 4, 6 of the paper | `data/raw/franzosa/` |
| HMP2 / IBDMDB | ibdmdb.org: `hmp2_metadata_2018-08-20.csv`, `taxonomic_profiles_3.tsv`, `pathabundances_3.tsv`, `ecs_3.tsv`, `HMP2_metabolomics_w_metadata.biom.gz` | `data/raw/hmp2/` |
| Hall 2017, De Filippis 2019 | curatedMetagenomicData, downloaded by `R/01_download_cmd.R` | `data/raw/cmd/` |

Hall 2017 is used for the description and diversity analyses only, not for the hypothesis tests (different lab kit within the cohort).

## How to run
R 4.6.0, packages via renv:
```r
renv::restore()
```
Then run the scripts in `R/` in order of their number. `R/run_levels.R` runs 05–07 for genus and species level.
`R/00_setup.R` holds paths, filters, colours and the seed; every script sources it.

## Structure
```
R/          analysis scripts (00–14), R/checks/ one-off checks
docs/       methods.md: every decision with rule, reason and source
results/    plots and tables per cohort and hypothesis (results/species/ = species level)
data/       empty; see Data above
```

## Methods
All rules, thresholds and their sources are in [`docs/methods.md`](docs/methods.md).
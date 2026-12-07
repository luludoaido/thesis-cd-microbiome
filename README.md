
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

All data are public and not stored in this repository (`data/` keeps only empty folders).
Save the files under the names below; the scripts read exactly these names.

### HMP2 / IBDMDB (Lloyd-Price et al. 2019)
Downloaded from [ibdmdb.org/results](https://ibdmdb.org/results), no login needed.

| File | Download | Page |
|---|---|---|
| `hmp2_metadata_2018-08-20.csv` | [link](https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/metadata/hmp2_metadata_2018-08-20.csv) | Results → HMP2 Metadata |
| `taxonomic_profiles_3.tsv` | [link](https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/products/HMP2/MGX/2018-05-04/taxonomic_profiles_3.tsv.gz) | Metagenomes (MGX), merged tables |
| `pathabundances_3.tsv` | [link](https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz) | Metagenomes (MGX), merged tables |
| `ecs_3.tsv` | [link](https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/products/HMP2/MGX/2018-05-04/ecs_3.tsv.gz) | Metagenomes (MGX), merged tables |
| `HMP2_metabolomics_w_metadata.biom.gz` | [link](https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/products/HMP2/MBX/HMP2_metabolomics_w_metadata.biom.gz) | Metabolomics (MBX), merged tables |

The three MGX tables are gzipped on the server and must be unpacked; the `.biom.gz` stays packed.
All in one go (from the project folder):

```bash
cd data/raw/hmp2
base=https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb
curl -LO $base/metadata/hmp2_metadata_2018-08-20.csv
curl -LO $base/products/HMP2/MBX/HMP2_metabolomics_w_metadata.biom.gz
for f in taxonomic_profiles_3 pathabundances_3 ecs_3; do
  curl -LO $base/products/HMP2/MGX/2018-05-04/$f.tsv.gz && gunzip $f.tsv.gz
done
```
*Note: the metadata file was saved with `;` as separator; `R/02_clean_hmp2.R` reads it with `sep = ";"`.
When using the original download (comma-separated), remove `sep = ";"` in line 25.*

### Franzosa et al. 2019
Supplementary Datasets of the paper ([doi:10.1038/s41564-018-0306-4](https://doi.org/10.1038/s41564-018-0306-4), section "Supplementary information").
Save into `data/raw/franzosa/` as:

| Supplementary Dataset | Save as |
|---|---|
| 1 (metabolite information) | `SupplDataset1_metabolite_info.xlsx` |
| 2 (metabolite abundances) | `SupplDataset2_metabolites.xlsx` |
| 4 (species abundances) | `SupplDataset4_species.xlsx` |
| 6 (enzyme abundances) | `SupplDataset6_enzymes.xlsx` |

### Hall et al. 2017 and De Filippis et al. 2019
From [curatedMetagenomicData](https://bioconductor.org/packages/curatedMetagenomicData/) (Pasolli et al. 2017), version `2021-03-31`.
No manual download: `R/01_download_cmd.R` fetches both and writes them to `data/raw/cmd/`.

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

## License
Code: MIT (see `LICENSE`). The data are not part of this repository and keep the licences of their original sources (HMP2/IBDMDB, Franzosa et al. 2019).

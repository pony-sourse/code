# Time from waking to first cigarette, steatotic liver disease and circulating proteomic signatures

This repository contains the code for analyses in UK Biobank (UKB), NHANES, KNHANES and CHARLS. UKB also contributes follow-up, repeat-visit fatty liver index (FLI), genetic and Olink proteomic analyses. The proteomic signature analyses use cross-sectional statistical decomposition. The proportion mediated is a model-estimated proportion. Direct, indirect and total effects are on the approximate log-odds-ratio scale.

## Repository structure

| Path | Contents |
| --- | --- |
| `00_run_all.R`, `config.R` | Pipeline driver and settings |
| `epidemiology/` | UKB phenotypes and models, survey analyses and meta-analysis, sensitivity analyses, PIF, PRS and epidemiology figures |
| `cumulative/` | Two-visit score, imputation, sensitivity models, Fig. 3 and Supplementary Table 12 |
| `proteomics/` | Olink preprocessing, association screening, LASSO, decomposition and Fig. 5 |
| `run_pathway_network.R` | Enrichment and centrality summaries, chord diagrams and network graphics from archived exports |
| `CODE_MAP.csv`, `SOFTWARE.csv` | Manuscript outputs and verification status, R packages and versions |

## Data access

Apply to [UK Biobank](https://www.ukbiobank.ac.uk/) for access to authorized data. Obtain survey releases from [NHANES](https://www.cdc.gov/nchs/nhanes/), [KNHANES](https://knhanes.kdca.go.kr/) and [CHARLS](https://charls.pku.edu.cn/en/). Contact the study team for the exact analysis input specifications and authorized freeze access. The repository distributes code and input contracts. Participant records, imputation objects, assay matrices, genotype files and external service exports remain in the authorized environment.

## Software requirements

The available replay environment used R 4.5.2. `SOFTWARE.csv` records the local environment. A clean environment restore remains unverified. Cairo and Arial are used for figure export. Supplementary Fig. 5 and Fig. 6 use Python 3 and ReportLab. Supplementary Fig. 5 needs Arial or Liberation Sans, and Fig. 6 uses pypdf to assemble the vector panels. Optional raw Olink processing uses the Python dependencies in `proteomics/preprocessing/requirements.txt`. Keep all generated participant-level data, checkpoints and fitted objects inside the authorized workspace.

## Configuration

Set `TWFC_DATA_ROOT` and `TWFC_OUTPUT_ROOT` to your input and output directories. The defaults are `data/` and `results/` relative to the repository. `TWFC_EPI_DATA`, `TWFC_STUDY_ROOT` and `TWFC_NETWORK_ROOT` allow separate input roots. To configure individual files, set `TWFC_LOCAL_CONFIG` to an R settings file outside the repository. The driver loads it after the defaults in `config.R`.

- **Epidemiology.** Use the files and SHA-256 digests in `epidemiology/input_checksums.csv`. The UKB MIDS contains `Sheet1` (prospective) and `Sheet2` (cross-sectional). Preserve the original workbook sheet names, participant order and fields. Fig. 1 also takes the recruitment workbook (sheet `data`) and Supplementary Fig. 3 takes the archived IPD RDS containing the `flow` table. The optional `UKBPrepare` step accepts harmonized baseline, hospital and adjudicated censoring CSVs with the fields given in `01_data_preparation.R`. Optional raw survey modules read local NHANES XPT releases (including `P_*` files), extracted USDA SAS dietary files, the original KNHANES SPSS archives, and extracted CHARLS Stata modules in `w11/` and `w15/`. Raw reconstruction writes separate outputs for freeze comparison.
- **Repeat-visit FLI.** Configure the archived joint MIDS and its completed-draw bundle, the aligned spline MIDS with 50 imputations, the adjudicated visit records, the baseline age/sex file, and the historical BH family. The age/sex columns are `eid,age,sex`. The historical family file must include `group,id,p` and the six locked tests under `Archived409` and `Archived414`. Their P values are inputs to the 14-test sensitivity adjustment. The primary adjustment uses two freshly fitted encodings. The main analysis fits ten new imputations from the archived observed rows and predictor settings.
- **Olink.** The post-QC study root contains the aligned `data/processed/analysis_epidemiology.csv`, `data/processed/proteins.csv` (one assay name per row), `data/processed/analysis_z_columns.bin` (consecutive assay columns of little-endian 64-bit doubles in clinical row order), and `results/shared_preprocessing/normalization.csv` (`protein,mean,sd`). Archive comparison also requires `TWFC_REFERENCE_ROOT` and the locked CV/association reference files listed in `proteomics/R/inputs.R`. The raw QC module uses original-matrix missingness; raw KNN uses 10 donors and can require substantial time and memory.
- **Network.** Use the archived Metascape term export (`Metascape_all_terms_with_q.csv`), the nine cytoHubba Top 10 exports combined as `algorithm_top10.csv` (`method,protein,rank,score`), `Core6_edges.csv` and `node_layout.csv`. Each of `KEGG/`, `GO_BP/` and `Reactome/` contains the matching `*_top3_terms.csv`, `*_gene_pathway_links.csv` and `*_gene_nodes.csv`. Use the fitted candidate list and the archived identifier mapping to identify the same human gene set in Metascape (444 Entrez IDs, 30,653 reported background genes). Export unrounded term-level counts, P values, q values and memberships for KEGG, GO BP and Reactome. Use the original human STRING edge list in Cytoscape and export the first ten ranked nodes, including the archived tie ordering, for Degree, EPC, Radiality, Betweenness, Eccentricity, Closeness, Stress, MCC and Bottleneck. The available Cytoscape visualization session uses 3.10.5. Core support is at least seven of nine rankings and the UpSet display includes proteins supported by at least five. Use the frozen exports to replay the figures while original server and plugin settings are being confirmed.

## Reproduction

The default workflow covers the manuscript analyses and figures. Use the raw-input modules to rebuild or audit the authorized inputs when needed. Table and figure numbers follow the current manuscript, while filenames describe the analysis or figure content. Original source field and worksheet names are part of the input schema.

```sh
Rscript --vanilla 00_run_all.R --check
Rscript --vanilla 00_run_all.R
Rscript --vanilla 00_run_all.R external cumulative
Rscript --vanilla 00_run_all.R protein-associations
Rscript --vanilla 00_run_all.R raw-protein-qc
Rscript --vanilla epidemiology/run_all.R --check NHANES KNHANES CHARLS UKBMetaInputs Meta
Rscript --vanilla epidemiology/run_all.R UKBCurrentSmokers
Rscript --vanilla 00_run_all.R figure2
```

You can supply an absolute path to the entry script when running from another directory. Use a fresh private run directory for a full replay. The default run starts from the authorized freezes and executes the model and figure modules in order. The optional `ukb-prepare`, `ukb-imputation` and `raw-protein-knn` modules write separate outputs. The `network` module uses the overlap list and current-smoker NPX estimates from the proteomics run. The `figures` module reads the fitted outputs. Use `--help` for the module list.

For a separate run on rebuilt survey inputs, use a private `epi_manifest` with the same keys, the rebuilt file locations relative to `epi_data`, and their SHA-256 values. Compare outputs with a run using the supplied frozen-input manifest before assigning the rebuilt inputs to the manuscript analysis.

## Four-cohort analysis

Run `Rscript --vanilla 00_run_all.R ukb external figure2` for the inputs and the integrated Fig. 2 PDF. In the epidemiology runner, `UKBMetaInputs`, `NHANES`, `KNHANES` and `CHARLS` fit the cohort-specific models before `Meta`. `Figure2` also requires `UKBProspective` and `UKBCurrentSmokers`. Use the same private output directory throughout one run. On Windows, set `TWFC_PYTHON` to the Python executable with the plotting packages if it is unavailable as `python`.

Each of the three adjustment models pools the corresponding log ORs across ten imputations within each cohort. The short category is <5 min in UKB and ≤5 min in the three surveys. Reference groups and screening indices follow the cohort-specific definitions. The direct comparison refits the model within current smokers. The second stage selects common effects at I² ≤50% and REML with modified Knapp–Hartung at I² >50%. `External/four_cohort_first_stage.csv`, `External/four_cohort_meta.csv` and `External/four_cohort_weights.csv` hold the cohort fits and both pooling specifications, including each leave-one-cohort-out and screening-index sensitivity. The `Leave_out_UKB` rows supply the three-survey estimates used in Supplementary Fig. 5. UKB's three-level results are also available in `External/UKB_models.csv`.

## Figure and table mapping

`CODE_MAP.csv` lists every table and panel in the current manuscript and supplement. It identifies the script, input boundary, output and verification status. The healthy diet score definition in Supplementary Table 1 assigns one point each for at least three fruit pieces daily, at least four tablespoons of vegetables daily, at least two fish servings weekly, at most two unprocessed red-meat servings weekly, and at most two processed-meat servings weekly. Models read the archived derived covariate.

## Reproducibility limitations

- The Model 3 point estimates and prospective intervals in Fig. 2 match the current manuscript at its displayed precision. The shortest-category versus reference meta-analysis has an upper confidence limit of 2.22528 (2.23), compared with 2.22 in the manuscript. The locked MIDS still gives a different cross-sectional estimate for the combined two shorter categories in the text for Supplementary Fig. 4. The complete-case sensitivity counts also remain unresolved.
- Main epidemiology starts from frozen linked, adjudicated or imputed inputs. The UKB preparation interface does not recover the original raw-download assembly, diet item derivation or administrative censoring decisions. The survey modules reconstruct the fixed survey domains and fit and pool the models from the locked design and MIDS. Original raw survey assembly is only partially recoverable. The PIF module starts from the consolidated workbook. Its exact ten-dataset consolidation procedure remains unresolved. PIF intervals are conditional on that workbook. Genetic models start from the saved weighted score and group. The effect-allele and dosage-to-PRS reconstruction remains unverified.
- Raw Olink KNN and the external Metascape, STRING and cytoHubba computations are separate stages. The available Olink preprocessing implements missingness thresholds and exact KNN. It has no additional distribution-outlier exclusion. The current-smoker NPX slope supplies chord colors, separately from the four-level discovery models.
- The code rebuilds figures from tabular results and external exports. Several panels have reconstructed layouts. The Fig. 5 positive ranking is derived from the fitted effects, so its final member may differ from the manuscript artwork. Consult the map before treating a regenerated figure as a substitute for a submission figure.

# A flexible framework for integrated species distribution models

## Authors

**C. Lane Scher** (cls7052@psu.edu), Department of Ecosystem Science and Management, The Pennsylvania State University, University Park, PA 16802, and Visiting Scientist with the United States Geological Survey, Eastern Ecological Science Center (Patuxent Wildlife Research Center), S.O. Conte Anadromous Fish Research Laboratory, 1 Migratory Way, Turners Falls, MA 01376, USA

**Riley O. Mummah**, U.S. Geological Survey, Eastern Ecological Science Center, 1 Migratory Way, Turners Falls, MA 01376, USA

**Evan H. Campbell Grant**, U.S. Geological Survey, Eastern Ecological Science Center, 1 Migratory Way, Turners Falls, MA 01376, USA

**David A. W. Miller**, Department of Ecosystem Science and Management, The Pennsylvania State University, University Park, PA 16802


## Information

Repository Type: Program R scripts

Year of Origin: 2023

Year of Version: 2026

Version: 1.0.0

Digital Object Identifier (DOI): 

USGS Information Product Data System (IPDS) no.: IP-XXXXXX


## Suggested Citation for Software


## Abstract 
This software implements flexiSDM, a modeling framework that integrates presence-only, count, and detection/non-detection data into a single species distribution model. It includes a simulation study evaluating the framework's ability to recover known parameters and two case studies (*Desmognathus marmoratus* and *Gyrinophilus porphyriticus*).


## File structure

-   `code`: scripts necessary to complete the full analysis; described in detail in the Analytical Workflow section below. The species-model pipeline is numbered 00-04 in run order; the simulation study is a parallel branch prefixed with `__`. Each HPC wrapper shell script (`*-HPC.sh`) shares its number/name with the R script it runs.
    -   `model-specs.csv`: one row per model run; columns control the region, covariates, priors, MCMC settings, and cross-validation block, selected by `nums.do`/`num` in `01-flexiSDM.R`-`03-flexiSDM.R`
-   `data`: data inputs and pre-processed intermediate products
    -   `00-data-summary-flexiSDM.csv`: registry of species datasets (one row per dataset), consumed by `load_species_data()` in `01-flexiSDM.R`, `03-flexiSDM.R`, and `04-output.R`
    -   `covariate-labels.csv`: display labels for covariates, used in figures
    -   `data-ready/`: cleaned per-dataset species records; the iNat/museum files are built by `00-download-GBIF.R`, the remaining survey files are pre-cleaned external inputs
    -   `DMAR/`, `GPOR/`: GAP and IUCN range shapefiles for each species
    -   `1_DMAR_iSDM/`, `2_GPOR_iSDM/`: cached `region.rds` and `covariates.rds` for each species model (rebuilt by `01-flexiSDM.R` if missing)
    -   `USA/`, `gbif-raw.csv`: large external inputs that are *not* tracked in the repo (see Data Acquisition below)
-   `outputs`:
    -   `0_simulation/`: per-species simulation summaries (`sp<n>.RData`), built by `__01-simulation-study.R`
    -   `1_DMAR_iSDM/`, `2_GPOR_iSDM/`: full model-fitting output for each species produced by `01-flexiSDM.R` through `03-flexiSDM.R`
    -   `figures/`: main-text and supplementary figures produced by `04-output.R` and `__02-simulation-output.R`
    -   `tables/`: main-text and supplementary tables produced by `04-output.R` and `__02-simulation-output.R`


## Data Acquisition

Two inputs are too large to be tracked in this repository. To reproduce the analysis you will need to download:

-   **GBIF iNaturalist/museum download** (`data/gbif-raw.csv`): the exact download we used is archived at https://doi.org/10.15468/dl.yk3npj.
-   **National hydrography, landcover, and elevation data** (`data/USA/`): used by the covariate step in `01-flexiSDM.R` via `SpFut.covariates::get_flowlines()`, `get_landcover()`, and `get_elevation()`. Prompts from those functions provide instructions for downloading these datasets.


## Reproducing the Environment

In addition to the CRAN packages listed at the top of each script, the analysis requires the following non-CRAN `SpFut` packages:

```r
remotes::install_git("https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-flexiSDM.git", ref = "1.1.0")
remotes::install_git("https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-covariates.git", ref = "1.0.2")
remotes::install_git("https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-processGBIF", ref = "1.0.1")
```


## Analytical Workflow

The following scripts held in the `code/` folder run the entire analysis. Each script's header lists its specific inputs and outputs.

**Species-model pipeline (run once per row of `model-specs.csv`)**

1.  `00-download-GBIF.R`: isolate DMAR and GPOR records from the raw GBIF download and write per-species iNaturalist/museum presence-only records.
2.  `01-flexiSDM.R` (`01-flexiSDM-HPC.sh`): build the study region and covariates (or load cached versions), load species data, and set up the NIMBLE model.
3.  `02-flexiSDM.R` (`02-flexiSDM-HPC.sh`): fit the NIMBLE model for one cross-validation block/chain.
4.  `03-flexiSDM.R` (`03-flexiSDM-HPC.sh`): summarize posterior samples, produce diagnostic/parameter/prediction-map figures, validate via AUC, and (once all blocks are done) produce cross-validation comparison figures.
5.  `04-output.R`: assemble the main-text and supplementary manuscript figures and tables from the fitted DMAR and GPOR models.

**Simulation study (parallel branch, `__` prefix)**

1.  `__01-simulation-study.R` (`__01-simulation-study-HPC.sh`): simulate one species and its survey data, fit the model to each data-type combination, and compare estimates to the known truth.
2.  `__02-simulation-output.R`: combine per-species simulation results across models and produce summary tables and figures.


## References

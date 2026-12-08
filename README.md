# Spatial analysis and multilevel determinants of hypertension in Zambia (2017 WHO STEPS): R code

This repository contains all author-generated code used to produce every number, table and figure in the manuscript
"Spatial analysis and multilevel determinants of hypertension in Zambia: analysis of the 2017 WHO STEPS survey"
(PLOS ONE revision). Running `00_run_all.R` regenerates all results from the raw STEPS file.

Repository: `https://github.com/Mutasha1/zambia-hypertension-steps2017-spatial-multilevel`  
Archived version (DOI): `[Zenodo DOI to be inserted after the first release]`

## Repository layout

```
README.md  LICENSE  CITATION.cff  .gitignore
R_code/    00_config.R ... 06_manuscript_numbers.R, 00_run_all.R, geodata/, output/
Raw_data/  (not included: place the licensed STEPS.dta here)
```

## 1. Data access (the STEPS microdata are NOT included)

The Zambia 2017 STEPS microdata are third-party data owned by the Ministry of Health, Zambia, and distributed by the
World Health Organization (WHO). The authors cannot redistribute them. Any researcher can request the data:

- Catalogue: https://extranet.who.int/ncdsmicrodata/index.php/catalog/620 (Survey ID `ZMB_2017_STEPS_v01`)
- Institutional contact: NCD Surveillance Team, World Health Organization, Geneva (ncdmonitoring@who.int)

The pipeline writes intermediate `.rds` files (`output/*.rds`) that contain individual-level records; they are excluded by `.gitignore` and must not be shared. Save the Stata file as `Raw_data/STEPS.dta` (or set the environment variable `STEPS_DATA`). Under the WHO conditions
of use, acknowledge the source and share any publication with WHO.

The administrative boundaries are open data and are included in `geodata/` (geoBoundaries gbOpen, Zambia ADM1 and ADM2,
CC BY 4.0, https://www.geoboundaries.org; Runfola et al. 2020, PLOS ONE 15(4): e0231866). ADM1 source: Zambia Data Hub;
ADM2 source: GRID3 and the Office of the Surveyor General.

## 2. How to run

From the project root (the folder that contains `Raw_data/` and `R_code/`):

```
Rscript R_code/00_run_all.R
```

Run time is about 5 minutes (the four multilevel models dominate). Outputs are written to `R_code/output/`.
Paths can be changed with the environment variables `STEPS_DATA`, `STEPS_OUT` and `STEPS_GEO`.

Required R packages (tested with R 4.6.1; see `output/sessionInfo.txt`): `haven`, `dplyr`, `tidyr`, `survey`, `lme4`,
`sf`, `spdep`, `ggplot2`, `ggspatial`, `patchwork`, `jsonlite`. The random seed is fixed in `00_config.R`.

## 3. Scripts

| Script | Content |
|---|---|
| `00_config.R` | packages, paths, seed, helpers (`store_result()` writes `output/results.json`) |
| `01_data_prep.R` | cleaning, blood pressure and hypertension definition, covariates, participant flow (Fig 1) |
| `02_descriptives.R` | complex survey design, Table 1, province prevalence, alternative definitions (S1), awareness, treatment and control |
| `03_multilevel.R` | four nested GLMMs (Table 2), ICC and MOR, single-level GLM and design-based logistic sensitivity analyses (S2), marital status and age (S3) |
| `04_spatial.R` | Moran's I and LISA (respondent level and PSU level) |
| `05_figures.R` | Fig 1 (flow chart), Fig 2 (province prevalence map), Fig 3 (LISA maps) as TIFF and PNG |
| `06_manuscript_numbers.R` | prints the key numbers quoted in the manuscript text |
| `00_run_all.R` | runs 01 to 06 and saves `sessionInfo.txt` |

## 4. Key analytic decisions

- Hypertension: mean of blood pressure readings 2 and 3 (first reading discarded; both required; plausibility ranges
  SBP 70 to 270, DBP 30 to 150, SBP > DBP) of 140/90 mmHg or more, or antihypertensive medication in the past two weeks
  (items H3 or M7). Adults with no valid reading and no treatment are excluded.
- Survey design: `svydesign(ids = ~psu, strata = ~stratum, weights = ~wstep2, nest = TRUE)`; tests are Rao-Scott
  chi-square and `svyranktest`; confidence intervals use the logit method.
- Multilevel models: `lme4::glmer` (binomial, Laplace, BOBYQA), PSU random intercept, Step 3 weights rescaled to mean 1.
- Spatial: k-nearest-neighbour weights (k = 8 respondent level; k = 5 and 10 at PSU level), one-sided Moran's I test.

## 5. Licence

Code is released under the MIT licence (see `LICENSE`). Boundary data keep their own CC BY 4.0 licence.

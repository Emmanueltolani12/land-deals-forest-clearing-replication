# Land allocation to large farms and forest clearing in sub-Saharan Africa: replication package

Emmanuel Tolani, Technical University of Munich (emmanuel.tolani@tum.de)

Archived on Zenodo: [10.5281/zenodo.25565764](https://doi.org/10.5281/zenodo.25565764).

## Overview

The cleaned data and R scripts in this package reproduce results in the paper and its appendix. `Results/` holds the results reported in the paper; a run writes the same files to `output/`.

## Data

| File in `data/` | Content |
|------------|----------------------------------------|
| `deals.rds` | One row per deal: role (operating, never operating, post-2020), year of operation, contract year, crops, investor, footprint type and area |
| `panel.parquet` | Deal x zone (footprint, 0.5-2 km and 2-5 km rings) x year 2001-2022: tree-cover loss, forest, cropland, NDVI, NPP, burned area, impervious surface, night lights, rainfall |
| `covariates.parquet` | Deal x zone: the 49 covariates (terrain, soils, climate, access, population, protection, 2001-02 baselines, deal attributes) |
| `sample_funnel.csv` | Number of deals at each step from the Land Matrix export to the sample |
| `carbon_density.csv` | Biomass carbon density (2010) of each footprint |
| `cropland_classes.csv` | Footprint shares of each cropland class by year |
| `loss_canopy_biomass.csv` | Footprint loss by tree-cover threshold and biomass of lost pixels by year |
| `cleared_pixels.csv` | Lost pixels by year, tree cover and land-cover class in 2000 and 2022, oil palm |
| `disc_outcomes.csv` | Outcomes on discs around the reported points of outlined deals and with other radius caps |
| `disc_geometry.csv` | Overlap of those discs with the outlines |
| `startup_dates.csv` | Year of the first dated start-up phase, where the Land Matrix records one |

All data are public. Deals come from the Land Matrix (https://landmatrix.org, export accessed on 17 August 2026);
satellite measures from the products cited in the paper. Protected areas (WDPA) enter only as zone shares.

| Measure | Google Earth Engine asset |
|----------------|--------------------------------|
| Forest and cropland | `projects/sat-io/open-datasets/GLC-FCS30D/annual` |
| Tree-cover loss, tree cover in 2000 | `UMD/hansen/global_forest_change_2025_v1_13` |
| Impervious surface | `Tsinghua/FROM-GLC/GAIA/v10` |
| NDVI, net primary production, burned area | `MODIS/061/MOD13Q1`, `MODIS/061/MOD17A3HGF`, `MODIS/061/MCD64A1` |
| Night lights | `projects/sat-io/open-datasets/Harmonized_NTL/dmsp` |
| Rainfall | `UCSB-CHG/CHIRPS/DAILY` |
| Terrain, water, soils | `MERIT/DEM/v1_0_3`, `JRC/GSW1_4/GlobalSurfaceWater`, `ISDASOIL/Africa/v1` |
| Population, travel time | `CIESIN/GPWv411/GPW_Population_Density`, `projects/malariaatlasproject/assets/accessibility/accessibility_to_cities/2015_v1_0` |
| Protected areas | `WCMC/WDPA/current/polygons` |
| Biomass carbon | `NASA/ORNL/biomass_carbon_density/v1` |

## Software

Windows, R 4.5.2 and packages data.table 1.18.6.1, sf 1.1.2, arrow 24.0.0, jsonlite 2.0.0, glmnet 5.1, ranger 0.18.0,
xgboost 3.2.1.1, quadprog 1.5.8, did 2.5.1, HonestDiD 0.2.8, ggplot2 4.0.3, ggspatial 1.1.10, rnaturalearth 1.2.0,
rnaturalearthdata 1.0.0, patchwork 1.3.2, scales 1.4.0. Run times were measured on the two machines below; the simulated samples of step 10 reported in the paper come from the server, all other results from the laptop.

| | TUM terminal server (TS15) | Laptop |
|---|---|---|
| Processor | Intel Xeon Gold 6240R, 2 x 24 cores, 96 logical processors, 2.4 GHz (up to 4.0 GHz) | AMD Ryzen AI 5 PRO 340, 6 cores, 12 logical processors, 2.0 GHz (up to 4.8 GHz) |
| Memory | 1.5 TB | 32 GB DDR5-5600 (28 GB usable) |
| Drive | 6 TB | 2 TB |
| System | Windows Server 2019 Standard, R 4.5.2 | Windows 11 Enterprise LTSC 2024, R 4.5.2 |
| R processes | 75 | 6 |
| Steps 01-09 | 2 h 40 min | 14 h 35 min |
| Step 10, 300 samples | 10 h 45 min (about 2.5 h per sample) | about 75 h (about 1.5 h per sample) |
| Steps 11-15 | under 1 min | under 1 min |
| Full run | 13 h 25 min | about 90 h |

Laptop times for step 10 are projected from 18 samples run there. Each R process needs about 1.5 GB of memory. The package and its outputs take about 100 MB of disk space, R 4.5.2 with the packages above about 0.9 GB.

## Instructions

From the package root, run `Rscript run_all.R [workers] [samples]`: `workers` is the number of parallel R processes
(default: number of cores minus 2) and `samples` the number of simulated samples in step 10 (default 300). In PowerShell,
`powershell -ExecutionPolicy Bypass -File run_all.ps1 -Workers 8` does the same. Both write one log per step to `logs/`.
The scripts can also be run one by one in the order below with `Rscript code/<script>` from the package root.

## Scripts

| Script | What it does | Writes | Results in the paper |
|----------|--------------------|-----------|---------|
| `01_main_estimates.R` | Effects inside footprints and rings, robustness specifications (one cross-fitting split) | `output/estimates/` | Tables 2, 3 and 6; Tables A6-A12; Figures 2-4 |
| `02_groups.R` | Effects for forested and open sites and for crop groups | `output/estimates/` | Table 4; Table A14 |
| `03_simulation_check.R` | Estimator on one simulated sample with known effects | `output/estimates/` | Appendix (check of the estimator) |
| `04_diagnostics.R` | Cohorts, contract and start-up timing, weight concentration | `output/numbers_diag.json` | Text (cohorts, contract timing, weights) |
| `05_split_medians.R` | Nine more cross-fitting splits; main-text estimates as medians of ten splits | `output/estimates/seeds/` | Estimates in Tables 2-4, 6 and 7 and in the text |
| `06_benchmarks.R` | Callaway-Sant'Anna benchmarks | `output/estimates/` | Tables 2 and 6; Table A13 |
| `07_further_checks.R` | Further checks (timing, comparison sets, covariates, countries, outcomes, footprints, siting) and 50 simulations | `output/checks/` | Table 7; Table A15 |
| `08_inference_checks.R` | Joint pre-test, Rambachan-Roth bounds, wild cluster bootstrap | `output/checks/` | Text (pre-trends, bounds, wild cluster bootstrap) |
| `09_landcover_checks.R` | Land cover of cleared pixels, oil palm, carbon density of cleared pixels | `output/checks/` | Text (cleared land, carbon density) |
| `10_simulation_splits.R` | Simulations of the ten-split procedure | `output/checks/simsplit_*.csv` | Text and appendix (simulations) |
| `11_checks_summary.R` | Medians and joint contrasts of the checks | `output/checks/` | Tables 4, 7 and A15 |
| `12_figures.R` | Figures | `output/figures/` | Figures 1-4 and A1 |
| `13_summary_numbers.R` | Summary numbers | `output/numbers.json` | Numbers in the text |
| `14_carbon.R` | Carbon released and its social cost (scenario) | `output/numbers_carbon.json` | Table 5 |
| `15_paper_tables.R` | Every table and every number in the text | `output/tables/` | All tables (`output/tables/latex/`); `numbers.tex` |

`code/00_setup.R` (paths, constants) and `code/00_functions.R` (the estimator) are sourced by every script.

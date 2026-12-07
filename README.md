# Code for "Amazonian Biomass Burning Drives Regional Air Pollution and Premature Mortality in South America"

This repository contains the analysis code used to produce the results, figures, and tables in the manuscript. Data sources (satellite, reanalysis, model, and health/population datasets) are described in the Methods section of the manuscript; this repository contains code only, not the underlying input data, which are too large to host here (see manuscript Data Availability statement).

## Before running anything

All scripts and notebooks were developed on the authors' own machines/HPC cluster and contain **hardcoded absolute file paths** at the top of each file (input data locations, output directories). Before running any script, update these paths to point to your own local copies of the input datasets described in the Methods section.

Required Python packages (non-exhaustive): `numpy`, `pandas`, `xarray`, `scipy`, `scikit-image`, `geopandas`, `shapely`, `cartopy`, `matplotlib`, `netCDF4`, `pyproj`, `xskillscore`. Fire hotspot regridding and country masking additionally require `cKDTree` (from `scipy.spatial`). Shell scripts require [CDO](https://code.mpimet.mpg.de/projects/cdo) (Climate Data Operators).

## Structure

### `fire_and_plume_analysis/`
Core analysis pipeline, in roughly the order it is applied:

- `Hotspots_FIRMS_API.py` — downloads the VIIRS (Suomi NPP) 375 m active-fire detections from the NASA FIRMS API and grids them onto the daily 0.75° CAMS grid (nearest cell, all detection types). This produced the hotspot grid used in the paper (`Hotspots_count_2013-2023_South_America_FIRMS.nc`). Needs a free FIRMS MAP_KEY (see the docstring).
- `Hotspots_to_netcdf.py` — grids a FIRMS archive CSV onto the same grid; it reproduces the API grid to r = 0.993 (daily cell values) with about 2% fewer detections. It replaces an earlier version that took the coordinates of each year's detections from the first rows of the whole archive, so that only 2013 was placed correctly (the corresponding notebook was removed).
- `Only_Amazon_burn_fires.py` / `.ipynb` — filters gridded pollution/plume objects to retain only those with a clear Amazonian origin (>=50% of initial extent within the biogeographic Amazon boundary). Run via `jobs/job_slurm_fire_only_amazon.sh`.
- `MPIC_tools.py` — shared utility library (country-code lookups via UNSD/GBD dictionaries, GBD region readers, and other helper functions) imported by several of the notebooks/scripts below.
- `Diagnostics_Amazon_Objects.ipynb` — Lagrangian plume-tracking diagnostics: seasonal/interannual pollutant-hotspot correlations, plume arrival statistics, distance/direction analysis, and lead-lag composites (Figures 2-5).
- `Animation_plumes.ipynb` — generates the plume-tracking animation/frames.
- `Validation_stations_CAMS.ipynb` — evaluates CAMS and ACAG PM products against ground station observations.
- `WRF_fire_amazon_SA.ipynb` — processes WRF-Chem sensitivity simulation output (baseline, no-Amazon-fires, no-South-America-fires) and isolates fire-attributable PM$_{2.5}$ contributions (Figure 6a-c).
- `Test_model_diff_and_validate_WRF.ipynb` — WRF-Chem model evaluation against surface stations and ACAG.
- `plot_WRF_Health.ipynb` / `plot_baseline_mortality.py` — combines WRF-Chem output with GBD mortality rates and SEDAC population data to estimate PM$_{2.5}$-attributable mortality at the gridcell and country level (Figure 6d-f, Table 1). Uses UNSD (not GBD) country codes to avoid mis-attributing small overseas territories (e.g., French Guiana) to their administering country; see the comment block in `MPIC_tools.py` for details.
- `Tendencies_fires_from_csv.ipynb` / `Tendencies_fires_from_nc.ipynb` — computes per-hexagon and country-level linear trends in annual active fire detections, 2013-2023 (Figure 7).
- `Fires_PAS_country.ipynb` — compares hotspot densities inside vs. outside protected areas by country (Figure S19).
- `validation_CAMS_mean_metrics.py` / `validation_WRF_ACAG_mean_metrics.py` — standalone versions of the station evaluations; print per-station metrics and the means (mean RMSE, mean Spearman rho) for CAMS, WRF-Chem and ACAG.
- `fire_trend_checks.py` — independent check of the fire-trend regressions (country totals and per-hexagon slopes) behind the fire-trend figure.
- `mortality_figures_corrected.py` — regenerates the main mortality figure (Fig. 7) and the SI per-capita map from the corrected `mort_NCD+LRI.nc`, with UNSD country masks.
- `revision_R1/` and `revision_R2/` — analysis scripts added in response to Reviewers 1 and 2 (sensitivity tests of the mortality estimate, frequency-weighted plume maps, composites with bootstrap intervals, city increase on plume days, Mann–Kendall/FDR fire changes); each folder has its own README.
- `maintenance/` — helper scripts used during the revision (path remapping, figure-label patching, running a figure notebook with output redirected to a scratch directory).
- `jobs/` — SLURM batch submission scripts for the long-running steps (the hotspot job refers to the earlier, removed version of the gridding).

### `acag_regridding/`
Shell scripts (using CDO) for spatially subsetting and conservatively regridding the global ACAG PM$_{2.5}$ product to the South America domain and CAMS/WRF-Chem grid.

## Notes

- Notebook outputs (plots, large embedded images) have been cleared before upload to keep the repository lightweight; re-run cells to regenerate figures.
- This code accompanies a specific manuscript submission and is provided for transparency and reproducibility rather than as a general-purpose package.

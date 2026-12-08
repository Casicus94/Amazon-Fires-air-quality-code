# Code for "Amazonian Biomass Burning Drives Regional Air Pollution and Premature Mortality in South America"

This repository contains the analysis code used to produce the results, figures, and tables in the manuscript. Data sources (satellite, reanalysis, model, and health/population datasets) are described in the Methods section of the manuscript; this repository contains code only, not the underlying input data, which are too large to host here (see manuscript Data Availability statement).

## Before running anything

All scripts and notebooks were developed on the authors' own machines/HPC cluster and contain **hardcoded absolute file paths** at the top of each file (input data locations, output directories). Before running any script, update these paths to point to your own local copies of the input datasets described in the Methods section.

Required Python packages (non-exhaustive): `numpy`, `pandas`, `xarray`, `scipy`, `scikit-image`, `geopandas`, `shapely`, `cartopy`, `matplotlib`, `netCDF4`, `pyproj`, `xskillscore`. Fire hotspot regridding and country masking additionally require `cKDTree` (from `scipy.spatial`). Shell scripts require [CDO](https://code.mpimet.mpg.de/projects/cdo) (Climate Data Operators).

## Figures and tables of the paper

| Figure / table | Code |
|---|---|
| Fig. 1, Fig. S3 (hotspots) | `revision_R2/hotspot_corr_maps_R2.py` |
| Fig. 2, Figs. S12–S18 (plume maps) | `revision_R2/plume_fields_freq_weighted_R2.py`, then `revision_R2/plot_plume_maps_freq_weighted_R2.py` |
| Fig. 3, Figs. S21–S24 (plume PM–hotspot correlations) | `revision_R2/hotspot_corr_maps_R2.py` |
| Fig. 4 (plume arrivals), Figs. S19–S20 (station means) | `Diagnostics_Amazon_Objects.ipynb` |
| Fig. 5 (composites) | `revision_R2/plot_fig5_composites_R2.py`; pooled timing test: `revision_R2/fig5_pooled_check_R2.py` |
| Fig. 6, Tables S2–S3 (increase on plume days) | `revision_R2/city_plume_days_vs_clean_days_R2.py`, `revision_R2/plot_fig6_plume_vs_clean_days_R2.py`, `revision_R2/make_si_city_tables_R2.py` |
| Fig. 7, Fig. S28 (PM2.5 and mortality) | `mortality_figures_corrected.py` |
| Table 1, Fig. 8 (country mortality) | `plot_WRF_Health.ipynb`; country values recomputed by `revision_R1/check_table1_linear_ratio_R1.py` |
| Sensitivity tests 1–4 (Sects. 2.10, 3.5) | `revision_R1/health_sensitivity_R1.py`, `revision_R1/who_mdb_ncd_lri_2019_2020.py`, `revision_R1/city_bias_uncertainty_R1.py`, `revision_R2/domain_bias_test_R2.py` |
| Fig. 9 (fire changes) | `revision_R2/fire_trends_mk_fdr_R2.py` |
| Fig. S1 (study area) | `revision_R2/study_area_map_R2.py` |
| Fig. S2, Figs. S4–S6 (baselines, CAMS evaluation) | `Validation_stations_CAMS.ipynb`, `validation_CAMS_mean_metrics.py` |
| Figs. S7–S8 (ACAG vs stations) | `Test_model_diff_and_validate_WRF.ipynb`, `validation_WRF_ACAG_mean_metrics.py` |
| Fig. S10 (WRF-Chem vs stations) | `revision_R2/wrf_vs_acag_maps_R2.py` |
| Figs. S9, S11 (WRF-Chem vs ACAG) | `revision_R2/wrf_vs_acag_maps_R2.py` |
| Fig. S25 (distance of plume onset) | `revision_R1/plume_distance_S25_R1.py` |
| Figs. S26–S27 (monthly WRF-Chem fire PM2.5) | `revision_R2/wrf_monthly_maps_R2.py` |
| Fig. S29 (protected areas) | `Fires_PAS_country.ipynb` |
| City values of WRF-Chem (Sect. 3.3.3) | `revision_R2/wrf_city_fire_contribution_R2.py` |

Paths in this table are relative to `fire_and_plume_analysis/`.

## Structure

### `fire_and_plume_analysis/`
Core analysis pipeline, in roughly the order it is applied:

- `Hotspots_FIRMS_API.py` — downloads the VIIRS (Suomi NPP) 375 m active-fire detections from the NASA FIRMS API and grids them onto the daily 0.75° CAMS grid (nearest cell, all detection types). This produced the hotspot grid used in the paper (`Hotspots_count_2013-2023_South_America_FIRMS.nc`). Needs a free FIRMS MAP_KEY (see the docstring).
- `Hotspots_to_netcdf.py` — grids a FIRMS archive CSV onto the same grid; it reproduces the API grid to r = 0.993 (daily cell values) with about 2% fewer detections. It replaces an earlier version that took the coordinates of each year's detections from the first rows of the whole archive, so that only 2013 was placed correctly (the corresponding notebook was removed).
- `Only_Amazon_burn_fires.py` / `.ipynb` — filters gridded pollution/plume objects to retain only those with a clear Amazonian origin (>=50% of initial extent within the hydrological Amazon Basin, `Amazonas.shp`). Run via `jobs/job_slurm_fire_only_amazon.sh`.
- `MPIC_tools.py` — shared utility library (country-code lookups via UNSD/GBD dictionaries, GBD region readers, and other helper functions) imported by several of the notebooks/scripts below.
- `Diagnostics_Amazon_Objects.ipynb` — Lagrangian plume-tracking diagnostics: seasonal/interannual pollutant-hotspot correlations, plume arrival statistics, distance/direction analysis, and lead-lag composites (original versions of Figs. 1-5; the revised Figs. 1, 2, 3 and 5 are made by the `revision_R2/` scripts listed below).
- `Animation_plumes.ipynb` — generates the plume-tracking animation/frames.
- `Validation_stations_CAMS.ipynb` — evaluates CAMS and ACAG PM products against ground station observations.
- `WRF_fire_amazon_SA.ipynb` — processes WRF-Chem sensitivity simulation output (baseline, no-Amazon-fires, no-South-America-fires) and isolates fire-attributable PM$_{2.5}$ contributions (Fig. 7a-c).
- `Test_model_diff_and_validate_WRF.ipynb` — WRF-Chem model evaluation against surface stations and ACAG.
- `plot_WRF_Health.ipynb` / `plot_baseline_mortality.py` — combines WRF-Chem output with GBD mortality rates and SEDAC population data to estimate PM$_{2.5}$-attributable mortality at the grid-cell and country level (Fig. 7d-f, Table 1). Uses UNSD (not GBD) country codes to avoid mis-attributing small overseas territories (e.g., French Guiana) to their administering country; see the comment block in `MPIC_tools.py` for details.
- `Tendencies_fires_from_csv.ipynb` / `Tendencies_fires_from_nc.ipynb` — original per-hexagon and country-level changes in annual fire detections, 2013-2023; replaced in the revision by `revision_R2/fire_trends_mk_fdr_R2.py` (Sen slope, Mann–Kendall test, FDR; Fig. 9).
- `Fires_PAS_country.ipynb` — compares hotspot densities inside vs. outside protected areas by country (Fig. S29).
- `validation_CAMS_mean_metrics.py` / `validation_WRF_ACAG_mean_metrics.py` — standalone versions of the station evaluations; print per-station metrics and the means (mean RMSE, mean Spearman rho) for CAMS, WRF-Chem and ACAG.
- `fire_trend_checks.py` — independent check of the fire-trend regressions (country totals and per-hexagon slopes) behind the fire-trend figure.
- `mortality_figures_corrected.py` — regenerates the mortality figure (Fig. 7) and the per-capita map (Fig. S28) from the corrected `mort_NCD+LRI.nc`, with UNSD country masks.
- `revision_R1/` and `revision_R2/` — analysis scripts added in response to Reviewers 1 and 2 (sensitivity tests of the mortality estimate, frequency-weighted plume maps, composites with bootstrap intervals, city increase on plume days, Mann–Kendall/FDR fire changes); each folder has its own README.
- `maintenance/` — helper scripts used during the revision (path remapping, figure-label patching, running a figure notebook with output redirected to a scratch directory).
- `jobs/` — SLURM batch submission scripts for the long-running steps (the hotspot job refers to the earlier, removed version of the gridding).

### `acag_regridding/`
Shell scripts (using CDO) for spatially subsetting and conservatively regridding the global ACAG PM$_{2.5}$ product to the South America domain and CAMS/WRF-Chem grid.

## Notes

- Notebook outputs (plots, large embedded images) have been cleared before upload to keep the repository lightweight; re-run cells to regenerate figures.
- This code accompanies a specific manuscript submission and is provided for transparency and reproducibility rather than as a general-purpose package.

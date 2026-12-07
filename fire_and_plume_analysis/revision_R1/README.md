# Revision R1 (ACP, Reviewer 1) — analysis scripts

No new simulations; all use existing WRF-Chem output, ACAG, GBD/FUSION mortality file and the FIRMS hotspot grid.

- `hotspot_stats_R1.py` — share of VIIRS hotspots inside/outside the Amazon per season (Fig. 1 comment) and annual Amazon totals relative to 2020 (representativeness of 2020). Output `Figures_paper/R1_hotspot_stats_{seasonal,annual}.csv`.
- `health_sensitivity_R1.py` — (A) proportional (published) vs non-linear "subtraction" mortality using the FUSION AF curve recovered from `mort_NCD+LRI.nc`; (B) COVID-19: urban exposure +5/10/20 %; (D) scaling of avoided deaths with annual Amazon hotspots. Output `Figures_paper/R1_health_sensitivity*.csv`.
- `check_table1_linear_ratio_R1.py` — verifies that Table 1 = baseline mortality × WRF PM ratio, cell by cell.
- `wrf_validation_without_halving_R1.py` — WRF-Chem monthly validation without the `/2` factor present in the validation notebook (see note in the response file).
- `../maintenance/doi_audit.py` — checks all cited DOIs against Crossref.
- `plume_vs_wrf_R1.py` — Major comment 3: conditional (Fig. 2) vs frequency-weighted plume PM2.5, number of plume days, and spatial correlation with the WRF-Chem Amazon-fire contribution (2020). Outputs `Figures_paper/R1_plume_vs_wrf_stats.csv` and the SI figure `Figures_paper/Plume_conditional_vs_weighted.jpg` (Fig. S17).
- `city_bias_uncertainty_R1.py` — avoided deaths when cells within 50 km of the 8 PM2.5 cities are corrected with the ACAG and WRF-Chem (after /2) monthly NMB; bounds for the WRF bias in fire vs non-fire PM. Output `Figures_paper/R1_city_bias_uncertainty.csv`.

- `who_mdb_ncd_lri_2019_2020.py` — deaths from NCD and LRI in 2019 and 2020 in the 10 South American countries of the WHO Mortality Database (ICD-10 list 104) and the resulting change in the deaths avoided without Amazonian fires when 2019 baseline deaths are used (Sect. 2.10). Usage: `python3 who_mdb_ncd_lri_2019_2020.py /path/to/WHO_MDB`.
- `plume_distance_S25_R1.py` — re-implements the city-arrival steps of `../Diagnostics_Amazon_Objects.ipynb` (station peak days, objects covering the city cell, size and duration thresholds, onset location) and computes the onset-to-city distance of every plume; reproduces the Fig. 4 counts exactly and draws Fig. S25 with 300 km bins covering all plumes (130–3,446 km; the original bins, 300–3,000 km, left some plumes out). Outputs `Figures_paper/R1_plume_onset_distances.csv` and `Figures_paper/Distance_onset_to city_plumes.jpg`.

# Revision R2 (ACP, Reviewer 2) — analysis scripts

No new simulations; all use the CAMS plume label files, the station data, the existing WRF-Chem output, and the VIIRS (FIRMS) hotspots.

Plume maps (Fig. 2, Figs. S12–S18)
- `plume_fields_freq_weighted_R2.py` — conditional and frequency-weighted plume fields (seasonal, yearly, 2013–2023) and number of plume days from `filtered_labels_<var>_onset_in_amazon.nc`. Output `Processed_R2/plume_fields_<var>.nc`.
- `plot_plume_maps_freq_weighted_R2.py` — new Fig. 2 (`Seas_pm2p5_freqw.jpg`), Figs. S12–S16 and S18 (`*_freqw.jpg`), Fig. S17 (`Plume_conditional_vs_weighted_R2.jpg`: conditional mean, plume days, and comparison of the frequency-weighted plume PM2.5 with the WRF-Chem Amazonian-fire contribution of 2020; panel l compares the 2013–2023 plume mean with the 2020 WRF-Chem field, i.e. spatial patterns only; WRF-Chem was run only for 2020), and `R2_plume_maps_stats.csv`.

Composites (Fig. 5)
- `plot_fig5_composites_R2.py` — plume-mean composites around the arrival, 24-h running mean, bootstrap 95 % interval over plumes (5000 resamples), drawn where n ≥ 2. Output `Composites_plume_arrival_R2.jpg`.
- `fig5_pooled_check_R2.py` — timing of the maximum of the plume mean for each plume, all arrivals pooled (most composites contain few plumes): maximum before the arrival in 62 of 103 plumes vs ≈40 expected from the share of each plume's duration before its arrival. Output `R2_fig5_pooled_check.csv`.

City increase on plume days (Fig. 6, Tables S2–S3)
- `city_plume_days_vs_clean_days_R2.py` — plume days from CAMS (any 3-hourly step with a plume over the city cell); increase = daily mean (station or CAMS city cell) minus the mean of plume-free days of the same month and year (≥ 5 clean days); relative increase = Σ excess / Σ reference; block bootstrap over month-years. Outputs `R2_city_plume_vs_clean_days*.csv`.
- `plot_fig6_plume_vs_clean_days_R2.py` — new Fig. 6 (`City_increase_plume_days.jpg`) and seasonal values (`R2_city_plume_vs_clean_days_by_season.csv`).
- `make_si_city_tables_R2.py` — LaTeX for Tables S2 and S3 (`R2_SI_city_tables.tex`).
- `city_enhancement_R2.py`, `city_enhancement_no_criterion_R2.py`, `station_anomaly_on_arrival_R2.py`, `arrivals_without_station_criterion_R2.py` — arrival-day values above the Cusworth et al. (2018) baseline and above the same-month mean, with and without the station-peak criterion (Table S3).
- `montevideo_fig6_check_R2.py` — check of the discussion-version Fig. 6 for Montevideo (plume-object mean vs CAMS city cell vs station, 16 Aug 2019).
- `plot_fig6_city_enhancement_R2.py` — intermediate version of Fig. 6 (arrival days), superseded by `plot_fig6_plume_vs_clean_days_R2.py`.
- `wrf_city_fire_contribution_R2.py` — annual, peak-month and Aug–Oct Amazonian-fire PM2.5 (PM10 for Cochabamba) at the cities from the WRF-Chem runs. Output `R2_wrf_city_fire_contribution.csv`.

Fire changes (Fig. 9)
- `fire_trends_mk_fdr_R2.py` — VIIRS vegetation-fire detections (type 0) per ~0.6° hexagon over South America; Sen slope, Mann–Kendall test, Benjamini–Hochberg FDR (α = 0.10); cells dominated by non-vegetation heat sources excluded; national totals with Sen slope and Mann–Kendall p. Output `Trend_fires_countries_R2.jpg`.

WRF-Chem evaluation against ACAG and model-bias test (Figs. S9, S11; Test 4)
- `wrf_vs_acag_maps_R2.py` — Figs. S9 and S11: monthly and annual WRF-Chem PM2.5 (2020) against ACAG and, annual, against the stations, with the same WRF-Chem values as the station evaluation of Fig. S10; colour limits at the 1st–99th percentiles of the land values. Outputs `WRF_vs_ACAG_monthly.pdf`, `WRF_vs_ACAG_sta_yearly.pdf`, `R2_wrf_eval_halved_summary.csv`.
- `domain_bias_test_R2.py` — Test 4 over the whole domain: fire share of every grid cell corrected with the annual WRF-Chem bias against ACAG, b = PM_ref/C − 1, bias entirely in the non-fire (f(1+b)) or in the fire PM2.5 (f(1+b) − b), all cells or only b > 0. Output `R2_domain_bias_test.csv`.
- `wrf_monthly_maps_R2.py` — Figs. S26–S27: monthly PM2.5 added by Amazonian and by all South American fires (WRF-Chem 2020), same WRF-Chem values as Figs. 7, S9–S11; non-linear colour levels.

Map style (all maps): colour levels that resolve both the low values far from the sources and the maxima (non-linear where the values span orders of magnitude) and a very faint dotted grid.
- `hotspot_corr_maps_R2.py` — Fig. 1 (seasonal hotspots), Fig. S3 (annual hotspots), Fig. 3 and Figs. S21–S24 (correlations), from `Diagnostics_Amazon_Objects.ipynb`.
- `study_area_map_R2.py` — Fig. S1 (study area, WRF-Chem domain, hydrological Amazon Basin), from `Test_model_diff_and_validate_WRF.ipynb`.
- `../mortality_figures_corrected.py` — Fig. 7 and Fig. S28; WRF-Chem values as in Figs. S9–S11.
- `plot_plume_maps_freq_weighted_R2.py` — Figs. 2, S12–S18 (S17j with the same WRF-Chem values and the same colour levels as Fig. 2).

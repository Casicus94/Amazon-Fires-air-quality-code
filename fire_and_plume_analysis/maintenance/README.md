# maintenance/ — helper scripts used for the manuscript revision (Aug–Oct 2026)
- `remap_paths_cluster_to_local.py` — cluster path prefix -> local path in notebook source cells.
- `patch_figs456_labels_and_letters.py` — Figs 4/5/6: Cayenne label, (a)-(h) panel letters on Fig 6.
- `patch_city_display_names.py` — Bogotá / Vitória / São Paulo / Cochabamba / Cayenne display names in all figure notebooks.
- `patch_panel_letters.py` — adds (a), (b), ... panel letters to the SI figures that had none (CAMS/ACAG/WRF metric panels, baselines, station bars, monthly WRF maps). Idempotent.
- `run_notebook_in_scratch.py` — execute a notebook copy with figure output redirected to a scratch dir.
Analysis scripts live one level up: validation_CAMS_mean_metrics.py, validation_WRF_ACAG_mean_metrics.py,
fire_trend_checks.py, mortality_figures_corrected.py.
- `check_hotspot_correlations.py` — compares the hotspot–plume correlation maps obtained with the old hotspot grid and with the FIRMS VIIRS S-NPP grid (`Hotspots_count_2013-2023_South_America_FIRMS.nc`): fraction of significant positive/negative cells per season for PM2.5, PM10 and TCCO, and the values near each study city. Output: `Figures_paper/hotspot_correlation_stats_old_vs_firms.csv`.

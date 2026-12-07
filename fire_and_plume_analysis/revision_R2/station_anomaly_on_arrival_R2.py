"""R2 (major 6/7, observations): station PM on plume-arrival days vs the station
climatology of the same calendar month (all years). Input: R2_city_vs_plume_mean_at_arrival.csv.
Output: Figures_paper/R2_station_anomaly_on_arrival.csv"""
import numpy as np, pandas as pd
from scipy import stats
R = "/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/"
a = pd.read_csv(R + "Figures_paper/R2_city_vs_plume_mean_at_arrival.csv", parse_dates=["arrival"])
a = a.drop_duplicates(["city", "object"])
out = []
for city, g in a.groupby("city"):
    var = "pm10" if city == "Bolivia" else "pm2p5"
    st = pd.read_csv(R + f"Station_data/{var}_{city}.csv", sep=";", index_col=0, parse_dates=True)
    col = f"{var}_{city}"; st[col] = pd.to_numeric(st[col], errors="coerce")
    d = st[col].resample("D").mean()
    clim = d.groupby(d.index.month).mean()
    days = g.arrival.dt.normalize()
    obs = d.reindex(days).values
    anom = obs - clim.reindex(days.dt.month).values
    ok = np.isfinite(anom)
    if ok.sum() == 0:
        out.append(dict(city=city, n_plumes=len(g), n_with_obs=0)); continue
    t = stats.wilcoxon(anom[ok]) if ok.sum() >= 5 else None
    out.append(dict(city=city, n_plumes=len(g), n_with_obs=int(ok.sum()),
                    station_on_arrival=round(np.nanmean(obs), 1),
                    monthly_climatology=round(np.nanmean(clim.reindex(days.dt.month).values[ok]), 1),
                    mean_anomaly=round(np.nanmean(anom), 1), median_anomaly=round(np.nanmedian(anom), 1),
                    frac_positive=round(float((anom[ok] > 0).mean()), 2),
                    wilcoxon_p=round(t.pvalue, 3) if t else np.nan,
                    cams_city_cell=round(g.cams_city_cell_daily.values[ok].mean(), 1),
                    plume_mean=round(g.plume_mean_at_arrival.values[ok].mean(), 1)))
df = pd.DataFrame(out)
df.to_csv(R + "Figures_paper/R2_station_anomaly_on_arrival.csv", index=False)
pd.set_option("display.width", 220); print(df.to_string(index=False))

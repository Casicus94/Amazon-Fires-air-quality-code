"""New Fig. 6 (R2 major comment 6): particulate matter AT THE CITIES during the plume arrivals of Fig. 4.
(a) station daily mean on the arrival day minus the station baseline (mean of the 2 lowest weekly means of the year)
(b) station daily mean on the arrival day minus the station mean of the same calendar month (all years)
(c) CAMS at the city grid cell on the arrival day minus the CAMS baseline computed in the same way
Dots: individual plume arrivals (colour = season); black: mean and bootstrap 95% interval; n below the city name.
Input: Figures_paper/R2_city_enhancement_per_arrival.csv (city_enhancement_R2.py)
Output: Figures_paper/City_enhancement_plume_arrivals.jpg"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
df = pd.read_csv(R + 'Figures_paper/R2_city_enhancement_per_arrival.csv')
order = ['Guyana', 'Bogota', 'Quito', 'Lima', 'Bolivia', 'Vitoria', 'SaoPaulo', 'Montevideo']
name = {'Guyana': 'Cayenne', 'Bogota': 'Bogotá', 'Quito': 'Quito', 'Lima': 'Lima', 'Bolivia': 'Cochabamba\n(PM$_{10}$)',
        'Vitoria': 'Vitória', 'SaoPaulo': 'São Paulo', 'Montevideo': 'Montevideo'}
col = {'DJF': '#0072B2', 'MAM': '#009E73', 'JJA': '#E69F00', 'SON': '#D55E00'}   # Okabe-Ito
rng = np.random.default_rng(1)
YMAX = 66
panels = [('enh_station', '(a) Station, arrival day minus station baseline'),
          ('anom_station', '(b) Station, arrival day minus same-month station mean'),
          ('enh_cams', '(c) CAMS at the city grid cell, arrival day minus CAMS baseline')]
plt.rcParams.update({'font.size': 12})
fig, axs = plt.subplots(3, 1, figsize=(11, 13), sharex=True)
for ax, (m, ttl) in zip(axs, panels):
    for i, c in enumerate(order):
        g = df[df.city == c]
        x = g[m].dropna()
        if x.empty:
            ax.text(i, 0.5 * YMAX if m != 'anom_station' else 10, 'no station\ndata', ha='center', va='center',
                    fontsize=10, color='0.4')
            ax.text(i, 0.94, 'n = 0', transform=ax.get_xaxis_transform(), ha='center', fontsize=10)
            continue
        jit = rng.uniform(-0.18, 0.18, len(g))
        for (_, r), j in zip(g.iterrows(), jit):
            if np.isfinite(r[m]):
                y = min(r[m], YMAX - 1)
                ax.scatter(i + j, y, s=28, color=col[r.season], alpha=0.85, edgecolor='none',
                           marker='^' if r[m] > YMAX else 'o', zorder=2)
                if r[m] > YMAX:
                    ax.text(i + j + 0.06, YMAX - 3, f'{r[m]:.0f}', fontsize=9)
        mu = x.mean()
        if len(x) > 1:
            boot = [rng.choice(x.values, len(x)).mean() for _ in range(5000)]
            ax.errorbar(i + 0.32, mu, yerr=[[mu - np.percentile(boot, 2.5)], [np.percentile(boot, 97.5) - mu]],
                        fmt='D', color='k', ms=6, capsize=3, zorder=3)
        else:
            ax.plot(i + 0.32, mu, 'D', color='k', ms=6, zorder=3)
        ax.text(i, 0.94, f'n = {len(x)}', transform=ax.get_xaxis_transform(), ha='center', fontsize=10)
    ax.axhline(0, color='0.3', lw=0.8)
    ax.set_ylim(-20 if m == 'anom_station' else -8, YMAX)
    ax.set_ylabel(r'$\mu$g m$^{-3}$')
    ax.set_title(ttl, loc='left', fontsize=13)
    ax.grid(axis='y', alpha=0.3)
axs[-1].set_xticks(range(len(order)))
axs[-1].set_xticklabels([name[c] for c in order])
axs[-1].tick_params(axis='x', pad=6)
h = [Line2D([], [], marker='o', ls='', color=v, label=k) for k, v in col.items()]
h.append(Line2D([], [], marker='D', ls='-', color='k', label='mean and 95% interval'))
axs[0].legend(handles=h, ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.32), frameon=False)
plt.tight_layout()
plt.savefig(R + 'Figures_paper/City_enhancement_plume_arrivals.jpg', dpi=300, bbox_inches='tight')
print('saved')

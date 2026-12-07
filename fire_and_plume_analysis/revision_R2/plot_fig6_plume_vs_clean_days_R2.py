"""New Fig. 6 (R2 major comment 6): increase of particulate matter at the cities on days with an Amazonian plume
over the city, relative to plume-free days of the same month and year (city_plume_days_vs_clean_days_R2.py).
(a) station, ug m-3          (b) CAMS city grid cell, ug m-3
(c) station, %               (d) CAMS city grid cell, %
For each city and season: mean increase (in c, d: sum of increases / sum of clean-day references x 100) and its 95%
interval from a bootstrap over month-years (5000 resamples; consecutive plume days are not independent). The number
next to each symbol is the number of plume days with data; seasons with one month-year have no interval.
Colours: blue (DJF, MAM; few fires), light salmon and red (JJA, SON; fire season).
Outputs: Figures_paper/City_increase_plume_days.jpg, Figures_paper/R2_city_plume_vs_clean_days_by_season.csv"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/'
df = pd.read_csv(R + 'Figures_paper/R2_city_plume_vs_clean_days.csv')
order = ['Guyana', 'Bogota', 'Quito', 'Lima', 'Bolivia', 'Vitoria', 'SaoPaulo', 'Montevideo']
name = {'Guyana': 'Cayenne', 'Bogota': 'Bogotá', 'Quito': 'Quito', 'Lima': 'Lima', 'Bolivia': 'Cochabamba\n(PM$_{10}$)',
        'Vitoria': 'Vitória', 'SaoPaulo': 'São Paulo', 'Montevideo': 'Montevideo'}
SEAS = ['DJF', 'MAM', 'JJA', 'SON']
col = {'DJF': 'royalblue', 'MAM': 'lightskyblue', 'JJA': 'lightsalmon', 'SON': 'red'}
off = dict(zip(SEAS, [-0.3, -0.1, 0.1, 0.3]))
rng = np.random.default_rng(1)


def stats(g):
    blocks = [b for _, b in g.groupby('ym')]
    def f(bs):
        e = np.concatenate([b.excess.values for b in bs]); c = np.concatenate([b.clean_ref.values for b in bs])
        return e.mean(), 100 * e.sum() / c.sum()
    m = f(blocks)
    if len(blocks) > 1:
        bt = np.array([f([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))]) for _ in range(5000)])
        lo, hi = np.percentile(bt, [2.5, 97.5], axis=0)
    else:
        lo = hi = (np.nan, np.nan)
    return dict(n_days=len(g), n_months=len(blocks), clean_ref=g.clean_ref.mean(), excess=m[0], excess_lo=lo[0],
                excess_hi=hi[0], rel_pct=m[1], rel_lo=lo[1], rel_hi=hi[1])


rows = []
for (src, c, s), g in df.groupby(['source', 'city', 'season']):
    rows.append(dict(source=src, city=c, season=s, **stats(g)))
st = pd.DataFrame(rows)
st.to_csv(R + 'Figures_paper/R2_city_plume_vs_clean_days_by_season.csv', index=False, float_format='%.3f')

panels = [('station', 'excess', '(a) Station', r'$\mu$g m$^{-3}$'),
          ('cams', 'excess', '(b) CAMS, city grid cell', r'$\mu$g m$^{-3}$'),
          ('station', 'rel', '(c) Station', '%'),
          ('cams', 'rel', '(d) CAMS, city grid cell', '%')]
plt.rcParams.update({'font.size': 12})
fig, axs = plt.subplots(2, 2, figsize=(15, 9.5), sharex=True)
for ax, (src, m, ttl, unit) in zip(axs.ravel(), panels):
    k = ('excess', 'excess_lo', 'excess_hi') if m == 'excess' else ('rel_pct', 'rel_lo', 'rel_hi')
    for i, c in enumerate(order):
        sub = st[(st.source == src) & (st.city == c)]
        if sub.empty:
            ax.text(i, 0.5, 'no station\ndata', transform=ax.get_xaxis_transform(), ha='center', va='center',
                    fontsize=10, color='0.4')
            continue
        for _, r in sub.iterrows():
            x, y, lo, hi = i + off[r.season], r[k[0]], r[k[1]], r[k[2]]
            if np.isfinite(lo):
                ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], fmt='o', color=col[r.season], ms=7, capsize=3,
                            mec='k', mew=0.5, zorder=3)
            else:
                ax.plot(x, y, 'o', color=col[r.season], ms=7, mec='k', mew=0.5, zorder=3)
            top = hi if np.isfinite(hi) else y
            ax.annotate(f'{int(r.n_days)}', (x, top), xytext=(0, 3), textcoords='offset points', ha='center',
                        va='bottom', fontsize=8)
    for i in range(len(order) - 1):
        ax.axvline(i + 0.5, color='0.85', lw=0.8, zorder=0)
    ax.axhline(0, color='0.3', lw=0.8)
    ax.set_ylabel(unit)
    ax.set_title(ttl, loc='left', fontsize=13)
    ax.grid(axis='y', alpha=0.3)
    ax.set_xlim(-0.5, len(order) - 0.5)
for ax in axs[-1]:
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([name[c] for c in order], rotation=90)
h = [Line2D([], [], marker='o', ls='-', color=col[s], mec='k', mew=0.5, label=s) for s in SEAS]
plt.tight_layout(rect=(0, 0, 1, 0.93))
fig.legend(handles=h, ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.0), frameon=False,
           title='Mean and 95% interval; number = plume days with data', title_fontsize=11)
plt.savefig(R + 'Figures_paper/City_increase_plume_days.jpg', dpi=300, bbox_inches='tight')
print(st.round(1).to_string(index=False))

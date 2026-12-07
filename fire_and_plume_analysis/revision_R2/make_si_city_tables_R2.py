"""LaTeX tables for the Supplement (R2 major comment 6).
Table S2: increase at the cities on plume days relative to clean days of the same month and year, station and CAMS
          (R2_city_plume_vs_clean_days_summary.csv, all seasons together).
Table S3: other city-level metrics on the plume-arrival days of Fig. 4 (R2_city_enhancement_summary.csv) and on all
          arrivals without the station-peak criterion (R2_city_enhancement_no_criterion_summary.csv).
Output: Figures_paper/R2_SI_city_tables.tex"""
import numpy as np, pandas as pd
R = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Figures_paper/'
order = ['Guyana', 'Bogota', 'Quito', 'Lima', 'Bolivia', 'Vitoria', 'SaoPaulo', 'Montevideo']
name = {'Guyana': 'Cayenne', 'Bogota': "Bogot\\'a", 'Quito': 'Quito', 'Lima': 'Lima', 'Bolivia': 'Cochabamba (PM$_{10}$)',
        'Vitoria': "Vit\\'oria", 'SaoPaulo': "S\\~ao Paulo", 'Montevideo': 'Montevideo', 'ALL': 'All cities'}
FEW = 15
f = lambda m, lo, hi, d=1: '--' if not np.isfinite(m) else (f'{m:+.{d}f}' + (f' ({lo:.{d}f} to {hi:.{d}f})' if np.isfinite(lo) else ''))
s = pd.read_csv(R + 'R2_city_plume_vs_clean_days_summary.csv')
s = s[s.seasons == 'all'].set_index(['source', 'city'])
L = [r'\begin{table}[ht]', r'\centering\small',
     r'\caption{Increase of particulate matter at the cities on the days with an Amazon-origin plume over the city grid cell, relative to the plume-free days of the same month and year (Sect.~2.6 and Fig.~6 of the main text), for all seasons together. $n$: plume days with data. Mean increase in $\mu$g m$^{-3}$ and in percent of the plume-free reference, with the 95\% interval from a bootstrap over month-years in parentheses. PM$_{2.5}$, except PM$_{10}$ for Cochabamba, which has no station data on the plume days. $^{*}$Fewer than 15 plume days: the values are reported for completeness but are uncertain.}',
     r'\label{tab:city_increase}', r'\resizebox{\textwidth}{!}{\begin{tabular}{lrllrll}', r'\hline',
     r' & \multicolumn{3}{c}{Station} & \multicolumn{3}{c}{CAMS, city grid cell} \\',
     r'City & $n$ & $\mu$g m$^{-3}$ & \% & $n$ & $\mu$g m$^{-3}$ & \% \\', r'\hline']
for c in order + ['ALL']:
    row = [name[c]]
    for src in ['station', 'cams']:
        if (src, c) in s.index:
            r = s.loc[(src, c)]; n = int(r.n_days)
            row += [f'{n}' + ('$^{*}$' if n < FEW else ''), f(r.excess, r.excess_lo, r.excess_hi), f(r.rel_pct, r.rel_lo, r.rel_hi, 0)]
        else:
            row += ['0', '--', '--']
    if c == 'ALL':
        L.append(r'\hline')
    L.append(' & '.join(row) + r' \\')
L += [r'\hline', r'\end{tabular}}', r'\end{table}', '']

e = pd.read_csv(R + 'R2_city_enhancement_summary.csv').set_index(['metric', 'city'])
nc = pd.read_csv(R + 'R2_city_enhancement_no_criterion_summary.csv').set_index(['metric', 'city'])
def g(tab, m, c):
    if (m, c) not in tab.index or not tab.loc[(m, c)].n > 0:
        return '--', '0'
    r = tab.loc[(m, c)]
    return f(r['mean'], r.lo, r.hi), str(int(r.n))
L += [r'\begin{table}[ht]', r'\centering\small',
      r'\caption{Other city-level metrics on the plume-arrival days ($\mu$g m$^{-3}$; mean and bootstrap 95\% interval over arrivals). Columns 2--5: the arrivals of Fig.~4 of the main text, identified with the station-peak criterion (Sect.~2.5): station daily mean on the arrival day minus the station baseline (mean of the two least polluted Sunday--Saturday weeks of the year; Cusworth et al., 2018), station minus the station mean of the same calendar month over all years, and CAMS at the city grid cell minus the CAMS baseline computed in the same way. Columns 6--7: all arrivals with the size and duration thresholds of Fig.~4 but without the station-peak criterion, station minus the same-month station mean. The station-peak criterion selects days with high observed concentrations and therefore biases the station values upward; the clean-day comparison of Table~\ref{tab:city_increase} and Fig.~6 avoids this selection.}',
      r'\label{tab:city_other}', r'\resizebox{\textwidth}{!}{\begin{tabular}{lrlllrl}', r'\hline',
      r' & \multicolumn{4}{c}{Arrivals of Fig.~4} & \multicolumn{2}{c}{No station-peak criterion} \\',
      r'City & $n$ & Station $-$ baseline & Station $-$ month & CAMS $-$ baseline & $n$ & Station $-$ month \\', r'\hline']
for c in order + ['ALL']:
    a, n1 = g(e, 'enh_station', c); b, _ = g(e, 'anom_station', c); cc, nca = g(e, 'enh_cams', c); d, n2 = g(nc, 'anom_station', c)
    if c == 'ALL':
        L.append(r'\hline')
    L.append(' & '.join([name[c], n1, a, b, cc + (f' [{nca}]' if nca != n1 else ''), n2, d]) + r' \\')
L += [r'\hline', r'\end{tabular}}',
      r'\\[2pt]{\footnotesize Numbers in brackets: arrivals with CAMS values when they differ from those with station data.}',
      r'\end{table}']
import re
T = re.sub(r'(?<![-\w{])-(\d)', r'$-$\1', '\n'.join(L))
open(R + 'R2_SI_city_tables.tex', 'w').write(T)
print(T)

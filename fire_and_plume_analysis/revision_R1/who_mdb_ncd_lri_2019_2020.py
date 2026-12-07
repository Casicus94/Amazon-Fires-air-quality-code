"""Deaths from NCD and LRI in 2019 and 2020 in the South American countries of the WHO
Mortality Database (ICD-10 detailed list 104), to estimate how much the COVID-19 pandemic
raised the baseline deaths used in the health assessment. Usage:
python3 -I who_mdb_ncd_lri_2019_2020.py /path/to/WHO_MDB"""
import sys, pandas as pd
W = sys.argv[1]
cc = {2020:'Argentina',2070:'Brazil',2120:'Chile',2130:'Colombia',2180:'Ecuador',2210:'French Guiana',
      2260:'Guyana',2360:'Paraguay',2370:'Peru',2460:'Uruguay'}
d = pd.concat(pd.read_csv(f'{W}/Morticd10_part{p}', usecols=['Country','Year','List','Cause','Sex','Deaths1'],
              dtype={'Cause':str,'List':str}, low_memory=False) for p in (5, 6))
d = d[d.Country.isin(cc) & d.Year.isin([2019, 2020]) & (d.List == '104')]
def group(c):
    c = str(c); L, n = c[0], c[1:3]
    n = int(n) if n.isdigit() else -1
    if L == 'U': return 'COVID'
    if L == 'J' and 9 <= n <= 22: return 'LRI'
    if L in 'AB' or L in 'OP' or (L == 'J' and n <= 6) or (L == 'G' and n <= 4) \
       or (L == 'D' and 50 <= n <= 53) or (L == 'E' and 40 <= n <= 64): return 'CMNN'
    if L in 'VWXYST': return 'Injury'
    if L == 'R': return 'Ill-defined'
    return 'NCD'
d['g'] = d.Cause.map(group)
t = d.groupby(['Country','Year','g']).Deaths1.sum().unstack('g').fillna(0)
t['NCD+LRI'] = t.NCD + t.LRI
r = (t.xs(2020, level='Year') / t.xs(2019, level='Year'))[['NCD','LRI','NCD+LRI']]
r.index = [cc[i] for i in r.index]
print((100 * (r - 1)).round(1))
tot = t.groupby(level='Year').sum()
print('All 10 countries, % change 2019->2020:', (100 * (tot.loc[2020] / tot.loc[2019] - 1))[['NCD','LRI','NCD+LRI','COVID']].round(1).to_dict())
print('COVID deaths 2020:', int(tot.loc[2020,'COVID']))

# Effect on the deaths avoided without Amazonian fires (Table 2: Baseline minus No Am. Fires):
# attributable deaths scale linearly with the baseline deaths, so with 2019 baseline deaths
# each country's avoided deaths would be divided by (1 + r).
base = {'Argentina':25743,'Bolivia':9751,'Brazil':92090,'Chile':10950,'Colombia':24842,'Ecuador':7326,
        'French Guiana':216,'Guyana':387,'Panama':1539,'Paraguay':4063,'Peru':15502,'Suriname':301,
        'Uruguay':2052,'Venezuela':19192}
noam = {'Argentina':23052,'Bolivia':3441,'Brazil':78638,'Chile':10850,'Colombia':22218,'Ecuador':6249,
        'French Guiana':215,'Guyana':387,'Panama':1508,'Paraguay':2917,'Peru':11224,'Suriname':301,
        'Uruguay':1968,'Venezuela':17936}
av = {k: base[k] - noam[k] for k in base}
covered = sum(av[k] for k in r.index); total = sum(av.values())
adj = sum(av[k] / r.loc[k, 'NCD+LRI'] if k in r.index else av[k] for k in av)
print(f'avoided deaths {total}, covered by WHO MDB {100*covered/total:.0f}%, with 2019 baseline {adj:.0f} ({100*(adj/total-1):+.1f}%)')
pos = sum(av[k] / r.loc[k, 'NCD+LRI'] if (k in r.index and r.loc[k, 'NCD+LRI'] > 1) else av[k] for k in av)
print(f'removing only the increases (countries with r>1): {pos:.0f} ({100*(pos/total-1):+.1f}%)')

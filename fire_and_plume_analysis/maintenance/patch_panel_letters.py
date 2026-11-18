"""Add panel letters (a), (b), ... to SI figures whose panels had none.
Patches the plotting cells of Validation_stations_CAMS, Test_model_diff_and_validate_WRF and
Diagnostics_Amazon_Objects notebooks (idempotent). usage: python patch_panel_letters.py nb1.ipynb nb2.ipynb ..."""
import json, re, sys

def patch_cell(s):
    o = s
    if 'chr(97+' in s: return s                                   # already patched
    # metric panels: plt.title(error, fontweight='bold' ...)  (CAMS daily/monthly, WRF_vs_stations, ACAG_vs_sta_monthly)
    s = re.sub(r"plt\.title\(error, fontweight = 'bold'", "plt.title(f'({chr(97+k)}) {error}', loc = 'left', fontweight = 'bold'", s)
    # Bolivia 2x2: no titles at all -> add one right after the subplot call
    if 'err_bol' in s:
        s = s.replace("    ax=subplot(gs[i])\n", "    ax=subplot(gs[i])\n    ax.set_title(f'({chr(97+i)})', loc='left')\n", 1)
    # Baselines (one panel per city, loop variable idx)
    if 'Baselines_4_methods' in s:
        s = re.sub(r'ax\.set_title\(f"([^"]*)", fontsize=12\)', r'ax.set_title(f"({chr(97+idx)}) \1", fontsize=12, loc="left")', s)
    # Monthly WRF: two panels per month, reading order a,b / c,d / ...
    if 'Monthly_WRF_' in s:
        s = s.replace("ax1.set_title(f'{months[count][idx]} – Amazon', fontsize=10)",
                      "ax1.set_title(f'({chr(97+2*idx)}) {months[count][idx]} – Amazon', fontsize=9)  # centred: keeps xarray's auto title overridden")
        s = s.replace("ax2.set_title(f'{months[count][idx]} – South America', fontsize=10)",
                      "ax2.set_title(f'({chr(97+2*idx+1)}) {months[count][idx]} – South America', fontsize=9)  # centred: keeps xarray's auto title overridden")
    # station bar figures (one panel per city, loop variable i)
    if 'PM25_season_mean_station' in s or 'PM25_monthly_mean_station' in s:
        s = re.sub(r"^(\s*)ax\.set_title\((?!f\"\()(.*)\)\s*$", r"\1ax.set_title(f'({chr(97+i)}) ' + str(\2), loc='left')", s, flags=re.M)
    return s

for p in sys.argv[1:]:
    nb = json.load(open(p)); n = 0
    for c in nb['cells']:
        if c['cell_type'] != 'code': continue
        s = ''.join(c['source']); new = patch_cell(s)
        if new != s: c['source'] = new.splitlines(keepends=True); n += 1
    json.dump(nb, open(p, 'w'), indent=1); open(p, 'a').write('\n'); print(p, n, 'cells patched')

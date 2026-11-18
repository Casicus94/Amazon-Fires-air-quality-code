import json, sys
NAMES = "{'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}"
def patch(path):
    nb = json.load(open(path)); n = 0
    for c in nb['cells']:
        if c['cell_type'] != 'code': continue
        s = ''.join(c['source']); o = s
        # Fig 4: arrival counts heatmaps
        if "Arrival_number_plumes.jpg" in s:
            a = s.index("    if city == 'Guyana':")
            b = s.index("    ax.tick_params(axis='y', rotation=0)")
            s = s[:a] + f"    ax.set_title(f\"{{titles[i]}} {{{NAMES}.get(city, city)}}\", loc='left')\n" + s[b:]
        # Fig 5: composites legend
        if "composites_arrive_cities.jpg" in s:
            old = "label = 'São Paulo' if city == 'SaoPaulo' else ('Cochabamba' if city == 'Bolivia' else city)"
            assert old in s
            s = s.replace(old, f"label = {NAMES}.get(city, city)")
        # Fig 6: contribution heatmaps with panel letters
        if "Contribution_Amazon_Fires.jpg" in s:
            a = s.index("    if city == 'SaoPaulo':")
            b = s.index('    ax.set_xlabel("Year")')
            s = s[:a] + f"    panel_letters = ['(a)','(b)','(c)','(d)','(e)','(f)','(g)','(h)']\n    ax.set_title(f\"{{panel_letters[idx]}} {{{NAMES}.get(city, city)}}\", fontsize=14, loc='left')\n" + s[b:]
        if s != o:
            c['source'] = s.splitlines(keepends=True); n += 1
    json.dump(nb, open(path,'w'), indent=1); open(path,'a').write('\n')
    print(path, 'patched cells:', n)
for p in sys.argv[1:]: patch(p)

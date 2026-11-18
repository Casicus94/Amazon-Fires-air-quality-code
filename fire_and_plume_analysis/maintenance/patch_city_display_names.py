import json, re, sys
DEF = "DISPLAY = {'SaoPaulo':'São Paulo','Bolivia':'Cochabamba','Guyana':'Cayenne','Bogota':'Bogotá','Vitoria':'Vitória','BuenosAires':'Buenos Aires'}  # display names\n"
subs = [
 (r"Cayena(?!n)", "Cayenne"),
 (r"label\s*=\s*city\b(?![_\w])", "label = DISPLAY.get(city, city)"),
 (r"ax\.set_title\(city\)", "ax.set_title(DISPLAY.get(city, city))"),
 (r'ax\.set_title\(f"\{city\}"', 'ax.set_title(f"{DISPLAY.get(city, city)}"'),
 (r"xlabel\.append\(f'\{city\}\{country\[i\]\}'\)", "xlabel.append(f'{DISPLAY.get(city, city)}{country[i]}')"),
]
for p in sys.argv[1:]:
    nb = json.load(open(p)); n = 0
    for c in nb['cells']:
        if c['cell_type'] != 'code': continue
        s = ''.join(c['source']); o = s
        for pat, rep in subs: s = re.sub(pat, rep, s)
        if s != o:
            if 'DISPLAY.get' in s and 'DISPLAY =' not in s: s = DEF + s
            c['source'] = s.splitlines(keepends=True); n += 1
    json.dump(nb, open(p, 'w'), indent=1); open(p, 'a').write('\n'); print(p, n, 'cells')

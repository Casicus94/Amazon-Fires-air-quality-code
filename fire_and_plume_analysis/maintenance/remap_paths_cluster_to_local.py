"""One-off: rewrite the cluster path prefix in all notebook SOURCE cells (not outputs) and .py files
of Fire_Amazon/Scripts to the local machine. Run from the Scripts directory."""
import json, glob
OLD = '/nfs/scistore16/mullegrp/acasalla/'
NEW = '/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/'
for path in glob.glob('*.ipynb'):
    nb = json.load(open(path)); n = 0
    for cell in nb.get('cells', []):
        if cell.get('cell_type') != 'code': continue
        new = []
        for line in cell.get('source', []):
            n += OLD in line; new.append(line.replace(OLD, NEW))
        cell['source'] = new
    if n:
        json.dump(nb, open(path, 'w'), indent=1); open(path, 'a').write('\n'); print(path, n)
for path in glob.glob('*.py'):
    t = open(path).read()
    if OLD in t:
        open(path, 'w').write(t.replace(OLD, NEW)); print(path, t.count(OLD))

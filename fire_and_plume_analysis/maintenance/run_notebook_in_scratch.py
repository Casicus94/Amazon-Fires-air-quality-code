"""Execute a figure notebook as a scratch copy WITHOUT overwriting Figures_paper.
usage: python run_notebook_in_scratch.py <notebook.ipynb> <scratch_dir> [kernel_name]
Replaces path_figs with <scratch_dir>/figs_out/, drops '!pip' cells, clears outputs, runs nbconvert
(--allow-errors, no timeout). Figures land in <scratch_dir>/figs_out/ for inspection before copying
into Fire_Amazon/Figures_paper and Manuscript/Figures."""
import json, os, subprocess, sys
nbpath, scratch = sys.argv[1], sys.argv[2]; kernel = sys.argv[3] if len(sys.argv) > 3 else 'python3'
figs = os.path.join(scratch, 'figs_out/'); os.makedirs(figs, exist_ok=True)
nb = json.load(open(nbpath))
for c in nb['cells']:
    if c['cell_type'] != 'code': continue
    s = ''.join(c['source'])
    if s.strip().startswith('!pip'): s = '# skipped pip'
    s = s.replace('/Volumes/CasiSSD/Postdoc_MSCA-Bridge/Fires_Amazon/Fire_Amazon/Figures_paper/', figs)   # any figure output path
    c['source'] = s.splitlines(keepends=True); c['outputs'] = []
tmp = os.path.join(scratch, os.path.basename(nbpath)); json.dump(nb, open(tmp, 'w'))
subprocess.run(['jupyter', 'nbconvert', '--to', 'notebook', '--execute', '--allow-errors',
                '--ExecutePreprocessor.timeout=-1', f'--ExecutePreprocessor.kernel_name={kernel}',
                '--output-dir', os.path.join(scratch, 'out'), '--output', os.path.basename(nbpath), tmp],
               cwd=os.path.dirname(os.path.abspath(nbpath)), check=False)

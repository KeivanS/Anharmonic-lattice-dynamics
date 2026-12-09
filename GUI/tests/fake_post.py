"""Test wrapper around FOCEX/AGENT/tests/fake_vasp.py: a relaxation really changes the cell (CONTCAR lattice
scaled by 1/1.02, back to the LJ equilibrium of the harness), and DFPT reports eps_inf = 2 (so the agent uses it)."""
import os
import subprocess
import sys

repo = sys.argv[1]
rc = subprocess.call([sys.executable, '-I', f'{repo}/FOCEX/AGENT/tests/fake_vasp.py'] + sys.argv[2:])
tags = {}
for line in open('INCAR'):
    line = line.split('#')[0].split('!')[0]
    if '=' in line:
        k, v = line.split('=', 1)
        tags[k.strip().upper()] = v.strip()
if int(float(tags.get('NSW', '0') or 0)) > 0 and tags.get('IBRION', '-1') in ('1', '2', '3'):
    L = open('CONTCAR').read().splitlines()
    for i in (2, 3, 4):
        L[i] = '  ' + ' '.join('%.12f' % (float(x) / 1.02) for x in L[i].split()[:3])
    open('CONTCAR', 'w').write('\n'.join(L) + '\n')
    print('fake_post: CONTCAR lattice scaled by 1/1.02')
if tags.get('LEPSILON', '').upper().startswith('.T'):
    out = open('OUTCAR').read().splitlines()
    i = next(k for k, l in enumerate(out) if 'MACROSCOPIC STATIC DIELECTRIC TENSOR' in l)
    for k in (i + 2, i + 3, i + 4):
        v = out[k].split()
        v[k - i - 2] = '2.000000'
        out[k] = '     ' + '  '.join(v)
    open('OUTCAR', 'w').write('\n'.join(out) + '\n')
    print('fake_post: eps_inf = 2')
sys.exit(rc)

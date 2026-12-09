"""Drive aladyn-gui through its HTTP API (Flask test client) with the agent's fake VASP (argon, Lennard-Jones).

    ~/myenv/bin/python GUI/tests/guitest.py SCENARIO
    SCENARIO: workstation | fail_then_fix | submit | bundle | typed | oldproj
    BORN=on   DFPT always (default: none)
    EDIT=1    the relaxation really changes the cell and DFPT gives eps_inf = 2 (fake_post.py); the workstation
              scenario also edits structure.params line 5 before the start (it must reach 05_focex)
    GUITEST_DIR   where the projects go (default: a new temporary folder); VASP_POTCAR_DIR: POTCAR library

submit uses a fake sbatch (runs the job at once) and squeue (empty); bundle unpacks each bundle, runs
submit_all.sh and pack_results.sh with that fake SLURM and imports the results. oldproj needs the
AlAs-test / AlAs_test projects of the repository folder (skipped if absent). Prints what to compare."""
import importlib.util
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
T = os.environ.get('GUITEST_DIR') or tempfile.mkdtemp(prefix='guitest_')
GUI = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(HERE), 'aladyn-gui.py')
REPO = os.path.dirname(os.path.dirname(os.path.abspath(GUI)))
POTCARS = os.environ.get('VASP_POTCAR_DIR', '~/SIMULATIONS/VASP/PAW_PBE')
scen = sys.argv[1]
BORN = os.environ.get('BORN', 'none')
EDIT = os.environ.get('EDIT', '')
W = os.path.join(T, 'w_' + scen + ('' if BORN == 'none' else '_' + BORN) + ('_edit' if EDIT else ''))
print('projects in', W)
shutil.rmtree(W, ignore_errors=True)
os.makedirs(W)
os.environ['ALADYN_GUI_SYSTEM'] = os.path.join(W, 'system.json')
PY = os.path.expanduser('~/myenv/bin/python')
FAKE = os.path.join(W, 'fake_vasp')
if EDIT:   # relaxation changes the cell, DFPT gives eps_inf = 2
    open(FAKE, 'w').write(f'#!/bin/bash\nexec {PY} -I {HERE}/fake_post.py {REPO} "$@"\n')
else:
    open(FAKE, 'w').write(f'#!/bin/bash\nexec {PY} -I {REPO}/FOCEX/AGENT/tests/fake_vasp.py "$@"\n')
os.chmod(FAKE, 0o755)

# fake SLURM: sbatch runs the job at once (so dependencies hold), squeue lists nothing, srun runs the command
BIN = os.path.join(W, 'fakebin')
os.makedirs(BIN)
open(os.path.join(BIN, 'sbatch'), 'w').write('''#!/bin/bash
# fake sbatch: runs job.sh now, prints an id (--parsable)
script="${@: -1}"; n=$(cat "$HOME_FAKE/next_id" 2>/dev/null || echo 1000); echo $((n+1)) > "$HOME_FAKE/next_id"
echo "sbatch $* (in $PWD)" >> "$HOME_FAKE/sbatch.log"
SLURM_SUBMIT_DIR=$PWD bash "$script" >/dev/null 2>&1
echo $n
''')
open(os.path.join(BIN, 'squeue'), 'w').write('#!/bin/bash\nexit 0\n')
open(os.path.join(BIN, 'srun'), 'w').write('#!/bin/bash\nexec "$@"\n')
open(os.path.join(BIN, 'scancel'), 'w').write('#!/bin/bash\necho cancelled "$@"\n')
for f in os.listdir(BIN):
    os.chmod(os.path.join(BIN, f), 0o755)
os.environ['HOME_FAKE'] = W
if scen == 'submit':
    os.environ['PATH'] = BIN + ':' + os.environ['PATH']

spec = importlib.util.spec_from_file_location('gui', GUI)
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)
g.WORKDIR = W
c = g.app.test_client()

POSCAR = '''Ar fcc (nearest-neighbour LJ), skewed and rotated
1.0
  -1.312476655843  3.316112290811 -2.000853391009
  -4.290426373669  1.975574848880  3.122617453232
  -5.602903029512  5.291687139691  1.121764062223
Ar
1
Direct
  0.1 0.2 0.3
'''
# a skewed cell of the equilibrium lattice, as tests/run_test.sh makes it
import numpy as np
a = 2 ** (1 / 6) * 3.40 * np.sqrt(2)
P = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]) * a
M = np.array([[1, 1, 0], [0, 1, 0], [1, 1, 1]])
rng = np.random.default_rng(5)
q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
q = q if np.linalg.det(q) > 0 else -q
A = (M @ P) @ q.T * (1.02 if EDIT else 1.0)
POSCAR = 'Ar fcc (nearest-neighbour LJ), skewed and rotated\n1.0\n' + ''.join(
    '  %.12f %.12f %.12f\n' % tuple(v) for v in A) + 'Ar\n1\nDirect\n  0.1 0.2 0.3\n'


def j(r):
    d = r.get_json()
    if not d.get('ok'):
        print('   API ERROR:', d.get('error'))
    return d


def system(mode, **kw):
    s = {'mode': mode, 'vasp_exec': FAKE, 'vasp_version': '6', 'mpi_launch': 'mpirun -np', 'ranks': 1,
         'potcar_dir': POTCARS, 'submit': 'auto',
         'slurm': {'account': 'myacct', 'partition': 'standard', 'nodes': 1, 'ntasks_per_node': 1, 'time': '1:00:00',
                   'mpi_cmd': 'srun', 'vasp_exec': FAKE, 'tcond_exec': os.path.expanduser('~/ALADYN/bin/tcond-2.3.x'),
                   'python': PY}}
    s.update(kw)
    d = j(c.post('/api/system', json=s))
    print('system:', d['run_mode'], '| checks:', '; '.join(f"{x['name']} {'ok' if x['ok'] else 'NO'}" for x in d['checks']))
    return d


def settings(**kw):
    s = {'name': 'ArLJ', 'functional': 'PBE', 'accuracy': 'Normal', 'kmesh': 'coarse', 'born': BORN,
         'job': 'focex_tc', 'supercell': 'SMALL', 'snapshots': 12, 'disp_mode': 'target', 'disp_target': 0.02,
         'ranks': '1 1 1 0 0 0 0 0', 'range': '6 2 0 0 0 0 0', 'fc2range': 0, 'tc_job': 3, 'tc_mesh': '4 4 4',
         'tc_T': '50 150 3'}
    s.update(kw)
    return s


def wait(proj, limit=900, pump=False):
    t0 = time.time()
    while time.time() - t0 < limit:
        st = j(c.get('/api/status?project=' + proj))
        if not st['job']['running']:
            if pump and st['phase'] == 'jobs':
                started = g.check_jobs_once()
                if started:
                    time.sleep(1)
                    continue
            return st
        time.sleep(2)
    raise SystemExit('timeout')


def show(st):
    print(f"phase {st['phase']}: {st['text'][:300]}")
    print('  steps:', ' '.join(f"{s['task']}={s['status']}" for s in st['steps']))
    if st.get('focex'):
        print('  focex:', st['focex'])
    print('  job result:', st['job']['result'])


def final_files(proj):
    f = os.path.join(proj, '05_focex')
    print('  05_focex/structure.params lines 1-5:', open(os.path.join(f, 'structure.params')).read().splitlines()[:5])
    print('  05_focex/dielectric.params:', open(os.path.join(f, 'dielectric.params')).read().splitlines()[:5])
    if os.path.isfile(os.path.join(proj, 'POSCAR0')):
        print('  POSCAR0 lines 2-5:', open(os.path.join(proj, 'POSCAR0')).read().splitlines()[1:5])
    st = g.load_state(proj)
    print('  state Z/eps:', st.get('Z'), st.get('eps'), '| dfpt done:', st.get('done', {}).get('dfpt'))


def edit_then_start(proj):
    pj = j(c.get('/api/project?project=' + proj))
    par = {k: v['text'] for k, v in pj['params'].items()}
    L = par['structure_params'].splitlines()
    print('  structure.params lines 1, 5 before edit:', L[0], '|', L[4])
    L[4] = '1 1 0 1   # EDITED: translational, rotational, no Huang, constrained fit'
    par['structure_params'] = '\n'.join(L) + '\n'
    d = j(c.post('/api/save', json={'project': proj, 'settings': pj['settings'], 'poscar': pj['poscar'], 'params': par, 'start': True}))
    print('  save notes:', d.get('notes'))


def thermacond_summary(proj):
    rep = open(os.path.join(proj, 'report.log')).read()
    i = rep.rfind('=== thermacond -- OK')
    print('  thermacond:', rep[i:i + 400].replace('\n', ' | ') if i >= 0 else 'no OK line')


if scen == 'workstation':
    system('workstation')
    d = j(c.post('/api/inspect', json={'poscar': POSCAR}))
    print('inspect:', json.dumps(d['info']))
    d = j(c.post('/api/save', json={'settings': settings(), 'poscar': POSCAR}))
    proj = d['project']
    print('save notes:', d['notes'])
    pj = j(c.get('/api/project?project=' + proj))
    print('files:', list(pj['params']), '| notes:', pj['notes'], '| locks:', pj['locks'])
    print('settings back:', {k: pj['settings'][k] for k in ('functional', 'born', 'job', 'snapshots', 'tc_mesh', 'tc_T', 'kmesh')})
    if EDIT:
        edit_then_start(proj)
    else:
        j(c.post('/api/action', json={'project': proj, 'action': 'start'}))
    time.sleep(1)
    print('locks while running:', j(c.get('/api/project?project=' + proj))['locks'])
    st = wait(proj)
    show(st)
    thermacond_summary(proj)
    final_files(proj)
    print('instr VASP_RUN/MPI:', [l for l in open(os.path.join(proj, g.INSTR)).read().splitlines() if l.startswith(('VASP_RUN', 'MPI', 'THERMACOND_'))])
    print('exact phonons:', subprocess.run([PY, '-I', f'{REPO}/FOCEX/AGENT/tests/exact_phonons.py', f'{proj}/05_focex/bs_freq.dat'],
                                          capture_output=True, text=True).stdout.strip().splitlines()[-2:])

elif scen == 'fail_then_fix':
    system('workstation')
    d = j(c.post('/api/save', json={'settings': settings(functional='R2SCAN', job='focex'), 'poscar': POSCAR, 'start': True}))
    proj = d['project']
    st = wait(proj)
    show(st)
    # press Start again without a change: must fail again the same way (the inputs are the same)
    print('-- retry without change')
    j(c.post('/api/action', json={'project': proj, 'action': 'retry'}))
    st = wait(proj)
    show(st)
    print('-- change the functional to PBE and start')
    d = j(c.post('/api/save', json={'project': proj, 'settings': settings(functional='PBE', job='focex'), 'poscar': POSCAR, 'start': True}))
    print('save notes:', d['notes'])
    print('01_relax:', sorted(os.listdir(os.path.join(proj, '01_relax'))))
    st = wait(proj)
    show(st)
    print('-- change a locked field after the run (functional), and a free one (THERMACOND)')
    d = j(c.post('/api/save', json={'project': proj, 'settings': settings(functional='PBEsol', job='focex_tc'), 'poscar': POSCAR}))
    print('save notes:', d['notes'])
    pj = j(c.get('/api/project?project=' + proj))
    print('functional now', pj['settings']['functional'], '| job', pj['settings']['job'], '| locks', sorted(pj['locks']))
    d = j(c.post('/api/action', json={'project': proj, 'action': 'rerun_thermacond'}))
    st = wait(proj)
    show(st)
    thermacond_summary(proj)

elif scen == 'submit':
    system('slurm')
    d = j(c.post('/api/save', json={'settings': settings(), 'poscar': POSCAR, 'start': True}))
    proj = d['project']
    for k in range(20):
        st = wait(proj, pump=True)
        if st['phase'] != 'jobs':
            break
    show(st)
    thermacond_summary(proj)
    print('sbatch calls:', len(open(os.path.join(W, 'sbatch.log')).read().splitlines()))
    print('gui.json:', json.load(open(os.path.join(proj, 'gui.json'))))
    final_files(proj)

elif scen == 'bundle':
    system('slurm', submit='bundle')
    d = j(c.post('/api/save', json={'settings': settings(), 'poscar': POSCAR, 'start': True}))
    proj = d['project']
    cl = os.path.join(W, 'cluster')
    env = dict(os.environ, PATH=BIN + ':' + os.environ['PATH'])
    for k in range(12):
        st = wait(proj)
        print(f'[{k}]', st['phase'], st['text'][:140])
        if st['phase'] != 'bundle':
            break
        r = c.get(f"/api/file?download=1&project={proj}&path={st['bundle']}")
        shutil.rmtree(cl, ignore_errors=True)
        os.makedirs(cl)
        tarfile.open(fileobj=io.BytesIO(r.data)).extractall(cl)
        top = os.path.join(cl, os.listdir(cl)[0])
        subprocess.run(['bash', 'submit_all.sh'], cwd=top, env=env, capture_output=True)
        r2 = subprocess.run(['bash', 'pack_results.sh'], cwd=top, env=env, capture_output=True, text=True)
        res = [f for f in os.listdir(top) if f.startswith('results_')][0]
        d = j(c.post('/api/import', data={'project': proj, 'file': (open(os.path.join(top, res), 'rb'), res)},
                     content_type='multipart/form-data'))
        print('    import:', d.get('message'))
        time.sleep(1)
    show(st)
    thermacond_summary(proj)
    final_files(proj)

elif scen == 'typed':
    system('workstation')
    d = j(c.post('/api/save', json={'settings': settings(born='typed', job='focex'), 'poscar': POSCAR}))
    proj = d['project']
    print('notes:', d['notes'])
    pj = j(c.get('/api/project?project=' + proj))
    par = {k: v['text'] for k, v in pj['params'].items()}
    typed = '1   # born_flag\n1.5 0 0   # epsilon_inf\n0 1.5 0\n0 0 1.5\n0 0 0   # Born charge of atom 1\n0 0 0\n0 0 0\n'
    par['dielectric_params'] = typed
    d = j(c.post('/api/save', json={'project': proj, 'settings': settings(born='typed', job='focex'), 'poscar': POSCAR, 'params': par}))
    print('notes:', d['notes'])
    pj = j(c.get('/api/project?project=' + proj))
    print('born:', pj['settings']['born'], '| dielectric source:', pj['params']['dielectric_params']['source'])
    print('DFPT keyword:', [l for l in open(os.path.join(proj, g.INSTR)).read().splitlines() if l.startswith('DFPT')])
    # switching to DFPT removes the typed file
    d = j(c.post('/api/save', json={'project': proj, 'settings': settings(born='auto', job='focex'), 'poscar': POSCAR, 'params': par}))
    print('notes (auto):', d['notes'])
    pj = j(c.get('/api/project?project=' + proj))
    print('dielectric source now:', pj['params']['dielectric_params']['source'], '|', pj['params']['dielectric_params']['text'].splitlines()[0])
    # DFPT result in state: the generated file carries it
    st = g.load_state(proj)
    st['Z'] = [[[1.1, 0, 0], [0, 1.1, 0], [0, 0, 1.1]]]
    st['eps'] = [[2.0, 0, 0], [0, 2.0, 0], [0, 0, 2.0]]
    st.setdefault('done', {})['dfpt'] = 'test'
    g.save_state(proj, st)
    pj = j(c.get('/api/project?project=' + proj))
    print('after "DFPT":', pj['params']['dielectric_params']['text'].splitlines()[:5], pj['notes'])
    # typed again + run it: FOCEX must get the typed file
    st['done'].pop('dfpt')
    st.pop('Z')
    st.pop('eps')
    g.save_state(proj, st)
    par['dielectric_params'] = typed
    d = j(c.post('/api/save', json={'project': proj, 'settings': settings(born='typed', job='focex'), 'poscar': POSCAR, 'params': par, 'start': True}))
    st = wait(proj)
    show(st)
    print('05_focex/dielectric.params:', open(os.path.join(proj, '05_focex', 'dielectric.params')).read().splitlines()[:2])

elif scen == 'oldproj':
    system('workstation')
    for name in ('AlAs-test', 'AlAs_test'):
        src = os.path.expanduser(f'~/PROJECTS/Anharmonic-lattice-dynamics/{name}')
        if not os.path.isdir(src):
            raise SystemExit(f'oldproj: {src} not found (a project of aladyn-gui 0.1 is needed): skipped')
        dst = os.path.join(W, name)
        shutil.copytree(src, dst, symlinks=True, ignore=shutil.ignore_patterns('WAVECAR', 'CHG*', 'vasprun.xml', 'PROCAR', 'DOSCAR'))
        pj = j(c.get('/api/project?project=' + dst))
        print(name, '| settings:', {k: pj['settings'][k] for k in ('name', 'functional', 'born', 'job', 'snapshots', 'supercell')},
              '| locks:', pj['locks'], '| files:', list(pj['params'] or {}))
        st = j(c.get('/api/status?project=' + dst))
        print('   status:', st['phase'], '|', st['text'][:200])
    # AlAs-test: the R2SCAN failure; change to PBEsol and check the re-init sets the old OUTCAR aside
    dst = os.path.join(W, 'AlAs-test')
    pj = j(c.get('/api/project?project=' + dst))
    s = pj['settings']
    s['functional'] = 'PBEsol'
    d = j(c.post('/api/save', json={'project': dst, 'settings': s, 'poscar': pj['poscar']}))
    print('notes:', d['notes'])
    print('01_relax:', sorted(os.listdir(os.path.join(dst, '01_relax'))))
    print('FUNCTIONAL:', [l for l in open(os.path.join(dst, g.INSTR)).read().splitlines() if l.startswith(('FUNCTIONAL', 'VASP_RUN', 'MPI'))])
    print('state:', g.load_state(dst))

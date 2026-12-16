"""Drive aladyn-gui through its HTTP API (Flask test client) with the agent's fake VASP (argon, Lennard-Jones).

    ~/myenv/bin/python GUI/tests/guitest.py SCENARIO
    SCENARIO: workstation | fail_then_fix | submit | bundle | typed | oldproj | stepfiles | stepfiles_submit |
              fits | fits_submit | kmesh
              kmesh: the exact k-mesh rule: advice, warning, confirmation, and that the agent does what was shown
              fits: another fit of the same data in its own folder (05_focex_NAME, 07_thermacond_NAME): made, its
              files edited, run; the fit of the workflow must stay as it is (fits_submit: THERMACOND by fake SLURM)
              stepfiles: edit the real input files of a step on the Progress page and run again from it
              (workstation); stepfiles_submit: the same for the job script of the supercell runs (fake SLURM)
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
if scen in ('submit', 'stepfiles_submit', 'fits_submit'):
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

elif scen in ('fits', 'fits_submit'):
    import hashlib
    slurm = scen == 'fits_submit'
    system('slurm' if slurm else 'workstation')
    d = j(c.post('/api/save', json={'settings': settings(), 'poscar': POSCAR, 'start': True}))
    proj = d['project']

    def finish():
        for k in range(30):
            st = wait(proj, pump=slurm)
            if st['phase'] != 'jobs':
                return st

    def sf(task, **kw):
        if kw:
            return j(c.post('/api/stepfiles', json=dict(project=proj, task=task, **kw)))
        return j(c.get(f'/api/stepfiles?project={proj}&task={task}'))

    def fingerprint():
        h = hashlib.md5()
        for f in ('05_focex/structure.params', '05_focex/latdyn.params', '05_focex/fc2.dat', '05_focex/bands.dat',
                  '07_thermacond/latdyn.params', '07_thermacond/kappa_vs_T.dat'):
            h.update(open(os.path.join(proj, f), 'rb').read())
        st = g.load_state(proj)
        return h.hexdigest(), st['done'], st['focex']
    rd = lambda *a: open(os.path.join(proj, *a)).read()
    st = finish()
    show(st)
    thermacond_summary(proj)
    before = fingerprint()
    print('can_fit:', st['can_fit'], '| tc_on:', st['tc_on'], '| fits:', st['fits'])
    print('plot scripts:', {d_: sorted(f for f in os.listdir(os.path.join(proj, d_)) if f in ('makeplots.sh', 'pyplots.py'))
                            for d_ in ('05_focex', '07_thermacond')})
    print('-- a name that is not allowed, then the fit "r5" with THERMACOND')
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'new', 'name': '../x', 'thermacond': True}))
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'new', 'name': 'r5', 'source': '', 'thermacond': True}))
    print('   created:', d.get('dir'), '|', sorted(os.listdir(os.path.join(proj, '05_focex_r5'))), '|',
          sorted(os.listdir(os.path.join(proj, '07_thermacond_r5'))))
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'new', 'name': 'r5'}))
    d = sf('fit:r5')
    print('   files:', [f['label'] for f in d['files']], '| runs:', d['redo'])
    F = {f['path']: f['text'] for f in d['files']}
    L = F['05_focex_r5/structure.params'].splitlines(); L[12] = '5   # shells for rank 2 (EDITED: was 6)'
    T_ = F['07_thermacond_r5/latdyn.params'].splitlines()
    T_[0] = '3 3 3        # 1 q mesh EDITED'; T_[5] = '100 200 2    # 6 T EDITED'; T_[7] = '2            # 8 job EDITED: direct'
    d = sf('fit:r5', files={'05_focex_r5/structure.params': '\n'.join(L) + '\n',
                            '07_thermacond_r5/latdyn.params': '\n'.join(T_) + '\n'}, run=True)
    print('   notes:', d['notes'])
    d = sf('fit:r5', files={'05_focex/structure.params': 'x'})          # a file of another folder: refused
    st = finish()
    print(f"   phase {st['phase']} | job result: {st['job']['result']}")
    print('   fits:', [(f['name'], f['focex'], f['tc'], len(f['pdfs'])) for f in st['fits']])
    print('   edits kept: structure.params line 13:', rd('05_focex_r5', 'structure.params').splitlines()[12], '| tcond latdyn lines 1, 6, 8:',
          [rd('07_thermacond_r5', 'latdyn.params').splitlines()[k].split('#')[0].strip() for k in (0, 5, 7)])
    print('   fit latdyn.params line 1 (FOCEX mesh):', rd('05_focex_r5', 'latdyn.params').splitlines()[0])
    print('   plot scripts:', {d_: sorted(f for f in os.listdir(os.path.join(proj, d_)) if f in ('makeplots.sh', 'pyplots.py'))
                               for d_ in ('05_focex_r5', '07_thermacond_r5')})
    print('   kappa of the fit:', rd('07_thermacond_r5', 'kappa_vs_T.dat').splitlines()[:4])
    print('   the fit of the workflow, its THERMACOND and the steps unchanged:', fingerprint() == before,
          '| steps:', ' '.join(f"{s['task']}={s['status']}" for s in st['steps']))
    if slurm:
        print('   sbatch calls for the fit:', [l for l in open(os.path.join(W, 'sbatch.log')).read().splitlines() if 'thermacond_r5' in l])
        print('   gui.json:', {k: v for k, v in json.load(open(os.path.join(proj, 'gui.json'))).items() if k in ('jobs', 'jobs_task', 'fit_pending', 'auto')})
    print('-- a second fit from r5, without THERMACOND, run from the list')
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'new', 'name': 'r5b', 'source': 'r5', 'thermacond': False}))
    print('   r5b starts from r5:', rd('05_focex_r5b', 'structure.params').splitlines()[12], '| THERMACOND folder:',
          os.path.isdir(os.path.join(proj, '07_thermacond_r5b')))
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'run', 'name': 'r5b'}))
    st = finish()
    print(f"   phase {st['phase']} | job result: {st['job']['result']} | fits:", [(f['name'], f['focex'] and f['focex']['err'], f['tc_dir']) for f in st['fits']])
    print('   workflow still unchanged:', fingerprint() == before)

elif scen in ('stepfiles', 'stepfiles_submit'):
    slurm = scen == 'stepfiles_submit'
    system('slurm' if slurm else 'workstation')
    d = j(c.post('/api/save', json={'settings': settings(job='focex'), 'poscar': POSCAR, 'start': True}))
    proj = d['project']

    def finish():
        for k in range(30):
            st = wait(proj, pump=slurm)
            if st['phase'] != 'jobs':
                return st

    def sf(task, **kw):
        if kw:
            return j(c.post('/api/stepfiles', json=dict(project=proj, task=task, **kw)))
        return j(c.get(f'/api/stepfiles?project={proj}&task={task}'))
    st = finish()
    show(st)
    print('steps with files:', [s['task'] for s in st['steps'] if s['files']], '| run again:', [s['task'] for s in st['steps'] if s['again']])
    rd = lambda *a: open(os.path.join(proj, *a)).read()
    if not slurm:
        print('-- SCF: edit 02_scf/INCAR, run again from the SCF')
        d = sf('scf')
        print('   files:', [(f['label'], f['mine']) for f in d['files']], '| redo:', d['redo'])
        d = sf('scf', files={'02_scf/INCAR': g.fa.set_tags(d['files'][0]['text'], {'NELM': 77})}, run=True)
        print('   notes:', d['notes'])
        st = finish()
        show(st)
        print('   NELM 77 still in 02_scf/INCAR:', 'NELM = 77' in rd('02_scf', 'INCAR'), '| OUTCAR.1:', os.path.isfile(os.path.join(proj, '02_scf', 'OUTCAR.1')),
              '| report:', [l.split('] ')[-1].strip() for l in rd('report.log').splitlines() if 'your edited file' in l][:3])
        print('   an unknown path is refused:', sf('scf', files={'../x': 'y'}).get('error'))
        print('-- supercell runs: one INCAR for all, run again from the supercell VASP runs')
        d = sf('vasp_snaps')
        print('   files:', [(f['path'], f['label']) for f in d['files']])
        inc = [f for f in d['files'] if f['path'].endswith('INCAR')][0]
        d = sf('vasp_snaps', files={inc['path']: g.fa.set_tags(inc['text'], {'NELM': 55})}, run=True)
        print('   notes:', d['notes'])
        st = finish()
        show(st)
        snaps = sorted(x for x in os.listdir(os.path.join(proj, '04_supercells')) if x.startswith('snap_'))
        tag = lambda s, k: [l.split('=')[1].split()[0] for l in rd('04_supercells', s, 'INCAR').splitlines() if l.strip().startswith(k)]
        print('   NELM in all', len(snaps), 'INCARs:', all(tag(s, 'NELM') == ['55'] for s in snaps), '| ISIF snap_000, snap_001:', tag(snaps[0], 'ISIF'), tag(snaps[1], 'ISIF'),
              '| start tags snap_000/001 ISTART:', tag(snaps[0], 'ISTART'), tag(snaps[1], 'ISTART'), '| OUTCAR.1 in snap_003:', os.path.isfile(os.path.join(proj, '04_supercells', snaps[3], 'OUTCAR.1')))
        print('-- supercell folders written again: the edited INCAR must survive; then give it back')
        j(c.post('/api/action', json={'project': proj, 'action': 'run_from', 'task': 'supercells'}))
        st = finish()
        print('   after run_from supercells: NELM 55 kept:', all(tag(s, 'NELM') == ['55'] for s in snaps), '| phase', st['phase'])
        d = sf('vasp_snaps', files={}, reset=[inc['path']])
        j(c.post('/api/action', json={'project': proj, 'action': 'run_from', 'task': 'supercells'}))
        st = finish()
        print('   after Back to generated + run_from supercells: NELM 55 gone:', not any(tag(s, 'NELM') == ['55'] for s in snaps), '| phase', st['phase'],
              '| user_files:', g.load_state(proj).get('user_files'))
        print('-- FOCEX: edit structure.params line 5 through the step files, run again from FOCEX')
        d = sf('focex')
        fx = {f['path']: f['text'] for f in d['files']}
        L = fx['structure_params'].splitlines()
        L[4] = '1 1 0 1   # EDITED on the Progress page'
        d = sf('focex', files={'structure_params': '\n'.join(L) + '\n'}, run=True)
        print('   notes:', d['notes'])
        st = finish()
        show(st)
        print('   05_focex/structure.params line 5:', rd('05_focex', 'structure.params').splitlines()[4])
        print('-- snaps: edit 03_snaps/snaps.inp (8 snapshots), run again from the snapshots')
        d = sf('snaps')
        sn = [f for f in d['files'] if f['path'].endswith('snaps.inp')][0]
        L = sn['text'].splitlines(); L[2] = '8   # number of snapshots (edited)'
        d = sf('snaps', files={sn['path']: '\n'.join(L) + '\n'}, run=True)
        st = finish()
        show(st)
        print('   poscars in 03_snaps:', len([x for x in os.listdir(os.path.join(proj, '03_snaps')) if x.startswith('poscar_')]))
    else:
        print('-- job script of the supercell runs: edit, run again from the supercell VASP runs')
        d = sf('vasp_snaps')
        print('   files:', [f['label'] for f in d['files']])
        js = [f for f in d['files'] if f['path'].endswith('job.sh')][0]
        n0 = len(open(os.path.join(W, 'sbatch.log')).read().splitlines())
        d = sf('vasp_snaps', files={js['path']: js['text'].replace('#SBATCH --time=1:00:00', '#SBATCH --time=7:07:07')}, run=True)
        print('   notes:', d['notes'])
        st = finish()
        show(st)
        snaps = sorted(x for x in os.listdir(os.path.join(proj, '04_supercells')) if x.startswith('snap_'))
        print('   edited walltime in all job.sh after the resubmission:', all('7:07:07' in rd('04_supercells', s, 'job.sh') for s in snaps),
              '| new sbatch calls:', len(open(os.path.join(W, 'sbatch.log')).read().splitlines()) - n0)

elif scen == 'bundle':
    system('slurm', submit='bundle')
    d = j(c.post('/api/save', json={'settings': settings(), 'poscar': POSCAR, 'start': True}))
    proj = d['project']
    cl = os.path.join(W, 'cluster')
    env = dict(os.environ, PATH=BIN + ':' + os.environ['PATH'])

    def cluster():
        for k in range(12):
            st = wait(proj)
            print(f'[{k}]', st['phase'], st['text'][:140])
            if st['phase'] != 'bundle':
                return st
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
        return st
    st = cluster()
    show(st)
    thermacond_summary(proj)
    final_files(proj)
    print('-- another fit with THERMACOND: its THERMACOND goes out in a bundle, the fit goes on after the import')
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'new', 'name': 'b1', 'thermacond': True}))
    d = j(c.post('/api/fits', json={'project': proj, 'action': 'run', 'name': 'b1'}))
    st = cluster()
    print(f"   phase {st['phase']} | job result: {st['job']['result']} | fits:",
          [(f['name'], f['focex'] and f['focex']['err'], f['tc']) for f in st['fits']],
          '| waiting left:', g.load_state(proj).get('waiting'))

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

elif scen == 'kmesh':
    # the k-mesh rule: the strict choice by default; another supercell or supercell mesh is warned about, saved only
    # after a confirmation (asked once), and what the page says (advice) is what the agent then does
    system('workstation')
    adv = lambda st, proj=None: j(c.post('/api/kmesh_advice', json={'project': proj, 'settings': st, 'poscar': POSCAR}))['advice']
    own = adv(settings(kpoints_snaps='mine\n0\nGamma\n2 2 2\n0 0 0\n'))
    print('own KPOINTS 2 2 2: exact', own['exact'], '| rec:', own.get('rec'), '|', own.get('warning', '')[:200])
    assert own['exact'] is False and own['warning']
    cases = {'default': {}, 'off': {'exact_kmesh': False}, 'typed': {'supercell': '-2 2 2 2 -2 2 2 2 -2'}}
    for name, kw in cases.items():
        st_ = settings(name='Ar_' + name, job='focex', **kw)
        a = adv(st_)
        print(f"\n== {name}: N {a['N']} (density {a['N0']}) | supercell {a['sc']} | M {a['M']} | exact {a['exact']}")
        print('   options:', {k: v.get('text') for k, v in a['options'].items()})
        print('   warning:', a.get('warning'))
        before = set(os.listdir(W))
        r = c.post('/api/save', json={'settings': st_, 'poscar': POSCAR}).get_json()
        if name == 'default':
            assert a['exact'] and r['ok'], r
        else:
            assert not a['exact'] and not r['ok'] and r['confirm'] == a['warning'], r
            assert set(os.listdir(W)) == before, 'something was written before the confirmation'
            print('   save without confirmation: refused, nothing written; rec:', a['rec'])
            r = j(c.post('/api/save', json={'settings': st_, 'poscar': POSCAR, 'confirm_kmesh': True}))
        proj = r['project']
        print('   notes:', [n[:160] for n in r['notes']])
        print('   instr:', [l for l in open(os.path.join(proj, g.INSTR)).read().splitlines()
                            if l.startswith(('KMESH', 'RELAX_KMESH', 'EXACT_KMESH', 'SUPERCELL'))])
        r = c.post('/api/save', json={'project': proj, 'settings': st_, 'poscar': POSCAR, 'start': True}).get_json()
        assert r['ok'], ('asked a second time', r)
        st = wait(proj)
        show(st)
        S = g.load_state(proj)['S']
        N = open(os.path.join(proj, '02_scf', 'KPOINTS')).read().splitlines()[3].split()
        M = open(os.path.join(proj, '04_supercells', 'snap_000', 'KPOINTS')).read().splitlines()
        print('   agent: S', S, '| 02_scf mesh', N, '| supercell KPOINTS:', M[0], '|', M[3], '| kmesh_exact', g.load_state(proj).get('kmesh_exact'))
        assert S == a['S'] and ' '.join(N) == a['N'] and ' '.join(M[3].split()) == a['M'], 'the advice is not what the agent did'
        assert g.load_state(proj).get('kmesh_exact') == a['exact']
        print('   report:', [l[:200] for l in open(os.path.join(proj, 'report.log')).read().splitlines() if 'WARNING' in l or 'RECOMMENDED' in l][:3])
        a2 = adv(st_, proj)
        print('   advice afterwards: fixed', a2['fixed'], 'locked', a2.get('locked'), 'N', a2['N'], 'M', a2['M'], 'exact', a2['exact'])
        assert a2['S'] == S and a2['N'] == a['N'] and a2['M'] == a['M']
    # -- an existing project, before the relaxation: the confirmation comes before anything is rewritten
    rd = lambda *f: open(os.path.join(*f)).read()
    mesh = lambda proj: ' '.join(rd(proj, '01_relax', 'KPOINTS').splitlines()[3].split())
    s0 = settings(name='Ar_edit', job='focex')
    proj = j(c.post('/api/save', json={'settings': s0, 'poscar': POSCAR}))['project']
    before = (rd(proj, g.INSTR), rd(proj, '01_relax', 'KPOINTS'))
    s1 = dict(s0, supercell='-2 2 2 2 -2 2 2 2 -2')
    r = c.post('/api/save', json={'project': proj, 'settings': s1, 'poscar': POSCAR}).get_json()
    assert not r['ok'] and r['confirm'] and before == (rd(proj, g.INSTR), rd(proj, '01_relax', 'KPOINTS')), r
    print('\n== existing project, SMALL -> typed cube: refused without confirmation, files unchanged; relax mesh', mesh(proj))
    r = j(c.post('/api/save', json={'project': proj, 'settings': s1, 'poscar': POSCAR, 'confirm_kmesh': True}))
    print('   confirmed: relax mesh', mesh(proj), '| notes:', [n[:90] for n in r['notes']])
    assert mesh(proj) == '10 10 10' == adv(s1, proj)['N']
    r = c.post('/api/save', json={'project': proj, 'settings': s0, 'poscar': POSCAR}).get_json()
    assert r['ok'] and mesh(proj) == '12 12 12', r
    print('   back to SMALL: no question, relax mesh', mesh(proj))
    # -- after the relaxation (mesh fixed at 12 12 12), supercell still free
    src = os.path.join(W, 'Ar_default')
    proj = os.path.join(W, 'Ar_relaxed')
    shutil.copytree(src, proj)
    st = g.load_state(proj)
    for t in ('snaps', 'supercells', 'vasp_snaps', 'collect', 'focex', 'plots', 'thermacond'):
        st['done'].pop(t, None)
    st.pop('S', None)
    g.save_state(proj, st)
    g.register_project(proj)
    sr = settings(name='Ar_default', job='focex')
    print('\n== after the relaxation: locks', sorted(j(c.get('/api/project?project=' + proj))['locks']))
    for sc_, expect in (('-2 2 2 2 -2 2 2 2 -2', False), ('5 0 0 0 5 0 0 0 5', False), ('3 0 0 0 3 0 0 0 3', True), ('SMALL', True)):
        a = adv(dict(sr, supercell=sc_), proj)
        r = c.post('/api/save', json={'project': proj, 'settings': dict(sr, supercell=sc_), 'poscar': POSCAR}).get_json()
        print(f"   supercell {sc_}: N {a['N']} fixed {a['fixed']} M {a['M']} exact {a['exact']} | save ok {r['ok']}"
              + ('' if r['ok'] else ' | ' + r.get('confirm', r.get('error', ''))[-330:]))
        assert a['fixed'] and a['N'] == '12 12 12' and a['exact'] is expect and r['ok'] is expect and (expect or r.get('confirm')), r
        assert 'relax' in g.load_state(proj)['done'] and os.path.isfile(os.path.join(proj, '01_relax', 'OUTCAR')), 'the relaxation was undone'
    # -- everything done: the same settings are saved without a question
    proj = os.path.join(W, 'Ar_off')
    r = c.post('/api/save', json={'project': proj, 'settings': settings(name='Ar_off', job='focex', exact_kmesh=False), 'poscar': POSCAR}).get_json()
    assert r['ok'], r
    print('\n== finished project with a non-exact mesh: saved without a question')
    # -- the KPOINTS of the supercell runs in the step editor
    proj = os.path.join(W, 'Ar_default')
    for task in ('supercells', 'vasp_snaps'):
        fl = j(c.get(f'/api/stepfiles?project={proj}&task={task}'))['files']
        kp = [f['path'] for f in fl if f['path'].endswith('KPOINTS')]
        if kp:
            break
    print('\n== step editor:', task, kp)
    old = rd(proj, kp[0])
    bad = 'mine\n0\nGamma\n2 2 2\n0 0 0\n'
    r = c.post('/api/stepfiles', json={'project': proj, 'task': task, 'files': {kp[0]: bad}}).get_json()
    assert not r['ok'] and r['confirm'] and rd(proj, kp[0]) == old, r
    print('   2 2 2 refused without confirmation:', r['confirm'][-150:])
    r = c.post('/api/stepfiles', json={'project': proj, 'task': task, 'files': {kp[0]: old.replace('Gamma mesh', 'my Gamma mesh')}}).get_json()
    assert r['ok'], r
    print('   the exact mesh with another title: saved without a question')
    r = j(c.post('/api/stepfiles', json={'project': proj, 'task': task, 'files': {kp[0]: bad}, 'confirm_kmesh': True}))
    assert rd(proj, kp[0]) == bad
    print('   2 2 2 confirmed: saved;', r['notes'])
    print('\nkmesh: all assertions passed')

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

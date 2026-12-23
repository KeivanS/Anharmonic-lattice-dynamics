#!/usr/bin/env python3
"""aladyn-gui -- browser interface for the ALADYN suite: from a POSCAR to force constants (FOCEX), phonons
and the thermal conductivity (THERMACOND). Version 0.3, 2026-12-16.

    aladyngui (= aladyn-gui) [--workdir DIR] [--port 5070] [--host 127.0.0.1] [--no-browser]
    opens http://localhost:5070 in the browser (only that when the GUI is running already); the projects go in
    DIR (default: the one of the last start, else ~/calc), whatever folder the command is typed in (not over ssh; on a cluster: ssh -L 5070:localhost:5070 user@cluster,
    then open that URL on your computer)

Three pages:
  1 System       where the calculations run: this workstation, or a SLURM cluster; VASP, the POTCAR library,
                 the ALADYN programs, the cluster account. Saved once per computer (~/.aladyn/gui-system.json,
                 or ALADYN_GUI_SYSTEM).
  2 Calculation  the POSCAR; VASP settings (functional, k-mesh, INCAR tags of each step, Born charges); FOCEX or
                 FOCEX + THERMACOND; supercell, snapshots and the five FOCEX input files; THERMACOND options.
  3 Progress     every step as it runs, the log, the results, the input files as FOCEX reads them.

"Start" runs all steps without stopping. On a workstation the agent runs VASP, FOCEX and THERMACOND here. On a
SLURM cluster each DFT stage and THERMACOND are jobs: submitted with sbatch when the GUI runs on the cluster (it
then checks squeue and goes on when they are gone), else packed as a bundle (.tar.gz) to run there and import back.
structure.params takes the relaxed cell and dielectric.params the DFPT result when they exist.

A project is a focex-agent project folder (FOCEX/AGENT/focex-agent.py; manual FOCEX/AGENT/focexagent_manual.pdf):
the GUI writes its instruction file and runs its tasks one by one (focex-agent.py run --only TASK). Bundles and
cluster jobs: FOCEX/AGENT/bundle.py. Snapshot histograms: SC_SNAPS/sc-snaps-gui.py.
"""
import argparse
import datetime
import getpass
import glob
import importlib.util
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time

import numpy as np
from flask import Flask, Response, jsonify, request, send_file

sys.dont_write_bytecode = True
GUI_DIR = os.path.dirname(os.path.realpath(__file__))
REPO = os.path.dirname(GUI_DIR)
AGENT_PY = os.path.join(REPO, 'FOCEX', 'AGENT', 'focex-agent.py')
VERSION = '0.5'


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


fa = _load(AGENT_PY, 'focex_agent')                                  # needs VASP-Flow, as the agent
bd = _load(os.path.join(REPO, 'FOCEX', 'AGENT', 'bundle.py'), 'aladyn_bundle')
try:
    snapgui = _load(os.path.join(REPO, 'SC_SNAPS', 'sc-snaps-gui.py'), 'sc_snaps_gui')
except Exception:                                                     # histograms are optional
    snapgui = None

app = Flask(__name__)
app.config['MAX_CONTENT_LENGTH'] = 2 * 1024 ** 3
WORKDIR = os.getcwd()
INSTR = fa.INSTR
TASKS = fa.TASKS
PARAMS = ('structure_params', 'latdyn_params', 'kpbs_params', 'dielectric_params', 'default_params')
JOBS = {}                                 # project path -> job dict (the thread running its tasks)
LOCK = threading.Lock()
MAX_SUBMIT = 3                            # submissions of one stage before the GUI stops and asks
WATCH_SECONDS = 30                        # squeue check of submitted jobs
FUNCTIONALS = ('R2SCAN', 'PBEsol', 'PBE', 'LDA', 'HSE06')

TASK_INFO = [  # (task, title, what it does)
    ('relax', 'Relaxation', 'VASP relaxation of the primitive cell'),
    ('poscar0', 'Relaxed cell', 'POSCAR0 = the relaxed cell in the FOCEX frame; the cell of every later step'),
    ('scf', 'SCF', 'VASP on POSCAR0: band gap'),
    ('dfpt', 'DFPT', 'Born charges and epsilon_inf (insulators)'),
    ('electronic', 'Electronic structure', 'bands, DOS, ELF, LOBSTER on the SCF (VASP-Flow steps; optional)'),
    ('snaps', 'Snapshots', 'SC-SNAPS: supercell and thermal displacements'),
    ('supercells', 'Supercell folders', 'one VASP folder per snapshot'),
    ('vasp_snaps', 'Supercell VASP runs', 'forces on every snapshot (the expensive step)'),
    ('collect', 'Forces collected', 'FORCEDISP1, POSCAR1, stress of the reference'),
    ('focex', 'FOCEX', 'force constants, phonons, Gruneisen, elastic constants'),
    ('plots', 'Plots', 'band structure, DOS, thermodynamics (PDF)'),
    ('thermacond', 'THERMACOND', 'phonon linewidths and lattice thermal conductivity'),
]

# settings fields -> the first task that uses them; a field is locked once that task is done (or under way)
FIELD_STAGE = {'poscar': 'relax', 'relaxed': 'relax', 'functional': 'relax', 'accuracy': 'relax', 'kmesh': 'relax',
               'incar_all': 'relax', 'incar_relax': 'relax', 'incar_scf': 'scf', 'born': 'dfpt', 'incar_dfpt': 'dfpt',
               'supercell': 'snaps', 'snapshots': 'snaps', 'disp_mode': 'snaps', 'disp_target': 'snaps',
               'temperature': 'snaps', 'exact_kmesh': 'snaps', 'incar_snaps': 'supercells', 'kpoints_snaps': 'supercells'}
DFT_FIELDS = ('poscar', 'functional', 'accuracy', 'kmesh', 'kmesh_auto', 'incar_all', 'incar_relax')   # used at setup (init)
KMESH_MARK = '# k-mesh: '                 # comment before a KMESH the GUI chose: '# k-mesh: coarse, made commensurate ...'
KP_AUTO = 'aladyn-gui:'                   # first line of a KPOINTS_SNAPS block GUI 0.2/0.3 wrote itself: removed when met
INCAR_BLOCKS = {'incar_all': 'INCAR', 'incar_relax': 'INCAR_RELAX', 'incar_scf': 'INCAR_SCF',
                'incar_dfpt': 'INCAR_DFPT', 'incar_snaps': 'INCAR_SNAPS', 'kpoints_snaps': 'KPOINTS_SNAPS'}
KNOWN_KEYS = ('PROJECT', 'MODE', 'PROJECT_DIR', 'FUNCTIONAL', 'ACCURACY', 'DFPT', 'MPI', 'RANKS', 'RANGE', 'FC2RANGE',
              'SUPERCELL', 'SNAPSHOTS', 'TEMPERATURE', 'DISP_TARGET', 'THERMACOND_JOB', 'THERMACOND_MESH',
              'THERMACOND_T', 'THERMACOND_SOLVER', 'VASP_RUN', 'THERMACOND_RUN', 'KMESH', 'KMESH_DENSITY',
              'RELAX_KMESH_DENSITY', 'EXACT_KMESH', 'FOCEX_X', 'SC_SNAPS_X', 'READ_OUTCAR_X', 'THERMACOND_X', 'ELECTRONIC')
RELAX_INPUTS = {'INCAR', 'KPOINTS', 'POSCAR', 'POTCAR', 'run.sh', 'job.sh', 'copy_from_scf.sh', 'set_efield.py',
                'extract_born.py', 'gap_check.py'}


# ── page 1: the system (one file per computer) ────────────────────────────────
def system_file():
    return os.path.expanduser(os.environ.get('ALADYN_GUI_SYSTEM', '~/.aladyn/gui-system.json'))


def site_env():
    """KEY=value lines of VASP-Flow's site.env (VASP_STD, VASP_POTCAR_DIR, MPI_LAUNCH, ...); {} without it."""
    f = os.path.join(os.path.expanduser(os.environ.get('VASP_FLOW_DIR', '~/VASP-Flow')), 'site.env')
    out = {}
    if os.path.isfile(f):
        for line in open(f, errors='replace'):
            m = re.match(r'\s*([A-Z_0-9]+)\s*=\s*(.*?)\s*$', line)
            if m:
                out[m.group(1)] = m.group(2).strip('"\'')
    return out


def physical_cores():
    """Physical cores of this computer (not hardware threads: Hyper-Threading doubles os.cpu_count(), and two VASP
    ranks on one core only compete for it). macOS: sysctl hw.physicalcpu; Linux: distinct (physical id, core id)
    in /proc/cpuinfo; else os.cpu_count()."""
    try:
        if sys.platform == 'darwin':
            return int(subprocess.run(['sysctl', '-n', 'hw.physicalcpu'], capture_output=True, text=True,
                                      timeout=5).stdout.strip())
        cores, phys = set(), '0'
        for line in open('/proc/cpuinfo'):
            k, _, v = line.partition(':')
            if k.strip() == 'physical id':
                phys = v.strip()
            elif k.strip() == 'core id':
                cores.add((phys, v.strip()))
        if cores:
            return len(cores)
    except (OSError, ValueError, subprocess.SubprocessError):
        pass
    return os.cpu_count() or 2


def default_ranks():
    """MPI ranks on this computer: the physical cores less 2, left for other work (less 1 with 4 cores or fewer;
    user, 2026-12-09: 14 of 16, an even number)."""
    n = physical_cores()
    return max(1, n - (2 if n > 4 else 1))


def system_defaults():
    se = site_env()
    env = lambda k, d='': os.environ.get(k) or se.get(k) or d
    first = lambda *p: fa.first_file(*p)
    h = dict(bd.HPC_DEFAULTS)
    h.update(bd.profile_hpc())
    return {
        'mode': 'slurm' if shutil.which('sbatch') else 'workstation',
        'potcar_dir': env('VASP_POTCAR_DIR'),
        'vasp_exec': env('VASP_STD') or shutil.which('vasp_std') or 'vasp_std',
        'vasp_version': '',                     # '' = read from the VASP binary
        'mpi_launch': env('MPI_LAUNCH', 'mpirun -np'),
        'ranks': default_ranks(),
        'focex_x': fa.newest_focex(),
        'sc_snaps_x': first('~/ALADYN/bin/sc_snaps.x', '~/BIN/sc_snaps.x'),
        'read_outcar_x': '~/ALADYN/bin/read_outcar.x',
        'tcond_x': fa.newest_tcond(),
        'lobster_x': env('LOBSTER_X') or shutil.which('lobster') or '',
        'submit': 'auto',                       # auto: sbatch here when it exists, else bundles; bundle: always
        'slurm': h,
    }


def load_system():
    s = system_defaults()
    f = system_file()
    if os.path.isfile(f):
        saved = json.load(open(f))
        h = dict(s['slurm'])
        h.update(saved.pop('slurm', {}) or {})
        s.update(saved)
        s['slurm'] = h
    return s


def save_system(s):
    os.makedirs(os.path.dirname(system_file()), exist_ok=True)
    with open(system_file(), 'w') as fh:
        json.dump(s, fh, indent=1)


def clean_system(d):
    """The system settings sent by the page, checked; raises ValueError."""
    s = load_system()
    for k in ('potcar_dir', 'vasp_exec', 'vasp_version', 'mpi_launch', 'focex_x', 'sc_snaps_x', 'read_outcar_x',
              'tcond_x', 'lobster_x', 'submit', 'mode'):
        if k in d:
            s[k] = str(d[k]).strip()
    if s['mode'] not in ('workstation', 'slurm'):
        raise ValueError('mode must be workstation or slurm')
    if s['submit'] not in ('auto', 'bundle'):
        s['submit'] = 'auto'
    if s['vasp_version'] not in ('', '5', '6'):
        raise ValueError('VASP version: 5, 6 or empty (read from the binary)')
    try:
        s['ranks'] = int(d.get('ranks', s['ranks']))
        assert s['ranks'] >= 1
    except (ValueError, AssertionError):
        raise ValueError('MPI ranks: a whole number >= 1')
    h = dict(s['slurm'])
    for k in bd.HPC_DEFAULTS:
        if k in (d.get('slurm') or {}):
            h[k] = str(d['slurm'][k]).strip()
    for k in ('nodes', 'ntasks_per_node'):
        try:
            h[k] = int(h[k])
            assert h[k] >= 1
        except (ValueError, AssertionError):
            raise ValueError(f'{k.replace("_", " ")}: a whole number >= 1')
    s['slurm'] = h
    return s


def vasp_version_of(exe):
    """'5.4.4', '6.4.2', ... from the VASP binary (its build line 'vasp.X.Y.Z... (build'), or ''."""
    p = shutil.which(os.path.expanduser(exe or '')) or os.path.expanduser(exe or '')
    if not p or not os.path.isfile(p):
        return ''
    try:
        with open(os.path.realpath(p), 'rb') as fh:
            data = fh.read()
    except OSError:
        return ''
    m = re.search(rb'vasp\.(\d+\.\d+\.\d+)\S* \(build', data)
    return m.group(1).decode() if m else ''


def vasp_major(s):
    """The VASP major version: given on the System page, else read from the workstation's binary; '' unknown."""
    if s.get('vasp_version'):
        return s['vasp_version']
    if s['mode'] == 'workstation':
        v = vasp_version_of(s['vasp_exec'])
        return v.split('.')[0] if v else ''
    return ''


def run_mode(s):
    """here (workstation), submit (sbatch where the GUI runs) or bundle."""
    if s['mode'] == 'workstation':
        return 'here'
    return 'submit' if s.get('submit', 'auto') == 'auto' and shutil.which('sbatch') else 'bundle'


def check_system(s):
    """[{name, ok (True/False/None = not checkable here), detail}] for the System page."""
    out = []
    add = lambda name, ok, detail: out.append({'name': name, 'ok': ok, 'detail': detail})
    exists = lambda p: bool(p) and os.path.isfile(os.path.expanduser(p))
    mode = run_mode(s)
    if s['mode'] == 'workstation':
        exe = shutil.which(os.path.expanduser(s['vasp_exec'])) or os.path.expanduser(s['vasp_exec'])
        add('VASP', os.path.isfile(exe) and os.access(exe, os.X_OK), exe)
        v = vasp_version_of(s['vasp_exec'])
        major = vasp_major(s)
        detail = (f'{v} (read from the binary)' if v else f"VASP {s['vasp_version']} (given here)" if s['vasp_version']
                  else 'not found in the binary: choose 5 or 6')
        if major == '5':
            detail += ' -- r2SCAN needs VASP 6 (or 5.4.4 with the r2SCAN patch): the default functional is PBEsol'
        add('VASP version', bool(major), detail)
        launcher = (s['mpi_launch'].split() or [''])[0]
        add('MPI launcher', s['ranks'] == 1 or bool(shutil.which(launcher)),
            f"{s['mpi_launch']} {s['ranks']} vasp_std" if s['ranks'] > 1 else 'one rank: no launcher')
        add('THERMACOND', exists(s['tcond_x']), os.path.expanduser(s['tcond_x']))
        lx = os.path.expanduser(s.get('lobster_x') or '')
        add('LOBSTER (only for the LOBSTER option)', None if not lx else bool(exists(lx) or shutil.which(lx)),
            lx or 'not set: needed only when the LOBSTER step is chosen')
    else:
        h = s['slurm']
        add('Jobs', True, 'submitted with sbatch from here; the GUI continues when they are gone' if mode == 'submit'
            else 'no sbatch here: each stage becomes a bundle (.tar.gz) to run on the cluster and import back'
            if shutil.which('sbatch') is None else 'bundles (chosen on this page)')
        add('Account', bool(h.get('account')), h.get('account') or 'empty: most clusters need one (#SBATCH --account)')
        add('VASP version', bool(s['vasp_version']), f"VASP {s['vasp_version']} on the cluster" if s['vasp_version']
            else 'choose 5 or 6 (r2SCAN needs VASP 6)')
        add('THERMACOND (here)', exists(s['tcond_x']), os.path.expanduser(s['tcond_x']) +
            ' -- the agent checks it before it writes the THERMACOND job; the job runs ' + str(h['tcond_exec']))
    add('POTCAR library', bool(s['potcar_dir']) and os.path.isdir(os.path.expanduser(s['potcar_dir'])),
        os.path.expanduser(s['potcar_dir']) or 'not set (VASP_POTCAR_DIR): the POTCAR is built from it here')
    for k, name in (('focex_x', 'FOCEX'), ('sc_snaps_x', 'SC-SNAPS'), ('read_outcar_x', 'read_outcar')):
        add(name, exists(s[k]), os.path.expanduser(s[k]))
    add('gnuplot (plots)', fa.gnuplot_pdf() is not None, 'found' if fa.gnuplot_pdf() else
        'no gnuplot with pdfcairo: the plot scripts are written, PDFs made elsewhere')
    return out


def agent_env(s=None):
    """Environment of every agent run: VASP command, MPI, POTCAR library and VASP version of the System page."""
    s = s or load_system()
    e = dict(os.environ)
    e.setdefault('OPENBLAS_NUM_THREADS', '1')
    if s['mode'] == 'workstation':
        e['VASP_STD'] = os.path.expanduser(s['vasp_exec'])
        e['MPI_LAUNCH'] = s['mpi_launch']
        e['MPI_NP'] = str(s['ranks'])
    else:
        e.setdefault('FOCEX_NUM_THREADS', '4')        # FOCEX runs where the GUI runs (a login node)
    if s.get('potcar_dir'):
        e['VASP_POTCAR_DIR'] = os.path.expanduser(s['potcar_dir'])
    if s.get('lobster_x'):
        e['LOBSTER_X'] = os.path.expanduser(s['lobster_x'])
    v = vasp_major(s)
    if v:
        e['VASP_VERSION'] = v
    return e


def current_run_keys(proj, s):
    """The run keys of the project's instruction file (as its last run set them), else those of the System page."""
    rest = fa.split_blocks(read_instr(proj))[1]
    return {k: fa.keyword(rest, k) or v for k, v in run_keys(s).items()}


def run_keys(s):
    """VASP_RUN, THERMACOND_RUN and MPI of the instruction file for the run mode of the System page."""
    if run_mode(s) == 'here':
        return {'VASP_RUN': 'here', 'THERMACOND_RUN': 'here', 'MPI': s['ranks']}
    return {'VASP_RUN': 'external', 'THERMACOND_RUN': 'external', 'MPI': bd.ranks(s['slurm'])}


# ── instruction file ──────────────────────────────────────────────────────────
def instr_path(proj):
    return os.path.join(proj, INSTR)


def read_instr(proj):
    return open(instr_path(proj)).read()


def write_instr(proj, text):
    with open(instr_path(proj), 'w') as fh:
        fh.write(text)


def set_keyword(text, key, value):
    """KEY: value (replaced where it is, else appended); value None removes it."""
    rx = re.compile(r'^[ \t]*' + re.escape(key) + r'[ \t]*[:=].*$', re.I | re.M)
    if value is None:
        return rx.sub('', text)
    line = f'{key}: {value}'
    if rx.search(text):
        return rx.sub(line, text, count=1)
    return text.rstrip('\n') + '\n' + line + '\n'


def set_block(text, name, body):
    """Block NAME ... NAME_END (replaced, appended, or removed with body None)."""
    rx = re.compile(r'^[ \t]*' + name + r'[ \t]*:?[ \t]*\n.*?^[ \t]*(?:' + name + r'_END|END_' + name + r')[ \t]*\n?',
                    re.I | re.M | re.S)
    text = rx.sub('', text)
    if body is None:
        return text
    return text.rstrip('\n') + f'\n{name}\n{body.rstrip(chr(10))}\n{name}_END\n'


def get_blocks(proj):
    return fa.split_blocks(read_instr(proj))[0]


def settings_defaults(s=None):
    s = s or load_system()
    return {'name': '', 'relaxed': False, 'functional': 'PBEsol' if vasp_major(s) == '5' else 'R2SCAN',
            'accuracy': 'Accurate', 'kmesh': 'coarse', 'kmesh_auto': '', 'exact_kmesh': True, 'born': 'auto',
            'incar_all': '', 'incar_relax': '', 'incar_scf': '', 'incar_dfpt': '', 'incar_snaps': '', 'kpoints_snaps': '',
            'job': 'focex_tc', 'supercell': 'SMALL', 'snapshots': 50, 'disp_mode': 'target', 'disp_target': 0.02,
            'temperature': 300, 'ranks': '1 1 1 0 0 0 0 0', 'range': '6 2 1 0 0 0 0', 'fc2range': 0,
            'tc_job': 3, 'tc_mesh': '', 'tc_T': '50 1000 20', 'tc_solver': '', 'electronic': '', 'extra': ''}


def settings_from_instr(text, done=None):
    """The page-2 settings of an instruction file (any project, also one not made by this GUI)."""
    blocks, rest = fa.split_blocks(text)
    kw = lambda k, d=None: fa.keyword(rest, k, d)
    s = settings_defaults()
    s['name'] = kw('Project', '')
    s['functional'] = kw('FUNCTIONAL', 'R2SCAN')
    s['accuracy'] = (kw('ACCURACY') or 'Accurate').capitalize()
    s['kmesh'] = ' '.join((kw('KMESH') or '').replace('x', ' ').split()) or kw('KMESH_DENSITY') or 'coarse'
    m = re.search(KMESH_MARK + r'(coarse|fine)\b', rest)
    if m and kw('KMESH'):                         # a density mesh the GUI made commensurate with the supercell
        s['kmesh'], s['kmesh_auto'] = m.group(1), ' '.join(kw('KMESH').split())
    dfpt = (kw('DFPT') or 'auto').lower()
    s['born'] = dfpt if dfpt in ('auto', 'on') else ('typed' if 'dielectric_params' in blocks else 'none')
    for k, b in INCAR_BLOCKS.items():
        s[k] = blocks.get(b.lower(), '').strip()
    if s['kpoints_snaps'].startswith(KP_AUTO):    # written by GUI 0.2/0.3 itself: the agent makes that mesh now
        s['kpoints_snaps'] = ''
    s['exact_kmesh'] = (kw('EXACT_KMESH') or 'on').split('#')[0].strip().lower() not in ('off', 'no', 'false')
    sc = kw('SUPERCELL', 'SMALL')
    s['supercell'] = sc.upper() if sc.upper() in ('SMALL', 'LARGE') else ' '.join(sc.split())
    s['snapshots'] = int(kw('SNAPSHOTS', 50))
    s['disp_mode'] = 'temperature' if kw('TEMPERATURE') else 'target'
    s['temperature'] = float(kw('TEMPERATURE', 300))
    s['disp_target'] = float(kw('DISP_TARGET', 0.02))
    s['ranks'] = kw('RANKS', '1 1 1 0 0 0 0 0')
    s['range'] = kw('RANGE', '6 2 1 0 0 0 0')
    s['fc2range'] = int(kw('FC2RANGE', 0))
    job = kw('THERMACOND_JOB')
    tcp = blocks.get('thermacond_params', '').splitlines()
    if job is None and len(tcp) > 7 and tcp[7].split():
        job = tcp[7].split()[0]
    job = int(job or 0)
    s['job'] = 'focex_tc' if job else 'focex'
    s['tc_job'] = job or 3
    s['tc_mesh'] = kw('THERMACOND_MESH', '')
    s['tc_T'] = kw('THERMACOND_T', '')
    s['tc_solver'] = kw('THERMACOND_SOLVER', '')
    s['relaxed'] = 'relaxed POSCAR given' in str((done or {}).get('relax', ''))
    el = (kw('ELECTRONIC') or '').replace(',', ' ').lower().split()
    el = list(fa.ELECTRONIC) if el == ['all'] else el
    s['electronic'] = ' '.join(x for x in fa.ELECTRONIC if x in el)
    dft_only = (kw('STOP_AFTER') or '').lower() == 'electronic'
    if dft_only:
        s['job'] = 'dft'
    extra = []
    for line in rest.splitlines():
        t = line.strip()
        if not t or t.startswith('#'):
            continue
        key = re.split(r'[:=]', t, 1)[0].strip().upper()
        if key not in KNOWN_KEYS and not (key == 'STOP_AFTER' and dft_only):
            extra.append(line)
    s['extra'] = '\n'.join(extra)
    return s


def clean_settings(d):
    """The page-2 settings, checked and normalized; raises ValueError. Returns (settings, notes)."""
    s = settings_defaults()
    s.update({k: v for k, v in d.items() if k in s})
    notes = []
    ints = lambda v, n, what: _ints(v, n, what)
    s['name'] = str(s['name']).strip()
    s['relaxed'] = bool(s['relaxed'])
    if s['functional'] not in FUNCTIONALS:
        raise ValueError(f'functional: one of {", ".join(FUNCTIONALS)}')
    if s['accuracy'] not in ('Accurate', 'Normal'):
        raise ValueError('accuracy: Accurate or Normal')
    s['exact_kmesh'] = s['exact_kmesh'] not in (False, 0, '', 'off', 'false', None)
    km = str(s['kmesh']).strip()
    if km.lower() in ('coarse', 'fine'):
        s['kmesh'] = km.lower()
    else:
        s['kmesh'] = ' '.join(map(str, ints(km.replace('x', ' '), 3, 'k-mesh (n1 n2 n3)')))
    if s['born'] not in ('auto', 'on', 'typed', 'none'):
        raise ValueError('Born charges: auto, on, typed or none')
    for k in INCAR_BLOCKS:
        s[k] = str(s[k] or '').strip()
        for line in s[k].splitlines():
            if k != 'kpoints_snaps' and line.strip() and not line.strip().startswith(('#', '!')) and '=' not in line:
                raise ValueError(f'INCAR tags ({k[6:] or "all steps"}): "{line.strip()}" is not TAG = value')
    if s['job'] not in ('focex', 'focex_tc', 'dft'):
        raise ValueError('what to compute: focex, focex_tc or dft')
    el = str(s['electronic'] or '').replace(',', ' ').lower().split()
    bad = [x for x in el if x not in fa.ELECTRONIC]
    if bad:
        raise ValueError(f'electronic structure: any of {" ".join(fa.ELECTRONIC)}, not {" ".join(bad)}')
    s['electronic'] = ' '.join(x for x in fa.ELECTRONIC if x in el)
    if s['electronic'] and s['functional'] == 'HSE06' and set(el) - {'elf'}:
        notes.append('HSE06: bands, DOS and LOBSTER are not run (their non-self-consistent runs do not work with a '
                     'hybrid functional); ELF is')
    sc = str(s['supercell']).strip()
    if sc.upper() in ('SMALL', 'LARGE'):
        s['supercell'] = sc.upper()
    else:
        s['supercell'] = ' '.join(map(str, ints(sc, 9, 'supercell (9 integers, rows in primitive units)')))
    s['snapshots'] = ints(s['snapshots'], 1, 'snapshots')[0]
    if not 1 <= s['snapshots'] <= 5000:
        raise ValueError('snapshots: 1 to 5000')
    if s['disp_mode'] not in ('target', 'temperature'):
        raise ValueError('displacements: target or temperature')
    s['disp_target'] = _pos(s['disp_target'], 'rms displacement (A)')
    s['temperature'] = _pos(s['temperature'], 'temperature (K)')
    r = ints(s['ranks'], 8, 'force-constant ranks (8 numbers 0 or 1)')
    if r[0] != 1 or r[1] != 1 or any(x not in (0, 1) for x in r):
        raise ValueError('force-constant ranks: 8 numbers 0 or 1, ranks 1 and 2 always 1')
    if s['job'] == 'focex_tc' and r[2] != 1:
        r[2] = 1
        notes.append('THERMACOND needs the cubic force constants: rank 3 switched on')
    s['ranks'] = ' '.join(map(str, r))
    s['range'] = ' '.join(map(str, ints(s['range'], 7, 'shells for ranks 2..8 (7 integers)')))
    s['fc2range'] = ints(s['fc2range'], 1, 'FC2 range')[0]
    s['tc_job'] = ints(s['tc_job'], 1, 'THERMACOND job')[0]
    if s['tc_job'] not in (1, 2, 3):
        raise ValueError('THERMACOND job: 1, 2 or 3')
    s['tc_mesh'] = ' '.join(map(str, ints(s['tc_mesh'], 3, 'THERMACOND q mesh (3 integers)'))) if str(s['tc_mesh']).strip() else ''
    if str(s['tc_T']).strip():
        try:
            t = [float(x) for x in str(s['tc_T']).split()]
            assert len(t) == 3 and t[1] >= t[0] >= 0 and t[2] >= 1 and t[2] == int(t[2])
        except (ValueError, AssertionError):
            raise ValueError('THERMACOND temperatures: Tmin Tmax number (e.g. 50 1000 20)')
        s['tc_T'] = f'{t[0]:g} {t[1]:g} {int(t[2])}'
    else:
        s['tc_T'] = ''
    s['tc_solver'] = str(ints(s['tc_solver'], 1, 'THERMACOND solver')[0]) if str(s['tc_solver']).strip() else ''
    s['extra'] = str(s['extra'] or '').strip()
    return s, notes


def _ints(v, n, what):
    try:
        x = [int(t) for t in str(v).split()]
        assert len(x) == n
        return x
    except (ValueError, AssertionError):
        raise ValueError(f'{what}: {n} integer{"s" if n > 1 else ""}, not {str(v)!r}')


def _pos(v, what):
    try:
        x = float(v)
        assert x > 0
        return x
    except (ValueError, AssertionError, TypeError):
        raise ValueError(f'{what}: a positive number, not {v!r}')


def instruction_text(s, keys, pdir, sysd):
    """The instruction file from the settings s and the run keys. Each comment is on its own line above its
    keyword: VASP-Flow reads a keyword's whole line, so a comment after FUNCTIONAL: R2SCAN naming other
    functionals chose one of those (seen 2026-11-07: PBEsol)."""
    L = [f"Project: {s['name'] or os.path.basename(pdir)}", 'MODE: from_scratch', f'PROJECT_DIR: {pdir}',
         '# written by aladyn-gui; every keyword is explained in FOCEX/AGENT/focexagent_manual.pdf']

    def kv(comment, key, value):
        L.extend([f'# {comment}', f'{key}: {value}'])
    kv('exchange-correlation functional', 'FUNCTIONAL', s['functional'])
    kv('Accurate (ENCUT 600 eV, EDIFF 1E-7) or Normal', 'ACCURACY', s['accuracy'])
    if s['kmesh'] in ('coarse', 'fine') and s.get('kmesh_auto'):
        L.append(f"{KMESH_MARK}{s['kmesh']}, made commensurate with the supercell (aladyn-gui)")
        L.append(f"KMESH: {s['kmesh_auto']}")
    elif s['kmesh'] in ('coarse', 'fine'):
        kv('k-mesh of the relaxation and the SCF: coarse (1000 k-points per atom) or fine (6000)',
           'RELAX_KMESH_DENSITY', s['kmesh'])
        L.append(f"KMESH_DENSITY: {s['kmesh']}")
    else:
        kv('k-mesh of the relaxation and the SCF (n1 n2 n3, Gamma-centred)', 'KMESH', s['kmesh'])
    if not s.get('exact_kmesh', True):
        kv('SMALL / LARGE supercell chosen for its size alone, not among those with a k-mesh of exactly the k-points '
           'of the primitive mesh', 'EXACT_KMESH', 'off')
    kv('Born charges and epsilon_inf from DFPT: auto (when the SCF shows a band gap), on, off',
       'DFPT', {'auto': 'auto', 'on': 'on'}.get(s['born'], 'off'))
    if s['electronic']:
        kv('electronic structure on the SCF (VASP-Flow steps): bands dos elf lobster', 'ELECTRONIC', s['electronic'])
    if s['job'] == 'dft':
        kv('DFT only: stop after the electronic-structure steps (no phonons)', 'STOP_AFTER', 'electronic')
    kv('MPI ranks of the VASP runs (from the System page)', 'MPI', keys['MPI'])
    kv('force-constant ranks 1..8 fitted', 'RANKS', s['ranks'])
    kv('neighbour shells for ranks 2..8', 'RANGE', s['range'])
    kv('0: FC2 range from the supercell', 'FC2RANGE', s['fc2range'])
    kv('SMALL, LARGE or 9 integers (supercell vectors as rows, primitive units)', 'SUPERCELL', s['supercell'])
    kv('number of supercell snapshots', 'SNAPSHOTS', s['snapshots'])
    if s['disp_mode'] == 'temperature':
        kv('temperature of the snapshots (K), used as given', 'TEMPERATURE', f"{s['temperature']:g}")
    kv('rms displacement (A) aimed at when TEMPERATURE is not given', 'DISP_TARGET', f"{s['disp_target']:g}")
    kv('THERMACOND: 0 none, 1 linewidths, 2 kappa direct, 3 kappa iterative', 'THERMACOND_JOB',
       s['tc_job'] if s['job'] == 'focex_tc' else 0)
    if s['tc_mesh']:
        kv('q mesh of THERMACOND', 'THERMACOND_MESH', s['tc_mesh'])
    if s['tc_T']:
        kv('THERMACOND temperatures: Tmin Tmax number', 'THERMACOND_T', s['tc_T'])
    if s['tc_solver']:
        kv('THERMACOND solver (latdyn.params line 9)', 'THERMACOND_SOLVER', s['tc_solver'])
    kv('where VASP / THERMACOND run: here, or external (cluster jobs or bundles); set from the System page',
       'VASP_RUN', keys['VASP_RUN'])
    L.append(f"THERMACOND_RUN: {keys['THERMACOND_RUN']}")
    kv('programs (System page)', 'FOCEX_X', sysd['focex_x'])
    L += [f"SC_SNAPS_X: {sysd['sc_snaps_x']}", f"READ_OUTCAR_X: {sysd['read_outcar_x']}",
          f"THERMACOND_X: {sysd['tcond_x']}"]
    if s['extra']:
        L += ['# your own lines (VASP-Flow keywords such as MAGMOM, GGA_U, ...)', s['extra']]
    text = '\n'.join(L) + '\n'
    for k, b in INCAR_BLOCKS.items():
        if s[k]:
            text = set_block(text, b, s[k])
    return text


def full_instruction(s, keys, pdir, sysd, keep_blocks):
    """instruction_text plus the blocks the settings do not cover (the FOCEX files saved on the page, ...)."""
    text = instruction_text(s, keys, pdir, sysd)
    managed = {b.lower() for b in INCAR_BLOCKS.values()}
    for name, body in keep_blocks.items():
        if name not in managed:
            text = set_block(text, name.upper(), body)
    return text


# ── projects ──────────────────────────────────────────────────────────────────
def proj_path(name_or_path):
    p = os.path.expanduser(name_or_path or '')
    p = p if os.path.isabs(p) else os.path.join(WORKDIR, p)
    p = os.path.realpath(p)
    if not os.path.isfile(os.path.join(p, 'state.json')):
        raise ValueError(f'{p} is not a project folder (no state.json)')
    return p


def load_state(proj):
    return json.load(open(os.path.join(proj, 'state.json')))


def save_state(proj, st):
    with open(os.path.join(proj, 'state.json'), 'w') as fh:
        json.dump(st, fh, indent=1, default=str)


def gui_cfg(proj):
    f = os.path.join(proj, 'gui.json')
    c = {}
    if os.path.isfile(f):
        c.update(json.load(open(f)))
    return c


def save_gui_cfg(proj, c):
    with open(os.path.join(proj, 'gui.json'), 'w') as fh:
        json.dump(c, fh, indent=1)


def update_cfg(proj, **kw):
    with LOCK:
        c = gui_cfg(proj)
        c.update(kw)
        save_gui_cfg(proj, c)
        return c


def registry_file():
    """Projects made in folders outside the work folder, one path per entry (next to the system settings)."""
    return os.path.join(os.path.dirname(system_file()), 'gui-projects.json')


def load_registry():
    """{'projects': [paths outside the work folder], 'last': the project opened last, 'workdir': the work folder of
    the last start} (an older file: the list of projects)."""
    try:
        r = json.load(open(registry_file()))
    except (OSError, ValueError):
        r = {}
    if isinstance(r, list):
        r = {'projects': r}
    return {'projects': r.get('projects', []), 'last': r.get('last', ''), 'workdir': r.get('workdir', '')}


def save_registry(r):
    f = registry_file()
    os.makedirs(os.path.dirname(f), exist_ok=True)
    with open(f, 'w') as fh:
        json.dump(r, fh, indent=1)


def register_project(proj, last=False):
    """Remember proj: in the list when it is outside the work folder, and as the project opened last."""
    r = load_registry()
    changed = False
    if os.path.relpath(proj, WORKDIR).startswith('..') and proj not in r['projects']:
        r['projects'].append(proj)
        changed = True
    if last and r['last'] != proj:
        r['last'] = proj
        changed = True
    if changed:
        save_registry(r)


def list_projects():
    found = glob.glob(os.path.join(WORKDIR, '*', 'state.json')) + glob.glob(os.path.join(WORKDIR, '*', '*', 'state.json'))
    found += [os.path.join(p, 'state.json') for p in load_registry()['projects']]
    out, seen = [], set()
    for f in found:
        d = os.path.realpath(os.path.dirname(f))
        if d in seen or os.path.basename(d).startswith('.') or not os.path.isfile(f):
            continue
        seen.add(d)
        r = os.path.relpath(d, WORKDIR)
        out.append({'path': d, 'name': d if r.startswith('..') else r, 'mtime': os.path.getmtime(f)})
    return sorted(out, key=lambda x: -x['mtime'])


def new_project_folder(folder, name):
    """The folder of a new project: the one given (absolute, ~ or relative to the work folder), else the work
    folder / name. An existing folder is used only when empty (never overwritten); its parents are made."""
    slug = re.sub(r'[^A-Za-z0-9_.-]+', '_', name).strip('._') or 'project'
    p = os.path.expanduser((folder or '').strip()) or slug
    p = os.path.realpath(p if os.path.isabs(p) else os.path.join(WORKDIR, p))
    if os.path.isfile(os.path.join(p, 'state.json')):
        raise ValueError(f'{p} is a project already: open it (Open, above), or give another folder')
    if os.path.exists(p) and (not os.path.isdir(p) or os.listdir(p)):
        raise ValueError(f'{p} exists and is not empty: it is not overwritten; give another folder')
    os.makedirs(p, exist_ok=True)
    return p


INPUTS = 'inputs'


def write_inputs(proj, job):
    """Copies of the input files as they stand, in <proj>/inputs/ (written at every save): the POSCAR given, the
    relaxation's INCAR/KPOINTS/POSCAR, the five FOCEX files and THERMACOND's latdyn.params. The runs do not read
    them (the agent writes each step's files when the step starts, from the instruction file). Returns the files
    whose content changed (overwritten)."""
    files = {'README': 'Copies of the input files as they stand at the last save of aladyn-gui. The runs do not read\n'
                       'this folder: change the inputs on the page (or in focex-agent-instructions.txt) and save.\n'
                       'The SCF, DFPT and supercell INCARs are made from relax/INCAR when those steps start.\n'}
    if os.path.isfile(os.path.join(proj, 'POSCAR.input')):
        files['POSCAR'] = open(os.path.join(proj, 'POSCAR.input')).read()
    for f in ('INCAR', 'KPOINTS', 'POSCAR'):
        p = os.path.join(proj, '01_relax', f)
        if os.path.isfile(p):
            files['relax/' + f] = open(p).read()
    try:
        p, _ = params_now(proj)
        for n, v in p.items():
            files['focex/' + n.replace('_params', '.params')] = v['text']
        if job == 'focex_tc':
            files['thermacond/latdyn.params'] = tc_params_now(proj)['text']
    except (Exception, SystemExit):
        pass
    changed = []
    for rel, text in files.items():
        text = text if text.endswith('\n') else text + '\n'
        path = os.path.join(proj, INPUTS, rel)
        if os.path.isfile(path):
            if open(path).read() == text:
                continue
            if rel != 'README':
                changed.append(rel)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as fh:
            fh.write(text)
    return changed


def agent_cmd(*args):
    return [sys.executable, AGENT_PY] + list(args)


def set_aside(d, keep=RELAX_INPUTS):
    """Every file of d but its inputs into d/previous_<k>/ (a stage done again starts from its inputs; an OUTCAR
    left there would be read as the result: AlAs-test failed six times on one OUTCAR). Returns the folder or ''."""
    if not os.path.isdir(d):
        return ''
    files = [f for f in os.listdir(d) if os.path.isfile(os.path.join(d, f)) and f not in keep
             and not os.path.islink(os.path.join(d, f))]
    if not files:
        return ''
    k = 1
    while os.path.exists(os.path.join(d, f'previous_{k}')):
        k += 1
    dst = os.path.join(d, f'previous_{k}')
    os.makedirs(dst)
    for f in files:
        shutil.move(os.path.join(d, f), os.path.join(dst, f))
    return dst


def setup_project(proj, s, poscar, keep_blocks, force):
    """focex-agent init of proj (its folder name is the slug) from the settings, the POSCAR text and the blocks
    to keep. force: set up again (the relaxation has not run: its old outputs are set aside first)."""
    sysd = load_system()
    slug = os.path.basename(proj)
    keys = run_keys(sysd)
    setup = os.path.join(WORKDIR, '.aladyn_setup_' + slug)
    shutil.rmtree(setup, ignore_errors=True)
    os.makedirs(setup)
    try:
        with open(os.path.join(setup, INSTR), 'w') as fh:
            fh.write(full_instruction(s, keys, proj, sysd, keep_blocks))
        with open(os.path.join(setup, 'POSCAR'), 'w') as fh:
            fh.write(poscar.rstrip('\n') + '\n')
        if force:
            set_aside(os.path.join(proj, '01_relax'))
        r = subprocess.run(agent_cmd('--instr', INSTR, '--coord', 'POSCAR') + (['--force'] if force else []),
                           cwd=setup, capture_output=True, text=True, env=agent_env(sysd))
    finally:
        shutil.rmtree(setup, ignore_errors=True)
    if r.returncode != 0 or not os.path.isfile(os.path.join(proj, 'state.json')):
        raise RuntimeError('focex-agent could not set up the project:\n' + (r.stdout + r.stderr)[-2000:])
    write_instr(proj, read_instr(proj).replace(f'PROJECT_DIR: {proj}', 'PROJECT_DIR: .'))
    return (r.stdout + r.stderr)[-3000:]


def skip_relax(proj):
    """The POSCAR is relaxed: 01_relax/CONTCAR = POSCAR.init, task relax provided."""
    shutil.copy(os.path.join(proj, 'POSCAR.init'), os.path.join(proj, '01_relax', 'CONTCAR'))
    st = load_state(proj)
    st.setdefault('done', {})['relax'] = 'provided (relaxed POSCAR given)'
    save_state(proj, st)


def busy(proj):
    """True while the GUI runs a task of proj, or its jobs / its bundle for the waiting stage are out (a stage
    waiting with nothing sent, e.g. after Stop, does not count: its settings may still change)."""
    if JOBS.get(proj, {}).get('running'):
        return True
    w = load_state(proj).get('waiting')
    cfg = gui_cfg(proj)
    return bool(w and (cfg.get('jobs') or (cfg.get('bundle_task') == w['task'] and cfg.get('auto'))))


def project_tasks(proj):
    """The tasks of this project: electronic only with ELECTRONIC steps, nothing after STOP_AFTER (DFT only:
    STOP_AFTER: electronic)."""
    rest = fa.split_blocks(read_instr(proj))[1]
    el = (fa.keyword(rest, 'ELECTRONIC') or '').lower().split()
    tasks = [x for x in TASKS if x != 'electronic' or (el and el not in (['none'], ['no'], ['off']))]
    stop = (fa.keyword(rest, 'STOP_AFTER') or '').lower()
    if stop in TASKS:
        tasks = [x for x in tasks if TASKS.index(x) <= TASKS.index(stop)]
    return tasks


def current_task(proj):
    st = load_state(proj)
    if st.get('waiting'):
        return st['waiting']['task']
    return next((t for t in project_tasks(proj) if t not in st.get('done', {})), None)


def locks(proj):
    """{field: reason} of the settings that can no longer change: their step is done or under way."""
    st = load_state(proj)
    done = st.get('done', {})
    cur = current_task(proj) if busy(proj) else None
    out = {}
    for f, t in FIELD_STAGE.items():
        if t in done:
            out[f] = f'{t} is done'
        elif cur and TASKS.index(t) <= TASKS.index(cur):
            out[f] = f'{cur} is running'
    return out


# ── POSCAR inspection, supercell, snapshots ──────────────────────────────────
def suggest_snapshots(natoms, ranks):
    """Snapshots for about 3000 (harmonic), 15000 (cubic) or 30000 (quartic) force components, 10 to 100: a
    starting point; FOCEX reports equations/unknowns and the agent adds a LASSO run when that ratio is small."""
    r = [int(x) for x in str(ranks).split()] + [0] * 8
    target = 30000 if r[3] else 15000 if r[2] else 3000
    return max(10 if r[2] else 5, min(100, math.ceil(target / (3 * max(1, natoms)))))


def inspect_poscar(text):
    """What the agent will do with this POSCAR: primitive cell, space group, conventional cell, SMALL/LARGE supercells."""
    with tempfile.TemporaryDirectory() as t:
        f = os.path.join(t, 'POSCAR')
        with open(f, 'w') as fh:
            fh.write(text.rstrip('\n') + '\n')
        try:
            p = fa.read_vasp_cell(f)
            n_in = len(p['F'])
            p, note = fa.primitive_input(p)
            c = fa.canonical_cell(p)
        except SystemExit as e:
            raise ValueError(str(e))
        except Exception as e:
            raise ValueError(f'not a POSCAR this can read ({e})')
    n = len(p['F'])
    formula = ''.join(f'{s}{k if k > 1 else ""}' for s, k in zip(p['species'], p['counts']))
    sc = {}
    for kind in ('small', 'large'):
        try:
            S, info = fa.choose_supercell(c, n, kind)
            sc[kind.upper()] = {'m': 'x'.join(map(str, info['m'])), 'natoms': info['natoms'], 'face': round(info['face'], 2),
                                'target': info['D'], 'reached': bool(info['reached'])}
        except SystemExit as e:
            sc[kind.upper()] = {'error': str(e)}
    nconv = int(round(abs(np.linalg.det(np.linalg.inv(c['prim_in_conv']))))) * n
    return {'formula': formula, 'natoms_input': n_in, 'natoms': n, 'species': p['species'], 'sg': c['sg'],
            'latp': [round(x, 4) for x in c['latp']], 'nconv': nconv, 'note': note.lstrip('; '),
            'metal_guess': all(s.split('_')[0] in fa.METALS for s in p['species']), 'supercells': sc,
            # THERMACOND q mesh suggested for a new project: the coarse density (1000 k-points per atom); FOCEX's own
            # mesh (fine, 6000) is often too dense for the three-phonon sums
            'tc_mesh': ' '.join(map(str, density_mesh(c['V'], n, 'coarse')))}


def canonical_of(text):
    """(primitive cell p, cell_data c) of a POSCAR text, as focex-agent init makes POSCAR.init."""
    with tempfile.TemporaryDirectory() as t:
        f = os.path.join(t, 'POSCAR')
        with open(f, 'w') as fh:
            fh.write(text.rstrip('\n') + '\n')
        p, _ = fa.primitive_input(fa.read_vasp_cell(f))
        return p, fa.canonical_cell(p)


def density_mesh(V, nat, density):
    """The Gamma mesh the agent writes for RELAX_KMESH_DENSITY / KMESH_DENSITY (kmesh_from_kpra on POSCAR.init)."""
    with tempfile.TemporaryDirectory() as t:
        f = os.path.join(t, 'POSCAR')
        with open(f, 'w') as fh:
            fh.write('mesh\n1.0\n' + ''.join('%.12f %.12f %.12f\n' % tuple(v) for v in V) + f'X\n{nat}\nDirect\n' +
                     '0 0 0\n' * nat)
        g = fa.VASPInputGenerator(f, {}, profile={})
        return tuple(int(x) for x in fa.kmesh_from_kpra(g, g._kpra_of(density)))


KMESH_WARNING = ('it is not guaranteed that the forces and the pressure calculated in the supercell agree, with this '
                 'k-mesh choice, with the forces and the pressure calculated in the primitive cell')


def kmesh_advice(proj, s, poscar):
    """What the agent will do with the k-mesh and the supercell of the settings s, and whether the supercell runs get
    exactly the k-points of the mesh of the primitive cell (the agent's own functions). Keys:
    N (mesh of the relaxation and SCF), N0 (that of the k-point density, when N was raised), fixed (N is that of a
    relaxation already done), S (supercell rows), sc (its description), natoms, M (mesh of the supercell runs),
    kpoints (the KPOINTS file they get when none is given), own (a KPOINTS of the user), exact, options (the SMALL
    and LARGE cells with these settings), and when not exact: warning, rec (the strict choice: text, supercell,
    kpoints), locked (the choice can no longer change)."""
    st = load_state(proj) if proj else {}
    lk = locks(proj) if proj else {}
    p0 = os.path.join(proj, 'POSCAR0') if proj else ''
    if p0 and os.path.isfile(p0):
        p, c = fa.frame_of(p0)
    else:
        if not (poscar or '').strip() and proj and os.path.isfile(os.path.join(proj, 'POSCAR.input')):
            poscar = open(os.path.join(proj, 'POSCAR.input')).read()
        try:
            p, c = canonical_of(poscar)
        except SystemExit as e:
            raise ValueError(str(e))
    n = len(p['F'])
    own = (s.get('kpoints_snaps') or '').strip()
    exact_on = bool(s.get('exact_kmesh', True))
    sc = str(s['supercell']).upper()
    named = sc in ('SMALL', 'LARGE')
    given = None if named else np.array([int(x) for x in str(s['supercell']).split()]).reshape(3, 3)
    out = {'own': bool(own), 'N0': None, 'fixed': False}
    N = None
    if proj and 'kmesh' in lk:
        for sub in ('02_scf', '01_relax'):
            f = os.path.join(proj, sub, 'KPOINTS')
            if os.path.isfile(f):
                kind, Nf = fa.VASPInputGenerator._parse_kpoints_text(open(f).read())
                if kind != 'mesh':
                    return dict(out, exact=None, note=f'{sub}/KPOINTS is not an automatic mesh')
                N, out['fixed'] = tuple(Nf), True
                break
    if N is None:
        if s['kmesh'] in ('coarse', 'fine'):
            N0 = density_mesh(c['V'], n, s['kmesh'])
            N = N0
            if exact_on and not own:              # as Agent.auto_mesh does for the relaxation
                N = tuple(fa.mesh_for_supercell(c, n, sc.lower() if named else given, N0)[0])
            if N != N0:
                out['N0'] = ' '.join(map(str, N0))
        else:
            N = tuple(int(x) for x in s['kmesh'].split())

    def pick(kind, mesh):
        try:
            S, i = fa.choose_supercell(c, n, kind, mesh)
        except SystemExit as e:
            return None, {'error': str(e)}
        return S, {'m': 'x'.join(map(str, i['m'])), 'of': i['of'], 'natoms': i['natoms'], 'face': round(i['face'], 2),
                   'target': i['D'], 'reached': bool(i['reached']),
                   'text': f"{'x'.join(map(str, i['m']))} {i['of']} cell, {i['natoms']} atoms, faces {i['face']:.2f} A apart"
                           + ('' if i['reached'] else f" (target {i['D']:g} A not reached)")}
    strict = exact_on and not own                 # as t_snaps: a KPOINTS_snaps block switches the rule off
    out['options'] = {k: pick(k.lower(), N if strict else None)[1] for k in ('SMALL', 'LARGE')}
    if 'S' in st and 'supercell' in lk:
        S = np.array(st['S'])
        out['sc'] = f"{S.tolist()}, {int(round(abs(np.linalg.det(S)))) * n} atoms (03_snaps)"
    elif named:
        S, i = pick(sc.lower(), N if strict else None)
        if S is None:
            raise ValueError(i['error'])
        out['sc'] = i['text']
    else:
        S = given
        if abs(np.linalg.det(S)) < 0.5:
            raise ValueError('supercell: the 9 integers have determinant 0')
        out['sc'] = f"{S.tolist()}, {int(round(abs(np.linalg.det(S)))) * n} atoms"
    ex = fa.exact_sc_kmesh(S, N)
    M = ex or fa.sc_kmesh(S, c['V'], N)
    kp = lambda m, head: f"{head}\n0\nGamma\n{m[0]} {m[1]} {m[2]}\n0 0 0\n"
    out.update(N=' '.join(map(str, N)), S=[[int(x) for x in r] for r in S], natoms=int(round(abs(np.linalg.det(S)))) * n,
               M=' '.join(map(str, M)), has_exact=ex is not None,
               kpoints=kp(M, 'Gamma mesh of the supercell runs: exactly the k-points of the primitive mesh ' + ' '.join(map(str, N))
                          if ex else 'Gamma mesh of the supercell runs: the k-spacing of the primitive mesh ' + ' '.join(map(str, N))
                          + ', NOT the same k-points'),
               exact=fa.kpoints_exact(own, S, N) if own else ex is not None,
               locked='supercells' in st.get('done', {}) or ('kpoints_snaps' in lk and 'supercell' in lk))
    if out['exact']:
        return out
    # the recommendation: the strict choice
    rec = {}
    if ex is not None:                            # this supercell has such a mesh: only the KPOINTS given differ
        rec = {'text': f"the Gamma mesh {' '.join(map(str, ex))} for this supercell (leave the KPOINTS of the supercell runs "
                       'empty: it is then written for you)', 'kpoints': ''}
    else:
        N2 = N if out['fixed'] or s['kmesh'] not in ('coarse', 'fine') else \
            tuple(fa.mesh_for_supercell(c, n, sc.lower() if named else 'small', density_mesh(c['V'], n, s['kmesh']))[0])
        S2, i2 = pick(sc.lower() if named else 'small', N2)
        if S2 is not None:
            m2 = fa.exact_sc_kmesh(S2, N2)
            rec = {'text': f"the {i2['text']}, with the Gamma mesh {' '.join(map(str, m2))} for its runs"
                           + ('' if N2 == N else f" and the mesh {' '.join(map(str, N2))} for the relaxation and SCF"),
                   'supercell': ' '.join(str(int(x)) for x in S2.ravel()), 'kpoints': '',
                   'named': sc if named else 'SMALL'}
            if not i2['reached'] and (out['fixed'] or s['kmesh'] not in ('coarse', 'fine')):
                N3 = tuple(fa.mesh_for_supercell(c, n, sc.lower() if named else 'small', N)[0])
                i3 = pick(sc.lower() if named else 'small', N3)[1]
                if 'text' in i3:
                    rec['text'] += (f"; larger cells need another mesh of the primitive cell: with {' '.join(map(str, N3))} "
                                    f"it is the {i3['text']}" + (' (a new relaxation)' if out['fixed'] else ''))
    what = ('your KPOINTS of the supercell runs' if own else
            f"the supercell {out['sc']} has no Gamma mesh with exactly the k-points of the mesh {out['N']} of the primitive "
            f"cell; its runs get the mesh {out['M']} of the same k-spacing")
    out['why'] = what
    out['rec'] = rec
    out['warning'] = (f"WARNING: {KMESH_WARNING} ({what})."
                      + (f" RECOMMENDED, because it guarantees that agreement: {rec['text']}." if rec else ''))
    return out


def kmesh_signature(a, s):
    """What a confirmation of the k-mesh warning was given for (asked again when it changes)."""
    return '|'.join([a.get('N', ''), json.dumps(a.get('S')), a.get('M', ''), (s.get('kpoints_snaps') or '').strip()])


# ── the five FOCEX files ──────────────────────────────────────────────────────
def agent_for(proj):
    """An Agent on proj whose POSCAR0 is POSCAR.init until the relaxation made POSCAR0."""
    a = fa.Agent(proj)
    if not os.path.isfile(os.path.join(proj, 'POSCAR0')):
        real = a.d
        a.d = lambda *p: real(*(('POSCAR.init',) if p == ('POSCAR0',) else p))
    return a


def generated_params(proj):
    """The five files as the agent would write them now (blocks ignored), with comments that mark what is
    a placeholder. Returns ({name: text}, notes)."""
    a = agent_for(proj)
    a.fx['blocks'] = {k: v for k, v in a.fx['blocks'].items() if k not in PARAMS}
    notes = []
    unrelaxed = not os.path.isfile(os.path.join(proj, 'POSCAR0'))
    out = {}
    s = a.structure_params('1 1 1 1').splitlines()
    if unrelaxed:
        s[0] = s[0].split('#')[0].rstrip() + '   # a b c alpha beta gamma -- unrelaxed POSCAR for now: replaced by the relaxed cell'
        notes.append('structure.params: cell and positions of the unrelaxed POSCAR for now; the relaxed cell replaces '
                     'them after the relaxation (your other lines are kept)')
    s[6] = s[6].split('#')[0].rstrip() + '   # number of POSCARi/FORCEDISPi pairs (1: one supercell data set), verbosity'
    out['structure_params'] = '\n'.join(s) + '\n'
    out['latdyn_params'] = a.latdyn_params()
    k = a.kpbs_params().splitlines()
    out['kpbs_params'] = '\n'.join(k[:3] + [l + '   # high-symmetry point: label, reduced coordinates' for l in k[3:]]) + '\n'
    st = load_state(proj)
    polar = bool(st.get('Z')) and np.abs(np.array(st['Z'])).max() > 0
    d = a.dielectric_params(2 if polar else 0).splitlines()      # 2 whenever Born charges are given (as the agent)
    if not st.get('Z'):
        d[0] = '0   # born_flag: 0 = no Born charges yet (DFPT fills them in, or type eps_inf and Z*: then 2)'
        d = [d[0]] + [l if '#' in l else l + '   # placeholder' for l in d[1:]]
        if 'dfpt' not in st.get('done', {}):
            notes.append('dielectric.params: placeholders until DFPT gives epsilon_inf and the Born charges '
                         '(or choose "I give them" and type them here)')
    else:
        notes.append('dielectric.params: epsilon_inf and the Born charges of the DFPT run')
    out['dielectric_params'] = '\n'.join(d) + '\n'
    out['default_params'] = open(os.path.join(REPO, 'FOCEX', 'default.params')).read()
    return out, notes


def merge_structure(user, gen):
    """The agent's rule (focex-agent merge_structure): cell and atoms of gen (POSCAR0), setting lines of user."""
    return fa.merge_structure(user, gen)


def params_now(proj):
    """{name: {'text', 'source', 'generated'}} and notes; a structure_params block older than POSCAR0 is
    refreshed (geometry from POSCAR0, the user's control lines kept) and saved again."""
    gen, notes = generated_params(proj)
    blocks = get_blocks(proj)
    cfg = gui_cfg(proj)
    out = {}
    for n in PARAMS:
        if n in blocks:
            text, src = blocks[n], 'yours (saved)'
            if n == 'structure_params' and os.path.isfile(os.path.join(proj, 'POSCAR0')):
                # the agent takes cell and atoms from POSCAR0 whatever the block says: show (and keep) that; a block
                # that then equals the generated file is removed
                merged, ok_ = merge_structure(text, gen[n])
                if not fa.same_numbers(merged, text):
                    text = merged
                    gone = fa.same_numbers(merged, gen[n])
                    write_instr(proj, set_block(read_instr(proj), n, None if gone else text))
                    if gone:
                        src = 'generated'
                    update_cfg(proj, params_saved=time.time())
                    notes.append('structure.params: cell and positions now those of the relaxed POSCAR0' +
                                 (', your other lines kept' if ok_ and not gone else
                                  '' if ok_ else ' (atom count changed: regenerated)'))
            if n == 'dielectric_params' and load_state(proj).get('Z'):
                if fa.Agent.block_has_charges(text):
                    notes.append('dielectric.params: your saved file is used, not the DFPT result ("Back to generated" '
                                 'to use DFPT)')
                else:                                  # placeholders: the agent uses the DFPT charges
                    write_instr(proj, set_block(read_instr(proj), n, None))
                    text, src = gen[n], 'generated'
                    notes.append('dielectric.params: your saved file had no Born charges: removed')
            out[n] = {'text': text, 'source': src, 'generated': gen[n]}
        else:
            out[n] = {'text': gen[n], 'source': 'generated', 'generated': gen[n]}
    return out, notes


def tc_params_now(proj):
    """latdyn.params of the THERMACOND run as the agent writes it now (read-only on the page)."""
    blocks = get_blocks(proj)
    if 'thermacond_params' in blocks:
        return {'text': blocks['thermacond_params'], 'source': 'thermacond_params block of the instruction file'}
    if os.path.isfile(os.path.join(proj, '05_focex', 'latdyn.params')):
        return {'text': '\n'.join(fa.Agent(proj).tc_latdyn()) + '\n', 'source': 'from 05_focex/latdyn.params'}
    b = agent_for(proj)
    return {'text': '\n'.join(b.tc_latdyn(b.latdyn_params())) + '\n', 'source': 'template (FOCEX not run yet)'}


def save_params(proj, params):
    """Files changed from the generated ones are kept as blocks of the instruction file (the agent writes
    them as they are); a file equal to the generated one removes its block. Returns the names kept."""
    t = read_instr(proj)
    gen, _ = generated_params(proj)
    saved = []
    for n, text in params.items():
        if n not in PARAMS:
            continue
        same = fa.same_numbers(text, gen[n])          # comments, spacing, -0 do not make a file "edited"
        t = set_block(t, n, None if same else text)
        if not same:
            saved.append(n)
    check_instr(proj, t)
    write_instr(proj, t)
    update_cfg(proj, params_saved=time.time())
    return saved


def check_instr(proj, text):
    tmp = instr_path(proj) + '.check'
    with open(tmp, 'w') as fh:
        fh.write(text)
    try:
        fa.parse_instructions(tmp)
    except SystemExit as e:
        raise ValueError(f'not saved: {e}')
    finally:
        os.remove(tmp)


STEP_DIRS = {'relax': '01_relax', 'scf': '02_scf', 'dfpt': '06_dfpt'}
STEP_FIELDS = {'relax': 'incar_relax', 'scf': 'incar_scf', 'dfpt': 'incar_dfpt'}


def generate_step_inputs(s, poscar, blocks, sysd):
    """{step: {'INCAR', 'KPOINTS'}} for relax, scf, dfpt as the agent writes them for the settings s and the POSCAR
    text (agent code: Agent.gen, as t_relax / t_scf / write_dfpt; nothing written outside a temporary folder).
    The SCF is shown as a fresh start (ISTART 0, ICHARG 2): it reads the relaxation's CHGCAR/WAVECAR when the
    relaxation kept the cell; DFPT gets EFIELD_PEAD from the SCF band gap when it starts."""
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, INSTR), 'w') as fh:
            fh.write(full_instruction(s, run_keys(sysd), '.', sysd, blocks))
        f = os.path.join(tmp, 'POSCAR.input')
        with open(f, 'w') as fh:
            fh.write(poscar.rstrip('\n') + '\n')
        old = dict(os.environ)
        os.environ.update(agent_env(sysd))
        try:
            a = fa.Agent(tmp)
            p = fa.read_vasp_cell(f)
            p, _ = fa.primitive_input(p, fa.input_moments(a.inst, a.fx, len(p['F'])))
            c = fa.canonical_cell(p)
            pos = os.path.join(tmp, 'POSCAR.init')
            fa.write_poscar(pos, 'preview', c['V'], p['species'], p['counts'], c['F'])
            out = {}
            g = a.gen(pos, 'relax')
            out['relax'] = {'INCAR': g._generate_incar_relax(), 'KPOINTS': g.kpoints_text('relax')}
            g = a.gen(pos, 'scf', ['IBRION = -1', 'NSW = 0', 'ISIF = 1'])
            incar = fa.set_tags(g._generate_incar_relax(), {'ISTART': 0, 'ICHARG': 2, 'LWAVE': '.TRUE.', 'LCHARG': '.TRUE.'})
            out['scf'] = {'INCAR': fa.static_incar(incar, '# SCF on POSCAR0 (focex-agent)'), 'KPOINTS': out['relax']['KPOINTS']}
            g = a.gen(pos, 'dfpt')
            out['dfpt'] = {'INCAR': g._generate_incar_dfpt(), 'KPOINTS': g.kpoints_text('dfpt')}
            return out
        finally:
            os.environ.clear()
            os.environ.update(old)


def incar_previews(s, poscar, proj=None):
    """What page 2 shows of the relaxation, SCF and DFPT inputs: {step: {'INCAR', 'KPOINTS', 'base', 'locked',
    'source'}}. INCAR: generated from the settings (the step's own tag lines included); base: the same without the
    step's own lines (the page saves the difference of the edited INCAR to base as those lines). A step that is done
    or under way shows the files it ran with, read-only."""
    sysd = load_system()
    blocks = get_blocks(proj) if proj else {}
    lk = locks(proj) if proj else {}
    s = dict(s)
    if proj and 'kmesh' in lk:
        s['kmesh_auto'] = settings_from_instr(read_instr(proj), load_state(proj).get('done'))['kmesh_auto']
    else:
        s['kmesh_auto'] = ''
    full = generate_step_inputs(s, poscar, blocks, sysd)
    if any(s.get(f) for f in STEP_FIELDS.values()):
        base = generate_step_inputs(dict(s, **{f: '' for f in STEP_FIELDS.values()}), poscar, blocks, sysd)
    else:
        base = full
    out = {}
    for st, v in full.items():
        e = {'INCAR': v['INCAR'], 'KPOINTS': v['KPOINTS'], 'base': base[st]['INCAR'], 'locked': '',
             'source': 'generated from the settings above'}
        f = STEP_FIELDS[st]
        if f in lk:
            d = os.path.join(proj, STEP_DIRS[st])
            if os.path.isfile(os.path.join(d, 'INCAR')):
                e['INCAR'] = open(os.path.join(d, 'INCAR')).read()
                e['KPOINTS'] = open(os.path.join(d, 'KPOINTS')).read() if os.path.isfile(os.path.join(d, 'KPOINTS')) else ''
                e['source'] = f'{STEP_DIRS[st]}/INCAR as it ran'
            else:
                e['source'] = 'not run (the step was skipped): shown as it would have been'
            e['locked'] = lk[f]
        out[st] = e
    return out


@app.route('/api/incar_preview', methods=['POST'])
def api_incar_preview():
    """The relaxation, SCF and DFPT INCAR/KPOINTS for the page's present settings (not saved)."""
    d = request.json or {}
    try:
        s, _ = clean_settings(d.get('settings') or {})
        proj = proj_path(d['project']) if d.get('project') else None
        poscar = (d.get('poscar') or '').strip()
        if not poscar and proj and os.path.isfile(os.path.join(proj, 'POSCAR.input')):
            poscar = open(os.path.join(proj, 'POSCAR.input')).read()
        if not poscar:
            return err('no POSCAR yet')
        return ok(steps=incar_previews(s, poscar, proj))
    except (Exception, SystemExit) as e:
        return err(f'{e}')


# ── running ───────────────────────────────────────────────────────────────────
def tail(path, n):
    if not os.path.isfile(path):
        return []
    return open(path, errors='replace').read().splitlines()[-n:]


def start_job(proj, kind, target):
    with LOCK:
        if JOBS.get(proj, {}).get('running'):
            raise RuntimeError('a run of this project is already going on')
        job = {'running': True, 'kind': kind, 'lines': [], 'result': '', 'started': time.time(), 'task': None}
        JOBS[proj] = job
    threading.Thread(target=target, args=(proj, job), daemon=True).start()
    return job


def run_logged(job, cmd, cwd, env):
    job['lines'].append('$ ' + ' '.join(cmd))
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env,
                         start_new_session=True)
    job['proc'] = p
    for line in p.stdout:
        job['lines'].append(line.rstrip())
        del job['lines'][:-2000]
    rc = p.wait()
    job['proc'] = None
    return rc


def apply_run_mode(proj):
    """VASP_RUN, THERMACOND_RUN and MPI of the System page into the instruction file, hpc.json for the cluster,
    KPAR/NCORE of the inputs already written fitted to this computer's ranks. Returns the run mode."""
    s = load_system()
    mode = run_mode(s)
    t = read_instr(proj)
    for k, v in run_keys(s).items():
        t = set_keyword(t, k, v)
    write_instr(proj, t)
    if mode != 'here':
        bd.save_hpc(proj, s['slurm'])
    else:
        st = load_state(proj)
        dirs = (st.get('waiting') or {}).get('dirs', [])
        if 'relax' not in st.get('done', {}):
            dirs = dirs + ['01_relax']
        keep = bd.user_parallel_tags(read_instr(proj))
        mine = set(st.get('user_files', []))
        for rel in dirs:            # inputs written earlier, maybe for another number of ranks
            if os.path.join(rel, 'INCAR') not in mine:     # an INCAR edited on the Progress page is used as it is
                bd.fit_parallel(os.path.join(proj, rel), s['ranks'], keep)
        if st.pop('waiting', None):                       # inputs written for the cluster: run them here
            save_state(proj, st)
    update_cfg(proj, run=mode)
    return mode


def drive(proj, job, retry=False):
    """Run the tasks that are not done, one by one (focex-agent run --only), until all are done, one fails, or a
    stage waits for cluster jobs (then submitted, or packed as a bundle)."""
    env = agent_env()
    try:
        mode = gui_cfg(proj).get('run', 'here')
        while True:
            if job.get('stop'):
                job['result'] = 'stopped'
                return
            msg = bd.absorb(proj)
            if msg:
                job['lines'].append(msg)
            st = load_state(proj)
            subs = gui_cfg(proj).get('submissions', {})
            if any(n and t in st.get('done', {}) for t, n in subs.items()):   # done, also as "provided"
                update_cfg(proj, submissions={t: (0 if t in st.get('done', {}) else n) for t, n in subs.items()})
            nxt = next((t for t in project_tasks(proj) if t not in st.get('done', {})), None)
            if nxt is None:
                job['result'] = 'all steps done'
                update_cfg(proj, auto=False)
                return
            job['task'] = nxt
            if nxt == 'focex':
                params_now(proj)                        # structure.params block: geometry of POSCAR0
            if nxt == 'supercells':
                # snapshots made again with fewer of them: the folders left without a snapshot are set aside
                # (04_supercells/removed_N/), else the agent stops there and asks for it
                extra = agent_for(proj).snap_check()[2]
                if extra:
                    top, k = os.path.join(proj, '04_supercells'), 1
                    while os.path.exists(os.path.join(top, f'removed_{k}')):
                        k += 1
                    os.makedirs(os.path.join(top, f'removed_{k}'))
                    for i in extra:
                        shutil.move(os.path.join(top, 'snap_' + i), os.path.join(top, f'removed_{k}', 'snap_' + i))
                    note = (f'aladyn-gui: {len(extra)} supercell folder(s) without a snapshot in 03_snaps moved to '
                            f'04_supercells/removed_{k}/')
                    job['lines'].append(note)
                    with open(os.path.join(proj, 'report.log'), 'a') as fh:
                        fh.write(f'[{fa.now()}] {note}\n')
                note = strip_auto_kpoints(proj)
                if note:
                    job['lines'].append(note)
                    with open(os.path.join(proj, 'report.log'), 'a') as fh:
                        fh.write(f'[{fa.now()}] {note}\n')
            extra = ['--retry-failed'] if retry and nxt == 'vasp_snaps' else []
            rc = run_logged(job, agent_cmd('run', proj, '--only', nxt, *extra), proj, env)
            if job.get('stop'):
                job['result'] = f'stopped during {nxt}'
                return
            if rc == 3:
                w = load_state(proj).get('waiting') or {}
                cfg = gui_cfg(proj)
                subs = cfg.get('submissions', {})
                subs[nxt] = subs.get(nxt, 0) + 1
                if subs[nxt] > MAX_SUBMIT:
                    job['result'] = (f'{nxt}: its runs were sent {MAX_SUBMIT} times without finishing (see the VASP '
                                     'output in its folders): stopped; Retry sends them again')
                    update_cfg(proj, auto=False, submissions={**subs, nxt: 0})
                    return
                if mode == 'submit':
                    ok_, out = bd.submit_here(proj)
                    job['lines'] += out.splitlines()
                    ids = re.findall(r'job (\d+)', out)
                    if not ok_ or not ids:
                        job['result'] = f'{nxt}: sbatch FAILED (see the output above)'
                        update_cfg(proj, auto=False, submissions=subs)
                        return
                    update_cfg(proj, submissions=subs, jobs=ids, jobs_task=nxt, jobs_since=fa.now())
                    job['result'] = f'{nxt}: {len(ids)} job(s) submitted; the GUI goes on when they are done'
                else:
                    out = bd.make_bundle(proj)
                    update_cfg(proj, submissions=subs, bundle=os.path.relpath(out, proj), bundle_task=nxt)
                    job['result'] = f'{nxt}: bundle {os.path.basename(out)} ready: run it on the cluster, import the results'
                return
            if rc != 0:
                job['result'] = f'{nxt} failed'
                update_cfg(proj, auto=False)
                return
            cfg = gui_cfg(proj)
            if cfg.get('submissions', {}).get(nxt):
                update_cfg(proj, submissions={**cfg['submissions'], nxt: 0})
            retry = False
    except Exception as e:                           # shown on the page
        job['result'] = f'error: {e}'
        job['lines'].append(f'ERROR: {e}')
        update_cfg(proj, auto=False)
    finally:
        job['running'] = False
        job['task'] = None


# ── other fits of the same data (focex-agent newfit / fit): 05_focex_NAME, 07_thermacond_NAME ─────────────────
FIT_FILES = fa.Agent.FIT_PARAMS + ('stress.params',)


def fit_files(proj, name):
    """The files of the fit NAME that are edited here: [{path, label, note}] -- the *.params of 05_focex_NAME and
    the latdyn.params of 07_thermacond_NAME (THERMACOND reads its own: q mesh, temperatures, job, solver)."""
    a = fa.Agent(proj)
    d, t = os.path.relpath(a.fit_dir(name), proj), os.path.relpath(a.tc_dir(name), proj)
    out = [{'path': os.path.join(d, f), 'label': f, 'note': 'read by FOCEX as it is'} for f in FIT_FILES
           if os.path.isfile(os.path.join(proj, d, f))]
    if os.path.isfile(os.path.join(proj, t, 'latdyn.params')):
        out.append({'path': os.path.join(t, 'latdyn.params'), 'label': 'latdyn.params of THERMACOND',
                    'note': 'read by THERMACOND as it is: line 1 q mesh, line 6 temperatures, line 8 job (0 none, '
                            '1 linewidths, 2 direct, 3 iterative), line 9 solver'})
    return out


def fits_info(proj, st):
    """The named fits of proj: [{name, dir, tc_dir, focex, tc, when, pdfs}]"""
    a, out = fa.Agent(proj), []
    for name in a.fit_names():
        rec = (st.get('fits') or {}).get(name) or {}
        d, t = a.fit_dir(name), a.tc_dir(name)
        fx, tc = rec.get('focex') or {}, rec.get('thermacond')
        out.append({'name': name, 'dir': os.path.relpath(d, proj), 'tc_dir': os.path.relpath(t, proj) if os.path.isdir(t) else None,
                    'focex': {k: fx.get(k) for k in ('ok', 'err', 'eq', 'unk', 'wmax', 'w2min', 'why')} if fx else None,
                    'tc': {'ok': tc.get('ok'), 'message': (tc.get('message') or '').splitlines()[0][:200]} if tc else None,
                    'when': rec.get('when', ''),
                    'pdfs': sorted(os.path.relpath(f, proj) for f in glob.glob(os.path.join(d, '*.pdf')) +
                                   glob.glob(os.path.join(t, '*.pdf')))})
    return out


def drive_fit(proj, job, name):
    """focex-agent fit NAME: FOCEX on the files of 05_focex_NAME, the plots, THERMACOND in 07_thermacond_NAME (on a
    cluster its job is submitted or packed as a bundle, as for the workflow, and the fit goes on afterwards)."""
    try:
        job['task'] = 'fit:' + name
        rc = run_logged(job, agent_cmd('fit', proj, name), proj, agent_env())
        if job.get('stop'):
            job['result'] = f'stopped during the fit {name}'
            return
        if rc == 3:
            n = gui_cfg(proj).get('fit_sent', {}).get(name, 0) + 1
            if n > MAX_SUBMIT:                           # e.g. a job that dies before it writes thermacond.out
                job['result'] = (f'fit {name}: its THERMACOND was sent {MAX_SUBMIT} times without finishing (see '
                                 f'07_thermacond_{name}): stopped; Run sends it again')
                update_cfg(proj, auto=False, fit_sent={}, fit_pending=None)
                return
            update_cfg(proj, fit_sent={name: n})
            if gui_cfg(proj).get('run', 'here') == 'submit':
                ok_, out = bd.submit_here(proj)
                job['lines'] += out.splitlines()
                ids = re.findall(r'job (\d+)', out)
                if not ok_ or not ids:
                    job['result'] = f'fit {name}: sbatch of THERMACOND FAILED (see the output above)'
                    update_cfg(proj, auto=False)
                    return
                update_cfg(proj, jobs=ids, jobs_task='fit:' + name, jobs_since=fa.now(), fit_pending=name, auto=True)
                job['result'] = f'fit {name}: THERMACOND submitted (job {" ".join(ids)}); the GUI goes on when it is done'
            else:
                out = bd.make_bundle(proj)
                update_cfg(proj, bundle=os.path.relpath(out, proj), bundle_task='thermacond', fit_pending=name, auto=True)
                job['result'] = (f'fit {name}: THERMACOND is in the bundle {os.path.basename(out)}: run it on the cluster, '
                                 'import the results')
            return
        update_cfg(proj, fit_pending=None, fit_sent={})
        job['result'] = f'fit {name} done' if rc == 0 else f'fit {name} failed (see the output and report.log)'
    except Exception as e:                           # shown on the page
        job['result'] = f'error: {e}'
        job['lines'].append(f'ERROR: {e}')
    finally:
        job['running'] = False
        job['task'] = None


def resume(proj):
    """What goes on when the waiting runs are back: the fit whose THERMACOND was out, else the workflow."""
    name = gui_cfg(proj).get('fit_pending')
    if name and (load_state(proj).get('waiting') or {}).get('fit') == name:
        return lambda p, j: drive_fit(p, j, name)
    return lambda p, j: drive(p, j)


def start_fit(proj, name):
    if busy(proj):
        raise RuntimeError('wait until the current run is over (or stop it)')
    if name not in fa.Agent(proj).fit_names():
        raise RuntimeError(f'no fit {name} in this project')
    apply_run_mode(proj)
    start_job(proj, 'fit', lambda p, j: drive_fit(p, j, name))


def start_run(proj, retry=False):
    """Start (or continue) the automatic run of proj."""
    if JOBS.get(proj, {}).get('running'):
        raise RuntimeError('already running')
    cfg = gui_cfg(proj)
    if cfg.get('jobs') and jobs_alive(cfg['jobs']):
        raise RuntimeError(f"jobs {' '.join(cfg['jobs'])} are still in the queue: the GUI goes on when they are done")
    if cfg.get('fit_pending') and (load_state(proj).get('waiting') or {}).get('fit') == cfg['fit_pending'] \
            and run_mode(load_system()) != 'here':
        update_cfg(proj, auto=True, jobs=[])            # Continue: the fit whose THERMACOND ran on the cluster
        start_job(proj, 'fit', resume(proj))
        return
    st = load_state(proj)
    failed = st.get('failed')
    if retry and failed in ('relax',):
        set_aside(os.path.join(proj, '01_relax'))     # else its OUTCAR is read again as the result
    if retry and failed:
        st.pop('failed', None)
        save_state(proj, st)
        if cfg.get('submissions', {}).get(failed):
            cfg['submissions'][failed] = 0
    apply_run_mode(proj)
    update_cfg(proj, auto=True, jobs=[], submissions=cfg.get('submissions', {}))
    start_job(proj, 'run', lambda p, j: drive(p, j, retry=retry))


def jobs_alive(ids):
    """True if any of the SLURM job ids is still queued or running, False if none is, None if squeue fails."""
    if not ids or shutil.which('squeue') is None:
        return None if ids else False
    r = subprocess.run(['squeue', '-h', '-u', getpass.getuser(), '-o', '%i'], capture_output=True, text=True)
    if r.returncode != 0:
        return None
    queued = {x.split('_')[0] for x in r.stdout.split()}
    return any(i in queued for i in ids)


def check_jobs_once():
    """Projects whose submitted jobs are gone go on (the watcher thread calls this every WATCH_SECONDS)."""
    started = []
    for p in list_projects():
        proj = p['path']
        try:
            cfg = gui_cfg(proj)
            if not cfg.get('auto') or cfg.get('run') != 'submit' or not cfg.get('jobs') or \
                    JOBS.get(proj, {}).get('running'):
                continue
            if jobs_alive(cfg['jobs']) is False:
                update_cfg(proj, jobs=[])
                start_job(proj, 'run', resume(proj))
                started.append(proj)
        except Exception:
            continue
    return started


def watcher():
    while True:
        time.sleep(WATCH_SECONDS)
        check_jobs_once()


def stop_run(proj, cancel=False):
    update_cfg(proj, auto=False)
    job = JOBS.get(proj, {})
    out = []
    if job.get('running'):
        job['stop'] = True
        p = job.get('proc')
        if p and p.poll() is None:
            try:
                os.killpg(p.pid, signal.SIGTERM)
                out.append('the running step was stopped')
            except OSError:
                pass
    cfg = gui_cfg(proj)
    if cancel and cfg.get('jobs') and shutil.which('scancel'):
        r = subprocess.run(['scancel'] + cfg['jobs'], capture_output=True, text=True)
        out.append(f"scancel {' '.join(cfg['jobs'])}: " + ((r.stdout + r.stderr).strip() or 'ok'))
        update_cfg(proj, jobs=[])
    return '; '.join(out) or 'automatic run off'


def last_messages(proj):
    """{task: (status, message)} from report.log: the last '=== task -- OK/FAILED/WAITING' line of each task."""
    out = {}
    lines = tail(os.path.join(proj, 'report.log'), 4000)
    for i, l in enumerate(lines):
        m = re.search(r'=== (\w+) -- (OK|FAILED|WAITING|started)\b(.*)$', l)
        if m and m.group(1) in TASKS:
            body = [m.group(3).lstrip(' :')]
            for l2 in lines[i + 1:i + 12]:
                if l2.startswith('  ') or not l2.startswith('['):
                    body.append(l2.strip())
                else:
                    break
            out[m.group(1)] = (m.group(2), '\n'.join(x for x in body if x))
    return out


def status(proj):
    st = load_state(proj)
    cfg = gui_cfg(proj)
    job = JOBS.get(proj, {})
    done, w, failed = st.get('done', {}), st.get('waiting') or {}, st.get('failed')
    tc_job = fa.parse_instructions(instr_path(proj))[1]['tc_job']
    msgs = last_messages(proj)
    steps = []
    tasks = project_tasks(proj)
    for t, title, what in TASK_INFO:
        if t not in tasks:
            continue
        if t in done:
            s_ = 'skipped' if (t == 'thermacond' and tc_job == 0) or \
                (t == 'dfpt' and 'skipped' in msgs.get(t, ('', ''))[1]) else 'done'
            if str(done[t]).startswith('provided') and 'on the cluster' not in str(done[t]):
                s_ = 'provided'              # the user's data; a step collected on the cluster was run, and can be again
        elif job.get('running') and job.get('task') == t:
            s_ = 'running'
        elif w.get('task') == t:
            s_ = 'waiting'
        elif failed == t:
            s_ = 'failed'
        elif t == 'thermacond' and tc_job == 0:
            s_ = 'skipped'
        else:
            s_ = 'todo'
        steps.append({'task': t, 'title': title, 'what': what, 'status': s_,
                      'files': t == 'focex' or bool(step_files(proj, t)),
                      'again': s_ in ('done', 'failed', 'skipped') and t not in ('poscar0', 'collect', 'plots'),
                      'message': msgs.get(t, ('', ''))[1] if s_ in ('done', 'failed', 'waiting', 'skipped', 'provided') else ''})
    # the banner: what is going on and what the user can do
    mode = cfg.get('run') or run_mode(load_system())
    wt = f"THERMACOND of the fit {w['fit']}" if w.get('fit') else w.get('task')
    if job.get('running') and str(job.get('task')).startswith('fit:'):
        phase, text = 'running', f"Running: the fit {job['task'][4:]} (FOCEX, plots, THERMACOND if it has one)"
    elif job.get('running'):
        phase, text = 'running', f"Running: {dict((a, b) for a, b, _ in TASK_INFO).get(job.get('task'), job.get('task') or '')}"
    elif w and cfg.get('jobs'):
        phase, text = 'jobs', (f"{len(cfg['jobs'])} cluster job(s) of {wt} submitted {cfg.get('jobs_since', '')}: "
                               f"{' '.join(cfg['jobs'][:8])}{' ...' if len(cfg['jobs']) > 8 else ''}. The GUI checks squeue "
                               f'every {WATCH_SECONDS} s and goes on when they are done.')
    elif w and mode == 'bundle':
        phase, text = 'bundle', (f"The {wt} runs ({len(w['dirs'])} folder(s)) are packed in a bundle: download it, run it "
                                 'on the cluster (tar xzf ..., ./submit_all.sh, then ./pack_results.sh when the jobs are '
                                 'done), and import the results_*.tar.gz here. The run then goes on by itself.')
    elif w:
        phase, text = 'waiting', f"Inputs of {wt} are ready ({len(w['dirs'])} folder(s)): press Continue."
    elif failed:
        m = msgs.get(failed, ('', ''))[1]
        phase, text = 'failed', f'{failed} failed: {m[:1200]}'
    elif all(t in done for t in tasks):
        phase, text = 'done', 'All steps are done: results below.'
    elif done:
        phase, text = 'stopped', 'Stopped: press Continue to go on.' + (f' ({job["result"]})' if job.get('result') else '')
    else:
        phase, text = 'new', 'Not started: press Start.'
    pdfs = sorted(os.path.relpath(f, proj) for f in glob.glob(os.path.join(proj, '05_focex', '**', '*.pdf'), recursive=True) +
                  [x for d in fa.ELECTRONIC.values() for x in glob.glob(os.path.join(proj, d, '*.pdf'))] +
                  glob.glob(os.path.join(proj, '07_thermacond', '*.pdf')) + glob.glob(os.path.join(proj, '06_thermacond', '*.pdf')))
    main_fit = os.path.isfile(os.path.join(proj, '05_focex', 'structure.params')) and 'focex' in done
    bundles = sorted(os.path.relpath(f, proj) for f in glob.glob(os.path.join(proj, 'bundles', '*.tar.gz'))
                     if not os.path.basename(f).startswith('imported_'))
    fx = (st.get('focex') or {}).get('main') or {}
    return {'project': proj, 'name': os.path.basename(proj), 'steps': steps, 'phase': phase, 'text': text, 'mode': mode,
            'auto': bool(cfg.get('auto')), 'jobs': cfg.get('jobs', []), 'bundle': cfg.get('bundle') if w else None,
            'job': {'running': bool(job.get('running')), 'result': job.get('result', ''), 'lines': job.get('lines', [])[-400:]},
            'report': tail(os.path.join(proj, 'report.log'), 200), 'pdfs': pdfs, 'bundles': bundles,
            'focex': {k: fx.get(k) for k in ('err', 'eq', 'unk', 'wmax', 'w2min')} if fx else None,
            'fits': fits_info(proj, st), 'can_fit': bool(main_fit), 'tc_on': tc_job != 0,
            'sg': st.get('sg'), 'gap': st.get('gap'), 'born': bool(st.get('Z')),
            'snaps': os.path.isfile(os.path.join(proj, '03_snaps', 'snapshots.xyz')),
            'potcar': os.path.exists(os.path.join(proj, 'POTCAR')), 'instr': read_instr(proj),
            'diagnose': f'{sys.executable} {os.path.join(REPO, "FOCEX", "AGENT", "diagnose.py")} {proj}'}


# ── API ───────────────────────────────────────────────────────────────────────
def ok(**k):
    return jsonify(ok=True, **k)


def err(msg, code=400):
    return jsonify(ok=False, error=str(msg)), code


@app.route('/')
def index():
    return Response(HTML.replace('__WORKDIR__', WORKDIR).replace('__VERSION__', VERSION), mimetype='text/html')


@app.route('/api/system', methods=['GET', 'POST'])
def api_system():
    try:
        if request.method == 'POST':
            s = clean_system(request.json or {})
            save_system(s)
        else:
            s = load_system()
        v = vasp_version_of(s['vasp_exec']) if s['mode'] == 'workstation' else ''
        return ok(system=s, checks=check_system(s), run_mode=run_mode(s), sbatch=shutil.which('sbatch') is not None,
                  cores=(f'{physical_cores()}' + (f' ({os.cpu_count()} hardware threads)'
                                                   if (os.cpu_count() or 0) > physical_cores() else '')), vasp_found=v, vasp_major=vasp_major(s), saved=os.path.isfile(system_file()),
                  file=system_file(), defaults=settings_defaults(s))
    except Exception as e:
        return err(e)


@app.route('/api/projects')
def api_projects():
    last = load_registry()['last']
    return ok(projects=list_projects(), workdir=WORKDIR,
              last=last if last and os.path.isfile(os.path.join(last, 'state.json')) else '')


@app.route('/api/browse')
def api_browse():
    """The sub-folders of a folder (default the work folder), the projects among them marked, to open a project
    anywhere on this computer."""
    try:
        p = os.path.realpath(os.path.expanduser(request.args.get('path') or WORKDIR))
        if not os.path.isdir(p):
            return err(f'{p} is not a folder')
        dirs = []
        for n in sorted(os.listdir(p), key=str.lower):
            q = os.path.join(p, n)
            if n.startswith('.') or not os.path.isdir(q):
                continue
            try:
                proj = os.path.isfile(os.path.join(q, 'state.json'))
            except OSError:
                proj = False
            dirs.append({'name': n, 'path': q, 'project': proj})
            if len(dirs) >= 500:
                break
        return ok(path=p, parent=os.path.dirname(p), dirs=dirs, project=os.path.isfile(os.path.join(p, 'state.json')))
    except OSError as e:
        return err(e)


@app.route('/api/inspect', methods=['POST'])
def api_inspect():
    d = request.json or {}
    try:
        info = inspect_poscar(d.get('poscar', ''))
        ranks = d.get('ranks', '1 1 1 0 0 0 0 0')
        for k, v in info['supercells'].items():
            if 'natoms' in v:
                v['snapshots'] = suggest_snapshots(v['natoms'], ranks)
        return ok(info=info)
    except Exception as e:
        return err(e)


@app.route('/api/project')
def api_project():
    """Everything page 2 shows for a project."""
    try:
        proj = proj_path(request.args.get('project'))
        register_project(proj, last=True)      # listed from now on, and opened again when the GUI starts
        st = load_state(proj)
        s = settings_from_instr(read_instr(proj), st.get('done'))
        poscar = open(os.path.join(proj, 'POSCAR.input')).read() if os.path.isfile(os.path.join(proj, 'POSCAR.input')) else ''
        try:
            info = inspect_poscar(poscar) if poscar else None
            for k, v in (info or {}).get('supercells', {}).items():
                if 'natoms' in v:
                    v['snapshots'] = suggest_snapshots(v['natoms'], s['ranks'])
        except Exception:
            info = None
        try:
            p, notes = params_now(proj)
            tc = tc_params_now(proj)
        except (Exception, SystemExit) as e:
            p, notes, tc = None, [f'input files: {e}'], None
        return ok(project=proj, name=os.path.basename(proj), settings=s, poscar=poscar, info=info, locks=locks(proj),
                  params=p, notes=notes, tc=tc, started=bool(st.get('done') or st.get('waiting')
                                                                                            or st.get('failed')))
    except Exception as e:
        return err(e)


def strip_auto_kpoints(proj):
    """A KPOINTS_SNAPS block GUI 0.2/0.3 wrote itself is taken out of the instruction file: such a block switches
    the agent's exact-mesh rule off, and the agent writes that mesh (with its warning) without it."""
    if (get_blocks(proj).get('kpoints_snaps') or '').startswith(KP_AUTO):
        write_instr(proj, set_block(read_instr(proj), 'KPOINTS_SNAPS', None))
        return 'aladyn-gui: the KPOINTS_SNAPS block an earlier GUI wrote is removed (the agent makes the supercell mesh)'
    return ''


@app.route('/api/kmesh_advice', methods=['POST'])
def api_kmesh_advice():
    """The k-mesh and supercell the present settings give, and the warning when the supercell mesh is not exact."""
    d = request.json or {}
    try:
        s, _ = clean_settings(d.get('settings') or {})
        proj = proj_path(d['project']) if d.get('project') else None
        if proj:
            cur = settings_from_instr(read_instr(proj), load_state(proj).get('done'))
            for f, why in locks(proj).items():
                if f in s and f != 'poscar':
                    s[f] = cur[f]
        return ok(advice=kmesh_advice(proj, s, d.get('poscar') or ''))
    except (ValueError, RuntimeError, SystemExit, OSError) as e:
        return err(e)


@app.route('/api/save', methods=['POST'])
def api_save():
    """Create the project, or save its settings (and the edited FOCEX files); start it with start=true."""
    d = request.json or {}
    try:
        s, notes = clean_settings(d.get('settings') or {})
        poscar = (d.get('poscar') or '').strip()
        sysd = load_system()
        if not d.get('project'):
            if not s['name'] or not poscar:
                return err('a project name and a POSCAR are needed')
            inspect_poscar(poscar)
            adv = kmesh_advice(None, s, poscar) if s['job'] != 'dft' else {}
            if adv.get('warning') and not d.get('confirm_kmesh'):      # asked before anything is written
                return jsonify(ok=False, confirm=adv['warning'], advice=adv)
            proj = new_project_folder(d.get('folder'), s['name'])
            try:
                setup_project(proj, s, poscar, {}, force=False)
            except Exception:
                if not os.listdir(proj):            # made for this project and still empty
                    os.rmdir(proj)
                raise
            register_project(proj)
            notes.append(f'project created in {proj}')
            instr_before = None
        else:
            proj = proj_path(d['project'])
            instr_before = read_instr(proj)
            st = load_state(proj)
            cur = settings_from_instr(read_instr(proj), st.get('done'))
            cur_poscar = open(os.path.join(proj, 'POSCAR.input')).read().strip() \
                if os.path.isfile(os.path.join(proj, 'POSCAR.input')) else ''
            lk = locks(proj)
            for f in FIELD_STAGE:
                if f == 'poscar':
                    if f in lk and poscar and poscar != cur_poscar:
                        notes.append(f'POSCAR not changed ({lk[f]})')
                    continue
                if f in lk and s[f] != cur[f]:
                    notes.append(f'{f} not changed ({lk[f]}); kept {cur[f]!r}')
                    s[f] = cur[f]
            new_poscar = poscar and poscar != cur_poscar and 'poscar' not in lk
            # a mesh an earlier GUI typed for the density (KMESH_MARK) stays while the relaxation that used it does
            s['kmesh_auto'] = cur['kmesh_auto'] if 'kmesh' in lk else ''
            adv = kmesh_advice(proj, s, poscar if new_poscar else cur_poscar) if s['job'] != 'dft' else {}
            if adv.get('warning'):
                if adv.get('locked') or gui_cfg(proj).get('kmesh_ack') == kmesh_signature(adv, s):
                    pass                               # cannot change any more, or confirmed before
                elif not d.get('confirm_kmesh'):       # asked before anything is written
                    return jsonify(ok=False, confirm=adv['warning'], advice=adv)
            blocks = get_blocks(proj)
            if new_poscar:
                inspect_poscar(poscar)
                for b in ('structure_params', 'dielectric_params'):
                    if blocks.pop(b, None) is not None:
                        notes.append(f'{b.replace("_params", ".params")}: your edited file was for the old POSCAR: removed')
            # the supercell and the exact-mesh rule set the mesh of the relaxation (Agent.auto_mesh)
            # (only while the relaxation has not run: lk has the fields, 'kmesh' is locked from the relaxation on)
            if new_poscar or any(s[f] != cur[f] for f in DFT_FIELDS if f != 'poscar') or (
                    'kmesh' not in lk and any(s[f] != cur[f] for f in ('supercell', 'exact_kmesh', 'kpoints_snaps'))):
                setup_project(proj, s, poscar if new_poscar else cur_poscar, blocks, force=True)
                notes.append('relaxation inputs written again with the new settings' +
                             ('' if not st.get('failed') else '; the failed run is in 01_relax/previous_*'))
            else:
                text = full_instruction(s, current_run_keys(proj, sysd), '.', sysd, blocks)
                check_instr(proj, text)
                write_instr(proj, text)
        if adv.get('warning') and not adv.get('locked'):
            g = gui_cfg(proj)
            g['kmesh_ack'] = kmesh_signature(adv, s)
            save_gui_cfg(proj, g)
            notes.append(adv['warning'] + ' (you chose to run it as it is)')
        elif adv.get('N0'):
            notes.append(f"k-mesh: {adv['N0']} of the {s['kmesh']} density raised to {adv['N']}, so that the supercell "
                         f"({adv['sc']}) has a mesh, {adv['M']}, with exactly the same k-points")
        st = load_state(proj)
        if s['relaxed'] and 'relax' not in st.get('done', {}):
            skip_relax(proj)
            notes.append('relaxation skipped: the POSCAR is used as the relaxed cell')
        if s['born'] in ('auto', 'on') and 'dfpt' not in st.get('done', {}) and 'dielectric_params' in get_blocks(proj):
            write_instr(proj, set_block(read_instr(proj), 'dielectric_params', None))
            notes.append('dielectric.params: your edited file removed (DFPT will compute it)')
        if d.get('params'):
            p = dict(d['params'])
            if s['born'] in ('auto', 'on') and 'dfpt' not in st.get('done', {}):
                p.pop('dielectric_params', None)
            saved = save_params(proj, p)
            if saved:
                notes.append('your edited files kept: ' + ', '.join(x.replace('_params', '.params') for x in saved))
        if instr_before is not None and read_instr(proj) != instr_before:
            notes.append(f'overwritten: {INSTR} (the settings)')
            elk = lambda x: set((fa.keyword(fa.split_blocks(x)[1], 'ELECTRONIC') or '').lower().split())
            if elk(read_instr(proj)) - elk(instr_before) - {'none', 'no', 'off'}:     # steps added
                st = load_state(proj)
                if st.get('done', {}).pop('electronic', None):
                    save_state(proj, st)
                    notes.append('electronic-structure steps added: they run at the next Continue')
        first = not os.path.isdir(os.path.join(proj, INPUTS))
        changed = write_inputs(proj, s['job'])
        if changed:
            notes.append(f'overwritten in {os.path.join(proj, INPUTS)}: ' + ', '.join(changed))
        elif first:
            notes.append(f'input files written to {os.path.join(proj, INPUTS)}')
        if s['born'] == 'typed':
            b = get_blocks(proj).get('dielectric_params', '')
            if not b or not fa.Agent.block_has_charges(b):
                notes.append('Born charges "I give them": type epsilon_inf and the Born charges in dielectric.params '
                             '(input files below); FOCEX then runs with born_flag 2')
        if d.get('start'):
            if busy(proj):
                notes.append('it is already running')
            else:
                # a failed step is tried again (as Retry on page 3): a failed relaxation's OUTCAR is set aside,
                # else it is read again as the result and the step fails at once without running VASP
                start_run(proj, retry=bool(load_state(proj).get('failed')))
                notes.append('started')
        return ok(project=proj, notes=notes)
    except (ValueError, RuntimeError) as e:
        return err(e)
    except SystemExit as e:
        return err(e)
    except Exception as e:
        return err(f'{type(e).__name__}: {e}', 500)


@app.route('/api/status')
def api_status():
    try:
        return ok(**status(proj_path(request.args.get('project'))))
    except (Exception, SystemExit) as e:
        return err(e)


@app.route('/api/action', methods=['POST'])
def api_action():
    """start | retry | stop | cancel | run_from (task) | rerun_focex | rerun_thermacond | check_jobs"""
    d = request.json or {}
    try:
        proj = proj_path(d.get('project'))
        a = d.get('action')
        if a in ('start', 'retry'):
            start_run(proj, retry=a == 'retry')
            return ok(message='running')
        if a in ('stop', 'cancel'):
            return ok(message=stop_run(proj, cancel=a == 'cancel'))
        if a in ('rerun_focex', 'rerun_thermacond'):
            if busy(proj):
                return err('wait until the current run is over')
            st = load_state(proj)
            redo = ('focex', 'plots', 'thermacond') if a == 'rerun_focex' else ('thermacond',)
            if not all(t in st.get('done', {}) for t in ('collect',)):
                return err('FOCEX needs the supercell forces first (step "Forces collected")')
            for t in redo:
                st.get('done', {}).pop(t, None)
            st.pop('failed', None)
            save_state(proj, st)
            tc = fa.Agent(proj).tc_dir()
            if os.path.isfile(os.path.join(tc, 'thermacond.out')):     # an old result must not count as the new one
                os.replace(os.path.join(tc, 'thermacond.out'), os.path.join(tc, 'thermacond.out.prev'))
            start_run(proj)
            return ok(message='running')
        if a == 'run_from':
            redo = run_again_from(proj, d.get('task'))
            return ok(message='running again: ' + ', '.join(redo))
        if a == 'check_jobs':
            cfg = gui_cfg(proj)
            alive = jobs_alive(cfg.get('jobs', []))
            started = check_jobs_once()
            return ok(message='going on' if proj in started else
                      'jobs still in the queue' if alive else 'squeue not available' if alive is None and cfg.get('jobs')
                      else 'no jobs out')
        return err(f'unknown action {a}')
    except (Exception, SystemExit) as e:
        return err(e)


# ── the input files of a step: edit them as they are, run the step again ──────
VASP_FILES = ('INCAR', 'KPOINTS', 'POSCAR', 'job.sh')
FOCEX_FILES = {k: k.replace('_params', '.params') for k in PARAMS}


def step_dirs(proj, task):
    """The run folders of a task, relative to the project (those that exist)."""
    if task == 'relax':
        dirs = ['01_relax']
    elif task == 'scf':
        dirs = ['02_scf']
    elif task == 'dfpt':
        dirs = [os.path.relpath(agent_for(proj).dfpt_dir(), proj)]
    elif task == 'electronic':
        dirs = list(fa.ELECTRONIC.values())
    elif task == 'snaps':
        dirs = ['03_snaps']
    elif task in ('supercells', 'vasp_snaps'):
        dirs = sorted(os.path.relpath(d, proj) for d in glob.glob(os.path.join(proj, '04_supercells', 'snap_*'))
                      if os.path.isdir(d))
        if task == 'vasp_snaps' and os.path.isdir(os.path.join(proj, '04_supercells', 'sym_000')):
            dirs.append(os.path.join('04_supercells', 'sym_000'))
    elif task == 'thermacond':
        dirs = [os.path.relpath(agent_for(proj).tc_dir(), proj)]
    else:
        dirs = []
    return [d for d in dirs if os.path.isdir(os.path.join(proj, d))]


def step_files(proj, task):
    """The input files of a step that can be edited as they are: [{path, label, all}] (path relative to the project;
    all: the folders the saved text is copied to -- the snapshot folders share one INCAR, KPOINTS and job script,
    shown from the first distorted snapshot). FOCEX's five files are not listed here: they go through the instruction
    file (params_now / save_params), as on the Calculation page."""
    out = []
    dirs = step_dirs(proj, task)
    if task in ('supercells', 'vasp_snaps'):
        snaps = [d for d in dirs if re.search(r'snap_\d+$', d)]
        if snaps:
            first = snaps[1] if len(snaps) > 1 else snaps[0]
            for f in ('INCAR', 'KPOINTS', 'job.sh'):
                if os.path.isfile(os.path.join(proj, first, f)):
                    out.append({'path': os.path.join(first, f), 'all': snaps,
                                'label': f'{f} of the {len(snaps)} supercell runs'})
        return out
    names = ('cell.inp', 'supercell.inp', 'snaps.inp') if task == 'snaps' else ('job.sh',) if task == 'thermacond' \
        else VASP_FILES
    for d in dirs:
        for f in names:
            if os.path.isfile(os.path.join(proj, d, f)):
                out.append({'path': os.path.join(d, f), 'all': [d], 'label': f if len(dirs) == 1 else f'{d}/{f}'})
    return out


def snap_text(text, rel):
    """The shared INCAR of the supercell runs as it goes to folder rel: the undistorted cell keeps ISIF = 2 (full
    stress tensor); the start tags (ISTART, ICHARG, LWAVE, LCHARG) are set by the agent when each run starts."""
    if os.path.basename(rel) == 'snap_000':
        return fa.set_tags(text, {'ISIF': 2})
    return text


def set_aside_outcar(d):
    """OUTCAR of d -> OUTCAR.n (as the agent does when it runs VASP again), so that it is not read as the result."""
    f = os.path.join(d, 'OUTCAR')
    if os.path.isfile(f):
        k = 1
        while os.path.exists(os.path.join(d, f'OUTCAR.{k}')):
            k += 1
        os.replace(f, os.path.join(d, f'OUTCAR.{k}'))


def run_again_from(proj, task):
    """This step and every later one are run again: their OUTCARs are set aside, their 'done' marks removed, and
    the run starts. Nothing else is deleted; the input files stay as they are (edited ones are the user's)."""
    if busy(proj):
        raise RuntimeError('wait until the current run is over (or stop it)')
    tasks = project_tasks(proj)
    if task not in tasks:
        raise RuntimeError(f'this project has no step {task}')
    st = load_state(proj)
    done = st.get('done', {})
    if str(done.get(task, '')).startswith('provided') and 'on the cluster' not in str(done[task]):
        raise RuntimeError(f'the step {task} was provided, not run here: {done[task]}')
    first = next((x for x in tasks if x not in done), None)
    if first is not None and tasks.index(first) < tasks.index(task):
        raise RuntimeError(f'the step {first} comes first and is not done: press Continue')
    redo = tasks[tasks.index(task):]
    for x in redo:
        for d in step_dirs(proj, x):
            set_aside_outcar(os.path.join(proj, d))
        done.pop(x, None)
    if 'collect' in redo:                          # else bundle.absorb takes the old forces for those of the new jobs
        for f in glob.glob(os.path.join(proj, '04_supercells', 'FORCEDISP[0-9]*')):
            if not f.endswith('.prev'):
                os.replace(f, f + '.prev')
    if 'thermacond' in redo:
        tc = os.path.join(agent_for(proj).tc_dir(), 'thermacond.out')
        if os.path.isfile(tc):                     # an old result must not count as the new one
            os.replace(tc, tc + '.prev')
    for k in ('failed', 'waiting'):
        st.pop(k, None)
    save_state(proj, st)
    update_cfg(proj, jobs=[], submissions={}, bundle=None, bundle_task=None)
    start_run(proj)
    return redo


@app.route('/api/stepfiles', methods=['GET', 'POST'])
def api_stepfiles():
    """GET ?project&task: the editable input files of the step with their text. POST {project, task, files: {path:
    text}, reset: [path], run: bool}: save the edited files as the user's (state.json user_files: the agent then uses
    them as they are), give back the listed ones to the agent, and with run start again from this step."""
    try:
        if request.method == 'GET':
            proj, task = proj_path(request.args.get('project')), request.args.get('task')
            d = {}
        else:
            d = request.json or {}
            proj, task = proj_path(d.get('project')), d.get('task')
        if str(task).startswith('fit:'):
            return api_fitfiles(proj, task[4:], d if request.method == 'POST' else None)
        if task not in TASKS:
            return err(f'unknown step {task}')
        notes = []
        if request.method == 'POST':
            if busy(proj):
                return err('wait until the current run is over (or stop it)')
            if task == 'focex':
                params = {k: v for k, v in (d.get('files') or {}).items() if k in PARAMS}
                if params:
                    kept = save_params(proj, params)
                    notes.append('saved' + (': ' + ', '.join(FOCEX_FILES[n] for n in kept) + ' kept as yours'
                                            if kept else ' (equal to the generated files)'))
            else:
                known = {f['path']: f for f in step_files(proj, task)}
                st = load_state(proj)
                mine = set(st.get('user_files', []))
                # a KPOINTS of the supercell runs that has not exactly the k-points of the primitive mesh: the
                # warning and the recommendation first, saved only when confirmed (nothing is written before)
                for path, text in (d.get('files') or {}).items():
                    kp2 = os.path.join(proj, '02_scf', 'KPOINTS')
                    if path in known and os.path.basename(path) == 'KPOINTS' and path.startswith('04_supercells') \
                            and 'S' in st and os.path.isfile(kp2) and not d.get('confirm_kmesh'):
                        kind, Np = fa.VASPInputGenerator._parse_kpoints_text(open(kp2).read())
                        S = np.array(st['S'])
                        if kind == 'mesh' and not fa.kpoints_exact(text.replace('\r\n', '\n'), S, Np):
                            ex = fa.exact_sc_kmesh(S, Np)
                            return jsonify(ok=False, confirm=(
                                f"WARNING: {KMESH_WARNING} (this KPOINTS has not exactly the k-points of the mesh "
                                f"{' '.join(map(str, Np))} of the primitive cell, 02_scf)."
                                + (f" RECOMMENDED, because it guarantees that agreement: the Gamma mesh "
                                   f"{' '.join(map(str, ex))} without shift." if ex else
                                   ' RECOMMENDED, because it guarantees that agreement: a supercell that has such a '
                                   'mesh (a multiple m1 x m2 x m3 of the primitive cell with m_i dividing its mesh).')))
                for path, text in (d.get('files') or {}).items():
                    if path not in known:
                        return err(f'{path} is not an input file of the step {task}')
                    text = text.replace('\r\n', '\n').rstrip('\n') + '\n'
                    name = os.path.basename(path)
                    for rel in known[path]['all']:
                        f = os.path.join(proj, rel, name)
                        new = snap_text(text, rel) if name == 'INCAR' and len(known[path]['all']) > 1 else text
                        if not os.path.isfile(f) or open(f).read() != new:
                            with open(f, 'w') as fh:
                                fh.write(new)
                        mine.add(os.path.join(rel, name))
                    notes.append(f'{path} saved' + (f" (in all {len(known[path]['all'])} folders)"
                                                    if len(known[path]['all']) > 1 else ''))
                for path in d.get('reset') or []:
                    if path in known:
                        name = os.path.basename(path)
                        mine -= {os.path.join(rel, name) for rel in known[path]['all']}
                        notes.append(f'{path}: written again by the agent when the step runs')
                st['user_files'] = sorted(mine)
                save_state(proj, st)
            if d.get('run'):
                redo = run_again_from(proj, task)
                notes.append('running again: ' + ', '.join(redo))
        if task == 'focex':
            par = params_now(proj)[0]
            files = [{'path': k, 'label': FOCEX_FILES[k], 'text': v['text'], 'mine': (v.get('source') or '').startswith('your'),
                      'note': v.get('source') or ''} for k, v in par.items()]
        else:
            mine = set(load_state(proj).get('user_files', []))
            files = [{'path': f['path'], 'label': f['label'], 'text': open(os.path.join(proj, f['path'])).read(),
                      'mine': f['path'] in mine, 'note': 'your edited file: used as it is' if f['path'] in mine
                      else 'written by the agent'} for f in step_files(proj, task)]
        tasks = project_tasks(proj)
        redo = tasks[tasks.index(task):] if task in tasks else []
        titles = {a: b for a, b, _ in TASK_INFO}
        return ok(task=task, title=titles.get(task, task), files=files, notes=notes,
                  redo=[titles.get(x, x) for x in redo], busy=busy(proj))
    except (Exception, SystemExit) as e:
        return err(e)


def api_fitfiles(proj, name, d):
    """The files of the fit NAME for the editor of the Progress page (task fit:NAME of /api/stepfiles). d (POST):
    {files: {path: text}, run}: the files are written as they are; with run the fit starts."""
    if name not in fa.Agent(proj).fit_names():
        return err(f'no fit {name} in this project')
    notes = []
    if d is not None:
        if busy(proj):
            return err('wait until the current run is over (or stop it)')
        known = {f['path'] for f in fit_files(proj, name)}
        for path, text in (d.get('files') or {}).items():
            if path not in known:
                return err(f'{path} is not a file of the fit {name}')
            with open(os.path.join(proj, path), 'w') as fh:
                fh.write(text.replace('\r\n', '\n').rstrip('\n') + '\n')
            notes.append(f'{path} saved')
        if d.get('run'):
            start_fit(proj, name)
            notes.append(f'the fit {name} is running')
    files = [{**f, 'text': open(os.path.join(proj, f['path'])).read(), 'mine': False} for f in fit_files(proj, name)]
    a = fa.Agent(proj)
    t = os.path.join(a.tc_dir(name), 'latdyn.params')
    job = int(open(t).read().splitlines()[7].split()[0]) if os.path.isfile(t) else 0
    redo = [f'FOCEX in 05_focex_{name}', 'its plots'] + ([f'THERMACOND (job {job}) in 07_thermacond_{name}'] if job else [])
    return ok(task='fit:' + name, title=f'fit {name}', files=files, notes=notes, redo=redo, busy=busy(proj), fit=name,
              hint=f'The fit {name} runs these files as they are, in its own folders: 05_focex and the steps above are not '
                   'touched.' + ('' if os.path.isfile(t) else ' This fit has no THERMACOND folder.'))


@app.route('/api/fits', methods=['POST'])
def api_fits():
    """{project, action: new, name, source ('' = 05_focex), thermacond: bool}: focex-agent newfit -- the folder
    05_focex_NAME with the *.params of the source fit, POSCARi, FORCEDISPi (and 07_thermacond_NAME/latdyn.params).
    {project, action: run, name}: run that fit."""
    try:
        d = request.json or {}
        proj, name = proj_path(d.get('project')), (d.get('name') or '').strip()
        if d.get('action') == 'run':
            start_fit(proj, name)
            return ok(message=f'the fit {name} is running')
        if d.get('action') != 'new':
            return err('unknown action')
        okk, msg = fa.Agent(proj).new_fit(name, (d.get('source') or '').strip() or None, bool(d.get('thermacond')))
        if not okk:
            return err(msg)
        return ok(name=name, dir='05_focex_' + name, message=msg)
    except (Exception, SystemExit) as e:
        return err(e)


@app.route('/api/import', methods=['POST'])
def api_import():
    try:
        proj = proj_path(request.form.get('project'))
        f = request.files['file']
        os.makedirs(os.path.join(proj, 'bundles'), exist_ok=True)
        path = os.path.join(proj, 'bundles', 'imported_' + os.path.basename(f.filename))
        f.save(path)
        files = bd.import_results(proj, path)
        msg = bd.absorb(proj)
        open(os.path.join(proj, 'report.log'), 'a').write(
            f'[{fa.now()}] aladyn-gui: imported {len(files)} files from {os.path.basename(f.filename)}' + (f'; {msg}' if msg else '') + '\n')
        go = ''
        if gui_cfg(proj).get('auto') and not JOBS.get(proj, {}).get('running'):
            start_job(proj, 'run', resume(proj))
            go = '; the run goes on'
        return ok(files=files, message=(msg or f'{len(files)} files imported') + go)
    except Exception as e:
        return err(e)


@app.route('/api/clone', methods=['POST'])
def api_clone():
    """A new project from an existing one: the relaxed cell, SCF and DFPT are kept (tasks up to dfpt
    provided), the snapshots are made again with the new TEMPERATURE / SUPERCELL / SNAPSHOTS."""
    d = request.json or {}
    try:
        src = proj_path(d.get('project'))
        name = re.sub(r'[^A-Za-z0-9_.-]+', '_', (d.get('name') or '').strip())
        if not name:
            return err('a name for the new project is needed')
        dst = os.path.join(WORKDIR, name)
        if os.path.exists(dst):
            return err(f'{dst} exists')
        os.makedirs(dst)
        for f in (INSTR, 'POSCAR.input', 'POSCAR.init', 'POSCAR0', 'hpc.json'):
            if os.path.isfile(os.path.join(src, f)):
                shutil.copy(os.path.join(src, f), dst)
        if os.path.exists(os.path.join(src, 'POTCAR')):
            shutil.copy(os.path.realpath(os.path.join(src, 'POTCAR')), os.path.join(dst, 'POTCAR'))
        big = {'WAVECAR', 'CHG', 'CHGCAR', 'vasprun.xml', 'DOSCAR', 'PROCAR', 'XDATCAR', 'WFULL', 'TMPCAR'}
        for sub in ('01_relax', '02_scf', '06_dfpt', os.path.join('02_scf', 'dfpt')):
            s_ = os.path.join(src, sub)
            if os.path.isdir(s_):
                os.makedirs(os.path.join(dst, sub), exist_ok=True)
                for f in os.listdir(s_):
                    p = os.path.join(s_, f)
                    if os.path.isfile(p) and f not in big:
                        shutil.copy(os.path.realpath(p), os.path.join(dst, sub, f))
        st0 = load_state(src)
        st = {k: st0[k] for k in ('profile', 'mode', 'sg', 'gap', 'eps', 'Z', 'reuse_relax') if k in st0}
        st['created'] = fa.now()
        st['cloned_from'] = src
        st['done'] = {t: f'provided (from {os.path.basename(src)})' for t in ('relax', 'poscar0', 'scf', 'dfpt')
                      if t in st0.get('done', {})}
        save_state(dst, st)
        t = read_instr(dst)
        for key in ('TEMPERATURE', 'SUPERCELL', 'SNAPSHOTS'):
            v = str(d.get(key.lower(), '')).strip()
            if v:
                t = set_keyword(t, key, v)
        t = set_keyword(t, 'Project', name)
        write_instr(dst, t)
        open(os.path.join(dst, 'report.log'), 'a').write(f'[{fa.now()}] aladyn-gui: new project from {src}\n')
        return ok(project=dst)
    except Exception as e:
        return err(e, 500)


@app.route('/api/file')
def api_file():
    try:
        proj = proj_path(request.args.get('project'))
        p = os.path.realpath(os.path.join(proj, request.args.get('path', '')))
        if not p.startswith(proj + os.sep) or not os.path.isfile(p):
            return err('no such file in the project', 404)
        return send_file(p, as_attachment=request.args.get('download') == '1')
    except Exception as e:
        return err(e)


@app.route('/api/histogram/<kind>')
def api_histogram(kind):
    if snapgui is None:
        return err('SC_SNAPS/sc-snaps-gui.py could not be loaded', 500)
    try:
        proj = proj_path(request.args.get('project'))
        d = os.path.join(proj, '03_snaps')
        fn = {'disp': snapgui._make_displacement_histogram_png,
              'comp': snapgui._make_displacement_component_histogram_png}[kind]
        return Response(fn(os.path.join(d, 'poscar_000'), os.path.join(d, 'snapshots.xyz')), mimetype='image/png')
    except Exception as e:
        return err(e, 500)


# ── page ──────────────────────────────────────────────────────────────────────
HTML = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ALADYN GUI</title>
<style>
:root{--bg:#f0f4f8;--card:#fff;--border:#e2e8f0;--accent:#0369a1;--accent-light:#e0f2fe;--text:#1e293b;--sub:#64748b;
--term-bg:#0f172a;--term-fg:#e2e8f0;--ok:#15803d;--warn:#b45309;--bad:#b91c1c;}
*{box-sizing:border-box;margin:0;padding:0}
body{font:14px/1.5 system-ui,sans-serif;background:var(--bg);color:var(--text)}
header{background:var(--accent);color:#fff;padding:10px 24px;display:flex;align-items:center;gap:18px;flex-wrap:wrap}
header h1{font-size:19px}header .v{font-size:12.5px;opacity:.8}
nav{display:flex;gap:6px;margin-left:12px}
nav a{color:#fff;text-decoration:none;padding:6px 14px;border-radius:18px;background:rgba(255,255,255,.12);font-weight:600;font-size:13.5px;cursor:pointer}
nav a.on{background:#fff;color:var(--accent)}nav a b{display:inline-block;width:20px;height:20px;border-radius:50%;background:rgba(255,255,255,.25);text-align:center;line-height:20px;margin-right:6px;font-size:12px}
nav a.on b{background:var(--accent);color:#fff}
#hdrproj{margin-left:auto;font-size:13px;opacity:.9}
.page{display:none;max-width:1180px;margin:0 auto;padding:18px 18px 90px}.page.on{display:block}
.card{background:var(--card);border:1px solid var(--border);border-radius:10px;padding:16px 18px;margin-bottom:14px}
.ct{font-size:13px;font-weight:700;letter-spacing:.02em;color:var(--accent);margin-bottom:8px}
.ct small{font-weight:400;color:var(--sub);margin-left:8px}
label{font-size:12.5px;color:var(--sub);display:block;margin-bottom:2px}
input,select,textarea{font:13px system-ui;border:1px solid var(--border);border-radius:6px;padding:6px 8px;width:100%;background:#fff;color:var(--text)}
input:disabled,select:disabled,textarea:disabled{background:#f1f5f9;color:#64748b}
input[type=radio],input[type=checkbox]{width:auto;margin-right:6px;vertical-align:-1px}
textarea{font-family:ui-monospace,Menlo,monospace;font-size:12.5px;line-height:1.45}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(220px,1fr));gap:10px 14px}
.btn{padding:7px 16px;border:1px solid var(--border);border-radius:7px;background:#fff;cursor:pointer;font-weight:600;margin:4px 6px 4px 0;color:var(--text)}
.btn.p{background:var(--accent);color:#fff;border-color:var(--accent)}.btn.big{padding:10px 22px;font-size:15px}
.btn.danger{color:var(--bad);border-color:#fecaca}.btn:disabled{opacity:.45;cursor:default}
.opts{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:12px}
.opt{border:2px solid var(--border);border-radius:10px;padding:12px 14px;cursor:pointer;background:#fff}
.opt.on{border-color:var(--accent);background:var(--accent-light)}.opt b{font-size:15px}.opt p{color:var(--sub);font-size:12.5px;margin-top:4px}
.radios label{display:block;color:var(--text);font-size:13px;margin:3px 0;cursor:pointer}
.radios label small{color:var(--sub)}
.muted{color:var(--sub);font-size:12.5px}.note{font-size:12.5px;color:var(--warn);margin:4px 0}
.err{color:var(--bad);font-size:13px;margin:4px 0;white-space:pre-wrap}
.lock{font-size:11.5px;color:var(--warn)}
.checks div{padding:3px 0;font-size:13px}.checks .y{color:var(--ok)}.checks .n{color:var(--bad)}.checks .q{color:var(--sub)}
details{margin-top:8px}summary{cursor:pointer;color:var(--accent);font-weight:600;font-size:13px}
.summary{background:var(--accent-light);border-radius:8px;padding:8px 12px;font-size:13px;margin-top:8px}
.foot{position:fixed;bottom:0;left:0;right:0;background:#fff;border-top:1px solid var(--border);padding:10px 24px;display:flex;gap:10px;align-items:center;z-index:5}
.foot .info{flex:1;font-size:13px;color:var(--sub)}
.tabs{display:flex;gap:4px;flex-wrap:wrap;margin:6px 0}
.tab{padding:4px 10px;border:1px solid var(--border);border-radius:7px;background:#fff;cursor:pointer;font-weight:600;color:var(--sub);font-size:12.5px}
.tab.on{background:var(--accent);color:#fff;border-color:var(--accent)}
#p-calc.wiz [data-w]:not(.won){display:none}#p-calc:not(.wiz) .wonly{display:none}
#w_bar{display:flex;gap:6px;flex-wrap:wrap;margin:0 0 12px}
.wstep{padding:6px 12px;border:1px solid var(--border);border-radius:16px;background:#fff;cursor:pointer;font-size:13px;color:var(--sub);font-weight:600}
.wstep.on{background:var(--accent);color:#fff;border-color:var(--accent)}.wstep.done{color:var(--text)}
#w_sum table{border-collapse:collapse}#w_sum td{padding:4px 14px 4px 0;vertical-align:top;font-size:13.5px}
.term{background:var(--term-bg);color:var(--term-fg);font:12px ui-monospace,Menlo,monospace;padding:10px;border-radius:8px;height:380px;overflow:auto;white-space:pre-wrap}
.banner{border-radius:10px;padding:14px 18px;margin-bottom:14px;border:1px solid var(--border);background:#fff}
.banner h2{font-size:17px;margin-bottom:4px}.banner p{white-space:pre-wrap;font-size:13.5px}
.banner.running,.banner.jobs{border-left:6px solid var(--accent)}.banner.bundle,.banner.waiting,.banner.stopped{border-left:6px solid var(--warn)}
.banner.failed{border-left:6px solid var(--bad)}.banner.done{border-left:6px solid var(--ok)}.banner.new{border-left:6px solid #94a3b8}
.two{display:grid;grid-template-columns:340px 1fr;gap:14px}
.step{display:flex;gap:10px;padding:6px 0;border-bottom:1px solid var(--border)}.step:last-child{border:none}
.dot{width:20px;height:20px;border-radius:50%;flex:none;display:flex;align-items:center;justify-content:center;color:#fff;font-size:11px;font-weight:700;background:#cbd5e1}
.done .dot,.provided .dot{background:var(--ok)}.running .dot{background:var(--accent)}.waiting .dot{background:var(--warn)}.failed .dot{background:var(--bad)}.skipped .dot{background:#94a3b8}
.step a.sa{font-size:11.5px;margin-left:8px;cursor:pointer;color:var(--accent);text-decoration:underline}.step b{font-size:13px}.step small{display:block;color:var(--sub);font-size:11.5px;white-space:pre-wrap;max-height:90px;overflow:auto}
.pill{display:inline-block;padding:1px 8px;border-radius:10px;background:var(--accent-light);color:var(--accent);font-size:12px;font-weight:600}
iframe{width:100%;height:640px;border:1px solid var(--border);border-radius:8px;margin-top:8px}
table.k{border-collapse:collapse;font-size:13px}table.k td{padding:2px 12px 2px 0}
@media(max-width:900px){.two{grid-template-columns:1fr}}
</style></head><body>
<header><h1>ALADYN GUI</h1><span class="v">FOCEX · SC-SNAPS · THERMACOND — v__VERSION__</span>
<nav><a id="n-sys" onclick="go('sys')"><b>1</b>System</a><a id="n-calc" onclick="go('calc')"><b>2</b>Calculation</a><a id="n-prog" onclick="go('prog')"><b>3</b>Progress and results</a></nav>
<span id="hdrproj"></span></header>

<!-- ───────────────────────── page 1: system ───────────────────────── -->
<section class="page" id="p-sys">
 <div class="card"><div class="ct">Where do the calculations run?</div>
  <div class="opts">
   <div class="opt" id="o-workstation" onclick="setMode('workstation')"><b>This workstation</b>
    <p>VASP, FOCEX and THERMACOND run on this computer, one step after the other, until the end.</p></div>
   <div class="opt" id="o-slurm" onclick="setMode('slurm')"><b>HPC cluster (SLURM)</b>
    <p>Every DFT stage and THERMACOND run as SLURM jobs. When this GUI runs on the cluster (login node, through an ssh
    tunnel) it submits them and goes on by itself when they are done; elsewhere it makes bundles to run there.</p></div>
  </div></div>

 <div class="card" id="c-ws"><div class="ct">This workstation</div>
  <div class="grid">
   <div><label>VASP command (vasp_std)</label><input id="y_vasp_exec"></div>
   <div><label>VASP version</label><select id="y_vasp_version"><option value="">read from the binary</option><option value="6">6</option><option value="5">5 (no r2SCAN)</option></select></div>
   <div><label>MPI launcher (the rank count follows it)</label><input id="y_mpi_launch"></div>
   <div><label>MPI ranks (cores: <span id="y_cores"></span>)</label><input id="y_ranks"></div>
   <div><label>THERMACOND binary</label><input id="y_tcond_x"></div>
   <div><label>LOBSTER binary <small>(only for the LOBSTER option)</small></label><input id="y_lobster_x" placeholder="e.g. ~/bin/lobster-5.1.1"></div>
  </div></div>

 <div class="card" id="c-slurm"><div class="ct">The cluster</div>
  <p class="muted" id="y_sbatch"></p>
  <div class="grid">
   <div><label>Account (allocation)</label><input id="h_account"></div>
   <div><label>Partition</label><input id="h_partition"></div>
   <div><label>Nodes per VASP job</label><input id="h_nodes"></div>
   <div><label>Tasks (MPI ranks) per node</label><input id="h_ntasks_per_node"></div>
   <div><label>Walltime of a VASP job</label><input id="h_time"></div>
   <div><label>Walltime of THERMACOND</label><input id="h_time_thermacond"></div>
   <div><label>Memory (optional, e.g. 64G)</label><input id="h_mem"></div>
   <div><label>MPI launcher (srun or mpirun)</label><input id="h_mpi_cmd"></div>
   <div><label>VASP command on the cluster</label><input id="h_vasp_exec"></div>
   <div><label>VASP version on the cluster</label><select id="y_vasp_version2"><option value="">unknown</option><option value="6">6</option><option value="5">5 (no r2SCAN)</option></select></div>
   <div><label>THERMACOND binary on the cluster</label><input id="h_tcond_exec"></div>
   <div><label>LOBSTER binary on the cluster <small>(LOBSTER option)</small></label><input id="h_lobster_exec"></div>
   <div><label>python3 on the cluster</label><input id="h_python"></div>
   <div><label>Jobs</label><select id="y_submit"><option value="auto">submit from here when sbatch is here, else bundles</option><option value="bundle">always bundles</option></select></div>
  </div>
  <div class="grid" style="margin-top:8px;grid-template-columns:1fr 1fr">
   <div><label>Lines run before VASP / THERMACOND in every job (module load ...)</label><textarea id="h_modules" rows="3"></textarea></div>
   <div><label>More #SBATCH lines (optional)</label><textarea id="h_extra_sbatch" rows="3"></textarea></div>
  </div></div>

 <div class="card"><div class="ct">Here (where this GUI runs)</div>
  <div class="grid">
   <div><label>POTCAR library (VASP_POTCAR_DIR)</label><input id="y_potcar_dir"></div>
   <div><label>FOCEX</label><input id="y_focex_x"></div>
   <div><label>SC-SNAPS</label><input id="y_sc_snaps_x"></div>
   <div><label>read_outcar</label><input id="y_read_outcar_x"></div>
  </div>
  <p class="muted" style="margin-top:6px">The POTCAR is built here and FOCEX runs here (on a cluster: on the login node, 4 threads).</p></div>

 <div class="card"><div class="ct">Check <small id="y_file"></small></div><div class="checks" id="y_checks"></div><div class="err" id="y_err"></div></div>
 <div class="foot"><span class="info" id="y_info"></span>
  <button class="btn" onclick="saveSystem(false)">Save</button><button class="btn p big" onclick="saveSystem(true)">Save and go on →</button></div>
</section>

<!-- ───────────────────────── page 2: calculation ───────────────────────── -->
<section class="page" id="p-calc">
 <div style="display:flex;gap:6px;align-items:center;margin-bottom:10px"><span class="muted">Layout of this page:</span>
  <div class="tab" id="ly-wiz" onclick="setLayout('wiz')">Step by step</div><div class="tab" id="ly-all" onclick="setLayout('all')">All on one page</div></div>
 <div id="w_bar" class="wonly"></div>
 <div class="card" data-w="1"><div class="ct">Project</div>
  <div class="grid">
   <div><label>Open</label><select id="plist" onchange="pickProject()"></select>
    <button class="btn" type="button" onclick="browse()">Open a folder…</button><button class="btn" type="button" id="b_newfrom" onclick="newFromThis()" style="display:none">New project with these settings</button></div>
   <div><label>Name of the project</label><input id="s_name" placeholder="e.g. AlAs" oninput="folderUi()"></div>
  </div>
  <div id="br_box" style="display:none;margin-top:8px;border:1px solid var(--border);border-radius:8px;padding:8px">
   <div style="display:flex;gap:6px;align-items:center"><button class="btn" type="button" onclick="browse(BR.parent)">↑ up</button>
    <input id="br_path" style="flex:1" onkeydown="if(event.key==='Enter')browse(this.value)"><button class="btn" type="button" onclick="browse($('br_path').value)">Go</button>
    <button class="btn" type="button" onclick="$('br_box').style.display='none'">Close</button></div>
   <div class="muted" id="br_msg" style="margin:4px 0"></div>
   <div id="br_list" style="max-height:260px;overflow:auto"></div></div>
  <div style="margin-top:8px"><label>Folder of the calculations (full path; made if it does not exist; an existing folder that holds files is not used)</label>
   <input id="s_folder" placeholder="__WORKDIR__/<name>" oninput="this.dataset.user=this.value?1:''"></div><div id="c_notes"></div></div>

 <div class="card" data-w="1"><div class="ct">1 · Structure <span class="lock" id="lk_poscar"></span></div>
  <div class="grid" style="grid-template-columns:2fr 1fr">
   <div><label>POSCAR (choose a file or paste)</label><button class="btn" type="button" onclick="choosePos()">Choose a POSCAR file…</button>
    <input type="file" id="s_file" onchange="readPos()" style="display:none"><div id="s_posnote"></div>
    <textarea id="s_poscar" rows="9" placeholder="POSCAR" oninput="poscarChanged()" data-f="poscar"></textarea></div>
   <div><div id="s_info" class="muted">The structure is read as you paste it.</div>
    <label style="margin-top:10px"><input type="checkbox" id="s_relaxed" data-f="relaxed">Already relaxed with these same settings (skip the relaxation)</label></div>
  </div></div>

 <div class="card" data-w="2"><div class="ct">2 · VASP: relaxation, SCF, DFPT</div>
  <div class="grid">
   <div><label>Functional <span class="lock" id="lk_functional"></span></label><select id="s_functional" data-f="functional"><option>R2SCAN</option><option>PBEsol</option><option>PBE</option><option>LDA</option><option>HSE06</option></select><div class="note" id="s_fnote"></div></div>
   <div><label>Accuracy</label><select id="s_accuracy" data-f="accuracy"><option value="Accurate">Accurate (ENCUT 600 eV, EDIFF 1E-7)</option><option value="Normal">Normal (450 eV, 1E-6)</option></select></div>
   <div><label>k-mesh of relaxation and SCF</label><select id="s_kmesh" data-f="kmesh" onchange="kmeshUi()"><option value="coarse">coarse (1000 k-points per atom)</option><option value="fine">fine (6000; metals)</option><option value="custom">n1 n2 n3 ...</option></select>
    <input id="s_kmesh_c" placeholder="8 8 8" style="display:none;margin-top:4px" data-f="kmesh" oninput="advise()"><div class="muted" id="s_khint"></div></div>
  </div>
  <div style="margin-top:10px"><label>Born charges and ε∞ (LO-TO splitting of polar crystals) <span class="lock" id="lk_born"></span></label>
   <div class="radios" id="s_born">
    <label><input type="radio" name="born" value="auto" data-f="born">from DFPT when the SCF shows a band gap <small>(default)</small></label>
    <label><input type="radio" name="born" value="on" data-f="born">from DFPT always</label>
    <label><input type="radio" name="born" value="typed" data-f="born">I give them <small>(type them in dielectric.params below)</small></label>
    <label><input type="radio" name="born" value="none" data-f="born">none <small>(no DFPT; no LO-TO splitting)</small></label>
   </div></div>
  <div style="margin-top:10px"><label>Electronic structure on the SCF of the relaxed cell <small>(optional; VASP-Flow's steps and plots, after the DFPT)</small></label>
   <div class="radios" id="s_el">
    <label><input type="checkbox" name="el" value="bands" onchange="elNote()">band structure <small>(non-self-consistent along the high-symmetry path; fat bands) → 08_bands</small></label>
    <label><input type="checkbox" name="el" value="dos" onchange="elNote()">density of states <small>(2× the SCF k-mesh, tetrahedra; projected on the elements) → 09_dos</small></label>
    <label><input type="checkbox" name="el" value="elf" onchange="elNote()">electron localization function <small>(ELFCAR; bond profiles and a plane) → 10_elf</small></label>
    <label><input type="checkbox" name="el" value="lobster" onchange="elNote()">LOBSTER <small>(COHP, COBI, COOP, charge spilling; needs the LOBSTER binary of the System page) → 11_lobster</small></label>
   </div><div class="note" id="s_elnote"></div></div>
  <details id="d_incar"><summary>INCAR and KPOINTS of the relaxation, SCF and DFPT (generated from the choices above; the INCARs are editable)</summary>
   <p class="muted" style="margin:6px 0">Each INCAR follows the functional, accuracy, k-mesh and Born-charge choices as you change them. Edit a step's INCAR directly: the lines you change or add are kept as yours and the rest keeps following the choices above. Tags such as MAGMOM, ISPIN, LDAU* apply to every step, the supercell runs included (those have their own box in section 4).</p>
   <div class="tabs" id="pv_tabs"><div class="tab on" id="pvt-relax" onclick="pvPick('relax')">relaxation</div><div class="tab" id="pvt-scf" onclick="pvPick('scf')">SCF</div><div class="tab" id="pvt-dfpt" onclick="pvPick('dfpt')">DFPT</div></div>
   <div class="grid" style="grid-template-columns:3fr 2fr">
    <div><label>INCAR <span class="lock" id="pv_lock"></span> <span class="muted" id="pv_src"></span></label><textarea id="pv_incar" rows="18" spellcheck="false" oninput="pvEdited()" onchange="pvRefresh()"></textarea>
     <div class="muted" id="pv_mine"></div><button class="btn" type="button" onclick="pvReset()">Back to generated</button></div>
    <div><label>KPOINTS <span class="muted">(from the k-mesh box)</span></label><textarea id="pv_kpoints" rows="8" readonly></textarea>
     <label style="margin-top:8px">INCAR tags for every step, the supercell runs included <span class="lock" id="lk_incar_all"></span></label><textarea id="s_incar_all" rows="4" data-f="incar_all" placeholder="e.g. ISPIN = 2" onchange="pvRefresh()"></textarea></div>
   </div>
   <p class="muted" id="pv_later" style="margin:6px 0"></p>
   <textarea id="s_incar_relax" data-f="incar_relax" hidden></textarea><textarea id="s_incar_scf" data-f="incar_scf" hidden></textarea><textarea id="s_incar_dfpt" data-f="incar_dfpt" hidden></textarea>
  </details></div>

 <div class="card" data-w="3"><div class="ct">3 · What to compute</div>
  <div class="opts">
   <div class="opt" id="o-focex" onclick="setJob('focex')"><b>FOCEX</b><p>Force constants, phonon bands and DOS, Grüneisen parameters, elastic constants, thermodynamics.</p></div>
   <div class="opt" id="o-focex_tc" onclick="setJob('focex_tc')"><b>FOCEX + THERMACOND</b><p>All of FOCEX, then the phonon linewidths and the lattice thermal conductivity (needs the cubic force constants).</p></div>
   <div class="opt" id="o-dft" onclick="setJob('dft')"><b>DFT only</b><p>Relaxation, SCF, DFPT and the electronic-structure steps chosen in section 2; no phonons (a VASP-Flow-type run).</p></div>
  </div></div>

 <div class="card" id="c-fx" data-w="4"><div class="ct">4 · FOCEX: supercell, snapshots, force constants</div>
  <div class="grid">
   <div><label>Supercell <span class="lock" id="lk_supercell"></span></label><select id="s_supercell" data-f="supercell" onchange="scUi()"></select>
    <input id="s_supercell_c" placeholder="9 integers: rows in primitive units" style="display:none;margin-top:4px" data-f="supercell" oninput="advise()"></div>
   <div><label>Snapshots <span class="lock" id="lk_snapshots"></span></label><input id="s_snapshots" data-f="snapshots" oninput="this.dataset.user=1;eqHint()"><div class="muted" id="s_snhint"></div></div>
   <div><label>Force constants</label><select id="s_ranks" data-f="ranks" onchange="eqHint()"><option value="1 1 0 0 0 0 0 0">harmonic</option><option value="1 1 1 0 0 0 0 0">harmonic + cubic</option><option value="1 1 1 1 0 0 0 0">harmonic + cubic + quartic</option></select></div>
   <div><label>Neighbour shells for ranks 2..8</label><input id="s_range" data-f="range"></div>
  </div>
  <div style="margin-top:6px"><label style="font-weight:normal"><input type="checkbox" id="s_exact_kmesh" data-f="exact_kmesh" checked onchange="advise()">small / large supercell: only those whose k-mesh has exactly the k-points of the primitive cell's mesh (recommended: forces and pressure then agree with the primitive cell's)</label>
   <div id="s_kadv" style="margin-top:4px"></div></div>
  <div style="margin-top:8px"><label>Displacements of the snapshots <span class="lock" id="lk_disp_mode"></span></label>
   <div class="radios"><label><input type="radio" name="disp_mode" value="target" data-f="disp_mode">rms displacement <input id="s_disp_target" data-f="disp_target" style="width:80px"> Å <small>(the temperature is tuned to it; default 0.02 Å)</small></label>
   <label><input type="radio" name="disp_mode" value="temperature" data-f="disp_mode">temperature <input id="s_temperature" data-f="temperature" style="width:80px"> K <small>(effective phonons at that temperature)</small></label></div></div>
  <details><summary>more: FC2 range</summary><div class="grid" style="margin-top:6px"><div><label>FC2 range (0: from the supercell)</label><input id="s_fc2range" data-f="fc2range"></div></div></details>
  <details id="d_sc"><summary>VASP of the supercell runs: INCAR tags and KPOINTS (optional)</summary>
   <div class="grid" style="grid-template-columns:1fr 1fr;margin-top:6px">
    <div><label>INCAR tags of the supercell runs <span class="lock" id="lk_incar_snaps"></span></label><textarea id="s_incar_snaps" rows="5" data-f="incar_snaps" placeholder="none: the generated static INCAR as it is&#10;e.g. NELM = 150"></textarea>
     <div class="muted">TAG = value lines added to (or replacing) the generated INCAR of the supercell runs.</div></div>
    <div><label>KPOINTS of the supercell runs <span class="lock" id="lk_kpoints_snaps"></span></label><textarea id="s_kpoints_snaps" rows="5" data-f="kpoints_snaps" placeholder="appears when the POSCAR is read" oninput="kpHint();advise()"></textarea>
     <div class="muted" id="s_kphint"></div></div>
   </div></details>
  <div style="margin-top:10px"><div class="ct" style="margin-bottom:2px">The five FOCEX input files <small>as FOCEX will read them; edit what you need</small></div>
   <div id="f_none" class="muted">They appear once the project exists: <button class="btn" onclick="save(false)">Create the project and show them</button></div>
   <div id="f_box" style="display:none"><div id="f_notes"></div><div class="tabs" id="f_tabs"></div>
    <textarea id="f_text" rows="20" spellcheck="false"></textarea>
    <div><span class="pill" id="f_src"></span> <button class="btn" onclick="resetFile()">Back to the generated file</button>
    <span class="muted">structure.params takes the relaxed cell after the relaxation and dielectric.params the DFPT result; your other lines stay.</span></div></div>
  </div></div>

 <div class="card" id="c-tc" data-w="5"><div class="ct">5 · THERMACOND</div>
  <div class="radios"><label><input type="radio" name="tc_job" value="3" onchange="tcSolverUi()">thermal conductivity: RTA and full (iterative) solution <small>(default)</small></label>
   <label><input type="radio" name="tc_job" value="2" onchange="tcSolverUi()">thermal conductivity: RTA and full (direct) solution</label>
   <label><input type="radio" name="tc_job" value="1" onchange="tcSolverUi()">phonon linewidths on the band path only</label></div>
  <div class="grid" style="margin-top:8px">
   <div><label>q mesh n1 n2 n3</label><input id="s_tc_mesh" placeholder="appears when the POSCAR is read"><div class="muted" id="s_tc_meshhint"></div></div>
   <div><label>Temperatures: Tmin Tmax number (K)</label><input id="s_tc_T" placeholder="50 1000 20"></div>
   <div id="tc_solver_box"><label>Solver of the full solution</label><select id="s_tc_solver"></select></div>
  </div>
  <details><summary>latdyn.params of the THERMACOND run</summary><textarea id="tc_text" rows="14" readonly></textarea><span class="pill" id="tc_src"></span></details>
 </div>

 <div class="card wonly" data-w="6"><div class="ct">Review <small>what will be saved and run</small></div><div id="w_sum"></div><div id="w_notes"></div></div>
 <div class="card" data-w="6"><details><summary>Advanced: your own instruction lines</summary>
  <p class="muted" style="margin:6px 0">Any keyword of the FOCEX agent or VASP-Flow (MAGMOM, GGA_U, ENCUT, LASSO_RATIO, ...), one per line.</p>
  <textarea id="s_extra" rows="4" data-f="extra"></textarea></details></div>

 <div class="foot"><span class="info" id="c_run"></span><span class="err" id="c_err"></span>
  <button class="btn wonly" id="w_back" onclick="wMove(-1)">← Back</button><button class="btn p wonly" id="w_next" onclick="wMove(1)">Next →</button>
  <button class="btn" onclick="save(false)">Save</button><button class="btn p big" id="b_start" onclick="save(true)">Save and start ▶</button></div>
</section>

<!-- ───────────────────────── page 3: progress ───────────────────────── -->
<section class="page" id="p-prog">
 <div id="g_none" class="card muted">No project open: choose one on the Calculation page.</div>
 <div id="g_box" style="display:none">
 <div class="banner" id="g_banner"><h2 id="g_title"></h2><p id="g_text"></p><div id="g_btns" style="margin-top:8px"></div>
  <div id="g_imp" style="display:none;margin-top:8px"><label>results_*.tar.gz made by ./pack_results.sh on the cluster</label>
   <div style="display:flex;gap:8px"><input type="file" id="g_file" style="flex:1"><button class="btn p" onclick="imp()">Import results</button></div></div>
  <div class="muted" id="g_msg" style="margin-top:6px"></div></div>
 <div class="two">
  <div class="card"><div class="ct">Steps</div><div id="g_steps"></div></div>
  <div class="card"><div class="tabs"><div class="tab on" id="lt-job" onclick="logTab('job')">Output of the run</div><div class="tab" id="lt-rep" onclick="logTab('rep')">report.log</div><div class="tab" id="lt-ins" onclick="logTab('ins')">Instruction file</div></div>
   <div class="term" id="g_log">—</div></div>
 </div>
 <div class="card" id="sf_card" style="display:none"><div class="ct">Input files of: <span id="sf_title"></span>
   <small>these are the files in the run folder; what you save here is run exactly as it is</small></div>
  <div id="sf_notes"></div><div class="tabs" id="sf_tabs"></div>
  <textarea id="sf_text" rows="18" spellcheck="false" oninput="sfEdited()"></textarea>
  <div class="muted" id="sf_src" style="margin:4px 0"></div>
  <div style="margin-top:6px"><button class="btn" id="sf_save" onclick="sfSave(false)">Save</button>
   <button class="btn p" id="sf_run" onclick="sfSave(true)">Save and run again from this step ▶</button>
   <button class="btn" id="sf_reset" onclick="sfReset()">Back to the generated file</button>
   <button class="btn" onclick="sfClose()">Close</button> <span class="muted" id="sf_msg"></span></div>
  <p class="muted" id="sf_redo" style="margin-top:6px"></p></div>
 <div class="card" id="ft_card" style="display:none"><div class="ct">Other fits of the same data
   <small>a new fit gets its own folder 05_focex_NAME with the .params files of an earlier fit, POSCARi and FORCEDISPi; edit the files and run it. Its THERMACOND runs in 07_thermacond_NAME with its own latdyn.params (q mesh, temperatures, job). The fit of the steps above stays as it is.</small></div>
  <div id="ft_list"></div>
  <div style="display:flex;gap:10px;align-items:flex-end;flex-wrap:wrap;margin-top:8px">
   <div><label>Name of the new fit</label><input id="ft_name" placeholder="e.g. range8" style="width:170px"></div>
   <div><label>Start from the files of</label><select id="ft_from"></select></div>
   <label style="display:flex;align-items:center;gap:6px;margin-bottom:8px"><input type="checkbox" id="ft_tc" style="width:auto"> with THERMACOND</label>
   <button class="btn p" onclick="fitNew()" style="margin-bottom:4px">New fit</button> <span class="muted" id="ft_msg" style="margin-bottom:8px"></span></div></div>
 <div class="card"><div class="ct">Results</div><div id="g_res" class="muted">None yet.</div><iframe id="g_pdf" style="display:none"></iframe><div id="g_hist"></div></div>
 <div class="card">
  <details><summary>More</summary>
   <div class="grid" style="margin-top:8px"><div><label>New project from this one (keeps relaxation, SCF, DFPT): name</label><input id="k_name"></div>
    <div><label>Supercell</label><input id="k_supercell" placeholder="SMALL, LARGE or 9 integers"></div><div><label>Snapshots</label><input id="k_snapshots"></div>
    <div><label>Temperature (K)</label><input id="k_temperature"></div></div>
   <button class="btn" onclick="cloneProj()">Create it</button><span class="muted" id="k_msg"></span>
   <p class="muted" style="margin-top:8px">Explanation of a failure and a fix script: <code id="g_diag"></code></p></details></div>
 </div>
</section>

<script>
const $=id=>document.getElementById(id);
const WORKDIR='__WORKDIR__';let SYS=null,P=null,INFO=null,PAR=null,CUR='structure_params',LOCKS={},PAGE='sys',timer=null,STAT=null,LOGTAB='job',GF=null,GCUR='structure_params',inspT=null;
async function api(u,o){try{const r=await fetch(u,o);try{return await r.json()}catch(e){return {ok:false,error:'HTTP '+r.status}}}catch(e){return {ok:false,error:'no answer from the GUI ('+e+')'}}}
const post=(u,b)=>api(u,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(b)});
function esc(s){return String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));}
const q=encodeURIComponent;
function radio(name,v){const e=document.querySelector(`input[name="${name}"][value="${v}"]`);if(e)e.checked=true;}
function radioVal(name){const e=document.querySelector(`input[name="${name}"]:checked`);return e?e.value:'';}

function go(p){PAGE=p;for(const k of ['sys','calc','prog']){$('p-'+k).classList.toggle('on',k===p);$('n-'+k).classList.toggle('on',k===p);}
 if(p==='prog'){refresh();if(SF)sfOpen(SF.task);} if(p==='calc')runInfo(); window.scrollTo(0,0);}

// ───── page 1
const HF=['account','partition','nodes','ntasks_per_node','time','time_thermacond','mem','mpi_cmd','vasp_exec','tcond_exec','lobster_exec','python','modules','extra_sbatch'];
const YF=['vasp_exec','mpi_launch','ranks','tcond_x','lobster_x','potcar_dir','focex_x','sc_snaps_x','read_outcar_x','submit'];
function setMode(m){SYS.system.mode=m;$('o-workstation').classList.toggle('on',m==='workstation');$('o-slurm').classList.toggle('on',m==='slurm');
 $('c-ws').style.display=m==='workstation'?'':'none';$('c-slurm').style.display=m==='slurm'?'':'none';}
function fillSystem(j){SYS=j;const s=j.system;setMode(s.mode);
 for(const k of YF)$('y_'+k).value=s[k]??'';for(const k of HF)$('h_'+k).value=s.slurm[k]??'';
 $('y_vasp_version').value=s.vasp_version||'';$('y_vasp_version2').value=s.vasp_version||'';$('y_cores').textContent=j.cores;
 $('y_sbatch').textContent=j.sbatch?'sbatch is here: this GUI runs on the cluster, so it submits the jobs itself and goes on when they are done.':
  'No sbatch here: each stage becomes a bundle (.tar.gz) to copy to the cluster, run with ./submit_all.sh, and import back. To have the GUI submit and follow the jobs itself, start it on the cluster (ssh -L 5070:localhost:5070 you@cluster, then aladyn-gui there).';
 $('y_checks').innerHTML=j.checks.map(c=>`<div class="${c.ok===true?'y':c.ok===false?'n':'q'}">${c.ok===true?'✓':c.ok===false?'✗':'·'} <b>${esc(c.name)}</b> — ${esc(c.detail)}</div>`).join('');
 $('y_file').textContent=(j.saved?'saved in ':'not saved yet; will be saved in ')+j.file;
 $('y_info').textContent={here:'Runs on this computer.',submit:'Jobs are submitted from here.',bundle:'Bundles for the cluster.'}[j.run_mode];}
function sysPayload(){const s={mode:SYS.system.mode,slurm:{}};for(const k of YF)s[k]=$('y_'+k).value;for(const k of HF)s.slurm[k]=$('h_'+k).value;
 s.vasp_version=s.mode==='workstation'?$('y_vasp_version').value:$('y_vasp_version2').value;return s;}
async function saveSystem(next){$('y_err').textContent='';const j=await post('/api/system',sysPayload());if(!j.ok){$('y_err').textContent=j.error;return;}
 fillSystem(j);if(next)go('calc');}

// ───── page 2
async function projects(sel){const j=await api('/api/projects');$('plist').innerHTML='<option value="">— a new project —</option>'+
 j.projects.map(p=>`<option value="${esc(p.path)}">${esc(p.name)}</option>`).join('');$('plist').value=sel||P||'';}
let BR={};
async function browse(path){$('br_box').style.display='';const j=await api('/api/browse'+(path?'?path='+q(path):''));
 if(!j.ok){$('br_msg').textContent=j.error;return;}BR=j;$('br_path').value=j.path;
 $('br_msg').textContent='Projects are marked ▶: click one to open it; click a folder to look inside. You can also type a path.';
 $('br_list').innerHTML=(j.project?'<div><a href="#" onclick="brPick(-1);return false"><b>▶ open this folder (a project)</b></a></div>':'')+
  (j.dirs.map((d,i)=>`<div><a href="#" onclick="brPick(${i});return false">${d.project?'<b>▶ '+esc(d.name)+'</b> (project)':'📁 '+esc(d.name)}</a></div>`).join('')||'<span class="muted">no sub-folders</span>');}
async function brPick(i){const d=i<0?{path:BR.path,project:true}:BR.dirs[i];if(!d.project){browse(d.path);return;}
 $('br_box').style.display='none';await openProject(d.path);await projects(P);}
function newFromThis(){const s=getSettings();const pos=$('s_poscar').value;P=null;PAR=null;LOCKS={};s.name='';
 setSettings(s);$('s_snapshots').value=s.snapshots;$('s_snapshots').dataset.user=1;eqHint();$('s_poscar').value=pos;$('c_notes').innerHTML='<p class="note">A new project with the settings and POSCAR of the one that was open: give it a name (and a folder), change what you need, then Save.</p>';
 showFiles();applyLocks();$('hdrproj').textContent='';$('s_name').disabled=false;$('s_folder').disabled=false;delete $('s_folder').dataset.user;folderUi();
 $('plist').value='';$('b_newfrom').style.display='none';inspect();}
function pickProject(){const v=$('plist').value;if(v)openProject(v);else newProject();}
function newProject(){P=null;PAR=null;INFO=null;LOCKS={};setSettings(SYS.defaults);$('s_poscar').value='';$('s_info').textContent='The structure is read as you paste it.';
 $('c_notes').innerHTML=$('w_notes').innerHTML='';showFiles();applyLocks();scOptions();$('hdrproj').textContent='';$('s_name').disabled=false;
 $('s_folder').disabled=false;delete $('s_folder').dataset.user;folderUi();$('b_newfrom').style.display='none';WSTEP=1;wShow();}
function folderUi(){if(P||$('s_folder').dataset.user)return;const n=$('s_name').value.trim().replace(/[^A-Za-z0-9_.-]+/g,'_').replace(/^[._]+|[._]+$/g,'');
 $('s_folder').value=n?WORKDIR+'/'+n:'';}
async function openProject(path){const j=await api('/api/project?project='+q(path));if(!j.ok){$('c_err').textContent=j.error;return;}
 P=j.project;$('hdrproj').textContent='project: '+j.name;$('plist').value=P;INFO=j.info;LOCKS=j.locks;setSettings(j.settings);$('s_poscar').value=j.poscar;
 $('s_snapshots').dataset.user=1;showInfo();scOptions(j.settings.supercell);PAR=j.params;showFiles(j.notes);fillDefaults();
 $('tc_text').value=j.tc?j.tc.text:'';$('tc_src').textContent=j.tc?j.tc.source:'';
 $('s_name').disabled=true;$('s_folder').value=P;$('s_folder').disabled=true;$('b_newfrom').style.display='';applyLocks();eqHint();}
function setSettings(s){$('s_name').value=s.name||'';$('s_relaxed').checked=!!s.relaxed;$('s_exact_kmesh').checked=s.exact_kmesh!==false;$('s_functional').value=s.functional;$('s_accuracy').value=s.accuracy;
 if(s.kmesh==='coarse'||s.kmesh==='fine'){$('s_kmesh').value=s.kmesh;$('s_kmesh_c').value='';}else{$('s_kmesh').value='custom';$('s_kmesh_c').value=s.kmesh;} kmeshUi();
 for(const x of document.querySelectorAll('input[name=el]'))x.checked=(s.electronic||'').split(' ').includes(x.value);
 radio('born',s.born);for(const k of ['incar_all','incar_relax','incar_scf','incar_dfpt','incar_snaps','kpoints_snaps','extra'])$('s_'+k).value=s[k]||'';
 if(['incar_all','incar_relax','incar_scf','incar_dfpt'].some(k=>s[k]))$('d_incar').open=true;if(s.incar_snaps||s.kpoints_snaps)$('d_sc').open=true;
 setJob(s.job);$('s_snapshots').value=s.snapshots;delete $('s_snapshots').dataset.user;$('s_ranks').value=s.ranks;$('s_range').value=s.range;$('s_fc2range').value=s.fc2range;
 radio('disp_mode',s.disp_mode);$('s_disp_target').value=s.disp_target;$('s_temperature').value=s.temperature;
 radio('tc_job',String(s.tc_job));$('s_tc_mesh').value=s.tc_mesh||'';$('s_tc_T').value=s.tc_T||'';tcSolverUi(s.tc_solver||'0');
 for(const id of ['s_kpoints_snaps','s_tc_mesh','s_tc_T']){delete $(id).dataset.auto;delete $(id).dataset.send;}
 scOptions(s.supercell);fnote();pvRefresh();}
function getSettings(){const km=$('s_kmesh').value==='custom'?$('s_kmesh_c').value:$('s_kmesh').value;
 const sc=$('s_supercell').value==='custom'?$('s_supercell_c').value:$('s_supercell').value;
 return {name:$('s_name').value,relaxed:$('s_relaxed').checked,exact_kmesh:$('s_exact_kmesh').checked,functional:$('s_functional').value,accuracy:$('s_accuracy').value,kmesh:km,born:radioVal('born'),
  incar_all:$('s_incar_all').value,incar_relax:$('s_incar_relax').value,incar_scf:$('s_incar_scf').value,incar_dfpt:$('s_incar_dfpt').value,
  incar_snaps:$('s_incar_snaps').value,kpoints_snaps:sendVal('s_kpoints_snaps'),job:JOB,supercell:sc,snapshots:$('s_snapshots').value,
  disp_mode:radioVal('disp_mode'),disp_target:$('s_disp_target').value,temperature:$('s_temperature').value,ranks:$('s_ranks').value,range:$('s_range').value,
  fc2range:$('s_fc2range').value,tc_job:radioVal('tc_job')||3,tc_mesh:sendVal('s_tc_mesh'),tc_T:sendVal('s_tc_T'),tc_solver:radioVal('tc_job')==='1'||$('s_tc_solver').value==='0'?'':$('s_tc_solver').value,
  electronic:[...document.querySelectorAll('input[name=el]:checked')].map(x=>x.value).join(' '),extra:$('s_extra').value};}
function elNote(){const el=[...document.querySelectorAll('input[name=el]:checked')].map(x=>x.value),f=$('s_functional').value;let t='';
 if(f==='HSE06'&&el.some(x=>x!=='elf'))t='HSE06: bands, DOS and LOBSTER are not run (non-self-consistent runs do not work with a hybrid functional); ELF is. ';
 if(JOB==='dft'&&!el.length)t+='DFT only without electronic-structure steps: the run stops after the SCF and DFPT.';
 $('s_elnote').textContent=t;}
let JOB='focex_tc';
function setJob(j){JOB=j;for(const k of ['focex','focex_tc','dft'])$('o-'+k).classList.toggle('on',j===k);$('c-tc').style.display=j==='focex_tc'?'':'none';
 $('c-fx').style.display=j==='dft'?'none':'';elNote();
 if(j==='focex_tc'&&$('s_ranks').value==='1 1 0 0 0 0 0 0')$('s_ranks').value='1 1 1 0 0 0 0 0';eqHint();runInfo();wShow();}
// The two layouts of the Calculation page (the same boxes and the same Save): 'wiz' shows one section at a time
// (cards with data-w = step), with Back / Next and a review of the settings as the last step; 'all' shows all of it.
// The choice is kept in the browser (localStorage).
const WNAMES={1:'Project and structure',2:'VASP',3:'What to compute',4:'FOCEX',5:'THERMACOND',6:'Review and start'};
let LAYOUT='wiz',WSTEP=1;
function wSteps(){return [1,2,3].concat(JOB==='dft'?[]:[4],JOB==='focex_tc'?[5]:[],[6]);}
function setLayout(l){LAYOUT=l==='all'?'all':'wiz';try{localStorage.setItem('aladyn_layout',LAYOUT);}catch(e){}
 $('p-calc').classList.toggle('wiz',LAYOUT==='wiz');$('ly-wiz').classList.toggle('on',LAYOUT==='wiz');$('ly-all').classList.toggle('on',LAYOUT==='all');wShow();}
function wShow(){const st=wSteps();if(!st.includes(WSTEP))WSTEP=st.filter(x=>x<WSTEP).pop()||1;const k=st.indexOf(WSTEP);
 document.querySelectorAll('#p-calc [data-w]').forEach(e=>e.classList.toggle('won',Number(e.dataset.w)===WSTEP));
 $('w_bar').innerHTML=st.map((n,i)=>`<div class="wstep${n===WSTEP?' on':i<k?' done':''}" onclick="wGo(${n})">${i+1} · ${WNAMES[n]}</div>`).join('');
 const wiz=LAYOUT==='wiz',last=k===st.length-1;$('w_back').disabled=k===0;$('w_next').style.display=wiz&&!last?'':'none';
 $('b_start').style.display=wiz&&!last?'none':'';if(wiz&&WSTEP===6)wSum();}
// leaving step 1 for a later one needs a name and a POSCAR that could be read (a new project)
function wCheck(to){if(to>1&&!P){if(!$('s_name').value.trim()||!$('s_poscar').value.trim())return 'Give a name and a POSCAR first.';
  if(!INFO)return 'The POSCAR could not be read: see the message beside it.';}return '';}
function wGo(n){const e=wCheck(n);$('c_err').textContent=e;if(e)n=1;WSTEP=n;wShow();window.scrollTo(0,0);}
function wMove(d){const st=wSteps(),k=st.indexOf(WSTEP)+d;if(k>=0&&k<st.length)wGo(st[k]);}
function wSum(){const s=getSettings(),a=ADV,i=INFO,x=t=>String(t).replace(/ /g,'x'),
  row=(k,v,st)=>`<tr><td class="muted" style="white-space:nowrap">${k}</td><td>${v}</td><td><a href="#" onclick="wGo(${st});return false">change</a></td></tr>`;
 let h='<table>';
 h+=row('Project',esc(s.name||'—')+' <span class="muted">in '+esc(P||$('s_folder').value||'—')+'</span>',1);
 h+=row('Structure',i?`${esc(i.formula)}, ${i.natoms} atoms in the primitive cell, space group ${esc(i.sg)}`:'<span class="err">no POSCAR read yet</span>',1);
 h+=row('VASP',`${esc(s.functional)}, ${esc(s.accuracy)}; k-mesh of relaxation and SCF ${a&&a.N?esc(x(a.N)):esc(s.kmesh)}`+(s.relaxed?'; the relaxation is skipped':'')+
  ([s.incar_all,s.incar_relax,s.incar_scf,s.incar_dfpt].some(t=>t&&t.trim())?'; with your own INCAR tags':''),2);
 h+=row('Born charges',({auto:'from DFPT when the SCF shows a band gap',on:'from DFPT',typed:'typed in dielectric.params',none:'none'})[s.born]||esc(s.born),2);
 if(s.electronic)h+=row('Electronic structure',esc(s.electronic),2);
 h+=row('Compute',({focex:'FOCEX',focex_tc:'FOCEX + THERMACOND',dft:'DFT only (no phonons)'})[s.job],3);
 if(s.job!=='dft'){
  h+=row('Supercell',a&&a.sc?esc(a.sc).replace(' A ',' Å '):esc(s.supercell),4);
  h+=row('k-mesh of the supercell runs',a&&a.M?`Γ ${esc(x(a.M))}`+(a.own?' (your KPOINTS)':'')+(a.exact?': exactly the k-points of the primitive mesh':
   ' <span class="note">not exactly the k-points of the primitive mesh: forces and pressure are not guaranteed to agree with the primitive cell; you are asked to confirm at Save</span>'):'—',4);
  h+=row('Snapshots',`${esc(s.snapshots)}`+(a&&a.natoms?` × ${a.natoms} atoms`:'')+`; displacements: `+(s.disp_mode==='temperature'?`temperature ${esc(s.temperature)} K`:`rms ${esc(s.disp_target)} Å`),4);
  h+=row('Force constants',`ranks ${esc(s.ranks)}; shells ${esc(s.range)}`+(Number(s.fc2range)?`; FC2 range ${esc(s.fc2range)}`:''),4);
  if(PAR){const ed=Object.keys(PAR).filter(k=>(k===CUR?$('f_text').value:PAR[k].edit)!==PAR[k].generated);
   if(ed.length)h+=row('FOCEX input files','your own: '+esc(ed.map(k=>k.replace('_params','.params')).join(', ')),4);}}
 if(s.job==='focex_tc')h+=row('THERMACOND',({1:'linewidths on the band path',2:'RTA + direct solution',3:'RTA + iterative solution'})[s.tc_job]+
  `; q mesh ${esc($('s_tc_mesh').value||'that of FOCEX')}; temperatures ${esc($('s_tc_T').value||'50 1000 20')} (Tmin Tmax number)`,5);
 if(s.extra&&s.extra.trim())h+=row('Your instruction lines',esc(s.extra.trim().split(/\n/).length+' line(s)'),6);
 h+=row('Runs',esc($('c_run').textContent),6)+'</table>';
 const lk=Object.keys(LOCKS||{}).length;
 h+=`<p class="muted" style="margin-top:8px">`+(lk?'Steps that are done keep their settings (🔒 on the boxes). ':'')+'<b>Save</b> writes the settings; <b>Save and start ▶</b> also starts the run.</p>';
 $('w_sum').innerHTML=h;}
function kmeshUi(){$('s_kmesh_c').style.display=$('s_kmesh').value==='custom'?'':'none';khint();}
function khint(){advise();fillDefaults();}
// ADV: what the server says the agent will do with the k-mesh and the supercell of the page's settings (/api/kmesh_advice):
// the mesh of the relaxation and SCF, the SMALL / LARGE cells, the mesh of the supercell runs, and the warning with the
// recommended strict choice when that mesh has not exactly the k-points of the primitive mesh.
let ADV=null,ADVT=0,ADVN=0;
function advise(){clearTimeout(ADVT);ADVT=setTimeout(advNow,250);}
async function advNow(){const k=++ADVN;if(!P&&!$('s_poscar').value.trim()){ADV=null;$('s_kadv').dataset.err='';advShow();return;}
 const j=await post('/api/kmesh_advice',{project:P,settings:getSettings(),poscar:$('s_poscar').value});if(k!==ADVN)return;
 ADV=j.ok?j.advice:null;$('s_kadv').dataset.err=j.ok?'':(j.error||'');advShow();}
function advShow(){const a=ADV,sel=$('s_supercell'),x=t=>t.replace(/ /g,'x');
 for(const k of ['SMALL','LARGE']){const o=[...sel.options].find(q=>q.value===k),v=a&&a.options&&a.options[k];
  if(o)o.textContent=(k==='SMALL'?'small':'large')+(v&&v.text?': '+v.text.replace(' A ',' Å '):(k==='SMALL'?' (faces ≥ 10 Å, ≤ 100 atoms)':' (faces ≥ 14 Å, ≤ 300 atoms)'));}
 let t='';if(a&&a.N)t=a.fixed?`${x(a.N)}, as used by the relaxation (01_relax/KPOINTS)`:
  a.N0?`${x(a.N0)} for this cell, raised to ${x(a.N)}: the supercell then has a mesh (${x(a.M)}) with exactly the same k-points`:`${x(a.N)} for this cell`;
 $('s_khint').textContent=t;if(a&&a.kpoints)autoFill('s_kpoints_snaps',a.kpoints);
 const w=$('s_kadv');
 if(a&&a.warning)w.innerHTML=`<p class="note" style="color:#b45309;margin:2px 0">${esc(a.warning)}</p>`+
   (a.locked?'':(a.rec&&a.rec.text?`<button class="btn" type="button" onclick="advUse()">Use the recommended</button> <span class="muted">or keep this choice: you are asked to confirm it when you save</span>`:''));
 else if(a&&a.exact)w.innerHTML=`<span class="muted">supercell runs: Γ mesh ${esc(x(a.M))}, exactly the k-points of the mesh ${esc(x(a.N))} of the primitive cell</span>`;
 else w.innerHTML=`<span class="muted">${esc((a&&a.note)||w.dataset.err||'')}</span>`;
 kpHint();eqHint();if(LAYOUT==='wiz'&&WSTEP===6)wSum();}
function advUse(){const r=ADV&&ADV.rec;if(!r)return;const e=$('s_kpoints_snaps');if(!e.disabled){e.value='';delete e.dataset.auto;}
 if(r.supercell){$('s_exact_kmesh').checked=true;$('s_supercell').value=r.named||'SMALL';}scUi();}
// The relaxation, SCF and DFPT inputs, generated by the server from the page's present settings (/api/incar_preview).
// PV[step]: INCAR (with the step's own lines), base (without them), KPOINTS, source, locked. The INCAR box is
// editable: the tags that differ from base become the step's own lines (hidden s_incar_<step>, saved as INCAR_<STEP>).
let PV=null,PVS='relax',pvT=null;
const PV_TRIG=['s_functional','s_accuracy','s_kmesh','s_kmesh_c','s_supercell','s_supercell_c','s_relaxed','s_ranks'];
function pvRefresh(){clearTimeout(pvT);pvT=setTimeout(pvLoad,400);}
async function pvLoad(){const t=$('s_poscar').value.trim();if(!t&&!P){PV=null;$('pv_incar').value='';$('pv_kpoints').value='';$('pv_src').textContent='(appears when the POSCAR is read)';$('pv_mine').textContent='';return;}
 const j=await post('/api/incar_preview',{project:P,settings:getSettings(),poscar:t});
 if(!j.ok){$('pv_src').textContent='(not generated: '+j.error+')';return;}PV=j.steps;pvShow();}
function pvTags(t){const m={};for(const l of (t||'').split('\n')){const x=l.replace(/[!#].*/,'');const i=x.indexOf('=');if(i<0)continue;
 const k=x.slice(0,i).trim().toUpperCase();if(/^[A-Z][A-Z_0-9]*$/.test(k))m[k]=x.slice(i+1).trim().replace(/\s+/g,' ');}return m;}
function pvShow(){if(!PV)return;const v=PV[PVS],e=$('pv_incar');if(document.activeElement!==e)e.value=v.INCAR;e.readOnly=!!v.locked;
 $('pv_kpoints').value=v.KPOINTS;$('pv_src').textContent='('+v.source+')';$('pv_lock').textContent=v.locked?'🔒 '+v.locked:'';pvMine([]);
 $('pv_later').textContent={relax:'',scf:'Shown as a fresh start (ISTART 0, ICHARG 2); when the relaxation kept the cell the SCF reads its CHGCAR and WAVECAR (ISTART 1, ICHARG 1).',
  dfpt:radioVal('born')==='typed'||radioVal('born')==='none'?'Not run with these Born-charge choices (typed or none).':'EFIELD_PEAD is set from the SCF band gap when DFPT starts (half of the Zener limit).'}[PVS];}
function pvMine(gone){const m=$('s_incar_'+PVS).value.trim();
 $('pv_mine').innerHTML=(m?'your lines (kept when the choices above change): <b>'+esc(m.split('\n').join('; '))+'</b>':'as generated')+
  (gone.length?'<br><span class="err">removed: '+esc(gone.join(', '))+' — a generated tag cannot be removed; it comes back. Give it another value instead.</span>':'');}
function pvEdited(){if(!PV||PV[PVS].locked)return;const b=pvTags(PV[PVS].base),e=pvTags($('pv_incar').value),mine=[],gone=[];
 for(const k in e)if(b[k]===undefined||b[k].toUpperCase()!==e[k].toUpperCase())mine.push(`${k} = ${e[k]}`);
 for(const k in b)if(!(k in e))gone.push(k);$('s_incar_'+PVS).value=mine.join('\n');pvMine(gone);}
function pvPick(st){PVS=st;document.querySelectorAll('#pv_tabs .tab').forEach(x=>x.classList.toggle('on',x.id==='pvt-'+st));$('pv_incar').blur();pvShow();}
function pvReset(){if(PV&&PV[PVS].locked)return;$('s_incar_'+PVS).value='';$('pv_incar').blur();pvRefresh();}
document.addEventListener('change',e=>{const x=e.target;if(PV_TRIG.includes(x.id)||x.name==='born')pvRefresh();if(x.id==='s_functional')elNote();});
// A default shown in a box: put in when the box is empty or still holds the previous default. Unless send is set, an
// unchanged default is not saved (the agent makes the same value itself).
function autoFill(id,val,send){const e=$(id);if(e.disabled)return;if(e.value===''||e.value===e.dataset.auto)e.value=val||'';e.dataset.auto=val||'';e.dataset.send=send?1:'';}
function sendVal(id){const e=$(id);return e.value===e.dataset.auto&&!e.dataset.send?'':e.value;}
function latdynLine(n){const t=PAR&&PAR.latdyn_params&&(PAR.latdyn_params.edit||PAR.latdyn_params.text);if(!t)return '';
 const l=t.split('\n')[n-1];return l?l.split('#')[0].trim().split(/\s+/).join(' '):'';}
function fillDefaults(){
 if(P){autoFill('s_tc_mesh',latdynLine(1));autoFill('s_tc_T',latdynLine(6));}
 else{autoFill('s_tc_mesh',INFO&&INFO.tc_mesh||'',true);}
 $('s_tc_meshhint').textContent=P?($('s_tc_mesh').value===$('s_tc_mesh').dataset.auto?'that of FOCEX (latdyn.params line 1)':''):
  (INFO?'about 1000 k-points per atom; denser meshes cost much more (the three-phonon sums grow as the square)':'');kpHint();}
function kpHint(){const e=$('s_kpoints_snaps'),a=ADV;let t='';
 if(e.value&&e.value===e.dataset.auto)t=a&&a.has_exact?'the mesh the supercell runs get: exactly the k-points of the relaxation and SCF mesh; edit it to use your own':
  'the mesh the supercell runs get: the k-spacing of the relaxation and SCF mesh, not the same k-points (see the warning at the supercell); edit it to use your own';
 else if(e.value)t='your own KPOINTS: the whole file'+(a&&a.own&&a.exact===false?'; not the k-points of the primitive mesh: see the warning at the supercell':'');
 $('s_kphint').textContent=t;}
function tcSolverUi(cur){const j=radioVal('tc_job')||'3',e=$('s_tc_solver');cur=cur===undefined?e.value:String(cur);
 const o=j==='2'?[['0','GMRES on the full collision matrix (default)'],['1','SVD of the full collision matrix (slower; a check)']]:
  [['0','iteration (default)'],['2','matrix-free GMRES (converges further, to 1e-8)']];
 e.innerHTML=o.map(([k,t])=>`<option value="${k}">${k}: ${t}</option>`).join('');e.value=o.some(x=>x[0]===cur)?cur:'0';
 $('tc_solver_box').style.display=j==='1'?'none':'';}
function fnote(){const v=SYS&&SYS.vasp_major;$('s_fnote').textContent=$('s_functional').value==='R2SCAN'&&v==='5'?'r2SCAN needs VASP 6 (or 5.4.4 with the r2SCAN patch): VASP 5 runs PBE instead':
 ($('s_functional').value==='R2SCAN'&&!v?'r2SCAN needs VASP 6: give the VASP version on the System page':'');}
// The file chooser is a button, not the bare <input type=file>: a disabled file input (POSCAR locked once the
// relaxation is done or running) ignores clicks without a word. Locked: say why and offer a new project.
function choosePos(){$('s_posnote').innerHTML='';
 if(LOCKS.poscar){$('s_posnote').innerHTML='<p class="note">The POSCAR of this project can no longer change ('+esc(LOCKS.poscar)+
  '). To start from another POSCAR: <button class="btn" type="button" onclick="newProject();choosePos()">New project</button> '+
  '<button class="btn" type="button" onclick="newFromThis();choosePos()">New project with these settings</button></p>';return;}
 $('s_file').click();}
function readPos(){const f=$('s_file').files[0];if(!f)return;$('s_file').value='';f.text().then(t=>{$('s_poscar').value=t;if(!$('s_name').value){$('s_name').value=f.name.replace(/\.(vasp|poscar)$/i,'').replace(/^POSCAR[._-]?/i,'');folderUi();}poscarChanged();});}
function poscarChanged(){clearTimeout(inspT);inspT=setTimeout(inspect,500);}
async function inspect(){const t=$('s_poscar').value.trim();if(!t){INFO=null;showInfo();return;}
 const j=await post('/api/inspect',{poscar:t,ranks:$('s_ranks').value});if(!j.ok){$('s_info').innerHTML='<span class="err">'+esc(j.error)+'</span>';INFO=null;scOptions();return;}
 INFO=j.info;showInfo();scOptions($('s_supercell').value);pvRefresh();}
function showInfo(){if(!INFO){return;}const i=INFO,l=i.latp;
 $('s_info').innerHTML=`<div class="summary"><b>${esc(i.formula)}</b>, space group <b>${esc(i.sg)}</b><br>${i.natoms} atoms in the primitive cell`+
  (i.natoms!==i.natoms_input?` (your cell: ${i.natoms_input})`:'')+`, ${i.nconv} in the conventional cell<br>a b c = ${l.slice(0,3).join(' ')} Å; ${l.slice(3).join(' ')}°`+
  (i.metal_guess?'<br><span class="note">all elements metallic: choose the fine k-mesh</span>':'')+`</div>`;}
function scOptions(cur){const sel=$('s_supercell');
 sel.innerHTML='<option value="SMALL">small (faces ≥ 10 Å, ≤ 100 atoms)</option><option value="LARGE">large (faces ≥ 14 Å, ≤ 300 atoms)</option><option value="custom">my own (9 integers)</option>';
 cur=cur||'SMALL';if(cur==='SMALL'||cur==='LARGE')sel.value=cur;else{sel.value='custom';$('s_supercell_c').value=cur;}scUi();}
function scUi(){$('s_supercell_c').style.display=$('s_supercell').value==='custom'?'':'none';eqHint();khint();}
function suggest(n){const r=$('s_ranks').value.split(' ').map(Number);const t=r[3]?30000:r[2]?15000:3000;return Math.max(r[2]?10:5,Math.min(100,Math.ceil(t/(3*n))));}
function eqHint(){const v=ADV&&ADV.natoms;const n=v,m=parseInt($('s_snapshots').value)||0;
 if(v&&!$('s_snapshots').dataset.user&&!LOCKS.snapshots){$('s_snapshots').value=suggest(n);}
 $('s_snhint').textContent=n?`${parseInt($('s_snapshots').value)||0} × ${n} atoms × 3 = ${(3*n*(parseInt($('s_snapshots').value)||0)).toLocaleString()} force components (suggested: ${suggest(n)})`:'';}
function applyLocks(){document.querySelectorAll('[data-f]').forEach(e=>{const f=e.dataset.f;e.disabled=!!LOCKS[f];});
 for(const f of ['poscar','functional','born','incar_all','incar_relax','incar_scf','incar_dfpt','incar_snaps','kpoints_snaps','supercell','snapshots','disp_mode']){const e=$('lk_'+f);if(e)e.textContent=LOCKS[f]?'🔒 '+LOCKS[f]:'';}
 const dft=!!LOCKS.functional;for(const id of ['s_accuracy','s_kmesh','s_kmesh_c'])$(id).disabled=dft;}
function showFiles(notes){if(!PAR){$('f_none').style.display='';$('f_box').style.display='none';return;}$('f_none').style.display='none';$('f_box').style.display='';
 for(const k in PAR)PAR[k].edit=PAR[k].text;$('f_notes').innerHTML=(notes||[]).map(n=>`<p class="note">${esc(n)}</p>`).join('');
 $('f_tabs').innerHTML=Object.keys(PAR).map(k=>`<div class="tab" id="ft-${k}" onclick="pickFile('${k}')">${k.replace('_params','.params')}</div>`).join('');pickFile(CUR,true);}
function pickFile(k,first){if(PAR&&PAR[CUR]&&!first)PAR[CUR].edit=$('f_text').value;CUR=k;document.querySelectorAll('#f_tabs .tab').forEach(e=>e.classList.remove('on'));
 $('ft-'+k).classList.add('on');$('f_text').value=PAR[k].edit;$('f_src').textContent=PAR[k].source;}
function resetFile(){$('f_text').value=PAR[CUR].generated;}
function runInfo(){if(!SYS)return;const s=SYS.system,h=s.slurm;$('c_run').textContent={here:`Runs here: VASP with ${s.ranks} MPI ranks (${s.mpi_launch})${JOB==='dft'?', DFT steps only':', then FOCEX'+(JOB==='focex_tc'?' and THERMACOND':'')}, without stopping.`,
 submit:`Each stage is submitted to SLURM (${h.partition}, ${h.nodes} node × ${h.ntasks_per_node} tasks); the GUI goes on when the jobs are done.`,
 bundle:'Each stage becomes a bundle to run on the cluster and import back.'}[SYS.run_mode]+' (System page)';}
async function save(start){$('c_err').textContent='';const b={project:P,settings:getSettings(),poscar:$('s_poscar').value,folder:P?'':$('s_folder').value,start:!!start};
 if(PAR){PAR[CUR].edit=$('f_text').value;b.params={};for(const k in PAR)if(PAR[k].edit!==PAR[k].text)b.params[k]=PAR[k].edit;}  // only files edited on this page: one loaded before the relaxation/DFPT must not save their old versions
 if(!P&&(!b.settings.name||!b.poscar.trim())){$('c_err').textContent='Give a name and a POSCAR first.';return;}
 $('c_run').textContent=P?'saving ...':'setting up the project (POTCAR, k-mesh, relaxation inputs) ...';
 let j=await post('/api/save',b);
 if(!j.ok&&j.confirm){   // a supercell mesh that has not exactly the k-points of the primitive mesh: run only when confirmed
  if(!confirm(j.confirm+'\n\nOK: save and run it with this k-mesh all the same.\nCancel: go back and choose (the button "Use the recommended" is at the supercell).')){
   $('c_err').textContent='Not saved: choose the recommended supercell and k-mesh, or confirm your own.';$('d_sc').open=true;runInfo();return;}
  b.confirm_kmesh=true;j=await post('/api/save',b);}
 if(!j.ok){$('c_err').textContent=j.error;runInfo();return;}
 await projects(j.project);await openProject(j.project);$('c_notes').innerHTML=$('w_notes').innerHTML=j.notes.map(n=>`<p class="note">${esc(n)}</p>`).join('');runInfo();wShow();
 if(start)go('prog');}

// ───── page 3
function logTab(k){LOGTAB=k;for(const t of ['job','rep','ins'])$('lt-'+t).classList.toggle('on',t===k);showLog();}
function showLog(){if(!STAT)return;const el=$('g_log');const atEnd=el.scrollTop+el.clientHeight>=el.scrollHeight-20;
 el.textContent=LOGTAB==='job'?((STAT.job.lines||[]).join('\n')+(STAT.job.result?'\n=> '+STAT.job.result:'')||'—'):LOGTAB==='rep'?STAT.report.join('\n'):STAT.instr;
 if(atEnd)el.scrollTop=el.scrollHeight;}
const TITLES={new:'Ready to start',running:'Running',jobs:'Waiting for the cluster jobs',bundle:'Run the bundle on the cluster',waiting:'Inputs ready',failed:'A step failed',stopped:'Stopped',done:'Done'};
async function refresh(){clearTimeout(timer);if(!P){$('g_none').style.display='';$('g_box').style.display='none';return;}
 const j=await api('/api/status?project='+q(P));if(!j.ok){$('g_msg').textContent=j.error;timer=setTimeout(refresh,15000);return;}
 STAT=j;$('g_none').style.display='none';$('g_box').style.display='';$('g_banner').className='banner '+j.phase;$('g_title').textContent=TITLES[j.phase]+' — '+j.name;$('g_text').textContent=j.text;
 const B=[];const b=(a,t,c)=>B.push(`<button class="btn ${c||''}" onclick="act('${a}')">${t}</button>`);
 if(j.phase==='new')b('start','Start ▶','p big');
 if(['stopped','waiting'].includes(j.phase))b('start','Continue ▶','p big');
 if(j.phase==='failed'){b('retry','Retry ▶','p big');B.push(`<button class="btn" onclick="go('calc')">Change the settings</button>`);}
 if(j.phase==='running')b('stop','Stop','danger');
 if(j.phase==='jobs'){b('check_jobs','Check now');b('stop','Stop following');b('cancel','Cancel the jobs','danger');}
 if(j.phase==='bundle'&&j.bundle){B.push(`<a class="btn p" href="/api/file?download=1&project=${q(P)}&path=${q(j.bundle)}">Download ${esc(j.bundle.split('/').pop())}</a>`);b('stop','Stop (to change the settings)');}
 if(['new','stopped','waiting','done'].includes(j.phase))B.push(`<button class="btn" onclick="go('calc')">Settings</button>`);
 $('g_btns').innerHTML=B.join('');$('g_imp').style.display=j.phase==='bundle'?'':'none';
 $('g_steps').innerHTML=j.steps.map((s,i)=>`<div class="step ${s.status}"><div class="dot">${['done','provided'].includes(s.status)?'✓':s.status==='failed'?'!':s.status==='skipped'?'–':i+1}</div><div><b>${esc(s.title)}</b> <span class="muted">${s.status==='todo'?'':s.status}</span>${s.files?`<a class="sa" onclick="sfOpen('${s.task}')">Files</a>`:''}${s.again&&!j.job.running&&j.phase!=='jobs'?`<a class="sa" onclick="runFrom('${s.task}','${esc(s.title)}')">Run again from here</a>`:''}<small>${esc(s.message||s.what)}</small></div></div>`).join('');
 showLog();$('g_diag').textContent=j.diagnose;fitCard(j);
 const R=[];if(j.sg)R.push(`<tr><td>space group</td><td>${esc(j.sg)}</td></tr>`);if(j.gap!=null)R.push(`<tr><td>band gap (SCF)</td><td>${j.gap.toFixed(3)} eV</td></tr>`);
 R.push(`<tr><td>Born charges</td><td>${j.born?'from DFPT, in dielectric.params':'none'}</td></tr>`);
 if(j.focex){const f=j.focex;R.push(`<tr><td>FOCEX fit error</td><td>${f.err!=null?f.err.toFixed(3)+' %':'—'}</td></tr><tr><td>equations / unknowns</td><td>${f.eq??'—'} / ${f.unk??'—'}</td></tr><tr><td>highest frequency</td><td>${f.wmax!=null?f.wmax.toFixed(1)+' 1/cm':'—'}</td></tr><tr><td>lowest ω²</td><td>${f.w2min!=null?f.w2min.toFixed(1)+' (1/cm)²'+(f.w2min<-10?' — imaginary modes':''):'—'}</td></tr>`);}
 $('g_res').innerHTML=`<table class="k">${R.join('')}</table>`+(j.pdfs.length?'<p style="margin-top:8px">Plots: '+j.pdfs.map(f=>`<a href="#" onclick="pdf('${esc(f)}');return false">${esc(f)}</a>`).join(' · ')+'</p>':'');
 $('g_hist').innerHTML=j.snaps&&!$('g_hist').dataset.done?['disp','comp'].map(k=>`<img style="max-width:48%" src="/api/histogram/${k}?project=${q(P)}">`).join(''):$('g_hist').innerHTML;if(j.snaps)$('g_hist').dataset.done=1;
 timer=setTimeout(refresh,j.job.running?2500:(j.phase==='jobs'?10000:15000));}
function pdf(f){const v=$('g_pdf');v.style.display='block';v.src='/api/file?project='+q(P)+'&path='+q(f);}
async function act(a){if(!P)return;if(a==='cancel'&&!confirm('Cancel the submitted SLURM jobs (scancel)?'))return;
 $('g_msg').textContent='...';const j=await post('/api/action',{project:P,action:a});$('g_msg').textContent=j.ok?(j.message||''):j.error;if(PAGE!=='prog')go('prog');else refresh();}
async function imp(){const f=$('g_file').files[0];if(!f||!P)return;const fd=new FormData();fd.append('project',P);fd.append('file',f);$('g_msg').textContent='importing ...';
 const j=await api('/api/import',{method:'POST',body:fd});$('g_msg').textContent=j.ok?j.message:j.error;refresh();}
// The input files of one step, as they are in its run folder (/api/stepfiles). SF: {task, files:[{path,label,text,
// edit,mine,note}], cur}. Save marks an edited file as the user's: the agent then runs it as it is and does not write
// it again; "Back to the generated file" gives it back to the agent. FOCEX's five files go through the instruction
// file (the same as on the Calculation page).
let SF=null;
// Other fits of the same data (/api/fits, focex-agent newfit / fit): the list, and the form of a new one. The form is
// not drawn again at every refresh (the name being typed would be lost); the files of a fit are edited in the card of
// the step files (task fit:NAME).
function fitCard(j){$('ft_card').style.display=j.can_fit?'':'none';if(!j.can_fit)return;const run=!j.job.running&&j.phase!=='jobs';
 const pl=f=>f.pdfs.length?`<details style="margin-top:2px"><summary class="muted">${f.pdfs.length} plots</summary>${f.pdfs.map(x=>`<a href="#" onclick="pdf('${esc(x)}');return false">${esc(x)}</a>`).join(' · ')}</details>`:'';
 $('ft_list').innerHTML=j.fits.length?'<table class="k"><tr><td><b>fit</b></td><td><b>FOCEX</b></td><td><b>THERMACOND</b></td><td></td></tr>'+j.fits.map(f=>`<tr><td><b>${esc(f.name)}</b><br><span class="muted">${esc(f.dir)}</span></td>
  <td>${f.focex?(f.focex.ok?`error ${f.focex.err.toFixed(3)} %, ${f.focex.eq} equations / ${f.focex.unk} unknowns, highest ${f.focex.wmax.toFixed(0)} 1/cm, lowest ω² ${f.focex.w2min.toFixed(1)}${f.focex.w2min<-10?' — imaginary modes':''}`:'failed: '+esc(f.focex.why||'')):'not run yet'}${f.when?` <span class="muted">(${esc(f.when)})</span>`:''}${pl(f)}</td>
  <td>${f.tc_dir?esc(f.tc_dir)+'<br><span class="muted">'+(f.tc?esc((f.tc.ok?'':'failed: ')+f.tc.message):'not run yet')+'</span>':'—'}</td>
  <td style="white-space:nowrap"><a class="sa" onclick="sfOpen('fit:${esc(f.name)}')">Files</a>${run?`<a class="sa" onclick="fitRun('${esc(f.name)}')">Run ▶</a>`:''}</td></tr>`).join('')+'</table>':'<p class="muted">None yet.</p>';
 const names=['',...j.fits.map(f=>f.name)],sel=$('ft_from');if(sel.dataset.k!==P+'|'+names.join('|')){const v=sel.value;sel.innerHTML=names.map(n=>`<option value="${esc(n)}">${n?'05_focex_'+esc(n):'05_focex (the fit of the steps above)'}</option>`).join('');if(names.includes(v))sel.value=v;sel.dataset.k=P+'|'+names.join('|');}
 if($('ft_tc').dataset.p!==P){$('ft_tc').checked=j.tc_on;$('ft_tc').dataset.p=P;$('ft_msg').textContent='';}}
async function fitNew(){if(!P)return;const j=await post('/api/fits',{project:P,action:'new',name:$('ft_name').value,source:$('ft_from').value,thermacond:$('ft_tc').checked});
 if(!j.ok){$('ft_msg').textContent=j.error;return;}$('ft_name').value='';$('ft_msg').textContent='created '+j.dir+': edit its files below, then run it';await refresh();sfOpen('fit:'+j.name);}
async function fitRun(n){if(!P||!confirm('Run the fit '+n+' on the files of 05_focex_'+n+' as they are?'))return;
 const j=await post('/api/fits',{project:P,action:'run',name:n});$('ft_msg').textContent=j.ok?j.message:j.error;refresh();}
async function sfOpen(task){if(!P)return;const j=await api('/api/stepfiles?project='+q(P)+'&task='+q(task));
 if(!j.ok){$('g_msg').textContent=j.error;return;}sfShow(j,SF&&SF.task===task?SF.cur:0);$('sf_card').scrollIntoView({behavior:'smooth',block:'nearest'});}
function sfShow(j,cur){SF={task:j.task,files:j.files,cur:Math.min(cur||0,Math.max(0,j.files.length-1)),redo:j.redo,fit:j.fit||''};for(const f of SF.files)f.edit=f.text;
 $('sf_card').style.display='';$('sf_title').textContent=j.title;$('sf_notes').innerHTML=(j.notes||[]).map(n=>`<p class="note">${esc(n)}</p>`).join('');
 $('sf_tabs').innerHTML=SF.files.map((f,i)=>`<div class="tab" id="sft-${i}" onclick="sfPick(${i})">${esc(f.label)}</div>`).join('');
 $('sf_redo').textContent=j.hint||('Running again from this step also runs again: '+j.redo.slice(1).join(', ')+'. Old OUTCARs are kept as OUTCAR.1, ...; nothing is deleted.');$('sf_reset').style.display=j.fit?'none':'';
 const none=!SF.files.length;$('sf_text').style.display=none?'none':'';$('sf_save').disabled=none||j.busy;$('sf_reset').disabled=none||j.busy;$('sf_run').disabled=j.busy;
 $('sf_run').textContent=j.fit?'Save and run this fit ▶':none?'Run again from this step ▶':'Save and run again from this step ▶';
 if(none){$('sf_src').textContent='This step has no input file to edit here.';return;}sfPick(SF.cur,true);}
function sfPick(i,first){if(!first)SF.files[SF.cur].edit=$('sf_text').value;SF.cur=i;document.querySelectorAll('#sf_tabs .tab').forEach((e,k)=>e.classList.toggle('on',k===i));
 const f=SF.files[i];$('sf_text').value=f.edit;$('sf_src').textContent=f.path.includes('/')?f.path+' — '+f.note:f.note;sfEdited();}
function sfEdited(){if(!SF||!SF.files.length)return;const f=SF.files[SF.cur];$('sf_msg').textContent=$('sf_text').value!==f.text?'edited, not saved':'';}
function sfClose(){SF=null;$('sf_card').style.display='none';}
async function sfSave(run){if(!P||!SF)return;const files={};if(SF.files.length){SF.files[SF.cur].edit=$('sf_text').value;for(const f of SF.files)if(f.edit!==f.text)files[f.path]=f.edit;}
 if(!run&&!Object.keys(files).length){$('sf_msg').textContent='no change';return;}
 if(run&&!confirm(SF.fit?'Run the fit '+SF.fit+'?\n\nThis runs: '+SF.redo.join(', ')+'.':'Run again from "'+$('sf_title').textContent+'"?\n\nThese steps are run again: '+SF.redo.join(', ')+'.'))return;
 $('sf_msg').textContent='saving ...';const b={project:P,task:SF.task,files,run};let j=await post('/api/stepfiles',b);
 if(!j.ok&&j.confirm){if(!confirm(j.confirm+'\n\nOK: save this KPOINTS all the same.\nCancel: go back.')){$('sf_msg').textContent='not saved';return;}
  b.confirm_kmesh=true;j=await post('/api/stepfiles',b);}
 if(!j.ok){$('sf_msg').textContent=j.error;return;}sfShow(j,SF.cur);$('sf_msg').textContent=run?'started':'saved';refresh();}
async function sfReset(){if(!P||!SF||!SF.files.length)return;const f=SF.files[SF.cur];
 if(SF.task==='focex'){const j=await api('/api/project?project='+q(P));if(j.ok&&j.params&&j.params[f.path]){$('sf_text').value=j.params[f.path].generated;sfEdited();}return;}
 if(!f.mine){$('sf_msg').textContent='this file is the generated one';return;}
 const j=await post('/api/stepfiles',{project:P,task:SF.task,files:{},reset:[f.path]});if(!j.ok){$('sf_msg').textContent=j.error;return;}
 sfShow(j,SF.cur);$('sf_msg').textContent='the agent writes it again when the step runs';}
async function runFrom(task,title){if(!P)return;const j=await api('/api/stepfiles?project='+q(P)+'&task='+q(task));if(!j.ok){$('g_msg').textContent=j.error;return;}
 if(!confirm('Run again from "'+title+'"?\n\nThese steps are run again: '+j.redo.join(', ')+'.\nOld OUTCARs are kept as OUTCAR.1, ...'))return;
 $('g_msg').textContent='...';const r=await post('/api/action',{project:P,action:'run_from',task});$('g_msg').textContent=r.ok?(r.message||''):r.error;refresh();}
async function cloneProj(){const j=await post('/api/clone',{project:P,name:$('k_name').value,supercell:$('k_supercell').value,snapshots:$('k_snapshots').value,temperature:$('k_temperature').value});
 $('k_msg').textContent=j.ok?' created '+j.project:' '+j.error;if(j.ok){await projects(j.project);await openProject(j.project);go('calc');}}
document.addEventListener('change',e=>{if(e.target.id==='s_functional')fnote();});

(async()=>{const j=await api('/api/system');if(!j.ok){document.body.innerHTML='<p class="err" style="padding:20px">'+esc(j.error)+'</p>';return;}
 fillSystem(j);const pl=await api('/api/projects');await projects(pl.last);if(pl.last)await openProject(pl.last);else newProject();let ly='wiz';try{ly=localStorage.getItem('aladyn_layout')||'wiz';}catch(e){}setLayout(ly);go(j.saved?'calc':'sys');})();
</script></body></html>
"""


def main():
    global WORKDIR
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--workdir', default=None,
                    help='folder of the projects (default: the one of the last start, else ~/calc); the same '
                         'whatever folder the command is typed in')
    ap.add_argument('--port', type=int, default=5070)
    ap.add_argument('--host', default='127.0.0.1', help='127.0.0.1: this computer only (on a cluster use an ssh tunnel)')
    ap.add_argument('--no-browser', action='store_true', help='do not open the page in the browser')
    a = ap.parse_args()
    url = f'http://localhost:{a.port}'
    remote = bool(os.environ.get('SSH_CONNECTION') or os.environ.get('SSH_TTY'))   # no browser here, use a tunnel
    try:                                     # a GUI already running on that port: open its page, start no second one
        import urllib.request
        with urllib.request.urlopen(f'http://127.0.0.1:{a.port}/api/projects', timeout=2) as r:
            running = json.load(r).get('ok')
    except Exception:
        running = False
    if running:
        print(f'aladyn-gui is already running at {url}' + ('' if a.no_browser or remote else ': opening it'))
        if not (a.no_browser or remote):
            import webbrowser
            webbrowser.open(url)
        return
    r = load_registry()
    WORKDIR = os.path.realpath(os.path.expanduser(a.workdir or r.get('workdir') or '~/calc'))
    if not os.path.isdir(WORKDIR):
        os.makedirs(WORKDIR)
        print(f'aladyn-gui: made the folder {WORKDIR} for the projects')
    if r.get('workdir') != WORKDIR:
        r['workdir'] = WORKDIR
        save_registry(r)
    threading.Thread(target=watcher, daemon=True).start()
    import logging
    import flask.cli
    flask.cli.show_server_banner = lambda *x, **k: None             # Flask's "development server" banner
    logging.getLogger('werkzeug').setLevel(logging.ERROR)            # one line per page refresh otherwise
    print(f'aladyn-gui {VERSION}: projects in {WORKDIR}; settings of this computer in {system_file()}')
    if a.no_browser or remote:
        print(f'Open {url} in your browser' + (' (through an ssh tunnel: ssh -L {0}:localhost:{0} ...)'.format(a.port)
                                               if remote else '') + '. Ctrl-C stops the GUI.')
    else:
        import webbrowser
        print(f'Opening {url} in your browser (else open it yourself). Ctrl-C stops the GUI.')
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    app.run(host=a.host, port=a.port, debug=False, threaded=True)


if __name__ == '__main__':
    main()

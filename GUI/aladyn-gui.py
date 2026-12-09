#!/usr/bin/env python3
"""aladyn-gui -- browser interface for the ALADYN suite: from a POSCAR to force constants (FOCEX), phonons
and the thermal conductivity (THERMACOND). Version 0.2, 2026-12-08.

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
VERSION = '0.2'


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
               'temperature': 'snaps', 'incar_snaps': 'supercells', 'kpoints_snaps': 'supercells'}
DFT_FIELDS = ('poscar', 'functional', 'accuracy', 'kmesh', 'kmesh_auto', 'incar_all', 'incar_relax')   # used at setup (init)
KMESH_MARK = '# k-mesh: '                 # comment before a KMESH the GUI chose: '# k-mesh: coarse, made commensurate ...'
KP_AUTO = 'aladyn-gui:'                   # first line of a KPOINTS_SNAPS block the GUI wrote (not the user's)
INCAR_BLOCKS = {'incar_all': 'INCAR', 'incar_relax': 'INCAR_RELAX', 'incar_scf': 'INCAR_SCF',
                'incar_dfpt': 'INCAR_DFPT', 'incar_snaps': 'INCAR_SNAPS', 'kpoints_snaps': 'KPOINTS_SNAPS'}
KNOWN_KEYS = ('PROJECT', 'MODE', 'PROJECT_DIR', 'FUNCTIONAL', 'ACCURACY', 'DFPT', 'MPI', 'RANKS', 'RANGE', 'FC2RANGE',
              'SUPERCELL', 'SNAPSHOTS', 'TEMPERATURE', 'DISP_TARGET', 'THERMACOND_JOB', 'THERMACOND_MESH',
              'THERMACOND_T', 'THERMACOND_SOLVER', 'VASP_RUN', 'THERMACOND_RUN', 'KMESH', 'KMESH_DENSITY',
              'RELAX_KMESH_DENSITY', 'FOCEX_X', 'SC_SNAPS_X', 'READ_OUTCAR_X', 'THERMACOND_X', 'ELECTRONIC')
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
            'accuracy': 'Accurate', 'kmesh': 'coarse', 'kmesh_auto': '', 'born': 'auto',
            'incar_all': '', 'incar_relax': '', 'incar_scf': '', 'incar_dfpt': '', 'incar_snaps': '', 'kpoints_snaps': '',
            'job': 'focex_tc', 'supercell': 'SMALL', 'snapshots': 50, 'disp_mode': 'target', 'disp_target': 0.02,
            'temperature': 300, 'ranks': '1 1 1 0 0 0 0 0', 'range': '6 2 1 0 0 0 0', 'fc2range': 0,
            'tc_job': 3, 'tc_mesh': '', 'tc_T': '100 900 9', 'tc_solver': '', 'electronic': '', 'extra': ''}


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
    if s['kpoints_snaps'].startswith(KP_AUTO):    # the GUI's own (supercell_kpoints), made again when needed
        s['kpoints_snaps'] = ''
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
            raise ValueError('THERMACOND temperatures: Tmin Tmax number (e.g. 100 900 9)')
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
    kp = keep_blocks.get('kpoints_snaps') or ''
    if kp.startswith(KP_AUTO) and not s.get('kpoints_snaps'):   # the GUI's own mesh (supercell_kpoints): keep it
        text = set_block(text, 'KPOINTS_SNAPS', kp)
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
    for kind, v in sc.items():                    # the relax/SCF mesh with that supercell, per density
        if 'natoms' in v:
            S = fa.choose_supercell(c, n, kind.lower())[0]
            v['kmesh'], v['sc_kpoints'] = {}, {}
            for dens in ('coarse', 'fine'):
                N0 = density_mesh(c['V'], n, dens)
                N = commensurate_mesh(S, c['V'], N0)
                v['kmesh'][dens] = {'N0': 'x'.join(map(str, N0)), 'N': 'x'.join(map(str, N)) if N else None}
                # the Gamma mesh the supercell runs get (the agent's sc_kmesh of the relax/SCF mesh actually used)
                v['sc_kpoints'][dens] = ' '.join(map(str, fa.sc_kmesh(S, c['V'], N or N0)))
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


def supercell_matrix(c, n, supercell):
    """S (rows, primitive units) the snaps task will use for SUPERCELL (SMALL, LARGE or 9 integers)."""
    if str(supercell).upper() in ('SMALL', 'LARGE'):
        return fa.choose_supercell(c, n, str(supercell).lower())[0]
    return np.array([int(x) for x in str(supercell).split()]).reshape(3, 3)


def mesh_fits(S, V, N):
    """True if the agent's supercell mesh sc_kmesh(S, V, N) unfolds exactly onto the primitive Gamma mesh N (the
    test of fa.kmesh_equivalent, as lattices: the supercell mesh steps lie on the primitive mesh and both have the
    same number of points per primitive reciprocal cell)."""
    S = np.asarray(S, float)
    M = fa.sc_kmesh(S, V, N)
    n = int(round(abs(np.linalg.det(S))))
    if int(np.prod(M)) * n != int(np.prod(N)):
        return False
    X = np.diag(1.0 / np.array(M, float)) @ np.linalg.inv(S).T @ np.diag(np.array(N, float))
    return bool(np.allclose(X, np.rint(X), atol=1e-6))


def density_mesh(V, nat, density):
    """The Gamma mesh the agent writes for RELAX_KMESH_DENSITY / KMESH_DENSITY (kmesh_from_kpra on POSCAR.init)."""
    with tempfile.TemporaryDirectory() as t:
        f = os.path.join(t, 'POSCAR')
        with open(f, 'w') as fh:
            fh.write('mesh\n1.0\n' + ''.join('%.12f %.12f %.12f\n' % tuple(v) for v in V) + f'X\n{nat}\nDirect\n' +
                     '0 0 0\n' * nat)
        g = fa.VASPInputGenerator(f, {}, profile={})
        return tuple(int(x) for x in fa.kmesh_from_kpra(g, g._kpra_of(density)))


def commensurate_mesh(S, V, N0):
    """N0 if the supercell mesh unfolds onto it, else the nearest mesh (same proportions, denser first) that does;
    None if none up to 3 x N0 does."""
    if mesh_fits(S, V, N0):
        return tuple(N0)
    cands = {tuple(max(1, int(round(x * f))) for x in N0) for f in np.arange(0.6, 3.001, 0.005)}
    p0 = float(np.prod(N0))
    for N in sorted(cands, key=lambda N: (np.prod(N) < p0, abs(math.log(np.prod(N) / p0)))):
        if mesh_fits(S, V, N):
            return N
    return None


def kmesh_plan(poscar, s):
    """The relax/SCF mesh for the settings: {'N0': density mesh, 'N': mesh used, 'S': supercell rows} or None when
    the user gives the mesh (KMESH or KPOINTS of the supercells). N differs from N0 when N0 does not fit the
    supercell (fcc argon: coarse 10x10x10 with the 2x2x2 conventional supercell; the supercells task stops then)."""
    if s['kmesh'] not in ('coarse', 'fine') or s.get('kpoints_snaps'):
        return None
    p, c = canonical_of(poscar)
    S = supercell_matrix(c, len(p['F']), s['supercell'])
    N0 = density_mesh(c['V'], len(p['F']), s['kmesh'])
    return {'N0': N0, 'N': commensurate_mesh(S, c['V'], N0), 'S': S.tolist()}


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
        plan_kmesh(poscar, s)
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
        for rel in dirs:            # inputs written earlier, maybe for another number of ranks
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
                note = supercell_kpoints(proj)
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


def start_run(proj, retry=False):
    """Start (or continue) the automatic run of proj."""
    if JOBS.get(proj, {}).get('running'):
        raise RuntimeError('already running')
    cfg = gui_cfg(proj)
    if cfg.get('jobs') and jobs_alive(cfg['jobs']):
        raise RuntimeError(f"jobs {' '.join(cfg['jobs'])} are still in the queue: the GUI goes on when they are done")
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
                start_job(proj, 'run', lambda pp, j: drive(pp, j))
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
            if str(done[t]).startswith('provided'):
                s_ = 'provided'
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
                      'message': msgs.get(t, ('', ''))[1] if s_ in ('done', 'failed', 'waiting', 'skipped', 'provided') else ''})
    # the banner: what is going on and what the user can do
    mode = cfg.get('run') or run_mode(load_system())
    if job.get('running'):
        phase, text = 'running', f"Running: {dict((a, b) for a, b, _ in TASK_INFO).get(job.get('task'), job.get('task') or '')}"
    elif w and cfg.get('jobs'):
        phase, text = 'jobs', (f"{len(cfg['jobs'])} cluster job(s) of {w['task']} submitted {cfg.get('jobs_since', '')}: "
                               f"{' '.join(cfg['jobs'][:8])}{' ...' if len(cfg['jobs']) > 8 else ''}. The GUI checks squeue "
                               f'every {WATCH_SECONDS} s and goes on when they are done.')
    elif w and mode == 'bundle':
        phase, text = 'bundle', (f"The {w['task']} runs ({len(w['dirs'])} folder(s)) are packed in a bundle: download it, run it "
                                 'on the cluster (tar xzf ..., ./submit_all.sh, then ./pack_results.sh when the jobs are '
                                 'done), and import the results_*.tar.gz here. The run then goes on by itself.')
    elif w:
        phase, text = 'waiting', f"Inputs of {w['task']} are ready ({len(w['dirs'])} folder(s)): press Continue."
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
    bundles = sorted(os.path.relpath(f, proj) for f in glob.glob(os.path.join(proj, 'bundles', '*.tar.gz'))
                     if not os.path.basename(f).startswith('imported_'))
    fx = (st.get('focex') or {}).get('main') or {}
    return {'project': proj, 'name': os.path.basename(proj), 'steps': steps, 'phase': phase, 'text': text, 'mode': mode,
            'auto': bool(cfg.get('auto')), 'jobs': cfg.get('jobs', []), 'bundle': cfg.get('bundle') if w else None,
            'job': {'running': bool(job.get('running')), 'result': job.get('result', ''), 'lines': job.get('lines', [])[-400:]},
            'report': tail(os.path.join(proj, 'report.log'), 200), 'pdfs': pdfs, 'bundles': bundles,
            'focex': {k: fx.get(k) for k in ('err', 'eq', 'unk', 'wmax', 'w2min')} if fx else None,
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


def plan_kmesh(poscar, s):
    """s['kmesh_auto'] for the settings (the density mesh made commensurate with the supercell, or ''); notes."""
    s['kmesh_auto'] = ''
    try:
        plan = kmesh_plan(poscar, s)
    except SystemExit as e:
        raise ValueError(str(e))
    if plan is None:
        return []
    N0, N = plan['N0'], plan['N']
    if N is None:      # fcc/bcc: shown with the supercell KPOINTS in section 4 (not repeated at every save)
        return []
    if tuple(N) != tuple(N0):
        s['kmesh_auto'] = ' '.join(map(str, N))
        return [f"k-mesh: the {s['kmesh']} mesh {'x'.join(map(str, N0))} does not fit the supercell; "
                f"{'x'.join(map(str, N))} does (the supercell runs need a mesh that unfolds onto it)"]
    return []


def check_supercell_fits(proj, supercell):
    """After the relaxation: a new supercell must fit the relax/SCF mesh (01_relax/KPOINTS); raises ValueError."""
    kp = os.path.join(proj, '01_relax', 'KPOINTS')
    if not os.path.isfile(kp) or not os.path.isfile(os.path.join(proj, 'POSCAR0')):
        return
    kind, N = fa.VASPInputGenerator._parse_kpoints_text(open(kp).read())
    if kind != 'mesh':
        return
    p, c = fa.frame_of(os.path.join(proj, 'POSCAR0'))
    S = supercell_matrix(c, len(p['F']), supercell)
    if not mesh_fits(S, c['V'], N):
        return [f"the supercell {supercell} does not fit the k-mesh {'x'.join(map(str, N))} of the relaxation and SCF: its "
                'runs get a Gamma mesh of the same k-spacing (or give the KPOINTS of the supercells)']
    return []


def supercell_kpoints(proj):
    """Before the supercells task: when the SCF mesh (02_scf/KPOINTS) does not unfold onto any mesh of the supercell
    (state S) and the user gave no KPOINTS_snaps, a KPOINTS_SNAPS block with the agent's own equal-spacing mesh
    (sc_kmesh), marked as the GUI's; removed again when the mesh fits. Returns a note for report.log or ''."""
    blocks = get_blocks(proj)
    user = blocks.get('kpoints_snaps')
    if user and not user.startswith(KP_AUTO):
        return ''
    st = load_state(proj)
    kp = os.path.join(proj, '02_scf', 'KPOINTS')
    if 'S' not in st or not os.path.isfile(kp):
        return ''
    kind, N = fa.VASPInputGenerator._parse_kpoints_text(open(kp).read())
    if kind != 'mesh':
        return ''
    S = np.array(st['S'])
    V = fa.read_vasp_cell(os.path.join(proj, 'POSCAR0'))['A']
    t = read_instr(proj)
    if mesh_fits(S, V, N):
        if user:
            write_instr(proj, set_block(t, 'KPOINTS_SNAPS', None))
        return ''
    M = fa.sc_kmesh(S, V, N)
    body = (f"{KP_AUTO} Gamma {M[0]} {M[1]} {M[2]}, the k-spacing of the primitive {tuple(N)}: no supercell mesh unfolds "
            f"exactly onto it\n0\nGamma\n{M[0]} {M[1]} {M[2]}\n0 0 0\n")
    write_instr(proj, set_block(t, 'KPOINTS_SNAPS', body))
    return (f'aladyn-gui: the primitive mesh {tuple(N)} does not unfold onto any mesh of the supercell {S.tolist()} '
            f'(fcc/bcc with a supercell of the cubic cell): KPOINTS_SNAPS = Gamma {M[0]} {M[1]} {M[2]}, the same k-spacing')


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
            notes += plan_kmesh(poscar, s)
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
            if 'kmesh' in lk:                          # the relaxation's mesh is fixed: the supercell must fit it
                s['kmesh_auto'] = cur['kmesh_auto']
                if 'supercell' not in lk and s['supercell'] != cur['supercell'] and not s['kpoints_snaps']:
                    notes += check_supercell_fits(proj, s['supercell'])
            else:
                notes += plan_kmesh(poscar if new_poscar else cur_poscar, s)
            blocks = get_blocks(proj)
            if new_poscar:
                inspect_poscar(poscar)
                for b in ('structure_params', 'dielectric_params'):
                    if blocks.pop(b, None) is not None:
                        notes.append(f'{b.replace("_params", ".params")}: your edited file was for the old POSCAR: removed')
            if 'relax' not in lk and (new_poscar or any(s[f] != cur[f] for f in DFT_FIELDS if f != 'poscar')):
                setup_project(proj, s, poscar if new_poscar else cur_poscar, blocks, force=True)
                notes.append('relaxation inputs written again with the new settings' +
                             ('' if not st.get('failed') else '; the failed run is in 01_relax/previous_*'))
            else:
                text = full_instruction(s, current_run_keys(proj, sysd), '.', sysd, blocks)
                check_instr(proj, text)
                write_instr(proj, text)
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
                start_run(proj)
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
    """start | retry | stop | cancel | rerun_focex | rerun_thermacond | check_jobs"""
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
            start_job(proj, 'run', lambda p, j: drive(p, j))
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
.term{background:var(--term-bg);color:var(--term-fg);font:12px ui-monospace,Menlo,monospace;padding:10px;border-radius:8px;height:380px;overflow:auto;white-space:pre-wrap}
.banner{border-radius:10px;padding:14px 18px;margin-bottom:14px;border:1px solid var(--border);background:#fff}
.banner h2{font-size:17px;margin-bottom:4px}.banner p{white-space:pre-wrap;font-size:13.5px}
.banner.running,.banner.jobs{border-left:6px solid var(--accent)}.banner.bundle,.banner.waiting,.banner.stopped{border-left:6px solid var(--warn)}
.banner.failed{border-left:6px solid var(--bad)}.banner.done{border-left:6px solid var(--ok)}.banner.new{border-left:6px solid #94a3b8}
.two{display:grid;grid-template-columns:340px 1fr;gap:14px}
.step{display:flex;gap:10px;padding:6px 0;border-bottom:1px solid var(--border)}.step:last-child{border:none}
.dot{width:20px;height:20px;border-radius:50%;flex:none;display:flex;align-items:center;justify-content:center;color:#fff;font-size:11px;font-weight:700;background:#cbd5e1}
.done .dot,.provided .dot{background:var(--ok)}.running .dot{background:var(--accent)}.waiting .dot{background:var(--warn)}.failed .dot{background:var(--bad)}.skipped .dot{background:#94a3b8}
.step b{font-size:13px}.step small{display:block;color:var(--sub);font-size:11.5px;white-space:pre-wrap;max-height:90px;overflow:auto}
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
 <div class="card"><div class="ct">Project</div>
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

 <div class="card"><div class="ct">1 · Structure <span class="lock" id="lk_poscar"></span></div>
  <div class="grid" style="grid-template-columns:2fr 1fr">
   <div><label>POSCAR (choose a file or paste)</label><button class="btn" type="button" onclick="choosePos()">Choose a POSCAR file…</button>
    <input type="file" id="s_file" onchange="readPos()" style="display:none"><div id="s_posnote"></div>
    <textarea id="s_poscar" rows="9" placeholder="POSCAR" oninput="poscarChanged()" data-f="poscar"></textarea></div>
   <div><div id="s_info" class="muted">The structure is read as you paste it.</div>
    <label style="margin-top:10px"><input type="checkbox" id="s_relaxed" data-f="relaxed">Already relaxed with these same settings (skip the relaxation)</label></div>
  </div></div>

 <div class="card"><div class="ct">2 · VASP: relaxation, SCF, DFPT</div>
  <div class="grid">
   <div><label>Functional <span class="lock" id="lk_functional"></span></label><select id="s_functional" data-f="functional"><option>R2SCAN</option><option>PBEsol</option><option>PBE</option><option>LDA</option><option>HSE06</option></select><div class="note" id="s_fnote"></div></div>
   <div><label>Accuracy</label><select id="s_accuracy" data-f="accuracy"><option value="Accurate">Accurate (ENCUT 600 eV, EDIFF 1E-7)</option><option value="Normal">Normal (450 eV, 1E-6)</option></select></div>
   <div><label>k-mesh of relaxation and SCF</label><select id="s_kmesh" data-f="kmesh" onchange="kmeshUi()"><option value="coarse">coarse (1000 k-points per atom)</option><option value="fine">fine (6000; metals)</option><option value="custom">n1 n2 n3 ...</option></select>
    <input id="s_kmesh_c" placeholder="8 8 8" style="display:none;margin-top:4px" data-f="kmesh"><div class="muted" id="s_khint"></div></div>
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

 <div class="card"><div class="ct">3 · What to compute</div>
  <div class="opts">
   <div class="opt" id="o-focex" onclick="setJob('focex')"><b>FOCEX</b><p>Force constants, phonon bands and DOS, Grüneisen parameters, elastic constants, thermodynamics.</p></div>
   <div class="opt" id="o-focex_tc" onclick="setJob('focex_tc')"><b>FOCEX + THERMACOND</b><p>All of FOCEX, then the phonon linewidths and the lattice thermal conductivity (needs the cubic force constants).</p></div>
   <div class="opt" id="o-dft" onclick="setJob('dft')"><b>DFT only</b><p>Relaxation, SCF, DFPT and the electronic-structure steps chosen in section 2; no phonons (a VASP-Flow-type run).</p></div>
  </div></div>

 <div class="card" id="c-fx"><div class="ct">4 · FOCEX: supercell, snapshots, force constants</div>
  <div class="grid">
   <div><label>Supercell <span class="lock" id="lk_supercell"></span></label><select id="s_supercell" data-f="supercell" onchange="scUi()"></select>
    <input id="s_supercell_c" placeholder="9 integers: rows in primitive units" style="display:none;margin-top:4px" data-f="supercell"></div>
   <div><label>Snapshots <span class="lock" id="lk_snapshots"></span></label><input id="s_snapshots" data-f="snapshots" oninput="this.dataset.user=1;eqHint()"><div class="muted" id="s_snhint"></div></div>
   <div><label>Force constants</label><select id="s_ranks" data-f="ranks" onchange="eqHint()"><option value="1 1 0 0 0 0 0 0">harmonic</option><option value="1 1 1 0 0 0 0 0">harmonic + cubic</option><option value="1 1 1 1 0 0 0 0">harmonic + cubic + quartic</option></select></div>
   <div><label>Neighbour shells for ranks 2..8</label><input id="s_range" data-f="range"></div>
  </div>
  <div style="margin-top:8px"><label>Displacements of the snapshots <span class="lock" id="lk_disp_mode"></span></label>
   <div class="radios"><label><input type="radio" name="disp_mode" value="target" data-f="disp_mode">rms displacement <input id="s_disp_target" data-f="disp_target" style="width:80px"> Å <small>(the temperature is tuned to it; default 0.02 Å)</small></label>
   <label><input type="radio" name="disp_mode" value="temperature" data-f="disp_mode">temperature <input id="s_temperature" data-f="temperature" style="width:80px"> K <small>(effective phonons at that temperature)</small></label></div></div>
  <details><summary>more: FC2 range</summary><div class="grid" style="margin-top:6px"><div><label>FC2 range (0: from the supercell)</label><input id="s_fc2range" data-f="fc2range"></div></div></details>
  <details id="d_sc"><summary>VASP of the supercell runs: INCAR tags and KPOINTS (optional)</summary>
   <div class="grid" style="grid-template-columns:1fr 1fr;margin-top:6px">
    <div><label>INCAR tags of the supercell runs <span class="lock" id="lk_incar_snaps"></span></label><textarea id="s_incar_snaps" rows="5" data-f="incar_snaps" placeholder="none: the generated static INCAR as it is&#10;e.g. NELM = 150"></textarea>
     <div class="muted">TAG = value lines added to (or replacing) the generated INCAR of the supercell runs.</div></div>
    <div><label>KPOINTS of the supercell runs <span class="lock" id="lk_kpoints_snaps"></span></label><textarea id="s_kpoints_snaps" rows="5" data-f="kpoints_snaps" placeholder="appears when the POSCAR is read" oninput="kpHint()"></textarea>
     <div class="muted" id="s_kphint"></div></div>
   </div></details>
  <div style="margin-top:10px"><div class="ct" style="margin-bottom:2px">The five FOCEX input files <small>as FOCEX will read them; edit what you need</small></div>
   <div id="f_none" class="muted">They appear once the project exists: <button class="btn" onclick="save(false)">Create the project and show them</button></div>
   <div id="f_box" style="display:none"><div id="f_notes"></div><div class="tabs" id="f_tabs"></div>
    <textarea id="f_text" rows="20" spellcheck="false"></textarea>
    <div><span class="pill" id="f_src"></span> <button class="btn" onclick="resetFile()">Back to the generated file</button>
    <span class="muted">structure.params takes the relaxed cell after the relaxation and dielectric.params the DFPT result; your other lines stay.</span></div></div>
  </div></div>

 <div class="card" id="c-tc"><div class="ct">5 · THERMACOND</div>
  <div class="radios"><label><input type="radio" name="tc_job" value="3" onchange="tcSolverUi()">thermal conductivity: RTA and full (iterative) solution <small>(default)</small></label>
   <label><input type="radio" name="tc_job" value="2" onchange="tcSolverUi()">thermal conductivity: RTA and full (direct) solution</label>
   <label><input type="radio" name="tc_job" value="1" onchange="tcSolverUi()">phonon linewidths on the band path only</label></div>
  <div class="grid" style="margin-top:8px">
   <div><label>q mesh n1 n2 n3</label><input id="s_tc_mesh" placeholder="appears when the POSCAR is read"><div class="muted" id="s_tc_meshhint"></div></div>
   <div><label>Temperatures: Tmin Tmax number (K)</label><input id="s_tc_T" placeholder="100 900 9"></div>
   <div id="tc_solver_box"><label>Solver of the full solution</label><select id="s_tc_solver"></select></div>
  </div>
  <details><summary>latdyn.params of the THERMACOND run</summary><textarea id="tc_text" rows="14" readonly></textarea><span class="pill" id="tc_src"></span></details>
 </div>

 <div class="card"><details><summary>Advanced: your own instruction lines</summary>
  <p class="muted" style="margin:6px 0">Any keyword of the FOCEX agent or VASP-Flow (MAGMOM, GGA_U, ENCUT, LASSO_RATIO, ...), one per line.</p>
  <textarea id="s_extra" rows="4" data-f="extra"></textarea></details></div>

 <div class="foot"><span class="info" id="c_run"></span><span class="err" id="c_err"></span>
  <button class="btn" onclick="save(false)">Save</button><button class="btn p big" onclick="save(true)">Save and start ▶</button></div>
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
 <div class="card"><div class="ct">Results</div><div id="g_res" class="muted">None yet.</div><iframe id="g_pdf" style="display:none"></iframe><div id="g_hist"></div></div>
 <div class="card"><details id="g_files"><summary>The FOCEX input files (as FOCEX reads them now; edit and save here or on the Calculation page)</summary><div id="gf_notes"></div><div class="tabs" id="gf_tabs"></div><textarea id="gf_text" rows="18"></textarea>
  <div style="margin-top:6px"><button class="btn" id="gf_save" onclick="gsave(false)">Save</button><button class="btn p" id="gf_run" onclick="gsave(true)">Save and run FOCEX again</button>
   <span class="muted" id="gf_msg"></span></div></details>
  <details><summary>More</summary>
   <p style="margin-top:6px"><button class="btn" onclick="act('rerun_focex')">Run FOCEX again (and THERMACOND)</button><button class="btn" onclick="act('rerun_thermacond')">Run THERMACOND again</button>
   <span class="muted">after changing the FOCEX files or THERMACOND options on the Calculation page</span></p>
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
 if(p==='prog'){refresh();loadGF();} if(p==='calc')runInfo(); window.scrollTo(0,0);}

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
 $('c_notes').innerHTML='';showFiles();applyLocks();scOptions();$('hdrproj').textContent='';$('s_name').disabled=false;
 $('s_folder').disabled=false;delete $('s_folder').dataset.user;folderUi();$('b_newfrom').style.display='none';}
function folderUi(){if(P||$('s_folder').dataset.user)return;const n=$('s_name').value.trim().replace(/[^A-Za-z0-9_.-]+/g,'_').replace(/^[._]+|[._]+$/g,'');
 $('s_folder').value=n?WORKDIR+'/'+n:'';}
async function openProject(path){const j=await api('/api/project?project='+q(path));if(!j.ok){$('c_err').textContent=j.error;return;}
 P=j.project;$('hdrproj').textContent='project: '+j.name;$('plist').value=P;INFO=j.info;LOCKS=j.locks;setSettings(j.settings);$('s_poscar').value=j.poscar;
 $('s_snapshots').dataset.user=1;showInfo();scOptions(j.settings.supercell);PAR=j.params;showFiles(j.notes);fillDefaults();
 $('tc_text').value=j.tc?j.tc.text:'';$('tc_src').textContent=j.tc?j.tc.source:'';
 $('s_name').disabled=true;$('s_folder').value=P;$('s_folder').disabled=true;$('b_newfrom').style.display='';applyLocks();eqHint();}
function setSettings(s){$('s_name').value=s.name||'';$('s_relaxed').checked=!!s.relaxed;$('s_functional').value=s.functional;$('s_accuracy').value=s.accuracy;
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
 return {name:$('s_name').value,relaxed:$('s_relaxed').checked,functional:$('s_functional').value,accuracy:$('s_accuracy').value,kmesh:km,born:radioVal('born'),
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
 if(j==='focex_tc'&&$('s_ranks').value==='1 1 0 0 0 0 0 0')$('s_ranks').value='1 1 1 0 0 0 0 0';eqHint();}
function kmeshUi(){$('s_kmesh_c').style.display=$('s_kmesh').value==='custom'?'':'none';khint();}
function khint(){const d=$('s_kmesh').value,v=INFO&&INFO.supercells&&INFO.supercells[$('s_supercell').value];let t='';
 if(LOCKS.kmesh&&P)t='as used by the relaxation (01_relax/KPOINTS)';
 else if(v&&v.kmesh&&v.kmesh[d]){const k=v.kmesh[d];t=k.N===k.N0?`${k.N0} for this cell`:k.N?`${k.N0} for this cell; ${k.N} used: it fits the supercell`:`${k.N0} for this cell; no Γ mesh of it unfolds onto a supercell mesh (fcc/bcc): see the KPOINTS of the supercell runs in section 4`;}
 $('s_khint').textContent=t;fillDefaults();}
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
function fillDefaults(){const d=$('s_kmesh').value,v=INFO&&INFO.supercells&&INFO.supercells[$('s_supercell').value];
 const m=d!=='custom'&&v&&v.sc_kpoints&&v.sc_kpoints[d];
 autoFill('s_kpoints_snaps',m?`Gamma mesh of the supercells (same k-spacing as the relaxation and SCF)\n0\nGamma\n${m}\n0 0 0\n`:'');
 if(P){autoFill('s_tc_mesh',latdynLine(1));autoFill('s_tc_T',latdynLine(6));}
 else{autoFill('s_tc_mesh',INFO&&INFO.tc_mesh||'',true);}
 $('s_tc_meshhint').textContent=P?($('s_tc_mesh').value===$('s_tc_mesh').dataset.auto?'that of FOCEX (latdyn.params line 1)':''):
  (INFO?'about 1000 k-points per atom; denser meshes cost much more (the three-phonon sums grow as the square)':'');kpHint();}
function kpHint(){const d=$('s_kmesh').value,v=INFO&&INFO.supercells&&INFO.supercells[$('s_supercell').value],e=$('s_kpoints_snaps');let t='';
 if(e.value&&e.value===e.dataset.auto)t=v&&v.kmesh&&v.kmesh[d]&&!v.kmesh[d].N?
  'fcc/bcc: no supercell mesh unfolds exactly onto the Γ mesh of the primitive cell; this one has the same k-spacing (the GUI writes it before the supercell runs)':
  'the mesh the supercell runs get from the relaxation and SCF mesh; edit it to use your own';
 else if(e.value)t='your own KPOINTS: the whole file';
 else if(d==='custom')t='empty: the supercell mesh is made from your k-mesh (n1 n2 n3) of section 2';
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
function scOptions(cur){const sel=$('s_supercell'),o=[];const S=INFO?INFO.supercells:{};
 for(const k of ['SMALL','LARGE']){const v=S[k];o.push(`<option value="${k}">${k==='SMALL'?'small':'large'}`+(v&&v.natoms?`: ${v.m} conventional, ${v.natoms} atoms, faces ${v.face} Å apart${v.reached?'':' (target '+v.target+' Å not reached)'}`:
  (k==='SMALL'?' (faces ≥ 10 Å, ≤ 100 atoms)':' (faces ≥ 14 Å, ≤ 300 atoms)'))+'</option>');}
 o.push('<option value="custom">my own (9 integers)</option>');sel.innerHTML=o.join('');
 cur=cur||'SMALL';if(cur==='SMALL'||cur==='LARGE')sel.value=cur;else{sel.value='custom';$('s_supercell_c').value=cur;}scUi();}
function scUi(){$('s_supercell_c').style.display=$('s_supercell').value==='custom'?'':'none';const v=INFO&&INFO.supercells[$('s_supercell').value];
 if(v&&v.snapshots&&!$('s_snapshots').dataset.user&&!LOCKS.snapshots)$('s_snapshots').value=suggest(v.natoms);eqHint();khint();}
function suggest(n){const r=$('s_ranks').value.split(' ').map(Number);const t=r[3]?30000:r[2]?15000:3000;return Math.max(r[2]?10:5,Math.min(100,Math.ceil(t/(3*n))));}
function eqHint(){const v=INFO&&INFO.supercells[$('s_supercell').value];const n=v&&v.natoms,m=parseInt($('s_snapshots').value)||0;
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
 const j=await post('/api/save',b);if(!j.ok){$('c_err').textContent=j.error;runInfo();return;}
 await projects(j.project);await openProject(j.project);$('c_notes').innerHTML=j.notes.map(n=>`<p class="note">${esc(n)}</p>`).join('');runInfo();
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
 $('g_steps').innerHTML=j.steps.map((s,i)=>`<div class="step ${s.status}"><div class="dot">${['done','provided'].includes(s.status)?'✓':s.status==='failed'?'!':s.status==='skipped'?'–':i+1}</div><div><b>${esc(s.title)}</b> <span class="muted">${s.status==='todo'?'':s.status}</span><small>${esc(s.message||s.what)}</small></div></div>`).join('');
 showLog();$('g_diag').textContent=j.diagnose;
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
// the files are read again each time this page is shown or the panel opened (edits on the Calculation page show up
// here); the FOCEX files can be edited and saved here too, through the same /api/save as the Calculation page
async function loadGF(){if(!$('g_files').open||!P)return;const j=await api('/api/project?project='+q(P));if(!j.ok||!j.params)return;GF=j.params;
 GF.thermacond={text:j.tc?j.tc.text:'',source:j.tc?j.tc.source:''};$('gf_notes').innerHTML=j.notes.map(n=>`<p class="note">${esc(n)}</p>`).join('');
 $('gf_tabs').innerHTML=Object.keys(GF).map(k=>`<div class="tab" id="gt-${k}" onclick="gpick('${k}')">${k==='thermacond'?'latdyn.params (THERMACOND)':k.replace('_params','.params')}</div>`).join('');
 if(!GF[GCUR])GCUR='structure_params';gpick(GCUR);}
$('g_files').addEventListener('toggle',loadGF);
function gpick(k){GCUR=k;document.querySelectorAll('#gf_tabs .tab').forEach(e=>e.classList.remove('on'));$('gt-'+k).classList.add('on');$('gf_text').value=GF[k].text;
 const tc=k==='thermacond';$('gf_text').readOnly=tc;$('gf_save').disabled=tc;$('gf_run').disabled=tc;
 $('gf_msg').textContent=tc?'set by the THERMACOND options on the Calculation page':(GF[k].source||'');}
async function gsave(run){if(!P||!GF||GCUR==='thermacond')return;const t=$('gf_text').value;
 if(t===GF[GCUR].text&&!run){$('gf_msg').textContent='no change';return;}
 $('gf_msg').textContent='saving ...';
 const j=await post('/api/save',{project:P,settings:getSettings(),poscar:$('s_poscar').value,folder:'',start:false,params:t===GF[GCUR].text?{}:{[GCUR]:t}});
 if(!j.ok){$('gf_msg').textContent=j.error;return;}
 await openProject(P);await loadGF();$('gf_msg').textContent=(j.notes||[]).join('; ')||'saved';
 if(run)act('rerun_focex');}
async function cloneProj(){const j=await post('/api/clone',{project:P,name:$('k_name').value,supercell:$('k_supercell').value,snapshots:$('k_snapshots').value,temperature:$('k_temperature').value});
 $('k_msg').textContent=j.ok?' created '+j.project:' '+j.error;if(j.ok){await projects(j.project);await openProject(j.project);go('calc');}}
document.addEventListener('change',e=>{if(e.target.id==='s_functional')fnote();});

(async()=>{const j=await api('/api/system');if(!j.ok){document.body.innerHTML='<p class="err" style="padding:20px">'+esc(j.error)+'</p>';return;}
 fillSystem(j);const pl=await api('/api/projects');await projects(pl.last);if(pl.last)await openProject(pl.last);else newProject();go(j.saved?'calc':'sys');})();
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

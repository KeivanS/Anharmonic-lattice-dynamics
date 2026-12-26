#!/usr/bin/env python3
"""aladyn-gui -- browser interface for the ALADYN suite: from a POSCAR to force constants (FOCEX), phonons
and the thermal conductivity (THERMACOND). Version 0.7, 2026-12-25.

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
VERSION = '0.7'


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

# the page: templates/index.html, static/aladyn-gui.css and static/aladyn-gui.js, next to this file (GUI_DIR is its real
# folder: the launcher in DESTDIR starts this file by its full path)
app = Flask(__name__, template_folder=os.path.join(GUI_DIR, 'templates'), static_folder=os.path.join(GUI_DIR, 'static'))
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
    """The System page before its first Save. Each value: the environment, which the agent (fa.configured_env, at
    import) has completed from the files ./configure wrote (~/.aladyn.env, ~/.focex-agent.env: POTCARs, VASP, MPI
    launcher, VASP-Flow, SLURM profile, ALADYN_BIN = where make installed the programs); then VASP-Flow's site.env;
    then PATH. FOCEX and THERMACOND: the newest build in ALADYN_BIN unless FOCEX_X / THERMACOND_X is set."""
    se = site_env()
    env = lambda k, d='': os.environ.get(k) or se.get(k) or d
    h = dict(bd.HPC_DEFAULTS)
    h.update(bd.profile_hpc())
    return {
        'mode': 'slurm' if shutil.which('sbatch') else 'workstation',
        'potcar_dir': env('VASP_POTCAR_DIR'),
        'vasp_exec': env('VASP_STD') or shutil.which('vasp_std') or 'vasp_std',
        'vasp_version': '',                     # '' = read from the VASP binary
        'mpi_launch': env('MPI_LAUNCH', 'mpirun -np'),
        'ranks': default_ranks(),
        'focex_x': env('FOCEX_X') or fa.newest_focex(),
        'sc_snaps_x': fa.default_sc_snaps(),
        'read_outcar_x': fa.default_read_outcar(),
        'tcond_x': env('THERMACOND_X') or fa.newest_tcond(),
        'lobster_x': env('LOBSTER_X') or shutil.which('lobster') or '',
        # structure viewer (optional): Jmol first (it also plays snapshots.xyz as a movie), else VESTA
        'viewer_x': env('JMOL_X') or env('VESTA_X') or shutil.which('jmol') or shutil.which('VESTA') or '',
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
              'tcond_x', 'lobster_x', 'viewer_x', 'submit', 'mode'):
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
            prim = ''
            if len(p['F']) < n_in:               # not primitive: the cell every step will use, as POSCAR.init
                g = os.path.join(t, 'POSCAR.init')
                fa.write_poscar(g, 'primitive cell (Niggli-reduced, FOCEX frame)', c['V'], p['species'], p['counts'],
                                c['F'])
                prim = open(g).read()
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
            'primitive_poscar': prim,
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


# What the numbers of a fit mean, in plain words (Progress page, "Results"). The limits are those of the programs:
W2_IMAGINARY = -10.0      # (1/cm)^2: below it the agent's LASSO comparison calls a fit "NOT positive" (focex-agent t_focex)
FIT_ERROR_REVIEW = 5.0    # %: above it FOCEX's fit diagnostics say "model incomplete or noisy forces" (fit_diagnostics.f90 eps_model)
ROWS_PER_UNKNOWN = 1 / 0.3   # FOCEX warns when unknowns/equations > 0.3 (default.params line 8, pm_max)
WMAX_REVIEW = 2500.0      # 1/cm: the agent's warning for the highest frequency (focex-agent fit_summary)


def interpret_fit(fx):
    """[{level: 'ok' | 'review', text, detail}] for the numbers of a FOCEX fit (err %, eq, unk, w2min, wmax as the
    agent keeps them in state.json): imaginary modes, fit error, amount of data. A missing number gives no line."""
    out = []
    add = lambda level, text, detail='': out.append({'level': level, 'text': text, 'detail': detail})
    w2, e, eq, unk, wmax = (fx.get(k) for k in ('w2min', 'err', 'eq', 'unk', 'wmax'))
    if w2 is not None:
        if w2 >= W2_IMAGINARY:
            add('ok', 'No imaginary modes detected', f'lowest ω² on the band path: {w2:.1f} (1/cm)²')
        else:
            add('review', 'Review: imaginary mode found',
                f'lowest ω² on the band path: {w2:.1f} (1/cm)², a frequency of about {math.sqrt(-w2):.0f}i 1/cm. '
                'Look at the band plot. Possible causes: an unstable structure, a relaxation that is not converged, too '
                'few snapshots, or a range of the force constants that does not suit the supercell.')
    if e is not None:
        if e <= FIT_ERROR_REVIEW:
            add('ok', f'The model reproduces the VASP forces: fit error {e:.2f} %')
        else:
            add('review', f'Review: fit error {e:.1f} %',
                f'above {FIT_ERROR_REVIEW:g} % FOCEX calls the model incomplete (range or order of the force constants) '
                'or the forces noisy.')
    if eq and unk:
        r = eq / unk
        if r >= ROWS_PER_UNKNOWN:
            add('ok', f'Enough data for the fit: {r:.1f} force equations per unknown')
        else:
            add('review', 'More snapshots may be needed',
                f'{eq} force equations for {unk} unknowns ({r:.1f} per unknown; FOCEX warns below about '
                f'{ROWS_PER_UNKNOWN:.1f}). Raise the number of snapshots: only the new ones are run.')
    if wmax is not None and wmax > WMAX_REVIEW:
        add('review', f'Review: highest frequency {wmax:.0f} 1/cm', f'the agent flags a highest frequency above {WMAX_REVIEW:g} 1/cm: look at the band plot and check that it is physical.')
    return out


# a failed step: what kind it is, and the step of the Calculation page that holds its settings
VASP_TASKS = ('relax', 'scf', 'dfpt', 'electronic', 'vasp_snaps')
TASK_WSTEP = {'relax': 2, 'poscar0': 1, 'scf': 2, 'dfpt': 2, 'electronic': 2, 'snaps': 4, 'supercells': 4,
              'vasp_snaps': 4, 'collect': 4, 'focex': 4, 'plots': 4, 'thermacond': 5}


def recovery(task, message):
    """For the Progress page when a step failed: {task, title, what (first lines of its message), next (what to do,
    plain words), retry (label of the Retry button), wstep (step of the Calculation page with its settings)}."""
    title = dict((a, b) for a, b, _ in TASK_INFO).get(task, task)
    lines = [l for l in re.sub(r'^\(\s*[\d.]+ min\):?\s*', '', message or '').splitlines() if l.strip()]   # without the run time
    if task == 'vasp_snaps':
        nxt = ('Open the diagnostics: they read the VASP output of the runs that failed and name the cause. If it was a '
               'time limit or an interruption, Retry is enough: it runs only the snapshots that did not finish; the '
               'finished ones are kept.')
        retry = 'Retry the snapshots that did not finish ▶'
    elif task in VASP_TASKS:
        nxt = ('Open the diagnostics: they read the VASP output of this step and name the cause. If it was a time limit '
               'or an interruption, Retry is enough; otherwise change the setting the diagnostics name, then Retry.')
        retry = 'Retry this step ▶'
    elif task == 'focex':
        nxt = ('Read the message: FOCEX says why it stopped. The diagnostics explain the known messages. The settings of '
               'the fit are the FOCEX input files (Files, beside the step): change what the message names, then run '
               'again from this step.')
        retry = 'Retry this step ▶'
    else:
        nxt = ('Read the message. Open the diagnostics for an explanation, correct the setting it names, then Retry.')
        retry = 'Retry this step ▶'
    return {'task': task, 'title': title, 'what': '\n'.join(lines[:4]) or 'no message in report.log', 'next': nxt,
            'retry': retry, 'wstep': TASK_WSTEP.get(task, 1), 'more': '\n'.join(lines[4:])[:4000]}


def status(proj):
    st = load_state(proj)
    cfg = gui_cfg(proj)
    job = JOBS.get(proj, {})
    done, w, failed = st.get('done', {}), st.get('waiting') or {}, st.get('failed')
    tc_job = fa.parse_instructions(instr_path(proj))[1]['tc_job']
    msgs = last_messages(proj)
    steps = []
    rec = None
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
        phase, text = 'failed', f'{dict((a, b) for a, b, _ in TASK_INFO).get(failed, failed)} did not finish.'
        rec = recovery(failed, m)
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
            'verdict': interpret_fit(fx) if fx else [], 'recovery': rec,
            'fits': fits_info(proj, st), 'can_fit': bool(main_fit), 'tc_on': tc_job != 0,
            'sg': st.get('sg'), 'gap': st.get('gap'), 'born': bool(st.get('Z')),
            'snaps': os.path.isfile(os.path.join(proj, '03_snaps', 'snapshots.xyz')),
            'snap_files': sorted(os.path.basename(f) for f in glob.glob(os.path.join(proj, '03_snaps', 'poscar_[0-9]*'))),
            'potcar': os.path.exists(os.path.join(proj, 'POTCAR')), 'instr': read_instr(proj),
            'diagnose': f'{sys.executable} {os.path.join(REPO, "FOCEX", "AGENT", "diagnose.py")} {proj}'}


# ── API ───────────────────────────────────────────────────────────────────────
def ok(**k):
    return jsonify(ok=True, **k)


def err(msg, code=400):
    return jsonify(ok=False, error=str(msg)), code


@app.route('/')
def index():
    """The page: templates/index.html with the projects' folder, the version, and a stamp on the links to the
    style sheet and the script (version + their modification times), so that the browser never shows an old copy."""
    page = open(os.path.join(GUI_DIR, 'templates', 'index.html'), encoding='utf-8').read()
    stamp = VERSION + '-' + '-'.join(str(int(os.path.getmtime(os.path.join(GUI_DIR, 'static', f))))
                                     for f in ('aladyn-gui.css', 'aladyn-gui.js'))
    esc = lambda t: t.replace('&', '&amp;').replace('"', '&quot;').replace('<', '&lt;')
    r = Response(page.replace('__WORKDIR__', esc(WORKDIR)).replace('__VERSION__', VERSION).replace('__STAMP__', stamp),
                 mimetype='text/html')
    r.headers['Cache-Control'] = 'no-cache'
    return r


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
    """start | retry | stop | cancel | run_from (task) | rerun_focex | rerun_thermacond | check_jobs | diagnose"""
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
        if a == 'diagnose':          # the agent's diagnose.py: reads the outputs, writes diagnosis/report.txt and fix_it.sh
            r = subprocess.run([sys.executable, os.path.join(REPO, 'FOCEX', 'AGENT', 'diagnose.py'), proj],
                               capture_output=True, text=True, timeout=600, env=agent_env())
            if r.returncode != 0 and not r.stdout.strip():
                return err('diagnose.py: ' + (r.stderr.strip()[-600:] or f'exit code {r.returncode}'))
            return ok(message='diagnosis written in ' + os.path.join(proj, 'diagnosis'), report=r.stdout[-20000:])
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


# ── structure viewer (Jmol, VESTA) ───────────────────────────────────────────
def view_dir():
    """Folder of the files handed to the viewer (copies and conversions): view/ beside the system file."""
    d = os.path.join(os.path.dirname(system_file()), 'view')
    os.makedirs(d, exist_ok=True)
    return d


def to_xyz(poscar_file):
    """poscar2xyz.x (FOCEX/utility, in the folder of the ALADYN programs) on poscar_file -> the path of the xyz file
    written beside it; raises ValueError with the program's message."""
    x = os.path.join(fa.aladyn_bin(), 'poscar2xyz.x')
    if not os.path.isfile(x):
        raise ValueError(f'{x} not found (make focex builds it)')
    out = os.path.splitext(poscar_file)[0] + '.xyz'
    r = subprocess.run([x, poscar_file, out], capture_output=True, text=True, timeout=60, stdin=subprocess.DEVNULL)
    if r.returncode != 0 or not os.path.isfile(out):
        raise ValueError('poscar2xyz.x could not convert the POSCAR (' +
                         (r.stdout.strip().split('\n')[-1].strip() if r.stdout.strip() else 'no message') +
                         f'). If {x} was built before 2026-12-25, rebuild it: make focex')
    return out


def launch_viewer(viewer, path):
    """Starts the viewer on path, detached from the GUI. An .app bundle is started with macOS's open -a; Jmol.jar
    with java -jar; a Jmol start script gets JMOL_HOME = its own folder when Jmol.jar is there (the script looks for
    the jar only in the current folder and in JMOL_HOME). Waits 2 s: a viewer that ended by then with an error or
    with output and no window (the Jmol script prints 'Jmol.jar not found' and exits 0) raises ValueError with what
    it printed."""
    v = os.path.expanduser(viewer)
    env = dict(os.environ)
    if v.endswith('.app'):
        cmd = ['open', '-a', v, path]
    elif v.lower().endswith('.jar'):
        cmd = ['java', '-jar', v, path]
    else:
        v = shutil.which(v) or v
        if not os.path.isfile(v):
            raise ValueError(f'the structure viewer {viewer} was not found (System page)')
        home = os.path.dirname(os.path.realpath(v))
        if os.path.isfile(os.path.join(home, 'Jmol.jar')):
            env['JMOL_HOME'] = home
        cmd = [v, path]
    log = os.path.join(view_dir(), 'viewer.log')
    with open(log, 'w') as fh:
        p = subprocess.Popen(cmd, cwd=os.path.dirname(path), env=env, stdout=fh, stderr=subprocess.STDOUT,
                             stdin=subprocess.DEVNULL, start_new_session=True)
    time.sleep(2)
    if p.poll() is not None and not v.endswith('.app'):
        out = open(log, errors='replace').read().strip()
        if p.returncode != 0 or out:
            raise ValueError(f'the viewer ended at once (exit {p.returncode}): ' + (out[-300:] or 'no message'))


@app.route('/api/view', methods=['POST'])
def api_view():
    """Open a structure in the viewer of the System page (on the computer where this GUI runs).
    {poscar: text, name}: the POSCAR of the Calculation page; {project, file}: a file of the project's 03_snaps,
    poscar_NNN (a displaced supercell; 000 = undistorted) or snapshots.xyz (all of them, a movie in Jmol).
    The POSCAR is copied to the view folder as NAME.vasp, converted there to NAME.xyz by poscar2xyz.x, and the
    viewer is started on the xyz file (user, 2026-12-25; a Jmol said "unrecognized file format" for NAME.vasp)."""
    d = request.json or {}
    try:
        viewer = (load_system().get('viewer_x') or '').strip()
        if not viewer:
            raise ValueError('no structure viewer is set. Install Jmol (https://jmol.sourceforge.net, needs Java) or '
                             'VESTA (https://jp-minerals.org/vesta/en/), then run ./configure again and restart '
                             'this GUI, or give its path on the System page')
        vd = view_dir()
        if d.get('project'):
            proj = proj_path(d['project'])
            name = os.path.basename(d.get('file') or '')
            if not (re.fullmatch(r'poscar_\d+', name) or name == 'snapshots.xyz'):
                raise ValueError('file: poscar_NNN or snapshots.xyz')
            src = os.path.join(proj, '03_snaps', name)
            if not os.path.isfile(src):
                raise ValueError(f'{src} does not exist (the snapshots are not made yet)')
            if name == 'snapshots.xyz':
                launch_viewer(viewer, src)
                return ok(opened=src)
            f = os.path.join(vd, f'{os.path.basename(proj)}_{name}.vasp')
            shutil.copyfile(src, f)
        else:
            text = d.get('poscar') or ''
            if not text.strip():
                raise ValueError('no POSCAR to show')
            name = re.sub(r'[^A-Za-z0-9_.-]', '_', (d.get('name') or '').strip()) or 'structure'
            f = os.path.join(vd, name + '.vasp')
            with open(f, 'w') as fh:
                fh.write(text if text.endswith('\n') else text + '\n')
        f = to_xyz(f)                       # NAME.xyz beside the POSCAR copy NAME.vasp, both kept in view/
        launch_viewer(viewer, f)
        return ok(opened=f)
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


# ── start ─────────────────────────────────────────────────────────────────────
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

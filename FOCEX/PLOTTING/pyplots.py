#!/usr/bin/env python3
"""pyplots.py [DIR] [--name NAME] [--only bands,bandgrun,bvel,all,qha,fcs,chi,pdos] [--mesh 20 12 20] [--sigma 4] [--fmax F]
matplotlib alternative to the gnuplot templates of this folder (2026-12-03, Claude, user request: gnuplot on Rivanna
has no pdfcairo). Same FOCEX data files and conventions as the templates; writes PDF + PNG into DIR:
  freq_bands-NAME   (bandgen.plt, 1/cm): sorted branches from bs_freq.dat, path ticks from KTICS.BS, THz on the right
  bvel-NAME         (bvel.plt): dispersion coloured by |group velocity| (bs_freq.dat column 11)
  all-NAME          (all.plt): frequency vs Gruneisen (ibz_grun.dat) | DOS with TA1/TA2/LA (fbz_dos.dat) |
                    dispersion coloured by Gruneisen (bs_grun.dat) or by group velocity
  pdos-NAME         (new, no gnuplot template): dispersion coloured by the dominant atom species, and total DOS split into
                    cumulative (stacked) species contributions. Built from fc2.dat + lat_fc.dat + kpbs.params (D(q) without Born/NAC
                    terms: exact for born_flag 0 fits) on the same path as bs_freq.dat, and checked against it.
  bandgrun-NAME     (bandgrun.plt): dispersion above the mode Gruneisen parameters along the path (bs_grun.dat; needs FC3)
  qha-NAME          (qha.plt, thermo.plt; PDF only, one page each): expansion / Gruneisen / bulk modulus, volume and strain,
                    E F C_V C_P S versus T, F(strain) and P(strain) per temperature, free-energy map with the equilibrium strain
  fcs-NAME          (fcs.plt without its 3D views; PDF only): trace of FC2 versus pair distance, FC3/FC4 norms, FC4 isotropic part
  chi-NAME          (chi.plt; PDF only): Im and Re of the susceptibility, the IR-active modes of chi_modes.dat marked
(bandgrun, qha, fcs, chi: 2026-12-16, so that every gnuplot graph has its matplotlib counterpart.)
The agent copies this script into every FOCEX folder next to makeplots.sh (the gnuplot way): DIR is then the folder of the
script. The files have the names of the gnuplot ones (all-NAME.pdf, ...), so the last script run wins.
NAME as in allplots (folder above the 05_focex... folder, else the parent folder). Imaginary frequencies are plotted negative.
Frequencies use FOCEX's conversion constant (cnst in common/constants.f90) so they match bs_freq.dat; outputs of FOCEX
builds before 2026-12-03 used 521.1098918 (0.069 % lower)."""
import os, re, sys, argparse, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

CNST = 521.4709264           # sqrt(eV/A^2/amu) in 1/cm = FOCEX common/constants.f90 cnst (521.1098918 before 2026-12-03)
THZ = 0.0299792458           # 1/cm -> THz
trapz = getattr(np, 'trapezoid', None) or np.trapz   # numpy >= 2.0 / older
# colour map of the coloured dispersions = the palette of all.plt and bvel.plt (user, 2026-12-27): gnuplot's
# 'set palette defined' without a list (gradient read from 'show palette gradient', gnuplot 6) in 50 colours
# ('set palette maxcolors 50'). Before: Blues, which starts at white, and RdBu_r, which passes through it.
CMAP_GP = matplotlib.colors.LinearSegmentedColormap.from_list('gnuplot_defined', [
    (0.0, '#0d0d33'), (0.1, '#0000ff'), (0.3, '#0de666'), (0.5, '#e6e600'), (0.7, '#ffa500'), (0.8, '#ff0000'),
    (0.9, '#f03232'), (1.0, '#ffcccc')], N=50)
CMAP_VEL = CMAP_GRUN = CMAP_GP
COL = ['#257de0', '#f47230', '#00b894', '#f2a600']   # categorical slots 1-4 (validated palette): species / TA1 TA2 LA
INK, INK2, GRID = '#1f1f1f', '#6b6b6b', '#d0d0d0'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.titlelocation': 'left', 'axes.titlesize': 12})


def rows(path):
    out = []
    for l in open(path):
        if l.lstrip().startswith('#'): continue
        try: out.append([float(v) for v in l.split()])
        except ValueError: pass
    return [r for r in out if r]


def material_name(d):
    p = os.path.abspath(d).split(os.sep)      # the folder above 05_focex, 05_focex_<name of a new fit>, ...
    for i in range(len(p) - 1, 0, -1):
        if re.match(r'0[5-7]_(focex|thermacond)', p[i]): return p[i - 1]
    return os.path.basename(os.path.dirname(os.path.abspath(d)))


def ktics(d):
    """[(label, x)] from KTICS.BS ('set xtics ( "G  " 0.000, ... )')"""
    t = open(os.path.join(d, 'KTICS.BS')).read()
    return [(n.strip(), float(x)) for n, x in re.findall(r'"([^"]*)"\s*([-\d.eE+]+)', t)]


def path_axis(ax, d, xmax):
    tk = ktics(d)
    for _, x in tk: ax.axvline(x, color=GRID, lw=0.8, zorder=0)
    lab = [r'$\Gamma$' if n == 'G' else n for n, _ in tk]
    ax.set_xticks([x for _, x in tk]); ax.set_xticklabels(lab)
    for k in range(1, len(tk)):     # labels closer than 3 % of the path: alternate the second one below
        if tk[k][1] - tk[k - 1][1] < 0.03 * xmax: ax.get_xticklabels()[k].set_y(-0.045)
    ax.set_xlim(0, xmax); ax.axhline(0, color=GRID, lw=0.8, zorder=0)


def thz_axis(ax):
    a2 = ax.secondary_yaxis('right', functions=(lambda f: f * THZ, lambda t: t / THZ)); a2.set_ylabel('Frequency (THz)')


def bs(d):
    """bs_freq.dat -> x (nk), w (nk, nb), |v| (nk, nb)"""
    r = np.array([x[:11] for x in rows(os.path.join(d, 'bs_freq.dat')) if len(x) >= 11])
    nk, nb = int(r[:, 0].max()), int(r[:, 1].max())
    x = np.zeros(nk); w = np.zeros((nk, nb)); v = np.zeros((nk, nb))
    for q in r:
        k, b = int(q[0]) - 1, int(q[1]) - 1; x[k] = q[2]; w[k, b] = q[6]; v[k, b] = q[10]
    return x, w, v


def colored_lines(ax, x, y, c, cmap, norm, lw=1.8):
    seg = np.stack([np.column_stack([x[:-1], y[:-1]]), np.column_stack([x[1:], y[1:]])], 1)
    lc = LineCollection(seg, cmap=cmap, norm=norm, linewidths=lw, capstyle='round'); lc.set_array(0.5 * (c[:-1] + c[1:]))
    ax.add_collection(lc); return lc


def save(fig, d, base, name):
    for ext in ('pdf', 'png'): fig.savefig(os.path.join(d, f'{base}-{name}.{ext}'), dpi=180, bbox_inches='tight')
    plt.close(fig); print(f'  {base}-{name}.pdf/.png')


def ylim(w, fmax):
    return (min(0.0, 1.05 * w.min()), fmax or np.ceil(1.05 * w.max() / 10) * 10)


def plot_bands(d, name, fmax):          # bandgen.plt (freq_bands)
    x, w, _ = bs(d); ws = np.sort(w, 1)
    fig, ax = plt.subplots(figsize=(8, 5))
    for b in range(ws.shape[1]): ax.plot(x, ws[:, b], color=COL[0], lw=1.4)
    path_axis(ax, d, x[-1]); ax.set_ylim(*ylim(ws, fmax)); ax.set_ylabel('Frequency (1/cm)'); thz_axis(ax)
    ax.set_title(f'Phonon dispersion of {name}'); save(fig, d, 'freq_bands', name)


def plot_bvel(d, name, fmax):           # bvel.plt
    x, w, v = bs(d); vmax = min(20.0, np.ceil(10 * v.max()) / 10)
    fig, ax = plt.subplots(figsize=(8.6, 5)); norm = plt.Normalize(0, vmax)
    for b in range(w.shape[1]): lc = colored_lines(ax, x, w[:, b], v[:, b], CMAP_VEL, norm)
    path_axis(ax, d, x[-1]); ax.set_ylim(*ylim(w, fmax)); ax.set_ylabel('Frequency (1/cm)')
    fig.colorbar(lc, ax=ax, pad=0.10, label='Group velocity (km/s)'); thz_axis(ax)
    ax.set_title(f'Phonon dispersion of {name}'); save(fig, d, 'bvel', name)


def current(d, f):
    """True if the Gruneisen file f of folder d exists and is not older than bs_freq.dat (as allplots: a run
    without FC3 does not write f, so an older f was left by an earlier run)"""
    p, ref = os.path.join(d, f), os.path.join(d, 'bs_freq.dat')
    if not os.path.isfile(p): return False
    return not os.path.isfile(ref) or int(os.path.getmtime(p)) >= int(os.path.getmtime(ref))


def plot_all(d, name, fmax):            # all.plt: Gruneisen | DOS (TA1, TA2, LA) | dispersion
    x, w, v = bs(d); lo, hi = ylim(w, fmax)
    fig, (ag, ad, ab) = plt.subplots(1, 3, figsize=(13, 5.4), sharey=True,
                                     gridspec_kw=dict(width_ratios=[1, 0.8, 2.6], wspace=0.06))
    gf = os.path.join(d, 'ibz_grun.dat')
    if current(d, 'ibz_grun.dat'):
        g = np.array(rows(gf)); nb = (g.shape[1] - 5) // 2
        ag.scatter(np.clip(g[:, 5 + nb:5 + 2 * nb], -10, 10).ravel(), g[:, 5:5 + nb].ravel(), s=2, color=COL[0], lw=0)
        ag.set_xlim(-10, 10); ag.axvline(0, color=GRID, lw=0.8)
    else: ag.text(0.5, 0.5, 'no Gruneisen parameters\n(FC3 not fitted)', transform=ag.transAxes, ha='center', color=INK2)
    ag.set_xlabel('Gruneisen'); ag.set_ylabel('Frequency (1/cm)')
    dos = np.array(rows(os.path.join(d, 'fbz_dos.dat')))
    ad.plot(dos[:, 3], dos[:, 0], color=INK, lw=1.4)
    acc = np.zeros(len(dos))       # cumulative fills as in all.plt (TA1, TA2, LA from the bottom)
    for c, lab, k in ((4, 'TA1', 0), (5, 'TA2', 1), (6, 'LA', 2)):
        ad.fill_betweenx(dos[:, 0], acc, acc + dos[:, c], color=COL[k], alpha=0.75, lw=0, label=lab); acc = acc + dos[:, c]
    ad.set_xlim(0, 1.05 * dos[:, 3].max()); ad.set_xticks([]); ad.set_xlabel('DOS')
    ad.legend(handles=[Line2D([], [], color=INK, lw=1.4, label='Total')] + ad.get_legend_handles_labels()[0],
              loc='lower right', fontsize=9, frameon=False)
    bg = os.path.join(d, 'bs_grun.dat')
    if current(d, 'bs_grun.dat'):
        r = np.array(rows(bg)); nb = (r.shape[1] - 5) // 2
        gg = np.clip(r[:, 5 + nb:5 + 2 * nb][np.isfinite(r[:, 5 + nb:5 + 2 * nb])], -10, 10)   # colour range of the
        glo, ghi = (np.floor(gg.min()), np.ceil(gg.max())) if gg.size else (-10, 10)             # data, as allplots
        if ghi <= glo: glo, ghi = max(-10, glo - 1), min(10, ghi + 1)
        norm = plt.Normalize(glo, ghi)
        for b in range(nb): lc = colored_lines(ab, r[:, 1], r[:, 5 + b], np.clip(r[:, 5 + nb + b], -10, 10), CMAP_GRUN, norm)
        lab = 'Gruneisen parameter'; xmax = r[-1, 1]
    else:
        norm = plt.Normalize(0, min(20.0, v.max()))
        for b in range(w.shape[1]): lc = colored_lines(ab, x, w[:, b], v[:, b], CMAP_VEL, norm)
        lab = 'Group velocity (km/s)'; xmax = x[-1]
    path_axis(ab, d, xmax); ab.set_ylim(lo, hi); thz_axis(ab); fig.colorbar(lc, ax=ab, pad=0.12, label=lab)
    fig.suptitle(f'Phonons of {name}', x=0.08, ha='left', fontsize=13); save(fig, d, 'all', name)


# ---------------------------------------------------------------- species-projected phonons (from fc2.dat)
def read_latfc(path):
    L = open(path).read().splitlines()
    A = np.array([[float(x) for x in L[k].split()[:3]] for k in (1, 2, 3)]); n = int(L[5].split()[0])
    tau, mass, nm = [], [], []
    for l in L[6:6 + n]:
        p = l.split(); nm.append(p[1]); tau.append([float(x) for x in p[3:6]]); mass.append(float(p[6]))
    return A, np.array(tau), np.array(mass), nm


def read_fc2(path, nprim):
    """(i, a, j, b, n(3), value) for i in the primitive cell; rows with k1 > nprim (transposed duplicates) skipped"""
    out = []
    for l in open(path):
        if l.lstrip().startswith('#'): continue
        p = l.split()
        if len(p) < 12 or int(p[2]) > nprim: continue
        out.append((int(p[2]) - 1, int(p[3]) - 1, int(p[8]) - 1, int(p[5]) - 1, [int(p[9]), int(p[10]), int(p[11])], float(p[6])))
    return out


class Dyn:
    def __init__(s, d):
        s.A, tau, m, s.nm = read_latfc(os.path.join(d, 'lat_fc.dat')); F = read_fc2(os.path.join(d, 'fc2.dat'), len(tau))
        s.nat = len(tau); s.B = 2 * np.pi * np.linalg.inv(s.A).T
        s.I = np.array([f[0] * 3 + f[1] for f in F]); s.J = np.array([f[2] * 3 + f[3] for f in F])
        s.R = np.array([f[4] for f in F]) @ s.A; mw = np.repeat(m, 3)
        s.V = np.array([f[5] for f in F]) / np.sqrt(mw[s.I] * mw[s.J])
        s.spec = list(dict.fromkeys(s.nm)); s.sidx = np.array([s.spec.index(n) for n in s.nm])

    def solve(s, qs):
        W, P = [], []
        for q in qs:
            D = np.zeros((3 * s.nat, 3 * s.nat), complex); np.add.at(D, (s.I, s.J), s.V * np.exp(1j * s.R @ q))
            e, v = np.linalg.eigh(0.5 * (D + D.conj().T)); W.append(np.sign(e) * np.sqrt(np.abs(e)) * CNST)
            a2 = (np.abs(v) ** 2).reshape(s.nat, 3, -1).sum(1)
            P.append(np.array([a2[s.sidx == k].sum(0) for k in range(len(s.spec))]).T)
        return np.array(W), np.array(P)


def kpath(d, B):
    K = open(os.path.join(d, 'kpbs.params')).read().splitlines()
    if K[0].split()[0] != '1': sys.exit('pdos: kpbs.params must be in primitive reduced coordinates (line 1 = 1)')
    nk, nd = int(K[1].split()[0]), int(K[2].split()[0])
    p = [np.array([float(x) for x in l.split()[1:4]]) @ B for l in K[3:4 + nd]]
    return np.array([p[i] + t * (p[i + 1] - p[i]) for i in range(nd) for t in np.linspace(0, 1, nk)])  # FOCEX layout


def plot_pdos(d, name, fmax, mesh, sigma):
    D = Dyn(d); x, wf, _ = bs(d); Wb, Pb = D.solve(kpath(d, D.B))
    if len(Wb) != len(x): sys.exit(f'pdos: {len(Wb)} path points vs {len(x)} in bs_freq.dat')
    dev = np.abs(np.sort(Wb, 1) - np.sort(wf, 1)).max()
    g = np.stack(np.meshgrid(*[np.arange(n) / n for n in mesh], indexing='ij'), -1).reshape(-1, 3)
    Wm, Pm = D.solve(g @ D.B); lo, hi = ylim(np.concatenate([Wb.ravel(), Wm.ravel()]), fmax)
    w = np.linspace(lo, hi, 1500); ns = len(D.spec)
    G = np.exp(-0.5 * ((w[:, None] - Wm.ravel()[None]) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi)) / len(g)
    pd = np.stack([G @ Pm[..., k].ravel() for k in range(ns)], 1); tot = pd.sum(1)
    info = (f'{d}: max |w - bs_freq.dat| {dev:.3f} 1/cm; min w path {Wb.min():.2f}, mesh {Wm.min():.2f} 1/cm; '
            f'mesh modes < -1 1/cm: {(Wm < -1).sum()} of {Wm.size}; mesh {mesh}, sigma {sigma}; DOS norm '
            f'{trapz(tot, w):.3f} (3N = {3 * D.nat}); species weights per primitive cell: '
            + ' '.join(f'{D.spec[k]} {trapz(pd[:, k], w):.2f}' for k in range(ns)))
    print('  ' + info)
    np.savetxt(os.path.join(d, f'pdos-{name}_bands.dat'), np.column_stack([np.repeat(x, 3 * D.nat), Wb.ravel(),
               Pb.reshape(-1, ns)]), header='x (KTICS.BS units) w(1/cm) weights ' + ' '.join(D.spec) + '\n' + info, fmt='%.5f')
    np.savetxt(os.path.join(d, f'pdos-{name}_dos.dat'), np.column_stack([w, tot, pd]),
               header='w(1/cm) total ' + ' '.join(D.spec) + ' (states/(1/cm) per primitive cell)\n' + info, fmt='%.6e')
    fig, (ab, ad) = plt.subplots(1, 2, figsize=(10.5, 5.6), sharey=True, gridspec_kw=dict(width_ratios=[3.2, 1], wspace=0.05))
    for b in range(3 * D.nat):
        seg = np.stack([np.column_stack([x[:-1], Wb[:-1, b]]), np.column_stack([x[1:], Wb[1:, b]])], 1)
        dom = np.argmax(0.5 * (Pb[:-1, b] + Pb[1:, b]), 1)
        ab.add_collection(LineCollection(seg, colors=[COL[k] for k in dom], linewidths=1.6, capstyle='round'))
    path_axis(ab, d, x[-1]); ab.set_ylim(lo, hi); ab.set_ylabel('Frequency (1/cm)'); ab.set_title(f'Phonons of {name}')
    ab.legend(handles=[Line2D([], [], color=COL[k], lw=2.5, label=f'{D.spec[k]}-dominated') for k in range(ns)],
              loc='upper right', fontsize=9, framealpha=0.9)
    # cumulative (stacked) species DOS: band k fills between sum_{k'<k} and sum_{k'<=k}, so the curves never cross
    # and the top edge is the total DOS (as in VASP-Flow); the label sits in the middle of each band at its widest point
    cum = np.concatenate([np.zeros((len(w), 1)), np.cumsum(pd, 1)], 1)
    for k in range(ns):
        ad.fill_betweenx(w, cum[:, k], cum[:, k + 1], color=COL[k], alpha=0.85, lw=0)
        ad.plot(cum[:, k + 1], w, color='white', lw=0.6)
    ad.plot(tot, w, color=INK, lw=1.0)
    ad.set_xlim(0, 1.2 * tot.max()); ad.set_xticks([]); ad.set_xlabel('DOS (cumulative)'); thz_axis(ad)
    ad.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COL[k], alpha=0.85, label=D.spec[k]) for k in range(ns)][::-1],
              loc='upper right', fontsize=9, framealpha=0.9, title='stacked', title_fontsize=8)
    if lo < 0: ab.axhline(0, color=INK2, lw=0.6); ad.axhline(0, color=INK2, lw=0.6)
    for a_ in (ab, ad): a_.spines['top'].set_visible(False)
    save(fig, d, 'pdos', name)


# ---------------------------------------------------------------- the other gnuplot templates (2026-12-16)
def table(path):
    """rows of the most common length, as an array (temp_free.dat, trace_phi_lr.dat, ...)"""
    r = rows(path)
    if not r: return np.zeros((0, 0))
    n = max(set(map(len, r)), key=[len(x) for x in r].count)
    return np.array([x for x in r if len(x) == n])


def blocks(path):
    """the blocks of a file separated by two or more blank lines (gnuplot's index), each an array"""
    out, blank, seen = [[]], 0, False     # a block of comments only (a rank that was not fitted) counts, as in fcs.plt
    for l in open(path):
        if not l.strip(): blank += 1; continue
        if blank >= 2 and seen: out.append([])
        blank, seen = 0, True
        if l.lstrip().startswith('#'): continue
        try: out[-1].append([float(x) for x in l.split()])
        except ValueError: pass
    res = []
    for b in out:
        n = max(map(len, b)) if b else 0
        res.append(np.array([x for x in b if len(x) == n]) if b else np.zeros((0, 0)))
    return res


def grun_lim(g):
    """integer range of Gruneisen parameters within [-10, 10] (as allplots)"""
    g = g[np.isfinite(g)]; c = lambda v: int(min(10, max(-10, v)))
    lo, hi = (c(np.floor(g.min())), c(np.ceil(g.max()))) if g.size else (-10, 10)
    return (lo, hi) if hi > lo else (c(lo - 1), c(hi + 1))


def pages(d, base, name):
    f = os.path.join(d, f'{base}-{name}.pdf'); print(f'  {base}-{name}.pdf'); return PdfPages(f)


def plot_bandgrun(d, name, fmax):       # bandgrun.plt: dispersion above the Gruneisen parameters, one colour per branch
    r = np.array(rows(os.path.join(d, 'bs_grun.dat'))); nb = (r.shape[1] - 5) // 2
    x, w, g = r[:, 1], r[:, 5:5 + nb], r[:, 5 + nb:5 + 2 * nb]
    cyc = ['#E41A1C', '#377EB8', '#4DAF4A', '#984EA3', '#FF7F00', '#999999', '#F781BF', '#A65628']   # as bandgrun.plt
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 7.5), sharex=True, gridspec_kw=dict(hspace=0.04))
    for b in range(nb):
        a1.plot(x, w[:, b], color=cyc[b % 8], lw=1.6); a2.plot(x, g[:, b], color=cyc[b % 8], lw=1.6)
    path_axis(a1, d, x[-1]); a1.set_ylim(*ylim(w, fmax)); a1.set_ylabel('Frequency (1/cm)'); thz_axis(a1)
    path_axis(a2, d, x[-1]); a2.set_ylim(*grun_lim(g)); a2.set_ylabel('Gruneisen parameter')
    a1.set_title(f'Phonons of {name}'); save(fig, d, 'bandgrun', name)


def plot_qha(d, name, fmax):            # qha.plt and thermo.plt
    q = table(os.path.join(d, 'thermo_QHA.dat')); tf = table(os.path.join(d, 'temp_free.dat')); T = q[:, 0]
    with pages(d, 'qha', name) as pdf:
        for cur in ([(1e5 * q[:, 8], r'$10^5$ x linear expansion coefficient (1/K)', '-'), (q[:, 9], 'Gruneisen', '-'),
                     (q[:, 10], r'$B_T(T)/B_T(0)$', '-')],
                    [(100 * (q[:, 3] - 1), 'dV/V (%)', '-'), (300 * q[:, 4], '3 x strain (%)', 'o')],
                    [(q[:, 1], 'E (kJ/mol)', '-'), (q[:, 2], 'F (kJ/mol)', '-'), (q[:, 5], r'$C_V$ (J/mol.K)', '-'),
                     (q[:, 6], r'$C_P$ (J/mol.K)', '-'), (q[:, 7], 'S (J/mol.K)', '-')]):
            fig, ax = plt.subplots(figsize=(7, 5))
            for k, (y, lab, st) in enumerate(cur): ax.plot(T, y, st, color=COL[k % 4] if k < 4 else INK, lw=1.8, ms=3, label=lab)
            ax.set_xlabel('Temperature (K)'); ax.set_title(f'Quasiharmonic approximation, {name}')
            ax.grid(color=GRID, lw=0.6); ax.legend(frameon=False); pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)
        if tf.size:                                      # temp_free.dat: one block of strains per temperature
            temps, strains = np.unique(tf[:, 0]), np.unique(tf[:, 1])
            fig, ax = plt.subplots(figsize=(7, 5))
            for k, t in enumerate(temps):
                m = tf[:, 0] == t
                ax.plot(100 * tf[m, 1], tf[m, 2], color=COL[0], lw=0.5, label='F(strain), kJ/mol' if k == 0 else None)
                ax.plot(100 * tf[m, 1], tf[m, 3], color=COL[1], lw=0.5, label='P(strain), GPa' if k == 0 else None)
            ax.plot(100 * q[:, 4], q[:, 2], color=INK, lw=2, label=r'$F_{eq}$ (kJ/mol)'); ax.axhline(0, color=INK2, lw=0.8)
            ax.set_ylim(-30, 50); ax.set_xlabel('Strain (%)'); ax.set_ylabel('Free energy (kJ/mol), pressure (GPa)')
            ax.set_title(f'{name}: one curve per temperature'); ax.legend(loc='upper center', frameon=False)
            pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)
            if len(tf) == len(temps) * len(strains) and len(temps) > 1 and len(strains) > 1:
                F = tf[:, 2].reshape(len(temps), len(strains))
                fig, ax = plt.subplots(figsize=(7, 5))
                pc = ax.pcolormesh(temps, 100 * strains, F.T, cmap='viridis', shading='auto')
                ax.contour(temps, 100 * strains, F.T, levels=10, colors='k', linewidths=0.4)
                ax.plot(T, 100 * q[:, 4], color='white', lw=2, label='equilibrium strain')
                ax.set_xlabel('Temperature (K)'); ax.set_ylabel('Strain (%)'); ax.set_title(f'Free energy (kJ/mol), {name}')
                ax.legend(loc='upper right', labelcolor='white', frameon=False); fig.colorbar(pc, ax=ax)
                pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)


def plot_fcs(d, name, fmax):            # fcs.plt without the 3D views
    bl = blocks(os.path.join(d, 'trace_fc.dat')) + [np.zeros((0, 0))] * 3; fc2, fc3, fc4 = bl[0], bl[1], bl[2]
    with pages(d, 'fcs', name) as pdf:
        fig, ax = plt.subplots(figsize=(7, 5)); m = fc2[:, 3] >= 1
        sc = ax.scatter(fc2[m, 3], fc2[m, 4], c=fc2[m, 0] + fc2[m, 1], marker='+', s=70, cmap='viridis', label='Original')
        lrf = os.path.join(d, 'trace_phi_lr.dat')
        if os.path.exists(lrf):
            lr = table(lrf); m = lr[:, 3] >= 1
            ax.scatter(lr[m, 3], lr[m, 4], marker='s', s=40, facecolors='none', linewidths=0.8,
                       edgecolors=sc.cmap(sc.norm(lr[m, 0] + lr[m, 1])), label='fc2 on the extended grid')
        ax.axhline(0, color=INK2, lw=0.8); ax.set_xlim(1, None); ax.grid(color=GRID, lw=0.6)
        ax.set_xlabel('Pair distance (Ang)'); ax.set_ylabel(r'Trace of FC2 (eV/Ang$^2$)')
        ax.set_title(f'FC2 strength, {name}'); ax.legend(loc='lower right', frameon=False)
        fig.colorbar(sc, ax=ax, label='sum of the two primitive-atom numbers of the pair')
        pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)
        cm = matplotlib.colors.ListedColormap([INK, COL[1], COL[0], COL[2]]); nrm = matplotlib.colors.BoundaryNorm([0.5, 1.5, 2.5, 3.5, 4.5], 4)
        have = [a.size > 0 and a.shape[1] >= 8 for a in (fc3, fc4)]
        if any(have):                    # columns: 5 largest pair distance, 6 Frobenius norm, 7 isotropic part, 8 distinct atoms
            fig, ax = plt.subplots(figsize=(7, 5))
            for a, ok, mk, lab in ((fc3, have[0], 'o', 'FC3'), (fc4, have[1], '^', 'FC4')):
                if ok: sc = ax.scatter(a[:, 4], a[:, 5], c=a[:, 7], marker=mk, s=18, cmap=cm, norm=nrm, label=lab)
            ax.set_yscale('log'); ax.grid(color=GRID, lw=0.6); ax.legend(frameon=False)
            ax.set_xlabel('Largest pair distance in the triplet / quadruplet (Ang)')
            ax.set_ylabel(r'||FC3|| (eV/Ang$^3$),  ||FC4|| (eV/Ang$^4$)'); ax.set_title('FC3 and FC4 strength per cluster')
            fig.colorbar(sc, ax=ax, ticks=[1, 2, 3, 4], label='distinct atoms'); pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)
        if have[1]:
            fig, ax = plt.subplots(figsize=(7, 5))
            sc = ax.scatter(fc4[:, 4], fc4[:, 6], c=fc4[:, 7], marker='^', s=18, cmap=cm, norm=nrm)
            ax.axhline(0, color=INK2, lw=0.8); ax.grid(color=GRID, lw=0.6)
            ax.set_xlabel('Largest pair distance in the quadruplet (Ang)'); ax.set_ylabel(r'FC4 isotropic part (eV/Ang$^4$)')
            ax.set_title('FC4 isotropic part (5 x the average of Chi(n,n,n,n) over directions n)')
            fig.colorbar(sc, ax=ax, ticks=[1, 2, 3, 4], label='distinct atoms'); pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)


def plot_chi(d, name, fmax):            # chi.plt
    modes, mf = [], os.path.join(d, 'chi_modes.dat')
    if os.path.exists(mf):               # frequency, ..., IR active (word 3), Raman active (word 4), ..., irrep (word 7)
        for l in open(mf):
            w = l.split()
            if w and not w[0].startswith('#') and len(w) >= 7 and w[2] == 'yes':
                modes.append((float(w[0]), f"{w[6]} (IR{'+R' if w[3] == 'yes' else ''}) {float(w[0]):.0f}"))
    modes.sort()
    with pages(d, 'chi', name) as pdf:
        for fn, ylab, l11, l12 in (('chi_imag.dat', r'Im($\chi$)', 'n', 'k'), ('chi_real.dat', r'Re($\chi$)', r'$\epsilon_{normal}$', 'R')):
            c = table(os.path.join(d, fn)); fig, ax = plt.subplots(figsize=(7, 5))
            for k, (col, lab) in enumerate(((1, r'$\epsilon_{XX}$'), (5, r'$\epsilon_{YY}$'), (9, r'$\epsilon_{ZZ}$'), (10, l11), (11, l12))):
                if c.shape[1] > col: ax.plot(c[:, 0], c[:, col], color=COL[k] if k < 4 else INK, lw=1.5, label=lab)
            for k, col in enumerate((2, 3, 4, 6, 7, 8)): ax.plot(c[:, 0], c[:, col], color=INK2, lw=0.5, label='off-diagonal' if k == 0 else None)
            if fn == 'chi_imag.dat' and modes:   # labels closer than 6 % of the range are moved to the right (as chi.plt)
                dmin, xl = 0.06 * (c[:, 0].max() - c[:, 0].min()), -1e30
                for w, lab in modes:
                    xl = xl + dmin if w - xl < dmin else w
                    ax.axvline(w, color=INK2, ls='--', lw=0.8)
                    ax.text(xl, 0.97, lab, rotation=90, ha='right', va='top', fontsize=8, transform=ax.get_xaxis_transform())
            ax.set_xlabel('Frequency (1/cm)'); ax.set_ylabel(ylab); ax.set_title(f'Susceptibility of {name}')
            ax.grid(axis='x', color=GRID, lw=0.6); ax.legend(loc='upper left', fontsize=9, frameon=False)
            pdf.savefig(fig, bbox_inches='tight'); plt.close(fig)


def main():
    me = os.path.realpath(__file__)       # the copy in a FOCEX folder plots that folder
    ap = argparse.ArgumentParser(); ap.add_argument('--name')
    ap.add_argument('dir', nargs='?', default=os.path.dirname(me) if os.path.basename(me) == 'pyplots.py' and
                    os.path.exists(os.path.join(os.path.dirname(me), 'KTICS.BS')) else '.')
    ap.add_argument('--only', default='bands,bandgrun,bvel,all,qha,fcs,chi,pdos'); ap.add_argument('--fmax', type=float)
    ap.add_argument('--mesh', type=int, nargs=3, default=[20, 12, 20]); ap.add_argument('--sigma', type=float, default=4.0)
    a = ap.parse_args(); d = a.dir; name = a.name or material_name(d); todo = a.only.split(',')
    need = {'bands': ['bs_freq.dat', 'KTICS.BS'], 'bvel': ['bs_freq.dat', 'KTICS.BS'],
            'all': ['bs_freq.dat', 'fbz_dos.dat', 'KTICS.BS'], 'pdos': ['bs_freq.dat', 'KTICS.BS', 'fc2.dat', 'lat_fc.dat', 'kpbs.params'],
            'bandgrun': ['bs_grun.dat', 'KTICS.BS'], 'qha': ['thermo_QHA.dat', 'temp_free.dat'], 'fcs': ['trace_fc.dat'],
            'chi': ['chi_real.dat', 'chi_imag.dat']}
    fn = {'bands': plot_bands, 'bvel': plot_bvel, 'all': plot_all, 'bandgrun': plot_bandgrun, 'qha': plot_qha,
          'fcs': plot_fcs, 'chi': plot_chi}
    print(f'pyplots {os.path.abspath(d)} (NAME {name})')
    st = 0
    for t in todo:
        if t not in need: print(f'  {t}: unknown plot (--only takes {",".join(need)})'); st = 1; continue
        miss = [f for f in need[t] if not os.path.exists(os.path.join(d, f))]
        if miss: print(f'  {t}: skipped, missing {miss}'); continue
        if t == 'bandgrun' and not current(d, 'bs_grun.dat'):
            print(f'  {t}: skipped, bs_grun.dat is older than bs_freq.dat (left by an earlier run)'); continue
        try:                             # one unreadable data file must not stop the other plots
            if t == 'pdos': plot_pdos(d, name, a.fmax, a.mesh, a.sigma)
            else: fn[t](d, name, a.fmax)
        except (Exception, SystemExit) as e:
            plt.close('all'); print(f'  {t}: ERROR {type(e).__name__}: {e}'); st = 1
    return st


if __name__ == '__main__':
    sys.exit(main())

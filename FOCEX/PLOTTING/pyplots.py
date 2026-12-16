#!/usr/bin/env python3
"""pyplots.py [DIR] [--name NAME] [--only bands,bvel,all,pdos] [--mesh 20 12 20] [--sigma 4] [--fmax F]
matplotlib alternative to the gnuplot templates of this folder (2026-12-03, Claude, user request: gnuplot on Rivanna
has no pdfcairo). Same FOCEX data files and conventions as the templates; writes PDF + PNG into DIR:
  freq_bands-NAME   (bandgen.plt, 1/cm): sorted branches from bs_freq.dat, path ticks from KTICS.BS, THz on the right
  bvel-NAME         (bvel.plt): dispersion coloured by |group velocity| (bs_freq.dat column 11)
  all-NAME          (all.plt): frequency vs Gruneisen (ibz_grun.dat) | DOS with TA1/TA2/LA (fbz_dos.dat) |
                    dispersion coloured by Gruneisen (bs_grun.dat) or by group velocity
  pdos-NAME         (new, no gnuplot template): dispersion coloured by the dominant atom species, and total DOS split into
                    cumulative (stacked) species contributions. Built from fc2.dat + lat_fc.dat + kpbs.params (D(q) without Born/NAC
                    terms: exact for born_flag 0 fits) on the same path as bs_freq.dat, and checked against it.
NAME as in allplots (folder above 05_focex, else the parent folder). Imaginary frequencies are plotted negative.
Frequencies use FOCEX's conversion constant (cnst in common/constants.f90) so they match bs_freq.dat; outputs of FOCEX
builds before 2026-12-03 used 521.1098918 (0.069 % lower)."""
import os, re, sys, argparse, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

CNST = 521.4709264           # sqrt(eV/A^2/amu) in 1/cm = FOCEX common/constants.f90 cnst (521.1098918 before 2026-12-03)
THZ = 0.0299792458           # 1/cm -> THz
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
    p = os.path.abspath(d).split(os.sep)
    return p[p.index('05_focex', 1) - 1] if '05_focex' in p[1:] else os.path.basename(os.path.dirname(os.path.abspath(d)))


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
    for b in range(w.shape[1]): lc = colored_lines(ax, x, w[:, b], v[:, b], 'Blues', norm)
    path_axis(ax, d, x[-1]); ax.set_ylim(*ylim(w, fmax)); ax.set_ylabel('Frequency (1/cm)')
    fig.colorbar(lc, ax=ax, pad=0.10, label='Group velocity (km/s)'); thz_axis(ax)
    ax.set_title(f'Phonon dispersion of {name}'); save(fig, d, 'bvel', name)


def plot_all(d, name, fmax):            # all.plt: Gruneisen | DOS (TA1, TA2, LA) | dispersion
    x, w, v = bs(d); lo, hi = ylim(w, fmax)
    fig, (ag, ad, ab) = plt.subplots(1, 3, figsize=(13, 5.4), sharey=True,
                                     gridspec_kw=dict(width_ratios=[1, 0.8, 2.6], wspace=0.06))
    gf = os.path.join(d, 'ibz_grun.dat')
    if os.path.exists(gf):
        g = np.array(rows(gf)); nb = (g.shape[1] - 5) // 2
        ag.scatter(np.clip(g[:, 5 + nb:5 + 2 * nb], -10, 10).ravel(), g[:, 5:5 + nb].ravel(), s=2, color=COL[0], lw=0)
        ag.set_xlim(-10, 10); ag.axvline(0, color=GRID, lw=0.8)
    else: ag.text(0.5, 0.5, 'no ibz_grun.dat\n(no FC3)', transform=ag.transAxes, ha='center', color=INK2)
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
    if os.path.exists(bg):
        r = np.array(rows(bg)); nb = (r.shape[1] - 5) // 2; norm = plt.Normalize(-10, 10)
        for b in range(nb): lc = colored_lines(ab, r[:, 1], r[:, 5 + b], np.clip(r[:, 5 + nb + b], -10, 10), 'RdBu_r', norm)
        lab = 'Gruneisen parameter'; xmax = r[-1, 1]
    else:
        norm = plt.Normalize(0, min(20.0, v.max()))
        for b in range(w.shape[1]): lc = colored_lines(ab, x, w[:, b], v[:, b], 'Blues', norm)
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
            f'{np.trapezoid(tot, w):.3f} (3N = {3 * D.nat}); species weights per primitive cell: '
            + ' '.join(f'{D.spec[k]} {np.trapezoid(pd[:, k], w):.2f}' for k in range(ns)))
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


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('dir', nargs='?', default='.'); ap.add_argument('--name')
    ap.add_argument('--only', default='bands,bvel,all,pdos'); ap.add_argument('--fmax', type=float)
    ap.add_argument('--mesh', type=int, nargs=3, default=[20, 12, 20]); ap.add_argument('--sigma', type=float, default=4.0)
    a = ap.parse_args(); d = a.dir; name = a.name or material_name(d); todo = a.only.split(',')
    need = {'bands': ['bs_freq.dat', 'KTICS.BS'], 'bvel': ['bs_freq.dat', 'KTICS.BS'],
            'all': ['bs_freq.dat', 'fbz_dos.dat', 'KTICS.BS'], 'pdos': ['bs_freq.dat', 'KTICS.BS', 'fc2.dat', 'lat_fc.dat', 'kpbs.params']}
    fn = {'bands': plot_bands, 'bvel': plot_bvel, 'all': plot_all}
    print(f'pyplots {os.path.abspath(d)} (NAME {name})')
    for t in todo:
        miss = [f for f in need[t] if not os.path.exists(os.path.join(d, f))]
        if miss: print(f'  {t}: skipped, missing {miss}'); continue
        if t == 'pdos': plot_pdos(d, name, a.fmax, a.mesh, a.sigma)
        else: fn[t](d, name, a.fmax)


if __name__ == '__main__':
    main()

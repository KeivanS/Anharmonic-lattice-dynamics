#!/usr/bin/env python3
"""fc_snaps.py -- supercell snapshots from the phonons of a FOCEX fit (the real system, not the spring model of
sc_snaps). 2026-12-02.

The supercell force-constant matrix Phi is built from FOCEX's fc2.dat + lat_fc.dat and the undistorted supercell
POSCAR (its atom order is kept, so the snapshots can go straight into POSCAR1/FORCEDISP1). Its eigenmodes are the
Gamma (k=0) modes of the supercell, i.e. all phonons at the q commensurate with it. The 3 translations are left out.

Two kinds of snapshots (both may be asked for in one call):
  --nthermal N   thermal snapshots: every mode l gets a Gaussian normal coordinate Q_l with variance
                   real w:      <Q^2> = hbar/(2w) coth(hbar w / 2kT)   (quantum; --classical: kT/w^2)
                   imaginary w: <Q^2> = kT/|w^2|                       (classical, user's choice: the coth term
                                has no meaning for w^2 < 0; |w^2| keeps the soft direction strongly sampled)
                 u = sum_l e_l Q_l / sqrt(m); the centre of mass is kept fixed.
  --nsingle K    one snapshot per mode, the K lowest modes (imaginary first, by signed frequency); amplitude
                   --umax U  : largest atomic displacement = U (A)       [default 0.10]
                   --nsigma S: S x the thermal rms of that mode at T (at 300 K this is only 0.02-0.07 A per atom
                               for an 80-atom cell, because one mode's thermal energy is spread over all atoms)
                 --both-signs adds the -Q snapshot of each (needed for odd-order terms if the mode is not odd under
                 a symmetry).
Frequencies with |w| < --wfloor (default 20 cm-1, not counting translations) are raised to it for the amplitudes.

Writes OUTDIR/poscar_NNN (VASP, Direct), OUTDIR/snaps.txt (one line per snapshot: kind, mode, amplitude, max |u|,
min distance), OUTDIR/modes.dat (supercell frequencies), and prints rms displacements per species and checks:
Phi symmetry, acoustic sum rule (--asr fixes the on-site blocks), Gamma frequencies of the primitive cell.

usage: fc_snaps.py FOCEX_DIR POSCAR_SUPERCELL OUTDIR -T 300 [--nthermal 50] [--nsingle 20] [--umax 0.1] [--seed 1]
                   [--first 1] [--classical] [--wfloor 20] [--asr] [--both-signs] [--check]
FOCEX_DIR needs lat_fc.dat and fc2.dat (any fit; fc2range 0 or not)."""
import argparse, os, sys
import numpy as np

EVA2AMU = 9.8226935e13            # sqrt(eV/A^2/amu) in rad/s
CM = 2 * np.pi * 2.99792458e10    # rad/s per cm-1
HBAR = 6.582119569e-16            # eV s
KB = 8.617333262e-5               # eV/K


def read_latfc(path):
    """primitive vectors (rows), atoms (Cartesian), masses, names from FOCEX lat_fc.dat"""
    L = open(path).read().splitlines()
    A = np.array([[float(x) for x in L[k].split()[:3]] for k in (1, 2, 3)])
    n = int(L[5].split()[0])
    tau, mass, name = [], [], []
    for l in L[6:6 + n]:
        p = l.split(); name.append(p[1]); tau.append([float(x) for x in p[3:6]]); mass.append(float(p[6]))
    return A, np.array(tau), np.array(mass), name


def read_fc2(path, nprim):
    """FC2 terms (i, a, j, b, n, value) with i in the primitive cell. fc2.dat columns: term, group, (k1, a), (k2, b),
    value, distance, j, n1 n2 n3, ...; k1/k2 are neighbour-list indices (<= nprim: primitive atoms), j the primitive
    atom of k2 and n its cell. Rows with k1 > nprim are the transposed duplicates and are skipped."""
    out = []
    for l in open(path):
        if l.lstrip().startswith('#'):
            continue
        p = l.split()
        if len(p) < 12 or int(p[2]) > nprim:
            continue
        out.append((int(p[2]) - 1, int(p[3]) - 1, int(p[8]) - 1, int(p[5]) - 1,
                    np.array([int(p[9]), int(p[10]), int(p[11])]), float(p[6]), float(p[7])))
    return out


def read_poscar(path):
    P = open(path).read().splitlines()
    sc = float(P[1]) * np.array([[float(x) for x in P[k].split()[:3]] for k in (2, 3, 4)])
    species, counts = P[5].split(), [int(x) for x in P[6].split()]
    N = sum(counts)
    direct = P[7].strip()[0] in 'dD'
    X = np.array([[float(x) for x in P[8 + k].split()[:3]] for k in range(N)])
    return sc, species, counts, (X @ sc if direct else X * float(P[1]))


def write_poscar(path, title, sc, species, counts, X):
    with open(path, 'w') as f:
        f.write(title + '\n1.0\n')
        for r in sc:
            f.write('  %.12f %.12f %.12f\n' % tuple(r))
        f.write('  ' + '  '.join(species) + '\n  ' + '  '.join(map(str, counts)) + '\nDirect\n')
        for r in X @ np.linalg.inv(sc):
            f.write('  %.12f %.12f %.12f\n' % tuple(r))


def min_dist(sc, X, spec, rcut=3.2):
    f = X @ np.linalg.inv(sc); best = 9.0; pair = ''
    for i in range(len(X)):
        d = f - f[i]; d -= np.round(d); r = np.linalg.norm(d @ sc, axis=1); r[i] = 9.0
        j = int(np.argmin(r))
        if r[j] < best:
            best, pair = r[j], f'{spec[i]}{i + 1}-{spec[j]}{j + 1}'
    return best, pair


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('fdir'); ap.add_argument('poscar'); ap.add_argument('out')
    ap.add_argument('-T', type=float, required=True)
    ap.add_argument('--nthermal', type=int, default=0); ap.add_argument('--nsingle', type=int, default=0)
    ap.add_argument('--umax', type=float, default=0.10); ap.add_argument('--nsigma', type=float, default=None)
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--first', type=int, default=1)
    ap.add_argument('--classical', action='store_true'); ap.add_argument('--wfloor', type=float, default=20.0)
    ap.add_argument('--asr', action='store_true'); ap.add_argument('--both-signs', action='store_true')
    ap.add_argument('--check', action='store_true')
    a = ap.parse_args()

    A, tau, m, nm = read_latfc(os.path.join(a.fdir, 'lat_fc.dat'))
    F = read_fc2(os.path.join(a.fdir, 'fc2.dat'), len(tau))
    sc, species, counts, X = read_poscar(a.poscar)
    N = len(X); spec = sum([[s] * c for s, c in zip(species, counts)], [])
    Ainv, scinv = np.linalg.inv(A), np.linalg.inv(sc)
    fX = X @ scinv; fX -= np.floor(fX + 1e-6)

    # each supercell atom -> its primitive atom
    prim = []
    for k in range(N):
        for i in range(len(tau)):
            q = (X[k] - tau[i]) @ Ainv
            if nm[i] == spec[k] and np.linalg.norm((q - np.round(q)) @ A) < 0.05:
                prim.append(i); break
        else:
            sys.exit(f'supercell atom {k + 1} ({spec[k]}) matches no primitive atom of lat_fc.dat')

    def find(r):
        f = r @ scinv; f -= np.floor(f + 1e-6); d = fX - f; d -= np.round(d)
        k = int(np.argmin(np.linalg.norm(d @ sc, axis=1)))
        if np.linalg.norm(d[k] @ sc) > 0.05:
            sys.exit(f'no supercell atom at {r} (is POSCAR the undistorted supercell of this fit?)')
        return k

    Phi = np.zeros((3 * N, 3 * N)); nterm = 0
    for k in range(N):
        i = prim[k]
        for (ii, al, j, be, n, v, d) in F:
            if ii == i:
                Phi[3 * k + al, 3 * find(X[k] + tau[j] + n @ A - tau[i]) + be] += v; nterm += 1
    asym = np.abs(Phi - Phi.T).max(); Phi = 0.5 * (Phi + Phi.T)
    asr = np.abs(Phi.reshape(3 * N, N, 3).sum(1)).max()
    if a.asr:   # on-site blocks = - sum of the others (keeps Phi symmetric)
        for k in range(N):
            s = sum(Phi[3 * k:3 * k + 3, 3 * l:3 * l + 3] for l in range(N) if l != k)
            Phi[3 * k:3 * k + 3, 3 * k:3 * k + 3] = -0.5 * (s + s.T)
    M = m[prim]; sm = np.repeat(np.sqrt(M), 3)
    w2, E = np.linalg.eigh(Phi / np.outer(sm, sm))
    w = np.sign(w2) * np.sqrt(np.abs(w2)) * EVA2AMU / CM
    T3 = np.zeros((3 * N, 3))
    for c in range(3):
        T3[c::3, c] = np.sqrt(M); T3[:, c] /= np.linalg.norm(T3[:, c])
    trans = set(np.argsort(-(np.abs(E.T @ T3) ** 2).sum(1))[:3].tolist())
    keep = [l for l in range(3 * N) if l not in trans]
    print(f'{os.path.abspath(a.fdir)}: {len(F)} FC2 terms; supercell {N} atoms ({nterm} terms placed)')
    print(f'Phi asymmetry {asym:.1e} eV/A2, acoustic sum rule max {asr:.1e} eV/A2' + (' (fixed: --asr)' if a.asr else ''))
    print(f'translations at {np.round(w[sorted(trans)], 2)} cm-1; lowest others {np.round(w[keep[:8]], 1)}; '
          f'highest {w[-1]:.1f} cm-1; imaginary: {int((w[keep] < 0).sum())}')
    os.makedirs(a.out, exist_ok=True)
    np.savetxt(os.path.join(a.out, 'modes.dat'), np.c_[np.arange(1, 3 * N + 1), w],
               fmt=['%5d', '%10.3f'], header='mode  frequency (cm-1; negative = imaginary), supercell Gamma')
    if a.check:
        return

    wk = np.abs(w[keep]); wk = np.maximum(wk, a.wfloor); wr = wk * CM / EVA2AMU     # sqrt(eV/A^2/amu)
    imag = w[keep] < 0
    var = np.where(imag | a.classical, KB * a.T / wr ** 2,
                   HBAR * EVA2AMU / (2 * wr) / np.tanh(HBAR * wk * CM / (2 * KB * a.T)))  # A^2 amu
    nfl = int((np.abs(w[keep]) < a.wfloor).sum())
    print(f'T {a.T:g} K, {"classical" if a.classical else "quantum (imaginary modes classical)"}; '
          f'{nfl} modes raised to {a.wfloor} cm-1 for the amplitudes')

    rng = np.random.default_rng(a.seed); idx = a.first; info = []; Ut = []
    for s in range(a.nthermal):
        Q = rng.standard_normal(len(keep)) * np.sqrt(var)
        u = ((E[:, keep] @ Q) / sm).reshape(N, 3); u -= (M[:, None] * u).sum(0) / M.sum()
        Ut.append(u); d, pr = min_dist(sc, X + u, spec)
        write_poscar(os.path.join(a.out, f'poscar_{idx:03d}'),
                     f'fc_snaps thermal {idx:03d} T={a.T:g} K seed {a.seed} ({os.path.abspath(a.fdir)})', sc, species, counts, X + u)
        info.append(f'poscar_{idx:03d} thermal  T {a.T:g}  max|u| {np.linalg.norm(u, axis=1).max():.3f}  min dist {d:.3f} {pr}')
        idx += 1
    order = sorted(range(len(keep)), key=lambda q: w[keep[q]])[:a.nsingle]
    for q in order:
        l = keep[q]; e = (E[:, l] / sm).reshape(N, 3)
        amp = a.nsigma * np.sqrt(var[q]) if a.nsigma is not None else a.umax / np.linalg.norm(e, axis=1).max()
        for sg in ((1, -1) if a.both_signs else (1,)):
            u = sg * amp * e; d, pr = min_dist(sc, X + u, spec)
            write_poscar(os.path.join(a.out, f'poscar_{idx:03d}'),
                         f'fc_snaps single mode {l + 1} ({w[l]:.1f} cm-1) sign {sg:+d}, Q {amp:.4f} A*sqrt(amu)', sc, species, counts, X + u)
            info.append(f'poscar_{idx:03d} single   mode {l + 1:4d}  w {w[l]:8.2f} cm-1  sign {sg:+d}  Q {amp:.4f}  '
                        f'(thermal rms {np.sqrt(var[q]):.4f})  max|u| {np.linalg.norm(u, axis=1).max():.3f}  min dist {d:.3f} {pr}')
            idx += 1
    open(os.path.join(a.out, 'snaps.txt'), 'a').write('\n'.join(info) + '\n')
    print('\n'.join(info[:3] + (['...'] if len(info) > 6 else []) + info[-3:] if len(info) > 6 else info))
    if Ut:
        Ut = np.array(Ut)
        for s in species:
            sel = [k for k in range(N) if spec[k] == s]
            print(f'{s}: thermal rms x/y/z {np.sqrt((Ut[:, sel] ** 2).mean((0, 1))).round(4)} A')
        # check of the sampler: mean harmonic energy per non-translational mode, against kT/2 classical
        # sampler check: <1/2 u Phi u> per sampled mode; classical expectation kT/2 for every mode with w^2 > 0
        Eh = np.mean([0.5 * u.ravel() @ Phi @ u.ravel() for u in Ut])
        pos = (~imag) & (np.abs(w[keep]) >= a.wfloor)
        exp_ = 0.5 * (var * wr ** 2)[pos].sum() - 0.5 * (var * wr ** 2)[imag].sum()   # expected <V> of the sampler
        print(f'<1/2 u Phi u> = {Eh * 1e3:.1f} meV per supercell; expected from the variances {exp_ * 1e3:.1f} meV '
              f'(classical kT/2 x modes = {0.5 * KB * a.T * pos.sum() * 1e3:.1f} meV for the {pos.sum()} real modes)')


if __name__ == '__main__':
    main()

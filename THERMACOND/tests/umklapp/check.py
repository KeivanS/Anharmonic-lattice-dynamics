#!/usr/bin/env python3
"""Independent check of THERMACOND's normal/umklapp rule (module umklapp_rules).
check.py lattices          : standalone driver on several lattices and meshes, every pair compared;
                              point-group invariance of the rule
check.py run DIR            : nu_flags.dat of a THERMACOND run (THERMACOND_DUMP_NU=1) compared, using the
                              run's KPOINT.MP (mesh points) and lat_fc.dat (primitive cell)
Reference rule (Peierls, closed zone): the process q1 + s q2 -> q3 is normal iff some images a of q1, b of q2,
c of q3, all of minimal length in their class (first Brillouin zone including its surface), satisfy a + s b = c.
Written differently from the Fortran: explicit search over the images c of q3 and a vector comparison."""
import sys, itertools, subprocess, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))

def images(q, G, Gs, tol):
    d = np.linalg.norm(q[None, :] - Gs, axis=1)
    return (q[None, :] - Gs)[d < d.min() + tol]

def flags(kp, G, n3p, n3m):
    """reference flags for all pairs; kp (nk,3) Cartesian, G rows g1..g3, n3p/n3m[a,b] = index of q_a +- q_b"""
    rng = range(-4, 5)
    Gs = np.array([i*G[0]+j*G[1]+k*G[2] for i, j, k in itertools.product(rng, repeat=3)])
    tol = 1e-7*np.abs(G).max()
    im = [images(q, G, Gs, tol) for q in kp]
    nk = len(kp)
    out = np.zeros((nk, nk, 2), bool)
    for a in range(nk):
        for b in range(nk):
            for t, (s, n3) in enumerate(((1, n3p[a, b]), (-1, n3m[a, b]))):
                ok = False
                for x in im[a]:
                    for y in im[b]:
                        v = x + s*y
                        if np.any(np.linalg.norm(im[n3] - v[None, :], axis=1) < 10*tol):
                            ok = True
                out[a, b, t] = ok
    return out, im

def mesh(G, n, ic):
    idx = np.array(list(itertools.product(range(n[0]), range(n[1]), range(n[2]))))
    red = idx/np.array(n) - 0.5*ic
    return idx, red, red @ G

def index_of(red3, n, ic):
    x = np.rint((red3 + 0.5*ic)*np.array(n)).astype(int) % np.array(n)
    return (x[..., 0]*n[1] + x[..., 1])*n[2] + x[..., 2]

def pointgroup(G):
    """orthogonal matrices R (Cartesian) that map the reciprocal lattice onto itself"""
    ops = []
    Ginv = np.linalg.inv(G)
    rng = range(-2, 3)
    cand = [np.array(c) for c in itertools.product(rng, repeat=3)]
    L = [np.linalg.norm(G[i]) for i in range(3)]
    rows = [[c for c in cand if abs(np.linalg.norm(c @ G) - L[i]) < 1e-8*L[i]] for i in range(3)]
    for c1 in rows[0]:
        for c2 in rows[1]:
            for c3 in rows[2]:
                M = np.array([c1, c2, c3])            # new g_i = M_ij g_j
                R = (Ginv @ (M @ G)).T                 # R g_i = g'_i
                if abs(abs(np.linalg.det(M)) - 1) < 1e-9 and np.allclose(R @ R.T, np.eye(3), atol=1e-8):
                    ops.append(R)
    return ops

def lattices():
    a = 5.68
    c = {}
    A = np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])*a;             c['fcc'] = A
    A = np.array([[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]])*a;       c['bcc'] = A
    A = np.array([[1, 0, 0], [-.5, np.sqrt(3)/2, 0], [0, 0, 1.63]])*3.2;  c['hexagonal'] = A
    A = np.array([[5.1, 0, 0], [0, 5.2, 0], [-0.9, 0, 5.3]]);             c['monoclinic'] = A
    A = np.array([[4.0, 0, 0], [0.7, 4.4, 0], [0.5, -0.9, 5.1]]);         c['triclinic'] = A
    A = np.array([[1, .2, .2], [.2, 1, .2], [.2, .2, 1]])*4.0;             c['rhombohedral'] = A
    A = np.array([[3.0, 0, 0], [0, 3.0, 0], [0, 0, 9.5]]);                 c['tetragonal c/a=3.2'] = A
    return c

def run_lattices():
    bad = 0
    for name, A in lattices().items():
        G = 2*np.pi*np.linalg.inv(A).T
        for n, ic in (((4, 4, 4), 1), ((6, 6, 6), 1), ((5, 5, 5), 0), ((4, 6, 2), 1), ((3, 5, 4), 0)):
            idx, red, kp = mesh(G, n, ic)
            nk = len(kp)
            n3p = index_of(red[:, None, :] + red[None, :, :], n, ic)
            n3m = index_of(red[:, None, :] - red[None, :, :], n, ic)
            ref, im = flags(kp, G, n3p, n3m)
            inp = ''.join('%.15g %.15g %.15g\n' % tuple(g) for g in G) + '%d %d %d %d\n' % (*n, ic)
            out = subprocess.run([os.path.join(HERE, 'driver.x')], input=inp, capture_output=True, text=True).stdout.split('\n')
            f = np.zeros((nk, nk, 2), bool); k3 = np.zeros((nk, nk, 2), int)
            for L in out:
                w = L.split()
                if len(w) == 6:
                    a, b = int(w[0])-1, int(w[1])-1
                    k3[a, b] = (int(w[2])-1, int(w[4])-1); f[a, b] = (w[3] == 'T', w[5] == 'T')
            idxbad = np.sum(k3[:, :, 0] != n3p) + np.sum(k3[:, :, 1] != n3m)
            diff = np.sum(f != ref)
            # invariance: N(R q1, R q2) = N(q1, q2), only for meshes the operation maps onto themselves
            ops = pointgroup(G); ninv = 0; nused = 0
            Ginv = np.linalg.inv(G)
            for R in ops:
                r2 = (kp @ R.T) @ Ginv
                x = (r2 + 0.5*ic)*np.array(n)
                if not np.allclose(x, np.rint(x), atol=1e-7):
                    continue
                nused += 1
                p = index_of(r2, n, ic)
                ninv += np.sum(ref[p][:, p] != ref)
            ntie = sum(len(i) > 1 for i in im)
            print('%-20s mesh %s %s: %7d pairs x 2, normal %5.1f %%, points on the zone surface %4d, Fortran /= Python: %d, '
                  'index errors %d, not invariant: %d (%d of %d operations map the mesh onto itself)'
                  % (name, 'x'.join(map(str, n)), 'centred' if ic else 'from Gamma', nk*nk, 100*ref.mean(), ntie, diff,
                     idxbad, ninv, nused, len(ops)))
            bad += diff + idxbad + ninv
    print('TOTAL DISAGREEMENTS', bad)

def run_dir(d):
    # primitive vectors: lines 2-4 of lat_fc.dat, columns 1-3
    L = open(os.path.join(d, 'lat_fc.dat')).read().split('\n')
    A = np.array([[float(x) for x in L[i].split()[:3]] for i in (1, 2, 3)])
    G = 2*np.pi*np.linalg.inv(A).T
    kp = np.array([[float(x) for x in l.split()[1:4]] for l in open(os.path.join(d, 'KPOINT.MP')) if not l.lstrip().startswith('#') and len(l.split()) >= 4])
    red = kp @ np.linalg.inv(G)
    # mesh size from the reduced coordinates; KPOINT.MP has 5 decimals: recompute kp from the snapped reduced coordinates
    n = [len(np.unique(np.round(red[:, i], 3))) for i in range(3)]
    ic = 1 if red.min() < -0.2 else 0
    red = np.rint((red + 0.5*ic)*np.array(n))/np.array(n) - 0.5*ic
    kp = red @ G
    nk = len(kp)
    D = np.array([[int(w[0]), int(w[1]), int(w[2]), w[3] == 'T', int(w[4]), w[5] == 'T']
                  for w in (l.split() for l in open(os.path.join(d, 'nu_flags.dat')) if not l.startswith('#'))])
    assert len(D) == nk*nk, (len(D), nk)
    k3 = np.zeros((nk, nk, 2), int); f = np.zeros((nk, nk, 2), bool)
    k3[D[:, 0]-1, D[:, 1]-1, 0] = D[:, 2]-1; k3[D[:, 0]-1, D[:, 1]-1, 1] = D[:, 4]-1
    f[D[:, 0]-1, D[:, 1]-1, 0] = D[:, 3]; f[D[:, 0]-1, D[:, 1]-1, 1] = D[:, 5]
    # the code's q3 index must be the mesh point equivalent to q1 +- q2
    for t, s in ((0, 1), (1, -1)):
        dq = red[:, None, :] + s*red[None, :, :] - red[k3[:, :, t]]
        assert np.allclose(dq, np.rint(dq), atol=1e-6), 'q3 index of the code is not q1 +- q2 mod G'
    ref, im = flags(kp, G, k3[:, :, 0], k3[:, :, 1])
    print('%s: mesh %s %s, %d pairs x 2, normal %.1f %%, points on the zone surface %d, THERMACOND /= Python: %d'
          % (d, 'x'.join(map(str, n)), 'centred' if ic else 'from Gamma', nk*nk, 100*ref.mean(),
             sum(len(i) > 1 for i in im), np.sum(f != ref)))

if sys.argv[1] == 'lattices':
    run_lattices()
else:
    for d in sys.argv[2:]:
        run_dir(d)

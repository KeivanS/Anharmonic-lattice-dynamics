Running THERMACOND
==================

THERMACOND computes phonon properties and the lattice thermal conductivity from the
harmonic and cubic force constants fitted by FOCEX, by solving the linearized phonon
Boltzmann transport equation on the irreducible wedge of the Brillouin zone, with
tetrahedron integration of the energy-conserving delta functions. The theory and the
algorithms are described in S. Nayeb Sadeghi, S. Lee and K. Esfarjani,
*npj Comput. Mater.* **11**, 303 (2025), https://doi.org/10.1038/s41524-025-01673-8.

THERMACOND reads the same parameter files as FOCEX, so a FOCEX run folder is also a
THERMACOND run folder.

Building
--------

.. code-block:: bash

   cd THERMACOND
   make            # parallel build with mpif90  -> ~/ALADYN/bin/tcond-2.3.x
   make serial     # serial build, no MPI library -> ~/ALADYN/bin/tcond-2.3-serial.x
   make DEBUG=1    # either of the above with -g -fbounds-check instead of -O2

Objects and module files go to ``obj_mpi/`` or ``obj_serial/``. On macOS with
Homebrew's Open MPI, ``mpif90`` may pick an older ``gfortran`` than the one Open MPI was
built with (``Cannot read module file ... created by a different version of GNU
Fortran``), and the link may fail with ``library not found for -lSystem``. Both are fixed
by

.. code-block:: bash

   export OMPI_FC=/opt/homebrew/bin/gfortran
   export SDKROOT=$(xcrun --show-sdk-path)

Running
-------

Serial and parallel runs are the same program; the k-points of the irreducible zone are
shared among the processes:

.. code-block:: bash

   tcond-2.3.x                 # one process (or tcond-2.3-serial.x)
   mpirun -np 8 tcond-2.3.x    # eight processes

A serial run is the reference for a parallel one: built with the same compiler, both give the
same output files (``make serial`` uses the compiler of ``mpif90``; ``make serial FC=...``
chooses another). The thermal conductivities (RTA and full solution) do not depend on the
compiler; the per-mode columns of ``kappa_vs_T.dat`` can, because the eigenvectors chosen within
a set of degenerate modes do.
Rank 0 writes all output in the run folder; the other processes work in
``.mpi_rank_NNN/``, which are removed at the end.

A single process (``tcond-2.3-serial.x``, or ``tcond-2.3.x`` without ``mpirun``) runs the
V3, V3·delta, collision-matrix and iterative-update loops on OpenMP threads (since
2026-11-04; same output files, bit for bit). The number of threads is chosen as for FOCEX
(:ref:`installation <focex-install>`): ``TCOND_NUM_THREADS`` if set, 1 per process with more
than one MPI process, ``SLURM_CPUS_PER_TASK``, otherwise the cores minus about 20 %. It is
written in ``phonlog.dat`` and ``times.dat``; ``times.dat`` also gives the wall time.

Input files
-----------

``structure.params``, ``dielectric.params``, ``kpbs.params``
    The FOCEX files (:ref:`focex-inputs`). From ``structure.params`` THERMACOND reads the
    lattice (lines 1–3, including ``convcoord`` on line 3), the ranks (line 4), the
    atom types, masses and names, and the atomic positions.

``lat_fc.dat``, ``fc2.dat``, ``fc3.dat``
    Written by FOCEX. THERMACOND reads ``lat_fc.dat`` by its section headers and takes
    the number of force constants from the lines present in ``fc2.dat`` and
    ``fc3.dat`` (FOCEX omits those below its ``margin``).

.. _thermacond-latdyn:

``latdyn.params``
    13 lines; FOCEX reads the first 7.

    .. code-block:: text

       14 14 14      # 1  k-mesh n1 n2 n3
       0 0 0  0 0 1  # 2  mesh shift (fractions of a step), surface normal
       300 350       # 3  number of DOS points, omega_max (1/cm)
       10 30         # 4  Gaussian DOS width, eta = Im(omega) in the self-energy (1/cm)
       .false.       # 5  verbosity
       0 900 31      # 6  Tmin, Tmax (K), number of temperatures (equally spaced)
       0             # 7  0 quantum (Bose-Einstein), 1 classical occupations
       2             # 8  job (below)
       0             # 9  solver: job 2: 0 GMRES, 1 SVD; job 3: 0 matrix-free GMRES, 1 iteration
       0             # 10 V3*delta: 0 on disk in V3DELTA/ (reused), 1 in memory [delta: 0 tetrahedra, 1 Gaussian, 2 Lorentzian, 3 legacy tetrahedra [width factor a]]
       0 0 0         # 11 elastic scattering: isotopes (natural abundances), FC2 disorder, point defects (0/1 each)
       0 0 0 0       # 12 calc_cross, q_cross(3)
       100000        # 13 sample length (microns)

    Each line is checked: a missing line or value stops the program with the line
    number and what was expected.

    ========= ===============================================================================
    job       what is computed
    ========= ===============================================================================
    0         bands and Gruneisen parameters along ``kpbs.params``; frequencies, velocities
              and DOS (Gaussian and tetrahedron) on the k-mesh. Done for every job.
    1         0 + three-phonon linewidths of every mode along the band path, at every
              temperature
    2         0 + V3*delta in the irreducible zone; at every temperature the RTA and the
              full solution with the collision matrix stored (line 9: 0 GMRES, 1 SVD)
    3         0 + V3*delta; at every temperature the RTA and the full solution without
              storing the collision matrix (line 9: 0 GMRES, 1 iteration)
    ========= ===============================================================================

    V3*delta (the three-phonon matrix elements times the delta-function weights) does not
    depend on temperature and is computed once. With line 10 = 0 it is written to
    ``V3DELTA/``, one file per irreducible k-point, and a later run on the same mesh
    reads it back instead of recomputing it: a new temperature range, or job 3 after
    job 2, then costs seconds instead of the V3 time. ``V3DELTA/`` keeps copies of the
    ``lat_fc.dat``, ``fc2.dat``, ``fc3.dat``, ``structure.params`` and ``dielectric.params``
    it was made from (and, for a smeared delta, the method and a in ``input_delta``); if any of them
    has changed, it is computed again.

    **Delta function (line 10, optional values 2 and 3).** 0 (default, also when absent): tetrahedra.
    1 Gaussian, 2 Lorentzian, with the adaptive width ``sigma = a/sqrt(12) [mean over the three phonon
    pairs of the process of sum_i |(v - v').g_i/N_i|^2]^(1/2)`` (velocity differences times the mesh steps,
    floor 0.1 1/cm; a defaults to 1). 3: the tetrahedra as before 6 December 2026 (below).
    With 0, 1 and 2 every three-phonon process has one rate, the same in each of the rows that contain it,
    and the occupation factor is ``sqrt(n(n+1))`` of all three phonons (equal to the usual
    ``n1 n2 (n3+1)`` where energy is conserved exactly). The full-zone collision matrix is then symmetric
    and negative semidefinite, so the solution is variational (it maximises the functional
    ``2 b.F - F.(-A) F``). With tetrahedra the rate of a process is the mean of the three tetrahedron
    integrals that take each of its phonons in turn as the fixed one (for 1 and 2 the width is the same in
    each row already). Checked on Ge from full-zone dumps: matrix symmetric to 4e-10 (4x4x4), 2e-9 (5x5x5),
    3e-9 (6x6x6), no negative eigenvalue; the rates equal an independent calculation from the per-row
    weights to 2.5e-7 (4x4x4) and 1e-5 (5x5x5). With 3 each row integrates the delta function over its own variables, so the
    matrix is not symmetric (off-diagonal asymmetry about 0.35, not decreasing with the mesh: 0.36, 0.36,
    0.32, 0.38, 0.36, 0.35 for 4x4x4 to 9x9x9) and there is no variational principle.
    Example: ``1 1`` keeps V3*delta in memory and uses a Gaussian. Use the tetrahedra unless you want to
    compare: for Ge they are closer to the converged value from 8x8x8 to 14x14x14, and a Lorentzian is
    far too low (see "How it is computed").

    **Solving the BTE (line 9).** Both jobs solve the same linear system M F = RHS in the
    irreducible zone, where M F is the scattering operator applied to F (one pass over all
    three-phonon processes) and RHS = -Q F_RTA.

    * job 3, ``0`` (default since 6 December 2026; ``2`` means the same): matrix-free GMRES. Each step
      needs one product M F, which costs one iteration step; the matrix is never stored. It stops when
      ``|RHS - M F| / |RHS| < 1e-8``. Ge 6x6x6, 100-300 K: 11 products per temperature, kappa equal to
      job 2 in all printed digits, half the time of the iteration.
    * job 3, ``1``: the iteration F <- F_RTA + (M F + Q F)/Q (mixing 0.4, at most 150 steps,
      stops when kappa changes by < 1e-4 W/mK; Ge 6x6x6: 22-27 steps). It converges slowly, or not at
      all, when normal processes dominate. Before 6 December 2026 this was the default (``0``).
    * job 2, ``0`` GMRES or ``1`` SVD on the stored matrix (size (3 x modes x irreducible
      points)^2, on rank 0).

    All give the same solution. GMRES works whether or not the matrix is symmetric (with line 10 = 3
    it is not); it is used for all delta functions. GMRES settings:
    ``TCOND_GMRES_TOL``, ``TCOND_GMRES_RESTART`` (40), ``TCOND_GMRES_MAXMV`` (400).

    .. note:: Before version 2.3 the job-2 collision matrix was wrong (Ge 6x6x6, 300 K: 29.54
       W/mK, below the RTA 30.90). Job-2 results of earlier versions should be recomputed;
       job 3 was not affected.

    Since version 2.1 the tetrahedron weights are computed first, from the frequencies
    alone, and the three-phonon matrix elements only where a weight is not zero: about 2 % of
    them on an 18x18x18 mesh (Cu2O), 12-14 % on 6x6x6 (MgO). The files of ``V3DELTA/``
    hold only the nonzero elements; the dense files of version 2.0 are still read. Tests
    against 2.0 (2026-11-09, two threads): every conductivity file identical and P1, P2 equal
    to 6e-16 for MgO 6x6x6 (job 3; on disk, in memory, two MPI ranks, 2.0 files reused), the
    Ge example (job 2) and Cu2O 6x6x6 (job 3). Cu2O 6x6x6: V3*delta 2238 s -> 222 s, the run
    46 -> 12 min, ``V3DELTA/`` 391 -> 34 MB.

    The effective lifetime of the full solution is tau_eff = tau_RTA (F_RTA.v)/(F.v), the projection of
    F on the velocity relative to that of the RTA (version 2.2; it equals tau_RTA for the RTA). The
    output files give 5 significant figures.

Plots
-----

In a folder with ``kappa_summary.dat`` (jobs 2 and 3), ``allplots`` (gnuplot; template
``FOCEX/PLOTTING/kappa.plt``) or ``kappaplots`` (matplotlib; ``_mpl`` in the names) makes, as
(xx+yy+zz)/3:

* ``kappa_T-NAME.pdf``: RTA, full solution and Wigner versus temperature;
* ``kappa_wigner_modes-NAME.pdf``: Wigner kappa from TA1, TA1+TA2, TA1+TA2+LA and all bands, stacked;
* ``kappa_cumul_mfp_T<T>-NAME.pdf``: cumulative kappa versus mean free path (nm, logarithmic, from
  0.1 nm: a mean free path below an interatomic distance is meaningless; the curves start at the kappa of
  the modes with shorter mean free paths, which the cumulative sum includes), one file per temperature;
* ``kappa_cumul_freq_T<T>-NAME.pdf``: cumulative kappa versus frequency, one file per temperature.

.. code-block:: bash

   allplots . --name MgO       # gnuplot
   kappaplots . --name MgO     # matplotlib

The FOCEX agent makes them after its THERMACOND task (gnuplot when installed, otherwise matplotlib).

    Line 11: isotope scattering uses the natural isotopic abundances of the elements named in
    ``structure.params`` (built-in table); FC2 disorder reads ``fc2_disorder.dat`` (FOCEX), point defects
    ``point_defects.dat``. Values 2 and 3 may be omitted. See :ref:`tc-disorder`.

.. _tc-disorder:

Isotope, point-defect or force-constant disorder
------------------------------------------------

Static disorder scatters phonons elastically. THERMACOND treats three kinds, each switched on by one value of
``latdyn.params`` line 11 and each with its own scattering rate, all from the same first-order (Born,
Fermi-golden-rule) formula:

.. code-block:: text

   1 1 0        # 11 isotopes (natural abundances), FC2 disorder (fc2_disorder.dat), point defects (point_defects.dat)

Values 2 and 3 may be omitted (a one-value line 11, as before, means isotopes only). They are used by jobs 2 and 3.

The perturbation is written as a set of independent **disorder patterns**. Pattern p changes the force
constants and/or the masses of a group of atoms by xi_p V_p, where xi_p is a random number with zero mean and
variance w_p (the weight), independent between patterns and repeated independently in every unit cell.
Everything inside one pattern changes together (coherently); different patterns are uncorrelated. With
W_(tau,R)(q,l) = e_tau(q,l) exp(i q.R) / sqrt(m_tau), the rate of phonon (q,l) is

.. code-block:: text

   1/tau(q,l) = pi / (2 w^2)  (1/N) sum_{q',l'} delta(w - w')  sum_p  w_p |A_p(q'l', ql)|^2
   A_p(q'l', ql) = sum_{s,s'} W_s(q'l')^*  [ dPhi_p - w^2 dM_p ]_{ss'}  W_s'(ql)

with dPhi_p the force-constant change of the pattern (eV/A^2) and dM_p its mass change (a mass change acts at
the phonon frequency as -w^2 dm). The delta function is integrated with the tetrahedra of the three-phonon
rates.

The three sources:

* **isotopes** (value 1): one pattern per atom, a mass change with dm/m = 1 and weight
  g = sum_i f_i (1 - m_i/m)^2 over the natural isotopic abundances of the element (built-in table). This is
  Tamura's formula; rates in ``iso_rates.dat``.
* **FC2 disorder** (value 2): ``fc2_disorder.dat``, written by FOCEX at every fit of FC2 (see
  :ref:`focex-fc2-disorder`). Rates in ``fcd_rates.dat``.
* **point defects** (value 3): ``point_defects.dat``, written by the user. Rates in ``pdef_rates.dat``.

Beyond the RTA the elastic terms enter the collision matrix fully: the rate on the diagonal (Q) and the
scattering into the other modes, sum_{q',l'} W(ql -> q'l') F(q'l'), off the diagonal, in the iteration
(job 3), its GMRES form and the direct solution (job 2), so the three solvers give the same result.

Format of a disorder-pattern file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Lines starting with ``#`` and empty lines are skipped. Then:

.. code-block:: text

   2                          format (2 = disorder patterns)
   NPAT                       number of patterns
   then for each pattern:
   p  w_p  nterms  label      index, weight <xi_p^2>, number of term lines, free text
   nterms lines, each one of
   F  tau1 alpha  tau2 beta  n1 n2 n3  dPhi    FC2 change (eV/A^2) between atom tau1, direction alpha (1-3) of
                                               cell 0 and atom tau2, direction beta of cell n1 n2 n3
                                               (in primitive vectors, as in fc2.dat)
   M  tau  dm/m                                mass change of atom tau of cell 0 (relative)

THERMACOND completes every F element as a symmetric force-constant change that leaves a rigid translation
unscattered: it adds the transpose (between tau2,beta and tau1,alpha) and the on-site terms of the acoustic
sum rule (-dPhi on tau1 and on tau2), so give each pair once. An F line with tau2 = tau1 and n = 0 0 0 is an
explicit on-site element (added as given, no transpose, no sum-rule term). The atoms are numbered as in
``lat_fc.dat``.

Example: a substitutional defect on atom 1 of a two-atom cell, concentration c = 1 % (weight c(1-c)),
20 % heavier, its bond to the nearest neighbour (atom 2 in cell 0 0 0, along (1,1,1)/sqrt3) softened by
1.5 eV/A^2 as a central spring k n n^T (element -k n_a n_b):

.. code-block:: text

   # point defect on atom 1: mass +20 %, one bond softened by 1.5 eV/A^2 (central spring)
   2
   1
   1  0.0099  10   defect on atom 1, c = 0.01
   M  1  0.20
   F  1 1  2 1   0 0 0   0.5
   F  1 1  2 2   0 0 0   0.5
   F  1 1  2 3   0 0 0   0.5
   F  1 2  2 1   0 0 0   0.5
   F  1 2  2 2   0 0 0   0.5
   F  1 2  2 3   0 0 0   0.5
   F  1 3  2 1   0 0 0   0.5
   F  1 3  2 2   0 0 0   0.5
   F  1 3  2 3   0 0 0   0.5

(softening by k = 1.5 eV/A^2 of the spring k n n^T changes the off-diagonal force constant by +k n_a n_b =
+0.5). A real defect softens all its bonds: list each of them in the same pattern (they change together), and
give one pattern per symmetry-equivalent defect site. Natural isotopes written this way (one pattern per atom,
``M tau 1.0`` with weight g) give the same rates as line 11 value 1.

FC2 disorder from FOCEX
^^^^^^^^^^^^^^^^^^^^^^^

FOCEX writes ``fc2_disorder.dat`` in this format: one pattern per FC2 bond, weight 1, elements
-sqrt(s2) n_a n_b (an independent central-spring fluctuation of rms sqrt(s2)), with s2 per symmetry class
of bonds estimated from the residual of the force fit. The header comments give the estimates and how much of
the residual they account for. Everything in the residual that grows like u^2 is taken as disorder, so in
general the resulting scattering is an upper bound; it is the physical value when the disorder is real, for
example the spin-dependent force constants of a paramagnet sampled by disordered-local-moment snapshots.

How it is computed
------------------

* Group velocities: Hellmann-Feynman, v = <e|dD/dq|e>/2omega, including the derivative of the
  non-analytic (Born charge) term. The finite-difference velocities are written next to them in
  ``veltest.dat`` as a check; they agree to about 1e-4 except at band crossings.
* ``structure.params`` is optional: without it the cell, species, masses and positions are
  taken from ``lat_fc.dat`` (written by FOCEX since 23 October 2026, with the conventional
  cell). Results are identical either way (Ge 4x4x4 job 3).
* k-mesh (``latdyn.params`` line 1): integer fractions of the primitive reciprocal vectors of
  ``lat_fc.dat`` (the run stops if ``structure.params`` has a different primitive cell). Even
  meshes are Gamma-centred (reduced coordinates -1/2 ... 1/2 - 1/n), odd ones start at Gamma;
  the shift on line 2 is not used. Mesh points are found everywhere by their reduced
  coordinates modulo G (``get_k_info``); this is checked at start-up for k, k+G, -k and the
  irreducible points (``CHECK_MESH_LABELS`` in ``phonlog.dat``). Odd meshes stopped in the
  tetrahedron set-up before 23 October 2026.
* Tetrahedra: each mesh cell is cut into six tetrahedra about its shortest main diagonal
  (``make_kp_reg_tet``), with linear interpolation and double-precision corner weights. Tested against
  analytic integrals (``THERMACOND/REFERENCE/tetrahedron``). Before 6 December 2026 the diagonal was fixed
  (on fcc 1.9 times the shortest one), so the conductivity of a cubic crystal came out slightly
  anisotropic (Ge 6x6x6: up to 0.14 %); now it is isotropic, and Ge 6x6x6 at 300 K gives RTA 30.74, full
  32.47 W/mK (was 30.99 and 32.56).
* Delta function (line 10): Ge, 300 K, kappa (W/mK, RTA / full) against the mesh, tetrahedra and the
  adaptive smearing of line 10 with a = 1:

  ======  ==============  ==============  ==============
  mesh    tetrahedra      Gaussian        Lorentzian
  ======  ==============  ==============  ==============
  6       30.74 / 32.47   33.53 / 35.60   27.51 / 29.11
  8       50.01 / 52.12   44.07 / 46.55   35.17 / 37.24
  10      51.59 / 54.08   48.45 / 51.03   38.85 / 41.16
  12      52.70 / 55.49   51.26 / 54.05   41.13 / 43.64
  14      56.40 / 59.33   53.41 / 56.40   42.90 / 45.53
  16      58.37 / 61.32
  ======  ==============  ==============  ==============

  None is converged at 14-16; all still rise, and the tetrahedra are the highest from 8 on, hence the
  closest if all three tend to the same limit. The Lorentzian's tails lower kappa by about 20 %. The
  table was computed before the one-rate-per-process form (tetrahedra as line 10 = 3, smearing with the
  occupation factors of each row); with it Ge 6x6x6, 300 K gives RTA 30.91, full 32.96 W/mK (tetrahedra).
  With 0, 1 and 2 the scattering weights are also averaged over the degenerate modes at the first phonon:
  the rate depends on quantities there that differ between degenerate partners (velocities in the
  width; frequencies at the neighbouring mesh points in the tetrahedron weights). With 3 this changes
  no printed result (checked 6x6x6 to 14x14x14) and is not done.
* Translations at Gamma: ``|V3|^2`` is set to 0 when the second or third phonon is one of the three
  rigid translations at Gamma (acoustic sum rule). Before 6 December 2026 the test used the grid label of
  Gamma of even meshes, so on odd meshes it removed instead the acoustic modes of another point
  (5x5x5: k = (2/5, 2/5, 2/5) in mesh units), with all values of line 10; even meshes were not affected.
* Irreducible zone: the stars use the Laue group of the crystal (its point group and
  inversion); the representative of each star is the image in the first Brillouin zone
  furthest along a fixed generic direction, so the irreducible points fill one wedge
  (x >= y >= z >= 0 for a cubic lattice, 0-30 degrees for a hexagonal one). The number of
  points and their weights agree with spglib.
* Degenerate modes (frequencies within 1e-3 1/cm): their eigenvectors are defined only up to a
  rotation within the degenerate set, so ``|V3|^2`` is averaged over the set at q1, q2 and q3,
  and so is ``|V3|^2`` times the tetrahedron weight (P1, P2) at q2 and q3. Then every partner
  of a set has the same lifetime and the same collision kernel, F = tau (v + Delta) with Delta
  common to the set, and the conductivity is per-mode value + kappa_P - per-mode RTA: the
  one-velocity-per-mode term is replaced by the trace over the set of the velocity matrix
  (the degenerate block of kappa_P). This is what ``kappa_vs_T.dat`` reports; checked by
  random rotations of the degenerate eigenvectors (``THERMACOND_ROTATE_DEGENERATE=<seed>``,
  test only): Ge 4x4x4 RTA and iterative results identical to all printed digits, while the
  per-mode values moved by 3 %.
* Wigner conductivity: in the RTA, ``kappa_wigner.dat`` gives the conductivity of Simoncelli,
  Marzari and Mauri (Nat. Phys. 15, 809 (2019)): kappa_P from pairs of degenerate modes (the
  usual RTA term, in a form that does not depend on the eigenvector basis) and kappa_C from
  the coherences between different modes. kappa_C is negligible for simple crystals and
  matters for complex or strongly anharmonic ones.

Output files
------------

============================== ======================================================================
file                           contents
============================== ======================================================================
``bs_freqs.dat``               band structure: index, path length, k, frequencies (1/cm)
``bs_grun.dat``                Gruneisen parameters along the path (same routine as FOCEX; at Gamma the
                               acoustic values are the limit along the path)
``dos.dat``, ``dos_tet.dat``   DOS, Gaussian and tetrahedron
``KPOINT.FBZ``, ``KPOINT.IBZ`` k-mesh and irreducible wedge with weights
``veloc.dat``                  group velocities on the mesh (Hellmann-Feynman)
``veltest.dat``                finite-difference and Hellmann-Feynman velocities, band path and mesh
``kappa_vs_T.dat``             one line per temperature: RTA (= kappa_P) and direct (job 2) or
                               iterative (job 3) conductivity tensor xx yy zz xy xz yz (W/mK),
                               degenerate modes as blocks; job 2 adds the relative residual of the
                               linear solution, job 3 the iterations or GMRES products; then the per-mode values
                               (RTA, direct/iterative), which depend on the degenerate basis
``kappa_RTA.dat``              conductivity per band in the RTA, for each temperature
``kappa_wigner.dat``           jobs 2, 3: one line per temperature: RTA, kappa_P, kappa_C and
                               kappa_P + kappa_C (Wigner, RTA linewidths), xx yy zz xy xz yz
``distribution_F.dat``         jobs 2, 3: distribution function F (IBZ point, mode, x y z), RTA
                               and final, for each temperature
``tau_RTA.dat``                lifetimes (total, normal, Umklapp) in the irreducible wedge
``Qvalue.dat``                 Q and the three-phonon scattering rates in the irreducible wedge
``kappa_direct.dat``           job 2: conductivity per band from the direct solution
``tau_RTAandeff.dat``          job 2: RTA and effective lifetimes
``kappa_iter.dat``             job 3: conductivity per band at each iteration (or GMRES product)
``iso_rates.dat``              jobs 2, 3 with isotopes: IBZ point, mode, frequency, 1/tau_iso (1/s)
``fcd_rates.dat``              jobs 2, 3 with FC2 disorder: the same for ``fc2_disorder.dat``
``pdef_rates.dat``             jobs 2, 3 with point defects: the same for ``point_defects.dat``
``lw-selfenergy.dat``          job 1: linewidths along the path, one line per mode and k
``lw-selfenergy2.dat``         job 1: the same, one line per k
``V3DELTA/``                   V3*delta, one file per irreducible k-point (line 10 = 0)
``kappa_summary.dat``          jobs 2, 3 (version 2.2): one line per temperature: RTA, full solution and
                               Wigner (kappa_P + kappa_C), each as (xx+yy+zz)/3, xx, yy, zz (W/mK)
``kappa_wigner_modes.dat``     jobs 2, 3: Wigner kappa summed over band 1 (TA1), bands 1-2, bands 1-3
                               (TA1+TA2+LA) and all bands, per temperature (bands by frequency; kappa_C
                               of a pair half to each mode)
``kappa_modes_T<T>.dat``       jobs 2, 3, one file per temperature: per irreducible point and mode
                               (star summed): frequency, abs(v) (m/s), tau_RTA and tau_eff (ps), mean free
                               paths (nm) and the RTA, full and Wigner contributions; they add up to the
                               totals of ``kappa_summary.dat``
``kappa_cumul_mfp_T<T>.dat``   jobs 2, 3: cumulative kappa versus mean free path in nm (abs(v) tau_RTA for
                               RTA and Wigner, abs(v) tau_eff for the full solution), each sorted by its own
``kappa_cumul_freq_T<T>.dat``  jobs 2, 3: cumulative kappa versus frequency (the acoustic modes at Gamma
                               left out)
``phonlog.dat``                log of the run
``times.dat``                  CPU and elapsed time of each step (hours:minutes:seconds)
============================== ======================================================================

Checks
------

* :math:`\omega^2 < -25` cm\ :sup:`-2` at any k-point stops the run (instability or bad fit);
  smaller negative values (round-off near :math:`\Gamma`) are replaced by :math:`|\omega^2|`
  with a warning in ``phonlog.dat``. ``focex-agent.py`` flags the same threshold.
* The dynamical matrix is replaced by :math:`(D+D^\dagger)/2`; a warning in ``phonlog.dat``
  reports :math:`\max|D-D^\dagger|/\max|D| > 10^{-6}`, which points to an error elsewhere.
* An empty ``fc3.dat`` (all cubic FCs zero in the FOCEX fit) stops the run instead of giving
  infinite lifetimes.

Batch jobs on a SLURM cluster
-----------------------------

Two job scripts are in ``THERMACOND/jobs``; on a cluster ``./configure`` writes them, filled in with the
partition, the account, the cores per node and the modules loaded when it ran, to ``~/ALADYN/jobs``.
Copy one into the folder with the inputs and submit it there (``sbatch thermacond_mpi.sbatch``).

* **MPI** (``tcond-<version>.x``): one rank per core. Every rank holds its own V3 arrays, about
  24 bytes x n1 n2 n3 x (3 x atoms)^3 (2 GB for 6 atoms on 24x24x24), so 40 ranks need 40 times that.
* **OpenMP** (the serial build, ``tcond-<version>-serial.x``, made without ``mpif90``): one task with
  all cores of the node as threads and one copy of the arrays. For large cells or meshes it is the one
  that fits; ``TCOND_NUM_THREADS`` sets the threads (THERMACOND does not read ``OMP_NUM_THREADS``).
  Ranks and threads can be combined: fewer ``--ntasks-per-node``, ``--cpus-per-task`` and
  ``TCOND_NUM_THREADS`` per rank.

To find the module names on a cluster: ``module spider openmpi`` lists the versions,
``module spider openmpi/5.0.10`` what has to be loaded before one (usually a ``gcc``). Load the compiler
and MPI THERMACOND was built with.

.. code-block:: bash

   #!/bin/bash
   # THERMACOND with MPI on a SLURM cluster: one MPI rank per core, nodes x ntasks-per-node ranks.
   # Submit it in the folder that holds the THERMACOND inputs:   sbatch thermacond_mpi.sbatch
   #
   # Memory: every rank holds its own V3 arrays, about 24 bytes x nk x (3 x atoms)^3 (nk = n1 n2 n3 of
   # latdyn.params line 1; e.g. 2 GB per rank for 6 atoms on 24x24x24). If the ranks do not fit in the node's
   # memory, use thermacond_openmp.sbatch (one copy shared by all threads), or fewer ranks with several threads
   # each (export TCOND_NUM_THREADS=<threads per rank>, and --cpus-per-task with fewer --ntasks-per-node).
   #
   # Modules: the compiler and MPI THERMACOND was built with (./configure writes the ones loaded when it ran).
   # To find module names on any cluster:  module spider openmpi        (the versions there are)
   #                                       module spider openmpi/5.0.10 (what has to be loaded before it)
   #SBATCH --job-name=thermacond
   #SBATCH --partition=@PARTITION@
   #SBATCH --account=@ACCOUNT@
   #SBATCH --nodes=1
   #SBATCH --ntasks-per-node=@CORES@
   #SBATCH --time=24:00:00
   #SBATCH --output=slurm-%j.out
   #SBATCH --error=slurm-%j.err

   @MODULES@
   cd "$SLURM_SUBMIT_DIR"
   srun @TCOND_MPI@ > thermacond.out 2>&1

.. code-block:: bash

   #!/bin/bash
   # THERMACOND without MPI (the serial build, tcond-<version>-serial.x) on one node, multithreaded with OpenMP:
   # one task with all the cores of the node as threads, and one copy of the V3 arrays for all of them
   # (about 24 bytes x nk x (3 x atoms)^3, e.g. 2 GB for 6 atoms on 24x24x24).
   # Submit it in the folder that holds the THERMACOND inputs:   sbatch thermacond_openmp.sbatch
   #
   # Modules: the compiler THERMACOND was built with (./configure writes the ones loaded when it ran).
   # To find module names on any cluster:  module spider gcc            (the versions there are)
   #                                       module spider gcc/11.4.0     (what has to be loaded before it)
   #SBATCH --job-name=thermacond
   #SBATCH --partition=@PARTITION@
   #SBATCH --account=@ACCOUNT@
   #SBATCH --nodes=1
   #SBATCH --ntasks=1
   #SBATCH --cpus-per-task=@CORES@
   #SBATCH --time=24:00:00
   #SBATCH --output=slurm-%j.out
   #SBATCH --error=slurm-%j.err

   @MODULES@
   cd "$SLURM_SUBMIT_DIR"
   export TCOND_NUM_THREADS=$SLURM_CPUS_PER_TASK      # THERMACOND's threads (it does not read OMP_NUM_THREADS)
   @TCOND_SERIAL@ > thermacond.out 2>&1

The FOCEX agent and ``aladyn-gui`` start the serial build the same way, as one task on threads, when it
is the THERMACOND binary they are given (``THERMACOND_X``; the GUI's "THERMACOND binary"), and the MPI
build with ``srun``.

Example
-------

With the FOCEX Ge example run in a folder (``FOCEX/example/Ge``), THERMACOND runs in the
same folder: set lines 1, 6 and 8 of ``latdyn.params``, e.g. ``6 6 6``, ``300 300 1``
and ``2``, then ``tcond-2.2.x``. On a 6x6x6 mesh (16 irreducible points) V3*delta takes 11 s on two
threads (57 s with version 2.0; 2026-11-09, on a loaded M1 Pro), and it gives at 300 K kappa_P = 30.90 W/mK in
``kappa_wigner.dat`` (kappa_C = 0.017); rerunning with
``100 400 4`` on line 6 reuses ``V3DELTA/`` and takes a few seconds. Converged values need
much denser meshes (the paper uses up to 30x30x30 and extrapolates in 1/n).

Status
------

As of November 2026:

* the optical properties at the zone centre (self-energy at q = 0, dielectric function)
  of the previous job control are not yet part of job 0;
* the per-band files (``kappa_RTA.dat``, ``kappa_iter.dat``, ``kappa_direct.dat``,
  ``distribution_F.dat``) are per mode and depend on the degenerate basis; the totals in
  ``kappa_vs_T.dat`` do not;
* with line 10 = 3 (the tetrahedra before 6 December 2026) the full-zone collision matrix is not
  symmetric (each of the rows that contain a process integrates its delta function over different
  variables); the default 0 and the smearing options give a symmetric matrix (see line 10). The
  tetrahedra have the crystal's point symmetry since 6 December 2026 (before, Ge 4x4x4 job 3 was
  anisotropic by 0.24 %);
* before 22 October 2026 the k-point symmetry was wrong for hexagonal, trigonal, monoclinic
  and triclinic cells.

Version history
---------------

After 2.3 (not tagged)
   2026-12-06: tetrahedra about the shortest main diagonal of the mesh cell, corner weights in double
   precision, and no NaN when two corners of a tetrahedron have exactly the same energy (see "How it is
   computed").
   2026-12-06: Gaussian or Lorentzian delta function with an adaptive width as an option (latdyn line 10,
   values 2 and 3); tetrahedra stay the default and give the same output as before.
   2026-12-06: job 3 uses matrix-free GMRES by default (line 9 = 0, as 2 before); the iteration is now
   line 9 = 1.
   2026-12-06: one rate per three-phonon process (mean of the three tetrahedron integrals) and the
   occupation factor sqrt(n(n+1)) of all three phonons, for tetrahedra and smearing: the collision matrix
   is symmetric and the solution variational. The earlier tetrahedra are line 10 = 3 (output as before).
   V3DELTA folders without ``input_delta`` (made before) are reused only with 3. Odd meshes: the
   translations at Gamma were taken at the wrong point (all methods); fixed.

2.3
   2026-11-25: matrix-free GMRES for job 3 (latdyn line 9 = 2). Job 2 collision matrix fixed (it
   did not agree with job 3) and solved by GMRES (line 9 = 0, was conjugate gradients) or SVD.
   Job 3 with line 9 = 0 is unchanged.

2.2
   2026-11-09: mode-resolved and cumulative conductivity (``kappa_summary.dat``, ``kappa_wigner_modes.dat``,
   ``kappa_modes_T*``, ``kappa_cumul_mfp_T*``, ``kappa_cumul_freq_T*``) and their plots (``kappa.plt``,
   ``kappaplots``); tau_eff fixed (it was reset inside the mode loop, so only one mode kept a value, and its
   formula was off by a constant); output with 5 significant figures; ``times.dat`` in hours:minutes:seconds.
   The conductivities are those of 2.1 (MgO 6x6x6 job 3, Ge example job 2: equal to the 5 printed figures).

2.1
   2026-11-09: V3*delta computes the matrix elements only where the tetrahedron delta weight is
   nonzero (``v3_delta`` in ``kappa.f90``), and ``V3DELTA/`` keeps only the nonzero elements (the
   dense files of 2.0 are still read). Same conductivities as 2.0.

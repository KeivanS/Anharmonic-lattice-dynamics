Running FOCEX
=============

Overview
--------

**FOCEX** (*FOrce Constant EXtraction*) takes a set of force–displacement data
computed in one or several supercells — typically by a DFT code such as VASP or
Quantum Espresso — and extracts from it the harmonic and anharmonic force
constants (FCs) of the crystal, defined as the derivatives of the potential
energy with respect to atomic displacements (see :doc:`theory`).

The extraction proceeds in three stages:

1. **Symmetry analysis.** From the primitive cell described in
   ``structure.params``, FOCEX finds the space-group operations of the crystal
   (atoms matched within :math:`10^{-3}` Å), replaces the positions by their exact group average
   (``SYMMETRIZE_POSITIONS`` in the log, with the positions to put back in ``structure.params``);
   these are used in the rotational and Huang rows and as the relaxation reference, while the
   displacements stay ``FORCEDISP`` minus ``POSCAR`` and the forces stay as read,
   builds the neighbor shells around each atom of the primitive cell, and
   determines which FCs of each requested rank are *irreducible* (independent).
   All remaining FCs are expressed as linear combinations of these.

2. **Linear fit by SVD.** Each snapshot in ``FORCEDISPi`` contributes
   :math:`3 N_{sc}` linear equations relating the DFT forces to the unknown
   irreducible FCs. Rows expressing translational (ASR), rotational and Huang
   invariance are added to this system, which is then solved in the
   least-squares sense by singular value decomposition.

3. **Post-processing.** From the fitted FCs, FOCEX computes the phonon band
   structure, group velocities, density of states, mode Gruneisen parameters,
   elastic and compliance tensors, sound speeds, Debye temperature, and
   quasi-harmonic thermodynamic properties (free energy, heat capacity,
   entropy, thermal expansion) over a temperature range.

The FCs written by FOCEX are also the input of the other ALATDYN codes
(``THERMACOND``, ``SCOP8``, ``ANFOMOD``).

.. note::

   Ranks up to 8 can be fitted, but only ranks 1–4 are written to ``fcN.dat``
   files. In practice ranks 2 (harmonic), 3 (cubic) and 4 (quartic) are the
   useful ones.

Workflow
--------

.. image:: ./WorkFlow-FOCEX-Website.svg
  :width: 600
  :align: center

In words, a complete calculation consists of the following steps. Steps 1–2 are
done outside FOCEX and produce the two "data" files ``POSCAR1`` and
``FORCEDISP1``; steps 3–4 are the FOCEX run itself.

#. **Generate snapshots.** Use ``sc_snaps.x`` (:doc:`runscsnaps`) to build a
   supercell and a set of snapshots in which all atoms are displaced according
   to a canonical (thermal) distribution at a chosen temperature. ``POSCAR1``
   is the undisplaced one, ``poscar_000``.
#. **Run the DFT code** on each snapshot to obtain the forces on every atom, and
   **collect the results** into ``FORCEDISP1`` (positions + forces + energy for
   every snapshot) with ``read_outcar.x`` / ``read_qe.x`` and one of the four
   helper scripts.
#. **Prepare the five parameter files** ``structure.params``,
   ``dielectric.params``, ``latdyn.params``, ``kpbs.params`` and
   ``default.params``.  ``poscar2focex.x POSCAR`` writes ``structure.params`` and
   ``kpbs.params`` from a POSCAR (see :doc:`install`); make the supercells from the
   ``POSCAR_focex`` it writes alongside.
#. **Run FOCEX** in that directory. It writes the force constants, the phonon
   and thermodynamic properties, and a detailed log file.

Steps 1 and 2 are covered in :ref:`focex-dftdata` below; the parameter files in
:ref:`focex-inputs`.

If you want to use more than one supercell shape (recommended when you fit
cubic and quartic terms), repeat steps 1–2 for each shape and name the results
``POSCAR1``/``FORCEDISP1``, ``POSCAR2``/``FORCEDISP2``, …

.. _focex-quickstart:

Quick start: the Ge example
---------------------------

A complete, ready-to-run example is provided in ``FOCEX/example/Ge``. It uses a
216-atom supercell of germanium (:math:`3\times3\times3` of the 8-atom
conventional cubic cell, :math:`a = 5.7022565` Å) and 36 snapshots.

.. code-block:: bash

   # after compiling (see the Installation chapter)
   mkdir -p ~/runs/Ge && cd ~/runs/Ge
   cp <path-to-repo>/FOCEX/example/Ge/{structure.params,dielectric.params,latdyn.params,kpbs.params,default.params,POSCAR1,FORCEDISP1} .
   <path-to-your-binary>          # e.g.  ~/ALADYN/bin/focex-10.1.x

On a single modern core the run takes a few minutes. It should end with

.. code-block:: text

   Program  FOCEX ended at ...

and produce, among others, ``fc2.dat``, ``fc2_irr.dat``, ``fc3.dat``,
``fc3_irr.dat``, ``bs_freq.dat``, ``ibz_dos.dat``, ``mech.dat``,
``thermo_QHA.dat`` and a log file whose name encodes the run settings (see
:ref:`focex-logname`).

The reference results for this example are:

.. code-block:: text

   number of configurations (snapshots)     36
   independent (irreducible) FC2 / FC3      78 / 95   (173 in total)
   translational / rotational / Huang       14 / 84 / 15  constraints
   fit quality  || F_dft - F_fit || / || F_dft ||   0.036 %
   C11, C12, C44 (GPa)                      121.1, 68.0, 47.4
   Bulk modulus (Hill, GPa)                 85.7
   Debye temperature (K)                    313.6

The output of this run is in ``FOCEX/example/Ge/reference_output`` (``fc*.dat``, ``lat_fc.dat``,
``mech.dat``, ``bs_freq.dat``, ``ibz_dos.dat``, ``thermo_QHA.dat`` and the log file), for
comparison with your own run.

.. _focex-dftdata:

Preparing the DFT data
----------------------

Everything in this section happens *before* FOCEX runs, and it has only one
purpose: to produce the two data files ``POSCAR1`` (the undisplaced supercell)
and ``FORCEDISP1`` (positions, forces and energy for every snapshot).

For the common case — VASP, on one machine — the whole preparation is five
commands:

.. code-block:: bash

   export PATH=$PATH:~/ALADYN/bin    # so the utility programs are found

   sc_snaps.x                        # 1. snapshots: reads cell.inp, supercell.inp, snaps.inp
   cp poscar_000 POSCAR1             #    the undisplaced supercell

   ./runall.sh                       # 2. DFT runs + collection into FORCEDISP1
                                     #    (edit the VASP command inside it first)

What remains is to write the five ``*.params`` files (:ref:`focex-inputs`) and
run FOCEX in the same directory. The two steps are described one at a time
below.

Step 1 — generate the snapshots
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``sc_snaps.x`` builds the supercell from the primitive cell and writes a set of
POSCAR-format snapshots in which *all* atoms are displaced simultaneously,
sampled from a classical canonical distribution at a chosen temperature.
Displacing all atoms at once, rather than one atom at a time, makes far better
use of each expensive DFT run. It reads three small files:

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - File
     - What it sets
   * - ``cell.inp``
     - The primitive and conventional cell, the elements, their masses and
       charges, and the atomic coordinates.
   * - ``supercell.inp``
     - A 3×3 integer matrix whose rows are the supercell translation vectors.
   * - ``snaps.inp``
     - Average phonon frequency (cm\ :sup:`-1`), sampling temperature (K), and
       the number of snapshots.

and writes ``poscar_000`` — the **undisplaced** supercell — plus one
``poscar_001``, ``poscar_002``, … per snapshot, together with
``snapshots.xyz``, ``log.dat``, ``freqs.dat`` and ``modes.dat`` for inspection.
Each ``poscar_0nn`` is a Cartesian VASP POSCAR whose last three columns are the
sampled velocities; VASP ignores them.

.. important::

   SC-SNAPS is in the ``SC_SNAPS`` folder of this repository (also published on its own
   at `github.com/KeivanS/SC_SNAPS <https://github.com/KeivanS/SC_SNAPS>`__, identical),
   with a graphical interface. ``make sc_snaps`` in the top folder builds it;
   ``cd FOCEX/utility && make`` does not. The three input files, the sampling and the
   interface are documented in full in :doc:`runscsnaps` — start there.

``POSCAR1`` comes straight out of this step — it is ``poscar_000``, the
undisplaced supercell, copied under the name FOCEX expects:

.. code-block:: bash

   cp poscar_000 POSCAR1

FOCEX reads it as it is (:ref:`focex-poscar`).

The ``poscar_0nn`` snapshots themselves go to the DFT code unchanged.

.. tip::

   How many snapshots do you need? The fit needs at least as many force
   components (:math:`3 N_{sc}` per snapshot) as there are independent FCs, and
   comfortably more for a stable least-squares solution. The Ge example uses
   36 snapshots × 648 force components = 23 328 equations for 173 unknowns.
   Start with 10–20 snapshots and add more if the singular values reported in
   ``svd-all.dat`` become small or the fit error is large.

Step 2 — run the DFT code and collect the forces
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Run **one single-point SCF calculation per snapshot** (VASP: ``IBRION = -1``, ``NSW = 0``) on
the ``poscar_0nn`` files as they are, atom order included. Accurate forces matter: use a
well-converged k-mesh and plane-wave cutoff and tight electronic convergence, because the force
constants are obtained by differentiating these forces.

Two converters turn a DFT output into the block format FOCEX reads. Both take
no command-line arguments and both write a file called ``pos-forc.dat`` in the
current directory, in :ref:`format A <focex-forcedisp>` (positions in Å, forces
in eV/Å), converting units as needed:

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Converter
     - Reads
   * - ``read_outcar.x``
     - A VASP file named exactly ``OUTCAR``, in the current directory.
   * - ``read_qe.x``
     - A Quantum Espresso (PWSCF) output whose **filename it reads from
       standard input**: ``echo pw.out | read_qe.x``.

``FORCEDISP1`` is every snapshot's ``pos-forc.dat``, concatenated. Four scripts in
``FOCEX/utility`` do the looping for you and write ``FORCEDISP1`` in the directory they are run
from (anew each time) — pick the one that matches your situation:

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Script
     - Use it when
   * - ``runall.sh``
     - You run VASP yourself, serially, on one machine. It loops over
       ``poscar_*``, copies each to ``POSCAR``, runs VASP and converts the result. Edit the
       ``mpirun`` line for your setup.
   * - ``runall-slurm.sh``
     - You are on a Slurm cluster. This one covers **steps 1 and 2 together**:
       it runs ``sc_snaps.x``, submits a job array with one snapshot per task
       (each in its own ``000/``, ``001/``, … directory), and queues a dependent
       job that concatenates ``*/pos-forc.dat`` into ``FORCEDISP1``. Set
       ``ACCOUNT``, ``PARTITION`` and ``CORES`` at the top first, and have
       ``INCAR``, ``KPOINTS`` and ``POTCAR`` in place.
   * - ``xtract.sh``
     - The DFT runs are already done and the outputs sit in one directory as
       ``OUTCAR1``, ``OUTCAR2``, …
   * - ``process_dft.sh <dir>``
     - The DFT runs are already done and each output is an ``OUTCAR`` in its own
       subdirectory below ``<dir>``.

All four invoke ``read_outcar.x`` by name, so the ``DESTDIR`` you installed the
utilities into (``~/ALADYN/bin`` by default) must be on your ``PATH``.

For Quantum Espresso, with each snapshot's output ``pw.out`` in its own ``snap_*`` directory:

.. code-block:: bash

   rm -f FORCEDISP1
   for d in snap_*/ ; do
     ( cd "$d" && echo pw.out | read_qe.x )
     cat "$d"/pos-forc.dat >> FORCEDISP1
   done

.. note::

   The scripts include ``poscar_000``, the undisplaced cell, in both the DFT
   runs and ``FORCEDISP1``. Its block carries zero displacements and near-zero
   forces, so it contributes nothing to the fit — but it is a free check: if
   those residual forces are not small, the structure you built the supercell
   from was not properly relaxed.

The exact layout of the two files these steps produce is given below, for
reference or for when you generate them some other way.

.. _focex-poscar:

Format of ``POSCARi``
^^^^^^^^^^^^^^^^^^^^^

.. code-block:: text

   This line is a comment and ignored           <- line 1: free-form comment
    1.000000                                    <- scale factor (see note)
      17.1067694871620333    0.0000000000    0.0000000000    <- supercell vector 1
       0.0000000000   17.1067694871620333    0.0000000000    <- supercell vector 2
       0.0000000000    0.0000000000   17.1067694871620333    <- supercell vector 3
   Ge                                           <- element names (optional, see note)
     216                                        <- number of atoms of each type (one integer per type)
   Direct                                       <- "Direct"/"D" or "Cartesian"/"C"
       0.0000000000    0.0000000000    0.0000000000
       0.0000000000    0.0000000000    0.3333333333
       ...                                      <- one line per atom

Notes:

* **The element-name line is optional.** Both the modern VASP-5 layout shown
  above and the older VASP-4 one, in which the atom counts follow the third
  lattice vector directly, are accepted: FOCEX reads the line after the lattice
  vectors and, if it cannot be parsed as integers, takes it as the element names
  and reads the counts from the next line. Files written by ``sc_snaps.x`` and
  by VASP itself can therefore be used unchanged.
* The counts line must contain ``natom_type`` integers, in the same order as the
  types declared in ``structure.params``.
* The scale factor multiplies the three lattice vectors (and Cartesian atomic
  positions). A *negative* value is interpreted, as in VASP, as minus the
  volume of the cell.
* A ``Selective dynamics`` line before the coordinate flag is tolerated.
* Extra columns after the three coordinates (element labels, velocities) are
  ignored.
* FOCEX checks that the volume per atom of the supercell matches that of the
  primitive cell declared in ``structure.params`` and stops if they differ.

.. _focex-forcedisp:

Format of ``FORCEDISPi``
^^^^^^^^^^^^^^^^^^^^^^^^

Each snapshot is one block. Two block formats are recognised; a file may not
mix them.

**Format A — "POSITION" (recommended).** This is what ``read_outcar.x`` and
``read_qe.x`` write. Positions are absolute Cartesian coordinates in Å, forces
in eV/Å:

.. code-block:: text

   # POSITION (Ang)     TOTAL FORCE (eV/Ang)         <- must contain the word POSITION
        1       -289.18629538 =t, Etot(eV)           <- snapshot index, total energy (eV)
     2.89296000   0.00000000   2.88142999   -0.11758300  -0.00000000  -0.00000000
     2.88142999   0.00000000   8.64428999    0.00049600  -0.00000000  -0.00000000
     ...                                             <- exactly N_sc lines, in POSCARi order
        2       -289.1953     =t, Etot(eV)           <- snapshot index, total energy (eV)
     2.89396000   0.00400000   2.88342999   -0.11758300  -0.00000000  -0.00000000
     2.85142999   0.02000000   8.67428999    0.00049600  -0.00000000  -0.00000000
     ...                                             <- exactly N_sc lines, in POSCARi order

The first line of a block is recognised by the word ``POSITION``; the second
line must contain an integer followed by the total energy of that snapshot in
eV; then come exactly :math:`N_{sc}` lines of ``x y z Fx Fy Fz``. The atoms must
appear in the same order as in ``POSCARi``. FOCEX subtracts the equilibrium
positions itself and folds the resulting displacement back into the supercell,
so wrapped/unwrapped coordinates are both fine.

**Format B — "vasprun".** Used by the shipped Ge example. The header line must
contain the word ``vasprun`` and the substring ``(eV):`` followed by the energy;
the following :math:`N_{sc}` lines contain **displacements** (not absolute
positions) and forces:

.. code-block:: text

   # Filename: vasprun1.xml, Snapshot: 1, E_pot (eV): -1057.32911508
         0.0188971    0.0000000    0.0000000   -4.24665168E-03  0.0  0.0
         0.0000000    0.0000000    0.0000000    7.67997159E-06  ...
         ...

The displacements are multiplied internally by 0.529177 and the forces by
27.2116 before use (i.e. displacements are read in Bohr). Prefer format A for
new work: its units are unambiguous.

.. note::

   The energies do not enter the fit: FOCEX converts them to eV per primitive
   cell, subtracts the lowest value of the first file and writes them to the
   log. The energy column must still be present and parsable.

Checklist before running FOCEX
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

At the end of steps 1 and 2 the working directory must contain the two data
files, next to the five parameter files described in the next section:

.. code-block:: text

   POSCAR1            <- cp poscar_000 POSCAR1
   FORCEDISP1         <- the concatenated pos-forc.dat blocks
   structure.params   <- the five parameter files
   dielectric.params
   latdyn.params
   kpbs.params
   default.params

To fit with more than one supercell shape — recommended when you want cubic and
quartic terms — repeat steps 1 and 2 for each shape and name the results
``POSCAR2``/``FORCEDISP2``, ``POSCAR3``/``FORCEDISP3``, and so on.

.. _focex-inputs:

Input files
-----------

Five parameter files must be present in the run directory, next to
``POSCARi``/``FORCEDISPi``. All of them are read by list-directed (free-format)
Fortran ``read`` statements: **only the leading numbers of each line matter**,
and anything after them on the same line is treated as a comment. The *number
and order of the lines is fixed* — do not insert or delete lines.

.. _focex-structure-params:

``structure.params``
^^^^^^^^^^^^^^^^^^^^

The main input file: it describes the primitive cell, the range of the FCs and
the options of the fit.

.. code-block:: text

   1 1 1 90 90 90                 #  1  a,b,c,alpha,beta,gamma of the CONVENTIONAL cell
   0 0.5 0.5  0.5 0 0.5  0.5 0.5 0  # 2  primitive vectors in units of the conventional cell
   5.7022565                      #  3  scale factor multiplying a,b,c (Ang)
   1 1 1 0 0 0 0 0                #  4  include ranks 1...8 in the fit (0=no, 1=yes, 2=read)
   1 1 0 0                        #  5  itrans, irot, ihuang, enforce_inv
   0 300                          #  6  reserved: read and ignored
   1 .false.                      #  7  number of FORCEDISP/POSCAR file pairs, verbosity
   1                              #  8  number of atom types
   72.64                          #  9  mass of each type (uma)
   Ge                             # 10  name of each type
   2                              # 11  number of atoms in the primitive cell
   0 1 1 1 1 1 1                  # 12  fc2range, fc3flag fc4flag ... fc8flag
   11 11                          # 13  neighbor shells for rank 2, ONE PER ATOM of the prim. cell(if fc2range>0)
   3 3                            # 14  neighbor shells for rank 3
   0 0                            # 15  neighbor shells for rank 4
   0 0                            # 16  neighbor shells for rank 5
   0 0                            # 17  neighbor shells for rank 6
   0 0                            # 18  neighbor shells for rank 7
   0 0                            # 19  neighbor shells for rank 8
   1 1 0    0    0                # 20  atom 1: index, type, reduced coordinates (CONVENTIONAL units)
   2 1 0.25 0.25 0.25             # 21  atom 2: index, type, reduced coordinates

Line by line:

**1. Conventional cell** — ``a b c alpha beta gamma``: lengths, multiplied by
the scale factor of line 3, and angles in degrees. FOCEX builds its Cartesian
frame from them with :math:`\mathbf a` along :math:`x` and :math:`\mathbf b` in
the :math:`xy` plane.

``POSCARi`` and ``FORCEDISPi`` hold Cartesian vectors, so they must be in the
**same frame**. ``focex-agent.py`` (:ref:`focex-agent`) arranges this by rotating
the DFT cell into FOCEX's frame before any supercell is made. To keep the frame
of an existing DFT cell instead, use a unit cube as the "conventional" cell::

   1 1 1 90 90 90                 # 1
   a1x a1y a1z a2x a2y a2z a3x a3y a3z   # 2  Cartesian primitive vectors (A)
   1.0 1                          # 3  atomic coordinates in primitive units

Line 2 is then in Cartesian units and the atom lines are the fractional
coordinates of the DFT primitive cell. Otherwise the commensurability check
fails (see :ref:`focex-troubleshooting`).

**2. Primitive lattice** — nine numbers, read as three groups of three: the
Cartesian-free components of :math:`R_{01}, R_{02}, R_{03}` expressed in units
of the conventional cell vectors. For the FCC example above,
:math:`R_{01} = (0, a/2, a/2)`. Use ``1 0 0 0 1 0 0 0 1`` if your conventional
cell *is* the primitive cell.

**3. Scale factor and coordinate units** — ``scal [convcoord]``. ``scal``
multiplies the conventional cell of line 1. It must be consistent with
``POSCARi``: FOCEX compares the volume per atom of both cells and stops on a
mismatch. The optional integer ``convcoord`` sets the units of the atomic
positions (lines 20…): ``0`` (the default, also when it is omitted) for the
conventional vectors of line 1, any other value for the primitive vectors of
line 2.

**4. Ranks to include** — eight flags, for ranks 1 to 8:

  * ``0`` — this rank is excluded from the model;
  * ``1`` — this rank is fitted;
  * ``2`` — this rank is read, not fitted, from ``fcN.dat`` of an earlier run of the
    same crystal; that run's ``lat_fc.dat`` must be in the folder too (ranks 1–4). The
    read terms go to the right-hand side of the force and invariance equations, and
    the other ranks are fitted with them fixed. The clusters of a read rank are exactly
    those of its ``fcN.dat``: line 12 and the shell numbers of lines 13–19 do not apply
    to it, and no cluster is added or dropped (a cluster beyond this run's neighbour list
    stops the run: raise ``icutoff``, ``default.params`` line 3). Lines ``RDC_INIT``,
    ``RDC_REPORT`` and ``READ_FCS`` in the log report the clusters and terms read and
    matched. ``fcN.dat`` carries 8 digits, and the fitted ranks inherit that rounding.
    The read ranks are written out again with the fitted ones (same values).

  Rank 1 (the residual force :math:`\Pi`) should normally be included: it is
  zero only if the reference structure is exactly at its energy minimum.

**5. Invariance flags** — ``itrans irot ihuang enforce_inv``. The first three
are ``1`` to switch the constraint on, ``0`` off; ``enforce_inv`` selects how
the fit is solved and takes the values 0 to 5.

  * ``itrans`` — translational invariance (acoustic sum rule). Keep it on;
    without it the acoustic branches will not go to zero at :math:`\Gamma`.
  * ``irot`` — rotational invariance. Relates rank :math:`n` to rank
    :math:`n+1`; useful when several ranks are fitted together. When to switch it off: see the
    :doc:`faq`. There are no
    rank-1 rows: the torque of FC1 changes when an atom is replaced by its
    lattice image, so it is not an invariance of a crystal.
  * ``ihuang`` — Huang: makes sure the elastic tensor is symmetric; needed for
    low-symmetry crystals. For a stressed reference structure, give its stress
    in ``stress.params`` (see :ref:`below <focex-stress-params>`); without it, for an
    unrelaxed reference, set ``ihuang = 0`` (see the :doc:`faq`).
  * ``enforce_inv`` — how the fit is solved: ``0`` SVD of the stacked system (default),
    ``1`` fit inside the kernel of the invariances (exact), ``2`` the same with LASSO,
    ``3`` LASSO followed by a refit, ``4`` and ``5`` two variants of ``3`` that keep fewer
    force constants; see the explanation just below.

.. _focex-enforce-inv:

**Choosing enforce_inv**

``enforce_inv`` decides how the invariance relations are imposed and how the
force constants are solved for. The three settings solve genuinely different
problems.

.. list-table::
   :header-rows: 1
   :widths: 8 92

   * - Value
     - What it does
   * - ``0``
     - The invariance relations are appended as extra rows of the
       force-displacement system and the whole thing is solved by SVD. The
       invariances are then satisfied only in the least-squares sense, traded
       against the force rows. This is the default.
   * - ``1``
     - The force equations are fitted *subject to* the invariances, by working
       in the kernel of the constraint matrix. The invariances hold **exactly**.
       **Recommended.**
   * - ``2``
     - As ``1``, but the reduced problem is solved by LASSO, which also decides
       which force constants the data actually supports. See below.
   * - ``3``
     - As ``2``, followed by a least-squares refit of the selected force
       constants under the same invariances. Use it when the forces are accurate.
   * - ``4``
     - As ``3``, then repeated with a penalty that is weaker on the large force
       constants and stronger on the small ones (reweighted LASSO). Smaller model.
   * - ``5``
     - As ``3`` with the penalty :math:`\lambda\sum_j\sqrt{|z_j|+e_j}` instead of
       :math:`\lambda\sum_j|z_j|`. Smaller model; the slowest of the three.

**Which value to use.** ``1`` (see the :doc:`faq` for why, and for what ``2`` and ``3`` do).

**How ``1`` works.** The invariance relations are linear, so the force
constants that satisfy them all form an affine subspace. If ``K`` is an
orthonormal basis of the kernel of the constraint matrix and :math:`x_p` is one
solution of the relations, then writing :math:`x = x_p + K y` satisfies every
invariance identically, whatever :math:`y` is. :math:`x_p = 0` unless the
reference structure is stressed (Huang rows with a right-hand side). FOCEX then fits the free parameters :math:`y`, and recovers all
the force constants from :math:`x = x_p + K y`. ``K`` is the elimination of the
dependent force constants written in a well-conditioned basis, so no separate
back-substitution step is needed.

The number of free parameters is the dimension of that kernel, which is printed
in the log as ``Kernel of A, ... is of dimension``. It can be much smaller than
the number of force constants: for a 122-parameter MoTe2 model with all three
invariances on, 87 of the relations are independent and only 35 free parameters
remain. If that number is very small, the invariances are over-determining your
model, and the fit will be poor no matter how good the data — increase the
range, or switch some of ``irot``/``ihuang`` off.

.. _focex-lasso:

**enforce_inv = 2 and 3: selecting the force constants by LASSO**

FOCEX minimises

.. math::
   \frac{1}{2N}\, \| A x - b \|^2 \;+\; \lambda \sum_j w_j \, |x_j|
   \qquad \text{with all invariance relations exact},

over the irreducible force constants :math:`x` themselves, so the :math:`L_1`
term makes the force constants sparse. :math:`w_j` is the rms of column
:math:`j` of :math:`A`, so the penalty does not depend on the units of each
rank. The selected terms are those with :math:`|w_j x_j|` above
:math:`10^{-8}` of the largest.

* ``2`` returns the LASSO solution. Its values are shrunk towards zero.
* ``3`` refits the selected terms by least squares under the same invariances,
  which removes the shrinkage.
* ``4`` starts from the result of ``3`` and repeats it (``default.params`` line 9 times, default 3;
  it stops earlier when the selection no longer changes). In each round the penalty of term *j* is
  multiplied by :math:`v_j = 1/\sqrt{|z_j| + e_j}`, scaled to mean 1: :math:`z_j` is the force
  constant of the previous round in the LASSO's units (force constant times the rms of its column),
  and :math:`e_j` its standard error in a least-squares fit of the same data (written to
  ``svd-rwls.dat``), not smaller than the noise of the forces (the residual of that fit, at least
  the force error of ``default.params`` line 2) divided by :math:`\sqrt{m}`, *m* force rows.
  Each round has its own cross-validation and refit; the log lists, per round, the number selected,
  added and dropped.
* ``5`` minimises the forces' misfit plus :math:`\lambda\sum_j\sqrt{|z_j|+e_j}` (same
  :math:`z_j`, :math:`e_j`; least-squares fit in ``svd-mmls.dat``), followed by the refit. This
  penalty is not convex. It is minimised by a sequence of weighted LASSO fits, each lowering it,
  until it changes by less than :math:`10^{-9}` (at most 200 fits per :math:`\lambda`), starting
  from the least-squares fit at the smallest :math:`\lambda` and going up the grid. All 40 values
  of the grid are computed, in every fold, which is why it is slow.

``4`` and ``5`` are meant to give a smaller model than ``3`` of the same or better accuracy. Test
(2026-12-18) on an exact pair model of monoclinic HfO\ :sub:`2` (48 atoms, ranks 1–4, 1449 force
constants of which 582 are non-zero; translational and Huang invariances; 1 % noise on the forces;
errors measured on six snapshots not used in the fit):

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * - 6 snapshots fitted (864 rows, 464 free parameters)
     - free parameters kept
     - force error (%)
     - time (s)
   * - ``1`` (least squares)
     - 464
     - 1.25
     -
   * - ``3``
     - 255
     - 0.83
     - 154
   * - ``4``
     - 148
     - 0.69
     - 246
   * - ``5``
     - 161
     - 0.65
     - 1000
   * - least squares on the 582 true terms
     - 189
     - 0.58
     -

Of the force constants larger than three times their standard error (in the least-squares fit on
the true terms), ``5`` dropped none, ``3`` one of rank 1, ``4`` that one and two of rank 3. Times
are for 3 threads. With two snapshots (288 rows, fewer than
the free parameters) no LASSO setting recovered the model: the force error stayed at that of
least squares (5–6 %), and ``4``, ``5`` only made the model smaller.

**Which of the two.** ``5`` is recommended. It minimises one stated function, the misfit plus
:math:`\lambda\sum_j\sqrt{|z_j|+e_j}`, with a single cross-validated :math:`\lambda`, and every
step lowers that function. ``4`` is a shortened form of the same idea: each round chooses its own
:math:`\lambda` and rescales the weights, so no single function is minimised and the result
depends on the number of rounds. Both use the same :math:`e_j`, and since the penalty of ``5`` is
not convex its result depends on the starting point (the least-squares fit). In the test above
the two performed alike, ``5`` slightly better at four times the run time: use ``4`` when ``5``
is too slow.

**Choosing** :math:`\lambda`. FOCEX takes it by five-fold cross-validation on
the force rows: for each :math:`\lambda` it fits on four fifths of the rows and
measures the error on the fifth. The grid has 40 values, from the smallest
:math:`\lambda` that zeroes every term down to :math:`10^{-4}` of it. The
cross-validation error is computed first on every fourth value (and the last),
then on the values between the two neighbours of the smallest error found; the
:math:`\lambda` with the smallest error among those is taken. The fit on all
rows is done only at that :math:`\lambda`. While the minimum lies at the end of
the grid, the grid is extended by two decades at a time, down to
:math:`10^{-8}` (the log says ``grid extended``). The values computed are
written to ``lasso.dat``, together with the one-standard-error :math:`\lambda`
(the largest whose error is within one standard error of the minimum: sparser,
but on the noisy test models below it lost more true terms). The log reports
``LASSO: force constants selected=``.

With ``default.params`` line 6 = 1 (noise test) :math:`\lambda` is found by
bisection on the fits to all rows; the cross-validation runs only if no
:math:`\lambda` of the grid passes.

Environment switches: ``FOCEX_LASSO_GRID=full`` computes every :math:`\lambda`
of the grid (and, for the noise test, scans from the top); ``FOCEX_LASSO_1SE=1`` takes the one-standard-error
:math:`\lambda`. On AlAs and on the exact models below, the coarse grid chose the
same :math:`\lambda` as the full one (AlAs: 86 instead of 226 solves).

**Test on exact data.** On a model whose force constants of ranks 1–4 are known
exactly (CaF\ :sub:`2`, wurtzite ZnO; 100 snapshots, 1499 and 1927 unknowns;
``FOCEX/REFERENCE/exact_model``):

* ``3`` selected exactly the true non-zero terms and reproduced the force
  constants to the 7 written digits.
* ``2`` lost no true term, but kept 17 (CaF\ :sub:`2`) and 40 (ZnO) zero ones
  and was off by up to 4 × 10\ :sup:`-4` relative in FC4.

With noisy forces, on the same models cut after the cubic term (ranks 1–3,
Gaussian noise of 0.003 and 0.03 eV/Å on every force component), ``3`` lost no
FC2 and 2 (CaF\ :sub:`2`) or 8 (ZnO) of the true FC3 at 0.003 eV/Å, and 2 FC2
and 17 or 56 FC3 at 0.03 eV/Å.

**Following a LASSO run.** Each :math:`\lambda` and fold is a separate
interior-point solve, so a large fit makes several hundred of them. The run
reports its progress as it goes; the output is flushed, so it can be read while
the run is going. On the screen:

* the setup steps with their wall times (``LASSO timing: ...``) and one line
  ``LASSO progress: rows ..., FCs ..., kernel ...``;
* one line per solve: ``LASSO fold f/n`` (or ``all rows`` for the final pass),
  ``lam k/n``, :math:`\lambda/\lambda_{max}`, the interior-point iterations, the
  final duality gap, whether it converged, the number of terms selected, the
  seconds of the solve and of its refit, the time elapsed and an estimate of
  the hours ``left``;
* after the first solve that needs iterations, one ``LASSO progress: estimate``
  line for the whole grid. Smaller :math:`\lambda` usually need more
  iterations, and a grid extension adds another pass, so treat it as a lower
  bound;
* ``LASSO progress: CV done`` with the selected ``k``, and ``LASSO progress:
  done``.

``lasso_progress.dat`` has one line per interior-point iteration, which shows
whether a solve is converging or stalling. See the output files below.

The interior-point solves, the Gram matrices of the folds and the refits run on
``FOCEX_NUM_THREADS`` OpenMP threads, like the SVDs.

.. tip::

   If nearly all force constants are selected, the data already determines
   your model, and ``enforce_inv = 0`` or ``1`` does the same job more cheaply.

**6. Reserved** — the line must be present, but FOCEX skips it whatever it holds
(``0 300`` in the files the tools write). It used to switch on a Boltzmann weighting
of the snapshots, which was removed: snapshots sampled at a temperature already carry
their thermal weight. All snapshots have the same weight.

**7. Data files and verbosity** — ``fdfiles verbose``. ``fdfiles`` is the number
of supercell shapes, i.e. of ``POSCARi``/``FORCEDISPi`` *pairs*
(``i = 1 … fdfiles``); it must be a single digit. ``verbose`` is a Fortran
logical (``.true.``/``.false.``); ``.true.`` writes the fit matrices to
``amatrx.dat`` and adds per-snapshot dumps to the log — very large files, use it
only for debugging.

**8–10. Atom types** — the number of distinct elements, then their masses (uma)
and names, in the *same order as the atom counts in* ``POSCARi``.

**11. Atoms in the primitive cell** — the *total* number of atoms in the
primitive cell (not per type).

**12.** ``fc2range fc3flag … fc8flag``. ``fc2range`` — how the range of the harmonic FCs is chosen:

  * ``0`` — automatic: the range is the largest sphere that fits in the
    Wigner-Seitz cell of the biggest supercell provided, and the shell counts on
    line 13 are overwritten accordingly. This is the safe default.
  * ``1`` — use the shell counts of line 13; any shell reaching beyond the
    supercell is still discarded, with a warning in the log.

  ``fc3flag fc4flag … fc8flag`` (optional, one per rank 3 … 8; a missing flag means ``0``) —
  how the range of the anharmonic FCs of that rank is chosen (fitted ranks only; a rank read
  with ``include_fc = 2`` takes its clusters from its ``fcN.dat``):

  * ``0`` (default) — a cluster is kept if every pair in it is a kept FC2 pair, and one of
    these holds:

    - all its pairs are within the shells of lines 14–19;
    - it has only 2 distinct atoms (Φ_iij, Φ_iiij, Φ_iijj);
    - its distinct atoms lie on one line.

    The two-body and collinear terms then reach as far as FC2. The number of
    unknowns grows a lot; see ``clusters<rank>.dat`` and the fit diagnostics at the end of
    the run (with few snapshots LASSO, ``enforce_inv = 3``, is then usually needed).
  * ``1`` — a cluster is kept if all its pairs are within the shells of lines 14–19 (the
    only rule, and the default, before November 2026).

  Example: ``0`` alone takes the FC2 range from the supercell and lets the two-body and
  collinear terms of every anharmonic rank reach as far; ``0 0 1`` does that for FC3 only, while
  FC4 … FC8 follow their shells; ``0 1 1 1 1 1 1`` reproduces runs made before the change.

**13–19. Neighbor shells** — one line per rank (2 … 8), each containing
``natom_prim_cell`` integers: how many neighbor shells around each atom of the
primitive cell are included for that rank. ``0`` means "no FC of this rank on
this atom". Ranks whose flag on line 4 is ``0`` are ignored, but their line must
still be present. The radius of each shell is listed in the log file and in
``pairs.dat``, so you can convert shells to Å after a first run. ``shell-optimizer DIR`` chooses
them for you: it puts the cutoffs at large gaps between shells, runs FOCEX for increasing ranges
and reports a converged choice (see the :doc:`faq`).

**20…** — one line per atom of the primitive cell: ``index type x y z``, where
the index must run 1, 2, 3 … in order, ``type`` refers to lines 8–10, and
``x y z`` are reduced coordinates in units of the **conventional** cell
vectors if ``convcoord = 0`` (line 3, the default), or of the **primitive**
vectors otherwise.

.. tip::

   Convergence with respect to range is the main physical approximation in
   FOCEX. Increase the number of harmonic shells until the phonon dispersion
   stops changing, and check that the cubic/quartic shells you request are
   really sampled by your supercell — one shell for rank 4 and two or three for
   rank 3 is a common, economical starting point.

``dielectric.params``
^^^^^^^^^^^^^^^^^^^^^

Long-range electrostatics. Required even for non-polar crystals, in which case
only the first line matters.

.. code-block:: text

   0                                    # born_flag (0 to exclude NA corrections)
   15.842   0.000   0.000               # dielectric tensor epsilon (3 lines)
    0.000  16.455   0.000
    0.000   0.000  16.638
   0 0 0                                # Born effective charge tensor of atom 1 (3 lines)
   0 0 0
   0 0 0
   0 0 0                                # Born effective charge tensor of atom 2
   0 0 0
   0 0 0

* ``born_flag = 0`` — Born charges are ignored (correct for non-polar crystals
  such as Si, Ge, and the simplest choice to start with ; no LO-TO splitting).
* ``born_flag = 1`` — nothing is subtracted from the DFT forces, but the
  non-analytical (Parlinski) term is added to the dynamical matrix. For testing only.
* ``born_flag = 2`` — the Ewald force is subtracted from the input forces before
  the fit, so that the fitted FCs are purely short-ranged, and the
  non-analytical term is added back when the dynamical matrix is built. This is
  the recommended setting for polar materials. The subtracted force is that of point charges
  with strength tr(Z_i Z_j^T)/3 (Ewald sum, screened by epsilon), with its harmonic part replaced by the
  Coulomb dipole term Z_i T Z_j^T, so that what is subtracted at small displacements equals
  what is added back. The rotational and Huang invariance rows then apply to the sum of the
  short-range and Coulomb parts: their right-hand sides carry the Coulomb contribution.
* ``born_flag`` larger than 2 — not recommended (development variants of the subtraction scheme);
  FOCEX and THERMACOND print a WARNING. Use 0 for non-polar and 2 for polar crystals.

There must be exactly ``natom_prim_cell`` Born-charge blocks, in the order in
which the atoms are declared in ``structure.params``. The acoustic sum rule is
imposed on the charges automatically (the excess is spread equally over the
atoms), and the ASR-corrected values are echoed to the log.

Since 9.0 FOCEX checks the tensors against the space group: for every operation
:math:`\{R|t\}` taking atom :math:`k` to atom :math:`k'`,
:math:`Z^*(k') = R\,Z^*(k)\,R^T` (including the site symmetry, :math:`k'=k`) and
:math:`\epsilon = R\,\epsilon\,R^T`. A deviation above 5 % of the largest element
stops the run; then FOCEX tries every reassignment of the blocks among atoms of
the same species, and if one obeys the symmetry it prints that order (and the
equivalent atom order for ``structure.params``) and writes
``dielectric.params.symmetric``. Smaller deviations (DFT tensors not quite
symmetric) give a warning, and the tensors are replaced by their group average.

``latdyn.params``
^^^^^^^^^^^^^^^^^

Brillouin-zone sampling and thermodynamics. The file is shared with THERMACOND:
FOCEX reads lines 1–7, and lines 8–13 are THERMACOND's job control
(:ref:`thermacond-latdyn`). The template in ``FOCEX/latdyn.params`` has all 13.

.. code-block:: text

   12 12 12          # 1  k-mesh (n1,n2,n3) for BZ integrations
   0 0 0  1 0 0      # 2  shift of the mesh (fractions of a mesh step); normal direction
   300 350.0         # 3  number of frequency points for the DOS; omega_max (1/cm)
   10 30             # 4  Gaussian broadening of the DOS (1/cm); eta (THERMACOND)
   .False.           # 5  verbosity (THERMACOND; FOCEX uses structure.params line 7)
   0 900 31          # 6  Tmin, Tmax (K); number of temperatures (THERMACOND)
   0                 # 7  0 = quantum (Bose-Einstein), 1 = classical occupations
   0                 # 8-13: THERMACOND only
   ...

Line 2 contains **six** numbers: the three components of the mesh shift followed
by the three components of a unit vector used as the surface normal for the
mode-counting/conductance and optical outputs. A missing normal is
the most common cause of a crash in this file.

FOCEX's temperature loop runs from ``Tmin`` to ``Tmax`` with a step of 2 K below
40 K, 5 K below 150 K and 50 K above (about 30 temperatures for 0–900 K); the
third number on line 6 is used only by THERMACOND.

``kpbs.params``
^^^^^^^^^^^^^^^

The k-point path for the phonon band structure.

.. code-block:: text

   0             # 1  units: 0 = reduced coordinates of the CONVENTIONAL reciprocal cell,
                 #           1 = reduced coordinates of the PRIMITIVE reciprocal cell
   40            # 2  number of k-points along each segment
   7             # 3  number of segments (directions)
   X 0    1    1        # name and coordinates of the start of segment 1
   K 0    0.75 0.75     # end of segment 1 / start of segment 2
   G 0    0.   0.0001   # ...
   X 1    0    0
   L 0.5  0.5  0.5
   W 0.   0.5  1
   U 0.25 0.25 1
   G 0    0.   0.0001   # end of segment 7

There must be exactly ``number of segments + 1`` k-point lines: the path is
continuous, and each line is both the end of one segment and the start of the
next. The label is a short string used for the tick marks in ``KTICS.BS`` file used for plotting.

.. tip::

   Give :math:`\Gamma` a tiny offset (``0 0 0.0001``) as in the example above.
   Exactly at :math:`q = 0` the non-analytical term of a polar crystal is
   direction-dependent and undefined, and degeneracies make band sorting
   ambiguous.

``default.params``
^^^^^^^^^^^^^^^^^^

Four numerical thresholds and two optional switches, one per line; only the first number of a
line is read, the rest is a comment saying what the number means. **A zero means "use the built-in
default"**, given in that comment, so in practice you copy this file unchanged
(``FOCEX/default.params``).

.. code-block:: text

   0      tolerance (Ang): coordinates closer than this are equal, for the symmetry search (0 = default 1d-4)
   0      force error: expected noise of the forces; its square is the SVD cutoff (0 = default 1d-5)
   0      icutoff: range of the neighbour search (0 = default 6)
   0      margin: FCs smaller than this are not written to the fcN.dat files (0 = default 1d-6)
   0      relax the reference with the fitted FCs: 1 = yes, 0 = no (default 0)
   0      LASSO (enforce_inv=2,3) lambda: 1 = noise test, 0 = smallest cross-validation error (default 0)
   0      LASSO L2 (ridge) prior term: 1 = add it, 0 = no (default 0)
   0      p/m above which LASSO (enforce_inv=3) is recommended (0 = default 0.3)
   0      enforce_inv=4: number of reweighted rounds, 1 to 10 (0 = default 3)
   0      snapshots with rms force error above this x the median are removed, fit redone once (0 = default 4, negative = off)

They are:

* **tolerance** (default :math:`10^{-4}` Å) — two coordinates closer than this
  are considered equal when identifying symmetry-equivalent atoms. Increase it
  if a slightly distorted or loosely converged structure makes FOCEX miss
  symmetry operations.
* **force error** (default :math:`10^{-5}`) — the expected noise of the DFT forces (eV/Å),
  which sets the SVD cutoff. You rarely need to change it: FOCEX compares it with the noise
  it measures in the fit and with gaps in the singular values, raises the cutoff when that is
  needed and safe, and says so on the screen and in the log (``cut moved``, ``refit``).
* **cutoff** (default 6) — how many cells away neighbors are searched for; it
  sets the size of the internal ``atompos`` list.
* **margin** (default :math:`10^{-6}`) — FCs smaller than this are not written
  to the ``fcN.dat`` files.

Optional **lines 6 and 7** matter only for LASSO (``enforce_inv = 2`` to ``5``). Line 6 = ``1``: FOCEX
keeps as few force constants as the noise in your forces allows (otherwise it uses
cross-validation). Line 7 = ``1``: adds a mild ridge penalty; experimental. Both are explained in
the technical notes.

Optional **line 8** (absent or 0: 0.3) is the ratio *p/m* of free parameters to force rows above
which the :ref:`fit diagnostics <fit-diagnostics>` warn that LASSO (``enforce_inv = 3``) may be
needed. It is only a warning: the fit is never changed; choose LASSO yourself with ``enforce_inv``.
Any other value is used as given; one outside [0.01, 1] is flagged in the log.

Optional **line 9** (read only if line 8 is there; absent, 0 or outside 1–10: 3) is the number of
reweighted rounds of ``enforce_inv = 4``.

Optional **line 10** (read only if line 9 is there; absent or 0: 4; negative: off; a value outside
(1, 100]: 4) is the factor of the :ref:`elimination of "bad" snapshots <bad-snapshots>`.

An optional **line 5** (absent or 0: off) relaxes the reference structure with the fitted force
constants (since 2026-11-02): ``1`` on that line.

FOCEX then minimizes the energy of the fitted Taylor expansion with respect to a homogeneous strain
:math:`\eta` and the internal displacements :math:`u^0` (static displacement
:math:`S = \eta (R+\tau) + u^0`, as in the ALATDYN paper and SCOP8), starting from the residual forces
(FC1) and the reference stress of ``stress.params`` (without that file: estimated from FC1). A net force
cannot be relaxed (it would translate the crystal): before relaxing, the average force per atom is
subtracted from FC1, so that :math:`\sum_\tau \Pi_\tau = 0` (already exact with ``enforce_inv`` 1-3; with
0 the fitted sum is printed in the log). The force
constants are re-expanded about the relaxed structure, :math:`\Phi' = \Phi + \Psi S + \chi S S/2`,
:math:`\Psi' = \Psi + \chi S`, :math:`\Pi' \approx 0`, and everything after the fit (phonons,
elastic constants, Grüneisen parameters, QHA, ``fcN.dat``) uses the relaxed structure and these FCs;
``stress.params`` is then taken as zero. With ``born_flag = 2`` and Born charges proportional to the
identity (:math:`Z^* = z\,\mathbb{1}`), the energy is the Taylor expansion of the fitted short-range FCs plus the
full Ewald energy of the charges at the deformed cell and positions (the Coulomb model the fit subtracts);
strain and :math:`u^0` are found together by Broyden's method. With anisotropic :math:`Z^*` the Coulomb FCs
:math:`\Phi_C` (at zero macroscopic field) are added to second order only (warning in the log). To relax
again without refitting, put the ``fcN_unrelaxed.dat`` and ``lat_fc_unrelaxed.dat`` of the earlier run in a
new folder as ``fcN.dat`` and ``lat_fc.dat`` and set ``include_fc = 2`` for every fitted rank (line 4):
FOCEX then reads the FCs, skips the fit (``FORCEDISP`` is not read) and relaxes. The fit of the unrelaxed reference is kept in
``fcN_unrelaxed.dat``, ``fcN_irr_unrelaxed.dat`` and ``lat_fc_unrelaxed.dat``; the relaxed cell and
positions are written to ``POSCAR_relaxed``; the log lines start with ``RELAX_REFERENCE``. It needs FC3
(and FC4 for :math:`\Psi'`) to change the FCs. The Born charges and dielectric tensor are not changed.

.. _focex-stress-params:

``stress.params`` (optional)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The stress of the reference structure, 3 lines of 3 numbers in GPa,
:math:`\sigma = (1/V)\, \partial E/\partial \eta` (tensile positive). VASP prints
:math:`-\sigma` in kbar (positive when the cell wants to expand; ``in kB`` line of OUTCAR, order
XX YY ZZ XY YZ ZX, full tensor only with ``ISIF`` :math:`\ge` 2), so the file holds minus those values
divided by 10; ``focex-agent`` writes it this way. It enters the elastic constants (:doc:`theory`,
elastic constants) and the Huang rows, which for a stressed reference read
:math:`S_{\alpha\beta\gamma\delta} - S_{\gamma\delta\alpha\beta} =
-2\Omega(\delta_{\alpha\beta}\sigma_{\gamma\delta} -
\delta_{\gamma\delta}\sigma_{\alpha\beta})`, with :math:`\Omega` the volume of
the primitive cell. Without the file the stress is taken as zero. The log
prints the stress used either way; it is averaged over the point group (the change is
logged). Give it when the reference is not relaxed and ``ihuang = 1``.

Running FOCEX
-------------

FOCEX takes no command-line argument and reads no standard input: put all the
input files in one directory, ``cd`` into it and run the binary.

.. code-block:: bash

   cd my_material
   ls
   # default.params  dielectric.params  kpbs.params  latdyn.params
   # structure.params  POSCAR1  FORCEDISP1
   ~/ALADYN/bin/focex-10.1.x | tee focex.out

The run is serial and memory-bound: the largest array is the fit matrix, of
size (number of force components + constraints) × (number of independent FCs).
The Ge example builds a 23 441 × 173 matrix and needs a few minutes and well
under 1 GB.

.. _focex-logname:

The log file name
^^^^^^^^^^^^^^^^^

The log file records the settings of the run in its own name, so that runs with
different ranges or options do not overwrite each other:

.. code-block:: text

   log 1 df B00 _ 00_03_0 _ tr00 .dat
       |  |   |     |         |
       |  |   |     |         +-- imposed invariances: t=transl, r=rot, h=Huang, E=enforced
       |  |   |     +------------ shells used for ranks 2, 3 and 4 (00 = default/not fitted)
       |  |   +------------------ B + born_flag
       |  +---------------------- df = default FC2 range, rd = range read from structure.params
       +------------------------- number of FORCEDISP files

Output files
------------

Force constants
^^^^^^^^^^^^^^^

``fcN_irr.dat`` (N = 1…4)
    The **irreducible** (independent) force constants of rank N — the actual
    output of the fit. Everything else can be regenerated from these by
    symmetry.

``fcN.dat`` (N = 1…4)
    The **full** set of force constants of rank N, i.e. every symmetry-related
    term reconstructed from the irreducible ones. This is the file consumed by
    ``THERMACOND``, ``SCOP8`` and ``ANFOMOD``. Terms smaller than the margin
    (``default.params`` line 4) are left out, except that a group none of whose terms
    reaches it is still listed by its largest term, so that a run reading the file
    (``include_fc = 2``) rebuilds every group. The header line also records the margin,
    ``fc2range``, the rank's flag of line 12 and its shells.

Units are eV/Å\ :sup:`N`: eV/Å for rank 1, eV/Å² for the harmonic FCs, eV/Å³ for
the cubic ones and eV/Å⁴ for the quartic ones.

Both files use the same layout (``fcN.dat`` has one extra header line). A line
of ``fc2_irr.dat`` looks like this:

.. code-block:: text

   # RANK   2  tensors :term,group,(iatom,ixyz)_2 d^nU/dx_{i,alpha}^n
        1     1      1 1      2 1    -2.853242    2.4691   2  0  0  0  -0.2500 -0.2500 -0.2500

and its fields are, from left to right:

#. index of the term inside its group;
#. index of the group — a group is a set of FCs related to each other by
   symmetry, with one or a few independent members;
#. ``rank`` pairs of (atom index, Cartesian direction), here ``1 1`` and
   ``2 1``, i.e. :math:`\Phi^{xx}` between atom 1 and atom 2. The direction is
   1 = x, 2 = y, 3 = z; the atom indices refer to the neighbor list written in
   ``lat_fc.dat``;
#. the value of the force constant;
#. the pair distance :math:`|r_i - r_j|` in Å (rank 2 only; zero for the other
   ranks);
#. for atoms 2 … rank, the quadruplet :math:`(\tau, n_1, n_2, n_3)` giving the
   atom's index in the primitive cell and the cell it belongs to, in units of
   the primitive translation vectors;
#. rank 2 only: the three components of :math:`r_i - r_j` in units of the
   conventional cell vectors.

``lat_fc.dat``
    The structural information that goes with the FCs: primitive translation
    vectors (since 23 October 2026 each line also carries the conventional vector in
    columns 4-6; readers that take three numbers are unaffected), atoms of the primitive cell, which ranks were included, the shell
    counts actually used, the number of groups and terms per rank, and the
    Cartesian coordinates of every neighbor atom referred to by the ``fcN.dat``
    files. **The other ALATDYN codes read this file together with the**
    ``fcN.dat`` **files.** ``lat0_fc.dat`` is the same information before the
    range of FC2 is trimmed to the supercell.

``trace_fc.dat``
    Three blocks (gnuplot ``index`` 0, 1, 2). Block 0: the trace of the harmonic
    FC tensor for every pair, versus pair distance — the quickest way to see how
    fast the harmonic interaction decays and whether your range is sufficient.
    Block 1: for every triplet (i, j, k), the norm
    :math:`\|\Psi\| = (\sum_{abc} \Psi_{abc}^2)^{1/2}` (eV/Å³) against the largest
    of its three pair distances (column 5; norm in column 6, number of distinct
    atoms in column 8). Block 2: the same for every quadruplet (eV/Å⁴), plus the
    isotropic part :math:`\sum_{ab}(\chi_{aabb}+\chi_{abab}+\chi_{abba})/3`
    (column 7, signed; 5 times the average of :math:`\chi(n,n,n,n)` over
    directions :math:`n`). Both are invariant under rotations, so
    symmetry-equivalent clusters have the same values; triplets and quadruplets
    that differ only in the order of the last atoms are listed once. Blocks 1, 2
    are empty when FC3, FC4 are not included. Plot them with ``fcs.plt``.

``bond_fci.dat``, ``springs1.dat``, ``springs2.dat``, ``pairs.dat``
    The pairs connected by FC2, and the shell radii and their multiplicities,
    for inspection and plotting.

.. _focex-fc2-disorder:

FC2 disorder
^^^^^^^^^^^^

``fc2_disorder.dat``
    Written at every fit of FC2: an estimate of the static disorder of the FC2 from the residual of the fit,
    in THERMACOND's disorder-pattern format (:ref:`tc-disorder`), for the phonon scattering it causes. Model:
    every FC2 bond carries an independent central-spring fluctuation dk n n^T (n the bond direction), with a
    variance s2 common to the bonds of one symmetry class (an orbit of bonds). The squared residuals of the
    force rows are fitted by non-negative least squares to

    .. code-block:: text

       <R_ia^2> = sum_c s2(c) X_c(ia) + s0 + c4 Y(ia)
       X_c(ia) = sum over the bonds b of atom i in class c of (n_b.(u_j - u_i))^2 n_b,a^2
       Y(ia)   = sum over all bonds b of atom i of (n_b.(u_j - u_i))^4 n_b,a^2

    s0 takes up the noise that does not depend on the displacements, c4 part of the missing
    anharmonicity. The header comments list s2, its standard error and the rms of dk per class, and the
    shares of the residual given to disorder, noise and anharmonicity. Then one pattern per bond, weight 1,
    elements -sqrt(s2) n_a n_b. Everything in the residual that grows like u^2 is taken as disorder: in
    general the scattering computed from it is an upper bound; it is the physical value when the disorder
    is real (for example spin-dependent force constants sampled by disordered-local-moment snapshots). To
    check that the residual is not missing anharmonicity, refit with a higher rank (FC4) and compare.
    Test (Ge example, random nearest-neighbour springs of rms 1 eV/A^2 added to the forces): rms 0.94
    recovered (36 snapshots, about 144 random draws), the other classes near zero; clean Ge gives 0.002.

Phonons and thermodynamics
^^^^^^^^^^^^^^^^^^^^^^^^^^

``bs_freq.dat``
    Band structure along the ``kpbs.params`` path: ``nk, nb, dk, k(3),
    frequency (1/cm), velocity(3) (km/s), |velocity|``, one line per (k-point,
    band). Bands are connected from one k-point to the next by the largest total
    eigenvector overlap (degenerate eigenvectors first rotated to match the previous
    point; no connection across more than 5 times the average level spacing). The
    frequencies are those at the k printed; the eigenvectors and velocities are taken a
    small fixed step away (3e-4 of the reciprocal-cell size), which separates degenerate
    bands. :math:`\Gamma` is the limit along the path segment it belongs to, so at
    :math:`\Gamma` of a polar crystal the LO branches jump, as they should; the three
    rigid translations there are exactly 0. The velocities are Hellmann-Feynman,
    :math:`\langle e|\partial D/\partial {\bf k}|e\rangle/2\omega`, except within 3 % of the
    reciprocal-cell size of :math:`\Gamma`, where they are the finite difference of the
    frequency along the line through :math:`\Gamma`, times the unit vector of that line: at
    :math:`\Gamma` (and at a path point closer to it than the step above, such as a
    ``kpbs.params`` entry ``0 0 0.0001``) along the path segment, which gives the sound
    velocities of that direction for the acoustic branches; next to :math:`\Gamma` along
    :math:`{\bf k}` itself. The reason is the non-analytic term of a polar crystal: the
    frequency of an infrared-active mode at :math:`\Gamma` depends on the direction of
    :math:`{\bf k}`, so its gradient across :math:`{\bf k}` grows like :math:`1/k`, and only the
    derivative along a line through :math:`\Gamma` has a limit. ``FOCEX_VELTEST=1`` also writes
    ``veltest.dat``, the finite-difference check of the velocities.

``bands.dat``
    The same data with all bands of a k-point on one line — convenient for
    plotting: ``index, dk, kx, ky, kz``, then the :math:`3 N_{prim}`
    **eigenvalues** :math:`\omega^2` (in eV/Å²/uma — multiply the square root by
    521.47 to get cm\ :sup:`-1`, which is what ``bandgen.plt`` does), then the
    :math:`3 N_{prim}` group-velocity magnitudes in km/s.
    ``KTICS.BS`` contains a ready-made gnuplot ``set xtics`` command with the
    labels and positions of the special points, and ``KPOINT.BS`` the
    coordinates of the path in the three conventions.

``ibz_bands.dat``
    Frequencies and velocities on the irreducible wedge of the ``latdyn.params``
    mesh. :math:`\Gamma` is the limit along a fixed general direction; its three
    rigid translations are exactly 0 and are left out of the thermodynamics.

``ibz_dos.dat`` / ``fbz_dos.dat``
    Phonon density of states, from a Gaussian smearing over the irreducible
    wedge and from the tetrahedron method over the full zone, respectively.
    Columns: ``omega (1/cm), index, integrated DOS, total DOS, then the
    per-branch DOS``.

``bs_grun.dat`` / ``ibz_grun.dat``
    Mode Gruneisen parameters along the path and in the irreducible wedge
    (written only when rank 3 is included; a run without rank 3 deletes the files of these names left
    in the folder by an earlier run, with a line ``REMOVE_STALE_FILE`` in the log). Columns: ``index, path length, k (Cartesian), the frequencies
    (1/cm), then the Gruneisen parameters``; along the path the bands are in band-connection order, not
    sorted by frequency. At Gamma the three
    acoustic values are the limit along the path (along a fixed direction in ``ibz_grun.dat``), and so are
    those within :math:`|k|\,V^{1/3} < 0.05` of Gamma (limit along :math:`k`).

``mech.dat``
    Mechanical properties: the :math:`\Phi`, :math:`\zeta`, :math:`\Xi` tensors,
    the elastic tensor (GPa, Voigt 6×6), the compliance tensor, the residual
    strain and internal displacements, then the Voigt/Reuss/Hill bulk and shear
    moduli, Young modulus, Poisson ratio, Zener anisotropy ratio (cubic crystals only), sound velocities and
    Debye temperature. ``CRYSTAL FRAME`` lines (since 23 October 2026): the crystal system
    from FOCEX's symmetry operations, the rotation that puts its symmetry axes along x, y, z
    (the setting with the fewest elastic constants), the cell in that frame (reduced
    coordinates unchanged), and the elastic tensor there, averaged over the point group (the
    symmetry-forbidden part removed is printed). The Zener ratio and the sound speeds
    along 100, 110, 111 are evaluated in this frame; before, they used the axes of
    ``structure.params``, so a cell in another orientation mislabelled the directions.
    ``ELASTIC_LONGWAVE`` lines (since 2 November 2026): the same constants from the sound speeds,
    i.e. from the long-wave limit of the dynamical matrix of the band structure (long-range
    term included) along 13 directions: the 36 Born-Huang brackets, the deviatoric stress from
    their asymmetry (compare with FOCEX's residual stress printed next to it; a difference means
    the force constants and the stress do not agree), and C. With Born charges, two sets: at zero
    macroscopic field (E = 0, as VASP reports them), and with the non-analytic term (the
    piezoelectric stiffening of the ionic charges only; for reference). The pressure cannot be
    seen in sound speeds and is taken from the residual stress. A negative :math:`\rho v^2` is
    reported as a warning (unstable long waves). ``ELASTIC_MODULI`` (last): the Voigt/Reuss/Hill
    bulk and shear moduli, Young modulus, Poisson ratios, the Zener ratio :math:`2C_{44}/(C_{11}-C_{12})`
    (for a cubic crystal only: in any other crystal system that number depends on the choice of axes) and the
    universal anisotropy :math:`5G_V/G_R+B_V/B_R-6` (0 for an isotropic solid, independent of the axes, for
    every crystal system) of each of these C side by side (``FC2 sums``:
    the elastic tensor above, from lattice sums of the fitted FC2; long-wave; with Born charges
    long-wave E = 0 and with the NA term), all in the crystal frame. They are averages of a stable
    crystal: meaningless if C is not positive definite.
    With Born charges (``born_flag`` not 0 and charges not zero) the fitted FC2 is only the
    short-range part (``born_flag = 2``) or is cut at its range, so the elastic tensor from its
    sums, and what is derived from it (moduli, sound speeds, Debye temperature), are written to the
    log only, with a warning: use the long-wave E = 0 constants, which include the Coulomb part.
    The QHA then also takes its bulk modulus and sound speeds from the E = 0 constants.

``thermo_QHA.dat``
    Quasi-harmonic thermodynamics versus temperature, one line per temperature:
    ``T(K), E_eq(kJ/mol), F_eq(kJ/mol), V_eq/V0, strain, Cv, Cp(J/K/mol),
    S(J/K/mol), linear CTE(1/K), Gruneisen, B_T(T)/B_T(0), B_T (GPa), B0 (GPa)``. V_eq and B_T are
    divided by their values at the lowest temperatures (below 8 K), so both go to 1 at T = 0; B_T(0) differs
    from the static :math:`B_0` by the zero-point and residual pressures. At each temperature the equilibrium volume
    is where :math:`P = -\partial F/\partial V = 0`, with :math:`F` the static energy (Murnaghan equation of
    state with the Reuss modulus :math:`B_0` and the :math:`B_0'` from FC2 and FC3; without FC3,
    :math:`B_0' = 1 + 2\gamma` (Dugdale-MacDonald) with Leont'ev's :math:`\gamma` from the sound speeds) plus the phonon free energy. :math:`B_T = -V\,\partial P/\partial V` at
    that volume; the CTE is :math:`\alpha = d\ln L/dT = \alpha_V/3` with
    :math:`\alpha_V = (\partial P/\partial T)_V/B_T`; :math:`C_p = C_v + V T B_T \alpha_V^2`; the Gruneisen
    column is the :math:`C_v`-weighted average.

``temp_free.dat``
    The free energy versus strain curve at each temperature that is minimised to
    produce ``thermo_QHA.dat`` — useful to check that the minimum is well inside
    the scanned strain range. Columns: T, linear strain, F (kJ/mol), P (GPa), index of
    the strain where P changes sign, B0, B_T at that strain, Gruneisen, (dP/dT)_V (GPa/K), then the
    parts of F and P: static (Murnaghan with B0, B0' and the residual pressure P0), the harmonic-only
    term (F_agne = -N k T ln(V/V0), P_agne = N k T/V; zero when FC3 are included) and the phonons.
    P is -dF/dV of the same F, so P = 0 at the minimum of F.

``chi_real.dat`` / ``chi_imag.dat``
    Real and imaginary parts of the dielectric response versus frequency, plus
    the refractive index ``n`` and extinction coefficient ``k``. The poles are the TO modes (D at
    :math:`q=0` without the macroscopic-field term; ``born_flag`` 2, 3, 6, 7, 8; before 3 November 2026
    the mode polarized along ``normal`` was its LO mode). ``chi_modes.dat``: these TO modes, with
    activity and irreducible representation as in ``gamma_modes.dat``.

``gamma_modes.dat``
    The phonon modes at :math:`\Gamma`, one line per set of degenerate modes: frequency, degeneracy,
    irreducibility (1 = one irreducible representation), IR active, Raman active, parity (g/u, if the
    inversion is a symmetry), with Born charges the IR strength :math:`\sum|Z_m|^2`, and the
    irreducible representation. The header has the character table of the point group, computed from
    the symmetry operations (``common/point_group.f90``; labels A/B/E/T with g/u and primes, serial
    numbers in the order found, not always Mulliken's), and the decomposition of all :math:`3N` modes.
    The frequencies are at exactly :math:`q=0`, where polar modes lie between their TO and LO values.

``conductance.dat``
    Ballistic (Landauer) channels per Å² of cross section normal to the ``normal`` of
    ``latdyn.params``: :math:`M(\omega)/A = 2\pi\sum_\lambda\int\frac{d^3k}{(2\pi)^3}\,\delta(\omega-\omega_{k\lambda})\,|v_{k\lambda}\cdot n|/2`,
    total and per band, from the tetrahedron method on the k-mesh. For chains that do not
    disperse sideways, times the cell cross section it counts the branches crossing
    :math:`\omega`, an integer.

Diagnostics
^^^^^^^^^^^

``log*.dat``
    The main log. Everything the code decided — symmetry operations, neighbor
    shells and their radii, the number of independent FCs per rank, the number
    of constraints of each type, the fit error, the invariance violations of the
    final solution — is here. **Read it after every run.**

``svd-all.dat`` (``enforce_inv = 0``) or ``svd-kernel.dat`` (``enforce_inv = 1``)
    The singular values of the fit matrix, its condition number, the cutoff
    applied, the residual ``Ax-b`` for every
    equation, the summary line ``MAE, largest errors in force(eV/Ang),
    percent deviation``, and at the end the block ``FIT DIAGNOSTICS`` (also in the log;
    see :ref:`fit-diagnostics`). With ``enforce_inv = 1`` the matrix is the reduced one,
    so there are as many singular values as there are free parameters. Each
    force constant with its standard error is in the log, and ``sd(rank)``, the
    mean standard error of each rank, at its end. ``svd-lasso.dat``
    (``enforce_inv = 2, 3``): the same for the force constants LASSO kept, from
    which their error bars are computed.

``force-error.dat``
    The force errors of the fit, snapshot by snapshot, to find a snapshot that spoils the fit
    (not converged, other settings, another energy surface). For every snapshot of every
    ``FORCEDISPi``, in the order they are read: a header line starting with ``#``, then one line
    per atom with 12 numbers: displacement (3, Å), DFT force (3, eV/Å), force of the fitted model
    (3), DFT minus model (3). The model force is that of the complete model (with ``born_flag = 2``
    it includes the Coulomb force subtracted before the fit, and the ranks that were read). The
    header gives the ``FORCEDISP`` file, the number of the snapshot in it, the number of atoms,
    the rms and the largest component of the difference (eV/Å) with its atom and direction,
    ``||dF||/||F_dft||`` in percent and the rms divided by the median rms of all snapshots.
    ``grep '#' force-error.dat`` lists the snapshots; the same table is in the log and on the
    screen (``FORCE_ERROR``), followed by the snapshot with the largest rms error and the one
    with the largest single error. When snapshots are removed (:ref:`bad-snapshots`) this
    file is that of the second fit, without them, and the first fit is in
    ``force-error-untrimmed.dat``; the snapshots keep their numbers. To leave any other snapshot
    out, remove its block from ``FORCEDISPi`` and run again. A snapshot with zero forces (the undistorted supercell) shows 100 %: its
    forces are round-off.

``lasso.dat`` (``enforce_inv = 2`` to ``5``; with ``4`` one such block per round)
    The cross-validation scan used to pick :math:`\lambda`: one line per value
    computed (``k``, :math:`\lambda/\lambda_{max}`, CV error of the LASSO, CV error of
    the refit, standard error, then the number selected with all rows, given
    only where that fit was done), preceded by per-fold iteration counts of
    each pass (``coarse``, ``refine``). The last lines give the CV minimum, the
    one-standard-error ``k`` and the selected ``k``. Plot column 4 (column 3 for ``enforce_inv = 2``) against column 2 to
    see where the error turns over. See :ref:`LASSO <focex-lasso>`.

``lasso_progress.dat`` (``enforce_inv = 2, 3``)
    One line per interior-point iteration: fold (0 = all rows), :math:`\lambda`
    index, iteration, barrier parameter :math:`\mu`, relative duality gap,
    relative dual residual, residual of :math:`\alpha+\beta=\lambda` relative to
    :math:`\lambda`, step taken,
    :math:`\lambda/\lambda_{max}`, and the seconds of the iteration, of the solve so
    far and of the LASSO so far. Iteration 0 marks a :math:`\lambda` at or above
    :math:`\lambda_{max}`, where the solution is zero without iterating. A gap that
    stops decreasing while the step stays small is a stalled solve; the screen line
    of that solve then shows ``conv F``.

``times.dat``
    CPU time after each stage of the run (summed over the threads), wall time after the
    SVDs, and the number of threads — the place to look when a run seems stuck.

``maps.dat``, ``corresp.dat``, ``amatrx.dat``, ``matrix_svd-all.dat``, ``symmetry.dat``, ``elimination.dat``
    Internal tables (symmetry mapping of the FCs, the fit matrix itself, the U
    and V matrices of the SVD, the space-group operations, the kernel used to
    enforce invariances), only needed for debugging. The U and V matrices
    (``matrix_svd-*.dat`` and most of ``elimination.dat``, GB for thousands of FCs) are
    written only with verbose on (``structure.params``, line 7).

``atompos.xyz``, ``poscar.xyz``, ``primlatt.xyz``, ``supercell_*.xyz``, ``latfc.xyz``, ``rgrid*.xyz``, ``ggrid*.xyz``, ``WS*_boundary.xyz``
    Structures, real- and reciprocal-space grids and Wigner-Seitz cell
    boundaries in ``.xyz`` format, for visualisation (VMD, OVITO, gnuplot).

.. _fit-diagnostics:

Checking the quality of the fit
-------------------------------

FOCEX does the first part of this itself: after the fit, the log, the end of the svd file
(``svd-kernel.dat``, ``svd-lasso.dat`` or ``svd-all.dat``) and the screen carry a block
``FIT DIAGNOSTICS`` with

* the number of force rows *m* (and snapshots), of free parameters *p* left by the invariances,
  *p/m*, and the effective number of parameters :math:`p_{\rm eff}` (trace of the hat matrix, after the
  SVD filter);
* the training residual, the leave-one-row-out residual and the **leave-one-snapshot-out**
  residual: each snapshot in turn is predicted by the fit to all the others. For a correct model
  and independent noise the held-out residual exceeds the training one by about
  :math:`1/(1-p_{\rm eff}/m)`. Snapshots that alone fix some parameters cannot be predicted and are
  left out of this test (their number is printed);
* per rank, how many fitted FCs are smaller than twice their standard error;
* conclusions: a **warning** when :math:`p/m` is above ``default.params`` line 8 (default 0.3, about 3
  force rows per parameter: LASSO, ``enforce_inv = 3``, may be necessary) and a stronger one when
  :math:`p/m > 0.5`;
  **over-fitting** when the held-out residual is more than 25 % above the training one; **model
  incomplete (or noisy forces)** when it is not over-fitted but the residual is above 5 %: missing
  range or ranks, or DFT force noise of that size; ranks most of whose FCs are below 2 σ (range
  longer than the data support).

After a run, look at these numbers, in this order:

#. **The relative fit error**, in the log and at the end of ``svd-all.dat``:

   .. code-block:: text

      Percent error, || F_dft-F_fit || / || F_dft || =    0.036 %
      MAE, largest errors in force(eV/Ang),percent deviation=  0.287E-05  0.154E-03  0.361E-01

   A few percent is normal for a well-converged model; tens of percent means the
   range or the ranks are insufficient (or the snapshots are too anharmonic for
   the truncation).

#. **The singular values** at the top of ``svd-all.dat``, and the condition
   number printed just below them. A very large condition number means some
   combinations of FCs are not constrained by your data — add snapshots, add a
   second supercell shape, or reduce the range.

#. **The invariance violations** listed in the log (``MAIN: Invariance
   violations`` when ``enforce_inv = 1``, or ``write_invariance_violations``
   otherwise). They should be at the level of the force noise.

#. **The acoustic branches**: plot ``bands.dat`` and check that the three
   acoustic frequencies go to zero linearly at :math:`\Gamma` and that no branch
   is imaginary (frequencies are reported as negative when
   :math:`\omega^2 < 0`).

#. **The decay of the FCs**: plot ``trace_fc.dat`` and confirm that the harmonic
   interaction has decayed well before your cutoff radius.

.. _bad-snapshots:

Elimination of "bad" snapshots
------------------------------

A snapshot whose forces do not belong with the others (not converged, computed with other
settings, or on another energy surface) spoils the fit of all the force constants. FOCEX looks for
such snapshots after the fit and leaves them out:

1. The fit is done with all the snapshots, and ``force-error.dat`` is written: for every atom of
   every snapshot the displacement, the DFT force, the force of the fitted model and their
   difference, and in the header line of each snapshot the rms of that difference over the
   snapshot.
2. A snapshot is "bad" when its rms force error is larger than 4 times the **median** of the rms
   errors of all the snapshots. The median is used because the bad snapshots do not move it; at
   most half of the snapshots can be above it. The factor is line 10 of ``default.params``
   (absent or 0: 4; negative: no elimination).
3. If there are bad snapshots their force rows are removed and the fit is done a second time
   with the others. This is done **once**: the second fit is not examined again.

The log and the screen say what is done, in lines starting with ``TRIM_SNAPSHOTS``: the
threshold and the median, each removed snapshot (its ``FORCEDISP`` file, its number in that file,
its rms error and the ratio to the median), how many were removed, or ``none found`` with the
largest ratio. All the results are those of the second fit. ``force-error.dat`` is then the
second fit, with the snapshots keeping their numbers, and the first fit is kept in
``force-error-untrimmed.dat``. The ``FORCEDISPi`` files are not changed.

The result is the same as deleting those snapshots from ``FORCEDISPi`` by hand. On the Ge example
with the forces of one snapshot scaled by 1.05, that snapshot is at 18 times the median, the next
one at 1.6; the fit error goes from 0.93 % to 0.035 %. In the unchanged example the largest ratio
is 2.9 and nothing is removed.

To leave out a snapshot that this test does not find, look at the table ``FORCE_ERROR`` (log,
screen, or ``grep '#' force-error.dat``), delete its block from ``FORCEDISPi`` and run again.

Plotting the results
--------------------

Gnuplot scripts for the standard figures, ``bandplot`` and ``allplots`` are in ``FOCEX/PLOTTING``.
The simplest is ``allplots`` (installed by ``make`` next to the executables), run in the FOCEX output
folder:

.. code-block:: bash

   allplots            # or: allplots <folder> [--name NAME] [--no-run]

It fills ``bandgen``, ``bandgrun``, ``bvel``, ``all``, ``qha``, ``thermo``, ``fcs`` and ``chi.plt`` for that
folder (the path labels from ``KTICS.BS``; frequency up to at most 2000 1/cm, group velocity up to
20 km/s, Gruneisen parameters within [-10, 10]; ``NAME`` is the folder above ``05_focex``, else the
parent folder; ``--name LaP`` sets it), writes them there and makes the PDFs. A script whose data files are missing is
skipped. The focex-agent's ``makeplots.sh`` runs it.

Where gnuplot cannot write PDFs, ``allplots`` makes the same graphs with matplotlib instead
(``FOCEX/PLOTTING/pyplots.py``; ``kappaplots`` in a THERMACOND folder), under the same file names: when
``./configure`` found no gnuplot with the pdfcairo terminal (it writes ``PLOTS = python`` in ``make.local``;
``PLOTS = gnuplot`` otherwise), or when there is none at run time. ``allplots --python`` and
``allplots --gnuplot`` choose by hand.

To run a script by hand, copy it into the output folder and run ``gnuplot <script>``. Scripts that do
not set a terminal draw on the screen.

.. list-table::
   :header-rows: 1
   :widths: 14 40 46

   * - Script
     - Reads
     - Shows / writes
   * - ``bandgen.plt``
     - ``bands.dat`` (``fin``), ``KTICS.BS`` (via ``bandplot``)
     - Dispersion, one colour per branch: ``bands.png`` (:math:`\omega^2`) and ``freq_bands.png``
       (1/cm, unstable modes at negative frequency). The number of branches is read from the file.
       Most easily run as ``bandplot [nbands] [filein] [fileout]`` (installed by ``make`` next to
       the executables).
   * - ``bandgrun.plt``
     - ``bs_grun.dat``, ``KTICS.BS``
     - ``bandgrun-NAME.pdf``: dispersion above the mode Gruneisen parameters along the same path,
       one colour per branch in both panels (needs FC3).
   * - ``bvel.plt``
     - ``bs_freq.dat``, ``bands.dat``, ``ibz_bands.dat``
     - Dispersion coloured by group velocity (``bvel-NAME.pdf``); then group velocity versus
       frequency for every branch, on the path and in the irreducible wedge (second page).
   * - ``all.plt``
     - ``ibz_grun.dat``, ``fbz_dos.dat``, ``bs_freq.dat``, ``bs_grun.dat``
     - Three panels (``all-NAME.pdf``): frequency versus Gruneisen parameter in the irreducible
       wedge, DOS (total and the three acoustic branches), dispersion coloured by the band
       Gruneisen parameters (by group velocity without ``bs_grun.dat``). The two Gruneisen files are used
       only if they are not older than ``bs_freq.dat``; without ``ibz_grun.dat`` the first panel is empty.
   * - ``qha.plt``
     - ``thermo_QHA.dat``, ``temp_free.dat``
     - ``qha.pdf``: CTE, Gruneisen, :math:`B_T(T)/B_T(0)`; :math:`\Delta V/V` and strain; E, F, :math:`C_V`,
       :math:`C_P`, S versus T; then F(V) and P(V) and free-energy contours.
   * - ``thermo.plt``
     - ``thermo_QHA.dat``, ``temp_free.dat``
     - ``thermo.pdf``: F(V) and P(V) with the equilibrium strain; E, F, :math:`C_V`, :math:`C_P`, S;
       :math:`\Delta V/V`; CTE, Gruneisen, :math:`B_T(T)/B_T(0)` versus T, one plot each.
   * - ``chi.plt``
     - ``chi_real.dat``, ``chi_imag.dat``
     - ``chi.pdf``: dielectric function and optical constants; the IR-active peaks labelled from
       ``chi_modes.dat`` (irrep, IR or IR+Raman, frequency).
   * - ``pair.plt``
     - ``pairs.dat``, ``trace_fc.dat``
     - ``pairs.pdf``: distribution of pair distances and FC2 traces.
   * - ``fcs.plt``
     - ``trace_fc.dat``, ``trace_phi_lr.dat``, ``atompos.xyz``, ``springs1/2.dat``,
       ``rgrid_raw.xyz``, ``supercell_1.xyz``, ``WSR_boundary.xyz``
     - Screen: FC2 trace versus pair distance; atoms, FC2 bonds and the Wigner-Seitz cell in 3D (each
       atom's bonds drawn from the centre of the supercell's Wigner-Seitz cell).
   * - ``kp.plt``
     - ``KPOINT.IBZ``, ``KPOINT_tet.MP``, ``WSG_boundary.xyz``
     - Screen: the k-point mesh, its irreducible part and the Brillouin-zone boundary.
   * - ``ws.plt``
     - ``rgrid_raw.xyz``, ``WSR_boundary.xyz``, ``ggrid_raw.xyz``, ``WSG_boundary.xyz``
     - Screen: the R and G grids with their Wigner-Seitz cells.

``bvel.plt``, ``all.plt`` and ``bandgrun.plt`` contain placeholders (capital letters), which you replace
by hand when running them yourself: ``NAME`` (material name, in the titles and file names),
``MAX_K_VALUE`` (the last number of ``KTICS.BS``), ``MAX_FREQUENCY_IN_INVERSE_CM``,
``MAX_GROUP_VELOCITY``, ``GRUNEISEN_MIN/MAX`` and ``BSGRUN_MIN/MAX`` (ranges of the Gruneisen axes), and
the ``set xtics`` line below the comment ``REPLACE THE FOLLOWING LINE BY THE CONTENTS OF
"KTICS.BS"``, which becomes the contents of ``KTICS.BS`` (the labels of the path you defined).

The focex-agent does this in its ``plots`` task. For each FOCEX run folder it writes filled-in
copies of ``bvel.plt``, ``all.plt`` and ``qha.plt`` there: ``NAME`` = the project name,
``MAX_K_VALUE`` from ``KTICS.BS``, ``MAX_FREQUENCY_IN_INVERSE_CM`` = 1.05 x the largest frequency in
``bs_freq.dat`` rounded up to 10, ``MAX_GROUP_VELOCITY`` = the largest group velocity there, rounded
up to 0.1 km/s; the ``xtics`` line is replaced by ``KTICS.BS``; the ``pause`` lines are removed,
and ``set term unknown`` is put first when a script draws before choosing the pdf terminal. It
then writes ``makeplots.sh``, which only runs ``gnuplot`` on the three filled-in scripts (one log
file each) and does not change them; run it again after editing them.

.. _focex-troubleshooting:

Troubleshooting
---------------

``FORCEDISP file ... does not exist`` / ``poscar file ... does not exist``
    ``fdfiles`` on line 7 of ``structure.params`` is larger than the number of
    ``POSCARi``/``FORCEDISPi`` pairs actually present.

``the word POSITION was not found in FORCEDISP file``
    The block headers of ``FORCEDISPi`` are not recognised: each snapshot must
    begin with a line containing ``POSITION`` (format A) or ``vasprun`` together
    with ``(eV):`` (format B). See :ref:`focex-forcedisp`.

``supercell inconsistency; check input coordinates again``
    The volume per atom of ``POSCARi`` and of the primitive cell defined in
    ``structure.params`` disagree. Check the scale factor (line 3), the
    conventional cell (line 1) and the primitive vectors (line 2).

``supercell vector k of POSCAR in units of the primitive vectors = ... is not integer``
    The supercell of ``POSCARi`` is not an integer combination of the primitive
    vectors (the log shows it as ``checking rsk in units of r0i``). If the
    numbers are close to integers, or are integers permuted or with wrong
    signs, the cell is rotated relative to ``POSCARi``: line 1 always puts
    :math:`\mathbf a` along :math:`x`. Keep the POSCAR frame with the unit-cube
    form of lines 1–3 (see line 1 under :ref:`focex-structure-params`), or rotate
    the DFT data. Otherwise check lines 1–3 and the supercell itself.

``End of file`` while reading ``default.params`` or ``latdyn.params``
    The file has fewer lines than expected. Start from the template in the ``FOCEX``
    directory: ``default.params`` has 4 lines (optional 5th to 7th), and line 2 of ``latdyn.params`` contains six
    numbers (shift **and** normal).

``Bad real number in item 4 of list input`` (``latdyn.params``)
    Line 2 contains only the three shift components; append the three components
    of the normal vector, e.g. ``0 0 0  1 0 0``.

``positions must be sorted according to the labels 1,2,3...``
    The atom lines at the end of ``structure.params`` must be numbered
    consecutively starting from 1.

``POSCAR: positions are not in direct or cartesian coordinates``
    The line following the atom counts of ``POSCARi`` must start with ``D``/``d``
    or ``C``/``c`` (a ``Selective dynamics`` line before it is tolerated).

``NO SHIFT VECTOR COULD BE DEFINED`` / ``SC ATOM ... can not be mapped to the primitive cell``
    Some atom of ``POSCARi`` does not sit on a lattice translate of an atom of
    ``structure.params`` (within ``tolerance``, ``default.params`` line 1): wrong
    scale factor (Cartesian positions are multiplied by line 2 of the POSCAR, as in
    VASP), a cell in another orientation, or unrelaxed positions.

``WARNING: the POSCAR atoms do not sit on sites of the species given by its counts line``
    FOCEX first maps each POSCAR atom onto a site of the species its counts line gives
    it (species in the order of ``structure.params``); this also fixes the origin when
    positions alone cannot (both sublattices of rocksalt). If no such mapping exists,
    the species are taken from the positions and this warning is printed: check the
    order of the counts line.

``WARNING: the lattice of structure.params lines 1-2 is symmetric only to ...``
    The symmetry operations found for the lattice are not exactly orthogonal, because
    lines 1–2 give irrational ratios with too few digits (e.g. ``1.7320508`` for
    :math:`\sqrt 3`). Use full precision: with 8 digits, MgO in an orthorhombic
    description lost a group of cubic force constants and all FC3 came out zero.

``READ_SUPERCELL: could not read N atom counts from POSCARi``
    The line where the atom counts were expected — the one after the third
    lattice vector, or after the element names — does not hold ``natom_type``
    integers. The offending line is echoed below the message. Either the counts
    are missing or misspelled, or ``natom_type`` in ``structure.params`` does not
    match the number of species in the supercell. See :ref:`focex-poscar`.

``CHECK_BORN_SYMMETRY: Born charges or dielectric tensor break the crystal symmetry``
    The Born tensors are on the wrong atoms, or in another frame than
    ``structure.params``. If a reordering fixes it, it is printed and written to
    ``dielectric.params.symmetric``; the log gives the worst atom and the
    tensor its symmetry requires. Example: BZO with the three O tensors
    cyclically permuted gave a 25 % fit error and imaginary modes at
    :math:`\Gamma`; in the right order 3.5 %.

Imaginary (negative) acoustic frequencies near :math:`\Gamma`
    Almost always a violated acoustic sum rule: set ``itrans = 1`` and, if
    necessary, ``enforce_inv = 1`` on line 5 of ``structure.params``.

The fit error is large, or the FCs change a lot when you add a shell
    The model is not converged. Add snapshots, add neighbor shells for rank 2,
    and use a larger supercell — the range of FC2 can never exceed the
    Wigner-Seitz cell of the supercell you provide.

Using the results in the other ALATDYN codes
--------------------------------------------

``THERMACOND`` (thermal conductivity), ``SCOP8`` (self-consistent phonons) and
``ANFOMOD`` (force-field molecular dynamics) all start from the FOCEX output.
Copy ``lat_fc.dat`` together with ``fc1.dat``, ``fc2.dat``, ``fc3.dat`` (and
``fc4.dat`` if you fitted it) into their run directory; see
:doc:`runthermacond` and :doc:`runscop8` for the additional input each of them
needs.

Using the results in ShengBTE and phonopy
-----------------------------------------

After the band structure FOCEX writes two folders in the run directory, each complete, so that
ShengBTE or phonopy can be run there and compared with FOCEX and THERMACOND
(``FOCEX/fc_export.f90``):

``shengbte/``
    ``CONTROL`` (cell, positions, supercell ``scell``, :math:`\epsilon_\infty` and Born charges,
    ``ngrid`` = the mesh of ``latdyn.params``; ``T = 300`` and ``scalebroad = 1.0`` are placeholders),
    ``FORCE_CONSTANTS_2ND``, ``FORCE_CONSTANTS_3RD`` (when rank 3 is in the run) and ``README.txt``.
    Run ShengBTE in the folder. It takes the masses from the element names; the README lists the
    ones FOCEX used.

``phonopy/``
    ``POSCAR`` (primitive cell), ``FORCE_CONSTANTS`` (the same second-order force constants in
    phonopy's compact form), ``BORN`` (with Born charges), ``band.conf`` (the path of
    ``kpbs.params``), ``mesh.conf`` (the mesh of ``latdyn.params``; DOS and thermal properties, frequencies in THz;
    ``band.conf`` gives 1/cm) and
    ``phonopy.yaml`` (cell, supercell and masses, what phonopy 4 starts from) and ``README.txt``.
    Both ``.conf`` files set FOCEX's masses, the frequency unit 1/cm and ``FC_SYMMETRY = .FALSE.``
    (phonopy then uses the force constants as FOCEX has them, without symmetrizing them), so that
    ``phonopy phonopy.yaml --config band.conf`` gives the bands of ``bs_freq.dat`` in ``band.yaml``
    (before version 4: ``phonopy -c POSCAR band.conf``). phonopy handles the second order only.

The cell is FOCEX's primitive cell in the Cartesian frame of ``structure.params``, with the atoms in
its order, folded into the cell. The second-order force constants are those of an
:math:`N_1\times N_2\times N_3` supercell of the primitive cell, the smallest one whose
Wigner-Seitz cell holds every fitted FC2 pair (written in the log, ``FC_EXPORT:``, and in the
READMEs). They are obtained from FOCEX's own dynamical matrix on the wave vectors commensurate
with that supercell, so with ``born_flag = 2`` they are the total force constants: the fitted
short-range part plus the Coulomb (dipole-dipole) part, without the macroscopic field. Both
programs add the non-analytic term themselves (``nonanalytic=.TRUE.``, ``NAC = .TRUE.``, already
set). The second-order files are written for ``born_flag`` 0, 2, 3, 6, 7, 8.

``FORCE_CONSTANTS_3RD`` holds the fitted cubic force constants, the ones THERMACOND reads from
``fc3.dat``. With ``born_flag = 2`` the cubic terms of the Coulomb pair model that FOCEX subtracts
from the forces are not in them.

The full supercell file ShengBTE needs is large (Ge with a 7x7x7 supercell: 100 MB).

Version history
---------------

After 10.1 (not tagged)
    A run without rank 3 deletes ``bs_grun.dat`` and ``ibz_grun.dat`` of an earlier run, and the plot
    scripts use these files only if they are not older than ``bs_freq.dat`` (2026-12-23).

    The Zener ratio :math:`2C_{44}/(C_{11}-C_{12})` is written to ``mech.dat`` and the log for cubic crystals
    only; the universal anisotropy of the ``ELASTIC_MODULI`` table is the measure for every crystal system
    (2026-12-25).

10.1 (2026-12-23)
    New output ``force-error.dat`` (2026-12-23): displacement, DFT force, model force and their
    difference for every atom of every snapshot, with the error of each snapshot in its header.
    Snapshots whose rms force error exceeds 4 times the median (``default.params`` line 10) are
    removed and the fit is redone once (see *Elimination of "bad" snapshots*).

10.0 (2026-12-11)
    Folders ``shengbte/`` and ``phonopy/``: the fitted force constants and the input files for
    ShengBTE and phonopy (see *Using the results in ShengBTE and phonopy*).

    ``enforce_inv = 4`` (reweighted LASSO) and ``5`` (square-root penalty): smaller models than
    ``3``; ``default.params`` line 9.

    ``phonopy/mesh.conf`` keeps phonopy's THz: with the 1/cm factor phonopy's thermal properties
    were wrong (2026-12-18).

    Line 12: a missing ``fcNflag`` now means ``0`` (two-body and collinear clusters out to the FC2
    range, others within the shells); write ``0 1 1 1 1 1 1`` for the earlier behaviour. A rank read
    with ``include_fc = 2`` uses exactly the clusters of its ``fcN.dat``, whatever line 12 and the
    shells say. ``fcN.dat`` records the run's margin, flags and shells in its header and lists the
    groups below the margin by their largest term. New ``FIT DIAGNOSTICS`` block (log, svd file, screen):
    p/m, held-out (leave-one-snapshot-out) residual, FCs below 2 σ per rank, and conclusions on
    over-fitting and model completeness.

    Invariance rows (2026-11-25): with ``fcNflag = 1`` a cluster is kept when its atoms lie within the
    shells of any one of them, so a term can reach beyond the shells of its first atom; the translational
    and rotational rows of such terms are now built too (they were skipped, and the written FC3 could
    violate the sum rules, with acoustic Grüneisen parameters diverging near Γ). When this happens with
    ``fcNflag = 1`` a WARNING says so: use ``fcNflag = 0``. Ge example unchanged.

    ``structure.params`` line 6 (was ``itemp tempk``) is reserved: it is read and ignored, and the
    Boltzmann weighting of the snapshots is removed (2026-12-02). Snapshots sampled at a temperature
    already carry their thermal weight; all snapshots now have the same weight.

    ``enforce_inv = 2, 3`` (2026-12-02): the constrained LASSO runs on ``FOCEX_NUM_THREADS`` threads with the
    same results (monoclinic cell, 1357 FCs: 53 min -> 14 min on 8 threads) and reports its progress on the
    screen (setup times, one line per fold and λ, estimated time left) and in ``lasso_progress.dat`` (one
    line per interior-point iteration).

    New output ``fc2_disorder.dat`` (2026-12-03), written at every fit of FC2: an upper bound to the static
    FC2 disorder, estimated from the fit residual, in THERMACOND's disorder-pattern format.

    The conversion constant from :math:`\sqrt{\mathrm{eV/(Å^2\,amu)}}` to cm\ :sup:`-1` is now
    521.4709264 (was 521.1099, 0.069 % low), in FOCEX, THERMACOND, ANFOMOD, SC_SNAPS and the plot scripts:
    all frequencies in cm\ :sup:`-1` come out 0.069 % higher than before (2026-12-03).

    New tool ``fc-snaps`` (``FOCEX/utility/fc_snaps.py``, 2026-12-02): supercell snapshots from the phonons
    of a FOCEX fit (:doc:`runscsnaps`).

9.9 (2026-11-06)
    The SVD cutoff adapts to the data. If the fit shows more noise than ``default.params`` line 2
    assumes, or nearly undetermined force constants sit next to the cutoff, it is raised, but only
    when the fit stays within the noise; the screen and the log say so. This removes spurious force
    constants of 10\ :sup:`2`–10\ :sup:`5` eV/Å\ :sup:`2` that appeared when the data cannot fix
    some of them (MgO: two displacements in a 4×4×4 cell, pairs on the supercell boundary).
    ``enforce_inv = 2, 3``: error bars for the kept force constants; optional noise-based choice of
    the LASSO weight (line 6) and ridge term (line 7); the same SVD regularisation as 0 and 1.
    ``trace_fc.dat`` and ``fcs.plt`` also show the strength of FC3 and FC4 versus distance.
    ``sd(rank)`` for all ranks. ``svd-*.dat`` no longer list every force constant (the log does).
    Every ``default.params`` comes with a comment on each line. New tool ``shell-optimizer`` chooses the
    FC2 and FC3 shells (and tells you when an invariance does not fit your model). Fixes: Boltzmann weighting
    (``itemp = 1``) now keeps the invariance relations with a right-hand side; ``enforce_inv = 1`` without any
    invariance rows no longer returns zero force constants; a warning when invariance relations contradict
    each other; symmetry checks are relative (no more stops on round-off). A FAQ collects the advice.

9.8 (2026-11-05)
    Relaxation with ``born_flag = 2`` and :math:`Z^* = z\,\mathbb{1}`: full Ewald energy of the charges at
    the deformed cell and positions instead of the Coulomb energy to second order, strain and positions
    solved together by Broyden's method. Exact charged HfO\ :sub:`2` model: strain off by 3e-9 (was 1.4e-4),
    positions by 6e-9 Å (was 6e-3 Å). With every rank read (``include_fc = 2``) the fit is skipped, so a
    relaxation can be rerun from earlier FCs in minutes.

9.7 (2026-11-04)
    OpenMP: the SVDs of the fit run on threads, and the default build is ``-O3 -fopenmp``
    (``make DEBUG=1``: the checked build). The number of threads is chosen by the program
    (``FOCEX_NUM_THREADS``; see :ref:`installation <focex-install>`). The results are
    unchanged; HfO2 (12 atoms, 5760 FCs) 2 h 11 min -> 27 min on 8 threads. The kernel and the
    particular solution come from one SVD (were two). The U and V matrices of the SVDs are
    written only with verbose on (they were several GB). THERMACOND (same version) runs V3,
    V3·delta, the collision matrix and the iterative update on threads, results unchanged.
    Before relaxing, the average force per atom is removed from FC1 (:math:`\sum_\tau \Pi_\tau = 0`);
    the fitted FC1 stays in ``fc1_unrelaxed.dat``. With Born charges the elastic constants from the short-range part of FC2 alone
    are in the log only, not in ``mech.dat``. The unused and wrong :math:`B_0'` of ``cubic_elastic`` is no
    longer computed or printed. The log explains the Huang and :math:`Q` checks. With Born charges the
    QHA takes B0 and the sound speeds from the long-wave E = 0 elastic tensor. Coulomb FCs are written
    :math:`\Phi_C` (was :math:`\Phi_B`). The relaxation includes the Coulomb FCs (``born_flag = 2``:
    :math:`\Phi_C` through its lattice sums at E = 0; :math:`\Psi_C`, :math:`\chi_C` zero for now) and
    updates the fractional translations of the space group to the relaxed cell (before, a strained cell
    lost the Gamma-mode symmetry: no ``gamma_modes.dat``). A POSCAR inconsistent with ``structure.params``
    is explained in the log (volume ratio, supercell matrix, the atom off its site and by how much).

9.6 (2026-11-04)
    Positions, Born charges, dielectric tensor and stress averaged over the space group. Positions
    a few :math:`10^{-5}` Å off the symmetry (GaN, ZnO from DFT) made rotational and Huang rows
    that vanish by symmetry nonzero, and the fit or the elastic constants were nonsense (ZnO,
    ``enforce_inv = 1``: 59 %, now 1.3 %). The symmetric positions enter those rows and the
    relaxation; displacements and forces are used as read. The relaxation ignores a net force (it
    cannot be relaxed) left when the translational rows (including :math:`\sum_\tau \Pi_\tau = 0`
    for FC1) are only fitted (``enforce_inv = 0``); the fitted FCs keep it. Also: the ``born_flag = 2`` correction computed for each
    supercell (several supercells gave wrong forces); :math:`\chi(\omega)` from the TO modes;
    elastic moduli for each elastic tensor in ``mech.dat``.

9.5 (2026-11-03)
    Some ranks read, the others fitted (``include_fc = 2``; the read terms go to the right-hand
    sides of the equations); ``born_flag = 2`` subtracts a Coulomb force whose harmonic part is the
    Born term added back to the dynamical matrix, and the invariance rows carry the Coulomb part;
    elastic constants and stress also from the long-wave sound speeds; the irreducible k-points
    from the crystal's own symmetry (one routine shared with THERMACOND; crystals of lower
    symmetry than their lattice were given wrong weights); ``fcN.dat`` with 8 digits; ballistic
    conductance (``conductance.dat``, channels per Å²).

9.4 (2026-11-02)
    IR and Raman activity, parity and irreducible representation of the :math:`\Gamma` modes
    (``gamma_modes.dat``), with the character table computed from the symmetry operations; one
    :math:`\Gamma` threshold for frequencies and Gruneisen limits (a path ending at :math:`|k|\approx 10^{-10}`
    got the wrong limit); one symmetry tolerance (:math:`10^{-3}` Å) for the operations and the
    images of the atoms (a structure relaxed slightly off its symmetry stopped with "atom not found");
    ``allplots`` makes all PDF plots of a run.

9.3 (2026-11-02)
    Optional relaxation of an unrelaxed reference (``default.params`` line 5 = 1): strain and
    atomic shifts that remove the residual forces and stress, force constants re-expanded about the
    relaxed structure and used downstream, ``POSCAR_relaxed`` written; Born-Huang elastic
    constants symmetric under pair exchange at stressed references; QHA column 11 is
    :math:`B_T(T)/B_T(0)`.

9.2 (2026-11-01)
    Elastic constants from the Born-Huang brackets with the stress terms (the symmetrized
    :math:`A` gave wrong off-diagonal and shear constants); :math:`B_0'` from FC2 and FC3 (without
    FC3, :math:`1+2\gamma`); QHA with a Murnaghan static energy, :math:`V(T)` from :math:`P=0`, :math:`B_T=-V\,dP/dV` and
    :math:`\alpha = d\ln L/dT`; mode Gruneisen parameters from one routine shared with
    THERMACOND (phase of the dynamical matrix, eigenvectors at the k-point, long-wave limit at
    :math:`\Gamma`); standard errors of the force constants (``sd(rank)``); warning for
    ``born_flag`` > 2.

9.1 (2026-10-29)
    Phonon frequencies at the k-points themselves (eigenvectors and velocities a small fixed
    step away); :math:`\Gamma` as the limit along the band-path segment or a fixed direction,
    its rigid translations exactly 0 and left out of the thermodynamics; an FC2 group with
    members outside the supercell's Wigner-Seitz cell no longer stops the run.

9.0 (2026-10-23)
    Translational and rotational invariance rows of all ranks built in one loop
    (replacing the old rank-by-rank routines); Born
    charges and dielectric tensor checked against the crystal symmetry.

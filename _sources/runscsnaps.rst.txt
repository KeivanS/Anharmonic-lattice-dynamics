Running SC-SNAPS
================

Overview
--------

**SC-SNAPS** builds a supercell from a primitive cell and generates a set of
snapshots in which *all* atoms are displaced at once, sampled from a classical
canonical (thermal) distribution at a chosen temperature. Those snapshots are
the configurations you send to your DFT code; the resulting forces are what
:doc:`runfocex` fits.

Displacing every atom in every snapshot, rather than one atom at a time, is what
makes the approach economical: each DFT run then yields :math:`3 N_{sc}`
independent pieces of information about the force constants instead of three.

SC-SNAPS is in the ``SC_SNAPS`` folder of ALATDYN, next to FOCEX and THERMACOND: the
Fortran generator, a browser-based graphical interface, a POSCAR-to-XYZ converter and
example input files. It is also published on its own, identical, at
`github.com/KeivanS/SC_SNAPS <https://github.com/KeivanS/SC_SNAPS>`_ (the folder is a git
subtree of that repository), for those who want only the snapshot generator.

How it works
^^^^^^^^^^^^

#. The primitive cell is read and replicated to fill the supercell.
#. A model dynamical matrix is built from a simple harmonic pair interaction
   between neighbors within twice the shortest bond length (central springs whose stiffness falls
   as 1/r\ :sup:`4`), summed over all periodic images of each pair in the supercell, and
   diagonalised. (Before 23 October 2026 only the nearest image was kept, which left small
   supercells with spurious zero-frequency modes and huge displacements.)
   The resulting frequencies are then rescaled so that their mean square equals
   the "average frequency" you specify — the model only has to give a
   *reasonable* set of eigenvectors and a *realistic spread* of frequencies.
#. For each snapshot, every mode :math:`\lambda` (except the three
   translational ones) is given a random classical thermal amplitude,

   .. math::
      u_i \;\propto\; \sum_{\lambda} \frac{e_{i\lambda}}{\omega_\lambda}
      \sqrt{\frac{k_B T}{m_i}} \; \xi_\lambda ,

   with :math:`\xi_\lambda` drawn from a normal distribution; a conjugate set of
   Gaussians gives the corresponding velocities.

Because the frequencies enter only through the ratio
:math:`\sqrt{T}/\omega`, the *shape* of the displacement distribution is
realistic even though the model potential is crude — you are choosing a
displacement amplitude, expressed in the physically meaningful units of a
temperature.

Installation
------------

.. code-block:: bash

   cd Anharmonic-lattice-dynamics
   make sc_snaps         # builds sc_snaps.x and installs it in ~/ALADYN/bin
   cd SC_SNAPS
   make venv             # one-time: Python packages for the GUI

``make sc_snaps`` (also part of the top-level ``make``) builds ``sc_snaps.x`` and puts it, with
``poscar2xyz.py``, in ``~/ALADYN/bin``. ``make venv`` is needed only for the GUI: it makes a local
``.venv`` with Flask, NumPy, Matplotlib and SciPy, which the GUI then uses by itself.

The GUI needs Python 3.8 or newer; a structure viewer such as `Jmol <https://jmol.sourceforge.net/>`_,
VESTA or OVITO is optional.

Input files
-----------

All three files are read with list-directed Fortran ``read`` statements: only
the leading values of each line are parsed, and anything after them is a
comment. The number and order of lines is fixed.

``cell.inp`` — the primitive cell
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: text

   1 1 1   90 90 90                 # 1  CONVENTIONAL cell: a b c alpha beta gamma
   0 0.5 0.5, 0.5 0 0.5, 0.5 0.5 0  # 2  primitive vectors in conventional units
   4.247  0                         # 3  scale factor (Ang); convcoord flag
   2                                # 4  number of atom types
   1 1                              # 5  number of atoms of each type in the primitive cell
   24.31  16.00   2 -2              # 6  the masses, then the charges
   Mg O                             # 7  element names
     0   0   0                      # 8  reduced coordinates, atom 1 (in units of conventional cell)
     0.5 0.5 0.5                    # 9  reduced coordinates, atom 2

**Line 1** — the conventional cell. ``a b c`` are multiplied by the scale factor
of line 3; the angles are in degrees.

**Line 2** — nine numbers read as three groups of three: the primitive
translation vectors expressed in units of the conventional cell vectors. Commas
are accepted as separators. Use ``1 0 0  0 1 0  0 0 1`` if the conventional cell
*is* the primitive cell.

**Line 3** — ``scale``, then ``convcoord``. **Both values are required.** The
flag decides the units of the atomic coordinates below *and* of
``supercell.inp``:

* ``convcoord = 0`` — reduced coordinates of the **conventional** cell;
* ``convcoord ≠ 0`` — reduced coordinates of the **primitive** cell.

**Line 4** — number of distinct elements.

**Line 5** — how many atoms of each type the primitive cell contains.

**Line 6** — ``ntype`` masses (uma) followed by ``ntype`` charges, all on one
line. The charges are carried through to ``snapshots.xyz`` for visualisation and
are not used in the sampling.

**Line 7** — the element names (two characters each).

**Lines 8 onward** — one line per atom, giving its three reduced coordinates in units of CONVENTIONAL vectors.
The atoms must be grouped by type, in the order declared on line 5. Trailing
text on these lines (an oxidation-state label, for instance) is ignored.

``supercell.inp`` — the supercell
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: text

   2 0 0
   0 3 0
   0 0 4

A 3×3 integer matrix whose **rows** are the supercell translation vectors, in
units of the conventional cell when ``convcoord = 0`` and of the primitive cell
otherwise. A diagonal matrix gives the usual :math:`n_1 \times n_2 \times n_3`
supercell; off-diagonal entries let you build a more compact cell of the same
volume, which is often a better use of a given atom budget. The number of atoms
generated is :math:`|\det| \times` (atoms in the primitive cell), and SC-SNAPS
stops if the volume ratio is not an integer.

``snaps.inp`` — the sampling
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: text

   400    # 1  average phonon frequency (1/cm)
   100    # 2  temperature (K)
   15     # 3  number of snapshots

**Average frequency** — the model frequencies are rescaled so that their mean
square matches this value. Set it near the middle of your material's phonon
spectrum (a Debye-like scale); 400 cm\ :sup:`-1` ≈ 12 THz is a reasonable
starting point for a hard covalent solid, less for a soft or heavy one. It fixes
the overall size of the displacements together with the temperature.

**Temperature** — the sampling temperature. Choose it at or somewhat above the
temperature at which you intend to use the force constants: large enough that
the anharmonic terms show in the forces, small enough that the truncated Taylor
expansion still applies. Check the amplitude of displacements in the histogram, or in the
mean-square displacements printed at the end of the run. 0.01-0.02 Ang is a reasonable value

**Number of snapshots** — 20–50 usually suffices; the practical ceiling is 999.
See the sizing rule in :doc:`runfocex`.

Output files
------------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - File
     - Contents
   * - ``poscar_000``
     - The **undistorted** supercell, in VASP POSCAR format, Cartesian.
   * - ``poscar_001`` …
     - One thermally displaced snapshot each, same format.
   * - ``snapshots.xyz``
     - All snapshots in XYZ format, each atom line carrying element, position,
       charge and velocity — for visualisation and for the GUI's histograms.
   * - ``log.dat``
     - Cells and reciprocal cells, generated supercell coordinates, shortest
       bond length, cutoff, and the model frequencies; the mean-square displacement
       of each snapshot, and at the end (also on the screen) its average over the
       snapshots per atom type: ``<ux^2> <uy^2> <uz^2> <|u|^2>`` (Å\ :sup:`2`) and the rms
       ``|u|`` (Å).
   * - ``freqs.dat``, ``modes.dat``
     - The eigenvalues and eigenvectors of the model dynamical matrix.

The ``poscar_*`` files carry six columns per atom: the three Cartesian
coordinates followed by the three velocity components. VASP ignores the extra
columns.

.. important::

   ``POSCAR1`` for FOCEX is ``poscar_000`` used as it is:

   .. code-block:: bash

      cp poscar_000 POSCAR1

   The ``poscar_0nn`` files themselves are fed to VASP unchanged.

The graphical interface
-----------------------

.. code-block:: bash

   make run     # starts the server and opens http://localhost:5050

The GUI is a local Flask application — nothing leaves your machine and no
internet connection is needed. The working directory is the one you launch it
from, and can be changed in the browser at any time without restarting.

The port (5050) is fixed. To restart after a crash, or to free the port:

.. code-block:: bash

   lsof -ti :5050 | xargs kill -9

What the interface offers
^^^^^^^^^^^^^^^^^^^^^^^^^

* **Paths.** The location of ``sc_snaps.x``, of the structure viewer and of the
  ``poscar2xyz.py`` converter, editable in the browser.
* **Input editors.** ``cell.inp``, ``snaps.inp`` and ``supercell.inp`` in three
  text areas, pre-filled with templates and annotated with format hints. *Load
  existing files* fills them from the working directory; **Save input files**
  writes them back. Editing alone does not touch the disk.
* **Run and watch.** *Run sc_snaps.x* saves the inputs, starts the job, and
  streams its output live into the log box.
* **Browse and visualise.** Generated ``poscar_*`` files and ``snapshots.xyz``
  appear as clickable chips; a click shows the file inline, and *Convert & open
  in Jmol* converts it to XYZ and launches the viewer.
* **Analysis plots.** Beyond what is needed simply to run the code, the GUI
  plots the quantities you want to see before committing to a set of expensive
  DFT runs:

  * a **thermal displacement histogram**, per element, with mean and standard
    deviation of :math:`|r - r_0|`;
  * the same resolved into **Cartesian components**;
  * a **velocity histogram**;
  * the **frequency spectrum** of the model dynamical matrix, from
    ``freqs.dat``.

.. tip::

   The displacement histogram is the fastest sanity check on your sampling. Mean
   displacements of a few hundredths of an Å are typical; if they approach a
   tenth of the bond length, the snapshots are too anharmonic for a
   Taylor-expanded force-constant model, and you should lower the temperature or
   raise the average frequency.

``defaults.json``
^^^^^^^^^^^^^^^^^

If a file named ``defaults.json`` exists in the working directory, it overrides
the interface's built-in defaults — the three executable paths and the three
input templates:

.. code-block:: json

   {
     "execpath":  "~/BIN/sc_snaps.x",
     "visualizer": "~/bin/jmol",
     "converter": "~/BIN/poscar2xyz.py",
     "cell":      "1 1 1   90 90 90\n 0 0.5 0.5, 0.5 0 0.5, 0.5 0.5 0\n 4.247 0\n ...",
     "snaps":     "400\n 300\n 10",
     "supercell": "2 0 0\n 0 2 0\n 0 0 2"
   }

An invalid or absent file is silently ignored and the built-in defaults are
used. Note that a template stored here must itself be a valid input file — in
particular, line 3 of the ``cell`` template needs both the scale factor and the
``convcoord`` flag.

``poscar2xyz.py``
^^^^^^^^^^^^^^^^^

The converter used by the *open in Jmol* buttons is also a standalone tool:

.. code-block:: bash

   python3 poscar2xyz.py poscar_001              # -> poscar_001.xyz
   python3 poscar2xyz.py poscar_*                # batch
   python3 poscar2xyz.py poscar_001 -o out.xyz   # explicit name

It handles both the modern and the old POSCAR layouts, direct and Cartesian
coordinates, negative (volume) scale factors and selective-dynamics lines.

Snapshots from fitted phonons: ``fc-snaps``
-------------------------------------------

SC-SNAPS needs no force constants: its spring model sets only the shape of the
displacement distribution, and its temperature is an amplitude scale. Once a
first FOCEX fit exists, ``FOCEX/utility/fc_snaps.py`` (installed as
``fc-snaps`` by ``make python-tools``) samples the phonons of that fit instead,
so the snapshots follow the real modes of the crystal at a real temperature.
Use it for effective (temperature-dependent) force constants, or to sample soft
directions on purpose.

.. code-block:: bash

   fc-snaps FOCEX_DIR POSCAR_SUPERCELL OUTDIR -T 300 --nthermal 100 --seed 300
   fc-snaps FOCEX_DIR POSCAR_SUPERCELL OUTDIR -T 300 --nsingle 20 --umax 0.10 --first 101

``FOCEX_DIR`` is any FOCEX run folder; only its ``fc2.dat`` and ``lat_fc.dat``
are read. ``POSCAR_SUPERCELL`` is the undistorted supercell (VASP format, the
element line required). Its atom order is kept, so the snapshots can be run and
collected exactly like SC-SNAPS ones, with the same ``POSCAR1``.

How it works:

#. The supercell force-constant matrix is assembled from every FC2 term of
   ``fc2.dat`` whose first atom is in the primitive cell, each placed on the
   supercell atom it reaches (periodic images summed). Its eigenmodes are the
   :math:`k=0` modes of the supercell, i.e. all phonons at the wave vectors
   commensurate with it. The three rigid translations are identified by their
   overlap with uniform shifts and left out.
#. ``--nthermal N``: every mode :math:`\lambda` gets a Gaussian normal coordinate
   :math:`Q_\lambda` with variance

   .. math::
      \langle Q_\lambda^2\rangle = \frac{\hbar}{2\omega_\lambda}
      \coth\frac{\hbar\omega_\lambda}{2k_BT}
      \quad (\omega_\lambda^2>0), \qquad
      \langle Q_\lambda^2\rangle = \frac{k_BT}{|\omega_\lambda^2|}
      \quad (\omega_\lambda^2<0),

   and :math:`u_i = \sum_\lambda e_{i\lambda} Q_\lambda/\sqrt{m_i}`, with the
   centre of mass kept fixed. ``--classical`` uses :math:`k_BT/\omega^2` for
   every mode. An imaginary mode is sampled classically with :math:`|\omega^2|`:
   the coth form has no meaning there, and the sign of :math:`\omega^2` would
   only go into the sign of :math:`Q`, which is random anyway.
#. ``--nsingle K``: one snapshot per mode, for the ``K`` lowest modes by signed
   frequency (imaginary modes first). The amplitude is set by ``--umax``
   (largest atomic displacement in Å, default 0.10) or by ``--nsigma S``
   (``S`` times the thermal rms of that mode). One mode at its own thermal
   amplitude moves each atom very little in a large supercell: its
   :math:`k_BT` is spread over all atoms. ``--both-signs`` adds the
   :math:`-Q` snapshot of each mode.
#. Frequencies below ``--wfloor`` (default 20 cm\ :sup:`-1`) are raised to it
   for the amplitudes only, so that a nearly free mode cannot produce huge
   displacements.

Options: ``--seed`` (random numbers; default 1), ``--first`` (number of the
first ``poscar_NNN``; default 1), ``--asr`` (impose the acoustic sum rule on the
on-site blocks), ``--check`` (only build and diagonalize, write ``modes.dat``).

Output in ``OUTDIR``:

- ``poscar_NNN``: the snapshots (Direct coordinates); line 1 names the kind,
  the temperature or mode, and the FOCEX folder.
- ``snaps.txt``: one line per snapshot with its kind, mode and amplitude,
  largest displacement and closest atom pair (appended on each call).
- ``modes.dat``: the supercell frequencies in cm\ :sup:`-1` (negative =
  imaginary).

The screen output gives the asymmetry and the acoustic-sum-rule error of the
supercell matrix, the translation frequencies, the lowest and highest
frequencies and the number of imaginary modes. For thermal snapshots it also
gives the rms displacement per species and direction, and the mean harmonic
energy :math:`\langle\tfrac12 u^T\Phi u\rangle` next to the value the variances
imply. The two should agree to sampling accuracy. An imaginary mode contributes
a negative energy, so the classical total lies below :math:`k_BT/2` per mode.

From snapshots to force constants
---------------------------------

Once the DFT runs are done, collect the results into ``POSCAR1`` and
``FORCEDISP1`` and run FOCEX. That part of the workflow — the converters, the
file formats and the FOCEX input files — is described in :doc:`runfocex`.

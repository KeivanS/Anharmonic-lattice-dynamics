.. _aladyn-gui:

ALADYN GUI: the whole calculation in a browser
==============================================

``aladyn-gui`` (``GUI/aladyn-gui.py``, version 0.7, 2026-12-25) sets up and runs a calculation from a
POSCAR to phonons and the thermal conductivity: VASP relaxation, SCF and Born charges, SC-SNAPS snapshots,
the supercell VASP runs, FOCEX and THERMACOND. Underneath it is the FOCEX agent (:doc:`runfocexagent`):
each project is an agent project folder, and the GUI writes its instruction file and runs its tasks.

The user's guides in the repository: ``GUI/aladyngui_quickstart.pdf`` (a first calculation) and
``GUI/aladyngui_guide.pdf`` (every field and file).

Starting it
-----------

.. code-block:: bash

   ./configure                       # once (--install the first time); checks Flask too
   make                              # builds ALADYN and puts aladyngui (= aladyn-gui) in ~/ALADYN/bin
   aladyngui                         # from any folder

The page http://localhost:5070 opens in your browser (if not, open it yourself; ``--no-browser`` to skip);
the GUI runs in the terminal until Ctrl-C. Typed again while it runs, ``aladyngui`` only opens the page. The
projects go in ``~/calc`` (made if missing); ``aladyngui --workdir DIR`` chooses another folder, which is
then remembered for the next starts. The project opened last is opened again. It needs the agent's Python environment (numpy, spglib, pymatgen,
VASP-Flow) and Flask (``pip install flask`` in that environment).

On a cluster, start it on the login node and reach it from your computer through an ssh tunnel:

.. code-block:: bash

   ssh -L 5070:localhost:5070 you@cluster      # then, on the cluster: aladyngui --workdir /scratch/you
                                               # and open http://localhost:5070 on your computer

Three pages
-----------

**1 System**: where the calculations run, set once per computer (saved in ``~/.aladyn/gui-system.json``).
Before the first save the fields show what ``configure`` found (POTCAR library, VASP, MPI launcher, the folder of
the ALADYN programs), read from ``~/.aladyn.env`` and ``~/.focex-agent.env`` whatever shell started the GUI.

* *This workstation*: the VASP command, its version (read from the binary; r2SCAN needs VASP 6, so with
  VASP 5 the default functional is PBEsol), the MPI launcher and the number of ranks (default: the physical
  cores less 2, left for other work; hardware threads of Hyper-Threading are not counted, VASP gains nothing from them),
  the THERMACOND binary, the LOBSTER binary (only for the LOBSTER option).
* *HPC cluster (SLURM)*: account, partition, nodes and tasks per node, walltimes, memory, the MPI launcher,
  the VASP, THERMACOND and LOBSTER commands on the cluster, ``module load`` lines and more ``#SBATCH`` lines.
* For both: the POTCAR library and the FOCEX, SC-SNAPS and read_outcar binaries where the GUI runs, and
  optionally a structure viewer, Jmol or VESTA (default: the one ``configure`` found).

The page checks each item (found / not found) before you go on.

**2 Calculation**: the sections below, in one of two layouts chosen with the switch *Layout of this page* at
the top (remembered by the browser):

* **Step by step (recommended)** (the default): one section at a time -- Project and structure, VASP, What
  to compute, Supercell and snapshots, Thermal conductivity, Review and start -- with the steps listed at the
  top (they can be clicked) and **Back** / **Next** at the bottom. Steps 4 and 5 appear only when the choice
  of step 3 needs them. A new project needs a name and a POSCAR that could be read before step 1 can be left.
  The last step first says in plain words what will run and where (*This will run*: the relaxation, the SCF,
  the DFPT if any, the number of supercell VASP jobs, the fit, THERMACOND; *Where*: this computer, SLURM jobs,
  or bundles), then lists what will be saved, each line with a *change* link to its step, and shows the
  notes of the last Save. **Save** is on every step, **Save and start** on the last one.
* **Advanced: show all settings**: all sections one below the other, with the advanced settings of section 4
  open.

The sections:

0. *Project*: open one, or give a name and the folder of the calculations (full path; default the work folder
   / name). The folder is made if it does not exist; a folder that already holds files is not used.
1. *Structure*: the POSCAR (file or paste). The GUI shows the primitive cell, space group and conventional
   cell at once. If the POSCAR is not a primitive cell, a warning says that it is converted to its primitive
   cell, which every step (VASP included) uses, and shows that primitive POSCAR. *View structure* opens the POSCAR in the structure viewer of the System page (Jmol or VESTA;
   the viewer starts on the computer where the GUI runs). Tick "already relaxed" only if it was relaxed with the same settings. Once the relaxation of
   the open project is done or running its POSCAR is fixed: *Choose a POSCAR file* then offers a new project
   (default settings, or those of the open one) and opens the file chooser for it.
2. *VASP*: functional, accuracy, k-mesh of the relaxation and SCF (coarse, fine or n1 n2 n3), and where the
   Born charges and epsilon_inf come from: DFPT when the SCF shows a gap (default), DFPT always, typed by
   you in ``dielectric.params``, or none. Below them, the INCAR and KPOINTS of the relaxation, the SCF and
   DFPT (one tab each), generated by the agent's own code from these choices and redone as you change them.
   The INCARs are editable: the lines you change or add are kept as yours (``INCAR_RELAX``, ``INCAR_SCF``,
   ``INCAR_DFPT`` of the instruction file) and stay when the choices above change; a generated tag cannot be
   deleted, only given another value. "Back to generated" drops your lines of that step. A box takes tags for
   every step, the supercell runs included; MAGMOM, ISPIN, LDAU* in any step apply to every step. The KPOINTS
   follow the k-mesh box. A step that is done shows the files it ran with, read-only.
   *Electronic structure* (optional, ``ELECTRONIC``): band structure, DOS, ELF, LOBSTER, VASP-Flow's steps and
   plots on the SCF of the relaxed cell, after DFPT, in ``08_bands`` to ``11_lobster``; the PDFs appear with
   the results. With HSE06 only the ELF runs. Steps ticked after the others are done run at the next
   Continue.
3. *What to compute*: three cards, each with the programs it runs in small print: *Phonons and thermodynamic
   properties* (FOCEX), *Thermal conductivity (slower; needs more calculations)* (FOCEX + THERMACOND; this
   switches the cubic force constants on), or *Electronic structure only (no phonons)* (DFT only: relaxation, SCF, DFPT and the electronic-structure steps, no phonons: ``STOP_AFTER: electronic``; sections
   4 and 5 are hidden). Choosing the phonons later goes on to the phonons from where the run stopped.
4. *Supercell and snapshots* (FOCEX): the supercell (small or large, shown with its size and face distance, or
   your 9 integers) and the number of snapshots (suggested from the supercell size and the force-constant
   ranks: about 15000 force components for harmonic + cubic, 10 to 100 snapshots), with a recommendation in
   plain words. Under *Advanced settings* (closed unless one of them differs from its default): the
   force-constant ranks and shells, the FC2 range, the displacements (rms target or temperature), and the five
   FOCEX input files, editable. Also there, under "VASP of the supercell runs": their INCAR tags and their KPOINTS. The KPOINTS box shows the Gamma mesh the
   supercells get: by default the one with exactly the k-points of the mesh of the relaxation and SCF (see
   "The k-mesh and the supercell" below); edit it to use your own (another mesh is warned about and must be
   confirmed).
5. *Thermal conductivity* (THERMACOND): RTA + iterative or direct solution, or linewidths only. The q mesh (shown: about 1000
   k-points per atom), the temperatures (Tmin Tmax number, shown: 50 1000 20) and the solver of the full
   solution, a menu that follows the choice: iterative (0, default) or matrix-free GMRES (2) for the iterative
   job; GMRES on the full collision matrix (0, default) or SVD (1) for the direct one; none for linewidths.

**Save** writes the settings and copies of the input files as they stand to ``<project>/inputs/``: the
POSCAR given, ``relax/INCAR``, ``relax/KPOINTS``, ``relax/POSCAR``, ``focex/*.params`` and
``thermacond/latdyn.params``. The runs do not read that folder (each step writes its own files when it starts);
change the inputs on the page. Every file whose content a save changes is named in the notes ("overwritten").
**Save and start** runs every step without stopping. Settings of a step that is done (or under way) are
locked; changing the relaxation settings before the relaxation has run writes its inputs again and moves
the old outputs to ``01_relax/previous_<k>/``.

**3 Progress and results**: the steps with their status and messages, and the results. The results start with
what the fit means, one line each: *No imaginary modes detected* (lowest omega^2 on the band path >= -10
(1/cm)^2) or *Review: imaginary mode found*; *The model reproduces the VASP forces* (fit error up to 5 %) or
*Review: fit error*; *Enough data for the fit* (at least 3.3 force equations per unknown) or *More snapshots
may be needed*; *Review: highest frequency* above 2500 1/cm. Then the space group, band gap and Born charges,
the numbers of the fit under *Technical details of the fit*, the PDF plots and the snapshot histograms. Below
them, once the snapshots exist: a list of the displaced supercells (``poscar_000`` is the undistorted one) with
*View in the structure viewer*, and *View all (snapshots.xyz)*, which Jmol plays as a movie. A POSCAR is first converted
to ``.xyz`` by ``poscar2xyz.x`` (both files are kept in ``~/.aladyn/view``) and the viewer opens the ``.xyz`` file. The
output of the run, ``report.log`` and the instruction file are under *Technical details*, closed at first.

When a step failed the banner shows *What failed* (the step and its message) and the *Likely next step*, with
the buttons **Retry this step** (for the supercell runs: **Retry the snapshots that did not finish**), **Open
diagnostics** (runs the agent's ``diagnose.py`` and shows its report) and **Go to the settings of this
step**.

*Editing the files of a step.* Each step with input files has a link **Files**, each finished or failed step
a link **Run again from here**. **Files** opens the real files of the run folder (INCAR, KPOINTS, POSCAR and
the job script of the VASP steps; the SC-SNAPS inputs; one INCAR, KPOINTS and job script for all supercell
runs; the five FOCEX files; the job script of THERMACOND). **Save** marks a file as yours: it is then run as
it is and not written again (``user_files`` in ``state.json``). **Save and run again from this step** runs
this step and the later ones again; old OUTCARs are kept as ``OUTCAR.1``, ... **Back to the generated file**
gives the file back to the agent.

*Other fits of the same data.* Once FOCEX has run, a new fit can be made in its own folder: a name, the fit
to start from, with or without THERMACOND, **New fit**. ``05_focex_NAME`` gets the ``*.params`` files of the
fit it starts from and ``POSCARi``, ``FORCEDISPi``; with THERMACOND, ``07_thermacond_NAME`` gets a
``latdyn.params`` of its own (FOCEX and THERMACOND read different things from that file: line 1 is the q
mesh of THERMACOND, line 6 its temperatures, line 8 its job, line 9 its solver). The files are edited in the
same editor and run as they are (**Save and run this fit**); the fit of the steps is not touched. On a
cluster the THERMACOND of a fit is submitted (or packed in a bundle) like that of the workflow.

.. figure:: _static/img/aladyngui_fits.png
   :width: 85%
   :align: center

   FOCEX and THERMACOND in the GUI. Top: the steps FOCEX and THERMACOND of the Progress page. Bottom: one of
   the other fits. The three parts of the workflow (DFT with VASP-Flow, force constants, THERMACOND) are
   drawn in :ref:`agent-flow`.

Every FOCEX and THERMACOND folder holds two scripts that remake its plots and can be edited:
``makeplots.sh`` (gnuplot) and ``pyplots.py`` (matplotlib).

How it runs
-----------

* *Workstation*: the agent runs VASP (with the ranks of page 1), FOCEX, the plots and THERMACOND here.
* *SLURM, GUI on the cluster* (``sbatch`` found): every DFT stage, and THERMACOND, is submitted
  (``submit_all.sh``: all supercells at once, DFPT after the SCF, ``collect.py`` after the supercells). The
  GUI checks ``squeue`` every 30 s and goes on when the jobs are gone. A stage sent three times without
  finishing stops the run. FOCEX runs where the GUI runs (4 threads).
* *SLURM, GUI elsewhere* (no ``sbatch``): each stage becomes a bundle in the project's ``bundles/`` folder:

  .. code-block:: bash

     tar xzf Cu2O_vasp_snaps_<date>.tar.gz
     cd Cu2O && ./submit_all.sh       # all supercells at once; DFPT after the SCF; collect.py at the end
     squeue -u $USER                  # wait until the jobs are gone
     ./pack_results.sh                # -> results_<...>.tar.gz

  Import ``results_*.tar.gz`` on the Progress page: the run goes on by itself.

For the supercells the last job runs ``04_supercells/collect.py`` (Python standard library), which does what
``read_outcar.x`` does: ``FORCEDISP1``, ``POSCAR1`` and ``stress.params`` with the same checks.

KPAR and NCORE are set in every INCAR for the ranks the job runs with, and set again (up or down) when the
ranks change before a step runs (``bundle.py``: ``kpar_ncore``, ``fit_parallel``):

* relaxation, SCF (small cells): KPAR = the largest divisor of the ranks not above the irreducible k-points
  (k-point groups scale almost perfectly); AlAs, 8x8x8 mesh, 29 k-points, 14 ranks: KPAR 14, NCORE 1;
* supercells (20 atoms or more): the divisor with the shortest time, k-point rounds ceil(nk/KPAR) against the
  ranks of a group (n/KPAR)^0.8 (an assumed band/FFT efficiency, not measured); 14 ranks, 8 k-points: KPAR 2
  (4 rounds of 7 ranks), not 7 (2 rounds, half the groups idle in the second);
* NCORE: the largest divisor of the ranks of a group not above its square root (VASP wiki, NCORE);
* DFPT (LEPSILON or LCALCEPS): KPAR = NCORE = 1, as VASP-Flow writes it; the VASP wiki states no such limit,
  so this is the safe choice, not a measured best;
* KPAR or NCORE you give (an INCAR block line or a ``KPAR:`` keyword) are kept, made a divisor of the ranks.

Which values are fastest on your machine is only shown by timing a run; 14 ranks have the divisors 1, 2, 7
and 14 only, 12 or 16 ranks leave more choice.

The k-mesh and the supercell
----------------------------

The recommended choice, and the default, is the exact-mesh rule of the agent: the supercell runs use a Gamma
mesh with exactly the k-points of the mesh of the relaxation and SCF of the primitive cell. This guarantees
that the forces and the pressure calculated in the supercell agree with those calculated in the primitive
cell. The page shows what the present settings give, taken from the agent's own functions:

- under the k-mesh box, the mesh of the relaxation and SCF; a coarse or fine mesh is raised to the nearest
  multiples of the supercell (fcc argon: 10x10x10 becomes 12x12x12);
- in the supercell list, the small and the large supercell that this mesh allows (for fcc and bcc these are
  multiples of the primitive cell: no multiple of the cubic cell has such a mesh);
- under the supercell, the mesh of the supercell runs, also shown in the box *KPOINTS of the supercell runs*.

Any other choice is accepted: a supercell of your own (9 integers) without such a mesh, the box *small /
large: only supercells whose k-mesh has exactly the k-points ...* unticked (the supercell is then chosen for
its size alone, ``EXACT_KMESH: off``), or a KPOINTS file of your own for the supercell runs that is another
mesh. The page then shows a warning under the supercell: it is not guaranteed that the forces and the
pressure calculated in the supercell agree, with this k-mesh choice, with those calculated in the primitive
cell; and, as the recommendation that guarantees the agreement, the supercell and meshes of the strict rule.
**Use the recommended** takes them over. If you keep your choice, **Save** asks you to confirm it once
(nothing is written before you do); the run then goes on with your supercell and KPOINTS, and the warning is
repeated in the notes and by the agent in ``report.log``. Once the relaxation is done its mesh is fixed, and
the same check is made against that mesh when you change the supercell.

A ``KPOINTS_SNAPS`` block that version 0.2 or 0.3 of the GUI wrote by itself is removed at the next save or
before the supercells are made: the agent writes that mesh now.

The input files
---------------

The five FOCEX files are shown as FOCEX will get them, each line with a comment after its values. A file you
change on the page is kept in the instruction file (as a block) and used as it is; **Back to the generated
file** undoes that. Only files you edit are kept: Save does not freeze the others, and a change of comments or
spacing alone is no edit. ``structure.params`` always gets the relaxed lattice and positions (POSCAR0, in its atom
order) after the relaxation, keeping your other lines; ``dielectric.params`` gets the DFPT result unless you typed
Born charges yourself.

Projects
--------

The project list at the top of page 2 holds the agent projects of the working folder and every project
opened or made elsewhere; its settings are read from the instruction file (also for one made by hand or by
aladyn-gui 0.1). **Open a folder…** browses the folders of this computer (projects marked ▶, or type a path)
and opens a project anywhere; it is listed from then on. **New project with these settings** starts a new
project from the open one: every setting and the POSCAR are kept, you give a name (and folder) and change
what differs.

**New project from this one** (Progress page, *More*) keeps the relaxed cell, the SCF and DFPT, and makes the
snapshots again with another temperature, supercell or number of snapshots. A second supercell
(``FORCEDISP2``) is a separate project.

Only VASP is supported for now; the code-specific parts (job lines, result files) are in
``FOCEX/AGENT/bundle.py`` (``DFT_CODES``), so that Quantum ESPRESSO or SIESTA can be added there.

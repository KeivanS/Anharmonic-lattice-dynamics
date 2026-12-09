.. _aladyn-gui:

ALADYN GUI: the whole calculation in a browser
==============================================

``aladyn-gui`` (``GUI/aladyn-gui.py``, version 0.2, 2026-12-08) sets up and runs a calculation from a
POSCAR to phonons and the thermal conductivity: VASP relaxation, SCF and Born charges, SC-SNAPS snapshots,
the supercell VASP runs, FOCEX and THERMACOND. Underneath it is the FOCEX agent (:doc:`runfocexagent`):
each project is an agent project folder, and the GUI writes its instruction file and runs its tasks.

The user's guide, step by step: ``GUI/aladyngui_manual.pdf`` in the repository.

Starting it
-----------

.. code-block:: bash

   ./configure                       # once (--install the first time); checks Flask too
   make                              # builds ALADYN and links aladyn-gui into ~/ALADYN/bin
   aladyn-gui --workdir ~/calc       # projects go in ~/calc (any folder; made if missing)

The page http://localhost:5070 opens in your browser (if not, open it yourself; ``--no-browser`` to skip);
the GUI runs in the terminal until Ctrl-C. It needs the agent's Python environment (numpy, spglib, pymatgen,
VASP-Flow) and Flask (``pip install flask`` in that environment).

On a cluster, start it on the login node and reach it from your computer through an ssh tunnel:

.. code-block:: bash

   ssh -L 5070:localhost:5070 you@cluster      # then, on the cluster: cd /scratch/you && aladyn-gui
                                               # and open http://localhost:5070 on your computer

Three pages
-----------

**1 System**: where the calculations run, set once per computer (saved in ``~/.aladyn/gui-system.json``).

* *This workstation*: the VASP command, its version (read from the binary; r2SCAN needs VASP 6, so with
  VASP 5 the default functional is PBEsol), the MPI launcher and the number of ranks (default: the physical
  cores less 2, left for other work; hardware threads of Hyper-Threading are not counted, VASP gains nothing from them),
  the THERMACOND binary.
* *HPC cluster (SLURM)*: account, partition, nodes and tasks per node, walltimes, memory, the MPI launcher,
  the VASP and THERMACOND commands on the cluster, ``module load`` lines and more ``#SBATCH`` lines.
* For both: the POTCAR library and the FOCEX, SC-SNAPS and read_outcar binaries where the GUI runs.

The page checks each item (found / not found) before you go on.

**2 Calculation**: one page, top to bottom.

0. *Project*: open one, or give a name and the folder of the calculations (full path; default the work folder
   / name). The folder is made if it does not exist; a folder that already holds files is not used.
1. *Structure*: the POSCAR (file or paste). The GUI shows the primitive cell, space group and conventional
   cell at once. Tick "already relaxed" only if it was relaxed with the same settings.
2. *VASP*: functional, accuracy, k-mesh of the relaxation and SCF (coarse, fine or n1 n2 n3), and where the
   Born charges and epsilon_inf come from: DFPT when the SCF shows a gap (default), DFPT always, typed by
   you in ``dielectric.params``, or none. Optional INCAR tags for every step, the relaxation, the SCF and DFPT.
3. *What to compute*: FOCEX, or FOCEX + THERMACOND (this switches the cubic force constants on).
4. *FOCEX*: the supercell (small or large, shown with its size and face distance, or your 9 integers), the
   number of snapshots (suggested from the supercell size and the force-constant ranks: about 15000
   force components for harmonic + cubic, 10 to 100 snapshots), the displacements (rms target or
   temperature), the force-constant ranks and shells, and the five FOCEX input files, editable. Under
   "VASP of the supercell runs": their INCAR tags and their KPOINTS. The KPOINTS box shows the Gamma mesh the
   supercells get (same k-spacing as the relaxation and SCF; for fcc/bcc no supercell mesh unfolds exactly onto
   the primitive one, and the GUI writes this mesh before the supercell runs); edit it to use your own.
5. *THERMACOND*: RTA + iterative or direct solution, or linewidths only. The q mesh (shown: about 1000
   k-points per atom), the temperatures (Tmin Tmax number, shown: 100 900 9) and the solver of the full
   solution, a menu that follows the choice: iterative (0, default) or matrix-free GMRES (2) for the iterative
   job; GMRES on the full collision matrix (0, default) or SVD (1) for the direct one; none for linewidths.

**Save** writes the settings and copies of the input files as they stand to ``<project>/inputs/``: the
POSCAR given, ``relax/INCAR``, ``relax/KPOINTS``, ``relax/POSCAR``, ``focex/*.params`` and
``thermacond/latdyn.params``. The runs do not read that folder (each step writes its own files when it starts);
change the inputs on the page. Every file whose content a save changes is named in the notes ("overwritten").
**Save and start** runs every step without stopping. Settings of a step that is done (or under way) are
locked; changing the relaxation settings before the relaxation has run writes its inputs again and moves
the old outputs to ``01_relax/previous_<k>/``.

**3 Progress and results**: the steps with their status and messages, the output of the run, ``report.log``,
the instruction file, the results (fit error, equations/unknowns, highest frequency, lowest omega^2, band
gap, Born charges), the PDF plots, the snapshot histograms, and the input files as FOCEX reads them now.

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
``read_outcar.x`` does: ``FORCEDISP1``, ``POSCAR1`` and ``stress.params`` with the same checks. KPAR and NCORE
in the INCARs are fitted to the number of ranks each job runs with.

The k-mesh and the supercell
----------------------------

The agent requires the supercell runs to use a mesh that unfolds exactly onto the primitive mesh of the
relaxation and SCF. The GUI chooses the relax/SCF mesh for that: if the coarse or fine mesh does not fit the
supercell, it takes the nearest one that does (``KMESH`` in the instruction file, after a comment
``# k-mesh: coarse, made commensurate with the supercell``). For an fcc or bcc lattice with a supercell of
the cubic cell no Gamma mesh of the primitive cell fits; then, before the supercell runs, the GUI writes a
``KPOINTS_SNAPS`` block with a Gamma mesh of the same k-spacing (the agent's own mesh) and notes it in
``report.log``.

The input files
---------------

The five FOCEX files are shown as FOCEX will get them, each line with a comment after its values. A file you
change is kept in the instruction file (as a block) and used as it is; **Back to the generated file** undoes
that. ``structure.params`` gets the relaxed lattice and positions after the relaxation, keeping your other
lines; ``dielectric.params`` gets the DFPT result unless you chose to type it.

Projects
--------

The project list at the top of page 2 opens any agent project in the working folder, also one made by hand
or by aladyn-gui 0.1: its settings are read from the instruction file.

**New project from this one** (Progress page, *More*) keeps the relaxed cell, the SCF and DFPT, and makes the
snapshots again with another temperature, supercell or number of snapshots. A second supercell
(``FORCEDISP2``) is a separate project.

Only VASP is supported for now; the code-specific parts (job lines, result files) are in
``FOCEX/AGENT/bundle.py`` (``DFT_CODES``), so that Quantum ESPRESSO or SIESTA can be added there.

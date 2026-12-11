# Test of the normal / umklapp rule (THERMACOND/umklapp.f90)

`check.py` holds an independent Python implementation of the rule (Peierls, closed first Brillouin zone) and
compares it pair by pair with the Fortran module.

```bash
gfortran -O2 -fcheck=all -o driver.x driver.f90 ../../umklapp.f90 main.f90   # driver.f90: stubs of the THERMACOND modules
python3 check.py lattices          # 7 lattices x 5 meshes (even, odd, anisotropic) + point-group invariance
THERMACOND_DUMP_NU=1 tcond-*.x     # in a run folder: writes nu_flags.dat (every pair of mesh points)
python3 check.py run <run folder>  # compares nu_flags.dat, using the run's KPOINT.MP and lat_fc.dat
```

Expected: `TOTAL DISAGREEMENTS 0` and `THERMACOND /= Python: 0` (2026-12-11: fcc, bcc, hexagonal, monoclinic,
triclinic, rhombohedral, tetragonal; Ge 4^3, 5^3 and AlAs 6^3, 7^3 runs).

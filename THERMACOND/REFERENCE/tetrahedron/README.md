# Tetrahedron integration: analytic test (2026-12-06)

`tet_analytic.f90` calls THERMACOND's own routines (`make_kp_reg_tet`, `eigen_tet0`, `weight_tet` -- the one
`calculate_FGR_mpi2` uses -- `weight_tet0`, `tet_sum`) on the band E(k) = |k|^2, k folded into the Wigner-Seitz
cell of the reciprocal lattice. Inside the inscribed sphere (|k| < kL) the exact results are

* DOS per mesh point: g(e) = 2 pi sqrt(e) / V_BZ
* weighted: (1/N^3) sum_k k_x^2 delta(e - E_k) = (e/3) g(e)
* sum rule over the whole band: int g(e) de = 1 (Simpson, 20000 intervals); this fails if the six
  tetrahedra do not fill each mesh cell exactly once.

It also checks that the corner labels (`get_k_info`) match the mesh of `make_kp_reg_tet`.
Lattices: `fcc` (Ge reciprocal vectors; shortest diagonal from corner 000) and three skewed cells whose
shortest main diagonal starts at corner 010 (`skew1`, the diagonal of the old fixed split), 100 (`skew2`),
001 (`skew3`), so every branch of `tet_path` is used.

Run: `./run_test.sh <THERMACOND obj_mpi folder of a build>` (needs the build's mpif90; on the Mac with
`OMPI_FC=/opt/homebrew/bin/gfortran SDKROOT=$(xcrun --show-sdk-path)`).

## Results (relative DOS error at k = 0.4, 0.6, 0.8 kL; same for weight_tet and weight_tet0)

| lattice | N | this version | before (fixed diagonal, single precision) |
|---|---|---|---|
| fcc | 8 | -5.6e-2 -2.0e-2 -1.1e-2 | -1.4e-1 -4.1e-2 -1.6e-3 |
| fcc | 16 | -1.1e-2 -6.2e-3 -3.7e-3 | -1.9e-2 -1.3e-2 -6.0e-3 |
| fcc | 32 | -3.7e-3 -2.2e-3 -1.4e-3 | -6.0e-3 -3.8e-3 -2.6e-3 |
| fcc | 64 | -1.4e-3 -6.7e-4 -3.5e-4 | |
| skew1 (010) | 16 | -1.8e-2 -5.5e-3 -7.0e-3 | identical (same tetrahedra) |
| skew2 (100) | 32 | -4.9e-3 -2.7e-3 -1.1e-3 | -6.3e-3 -3.1e-3 -1.7e-3 |
| skew3 (001) | 32 | -8.5e-3 -4.5e-3 -2.3e-3 | |

* fcc, this version: the k_x^2-weighted error equals the DOS error to all printed digits (isotropic;
  observed, not proven in general); with the old split it did not (N=16: -4.0e-2 against -1.9e-2).
* Sum rule: 8e-16 (fcc, N=8), else <= 5e-7 (the Simpson error on the kinked DOS).
* Before the guard fix, fcc N=8 gave NaN in the sum rule: a tetrahedron with two corners at exactly
  E = 0.36044571 and the energy equal to them (0/0 in the first branch of the weights).
* Ge 6x6x6 job 2, 300 K (the Ge inputs of the THERMACOND regression runs, `~/PROJECTS/consolidate-ref/inputs/thermacond_j2_6`
  on the author's Mac, not the `Ge-example` folder): RTA 30.736, full 32.468 W/mK, xx = yy = zz; the old code 30.990,
  32.563 (32.584/32.568/32.537). 1 and 3 OpenMP threads: every output file identical apart from
  times and the thread count in `phonlog.dat`.

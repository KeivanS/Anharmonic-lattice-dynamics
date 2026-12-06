#!/bin/bash
# Analytic test of THERMACOND's tetrahedron integration (see README.md).
# Usage: run_test.sh <THERMACOND object folder of a finished build, e.g. ../../obj_mpi>
# Builds tet_analytic.x against that build's objects (all but kappa.o) with the same mpif90 and runs it.
set -e
O=$(cd "$1" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
objs=""
for f in "$O"/*.o; do case $f in *kappa.o) ;; *) objs="$objs $f";; esac; done
mpif90 -O2 -fopenmp -ffree-line-length-0 -I"$O" -J"$work" "$here/tet_analytic.f90" $objs -o "$work/tet_analytic.x"
cd "$work"
for N in 8 16 32; do ./tet_analytic.x $N fcc; done
for L in skew1 skew2 skew3; do ./tet_analytic.x 16 $L; grep MAKE_KP_REG_TET tet_analytic.log; done
echo "work folder: $work"

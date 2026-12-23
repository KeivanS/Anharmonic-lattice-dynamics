FF=gfortran 
# make: optimised, the SVDs on OpenMP threads (OMP_NUM_THREADS; default all cores).
# make DEBUG=1: the earlier build with array-bound checks (slower; for finding bugs).
# -O3 against -O2 -fcheck=all (2026-11-04): frequencies, FCs, thermo identical in the 4 regression
# cases and HfO2 (exact model); mech.dat and log differ only in quantities that are 0 (1e-9);
# HfO2 7843 s -> 6520 s before the OpenMP SVD. Switching between the two: make clean first.
ifeq ($(DEBUG),1)
  FLAGS = -O2 -fcheck=all -fbacktrace -fopenmp
else
  FLAGS = -O3 -fopenmp
endif
#FLAGS =-O2 -fcheck=all #-fimplicit-none  -fbacktrace -Wimplicit-interface -Wimplicit-procedure
#         -Wall -Wextra #-MMD -MP

-include $(OBJ:.o=.d)

#FLAGS=-fcheck=all -fimplicit-none -Wimplicit-interface -Wimplicit-procedure -Wall -Wextra -fbacktrace -g #-O2 #-framework Accelerate #-std=f2008  # -llapack -lblas   -fbacktrace #-Wall #-p #for profiling with gprof

# other gfortran compile options  useful for debugging:
# -fcheck=all -Wsurprising -Wextra -Wall -std=f2018 -fbounds-check -fcheck=array-temporaries

# the modules shared with THERMACOND are in ../common (one file per module)
vpath %.f90 ../common
COMMON = constants.f90 params.f90 geometry.f90 ios_mod.f90 atoms_force_constants.f90 \
  lattice.f90 svd_stuff.f90 linalgb.f90 phonons.f90 gruneisen.f90 point_group.f90 ibz.f90 omp_threads.f90 band_path.f90

SUBF90 = \
  $(COMMON) \
  fc34_range.f90 \
  tools.f90 \
  kpoints.f90 \
  fourier_stuff.f90 \
  born.f90 \
  ewald.f90 \
  coulomb_lr.f90 \
  ewald_born.f90 \
  dyn_modules.f90 \
  modules_tetra.f90 \
  aux_na.f90 \
  nonanal.f90 \
  dielectric.f90 \
  given_fcs.f90 \
  fc_read_clusters.f90 \
  ios.f90 \
  fit_diagnostics.f90 \
  fc2_disorder.f90 \
  force_error.f90 \
  svd_ridge.f90 \
  lasso_lars.f90 \
  lasso_constrained.f90 \
  lasso.f90 \
  constrained_fit.f90 \
  invariance_ranks.f90 \
  extratools.f90 \
  others.f90 \
  fc34_maps.f90 \
  setup_amatrix.f90 \
  force_constant_symmetries.f90 \
  ewald_cell.f90 \
  broyden.f90 \
  relax_reference.f90 \
  dynamical.f90 \
  fc_export.f90 \
  zhegv.f

MAIN=focex.f90 
PH=ph.f90

# dependency graph
# fc_modules
#      ↓
# born / ewald
#      ↓
# nonanalytical
#      ↓
# dynamical / fourier / tools
#      ↓
# main

# declare the list of object files associated with the .f90 files
SUBO=$(addsuffix .o, $(basename $(SUBF90)))
MAINO=$(addsuffix .o, $(basename $(MAIN)))
PHO=$(addsuffix .o, $(basename $(PH)))

# combine many of them into one name "ALL" ; used for backup
ALL=$(SUBF90) $(MAIN) structure.params dielectric.params default.params kpbs.params latdyn.params Makefile 


# this is how to attach today's date to the backup .tar file
# contains time up to minutes
M=`date "+%F-%k_%M"`       
# below contains seconds as well as minutes and everything else
A=`date "+%F_%T"`
B=`date "+%F"`
ver=10.1
backup=FCX_$(ver)_$(M)
arch=focex_$(ver)_$(M)
exe=focex-$(ver).x
# where the executables go (the top-level make passes its own)
DESTDIR ?= ~/ALADYN/bin

$(exe): $(SUBO) $(MAINO) 
	$(FF) $(FLAGS)  -o $@  $^  
	echo 'executable was made on' $A
	mkdir -p $(DESTDIR)
	mv $(exe)  $(DESTDIR)

ph.x: $(SUBO) $(PHO)
	$(FF) $(FLAGS)  -o $@  $^  
	echo 'executable was made on' $A
	mkdir -p $(DESTDIR)
	mv ph.x  $(DESTDIR)
#
# rules to make the "simple" object files from sources
%.o: %.f90
	$(FF) $(FLAGS) -c $<
%.o: %.f
	$(FF) $(FLAGS) -c $<

# tests , cleanup and archiving
write:
	echo $(A) $(B) $(M) $(arch) $(backup) 
clean:
	rm  *.o *.mod 
backup:
	mkdir $(backup)
	cp $(ALL) $(backup)
#	tar -cvf focex.tar $(backup)
#	gzip focex.tar

archive:
	tar -a -cvf $(arch) $(ALL)

# $@ is the name of the file to be made
# $? is the names of the changed dependents 
# $< the name of the related file that caused the action
# $* the prefix shared by target and dependent files

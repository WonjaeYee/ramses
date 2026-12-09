# Compile note
# 2026.01.08
# using updated RTZ module, do the Stromgren test again
# to use a reflective boundary condition, stellar radiation is divided by 8

#############################################################################
# If you have problems with this makefile, contact Romain.Teyssier@gmail.com
#############################################################################
# Compilation time parameters

# Do we want a debug build? 1=Yes, 0=No
DEBUG = 0
# Number of non-advected cell variables (unoadvect), e.g. 1 for the measured cooling cost (cost_measured)
NVARNOADVECT = 0
# Do we want to test coverage?
GCOV = 0
# Compiler flavor: GNU or INTEL
COMPILER = INTEL
# Size of vector cache
NVECTOR = 1
# Number of dimensions
NDIM = 3
# Float precision size
NPRE = 8
# hydro/mhd/rhd solver
SOLVER = hydro
# Patch
PATCH =
# Use RT? 1=Yes, 0=No
RT = 0
# Use RTZ? 1=Yes, 0=No (note, do not set both RT and RTZ to 1!)
RTZ = 1
# Use CALIMA dust and PAH chemistry modelling? 1=Yes, 0=No
CALIMA = 1
# Use turbulence? 1=Yes, 0=No (requires fftw3)
USE_TURB = 1
TURB_GRID_SIZE = 64
# Use MPI? 1=Yes, 0=No
MPI = 1
MPIF90 = mpiifort
# Root name of executable
EXEC = ramses
# Number of additional energies
NENER = 1
# Use Grackle cooling? 1=Yes, 0=No
GRACKLE = 0
# Number of metal species
NMETALS = 10
# Use ATON? 1=Yes, 0=No
ATON = 0
# Number of photon groups for RT
NGROUPS = 8
# Number of passive scalars
NPSCAL = 1
# Light MPI communicator structure (for > 10k MPI processes)
LIGHT_MPI_COMM = 0

# Scalar quantities for RTZ ions
N_HYDROGEN_IONS = 2
N_H2 = 1
N_HELIUM_IONS = 3
N_CARBON_IONS = 7
N_NITROGEN_IONS = 6
N_OXYGEN_IONS = 6
N_NEON_IONS = 6
N_MAGNESIUM_IONS = 6
N_SILICON_IONS = 6
N_SULFUR_IONS = 6
N_IRON_IONS = 6
CO = 1

# Individual stars
INDI_STAR = 1

# test purpose
# - static sink
STATIC_SINK = 0
# - no radiative feedback
NO_FEEDBACK_RAD = 0
# - no kinematic feedback (wind ejecta)
NO_FEEDBACK_KIN = 0
# - divide photon rate with 8 for reflective boundary conditions
ONE_EIGHTH_TEST = 0
# - to keep photons, skip the RTZ cooling step
SKIP_RTZ_COOLING = 0
# - stellar ejecta only from MIST module (no portinari, no pop III, no SNIa)
USE_ONLY_MIST = 0

# Number of ions for RT
ifeq ($(RTZ),1)
NIONS := $(N_HYDROGEN_IONS)+$(N_H2)+$(N_HELIUM_IONS)
NIONS := $(NIONS)+$(N_CARBON_IONS)+$(N_NITROGEN_IONS)+$(N_OXYGEN_IONS)
NIONS := $(NIONS)+$(N_NEON_IONS)+$(N_MAGNESIUM_IONS)+$(N_SILICON_IONS)
NIONS := $(NIONS)+$(N_SULFUR_IONS)+$(N_IRON_IONS)
else
# For normal ramses RT, we set this by hand
# use 1 for HI+HII, +1 for added H2, +2 for added HeI, HeII, HeIII
NIONS = 0
endif

# Scalar quantitites for CALIMA
NDUST = 4
NPAH = 2
NDCHEMTYPE = 2
# Two-moment grain-size distribution? 1 = every PAH and dust bin also carries its number (calima/dust_gsd.f90)
NGSD = 0

# Compute NVAR
NHYDRO = 2+$(NDIM)
ifeq ($(SOLVER),mhd)
   NHYDRO = 8
endif
NVAR := $(NHYDRO)+$(NENER)+$(NPSCAL)+$(NMETALS)
ifeq ($(RT),1)
   NVAR := $(NVAR)+$(NIONS)
endif
ifeq ($(RTZ),1)
   NVAR := $(NVAR)+$(NIONS)
endif
ifeq ($(CO),1)
   NVAR := $(NVAR)+1
endif
ifeq ($(CALIMA),1)
   NVAR := $(NVAR)+$(NDUST)+$(NPAH)
   ifeq ($(NGSD),1)
      NVAR := $(NVAR)+$(NDUST)+$(NPAH)
   endif
endif

# Set to one to use 'include "mpif.h"' instead of more recent "use mpi"
OLD_MPI_SUPPORT = 0
#############################################################################
GITBRANCH = $(shell git rev-parse --abbrev-ref HEAD)
GITHASH = $(shell git log --pretty=format:'%H' -n 1)
GITREMOTE = $(shell git config --get branch.$(GITBRANCH).remote)
GITREPO = $(shell git config --get remote.$(GITREMOTE).url)
BUILDDATE = $(shell date +"%D-%T")
BUILDCOMMAND =${MAKE} ${MAKEFLAGS}
DEFINES = -DNVECTOR=$(NVECTOR) -DNDIM=$(NDIM) -DNPRE=$(NPRE) -DNENER=$(NENER) \
          -DNVAR=$(NVAR) -DNHYDRO=$(NHYDRO) -DSOLVER$(SOLVER)
ifeq ($(ATON),1)
   DEFINES += -DATON
endif
ifeq ($(GRACKLE),1)
   DEFINES += -Dgrackle
endif
ifeq ($(OLD_MPI_SUPPORT),1)
   DEFINES += -DMPI_OLD
endif
ifeq ($(RT),1)
   DEFINES += -DRT -DNIONS=$(NIONS) -DNGROUPS=$(NGROUPS)
endif
ifeq ($(RTZ),1)
   DEFINES += -DRT -DRTZ -DNIONS=$(NIONS) -DNGROUPS=$(NGROUPS)
   DEFINES += -DN_HYDROGEN_IONS=$(N_HYDROGEN_IONS)
   DEFINES += -DN_HELIUM_IONS=$(N_HELIUM_IONS)
   DEFINES += -DN_CARBON_IONS=$(N_CARBON_IONS)
   DEFINES += -DN_NITROGEN_IONS=$(N_NITROGEN_IONS)
   DEFINES += -DN_OXYGEN_IONS=$(N_OXYGEN_IONS)
   DEFINES += -DN_NEON_IONS=$(N_NEON_IONS)
   DEFINES += -DN_MAGNESIUM_IONS=$(N_MAGNESIUM_IONS)
   DEFINES += -DN_SILICON_IONS=$(N_SILICON_IONS)
   DEFINES += -DN_SULFUR_IONS=$(N_SULFUR_IONS)
   DEFINES += -DN_IRON_IONS=$(N_IRON_IONS)
   DEFINES += -DN_H2=$(N_H2)
   DEFINES += -DNMETALS=$(NMETALS)
ifeq ($(CO),1)
   DEFINES += -DCO
endif
endif
ifeq ($(USE_TURB),1)
   DEFINES += -DUSE_TURB -DTURB_GRID_SIZE=$(TURB_GRID_SIZE)
endif
ifeq ($(LIGHT_MPI_COMM), 1)
   DEFINES += -DLIGHT_MPI_COMM
endif
ifeq ($(CALIMA),1)
   DEFINES += -DCALIMA -DNDUST=$(NDUST) -DNPAH=$(NPAH) -DNDCHEMTYPE=$(NDCHEMTYPE) -DNGSD=$(NGSD)
endif

# For individual stars
ifeq ($(INDI_STAR), 1)
   DEFINES += -DINDIVIDUAL_SINK_STARS
endif

# test purposes
ifeq ($(STATIC_SINK), 1)
   DEFINES += -DSTATIC_SINK
endif
ifeq ($(NO_FEEDBACK_RAD), 1)
   DEFINES += -DNO_FEEDBACK_RAD
endif
ifeq ($(NO_FEEDBACK_KIN), 1)
   DEFINES += -DNO_FEEDBACK_KIN
endif
ifeq ($(ONE_EIGHTH_TEST), 1)
   DEFINES += -DONE_EIGHTH_TEST
endif
ifeq ($(SKIP_RTZ_COOLING), 1)
   DEFINES += -DSKIP_RTZ_COOLING
endif
ifeq ($(USE_ONLY_MIST), 1)
   DEFINES += -DUSE_ONLY_MIST
endif
ifeq ($(DEBUG), 1)
   DEFINES += -DDEBUG
endif
ifneq ($(NVARNOADVECT), 0)
   DEFINES += -DNVARNOADVECT=$(NVARNOADVECT)
endif

#############################################################################
# Fortran compiler options and directives
# FFLAGS = -cpp $(DEFINES) -O3 -ffree-line-length-none -fimplicit-none -fPIE -g -fbacktrace
# #FFLAGS = -cpp -O0 -free -fallow-argument-mismatch $(DEFINES)  -g -fbacktrace #-cpp $(DEFINES) -O3 -ffree-line-length-none -fimplicit-none -fPIE -g -fbacktrace
# F90 = $(MPIF90)
# FC = gfortran -O3 -ffree-line-length-none -fimplicit-none -fPIE -g -fbacktrace

# temporal use to traceback NaN errors
# FFLAGS = -cpp $(DEFINES)
# F90 = $(MPIF90) -O0 -ffree-line-length-none -fimplicit-none -fPIE
# FC  = gfortran  -O0 -ffree-line-length-none -fimplicit-none -fPIE
# 
# F90 += -g -fbacktrace -ffpe-trap=invalid,zero,overflow -fcheck=bounds
# FC  += -g -fbacktrace -ffpe-trap=invalid,zero,overflow -fcheck=bounds

# GNU compiler (gfortran)
ifeq ($(COMPILER),GNU)
   FFLAGS = -cpp $(DEFINES)
   ifeq ($(MPI),1)
      F90 = $(MPIF90)
      FC = gfortran
   else
      F90 = gfortran
      FC = gfortran
      FFLAGS += -DWITHOUTMPI
   endif
   F90 += -ffree-line-length-none -fimplicit-none -fPIE
   FC += -ffree-line-length-none -fimplicit-none -fPIE
   ifeq ($(GCOV),1)
         F90 += -O0 -fprofile-arcs -ftest-coverage
   else
      ifeq ($(DEBUG),1)
         F90 += -g -O3 -fbacktrace -fbounds-check -Wuninitialized -Wall
         # FFLAGS += -ffpe-trap=zero,underflow,overflow,invalid -finit-real=nan
      else
         F90 += -O3
      endif
   endif
endif

# # Intel compiler
ifeq ($(COMPILER),INTEL)
   FFLAGS = -cpp $(DEFINES)
   ifeq ($(MPI),1)
      F90 = $(MPIF90)
      FC = ifort
      FFLAGS += -DNOSYSTEM
   else
      F90 = ifort
      FC = ifort
      FFLAGS += -DWITHOUTMPI
   endif
   F90 += -fp-model source
   FC += -fp-model source
   ifeq ($(DEBUG),1)
      F90 += -warn all -O0 -g -traceback -check bounds
      FFLAGS += -fpe0 -init=zero -init=arrays
   else
      F90 += -O3
      # FFLAGS += -fpe0 -init=zero -init=arrays -heap-arrays 10 -g -traceback -check bounds -check pointers -check uninit -fpe0
   endif
endif

#############################################################################
MOD = mod
#############################################################################
# MPI librairies
LIBMPI =
#LIBMPI = -lfmpi -lmpi -lelan

# --- CUDA libraries, for Titane ---
LIBCUDA = -L/opt/cuda/lib  -lm -lcuda -lcudart

ifeq ($(GRACKLE),1)
   # Add include and library install path for grackle and hdf5 here
   LIBS_GRACKLE = -L$(HOME)/local/lib -lgrackle -lhdf5 -lz -lgfortran -ldl
   LIBS_OBJ     = -I$(HOME)/local/include -DCONFIG_BFLOAT_8 -DH5_USE_16_API -fPIC
endif
ifeq ($(USE_TURB),1)
   LIBS_TURB = -L$(HOME)/local/lib -lfftw3
   LIBS_OBJ_TURB = -I$(HOME)/local/include -lfftw3
   LIBS_TURB = -L$(LD_LIBRARY_PATH) -lfftw3
   LIBS_OBJ_TURB = -I$(LD_LIBRARY_PATH)/../include -lfftw3
#    FFTW_LIBRARY_PATH = /opt/homebrew/opt/fftw
#    LIBS_TURB = -L$(FFTW_LIBRARY_PATH)/lib -lfftw3
#    LIBS_OBJ_TURB = -I$(FFTW_LIBRARY_PATH)/include -lfftw3
endif
LIBS = $(LIBMPI) $(LIBS_GRACKLE) $(LIBS_TURB)
#############################################################################
# Sources directories are searched in this exact order
VPATH = $(PATCH):../$(SOLVER):../aton:
ifeq ($(RT),1)
   VPATH += ../rt:
endif
ifeq ($(USE_TURB),1)
   VPATH += ../turb:
endif
ifeq ($(RTZ),1)
   VPATH += ../rt:
   VPATH += ../rtz:
endif
ifeq ($(CALIMA),1)
   VPATH += ../calima:
endif
VPATH += ../hydro:../pm:../poisson:../amr:../io:
###
# For individual stars
ifeq ($(INDI_STAR),1)
   VPATH += ../patch/indi_star:../patch/rt/stars-are-sinks:
endif
#############################################################################
# All objects
MODOBJ = mpi_mod.o amr_parameters.o amr_commons.o amr_constants.o random.o pm_parameters.o sink_feedback_parameters.o \
         pm_commons.o poisson_parameters.o collapse_parameters.o dump_utils.o constants.o safe_math_module.o file_module.o
ifeq ($(GRACKLE),1)
   MODOBJ += grackle_parameters.o
endif
MODOBJ += poisson_commons.o hydro_parameters.o hydro_commons.o \
          cooling_module.o bisection.o sparse_mat.o clfind_commons.o \
          gadgetreadfile.o write_makefile.o write_patch.o write_gitinfo.o \
          metal_yields_module.o sink_sn_feedback.o
ifeq ($(CALIMA),1)
   # the dust modules use rt_parameters / rt_hydro_commons when RT is on: build them first
   ifeq ($(RTZ),1)
      MODOBJ += rtz_module.o rt_parameters.o molecules_module.o rt_hydro_commons.o
   else ifeq ($(RT),1)
      MODOBJ += rt_parameters.o rt_hydro_commons.o
   endif
   MODOBJ += dust_utils.o dustbin_types.o dust_commons.o dust_gsd.o dust_gsd_closure.o dust_gsd_pieces.o dust_gsd_remap.o dust_gsd_sinks.o dust_gsd_collisions.o dust_gsd_collide.o \
               dust_gsd_exchange.o dust_gsd_update.o dust_charging.o dust_gsd_isrf.o dust_gsd_charging.o dust_gsd_optics.o dust_cooling.o \
               dust_photophysics.o dust_radpressure.o dust_dynamics.o dust_seeding.o  \
               dust_surface_chemistry.o dust_rates.o dust_solver.o dust_interface.o \
               dust_init.o dust_test.o
endif
ifeq ($(RT),1)
   ifneq ($(CALIMA),1)
      MODOBJ += rt_parameters.o rt_hydro_commons.o
   endif
   MODOBJ += coolrates_module.o rt_spectra.o rt_cooling_module.o rt_flux_module.o
endif
ifeq ($(RTZ),1)
   ifeq ($(CALIMA),0)
      MODOBJ += rtz_module.o rt_parameters.o molecules_module.o rt_hydro_commons.o
   endif
   MODOBJ += cross_sections_module.o \
             rt_spectra.o rt_flux_module.o \
             collisional_ionization_module.o recombination_module.o \
             cosmic_ray_ionization_module.o photoionization_UVB_module.o \
             dust_recombination_module.o charge_exchange_module.o \
             rtz_coolrates_module.o rtz_cooling_module.o movie_lines_module.o
endif
ifeq ($(USE_TURB),1)
   MODOBJ += turb_parameters.o turb_commons.o
endif
ifeq ($(INDI_STAR),1)
   MODOBJ += use_mist.o imf_module.o
endif

AMROBJ = read_params.o init_amr.o init_time.o init_refine.o tracer_utils.o adaptive_loop.o \
         amr_step.o update_time.o timer.o output_amr.o flag_utils.o \
         physical_boundaries.o virtual_boundaries.o refine_utils.o \
         nbors_utils.o hilbert.o load_balance.o title.o sort.o cooling_fine.o \
         eos.o units.o light_cone.o movie.o memory.o end.o
# Particle-Mesh objects
PMOBJ = init_part.o output_part.o rho_fine.o synchro_fine.o move_fine.o \
        newdt_fine.o particle_tree.o add_list.o remove_list.o star_formation.o \
        sink_particle.o feedback.o clump_finder.o clump_merger.o output_clump.o \
        flag_formation_sites.o init_sink.o output_sink.o \
        unbinding.o merger_tree.o move_tracer.o init_tracer.o \
        read_sink_feedback_params.o sink_rt_feedback.o \
        stellar_particle.o init_stellar.o output_stellar.o
# Poisson solver objects
POISSONOBJ = init_poisson.o phi_fine_cg.o interpol_phi.o force_fine.o \
             multigrid_fine_commons.o multigrid_fine_fine.o \
             multigrid_fine_coarse.o gravana.o boundary_potential.o rho_ana.o \
             output_poisson.o
# Hydro objects
HYDROOBJ = init_hydro.o init_flow_fine.o write_screen.o output_hydro.o \
           courant_fine.o godunov_fine.o uplmde.o umuscl.o interpol_hydro.o \
           godunov_utils.o condinit.o hydro_flag.o hydro_boundary.o boundana.o \
           read_hydro_params.o synchro_hydro_fine.o cooling_module_ism.o
# RT objects
RTOBJ = rt_init_hydro.o rt_init_xion.o rt_init.o rt_init_flow_fine.o \
        rt_output_hydro.o rt_godunov_fine.o rt_interpol_hydro.o \
        rt_godunov_utils.o rt_condinit.o rt_hydro_flag.o rt_hydro_boundary.o \
        rt_boundana.o rt_units.o
# Turbulence objects
TURBOBJ = turb_force_utils.o read_turb_params.o init_turb.o mpi_share_turb_fields.o \
          turb_next_field.o turb_check_time.o write_turb_fields.o read_turb_fields.o \
          add_turb_forcing.o
# Patch objects
sinclude $(PATCH)/Makefile

# All objects
AMRLIB = $(AMROBJ) $(HYDROOBJ) $(PMOBJ) $(POISSONOBJ)
ifeq ($(RT),1)
   AMRLIB += $(RTOBJ)
else ifeq ($(RTZ),1)
   AMRLIB += $(RTOBJ)
endif
ifeq ($(USE_TURB),1)
   AMRLIB += $(TURBOBJ)
endif
# ATON objects
ATON_MODOBJ = timing.o radiation_commons.o rad_step.o
ATON_OBJ = observe.o init_radiation.o rad_init.o rad_boundary.o rad_stars.o \
           rad_backup.o ../aton/atonlib/libaton.a
#############################################################################
ramses:	$(MODOBJ) $(AMRLIB) ramses.o
	$(F90) $(FFLAGS) $(MODOBJ) $(AMRLIB) ramses.o -o $(EXEC)$(NDIM)d $(LIBS)
	rm write_makefile.f90
	rm write_patch.f90
ramses_aton: $(MODOBJ) $(ATON_MODOBJ) $(AMRLIB) $(ATON_OBJ) ramses.o
	$(F90) $(FFLAGS) $(MODOBJ) $(ATON_MODOBJ) $(AMRLIB) $(ATON_OBJ) ramses.o \
		-o $(EXEC)$(NDIM)d $(LIBS) $(LIBCUDA)
	rm write_makefile.f90
	rm write_patch.f90
#############################################################################
write_gitinfo.o: FORCE
	$(FC) -O0 -cpp -DPATCH=\'$(PATCH)\' -DGITBRANCH=\'$(GITBRANCH)\' \
		-DGITHASH=\'"$(GITHASH)"\' -DGITREPO=\'$(GITREPO)\' \
		-DBUILDDATE=\'"$(BUILDDATE)"\' -DBUILDCOMMAND=\'"$(BUILDCOMMAND)"\' -c ../amr/write_gitinfo.f90 -o $@
write_makefile.o: FORCE
	../utils/scripts/cr_write_makefile.sh $(MAKEFILE_LIST)
	$(FC) -O0 -c write_makefile.f90 -o $@
write_patch.o: FORCE
	../utils/scripts/cr_write_patch.sh $(PATCH)
	$(FC) -O0 -c write_patch.f90 -o $@
%.o:%.F
	$(F90) $(FFLAGS) -c $^ -o $@ $(LIBS_OBJ) $(LIBS_OBJ_TURB)
%.o:%.f90
	$(F90) $(FFLAGS) -c $^ -o $@ $(LIBS_OBJ) $(LIBS_OBJ_TURB)
FORCE:
#############################################################################
clean:
	rm -f *.o *.$(MOD) *.i
#############################################################################

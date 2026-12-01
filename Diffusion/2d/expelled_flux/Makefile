# Builds the two 2D codes. Run `make` from this folder (Diffusion/2d/expelled_flux).
#   make hall    ->  ./ns2d_hall   Hall + Ohmic, OpenMP
#   make ohmic   ->  ./ohmic_2d    Ohmic only, repeated 1-yr injection
# Shared modules are compiled straight from their single home:
#   Diffusion/common/src, TOV_Solver/src, Interpolation_Project/src
FC     = gfortran
COMMON = ../../common/src
TOV    = ../../../TOV_Solver/src
INTERP = ../../../Interpolation_Project/src

# Swap in a variant if you like:  make hall HALL_MAIN=src/variants/ns2d_hall_pasta_boost.f90
HALL_MAIN  ?= src/ns2d_hall.f90
OHMIC_MAIN ?= src/pasta_2d_repeated_injection.f90

HALL_MODULES = \
	$(COMMON)/utilities.f90 \
	$(INTERP)/binary_search.f90 \
	$(INTERP)/cubic_spline.f90 \
	$(COMMON)/cooling_curve.f90 \
	$(COMMON)/bps_conductivity_data.f90 \
	$(COMMON)/conductivity.f90 \
	$(COMMON)/density_profile_reader.f90 \
	$(INTERP)/pchip.f90 \
	$(COMMON)/t_of_rho.f90 \
	$(TOV)/constants.f90 \
	$(COMMON)/crust_model.f90 \
	$(COMMON)/g_profile_library.f90 \
	$(COMMON)/tridiagonal_solver.f90 \
	src/psi_flux_omp.f90 \
	src/psi_hall_omp.f90

OHMIC_MODULES = \
	$(COMMON)/utilities.f90 \
	$(INTERP)/binary_search.f90 \
	$(INTERP)/cubic_spline.f90 \
	$(COMMON)/cooling_curve.f90 \
	$(COMMON)/bps_conductivity_data.f90 \
	$(COMMON)/conductivity.f90 \
	$(COMMON)/density_profile_reader.f90 \
	$(INTERP)/pchip.f90 \
	$(COMMON)/t_of_rho.f90 \
	$(TOV)/constants.f90 \
	$(COMMON)/crust_model.f90 \
	$(COMMON)/g_profile_library.f90 \
	$(COMMON)/tridiagonal_solver.f90 \
	src/psi_diffusion_solver_2d_ohmic_only.f90

.PHONY: all hall ohmic clean

all: hall ohmic

hall: ns2d_hall
ohmic: ohmic_2d

ns2d_hall: $(HALL_MODULES) $(HALL_MAIN)
	mkdir -p build_hall output
	$(FC) -O3 -fopenmp -ffree-line-length-none -Jbuild_hall $(HALL_MODULES) $(HALL_MAIN) -o ns2d_hall

ohmic_2d: $(OHMIC_MODULES) $(OHMIC_MAIN)
	mkdir -p build_ohmic output
	$(FC) -O2 -ffree-line-length-none -Jbuild_ohmic $(OHMIC_MODULES) $(OHMIC_MAIN) -o ohmic_2d

clean:
	rm -rf build_hall build_ohmic ns2d_hall ohmic_2d

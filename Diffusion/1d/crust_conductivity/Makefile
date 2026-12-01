FC = gfortran
FFLAGS = -Wall -Wextra -O2 -Jbuild

INTERP_DIR = ../../../Interpolation_Project/src
COMMON_DIR = ../../common/src
TOV_DIR = ../../../TOV_Solver/src

CORE_SRC = \
$(COMMON_DIR)/utilities.f90 \
$(TOV_DIR)/constants.f90 \
$(INTERP_DIR)/binary_search.f90 \
$(INTERP_DIR)/cubic_spline.f90 \
$(INTERP_DIR)/pchip.f90 \
$(COMMON_DIR)/bps_conductivity_data.f90 \
$(COMMON_DIR)/conductivity.f90 \
$(COMMON_DIR)/density_profile_reader.f90 \
$(COMMON_DIR)/t_of_rho.f90 \
$(COMMON_DIR)/crust_model.f90 \
$(COMMON_DIR)/cooling_curve.f90 \
$(COMMON_DIR)/g_profile_library.f90

all: plot_gprofile check_conductivity

plot_gprofile:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) $(COMMON_DIR)/tridiagonal_solver.f90 $(COMMON_DIR)/g_diffusion_solver.f90 src/plot_gprofile.f90 -o plot_gprofile

clean:
	rm -f build/*.o build/*.mod plot_gprofile

check_conductivity:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) src/check_conductivity.f90 -o check_conductivity

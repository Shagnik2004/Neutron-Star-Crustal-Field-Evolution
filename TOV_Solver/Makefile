FC = gfortran

FFLAGS = -Wall -Wextra -O2 -Jbuild

INTERP_DIR = ../Interpolation_Project/src

SRC = \
$(INTERP_DIR)/utilities.f90 \
$(INTERP_DIR)/binary_search.f90 \
$(INTERP_DIR)/pchip.f90 \
$(INTERP_DIR)/log_linear.f90 \
$(INTERP_DIR)/eos_reader.f90 \
src/constants.f90 \
src/tov_solver.f90 \
src/main.f90

TARGET = tov

all:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(SRC) -o $(TARGET)

clean:
	rm -f build/*.o build/*.mod output/*.dat $(TARGET)

profile:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) \
		../Interpolation_Project/src/utilities.f90 \
		../Interpolation_Project/src/binary_search.f90 \
		../Interpolation_Project/src/pchip.f90 \
		../Interpolation_Project/src/log_linear.f90 \
		../Interpolation_Project/src/eos_reader.f90 \
		src/constants.f90 \
		src/tov_solver.f90 \
		src/profile_main.f90 \
		-o profile

stellar_structure_demo:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) \
		../Interpolation_Project/src/utilities.f90 \
		../Interpolation_Project/src/binary_search.f90 \
		../Interpolation_Project/src/pchip.f90 \
		../Interpolation_Project/src/log_linear.f90 \
		../Interpolation_Project/src/eos_reader.f90 \
		src/constants.f90 \
		src/tov_solver.f90 \
		src/stellar_structure.f90 \
		src/demo_stellar_structure.f90 \
		-o stellar_structure_demo

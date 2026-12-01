FC = gfortran

FFLAGS = -Wall -Wextra -O2 -Jbuild

SRC = \
src/utilities.f90 \
src/binary_search.f90 \
src/linear_interp.f90 \
src/cubic_spline.f90 \
src/pchip.f90 \
src/log_linear.f90 \
src/synthetic_eos.f90 \
src/eos_reader.f90 \
src/error_metrics.f90 \
src/main.f90

TARGET = interp

all:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(SRC) -o $(TARGET)

clean:
	rm -f build/*.o build/*.mod output/*.dat $(TARGET)
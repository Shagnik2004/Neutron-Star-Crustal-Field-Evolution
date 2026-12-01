FC = gfortran

FFLAGS = -Wall -Wextra -O2 -Jbuild

SRC = \
../common/src/utilities.f90 \
src/grid.f90 \
src/analytic_solution.f90 \
src/diffusion_solver.f90 \
src/main.f90

TARGET = diffuse

all:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(SRC) -o $(TARGET)

clean:
	rm -f build/*.o build/*.mod output/*.dat $(TARGET)

cn:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) \
		../common/src/utilities.f90 \
		../common/src/tridiagonal_solver.f90 \
		src/grid.f90 \
		src/analytic_solution.f90 \
		src/cn_solver.f90 \
		src/main_cn.f90 \
		-o diffuse_cn

movie:
	mkdir -p build
	mkdir -p output/movie_frames
	$(FC) $(FFLAGS) \
		../common/src/utilities.f90 \
		../common/src/tridiagonal_solver.f90 \
		src/grid.f90 \
		src/analytic_solution.f90 \
		src/cn_solver.f90 \
		src/main_movie.f90 \
		-o diffuse_movie

spherical:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) \
		../common/src/utilities.f90 \
		../common/src/tridiagonal_solver.f90 \
		src/grid.f90 \
		src/analytic_solution.f90 \
		src/cn_solver.f90 \
		src/main_spherical.f90 \
		-o diffuse_spherical

movie_spherical:
	mkdir -p build
	mkdir -p output/movie_frames_sph
	$(FC) $(FFLAGS) \
		../common/src/utilities.f90 \
		../common/src/tridiagonal_solver.f90 \
		src/grid.f90 \
		src/analytic_solution.f90 \
		src/cn_solver.f90 \
		src/main_movie_spherical.f90 \
		-o diffuse_movie_spherical

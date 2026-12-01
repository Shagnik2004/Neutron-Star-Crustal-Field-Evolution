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
$(COMMON_DIR)/g_profile_library.f90

all: ch7_gprofile_analytic regression_check

ch7_gprofile_analytic:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(COMMON_DIR)/utilities.f90 $(COMMON_DIR)/g_profile_library.f90 src/ch7_gprofile_analytic.f90 -o ch7_gprofile_analytic

regression_check:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		src/regression_check.f90 \
		-o regression_check

clean:
	rm -f build/*.o build/*.mod ch7_gprofile_analytic regression_check

check_amplitude_scaling:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/check_amplitude_scaling.f90 \
		-o check_amplitude_scaling

check_magnetized_scaling:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/magnetized_conductivity.f90 \
		src/check_magnetized_scaling.f90 \
		-o check_magnetized_scaling

check_bump_arrival:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/check_bump_arrival.f90 \
		-o check_bump_arrival

check_bump_arrival_v2:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/check_bump_arrival_v2.f90 \
		-o check_bump_arrival_v2

check_bump_arrival_v3:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/check_bump_arrival_v3.f90 \
		-o check_bump_arrival_v3

check_gprofile_amplified:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/check_gprofile_amplified.f90 \
		-o check_gprofile_amplified

check_local_early:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/check_local_early.f90 \
		-o check_local_early

check_gmax_refined:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/check_gmax_refined.f90 \
		-o check_gmax_refined

instability_scan:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/instability_scan.f90 \
		-o instability_scan

check_S_range:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_S_range.f90 \
		-o check_S_range

check_convergence:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/check_convergence.f90 \
		-o check_convergence

check_spatial_convergence:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/check_spatial_convergence.f90 \
		-o check_spatial_convergence

check_magnetized_evolution:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/magnetized_conductivity.f90 \
		src/check_magnetized_evolution.f90 \
		-o check_magnetized_evolution

check_energy_conservation:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/check_energy_conservation.f90 \
		-o check_energy_conservation

ch7_gprofile_evolve_baseline:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_gprofile_evolve_baseline.f90 \
		-o ch7_gprofile_evolve_baseline

ch7_field_evolve_baseline:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_field_evolve_baseline.f90 \
		-o ch7_field_evolve_baseline

ch7_field_evolve_fig75:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_field_evolve_fig75.f90 \
		-o ch7_field_evolve_fig75

ch7_fig75_gmax_sweep:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_fig75_gmax_sweep.f90 \
		-o ch7_fig75_gmax_sweep

ch7_jphi_evolve_baseline:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) ../../common/src/utilities.f90 src/ch7_jphi_evolve_baseline.f90 -o ch7_jphi_evolve_baseline

ch7_repeated_injection:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_repeated_injection.f90 \
		-o ch7_repeated_injection

ch7_repeated_injection_v2:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_repeated_injection_v2.f90 \
		-o ch7_repeated_injection_v2

ch7_repeated_injection_adaptive:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_repeated_injection_adaptive.f90 \
		-o ch7_repeated_injection_adaptive

ch7_fig75_gmax_sweep_v2:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_fig75_gmax_sweep_v2.f90 \
		-o ch7_fig75_gmax_sweep_v2

ch7_gprofile_v2:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) ../../common/src/utilities.f90 ../../common/src/g_profile_library.f90 src/ch7_gprofile_v2.f90 -o ch7_gprofile_v2

check_pasta_width:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) src/check_pasta_width.f90 -o check_pasta_width

ch7_pasta_anchored_evolution:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_pasta_anchored_evolution.f90 \
		-o ch7_pasta_anchored_evolution

ch7_pasta_anchored_evolution_1000:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_pasta_anchored_evolution_1000.f90 \
		-o ch7_pasta_anchored_evolution_1000

ch7_pasta_anchored_adaptive:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_pasta_anchored_adaptive.f90 \
		-o ch7_pasta_anchored_adaptive

ch7_pasta_anchored_log_injections:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_pasta_anchored_log_injections.f90 \
		-o ch7_pasta_anchored_log_injections

ch7_pasta_anchored_log_injections:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		src/ch7_pasta_anchored_log_injections.f90 \
		-o ch7_pasta_anchored_log_injections

ch7_flux_conserving_injection:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_flux_conserving_injection.f90 \
		-o ch7_flux_conserving_injection

check_early_Ts:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_early_Ts.f90 \
		-o check_early_Ts

check_depth_scan:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/check_depth_scan.f90 \
		-o check_depth_scan

check_Q_crossover:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_Q_crossover.f90 \
		-o check_Q_crossover

check_surface_Q_sensitivity:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_surface_Q_sensitivity.f90 \
		-o check_surface_Q_sensitivity

check_Q0_freeze:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_Q0_freeze.f90 \
		-o check_Q0_freeze

ch7_increased_injection:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_increased_injection.f90 \
		-o ch7_increased_injection

check_required_sigma:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_required_sigma.f90 \
		-o check_required_sigma

ch7_flux_conserving_injection_100yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_flux_conserving_injection_100yr.f90 \
		-o ch7_flux_conserving_injection_100yr

ch7_full_injection_10yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_full_injection_10yr.f90 \
		-o ch7_full_injection_10yr

ch7_full_injection_100yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_full_injection_100yr.f90 \
		-o ch7_full_injection_100yr

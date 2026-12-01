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
	rm -rf build
	find . -maxdepth 1 -type f -perm -u+x ! -name Makefile ! -name "*.py" -delete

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

ch7_freq_1yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_freq_1yr.f90 \
		-o ch7_freq_1yr

ch7_freq_5yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_freq_5yr.f90 \
		-o ch7_freq_5yr

ch7_freq_10yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_freq_10yr.f90 \
		-o ch7_freq_10yr

check_anchor_sigma:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/cooling_curve.f90 \
		src/check_anchor_sigma.f90 \
		-o check_anchor_sigma

ch7_sigma_reduced_10x:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_reduced_10x.f90 \
		-o ch7_sigma_reduced_10x

ch7_sigma_reduced_100x:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_reduced_100x.f90 \
		-o ch7_sigma_reduced_100x

ch7_sigma_reduced_1000x:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_reduced_1000x.f90 \
		-o ch7_sigma_reduced_1000x

ch7_sigma_reduced_pasta_10x:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_reduced_pasta_10x.f90 \
		-o ch7_sigma_reduced_pasta_10x

ch7_sigma_reduced_pasta_100x:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_reduced_pasta_100x.f90 \
		-o ch7_sigma_reduced_pasta_100x

ch7_sigma_reduced_pasta_1000x:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_reduced_pasta_1000x.f90 \
		-o ch7_sigma_reduced_pasta_1000x

ch7_sigma_pasta_1000x_1yr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_pasta_1000x_1yr.f90 \
		-o ch7_sigma_pasta_1000x_1yr

ch7_sigma_pasta_1000x_halfyr:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_pasta_1000x_halfyr.f90 \
		-o ch7_sigma_pasta_1000x_halfyr

ch7_sigma_pasta_1000x_monthly:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_pasta_1000x_monthly.f90 \
		-o ch7_sigma_pasta_1000x_monthly

ch7_sigma_pasta_1e6x_monthly:
	mkdir -p build
	mkdir -p output
	$(FC) $(FFLAGS) $(CORE_SRC) \
		../../common/src/tridiagonal_solver.f90 \
		../../common/src/g_diffusion_solver.f90 \
		../../common/src/cooling_curve.f90 \
		../../common/src/field_evolution.f90 \
		src/ch7_sigma_pasta_1e6x_monthly.f90 \
		-o ch7_sigma_pasta_1e6x_monthly

# ---- Targets generated during the repo reorganisation: programs that had no target of their own,
# ---- plus four whose old target did not link every module the program uses.
# Module lists come from each program's `use` statements, in dependency order.

check_bump_arrival:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver_be.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/check_bump_arrival.f90 \
		-o check_bump_arrival

check_gprofile_amplified:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver_be.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/check_gprofile_amplified.f90 \
		-o check_gprofile_amplified

check_local_early:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver_be.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/check_local_early.f90 \
		-o check_local_early

check_magnetized_scaling:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver_be.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		$(COMMON_DIR)/magnetized_conductivity.f90 \
		src/check_magnetized_scaling.f90 \
		-o check_magnetized_scaling

ch7_field_evolve_prof:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ch7_field_evolve_prof.f90 \
		-o ch7_field_evolve_prof

crust_bd_inject:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/crust_bd_inject.f90 \
		-o crust_bd_inject

crust_ch7_inject:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/crust_ch7_inject.f90 \
		-o crust_ch7_inject

crust_normal_inject:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/crust_normal_inject.f90 \
		-o crust_normal_inject

ns1d_D940:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_D940.f90 \
		-o ns1d_D940

ns1d_D960:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_D960.f90 \
		-o ns1d_D960

ns1d_D980:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_D980.f90 \
		-o ns1d_D980

ns1d_bd925:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_bd925.f90 \
		-o ns1d_bd925

ns1d_check98:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_check98.f90 \
		-o ns1d_check98

ns1d_fig75:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_fig75.f90 \
		-o ns1d_fig75

ns1d_fig75b:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_fig75b.f90 \
		-o ns1d_fig75b

ns1d_figA2:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_figA2.f90 \
		-o ns1d_figA2

ns1d_figs:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_figs.f90 \
		-o ns1d_figs

ns1d_figs_ch7:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_figs_ch7.f90 \
		-o ns1d_figs_ch7

ns1d_figs_wbd:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_figs_wbd.f90 \
		-o ns1d_figs_wbd

ns1d_nested:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_nested.f90 \
		-o ns1d_nested

ns1d_rho_x:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		src/ns1d_rho_x.f90 \
		-o ns1d_rho_x

ns1d_scan:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_scan.f90 \
		-o ns1d_scan

ns1d_sweep10:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep10.f90 \
		-o ns1d_sweep10

ns1d_sweep11:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep11.f90 \
		-o ns1d_sweep11

ns1d_sweep2:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep2.f90 \
		-o ns1d_sweep2

ns1d_sweep3:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep3.f90 \
		-o ns1d_sweep3

ns1d_sweep4:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep4.f90 \
		-o ns1d_sweep4

ns1d_sweep5:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep5.f90 \
		-o ns1d_sweep5

ns1d_sweep6:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep6.f90 \
		-o ns1d_sweep6

ns1d_sweep7:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep7.f90 \
		-o ns1d_sweep7

ns1d_sweep8:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep8.f90 \
		-o ns1d_sweep8

ns1d_sweep9:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/ns1d_sweep9.f90 \
		-o ns1d_sweep9

pasta_1d_final:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/pasta_1d_final.f90 \
		-o pasta_1d_final

pasta_1d_final_par:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/pasta_1d_final_par.f90 \
		-o pasta_1d_final_par

pasta_1d_inj1e3:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/pasta_1d_inj1e3.f90 \
		-o pasta_1d_inj1e3

pasta_1d_injweek:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/pasta_1d_injweek.f90 \
		-o pasta_1d_injweek

pasta_1d_par2:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/pasta_1d_par2.f90 \
		-o pasta_1d_par2

pasta_1d_x096:
	mkdir -p build output
	$(FC) $(FFLAGS) \
		$(COMMON_DIR)/utilities.f90 \
		$(INTERP_DIR)/binary_search.f90 \
		$(INTERP_DIR)/cubic_spline.f90 \
		$(COMMON_DIR)/cooling_curve.f90 \
		$(COMMON_DIR)/bps_conductivity_data.f90 \
		$(COMMON_DIR)/conductivity.f90 \
		$(COMMON_DIR)/density_profile_reader.f90 \
		$(INTERP_DIR)/pchip.f90 \
		$(COMMON_DIR)/t_of_rho.f90 \
		$(TOV_DIR)/constants.f90 \
		$(COMMON_DIR)/crust_model.f90 \
		$(COMMON_DIR)/tridiagonal_solver.f90 \
		$(COMMON_DIR)/g_diffusion_solver.f90 \
		$(COMMON_DIR)/field_evolution.f90 \
		$(COMMON_DIR)/g_profile_library.f90 \
		src/pasta_1d_x096.f90 \
		-o pasta_1d_x096

program CheckMagnetizedEvolution

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_profile_library
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior
    use magnetized_conductivity

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_case = 3
    real(dp) :: log_gmax_targets(n_case), amplitudes(n_case)
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: Q_imp = 0.1_dp
    real(dp), parameter :: max_frac_step = 0.002_dp   ! confirmed converged
    real(dp), parameter :: B_baseline_peak = 1.0e12_dp   ! calibration choice, as before

    real(dp) :: x(N), g0(N), g(N)
    real(dp) :: x_c, x_s, dx, R_star_cm, B_scale
    real(dp) :: t_yr, Ts_now, Tb_now, g_surface_0
    integer :: i, ic, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do
    R_star_cm = crust_R_star_km * 1.0e5_dp

    log_gmax_targets = (/ 1.0_dp, 1.5_dp, 2.0_dp /)
    do i = 1, n_case
        amplitudes(i) = 10.0_dp**log_gmax_targets(i) - 1.0_dp
    end do

    B_scale = B_baseline_peak / (1.0_dp+9.5_dp)

    do ic = 1, n_case
        call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitudes(ic))
        g = g0
        g_surface_0 = g0(N)
        t_yr = 10.0_dp**(-1.0_dp)

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/magnetized_evolution_", ic, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1)') "# log10(g_max)=", log_gmax_targets(ic)
            write(unit_out, '(A)') "# log10(t/yr)   ratio"
        end block

        block
            integer :: n_out
            real(dp) :: log_t_min, log_t_max
            log_t_min = -1.0_dp
            log_t_max = 9.0_dp
            do n_out = 1, 400
                block
                    real(dp) :: t_target, t_sub_start, t_sub_end, dt_sub_yr, dt_sec, t_mid
                    real(dp) :: S_local(N), g_trial(N), rho_here, T_here, T8_here, sigma_here, r_here, B_here
                    integer :: j
                    t_target = 10.0_dp**(log_t_min + (log_t_max-log_t_min)*real(n_out,dp)/400.0_dp)
                    if (t_target <= t_yr) cycle

                    do while (t_yr < t_target)
                        t_sub_start = t_yr
                        t_sub_end = min(t_target, t_sub_start*(1.0_dp+max_frac_step))
                        dt_sub_yr = t_sub_end - t_sub_start
                        if (dt_sub_yr <= 0.0_dp) exit
                        dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp

                        t_mid = sqrt(max(t_sub_start,1.0e-3_dp) * t_sub_end)
                        Ts_now = Ts_at_age(t_mid)
                        Tb_now = T_interior(Ts_now, crust_gs)

                        do j = 1, N
                            r_here = x(j)*crust_R_star_km
                            rho_here = get_rho_at_r(r_here)
                            T_here = temperature_of_rho(rho_here, Tb_now, Ts_now, crust_gs)
                            T8_here = T_here/1.0e8_dp
                            B_here = B_scale * g(j)   ! LOCAL, time-dependent field
                            sigma_here = sigma_perpendicular(rho_here, T8_here, Q_imp, B_here)
                            S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                        end do

                        g_trial = g
                        call gcn_step(g_trial, x, N, dx, x_s, S_local, dt_sec)
                        g = g_trial
                        t_yr = t_sub_end
                    end do

                    write(unit_out, '(F10.4,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
                end block
            end do
        end block

        close(unit_out)
        print '(A,F4.1,A,ES14.6)', " log10(g_max)=", log_gmax_targets(ic), &
              "  final ratio at t=1e9 yr = ", g(N)/g_surface_0

    end do

end program CheckMagnetizedEvolution

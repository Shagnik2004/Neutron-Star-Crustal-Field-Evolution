program GEvolveSweep

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use g_profile_module
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior
    use cooling_curve

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_curves = 5

    real(dp) :: x(N), g(N), S(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: gwidth = 0.006_dp
    real(dp) :: rho_targets(n_curves)
    real(dp) :: xm_gauss

    real(dp) :: R_star_cm, sigma_here, r_here, rho_here, T_here
    real(dp) :: g_surface_0
    real(dp) :: t_yr, dt_yr, dt_sec
    real(dp) :: log_t_min, log_t_max
    real(dp) :: Ts_now, Tb_now
    integer :: i, j, n_out, unit_out, icurve

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("FP_SF_B0.sparse")

    x_c = get_x_crust_core()
    x_s = 1.0_dp
    dx = (x_s-x_c)/real(N-1,dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    R_star_cm = crust_R_star_km * 1.0e5_dp

    rho_targets = (/ 1.0e13_dp, 10.0_dp**12.5_dp, 1.0e12_dp, 10.0_dp**11.5_dp, 1.0e11_dp /)

    log_t_min = -1.0_dp
    log_t_max = 9.0_dp

    do icurve = 1, n_curves

        xm_gauss = get_x_at_density(rho_targets(icurve))
        print '(A,I0,A,ES10.3,A,F10.6)', " Curve ", icurve, ": rho=", rho_targets(icurve), &
              "  ->  xm=", xm_gauss

        call g_profile(x, g, N, dx, xm_gauss, gwidth, 0.0_dp)
        g_surface_0 = g(N)

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/g_curve_hires_", icurve, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
        end block
        write(unit_out, '(A)') "# log10(t/yr)   Bs/B0"

        t_yr = 10.0_dp**log_t_min
        write(unit_out, '(F10.4,3X,F14.10)') log_t_min, 1.0_dp

        do n_out = 1, 400
            block
                real(dp) :: t_target, t_mid, t_sub_start, t_sub_end, dt_sub_yr
                real(dp), parameter :: max_frac_step = 0.02_dp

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
                        sigma_here = get_sigma_given_T(rho_here, T_here, 0.0_dp)
                        S(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                    end do

                    call gcn_step(g, x, N, dx, x_s, S, dt_sec)
                    t_yr = t_sub_end
                end do

                write(unit_out, '(F10.4,3X,F14.10)') log10(t_yr), g(N)/g_surface_0
            end block
        end do

        close(unit_out)
        print '(A,F10.6)', "   final Bs/B0 = ", g(N)/g_surface_0

    end do

end program GEvolveSweep

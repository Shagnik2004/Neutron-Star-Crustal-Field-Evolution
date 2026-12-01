program GProfileSnapshots

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use g_profile_module
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior
    use cooling_curve

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_snap = 9

    real(dp) :: x(N), g(N), S(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: gwidth = 0.006_dp
    real(dp) :: xm_gauss

    real(dp) :: R_star_cm, sigma_here, r_here, rho_here, T_here
    real(dp) :: t_yr
    real(dp) :: Ts_now, Tb_now
    real(dp) :: snap_times(n_snap)
    integer :: i, j, isnap, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("FP_SF_B0.sparse")

    ! Same target density as curve 5 (rho=1e11), same bisected xm
    ! convention as the validated sweep.
    xm_gauss = get_x_at_density(1.0e11_dp)
    print '(A,F10.6)', " xm = ", xm_gauss

    x_c = get_x_crust_core()
    x_s = 1.0_dp
    dx = (x_s-x_c)/real(N-1,dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    call g_profile(x, g, N, dx, xm_gauss, gwidth, 0.0_dp)

    R_star_cm = crust_R_star_km * 1.0e5_dp

    snap_times = (/ 10.0_dp, 1.0e2_dp, 1.0e3_dp, 1.0e4_dp, 1.0e5_dp, &
                    1.0e6_dp, 1.0e7_dp, 1.0e8_dp, 1.0e9_dp /)

    t_yr = 0.0_dp

    do isnap = 1, n_snap

        ! Advance from current t_yr to snap_times(isnap), same
        ! substep-capped approach validated in g_evolve.f90.
        do while (t_yr < snap_times(isnap))
            block
                real(dp) :: t_sub_start, t_sub_end, dt_sub_yr, dt_sec, t_mid
                real(dp), parameter :: max_frac_step = 0.02_dp

                t_sub_start = t_yr
                t_sub_end = min(snap_times(isnap), max(t_sub_start*(1.0_dp+max_frac_step), t_sub_start+1.0e-6_dp))
                dt_sub_yr = t_sub_end - t_sub_start
                if (dt_sub_yr <= 0.0_dp) exit
                dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp

                t_mid = sqrt(max(t_sub_start,1.0e-3_dp) * max(t_sub_end,1.0e-3_dp))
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
            end block
        end do

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/gsnap_", isnap, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,ES14.6)') "# x   g(x)   log10(g(x))   t_yr=", t_yr
            do j = 1, N
                write(unit_out, '(F12.8,3X,ES16.8,3X,F14.8)') x(j), g(j), &
                      merge(log10(g(j)), -99.0_dp, g(j) > 1.0e-30_dp)
            end do
            close(unit_out)
        end block

        print '(A,I0,A,ES12.4,A,ES14.6)', " Snapshot ", isnap, ": t=", t_yr, &
              " yr, g(surface)=", g(N)

    end do

end program GProfileSnapshots

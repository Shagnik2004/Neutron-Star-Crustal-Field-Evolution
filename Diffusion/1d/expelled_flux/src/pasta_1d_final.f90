program Pasta1DFinal
    ! 1D counterpart to our 2D pasta-anchored runs. x0=0.926484,
    ! pasta-only conductivity reduced 1000x, injection every 1 yr
    ! until t=1e5 yr (fixed at the 1-year cap during this phase,
    ! matching the injection interval exactly so none are skipped),
    ! then adaptive stepping with a manual upper cap of 10 yr for
    ! t>1e5yr, evolved to t=1e9 yr. Uses the validated field_evolution
    ! module (gcn_step), N=2000. Q = 0.0, 0.01, 0.02, 0.1.

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_case = 4
    real(dp) :: Q_values(n_case)
    real(dp) :: x(N), g(N), bump(N)
    real(dp) :: x_c, x_s, dx, sigma_right, sigma_left, gx, x0
    real(dp) :: t_yr, g_surface_0
    real(dp), parameter :: amplitude = 9.0_dp
    real(dp), parameter :: injection_cutoff = 1.0e5_dp
    real(dp), parameter :: dt_cap_after = 10.0_dp
    integer :: i, ic, unit_out, n_injections

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    x0 = 0.926484_dp
    sigma_right = 0.006_dp/2.3548_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    Q_values = (/ 0.0_dp, 0.01_dp, 0.02_dp, 0.1_dp /)

    sigma_left = sigma_right * sqrt((1.0_dp+amplitude)/amplitude)
    do i = 1, N
        gx = x(i)-x0
        if (x(i) >= x0) then
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_right*sigma_right))
        else
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_left*sigma_left))
        end if
    end do

    do ic = 1, n_case

        do i = 1, N
            g(i) = min(1.0_dp, (x(i)-x_c)/(5.0_dp*dx)) * (1.0_dp + bump(i))
        end do
        g_surface_0 = g(N)
        n_injections = 1
        t_yr = 0.0_dp

        block
            character(len=64) :: fname
            write(fname, '(A,F4.2,A)') "output/pasta_1d_final_Q", Q_values(ic), ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F5.2)') "# Q=", Q_values(ic)
            write(unit_out, '(A)') "# log10(t/yr)   ratio"
        end block

        ! Phase 1: injection every year until t=1e5 yr. Fixed dt=1yr
        ! IS the manual cap here -- since injections land every year
        ! anyway, a 1yr step is already the natural, non-skipping
        ! choice; no separate adaptive logic needed while this active.
        do while (t_yr < injection_cutoff - 1.0e-6_dp)
            call evolve_one_step(g, x, N, dx, x_s, Q_values(ic), t_yr, 1.0_dp, theta_diff=0.55_dp)
            t_yr = t_yr + 1.0_dp
            g = g + bump
            n_injections = n_injections + 1
            if (mod(n_injections, 5000) == 0) then
                write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
                print '(A,F5.2,A,ES14.6,A,I0)', "  Q=", Q_values(ic), &
                      "  t_yr=", t_yr, "  injections=", n_injections
                flush(6)
            end if
        end do

        ! Phase 2: t=1e5 to 1e9 yr, no more injections. Adaptive
        ! stepping (5% growth) WITH a manual upper cap of 10 yr.
        block
            real(dp) :: t_target2, max_frac_step2, log_t_start2
            integer :: n_out2
            log_t_start2 = log10(t_yr)
            do n_out2 = 1, 300
                t_target2 = 10.0_dp**(log_t_start2 + (9.0_dp-log_t_start2)*real(n_out2,dp)/300.0_dp)
                if (t_target2 <= t_yr) cycle
                do while (t_yr < t_target2)
                    block
                        real(dp) :: t_sub_start2, t_sub_end2, dt_sub_yr2
                        real(dp) :: Ts_step_start2, Ts_step_end2
                        integer :: shrink_iter2
                        t_sub_start2 = t_yr
                        max_frac_step2 = 0.05_dp
                        t_sub_end2 = min(t_target2, t_sub_start2*(1.0_dp+max_frac_step2), &
                                          t_sub_start2 + dt_cap_after)
                        Ts_step_start2 = Ts_at_age(max(t_sub_start2,1.0e-3_dp))
                        do shrink_iter2 = 1, 40
                            Ts_step_end2 = Ts_at_age(t_sub_end2)
                            if (abs(Ts_step_end2-Ts_step_start2) <= 0.30_dp*Ts_step_start2) exit
                            t_sub_end2 = t_sub_start2 + 0.5_dp*(t_sub_end2-t_sub_start2)
                        end do
                        dt_sub_yr2 = t_sub_end2 - t_sub_start2
                        call evolve_one_step(g, x, N, dx, x_s, Q_values(ic), t_sub_start2, dt_sub_yr2, theta_diff=0.55_dp)
                        t_yr = t_sub_end2
                    end block
                end do
                write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
                print '(A,F5.2,A,ES14.6)', "  Q=", Q_values(ic), "  t_yr=", t_yr
                flush(6)
            end do
        end block

        close(unit_out)
        print '(A,F5.2,A,I0,A,ES14.6)', " Q=", Q_values(ic), &
              "  injections=", n_injections, "  final ratio = ", g(N)/g_surface_0

    end do

contains

    subroutine evolve_one_step(g, x, N, dx, x_s, Q, t_start, dt_yr, theta_diff)
        use tov_constants, only: c_light, pi
        use t_of_rho, only: temperature_of_rho, T_interior
        implicit none
        integer, intent(in) :: N
        real(dp), intent(inout) :: g(N)
        real(dp), intent(in) :: x(N), dx, x_s, Q, t_start, dt_yr, theta_diff
        real(dp) :: S_local(N), rho_here, T_here, sigma_here, r_here
        real(dp) :: t_mid, Ts_now, Tb_now, dt_sec, R_star_cm
        integer :: j

        R_star_cm = crust_R_star_km * 1.0e5_dp

        block
            real(dp) :: t_sub_start, t_sub_end, dt_sub_yr
            real(dp) :: Ts_step_start, Ts_step_end
            integer :: shrink_iter

            t_sub_start = t_start
            t_sub_end = t_start + dt_yr

            do while (t_sub_start < t_start + dt_yr - 1.0e-9_dp)
                Ts_step_start = Ts_at_age(max(t_sub_start,1.0e-3_dp))
                t_sub_end = t_start + dt_yr
                do shrink_iter = 1, 40
                    Ts_step_end = Ts_at_age(t_sub_end)
                    if (abs(Ts_step_end-Ts_step_start) <= 0.05_dp*Ts_step_start) exit
                    t_sub_end = t_sub_start + 0.5_dp*(t_sub_end-t_sub_start)
                end do
                dt_sub_yr = t_sub_end - t_sub_start

                t_mid = t_sub_start + 0.5_dp*dt_sub_yr
                Ts_now = Ts_at_age(max(t_mid,1.0e-3_dp))
                Tb_now = T_interior(Ts_now, crust_gs)

                do j = 1, N
                    r_here = x(j)*crust_R_star_km
                    rho_here = get_rho_at_r(r_here)
                    T_here = temperature_of_rho(rho_here, Tb_now, Ts_now, crust_gs)
                    sigma_here = get_sigma_given_T(rho_here, T_here, Q)
                    if (x(j) >= 0.923897_dp .and. x(j) <= 0.929071_dp) then
                        sigma_here = sigma_here / 1000.0_dp
                    end if
                    S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                end do

                dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp
                call gcn_step(g, x, N, dx, x_s, S_local, dt_sec, theta_in=theta_diff)
                t_sub_start = t_sub_end
            end do
        end block

    end subroutine evolve_one_step

end program Pasta1DFinal

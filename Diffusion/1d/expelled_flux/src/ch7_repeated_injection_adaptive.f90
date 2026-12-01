program Ch7RepeatedInjectionAdaptive
    ! Builds directly on the OG case (ch7_field_evolve_fig75.f90 /
    ! evolve_surface_field's own adaptive stepping): SAME max_frac_step
    ! coarse/fine logic, SAME Ts-change bisection safeguard, SAME
    ! theta=0.55 solver -- no separately-imposed fixed dt. The only
    ! addition: every time the running clock crosses a multiple of
    ! 100 years, a fresh copy of the same flux (bump only, no
    ! baseline) is added before continuing. Capped at t=1e5 yr, per
    ! agreement (repeated injection all the way to 1e9 yr would need
    ! ~1e7 steps and is impractical here).

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior

    implicit none

    integer, parameter :: N = 1000
    integer, parameter :: n_Q = 1
    integer, parameter :: n_output = 300
    real(dp) :: Q_values(n_Q)
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: amplitude = 9.5_dp   ! matches Chunk 1 (the OG case)
    real(dp), parameter :: theta_diff = 0.55_dp
    real(dp), parameter :: log_t_min = -1.0_dp, log_t_max = 9.0_dp
    real(dp), parameter :: injection_interval = 1000.0_dp

    real(dp) :: x(N), g(N), bump(N)
    real(dp) :: x_c, x_s, dx, sigma_left, gx
    real(dp) :: R_star_cm, t_yr, g_surface_0, next_injection_time
    integer :: i, iQ, unit_out, n_injections, n_out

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

    sigma_left = sigma_right * sqrt((1.0_dp+amplitude)/amplitude)
    do i = 1, N
        gx = x(i)-x0
        if (x(i) >= x0) then
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_right*sigma_right))
        else
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_left*sigma_left))
        end if
    end do

    Q_values = (/ 0.1_dp /)

    do iQ = 1, n_Q

        do i = 1, N
            g(i) = 1.0_dp + bump(i)
        end do
        g_surface_0 = g(N)
        n_injections = 1
        t_yr = 10.0_dp**log_t_min
        next_injection_time = injection_interval

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/repeated_injection_adaptive_Q", iQ, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1)') "# Q=", Q_values(iQ)
            write(unit_out, '(A)') "# log10(t/yr)   ratio"
        end block

        do n_out = 1, n_output

            block
                real(dp) :: t_target
                t_target = 10.0_dp**(log_t_min + (log_t_max-log_t_min)*real(n_out,dp)/real(n_output,dp))
                if (t_target <= t_yr) cycle

                do while (t_yr < t_target)
                    block
                        real(dp) :: t_sub_start, t_sub_end, dt_sub_yr, dt_sec, t_mid
                        real(dp) :: max_frac_step, frac
                        real(dp) :: S_local(N), g_trial(N), rho_here, T_here, sigma_here, r_here
                        real(dp) :: Ts_now, Tb_now
                        integer :: j

                        t_sub_start = t_yr
                        frac = g(N)/g_surface_0
                        if (frac > 1.0e-3_dp) then
                            max_frac_step = 0.02_dp
                        else
                            max_frac_step = 0.002_dp
                        end if

                        ! Same age-based cap as evolve_surface_field, but
                        ! also never step past the next injection time or
                        ! the current output target -- whichever is closer.
                        t_sub_end = min(t_target, next_injection_time, &
                                         t_sub_start*(1.0_dp+max_frac_step))

                        ! Same Ts-change bisection safeguard
                        block
                            real(dp) :: Ts_step_start, Ts_step_end
                            integer :: shrink_iter
                            Ts_step_start = Ts_at_age(max(t_sub_start,1.0e-3_dp))
                            do shrink_iter = 1, 40
                                Ts_step_end = Ts_at_age(t_sub_end)
                                if (abs(Ts_step_end-Ts_step_start) <= 0.05_dp*Ts_step_start) exit
                                t_sub_end = t_sub_start + 0.5_dp*(t_sub_end-t_sub_start)
                                if (t_sub_end-t_sub_start < 1.0e-10_dp*max(t_sub_start,1.0e-3_dp)) exit
                            end do
                        end block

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
                            sigma_here = get_sigma_given_T(rho_here, T_here, Q_values(iQ))
                            S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                        end do

                        g_trial = g
                        call gcn_step(g_trial, x, N, dx, x_s, S_local, dt_sec, theta_in=theta_diff)
                        g = g_trial
                        t_yr = t_sub_end

                        ! Inject exactly when we land on an injection boundary
                        if (abs(t_yr - next_injection_time) < 1.0e-6_dp*next_injection_time &
                            .and. .true._dp) then
                            g = g + bump
                            n_injections = n_injections + 1
                            next_injection_time = next_injection_time + injection_interval
                        end if
                    end block
                end do

                write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
            end block
        end do

        close(unit_out)
        print '(A,F4.1,A,I0,A,ES14.6)', " Q=", Q_values(iQ), "  injections=", n_injections, &
              "  final ratio at t=1e5 yr = ", g(N)/g_surface_0

    end do

end program Ch7RepeatedInjectionAdaptive

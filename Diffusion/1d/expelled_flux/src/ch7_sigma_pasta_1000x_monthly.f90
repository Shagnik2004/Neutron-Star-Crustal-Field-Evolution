program Ch7FluxConservingInjection
    ! Physically-motivated repeated injection: instead of re-injecting
    ! the FULL original flux every 100 yr (which over-injects and
    ! causes unnatural runaway growth), each injection carries only
    ! 1e-4 of the original amplitude -- derived from a magnetar-to-LPT
    ! spin-down flux-conservation argument (P: 10s -> 1000s implies
    ! only 1% of total flux is expelled over Delta_t~1e4 yr; spread
    ! over 100-yr steps gives (0.01/1e4 yr)*100 yr = 1e-4 per step).
    !
    ! Injected every 100 yr, until t=1e5 yr, for log10(g_max)=1,1.5,2.

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    integer, parameter :: n_case = 5
    real(dp), parameter :: injection_fraction = 1.0_dp   ! FULL, unscaled injection amount
    real(dp) :: log_gmax_targets(n_case), amplitudes(n_case), Q_values(n_case)
    real(dp) :: x(N), g(N), bump_full(N), bump_scaled(N)
    real(dp) :: x_c, x_s, dx, sigma_right, sigma_left, gx, x0
    real(dp) :: t_yr, g_surface_0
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

    log_gmax_targets = (/ 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp /)   ! fixed log10(g_max)=1, Q varies below
    Q_values = (/ 0.0_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp /)
    do i = 1, n_case
        amplitudes(i) = 10.0_dp**log_gmax_targets(i) - 1.0_dp
    end do

    do ic = 1, n_case

        sigma_left = sigma_right * sqrt((1.0_dp+amplitudes(ic))/amplitudes(ic))
        do i = 1, N
            gx = x(i)-x0
            if (x(i) >= x0) then
                bump_full(i) = amplitudes(ic)*exp(-gx*gx/(2.0_dp*sigma_right*sigma_right))
            else
                bump_full(i) = amplitudes(ic)*exp(-gx*gx/(2.0_dp*sigma_left*sigma_left))
            end if
        end do
        bump_scaled = injection_fraction * bump_full

        do i = 1, N
            g(i) = 1.0_dp + bump_full(i)
        end do
        g_surface_0 = g(N)
        n_injections = 1
        t_yr = 0.0_dp

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/sigma_pasta_1000x_monthly_gmax", ic, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1,A,ES10.3)') "# log10(g_max)=", log_gmax_targets(ic), &
                  "  injection_fraction=", injection_fraction
            write(unit_out, '(A)') "# log10(t/yr)   ratio"
            write(unit_out, '(F10.6,3X,ES16.8)') -99.0_dp, 1.0_dp
        end block

        ! Phase 1: t=0 to 100 yr, dt=10 yr, no injection
        do while (t_yr < 0.8333333_dp - 1.0e-9_dp)
            call evolve_one_step(g, x, N, dx, x_s, Q_values(ic), t_yr, 1.0_dp/12.0_dp, theta_diff=0.55_dp)
            t_yr = t_yr + 1.0_dp/12.0_dp
            write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
        end do

        g = g + bump_scaled
        n_injections = n_injections + 1

        ! Phase 2: t=100 to 1e5 yr, dt=100 yr, inject SCALED flux every step
        do while (t_yr < 1.0e4_dp - 1.0e-6_dp)
            call evolve_one_step(g, x, N, dx, x_s, Q_values(ic), t_yr, 1.0_dp/12.0_dp, theta_diff=0.55_dp)
            t_yr = t_yr + 1.0_dp/12.0_dp
            write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0

            if (t_yr < 1.0e4_dp - 1.0e-6_dp) then
                if (n_injections <= 3) then
                    print '(A,I0,A,ES14.6,A,ES14.6)', "   VERIFY inject #", n_injections+1, &
                          ": g(N) before=", g(N), " after=", g(N)+bump_scaled(N)
                end if
                g = g + bump_scaled
                n_injections = n_injections + 1
            end if
        end do

        ! Phase 3: t=1e5 to 1e9 yr, NO more injections (matches the
        ! flux-conservation derivation's own assumed transition
        ! timescale), adaptive stepping for efficiency (no reason to
        ! keep fine fixed dt once injections have stopped).
        block
            real(dp) :: t_target3, max_frac_step3, log_t_start3
            integer :: n_out3
            log_t_start3 = log10(t_yr)   ! wherever the sim actually is now, not a hardcoded 5.0
            do n_out3 = 1, 200
                t_target3 = 10.0_dp**(log_t_start3 + (9.0_dp-log_t_start3)*real(n_out3,dp)/200.0_dp)
                if (t_target3 <= t_yr) cycle
                do while (t_yr < t_target3)
                    block
                        real(dp) :: t_sub_start3, t_sub_end3, dt_sub_yr3
                        real(dp) :: Ts_step_start3, Ts_step_end3
                        integer :: shrink_iter3
                        t_sub_start3 = t_yr
                        max_frac_step3 = 0.05_dp
                        t_sub_end3 = min(t_target3, t_sub_start3*(1.0_dp+max_frac_step3))
                        Ts_step_start3 = Ts_at_age(max(t_sub_start3,1.0e-3_dp))
                        do shrink_iter3 = 1, 40
                            Ts_step_end3 = Ts_at_age(t_sub_end3)
                            if (abs(Ts_step_end3-Ts_step_start3) <= 0.30_dp*Ts_step_start3) exit
                            t_sub_end3 = t_sub_start3 + 0.5_dp*(t_sub_end3-t_sub_start3)
                        end do
                        dt_sub_yr3 = t_sub_end3 - t_sub_start3
                        call evolve_one_step(g, x, N, dx, x_s, Q_values(ic), t_sub_start3, dt_sub_yr3, theta_diff=0.55_dp)
                        t_yr = t_sub_end3
                    end block
                end do
                write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
            end do
        end block

        close(unit_out)
        print '(A,F4.1,A,I0,A,ES14.6)', " log10(g_max)=", log_gmax_targets(ic), &
              "  injections=", n_injections, "  final ratio at t=1e5 yr = ", g(N)/g_surface_0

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

        ! Ts-change bisection safeguard: subdivide this call's dt_yr
        ! into smaller sub-steps if Ts changes by more than 5% within
        ! any single one -- fixes the early-time oscillation found
        ! via check_early_Ts.f90 (Ts drops ~18% from t=10 to 20 yr,
        ! well above safe threshold, with no safeguard previously
        ! present in this standalone driver).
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
                    ! Reduction applied ONLY within the pasta-phase band
                    ! (rho in [1e14, 1.29e14] g/cm^3, i.e. x in
                    ! [0.923897, 0.929071]) -- normal sigma everywhere else.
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

end program Ch7FluxConservingInjection

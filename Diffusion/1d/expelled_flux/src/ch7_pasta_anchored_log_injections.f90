program Ch7PastaAnchoredAdaptive
    ! Pasta-anchored setup (N=1000, x0=pasta-layer midpoint,
    ! width=0.00517, log10(g_max)=1, Q=0.1 [assumed]), now using the
    ! SAME adaptive stepping as evolve_surface_field: age-based
    ! coarse/fine max_frac_step, Ts-change bisection safeguard,
    ! theta=0.55. Injection every 10000 yr, capped at t=1e5 yr
    ! (per earlier agreement -- flag if this should change).

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior

    implicit none

    integer, parameter :: N = 1000
    real(dp), parameter :: amplitude = 9.0_dp
    real(dp), parameter :: Q_imp = 0.1_dp
    real(dp), parameter :: theta_diff = 0.55_dp
    real(dp), parameter :: pasta_width = 0.00517_dp
    real(dp), parameter :: sigma_right = pasta_width/2.3548_dp
    integer, parameter :: n_injection_times = 9
    real(dp), parameter :: log_t_min = -1.0_dp, log_t_max = 9.0_dp
    integer, parameter :: n_output = 300

    real(dp) :: x(N), g(N), bump(N)
    real(dp) :: x_c, x_s, dx, sigma_left, gx, x0
    real(dp) :: x_pasta_lower, rho_anchor, T_anchor_ref, sigma_anchor_ref
    real(dp) :: R_star_cm, t_yr, g_surface_0, next_injection_time
    real(dp) :: injection_times(n_injection_times)
    integer :: inj_idx
    integer :: i, unit_out, n_injections, n_out

    print '(A)', "=========================================="
    print '(A)', " SETUP"
    print '(A)', "=========================================="

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = get_x_crust_core()
    x_pasta_lower = get_x_at_density(1.0e14_dp)
    x0 = 0.5_dp*(x_pasta_lower + x_c)

    print '(A,F10.6)', " Crust-core boundary x_c = ", x_c
    print '(A,F10.6)', " Pasta phase lower bound x = ", x_pasta_lower
    print '(A,F10.6)', " Anchor point x0 (pasta midpoint) = ", x0

    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do
    R_star_cm = crust_R_star_km * 1.0e5_dp

    rho_anchor = get_rho_at_r(x0*crust_R_star_km)
    print '(A,ES14.6,A)', " density calculated: rho = ", rho_anchor, " g/cm^3"

    T_anchor_ref = T_interior(Ts_at_age(0.1_dp), crust_gs)
    sigma_anchor_ref = get_sigma_given_T(rho_anchor, T_anchor_ref, Q_imp)
    print '(A,ES14.6,A)', " conductivity calculated: sigma = ", sigma_anchor_ref, " s^-1 (at t~0, Q=0.1)"

    sigma_left = sigma_right * sqrt((1.0_dp+amplitude)/amplitude)
    do i = 1, N
        gx = x(i)-x0
        if (x(i) >= x0) then
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_right*sigma_right))
        else
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_left*sigma_left))
        end if
    end do

    do i = 1, N
        g(i) = 1.0_dp + bump(i)
    end do
    g_surface_0 = g(N)
    n_injections = 1
    t_yr = 10.0_dp**log_t_min
    do i = 1, n_injection_times
        injection_times(i) = 10.0_dp**real(i,dp)
    end do
    inj_idx = 1
    next_injection_time = injection_times(inj_idx)

    print '(A,ES14.6)', " Initial g(surface) = ", g_surface_0
    print '(A)', "=========================================="
    print '(A)', " EVOLUTION (adaptive stepping)"
    print '(A)', "=========================================="

    open(newunit=unit_out, file="output/pasta_anchored_log_injections_surface.dat", status="replace", action="write")
    write(unit_out, '(A)') "# log10(t/yr)   ratio"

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

                    t_sub_end = min(t_target, next_injection_time, t_sub_start*(1.0_dp+max_frac_step))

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
                        sigma_here = get_sigma_given_T(rho_here, T_here, Q_imp)
                        S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                    end do

                    g_trial = g
                    call gcn_step(g_trial, x, N, dx, x_s, S_local, dt_sec, theta_in=theta_diff)
                    g = g_trial
                    t_yr = t_sub_end

                    if (abs(t_yr - next_injection_time) < 1.0e-6_dp*next_injection_time &
                        .and. inj_idx <= n_injection_times) then
                        g = g + bump
                        n_injections = n_injections + 1
                        print '(A,F16.2,A,I0,A,ES14.6)', "   INJECT at t = ", t_yr, " yr   count = ", &
                              n_injections, "   g(surface)/g0 = ", g(N)/g_surface_0
                        inj_idx = inj_idx + 1
                        if (inj_idx <= n_injection_times) then
                            next_injection_time = injection_times(inj_idx)
                        else
                            next_injection_time = 10.0_dp**(log_t_max+1.0_dp)
                        end if
                    end if
                end block
            end do

            write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
        end block
    end do

    close(unit_out)

    print '(A)', "=========================================="
    print '(A)', " DONE"
    print '(A)', "=========================================="
    print '(A,I0)', " Total injections: ", n_injections
    print '(A,ES14.6)', " Final ratio at t=1e5 yr: ", g(N)/g_surface_0
    print *, "Written to output/pasta_anchored_log_injections_surface.dat"

end program Ch7PastaAnchoredAdaptive

program Pasta1DPar2
    ! Command-line (Q, x0) version. Injection every 1 yr until
    ! t=1e4 yr, then pure adaptive stepping (2%/0.2% thresholds,
    ! no manual cap), evolved to t=1e9 yr. Pasta-only conductivity
    ! reduced 1000x (at its fixed physical location regardless of
    ! anchor). Validated field_evolution module (gcn_step), N=2000.
    ! Usage: ./pasta_1d_par2 <Q_value> <x0_value>

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    real(dp) :: Q_imp, x0
    real(dp) :: x(N), g(N), bump(N)
    real(dp) :: x_c, x_s, dx, sigma_right, sigma_left, gx
    real(dp) :: t_yr, g_surface_0
    real(dp), parameter :: amplitude = 9.0_dp
    real(dp), parameter :: injection_cutoff = 1.0e4_dp
    integer :: i, unit_out, n_injections
    character(len=32) :: arg_str1, arg_str2
    character(len=64) :: fname

    if (command_argument_count() < 2) then
        print *, "Usage: ./pasta_1d_par2 <Q_value> <x0_value>"
        stop 1
    end if
    call get_command_argument(1, arg_str1)
    call get_command_argument(2, arg_str2)
    read(arg_str1, *) Q_imp
    read(arg_str2, *) x0

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    sigma_right = 0.006_dp/2.3548_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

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
        g(i) = min(1.0_dp, (x(i)-x_c)/(5.0_dp*dx)) * (1.0_dp + bump(i))
    end do
    g_surface_0 = g(N)
    n_injections = 1
    t_yr = 0.0_dp

    write(fname, '(A,F4.2,A,F4.2,A)') "output/pasta_1d_par2_Q", Q_imp, "_x0_", x0, ".dat"
    open(newunit=unit_out, file=trim(fname), status="replace", action="write")
    write(unit_out, '(A,F5.2,A,F5.2)') "# Q=", Q_imp, "  x0=", x0
    write(unit_out, '(A)') "# log10(t/yr)   ratio"

    do while (t_yr < injection_cutoff - 1.0e-6_dp)
        call evolve_one_step(g, x, N, dx, x_s, Q_imp, t_yr, 1.0_dp, theta_diff=0.55_dp)
        t_yr = t_yr + 1.0_dp
        g = g + bump
        n_injections = n_injections + 1
        if (mod(n_injections, 5) == 0) then
            write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
            print '(A,F5.2,A,F5.2,A,ES14.6,A,I0)', "  Q=", Q_imp, "  x0=", x0, &
                  "  t_yr=", t_yr, "  injections=", n_injections
            flush(6)
        end if
    end do

    block
        real(dp) :: t_target2, max_frac_step2, frac2, log_t_start2
        integer :: n_out2
        log_t_start2 = log10(t_yr)
        do n_out2 = 1, 300
            t_target2 = 10.0_dp**(log_t_start2 + (12.0_dp-log_t_start2)*real(n_out2,dp)/300.0_dp)
            if (t_target2 <= t_yr) cycle
            do while (t_yr < t_target2)
                block
                    real(dp) :: t_sub_start2, t_sub_end2, dt_sub_yr2
                    real(dp) :: Ts_step_start2, Ts_step_end2
                    integer :: shrink_iter2
                    t_sub_start2 = t_yr

                    frac2 = g(N)/g_surface_0
                    if (frac2 > 1.0e-3_dp) then
                        max_frac_step2 = 0.02_dp
                    else
                        max_frac_step2 = 0.002_dp
                    end if

                    t_sub_end2 = min(t_target2, t_sub_start2*(1.0_dp+max_frac_step2))
                    if (t_sub_end2 <= t_sub_start2) t_sub_end2 = t_sub_start2 + 1.0e-6_dp

                    Ts_step_start2 = Ts_at_age(max(t_sub_start2,1.0e-3_dp))
                    do shrink_iter2 = 1, 40
                        Ts_step_end2 = Ts_at_age(t_sub_end2)
                        if (abs(Ts_step_end2-Ts_step_start2) <= 0.30_dp*Ts_step_start2) exit
                        t_sub_end2 = t_sub_start2 + 0.5_dp*(t_sub_end2-t_sub_start2)
                    end do
                    dt_sub_yr2 = t_sub_end2 - t_sub_start2
                    call evolve_one_step(g, x, N, dx, x_s, Q_imp, t_sub_start2, dt_sub_yr2, theta_diff=0.55_dp)
                    t_yr = t_sub_end2
                end block
            end do
            write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
            print '(A,F5.2,A,F5.2,A,ES14.6)', "  Q=", Q_imp, "  x0=", x0, "  t_yr=", t_yr
            flush(6)
        end do
    end block

    close(unit_out)
    print '(A,F5.2,A,F5.2,A,I0,A,ES14.6)', " Q=", Q_imp, "  x0=", x0, &
          "  injections=", n_injections, "  final ratio = ", g(N)/g_surface_0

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

end program Pasta1DPar2

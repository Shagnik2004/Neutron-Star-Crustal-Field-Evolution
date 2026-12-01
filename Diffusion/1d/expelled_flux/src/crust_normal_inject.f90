program NormalInject
    ! Normal g profile: g = 1 + Gaussian bump in the pasta phase, no crustal step.
    ! usage: ./crust_normal_inject period pasta_div log_gmax   (defaults 10 1000 2)

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_Q = 5
    real(dp), parameter :: pi_c = 3.14159265358979323846_dp
    real(dp), parameter :: xc = 0.90_dp, xs = 1.0_dp
    real(dp), parameter :: gw1 = 0.006_dp, xm2 = 0.925_dp, gw2 = 0.0025_dp
    real(dp), parameter :: t_inj_stop = 1.0e4_dp, log_t_end = 10.0_dp
    real(dp), parameter :: dlog_out = 1.0_dp/30.0_dp

    real(dp) :: Q_values(n_Q)
    real(dp) :: x(N), g(N), g_crust(N), g_bump(N)
    real(dp) :: dx, period, t_yr, next_inj, dt, next_out, g_surface_0
    real(dp) :: gx, log_inj, pasta_div, amp, sigma_right, sigma_left, x0
    integer :: i, iQ, unit_out, n_inj, nargs
    logical :: hit
    character(len=32) :: arg
    character(len=96) :: fname

    period = 10.0_dp; pasta_div = 1000.0_dp; log_inj = 2.0_dp
    nargs = command_argument_count()
    if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) period; end if
    if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) pasta_div; end if
    if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) log_inj; end if

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    dx = (xs - xc)/real(N-1, dp)
    do i = 1, N
        x(i) = xc + real(i-1,dp)*dx
    end do

    ! normal profile: g = 1 + asymmetric Gaussian (pasta-phase bump), no crustal step
    amp = 10.0_dp**log_inj - 1.0_dp; x0 = 0.926484_dp
    sigma_right = 0.006_dp/2.3548_dp
    sigma_left = sigma_right*sqrt((1.0_dp+amp)/amp)
    g_crust = 1.0_dp
    do i = 1, N
        gx = x(i) - x0
        if (gx >= 0.0_dp) then
            g_bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_right**2))
        else
            g_bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_left**2))
        end if
    end do

    Q_values = (/ 0.0_dp, 0.01_dp, 0.05_dp, 0.1_dp, 0.2_dp /)

    do iQ = 1, n_Q
        g = g_crust + g_bump
        g_surface_0 = g(N)
        t_yr = 0.1_dp
        next_inj = period
        n_inj = 1
        next_out = -1.0_dp

        write(fname, '(A,I0,A,I0,A,F3.1,A,F4.2,A)') "output/normal_P", nint(period), "_S", nint(pasta_div), &
              "_A", log_inj, "_Q", Q_values(iQ), ".dat"
        open(newunit=unit_out, file=trim(fname), status="replace", action="write")
        write(unit_out, '(A,I0)') "# model=1D sigma_pasta_reduced=1 N=", N
        write(unit_out, '(A,F5.2,A,ES9.2,A,ES9.2)') "# Q=", Q_values(iQ), "  period_yr=", period, "  pasta_div=", pasta_div
        write(unit_out, '(A)') "# columns: log10(t/yr)  Bs/B0"
        write(unit_out, '(F10.4,3X,ES16.8)') -1.0_dp, 1.0_dp
        next_out = -1.0_dp + dlog_out

        do while (log10(t_yr) < log_t_end - 1.0e-9_dp)
            dt = 0.05_dp*t_yr
            hit = .false.
            if (next_inj < t_inj_stop - 1.0e-9_dp) then
                if (t_yr + dt >= next_inj*(1.0_dp - 1.0e-12_dp)) then
                    dt = next_inj - t_yr
                    hit = .true.
                end if
            end if
            if (t_yr + dt > 10.0_dp**log_t_end) dt = 10.0_dp**log_t_end - t_yr
            if (dt > 0.0_dp) call evolve_one_step(g, x, N, dx, xs, Q_values(iQ), t_yr, dt, 0.55_dp)
            t_yr = t_yr + dt
            if (hit) then
                t_yr = next_inj
                g = g + g_bump
                n_inj = n_inj + 1
                next_inj = next_inj + period
            end if
            if (log10(t_yr) >= next_out) then
                write(unit_out, '(F10.4,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
                next_out = next_out + dlog_out
            end if
        end do
        close(unit_out)
        print '(A,I0,A,I0,A,F5.2,A,I0,A,ES14.6)', " P=", nint(period), " S=", nint(pasta_div), "  Q=", Q_values(iQ), &
              "  injections=", n_inj, "  final ratio at 1e10 yr = ", g(N)/g_surface_0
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
        real(dp) :: t_sub_start, t_sub_end, dt_sub_yr, Ts_step_start, Ts_step_end
        integer :: j, shrink_iter

        R_star_cm = crust_R_star_km * 1.0e5_dp
        t_sub_start = t_start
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
                if (x(j) >= 0.923897_dp .and. x(j) <= 0.929071_dp) sigma_here = sigma_here / pasta_div
                S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
            end do

            dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp
            call gcn_step(g, x, N, dx, x_s, S_local, dt_sec, theta_in=theta_diff)
            t_sub_start = t_sub_end
        end do
    end subroutine evolve_one_step

end program NormalInject

program Ch7RepeatedInjectionV2
    ! Variant: t=0 to 10 yr, dt=1 yr (original Gaussian evolving,
    ! no injection yet). At t=10 yr, dt switches to 10 yr, and a
    ! fresh copy of the SAME bump is injected (added) at every
    ! subsequent 10-yr step, continuing to t=1e5 yr.

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior

    implicit none

    integer, parameter :: N = 2000
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: amplitude = 9.0_dp   ! log10(g_max)=1
    real(dp), parameter :: Q_imp = 0.1_dp
    real(dp), parameter :: theta_diff = 0.55_dp

    real(dp) :: x(N), g(N), bump(N)
    real(dp) :: x_c, x_s, dx, sigma_left, gx
    real(dp) :: R_star_cm, t_yr, g_surface_0
    integer :: i, unit_out, n_injections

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

    do i = 1, N
        g(i) = 1.0_dp + bump(i)
    end do
    g_surface_0 = g(N)
    n_injections = 1

    open(newunit=unit_out, file="output/repeated_injection_v2_surface.dat", status="replace", action="write")
    write(unit_out, '(A)') "# log10(t/yr)   ratio"

    t_yr = 0.0_dp

    ! ---- Phase 1: t=0 to 10 yr, dt=1 yr, no injection ----
    do while (t_yr < 10.0_dp - 1.0e-9_dp)
        call evolve_one_step(g, x, N, dx, x_s, Q_imp, t_yr, 1.0_dp, R_star_cm, theta_diff)
        t_yr = t_yr + 1.0_dp
        write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
    end do

    ! -- inject at t=10 --
    g = g + bump
    n_injections = n_injections + 1

    ! ---- Phase 2: t=10 to 1e5 yr, dt=10 yr, inject every step ----
    do while (t_yr < 1.0e5_dp - 1.0e-6_dp)
        call evolve_one_step(g, x, N, dx, x_s, Q_imp, t_yr, 10.0_dp, R_star_cm, theta_diff)
        t_yr = t_yr + 10.0_dp
        write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0

        if (t_yr < 1.0e5_dp - 1.0e-6_dp) then
            g = g + bump
            n_injections = n_injections + 1
        end if
    end do

    close(unit_out)
    print '(A,I0)', " Total injections: ", n_injections
    print '(A,ES14.6)', " Final ratio at t=1e5 yr: ", g(N)/g_surface_0
    print *, "Written to output/repeated_injection_v2_surface.dat"

contains

    subroutine evolve_one_step(g, x, N, dx, x_s, Q, t_start, dt_yr, R_star_cm, theta)
        implicit none
        integer, intent(in) :: N
        real(dp), intent(inout) :: g(N)
        real(dp), intent(in) :: x(N), dx, x_s, Q, t_start, dt_yr, R_star_cm, theta
        real(dp) :: S_local(N), rho_here, T_here, sigma_here, r_here
        real(dp) :: t_mid, Ts_now, Tb_now, dt_sec
        integer :: j

        t_mid = t_start + 0.5_dp*dt_yr
        Ts_now = Ts_at_age(max(t_mid,1.0e-3_dp))
        Tb_now = T_interior(Ts_now, crust_gs)

        do j = 1, N
            r_here = x(j)*crust_R_star_km
            rho_here = get_rho_at_r(r_here)
            T_here = temperature_of_rho(rho_here, Tb_now, Ts_now, crust_gs)
            sigma_here = get_sigma_given_T(rho_here, T_here, Q)
            S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
        end do

        dt_sec = dt_yr * 365.25_dp * 86400.0_dp
        call gcn_step(g, x, N, dx, x_s, S_local, dt_sec, theta_in=theta)

    end subroutine evolve_one_step

end program Ch7RepeatedInjectionV2

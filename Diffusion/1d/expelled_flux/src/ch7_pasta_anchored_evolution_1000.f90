program Ch7PastaAnchoredEvolution
    ! Fresh, self-contained build:
    !   - N=1000 spatial grid
    !   - flux anchored at the midpoint of the pasta phase (Chamel
    !     2008 Sec 7.2 lower bound rho>=1e14 g/cm^3, to our crust-core
    !     boundary rho=1.29e14 g/cm^3), width=0.00517 (physically
    !     derived pasta-layer thickness), log10(g_max)=1 (amplitude=9)
    !   - Q=0.1 (not specified by request; using project's common
    !     baseline value -- flagged explicitly here and in output)
    !   - t=0: first flux deposited, evolves normally
    !   - dt=10 yr until t=100 yr (no injection yet)
    !   - dt=100 yr from t=100 yr onward; a fresh copy of the SAME
    !     flux (bump only, no baseline -- see earlier discussion) is
    !     added at every subsequent 100-yr step, evolving alongside
    !     everything already present, until t=1e5 yr
    !   - fixed dt throughout (NOT adaptive), as explicitly requested

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior

    implicit none

    integer, parameter :: N = 1000
    real(dp), parameter :: amplitude = 9.0_dp   ! log10(g_max)=1 exactly
    real(dp), parameter :: Q_imp = 0.1_dp       ! ASSUMED -- not specified in request
    real(dp), parameter :: theta_diff = 0.55_dp
    real(dp), parameter :: pasta_width = 0.00517_dp
    real(dp), parameter :: sigma_right = pasta_width/2.3548_dp

    real(dp) :: x(N), g(N), bump(N)
    real(dp) :: x_c, x_s, dx, sigma_left, gx, x0
    real(dp) :: x_pasta_lower, rho_anchor, T_anchor_ref, sigma_anchor_ref
    real(dp) :: R_star_cm, t_yr, g_surface_0
    integer :: i, unit_out, n_injections

    print '(A)', "=========================================="
    print '(A)', " SETUP"
    print '(A)', "=========================================="

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = get_x_crust_core()   ! rho=1.29e14 g/cm^3, real EOS-sourced boundary
    x_pasta_lower = get_x_at_density(1.0e14_dp)   ! Chamel 2008 Sec 7.2 lower bound
    x0 = 0.5_dp*(x_pasta_lower + x_c)   ! anchor: midpoint of pasta layer

    print '(A,F10.6)', " Crust-core boundary x_c = ", x_c
    print '(A,F10.6)', " Pasta phase lower bound (rho=1e14) x = ", x_pasta_lower
    print '(A,F10.6,A)', " Anchor point x0 (pasta midpoint) = ", x0, "  <-- assumption, flagged"

    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do
    R_star_cm = crust_R_star_km * 1.0e5_dp

    ! -- density at anchor --
    rho_anchor = get_rho_at_r(x0*crust_R_star_km)
    print '(A,ES14.6,A)', " density calculated: rho = ", rho_anchor, " g/cm^3"

    ! -- reference conductivity at anchor (using t~0 boundary temperature) --
    T_anchor_ref = T_interior(Ts_at_age(0.1_dp), crust_gs)
    sigma_anchor_ref = get_sigma_given_T(rho_anchor, T_anchor_ref, Q_imp)
    print '(A,ES14.6,A)', " conductivity calculated: sigma = ", sigma_anchor_ref, " s^-1 (at t~0, Q=0.1)"

    ! -- build the bump shape (curvature-matched, width=0.00517) --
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

    print '(A,ES14.6)', " Initial g(surface) = ", g_surface_0
    print '(A)', "=========================================="
    print '(A)', " EVOLUTION"
    print '(A)', "=========================================="

    open(newunit=unit_out, file="output/pasta_anchored_1000_surface.dat", status="replace", action="write")
    write(unit_out, '(A)') "# log10(t/yr)   ratio"

    t_yr = 0.0_dp

    ! ---- Phase 1: t=0 to 100 yr, dt=10 yr, no injection ----
    do while (t_yr < 100.0_dp - 1.0e-9_dp)
        call evolve_one_step(g, x, N, dx, x_s, Q_imp, t_yr, 10.0_dp, R_star_cm, theta_diff)
        t_yr = t_yr + 10.0_dp
        write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0
        print '(A,F10.2,A,ES14.6)', "   t = ", t_yr, " yr   g(surface)/g0 = ", g(N)/g_surface_0
    end do

    print '(A)', "  --- Phase 1 complete, switching to dt=100 yr, injections begin ---"

    ! -- inject at t=100 (first injection after Phase 1) --
    g = g + bump
    n_injections = n_injections + 1

    ! ---- Phase 2: t=100 to 1e5 yr, dt=100 yr, inject every 1000 yr (every 10th step) ----
    block
        real(dp), parameter :: injection_interval = 1000.0_dp
        real(dp) :: next_injection_time
        next_injection_time = 100.0_dp + injection_interval

        do while (t_yr < 1.0e5_dp - 1.0e-6_dp)
            call evolve_one_step(g, x, N, dx, x_s, Q_imp, t_yr, 100.0_dp, R_star_cm, theta_diff)
            t_yr = t_yr + 100.0_dp
            write(unit_out, '(F10.6,3X,ES16.8)') log10(t_yr), g(N)/g_surface_0

            if (mod(n_injections, 20) == 0 .or. t_yr >= 1.0e5_dp - 1.0e-6_dp) then
                print '(A,F12.2,A,I0,A,ES14.6)', "   t = ", t_yr, " yr   injections = ", n_injections, &
                      "   g(surface)/g0 = ", g(N)/g_surface_0
            end if

            if (abs(t_yr - next_injection_time) < 1.0e-6_dp .and. t_yr < 1.0e5_dp - 1.0e-6_dp) then
                g = g + bump
                n_injections = n_injections + 1
                next_injection_time = next_injection_time + injection_interval
            end if
        end do
    end block

    close(unit_out)

    print '(A)', "=========================================="
    print '(A)', " DONE"
    print '(A)', "=========================================="
    print '(A,I0)', " Total injections: ", n_injections
    print '(A,ES14.6)', " Final ratio at t=1e5 yr: ", g(N)/g_surface_0
    print *, "Written to output/pasta_anchored_1000_surface.dat"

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

end program Ch7PastaAnchoredEvolution

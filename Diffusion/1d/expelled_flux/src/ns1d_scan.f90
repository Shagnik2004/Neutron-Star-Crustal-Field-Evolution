program NS1DScan
    ! Q=0, sigma unreduced, no injection: surface-field decay vs centre of the step profile.
    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution
    use t_of_rho, only: temperature_of_rho, T_interior
    implicit none
    integer, parameter :: N = 2000, ncase = 8, nmark = 2
    real(dp), parameter :: x_c = 0.90_dp, x_s = 1.0_dp, delta = 0.006_dp
    real(dp), parameter :: taper_width = 1.67e-3_dp, theta_diff = 0.55_dp
    real(dp), parameter :: t_start = 1.0e-3_dp
    real(dp), parameter :: t_mark(nmark) = (/ 1.0e5_dp, 1.0e9_dp /)
    real(dp), parameter :: tgt(ncase) = (/ 11.0_dp, 11.5_dp, 12.0_dp, 12.5_dp, 13.0_dp, 13.5_dp, 14.0_dp, -1.0_dp /)
    real(dp), parameter :: thesis(5) = (/ -1.70_dp, -1.43_dp, -1.13_dp, -0.92_dp, -0.68_dp /)
    real(dp) :: x(N), g(N), rho_grid(N), S_local(N), res(nmark)
    real(dp) :: dx, R_star_cm, x0, g_surf0, t_yr, t_target, t_sub_end, dt_yr, dt_sec, f_cap, Ts0, Ts1
    integer :: i, k, ic, im

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")
    dx = (x_s - x_c)/real(N-1, dp)
    R_star_cm = crust_R_star_km*1.0e5_dp
    do i = 1, N
        x(i) = x_c + real(i-1, dp)*dx
        rho_grid(i) = get_rho_at_r(x(i)*crust_R_star_km)
    end do
    print '(A)', ' case  log10(rho)target  x0       log10(rho) at x0   log(Bs/B0) 1e5 yr   1e9 yr    thesis(by eye)'
    do ic = 1, ncase
        if (ic < ncase) then
            x0 = x(N)
            do i = 2, N
                if (log10(rho_grid(i)) <= tgt(ic)) then
                    x0 = x(i-1) + dx*(log10(rho_grid(i-1)) - tgt(ic)) &
                         /(log10(rho_grid(i-1)) - log10(rho_grid(i)))
                    exit
                end if
            end do
        else
            x0 = 0.934_dp
        end if
        do i = 1, N
            g(i) = min(1.0_dp, (x(i)-x_c)/taper_width)*0.5_dp*erfc((x0-x(i))/delta)
        end do
        g_surf0 = g(N)
        t_yr = t_start
        do im = 1, nmark
            t_target = t_mark(im)
            do while (t_yr < t_target)
                f_cap = 0.02_dp
                if (g(N)/g_surf0 <= 1.0e-3_dp) f_cap = 0.002_dp
                t_sub_end = min(t_target, t_yr*(1.0_dp + f_cap))
                if (t_sub_end <= t_yr) t_sub_end = t_yr + 1.0e-6_dp
                Ts0 = Ts_at_age(max(t_yr, 1.0e-3_dp))
                do k = 1, 40
                    Ts1 = Ts_at_age(t_sub_end)
                    if (abs(Ts1-Ts0) <= 0.05_dp*Ts0) exit
                    t_sub_end = t_yr + 0.5_dp*(t_sub_end - t_yr)
                end do
                dt_yr = t_sub_end - t_yr
                dt_sec = dt_yr*365.25_dp*86400.0_dp
                call compute_S(sqrt(max(t_yr, 1.0e-3_dp)*t_sub_end))
                call gcn_step(g, x, N, dx, x_s, S_local, dt_sec, theta_in=theta_diff)
                t_yr = t_sub_end
            end do
            res(im) = log10(max(g(N)/g_surf0, 1.0e-30_dp))
        end do
        if (ic <= 5) then
            print '(I4,4X,F8.2,8X,F8.5,4X,F9.3,10X,F9.3,4X,F9.3,4X,F9.2)', ic, tgt(ic), x0, &
                  log10(get_rho_at_r(x0*crust_R_star_km)), res(1), res(2), thesis(ic)
        else
            print '(I4,4X,F8.2,8X,F8.5,4X,F9.3,10X,F9.3,4X,F9.3,4X,A)', ic, tgt(ic), x0, &
                  log10(get_rho_at_r(x0*crust_R_star_km)), res(1), res(2), '    -'
        end if
    end do

contains

    subroutine compute_S(t_mid)
        real(dp), intent(in) :: t_mid
        real(dp) :: Ts_now, Tb_now, T_here, sigma_here
        integer :: kk
        Ts_now = Ts_at_age(max(t_mid, 1.0e-3_dp))
        Tb_now = T_interior(Ts_now, crust_gs)
        do kk = 1, N
            T_here = temperature_of_rho(rho_grid(kk), Tb_now, Ts_now, crust_gs)
            sigma_here = get_sigma_given_T(rho_grid(kk), T_here, 0.0_dp)
            S_local(kk) = c_light**2/(4.0_dp*pi*sigma_here*R_star_cm**2)
        end do
    end subroutine compute_S

end program NS1DScan

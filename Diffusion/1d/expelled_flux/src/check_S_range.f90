program CheckSRange
    use utilities
    use crust_model
    use cooling_curve
    use t_of_rho, only: temperature_of_rho, T_interior
    use tov_constants, only: c_light, pi
    implicit none

    integer, parameter :: N = 2000
    real(dp) :: x(N), S(N)
    real(dp) :: x_c, x_s, dx, R_star_cm
    real(dp) :: t_yr, Ts_now, Tb_now, rho_here, T_here, sigma_here, r_here
    real(dp), parameter :: Q_imp = 0.1_dp
    integer :: i

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s-x_c)/real(N-1,dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do
    R_star_cm = crust_R_star_km*1.0e5_dp

    print '(A)', "  log10(t/yr)   Ts(K)        S_min          S_max          ratio(max/min)"
    do i = -10, 20
        t_yr = 10.0_dp**(7.0_dp + real(i,dp)*0.05_dp)
        Ts_now = Ts_at_age(t_yr)
        Tb_now = T_interior(Ts_now, crust_gs)

        block
            integer :: j
            real(dp) :: rho_j, T_j, sig_j
            S = 0.0_dp
            do j = 1, N
                r_here = x(j)*crust_R_star_km
                rho_j = get_rho_at_r(r_here)
                T_j = temperature_of_rho(rho_j, Tb_now, Ts_now, crust_gs)
                sig_j = get_sigma_given_T(rho_j, T_j, Q_imp)
                S(j) = c_light**2/(4.0_dp*pi*sig_j*R_star_cm**2)
            end do
        end block

        print '(F12.4,3X,ES12.4,3X,ES12.4,3X,ES12.4,3X,ES12.4)', log10(t_yr), Ts_now, &
              minval(S), maxval(S), maxval(S)/minval(S)
    end do

end program CheckSRange

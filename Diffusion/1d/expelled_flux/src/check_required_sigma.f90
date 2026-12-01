program CheckRequiredSigma
    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    implicit none

    real(dp) :: x0, dx_to_surface, R_star_cm, tau_target_sec, sigma_needed
    real(dp) :: rho_here, sigma_actual, T_here

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x0 = 0.936484_dp
    dx_to_surface = 1.0_dp - x0
    R_star_cm = crust_R_star_km * 1.0e5_dp
    tau_target_sec = 1.0e5_dp * 365.25_dp * 86400.0_dp

    ! sigma_needed from tau ~ dx^2 / S, S = c^2/(4*pi*sigma*R^2)
    sigma_needed = tau_target_sec * c_light**2 / (4.0_dp*pi*dx_to_surface**2*R_star_cm**2)

    print '(A,F10.6)', " x0 = ", x0
    print '(A,F10.6)', " distance to surface (dx) = ", dx_to_surface
    print '(A,ES14.6)', " sigma NEEDED for tau~1e5 yr = ", sigma_needed

    ! compare to what our model actually gives, at a few representative times
    rho_here = get_rho_at_r(x0*crust_R_star_km)
    print '(A,ES14.6)', " rho at anchor = ", rho_here
    print '(A)', "  t(yr)     Ts(K)        sigma(Q=0)     sigma(Q=0.1)   sigma(Q=0.4)   ratio_needed/actual(Q=0.4)"
    block
        real(dp) :: t_yr, s0, s01, s04
        integer :: i
        do i = 0, 4
            t_yr = 10.0_dp**real(i,dp)
            T_here = Ts_at_age(t_yr)
            s0 = get_sigma_given_T(rho_here, T_here, 0.0_dp)
            s01 = get_sigma_given_T(rho_here, T_here, 0.1_dp)
            s04 = get_sigma_given_T(rho_here, T_here, 0.4_dp)
            print '(ES10.2,3X,ES12.4,3X,ES12.4,3X,ES12.4,3X,ES12.4,3X,F12.6)', &
                  t_yr, T_here, s0, s01, s04, sigma_needed/s04
        end do
    end block

end program CheckRequiredSigma

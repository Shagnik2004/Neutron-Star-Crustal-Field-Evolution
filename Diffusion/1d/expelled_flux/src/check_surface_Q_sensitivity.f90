program CheckSurfaceQSensitivity
    use utilities
    use crust_model
    use cooling_curve
    implicit none

    real(dp) :: rho_surf, T_here, sigma0, sigma04, t_yr
    integer :: i

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    rho_surf = get_rho_at_r(0.999_dp*crust_R_star_km)   ! near true surface

    print '(A,ES14.6)', " rho near surface (x=0.999): ", rho_surf
    print '(A)', "  t(yr)      Ts(K)         sigma(Q=0)     sigma(Q=0.4)    ratio(Q0/Q0.4)"
    do i = 0, 8
        t_yr = 10.0_dp**real(i,dp)
        T_here = Ts_at_age(t_yr)
        sigma0 = get_sigma_given_T(rho_surf, T_here, 0.0_dp)
        sigma04 = get_sigma_given_T(rho_surf, T_here, 0.4_dp)
        print '(ES10.2,3X,ES12.4,3X,ES12.4,3X,ES12.4,3X,F10.4)', t_yr, T_here, sigma0, sigma04, sigma0/sigma04
    end do

end program CheckSurfaceQSensitivity

program CheckQ0Freeze
    use utilities
    use crust_model
    use cooling_curve
    implicit none

    real(dp) :: rho_test, T_here, sigma0, t_yr
    integer :: i

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    rho_test = get_rho_at_r(0.936484_dp*crust_R_star_km)

    print '(A,ES14.6)', " rho at anchor: ", rho_test
    print '(A)', "  t(yr)      Ts(K)         sigma(Q=0)"
    do i = 0, 9
        t_yr = 10.0_dp**real(i,dp)
        T_here = Ts_at_age(t_yr)
        sigma0 = get_sigma_given_T(rho_test, T_here, 0.0_dp)
        print '(ES10.2,3X,ES12.4,3X,ES14.6)', t_yr, T_here, sigma0
    end do

end program CheckQ0Freeze

program CheckAnchorSigma
    use utilities
    use crust_model
    use cooling_curve
    implicit none

    real(dp) :: rho_anchor, T_here, sigma_val, t_yr
    integer :: i, iQ
    real(dp) :: Q_values(5)

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    rho_anchor = get_rho_at_r(0.926484_dp*crust_R_star_km)
    Q_values = (/ 0.0_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp /)

    print '(A,ES14.6)', " rho at x0=0.926484: ", rho_anchor
    print '(A)', "  t(yr)     Ts(K)       sigma(Q=0)     sigma(Q=0.1)   sigma(Q=0.2)   sigma(Q=0.3)   sigma(Q=0.4)"
    do i = 0, 4
        t_yr = 10.0_dp**real(i,dp)
        T_here = Ts_at_age(t_yr)
        write(*,'(ES10.2,3X,ES12.4)',advance='no') t_yr, T_here
        do iQ = 1, 5
            sigma_val = get_sigma_given_T(rho_anchor, T_here, Q_values(iQ))
            write(*,'(3X,ES12.4)',advance='no') sigma_val
        end do
        print *
    end do

end program CheckAnchorSigma

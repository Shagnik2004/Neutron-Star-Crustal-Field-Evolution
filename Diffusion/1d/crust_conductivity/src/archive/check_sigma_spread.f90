program CheckSigmaSpread
    use utilities
    use crust_model
    implicit none
    real(dp) :: rho_targets(5), sigma_here
    integer :: i
    rho_targets = (/ 1.0e13_dp, 10.0_dp**12.5_dp, 1.0e12_dp, 10.0_dp**11.5_dp, 1.0e11_dp /)
    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    print *, "rho          sigma(fixed T=Tb)     log10(sigma)"
    do i = 1, 5
        sigma_here = get_sigma_given_T(rho_targets(i), crust_Tb, 0.0_dp)
        print '(ES10.3,3X,ES14.6,3X,F10.4)', rho_targets(i), sigma_here, log10(sigma_here)
    end do
end program CheckSigmaSpread

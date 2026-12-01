program CheckSigmaSensitivity
    use utilities
    use crust_model
    implicit none

    real(dp) :: densities(4), sigma_here
    integer :: i

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    densities = (/ 2.73e11_dp, 7.43e13_dp, 1.0e14_dp, 2.0e14_dp /)

    print '(A)', "  rho              sigma(Q=0.03, T=3e6K)"
    do i = 1, 4
        sigma_here = get_sigma_given_T(densities(i), 3.0e6_dp, 0.03_dp)
        print '(ES12.3,3X,ES16.6)', densities(i), sigma_here
    end do

end program CheckSigmaSensitivity

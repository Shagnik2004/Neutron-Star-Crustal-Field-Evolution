program CheckSigmaVsT
    use utilities
    use crust_model
    implicit none

    real(dp) :: rho_targets(5), sigma_here, T_test(4)
    integer :: i, k

    rho_targets = (/ 1.0e13_dp, 10.0_dp**12.5_dp, 1.0e12_dp, 10.0_dp**11.5_dp, 1.0e11_dp /)
    ! Representative Tb values spanning the actual decay epoch
    ! (log t ~ 2 to 6), read off from the g_surface_decay.dat run:
    T_test = (/ 3.0e8_dp, 2.0e8_dp, 8.0e7_dp, 2.0e7_dp /)

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    do k = 1, 4
        print '(A,ES10.3,A)', " --- T = ", T_test(k), " K ---"
        do i = 1, 5
            sigma_here = get_sigma_given_T(rho_targets(i), T_test(k), 0.0_dp)
            print '(ES10.3,3X,ES14.6,3X,F10.4)', rho_targets(i), sigma_here, log10(sigma_here)
        end do
        print *
    end do

end program CheckSigmaVsT

program CheckQSanity
    use utilities
    use crust_model
    implicit none

    real(dp) :: rho_test, sigma_Q0, sigma_Q01, T_test
    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    rho_test = 1.0e12_dp
    T_test = 1.0e6_dp

    sigma_Q0  = get_sigma_given_T(rho_test, T_test, 0.0_dp)
    sigma_Q01 = get_sigma_given_T(rho_test, T_test, 0.1_dp)

    print '(A,ES14.6)', " sigma (Q=0.0):  ", sigma_Q0
    print '(A,ES14.6)', " sigma (Q=0.1):  ", sigma_Q01
    print '(A,F10.4)',  " ratio Q0/Q0.1:  ", sigma_Q0/sigma_Q01

end program CheckQSanity

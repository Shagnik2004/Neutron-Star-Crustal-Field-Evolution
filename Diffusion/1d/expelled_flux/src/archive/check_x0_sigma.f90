program CheckX0Sigma
    use utilities
    use crust_model
    implicit none

    real(dp) :: x0, r0, rho0, sigma0, T_test
    real(dp), parameter :: xw = 0.01_dp

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    T_test = 3.0e6_dp   ! representative isothermal crust temp

    x0 = get_x_crust_core() + 5.0_dp*xw
    r0 = x0*crust_R_star_km
    rho0 = get_rho_at_r(r0)
    sigma0 = get_sigma_given_T(rho0, T_test, 0.03_dp)

    print '(A,F10.6)',  " x_c (current setting) = ", get_x_crust_core()
    print '(A,F10.6)',  " x0 = ", x0
    print '(A,ES14.6)', " rho at x0 = ", rho0
    print '(A,F10.4)',  " log10(rho) = ", log10(rho0)
    print '(A,ES14.6)', " sigma at x0 (Q=0.03) = ", sigma0

end program CheckX0Sigma

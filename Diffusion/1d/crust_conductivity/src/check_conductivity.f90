program CheckConductivity
    ! Reproduces Figure 2.20 (conductivity vs. density, Q=0/0.01/0.1)
    ! via the consolidated crust_model interface -- the permanent
    ! replacement for the original profile_sigma.f90 driver.
    use utilities
    use crust_model
    implicit none

    integer, parameter :: npts = 400
    real(dp) :: rholog, rho, sigma0, sigma1, sigma2
    integer :: i, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    open(newunit=unit_out, file="output/rho_sigma.dat", status="replace", action="write")
    write(unit_out, '(A)') "# log10(rho)   sigma(Q=0)   sigma(Q=0.01)   sigma(Q=0.1)"

    do i = 1, npts
        rholog = 6.0_dp + 8.0_dp*real(i-1,dp)/real(npts-1,dp)
        rho = 10.0_dp**rholog
        sigma0 = get_sigma_at_rho(rho, 0.0_dp)
        sigma1 = get_sigma_at_rho(rho, 0.01_dp)
        sigma2 = get_sigma_at_rho(rho, 0.1_dp)
        write(unit_out, '(F8.4,3X,ES16.6,3X,ES16.6,3X,ES16.6)') rholog, sigma0, sigma1, sigma2
    end do
    close(unit_out)
    print *, "Written to output/rho_sigma.dat"

end program CheckConductivity

program TestCrustModel

    use utilities
    use crust_model

    implicit none

    integer :: unit_out, i
    real(dp) :: rholog, rho, sigma0, sigma1, sigma2

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    open(newunit=unit_out, file="output/sigma_via_crust_model.dat", status="replace", action="write")
    write(unit_out, '(A)') "# log10(rho)   sigma(Q=0.0)   sigma(Q=0.01)   sigma(Q=0.1)"

    do i = 0, 82
        rholog = 6.0_dp + real(i,dp)*0.1_dp
        if (rholog > 14.12_dp) exit
        rho = 10.0_dp**rholog

        sigma0 = get_sigma_at_rho(rho, 0.0_dp)
        sigma1 = get_sigma_at_rho(rho, 0.01_dp)
        sigma2 = get_sigma_at_rho(rho, 0.1_dp)

        write(unit_out, '(F10.4,3X,ES16.6,3X,ES16.6,3X,ES16.6)') rholog, sigma0, sigma1, sigma2
    end do

    close(unit_out)
    print *, "Written to output/sigma_via_crust_model.dat"

end program TestCrustModel

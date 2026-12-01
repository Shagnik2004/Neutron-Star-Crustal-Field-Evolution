program CheckDensity2930
    use utilities
    use crust_model
    implicit none

    real(dp) :: densities(3), x_at(3)
    integer :: i

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    densities = (/ 2.8e14_dp, 2.9e14_dp, 3.0e14_dp /)

    print '(A)', "  rho_boundary       x_c         x0 (x_c+5*0.01)"
    do i = 1, 3
        x_at(i) = get_x_at_density(densities(i))
        print '(ES12.3,3X,F10.6,3X,F10.6)', densities(i), x_at(i), x_at(i)+0.05_dp
    end do

end program CheckDensity2930

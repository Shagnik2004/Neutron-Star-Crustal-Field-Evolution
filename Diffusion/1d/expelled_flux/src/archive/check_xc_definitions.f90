program CheckXCDefinitions
    use utilities
    use crust_model
    implicit none

    real(dp) :: densities(4), x_at(4)
    integer :: i

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    ! Different crust-core boundary conventions found in the literature
    densities = (/ 1.4e14_dp, 2.0e14_dp, 2.4e14_dp, 2.8e14_dp /)

    print '(A)', "  rho_boundary       x_c        crust_width  crust_thickness(km)"
    do i = 1, 4
        x_at(i) = get_x_at_density(densities(i))
        print '(ES12.3,3X,F10.6,3X,F10.6,3X,F10.4)', densities(i), x_at(i), &
              1.0_dp - x_at(i), (1.0_dp-x_at(i))*crust_R_star_km
    end do

end program CheckXCDefinitions

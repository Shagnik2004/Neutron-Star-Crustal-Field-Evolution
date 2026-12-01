program CheckPastaWidth
    use utilities
    use crust_model
    implicit none

    real(dp) :: x_pasta_lower, x_c, r_pasta_lower, r_c
    real(dp) :: pasta_width_km, pasta_width_fraction

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    ! Chamel (2008), Sec 7.2: pasta phase exists for rho >~ 1e14 g/cm^3
    x_pasta_lower = get_x_at_density(1.0e14_dp)
    x_c = get_x_crust_core()   ! our crust-core boundary, rho=1.29e14 g/cm^3

    r_pasta_lower = x_pasta_lower * crust_R_star_km
    r_c = x_c * crust_R_star_km

    pasta_width_km = r_pasta_lower - r_c
    pasta_width_fraction = x_pasta_lower - x_c

    print '(A,F10.6,A,F10.4,A)', " x at rho=1e14 (pasta onset) = ", x_pasta_lower, &
          "  (r = ", r_pasta_lower, " km)"
    print '(A,F10.6,A,F10.4,A)', " x_c (crust-core boundary, rho=1.29e14) = ", x_c, &
          "  (r = ", r_c, " km)"
    print '(A,F10.6,A,F10.4,A)', " Pasta phase width = ", pasta_width_fraction, &
          " in x  (", pasta_width_km, " km)"
    print '(A,F10.6)', " Ratio to our width 0.006: ", pasta_width_fraction/0.006_dp
    print '(A,F10.6)', " Ratio to our width 0.0025: ", pasta_width_fraction/0.0025_dp

end program CheckPastaWidth

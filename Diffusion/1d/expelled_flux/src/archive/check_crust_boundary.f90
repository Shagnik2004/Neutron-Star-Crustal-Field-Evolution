program CheckCrustBoundary
    use utilities
    use crust_model
    implicit none

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    print *
    print '(A,ES14.6,A)', " Crust-core boundary density used: ", rho_crust_core, " g/cm^3"
    print '(A,ES14.6,A)', " Crust-core boundary density used: ", rho_crust_core, " g/cm^3"
    print '(A,F10.4,A)',  " R_star = ", crust_R_star_km, " km"
    print '(A,F10.4,A)',  " r_c (crust-core boundary radius) = ", get_crust_core_radius(), " km"
    print '(A,F10.6)',    " x_c = r_c/R_star = ", get_x_crust_core()
    print '(A,F10.4,A)',  " crust thickness = ", crust_R_star_km - get_crust_core_radius(), " km"

end program CheckCrustBoundary

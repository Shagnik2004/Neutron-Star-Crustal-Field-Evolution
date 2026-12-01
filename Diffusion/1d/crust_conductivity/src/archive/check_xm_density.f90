program CheckXmDensity
    use utilities
    use crust_model
    implicit none
    real(dp) :: r_here, rho_here
    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    r_here = 0.981_dp * crust_R_star_km
    rho_here = get_rho_at_r(r_here)
    print '(A,F10.4,A)', " r at x=0.981: ", r_here, " km"
    print '(A,ES14.6,A)', " rho at x=0.981: ", rho_here, " g/cm^3"
    print '(A,F10.4)', " log10(rho): ", log10(rho_here)
end program CheckXmDensity

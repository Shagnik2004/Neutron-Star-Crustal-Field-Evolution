program CheckSurface
    use utilities
    use crust_model
    implicit none
    real(dp) :: rho_surf, sigma_surf, r_surf
    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    r_surf = crust_R_star_km
    rho_surf = get_rho_at_r(r_surf)
    print '(A,ES14.6)', " rho at x=1.0 (r=R_star): ", rho_surf
    print '(A,F10.4)',  " log10(rho): ", log10(rho_surf)
    sigma_surf = get_sigma_at_r(r_surf, 0.0_dp)
    print '(A,ES14.6)', " sigma at x=1.0: ", sigma_surf
end program CheckSurface

program CheckTimescale
    use utilities
    use crust_model
    use tov_constants, only: c_light
    use conductivity, only: pi
    implicit none
    real(dp) :: r_here, sigma_here, S_here, gwidth_x, gwidth_cm, tau_sec, tau_yr
    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    r_here = 0.981_dp * crust_R_star_km
    sigma_here = get_sigma_at_r(r_here, 0.0_dp)
    S_here = c_light**2 / (4.0_dp*pi*sigma_here*(crust_R_star_km*1.0e5_dp)**2)

    print '(A,ES14.6)', " sigma at x_m: ", sigma_here
    print '(A,ES14.6,A)', " S at x_m: ", S_here, " (1/s)"

    gwidth_x = 0.006_dp
    gwidth_cm = gwidth_x * crust_R_star_km * 1.0e5_dp
    print '(A,ES14.6,A)', " gwidth in cm: ", gwidth_cm, " cm"

    tau_sec = gwidth_x**2 / S_here
    tau_yr = tau_sec / (365.25_dp*86400.0_dp)
    print '(A,ES14.6,A)', " estimated diffusion timescale: ", tau_sec, " sec"
    print '(A,ES14.6,A)', " estimated diffusion timescale: ", tau_yr, " yr"
    print '(A,F10.4)',    " log10(tau_yr): ", log10(tau_yr)
end program CheckTimescale

program GEvolveV2

    use utilities
    use g_field_evolution

    implicit none

    integer, parameter :: n_curves = 5
    real(dp) :: rho_targets(n_curves)
    real(dp) :: xm_gauss
    integer :: icurve
    character(len=64) :: fname

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    rho_targets = (/ 1.0e13_dp, 10.0_dp**12.5_dp, 1.0e12_dp, 10.0_dp**11.5_dp, 1.0e11_dp /)

    do icurve = 1, n_curves
        xm_gauss = get_x_at_density(rho_targets(icurve))
        write(fname, '(A,I0,A)') "output/g_curve_v2_", icurve, ".dat"

        print '(A,I0,A,ES10.3,A,F10.6)', " Curve ", icurve, ": rho=", rho_targets(icurve), &
              "  ->  xm=", xm_gauss

        call evolve_g_field("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                             10.0_dp**4.5_dp, 1.4_dp, "FP_SF_B0.sparse", &
                             xm_gauss, 0.006_dp, 0.0_dp, -1.0_dp, 9.0_dp, 400, 2000, &
                             trim(fname), 1.0e-4_dp)
    end do

end program GEvolveV2

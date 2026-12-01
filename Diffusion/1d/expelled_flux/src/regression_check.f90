program RegressionCheck

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp, amplitude = 9.5_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, n_written

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitude)

    call evolve_surface_field(x, g0, N, x_s, 0.1_dp, TEMP_POSITION_DEPENDENT, &
                               -1.0_dp, 9.0_dp, n_output, &
                               log_t_out, ratio_out, n_written)

    print '(A,I0,A)', " Wrote ", n_written, " points"
    print '(A,ES14.6)', " final ratio: ", ratio_out(n_written)
    print '(A,ES14.6,A)', " Reference (from yesterday, direct driver): ", 1.782072e-2_dp, "  -- should match closely"

end program RegressionCheck

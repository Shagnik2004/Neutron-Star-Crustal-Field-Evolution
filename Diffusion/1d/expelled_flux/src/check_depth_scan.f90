program CheckDepthScan
    ! Scan x0 (anchor depth), shallower each time, to find where the
    ! diffusion arrival time at the surface falls within ~1e4-1e5 yr.
    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    integer, parameter :: n_x0 = 6
    real(dp) :: x0_values(n_x0)
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: amplitude = 9500.0_dp
    real(dp), parameter :: Q_imp = 0.1_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, ix, n_written, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    x0_values = (/ 0.94_dp, 0.96_dp, 0.98_dp, 0.99_dp, 0.995_dp, 0.999_dp /)

    do ix = 1, n_x0
        call g_profile_expelled_ch7(x, g0, N, x0_values(ix), sigma_right, amplitude)

        call evolve_surface_field(x, g0, N, x_s, Q_imp, TEMP_POSITION_DEPENDENT, &
                                   -1.0_dp, 6.0_dp, n_output, &
                                   log_t_out, ratio_out, n_written, decay_floor_in=1.0e-30_dp)

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/depth_scan_", ix, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F8.4)') "# x0=", x0_values(ix)
            write(unit_out, '(A)') "# log10(t/yr)   g_surface_RAW"
            do i = 1, n_written
                write(unit_out, '(F10.4,3X,ES16.8)') log_t_out(i), ratio_out(i)*g0(N)
            end do
            close(unit_out)
        end block

        block
            real(dp) :: peak_val
            integer :: idx_peak
            idx_peak = maxloc(ratio_out(1:n_written), dim=1)
            peak_val = ratio_out(idx_peak)*g0(N)
            print '(A,F8.4,A,F10.4,A,ES14.6)', " x0=", x0_values(ix), &
                  "  peak at log10(t)=", log_t_out(idx_peak), "  peak g_s=", peak_val
        end block
    end do

end program CheckDepthScan

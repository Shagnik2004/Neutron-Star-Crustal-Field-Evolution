program CheckAmplitudeScaling

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 300
    integer, parameter :: n_amp = 3
    real(dp) :: amplitudes(n_amp)
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: Q_imp = 0.1_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, ia, n_written, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    amplitudes = (/ 9.5_dp, 95.0_dp, 950.0_dp /)   ! baseline, x10, x100

    do ia = 1, n_amp

        call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitudes(ia))

        call evolve_surface_field(x, g0, N, x_s, Q_imp, TEMP_POSITION_DEPENDENT, &
                                   -1.0_dp, 5.0_dp, n_output, &
                                   log_t_out, ratio_out, n_written)

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/amp_scaling_", ia, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F8.2)') "# amplitude=", amplitudes(ia)
            write(unit_out, '(A)') "# log10(t/yr)   g_surface_raw   ratio"
            do i = 1, n_written
                write(unit_out, '(F10.4,3X,ES16.8,3X,ES16.8)') log_t_out(i), &
                      ratio_out(i)*(1.0_dp+amplitudes(ia)), ratio_out(i)
            end do
            close(unit_out)
        end block

        print '(A,F8.2,A,ES14.6)', " amplitude=", amplitudes(ia), &
              "  ratio at t=1e5 yr: ", ratio_out(n_written)

    end do

end program CheckAmplitudeScaling

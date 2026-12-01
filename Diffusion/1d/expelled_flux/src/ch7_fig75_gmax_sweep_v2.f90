program Ch7Fig75GmaxSweep

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    integer, parameter :: n_Q = 5
    integer, parameter :: n_gmax = 3
    real(dp) :: Q_values(n_Q), log_gmax_targets(n_gmax), amplitudes(n_gmax)
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.00517_dp/2.3548_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, iQ, ig, n_written, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    Q_values = (/ 0.0_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp /)

    log_gmax_targets = (/ 1.0_dp, 1.5_dp, 2.0_dp /)
    do ig = 1, n_gmax
        amplitudes(ig) = 10.0_dp**log_gmax_targets(ig) - 1.0_dp
    end do

    do ig = 1, n_gmax
        print '(A,F4.1)', " --- log10(g_max) = ", log_gmax_targets(ig)
        do iQ = 1, n_Q
            call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitudes(ig))

            call evolve_surface_field(x, g0, N, x_s, Q_values(iQ), TEMP_POSITION_DEPENDENT, &
                                       -1.0_dp, 9.0_dp, n_output, &
                                       log_t_out, ratio_out, n_written)

            block
                character(len=64) :: fname
                write(fname, '(A,I0,A,I0,A)') "output/fig75_gmax_v2_", ig, "_Q", iQ, ".dat"
                open(newunit=unit_out, file=trim(fname), status="replace", action="write")
                write(unit_out, '(A,F4.1,A,F4.1)') "# log10(g_max)=", log_gmax_targets(ig), "  Q=", Q_values(iQ)
                write(unit_out, '(A)') "# log10(t/yr)   ratio"
                do i = 1, n_written
                    write(unit_out, '(F10.4,3X,ES16.8)') log_t_out(i), ratio_out(i)
                end do
                close(unit_out)
            end block

            print '(A,F4.1,A,ES14.6)', "   Q=", Q_values(iQ), &
                  "  final ratio at t=1e9 yr = ", ratio_out(n_written)
        end do
    end do

end program Ch7Fig75GmaxSweep

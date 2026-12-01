program CheckGmaxRefined

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    integer, parameter :: n_case = 3
    real(dp) :: log_gmax_targets(n_case), amplitudes(n_case)
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: Q_imp = 0.1_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, ic, n_written, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    ! log10(g_max) = 1.0, 1.5, 2.0 -- g_max = 1 + amplitude
    log_gmax_targets = (/ 1.0_dp, 1.5_dp, 2.0_dp /)
    do i = 1, n_case
        amplitudes(i) = 10.0_dp**log_gmax_targets(i) - 1.0_dp
    end do

    do ic = 1, n_case
        call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitudes(ic))

        print '(A,F4.1,A,ES14.6,A,ES14.6)', " target log10(g_max)=", log_gmax_targets(ic), &
              "  amplitude=", amplitudes(ic), "  actual g_max=", g0(minloc(abs(x-x0),dim=1))

        ! Hard stop at 1e5 yr, per instruction -- not beyond.
        call evolve_surface_field(x, g0, N, x_s, Q_imp, TEMP_POSITION_DEPENDENT, &
                                   -1.0_dp, 5.0_dp, n_output, &
                                   log_t_out, ratio_out, n_written)

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/gmax_refined_", ic, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1)') "# log10(g_max)=", log_gmax_targets(ic)
            write(unit_out, '(A)') "# log10(t/yr)   ratio"
            do i = 1, n_written
                write(unit_out, '(F10.4,3X,ES16.8)') log_t_out(i), ratio_out(i)
            end do
            close(unit_out)
        end block

        ! Explicit monotonicity check -- flag any instability directly,
        ! don't just eyeball the plot for it.
        block
            integer :: j, n_bad
            n_bad = 0
            do j = 2, n_written
                if (ratio_out(j) > ratio_out(j-1) + 1.0e-10_dp) n_bad = n_bad + 1
            end do
            print '(A,I0,A,I0)', "   non-monotonic points: ", n_bad, " out of ", n_written-1
        end block

        print '(A,ES14.6)', "   final ratio at t=1e5 yr = ", ratio_out(n_written)

    end do

end program CheckGmaxRefined

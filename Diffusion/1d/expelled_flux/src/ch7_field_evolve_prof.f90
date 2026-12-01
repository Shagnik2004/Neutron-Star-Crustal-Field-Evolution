program Ch7FieldEvolveProf

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    integer, parameter :: n_Q = 5, n_prof = 4
    real(dp) :: Q_values(n_Q), x0_prof(n_prof)
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: xw_bd = 0.01_dp, w_crust = 0.006_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, iQ, ip, n_written, unit_out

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
    x0_prof  = (/ 0.92_dp, 0.94_dp, 0.96_dp, 0.98_dp /)

    do ip = 1, n_prof
        if (ip == 1) then
            print '(A,F5.2)', " profile 1: Bhattacharya-Datta expelled flux, x0 = ", x0_prof(ip)
        else
            print '(A,I0,A,F5.2)', " profile ", ip, ": crustal field, x0 = ", x0_prof(ip)
        end if

        do iQ = 1, n_Q
            if (ip == 1) then
                call g_profile_expelled_datta(x, g0, N, dx, x0_prof(ip), xw_bd, x_c)
            else
                call g_profile_crustal(x, g0, N, dx, x0_prof(ip), w_crust, x_c)
            end if

            call evolve_surface_field(x, g0, N, x_s, Q_values(iQ), TEMP_POSITION_DEPENDENT, &
                                       -1.0_dp, 9.0_dp, n_output, &
                                       log_t_out, ratio_out, n_written)

            block
                character(len=64) :: fname
                write(fname, '(A,I0,A,I0,A)') "output/prof", ip, "_Q", iQ, ".dat"
                open(newunit=unit_out, file=trim(fname), status="replace", action="write")
                write(unit_out, '(A,F5.2,A,F4.1)') "# x0=", x0_prof(ip), "  Q=", Q_values(iQ)
                write(unit_out, '(A)') "# log10(t/yr)   ratio"
                do i = 1, n_written
                    write(unit_out, '(F10.4,3X,ES16.8)') log_t_out(i), ratio_out(i)
                end do
                close(unit_out)
            end block

            print '(A,I0,A,F4.1,A,ES14.6)', "   profile ", ip, "  Q=", Q_values(iQ), &
                  "  final ratio at t=1e9 yr = ", ratio_out(n_written)
        end do
    end do

end program Ch7FieldEvolveProf

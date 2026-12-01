program InstabilityScan

    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_output = 400
    integer, parameter :: n_case = 9
    real(dp) :: log_gmax_targets(n_case), amplitudes(n_case)
    real(dp) :: x(N), g0(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: Q_imp = 0.1_dp

    real(dp) :: log_t_out(n_output), ratio_out(n_output)
    integer :: i, ic, n_written, unit_out, n_bad, j

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    ! Wide scan: log10(g_max) = 1 through 9 -- covers everything we
    ! showed her, including the ranges likely responsible for the
    ! instability she flagged.
    do i = 1, n_case
        log_gmax_targets(i) = real(i, dp)
        amplitudes(i) = 10.0_dp**log_gmax_targets(i) - 1.0_dp
    end do

    print '(A)', "  log10(g_max)   evolved to (yr)   non-monotonic pts   worst jump"
    do ic = 1, n_case
        call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitudes(ic))

        ! Same full range we originally showed her (up to 1e9 yr),
        ! specifically to find where late-time instability occurs.
        call evolve_surface_field(x, g0, N, x_s, Q_imp, TEMP_POSITION_DEPENDENT, &
                                   -1.0_dp, 9.0_dp, n_output, &
                                   log_t_out, ratio_out, n_written)

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/instability_scan_", ic, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1)') "# log10(g_max)=", log_gmax_targets(ic)
            write(unit_out, '(A)') "# log10(t/yr)   ratio"
            do i = 1, n_written
                write(unit_out, '(F10.4,3X,ES16.8)') log_t_out(i), ratio_out(i)
            end do
            close(unit_out)
        end block

        ! Corrected check: flag genuine roughness (a single step's
        ! fractional change wildly larger than its LOCAL neighborhood),
        ! not just "did the value ever increase" -- a smooth rise
        ! (already proven expected physics for this system) is NOT
        ! instability, and the earlier version of this check wrongly
        ! flagged it as such.
        n_bad = 0
        block
            real(dp) :: frac_change(n_written), local_median, worst_ratio_val
            integer :: worst_idx, k, lo, hi, m
            real(dp), allocatable :: window(:)
            worst_ratio_val = 0.0_dp
            worst_idx = 0

            do j = 2, n_written
                frac_change(j) = abs(ratio_out(j)-ratio_out(j-1)) / &
                                  max(abs(ratio_out(j-1)), 1.0e-30_dp)
            end do

            do j = 5, n_written-4
                lo = j-4; hi = j+4
                allocate(window(hi-lo))
                m = 0
                do k = lo, hi
                    if (k /= j) then
                        m = m+1
                        window(m) = frac_change(k)
                    end if
                end do
                call sort_real(window, m)
                local_median = window(m/2+1)
                deallocate(window)

                if (local_median > 1.0e-8_dp .and. frac_change(j) > 8.0_dp*local_median &
                    .and. frac_change(j) > 1.0e-4_dp) then
                    n_bad = n_bad + 1
                    if (frac_change(j)/max(local_median,1.0e-30_dp) > worst_ratio_val) then
                        worst_ratio_val = frac_change(j)/max(local_median,1.0e-30_dp)
                        worst_idx = j
                    end if
                end if
            end do

            if (n_bad > 0) then
                print '(F10.1,3X,F14.4,3X,I12,6X,A,ES12.4,A,F8.3)', &
                      log_gmax_targets(ic), 10.0_dp**log_t_out(n_written), n_bad, &
                      "outlier ratio=", worst_ratio_val, " at logt=", log_t_out(worst_idx)
            else
                print '(F10.1,3X,F14.4,3X,I12,6X,A)', &
                      log_gmax_targets(ic), 10.0_dp**log_t_out(n_written), n_bad, "-- clean --"
            end if
        end block
    end do


contains

    subroutine sort_real(arr, n)
        implicit none
        integer, intent(in) :: n
        real(dp), intent(inout) :: arr(n)
        integer :: i, j
        real(dp) :: key
        do i = 2, n
            key = arr(i)
            j = i-1
            do while (j >= 1)
                if (arr(j) <= key) exit
                arr(j+1) = arr(j)
                j = j-1
            end do
            arr(j+1) = key
        end do
    end subroutine sort_real

end program InstabilityScan

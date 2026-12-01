module log_linear_interp

    use utilities
    use binary_search
    implicit none

contains

    !--------------------------------------------------------------
    ! Performs linear interpolation in log10-log10 space:
    ! finds the bracketing interval in the ORIGINAL x array
    ! (still assumed sorted and positive), then interpolates
    ! log10(y) linearly against log10(x) within that interval.
    !--------------------------------------------------------------
    subroutine loglinear_interpolate(x, y, n, x_query, y_query)

        implicit none

        integer, intent(in)   :: n
        real(dp), intent(in)  :: x(n)
        real(dp), intent(in)  :: y(n)
        real(dp), intent(in)  :: x_query
        real(dp), intent(out) :: y_query

        integer  :: idx
        real(dp) :: logx1, logx2, logy1, logy2
        real(dp) :: log_xq, slope, log_yq

        if (x_query <= 0.0_dp) then
            print *, "ERROR: loglinear_interpolate requires x_query > 0"
            stop 1
        end if

        call find_interval(x, n, x_query, idx)

        if (x(idx) <= 0.0_dp .or. x(idx+1) <= 0.0_dp .or. &
            y(idx) <= 0.0_dp .or. y(idx+1) <= 0.0_dp) then
            print *, "ERROR: loglinear_interpolate requires strictly positive x and y"
            stop 1
        end if

        logx1 = log10(x(idx))
        logx2 = log10(x(idx+1))
        logy1 = log10(y(idx))
        logy2 = log10(y(idx+1))

        log_xq = log10(x_query)

        slope = (logy2 - logy1) / (logx2 - logx1)
        log_yq = logy1 + slope*(log_xq - logx1)

        y_query = 10.0_dp**log_yq

    end subroutine loglinear_interpolate

end module log_linear_interp
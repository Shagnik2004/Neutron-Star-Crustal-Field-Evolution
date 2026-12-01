module linear_interp

    use utilities
    use binary_search

    implicit none

contains

    !=========================================================
    ! Linear interpolation routine
    !
    ! Input:
    !   x        - x values (must be sorted)
    !   y        - corresponding y values
    !   n        - number of data points
    !   x_query  - point where interpolation is required
    !
    ! Output:
    !   y_query  - interpolated value
    !
    !=========================================================

    subroutine linear_interpolate(x, y, n, x_query, y_query)

        implicit none

        integer, intent(in) :: n

        real(dp), intent(in)  :: x(n)
        real(dp), intent(in)  :: y(n)
        real(dp), intent(in)  :: x_query

        real(dp), intent(out) :: y_query

        integer :: idx

        real(dp) :: x1
        real(dp) :: x2
        real(dp) :: y1
        real(dp) :: y2

        real(dp) :: slope

        !---------------------------------------------
        ! Find interval
        !---------------------------------------------

        call find_interval(x, n, x_query, idx)

        x1 = x(idx)
        x2 = x(idx+1)

        y1 = y(idx)
        y2 = y(idx+1)

        !---------------------------------------------
        ! Compute slope
        !---------------------------------------------

        slope = (y2-y1)/(x2-x1)

        !---------------------------------------------
        ! Linear interpolation
        !---------------------------------------------

        y_query = y1 + slope*(x_query-x1)

    end subroutine linear_interpolate

end module linear_interp


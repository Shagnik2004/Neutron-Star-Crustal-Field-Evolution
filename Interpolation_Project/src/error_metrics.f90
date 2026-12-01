module error_metrics

    use utilities
    implicit none

contains

    subroutine compute_metrics(y_computed, y_exact, n, max_err, rms_err, rel_err)

        implicit none

        integer, intent(in)   :: n
        real(dp), intent(in)  :: y_computed(n)
        real(dp), intent(in)  :: y_exact(n)
        real(dp), intent(out) :: max_err
        real(dp), intent(out) :: rms_err
        real(dp), intent(out) :: rel_err

        real(dp) :: diff(n)

        diff = abs(y_computed - y_exact)

        max_err = maxval(diff)
        rms_err = sqrt(sum(diff**2) / real(n, dp))
        rel_err = maxval(diff / max(abs(y_exact), 1.0e-14_dp))

    end subroutine compute_metrics

end module error_metrics


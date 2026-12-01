program Main

    use utilities
    use linear_interp
    use cubic_spline
    use pchip
    use log_linear_interp
    use eos_reader

    implicit none

    real(dp), allocatable :: rho(:)
    real(dp), allocatable :: P(:)
    real(dp), allocatable :: M(:)
    real(dp), allocatable :: d(:)

    integer :: n
    integer :: i

    integer, parameter :: nq = 60

    real(dp) :: rho_lo, rho_hi
    real(dp) :: rho_query, log_lo, log_hi

    real(dp) :: p_lin, p_spl, p_pch, p_log
    real(dp) :: prev_lin, prev_spl, prev_pch, prev_log

    integer :: viol_lin, viol_spl, viol_pch, viol_log

    call read_eos_table("data/eos_akmalpr.dat", rho, P, n)

    allocate(M(n))
    allocate(d(n))

    call spline_coeffs(rho, P, n, M)
    call pchip_coeffs(rho, P, n, d)

    ! Focus purely on the crust-core transition: table rows 55 -> 56
    rho_lo = rho(55)
    rho_hi = rho(56)

    print *
    print '(A,ES14.6,A,ES14.6)', " Scanning transition region: rho = ", rho_lo, "  to  ", rho_hi
    print '(A,ES14.6,A,ES14.6)', "   table P at these knots: ", P(55), "  to  ", P(56)
    print *
    print *, "-----------------------------------------------------------------------------------------------"
    print *, "     rho              Linear           Spline           PCHIP          Log-linear"
    print *, "-----------------------------------------------------------------------------------------------"

    viol_lin = 0
    viol_spl = 0
    viol_pch = 0
    viol_log = 0

    prev_lin = -1.0_dp
    prev_spl = -1.0_dp
    prev_pch = -1.0_dp
    prev_log = -1.0_dp

    log_lo = log10(rho_lo)
    log_hi = log10(rho_hi)

    do i = 1, nq

        rho_query = 10.0_dp**( log_lo + (log_hi-log_lo)*real(i-1,dp)/real(nq-1,dp) )

        call linear_interpolate(rho, P, n, rho_query, p_lin)
        call spline_eval(rho, P, M, n, rho_query, p_spl)
        call pchip_eval(rho, P, d, n, rho_query, p_pch)
        call loglinear_interpolate(rho, P, n, rho_query, p_log)

        print '(ES14.6,3X,ES14.6,3X,ES14.6,3X,ES14.6,3X,ES14.6)', &
              rho_query, p_lin, p_spl, p_pch, p_log

        if (i > 1) then
            if (p_lin < prev_lin) viol_lin = viol_lin + 1
            if (p_spl < prev_spl) viol_spl = viol_spl + 1
            if (p_pch < prev_pch) viol_pch = viol_pch + 1
            if (p_log < prev_log) viol_log = viol_log + 1
        end if

        prev_lin = p_lin
        prev_spl = p_spl
        prev_pch = p_pch
        prev_log = p_log

    end do

    print *
    print *, "-----------------------------------------------------------------------------------------------"
    print *, " Physical check: P must never decrease as rho increases (dP/drho >= 0)"
    print *, "-----------------------------------------------------------------------------------------------"
    print '(A,I3)', " Linear     violations: ", viol_lin
    print '(A,I3)', " Spline     violations: ", viol_spl
    print '(A,I3)', " PCHIP      violations: ", viol_pch
    print '(A,I3)', " Log-linear violations: ", viol_log

    print *
    print *, "Test completed successfully."
    print *

    deallocate(rho, P, M, d)

end program Main
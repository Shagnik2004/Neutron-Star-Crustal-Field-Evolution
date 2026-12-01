program TestSigma

    use utilities
    use conductivity

    implicit none

    real(dp) :: rholog, sigma
    real(dp), parameter :: T8_placeholder = 1.0_dp   ! PLACEHOLDER -- real T(rho) not wired in yet
    integer :: i
    integer, parameter :: npts = 20

    print *
    print *, "SANITY CHECK ONLY -- using a fixed placeholder T8, NOT the real"
    print *, "T(rho) profile from eq 2.11-2.12. This just confirms sigma_ns"
    print *, "runs correctly and varies smoothly; it is NOT yet Figure 2.20."
    print *
    print *, "  log10(rho)        sigma (Q=0.0)      sigma (Q=0.01)     sigma (Q=0.1)"
    print *, "-----------------------------------------------------------------------"

    do i = 1, npts
        rholog = 6.0_dp + (14.3_dp-6.0_dp)*real(i-1,dp)/real(npts-1,dp)

        block
            real(dp) :: s0, s1, s2
            call sigma_ns(rholog, T8_placeholder, 0.0_dp,  s0)
            call sigma_ns(rholog, T8_placeholder, 0.01_dp, s1)
            call sigma_ns(rholog, T8_placeholder, 0.1_dp,  s2)
            print '(F10.3,3X,ES16.6,3X,ES16.6,3X,ES16.6)', rholog, s0, s1, s2
        end block
    end do

    print *

end program TestSigma

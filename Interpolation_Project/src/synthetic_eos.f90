module synthetic_eos

    use utilities
    implicit none

    real(dp), parameter :: rho1   = 1.0e5_dp   ! end of crust powerlaw
    real(dp), parameter :: rho2   = 1.0e6_dp   ! end of plateau
    real(dp), parameter :: gamma1 = 4.0_dp/3.0_dp
    real(dp), parameter :: gamma2 = 2.0_dp
    real(dp), parameter :: K1     = 1.0_dp

contains

    !--------------------------------------------------------------
    ! Piecewise "toy" EOS: crust powerlaw -> flat plateau (phase
    ! transition) -> stiffer core powerlaw. Continuous by
    ! construction (K2 is derived, not independently chosen).
    !--------------------------------------------------------------
    pure function eos_exact(rho) result(p)

        implicit none

        real(dp), intent(in) :: rho
        real(dp) :: p
        real(dp) :: p_plateau
        real(dp) :: K2

        p_plateau = K1 * rho1**gamma1
        K2 = p_plateau / rho2**gamma2

        if (rho <= rho1) then
            p = K1 * rho**gamma1
        else if (rho <= rho2) then
            p = p_plateau
        else
            p = K2 * rho**gamma2
        end if

    end function eos_exact

end module synthetic_eos
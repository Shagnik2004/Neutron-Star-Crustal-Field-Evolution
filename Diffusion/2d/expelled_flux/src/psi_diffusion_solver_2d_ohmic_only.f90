module psi_diffusion_solver_2d
    ! Genuine 2D (r,theta) axisymmetric Ohmic diffusion solver for the
    ! Stokes stream function psi(r,theta,t), where psi = g(r,t)*sin^2(theta).
    !
    ! Equation solved:
    !   dpsi/dt = S(x) * [ d2psi/dx2 + (1/x^2)*(d2psi/dtheta2 - cot(theta)*dpsi/dtheta) ]
    !
    ! Discretization: theta-weighted ADI (generalized Peaceman-Rachford).
    ! theta_adi=0.5 recovers standard symmetric ADI. theta_adi slightly
    ! above 0.5 biases each half-step's OWN direction toward more implicit
    ! treatment -- the same damping idea as the 1D solver's theta=0.55 fix.
    ! Plain ADI (theta_adi=0.5) was found to develop an exponentially
    ! growing instability once the adaptive timestep grew large enough
    ! (confirmed directly: max|psi| stable for 240 steps, then grows
    ! ~20-40 orders of magnitude per 20 steps until overflow -- the
    ! signature of an unstable mode with amplification factor > 1,
    ! analogous to CN's non-L-stability in 1D, arising here from the
    ! ADI splitting itself).
    !
    ! Boundary conditions: same as before -- psi=0 at inner x boundary,
    ! Robin/vacuum-matching at outer x boundary, psi=0 at both poles.
    use utilities
    use tridiagonal_solver
    implicit none
contains

    subroutine adi_step_2d(psi, x, theta, Nx, Ntheta, dx, dtheta, x_s, S, dt, theta_adi_in)
        implicit none
        integer, intent(in)     :: Nx, Ntheta
        real(dp), intent(inout) :: psi(Nx, Ntheta)
        real(dp), intent(in)    :: x(Nx), theta(Ntheta), dx, dtheta, x_s, dt
        real(dp), intent(in)    :: S(Nx)
        real(dp), intent(in), optional :: theta_adi_in

        real(dp) :: psi_half(Nx, Ntheta)
        real(dp) :: a(Nx), b(Nx), c(Nx), d(Nx), sol(Nx)
        real(dp) :: at(Ntheta), bt(Ntheta), ct(Ntheta), dt_rhs(Ntheta), solt(Ntheta)
        real(dp) :: rx, rtheta, cot_j, theta_adi, anti_adi
        integer :: i, j

        theta_adi = 0.5_dp
        if (present(theta_adi_in)) theta_adi = theta_adi_in
        anti_adi = 1.0_dp - theta_adi

        do j = 2, Ntheta-1
            cot_j = cos(theta(j)) / sin(theta(j))

            a(1) = 0.0_dp; b(1) = 1.0_dp; c(1) = 0.0_dp; d(1) = 0.0_dp

            do i = 2, Nx-1
                rx = theta_adi * dt*S(i) / (dx*dx)
                a(i) = -rx
                b(i) = 1.0_dp + 2.0_dp*rx
                c(i) = -rx

                rtheta = anti_adi * dt*S(i) / (x(i)**2 * dtheta**2)
                d(i) = psi(i,j) &
                     + rtheta*( (psi(i,j+1) - 2.0_dp*psi(i,j) + psi(i,j-1)) &
                                - cot_j*dtheta*(psi(i,j+1)-psi(i,j-1))/2.0_dp )
            end do

            rx = theta_adi * dt*S(Nx) / (dx*dx)
            a(Nx) = -2.0_dp*rx
            b(Nx) = 1.0_dp + 2.0_dp*rx*(1.0_dp + dx/x_s)
            c(Nx) = 0.0_dp
            rtheta = anti_adi * dt*S(Nx) / (x_s**2 * dtheta**2)
            d(Nx) = psi(Nx,j) &
                  + rtheta*( (psi(Nx,j+1) - 2.0_dp*psi(Nx,j) + psi(Nx,j-1)) &
                             - cot_j*dtheta*(psi(Nx,j+1)-psi(Nx,j-1))/2.0_dp )

            call thomas_solve(a, b, c, d, sol, Nx)
            psi_half(:,j) = sol
        end do
        psi_half(:,1) = 0.0_dp
        psi_half(:,Ntheta) = 0.0_dp

        do i = 2, Nx-1
            at(1) = 0.0_dp; bt(1) = 1.0_dp; ct(1) = 0.0_dp; dt_rhs(1) = 0.0_dp

            do j = 2, Ntheta-1
                cot_j = cos(theta(j)) / sin(theta(j))
                rtheta = theta_adi * dt*S(i) / (x(i)**2 * dtheta**2)

                at(j) = -rtheta * (1.0_dp + cot_j*dtheta/2.0_dp)
                bt(j) = 1.0_dp + 2.0_dp*rtheta
                ct(j) = -rtheta * (1.0_dp - cot_j*dtheta/2.0_dp)

                rx = anti_adi * dt*S(i) / (dx*dx)
                dt_rhs(j) = rx*(psi_half(i-1,j) - 2.0_dp*psi_half(i,j) + psi_half(i+1,j)) &
                          + psi_half(i,j)
            end do

            at(Ntheta) = 0.0_dp; bt(Ntheta) = 1.0_dp; ct(Ntheta) = 0.0_dp; dt_rhs(Ntheta) = 0.0_dp

            call thomas_solve(at, bt, ct, dt_rhs, solt, Ntheta)
            psi(i,:) = solt
        end do
        psi(1,:) = psi_half(1,:)
        psi(Nx,:) = psi_half(Nx,:)
        psi(:,1) = 0.0_dp
        psi(:,Ntheta) = 0.0_dp

    end subroutine adi_step_2d

end module psi_diffusion_solver_2d

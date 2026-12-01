program DiagnoseSigma

    use utilities
    use conductivity

    implicit none

    real(dp) :: rholog, T8, Z, A, Ilow, Ihigh, u, gamma0, sigma
    real(dp), parameter :: T8_test = 1.83e-4_dp   ! matches our current T(rho=1e6) value
    integer :: i

    call init_conductivity()

    print *
    print *, "Diagnostics at T8 = 1.83e-4 (our current computed T at log(rho)=6)"
    print *, "-------------------------------------------------------------------------"
    print *, "  logrho    Z        A       Gamma0       phase      sigma"
    print *, "-------------------------------------------------------------------------"

    do i = 0, 8
        rholog = 6.0_dp + real(i,dp)*0.5_dp

        u = uc*(rholog - 3.0_dp)
        call spline_eval(u0, at_no,    y2Z,     n_tab, u, Z)
        call spline_eval(u0, at_wt,    y2A,     n_tab, u, A)

        gamma0 = 0.2275_dp*Z*Z*(((10.0_dp**(rholog-6.0_dp))/A)**third)/T8_test

        call sigma_ns(rholog, T8_test, 0.0_dp, sigma)

        if (gamma0 < 171.0_dp) then
            print '(F8.2,3X,F6.2,3X,F7.2,3X,ES12.4,A,ES14.6)', &
                  rholog, Z, A, gamma0, "   LIQUID  ", sigma
        else
            print '(F8.2,3X,F6.2,3X,F7.2,3X,ES12.4,A,ES14.6)', &
                  rholog, Z, A, gamma0, "   SOLID   ", sigma
        end if
    end do

    print *
    print *, "For comparison -- what T8 WOULD be needed for Gamma0=171 (liquid/solid boundary)"
    print *, "at each of these densities, holding Z,A fixed at their computed values:"
    print *, "-------------------------------------------------------------------------"

    do i = 0, 8
        rholog = 6.0_dp + real(i,dp)*0.5_dp
        u = uc*(rholog - 3.0_dp)
        call spline_eval(u0, at_no, y2Z, n_tab, u, Z)
        call spline_eval(u0, at_wt, y2A, n_tab, u, A)

        block
            real(dp) :: T8_needed
            T8_needed = 0.2275_dp*Z*Z*(((10.0_dp**(rholog-6.0_dp))/A)**third)/171.0_dp
            print '(F8.2,A,ES12.4,A,ES12.4,A)', rholog, "   T8_needed=", T8_needed, &
                  "  (T=", T8_needed*1.0e8_dp, " K)"
        end block
    end do

    print *
    print *, "sigma_pure vs sigma_imp at each density (T8=1.83e-4, solid phase):"
    print *, "If sigma_imp >> sigma_pure, impurities don't limit conduction --"
    print *, "curves would overlap even though we ARE in the solid phase."
    print *, "-------------------------------------------------------------------------"

    do i = 0, 8
        rholog = 6.0_dp + real(i,dp)*0.5_dp
        block
            real(dp) :: x_YU, rho6, rho6_by_A, sigma_imp_001, sigma_imp_01, sigma_pure_val
            real(dp) :: v, Isig, Aprime, gamma, G0, Fsig
            rho6 = 10.0_dp**(rholog-6.0_dp)
            u = uc*(rholog - 3.0_dp)
            call spline_eval(u0, at_no, y2Z, n_tab, u, Z)
            call spline_eval(u0, at_wt, y2A, n_tab, u, A)
            rho6_by_A = rho6/A
            x_YU = (Z*rho6_by_A)**third

            call get_v(gamma0, v)
            call spline_eval(u0, I171_tab, y2I171, n_tab, u, Ilow)
            call spline_eval(u0, I5000_tab, y2I5000, n_tab, u, Ihigh)
            gamma0 = 0.2275_dp*Z*Z*(rho6_by_A**third)/T8_test
            call get_v(gamma0, v)
            Isig = (1.0_dp-v)*Ilow + v*Ihigh
            if (rholog <= log10(4.3e11_dp)) then
                Aprime = A
            else
                Aprime = 4.0_dp*Z
            end if
            gamma = 0.3443_dp*(rho6_by_A**sixth)*gamma0/(Z*sqrt(Aprime))
            G0 = 13.0_dp/sqrt(1.0_dp+0.0174_dp*gamma*gamma)
            Fsig = Isig*G0
            sigma_pure_val = 1.0_dp+1.018_dp*x_YU*x_YU
            sigma_pure_val = 1.61049e21_dp*(x_YU**4.0_dp)/sigma_pure_val
            sigma_pure_val = sigma_pure_val/(Fsig*T8_test)

            sigma_imp_001 = 8.53e21_dp*x_YU**3*Z/(coulog_imp*0.01_dp*(1.0_dp+x_YU*x_YU))
            sigma_imp_01  = 8.53e21_dp*x_YU**3*Z/(coulog_imp*0.1_dp*(1.0_dp+x_YU*x_YU))

            print '(F8.2,3X,A,ES12.4,3X,A,ES12.4,3X,A,ES12.4)', rholog, &
                  "sigma_pure=", sigma_pure_val, "sigma_imp(Q=.01)=", sigma_imp_001, &
                  "sigma_imp(Q=.1)=", sigma_imp_01
        end block
    end do

    print *

end program DiagnoseSigma

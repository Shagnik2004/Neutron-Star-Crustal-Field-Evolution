module potekhin_conductivity
    ! Wraps Potekhin's CONDEGIN (condegin19.f) as an alternative to the
    ! existing sigma_ns (conductivity.f90). Reuses the SAME Z(rho),
    ! A(rho) composition splines sigma_ns already relies on (via the
    ! new get_Z_A_at_rholog accessor), so both models see identical
    ! composition input -- differences in output reflect differences
    ! in the transport-coefficient physics itself, not a composition
    ! mismatch.
    !
    ! CMI1 (total baryons per Wigner-Seitz cell, including free drip
    ! neutrons) has no model anywhere in this codebase. We use
    ! CMI1=CMI everywhere, i.e. neglect the free neutron sea's
    ! contribution above neutron drip. An earlier attempt reused
    ! sigma_ns's unrelated "Aprime=4*Zion" phonon-coupling coefficient
    ! for this, which is WRONG -- that quantity models something else
    ! entirely, and using it here violates CONDEGIN's CMI1>=CMI
    ! requirement for the very neutron-rich nuclei deep in the inner
    ! crust. CMI1=CMI is a known, explicit simplification, not a
    ! validated physical model of the free neutron sea.
    !
    ! B (magnetic field, Gauss) is a direct argument -- this module is
    ! agnostic to field geometry. The caller decides how B(r) is
    ! computed (dipole falloff, uniform, etc.).
    !
    ! CONDEGIN hard-stops (via Fortran STOP) on several out-of-range
    ! inputs. Those bounds are checked here BEFORE calling it, and
    ! sigma_ns_potekhin returns ok=.false. instead of crashing --
    ! important for a long-running simulation where one bad grid
    ! point should not take down the whole run.

    use utilities   ! for dp
    use conductivity, only: get_Z_A_at_rholog

    implicit none
    private
    public :: sigma_ns_potekhin

    real(dp), parameter :: AUM      = 1822.9_dp     ! atomic mass unit / electron mass
    real(dp), parameter :: AUD      = 15819.4_dp    ! relativistic unit of density, g/cm^3
    real(dp), parameter :: DRIP_RHO = 4.3e11_dp     ! neutron drip density, g/cm^3
    real(dp), parameter :: UNISIG   = 7.763e20_dp   ! rel. -> CGS conductivity unit, s^-1

    interface
        subroutine CONDEGIN(TEMR,DENRI,B,Zion,CMI,CMI1,Zimp, &
                             RSIGMA,RTSIGMA,RHSIGMA,RKAPPA,RTKAPPA,RHKAPPA)
            double precision, intent(in)  :: TEMR,DENRI,B,Zion,CMI,CMI1,Zimp
            double precision, intent(out) :: RSIGMA,RTSIGMA,RHSIGMA
            double precision, intent(out) :: RKAPPA,RTKAPPA,RHKAPPA
        end subroutine CONDEGIN
    end interface

contains

    !--------------------------------------------------------------
    ! rholog : log10(density, g/cm^3)  -- same convention as sigma_ns
    ! T8     : temperature in units of 10^8 K -- same convention as sigma_ns
    ! Q      : impurity strength parameter, Q = Zimp^2 (same meaning
    !          as sigma_ns's Q -- CONDEGIN's own convention, per its
    !          header comment, is identical: Zimp^2 = <n_j(Z-Z_j)^2>/n)
    ! B_gauss: local magnetic field strength, Gauss
    ! sigma  : longitudinal electrical conductivity, s^-1 (CGS)
    ! ok     : .false. if CONDEGIN's input bounds were violated --
    !          sigma is undefined (set to 0) in that case, caller
    !          should fall back to sigma_ns or otherwise handle it
    !--------------------------------------------------------------
    subroutine sigma_ns_potekhin(rholog, T8, Q, B_gauss, sigma, ok)
        implicit none
        real(dp), intent(in)  :: rholog, T8, Q, B_gauss
        real(dp), intent(out) :: sigma
        logical,  intent(out) :: ok

        real(dp) :: rho, T_K, Zion, CMI, CMI1, Zimp
        real(dp) :: TEMR, DENRI, Brel, B12
        real(dp) :: RSIGMA, RTSIGMA, RHSIGMA, RKAPPA, RTKAPPA, RHKAPPA

        ok = .true.
        sigma = 0.0_dp

        rho = 10.0_dp**rholog
        T_K = T8 * 1.0e8_dp

        call get_Z_A_at_rholog(rholog, Zion, CMI)

        ! CMI1 (total baryons per WS cell, incl. free drip neutrons) has
        ! no model in this codebase. Using CMI1=CMI everywhere (i.e.
        ! neglecting the free neutron sea's contribution above drip) is
        ! a known simplification -- it at least trivially satisfies
        ! CONDEGIN's CMI1>=CMI requirement, unlike the earlier 4*Zion
        ! guess, which broke down for the very neutron-rich nuclei deep
        ! in the inner crust (where CMI, i.e. the bound A, exceeds 4*Z).
        CMI1 = CMI

        Zimp = sqrt(max(Q, 0.0_dp))

        ! ---- unit conversion to CONDEGIN's relativistic units, per
        ! its own reference MAIN block (condegin19.f) ----
        TEMR  = (T_K/1.0e6_dp) / 5930.0_dp    ! T6/5930
        DENRI = rho / (AUD*AUM*CMI1)          ! ion number density, rel. units
        B12   = B_gauss / 1.0e12_dp
        Brel  = B12 / 44.14_dp

        ! ---- guard CONDEGIN's hard-stop bounds ----
        if (TEMR <= 0.0_dp .or. DENRI <= 0.0_dp .or. Brel < 0.0_dp .or. &
            Zion <= 0.0_dp .or. CMI <= 0.0_dp .or. CMI1 < CMI .or. &
            Zion < 0.5_dp .or. CMI < 1.0_dp .or. DENRI > 1.0e6_dp) then
            ok = .false.
            return
        end if

        call CONDEGIN(TEMR, DENRI, Brel, Zion, CMI, CMI1, Zimp, &
                      RSIGMA, RTSIGMA, RHSIGMA, RKAPPA, RTKAPPA, RHKAPPA)

        sigma = RSIGMA * UNISIG

    end subroutine sigma_ns_potekhin

end module potekhin_conductivity

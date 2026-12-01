module t_of_rho

    use utilities
    implicit none

contains

    !--------------------------------------------------------------
    ! Surface gravity, GR-corrected (Gudmundsson et al. convention).
    ! M, R in cgs (g, cm).
    !--------------------------------------------------------------
    function surface_gravity(M, R, G_grav, c_light) result(gs)
        implicit none
        real(dp), intent(in) :: M, R, G_grav, c_light
        real(dp) :: gs
        gs = G_grav*M / (R*R*sqrt(1.0_dp - 2.0_dp*G_grav*M/(R*c_light**2)))
    end function surface_gravity


    !--------------------------------------------------------------
    ! Isothermal interior temperature from surface temperature and
    ! surface gravity (eq. 2.11, Gudmundsson, Pethick & Epstein 1983).
    ! Ts in K, gs in cm/s^2. Returns Tb in K.
    !--------------------------------------------------------------
    function T_interior(Ts, gs) result(Tb)
        implicit none
        real(dp), intent(in) :: Ts, gs
        real(dp) :: Tb
        Tb = 1.288e8_dp * ( ((Ts/1.0e6_dp)**4) / (gs/1.0e14_dp) )**0.455_dp
    end function T_interior


    !--------------------------------------------------------------
    ! T(rho) profile -- matches temp_isol.f's temp_intr subroutine
    ! exactly (NOT the fixed rho_boundary=1e10 originally assumed
    ! from the thesis text alone). The transition density below
    ! which T falls off is computed dynamically:
    !
    !   rho_boundary6 = 0.7 * (Ts/1e6)^3.28 / (gs/1e14)^1.152
    !
    ! (in units of 1e6 g/cm^3). For rho below this, T follows the
    ! (rho/rho_boundary)^0.25 falloff; above it, T = Tb (flat).
    ! Confirmed by running temp_isol.f directly: for Ts=10^4.5 K,
    ! gs~1e14-7e14, this boundary sits well below 1 g/cm^3 -- i.e.
    ! T=Tb (no suppression) across the entire crust density range
    ! used in Figure 2.20 ([1e6,1e14] g/cm^3).
    !--------------------------------------------------------------
    function temperature_of_rho(rho, Tb, Ts, gs) result(T)
        implicit none
        real(dp), intent(in) :: rho, Tb, Ts, gs
        real(dp) :: T
        real(dp) :: T6, rho6, rho_boundary6, T8, T8_in

        T6   = Ts/1.0e6_dp
        rho6 = rho/1.0e6_dp

        rho_boundary6 = 0.7_dp*(T6**3.28_dp) / ((gs/1.0e14_dp)**1.152_dp)

        T8_in = Tb/1.0e8_dp

        if (rho6 < rho_boundary6) then
            T8 = T8_in*((rho6/rho_boundary6)**0.25_dp)
        else
            T8 = T8_in
        end if

        T = T8*1.0e8_dp

    end function temperature_of_rho

end module t_of_rho

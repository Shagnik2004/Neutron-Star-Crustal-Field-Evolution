program ExpelledGProfileSnapshots

    use utilities
    use crust_model
    use g_profile_expelled
    use g_diffusion_solver_be
    use g_field_isothermal
    use t_of_rho, only: T_interior
    use cooling_curve

    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_snap = 9
    real(dp), parameter :: Q_imp = 0.0_dp

    real(dp) :: x(N), g(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: xw = 0.01_dp
    real(dp), parameter :: k_offset = 2.0_dp
    real(dp) :: x0

    real(dp) :: R_star_cm, g_surface_0
    real(dp) :: t_yr, Ts_now, Ti_now
    real(dp) :: rho_at_x0, crust_thickness_km
    real(dp) :: snap_times(n_snap)
    integer :: i, isnap, unit_out, unit_meta

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    x_c = get_x_crust_core()
    x_s = 1.0_dp
    x0  = x_c + k_offset*xw
    dx  = (x_s - x_c) / real(N-1, dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    R_star_cm = crust_R_star_km * 1.0e5_dp
    crust_thickness_km = crust_R_star_km - get_crust_core_radius()

    print '(A,ES14.6,A)', " Crust-core boundary density used: ", rho_crust_core, " g/cm^3"
    print '(A,F10.6,A,F10.6)', " x_c = ", x_c, "   x0 = ", x0
    print '(A,F10.4,A)', " crust thickness = ", crust_thickness_km, " km"
    print '(A,F6.4)', " Q = ", Q_imp

    rho_at_x0 = get_rho_at_r(x0*crust_R_star_km)

    open(newunit=unit_meta, file="output/expelled_meta_gsnap_Q0.dat", status="replace", action="write")
    write(unit_meta, '(ES16.8)') rho_at_x0
    write(unit_meta, '(F12.6)') crust_thickness_km
    close(unit_meta)

    call g_profile_datta(x, g, N, dx, x0, xw, x_c)
    g_surface_0 = g(N)

    snap_times = (/ 10.0_dp, 1.0e2_dp, 1.0e3_dp, 1.0e4_dp, 1.0e5_dp, &
                    1.0e6_dp, 1.0e7_dp, 1.0e8_dp, 1.0e9_dp /)

    t_yr = 0.0_dp

    do isnap = 1, n_snap

        do while (t_yr < snap_times(isnap))
            block
                real(dp) :: t_sub_start, t_sub_end, dt_sub_yr, dt_sec, t_mid
                real(dp), parameter :: max_frac_step = 0.02_dp
                real(dp) :: S_local(N), g_trial(N)

                t_sub_start = t_yr
                t_sub_end = min(snap_times(isnap), max(t_sub_start*(1.0_dp+max_frac_step), t_sub_start+1.0e-6_dp))
                dt_sub_yr = t_sub_end - t_sub_start
                if (dt_sub_yr <= 0.0_dp) exit
                dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp

                t_mid = sqrt(max(t_sub_start,1.0e-3_dp) * t_sub_end)
                Ts_now = Ts_at_age(t_mid)
                Ti_now = T_interior(Ts_now, crust_gs)
                call compute_S_isothermal(x, N, R_star_cm, Ti_now, Q_imp, S_local)

                g_trial = g
                call be_step(g_trial, x, N, dx, x_s, S_local, dt_sec)
                g = g_trial
                t_yr = t_sub_end
            end block
        end do

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/expelled_gsnap_Q0_", isnap, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,ES14.6)') "# x   g(x)   log10(g(x)/g0)   t_yr=", t_yr
            block
                integer :: j
                do j = 1, N
                    write(unit_out, '(F12.8,3X,ES16.8,3X,F14.8)') x(j), g(j), &
                          merge(log10(g(j)/g_surface_0), -99.0_dp, g(j) > 1.0e-30_dp)
                end do
            end block
            close(unit_out)
        end block

        print '(A,I0,A,ES12.4,A,ES14.6)', " Snapshot ", isnap, ": t=", t_yr, " yr, g(surface)=", g(N)

    end do

end program ExpelledGProfileSnapshots

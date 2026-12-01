program CheckSpatialConvergence

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_profile_library
    use g_diffusion_solver
    use t_of_rho, only: temperature_of_rho, T_interior

    implicit none

    integer, parameter :: n_res = 4
    integer :: N_values(n_res)
    real(dp), parameter :: x0 = 0.925_dp, sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: amplitude = 9.5e8_dp   ! log10(g_max) = 9, the extreme case
    real(dp), parameter :: Q_imp = 0.1_dp
    real(dp), parameter :: max_frac_step = 0.002_dp   ! fixed, fine, from the converged temporal test

    real(dp) :: R_star_cm, t_yr, Ts_now, Tb_now, g_surface_0
    integer :: ir, N, i, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")
    R_star_cm = crust_R_star_km * 1.0e5_dp

    N_values = (/ 2000, 4000, 8000, 16000 /)

    do ir = 1, n_res
        N = N_values(ir)
        block
            real(dp), allocatable :: x(:), g0(:), g(:)
            real(dp) :: x_c, x_s, dx
            allocate(x(N), g0(N), g(N))

            x_c = 0.90_dp
            x_s = 1.0_dp
            dx = (x_s - x_c) / real(N-1, dp)
            do i = 1, N
                x(i) = x_c + real(i-1,dp)*dx
            end do

            call g_profile_expelled_ch7(x, g0, N, x0, sigma_right, amplitude)
            g = g0
            g_surface_0 = g0(N)
            t_yr = 10.0_dp**(-1.0_dp)

            block
                integer :: n_out
                real(dp) :: log_t_min, log_t_max
                log_t_min = -1.0_dp
                log_t_max = 9.0_dp
                do n_out = 1, 400
                    block
                        real(dp) :: t_target, t_sub_start, t_sub_end, dt_sub_yr, dt_sec, t_mid
                        real(dp), allocatable :: S_local(:), g_trial(:)
                        real(dp) :: rho_here, T_here, sigma_here, r_here
                        integer :: j
                        allocate(S_local(N), g_trial(N))
                        t_target = 10.0_dp**(log_t_min + (log_t_max-log_t_min)*real(n_out,dp)/400.0_dp)
                        if (t_target <= t_yr) then
                            deallocate(S_local, g_trial)
                            cycle
                        end if

                        do while (t_yr < t_target)
                            t_sub_start = t_yr
                            t_sub_end = min(t_target, t_sub_start*(1.0_dp+max_frac_step))
                            dt_sub_yr = t_sub_end - t_sub_start
                            if (dt_sub_yr <= 0.0_dp) exit
                            dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp

                            t_mid = sqrt(max(t_sub_start,1.0e-3_dp) * t_sub_end)
                            Ts_now = Ts_at_age(t_mid)
                            Tb_now = T_interior(Ts_now, crust_gs)

                            do j = 1, N
                                r_here = x(j)*crust_R_star_km
                                rho_here = get_rho_at_r(r_here)
                                T_here = temperature_of_rho(rho_here, Tb_now, Ts_now, crust_gs)
                                sigma_here = get_sigma_given_T(rho_here, T_here, Q_imp)
                                S_local(j) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                            end do

                            g_trial = g
                            call gcn_step(g_trial, x, N, dx, x_s, S_local, dt_sec)
                            g = g_trial
                            t_yr = t_sub_end
                        end do
                        deallocate(S_local, g_trial)
                    end block
                end do
            end block

            print '(A,I0,A,ES14.6)', " N=", N, "  final ratio at t=1e9 yr = ", g(N)/g_surface_0
            deallocate(x, g0, g)
        end block
    end do

end program CheckSpatialConvergence

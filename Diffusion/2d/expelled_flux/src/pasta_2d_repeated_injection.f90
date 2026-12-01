program Pasta2DRepeatedInjection
    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use cooling_curve
    use g_profile_library
    use psi_diffusion_solver_2d
    use t_of_rho, only: temperature_of_rho, T_interior

    implicit none

    integer, parameter :: Nx = 300
    integer, parameter :: Ntheta = 40
    integer, parameter :: n_Q = 5
    real(dp) :: Q_values(n_Q)
    real(dp), parameter :: x0 = 0.926484_dp
    real(dp), parameter :: sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: amplitude = 9.0_dp
    real(dp), parameter :: theta_adi_val = 0.55_dp
    real(dp), parameter :: pasta_x_lo = 0.923897_dp, pasta_x_hi = 0.929071_dp
    real(dp), parameter :: reduction_factor = 1000.0_dp

    real(dp) :: x(Nx), theta(Ntheta), g0(Nx), bump(Nx)
    real(dp) :: psi_2d(Nx, Ntheta)
    real(dp) :: x_c, x_s, dx, dtheta, R_star_cm, sigma_left, gx
    real(dp) :: t_yr, g_surface_0, next_injection_time
    integer :: i, j, iQ, unit_out, n_injections, step_count

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../../1d/crust_conductivity/FP_SF_B0.sparse")

    x_c = 0.90_dp
    x_s = 1.0_dp
    dx = (x_s - x_c) / real(Nx-1, dp)
    do i = 1, Nx
        x(i) = x_c + real(i-1,dp)*dx
    end do
    dtheta = pi / real(Ntheta-1, dp)
    do j = 1, Ntheta
        theta(j) = real(j-1,dp)*dtheta
    end do
    R_star_cm = crust_R_star_km * 1.0e5_dp

    sigma_left = sigma_right * sqrt((1.0_dp+amplitude)/amplitude)
    do i = 1, Nx
        gx = x(i)-x0
        if (x(i) >= x0) then
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_right*sigma_right))
        else
            bump(i) = amplitude*exp(-gx*gx/(2.0_dp*sigma_left*sigma_left))
        end if
    end do

    Q_values = (/ 0.0_dp, 0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp /)

    do iQ = 1, n_Q
        do i = 1, Nx
            g0(i) = 1.0_dp + bump(i)
        end do
        g_surface_0 = g0(Nx)

        do i = 1, Nx
            do j = 1, Ntheta
                psi_2d(i,j) = g0(i) * sin(theta(j))**2
            end do
        end do

        n_injections = 1
        step_count = 0
        t_yr = 0.0_dp
        next_injection_time = 1.0_dp

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/pasta_2d_1yr_Q", iQ, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1)') "# Q=", Q_values(iQ)
            write(unit_out, '(A)') "# log10(t/yr)   g_surface_2D/g0"
        end block

        block
            integer :: n_out
            real(dp) :: log_t_min, log_t_max, t_target
            log_t_min = -1.0_dp
            log_t_max = 9.0_dp
            do n_out = 1, 300
                t_target = 10.0_dp**(log_t_min + (log_t_max-log_t_min)*real(n_out,dp)/300.0_dp)
                if (t_target <= t_yr) cycle

                do while (t_yr < t_target)
                    block
                        real(dp) :: t_sub_start, t_sub_end, dt_sub_yr, dt_sec, t_mid
                        real(dp) :: max_frac_step, frac
                        real(dp) :: S_local(Nx), rho_here, T_here, sigma_here, r_here
                        real(dp) :: Ts_now, Tb_now
                        integer :: k

                        t_sub_start = t_yr
                        step_count = step_count + 1
                        if (mod(step_count, 50) == 0) then
                            print '(A,F4.1,A,I0,A,ES14.6,A,I0)', "  Q=", Q_values(iQ), &
                                  "  step=", step_count, "  t_yr=", t_sub_start, &
                                  "  injections=", n_injections
                        end if
                        frac = psi_2d(Nx,Ntheta/2+1)/g_surface_0
                        if (frac > 1.0e-3_dp) then
                            max_frac_step = 0.02_dp
                        else
                            max_frac_step = 0.002_dp
                        end if

                        t_sub_end = min(t_target, next_injection_time, &
                                         t_sub_start*(1.0_dp+max_frac_step))
                        if (t_sub_end <= t_sub_start) t_sub_end = t_sub_start + 1.0e-6_dp

                        block
                            real(dp) :: Ts_step_start, Ts_step_end
                            integer :: shrink_iter
                            Ts_step_start = Ts_at_age(max(t_sub_start,1.0e-3_dp))
                            do shrink_iter = 1, 40
                                Ts_step_end = Ts_at_age(t_sub_end)
                                if (abs(Ts_step_end-Ts_step_start) <= 0.05_dp*Ts_step_start) exit
                                t_sub_end = t_sub_start + 0.5_dp*(t_sub_end-t_sub_start)
                            end do
                        end block

                        dt_sub_yr = t_sub_end - t_sub_start
                        dt_sec = dt_sub_yr * 365.25_dp * 86400.0_dp

                        t_mid = sqrt(max(t_sub_start,1.0e-3_dp) * t_sub_end)
                        Ts_now = Ts_at_age(t_mid)
                        Tb_now = T_interior(Ts_now, crust_gs)

                        do k = 1, Nx
                            r_here = x(k)*crust_R_star_km
                            rho_here = get_rho_at_r(r_here)
                            T_here = temperature_of_rho(rho_here, Tb_now, Ts_now, crust_gs)
                            sigma_here = get_sigma_given_T(rho_here, T_here, Q_values(iQ))
                            if (x(k) >= pasta_x_lo .and. x(k) <= pasta_x_hi) then
                                sigma_here = sigma_here / reduction_factor
                            end if
                            S_local(k) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
                        end do

                        call adi_step_2d(psi_2d, x, theta, Nx, Ntheta, dx, dtheta, x_s, &
                                          S_local, dt_sec, theta_adi_in=theta_adi_val)
                        t_yr = t_sub_end
                        if (t_yr >= 1.0e5_dp - 1.0e-6_dp .and. next_injection_time < 1.0e10_dp) then
                            next_injection_time = huge(1.0_dp)
                        end if

                        if (abs(t_yr - next_injection_time) < 1.0e-6_dp*next_injection_time &
                            .and. t_yr < 1.0e5_dp - 1.0e-6_dp) then
                            do i = 1, Nx
                                do j = 1, Ntheta
                                    psi_2d(i,j) = psi_2d(i,j) + bump(i)*sin(theta(j))**2
                                end do
                            end do
                            n_injections = n_injections + 1
                            next_injection_time = next_injection_time + 1.0_dp
                        end if
                    end block
                end do

                write(unit_out, '(F10.4,3X,ES16.8)') log10(t_yr), psi_2d(Nx,Ntheta/2+1)/g_surface_0
            end do
            end block

        close(unit_out)
        print '(A,F4.1,A,I0,A,ES14.6)', " Q=", Q_values(iQ), "  injections=", n_injections, &
              "  final ratio = ", psi_2d(Nx,Ntheta/2+1)/g_surface_0

    end do

end program Pasta2DRepeatedInjection

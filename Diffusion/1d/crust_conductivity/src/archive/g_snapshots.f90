program GSnapshots

    use utilities
    use tov_constants, only: c_light, pi
    use crust_model
    use g_profile_module
    use g_diffusion_solver

    implicit none

    integer, parameter :: N = 500
    real(dp) :: x(N), g(N), S(N)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: xm_gauss = 0.981_dp
    real(dp), parameter :: gwidth   = 0.006_dp

    real(dp) :: R_star_cm, sigma_here, r_here
    real(dp) :: t_yr, dt_sec
    integer :: i, snap, unit_out
    character(len=64) :: fname

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    x_c = get_x_crust_core()
    x_s = 1.0_dp
    dx = (x_s-x_c)/real(N-1,dp)
    do i = 1, N
        x(i) = x_c + real(i-1,dp)*dx
    end do

    call g_profile(x, g, N, dx, xm_gauss, gwidth, 0.0_dp)

    R_star_cm = crust_R_star_km * 1.0e5_dp
    do i = 1, N
        r_here = x(i)*crust_R_star_km
        sigma_here = get_sigma_at_r(r_here, 0.0_dp)
        S(i) = c_light**2 / (4.0_dp*pi*sigma_here*R_star_cm**2)
    end do

    ! Snapshot at t=0
    open(newunit=unit_out, file="output/gsnap_0.dat", status="replace", action="write")
    write(unit_out,'(A)') "# x g"
    do i = 1, N
        write(unit_out,'(F12.8,3X,ES16.8)') x(i), g(i)
    end do
    close(unit_out)

    t_yr = 0.0_dp
    ! Take one BIG step straight to t=1e4 yr, see what actually moved
    dt_sec = 1.0e4_dp * 365.25_dp*86400.0_dp
    call gcn_step(g, x, N, dx, x_s, S, dt_sec)

    write(fname,'(A)') "output/gsnap_1e4yr.dat"
    open(newunit=unit_out, file=trim(fname), status="replace", action="write")
    write(unit_out,'(A)') "# x g"
    do i = 1, N
        write(unit_out,'(F12.8,3X,ES16.8)') x(i), g(i)
    end do
    close(unit_out)

    block
        integer :: idx_m, k
        real(dp) :: best_dist, this_dist
        best_dist = 1.0e30_dp
        idx_m = 1
        do k = 1, N
            this_dist = abs(x(k) - xm_gauss)
            if (this_dist < best_dist) then
                best_dist = this_dist
                idx_m = k
            end if
        end do
        print '(A,I0,A,F10.6)', " Nearest grid index to x_m: idx=", idx_m, "  x=", x(idx_m)
        print '(A,ES14.6)', " g(surface) at t=1e4 yr: ", g(N)
        print '(A,ES14.6)', " g(near x_m) at t=1e4 yr: ", g(idx_m)
    end block

end program GSnapshots

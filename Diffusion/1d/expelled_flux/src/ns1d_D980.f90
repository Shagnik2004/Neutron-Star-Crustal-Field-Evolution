program NS1DD980
    ! 1D driver, 5 nested do-while loops, strict filenames (no Hall in 1D).
    ! Loop order: Q > injection yes/no > flux period > flux amplitude > initial field
    ! Usage: ./ns1d_nested [Q|all] [sigma 0|1] [list]
    !   sigma=1: pasta sigma reduced 1000x (default); sigma=0: not reduced
    ! A and B are log10(g_max): bump amplitude = 10**logg - 1 (logg=0 -> no bump)
    ! Name: ns1d_S<sigma>_N<N>_Q<Q>_I<inj>_P<period yr>_A<logg inj>_B<logg init>
    use utilities
    use crust_model
    use cooling_curve
    use g_profile_library
    use field_evolution
    implicit none

    ! ---- loop value lists: edit these (and the n_* counts) to expand a loop ----
    integer, parameter :: n_Q = 1, n_inj = 1, n_freq = 3, n_amp = 1, n_init = 1
    real(dp), parameter :: Q_list(n_Q) = (/ 0.0_dp /)
    integer, parameter :: inj_list(n_inj) = (/ 1 /)
    real(dp), parameter :: period_list(n_freq) = (/ 1.0_dp, 10.0_dp, 100.0_dp /)
    real(dp), parameter :: logg_inj_list(n_amp) = (/ 1.0_dp /)
    real(dp), parameter :: logg_init_list(n_init) = (/ 0.0_dp /)

    ! ---- fixed physics / numerics ----
    integer, parameter :: N = 2000
    real(dp), parameter :: x_c = 0.90_dp, x_s = 1.0_dp
    real(dp), parameter :: x_pre = 0.980_dp          ! pre-existing field anchor
    real(dp), parameter :: x_inj = 0.926484_dp      ! injection anchor (pasta midpoint)
    real(dp), parameter :: sigma_right = 0.006_dp/2.3548_dp
    real(dp), parameter :: gw1 = 0.006_dp, gw2 = 0.0025_dp, x_exp = 0.926484_dp
    real(dp), parameter :: taper_width = 1.67e-3_dp
    real(dp), parameter :: theta_diff = 0.55_dp
    real(dp), parameter :: pasta_x_lo = 0.923897_dp, pasta_x_hi = 0.929071_dp
    real(dp), parameter :: reduction_factor = 1000.0_dp
    real(dp), parameter :: injection_cutoff = 1.0e4_dp
    real(dp), parameter :: t_start = 1.0e-3_dp
    real(dp), parameter :: log_t_min = -1.0_dp
    real(dp), parameter :: log_t_max = 7.0_dp
    integer, parameter :: n_out_pts = 300
    real(dp), parameter :: step_cap = 0.02_dp         ! dt <= 2% of t while ratio > 1e-3
    real(dp), parameter :: step_cap_low = 0.002_dp    ! dt <= 0.2% of t once ratio <= 1e-3
    integer, parameter :: n_snap = 5
    real(dp), parameter :: snap_log(n_snap) = (/ 1.0_dp, 3.0_dp, 5.0_dp, 7.0_dp, 9.0_dp /)

    integer :: sigma_flag, nargs
    real(dp) :: q_pin_val
    logical :: q_pin, list_only
    character(len=64) :: arg_str
    character(len=96) :: base
    character(len=5) :: sA, sB
    integer :: iQ, iI, iF, iA, iB, n_Q_eff, n_f, n_a, n_runs
    real(dp) :: Q_now, period_now, logg_inj_now, logg_init_now
    integer :: inj_flag
    real(dp) :: dx, R_star_cm
    real(dp) :: x(N), g(N), bump_pre(N), bump_inj(N), rho_grid(N), S_local(N), crust_bd(N)

    nargs = command_argument_count()
    q_pin = .false.
    q_pin_val = 0.0_dp
    sigma_flag = 1
    list_only = .false.
    if (nargs >= 1) then
        call get_command_argument(1, arg_str)
        if (trim(arg_str) /= 'all') then
            read(arg_str, *) q_pin_val
            q_pin = .true.
        end if
    end if
    if (nargs >= 2) then
        call get_command_argument(2, arg_str)
        read(arg_str, *) sigma_flag
    end if
    if (nargs >= 3) then
        call get_command_argument(3, arg_str)
        list_only = (trim(arg_str) == 'list')
    end if

    if (.not. list_only) call setup_grid()

    n_Q_eff = n_Q
    if (q_pin) n_Q_eff = 1
    n_runs = 0

    iQ = 1
    do while (iQ <= n_Q_eff)
        Q_now = Q_list(iQ)
        if (q_pin) Q_now = q_pin_val
        iI = 1
        do while (iI <= n_inj)
            inj_flag = inj_list(iI)
            n_f = n_freq
            n_a = n_amp
            if (inj_flag == 0) then
                n_f = 1
                n_a = 1
            end if
            iF = 1
            do while (iF <= n_f)
                period_now = 0.0_dp
                if (inj_flag == 1) period_now = period_list(iF)
                iA = 1
                do while (iA <= n_a)
                    logg_inj_now = 0.0_dp
                    if (inj_flag == 1) logg_inj_now = logg_inj_list(iA)
                    iB = 1
                    do while (iB <= n_init)
                        logg_init_now = logg_init_list(iB)
                        call fmt5(logg_inj_now, sA)
                        call fmt5(logg_init_now, sB)
                        call make_name(base)
                        n_runs = n_runs + 1
                        if (list_only) then
                            print '(A)', trim(base)
                        else
                            call run_one()
                        end if
                        iB = iB + 1
                    end do
                    iA = iA + 1
                end do
                iF = iF + 1
            end do
            iI = iI + 1
        end do
        iQ = iQ + 1
    end do
    print '(A,I0)', ' runs in this nest: ', n_runs

contains

    subroutine fmt5(v, s)
        real(dp), intent(in) :: v
        character(len=5), intent(out) :: s
        write(s, '(F5.2)') v
        if (s(1:1) == ' ') s(1:1) = '0'
    end subroutine fmt5

    subroutine make_name(name)
        character(len=*), intent(out) :: name
        write(name, '(A,I1,A,I0.4,A,F4.2,A,I1,A,ES7.1,A,A,A,A,A,F5.3)') &
            'ns1d_S', sigma_flag, '_N', N, '_Q', Q_now, '_I', inj_flag, &
            '_P', period_now, '_A', sA, '_B', sB, '_Kc', x_pre
    end subroutine make_name

    subroutine setup_grid()
        integer :: i
        call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                               10.0_dp**4.5_dp, 1.4_dp)
        call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")
        dx = (x_s - x_c)/real(N-1, dp)
        do i = 1, N
            x(i) = x_c + real(i-1, dp)*dx
        end do
        R_star_cm = crust_R_star_km*1.0e5_dp
        do i = 1, N
            rho_grid(i) = get_rho_at_r(x(i)*crust_R_star_km)
        end do
    end subroutine setup_grid

    subroutine bd_crust(crust)
        real(dp), intent(out) :: crust(:)
        real(dp) :: run
        integer :: i
        run = 0.0_dp
        do i = 1, size(crust)
            if (x(i) > x_c) then
                run = run + dx*exp(-(x_pre - x(i))**2/(2.0_dp*gw1**2))
                crust(i) = run
            else
                crust(i) = 0.0_dp
            end if
        end do
        crust = crust/maxval(crust)
    end subroutine bd_crust

    subroutine bd_expelled(gpk, bump)
        real(dp), intent(in) :: gpk
        real(dp), intent(out) :: bump(:)
        integer :: i
        do i = 1, size(bump)
            if (x(i) > x_c .and. x(i) < 0.94_dp) then
                bump(i) = gpk*exp(-(x_exp - x(i))**2/(2.0_dp*gw2**2))
            else
                bump(i) = 0.0_dp
            end if
        end do
    end subroutine bd_expelled

    subroutine build_bump(x0, logg, bump)
        real(dp), intent(in) :: x0, logg
        real(dp), intent(out) :: bump(:)
        real(dp) :: amp, sig_l, gx
        integer :: i
        amp = 10.0_dp**logg - 1.0_dp
        if (amp <= 1.0e-12_dp) then
            bump = 0.0_dp
            return
        end if
        sig_l = sigma_right*sqrt((1.0_dp+amp)/amp)
        do i = 1, size(bump)
            gx = x(i) - x0
            if (x(i) >= x0) then
                bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_right**2))
            else
                bump(i) = amp*exp(-gx*gx/(2.0_dp*sig_l**2))
            end if
        end do
    end subroutine build_bump

    subroutine compute_S(t_mid)
        use tov_constants, only: c_light, pi
        use t_of_rho, only: temperature_of_rho, T_interior
        real(dp), intent(in) :: t_mid
        real(dp) :: Ts_now, Tb_now, T_here, sigma_here
        integer :: k
        Ts_now = Ts_at_age(max(t_mid, 1.0e-3_dp))
        Tb_now = T_interior(Ts_now, crust_gs)
        do k = 1, N
            T_here = temperature_of_rho(rho_grid(k), Tb_now, Ts_now, crust_gs)
            sigma_here = get_sigma_given_T(rho_grid(k), T_here, Q_now)
            if (x(k) >= pasta_x_lo .and. x(k) <= pasta_x_hi .and. sigma_flag == 1) then
                sigma_here = sigma_here/reduction_factor
            end if
            S_local(k) = c_light**2/(4.0_dp*pi*sigma_here*R_star_cm**2)
        end do
    end subroutine compute_S

    subroutine run_one()
        integer :: i, k, n_out, step_count, n_injections, i_snap, unit_out, nb
        integer(8) :: clock_now, clock_last, clock_rate
        real(dp) :: t_yr, t_target, t_sub_end, dt_yr, dt_sec, next_inj, g_surface_0
        real(dp) :: Ts0, Ts1, pct, f_cap
        character(len=128) :: fname, sname
        character(len=20) :: bar

        call bd_crust(crust_bd)
        call bd_expelled(10.0_dp**logg_inj_now, bump_inj)
        do i = 1, N
            g(i) = min(1.0_dp, (x(i)-x_c)/taper_width)*(crust_bd(i) + bump_inj(i))
        end do
        g_surface_0 = g(N)
        block
            integer :: ui, ii
            open(newunit=ui, file='output/'//trim(base)//'_init.dat', status='replace', action='write')
            do ii = 1, N
                write(ui, '(F12.8,2X,ES20.12E3)') x(ii), g(ii)
            end do
            close(ui)
        end block
        t_yr = t_start
        step_count = 0
        n_injections = 0
        i_snap = 1
        next_inj = huge(1.0_dp)
        if (inj_flag == 1) next_inj = period_now

        fname = 'output/'//trim(base)//'.dat'
        open(newunit=unit_out, file=trim(fname), status='replace', action='write')
        write(unit_out, '(A,I1,A,I0)') '# model=1D sigma_pasta_reduced=', sigma_flag, ' N=', N
        write(unit_out, '(A,F5.2,A,I1,A,ES8.1,A,F5.2,A,F5.2)') '# Q=', Q_now, ' inj=', &
            inj_flag, ' period_yr=', period_now, ' logg_inj=', logg_inj_now, &
            ' logg_init=', logg_init_now
        write(unit_out, '(A,F8.5,A,F8.5,A,ES12.5,A,ES12.5)') '# x_init=', x_pre, ' x_inj=', &
            x_inj, ' g_surface_0=', g_surface_0, ' g_max_init=', maxval(g)
        write(unit_out, '(A,ES9.2,A,ES9.2)') '# step_cap_frac=', step_cap, &
            ' step_cap_frac_lowfield=', step_cap_low
        write(unit_out, '(A)') '# profile: BD form without root 2; crustal step centre = Kc (sigma 0.006), expelled Gaussian at 0.926484 (sigma 0.0025), peak = 10**A'
        write(unit_out, '(A)') '# columns: log10(t/yr)  Bs/B0'

        call system_clock(clock_now, clock_rate)
        clock_last = clock_now

        n_out = 1
        do while (n_out <= n_out_pts)
            t_target = 10.0_dp**(log_t_min + (log_t_max-log_t_min)*real(n_out, dp) &
                       /real(n_out_pts, dp))
            do while (t_yr < t_target)
                step_count = step_count + 1
                if (inj_flag == 1 .and. t_yr >= injection_cutoff - 1.0e-6_dp) then
                    next_inj = huge(1.0_dp)
                end if
                if (g(N)/g_surface_0 > 1.0e-3_dp) then
                    f_cap = step_cap
                else
                    f_cap = step_cap_low
                end if
                t_sub_end = min(t_target, next_inj, t_yr*(1.0_dp + f_cap))
                if (t_sub_end <= t_yr) t_sub_end = t_yr + 1.0e-6_dp
                Ts0 = Ts_at_age(max(t_yr, 1.0e-3_dp))
                do k = 1, 40
                    Ts1 = Ts_at_age(t_sub_end)
                    if (abs(Ts1-Ts0) <= 0.05_dp*Ts0) exit
                    t_sub_end = t_yr + 0.5_dp*(t_sub_end - t_yr)
                end do
                dt_yr = t_sub_end - t_yr
                dt_sec = dt_yr*365.25_dp*86400.0_dp

                call compute_S(sqrt(max(t_yr, 1.0e-3_dp)*t_sub_end))
                call gcn_step(g, x, N, dx, x_s, S_local, dt_sec, theta_in=theta_diff)
                t_yr = t_sub_end

                if (inj_flag == 1 .and. t_yr < injection_cutoff - 1.0e-6_dp .and. &
                    abs(t_yr - next_inj) < 1.0e-6_dp*next_inj) then
                    g = g + bump_inj
                    n_injections = n_injections + 1
                    next_inj = next_inj + period_now
                end if

                if (i_snap <= n_snap) then
                    if (log10(t_yr) >= snap_log(i_snap)) then
                        block
                            integer :: su, si
                            write(sname, '(A,A,I1,A)') 'output/'//trim(base), '_snap', i_snap, '.dat'
                            open(newunit=su, file=trim(sname), status='replace', action='write')
                            write(su, '(A,F7.3)') '# log10(t/yr)=', log10(t_yr)
                            write(su, '(A)') '# x   g'
                            do si = 1, N
                                write(su, '(F10.6,2X,ES17.8E3)') x(si), g(si)
                            end do
                            close(su)
                        end block
                        i_snap = i_snap + 1
                    end if
                end if

                if (mod(step_count, 100) == 0) then
                    if (any(g /= g)) then
                        write(unit_out, '(A,ES12.4)') '# DIVERGED at t_yr=', t_yr
                        close(unit_out)
                        print '(A,A,ES12.4)', trim(base), ' DIVERGED t_yr=', t_yr
                        return
                    end if
                end if

                if (mod(step_count, 200) == 0) then
                    call system_clock(clock_now)
                    if (real(clock_now-clock_last, dp)/real(clock_rate, dp) >= 2.0_dp) then
                        pct = min(100.0_dp, max(0.0_dp, (log10(t_yr)-log_t_min) &
                              /(log_t_max-log_t_min)*100.0_dp))
                        nb = int(pct/5.0_dp)
                        bar = repeat('#', nb)//repeat(' ', 20-nb)
                        print '(A,1X,A,A,A,F5.1,A,ES11.3,A,I0)', trim(base), '[', bar, &
                              '] ', pct, '% t=', t_yr, ' step=', step_count
                        flush(6)
                        clock_last = clock_now
                    end if
                end if
            end do
            write(unit_out, '(F10.4,2X,ES17.8E3)') log10(t_yr), g(N)/g_surface_0
            flush(unit_out)
            n_out = n_out + 1
        end do
        close(unit_out)
        print '(A,A,I0,A,ES12.4)', trim(base), ' done injections=', n_injections, &
              ' final Bs/B0=', g(N)/g_surface_0
    end subroutine run_one

end program NS1DD980

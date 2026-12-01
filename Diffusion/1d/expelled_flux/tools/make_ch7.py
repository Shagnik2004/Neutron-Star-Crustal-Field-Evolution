import re
s = open("src/crust_normal_inject.f90").read()
s = s.replace("program NormalInject", "program Ch7Inject")
s = re.sub(r"    ! Normal g profile:.*?\n    ! usage:[^\n]*\n",
 "    ! xm1 = 0: ORIGINAL Konar Ch.7 profile (core side decays to 0). xm1 > 0: stokes_bd = crustal step at xm1 + Gaussian bump.\n"
 "    ! usage: ./crust_ch7_inject period pasta_div log_gmax_inj xm1 log_gmax_pre   (10 1000 2 0 0)\n", s, flags=re.S)
s = s.replace("g_crust(N), g_bump(N)", "g_crust(N), g_bump(N), g_init(N)")
s = s.replace("sigma_left, x0\n", "sigma_left, x0, xm1, log_pre, gamp_pre, tsum, gmax1, gmax2, norm\n", 1)
s = s.replace("    if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) log_inj; end if\n",
 "    if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) log_inj; end if\n"
 "    xm1 = 0.0_dp; log_pre = 0.0_dp\n"
 "    if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) xm1; end if\n"
 "    if (nargs >= 5) then; call get_command_argument(5, arg); read(arg, *) log_pre; end if\n", 1)
new_profile = """    amp = 10.0_dp**log_inj - 1.0_dp
    gamp_pre = 10.0_dp**log_pre
    if (xm1 < 0.5_dp) then
        ! original Konar Ch.7 profile (g_profile_expelled_ch7); injected pulse = asymmetric Gaussian, amplitude amp
        x0 = 0.925_dp
        sigma_right = 0.006_dp/2.3548_dp
        sigma_left = sigma_right*sqrt((1.0_dp+amp)/amp)
        do i = 1, N
            gx = x(i) - x0
            if (gx >= 0.0_dp) then
                g_init(i) = 1.0_dp + amp*exp(-gx*gx/(2.0_dp*sigma_right**2))
                g_bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_right**2))
            else
                g_init(i) = (1.0_dp+amp)*exp(-gx*gx/(2.0_dp*sigma_left**2))
                g_bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_left**2))
            end if
        end do
    else
        ! Konar stokes_bd: crustal step (plateau 10**log_pre) centred at xm1 + pure Gaussian bump (peak 10**log_inj)
        norm = gw1*sqrt(pi_c); tsum = 0.0_dp
        do i = 1, N
            gx = abs(xm1 - x(i))
            tsum = tsum + dx*exp(-gx*gx/(gw1*gw1))/norm
            g_crust(i) = tsum
        end do
        gmax1 = maxval(g_crust); g_crust = gamp_pre*g_crust/gmax1
        g_bump = 0.0_dp
        norm = gw2*sqrt(pi_c)
        do i = 1, N
            if (x(i) > 0.90_dp .and. x(i) < 0.94_dp) then
                gx = abs(xm2 - x(i))
                g_bump(i) = exp(-gx*gx/(gw2*gw2))/norm
            end if
        end do
        gmax2 = maxval(g_bump); g_bump = 10.0_dp**log_inj*g_bump/gmax2
        g_init = g_crust + g_bump
    end if
"""
s = re.sub(r"    ! normal profile:.*?(?=\n    Q_values)", lambda m: new_profile, s, flags=re.S)
s = s.replace("g = g_crust + g_bump\n", "g = g_init\n", 1)
s = re.sub(r"write\(fname,.*?\"\.dat\"\n",
 "write(fname, '(A,F4.2,A,I0,A,I0,A,F3.1,A,F3.1,A,F4.2,A)') \"output/ch7_X\", xm1, &\n"
 "              \"_P\", nint(period), \"_S\", nint(pasta_div), &\n"
 "              \"_A\", log_inj, \"_B\", log_pre, \"_Q\", Q_values(iQ), \".dat\"\n", s, flags=re.S)
open("src/crust_ch7_inject.f90", "w").write(s)
print("lines", s.count("\n"), "g_init", s.count("g_init"), "ch7_X", s.count("ch7_X"), "old normal_P", s.count("normal_P"))

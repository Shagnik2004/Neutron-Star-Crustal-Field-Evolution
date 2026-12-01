import re
s = open("src/crust_bd_inject.f90").read()
s = s.replace("program CrustBDInject", "program NormalInject")
s = re.sub(r"    ! Konar.*?usage: [^\n]*\n", "    ! Normal g profile: g = 1 + Gaussian bump in the pasta phase, no crustal step.\n    ! usage: ./crust_normal_inject period pasta_div log_gmax   (defaults 10 1000 2)\n", s, flags=re.S)
s = s.replace("dx, xm1, period", "dx, period")
s = re.sub(r"integer, parameter :: N = \d+", "integer, parameter :: N = 2000", s)
s = re.sub(r"log_t_end = [\d.]+_dp", "log_t_end = 10.0_dp", s)
s = re.sub(r"real\(dp\) :: gx, tsum.*", "real(dp) :: gx, log_inj, pasta_div, amp, sigma_right, sigma_left, x0", s)
s = re.sub(r"    xm1 = 0\.96_dp; period = 10\.0_dp.*?gamp_pre = 10\.0_dp\*\*log_pre\n",
 "    period = 10.0_dp; pasta_div = 1000.0_dp; log_inj = 2.0_dp\n"
 "    nargs = command_argument_count()\n"
 "    if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) period; end if\n"
 "    if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) pasta_div; end if\n"
 "    if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) log_inj; end if\n", s, flags=re.S)
s = re.sub(r"    ! ---- stokes_bd: Urpin.*?g_bump = gamp_inj\*g_bump/gmax2\n",
 "    ! normal profile: g = 1 + asymmetric Gaussian (pasta-phase bump), no crustal step\n"
 "    amp = 10.0_dp**log_inj - 1.0_dp; x0 = 0.926484_dp\n"
 "    sigma_right = 0.006_dp/2.3548_dp\n"
 "    sigma_left = sigma_right*sqrt((1.0_dp+amp)/amp)\n"
 "    g_crust = 1.0_dp\n"
 "    do i = 1, N\n"
 "        gx = x(i) - x0\n"
 "        if (gx >= 0.0_dp) then\n"
 "            g_bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_right**2))\n"
 "        else\n"
 "            g_bump(i) = amp*exp(-gx*gx/(2.0_dp*sigma_left**2))\n"
 "        end if\n"
 "    end do\n", s, flags=re.S)
s = re.sub(r"write\(fname,.*?\"\.dat\"\n",
 "write(fname, '(A,I0,A,I0,A,F3.1,A,F4.2,A)') \"output/normal_P\", nint(period), \"_S\", nint(pasta_div), &\n"
 "              \"_A\", log_inj, \"_Q\", Q_values(iQ), \".dat\"\n", s, flags=re.S)
s = re.sub(r"write\(unit_out, '\(A,F5\.2,A,ES9\.2,A,F5\.3\)'\).*\n",
 "write(unit_out, '(A,F5.2,A,ES9.2,A,ES9.2)') \"# Q=\", Q_values(iQ), \"  period_yr=\", period, \"  pasta_div=\", pasta_div\n", s)
s = re.sub(r"        print '\(A,F5\.3.*?g\(N\)/g_surface_0\n",
 "        print '(A,I0,A,I0,A,F5.2,A,I0,A,ES14.6)', \" P=\", nint(period), \" S=\", nint(pasta_div), \"  Q=\", Q_values(iQ), &\n"
 "              \"  injections=\", n_inj, \"  final ratio at 1e10 yr = \", g(N)/g_surface_0\n", s, flags=re.S)
s = s.replace("sigma_here = sigma_here / 1000.0_dp", "sigma_here = sigma_here / pasta_div")
open("src/crust_normal_inject.f90", "w").write(s)
print("lines", s.count("\n"), "pasta_div uses", s.count("pasta_div"), "xm1 left", s.count("xm1"), "gamp left", s.count("gamp"))

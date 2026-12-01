p = "src/crust_bd_inject.f90"
s = open(p).read()
if "gamp_inj" not in s:
    s = s.replace("real(dp) :: gx, tsum, gmax1, gmax2, norm",
                  "real(dp) :: gx, tsum, gmax1, gmax2, norm, log_inj, log_pre, gamp_inj, gamp_pre")
    s = s.replace("    nargs = command_argument_count()\n",
                  "    log_inj = 1.0_dp; log_pre = 0.0_dp\n    nargs = command_argument_count()\n", 1)
    s = s.replace("call get_command_argument(2, arg); read(arg, *) period; end if\n",
                  "call get_command_argument(2, arg); read(arg, *) period; end if\n"
                  "    if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) log_inj; end if\n"
                  "    if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) log_pre; end if\n"
                  "    gamp_inj = 10.0_dp**log_inj; gamp_pre = 10.0_dp**log_pre\n", 1)
    s = s.replace("g_crust = g_crust/gmax1", "g_crust = gamp_pre*g_crust/gmax1")
    s = s.replace("g_bump = 10.0_dp*g_bump/gmax2", "g_bump = gamp_inj*g_bump/gmax2")
    s = s.replace("""write(fname, '(A,F4.2,A,I0,A,F4.2,A)') "output/crustbd_X", xm1, "_P", nint(period), "_Q", Q_values(iQ), ".dat\"""",
                  """write(fname, '(A,F4.2,A,I0,A,F3.1,A,F3.1,A,F4.2,A)') "output/crustbd_X", xm1, "_P", nint(period), &
              "_A", log_inj, "_B", log_pre, "_Q", Q_values(iQ), ".dat\"""")
    open(p, "w").write(s)
print("patched:", "gamp_inj" in s, s.count("gamp_pre"), "_A" in s)

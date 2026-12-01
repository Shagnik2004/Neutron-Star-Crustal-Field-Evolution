s = open("crust_bd_inject_v2.f90").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a
    s = s.replace(a, b)
rep("integer, parameter :: N = 2000", "integer, parameter :: N = 2500")
rep("real(dp), parameter :: sig_step = 0.006_dp, x_inj = 0.926484_dp, sig_bump = 0.0025_dp",
    "real(dp), parameter :: sig_step = 0.006_dp/1.41421356237309505_dp, x_inj = 0.925_dp, &\n                           sig_bump = 0.0025_dp/1.41421356237309505_dp")
rep("g_bump(i) = (10.0_dp**logg_inj)*exp(-gx*gx/(2.0_dp*sig_bump*sig_bump))\n    end do",
    "g_bump(i) = exp(-gx*gx/(2.0_dp*sig_bump*sig_bump))\n    end do\n    g_bump = (10.0_dp**logg_inj)*g_bump/maxval(g_bump)")
rep('"output/chap5_S"', '"output_old/chap5_S"')
open("crust_bd_inject_v3.f90", "w").write(s)
print("ok")

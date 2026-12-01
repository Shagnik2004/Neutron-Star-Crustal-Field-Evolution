program PlotGProfile

    use utilities
    use crust_model
    use g_profile_library

    implicit none

    integer, parameter :: npts = 1000

    real(dp) :: x(npts), g(npts)
    real(dp) :: x_c, x_s, dx
    real(dp), parameter :: xm_gauss = 0.981_dp
    real(dp), parameter :: gwidth   = 0.006_dp
    real(dp), parameter :: xl_cut   = 0.0_dp   ! no lower cutoff needed; domain itself starts at x_c

    integer :: i, unit_out

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    x_c = get_x_crust_core()
    x_s = 1.0_dp

    print '(A,F10.5,A,F10.5)', " Domain: x_c = ", x_c, "   x_s = ", x_s

    dx = (x_s - x_c) / real(npts-1, dp)
    do i = 1, npts
        x(i) = x_c + real(i-1,dp)*dx
    end do

    call g_profile_crustal(x, g, npts, dx, xm_gauss, gwidth, xl_cut)

    print '(A,F12.8)', " g at surface (x=1) = ", g(npts)
    print '(A,F12.8)', " g at inner boundary (x=x_c) = ", g(1)

    open(newunit=unit_out, file="output/gprofile.dat", status="replace", action="write")
    write(unit_out, '(A)') "# x   g(x)   log10(g(x))"
    do i = 1, npts
        write(unit_out, '(F12.8,3X,ES16.8,3X,F14.8)') x(i), g(i), &
              merge(log10(g(i)), -99.0_dp, g(i) > 1.0e-30_dp)
    end do
    close(unit_out)

    print *, "Written to output/gprofile.dat"

end program PlotGProfile

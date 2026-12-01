program Ch7GProfileV2
    ! Ver2: width = 0.025 (instead of 0.006), for log10(g_max)=1,1.5,2
    use utilities
    use g_profile_library
    implicit none

    integer, parameter :: npts = 2000
    integer, parameter :: n_case = 3
    real(dp) :: log_gmax_targets(n_case), amplitudes(n_case)
    real(dp) :: x(npts), g(npts), Jphi(npts)
    real(dp), parameter :: x0 = 0.925_dp
    real(dp), parameter :: sigma_right = 0.00517_dp/2.3548_dp
    real(dp) :: dx
    integer :: i, ic, unit_out

    log_gmax_targets = (/ 1.0_dp, 1.5_dp, 2.0_dp /)
    do i = 1, n_case
        amplitudes(i) = 10.0_dp**log_gmax_targets(i) - 1.0_dp
    end do

    dx = (1.0_dp - 0.90_dp)/real(npts-1,dp)
    do i = 1, npts
        x(i) = 0.90_dp + real(i-1,dp)*dx
    end do

    do ic = 1, n_case
        call g_profile_expelled_ch7(x, g, npts, x0, sigma_right, amplitudes(ic))

        do i = 2, npts-1
            Jphi(i) = -(( (g(i+1)-2.0_dp*g(i)+g(i-1))/dx**2 ) - 2.0_dp*g(i)/x(i)**2)
        end do
        Jphi(1) = 0.0_dp
        Jphi(npts) = 0.0_dp

        block
            character(len=64) :: fname
            write(fname, '(A,I0,A)') "output/gprofile_v2_", ic, ".dat"
            open(newunit=unit_out, file=trim(fname), status="replace", action="write")
            write(unit_out, '(A,F4.1)') "# log10(g_max)=", log_gmax_targets(ic)
            write(unit_out, '(A)') "# x   g(x)   Jphi(x)"
            do i = 1, npts
                write(unit_out, '(F12.8,3X,ES20.8E3,3X,ES20.8E3)') x(i), g(i), Jphi(i)
            end do
            close(unit_out)
        end block

        print '(A,F4.1,A,ES14.6)', " log10(g_max)=", log_gmax_targets(ic), &
              "  g at peak (x0)=", 1.0_dp+amplitudes(ic)
    end do

end program Ch7GProfileV2

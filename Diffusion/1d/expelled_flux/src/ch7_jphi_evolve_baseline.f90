program Ch7JphiEvolveBaseline
    ! Computes J_phi(x) at each of the 9 g-profile snapshot times
    ! already written by ch7_gprofile_evolve_baseline.f90 -- reads
    ! those files directly, no re-evolution needed.
    use utilities
    implicit none

    integer, parameter :: N = 2000
    integer, parameter :: n_snap = 9
    real(dp) :: x(N), g(N), Jphi(N)
    real(dp) :: dx, t_yr
    integer :: i, isnap, unit_in, unit_out, ios
    character(len=64) :: fname_in, fname_out
    character(len=200) :: header

    do isnap = 1, n_snap
        write(fname_in, '(A,I0,A)') "output/gprofile_evolve_baseline_snap_", isnap, ".dat"
        open(newunit=unit_in, file=trim(fname_in), status="old", action="read")
        read(unit_in, '(A)') header
        block
            integer :: eq_pos
            eq_pos = index(header, '=')
            read(header(eq_pos+1:), *) t_yr
        end block
        do i = 1, N
            read(unit_in, *, iostat=ios) x(i), g(i)
            if (ios /= 0) exit
        end do
        close(unit_in)

        dx = x(2) - x(1)
        do i = 2, N-1
            Jphi(i) = -(( (g(i+1)-2.0_dp*g(i)+g(i-1))/dx**2 ) - 2.0_dp*g(i)/x(i)**2)
        end do
        Jphi(1) = 0.0_dp
        Jphi(N) = 0.0_dp

        write(fname_out, '(A,I0,A)') "output/jphi_evolve_baseline_snap_", isnap, ".dat"
        open(newunit=unit_out, file=trim(fname_out), status="replace", action="write")
        write(unit_out, '(A,ES14.6)') "# x   Jphi(x)   t_yr=", t_yr
        do i = 1, N
            write(unit_out, '(F12.8,3X,ES16.8)') x(i), Jphi(i)
        end do
        close(unit_out)
        print '(A,I0,A,ES12.4)', " Snapshot ", isnap, ": t=", t_yr
    end do

end program Ch7JphiEvolveBaseline

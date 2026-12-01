module eos_reader

    use utilities
    implicit none

contains

    !--------------------------------------------------------------
    ! Reads a 4-column EOS table: index, n_B, rho, P.
    ! Keeps only rho (col 3) and P (col 4). Skips blank lines,
    ! lines starting with '#', and any line that fails to parse
    ! as 4 numbers (e.g. stray header text) -- with a warning,
    ! not a hard stop, since such lines are common in real tables.
    !--------------------------------------------------------------
    subroutine read_eos_table(filename, rho, P, n)

        implicit none

        character(len=*), intent(in) :: filename
        real(dp), allocatable, intent(out) :: rho(:)
        real(dp), allocatable, intent(out) :: P(:)
        integer, intent(out) :: n

        integer :: unit, ios, count, raw_line_no
        character(len=256) :: line
        real(dp) :: idx_val, nb_val, rho_val, p_val
        logical :: file_exists

        inquire(file=filename, exist=file_exists)
        if (.not. file_exists) then
            print *, "ERROR: EOS file not found: ", trim(filename)
            stop 1
        end if

        open(newunit=unit, file=filename, status='old', action='read')

        ! First pass: count rows that parse as 4 numbers
        count = 0
        raw_line_no = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            raw_line_no = raw_line_no + 1
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '#') cycle

            read(line, *, iostat=ios) idx_val, nb_val, rho_val, p_val
            if (ios /= 0) then
                print '(A,I0,A)', " NOTE: skipping unparseable line ", raw_line_no, " (not 4-column data)"
                cycle
            end if

            count = count + 1
        end do

        n = count
        if (n < 2) then
            print *, "ERROR: EOS table has fewer than 2 usable rows: ", trim(filename)
            stop 1
        end if

        allocate(rho(n))
        allocate(P(n))

        ! Second pass: actually store rho (col 3) and P (col 4)
        rewind(unit)
        count = 0
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '#') cycle

            read(line, *, iostat=ios) idx_val, nb_val, rho_val, p_val
            if (ios /= 0) cycle   ! already warned about these in pass 1

            count = count + 1
            rho(count) = rho_val
            P(count)   = p_val
        end do

        close(unit)

        print '(A,I0,A)', " Loaded ", n, " valid data rows."

        call validate_monotonic(rho, n, trim(filename))
        call validate_positive(rho, P, n, trim(filename))

    end subroutine read_eos_table


    subroutine validate_monotonic(x, n, label)

        implicit none

        integer, intent(in) :: n
        real(dp), intent(in) :: x(n)
        character(len=*), intent(in) :: label

        integer :: i

        do i = 2, n
            if (x(i) <= x(i-1)) then
                print '(A,I0,A,A)', &
                    " ERROR: rho not strictly increasing at row ", i, " of ", label
                print '(A,ES14.6,A,ES14.6)', &
                    "   rho(i-1) = ", x(i-1), "   rho(i) = ", x(i)
                stop 1
            end if
        end do

    end subroutine validate_monotonic


    subroutine validate_positive(rho, P, n, label)

        implicit none

        integer, intent(in) :: n
        real(dp), intent(in) :: rho(n)
        real(dp), intent(in) :: P(n)
        character(len=*), intent(in) :: label

        integer :: i

        do i = 1, n
            if (rho(i) <= 0.0_dp .or. P(i) <= 0.0_dp) then
                print '(A,I0,A,A)', &
                    " WARNING: non-positive rho or P at row ", i, " of ", label
                print *, "  log-linear interpolation will not be usable on this table."
                return
            end if
        end do

    end subroutine validate_positive

end module eos_reader
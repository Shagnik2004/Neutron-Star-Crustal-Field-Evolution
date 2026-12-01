program CheckTsSmoothness
    use utilities
    use cooling_curve
    implicit none

    real(dp) :: t_yr, Ts_val
    real(dp) :: log_t
    integer :: i

    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    print '(A)', "  log10(t)      Ts(K)"
    do i = -20, 20
        log_t = 6.88_dp + real(i,dp)*0.02_dp
        t_yr = 10.0_dp**log_t
        Ts_val = Ts_at_age(t_yr)
        print '(F10.4,3X,ES16.8)', log_t, Ts_val
    end do

end program CheckTsSmoothness

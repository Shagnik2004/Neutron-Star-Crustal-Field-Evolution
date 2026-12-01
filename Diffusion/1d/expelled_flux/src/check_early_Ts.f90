program CheckEarlyTs
    use utilities
    use crust_model
    use cooling_curve
    implicit none
    real(dp) :: t_yr, Ts_now
    integer :: i

    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    call init_cooling_curve("../crust_conductivity/FP_SF_B0.sparse")

    print '(A)', "  t(yr)   Ts(K)"
    do i = 1, 10
        t_yr = real(i,dp)*10.0_dp
        Ts_now = Ts_at_age(t_yr)
        print '(F8.1,3X,ES14.6)', t_yr, Ts_now
    end do
end program CheckEarlyTs

program RhoX
    use utilities
    use crust_model
    implicit none
    real(dp) :: xs(8)
    integer :: i
    call init_crust_model("../../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    xs = (/ 0.98_dp, 0.9757_dp, 0.9699_dp, 0.9652_dp, 0.9595_dp, 0.934_dp, 0.9291_dp, 0.9239_dp /)
    do i = 1, 8
        print '(A,F8.4,A,F8.3)', ' x =', xs(i), '   log10(rho) =', &
              log10(get_rho_at_r(xs(i)*crust_R_star_km))
    end do
end program RhoX

program TestXCC
    use utilities
    use crust_model
    implicit none
    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)
    print '(A,F10.4,A)', " Crust-core radius = ", get_crust_core_radius(), " km"
    print '(A,F10.5)',   " x_c (fractional)  = ", get_x_crust_core()
end program TestXCC

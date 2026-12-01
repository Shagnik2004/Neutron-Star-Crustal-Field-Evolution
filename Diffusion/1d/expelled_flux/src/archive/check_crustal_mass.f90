program CheckCrustalMass
    use utilities
    use tov_constants, only: Msun, pi
    use crust_model
    implicit none

    real(dp) :: r_c_lo, r_c_hi, r_c_mid, M_crust
    real(dp), parameter :: M_target = 0.044_dp * Msun
    integer :: iter, n_int, j
    real(dp) :: r_int, dr_int, rho_int

    call init_crust_model("../../TOV_Solver/output/density_profile_1p4Msun.dat", &
                           10.0_dp**4.5_dp, 1.4_dp)

    ! Bisect on r_c: find the crust-bottom radius giving M_crust = 0.044 Msun,
    ! via direct trapezoidal integration of 4*pi*r^2*rho(r) dr from r_c to R_star.
    r_c_lo = 5.0_dp
    r_c_hi = crust_R_star_km - 0.01_dp

    do iter = 1, 60
        r_c_mid = 0.5_dp*(r_c_lo+r_c_hi)

        n_int = 2000
        dr_int = (crust_R_star_km - r_c_mid)/real(n_int,dp)
        M_crust = 0.0_dp
        do j = 0, n_int
            r_int = r_c_mid + real(j,dp)*dr_int
            rho_int = get_rho_at_r(r_int)
            if (j == 0 .or. j == n_int) then
                M_crust = M_crust + 0.5_dp*4.0_dp*pi*r_int**2*rho_int*(1.0e5_dp**3)*dr_int*1.0e5_dp
            else
                M_crust = M_crust + 4.0_dp*pi*r_int**2*rho_int*(1.0e5_dp**3)*dr_int*1.0e5_dp
            end if
        end do

        if (M_crust > M_target) then
            r_c_lo = r_c_mid   ! too much crust mass -> boundary too shallow, push deeper... wait check direction
        else
            r_c_hi = r_c_mid
        end if
    end do

    print '(A,F10.4,A)', " r_c (crustal mass = 0.044 Msun) = ", r_c_mid, " km"
    print '(A,F10.6)', " x_c = ", r_c_mid/crust_R_star_km
    print '(A,ES14.6,A)', " rho at this r_c = ", get_rho_at_r(r_c_mid), " g/cm^3"
    print '(A,F10.4,A)', " crust thickness = ", crust_R_star_km - r_c_mid, " km"
    print '(A,F10.6,A)', " M_crust achieved = ", M_crust/Msun, " Msun (target 0.044)"

end program CheckCrustalMass

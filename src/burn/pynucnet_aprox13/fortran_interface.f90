module pynet
    integer, parameter :: nspec = 13

    double precision, parameter :: aion(nspec) = [ &
        4, 12, 16, 20,  &
        24, 28, 32, 36,  &
        40, 44, 48, 52,  &
        56]

    double precision, parameter :: zion(nspec) = [ &
        2, 6, 8, 10,  &
        12, 14, 16, 18,  &
        20, 22, 24, 26,  &
        28]

    character(len=6), dimension(nspec) :: spec_names = [ &
        character(len=6) :: "he4", "c12", "o16", "ne20",  &
                            "mg24", "si28", "s32", "ar36",  &
                            "ca40", "ti44", "cr48", "fe52",  &
                            "ni56"]

    integer, parameter :: he4_ = 1
    integer, parameter :: c12_ = 2
    integer, parameter :: o16_ = 3
    integer, parameter :: ne20_ = 4
    integer, parameter :: mg24_ = 5
    integer, parameter :: si28_ = 6
    integer, parameter :: s32_ = 7
    integer, parameter :: ar36_ = 8
    integer, parameter :: ca40_ = 9
    integer, parameter :: ti44_ = 10
    integer, parameter :: cr48_ = 11
    integer, parameter :: fe52_ = 12
    integer, parameter :: ni56_ = 13

    interface
       subroutine rhs_f(rho, T, X, dYdt, enu_weak) bind(C, name="rhs_f")
         use, intrinsic :: iso_c_binding, only: c_double
         import nspec
         real(kind=c_double), intent(in), value :: rho, T
         real(kind=c_double), intent(in), dimension(nspec) :: X
         real(kind=c_double), intent(inout), dimension(nspec) :: dYdt
         real(kind=c_double), intent(inout) :: enu_weak
       end subroutine rhs_f

       subroutine jac_f(rho, T, X, J) bind(C, name="jac_f")
         use, intrinsic :: iso_c_binding, only: c_double
         import nspec
         real(kind=c_double), intent(in), value :: rho, T
         real(kind=c_double), intent(in), dimension(nspec) :: X
         real(kind=c_double), intent(inout), dimension(nspec, nspec) :: J
       end subroutine jac_f

       subroutine ener_gener_f(dYdt, enuc) bind(C, name="ener_gener_f")
         use, intrinsic :: iso_c_binding, only: c_double
         import nspec
         real(kind=c_double), intent(in), dimension(nspec) :: dYdt
         real(kind=c_double), intent(out) :: enuc
       end subroutine ener_gener_f

       subroutine network_init() bind(C, name="network_init")
       end subroutine network_init

    end interface

end module pynet



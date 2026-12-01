module pynet
    integer, parameter :: nspec = 33

    double precision, parameter :: aion(nspec) = [ &
        1, 1, 2, 3,  &
        3, 4, 12, 13,  &
        14, 16, 18, 20,  &
        21, 22, 23, 24,  &
        27, 28, 31, 32,  &
        36, 40, 44, 48,  &
        51, 52, 54, 56,  &
        55, 56, 57, 56,  &
        58]

    double precision, parameter :: zion(nspec) = [ &
        0, 1, 1, 1,  &
        2, 2, 6, 7,  &
        7, 8, 9, 10,  &
        10, 11, 11, 12,  &
        13, 14, 15, 16,  &
        18, 20, 22, 24,  &
        25, 26, 26, 26,  &
        27, 27, 27, 28,  &
        28]

    character(len=6), dimension(nspec) :: spec_names = [ &
        character(len=6) :: "n", "h1", "h2", "h3",  &
                            "he3", "he4", "c12", "n13",  &
                            "n14", "o16", "f18", "ne20",  &
                            "ne21", "na22", "na23", "mg24",  &
                            "al27", "si28", "p31", "s32",  &
                            "ar36", "ca40", "ti44", "cr48",  &
                            "mn51", "fe52", "fe54", "fe56",  &
                            "co55", "co56", "co57", "ni56",  &
                            "ni58"]

    integer, parameter :: n_ = 1
    integer, parameter :: h1_ = 2
    integer, parameter :: h2_ = 3
    integer, parameter :: h3_ = 4
    integer, parameter :: he3_ = 5
    integer, parameter :: he4_ = 6
    integer, parameter :: c12_ = 7
    integer, parameter :: n13_ = 8
    integer, parameter :: n14_ = 9
    integer, parameter :: o16_ = 10
    integer, parameter :: f18_ = 11
    integer, parameter :: ne20_ = 12
    integer, parameter :: ne21_ = 13
    integer, parameter :: na22_ = 14
    integer, parameter :: na23_ = 15
    integer, parameter :: mg24_ = 16
    integer, parameter :: al27_ = 17
    integer, parameter :: si28_ = 18
    integer, parameter :: p31_ = 19
    integer, parameter :: s32_ = 20
    integer, parameter :: ar36_ = 21
    integer, parameter :: ca40_ = 22
    integer, parameter :: ti44_ = 23
    integer, parameter :: cr48_ = 24
    integer, parameter :: mn51_ = 25
    integer, parameter :: fe52_ = 26
    integer, parameter :: fe54_ = 27
    integer, parameter :: fe56_ = 28
    integer, parameter :: co55_ = 29
    integer, parameter :: co56_ = 30
    integer, parameter :: co57_ = 31
    integer, parameter :: ni56_ = 32
    integer, parameter :: ni58_ = 33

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



! The one set of physical constants (CONVENTIONS.md section 2).
! c, G, k_B, MeV and Msun are the values of AthenaK's
! primitive-solver/unit_system.hpp (CODATA 2014, Msun rounded from
! GM_sun = 1.32712442099d26). m_u, m_e, hbar c and alpha are CODATA 2018.
! Everything else is derived from these nine, never typed in.
! The same base values are typed once more in burn/pynucnet*/fundamental_constants.H
! (C++, cannot use this module).
module physconst
  implicit none
  public
  real*8, parameter :: c_cgs       = 2.99792458d10    ! speed of light [cm/s]
  real*8, parameter :: g_cgs       = 6.67408d-8       ! G [cm^3/g/s^2]
  real*8, parameter :: kb_cgs      = 1.38064852d-16   ! k_B [erg/K]
  real*8, parameter :: mev_cgs     = 1.6021766208d-6  ! MeV [erg]
  real*8, parameter :: msun_cgs    = 1.98848d33       ! solar mass [g]
  real*8, parameter :: mu_mev      = 931.49410242d0   ! atomic mass unit [MeV]
  real*8, parameter :: me_mev      = 0.51099895000d0  ! electron mass [MeV]
  real*8, parameter :: hbarc_mevfm = 197.3269804d0    ! hbar c [MeV fm]
  real*8, parameter :: alpha_fs    = 7.2973525693d-3  ! fine-structure constant

  real*8, parameter, private :: pi = 3.1415926535897932385d0
  real*8, parameter :: mu_cgs    = mu_mev*mev_cgs/c_cgs**2      ! atomic mass unit [g]
  real*8, parameter :: avo_cgs   = 1.0d0/mu_cgs                 ! baryons per gram, rho = m_u n_b
  real*8, parameter :: kb_mev    = kb_cgs/mev_cgs               ! k_B [MeV/K]
  real*8, parameter :: mev_kelvin = mev_cgs/kb_cgs              ! K per MeV
  real*8, parameter :: hbarc_cgs = hbarc_mevfm*mev_cgs*1.0d-13  ! hbar c [erg cm]
  real*8, parameter :: h_cgs     = 2.0d0*pi*hbarc_cgs/c_cgs     ! Planck's constant [erg s]
  real*8, parameter :: e2_cgs    = alpha_fs*hbarc_cgs           ! e^2 [erg cm]
end module physconst

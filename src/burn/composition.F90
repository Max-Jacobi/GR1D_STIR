! composition.F90
!
! The GR1D-level nuclear composition: the set of species GR1D tracks per zone in
! Yion(:,i), which is the reaction network's species set OPTIONALLY augmented with
! free nucleons (n, p).
!
! WHY THIS EXISTS
!   An alpha-chain network (e.g. aprox13) contains only N=Z nuclei, so it can only
!   represent Ye = 0.5 and its NSE charge constraint sum Z_i Y_i = Ye is not
!   independent of baryon number -- the NSE solve is singular for Ye /= 0.5.  Adding
!   free n and p as TRACKED-but-INERT species gives the composition the two extra
!   degrees of freedom needed to carry Ye /= 0.5: NSE becomes well-posed, and the
!   network simply never touches the appended nucleon slots (Step.F90 advances only
!   Yion(1:nspec_net,i), so n,p stay frozen).
!
!   Fe54 and Fe56 are appended the same way.  They hold the iron-group mass of the
!   progenitor that the network has no species for (see composition_fill), and they
!   let NSE bind neutrons: with N=Z nuclei only, X_n >= 1 - 2 Ye (4% at Ye = 0.48),
!   which puts the Helmholtz energy above the table's and inverts the blend window.
!
!   Species the network already has are not appended.  track_free_nucleons = .false.
!   appends nothing (nspec == nspec_net).
!
! LAYOUT
!   Slots 1..nspec_net  : the network species, in pynet's order (the network only
!                         ever sees these).
!   Slots nspec_net+1.. : appended inert species, those of (n, p, Fe54, Fe56) that
!                         the network lacks, in this order.
!
! UNITS
!   aion, zion           : dimensionless mass and proton numbers
!   nuclei_binding_energy : nuclear binding energy B_i [MeV] (FLASH `bion`), same
!                          ordering; free nucleons (n,p) have B = 0.  Consumed by the
!                          NSE Saha solver (nse.F90).
!   nuclei_mass_excess    : NUCLEAR mass excess Dm_i = m_i - A_i m_u [MeV] with m_i
!                          the bare-nucleus mass (AME atomic value minus Z m_e);
!                          nucleons included.  Consumed by get_energy_offset
!                          (eos.F90), which puts the Helmholtz energy on the
!                          nuc_eos zero-point by adding (1/m_u) sum_i Dm_i Y_i
!                          to the thermal energy.

module composition

  use pynet, only: pyn_nspec => nspec, pyn_aion => aion, pyn_zion => zion

  implicit none
  private

  ! Full composition (network species, plus appended n,p when tracked).
  integer, save :: nspec     = 0        ! full species count
  integer, save :: nspec_net = 0        ! network species count (= pynet nspec)
  real(8), allocatable, save :: aion(:), zion(:)
  real(8), allocatable, save :: nuclei_binding_energy(:), nuclei_mass_excess(:)

  public :: nspec, nspec_net, aion, zion, nuclei_binding_energy, nuclei_mass_excess
  public :: composition_init, composition_massfracs, composition_fill

  ! slots of the species composition_fill uses (0: not in the composition)
  integer, save :: ip = 0, ife54 = 0, ife56 = 0

  ! Define a structure to hold the data
  type :: isotope
      character(len=2) :: symbol
      integer          :: Z
      integer          :: A
      real(8)          :: mass_excess    ! in keV
      real(8)          :: binding_energy ! Total Binding Energy in keV
  end type isotope

  ! AME masses for all nuclei a network may contain (gen_isotopes.py)
  include 'isotopes.inc'

contains

  ! ---------------------------------------------------------------------------
  ! Build the full composition from the pynet network.  Called once at startup,
  ! BEFORE allocate_vars (which sizes Yion with nspec) and nse_init (which uses the
  ! full species arrays).
  !   track_free_nucleons = .true.  -> append those of n, p, Fe54, Fe56 the network lacks
  !                       = .false. -> full == network (use this for aprox19 etc.)
  subroutine composition_init(track_free_nucleons)
    logical, intent(in) :: track_free_nucleons
    integer, parameter :: ninert = 4
    real(8), parameter :: ain(ninert) = (/ 1.0d0, 1.0d0, 54.0d0, 56.0d0 /)
    real(8), parameter :: zin(ninert) = (/ 0.0d0, 1.0d0, 26.0d0, 26.0d0 /)
    integer :: k, nadd
    logical :: add(ninert)

    nspec_net = pyn_nspec

    do k = 1, ninert
      add(k) = track_free_nucleons .and. &
           .not. any(nint(pyn_aion) == nint(ain(k)) .and. nint(pyn_zion) == nint(zin(k)))
    end do
    nadd = count(add)
    if (track_free_nucleons .and. .not. (add(1) .and. add(2))) write(*,*) &
         "composition_init: NOTE the network has its own free n and/or p, they burn", &
         " and no inert copy is added"

    nspec = nspec_net + nadd
    allocate(aion(nspec), zion(nspec))
    allocate(nuclei_binding_energy(nspec), nuclei_mass_excess(nspec))

    aion(1:nspec_net) = pyn_aion
    zion(1:nspec_net) = pyn_zion
    aion(nspec_net+1:) = pack(ain, add)
    zion(nspec_net+1:) = pack(zin, add)

    ip    = findloc(nint(aion) == 1  .and. nint(zion) == 1,  .true., dim=1)
    ife54 = findloc(nint(aion) == 54 .and. nint(zion) == 26, .true., dim=1)
    ife56 = findloc(nint(aion) == 56 .and. nint(zion) == 26, .true., dim=1)

    call Get_BE_and_ME_given_species( &
          aion, zion, &
          nuclei_binding_energy, nuclei_mass_excess, nspec)

  end subroutine composition_init

  ! ---------------------------------------------------------------------------
  ! Fill the mass a progenitor composition does not account for, m = 1 - sum X, so
  ! that sum X = 1 and sum Z_i Y_i comes as close to ye as possible.  The mean charge
  ! per baryon of the missing mass, q = (ye - sum Z_i Y_i)/m, says what it is:
  !   q above the zone's own mix : H1 + own mix      (hydrogen envelope)
  !   26/54 to the own mix       : Fe54 + own mix
  !   26/56 to 26/54             : Fe54 + Fe56       (outer iron core)
  !   below 26/56                : Fe56, with a ye error
  ! "own mix" scales the zone's abundances up, so no species is introduced that the
  ! progenitor does not have there.  Free neutrons are never added: each costs
  ! about 8 MeV, and no cold progenitor layer contains them.
  !   dX : mass added as (H1, Fe54, Fe56, own mix)
  subroutine composition_fill(Y, ye, dX)
    real(8), intent(inout) :: Y(nspec)
    real(8), intent(in)    :: ye
    real(8), intent(out)   :: dX(4)
    real(8), parameter :: z54 = 26.0d0/54.0d0, z56 = 26.0d0/56.0d0
    real(8) :: s, m, zown, q, f

    dX = 0.0d0
    s = sum(aion*Y)
    m = 1.0d0 - s
    if (m > 1.0d-12 .and. (ip == 0 .or. ife54 == 0 .or. ife56 == 0)) then
      write(*,*) "composition_fill: H1, Fe54 and Fe56 are needed to hold the missing mass", m
      stop "Aborting!  (track_free_nucleons = 1 appends them)"
    end if
    if (m > 1.0d-12) then
      zown = sum(zion*Y)/s
      q    = (ye - sum(zion*Y))/m
      if (q > zown) then
        f = min(1.0d0, (q - zown)/(1.0d0 - zown))
        dX(1) = f*m;  dX(4) = (1.0d0 - f)*m
      else if (q >= z54) then
        f = (zown - q)/(zown - z54)
        dX(2) = f*m;  dX(4) = (1.0d0 - f)*m
      else if (q >= z56) then
        f = (q - z56)/(z54 - z56)
        dX(2) = f*m;  dX(3) = (1.0d0 - f)*m
      else
        dX(3) = m
      end if
      Y = Y*(1.0d0 + dX(4)/s)
      Y(ip)    = Y(ip)    + dX(1)
      Y(ife54) = Y(ife54) + dX(2)/54.0d0
      Y(ife56) = Y(ife56) + dX(3)/56.0d0
    end if
    Y = max(Y, 1.0d-50)
    Y = Y/sum(aion*Y)
  end subroutine composition_fill

  ! ---------------------------------------------------------------------------
  ! Mass-fraction diagnostics in the layout of the nuc_eos table: free neutrons,
  ! free protons, he4, and everything heavier than he4 (xh), with abar/zbar the
  ! number-averaged A and Z of those heavy nuclei (0 if there are none).
  ! Species with A = 2,3 are in none of the four.
  subroutine composition_massfracs(Y, xn, xp, xa, xh, abar, zbar)
    real(8), intent(in)  :: Y(nspec)
    real(8), intent(out) :: xn, xp, xa, xh, abar, zbar
    logical :: heavy(nspec)

    xn = sum(Y, mask=(nint(aion) == 1 .and. nint(zion) == 0))
    xp = sum(Y, mask=(nint(aion) == 1 .and. nint(zion) == 1))
    xa = sum(aion*Y, mask=(nint(aion) == 4 .and. nint(zion) == 2))
    heavy = aion > 4.5d0
    xh = sum(aion*Y, mask=heavy)
    if (xh > 1.0d-30) then           ! Yion is floored at 1e-50, not at 0
      abar = xh / sum(Y, mask=heavy)
      zbar = sum(zion*Y, mask=heavy) / sum(Y, mask=heavy)
    else
      abar = 0.0d0
      zbar = 0.0d0
    end if
  end subroutine composition_massfracs

  subroutine Get_BE_and_ME_given_species(A, Z, BE, ME, nisos)
    use physconst, only: m_e_mev => me_mev

    integer, intent(in)  :: nisos
    real(8), intent(in)  :: A(nisos), Z(nisos)
    real(8), intent(out) :: BE(nisos), ME(nisos)


    integer :: iIso, i
    logical :: found

    ! 1. Initialize arrays to 0.0d0
    ! This ensures free nucleons (or unknown species) get a default Binding Energy of 0
    BE = 0.0d0
    ME = 0.0d0

    ! 2. Loop through the species requested by the solver
    do iIso = 1, nisos
        found = .false.

        ! 3. Search the ISOTOPES array for matching A and Z
        do i = 1, size(ISOTOPES)
            if (ISOTOPES(i)%A == INT(A(iIso)) .and. ISOTOPES(i)%Z == INT(Z(iIso))) then
                ! Extract values and convert from keV to MeV
                BE(iIso) = ISOTOPES(i)%binding_energy / 1000.0d0
                ME(iIso) = ISOTOPES(i)%mass_excess / 1000.0d0
                found = .true.
                exit
            end if
        end do

        ! 4. Handle exact Mass Excess for free nucleons (Optional but recommended for NSE)
        ! Even though BE is 0, free nucleons have a non-zero Mass Excess.
        if (.not. found) then
            if (INT(A(iIso)) /= 1) then
               write(*,*) "composition: no mass data for A,Z =", INT(A(iIso)), INT(Z(iIso))
               stop "Aborting!"
            endif
            if (Z(iIso) == 1 .and. A(iIso) == 1) then
                ME(iIso) = 7.288971d0  ! 1H (atomic) Mass Excess in MeV
            else if (Z(iIso) == 0 .and. A(iIso) == 1) then
                ME(iIso) = 8.071318d0  ! Neutron Mass Excess in MeV
            end if
        end if
    end do

    ! 5. Atomic -> NUCLEAR mass excess: AME values are for neutral atoms and
    ! include Z electron masses, but in the fully ionized plasma m_i is the
    ! bare-nucleus mass (the electrons are the Helmholtz electron gas, whose
    ! energy carries no rest mass -- same convention as the nuc_eos table).
    ! Atomic electron binding (~keV) is neglected.
    ME = ME - Z * m_e_mev

  end subroutine Get_BE_and_ME_given_species

end module composition



! -*-f90-*-
subroutine start

  use GR1D_module
  use ppm
#if HAVE_LEAK_ROS
  use leakage_rosswog, only: initialize_leakage_rosswog
#endif
#ifdef HAVE_HDF5_OUTPUT
  use hdf5_output_utils
#endif
#ifdef HAVE_BURN
  use burn, only: burn_init
  use composition, only: composition_init, nspec, aion, zion, &
       nuclei_binding_energy, nuclei_mass_excess
  use nse, only: nse_init
  use wlHelmholtzEOS, only: ReadHelmTable
#endif
  implicit none

  character(len=128) cpstring
  character(len=128) rmstring
  logical :: outdirthere
  integer :: num_args

  num_args = command_argument_count()
  if ( num_args .eq. 0 ) then
    input_file = "parameters"
  else
    call getarg(1,input_file)
  endif

  write(*,*) "Parsing input file..."
  
  !this time to get details of arrays sizes etc
  call input_parser

  if (do_turbulence .and. do_rotation) then
    stop 'Not yet tested with both rotation and turbulence! :/'
  endif

  if(eoskey.eq.3) then
#if HAVE_NUC_EOS
     ! Ott EOS routines: read table
     call readtable(eos_table_name)
     ! to the code's convention (energy zero with the electron rest mass), in every
     ! build: the table-only and the composite EOS share one energy zero
     call rescale_nuc_table
     call get_extrema_EoS_table( EoS_rhomin, EoS_rhomax, &
         EoS_yemin, EoS_yemax, EoS_tempmin, EoS_tempmax )

#else
     stop "start.F90: NUC_EOS code not present but want eoskey=3"
#endif
  endif

#ifdef HAVE_BURN
  call burn_init
  ! build the GR1D composition (network species, plus inert free n,p when
  ! track_free_nucleons) BEFORE allocate_vars (sizes Yion) and nse_init
  call composition_init(track_free_nucleons)
  call nse_init
  ! Networks with weak rates (net30, net33) change sum Z_i Y_i and emit neutrinos;
  ! the loss is taken from eps in Step (enu_weak)
  call report_weak_network
  ! load the Helmholtz EOS table once (used by the composite EOS in the burn regime)
  ! both EOS on the atomic mass unit (see GR1D_module): rho = eos_amu n_b,
  ! eps = energy per baryon above eos_amu, per gram of eos_amu. The Helmholtz
  ! table is entered with n_e (ReadHelmTable applies Timmes' N_A times m_u)
  call ReadHelmTable(helm_table_name)
#endif

  !total zones
  n1 = radial_zones+ghosts1*2

  n_cons = 6
#ifdef HAVE_BURN
  ! advect each nuclear species as an extra conserved scalar (slots 7..6+nspec)
  n_cons = 6 + nspec
#endif

  !allocate & initialize variables
  call allocate_vars
  call initialize_vars

  !this time to set all variables requested values
  call input_parser
  write(*,*) "Your job name: ", trim(adjustl(jobname))
  write(*,*) "Using ", radial_zones, " radial zones and ", ghosts1, " ghosts zones"
  write(*,*) "Using ",trim(adjustl(reconstruction_method))," reconstruction"
  write(*,*) "Using ",trim(adjustl(flux_type)), " for hydro"

  ! check if output directory exists
#if __INTEL_COMPILER
  inquire(directory=trim(adjustl(outdir)),exist=outdirthere)
#else
  inquire(file=trim(adjustl(outdir)),exist=outdirthere)
#endif
  if(.not.outdirthere) then
     write(6,*) "*** Output directory does not exist! Please mkdir the output directory!"
     write(6,*) trim(adjustl(outdir))
     stop "Aborting!"
  endif

  ! wipe output directory, except on a restart: the restart file usually lives
  ! there, and the text output is appended to
  if (.not.do_restart) then
     rmstring="rm -rf "//trim(adjustl(outdir))//"/*"
     call system(rmstring)
  endif
  ! copy parameter file
  cpstring="cp "//trim(adjustl(input_file))//" "//trim(adjustl(outdir)) &
      //"/parameters"
  call system(cpstring)

#ifdef HAVE_HDF5_OUTPUT
  write(*,*) "Initializing HDF5 output"
  call hdf5_output_init()
#ifdef HAVE_BURN
  ! one-shot per-species nuclear data so burn.h5 stands alone
  ! (mass excess is the NUCLEAR mass excess: Z*m_e already subtracted);
  ! already in burn.h5 when a restart appends to the earlier output
  if (.not.hdf5_appending) then
  call hdf5_initialize()
  call hdf5_write_burn_root_dataset_1d("burn_A", aion, nspec)
  call hdf5_write_burn_root_dataset_1d("burn_Z", zion, nspec)
  call hdf5_write_burn_root_dataset_1d("burn_binding_energy", nuclei_binding_energy, nspec)
  call hdf5_write_burn_root_dataset_1d("burn_mass_excess", nuclei_mass_excess, nspec)
  call hdf5_finalize()
  endif
#endif
#endif
  !setup dumping variables
  tdump_scalar = dtout_scalar
  tdump = dtout
  tdump_restart = 0.0d0 !make a restart file at the beginning
  
  time = 0.0d0
  time_c = 0.0d0
  nt = 0

  OutputFlag = .false.
  OutputFlagScalar = .false.

  !setting up initial data
  call problem

  !Collapse specific setups
  if(initial_data.eq."Collapse") then
     write(*,*) "Finding envelope binding energy"
     call map_envelope_binding_energy(profile_name)
     write(*,*) "Finding accretion radii"
     call findaccretionradii
  endif

  if(reconstruction_method.eq.'ppm'.or.M1_phase1_reconstruction.eq.'ppm' &
       .or.M1_phase2_reconstruction.eq.'ppm'.or.M1_phase3_reconstruction.eq.'ppm') then
     write(*,*) "Setting up PPM coefficients"
     call ppm_coefficients
  endif

  !setup dynamic output control
  if(dynamic_output_control) then
     call output_control
  endif

  if(do_M1) then
     write(*,*) "Setting up M1 transport"
     if (M1_control_flag) then
        call M1_control
     endif
     call M1_init
  endif

  ! Do extra things for calculating BV frequency
  if(eoskey.eq.3) then
#if HAVE_NUC_EOS
     ! Ott EOS routines: read table
     call Calculate_additional_derivs
#else
     stop "start.F90: NUC_EOS code not present but want eoskey=3"
#endif
  endif

  !if leaking, initialize variables etc.
#if HAVE_LEAK_ROS
  call initialize_leakage_rosswog
#endif

  !if doing restart here is where we call to read in file.
  if (do_restart) then
     write(*,*) "Doing restart: ", restart_file_name
     call restart_init_h5
#ifdef HAVE_HDF5_OUTPUT
     if (hdf5_appending) call hdf5_trim_after(time)
#endif
     ! ye_prev feeds dyedt_hydro (output) on the first step
     ye_prev = ye
     !warning, this will adjust out put times
     if (force_restart_output) then
        tdump_restart = time+dtout_restart
        tdump = time
        tdump_scalar = time
     endif
     if (M1_control_flag) then
        call M1_control
     endif
     ! no restart file until a step was taken (see restart_output_h5)
     nt_restarted = nt
  endif

end subroutine start

! nuc_eos table from its own convention (rho = eos_table_mb n_b, energy from
! eos_table_mref, with or without the electron rest mass) to the atomic mass
! unit with the electron rest mass included, once after loading.
subroutine rescale_nuc_table
  use GR1D_module, only: eos_amu,eos_table_mb,eos_table_mref, &
       eos_table_has_me,clite,m_e_mev
  use eosmodule, only: logrho,ye,nye,alltables,energy_shift,eos_rhomin,eos_rhomax
  implicit none
  real*8 rs,pergram
  integer k
  rs = eos_table_mb/eos_amu            ! rho_table/rho_code
  pergram = clite**2/eos_table_mb      ! MeV/baryon -> erg per table gram
  logrho = logrho - log10(rs)
  eos_rhomin = eos_rhomin/rs
  eos_rhomax = eos_rhomax/rs
  ! table 2 is log10(eps + energy_shift). Electron rest mass ye*m_e first
  ! (depends on ye, so it goes into the table), then the constant zero shift
  if (.not.eos_table_has_me) then
     do k=1,nye
        alltables(:,:,k,2) = log10(10.0d0**alltables(:,:,k,2) + ye(k)*m_e_mev*pergram)
     enddo
  endif
  alltables(:,:,:,2) = alltables(:,:,:,2) + log10(rs)
  energy_shift = (energy_shift - (eos_table_mref-eos_amu)*pergram)*rs
  ! eps reaches -1.1619d-3 c^2 (cold Fe56) and the table is interpolated in
  ! log10(eps + energy_shift)
  if (energy_shift .lt. 1.17d-3*clite**2) write(*,*) &
       "WARNING rescale_nuc_table: energy_shift < 1.17d-3 c^2, table cannot hold all eps < 0:", energy_shift
  alltables(:,:,:,5) = alltables(:,:,:,5)*rs    ! cs2 = dp/drho|s
  alltables(:,:,:,6) = alltables(:,:,:,6)*rs    ! dedt
  alltables(:,:,:,7) = alltables(:,:,:,7)*rs    ! dpdrhoe
  alltables(:,:,:,8) = alltables(:,:,:,8)/rs    ! dpderho
end subroutine rescale_nuc_table

#ifdef HAVE_BURN
! net30 and net33 have weak rates (n <-> p, Ni56 <-> Co56 <-> Fe56).  Their neutrinos
! leave the zone: Step takes the loss from eps (enu_weak).  ye follows the
! composition where the table has no weight (w = 0).  With eos_switch = "rho" the
! network also runs in the density window, where the hydro ye owns the leptons
! (M1): there the network's weak rates change sum Z_i Y_i but not ye.
subroutine report_weak_network
  use burn, only: network_has_weak
  use GR1D_module, only: eos_switch
  implicit none
  if (.not. network_has_weak) return
  write(*,*) "Network with weak rates: their neutrino losses are taken from eps (enu_weak)."
  if (eos_switch .eq. 'rho') then
     write(*,*) "WARNING: eos_switch = 'rho': in rho_eos_low < rho < rho_eos_high the weak"
     write(*,*) "         rates change sum Z*Y, but ye stays the hydro ye (M1 captures)."
  endif
end subroutine report_weak_network
#endif

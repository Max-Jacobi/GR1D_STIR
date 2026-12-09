! -*-f90-*-
module GR1D_module

  ! the one constant set. eos_amu is the reference baryon mass m_u [MeV]
  use physconst, only: ggrav => g_cgs, clite => c_cgs, msun_cgs, &
       mev_to_erg => mev_cgs, amu_cgs => mu_cgs, eos_amu => mu_mev, &
       kb_erg => kb_cgs, kb_mev, temp_mev_to_kelvin => mev_kelvin, &
       planck => h_cgs, avo => avo_cgs, hbarc_mevfm, m_e_mev => me_mev

  character*80 :: input_file = "parameters"

  ! parameters to be read
  character*128 jobname
  character*128 outdir
  character*128 profile_name
  character*256 yeprofile_name
  character*256 opacity_table     
  character*256 eos_table_name
  character*256 restart_file_name
  logical limit_EoS_table
  logical force_restart_output
  logical wipe_outdir
  logical do_restart
  logical :: restart_had_cs2 = .false.        ! interior cs2 is valid in the first SetTimeStep
  integer, parameter :: eps_convention = 2    ! energy zero of eps, stored in restart files: m_u with electrons
  logical :: restart_skip_timestep = .false.  ! dt, temp and cs2 come from the restart file

  integer profile_type   !1 for .short
  logical WHW02

  !grid variables
  integer n1
  integer radial_zones
  real*8 grid_custom_rad1
  real*8 grid_custom_dx1
  real*8 grid_custom_inner
  integer grid_custom_number
  real*8 grid_rmax
  real*8 smallest_dx
  logical do_profile_rmax
  real*8 rho_cut

  !eos desired precision
  real*8,parameter :: eos_rf_prec = 1.0d-9

  ! eos extrema
  real*8 :: EoS_rhomin, EoS_rhomax
  real*8 :: EoS_yemin, EoS_yemax
  real*8 :: EoS_tempmin, EoS_tempmax

  !number of ghost zones
  integer ghosts1

  real*8 time,timep,timepp,time_c
  real*8 dt,dtp,dtpp
  real*8 :: dt_max = 1.0d0
  real*8 :: dt_min = 1.0d-10
  real*8 :: dt_reduction_factor = 1.0d0

  !logicals for output handling
  logical :: OutputFlag = .false.
  logical :: CheckFlag = .false.
  logical :: OutputFlagScalar  = .false.
  logical :: OutputFlagRestart = .false.
  integer :: nOutFiles1, nOutFiles2

  integer nt,ntmax
  !output interval settings
  integer ntout,ntout_scalar,ntinfo,ntout_restart
  real*8 dtout,dtout_scalar,dtout_restart
  !original settings from parameter file
  integer ntout0,ntout_scalar0,ntinfo0,ntout_restart0
  real*8 dtout0,dtout_scalar0,dtout_restart0
  logical small_output

  real*8 tdump,tdump_scalar,tdump_restart
  ! time step at which this run restarted (-1: fresh start); no restart file is
  ! written at that step (restart_output_h5)
  integer :: nt_restarted = -1

  ! status variable that tells us in what RK step we are in
  integer :: rkstep = 0

  real*8 tend
  real*8 :: t_flip = -1.0d0   ! >= 0: all velocities are reversed once at this time [s] (round trip of a flow)
  real*8 tend_wallclock
  ! optional ends of a run (staged collapse): minimum lapse below alp_stop, central density above rhoc_stop [g/cc]
  real*8 :: alp_stop = 0.0d0, rhoc_stop = 1.0d99
  ! M1: below this density [g/cc] the table emissivity of nu_e, anti-nu_e is used instead of opacity times black body
  real*8 :: M1_emis_table_rho = 0.0d0
  
  real*8 cffac
  real*8 cffac_original
  real*8 tiny

  real*8 t_bounce

  real*8 totalmass
  real*8 binding_energy_total
  real*8 binding_energy_envelope

  ! global energy/mass diagnostics (energy_analysis in analysis.F90), in erg,
  ! Msun, K and g/cm^3. The last five are running values updated every step
  real*8 :: diag_ekin,diag_eth,diag_egrav,diag_enuc
  real*8 :: diag_mni56,diag_mo16,diag_msi28,diag_munb,diag_ekin_unb
  real*8 :: diag_tc_max = 0.0d0, diag_rhoc_max = 0.0d0, diag_t_max = 0.0d0
  real*8 :: diag_mass_out = 0.0d0, diag_ekin_out = 0.0d0

  integer accretion_radii(11)
  real*8 accretion_rates(11)
  real*8 accreted_mass(11)

  real*8 hybridgamma_th
  real*8 hybridgamma1
  real*8 hybridgamma2

  real*8 atmo_rho_abs_min
  real*8 atmo_rho_rel_min
  real*8 atmo_fac

  integer n_cons

  ! flags
  integer eoskey
  integer iorder_hydro
  character*80 hydro_formulation
  character*80 reconstruction_method
  character*80 M1_reconstruction_method

  character*80 flux_type

  character*80 tvd_limiter

  character*80 initial_data

  character*80 gridtype

  logical gravity_active

  logical dynamic_output_control
  logical vs_mass

  integer geometry
  integer ppm_origin_TVD

  logical :: do_leak_ros = .false.
  logical :: do_heating = .false.
  logical :: do_NNBrem = .false.
  logical :: do_hydro = .true.
  ! set by Step around the reconstruct call of the M1 part: M1 only needs the
  ! interface velocities and, for turbulent mixing, pressp/rhop up to
  ! M1_imaxradii, so the interface EOS is reduced to that (reconstruct.F90)
  logical :: reconstruct_for_m1 = .false.
  ! primitive recovery: 'kastaun' (con2prim_grmhd, GR non-rotating only;
  ! threaded, derivative-free) or 'romero' (con2prim_1, all cases). Kastaun
  ! falls back to con2prim_1 for Newtonian or rotating runs.
  character*16 :: con2prim_method = 'kastaun'
  ! set by con2prim: .true. when it also left press/temp/cs2/entropy/... at the
  ! final state (Kastaun), so the eos_full sweeps after it are skipped
  logical :: c2p_state_complete = .false.
  logical :: fake_neutrinos = .false.
  logical :: do_nupress = .false.
  logical :: do_ye_of_rho = .false.
  logical :: do_yeofrhofit = .false.
  logical :: accretion_analysis = .true.
  logical :: bounce = .false.
  logical :: switch1 = .false.
  logical :: switch2 = .false.
  logical :: switch3 = .false.

  integer ishock(1)
  real*8 shock_radius
  real*8 gain_radius
  real*8 pns_radius
  integer igain(1)
  real*8 mgravX,mgrav12
  real*8 mbaryX,mbary12
  real*8 mass_inner_core
  real*8 rXmax,r12max,r11max
  real*8 heat_fac

  !rotation
  logical :: do_rotation = .false.
  logical :: set_omega = .false.
  real*8 omega_c
  real*8 omega_A
  real*8 angular_momentum
  real*8 rotational_energy
  real*8 internal_energy
  real*8,allocatable,save :: ToverW(:)

  !turbulence, nomenclature from Couch et al. 2020
  logical :: do_turbulence = .false. 
  logical :: activate_turbulence = .false.
  logical :: do_compressive_turb = .false.
  logical :: read_v_turb = .false. !this is for restart purposes
  logical :: explosion_reached = .false.
  real*8 :: alpha_turb, tpb_for_turbulence
  real*8,allocatable,save :: omega2_BV(:)
  real*8,allocatable,save :: v_turb(:)
  
  real*8,allocatable,save :: diff_term_eps(:)
  real*8,allocatable,save :: diff_term_ye(:)
  real*8,allocatable,save :: diff_term_K(:)
  ! turbulent diffusion coefficients D = alpha_X * v_turb * Lambda_mix (Couch et al. 2020
  ! eqs. 29-31), at the outer interface of each cell, code units
  real*8,allocatable,save :: D_turb_eps(:)
  real*8,allocatable,save :: D_turb_ye(:)
  real*8,allocatable,save :: D_turb_K(:)

  real*8,allocatable,save :: turb_source(:,:)
  real*8,allocatable,save :: lambda_mlt(:), shear(:), diss(:), buoy(:)
  real*8,parameter :: alpha_turb_e  = 1.0d0/6.0d0
  real*8,parameter :: alpha_turb_ye = 1.0d0/6.0d0
  real*8,parameter :: alpha_turb_K  = 1.0d0/6.0d0
  real*8,parameter :: alpha_turb_nu = 1.0d0/6.0d0

  !testcases variables
  integer :: shocktube_problem

  !M1 scheme stuff
  logical :: do_M1 = .false.
  integer :: M1_prev_phase = 1
  logical :: do_M1_extra_heating = .false.
  real*8  :: M1_heat_fac = 1.0d0

  integer :: v_order
  real*8  :: M1_maxradii
  real*8  :: M1_extractradii
  integer :: M1_imaxradii
  integer :: M1_iextractradii
  integer :: number_species
  integer :: number_species_to_evolve
  integer :: number_groups
  integer :: number_eas
  logical :: include_epannihil_kernels
  logical :: include_nes_kernels
  logical :: include_Ielectron_exp
  logical :: include_Ielectron_imp
  logical :: include_energycoupling_exp
  logical :: include_energycoupling_imp

  character*80 :: M1closure
  integer :: M1_testcase_number
  real*8 :: total_energy_radiated
  real*8 :: total_energy_absorped
  real*8 :: total_net_heating
  real*8 :: total_net_deintdt
  real*8 :: total_mass_gain

  !M1 controls
  integer :: M1_do_backwardfix
  logical :: M1_control_flag = .false.
  real*8 :: M1_phase1phase2_density
  real*8 :: M1_phase2phase3_pbtime
  character*80 M1_phase1_reconstruction
  character*80 M1_phase2_reconstruction
  character*80 M1_phase3_reconstruction
  real*8 :: M1_phase1_cffac
  real*8 :: M1_phase2_cffac
  real*8 :: M1_phase3_cffac
  integer :: M1_phase1_ns
  integer :: M1_phase2_ns
  integer :: M1_phase3_ns
  integer :: M1_phase1_ies_way
  integer :: M1_phase2_ies_way
  integer :: M1_phase3_ies_way
  integer :: M1_phase1_encpl_way 
  integer :: M1_phase2_encpl_way
  integer :: M1_phase3_encpl_way


  ! all evolution variables: 3 timelevels; p suffix: previous timelevels
  ! pp suffix: previous previous timelevel

  ! #######################################################
  ! GR VARIABLES
  logical :: GR = .false.
  logical :: do_effectivepotential = .false.
  real*8,allocatable,save :: phi(:),phii(:),alp(:),X(:),W(:), &
       alpp(:),alpm(:),Xp(:),Xm(:),Wp(:),Wm(:)
  real*8,allocatable,save :: dphidr(:),mgrav(:),mgravi(:)

  ! romero's velocity
  real*8,allocatable,save :: v(:),vm(:),vp(:)
  real*8,allocatable,save :: v_prev(:)
  real*8,allocatable,save :: vphi(:),vphim(:),vphip(:)
  ! added for turbulence
  real*8,allocatable,save :: v_turbp(:),v_turbm(:)
  ! #######################################################

  ! radial coordinate 
  real*8,allocatable,save :: x1(:)
  ! inner interface coordinate
  real*8,allocatable,save :: x1i(:)
  ! density, cell center and at interfaces
  real*8,allocatable,save :: rho(:), rhop(:),rhom(:)
  ! specific internal energy, cell center and at interfaces
  real*8,allocatable,save :: eps(:),epsp(:),epsm(:)
  real*8,allocatable,save :: energy_nu(:)
  real*8,allocatable,save :: mom_nu(:)
  ! mass interior cell center, mass of cell, volume of cell
  real*8,allocatable,save :: mass(:), mass1(:), volume(:)
  ! pressure 
  real*8,allocatable,save :: press(:),pressm(:),pressp(:)
  real*8,allocatable,save :: press_nu(:),dnupdr(:)
  ! speed of sound squared
  real*8,allocatable,save :: cs2(:), cs2m(:), cs2p(:)
  ! temperature 
  real*8,allocatable,save :: temp(:)
  ! entropy 
  real*8,allocatable,save :: entropy(:)
  ! velocity & rotation
  real*8,allocatable,save :: v1(:),v1m(:),v1p(:)
  real*8,allocatable,save :: vphi1(:),vphi1m(:),vphi1p(:)
  real*8,allocatable,save :: omega(:)
  ! ye 
  real*8,allocatable,save :: ye(:),yem(:),yep(:),ye_prev(:)
  real*8,allocatable,save :: dyedt_hydro(:),dyedt_neutrino(:)
  real*8,allocatable,save :: depsdt(:),dyedt(:)
  real*8,allocatable,save :: ynu(:)
  !chemical potential
  real*8,allocatable,save :: nuchem(:),elechem(:)
  !mass fractions
  real*8,allocatable,save :: massfrac_p(:)
  real*8,allocatable,save :: massfrac_n(:)
  real*8,allocatable,save :: massfrac_a(:)
  real*8,allocatable,save :: massfrac_h(:)
  real*8,allocatable,save :: massfrac_abar(:)
  real*8,allocatable,save :: massfrac_zbar(:)

  ! conserved variables
  real*8,allocatable,save :: q(:,:),qm(:,:),qp(:,:)
  real*8,allocatable,save :: qold(:,:)
  real*8,allocatable,save :: q_hat_old(:,:)
  real*8,allocatable,save :: q_hat(:,:)

  !M1 conserved variables and such
  real*8,allocatable,save :: q_M1(:,:,:,:) !energy density, flux,
  !and pressure tensor
  !(for each species and
  !energy)
  real*8,allocatable,save :: q_M1_prev(:,:,:,:) !energy density, flux,
  !and pressure tensor
  !(for each species and
  !energy)
  real*8,allocatable,save :: q_M1p(:,:,:,:,:) !reconstructed, plus
  !interfaces
  real*8,allocatable,save :: q_M1m(:,:,:,:,:) !reconstructed, minus
  !interfaces

  real*8,allocatable,save :: q_M1_extra(:,:,:,:) !extra moments
  !from the closure
  !(P_tt, Q_rrr,
  !Q_ffr, for
  !example)
  real*8,allocatable,save :: q_M1_extrap(:,:,:,:,:) !extra moments
  !reconstructed,
  !plus
  real*8,allocatable,save :: q_M1_extram(:,:,:,:,:) !extra moments
  !reconstructed,
  !minus
  real*8,allocatable,save :: q_M1_old(:,:,:,:) !energy density, flux,
  !and pressure tensor
  !(for each species and
  !energy)
  real*8,allocatable,save :: B_M1(:,:,:,:) !variables used to store
  !explicit parts of IMEX
  !update
  real*8,allocatable,save :: C_M1(:,:,:,:) !variables used to store
  !explicit parts of IMEX
  !update
  real*8,allocatable,save :: D_M1(:,:,:,:) !variables used to store
  !explicit parts of IMEX
  !update
  real*8,allocatable,save :: flux_M1(:,:,:,:) !used to store
  !calculated flux
  !temporarly
  real*8,allocatable,save :: flux_M1_energy(:,:,:,:) !used to store
  !calculated flux
  !temporarly
  real*8,allocatable,save :: flux_M1_scatter(:,:,:,:) !used to store
  !calculated flux
  !temporarly
  real*8,allocatable,save :: q_M1_fluid(:,:,:,:) !energy density, flux,
  !and pressure tensor
  !(for each species and
  !energy)
  real*8,allocatable,save :: eas(:,:,:,:) !emissivity,absorbive
  !crosssection, scattering
  !crosssection (for each
  !species and energy)
  real*8,allocatable,save :: ies(:,:,:,:,:) !inelastic kernals for
  !electron scattering
  !zeroth and first moment
  real*8,allocatable,save :: ies_sourceterm(:,:,:,:) !for keeping
  !track of
  !source term
  !from ies for
  !matter
  real*8,allocatable,save :: epannihil(:,:,:,:,:) !kernals for
  !ep-annihilation zeroth
  !and first moment
  real*8,allocatable,save :: epannihil_sourceterm(:,:,:,:) !for keeping
  !track of
  !source term
  !from epannihil for
  !matter
  real*8,allocatable,save :: M1_matter_source(:,:) !source terms
  !for matter
  !interaction
  real*8,allocatable,save :: M1_moment_to_distro(:) !conversion factor
  real*8,allocatable,save :: M1_moment_to_distro_inverse(:) !inverse conversion factor

  ! metric stuff
  real*8,allocatable,save :: sqrt_gamma(:)

  ! flux differences
  real*8,allocatable,save :: flux_diff(:,:)
  ! gravity sources
  real*8,allocatable,save :: gravsource(:,:)
  ! pressure source terms
  real*8,allocatable,save :: presssource(:,:)
  real*8,allocatable,save :: pressth(:)
  ! cooling source terms
  real*8,allocatable,save :: coolingsource(:,:)
  real*8,allocatable,save :: denergyloss(:)
  !atmosphere
  integer,allocatable,save :: atmo(:)
  ! analysis
  real*8,allocatable,save :: eps_kin(:)
  real*8,allocatable,save :: binding_energy(:)

#ifdef HAVE_BURN
  ! Burning network
  character*256 :: helm_table_name       !Helmholtz EOS table file (read at startup)
  real*8,allocatable,save :: Yion(:,:)   !molar abundances Y=X/A per species per zone, shape (nspec,n1)
  real*8,allocatable,save :: Yionp(:,:),Yionm(:,:)  !reconstructed +/- interface states, shape (nspec,n1)
  real*8 :: T_eos_high = 5.8d9 !K; T >= T_eos_high: nuc_eos only, NSE composition
  real*8 :: T_eos_low = 5.0d9  !K; T <  T_eos_low : Helmholtz only, network composition
                               !   (in between: linear blend of both EOSs, NSE composition)
  ! eos_switch = "T": the T_eos_low/high window above (iron core collapse).
  ! eos_switch = "rho": Helmholtz + network below rho_eos_low at any T, nuc_eos
  !   above rho_eos_high, weight linear in log(rho) in between, no NSE
  !   overwrite (pair instability: O/Si burn at 3-5e9 K far from NSE).
  character*8 :: eos_switch = "T"
  real*8 :: rho_eos_low = 1.0d8   ! g/cm^3
  real*8 :: rho_eos_high = 1.0d9  ! g/cm^3
  ! nse_T_min > 0: above this temperature [K] (eos_switch = "rho": and below
  !   rho_eos_high) the species are set to NSE at the hydro ye (no network), so
  !   the Helmholtz half follows dissociation and the transport ye. With
  !   eos_switch = "T" this extends the NSE species of the window to lower T.
  ! eos_blend_mode: 0 weight linear in log(rho), every quantity blended.
  !   1 same with a quintic smoothstep weight. 2 smoothstep blend of the free
  !   energy, pressure and derivatives consistent with it.
  real*8 :: nse_T_min = 0.0d0
  integer :: eos_blend_mode = 0
  ! burn operator split (Step.F90): network only above burn_T_min, optional
  ! thermal neutrino losses (sneut5), time step limit burn_dt_frac (<=0: off)
  real*8 :: burn_T_min = 1.0d8    ! K
  logical :: do_thermal_nu = .false.
  real*8 :: burn_dt_frac = 0.05d0
  real*8,allocatable,save :: enuc_burn(:)    ! nuclear energy generation [erg/g/s], last step
  real*8,allocatable,save :: enu_thermal(:)  ! thermal neutrino loss [erg/g/s], last step
  real*8,allocatable,save :: enu_weak(:)     ! neutrino loss of the network's weak rates [erg/g/s], last step
  ! volume integrals of the three [erg/s] and their running time integrals [erg]
  real*8 :: lum_nuc = 0.0d0, lum_nu_thermal = 0.0d0, lum_nu_weak = 0.0d0
  real*8 :: energy_nuc = 0.0d0, energy_nu_thermal = 0.0d0, energy_nu_weak = 0.0d0
  logical :: track_free_nucleons = .true. !append inert n, p, Fe54, Fe56 (those the network lacks), see composition.F90
  logical :: do_burn = .true. !.false. freezes the composition (no network, no NSE re-solve): advection only
  ! network below T_eos_low (eos_switch = "T") or below rho_eos_high ("rho").
  ! Unlike do_burn this leaves NSE on: with do_network = .false. (or before
  ! bounce with network_after_bounce) the network composition is only advected.
  logical :: do_network = .true.
  logical :: network_after_bounce = .false. !start the network at bounce (Collapse only)
#endif
  ! (any build with eoskey = 3, with or without HAVE_BURN)
  ! Code convention: rest mass density and eps are per atomic mass unit in the code and in both
  ! EOS: rho = eos_amu n_b, rho (1+eps) = energy density, so eps contains the
  ! atomic mass excesses and can be negative. The
  ! nuc_eos table is rescaled once on load (start.F90), nothing is converted per call.
  ! Convention of the raw nuc_eos table. It is not stored in the file and
  ! differs between tables, so mref and has_me must be given in the input:
  !   LS220 (stellarcollapse): eos_table_mref = 939.56542 (neutron), eos_table_has_me = 1
  !   Hempel SFHo:             eos_table_mref = 931.49410242 (amu),  eos_table_has_me = 0
  ! The electron rest mass is INCLUDED in eps (added to a table without it), so
  ! that electron captures conserve energy: d(eps) = -E_nu.
  real*8 :: eos_table_mb = eos_amu     ! MeV, baryon mass in the table's density (CompOSE: 939.56542)
  real*8 :: eos_table_mref = 0.0d0     ! MeV, mass the table's energy is measured from
  logical :: eos_table_has_me = .true. ! table energy includes the electron rest mass

  ! constants
  real*8,parameter :: pi = 3.14159265358979d0
  real*8,parameter :: pi4 = 12.5663706143592d0
  ! physical constants come from physconst.F90 (use statement at the top), the
  ! unit factors for G = c = Msun = 1 are derived from them
  real*8,parameter :: mass_gf = 1.0d0/msun_cgs
  real*8,parameter :: length_gf = clite**2/(ggrav*msun_cgs)
  real*8,parameter :: time_gf = clite**3/(ggrav*msun_cgs)
  real*8,parameter :: rho_gf = mass_gf/length_gf**3
  real*8,parameter :: eps_gf = 1.0d0/clite**2
  real*8,parameter :: press_gf = rho_gf*eps_gf
  real*8,parameter :: energy_gf = mass_gf*eps_gf
  real*8,parameter :: lum_gf = energy_gf/time_gf

  real*8,parameter :: erg_to_mev = 1.0d0/mev_to_erg
  real*8,parameter :: massn_cgs = 1.674927211d-24  ! leakage only, not in the common set
  real*8,parameter :: hbarc_mevcm = hbarc_mevfm*1.0d-13

  real*8,parameter :: nulib_emissivity_gf = energy_gf/(length_gf**3*time_gf)
  real*8,parameter :: nulib_opacity_gf = 1.0d0/length_gf
  real*8,parameter :: nulib_energy_gf = mev_to_erg*energy_gf
  real*8,parameter :: nulib_kernel_gf = length_gf**3/time_gf

  real*8,parameter :: twothirds = 2.0d0/3.0d0
  real*8,parameter :: onethird = 1.0d0/3.0d0

end module GR1D_module

! -*-f90-*-
subroutine SetTimeStep
  
  use GR1D_module
  implicit none

  real*8 sound,dtnew
#ifdef HAVE_BURN
  real*8 e_off,eps_th,edot
#endif
  real*8 dtburn
  integer keytemp,eosflag,keyerr
  integer i
  logical nan,inf
  logical ghosts_only
  logical, save :: first_call = .true.
  
  if (GR) then
     call findnaninf(v,n1,nan,inf)
  else
     call findnaninf(v1,n1,nan,inf)
  endif
  
  if(nan) stop "NaNs found :-/"
    
  if (initial_data.eq."M1test".and.M1_testcase_number.gt.9) then
     stop "make sure dt works with grid"
     return
  endif

  ! sets time step
  ! Note: so far only cfl-stability conditions is implemented
  ! Other conditions may be added
  ! get the speed of sound from the eos (zones are independent: threaded).
  ! With M1 the time step does not use cs2 (sound = c below), and the
  ! interior cs2 was already set at the final state of the previous step by
  ! the eos_full sweep in M1_conservativeupdate; only the ghost zones (read by
  ! ppm_steepen) need it then.  The first call does every zone (a restart
  ! reads cs2).
  if (restart_had_cs2) first_call = .false.
  ghosts_only = do_M1 .and. do_hydro .and. .not.do_ye_of_rho .and. .not.first_call
  first_call = .false.
  !$omp parallel do schedule(dynamic,8) private(keytemp,eosflag,keyerr)
  do i=1,n1
     if (ghosts_only .and. i.gt.ghosts1 .and. i.le.n1-ghosts1) cycle
     keytemp = 0 ! not coming in with temperature (that would reset the energy), needs to be zero for the hybrid/poly/ideal EOS
     eosflag = 6 ! we want cs2 to be reset
     keyerr = 0
     call eos(i,rho(i),temp(i),ye(i),eps(i),cs2(i), &
          keytemp,keyerr,eosflag,eoskey,eos_rf_prec)
     if(keyerr.ne.0) then
        stop "problem in eos: cs2 at SetTimeStep"
     endif
  enddo
  !$omp end parallel do
  dtp = dt

  dtnew = max(1.0d0*time_gf,dt_max*time_gf)
  do i=ghosts1+1, n1-ghosts1
     if (do_M1) then
        sound = 1.0d0
     else
        sound = sqrt(cs2(i))
     endif
     if (GR) then 
        if(.not.do_rotation) then
           dtnew = min(dtnew,  (x1(i+1)-x1(i)) /  & 
                max(abs(v(i) + sound),abs(v(i) - sound)))
        else 
           dtnew = min(dtnew,  (x1(i+1)-x1(i)) /  & 
                max(max(abs(v(i) + sound),abs(v(i) - sound)),&
                max(abs(vphi(i)+sound),abs(vphi(i)-sound))))
        endif
     else
        if(.not.do_rotation) then
           dtnew = min(dtnew,  (x1(i+1)-x1(i)) /  & 
                max(abs(v1(i) + sound),abs(v1(i) - sound)))
        else
           dtnew = min(dtnew,  (x1(i+1)-x1(i)) /  & 
                max(max(abs(v1(i) + sound),abs(v1(i) - sound)),&
                max(abs(vphi1(i)+sound),abs(vphi1(i)-sound))))
        endif
        
     endif
  enddo

  ! burn limiter: nuclear heating minus thermal and weak neutrino cooling (rates of
  ! the previous step) may change the thermal energy, eps without the
  ! mass-excess offset, by at most burn_dt_frac per step.  dt may drop at
  ! once; growth stays limited to 5% per step below.
  dtburn = huge(1.0d0)
#ifdef HAVE_BURN
  if (burn_dt_frac.gt.0.0d0 .and. eoskey.eq.3) then
     do i=ghosts1+1, n1-ghosts1
        edot = abs(enuc_burn(i) - enu_thermal(i) - enu_weak(i))
        if (edot.gt.0.0d0) then
           call get_energy_offset(Yion(:,i), e_off)
           eps_th = eps(i)/eps_gf - e_off
           if (eps_th.gt.0.0d0) dtburn = min(dtburn, burn_dt_frac*eps_th/edot*time_gf)
        endif
     enddo
  endif
#endif

  ! if not adaptive, set time step dt
  dt = min(dt_reduction_factor*cffac*dtnew,1.05d0*dtp,dtburn)
  
  if (dtnew.eq.dt_max*time_gf) then
     dt_max = 1.01*dt_max
  endif

end subroutine SetTimeStep

subroutine handle_output
  
  use timers
  use GR1D_module
#ifdef HAVE_HDF5_OUTPUT
  use hdf5_output_utils
#else
#endif
  implicit none

  real*8 t_now

  call GetThisTime(t_now)
  
  if(dynamic_output_control) then
     call output_control
  endif
  if(mod(nt,ntinfo).eq. 0) then
     call outinfo
  endif
  
  if (nt.ge.ntmax) then
     write(*,*) "Done! :-) ntmax reached"
#ifdef HAVE_HDF5_OUTPUT
        call output_all_HDF5(1)  ! Grid output - opens/closes files for each variable
        call output_all_HDF5(2)
#else
        call output_all(1)  ! Grid output - opens/closes files for each variable
        call output_all(2)
#endif
     call restart_output_h5
     call PrintTimers()
     stop
  endif
  
  if (time.ge.tend .or. minval(alp(ghosts1+1:n1-ghosts1)).lt.alp_stop .or. rho(ghosts1+1)/rho_gf.gt.rhoc_stop) then
     write(*,*) "Done! :-) tend, alp_stop or rhoc_stop reached", time, minval(alp(ghosts1+1:n1-ghosts1)), rho(ghosts1+1)/rho_gf
#ifdef HAVE_HDF5_OUTPUT
        call output_all_HDF5(1)  ! Grid output - opens/closes files for each variable
        call output_all_HDF5(2)
#else
        call output_all(1)  ! Grid output - opens/closes files for each variable
        call output_all(2)
#endif
     call restart_output_h5
     call PrintTimers()
     open(unit=666,file=trim(adjustl(outdir))//"/done",status="unknown")
     write(666,*) 1
     close(666)
     stop
  endif

  if ( (t_now - t_start) .ge. tend_wallclock ) then
    write(*,*) t_now, t_start, tend_wallclock
    write(*,*) "Done! :-) wallclock limit reached"
#ifdef HAVE_HDF5_OUTPUT
        call output_all_HDF5(1)  ! Grid output - opens/closes files for each variable
        call output_all_HDF5(2)
#else
        call output_all(1)  ! Grid output - opens/closes files for each variable
        call output_all(2)
#endif
    call PrintTimers()
    call restart_output_h5
    stop
  endif

  !!   Output/Checking
  if ( mod(nt,ntout) .eq. 0 .and. ntout.ne.-1) OutputFlag = .true.
  
  if ( mod(nt,ntout_restart) .eq. 0 .and. &
       ntout_restart.ne.-1) OutputFlagRestart = .true.
  
  if ( mod(nt,ntout_scalar).eq.0 .and. ntout_scalar.ne.-1) &
       OutputFlagScalar = .true.
  
  if ( time.ge.tdump) then
     tdump=tdump+dtout
     OutputFlag = .true.
  endif
  
  if ( time.ge.tdump_restart) then
     OutputFlagRestart = .true.
  endif
  
  if ( time.ge.tdump_scalar) then
     tdump_scalar=tdump_scalar+dtout_scalar
     OutputFlagScalar = .true.
  endif
  
  if(nt.eq.0) then
     OutputFlag = .true.
     OutputFlagScalar = .true.
  endif
  
  if (OutputFlag) then
#ifdef HAVE_HDF5_OUTPUT
        call output_all_HDF5(1)  ! Grid output - opens/closes files for each variable
#else
        call output_all(1)  ! Grid output - opens/closes files for each variable
#endif
     call output_timers
     OutputFlag = .false.
  endif
  
  if (OutputFlagRestart) then
     call restart_output_h5
     tdump_restart=tdump_restart+dtout_restart
     OutputFlagRestart = .false.
  endif
  
  if (OutputFlagScalar) then
#ifdef HAVE_HDF5_OUTPUT
        call output_all_HDF5(2)
#else
        call output_all(2)
#endif
    OutputFlagScalar = .false.
  endif

  if (t_flip.ge.0.0d0 .and. (time+dt/time_gf).gt.t_flip) dt = max(t_flip-time, 1.0d-12*t_flip)*time_gf
  if ((time+dt/time_gf).gt.tend) then
    dt = (tend-time)*time_gf
  endif
    
end subroutine handle_output

subroutine postStep_analysis
  
  use GR1D_module
  implicit none

  integer i
  real*8 vout,dmout
  
  if (initial_data.eq."Collapse".or.initial_data.eq."Collapse_inflow") then
     call get_shock_radius
     call mass_analysis    
     call get_binding_energy
     if (do_rotation) then
        call rotation_analysis
     endif
     if (M1_control_flag) then
        call M1_control
     endif
  endif
  
  nt=nt+1
  time = time+dt/time_gf
  time_c = time_c + dt/time_gf*alp(ghosts1+1)
  if (GR) then
     v_prev = v
  else
     v_prev = v1
  endif
  ye_prev = ye

  !fill mass fractions
#if HAVE_NUC_EOS
  if (eoskey.eq.3) call fill_massfractions
#endif

  ! running diagnostics (written with the scalars, see energy_analysis)
  call update_maxima
  ! ponytail: outflow from the cell-centred state of the last interior zone,
  ! first order in time, not the HLLE boundary flux. Accumulate that flux in
  ! flux_differences_hlle (with the RK weights) if this has to close exactly.
  i = n1-ghosts1
  if (atmo(i).eq.0) then
     if (GR) then
        vout = v(i)
     else
        vout = v1(i)
     endif
     if (vout.gt.0.0d0) then
        dmout = 4.0d0*pi*x1(i)**2*rho(i)*vout*dt
        diag_mass_out = diag_mass_out + dmout   ! code mass unit is Msun
        diag_ekin_out = diag_ekin_out + 0.5d0*dmout*vout**2/energy_gf
     endif
  endif

end subroutine postStep_analysis

subroutine PrintTimers

  use GR1D_module
  use timers

  real*8 :: tfinal, total_M1

  CALL GetThisTime(tfinal)
  timer_code = tfinal - timer_code

  total_M1   = timer_M1_exp + timer_M1_imp + timer_M1_clo + timer_M1_rec + timer_M1_eas

  print *, '----------------- Timer Summary -----------------'
  print '(A,F16.4)', 'Total code time        = ', timer_code
  print '(A,F16.4)', 'Total step time        = ', timer_step
  print '(A,F16.4)', '  M1 (explicit)        = ', timer_M1_exp
  print '(A,F16.4)', '  M1 (implicit)        = ', timer_M1_imp
  print '(A,F16.4)', '  M1 (closure)         = ', timer_M1_clo
  print '(A,F16.4)', '  M1 (reconstruction)  = ', timer_M1_rec
  print '(A,F16.4)', '  M1 (updateeas)       = ', timer_M1_eas
  print '(A,F16.4)', '  M1 (cons. update)    = ', timer_M1cons
  print '(A,F16.4)', '  M1 (neutrinos only)  = ', total_M1
  print '(A,F16.4)', '  M1                   = ', timer_M1
  print '(A,F16.4)', '  Hydro                = ', timer_hydro
  print '(A,F16.4)', '  con2prim             = ', timer_c2p
  print '(A,F16.4)', '  con2GR               = ', timer_c2GR
  print '(A,F16.4)', '  burn                 = ', timer_burn
  print '(A,F16.4)', '  nse/burn             = ', timer_nse/timer_burn
  print *
  print '(A,F6.2)',  'Fraction Neutrinos     = ', total_M1 / timer_step
  print '(A,F6.2)',  'Fraction Hydro         = ', timer_hydro / timer_step
  print '(A,F6.2)',  'Fraction Burn          = ', timer_burn / timer_step
  print *, '-------------------------------------------------'

end subroutine PrintTimers

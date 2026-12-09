! -*-f90-*-
subroutine Step(dts)

  use timers
  use GR1D_module
  use ye_of_rho
  use nulibtable
#if HAVE_LEAK_ROS
  use leakage_rosswog
#endif
#ifdef HAVE_BURN
  use burn, only: burn_substep
  use nse, only: nse_solve
  use sneut_module, only: sneut5
  use composition, only: nspec_net, nspec, aion, zion
#endif
  implicit none
  
  real*8 dts !time step that is passed in

  real*8 beta_rk,alpha_rk,cooling_rk_1,cooling_rk_2

  integer rkindex,i,m,gi,j,k
  integer(kind=4) :: eosflag,keyerr,keytemp
  real*8 eosdummy(15)
  
  logical nan,inf,burn_converged,nse_regime
#ifdef HAVE_BURN
  real*8 T_kelvin, dtau_s, e_off_old, e_off_new, e_nu, eps_th, snu, abar, zbar, w_tab, dwdt
  integer nse_ierr, nsub, it_nse
  real*8 tn_a, tn_b, g_a, g_b, tn_new, g_new, tn_e
  ! T >= T_eos_high: re-solve NSE only when |ye - sum Z_i Y_i| exceeds this
  real*8, parameter :: nse_ye_tol = 1.0d-3
#endif

  !M1 stuff
  real*8 implicit_factor

  real*8 t1, t2, t3, t4

  CALL GetThisTime(t1)

  ! Is it time to turn on turbulence?
  if (do_turbulence) then
     if (tpb_for_turbulence .lt. 0.0d0) then
        activate_turbulence = .true.
     else if (bounce) then
        if (time .gt. t_bounce + tpb_for_turbulence) then
           activate_turbulence = .true.
        else 
           activate_turbulence = .false.  
        endif
     else 
        activate_turbulence = .false.
     endif
  endif

  !If the shock reaches the outer boundary you can safely assume that the SN exploded
  if ( (shock_radius .ge. x1(n1-ghosts1-1)) .or. &
       (shock_radius/length_gf .ge. 15000.0d5) .and. .not. explosion_reached) then
     write(*,*) "Explosion! :-)"
     open(unit=666,file=trim(adjustl(outdir))//"/explosion",status="unknown")
     write(666,*) 1
     close(666)
     explosion_reached = .true.
  endif

  !calculate v_turb for this time step
  if (activate_turbulence) then
     call Brunt_Vaisala(dts)
  endif

  ! Limit eos variables, very drastic approach
  call ApplyEOS_limits_everywhere

  !set up conserved variables
  call prim2con

  !GR, do not need sqrt_gamma
  if (GR) then
     q_hat(:,:) = q(:,:)
     q_hat_old(:,:) = q(:,:)
  else
     qold(:,:) = q(:,:)
     do m=1,n_cons
        q_hat(:,m) = sqrt_gamma(:) * q(:,m)
     enddo
     q_hat_old(:,:) = q_hat(:,:)
  endif

  if(iorder_hydro.eq.2) then
     alpha_rk = 2.0d0
     beta_rk = 1.0d0
     cooling_rk_1 = 0.5d0
     cooling_rk_2 = 0.5d0
  else if(iorder_hydro.eq.3) then
     alpha_rk = 4.0d0
     beta_rk = 3.0d0
     cooling_rk_1 = 0.25d0
     cooling_rk_2 = 1.0d0/12.0d0
  else
     alpha_rk = 1.0d0
     beta_rk = 1.0d0
     cooling_rk_1 = 1.0d0
     cooling_rk_2 = 0.0d0 !not used
  endif

  denergyloss(:) = 0.0d0

  if(.not.do_hydro) goto 123

  do rkindex=1,iorder_hydro

     rkstep = rkindex

     gravsource(:,:) = 0.0d0
     flux_diff(:,:) = 0.0d0
     coolingsource(:,:) = 0.0d0
     presssource(:,:) = 0.0d0

     call reconstruct

     call boundaries(0,0)

     if (activate_turbulence) then
        turb_source(:,:) = 0.0d0
        call turb_diff_terms
        call turbulence_sources
     endif
     
     if(flux_type .eq. "HLLE") then
        call flux_differences_hlle
     else
        stop "Sorry. Don't have the Riemann solver you want..."
     endif

     if(gravity_active.and.(geometry.eq.2)) then
       call gravity
     endif

     if(hydro_formulation.eq."conservative_p_source".and.(geometry.eq.2)) then
        call press_sources 
     endif
  
     if (GR.and.gravity_active) then
        if (do_nupress) then
           call nu_press_sources
        endif
     endif

#if HAVE_LEAK_ROS
     if (do_leak_ros.and.bounce) then
        call leak_rosswog
     endif
#endif

     if (rkindex .eq. 1 ) then
        do i=ghosts1,n1-1
           
           ! rho,D
           q_hat(i,1) = q_hat_old(i,1) + dts * ( - flux_diff(i,1) )
           
           ! rho*v, S
           q_hat(i,2) = q_hat_old(i,2) + dts * ( - flux_diff(i,2) &
                + gravsource(i,2) + presssource(i,2) + &
                coolingsource(i,2))
           
           ! energy, tau
           q_hat(i,3) = q_hat_old(i,3) + dts * ( - flux_diff(i,3) &
                + gravsource(i,3) + presssource(i,3) + &
                coolingsource(i,3))
           denergyloss(i) = cooling_rk_1*coolingsource(i,3)*dts
           
           ! ye
           q_hat(i,4) = q_hat_old(i,4) + dts * ( - flux_diff(i,4) &
                + coolingsource(i,4))

#ifdef HAVE_BURN
           ! nuclear species: pure advection (burn is an operator-split source)
           do k=1,nspec
              q_hat(i,6+k) = q_hat_old(i,6+k) + dts * ( - flux_diff(i,6+k) )
           enddo
#endif

        enddo

        if(do_rotation) then
           do i=ghosts1,n1-1
              q_hat(i,5) = q_hat_old(i,5) + dts * ( - flux_diff(i,5) &
                   + presssource(i,5) )
           enddo
        endif

        if(activate_turbulence) then
           do i=ghosts1,n1-1
              ! add source of turbulent energy to eps
              q_hat(i,3) = q_hat(i,3) + dts * turb_source(i,3)
                  q_hat(i,6) = q_hat_old(i,6) + dts * ( - flux_diff(i,6) &
                        + turb_source(i,6))
				  ! Sometimes v_turb**2 can become negative, which is not physical	
                  if (q_hat(i,6) .lt. 0.d0) then
                      q_hat(i,6) = 0.0d0
                  endif
           enddo
        endif
        
     elseif (rkindex .eq. 2 ) then
        do i=ghosts1,n1-1
           q_hat(i,1) = ( beta_rk * q_hat_old(i,1) + q_hat(i,1)  &
                + dts * ( - flux_diff(i,1) ) ) / alpha_rk
           
           q_hat(i,2) = ( beta_rk * q_hat_old(i,2) + q_hat(i,2)  &
                + dts * ( - flux_diff(i,2)    &
                + gravsource(i,2) & 
                + presssource(i,2) + coolingsource(i,2)) ) / alpha_rk
           
           q_hat(i,3) = ( beta_rk * q_hat_old(i,3) + q_hat(i,3)  &
                + dts * ( - flux_diff(i,3)    &
                + gravsource(i,3) + presssource(i,3) + &
                coolingsource(i,3) ) ) / alpha_rk
           denergyloss(i) = denergyloss(i) + cooling_rk_2 * &
                coolingsource(i,3)*dts
           
           q_hat(i,4) = ( beta_rk * q_hat_old(i,4)           &
                + q_hat(i,4)                            &
                + dts * ( - flux_diff(i,4)    &
                + coolingsource(i,4) ) ) / alpha_rk

#ifdef HAVE_BURN
           do k=1,nspec
              q_hat(i,6+k) = ( beta_rk * q_hat_old(i,6+k)  &
                   + q_hat(i,6+k)                          &
                   + dts * ( - flux_diff(i,6+k) ) ) / alpha_rk
           enddo
#endif

        enddo

        if(do_rotation) then
           do i=ghosts1,n1-1
              q_hat(i,5) = ( beta_rk * q_hat_old(i,5)           &
                   + q_hat(i,5)                            &
                   + dts * ( - flux_diff(i,5)    &
                   + presssource(i,5) ) ) / alpha_rk
           enddo
        endif

        if(activate_turbulence) then
           do i=ghosts1,n1-1
              q_hat(i,3) = q_hat(i,3) + dts            &
                   * turb_source(i,3) / alpha_rk              
                  q_hat(i,6) = (beta_rk * q_hat_old(i,6) + q_hat(i,6) &
                       + dts * (- flux_diff(i,6) + turb_source(i,6)))/alpha_rk
				  ! Sometimes v_turb**2 can become negative, which is not physical	
                  if (q_hat(i,6) .lt. 0.d0) then
                      q_hat(i,6) = 0.0d0
                  endif
           enddo
        endif 
       
     elseif (rkindex .eq. 3) then
        do i=ghosts1,n1-1
           q_hat(i,1) = ( q_hat_old(i,1) + 2.0d0*q_hat(i,1)  &
                + 2.0d0*dts * ( - flux_diff(i,1)) ) / 3.0d0
           
           q_hat(i,2) = ( q_hat_old(i,2) + 2.0d0*q_hat(i,2)  &
                + 2.0d0*dts * ( - flux_diff(i,2)    &
                + gravsource(i,2) & 
                + presssource(i,2) + coolingsource(i,2)) ) / 3.0d0
           
           q_hat(i,3) = ( q_hat_old(i,3) + 2.0d0*q_hat(i,3)  &
                + 2.0d0*dts * ( - flux_diff(i,3)    &
                + gravsource(i,3) + presssource(i,3) + &
                coolingsource(i,3) ) ) / 3.0d0
           denergyloss(i) = denergyloss(i) + 2.0d0/3.0d0 * &
                coolingsource(i,3)*dts
           
           q_hat(i,4) = ( q_hat_old(i,4) + 2.0d0*q_hat(i,4)  &
                + 2.0d0*dts * ( - flux_diff(i,4)    &
                + coolingsource(i,4) ) ) / 3.0d0

#ifdef HAVE_BURN
           do k=1,nspec
              q_hat(i,6+k) = ( q_hat_old(i,6+k) + 2.0d0*q_hat(i,6+k)  &
                   + 2.0d0*dts * ( - flux_diff(i,6+k) ) ) / 3.0d0
           enddo
#endif
        enddo

        if(do_rotation) then
           do i=ghosts1,n1-1
              q_hat(i,5) = ( q_hat_old(i,5) + 2.0d0*q_hat(i,5)  &
                   + 2.0d0*dts * ( - flux_diff(i,5)    &
                   + presssource(i,5) ) ) / 3.0d0
           enddo
        endif
        
        if(activate_turbulence) then
           do i=ghosts1,n1-1
              q_hat(i,3) = q_hat(i,3) + 2.0d0 * dts  &
                   * turb_source(i,3) / 3.0d0
                  q_hat(i,6) = (q_hat_old(i,6) + 2.0d0*q_hat(i,6) &
                       + 2.0d0*dts*( - flux_diff(i,6) &
                       + turb_source(i,6)))/3.0d0
				  ! Sometimes v_turb**2 can become negative, which is not physical	
                  if (q_hat(i,6) .lt. 0.d0) then
                      q_hat(i,6) = 0.0d0
                  endif
           enddo
        endif 
     else 
        stop 'Only iorder_hydro = 1, 2, and 3 implemented!'
     endif
     
     do m=1,n_cons
        if (GR) then
           q(:,m) = q_hat(:,m)
	   else 
           q(:,m) = q_hat(:,m) / sqrt_gamma(:)
        endif
     enddo

     if (GR.and.gravity_active) then
        !find mgrav & X
        call con2GR
     endif

     !reconstruct primitives
     call con2prim

     ! Limit eos variables, very drastic approach
     call ApplyEOS_limits_everywhere

     ! eos update, eps fixed, find temp,entropy,cs2 etc. (zones independent:
     ! threaded). Not needed after the Kastaun con2prim, which already left
     ! the zones at their final EOS state.
     if (.not.c2p_state_complete) then
     !$omp parallel do schedule(dynamic,8) private(keyerr,keytemp,eosdummy)
     do i=ghosts1+1,n1-ghosts1
        keyerr = 0
        keytemp = 0
        call eos_full(i,rho(i),temp(i),ye(i),eps(i),press(i),pressth(i), &
             entropy(i), &
             cs2(i), &
             eosdummy(2),&
             eosdummy(3),eosdummy(4),eosdummy(5),eosdummy(6), &
             eosdummy(7),eosdummy(8),eosdummy(9),eosdummy(10), &
             eosdummy(11),eosdummy(12),eosdummy(13),nuchem(i), &
             keytemp,keyerr,eoskey,eos_rf_prec)

        if(keyerr.ne.0) then
           ! -> Issues with the EOS, this can happen around bounce
           !    and is due to very large temperature gradients
           !    in the bouncing inner core in adiabatic collapse
           !    for which the EOS was not really designed. The
           !    problems seen here should not show up for leakage/ye_of_rho
           !    runs.
           write(6,*) "############################################"
           write(6,*) "EOS PROBLEM in Step:"
           write(6,*) "timestep number: ",nt
           write(6,"(i4,1P10E15.6)") i,x1(i),rho(i)/rho_gf,temp(i),eps(i)/eps_gf,ye(i)
           write(6,*) "keyerr: ",keyerr
           call flush(6)
           stop "EOS problem in Step"
        endif
     enddo
     !$omp end parallel do
     endif
     
     !GR gravity updates that rely on primitive variables
     if (GR.and.gravity_active) then
        call GR_alp
        call GR_boundaries
     elseif (GR) then
        if (geometry.eq.2) then
           !GR Sedov, reflective boundaries on inside
           call GR_boundaries
        else 
           !planer, shocktube
           gi = 0
           do i=ghosts1,1,-1
              gi=gi+1
              v(i) = 0.0d0
              vp(i) = 0.0d0
              vm(i) = 0.0d0   
              W(i) = 1.0d0
           enddo
           do i=n1-ghosts1,n1
              gi=n1-ghosts1-1
              v(i) = v(gi)
              W(i) = W(gi)
           enddo
        endif
     endif

     call mass_interior

     if (do_nupress) then
        call neutrino_pressure
     endif

    call boundaries(0,0)
    
 enddo

123 continue

 ! Limit eos variables, very drastic approach
 call ApplyEOS_limits_everywhere

 CALL GetThisTime(t2)
 timer_hydro = timer_hydro + (t2 - t1)

 !do operator split here
 !BURN
 CALL GetThisTime(t1)
#ifdef HAVE_BURN
  ! Composition by temperature regime for eos_switch = "T" (Cheong & Fryer 2026, Sec. 2.2.1):
  !   T >= T_eos_high             : NSE.  The EOS is pure nuc_eos here and ignores Yion,
  !                                 so the composition only has to stay Ye-consistent for
  !                                 when the zone cools: re-solved when the advected ye
  !                                 drifts from sum Z_i Y_i by more than nse_ye_tol.
  !   T_eos_low <= T < T_eos_high : NSE at the hydro ye, every step (it feeds the Helmholtz
  !                                 side of the blended EOS), T and species solved together
  !                                 at fixed eps.
  !   T < T_eos_low               : network (NSE as in the window above nse_T_min > 0).
  ! Who owns ye: where the table has any weight (w > 0), the hydro ye (neutrinos
  ! change it, NSE is solved at it).  Where w = 0 the stellar EOS only sees Yion, and
  ! ye = sum Z_i Y_i.
  ! do_burn = .false. freezes the composition (no NSE re-solve, no network).
  ! do_network = .false. switches off only the network; network_after_bounce
  ! starts it at bounce.  NSE runs in both cases.
  ! Zones are independent (NSE, network and composition write no shared
  ! state): threaded.  timer_nse sums the time of all threads.
  enuc_burn(:) = 0.0d0
  enu_thermal(:) = 0.0d0
  enu_weak(:) = 0.0d0
  !$omp parallel do schedule(dynamic,4) reduction(+:timer_nse) &
  !$omp private(T_kelvin,nse_regime,nse_ierr,burn_converged,t2,t3,dtau_s,e_off_old, &
  !$omp e_off_new,e_nu,eps_th,snu,abar,zbar,w_tab,dwdt,nsub,it_nse,tn_a,tn_b,g_a,g_b, &
  !$omp tn_new,g_new,tn_e,keyerr,keytemp,eosdummy)
  do i=ghosts1+1,n1-ghosts1
     T_kelvin = temp(i)*temp_mev_to_kelvin
     ! eos_switch = "rho": no NSE.  Above rho_eos_high the EOS is pure nuc_eos and
     ! ignores Yion; below it the network runs at any T (pair instability: O/Si
     ! burn at 3-5e9 K far from NSE).
     if (eos_switch .eq. 'rho') then
        if (rho(i)/rho_gf .ge. rho_eos_high) cycle
        nse_regime = .false.
     else
        nse_regime = (T_kelvin .ge. T_eos_low)
     endif
     if (nse_regime .and. T_kelvin .ge. T_eos_high) then
        ! pure table (w = 1): the species do not enter the EOS, they only have to stay
        ! Ye-consistent for when the zone cools
        if (do_burn .and. abs(ye(i) - sum(zion*Yion(:,i))) .gt. nse_ye_tol) then
           CALL GetThisTime(t2)
           call nse_solve(rho(i) / rho_gf, T_kelvin, ye(i), Yion(:,i), nse_ierr)
           CALL GetThisTime(t3)
           timer_nse = timer_nse + (t3 - t2)
           if (nse_ierr .ne. 0) then
              write(*,*) "nse_solve not converged at zone", i
              write(*,*) rho(i) / rho_gf, T_kelvin, ye(i)
              stop "Aborting!"
           endif
        endif
     else if (nse_regime .or. (nse_T_min .gt. 0.0d0 .and. T_kelvin .ge. nse_T_min)) then
        ! NSE composition at the hydro ye instead of the network (eos_switch = "T": the blend
        ! window, both switches: above nse_T_min). eps is fixed, so T is the root of
        ! g(T) = e(T, Y_nse(T)) - eps, which rises with T. Bracket from the current T, then
        ! regula falsi (Illinois). NSE at the T of the previous step instead makes T jump
        ! from step to step where the composition carries most of the heat capacity
        ! (eos_crosscheck/infall).
        if (atmo(i) .ne. 0 .or. .not. do_burn) cycle
        CALL GetThisTime(t2)
        tn_a = temp(i); g_a = 0.0d0; tn_b = tn_a; g_b = 0.0d0
        do it_nse = 1, 300
           if (it_nse .eq. 1) then
              tn_new = tn_a
           else if (g_a*g_b .ge. 0.0d0) then                 ! not bracketed yet: step on
              tn_new = tn_a*merge(1.0d0/1.05d0, 1.05d0, g_a .gt. 0.0d0)
           else
              tn_new = (tn_a*g_b - tn_b*g_a)/(g_b - g_a)
           endif
           call nse_solve(rho(i)/rho_gf, tn_new*temp_mev_to_kelvin, ye(i), Yion(:,i), nse_ierr)
           if (nse_ierr .ne. 0) then
              write(*,*) "nse_solve not converged at zone", i, rho(i)/rho_gf, tn_new, ye(i)
              stop "Aborting!"
           endif
           keyerr = 0
           keytemp = 1
           temp(i) = tn_new
           call eos_full(i,rho(i),temp(i),ye(i),tn_e,press(i),pressth(i), &
                entropy(i),cs2(i),eosdummy(2),&
                eosdummy(3),eosdummy(4),eosdummy(5),eosdummy(6), &
                eosdummy(7),eosdummy(8),eosdummy(9),eosdummy(10), &
                eosdummy(11),eosdummy(12),eosdummy(13),nuchem(i), &
                keytemp,keyerr,eoskey,eos_rf_prec)
           if (keyerr .ne. 0) stop "EOS problem in the NSE composition update"
           g_new = tn_e - eps(i)
           if (it_nse .eq. 1 .or. g_a*g_b .ge. 0.0d0) then
              tn_b = tn_a; g_b = g_a; tn_a = tn_new; g_a = g_new
              if (it_nse .eq. 1) g_b = g_a
           else if (g_new*g_a .lt. 0.0d0) then
              tn_b = tn_a; g_b = g_a; tn_a = tn_new; g_a = g_new
           else
              tn_a = tn_new; g_a = g_new; g_b = 0.5d0*g_b
           endif
           if (g_a .eq. 0.0d0 .or. (g_a*g_b .lt. 0.0d0 .and. abs(tn_a - tn_b) .lt. 1.0d-10*tn_a)) exit
        enddo
        if (it_nse .gt. 300) then
           write(*,*) "NSE temperature not converged at zone", i, rho(i)/rho_gf, tn_a, tn_b, g_a, g_b
           stop "Aborting!"
        endif
        ! Yion and temp(i) are the last evaluation at tn_a. Outputs at the given eps
        keyerr = 0
        keytemp = 0
        call eos_full(i,rho(i),temp(i),ye(i),eps(i),press(i),pressth(i), &
                entropy(i),cs2(i),eosdummy(2),&
                eosdummy(3),eosdummy(4),eosdummy(5),eosdummy(6), &
                eosdummy(7),eosdummy(8),eosdummy(9),eosdummy(10), &
                eosdummy(11),eosdummy(12),eosdummy(13),nuchem(i), &
                keytemp,keyerr,eoskey,eos_rf_prec)
        if (keyerr .ne. 0) stop "EOS problem after the NSE composition update"
        CALL GetThisTime(t3)
        timer_nse = timer_nse + (t3 - t2)
        T_kelvin = temp(i)*temp_mev_to_kelvin
        ! Thermal neutrino losses of the Helmholtz share of the zone. The transport acts on the table
        ! share w only (M1_updateeas), so without this the window loses the share 1 - w of its cooling.
        if (eos_switch .eq. 'T' .and. do_thermal_nu) then
           call composite_weight(rho(i)/rho_gf, temp(i), w_tab, dwdt)
           dtau_s = dts/time_gf
           if (GR) dtau_s = alp(i)*dtau_s
           abar = 1.0d0/sum(Yion(:,i))
           zbar = abar*sum(zion*Yion(:,i))
           call sneut5(T_kelvin, rho(i)/rho_gf, abar, zbar, snu)
           call get_energy_offset(Yion(:,i), e_off_new)
           eps_th = eps(i)/eps_gf - e_off_new
           enu_thermal(i) = (1.0d0 - w_tab)*max(0.0d0, min(snu, 0.1d0*eps_th/dtau_s))
           eps(i) = eps(i) - enu_thermal(i)*dtau_s*eps_gf
           keyerr = 0
           keytemp = 0
           call eos_full(i,rho(i),temp(i),ye(i),eps(i),press(i),pressth(i), &
                entropy(i),cs2(i),eosdummy(2),&
                eosdummy(3),eosdummy(4),eosdummy(5),eosdummy(6), &
                eosdummy(7),eosdummy(8),eosdummy(9),eosdummy(10), &
                eosdummy(11),eosdummy(12),eosdummy(13),nuchem(i), &
                keytemp,keyerr,eoskey,eos_rf_prec)
           if (keyerr .ne. 0) stop "EOS problem after the thermal neutrino losses in the blend window"
        endif
     else
        ! network regime: evolve the composition.  The burn does NOT touch
        ! eps: eps already contains the composition's mass-excess energy (the
        ! e_offset convention), so the rest-mass release shows up automatically
        ! as a lower offset -> higher thermal energy at fixed eps.  The one loss:
        ! with weak rates (net30, net33) the neutrinos carry part of that Q value
        ! away, e_nu, which is taken out of eps below.
        ! Only the network species (slots 1..nspec_net) are advanced; any appended
        ! free nucleons (n,p) are passive.
        call composite_weight(rho(i)/rho_gf, temp(i), w_tab, dwdt)   ! before the burn
        if (do_burn .and. atmo(i) .eq. 0 .and. T_kelvin .ge. burn_T_min) then

        ! local rates act over the proper time of the zone, alp*dt (W = 1)
        dtau_s = dts/time_gf                                   ! burn wants seconds
        if (GR) dtau_s = alp(i)*dtau_s

        call get_energy_offset(Yion(:,i), e_off_old)
        e_nu = 0.0d0
        if (do_network .and. (bounce .or. .not.network_after_bounce)) then
        call burn_substep(rho(i) / rho_gf, T_kelvin, Yion(1:nspec_net,i), &
                          dtau_s, burn_converged, nsub, e_nu)
        if (.not. burn_converged) then
           write(*,*) "burn not converged! zone, nt, substeps:", i, nt, nsub
           write(*,*) "rho [g/cc], T [K], dt [s]:", rho(i) / rho_gf, T_kelvin, dtau_s
           write(*,*) "X:", Yion(:,i)*aion
           stop "Aborting!"
        endif
        endif
        ! energy generation = decrease of the mass-excess offset, i.e. exactly
        ! the thermal energy the EOS will find at fixed eps [erg/g/s]
        call get_energy_offset(Yion(:,i), e_off_new)
        enuc_burn(i) = (e_off_old - e_off_new)/dtau_s

        ! neutrinos of the weak rates leave the zone (no M1 source: they are not
        ! transported; with eos_switch = "rho" the window zones also have M1's
        ! own captures, from the table side only, weighted by w)
        if (e_nu .gt. 0.0d0) then
           enu_weak(i) = e_nu/dtau_s
           eps(i) = eps(i) - e_nu*eps_gf
        endif

        ! thermal neutrino losses, operator-split sink on eps; pure Helmholtz
        ! zones only (w = 0: M1 is off there).  Never more than 10% of the thermal energy per step
        ! (burn_dt_frac in SetTimeStep keeps it far below that).
        if (do_thermal_nu .and. w_tab .le. 0.0d0) then
           abar = 1.0d0/sum(Yion(:,i))
           zbar = abar*sum(zion*Yion(:,i))
           call sneut5(T_kelvin, rho(i)/rho_gf, abar, zbar, snu)
           eps_th = eps(i)/eps_gf - e_off_new
           enu_thermal(i) = max(0.0d0, min(snu, 0.1d0*eps_th/dtau_s))
           eps(i) = eps(i) - enu_thermal(i)*dtau_s*eps_gf
        endif

        ! before the EOS call: burning can heat the zone into the blend window
        if (w_tab .le. 0.0d0) ye(i) = sum(zion*Yion(:,i))

        ! temp and press now lag the new composition and eps: redo the EOS
        ! (eps fixed) so the next hydro step starts from a consistent state.
        ! q is rebuilt from the primitives (prim2con) at the top of Step.
        keyerr = 0
        keytemp = 0
        call eos_full(i,rho(i),temp(i),ye(i),eps(i),press(i),pressth(i), &
             entropy(i),cs2(i),eosdummy(2),&
             eosdummy(3),eosdummy(4),eosdummy(5),eosdummy(6), &
             eosdummy(7),eosdummy(8),eosdummy(9),eosdummy(10), &
             eosdummy(11),eosdummy(12),eosdummy(13),nuchem(i), &
             keytemp,keyerr,eoskey,eos_rf_prec)
        if (keyerr.ne.0) then
           write(*,*) "EOS problem after burn, zone", i, rho(i)/rho_gf, T_kelvin, eps(i)/eps_gf
           stop "Aborting!"
        endif
        endif
        if (w_tab .le. 0.0d0) ye(i) = sum(zion*Yion(:,i))
     endif
  enddo
  !$omp end parallel do

  ! integrated nuclear power and thermal neutrino luminosity [erg/s] and their
  ! time integrals [erg].  ponytail: rest-mass weighted proper-time rates, no
  ! redshift to infinity; add alp factors if this is ever used in strong gravity
  lum_nuc = 0.0d0
  lum_nu_thermal = 0.0d0
  lum_nu_weak = 0.0d0
  do i=ghosts1+1,n1-ghosts1
     lum_nuc = lum_nuc + enuc_burn(i)*X(i)*W(i)*rho(i)*volume(i)/mass_gf
     lum_nu_thermal = lum_nu_thermal + enu_thermal(i)*X(i)*W(i)*rho(i)*volume(i)/mass_gf
     lum_nu_weak = lum_nu_weak + enu_weak(i)*X(i)*W(i)*rho(i)*volume(i)/mass_gf
  enddo
  energy_nuc = energy_nuc + lum_nuc*dts/time_gf
  energy_nu_thermal = energy_nu_thermal + lum_nu_thermal*dts/time_gf
  energy_nu_weak = energy_nu_weak + lum_nu_weak*dts/time_gf
  ! M1 snapshots q (qold = q) and ends with con2prim, which would restore the
  ! pre-burn Yion and eps.  Put the burned state into q first.
  if (do_M1) call prim2con
#endif
 CALL GetThisTime(t4)
 timer_burn = timer_burn + (t4 - t1)

 !M1
 CALL GetThisTime(t1)
 if (do_M1) then

    !we need to find the new plus/minus states, GR (alp,X) boundaries are done
    reconstruct_for_m1 = .true.
    call reconstruct
    reconstruct_for_m1 = .false.
    call boundaries(0,0)
    !If Newtonian, need to set v to v1 for velocity terms, shouldn't need to be
    if (.not.GR) then
       v = v1
       vp = v1p
       vm = v1m
    endif

    dyedt_hydro(:) = (ye(:) - ye_prev(:))/dts
    ye_prev(:) = ye(:)

    implicit_factor = 1.0d0

    q_M1_old = q_M1
    qold = q
       
    !reset source term
    M1_matter_source = 0.0d0

    !update interaction rates
    call M1_updateeas

    !reconstruct energy and flux in space and energy
    call M1_reconstruct

    !0. update closure variables
    call M1_closure

    !1. get explicit fluxes at time t^(n)
    call M1_explicitterms(dts,implicit_factor)

    if (M1_do_backwardfix.eq.1) then
       do j=1,number_groups
          do i=1,number_species
             do k=ghosts1+1,M1_imaxradii
                if ((eas(k,i,j,2)+eas(k,i,j,3))*(x1i(k+1)-x1i(k)).lt.0.01d0) then
                   B_M1(k,i,j,1:2) = -flux_M1(k,i,j,1:2)*0.5d0 !on the RHS now   
                else
                   B_M1(k,i,j,1:2) = -flux_M1(k,i,j,1:2) !on the RHS now       
                endif
             enddo
          enddo
       enddo
    else
       B_M1 = -flux_M1 !on the RHS now      
    endif
    C_M1 = -flux_M1_energy !explicit momentum flux, on the RHS now 
    D_M1 = flux_M1_scatter !explicit scattering, stays in the RHS

    !2. do implicit step for RHS source terms and calculate matter source terms
    call M1_implicitstep(dts,implicit_factor)

    !3. update matter conservatively
    if (do_hydro.or.(M1_testcase_number.eq.1.and.time.gt.0.0012d0)) then
       call M1_conservativeupdate(dts)
    endif

    ! Limit eos variables, very drastic approach
    call ApplyEOS_limits_everywhere

    !code for backward euler explicit flux fix
    if (M1_do_backwardfix.eq.1) then
       !reconstruct energy and flux in space and energy
       call M1_reconstruct

       !0. update closure variables
       call M1_closure

       !1. get explicit fluxes at time t^(n)
       call M1_explicitterms(dts,implicit_factor)

       do j=1,number_groups
          do i=1,number_species
             do k=ghosts1+1,M1_imaxradii
                if ((eas(k,i,j,2)+eas(k,i,j,3))*(x1i(k+1)-x1i(k)).lt.0.01d0) then
                   q_M1(k,i,j,1:2) = q_M1(k,i,j,1:2) - B_M1(k,i,j,1:2) - &
                        flux_M1(k,i,j,1:2)
                   if (q_M1(k,i,j,1).lt.0.0d0) then
                      write(*,*) k,i,j,q_M1(k,i,j,1)
                      stop "negative en after flux correct"
                   endif

                   if (abs(q_M1(k,i,j,2)/X(k)).gt.q_M1(k,i,j,1)) then
                      !fix it
                      q_M1(k,i,j,2) = X(k)*q_M1(k,i,j,2) / abs((1.0d0+1.0d-10)*q_M1(k,i,j,2)/q_M1(k,i,j,1))
                   endif
                endif
             enddo
          enddo
       enddo
    endif

    dyedt_neutrino(:) = (ye(:) - ye_prev(:))/dts

 endif

 !ye of rho prescription
 if(bounce) then
    if (do_ye_of_rho.and.(time.lt.t_bounce+0.005d0)) then
       call adjust_ye
       !things slightly change so redo all the variables
       call prim2con
       call boundaries(0,0)
       if(GR) then
          call con2GR
          call GR_alp
          call GR_boundaries
       endif
    endif
 else
    if (do_ye_of_rho) then
       call adjust_ye
       !things slightly change so redo all the variables
       call prim2con
       call boundaries(0,0)
       if(GR) then
          call con2GR
          call GR_alp
          call GR_boundaries
       endif
    endif
 endif

 CALL GetThisTime(t2)
 timer_M1 = timer_M1 + (t2 - t1)

end subroutine Step


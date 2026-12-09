!-*-f90-*-
subroutine con2prim
  
  use GR1D_module
  use timers
  implicit none

  real*8 :: t1, t2

  CALL GetThisTime(t1)
  if (con2prim_method.eq.'kastaun' .and. GR .and. .not.do_rotation) then
     ! Kastaun master-variable solve (threaded); also completes the EOS state
     call con2prim_grmhd
     c2p_state_complete = .true.
  else
     ! Romero pressure iteration: all cases (Newtonian, rotating)
     call con2prim_1(ghosts1+1,n1-ghosts1)
     c2p_state_complete = .false.
  endif
  CALL GetThisTime(t2)
  timer_c2p = timer_c2p + (t2 - t1)

end subroutine con2prim

!*************************************************************************

! zones iminb..imaxb (one zone when it is the fallback of con2prim_grmhd)
subroutine con2prim_1(iminb,imaxb)

  use GR1D_module
  use atmos
  use omp_lib
#ifdef HAVE_BURN
  use composition, only: nspec
#endif
  implicit none

#ifdef HAVE_BURN
  integer k
#endif
  real*8 tol, err, h, discrim
  real*8 low_tol
  real*8 pplus,pminus
  real*8 dpdrh, dpde,dedpress,drhodpress,temp1
  real*8 vv,rrho,eeps,pp,ww,op(n1),fp,dfdp
  ! *** for rotation
  real*8 vpv
  ! ***
  real*8 oeps(n1), old_press(n1)
  real*8 :: t1 = 0.0d0
  real*8 :: t2 = 0.0d0
  integer, intent(in) :: iminb,imaxb
  integer i,j,it
  integer :: max_iterations = 1000
  integer success,pt_counter

  ! dummies for EOS call
  real*8 eosdummy
  integer keyerr,keytemp
  ! end dummies for EOS call

  tol = 1.0d-10
  low_tol = tol
  err = 1.0d0
  success=0
  pt_counter = 0

  oeps = eps

  !test in shocktube or similar
  if (GR.and.(gravity_active.eqv..false.)) then
     do i=1,n1
        if (X(i).ne.1.0d0) then
           write(*,*) "X is not 1"
           stop
        endif
        if (alp(i).ne.1.0d0) then
           write(*,*) "alp is not 1"
           stop
        endif  
     enddo
  endif

  if (GR.and. .not. do_rotation) then
     do i=iminb,imaxb 

        err = 1.0d0
        low_tol = tol
        ye(i) = q(i,4)/q(i,1)
#ifdef HAVE_BURN
        do k=1,nspec
           Yion(k,i) = max(q(i,6+k)/q(i,1), 1.0d-50)
        enddo
#endif

        if (activate_turbulence) then
            v_turb(i) = sqrt(q(i,6)/q(i,1))
        endif

        if (q(i,1).eq.0.0d0) then
           v1(i) = 0.0d0
           v(i) = 0.0d0
           rho(i) = 0.0d0
           eps(i) = 0.0d0
	   press(i) = 0.0d0
        else
           ! atmosphere handling:
           if(rho(i).eq.atmo_rho) then
              q(i,1) = rho(i)
              q(i,2) = 0.0d0
              q(i,3) = rho(i)*eps(i)
              W(i) = 1.0d0
           endif
 	   if (q(i,2).eq.0.0d0) then
              v1(i) = 0.0d0
              v(i) = 0.0d0
              W(i) = 1.0d0
              rho(i) = q(i,1)/X(i)
              eps(i) = (q(i,3)+q(i,1)-q(i,1)/X(i))/rho(i)
              ! table EOS: eps contains the mass excess and may be negative
              if (eps(i).lt.1.d-10.and.eoskey.ne.3) then
                 write(*,*) 'Help 1!!',i,eps(i),q(i,3),q(i,1),rho(i)/rho_gf,X(i)
                 eps(i)=1.d-10
                 stop
              endif
              keytemp = 0
              
              ! Limit eos variables, very drastic approach
              call ApplyEOS_limits_zone(i)
              keyerr = 0
              call eos(i,rho(i),temp(i),ye(i),eps(i),pp, keytemp,keyerr,1, eoskey,eos_rf_prec)
              if(keyerr.ne.0) stop "con2prim: Problem with EOS (rest zone)"
              press(i) = pp
           else
              it = 0
              old_press(i) = press(i)
              do while (err.gt.tol.and.it.lt.max_iterations)
                 it = it + 1
                 op(i) = press(i)
                 !here vv is romero's v not v^r
                 vv = q(i,2)/(q(i,3)+q(i,1)+op(i))
                 if (vv.gt.1.0d0.or.vv.lt.-1.0d0) then
                    write(6,*) "We have a problem finding v:" 
                    write(6,*) "Timestep: ", nt
                    write(6,"(2i6,1P10E15.6)") it,i,rrho/rho_gf,rho(i)/rho_gf,eeps/eps_gf,ww
                    write(6,"(2i6,1P10E15.6)") it,i,q(i,2), (q(i,3)+q(i,1)+op(i)),vv,q(i,3), q(i,1), op(i)
                    call flush(6)
                    stop "con2prim problem"
                 endif
                 discrim = 1.0d0-vv**2
                 if (discrim.lt.0.0d0) then
                    write(*,*) "We have a problem with W", discrim, vv
                    stop
                 endif
                 ww = 1.0d0/sqrt(discrim)
                 rrho = q(i,1)/X(i)/ww
                 eeps = (q(i,3)+q(i,1)+op(i)*(1.0d0-ww**2))/(rrho*ww**2)-1.0d0

                 keytemp = 0
                 ! ye was limited above (ApplyEOS_limits_zone)
                 call eos_full(i,rrho,temp(i),ye(i),eeps,pp, & 
                      eosdummy,eosdummy,eosdummy,eosdummy,&
                      dpde,dpdrh, &
                      eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,&
                      eosdummy,eosdummy,eosdummy,eosdummy, &
                      keytemp,keyerr,eoskey,eos_rf_prec)
                 if(keyerr.ne.0) then
                    write(6,*) "#############################################"
                    write(6,"(i4,i6,1P10E15.6)") it,i,x1(i)/length_gf,&
                         rrho/rho_gf,rho(i)/rho_gf,temp(i),ye(i),q(i,1)
                    write(6,"(i4,i6,1P10E15.6)") it,i,temp(i),&
                         eps(i)/eps_gf,eeps/eps_gf, &
                         (eeps-eps(i))/eps(i)
                    stop "con2prim: Problem with EOS 1"
                 endif
                 ! atmosphere handling:
                 if(rho(i).eq.atmo_rho) then
                    q(i,1) = rho(i)
                    q(i,2) = 0.0d0
                    q(i,3) = rho(i)*eps(i)
                 endif
                 
                 fp = pp - op(i)
                 temp1 = (q(i,3)+q(i,1)+op(i))**2 - q(i,2)**2
                 if (temp1.lt.0.0d0) then
                    write(*,*) "temp less then zero"
                    stop
                 endif
                 drhodpress = q(i,1)*q(i,2)**2/(sqrt(temp1)*(q(i,3)+q(i,1)+op(i))**2)
                 dedpress = op(i)*q(i,2)**2/(rrho*(q(i,1)+q(i,3)+op(i))*temp1)

                 dfdp = dpdrh*drhodpress+dpde*dedpress-1.0d0

                 if (dfdp.ne.0.0d0) then
                    press(i) = op(i)-fp/dfdp
                 else
                    stop "Problems in dfdp"
                 endif
                 err = abs(1.0d0-press(i)/op(i))
              enddo
              if(it.ge.max_iterations) then
                 do while(success.eq.0.and.pt_counter.lt.7)
                    pt_counter = pt_counter + 1
                    low_tol = low_tol*10.0d0
                    press(i) = old_press(i)
                    call con2prim_pt(low_tol,i,success)
                    if (success.eq.0) then 
                       write(*,*) "con2prim failed with tol: ", low_tol, i, temp(i), eeps/eps_gf, eps(i)/eps_gf
                    endif
                    !if successful, press(i) is set
                 enddo
                 if(pt_counter.eq.7.and.success.eq.0) then
                    write(*,*) "con2prim failed with tol > 1.0d-4", i
                    stop "con2prim problem: iteration on tol"
                 else
                    write(*,*) "Success with smaller tol: ", low_tol, i
                    pt_counter = 0
                    success = 0
                    low_tol = tol
                 endif
              endif
              err = 1.0d0  
              v(i) = q(i,2)/(q(i,3)+q(i,1)+press(i))
              v1(i) = v(i)/X(i)
              if (v1(i).ne.v1(i)) then
                 write(*,*) nt,i,it, q(i,2), q(i,3), q(i,1), press(i), X(i), rho(i), eps(i)
                 stop "NaN in V1"
              endif
              discrim = 1.0d0-v(i)**2
              if (discrim.lt.0.0d0) then
                 stop "We have a problem in con2prim"
              endif
              W(i) = 1.0d0/sqrt(discrim)
              rho(i) = q(i,1)/X(i)/W(i)
              eps(i) = (q(i,3)+q(i,1)+press(i)*(1.0d0-W(i)**2))/(rho(i)*W(i)**2)-1.0d0
	   endif
        endif
     enddo

  else if (GR.and.do_rotation) then
     do i=iminb,imaxb 

        err = 1.0d0
        low_tol = tol
        ye(i) = q(i,4)/q(i,1)
#ifdef HAVE_BURN
        do k=1,nspec
           Yion(k,i) = max(q(i,6+k)/q(i,1), 1.0d-50)
        enddo
#endif

        if (activate_turbulence) then
            v_turb(i) = sqrt(q(i,6)/q(i,1))
        endif

        if (q(i,1).eq.0.0d0) then
           ! D = 0, set everything to zero in this case (can't be good)
           v1(i) = 0.0d0
           v(i) = 0.0d0
           vphi(i) = 0.0d0
           rho(i) = 0.0d0
           eps(i) = 0.0d0
	   press(i) = 0.0d0
           W(i) = 1.0d0
        else
           ! atmosphere handling:
           if(rho(i).eq.atmo_rho) then
              q(i,1) = rho(i)
              q(i,2) = 0.0d0
              q(i,3) = rho(i)*eps(i)
              q(i,5) = 0.0d0
              W(i) = 1.0d0
           endif
           ! special case in which both radial and
           ! angular momenta are zero
 	   if (q(i,2).eq.0.0d0.and.q(i,5).eq.0.0d0) then
              v1(i) = 0.0d0
              v(i) = 0.0d0
              vphi(i) = 0.0d0
              rho(i) = q(i,1)/X(i)
              eps(i) = (q(i,3)+q(i,1)-q(i,1)/X(i))/rho(i)
              W(i) = 1.0d0
              ! table EOS: eps contains the mass excess and may be negative
              if (eps(i).lt.1.d-10.and.eoskey.ne.3) then
                 eps(i)=1.d-10
                 write(*,*) 'Help 2!!',i
                 stop
              endif
              keytemp = 0

              ! Limit eos variables, very drastic approach
              call ApplyEOS_limits_zone(i)
              keyerr = 0
              call eos(i,rho(i),temp(i),ye(i),eps(i),pp, keytemp,keyerr,1, eoskey,eos_rf_prec)
              if(keyerr.ne.0) stop "con2prim: Problem with EOS (rest zone)"
              press(i) = pp
           else
              ! general case
              it = 0
              old_press(i) = press(i)
              do while (err.gt.tol.and.it.lt.max_iterations)
                 it = it + 1
                 op(i) = press(i)
                 !here vv is romero's v not v^r
                 vv = q(i,2)/(q(i,3)+q(i,1)+op(i))
                 !here vpv is the physical phi velocity
                 vpv = q(i,5)/(q(i,3)+q(i,1)+op(i))/x1(i)
                 if (vv.gt.1.0d0.or.vv.lt.-1.0d0) then
                    write(6,*) "We have a problem finding v:" 
                    write(6,*) "Timestep: ", nt
                    write(6,"(2i6,1P10E15.6)") it,i,rrho/rho_gf,rho(i)/rho_gf,eeps/eps_gf,ww
                    write(6,"(2i6,1P10E15.6)") it,i,q(i,2), (q(i,3)+q(i,1)+op(i)),vv,q(i,3), q(i,1), op(i)
                    call flush(6)
                    stop "con2prim problem"
                 endif
                 if (vpv.gt.1.0d0.or.vpv.lt.-1.0d0) then
                    write(6,*) "We have a problem finding vphi:" 
                    write(6,*) "Timestep: ", nt
                    write(6,"(2i6,1P10E15.6)") it,i,rrho/rho_gf,rho(i)/rho_gf,eeps/eps_gf,ww
                    write(6,"(2i6,1P10E15.6)") it,i,q(i,5), (q(i,3)+q(i,1)+op(i)),vpv,& 
                         q(i,3),q(i,1), op(i)
                    call flush(6)
                    stop "con2prim problem with vphi"
                 endif
                 discrim = 1.0d0-vv**2-twothirds*vpv**2
                 if (discrim.lt.0.0d0) then
                    write(*,*) "We have a problem with W", discrim, vv
                    stop
                 endif
                 ww = 1.0d0/sqrt(discrim)
                 rrho = q(i,1)/X(i)/ww
                 eeps = (q(i,3)+q(i,1)+op(i)*(1.0d0-ww**2))/(rrho*ww**2)-1.0d0
                 keytemp = 0
                 
                 ! ye was limited above (ApplyEOS_limits_zone)
                 call eos_full(i,rrho,temp(i),ye(i),eeps,pp, & 
                      eosdummy,eosdummy,eosdummy,eosdummy,&
                      dpde,dpdrh, &
                      eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,&
                      eosdummy,eosdummy,eosdummy,eosdummy, &
                      keytemp,keyerr,eoskey,eos_rf_prec)
                 if(keyerr.ne.0) then
                    write(6,*) "#############################################"
                    write(6,"(i4,i6,1P10E15.6)") it,i,x1(i)/length_gf,&
                         rrho/rho_gf,rho(i)/rho_gf,temp(i),ye(i),q(i,1)
                    write(6,"(i4,i6,1P10E15.6)") it,i,temp(i),&
                         eps(i)/eps_gf,eeps/eps_gf, &
                         (eeps-eps(i))/eps(i)
                    stop "con2prim: Problem with EOS 1"
                 endif
                 ! atmosphere handling:
                 if(rho(i).eq.atmo_rho) then
                    q(i,1) = rho(i)
                    q(i,2) = 0.0d0
                    q(i,3) = rho(i)*eps(i)
                    q(i,5) = 0.0d0
                 endif
                 
                 fp = pp - op(i)
                 temp1 = (q(i,3)+q(i,1)+op(i))**2 - ( q(i,2)**2 + twothirds*(q(i,5)/x1(i))**2 )
                 if (temp1.lt.0.0d0) then
                    write(*,*) "temp less then zero"
                    stop
                 endif
                 drhodpress = q(i,1)*(q(i,2)**2 + twothirds*(q(i,5)/x1(i))**2) / &
                      (sqrt(temp1)*(q(i,3)+q(i,1)+op(i))**2)
                 dedpress = op(i)*(q(i,2)**2 + twothirds*(q(i,5)/x1(i))**2) / &
                      (rrho*(q(i,1)+q(i,3)+op(i))*temp1)

                 dfdp = dpdrh*drhodpress+dpde*dedpress-1.0d0

                 if (dfdp.ne.0.0d0) then
                    press(i) = op(i)-fp/dfdp
                 else
                    stop "Problems in dfdp"
                 endif
                 err = abs(1.0d0-press(i)/op(i))	
              enddo
              if(it.ge.max_iterations) then
                 do while(success.eq.0.and.pt_counter.lt.7)
                    pt_counter = pt_counter + 1
                    low_tol = low_tol*10.0d0
                    press(i) = old_press(i)
                    call con2prim_pt_rot(low_tol,i,success)
                    if (success.eq.0) then 
                       write(*,*) "con2prim failed with tol: ", low_tol, i
                    endif
                    !if successful, press(i) is set
                 enddo
                 if(pt_counter.eq.7.and.success.eq.0) then
                    write(*,*) "con2prim failed with tol > 1.0d-4", i
                    stop "con2prim problem: iteration on tol"
                 else
                    write(*,*) "Success with smaller tol: ", low_tol, i
                    pt_counter = 0
                    success = 0
                    low_tol = tol
                 endif
              endif
              err = 1.0d0  
              v(i) = q(i,2)/(q(i,3)+q(i,1)+press(i))
              v1(i) = v(i)/X(i)
              vphi(i) = q(i,5)/(q(i,3)+q(i,1)+press(i))/x1(i)
              if (v1(i).ne.v1(i)) then
                 write(*,*) nt,i,it, q(i,2), q(i,3), q(i,1), press(i), X(i), rho(i), eps(i)
                 stop "con2prim: NaN in V1"
              endif
              if (vphi(i).ne.vphi(i)) then
                 write(*,*) nt,i,it, q(i,2), q(i,3), q(i,1), press(i), X(i)
                 stop "con2prim: NaN in vphi"
              endif
              discrim = 1.0d0 - (v(i)**2 + twothirds*vphi(i)**2)
              if (discrim.lt.0.0d0) then
                 stop "We have a problem in con2prim"
              endif
              W(i) = 1.0d0/sqrt(discrim)
              rho(i) = q(i,1)/X(i)/W(i)
              eps(i) = (q(i,3)+q(i,1)+press(i)*(1.0d0-W(i)**2))/(rho(i)*W(i)**2)-1.0d0

	   endif
         endif
      enddo
   else   
      rho(iminb:imaxb) = q(iminb:imaxb,1) 
      v1(iminb:imaxb)  =  q(iminb:imaxb,2) / q(iminb:imaxb,1)
      eps(iminb:imaxb) = q(iminb:imaxb,3)/rho(iminb:imaxb) & 
           - 0.5d0*(v1(iminb:imaxb)**2)
      eps_kin(:) = 0.5d0 * v1(:)**2
      if(do_rotation) then
         vphi1(iminb:imaxb) = q(iminb:imaxb,5)/q(iminb:imaxb,1)/x1(iminb:imaxb)
         eps(iminb:imaxb) = eps(iminb:imaxb) &
              - 0.5d0*twothirds*vphi1(iminb:imaxb)**2
         eps_kin(iminb:imaxb) = eps_kin(iminb:imaxb) + 0.5d0 * twothirds*vphi1(iminb:imaxb)**2
      endif
      
      ye(iminb:imaxb) = q(iminb:imaxb,4)/q(iminb:imaxb,1)
#ifdef HAVE_BURN
      do k=1,nspec
         Yion(k,iminb:imaxb) = max(q(iminb:imaxb,6+k)/q(iminb:imaxb,1), 1.0d-50)
      enddo
#endif
      if (activate_turbulence) then
         v_turb(iminb:imaxb) = sqrt(q(iminb:imaxb,6)/q(iminb:imaxb,1))
      endif
   endif
   
   ! a few checks
   if(GR) then
      do i=1,n1
         ! rho better be larger than 0
         if(rho(i).le.0.0d0) then
            write(6,*) "Density <= 0!!!"
            write(6,"(i8,1P10E15.6)") i,x1(i),rho(i)
            stop "Fix me please!"
         endif
      enddo
   endif

end subroutine con2prim_1

!*************************************************************************

subroutine con2prim_pt(tol,i,success)

  use GR1D_module
  use atmos
#ifdef HAVE_BURN
  use composition, only: nspec
#endif
  implicit none

#ifdef HAVE_BURN
  integer k
#endif
  real*8 tol, err, h, discrim
  real*8 pplus,pminus
  real*8 dpdrh, dpde,dedpress,drhodpress,temp1
  real*8 vv,rrho,eeps,pp,ww,op(n1),fp,dfdp
  real*8 :: t1 = 0.0d0
  real*8 :: t2 = 0.0d0
  integer i,j,it
  integer :: max_iterations = 1000
  integer success

  ! dummies for EOS call
  real*8 eosdummy
  integer keyerr,keytemp
  ! end dummies for EOS call

  err = 1.0d0

  !test in shocktube or similar
  if (GR.and.(gravity_active.eqv..false.)) then
     do j=1,n1
        if (X(j).ne.1.0d0) then
           write(*,*) "X is not 1"
        endif
        if (alp(j).ne.1.0d0) then
           write(*,*) "alp is not 1"
        endif  
     enddo
  endif

  if (GR) then
     err = 1.0d0
     ye(i) = q(i,4)/q(i,1)
#ifdef HAVE_BURN
     do k=1,nspec
        Yion(k,i) = max(q(i,6+k)/q(i,1), 1.0d-50)
     enddo
#endif
     ! keep ye in the table before the EOS calls of the iteration below
     call ApplyEOS_limits_zone(i)

     if (activate_turbulence) then
        v_turb(i) = sqrt(q(i,6)/q(i,1))
     endif     

     it = 0
     do while (err.gt.tol.and.it.lt.max_iterations)
        it = it + 1
        op(i) = press(i)
        !here vv is romero's v not v^r
        vv = q(i,2)/(q(i,3)+q(i,1)+op(i))
        if (vv.gt.1.0d0.or.vv.lt.-1.0d0) then
           write(6,*) "We have a problem finding v:" 
           write(6,*) "Timestep: ", nt
           write(6,"(2i6,1P10E15.6)") it,i,rrho/rho_gf, &
                rho(i)/rho_gf,eeps/eps_gf,ww
           write(6,"(2i6,1P10E15.6)") it,i,q(i,2), (q(i,3) + &
                q(i,1)+op(i)),vv,q(i,3), q(i,1), op(i)
           call flush(6)
           stop "con2prim problem"
        endif
        discrim = 1.0d0-vv**2
        if (discrim.lt.0.0d0) then
           write(*,*) "We have a problem with W", discrim, vv
           stop
        endif
        ww = 1.0d0/sqrt(discrim)
        rrho = q(i,1)/X(i)/ww
        eeps = (q(i,3)+q(i,1)+op(i)*(1.0d0-ww**2))/(rrho*ww**2)-1.0d0
        
        keytemp = 0
        
        ! ye was limited above (ApplyEOS_limits_zone)
        call eos_full(i,rrho,temp(i),ye(i),eeps,pp, & 
             eosdummy,eosdummy,eosdummy,eosdummy,&
             dpde,dpdrh, &
             eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,&
             eosdummy,eosdummy,eosdummy,eosdummy, &
             keytemp,keyerr,eoskey,eos_rf_prec)

        WRITE(*,*) i, rrho,temp(i),ye(i),eeps/eps_gf
        if(keyerr.ne.0) then
           write(6,*) "#############################################"
           write(6,"(i4,i6,1P10E15.6)") it,i,x1(i)/length_gf,&
                rrho/rho_gf,rho(i)/rho_gf,temp(i),ye(i)
           write(6,"(i4,i6,1P10E15.6)") it,i,temp(i),&
                eps(i)/eps_gf,eeps/eps_gf, &
                (eeps-eps(i))/eps(i)
           stop "con2prim: Problem with EOS 1"
        endif
        ! atmosphere handling:
        if(rho(i).eq.atmo_rho) then
           q(i,1) = rho(i)
           q(i,2) = 0.0d0
           q(i,3) = rho(i)*eps(i)
        endif
        
        fp = pp - op(i)
        temp1 = (q(i,3)+q(i,1)+op(i))**2 - q(i,2)**2
        if (temp1.lt.0.0d0) then
           write(*,*) "temp less then zero"
           stop
        endif
        drhodpress = q(i,1)*q(i,2)**2/(sqrt(temp1)*(q(i,3)+q(i,1)+op(i))**2)
        dedpress = op(i)*q(i,2)**2/(rrho*(q(i,1)+q(i,3)+op(i))*temp1)
        
        dfdp = dpdrh*drhodpress+dpde*dedpress-1.0d0
        if (dfdp.ne.0.0d0) then
           press(i) = op(i)-fp/dfdp
        else
           stop "Problems in dfdp"
        endif
        err = abs(1.0d0-press(i)/op(i))	
     enddo
     if(it.ge.max_iterations) then
        success = 0
        return
     endif
     success = 1
     err = 1.0d0  
     v(i) = q(i,2)/(q(i,3)+q(i,1)+press(i))
     v1(i) = v(i)/X(i)
     if (v1(i).ne.v1(i)) then
        write(*,*) i,it, q(i,2), q(i,3), q(i,1), press(i), X(i),eps(i),rho(i)
        stop "Nan in V1"
     endif
     discrim = 1.0d0-v(i)**2
     if (discrim.lt.0.0d0) then
        stop "We have a problem in con2prim"
     endif
     W(i) = 1.0d0/sqrt(discrim)
     rho(i) = q(i,1)/X(i)/W(i)
     eps(i) = (q(i,3)+q(i,1)+press(i)*(1.0d0-W(i)**2))/(rho(i)*W(i)**2)-1.0d0

  else
     stop "Shouldn't be here in con2prim_pt"
  endif

end subroutine con2prim_pt

!*************************************************************************

subroutine con2prim_pt_rot(tol,i,success)

  use GR1D_module
  use atmos
#ifdef HAVE_BURN
  use composition, only: nspec
#endif
  implicit none

#ifdef HAVE_BURN
  integer k
#endif
  real*8 tol, err, h, discrim
  real*8 pplus,pminus
  real*8 dpdrh, dpde,dedpress,drhodpress,temp1
  real*8 vv,vpv,rrho,eeps,pp,ww,op(n1),fp,dfdp
  real*8 :: t1 = 0.0d0
  real*8 :: t2 = 0.0d0
  integer i,j,it
  integer :: max_iterations = 1000
  integer success

  ! dummies for EOS call
  real*8 eosdummy
  integer keyerr,keytemp
  ! end dummies for EOS call

  err = 1.0d0

  if (GR) then
     ye(i) = q(i,4)/q(i,1)
#ifdef HAVE_BURN
     do k=1,nspec
        Yion(k,i) = max(q(i,6+k)/q(i,1), 1.0d-50)
     enddo
#endif
     ! keep ye in the table before the EOS calls of the iteration below
     call ApplyEOS_limits_zone(i)

     if (activate_turbulence) then
        v_turb(i) = sqrt(q(i,6)/q(i,1))
     endif
   
     ! general case
     it = 0
     op(i) = press(i)
     do while (err.gt.tol.and.it.lt.max_iterations)
        it = it + 1
        op(i) = press(i)
        !here vv is romero's v not v^r
        vv = q(i,2)/(q(i,3)+q(i,1)+op(i))
        !here vpv is the physical phi velocity
        vpv = q(i,5)/(q(i,3)+q(i,1)+op(i))/x1(i)
        if (vv.gt.1.0d0.or.vv.lt.-1.0d0) then
           write(6,*) "We have a problem finding v:" 
           write(6,*) "Timestep: ", nt
           write(6,"(2i6,1P10E15.6)") it,i,rrho/rho_gf,rho(i)/rho_gf,eeps/eps_gf,ww
           write(6,"(2i6,1P10E15.6)") it,i,q(i,2), (q(i,3)+q(i,1)+op(i)),vv,q(i,3), q(i,1), op(i)
           call flush(6)
           stop "con2prim problem"
        endif
        if (vpv.gt.1.0d0.or.vpv.lt.-1.0d0) then
           write(6,*) "We have a problem finding vphi:" 
           write(6,*) "Timestep: ", nt
           write(6,"(2i6,1P10E15.6)") it,i,rrho/rho_gf,rho(i)/rho_gf,eeps/eps_gf,ww
           write(6,"(2i6,1P10E15.6)") it,i,q(i,5), (q(i,3)+q(i,1)+op(i)),vpv,& 
                q(i,3),q(i,1), op(i)
           call flush(6)
           stop "con2prim problem with vphi"
        endif
        discrim = 1.0d0-vv**2-twothirds*vpv**2
        if (discrim.lt.0.0d0) then
           write(*,*) "We have a problem with W", discrim, vv
           stop
        endif
        ww = 1.0d0/sqrt(discrim)
        rrho = q(i,1)/X(i)/ww
        eeps = (q(i,3)+q(i,1)+op(i)*(1.0d0-ww**2))/(rrho*ww**2)-1.0d0
        keytemp = 0
        
        ! ye was limited above (ApplyEOS_limits_zone)
        call eos_full(i,rrho,temp(i),ye(i),eeps,pp, & 
             eosdummy,eosdummy,eosdummy,eosdummy,&
             dpde,dpdrh, &
             eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,eosdummy,&
             eosdummy,eosdummy,eosdummy,eosdummy, &
             keytemp,keyerr,eoskey,eos_rf_prec)
        if(keyerr.ne.0) then
           write(6,*) "#############################################"
           write(6,"(i4,i6,1P10E15.6)") it,i,x1(i)/length_gf,&
                rrho/rho_gf,rho(i)/rho_gf,temp(i),ye(i),q(i,1)
           write(6,"(i4,i6,1P10E15.6)") it,i,temp(i),&
                eps(i)/eps_gf,eeps/eps_gf, &
                (eeps-eps(i))/eps(i)
           stop "con2prim: Problem with EOS 1"
        endif
        
        fp = pp - op(i)
        temp1 = (q(i,3)+q(i,1)+op(i))**2 - ( q(i,2)**2 + twothirds*(q(i,5)/x1(i))**2 )
        if (temp1.lt.0.0d0) then
           write(*,*) "temp less then zero"
           stop
        endif
        drhodpress = q(i,1)*(q(i,2)**2 + twothirds*(q(i,5)/x1(i))**2) / &
             (sqrt(temp1)*(q(i,3)+q(i,1)+op(i))**2)
        dedpress = op(i)*(q(i,2)**2 + twothirds*(q(i,5)/x1(i))**2) / &
             (rrho*(q(i,1)+q(i,3)+op(i))*temp1)
        
        dfdp = dpdrh*drhodpress+dpde*dedpress-1.0d0
        
        if (dfdp.ne.0.0d0) then
           press(i) = op(i)-fp/dfdp
        else
           stop "Problems in dfdp"
        endif
        err = abs(1.0d0-press(i)/op(i))	
     enddo
     if(it.ge.max_iterations) then
        success = 0
        return
     endif
     err = 1.0d0  
     v(i) = q(i,2)/(q(i,3)+q(i,1)+press(i))
     v1(i) = v(i)/X(i)
     vphi(i) = q(i,5)/(q(i,3)+q(i,1)+press(i))/x1(i)
     if (v1(i).ne.v1(i)) then
        write(*,*) nt,i,it, q(i,2), q(i,3), q(i,1), press(i), X(i), rho(i), eps(i)
        stop "con2prim: NaN in V1"
     endif
     if (vphi(i).ne.vphi(i)) then
        write(*,*) nt,i,it, q(i,2), q(i,3), q(i,1), press(i), X(i)
        stop "con2prim: NaN in vphi"
     endif
     discrim = 1.0d0 - (v(i)**2 + twothirds*vphi(i)**2)
     if (discrim.lt.0.0d0) then
        stop "We have a problem in con2prim"
     endif
     W(i) = 1.0d0/sqrt(discrim)
     rho(i) = q(i,1)/X(i)/W(i)
     eps(i) = (q(i,3)+q(i,1)+press(i)*(1.0d0-W(i)**2))/(rho(i)*W(i)**2)-1.0d0

  else
     stop "Shouldn't be here in con2prim_pt_rot"
  endif


end subroutine con2prim_pt_rot

subroutine con2prim_grmhd

  use GR1D_module
  use atmos
  use omp_lib
  implicit none

  ! ---------------------------------------------------------------------------
  ! Primitive recovery via the Kastaun, Kalinani & Ciolfi (2021) master-variable
  ! scheme (Phys. Rev. D 103, 023018; arXiv:2005.01821).  Recovery is reduced to
  ! a single scalar root-find in the master variable  mu = 1/(h*W),  using ONLY
  ! p(rho,eps,Ye) from the EOS -- no thermodynamic derivatives (dpde, dpdrh).
  ! This reproduces the physics of con2prim_1 (Romero pressure iteration) but is
  ! GRMHD-style and derivative-free, which is what we want for a hybrid
  ! tabulated/analytic nuclear EOS where derivatives are noisy or discontinuous.
  !
  ! GR1D is pure hydro.  The magnetic field is carried as subroutine-local
  ! variables that are identically zero, and the full Kastaun magnetic
  ! expressions are written out in the hat-functions below.  With B = 0 they
  ! reduce to the hydro limit (Chi = 1, all magnetic terms vanish) and the
  ! compiler constant-folds them away -- so the source reads as a genuine GRMHD
  ! routine at zero runtime cost.
  !
  ! GR1D uses the Romero orthonormal formulation, so in the orthonormal (tetrad)
  ! frame the 3-metric is the identity delta_ij: every dot product is Euclidean
  ! and the only non-zero momentum component is the radial one.  The metric
  ! factor X enters in exactly two places: building the undensitized
  ! conservatives, and converting the recovered orthonormal v back to v1 = v^r.
  ! ---------------------------------------------------------------------------

  integer iminb, imaxb
  integer i
  logical failed(n1)

  failed = .false.
  iminb = ghosts1+1
  imaxb = n1-ghosts1

  ! shocktube / no-gravity sanity check (mirrors con2prim_1): in such runs the
  ! metric is trivial, X = 1 and alp = 1, which the orthonormal mapping assumes.
  if (GR.and.(gravity_active.eqv..false.)) then
     do i=1,n1
        if (X(i).ne.1.0d0)   stop "con2prim_grmhd: X is not 1"
        if (alp(i).ne.1.0d0) stop "con2prim_grmhd: alp is not 1"
     enddo
  endif

  ! This GRMHD path is GR, non-rotating only.
  if (.not.GR .or. do_rotation) then
     stop "con2prim_grmhd: only the GR non-rotating branch is implemented"
  endif

  ! Every zone solve is independent: all shared arrays are touched only at
  ! index i.  The solve itself (with its contained hat-functions) lives in
  ! con2prim_grmhd_zone so that each call -- hence each thread -- owns a
  ! private host frame for the per-zone constants: OpenMP private clauses do
  ! NOT apply to host-associated references inside contained procedures, so
  ! the hat-functions must not live in the loop's own host scope.
  ! schedule(dynamic): per-zone cost varies (closed-form rest branch vs. a
  ! few tabulated-EOS inversions in the master solve).
  !$omp parallel do schedule(dynamic)
  do i=iminb,imaxb
     call con2prim_grmhd_zone(i,failed(i))
  enddo
  !$omp end parallel do

  ! Zones without an acceptable root (EOS error, no convergence, or a residual
  ! that is too large): Romero pressure iteration, which accepts the pressure
  ! to 1e-3 at worst and stops otherwise.  Serial: con2prim_1 is not threaded.
  do i=iminb,imaxb
     if (failed(i)) then
        write(6,*) "con2prim_grmhd: zone", i, " falls back to con2prim_1, step", nt
        call con2prim_1(i,i)
        call con2prim_final_eos(i)
     endif
  enddo

  ! a few checks (mirror con2prim_1)
  if (GR) then
     do i=1,n1
        if (rho(i).le.0.0d0) then
           write(6,*) "Density <= 0!!!"
           write(6,"(i8,1P10E15.6)") i,x1(i),rho(i)
           stop "Fix me please!"
        endif
     enddo
  endif

end subroutine con2prim_grmhd

!*************************************************************************

! Kastaun solve for a single zone i (see the header of con2prim_grmhd).
! Deliberately a separate subroutine rather than the body of the driver's
! loop: the per-zone constants below are locals of THIS call, and the
! contained hat-functions reach them through host association -- which always
! binds to the host's own (per-call, hence per-thread) frame.
!
! Cost: the master function f(mu) needs one EOS call (a temperature inversion)
! per evaluation, so the solve is built to need few of them:
!  - start from the zone's previous state, mu = 1/(h W), which changes little
!    from one step to the next;
!  - a safeguarded secant iteration (one evaluation per step) inside the
!    bracket (0, mu_plus], bisecting whenever a step would leave it;
!  - mu_plus in closed form (B = 0) with a tight enthalpy floor h_0.
! The zone's state is completed with one eos_full call at the root, which sets
! press, temp, cs2, entropy and the composition outputs as the eos_full sweeps
! after con2prim used to (they are skipped when this solver is used).
! failed = .true.: no acceptable root; the zone's primitives are left as they
! came in and the driver runs con2prim_1 on it.
subroutine con2prim_grmhd_zone(i,failed)

  use GR1D_module
  use atmos
#ifdef HAVE_BURN
  use composition, only: nspec
#endif
  implicit none

  integer, intent(in) :: i
  logical, intent(out) :: failed

#ifdef HAVE_BURN
  integer k
#endif

  integer it

  ! per-zone constants (fixed during the mu solve; seen by the contained
  ! hat-functions through host association)
  real*8 :: D, q_K, r, r2
  real*8 :: B_i, B_cons_r, B_cons2, rdotB, B_cons2r2_perp
  real*8 :: h_0, v0_2

  ! solver locals
  real*8 :: mu_plus, mu_root, mu_guess, h_old, discrim
  real*8 :: lo, hi, mu_a, mu_b, f_a, f_b, mu_n, fcap
  real*8 :: f_root, res_tol
  real*8 :: temp_in, v_in, v1_in, W_in
  logical :: converged, hi_known, eos_failed

  integer, parameter :: maxit = 100       ! secant/bisection iterations
  real*8,  parameter :: ftol  = 1.0d-11   ! |f| < ftol*mu   (f ~ mu - 1/(hW))
  real*8,  parameter :: xtol  = 1.0d-13   ! |dmu| < xtol*mu
  ! Largest residual accepted when |f| < ftol*mu was not reached: f/mu ~ dp/(rho h),
  ! so ptol is a relative pressure error.  (con2prim_1 may go up to 1e-3.)  res_min
  ! is the noise of the EOS inversion (eos_rf_prec on log10(eps+energy_shift)).
  real*8,  parameter :: ptol    = 1.0d-4
  real*8,  parameter :: res_min = 1.0d-9

     failed = .false.
     eos_failed = .false.
     temp_in = temp(i)
     v_in    = v(i)
     v1_in   = v1(i)
     W_in    = W(i)

     ! Ye is fixed for the whole solve; composition / turbulence as con2prim_1.
     if (q(i,1).ne.0.0d0) then
        ye(i) = q(i,4)/q(i,1)
#ifdef HAVE_BURN
        do k=1,nspec
           Yion(k,i) = max(q(i,6+k)/q(i,1), 1.0d-50)
        enddo
#endif
        if (activate_turbulence) then
           v_turb(i) = sqrt(q(i,6)/q(i,1))
        endif
     endif

     ! D == 0: nothing to recover, zero everything (the final EOS call then
     ! takes the zone to the atmosphere, as the old eos_full sweep did).
     if (q(i,1).eq.0.0d0) then
        v1(i)  = 0.0d0
        v(i)   = 0.0d0
        rho(i) = 0.0d0
        eps(i) = 0.0d0
        press(i) = 0.0d0
        W(i)   = 1.0d0
        call con2prim_final_eos(i)
        return
     endif

     ! table limits (limit_EoS_table): clamp the fixed ye and the temperature
     ! seed before any EOS call
     call ApplyEOS_limits_zone(i)

     ! atmosphere reset (cf. con2prim_1): forces a static, zero-momentum state,
     ! which then routes to the closed-form rest branch just below.
     if (rho(i).eq.atmo_rho) then
        q(i,1) = rho(i)
        q(i,2) = 0.0d0
        q(i,3) = rho(i)*eps(i)
        W(i)   = 1.0d0
     endif

     ! Static, no radial momentum: closed-form rest branch.
     if (q(i,2).eq.0.0d0) then
        v1(i)  = 0.0d0
        v(i)   = 0.0d0
        W(i)   = 1.0d0
        rho(i) = q(i,1)/X(i)
        eps(i) = (q(i,3)+q(i,1)-q(i,1)/X(i))/rho(i)
        call con2prim_final_eos(i)
        return
     endif

     ! ----------------------------------------------------------------------
     ! (i) Rescale: build the undensitized, orthonormal conservatives and the
     !     per-zone constants used throughout the solve.
     !     Romero identity: q(i,3)+q(i,1) = rho*h*W**2 - press.
     ! ----------------------------------------------------------------------
     D   = q(i,1)/X(i)                              ! = W*rho  (undensitized density)
     q_K = (q(i,3)+q(i,1)-q(i,1)/X(i))/D            ! = tau/D
     r   = X(i)*q(i,2)/q(i,1)                       ! = S_r/D  (only non-zero component)
     r2  = r*r

     ! Magnetic field: identically zero in GR1D, but computed for clarity so the
     ! hat-functions below are the genuine GRMHD expressions.
     B_i            = 0.0d0
     B_cons_r       = B_i/sqrt(D)                   ! orthonormal B^r / sqrt(D)
     B_cons2        = B_cons_r*B_cons_r             ! = 0
     rdotB          = r*B_cons_r                    ! Euclidean dot, = 0
     B_cons2r2_perp = B_cons2*r2 - rdotB**2         ! = 0

     ! Enthalpy floor h_0 > 0: a true lower bound on h = 1 + eps + p/rho keeps
     ! the root inside (0, mu_plus]; a larger h_0 gives a tighter bracket.
     ! Analytic EOS: h >= 1.  Tabulated / composite EOS: eps is measured from
     ! the amu per baryon (GR1D_module), so bound matter has eps >= ~ -1e-2
     ! (nuclear matter ~ -9e-3, iron ~ -1.4e-3) and h > 0.99; 0.9 is safe.
     if (eoskey.eq.1 .or. eoskey.eq.2 .or. eoskey.eq.4) then
        h_0 = 1.0d0
     else
        h_0 = 0.9d0
     endif
     v0_2 = r2/(h_0**2 + r2)                        ! velocity cap v0^2

     ! ----------------------------------------------------------------------
     ! (ii) Bracket: mu_plus = root of f_a(mu) = mu*sqrt(h_0^2 + r_bar2(mu)) - 1
     !      (Kastaun eq. 59).  With B = 0, r_bar2 = r2 and the root is closed
     !      form.  (For B /= 0 f_a is monotone and a bisection would do.)
     ! ----------------------------------------------------------------------
     mu_plus = 1.0d0/sqrt(h_0**2 + r2)

     ! ----------------------------------------------------------------------
     ! (iii) Master solve: root of f(mu) in (0, mu_plus]  (Kastaun eq. 62),
     !       f(mu) = mu - 1/(nu + mu*r_bar2(mu)).  f < 0 near mu = 0 and, since
     !       h >= h_0, f(mu_plus) >= 0, so the root is bracketed.  Safeguarded
     !       secant from the previous state's mu = 1/(h W); bisect whenever a
     !       step leaves the current bracket.  f(mu_plus) is only evaluated if
     !       the iteration runs up against the cap.
     ! ----------------------------------------------------------------------
     h_old = 1.0d0 + eps(i) + press(i)/rho(i)
     mu_guess = 1.0d0/(h_old*W(i))
     if (.not.(mu_guess.gt.0.0d0 .and. mu_guess.lt.mu_plus)) mu_guess = 0.5d0*mu_plus

     lo = 0.0d0                  ! f(lo) < 0
     hi = mu_plus                ! f(hi) >= 0 (assumed until evaluated)
     hi_known = .false.
     converged = .false.

     mu_a = mu_guess
     f_a = fmaster(mu_a)
     mu_root = mu_a
     f_root  = f_a
     if (.not.eos_failed) then
        if (abs(f_a) .lt. ftol*mu_a) then
           converged = .true.
        else
           call update_bracket(mu_a, f_a)
           ! second point: one fixed-point step (f' ~ 1 for this master function)
           mu_b = mu_a - f_a
           if (.not.(mu_b.gt.lo .and. mu_b.lt.hi)) mu_b = 0.5d0*(lo+hi)
           do it=1,maxit
              f_b = fmaster(mu_b)
              if (eos_failed) exit
              call update_bracket(mu_b, f_b)
              mu_root = mu_b
              f_root  = f_b
              if (abs(f_b) .lt. ftol*mu_b) then
                 converged = .true.
                 exit
              endif
              ! secant step, bisection if it leaves the bracket or stalls
              if (f_b.ne.f_a) then
                 mu_n = mu_b - f_b*(mu_b-mu_a)/(f_b-f_a)
              else
                 mu_n = 0.5d0*(lo+hi)
              endif
              if (.not.(mu_n.gt.lo .and. mu_n.lt.hi)) mu_n = 0.5d0*(lo+hi)
              ! A small step or bracket is a root only if the residual is small
              ! too: f can change sign across a jump of p(rho,eps).
              if (abs(mu_n-mu_b) .lt. xtol*mu_b .or. (hi-lo) .lt. xtol*hi) then
                 if (abs(f_b) .le. res_tol*mu_b) then
                    converged = .true.
                    exit
                 endif
                 if ((hi-lo) .lt. xtol*hi) exit
                 mu_n = 0.5d0*(lo+hi)
              endif
              ! the root may sit at the velocity cap: check f(mu_plus) once
              if (.not.hi_known .and. lo .gt. 0.999d0*mu_plus) then
                 fcap = fmaster(mu_plus)
                 if (eos_failed) exit
                 hi_known = .true.
                 if (fcap .le. 0.0d0) then
                    mu_root = mu_plus
                    f_root  = fcap
                    converged = (abs(fcap) .le. res_tol*mu_plus)
                    exit
                 endif
              endif
              mu_a = mu_b; f_a = f_b
              mu_b = mu_n
           enddo
        endif
     endif

     if (.not.converged) then
        write(6,*) "con2prim_grmhd: no acceptable root, zone", i, &
             " EOS error:", eos_failed, mu_root, f_root, lo, hi
        ! undo what the EOS calls changed
        temp(i) = temp_in
        v(i)    = v_in
        v1(i)   = v1_in
        W(i)    = W_in
        failed = .true.
        return
     endif

     ! ----------------------------------------------------------------------
     ! (iv) Recover & store primitives at the root, then complete the state
     !      with one eos_full call (press, temp, cs2, entropy, ...).
     ! ----------------------------------------------------------------------
     W(i)     = W_hat(mu_root)
     rho(i)   = D/W(i)
     eps(i)   = eps_hat(mu_root)
     v(i)     = mu_root*r                ! orthonormal velocity (mu*r = v identity)
     v1(i)    = v(i)/X(i)                ! coordinate velocity v^r

     ! Final guards (mirror con2prim_1).
     if (v1(i).ne.v1(i)) then
        write(6,*) nt,i, q(i,2), q(i,3), q(i,1), press(i), X(i), rho(i), eps(i)
        stop "con2prim_grmhd: NaN in V1"
     endif
     discrim = 1.0d0 - v(i)**2
     if (discrim.lt.0.0d0) then
        stop "con2prim_grmhd: v^2 >= 1"
     endif
     if (rho(i).le.0.0d0) then
        write(6,"(i8,1P10E15.6)") i, x1(i), rho(i)
        stop "con2prim_grmhd: density <= 0"
     endif

     call con2prim_final_eos(i)

contains

  ! keep the bracket [lo, hi] around the root using the sign of f
  subroutine update_bracket(x, fx)
    real*8, intent(in) :: x, fx
    if (fx .lt. 0.0d0) then
       lo = max(lo, x)
    else
       hi = min(hi, x)
       hi_known = .true.
    endif
  end subroutine update_bracket

  ! All "hat" quantities are functions of the single master variable mu; the
  ! per-zone constants (D, q_K, r, r2, h_0, v0_2, B_cons2, B_cons2r2_perp,
  ! rdotB, Ye, i) are fixed during the solve and reach these procedures through
  ! host association.  With B = 0 the magnetic terms vanish (Chi = 1).

  ! Kastaun eq. 61
  real*8 function Chi(mu)
    real*8, intent(in) :: mu
    Chi = 1.0d0/(1.0d0 + mu*B_cons2)
  end function Chi

  ! Kastaun eq. 60   (= r2 when B = 0)
  real*8 function r_bar2(mu)
    real*8, intent(in) :: mu
    real*8 :: c
    c = Chi(mu)
    r_bar2 = r2*c**2 + mu*c*(1.0d0 + c)*rdotB**2
  end function r_bar2

  ! Kastaun eq. 69   (= q_K when B = 0)
  real*8 function q_bar(mu)
    real*8, intent(in) :: mu
    real*8 :: c
    c = Chi(mu)
    q_bar = q_K - 0.5d0*B_cons2 - 0.5d0*mu**2*c**2*B_cons2r2_perp
  end function q_bar

  ! Kastaun eq. 68a  (velocity-capped)
  real*8 function v2_hat(mu)
    real*8, intent(in) :: mu
    v2_hat = min(mu**2*r_bar2(mu), v0_2)
  end function v2_hat

  ! Kastaun eq. 68b
  real*8 function W_hat(mu)
    real*8, intent(in) :: mu
    W_hat = 1.0d0/sqrt(1.0d0 - v2_hat(mu))
  end function W_hat

  ! Kastaun eq. 67
  real*8 function eps_hat(mu)
    real*8, intent(in) :: mu
    real*8 :: wh
    wh = W_hat(mu)
    eps_hat = wh*(q_bar(mu) - mu*r_bar2(mu)) + v2_hat(mu)*wh**2/(1.0d0 + wh)
  end function eps_hat

  ! Kastaun eq. 62 -- master function.  One EOS call per evaluation:
  ! p(rho_hat, eps_hat, Ye) through the lightweight `eos` wrapper (keytemp = 0,
  ! eosflag = 1); temp(i) is the inversion's seed and follows the iterate.
  ! vA (eq. 64) and vB (eq. 65) share that single pressure.
  real*8 function fmaster(mu)
    real*8, intent(in) :: mu
    real*8 :: rb2, wh, eh, rh, rh0, ph, ah, qm, vA, vB, nu
    integer :: kt, ke
    rb2 = r_bar2(mu)
    wh  = W_hat(mu)
    eh  = eps_hat(mu)
    rh  = D/wh
    rh0 = rh
    kt  = 0
    ke  = 0
    call eos(i, rh, temp(i), ye(i), eh, ph, kt, ke, 1, eoskey, eos_rf_prec)
    ! An EOS error, or eos() replaced the state by the atmosphere (rh changed):
    ! there is no p(rho,eps) at this mu and the solve cannot go on.
    if (ke.ne.0 .or. rh.ne.rh0) then
       write(6,*) "con2prim_grmhd: EOS error in fmaster", i, &
            rh0/rho_gf, temp(i), ye(i), eh/eps_gf, mu
       eos_failed = .true.
       fmaster = 0.0d0
       return
    endif
    ah  = ph/(rh*(1.0d0 + eh))              ! Kastaun eq. 66b
    res_tol = max(res_min, ptol*ah/(1.0d0 + ah))   ! ptol*p/(rho h)
    qm  = q_bar(mu) - mu*rb2
    vA  = (1.0d0 + ah)*(1.0d0 + eh)/wh
    vB  = (1.0d0 + ah)*(1.0d0 + qm)
    nu  = max(vA, vB)
    fmaster = mu - 1.0d0/(nu + mu*rb2)
  end function fmaster

end subroutine con2prim_grmhd_zone

!*************************************************************************

! The zone's thermodynamic state at its final (rho, eps, ye[, Yion]): what the
! eos_full sweeps after con2prim compute (Step and M1_conservativeupdate skip
! them after con2prim_grmhd).  On an EOS error the precision of the temperature
! inversion is reduced; stops if that does not help.  Touches zone i only.
subroutine con2prim_final_eos(i)

  use GR1D_module
  implicit none

  integer, intent(in) :: i
  integer :: ke
  real*8  :: prec

  call ApplyEOS_limits_zone(i)
  call full(eos_rf_prec)
  if (ke.eq.0) return

  write(6,*) "con2prim_grmhd: EOS error in the final state", nt, i, &
       rho(i)/rho_gf, temp(i), ye(i), eps(i)/eps_gf, ke
  prec = eos_rf_prec
  do while (ke.ne.0 .and. prec.lt.0.9d-6)
     prec = prec*10.0d0
     call full(prec)
  enddo
  if (ke.eq.0) then
     write(6,*) "  recovered with inversion precision", prec
     return
  endif

  stop "con2prim_grmhd: Problem with EOS (final state)"

contains

  subroutine full(rfeps)
    real*8, intent(in) :: rfeps
    integer :: kt
    real*8  :: dd(5)
    kt = 0
    ke = 0
    call eos_full(i,rho(i),temp(i),ye(i),eps(i),press(i),pressth(i), &
         entropy(i),cs2(i),dd(1),dd(2),dd(3), &
         massfrac_a(i),massfrac_h(i),massfrac_n(i),massfrac_p(i), &
         massfrac_abar(i),massfrac_zbar(i),elechem(i),dd(4),dd(5), &
         nuchem(i),kt,ke,eoskey,rfeps)
  end subroutine full

end subroutine con2prim_final_eos

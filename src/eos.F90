!-*-f90-*-
subroutine eos_full(i,xrhoi,    &
     xtemp,                   &
     xye,                     &
     xenri,                   &
     xprs,                    &
     xprs_th,                 & 
     xent,                    &
     xcs2,                    &
     xdedt,                   &
     xdpderho,                &
     xdpdrhoe,                & 
     xxa,xxh,xxn,xxp,         & 
     xabar,xzbar,             &
     xmu_e,xmu_n,xmu_p,xmunu,& 
     keytemp,keyerr,eoskey,rfeps)

  use GR1D_module, only: clite,rho_gf,press_gf,eps_gf,GR,n1,atmo
  use atmos
  implicit none

  integer,intent(in)    :: i
  real*8, intent(inout) :: xrhoi  ! inout because of atmosphere
  real*8, intent(in)    :: xye
  real*8, intent(inout) :: xtemp,xenri,xent
  real*8, intent(out)   :: xprs,xprs_th,xcs2,xdedt
  real*8, intent(out)   :: xdpderho,xdpdrhoe,xxa,xxh,xxn,xxp
  real*8, intent(out)   :: xabar,xzbar,xmu_e,xmu_n,xmu_p,xmunu
  real*8, intent(in)    :: rfeps
  integer, intent(in)   :: keytemp
  integer, intent(in)   :: eoskey
  integer, intent(out)  :: keyerr

  real*8 :: xrho, xenr
  integer :: atmo_next

  ! convert to CGS:
  xrho = xrhoi/rho_gf
  xenr = xenri/eps_gf

!  if(keyerr.eq.0) then
     if(xrhoi.le.atmo_rho_thr) then
        call atmos_eos(i,xrhoi,xprs,xenri,xcs2)
        return
     endif
!  endif

  if(eoskey.eq.1) then
     ! hybrid EOS
     call hybrid_eos(xrho,xenr,xprs,xprs_th,&
          xdpdrhoe,xdpderho,xcs2,keytemp)
     xprs = xprs*press_gf
     xprs_th = xprs_th*press_gf
     if (GR) then
        xcs2 = xcs2/(clite**2*(1.0d0+xprs/xrhoi+xenri))
     else
        xcs2 = xcs2/clite**2
     endif
     xdpderho = xdpderho*press_gf/eps_gf
     xdpdrhoe = xdpdrhoe*press_gf/rho_gf
     xent = 0.0d0
     xdedt = 0.0d0
     xxa = 0.0d0
     xxh = 0.0d0
     xxp = 0.0d0
     xxn = 0.0d0
     xabar = 0.0d0
     xzbar = 0.0d0
     xmu_e = 0.0d0
     xmu_n = 0.0d0
     xmu_p = 0.0d0
     xmunu = 0.0d0
     if(keytemp.eq.1) then
        xenri = xenr*eps_gf
     endif
     keyerr = 0
  else if(eoskey.eq.4) then
     ! Gamma-Law EOS
     call ideal_eos(xrho,xenr,xprs,xdpdrhoe,xdpderho,xcs2,keytemp)
     xprs = xprs*press_gf
     xprs_th = xprs
     if (GR) then
        xcs2 = xcs2/(clite**2*(1.0d0+xprs/xrhoi+xenri))
     else
        xcs2 = xcs2/clite**2
     endif
     xdpderho = xdpderho*press_gf/eps_gf
     xdpdrhoe = xdpdrhoe*press_gf/rho_gf
     xent = 0.0d0
     xdedt = 0.0d0
     xxa = 0.0d0
     xxh = 0.0d0
     xxp = 0.0d0
     xxn = 0.0d0
     xabar = 0.0d0
     xzbar = 0.0d0
     xmu_e = 0.0d0
     xmu_n = 0.0d0
     xmu_p = 0.0d0
     xmunu = 0.0d0
     if(keytemp.eq.1) then
        xenri = xenr*eps_gf
     endif
     keyerr = 0
  else if(eoskey.eq.2) then
     ! Poly EOS
     call poly_eos(xrho,xenr,xprs,xdpdrhoe,xdpderho,xcs2,keytemp)
     xprs = xprs*press_gf
     xprs_th = xprs
     if (GR) then
        xcs2 = xcs2/(clite**2*(1.0d0+xprs/xrhoi+xenri))
     else
        xcs2 = xcs2/clite**2
     endif
     xdpderho = xdpderho*press_gf/eps_gf
     xdpdrhoe = xdpdrhoe*press_gf/rho_gf
     xent = 0.0d0
     xdedt = 0.0d0
     xxa = 0.0d0
     xxh = 0.0d0
     xxp = 0.0d0
     xxn = 0.0d0
     xabar = 0.0d0
     xzbar = 0.0d0
     xmu_e = 0.0d0
     xmu_n = 0.0d0
     xmu_p = 0.0d0
     xmunu = 0.0d0
     if(keytemp.eq.1) then
        xenri = xenr*eps_gf
     endif
     keyerr = 0
  else if(eoskey.eq.3) then
#if HAVE_NUC_EOS
#ifdef HAVE_BURN
     ! composite finite-T nuc_eos <-> Helmholtz EOS (blended by temperature);
     call nuc_helm_eos_short(i,xrho,xtemp,xye,xenr,xprs,xent,xcs2,xdedt,&
          xdpderho,xdpdrhoe,xmunu,keytemp,keyerr,rfeps)

     xxa = 0.0d0
     xxh = 0.0d0
     xxp = 0.0d0
     xxn = 0.0d0
     xabar = 0.0d0
     xzbar = 0.0d0
     xmu_e = 0.0d0
     xmu_n = 0.0d0
     xmu_p = 0.0d0
#else
     call nuc_eos_short(xrho,xtemp,xye,xenr,xprs,xent,xcs2,xdedt,&
          xdpderho,xdpdrhoe,xmunu,keytemp,keyerr,rfeps)
     xxa = 0.0d0
     xxh = 0.0d0
     xxp = 0.0d0
     xxn = 0.0d0
     xabar = 0.0d0
     xzbar = 0.0d0
     xmu_e = 0.0d0
     xmu_n = 0.0d0
     xmu_p = 0.0d0
#endif
     xprs = xprs*press_gf
     xprs_th = 0.0d0
     if (GR) then
        xcs2 = xcs2/(clite**2*(1.0d0+xprs/xrhoi+xenri))
     else
        xcs2 = xcs2/clite**2
     endif
     xdpderho = xdpderho*press_gf/eps_gf
     xdpdrhoe = xdpdrhoe*press_gf/rho_gf
     if(keytemp.eq.1.or.keytemp.eq.2) then
        xenri = xenr*eps_gf
     endif
     if(keyerr.eq.667) then
        if(i.ne.n1) then
           ! atmo(i+1) belongs to another zone: atomic, as in eos(), since the
           ! zone loops calling eos_full run threaded (atmos_eos writes atmo(i)
           ! atomically)
           !$omp atomic read
           atmo_next = atmo(i+1)
           if(atmo_next.ne.0) then
              call atmos_eos(i,xrhoi,xprs,xenri,xcs2)
              keyerr = 0
           endif
        endif
     endif
#else
     stop "eoskey=3 impossible, since NUC_EOS not present."
#endif
  else
     write(6,*) "eoskey ",eoskey," not implemented with eos_full"
     stop "This is bad! Fix me please!"
  endif


end subroutine eos_full

subroutine eos(i,ri,tio,y,eio,xx,keytemp,keyerr,eosflag,eoskey,rfeps)

  use GR1D_module, only: clite,rho_gf,press_gf,eps_gf,GR,n1,atmo
  use atmos
  implicit none

  integer, intent(in) :: i
  real*8, intent(in) :: y,rfeps
  real*8, intent(inout) :: ri,eio, tio
  real*8, intent(out)    :: xx

  real*8 r,e,p_th
  integer eosflag,eoskey,keytemp,keyerr
  !internal
  real*8 prs,soundsqr
  real*8 dpdrho,dpde

#if HAVE_NUC_EOS
  real*8 xmunu,xent,xdedt
  integer atmo_next
#endif

  xx = 0.0d0

  ! convert to CGS:
  r = ri/rho_gf
  e = eio/eps_gf

! eosflags:                                                                     
! 1 --> pressure                                                                
! 2 --> dpdrhoe                                                                 
! 3 --> dpderho                                                                 
! 4 --> eps                                                                     
! 5 --> temp                                                                    
! 6 --> cs2                                                                     
! 7 --> gamma                                                                   
! 8 --> entropy                                                                 
! 9 --> munu             

! eoskey:
! 1 --> Hybrid EOS
! 2 --> Poly EOS
! 3 --> finite-T EOS
! 4 --> Gamma-Law EOS

     if(ri.le.atmo_rho_thr) then
        call atmos_eos(i,ri,prs,eio,soundsqr)
        
        select case (eosflag)
        case(1)
           !pressure
           xx=prs
        case(2)
           stop "eh 2"

        case(3)
           stop "eh 3"

        case(4)
           xx=eio

        case(5)
           stop "ehbah"

        case(6)
           xx=soundsqr
 
        case(7)
           xx=soundsqr*ri/prs

        case(8)
           xx=xx

        case(9)
           stop "eosflag=9 not implemented for hybrid eos"

        case default
           stop "eosflag not implemented for hybrid eos"

        end select
        
        return
     endif

  if(eoskey.eq.1) then

     select case (eosflag)

        case(1)
           !pressure
           call hybrid_eos(r,e,prs,p_th,dpdrho,dpde,soundsqr,keytemp)
           xx=prs*press_gf
           tio=p_th
!           write(*,"(1P10E15.6)") t
        case(2)
           call hybrid_eos(r,e,prs,p_th,dpdrho,dpde,soundsqr,keytemp)
           xx=dpdrho*press_gf/rho_gf

        case(3)
           call hybrid_eos(r,e,prs,p_th,dpdrho,dpde,soundsqr,keytemp)
           xx=dpde*press_gf/eps_gf

        case(4)
           keytemp=1
           call hybrid_eos(r,e,prs,p_th,dpdrho,dpde,soundsqr,keytemp)
           xx=e*eps_gf
           eio = xx

        case(5)
           stop "eosflag=5 not implemented for hybrid eos"

        case(6)
           call hybrid_eos(r,e,prs,p_th,dpdrho,dpde,soundsqr,keytemp)
           if (GR) then
              xx=soundsqr/(clite**2*(1.0d0+(prs*press_gf)/ri+eio))
           else
              xx=soundsqr/clite**2
           endif

        case(7)
           call hybrid_eos(r,e,prs,p_th,dpdrho,dpde,soundsqr,keytemp)
           xx=soundsqr*r/prs

        case(8)
           stop "eosflag=8 not implemented for hybrid eos"

        case(9)
           stop "eosflag=9 not implemented for hybrid eos"

        case default
           stop "eosflag not implemented for hybrid eos"

     end select

  else if(eoskey.eq.2) then

     select case (eosflag)

        case(1)
           !pressure
           call poly_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=prs*press_gf

        case(2)
           call poly_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=dpdrho*press_gf/rho_gf

        case(3)
           call poly_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=dpde*press_gf/eps_gf

        case(4)
           keytemp=1
           call poly_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=e*eps_gf
           eio = xx

        case(5)
           stop "eosflag=5 not implemented for polytropic eos"

        case(6)
           call poly_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           if (GR) then
              xx=soundsqr/(clite**2*(1.0d0+(prs*press_gf)/ri+eio))
           else
              xx=soundsqr/clite**2
           endif

        case(7)
           stop "eosflag=7 not implemented for polytropic eos"

        case(8)
           stop "eosflag=8 not implemented for polytropic eos"

        case(9)
           stop "eosflag=9 not implemented for polytropic eos"

        case default
           stop "eosflag not implemented for polytropic eos"

     end select

  else if(eoskey.eq.4) then

     select case (eosflag)

        case(1)
           !pressure
           call ideal_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=prs*press_gf

        case(2)
           call ideal_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=dpdrho*press_gf/rho_gf


        case(3)
           call ideal_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=dpde*press_gf/eps_gf

        case(4)
           keytemp=1
           call ideal_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           xx=e*eps_gf
           eio = xx

        case(5)
           stop "eosflag=5 not implemented for ideal fluid"

        case(6)
           call ideal_eos(r,e,prs,dpdrho,dpde,soundsqr,keytemp)
           if (GR) then
              xx=soundsqr/(clite**2*(1.0d0+(prs*press_gf)/ri+eio))
           else
              xx=soundsqr/clite**2
           endif

        case(7)
           stop "eosflag=7 not implemented for ideal fluid"

        case(8)
           stop "eosflag=8 not implemented for ideal fluid"

        case(9)
           stop "eosflag=9 not implemented for ideal fluid"

        case default
           stop "eosflag not implemented for ideal fluid"

     end select

  else if(eoskey.eq.3) then
#if HAVE_NUC_EOS
     ! one backend evaluation, then pick the requested quantity (was 9 separate
     ! calls; consolidated so the composite EOS logic lives in one place)
     if(eosflag.eq.4) keytemp = 1   ! eps requested -> evaluate with T known

#ifdef HAVE_BURN
     ! composite finite-T nuc_eos <-> Helmholtz EOS (blended by temperature)
     call nuc_helm_eos_short(i,r,tio,y,e,prs,xent,soundsqr,xdedt,&
          dpde,dpdrho,xmunu,keytemp,keyerr,rfeps)
#else
     call nuc_eos_short(r,tio,y,e,prs,xent,soundsqr,xdedt,&
          dpde,dpdrho,xmunu,keytemp,keyerr,rfeps)
#endif
     if(keytemp.eq.1.or.keytemp.eq.2) eio = e*eps_gf

     select case (eosflag)
        case(1)   !pressure
           xx = prs*press_gf
        case(2)   !dpdrhoe
           xx = dpdrho*press_gf/rho_gf
        case(3)   !dpderho
           xx = dpde*press_gf/eps_gf
        case(4)   !eps
           xx = e*eps_gf
           eio = xx
        case(6)   !cs2
           if (GR) then
              xx = soundsqr/(clite**2*(1.0d0+(prs*press_gf)/ri+eio))
           else
              xx = soundsqr/clite**2
           endif
        case(7)   !gamma
           xx = soundsqr*r/prs
        case(8)   !entropy
           xx = xent
        case(9)   !munu
           xx = xmunu
        case(5)
           stop "eosflag=5 not implemented for eoskey = 3"
        case default
           stop "eosflag not implemented for eoskey = 3"
        end select

        if(keyerr.eq.667) then
           if(i.ne.n1) then
              ! atmo(i+1) belongs to another zone: atomic, since con2prim may
              ! run the zone loop threaded and atmos_eos writes atmo there
              !$omp atomic read
              atmo_next = atmo(i+1)
              if(atmo_next.ne.0) then
                 !$omp atomic write
                 atmo(i) = 1
                 keyerr = 0
                 call atmos_eos(i,ri,prs,eio,soundsqr)
                 select case (eosflag)
                 case(1)
                    !pressure
                    xx=prs
                 case(2)
                    stop "eh 4"
                    
                 case(3)
                    stop "eh 5"

                 case(4)
                    xx=eio
                    
                 case(5)
                    stop "ehbah"
                    
                 case(6)
                    xx=soundsqr
                    
                 case(7)
                    xx=soundsqr*ri/prs
                    
                 case(8)
                    xx=xx
                    
                 case(9)
                    stop "eosflag=9 not implemented for hybrid eos"
                    
                 case default
                    stop "eosflag not implemented for hybrid eos"
                    
                 end select
              endif
           endif
        endif

#endif

  else
     write(6,*) "eoskey: ", eoskey
     call flush(6)
     stop "eos choice not implemented, sorry..."

  endif

end subroutine eos

module hybrid_eos_module

  real*8 gamma1
  real*8 gamma2
  real*8 gammath
  real*8 K1,K2,E1,E2,E3
  real*8 rhonuc

end module hybrid_eos_module

subroutine hybrid_eos(rho,enr,prs,pth,dpdrho_o,dpde_o,soundsqr,keytemp)

  use hybrid_eos_module
  implicit none

! Input
  real*8 rho,enr,prs,soundsqr
  integer keytemp
! Output
  real*8 dpdrho_o,dpde_o


! Local 
!
  real*8 pco,pth,eth,dpth_drho,dpth_denr
  real*8 Gx,Ex,Kx,Ex3,dpco_drho,dpco_denr
  real*8 up,dp_drho,dpde

  if(keytemp.eq.1) then
!	energy wanted
     prs = K1*rho**gamma1 
     enr=prs/rho/(gamma1-1.d0)
     soundsqr=gamma1*prs/rho
  endif

  if(rho .lt. rhonuc) then
     Kx=K1
     Ex=E1
     Gx=gamma1
     Ex3=0.d0
  else
     Kx=K2
     Ex=E2
     Gx=gamma2
     Ex3=E3
  endif

!                Thermal
    up=Ex*rho**Gx+Ex3*rho
    eth = enr*rho - up
    pth = (gammath - 1)*eth
    dpth_drho=(gammath - 1)*(enr-Ex*Gx*rho**(Gx-1.d0)-Ex3)
    dpth_denr=(gammath - 1)*rho

    if (pth.lt.0.0d0) then
       pth = 0.0d0
       dpth_drho = 0.0d0
       dpth_denr = 0.0d0
    endif


!                 Cold 
    pco = Kx*rho**Gx
    dpco_drho=Gx*pco/rho
    dpco_denr=0.d0
!
    prs=pco+pth
    dpde=dpco_denr+dpth_denr
    dp_drho=dpco_drho+dpth_drho
    soundsqr= dp_drho+dpde*prs/rho**2

    dpdrho_o = dp_drho
    dpde_o = dpde

end subroutine hybrid_eos


subroutine init_hybrid_eos

  use hybrid_eos_module

  implicit none

  E1 = K1/(gamma1-1.d0)
  E2 = (gamma1 - 1.d0)/(gamma2-1.d0)*E1*rhonuc**(gamma1-gamma2)
  K2 = (gamma2 - 1.d0)*E2
  E3 = (gamma2 - gamma1)/(gamma2-1.d0)*E1*rhonuc**(gamma1-1.d0)

end subroutine init_hybrid_eos

module poly_eos_module

  real*8 polygamma
  real*8 polyK

end module poly_eos_module

subroutine poly_eos(rho,enr,prs,dpdrho,dpde,soundsqr,keytemp)

  use poly_eos_module
  implicit none

! Input/Output
  real*8 rho,enr,prs,soundsqr
  integer keytemp
  real*8 dpdrho,dpde

! Local 
!
  prs = polyK * rho**polygamma
  soundsqr = polygamma*polyK*rho**(polygamma-1.d0)

  dpdrho = polyK * rho**(polygamma - 1) * polygamma
  dpde = 0.0d0

  if(keytemp.eq.1) then
!	energy wanted
     enr=prs/rho/(polygamma-1.d0)
     soundsqr=polygamma*prs/rho
  endif


end subroutine poly_eos

module ideal_eos_module

  real*8 idealgamma
  real*8 idealK1

end module ideal_eos_module

subroutine ideal_eos(rho,enr,prs,dpdrho,dpde,soundsqr,keytemp)

  use ideal_eos_module
  implicit none

! Input/Output
  real*8 rho,enr,prs,soundsqr
  real*8 dpdrho,dpde
  integer keytemp


  if(keytemp.eq.1) then
!	energy wanted
     prs=idealK1*rho**(idealgamma)
     enr=prs/rho/(idealgamma-1.d0)
     soundsqr=idealgamma*prs/rho

  endif
     
  prs = (idealgamma - 1.0d0) *rho*enr

  dpde = (idealgamma - 1.0d0 ) * rho
  dpdrho = (idealgamma - 1.0d0 ) * enr

  soundsqr= dpdrho+dpde*prs/rho**2


end subroutine ideal_eos

subroutine atmos_eos(i,xrho,xprs,xenr,xcs2)

  use atmos
  use GR1D_module, only: rho_gf,press_gf, &
       v1,v,W,atmo
  implicit none

  integer, intent(in) :: i
  real*8 :: xrho,xprs, xenr, xcs2
  real*8,parameter :: idealK1 =  1.2435d15 * (0.5d0**(4.d0/3.d0))
  real*8,parameter :: idealgamma = 1.66666666666d0

  xrho = atmo_rho
  xprs=idealK1*((atmo_rho/rho_gf)**(idealgamma))*press_gf
  xenr=xprs/atmo_rho/(idealgamma-1.d0)
  xcs2=idealgamma*xprs/atmo_rho
  v(i) = 0.0d0
  v1(i) = 0.0d0
  W(i) = 1.0d0
  ! atomic: atmo(i) may be read as atmo(i+1) by the neighbouring zone's
  ! thread in eos()'s keyerr=667 recovery path
  !$omp atomic write
  atmo(i) = 1

end subroutine atmos_eos

#if HAVE_NUC_EOS
#ifdef HAVE_BURN
! ===========================================================================
! Composite finite-T nuclear EOS (nuc_eos) <-> Helmholtz EOS,
! w*nuc_eos + (1-w)*Helmholtz applied identically to every returned quantity,
! with the weight w from blend_weight.  eos_switch = "T" (Perego et al. 2015;
! Navo et al. 2023; Cheong & Fryer 2026):
!   T >= T_eos_high              -> nuc_eos only    (w = 1)
!   T <  T_eos_low               -> Helmholtz only  (w = 0)
!   T_eos_low <= T < T_eos_high  -> w linear in T
! eos_switch = "rho": w linear in log(rho) between rho_eos_low and rho_eos_high,
! independent of T; nuc_eos is evaluated no lower than its table's lowest T.
! Below 1.2*eos_rhomin the nuclear table is not available (nuc_eos_short would
! substitute an unrelated polytrope), so Helmholtz is used at all T there.
! The Helmholtz energy carries the composition's nuclear mass excess
! (get_energy_offset), which puts it on the nuc_eos energy zero point.
!
! Drop-in replacement for nuc_eos_short with one extra leading argument, the zone
! index i (used only to read the composition Yion(:,i)); every other argument and
! unit (CGS, T in MeV) matches nuc_eos_short.
!   keytemp=1 : T known  -> state at T
!   keytemp=0 : eps known -> T from composite_temp (nuclear-EOS solution first,
!               stellar EOS only when necessary), then the state at that T
! xmunu is the table's neutrino chemical potential where the table has weight
! (w > 0), and 0 where the stellar EOS is alone.
! ===========================================================================
subroutine nuc_helm_eos_short(i,xrho,xtemp,xye,xenr,xprs,xent,xcs2,xdedt, &
     xdpderho,xdpdrhoe,xmunu,keytemp,keyerr,rfeps)

  use GR1D_module, only: Yion, eos_blend_mode
  use composition, only: nspec, zion, aion
  use nse, only: gspin
  implicit none

  integer, intent(in)    :: i, keytemp
  real*8,  intent(in)    :: xrho, xye, rfeps
  real*8,  intent(inout) :: xtemp, xenr
  real*8,  intent(out)   :: xprs, xent, xcs2, xdedt
  real*8,  intent(out)   :: xdpderho, xdpdrhoe, xmunu
  integer, intent(out)   :: keyerr

  real*8 :: Y(nspec), abar, zbar, ychg, ds_ion, e_offset, e, dedt_tot
  real*8 :: st(9)
  logical :: have_state

  keyerr = 0
  xmunu  = 0.0d0   ! also on the error returns

  if (keytemp .eq. 2) then
     STOP 'entropy inversion not implemented for Helmholtz; use nuc_eos only'
  end if

  Y    = Yion(:,i)
  abar = 1.0d0 / sum(Y)
  zbar = abar * sum(zion * Y)
  ychg = sum(Y, mask=zion.gt.0.0d0)   ! Coulomb: charged species only
  ! eos_blend_mode = 2: ideal-mixture and spin terms missing in the Helmholtz ion
  ! entropy (it knows abar only) [k_B per baryon], so both EOS share one zero.
  ! An argument, not module data: this routine runs threaded.
  ds_ion = 0.0d0
  if (eos_blend_mode .eq. 2) ds_ion = sum(Y*(log(gspin) + 1.5d0*log(aion/abar) &
       - log(max(Y*abar, 1.0d-300))), mask=Y.gt.1.0d-30)
  call get_energy_offset(Y, e_offset)

  have_state = .false.
  if (keytemp .eq. 0) then
     call composite_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps,xtemp, &
          have_state,st,keyerr)
     if (keyerr .ne. 0) then
        ! inversion failed: no state, the caller has to recover or stop
        xprs = 0.0d0; xent = 0.0d0; xcs2 = 0.0d0
        xdedt = 0.0d0; xdpderho = 0.0d0; xdpdrhoe = 0.0d0
        return
     end if
  end if

  if (have_state) then
     ! the inversion already evaluated the composite state at xtemp: the same
     ! values composite_state would return (see composite_temp)
     e = st(1); xprs = st(2); xent = st(3); xcs2 = st(4)
     xdedt = st(5); xdpderho = st(6); xdpdrhoe = st(7); xmunu = st(9)
  else
     call composite_state(xrho,xtemp,xye,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
          e,xprs,xent,xcs2,xdedt,xdpderho,xdpdrhoe,dedt_tot,xmunu,keyerr)
  end if

  if (keytemp .eq. 1) xenr = e

end subroutine nuc_helm_eos_short

! ---------------------------------------------------------------------------
! T [MeV] such that the composite e(T) = xenr.  With an approximate network
! (aprox13 + passive n,p) the composite e(T) is not monotone for Ye < 0.5, so
! eps can have a solution in more than one regime.  Following Cheong & Fryer
! (2026, Sec. 2.2.1) the nuclear EOS solution is preferred and the stellar EOS
! is used only when necessary:
!   rho below the nuclear table      -> Helmholtz root
!   eps >= e_nuc(rho,T_hi,Ye)         -> nuc_eos root, T >= T_hi (nuc_eos findtemp)
!   else eps >= e_helm(rho,T_lo,X)    -> blend root, bracketed in [T_lo,T_hi]
!   else                              -> Helmholtz root, T < T_lo
! Each case solves on an interval where a root is bracketed, so the result
! depends only on (rho, eps, Ye, X) and not on the incoming temperature.
! have_state = .true. when the solve already evaluated the composite state at
! the returned xtemp exactly as composite_state would (st = e, p, ent, cs2,
! dedt, dpderho, dpdrhoe, dedt_tot, munu), so the caller need not evaluate it again.
! ---------------------------------------------------------------------------
subroutine composite_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps,xtemp, &
     have_state,st,keyerr)

  use GR1D_module, only: T_eos_low, T_eos_high, temp_mev_to_kelvin, &
       eos_switch, rho_eos_low, rho_eos_high
  use eosmodule, only: eos_rhomin, eos_tempmin, eos_tempmax
  implicit none

  integer, intent(in)    :: i
  real*8,  intent(in)    :: xrho, xye, xenr, abar, zbar, ychg, ds_ion, e_offset, rfeps
  real*8,  intent(inout) :: xtemp
  logical, intent(out)   :: have_state
  real*8,  intent(out)   :: st(9)
  integer, intent(out)   :: keyerr        ! 667: inversion failed, xtemp unchanged

  real*8  :: t_lo, t_hi, t_floor, t_top, t_cold, t, e_hi, e_lo, e
  real*8  :: p, s, cs2, dedt, dpde, dpdr, munu
  real*8, parameter :: t_floor_k = 1.0d4      ! Helmholtz table range [K]
  real*8, parameter :: t_helm_max_k = 1.0d13

  keyerr = 0
  have_state = .false.
  t_lo    = T_eos_low  / temp_mev_to_kelvin
  t_hi    = T_eos_high / temp_mev_to_kelvin
  t_floor = t_floor_k  / temp_mev_to_kelvin

  if (xrho .lt. 1.2d0*eos_rhomin) then
     call bracketed_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
          t_floor, t_helm_max_k/temp_mev_to_kelvin, &
          min(max(xtemp,t_floor),t_helm_max_k/temp_mev_to_kelvin), xtemp, have_state, st, keyerr)
     return
  end if

  if (eos_switch .eq. 'rho') then
     ! weight from the density (times the cold ramp of composite_weight)
     if (xrho .le. rho_eos_low) then
        ! pure Helmholtz at every T
        call bracketed_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
             t_floor, t_helm_max_k/temp_mev_to_kelvin, &
             min(max(xtemp,t_floor),t_helm_max_k/temp_mev_to_kelvin), xtemp, have_state, st, keyerr)
        return
     end if
     t_cold = 1.0001d0*eos_tempmin   ! lowest temperature nuc_eos is evaluated at
     if (xrho .ge. rho_eos_high) then
        ! pure nuc_eos: the table's own inversion; below its lowest temperature
        ! e(T) is flat (composite_state), so pin T there and keep eps
        t = t_cold
        call nuc_eos_short(xrho,t,xye,e_hi,p,s,cs2,dedt,dpde,dpdr,munu,1,keyerr,rfeps)
        if (xenr .ge. e_hi) then
           t = max(xtemp, t_cold)
           e = xenr
           call nuc_eos_short(xrho,t,xye,e,p,s,cs2,dedt,dpde,dpdr,munu,0,keyerr,rfeps)
           if (keyerr .ne. 0) return
           xtemp = t
           ! pure nuc_eos (w = 1) at t >= t_cold: composite_state would make the
           ! same keytemp=1 table evaluation at this t
           if (t .ge. t_cold) call set_state(xenr,p,s,cs2,dedt,dpde,dpdr)
        else
           xtemp = t_cold
        end if
        return
     end if
     ! density window: w does not depend on T, so the blended e(T) is monotone
     ! and bracketed between the Helmholtz floor and the table's top
     t_top = 0.9999d0*eos_tempmax
     call bracketed_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
          t_floor, t_top, min(max(xtemp,t_floor),t_top), xtemp, have_state, st, keyerr)
     return
  end if

  t = t_hi
  call nuc_eos_short(xrho,t,xye,e_hi,p,s,cs2,dedt,dpde,dpdr,munu,1,keyerr,rfeps)
  if (xenr .ge. e_hi) then
     t = max(xtemp, t_hi)
     e = xenr
     call nuc_eos_short(xrho,t,xye,e,p,s,cs2,dedt,dpde,dpdr,munu,0,keyerr,rfeps)
     if (keyerr .ne. 0) return
     xtemp = t
     ! w = 1 exactly when T >= T_eos_high (composite_weight): then composite_state
     ! would make the same keytemp=1 table evaluation at this t
     if (t*temp_mev_to_kelvin .ge. T_eos_high) call set_state(xenr,p,s,cs2,dedt,dpde,dpdr)
     return
  end if

  call eval_helm(xrho,T_eos_low,abar,zbar,ychg,e_offset,e_lo,p,s,cs2,dedt,dpde,dpdr)
  if (xenr .ge. e_lo) then
     ! start from the zone's previous temperature (clamped to the window): it is
     ! usually within a few per cent of the root
     call bracketed_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
          t_lo, t_hi, min(max(xtemp,t_lo),t_hi), xtemp, have_state, st, keyerr)
  else
     call bracketed_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
          t_floor, t_lo, min(max(xtemp,t_floor),t_lo), xtemp, have_state, st, keyerr)
  end if

contains

  ! state from a keytemp=0 nuc_eos_short call (its energy is the target)
  subroutine set_state(ee,pp,ss,cc,dd,de,dr)
    real*8, intent(in) :: ee,pp,ss,cc,dd,de,dr
    st = (/ ee, pp, ss, cc, dd, de, dr, dd, munu /)
    have_state = .true.
  end subroutine set_state

end subroutine composite_temp

! ---------------------------------------------------------------------------
! Root of the composite e(T) - xenr on [lo,hi] (a sign change is guaranteed by
! the caller): Newton with the full derivative de/dT, falling back to bisection
! (geometric, T can span decades) whenever Newton would leave the bracket or is
! not converging faster than bisection (rtsafe, Numerical Recipes 9.4).
! ---------------------------------------------------------------------------
subroutine bracketed_temp(i,xrho,xye,xenr,abar,zbar,ychg,ds_ion,e_offset,rfeps,lo_in,hi_in,t_start,xtemp, &
     have_state,st,keyerr)

  implicit none

  integer, intent(in)  :: i
  real*8,  intent(in)  :: xrho, xye, xenr, abar, zbar, ychg, ds_ion, e_offset, rfeps
  real*8,  intent(in)  :: lo_in, hi_in, t_start
  real*8,  intent(out) :: xtemp
  logical, intent(out) :: have_state   ! st = composite_state at xtemp
  real*8,  intent(out) :: st(9)

  real*8  :: lo, hi, t, t_new, f, dx, dxold
  real*8  :: e, p, s, cs2, cv, dpde, dpdr, dedt_tot, munu
  integer, intent(out) :: keyerr       ! 667: no convergence (xtemp = t_start)
  integer :: it
  integer, parameter :: maxit = 200

  have_state = .false.
  lo = lo_in
  hi = hi_in
  t  = t_start
  dxold = hi - lo
  dx    = dxold

  do it = 1, maxit
     call composite_state(xrho,t,xye,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
          e,p,s,cs2,cv,dpde,dpdr,dedt_tot,munu,keyerr)
     f = e - xenr
     ! relative to the thermal energy: the composition offset (~1e17-1e18 erg/g) can
     ! be far larger, and T only follows from what is left
     if (abs(f) .le. max(rfeps*abs(xenr-e_offset), 8.0d0*spacing(abs(e)))) then
        xtemp = t
        st = (/ e, p, s, cs2, cv, dpde, dpdr, dedt_tot, munu /)
        have_state = .true.
        return
     end if

     if (f .lt. 0.0d0) then
        lo = t
     else
        hi = t
     end if

     dxold = dx
     if (dedt_tot .le. 0.0d0 .or. t - f/dedt_tot .le. lo .or. t - f/dedt_tot .ge. hi &
          .or. abs(2.0d0*f) .gt. abs(dxold*dedt_tot)) then
        t_new = sqrt(lo*hi)
     else
        t_new = t - f/dedt_tot
     end if
     dx = t - t_new

     if (abs(dx) .le. 1.0d-12*t) then
        xtemp = t_new
        ! the bracket collapsed without meeting the target.  At the lower end (eps
        ! below the cold curve) T stays there and eps is kept.  Anywhere else there is
        ! no root: report it unless the residual is small.
        if (t_new .gt. lo_in*(1.0d0 + 1.0d-9) .and. &
             abs(f) .gt. 1.0d-6*max(abs(xenr),abs(xenr-e_offset))) then
           write(*,*) 'bracketed_temp: no root, zone ', i, ' rho, T, eps, residual', xrho, t_new, xenr, f
           keyerr = 667
        end if
        return
     end if
     t = t_new
  end do

  write(*,*) 'bracketed_temp: no convergence for zone ', i
  write(*,*) '  rho, ye, target eps = ', xrho, xye, xenr
  write(*,*) '  last T [MeV], residual = ', t, f
  write(*,*) '  bracket [MeV]          = ', lo, hi
  write(*,*) '  abar, zbar, ychg, ds_ion, e_offset   = ', abar, zbar, e_offset
  xtemp  = t_start
  keyerr = 667

end subroutine bracketed_temp

! ---------------------------------------------------------------------------
! The composite state at a KNOWN temperature t_mev.  Only the backend(s) selected
! by the weight are evaluated.  dedt is the blended heat capacity (per MeV, the
! nuc_eos convention; the Helmholtz cv is per Kelvin and converted here);
! dedt_tot additionally carries the (e_nuc - e_helm) dw/dT term, i.e. it is the
! full derivative of the composite energy used by composite_temp.
! ---------------------------------------------------------------------------
subroutine composite_state(xrho,t_mev,xye,abar,zbar,ychg,ds_ion,e_offset,rfeps, &
     e,p,ent,cs2,dedt,dpderho,dpdrhoe,dedt_tot,munu,keyerr)

  use GR1D_module, only: temp_mev_to_kelvin, eos_switch, eos_blend_mode, &
       rho_eos_low, rho_eos_high, mev_to_erg, amu_cgs
  use eosmodule, only: eos_tempmin
  implicit none

  real*8,  intent(in)  :: xrho, t_mev, xye, abar, zbar, ychg, ds_ion, e_offset, rfeps
  real*8,  intent(out) :: e, p, ent, cs2, dedt, dpderho, dpdrhoe, dedt_tot
  real*8,  intent(out) :: munu   ! the table's mu_nu where w > 0, else 0 [MeV]
  integer, intent(out) :: keyerr

  real*8 :: w, dwdt, tk, t_n, e_n, p_n, ent_n, cs2_n, dedt_n, dpde_n, dpdr_n, munu_n
  real*8 :: e_h, p_h, ent_h, cs2_h, dedt_h, dpde_h, dpdr_h, t_nuc_min
  real*8 :: xw, lw, wl, wll, sfac, df, dp, pT_n, pT_h, er_n, er_h, pr_n, pr_h, pT, pr, er

  keyerr = 0
  munu = 0.0d0
  tk = t_mev * temp_mev_to_kelvin
  t_nuc_min = 1.0001d0*eos_tempmin

  call composite_weight(xrho, t_mev, w, dwdt)

  if (w .gt. 0.0d0) then
     ! below the table's lowest temperature nuc_eos is taken at that temperature
     ! (only reachable with eos_switch = "rho"; the thermal part there is
     ! negligible next to the degenerate electrons).  e_n is then flat in T.
     t_n = max(t_mev, t_nuc_min)
     call nuc_eos_short(xrho,t_n,xye,e_n,p_n,ent_n,cs2_n,dedt_n, &
          dpde_n,dpdr_n,munu_n,1,keyerr,rfeps)
     munu = munu_n
     if (t_mev .lt. t_nuc_min) dedt_n = 0.0d0
  end if
  if (w .lt. 1.0d0) then
     call eval_helm(xrho,tk,abar,zbar,ychg,e_offset,e_h,p_h,ent_h,cs2_h,dedt_h,dpde_h,dpdr_h)
     dedt_h = dedt_h * temp_mev_to_kelvin   ! cv per Kelvin -> per MeV
     ent_h  = ent_h + ds_ion
  end if

  if (w .le. 0.0d0) then
     e = e_h; p = p_h; ent = ent_h; cs2 = cs2_h
     dedt = dedt_h; dpderho = dpde_h; dpdrhoe = dpdr_h
     dedt_tot = dedt
  else if (w .ge. 1.0d0) then
     e = e_n; p = p_n; ent = ent_n; cs2 = cs2_n
     dedt = dedt_n; dpderho = dpde_n; dpdrhoe = dpdr_n
     dedt_tot = dedt
  else
     e       = w*e_n    + (1.0d0-w)*e_h
     p       = w*p_n    + (1.0d0-w)*p_h
     ent     = w*ent_n  + (1.0d0-w)*ent_h
     cs2     = w*cs2_n  + (1.0d0-w)*cs2_h
     dedt    = w*dedt_n + (1.0d0-w)*dedt_h
     dpderho = w*dpde_n + (1.0d0-w)*dpde_h
     dpdrhoe = w*dpdr_n + (1.0d0-w)*dpdr_h
     ! full derivative of the blended energy: dw/dT (per MeV) from composite_weight
     dedt_tot = dedt + (e_n - e_h) * dwdt
     if (eos_switch .eq. 'rho' .and. eos_blend_mode .eq. 2) then
        ! f = w f_n + (1-w) f_h with w(rho) and f = e - T s. e and s are then the
        ! blends above, and P = rho^2 df/drho gets the term rho (dw/dlnrho)(f_n - f_h).
        ! The derivatives follow from p(rho,T), with de/drho|T = (p - T dp/dT)/rho^2.
        lw   = log(rho_eos_high/rho_eos_low)
        xw   = log(xrho/rho_eos_low)/lw
        wl   = 30.0d0*xw**2*(1.0d0-xw)**2/lw                           ! dw/dlnrho
        wll  = 60.0d0*xw*(1.0d0-xw)*(1.0d0-2.0d0*xw)/lw**2             ! d2w/dlnrho2
        sfac = mev_to_erg/amu_cgs                    ! k_B per baryon times MeV -> erg/g
        df   = (e_n - e_h) - t_mev*sfac*(ent_n - ent_h)
        dp   = p_n - p_h
        pT_n = dpde_n*dedt_n
        pT_h = dpde_h*dedt_h
        er_n = (p_n - t_mev*pT_n)/xrho**2
        er_h = (p_h - t_mev*pT_h)/xrho**2
        pr_n = dpdr_n + dpde_n*er_n
        pr_h = dpdr_h + dpde_h*er_h
        p    = p + xrho*wl*df
        pT   = w*pT_n + (1.0d0-w)*pT_h - xrho*wl*sfac*(ent_n - ent_h)
        pr   = w*pr_n + (1.0d0-w)*pr_h + 2.0d0*wl*dp/xrho + (wl + wll)*df
        er   = (p - t_mev*pT)/xrho**2
        dpderho = pT/dedt
        dpdrhoe = pr - dpderho*er
        cs2  = dpdrhoe + dpderho*p/xrho**2
     end if
  end if

end subroutine composite_state

! ---------------------------------------------------------------------------
! Helmholtz EOS at known temperature tk [K], CGS in/out like nuc_eos_short.  The
! composition's nuclear mass excess (get_energy_offset) is passed as e_offset so
! the returned energy is on the nuc_eos zero point.  cs2 is the NEWTONIAN
! gam1*p/rho; the relativistic correction is applied by the caller, as for nuc_eos.
! ---------------------------------------------------------------------------
subroutine eval_helm(rho,tk,abar,zbar,ychg,e_offset,enr,prs,ent,cs2,dedt,dpderho,dpdrhoe)

  use wlHelmholtzEOS, only: HelmholtzStateType, HelmEOS
  implicit none

  real*8, intent(in)  :: rho, tk, abar, zbar, ychg, e_offset
  real*8, intent(out) :: enr, prs, ent, cs2, dedt, dpderho, dpdrhoe

  type(HelmholtzStateType) :: st

  st % rho      = rho
  st % T        = tk
  st % abar     = abar
  st % zbar     = zbar
  st % ye       = zbar/abar
  st % ychg     = ychg
  st % e_offset = e_offset
  call HelmEOS(st)

  enr     = st % e
  prs     = st % p
  ent     = st % s
  cs2     = st % gam1 * st % p / st % rho   ! Newtonian cs^2 [cm^2/s^2]
  dedt    = st % cv
  dpderho = st % dpde
  dpdrhoe = st % dpdr_e

end subroutine eval_helm

! ---------------------------------------------------------------------------
! Weight of nuc_eos in the composite EOS, and dw/dT [1/MeV].  xrho in g/cc,
! t_mev in MeV.  Helmholtz only below 1.2*eos_rhomin (no nuclear table there).
!   eos_switch = "T"  : 0 below T_eos_low, 1 above T_eos_high, linear in between
!   eos_switch = "rho": linear in log(rho) between rho_eos_low and rho_eos_high,
!                       independent of T (dwdt = 0), so e(T) is monotone.  Below
!                       its lowest temperature nuc_eos is evaluated at that
!                       temperature (composite_state).
! ---------------------------------------------------------------------------
subroutine composite_weight(xrho, t_mev, w, dwdt)

  use GR1D_module, only: T_eos_high, T_eos_low, temp_mev_to_kelvin, &
       eos_switch, rho_eos_low, rho_eos_high, eos_blend_mode
  use eosmodule, only: eos_rhomin
  implicit none

  real*8, intent(in)  :: xrho, t_mev
  real*8, intent(out) :: w, dwdt

  real*8 :: tk

  w    = 0.0d0
  dwdt = 0.0d0
  if (xrho .lt. 1.2d0*eos_rhomin) return

  if (eos_switch .eq. 'rho') then
     w = max(0.0d0, min(1.0d0, &
          log(xrho/rho_eos_low)/log(rho_eos_high/rho_eos_low)))
     if (eos_blend_mode .ge. 1) w = w**3*(10.0d0 - 15.0d0*w + 6.0d0*w**2)   ! quintic smoothstep
  else
     tk = t_mev * temp_mev_to_kelvin
     if (tk .ge. T_eos_high) then
        w = 1.0d0
     else if (tk .gt. T_eos_low) then
        w    = (tk - T_eos_low) / (T_eos_high - T_eos_low)
        dwdt = temp_mev_to_kelvin / (T_eos_high - T_eos_low)
     end if
  end if

end subroutine composite_weight

! ---------------------------------------------------------------------------
! Rest-mass contribution of the composition [erg/g], added to the Helmholtz
! thermal energy so its zero-point matches the (rescaled) nuc_eos table:
!     e_offset = c^2 sum_i Y_i Delta_i / m_u ,   Delta_i = M_i(atomic) - A_i m_u
! ---------------------------------------------------------------------------
subroutine get_energy_offset(Y, e_offset)

  use GR1D_module, only: clite, eos_amu, m_e_mev
  use composition, only: nspec, nuclei_mass_excess, zion
  implicit none

  real*8, intent(in) :: Y(nspec)
  real*8, intent(out) :: e_offset

  ! ATOMIC mass excesses (composition stores nuclear ones, so the Z electron
  ! masses go back in). This matches the rescaled nuc_eos table, whose zero
  ! includes the electrons.
  e_offset = clite**2/eos_amu * sum((nuclei_mass_excess + zion*m_e_mev) * Y)

end subroutine get_energy_offset
#endif
#endif

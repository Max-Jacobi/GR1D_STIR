! Network-NSE on Helmholtz vs the raw SFHo table for several species sets
! (burn/nse_sets.dat: A Z BE[MeV] nuclear mass excess[MeV] g name). Same zero as SFHo.
! usage: ./nse_sets table.h5 helm_table.dat
program nse_sets
  use nse, only: nse_solve_core
  use wlHelmholtzEOS
  implicit none
  character(len=512) :: tab, helm
  character(len=40) :: name, sn
  type(HelmholtzStateType) :: st
  real*8 :: rho,t,ye,e,p,s,cs2,dedt,dpderho,dpdrhoe,xa,xh,xn,xp,abar,zbar,mue,mun,mup,muhat,elo,eh,ph,xnn
  real*8, allocatable :: Y(:),a(:),z(:),be(:),me(:),g(:)
  real*8, parameter :: rhos(3) = (/1d8,1d9,6d9/), yes(5) = (/0.5d0,0.49d0,0.48d0,0.46d0,0.44d0/)
  real*8, parameter :: mevg = 1.60217733d-6/1.66053873d-24, kb = 8.61733d-11, tk(2) = (/3.5d9,5.8d9/)
  integer :: ir,iy,k,ierr,keyerr,n,is,i
  call get_command_argument(1,tab); call get_command_argument(2,helm)
  call readtable(trim(tab)); call ReadHelmTable(trim(helm))
  open(11,file='burn/nse_sets.dat')
  do is=1,3
     read(11,*) n,name
     allocate(Y(n),a(n),z(n),be(n),me(n),g(n))
     do i=1,n; read(11,*) a(i),z(i),be(i),me(i),g(i),sn; enddo
     write(*,'(/,2a)') '# species set: ',trim(name)
     write(*,'(a)') '#   rho    Ye   X_n(free) abar_net abar_tab  e_helm-e_tab@5.8e9K[MeV/b]  P_h/P_t  e_lo(3.5e9)-e_hi(5.8e9)'
     do ir=1,3; do iy=1,5
        rho = rhos(ir); ye = yes(iy)
        do k=1,2
           call nse_solve_core(a,z,be,g,rho,tk(k),ye,Y,ierr)
           st%rho=rho; st%T=tk(k); st%abar=1d0/sum(Y); st%zbar=sum(z*Y)/sum(Y); st%ye=st%zbar/st%abar
           st%e_offset = mevg*sum(me*Y); call HelmEOS(eos_input_rt,st)
           if (k.eq.1) elo = st%e
        enddo
        eh = st%e; ph = st%p; xnn = sum(Y,mask=(a.eq.1d0.and.z.eq.0d0))
        t = tk(2)*kb
        call nuc_eos_full(rho,t,ye,e,p,s,cs2,dedt,dpderho,dpdrhoe,xa,xh,xn,xp,abar,zbar,mue,mun,mup,muhat,1,keyerr,1d-10)
        write(*,'(1p,e8.1,0p,f6.2,f10.4,2f9.2,f16.4,f17.4,f12.4,i4)') rho,ye,xnn,st%abar,1d0/(xn+xp+xa/4d0+xh/max(abar,1d0)),(eh-e)/mevg,ph/p,(elo-e)/mevg,ierr
     enddo; enddo
     deallocate(Y,a,z,be,me,g)
  enddo
end program

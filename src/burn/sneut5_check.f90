! Driver for check_sneut5_mesa.py: reads "T[K] rho[g/cc] abar zbar" lines from
! stdin, writes snu [erg/g/s] per line.
program sneut5_check
  use sneut_module, only: sneut5
  implicit none
  real(8) :: t, rho, abar, zbar, snu
  integer :: ios
  do
     read(*,*,iostat=ios) t, rho, abar, zbar
     if (ios /= 0) exit
     call sneut5(t, rho, abar, zbar, snu)
     write(*,'(es23.15)') snu
  end do
end program

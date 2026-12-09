!-*-f90-*-
program GR1D
    	 
#ifdef HAVE_OMP
  use omp_lib
#endif
  use GR1D_module
  use timers
  implicit none

  real(8) :: t1, t2

  CALL GetThisTime(t_start)
  timer_code = t_start

  !Welcome to GR1D
  write(*,*) "#################################################"
  write(*,*) "#################################################"
  write(*,*) "########### GR1D SPHERICAL HYDRO v2 #############"
  write(*,*) "######### Now with Neutrino Transport ###########"
  write(*,*) "################# Nov ??, 2014 ##################"
  write(*,*) "#################################################"

#ifdef HAVE_OMP
  write(*,*) "Running with", omp_get_max_threads(), "cores"
#else
write(*,*) "Running in serial mode, you sure you don't want OMP?"
#endif
  ! Call problem setup and allocate/initialize variables 
  call start
  write(*,*) "Done with initial data :-)"

  write(*,*) "Begin time integration loop:"
  IntegrationLoop: do
     ! a restart file is written after SetTimeStep and holds its results; calling
     ! it again would redo the EOS temperature solve and change dt at round-off
     if (restart_skip_timestep) then
        restart_skip_timestep = .false.
     else
        call SetTimeStep
     endif
     call handle_output

    ! Integrate
     CALL GetThisTime(t1)
     call Step(dt)
     CALL GetThisTime(t2)
     timer_step = timer_step + (t2 - t1)

     call postStep_analysis
     ! primitives are the state between steps (Step starts with prim2con)
     if (t_flip.ge.0.0d0 .and. time.ge.t_flip) then
        v1 = -v1
        v = -v
        t_flip = -1.0d0
        write(*,*) "all velocities reversed at t =", time
     endif
     call flush(6)

  enddo IntegrationLoop
      
  write(*,*) "Shutting down!"
  write(*,*) " "

  call PrintTimers()

end program GR1D

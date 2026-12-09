! burn.F90
!
! Units:  rho [g/cc], T [K], X [mass fractions], edot [erg/g/s], e_released [erg/g]
! Convention: pynet RHS takes mass fractions X and returns dY/dt (Y = X/A).
!             We convert X->Y on entry and Y->X on exit.
! Energy: integrated via trapezoidal rule using ener_gener_f output.
! Integrator: single backward-Euler step with Newton-Raphson; LAPACK dgesv solves
!             the linear system at each Newton iteration.
! Ye: networks with weak rates (net33, aprox31) change sum(Z*Y); the caller moves the hydro ye
!     with it and takes the neutrino energy e_nu of burn_substep out of eps (Step.F90).

module burn

  use pynet, only: nspec, aion, zion, &
                   rhs_f, jac_f, ener_gener_f, network_init

  implicit none
  private

  public :: burn_init, burn_rhs, burn_state, burn_newton, burn_substep

  integer,  parameter :: max_newton = 50
  real(8),  parameter :: newton_tol = 1.0d-10
  real(8),  parameter :: ye_tol     = 1.0d-8

  ! burn_substep: a substep is rejected if a species with X above substep_xfloor
  ! changes by more than substep_tol (relative; absolute below the floor)
  real(8),  parameter :: substep_tol    = 0.1d0
  real(8),  parameter :: substep_xfloor = 1.0d-4
  real(8),  parameter :: substep_hmin   = 1.0d-12   ! smallest substep / dt
  integer,  parameter :: max_substeps   = 100000    ! attempts, incl. rejected

contains

  ! ---------------------------------------------------------------------------
  subroutine burn_init()
    call network_init()
  end subroutine burn_init

  ! ---------------------------------------------------------------------------
  ! Single RHS + energy evaluation (no time integration).
  !   in : rho, T, X(nspec) mass fractions
  !   out: dYdt(nspec) [mol/g/s], edot [erg/g/s]
  subroutine burn_rhs(rho, T, X, dYdt, edot)
    real(8), intent(in)  :: rho, T, X(nspec)
    real(8), intent(out) :: dYdt(nspec), edot
    real(8) :: enuc, enu_weak

    enu_weak = 0.0d0
    dYdt     = 0.0d0
    call rhs_f(rho, T, X, dYdt, enu_weak)
    call ener_gener_f(dYdt, enuc)
    edot = enuc + enu_weak
  end subroutine burn_rhs

  ! ---------------------------------------------------------------------------
  ! Advance composition over hydro substep dt.
  !   in : rho, T, X_in(nspec), dt [s]
  !   out: X_out(nspec), e_released [erg/g], ierr (0=ok), Ye_out (optional)
  subroutine burn_state(rho, T, X_in, dt, X_out, e_released, ierr, Ye_out)
    real(8), intent(in)            :: rho, T, X_in(nspec), dt
    real(8), intent(out)           :: X_out(nspec), e_released
    integer, intent(out)           :: ierr
    real(8), intent(out), optional :: Ye_out

    real(8) :: Y(nspec), Ye_in, Ye_out_loc
    logical :: ok

    ierr = 0

    ! X -> Y
    Y = X_in / aion
    Ye_in = sum(zion * Y)

    call burn_newton(rho, T, Y, dt, e_released, ok)
    if (.not. ok) ierr = 1

    ! floor negatives
    where (Y < 0.0d0) Y = 0.0d0

    ! Y -> X and renormalize if needed
    X_out = Y * aion
    if (abs(sum(X_out) - 1.0d0) > 1.0d-10) X_out = X_out / sum(X_out)

    ! Ye conservation check
    Ye_out_loc = sum(zion * (X_out / aion))
    if (abs(Ye_out_loc - Ye_in) > ye_tol) &
      write(*,'(a,es10.3)') "burn WARNING: Ye drift =", Ye_out_loc - Ye_in

    if (present(Ye_out)) Ye_out = Ye_out_loc

  end subroutine burn_state

  ! ---------------------------------------------------------------------------
  ! Integrate the composition over dt at fixed rho, T with adaptive backward-Euler
  ! substeps (burn_newton).  A substep is halved if Newton fails or the mass
  ! fractions change by more than substep_tol, and grows by at most 2x otherwise.
  ! Still first order: this bounds the error per substep, it does not raise the order.
  !   nsub      : number of accepted substeps
  !   converged : .false. only if the substep fell below substep_hmin*dt or
  !               max_substeps attempts were used; Y then holds the state reached.
  !   e_nu      : energy carried off by the neutrinos of the weak rates over dt [erg/g], >= 0
  subroutine burn_substep(rho, T, Y, dt, converged, nsub, e_nu)
    real(8), intent(in)    :: rho, T, dt
    real(8), intent(inout) :: Y(nspec)
    logical, intent(out)   :: converged
    integer, intent(out)   :: nsub
    real(8), intent(out), optional :: e_nu

    real(8) :: Ynew(nspec), tdone, h, change, enu
    integer :: ntry
    logical :: ok

    converged = .false.
    nsub  = 0
    tdone = 0.0d0
    h     = dt
    if (present(e_nu)) e_nu = 0.0d0
    do ntry = 1, max_substeps
      h = min(h, dt - tdone)
      Ynew = Y
      call burn_newton(rho, T, Ynew, h, converged=ok, enu=enu)
      change = 0.0d0
      if (ok) change = maxval(abs(Ynew - Y)*aion / max(Y*aion, substep_xfloor))
      if (ok .and. change <= substep_tol) then
        Y     = Ynew
        if (present(e_nu)) e_nu = e_nu - enu*h
        tdone = tdone + h
        nsub  = nsub + 1
        if (tdone >= dt*(1.0d0 - 1.0d-14)) then
          converged = .true.
          return
        end if
        h = h * min(2.0d0, 0.8d0*substep_tol/max(change, 1.0d-30))
      else
        h = 0.5d0*h
        if (h < substep_hmin*dt) return
      end if
    end do
  end subroutine burn_substep

  ! ---------------------------------------------------------------------------
  ! Backward-Euler step with Newton-Raphson.
  ! Solves  Y^{n+1} - Y^n - dt*f(Y^{n+1}) = 0
  ! using   [I - dt*J] * delta = -(Y^k - Y^n - dt*f(Y^k))
  ! Energy via trapezoidal: e = 0.5*(edot_in + edot_out)*dt, only if e_step is
  ! present (costs two extra network evaluations; burn_substep does not need it)
  ! enu: neutrino loss rate of the weak rates at the new state [erg/g/s], <= 0 (last Newton iterate)
  subroutine burn_newton(rho, T, Y, dt, e_step, converged, enu)
    real(8), intent(in)    :: rho, T, dt
    real(8), intent(inout) :: Y(nspec)     ! in: Y^n; out: Y^{n+1}
    real(8), intent(out), optional :: e_step, enu
    logical, intent(out)   :: converged

    real(8) :: Y_n(nspec), Y_k(nspec), X_k(nspec)
    real(8) :: f_n(nspec), f_k(nspec), delta(nspec)
    real(8) :: J(nspec,nspec), A(nspec,nspec)
    real(8) :: enu_weak, enuc_n, enuc_k
    real(8) :: res
    integer :: iter, info, ipiv(nspec), i

    converged = .false.
    Y_n = Y
    Y_k = Y

    ! edot at start
    if (present(e_step)) then
      X_k = Y_n * aion
      f_n = 0.0d0; enu_weak = 0.0d0
      call rhs_f(rho, T, X_k, f_n, enu_weak)
      call ener_gener_f(f_n, enuc_n)
      enuc_n = enuc_n + enu_weak
    end if

    do iter = 1, max_newton
      X_k = Y_k * aion
      f_k = 0.0d0; enu_weak = 0.0d0
      call rhs_f(rho, T, X_k, f_k, enu_weak)

      J = 0.0d0
      call jac_f(rho, T, X_k, J)

      ! A = I - dt*J
      A = -dt * J
      do i = 1, nspec
        A(i,i) = A(i,i) + 1.0d0
      end do

      ! rhs = -(Y_k - Y_n - dt*f_k)
      delta = -(Y_k - Y_n - dt * f_k)

      call dgesv(nspec, 1, A, nspec, ipiv, delta, nspec, info)
      if (info /= 0) return

      Y_k = Y_k + delta

      ! absolute floor 1d-4 on the scale: with a purely relative test trace
      ! species (Y ~ 1d-9, changing sign between iterates) never converge
      res = maxval(abs(delta) / (abs(Y_k) + 1.0d-4))
      if (res < newton_tol) then
        converged = .true.
        exit
      end if
    end do

    ! no message here: burn_substep retries with a smaller step
    if (.not. converged) return

    ! edot at end
    if (present(e_step)) then
      X_k = Y_k * aion
      f_k = 0.0d0; enu_weak = 0.0d0
      call rhs_f(rho, T, X_k, f_k, enu_weak)
      call ener_gener_f(f_k, enuc_k)
      enuc_k = enuc_k + enu_weak

      e_step = 0.5d0 * (enuc_n + enuc_k) * dt
    end if
    if (present(enu)) enu = enu_weak
    Y = max(Y_k, 1.0d-50)   ! same floor as after advection

  end subroutine burn_newton

end module burn

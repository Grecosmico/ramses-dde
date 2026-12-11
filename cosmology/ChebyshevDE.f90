! Chebyshev function
module ChebyshevDE
  implicit none
  
contains

! Constants for a >= a_max
subroutine As(C0, C1, C2, C3, A0, A1, A2)
    implicit none
    real(kind=8), intent(in)  :: C0, C1, C2, C3
    real(kind=8), intent(out) :: A0, A1, A2
    
    A0 = -3.0d0*C0 + (33.0d0*C1)/7.0d0 + (11121.0d0*C3)/343.0d0 - (579.0d0*C2)/49.0d0 + 3.0d0
    A1 = 147.0d0*C1 - 756.0d0*C2 + 2523.0d0*C3
    A2 = 84.0d0*C2 - 600.0d0*C3
end subroutine As

! Constants for a < a_max
subroutine Ds(C0, C1, C2, C3, D0, D1, D2, D3)
    implicit none
    real(kind=8), intent(in) :: C0, C1, C2, C3
    real(kind=8), intent(out) :: D0, D1, D2, D3
    
    D0 = -(27.0d0/7.0d0)*(C1 + 4.0d0*C2 + 9.0d0*C3)
    D1 = 3.0d0*C0 + (579.0d0*C2)/49.0d0 - (33.0d0*C1)/7.0d0 - (11121.0d0*C3)/343.0d0 - 3.0d0
    D2 = -3.0d0*(C0 + C1 + C2 + C3 - 1.0d0)/sqrt(2.0d0)
    D3 = -6.0d0*C1 + (132.0d0*C2)/7.0d0 - (2414.0d0*C3)/49.0d0
end subroutine Ds

subroutine BD(D0, D1, D2, D3, B0, B1, Delta2)
    implicit none
    real(kind=8), intent(in) :: D0, D1, D2, D3
    real(kind=8), intent(out) :: B0, B1, Delta2
    
    B0 = (2.0d0/9.0d0)**D1 * exp(D3) - 1.0d0
    B1 = 2.0d0**(D1 + 0.5d0) * 9.0d0**(-D1) * exp(D3) * D2
    Delta2 = -(1.0d0 - (9.0d0/2.0d0)**D1 * exp(-D3))/(D2**2 + D0)
end subroutine BD

! Add these:
function dadtau_optimized(axp_tau, O_mat_0, OvacC, O_k_0) result(res)
    real(kind=8), intent(in) :: axp_tau, O_mat_0, OvacC, O_k_0
    real(kind=8) :: res, a3
    a3 = axp_tau**3
    res = sqrt(abs(a3 * (O_mat_0 + OvacC * a3 + O_k_0 * axp_tau)))  ! Added abs() for safety
end function

function dadt_optimized(axp_t, O_mat_0, OvacC, O_k_0) result(res)
    real(kind=8), intent(in) :: axp_t, O_mat_0, OvacC, O_k_0
    real(kind=8) :: res, a3
    a3 = axp_t**3
    res = sqrt((1.0D0/axp_t) * (O_mat_0 + OvacC * a3 + O_k_0 * axp_t))
end function

! function to get O_vac_C
function O_vac_C(a, amin, C0, C1, C2, C3, O_vac_0) result(res)
    implicit none
    real(kind=8), intent(in) :: a, amin, C0, C1, C2, C3, O_vac_0
    real(kind=8) :: res
    real(kind=8) :: A0, A1, A2, D0, D1, D2, D3, B0, B1, Delta2
    real(kind=8) :: z, zmax, u, exp_term, gaussian
    
    ! Convert scale factor to redshift
    z = (1.0d0/a) - 1.0d0
    zmax = (1.0d0/amin) - 1.0d0  ! redshift corresponding to amin
    
    if (a <= amin) then  ! Equivalent to z >= zmax
        call Ds(C0, C1, C2, C3, D0, D1, D2, D3)
        call BD(D0, D1, D2, D3, B0, B1, Delta2)
        
        u = log((1.0d0 + z)/(1.0d0 + zmax))
        gaussian = exp(-u**2/Delta2)
        res = O_vac_0 * (1.0d0 + (B1*u + B0) * gaussian)
        
    else  ! z < zmax case
        call As(C0, C1, C2, C3, A0, A1, A2)
        
        exp_term = (-4.0d0/343.0d0) * (A1*z + A2*z**2 + 64.0d0*C3*z**3)
        res =  O_vac_0 * (z + 1.0d0)**A0 * exp(exp_term)
    end if
end function O_vac_C

subroutine friedmann_chebyshev(O_mat_0, O_vac_0, O_k_0, alpha, axp_min, amin, C0, C1, C2, C3, &
                   axp_out, hexp_out, tau_out, t_out, ntable)
 !use ChebyshevDE
  implicit none
  integer, intent(in) :: ntable
  real(kind=8), intent(in) :: O_mat_0, O_vac_0, O_k_0, alpha, axp_min, amin, C0, C1, C2, C3
  real(kind=8), intent(out), dimension(0:ntable) :: axp_out, hexp_out, tau_out, t_out
  
  ! Local variables
  real(kind=8) :: axp_tau, axp_t, axp_tau_pre, axp_t_pre
  real(kind=8) :: dtau, dt, tau, t, OvacC
  integer :: nstep, nout, nskip
  
  ! Initialize nskip (adjust as needed for output frequency)
  !nskip = 1

  ! Validate cosmological parameters
  if (abs(O_mat_0 + O_vac_0 + O_k_0) .ne. 1.0D0) then
    write(*,*) 'Error: Non-physical cosmological constants. Sum must be 1.0.'
    write(*,*) 'O_mat_0 + O_vac_0 + O_k_0 =', O_mat_0 + O_vac_0 + O_k_0
    stop
  end if

  ! Initialize variables
  axp_tau = 1.0D0
  axp_t = 1.0D0
  tau = 0.0D0
  t = 0.0D0
  nstep = 0

  !--------------------------------------------------
  ! First integration pass: evolve to axp_min
  !--------------------------------------------------
  do while ((axp_tau >= axp_min) .or. (axp_t >= axp_min))
    nstep = nstep + 1
    
    ! Compute Chebyshev-modified vacuum energy ONCE per step
    OvacC = O_vac_C(axp_tau, amin, C0, C1, C2, C3, O_vac_0)

    ! Update conformal time (tau)
    dtau = alpha * axp_tau / dadtau_optimized(axp_tau, O_mat_0, OvacC, O_k_0)
    axp_tau_pre = axp_tau - dadtau_optimized(axp_tau, O_mat_0, OvacC, O_k_0) * dtau / 2.0D0
    axp_tau = axp_tau - dadtau_optimized(axp_tau_pre, O_mat_0, OvacC, O_k_0) * dtau
    tau = tau - dtau

    ! Update physical time (t)
    dt = alpha * axp_t / dadt_optimized(axp_t, O_mat_0, OvacC, O_k_0)
    axp_t_pre = axp_t - dadt_optimized(axp_t, O_mat_0, OvacC, O_k_0) * dt / 2.0D0
    axp_t = axp_t - dadt_optimized(axp_t_pre, O_mat_0, OvacC, O_k_0) * dt
    t = t - dt
    
    ! Check for numerical stability
    if (abs(dtau) < 1.0d-30 .or. abs(dt) < 1.0d-30) then
        print *, "Warning: Extremely small timesteps"
        exit
    end if
    
    ! Check if values are becoming NaN
    if (axp_tau /= axp_tau .or. axp_t /= axp_t) then  ! NaN check
        print *, "NaN detected in integration"
        exit
    end if
    
  end do
   
  nskip = nstep / ntable
  !--------------------------------------------------
  ! Second pass: store results at intervals
  !--------------------------------------------------
  axp_tau = 1.0D0
  axp_t = 1.0D0
  tau = 0.0D0
  t = 0.0D0
  nstep = 0
  nout = 0

  ! Store initial conditions
  t_out(nout) = t
  tau_out(nout) = tau
  axp_out(nout) = axp_tau
  hexp_out(nout) = dadtau_optimized(axp_tau, O_mat_0, &
                  O_vac_C(axp_tau, amin, C0, C1, C2, C3, O_vac_0), O_k_0) / axp_tau
                  
  do while ((axp_tau >= axp_min) .or. (axp_t >= axp_min))
    nstep = nstep + 1
    
    ! Safety check
    !if (nstep > 1000000) then
    !    print *, "Warning: Exceeded maximum steps (1,000,000)"
    !    exit
    !end if
    
    ! Compute Chebyshev-modified vacuum energy ONCE per step
    OvacC = O_vac_C(axp_tau, amin, C0, C1, C2, C3, O_vac_0)

    ! Update conformal time (tau)
    dtau = alpha * axp_tau / dadtau_optimized(axp_tau, O_mat_0, OvacC, O_k_0)
    axp_tau_pre = axp_tau - dadtau_optimized(axp_tau, O_mat_0, OvacC, O_k_0) * dtau / 2.0D0
    axp_tau = axp_tau - dadtau_optimized(axp_tau_pre, O_mat_0, OvacC, O_k_0) * dtau
    tau = tau - dtau

    ! Update physical time (t)
    dt = alpha * axp_t / dadt_optimized(axp_t, O_mat_0, OvacC, O_k_0)
    axp_t_pre = axp_t - dadt_optimized(axp_t, O_mat_0, OvacC, O_k_0) * dt / 2.0D0
    axp_t = axp_t - dadt_optimized(axp_t_pre, O_mat_0, OvacC, O_k_0) * dt
    t = t - dt
    
    !if (mod(nstep,1000) == 0) then
    !  print *, "Step:", nstep, "a_tau:", axp_tau, "a_t:", axp_t, &
    !           "dtau:", dtau, "dt:", dt
    !end if

    ! Store results at intervals
    if (mod(nstep, nskip) == 0) then
      nout = nout + 1
      if (nout > ntable) then
        print *, "Error: Too many output points (max=", ntable, ")"
        exit
      end if
      t_out(nout) = t
      tau_out(nout) = tau
      axp_out(nout) = axp_tau
      hexp_out(nout) = dadtau_optimized(axp_tau, O_mat_0, OvacC, O_k_0) / axp_tau
    end if
  end do

  ! Ensure last point is stored
  t_out(ntable) = t
  tau_out(ntable) = tau
  axp_out(ntable) = axp_tau
  hexp_out(ntable) = dadtau_optimized(axp_tau, O_mat_0, &
                  O_vac_C(axp_tau, amin, C0, C1, C2, C3, O_vac_0), O_k_0) / axp_tau

end subroutine friedmann_chebyshev

end module ChebyshevDE

!  MODULE ROOT_IMP

!***************************************************************************
!*                                                                         *
!* Module: root_imp.f90                                                    *
!* Version: 1.0                                                            *
!* By: Mette Olufsen, Math-Tech                                            *
!* Last modified: 14. Jan. 1997                                            * 
!*                                                                         *
!* Contains subroutines and functions needed to compute the impedance at   *
!* the root of a structured tree (with constant asymmetry-ratio and a      *
!* geometry where the size of all branches depends of the radius of the    *
!* branch at the root of the tree.                                         *
!*                                                                         *
!***************************************************************************
module root_imp
use f90_tools     ! Contains several tools used for when computing FFT.
implicit none

private
public impedance  ! The subroutine called from the c-program arteries.cxx
                  ! (the driver routine)
public impedance_init, impedance_close


! The number of generations in the structured tree
! integer, parameter   :: Maxgen = 100
integer  :: Maxgen
! The asymmetry ratio of the structured tree
! real(lng), parameter :: asym   = 0.4048

! Exponent in radius relation.
! real(lng), parameter :: expo   = 2.7_lng
! real(lng) :: betacc
! real(lng) :: alphacc
! real(lng) :: expo
! real(lng) :: asym
! A temporary matrix for storing root impedances in parts of the
! structured tree, those which are repeated because of the constant
! asymmetry ratio.
! complex(lng)         :: Computed(0:Maxgen,0:Maxgen)
complex(lng), allocatable   :: Computed(:,:)
complex(lng), allocatable   :: Z_om(:)

integer localmax


contains

! x = sqrt(i) Wo.  The Womersley factor 1 - 2 J1(i*x)/(i*x J0(i*x))
! equals I2(x)/I0(x) by DLMF 10.27.6 and 10.29.1.  Compute that
! quotient directly, avoiding both DC cancellation and overflow.
pure function womersley_factor(wom) result(f)
  real(lng), intent(in) :: wom
  complex(lng) :: f, b, term0, term2, sum0, sum2
  integer :: k
  real(lng) :: odd2

  term0 = 1.0_lng
  sum0 = term0
  if (wom < 24.0_lng) then
    ! DLMF 10.25.2, b = x^2/4. All nonzero frequencies have arg(x)=pi/4.
    b = cmplx(0.0_lng, wom*wom/4.0_lng, lng)
    term2 = b/2.0_lng
    sum2 = term2
    do k = 1, 96
      term0 = term0*b/(k*k)
      term2 = term2*b/(k*(k+2))
      sum0 = sum0+term0
      sum2 = sum2+term2
      if (abs(term0) <= epsilon(wom)*abs(sum0)) exit
    end do
  else
    ! DLMF 10.40.1, 10.17.1. Cancel the common exp(x)/sqrt(2*pi*x)
    ! before evaluation, and recur in the scaled series with b=1/(8*x).
    b = cmplx(1.0_lng,-1.0_lng,lng)/(sqrt(2.0_lng)*8.0_lng*wom)
    term2 = 1.0_lng
    sum2 = term2
    do k = 1, 24
      odd2 = real((2*k-1)**2,lng)
      term0 = term0*b*(odd2/k)
      term2 = term2*b*((odd2-16.0_lng)/k)
      sum0 = sum0+term0
      sum2 = sum2+term2
      if (max(abs(term0),abs(term2)) <= epsilon(wom)) exit
    end do
  end if
  f = sum2/sum0
end function womersley_factor

!***************************************************************************
!*                                                                         *
!* Function: Z0func                                                        *
!* Version: 1.0                                                            *
!* By: Mette Olufsen, Math-Tech                                            *
!* Last modified: 14. Jan. 1997                                             * 
!*                                                                         *
!* Computes the impedance as a function of Omega using a recursive         *
!* formula for a asymmetric tree with constant asymmetry-ratio.            *
!*                                                                         *
!* This subroutine is called from function comp_imp by:                    *
!*                                                                         *
!* Z0func (omega_k,alpha_pow,beta_pow,ff*,rho,mu,r_root,r_min,Lr,Fr2,q,g)  *
!*                                                                         *
!* where:                                                                  *
!*                                                                         *
!* Z0func    Returns the frequency dep. impedance (Z0) from an asym. tree. *
!* omega_k   Frequency for which to compute Z0.                            *
!* alpha_pow The power of alpha in the structured tree.                    *
!* beta_pow  The power of beta in the structured tree.                     *
!* ff*       Constants to model Eh/r = ff1*exp(ff2*r)+ff3, g/cm/s^2.       *
!* ff*       Constants to model Eh/r=-ff1*tanh(ff2*(r-ff3))+ff4, g/cm/s^2. *
!* rho       The density of the blood, g/cm^3.                             *
!* mu        Bloodplasma viscosity, g/cm/s.                                *
!* r_root    The input radius at the root of the structured tree, cm.      *
!* r_min     The minimum bottom radius, gives the order of the tree, cm.   *
!* Lr        Characteristic length scale (radius), cm.                     *
!* Fr2       The squared Froude number.                                    *
!* q         Characteristic flow-rate, cm^3/s.                              * 
!* g         The gravitational force, cm/s^2.                              *
!*                                                                         *
!***************************************************************************
recursive function Z0func (omega_k,alpha_b,beta_b,alpha_pow,beta_pow,ff1,ff2,ff3,rho,mu,r_root,r_min,trm_rst,Lr,Fr2,q,g) result (Z0)
implicit none

  real(lng), intent(in) :: alpha_b, beta_b
  integer, intent(in)   :: alpha_pow, beta_pow
  real(lng), intent(in) :: omega_k,ff1,ff2,ff3,rho,mu,r_root,r_min,trm_rst,Lr,Fr2,q,g
  
  integer      :: generations
  real(lng)    :: nu, r, r_d, l, lrr, A, A_d, D, wom
  !real(lng)   :: w, w_d, wrr
  real(lng)    :: beta, alpha
  complex(lng) :: i, g_omega, c_omega, kappa, Z0, ZL, Zl_0, Zr_0, t1, t2, Fj, sn, cs

  ! Physical constants.
  i     = cmplx(0.0_lng,1.0_lng,lng) ! The complex unit.

  lrr   = 50.0_lng                   ! Length to radius ratio.
  !wrr  = 0.154_lng                  ! Wall-thickness to radius ratio.

  beta  = (beta_b)**beta_pow  ! Scaling parameter.
  alpha = (alpha_b)**alpha_pow   ! do.
  !beta  = (betacc)**beta_pow
  !alpha = (alphacc)**alpha_pow
  !write(*,*) 'Beta', beta**(1.0d0/beta_pow)
  !write(*,*) 'Alpha',alpha**(1.0d0/alpha_pow)

  generations = alpha_pow + beta_pow  ! The current generation.

  r_d  = alpha*beta*r_root     ! Radius at root, cm.
  A_d  = pi*r_d**2             ! Cross-sectional area, cm^2.
  !w_d = wrr*r_d               ! Wall-thickness, cm.
  r    = r_d                   ! Radius at root, dimension-less.
  A    = A_d                   ! Cross-sectional area, dimension-less.
  l    = lrr*r                 ! Length of vessel segment.
  !w   = w_d                   ! Wall-thickness.
  !mu  = mu_pl*(v1/(v2 + exp(-v3*r_d)) + v4) ! If viscous dependend mu
  nu   = mu/rho                ! Kinematic blood viscosity, cm^2/s.
  D    = 1/(ff1*exp(ff2*r_d)+ff3)*3*A_d/2 ! Distensibility.
  wom  = r_d*sqrt(omega_k/nu)  ! Womersleys parameter.

  if (wom == 0) then
    ! Poiseuille limit, no Bessel division at zero.
    g_omega = 0.0_lng
    c_omega = 0.0_lng
  else
    Fj = sqrt(womersley_factor(wom))
    g_omega = sqrt(D*A/rho)*Fj
    c_omega = sqrt(A/D/rho)*Fj
  end if

  ! Temporary function of omega_k. 
   if (omega_k /= 0) then
    kappa  = omega_k*l/c_omega
  else
    kappa   = 0.0
  end if

  ! Determine the resistance of the root of the terminal branches.
  ! if (generations >= Maxgen) 
  if (r <= r_min) then
    if (generations >= localmax) then
      localmax = generations
    end if
    if (generations >= Maxgen) then
      write (*,*) 'Generations level exceeded'
    end if
    ZL = trm_rst
  else
    ! Get Z0 recursively at reduced frequencies.
    if (abs(Computed(alpha_pow+1, beta_pow)) /= 0.0) then
      Zl_0 = Computed(alpha_pow+1, beta_pow)
    else  
      Zl_0 = Z0func (omega_k,alpha_b,beta_b, alpha_pow+1,beta_pow,ff1,ff2,ff3,rho,mu,r_root,r_min,trm_rst,Lr,Fr2,q,g)
    end if

    if (abs(Computed(alpha_pow, beta_pow+1)) /= 0.0) then
      Zr_0 = Computed(alpha_pow, beta_pow+1)
    else
      Zr_0 = Z0func (omega_k,alpha_b,beta_b,alpha_pow,beta_pow+1,ff1,ff2,ff3,rho,mu,r_root,r_min,trm_rst,Lr,Fr2,q,g)
    end if

    ! Prediction of the resulting impedance from the recursion formula.
    ZL = rho*g*Lr/(q/Zl_0 + q/Zr_0)
  end if
 
  ! Finally get Z0(omega) as theoretically derived.
  if (g_omega /= 0.0) then 
    if (aimag(kappa) < -20.0_lng) then
      ! Scale both i*sin(kappa) and cos(kappa) by 2*exp(-i*kappa).
      sn = 1.0_lng - exp(-2.0_lng*i*kappa)
      cs = 1.0_lng + exp(-2.0_lng*i*kappa)
    else
      sn = i*sin(kappa)
      cs = cos(kappa)
    end if
    t1 = sn/g_omega + cs*ZL
    t2 = cs + g_omega*sn*ZL
    Z0   = q/(rho*g*Lr)*(t1/t2)
  else 
    Z0   = q/(rho*g*Lr)*(8*mu*l/(A*r**2) + ZL)
  end if

  Computed(alpha_pow,beta_pow) = Z0
end function Z0func



!***************************************************************************
!*                                                                         *
!* Function: comp_imp                                                      *
!* Version: 1.0                                                            *
!* By: Mette Olufsen, Math-Tech                                            *
!* Last modified: 14. Jan. 1997                                            * 
!*                                                                         *
!* Compute the impedance using a recursive formula for an asymmetric       *
!* tree.                                                                   *
!*                                                                         *
!* This subroutine is called from subroutine impedance by:                 *
!*                                                                         *
!* Z_om = comp_imp (N,Omega,ff*,rho,mu,r_root,Lr,Fr2,q,g)                  *
!*                                                                         *
!* comp_imp  Returns frequency dependent impedances (Z_om) at the root of  *
!*           the structured asymmetric tree.                               *
!* N         Number of frequencies (in Omega).                             *  
!* Omega     A vector containing N frequencies.                            *
!* ff*       Constants to model Eh/r=ff1*exp(ff2*r)+ff3, g/cm/s^2.         *
!* ff*       Constants to model Eh/r=-ff1*tanh(ff2*(r-ff3))+ff4, g/cm/s^2. *
!* rho       The density of the blood, g/cm^3.                             *
!* mu        Bloodplasma viscosity, g/cm/s.                                *
!* r_root    The input radius at the root of the structured tree, cm.      *
!* Lr        Characteristic length scale (radius), cm.                     *
!* Fr2       The squared Froude number.                                    *
!* q         Characteristic flow-rate, cm^3/s.                             *
!* g         The gravitational force, cm/s^2.                              *
!*                                                                         *
!* This function routine is a driver routine that uses Z0func to compute   *
!* Z_om at each generation.                                                *
!*                                                                         *
!***************************************************************************
function comp_imp (N,Omega,alpha_b,beta_b,trm_rst,ff1,ff2,ff3,rho,mu,r_root,r_min,Lr,Fr2,q,g) result (Z_om)
implicit none

  integer, intent(in)       :: N
  real(lng), intent(in)     :: alpha_b,beta_b
  real(lng), intent(in)     :: Omega(:),trm_rst,ff1,ff2,ff3,rho,mu,r_root,Lr,Fr2,q,g,r_min
  complex(lng)              :: temp, Z_om(N)
  integer                   :: k, center

  ! Centered bins start at -floor(N/2).  For even N only the negative
  ! Nyquist bin is stored.  For odd N both endpoints are a conjugate pair.
  center = N/2+1
  do k = 0, N/2
    Computed = 0.0_lng
    ! Period is scaled by q/Lr**3, Z0func uses physical seconds.
    temp = Z0func(Omega(center+k)*q/Lr**3,alpha_b,beta_b,0,0,ff1,ff2,ff3,rho,mu,r_root,r_min,trm_rst,Lr,Fr2,q,g)
    if (center+k <= N) Z_om(center+k) = temp
    if (k > 0) Z_om(center-k) = conjg(temp)
  end do
end function comp_imp


!***************************************************************************
!*                                                                         *
!* Subroutine: impedance                                                   *
!* Version: 1.0                                                            *
!* By: Mette Olufsen, Math-Tech                                            *
!* Last modified: 14. Jan. 1997                                            * 
!*                                                                         *
!*                                                                         *
!* Compute the Impedance as a function of space and time at the root of a  *
!* structured tree.                                                        *
!*                                                                         *
!* This subroutine is called from the c++ subroutine arteries.cxx whenever *
!* a new end-tube (of the tree of larger arteries) is constructed. We then *
!* use the resulting impedances to get a time-dependent boundary-condition.*
!* It is called by:                                                        *
!*                                                                         *
!* Impedance (tmstps,Tper,ff*,rho,mu,r_root,r_min,z_xt,Lr,Fr2,q,g)         *
!*                                                                         *
!* where:                                                                  *
!*                                                                         *
!* tmstps    Number of sample points in time (Must be a power of 2)!       *
!* Tper      The period of the simulation, s.                              *
!* ff*       Constants to model Eh/r = ff1*exp(ff2*r)+ff3, g/cm/s^2.       *
!* ff*       Constants to model Eh/r=-ff1*tanh(ff2*(r-ff3))+ff4, g/cm/s^2. *
!* rho       Blood density, g/cm^3.                                        *
!* mu        Bloodplasma viscosity, g/cm/s.                                *
!* r_root    The radius of the root of the structured tree, cm.            *
!* r_min     The terminal radius of the structured tree, cm.               *
!* z_xt      Will return the impedances at the root of the structured tree *
!*           in the time domain.                                           *
!* Lr        Characteristic length scale (radius), cm.                     *
!* Fr2       The squared Froude number.                                    *
!* q         Characteristic flow-rate, cm^3/s.                             *
!* g         The gravitational force, cm/s^2.                              *
!*                                                                         *
!***************************************************************************
subroutine impedance (tmstps,Period,alpha_b,beta_b,ff1,ff2,ff3,rho,mu,r_root,r_min,y_xt,Lr,Fr2,q,g,trm_rst,spectrum)
implicit none
INCLUDE 'fftw3.f'
  integer,   intent(in)      :: tmstps
  real(lng), intent(in)      :: alpha_b,beta_b
  real(lng), intent(in)      :: Period,ff1,ff2,ff3,rho,mu,Lr,Fr2,q,g,r_root,r_min,trm_rst
  real(lng), intent(out) :: y_xt(tmstps)
  real(lng), optional, intent(out) :: spectrum(3,tmstps)
  integer :: j
  real(lng) :: df, Omega(2*(tmstps/2)+1)
  complex(lng) :: Y_hat(tmstps), out(tmstps)
  integer*8 plan    ! fftw3 plan
  
  ! Physical parameters
  df = 2*pi/Period
  Omega = (/ (j*df, j=-tmstps/2, tmstps/2) /)
  localmax = 0
  ! Compute the impedance at the root of the structured tree.
  Z_om =comp_imp (tmstps,Omega,alpha_b,beta_b,trm_rst,ff1,ff2,ff3,rho,mu,r_root,r_min,Lr,Fr2,q,g)
  ! FFTW's unnormalised backward transform divided by the period
  ! supplies weights for the discrete convolution multiplied by dt.
  if (present(spectrum)) then
    ! Raw centered frequencies (rad/s) and dimensional cgs impedance.
    spectrum(1,:) = Omega(1:tmstps)*q/Lr**3
    spectrum(2,:) = real(Z_om,lng)*rho*g*Lr/q
    spectrum(3,:) = aimag(Z_om)*rho*g*Lr/q
  end if
  Y_hat = FFTshift(1/Z_om)/Period
  if (mod(tmstps,2) == 0) Y_hat(tmstps/2+1) = real(Y_hat(tmstps/2+1),lng)

  call dfftw_plan_dft_1d(plan,tmstps,Y_hat,out,FFTW_BACKWARD,FFTW_ESTIMATE)
  if (plan == 0) then
    y_xt = -1.0_lng  ! rejected by the positive zero-lag check
    return
  end if
  call dfftw_execute_dft(plan, Y_hat, out)
  call dfftw_destroy_plan(plan)
  y_xt = real(out, lng)
end subroutine impedance


subroutine impedance_init (tmstps, Maxgens)

  integer,   intent(in)  :: tmstps, Maxgens
  call impedance_close()
  allocate(Z_om(tmstps))
  allocate(Computed(0:Maxgens, 0:Maxgens))
  Maxgen = Maxgens

end subroutine impedance_init


subroutine impedance_close 

  if (allocated(Z_om)) deallocate(Z_om)
  if (allocated(Computed)) deallocate(Computed)
    
end subroutine impedance_close

end module root_imp




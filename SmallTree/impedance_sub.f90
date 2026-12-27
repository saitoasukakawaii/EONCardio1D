subroutine impedance_driver(tmstps,Period,alpha_b,beta_b,ff1,ff2,ff3,rho,mu,r_root,r_min,y_xt,Lr,Fr2,q,g,trm_rst)
  use f90_tools
  use root_imp 
  implicit none

  integer, intent(in)    :: tmstps
  real(lng), intent(in)  :: alpha_b,beta_b
  real(lng), intent(in)  :: Period,ff1,ff2,ff3,rho,mu,r_root,r_min,Lr,Fr2,q,g,trm_rst
  real(lng), intent(out) :: y_xt(tmstps)


  call impedance (tmstps,Period,alpha_b,beta_b,ff1,ff2,ff3,rho,mu,r_root,r_min,y_xt,Lr,Fr2,q,g,trm_rst)
end subroutine impedance_driver

! The solver publishes the diagnostics with all other staged results.
subroutine impedance_spectrum_driver(n,period,a,b,f1,f2,f3,rho,mu,r0,rmin,y,lr,fr2,q,g,rterm,spectrum)
  use f90_tools
  use root_imp
  implicit none
  integer, intent(in) :: n
  real(lng), intent(in) :: period,a,b,f1,f2,f3,rho,mu,r0,rmin,lr,fr2,q,g,rterm
  real(lng), intent(out) :: y(n), spectrum(3,n)
  call impedance(n,period,a,b,f1,f2,f3,rho,mu,r0,rmin,y,lr,fr2,q,g,rterm,spectrum)
end subroutine impedance_spectrum_driver

program fftw_smoke
  implicit none
  include 'fftw3.f'
  integer*8 plan
  complex*16 x(4), y(4)
  x = (0d0,0d0)
  x(1) = (1d0,0d0)
  call dfftw_plan_dft_1d(plan,4,x,y,FFTW_BACKWARD,FFTW_ESTIMATE)
  call dfftw_execute_dft(plan,x,y)
  call dfftw_destroy_plan(plan)
  if (maxval(abs(y-(1d0,0d0))) .gt. 1d-12) stop 1
end program

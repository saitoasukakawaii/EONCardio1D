subroutine impedance_init_driver(tmstps, Maxgens)
  use f90_tools
  use root_imp 
  implicit none

  integer, intent (in) :: tmstps, Maxgens

  call impedance_init(tmstps, Maxgens)

end subroutine impedance_init_driver

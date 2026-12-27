subroutine impedance_init_driver(tmstps, Maxgens)
  use f90_tools
  use root_imp 
  implicit none

  integer, intent (in) :: tmstps, Maxgens

  call impedance_init(tmstps, Maxgens)

end subroutine impedance_init_driver

subroutine impedance_close_driver()
  use root_imp, only: impedance_close
  implicit none
  call impedance_close()
end subroutine impedance_close_driver

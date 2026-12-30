module def_structure
  use nrtype
  implicit none
  
  type location
    real(kind = dp) :: lon, lat, xeast, ynorth, depth, vel, qinv, stderr_x, stderr_y, stderr_depth
  end type location

end module def_structure

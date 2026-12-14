module param_mod
  ! Maximum number of cores <= number of domains = 10 * 2^(2*DOMAIN_LEVEL)
  ! PATCH_LEVEL = ROOT_LEVEL - DOMAIN_LEVEL >= 2
  ! Total nodes = 10 * 2^(2*MIN_LEVEL) 
  ! 640 Domains whose root patch is the coarsest computational level J5
  ! (needs grids/<grid_type>_root_J05_D0640.bin, written from the param_J5 grid by tools/j5_root)
  integer, parameter :: DOMAIN_LEVEL = 3 ! determines maximum cores and PATCH_LEVEL
  integer, parameter :: MIN_LEVEL    = 5 ! coarsest grid
  integer, parameter :: ROOT_LEVEL   = MIN_LEVEL ! level of the root patch of each Domain (computational)
end module param_mod

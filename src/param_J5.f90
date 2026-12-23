module param_mod
  ! Maximum number of cores <= number of domains = 10 * 2^(2*DOMAIN_LEVEL)
  ! PATCH_LEVEL = ROOT_LEVEL - DOMAIN_LEVEL >= 2
  ! Total nodes = 10 * 2^(2*MIN_LEVEL) 
  integer, parameter :: DOMAIN_LEVEL = 2 ! determines maximum cores and PATCH_LEVEL
  integer, parameter :: MIN_LEVEL    = 5 ! coarsest grid
  integer, parameter :: ROOT_LEVEL   = MIN_LEVEL - 1 ! level of the root patch of each Domain (non-computational scaffold when < MIN_LEVEL)
end module param_mod

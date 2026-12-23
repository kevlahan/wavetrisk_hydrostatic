module param_mod
  ! Maximum number of cores <= number of domains = 10 * 2^(2*DOMAIN_LEVEL)
  ! PATCH_LEVEL = ROOT_LEVEL - DOMAIN_LEVEL >= 2
  ! Total nodes = 10 * 2^(2*MIN_LEVEL)
  ! Computational-root layout: 2560 Domains whose root patch is the coarsest computational level J7, four times the
  ! Domains of param_J7 (PATCH_LEVEL 3, as param_J7). Its coarsest grid is that of param_J7, made at start-up
  ! from the same grid files (root_startup_mod); no other files are needed (docs/manual.md section 2.3)
  integer, parameter :: DOMAIN_LEVEL = 4 ! determines maximum cores and PATCH_LEVEL
  integer, parameter :: MIN_LEVEL    = 7 ! coarsest grid
  integer, parameter :: ROOT_LEVEL   = MIN_LEVEL ! level of the root patch of each Domain (computational)
end module param_mod

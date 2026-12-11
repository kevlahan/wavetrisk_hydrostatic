program climate
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Climate simulation using Held and Suarez (1994) or Simple Physics (Hourdin 1993) subgrid scale model
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use kind_mod,   only : dp
  use shared_mod, only : DAY, JOULE, KELVIN, KG, KM, METRE, N_VARIABLE, RAD, SECOND, &
       Hdim, Ldim, Mudim, Pdim, Tdim, Tempdim, Thetadim, Udim, &
       adapt_dt, c_g, c_p, c_s, c_v, compressible, default_thresholds, gamma, grav_accel, &
       kappa, Laplace_divu, level_start, log_min_mass, max_depth, max_level, min_level, omega, p_0, &
       physics_model, physics_type, R_d, radius, &
       ref_density, ref_density_air, run_id, time, time_end, uniform, vtk_grid, wave_speed, zlevels

  use adapt_mod,           only : WT_after_step 
  use arch_mod,            only : finalize, init_arch_mod, rank
  use comm_mpi_mod,        only : configure_boundary_cache, init_comm_mpi_mod, start_timing, stop_timing, write_load_conn
  use domain_mod,          only : sol, trend, wav_coeff
  use init_physics_mod,    only : convecAdj_model, diurnal, obliquity, radiation_model, soil_model, turbulence_model
  use checkpoint_mod,      only : dump_adapt_mpi 
  use io_vtk_mod,          only : write_and_export
  use main_mod,            only : initialize, time_step
  use multi_level_mod,     only : configure_flux_exchange, configure_velocity_sweep, &
       configure_rhs_batch, trend_ml
  use std_atm_profile_mod, only : std_surf_pres

  use test_case_mod,       only : assign_functions, dz, initialize_seed, print_log, print_test_case_parameters,  &
       read_test_case_parameters, T_0, topo_test, total_cpu_time, u_0

  implicit none

  logical :: qualified_solver

  ! Initialize mpi, shared variables and domains
  call init_arch_mod 
  call init_comm_mpi_mod
  call read_test_case_parameters   

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Numerical method parameters
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !Laplace_divu = 1
  adapt_dt                 = .false.                          ! adapt time step
  if (physics_type == "Held_Suarez") adapt_dt = .false.
  compressible             = .true.                           ! compressible equations
  default_thresholds       = .false.                          ! thresholding type
  log_min_mass             = .true.                           ! compute minimum mass at each dt (for checking stability issues)
  topo_test                = .false.                          ! no physics model stationary flow test
  uniform                  = .false.                          ! hybrid vertical grid (based on A, B coefficients)
  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Local test case parameters (default values for many parameters set in physics module)
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (.not. topo_test) physics_model = .true.                 ! use physics model sub-step (type is determined in input)

  ! Simple physics sub-models
  obliquity                = 23.5_dp                          ! seasons
  convecAdj_model          = .true.                           ! convective adjustment module
  diurnal                  = .true.                           ! diurnal cycle
  soil_model               = .true.                           ! include soil model
  radiation_model          = .true.                           ! radiation module
  turbulence_model         = .true.                           ! vertical diffusion module
  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Standard (shared) parameters
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  c_p                      = 1004     * JOULE/(KG*KELVIN)     ! specific heat at constant pressure
  grav_accel               = 9.8      * METRE/SECOND**2       ! gravitational acceleration 
  omega                    = 7.292e-5 * RAD/SECOND            ! Earth's angular velocity
  R_d                      = 287      * JOULE/(KG*KELVIN)     ! set to a whole number
  radius                   = 6371     * KM                    ! mean radius of the Earth
  ref_density              = ref_density_air                  ! reference density of air
  T_0                      = 285      * KELVIN                ! reference temperature (simple physics)
  u_0                      =  30      * METRE/SECOND          ! geostrophic velocity
  
  ! Derived quantities
  c_v                      = c_p - R_d                        ! specific heat at constant volume c_v = c_p - R_d
  gamma                    = c_p / c_v                        ! heat capacity ratio
  kappa                    = R_d / c_p                        ! kappa

  max_depth                = R_d * T_0 / grav_accel           ! scale height for dry air
  dz                       = max_depth / dble (zlevels)       ! representative layer height

  c_s                      = sqrt (gamma * (R_d * T_0) )      ! acoustic wave speed
  c_g                      = sqrt (grav_accel * max_depth)    ! gravity wave speed
  wave_speed               = max (c_g, c_s)                   ! wave speed used for CFL number 
  
  call std_surf_pres (0.0_dp, p_0)                            ! reference pressure (USA standard atmosphere model)
  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Dimensional scaling
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  Tdim                     = 1  * DAY                         ! time scale
  Ldim                     = u_0 * Tdim                       ! length scale
  Hdim                     = max_depth                        ! vertical length scale
  Pdim                     = p_0                              ! pressure scale
  Tempdim                  = T_0                              ! temperature scale (both theta and T from DYNAMICO)
  
  Mudim                    = ref_density * dz                 ! mu scale
  Thetadim                 = ref_density * dz * Tempdim       ! Theta scale
  Udim                     = u_0                              ! velocity scale 

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Initialization
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Solver paths. Cached boundary plans, skipping the repeated site-969 flux exchange and the
  ! single parent velocity-source sweep give byte-identical results on the qualified J5-J7
  ! configuration (Laplace_divu = 2). Other configurations keep the original paths until they
  ! are qualified. The layer-batched Laplacian pre-pass with the fused 968/973 exchange is
  ! qualified the same way. WT_BOUNDARY_CACHE, WT_FLUX_969, WT_VELOCITY_SWEEP and WT_RHS_BATCH override.
  qualified_solver = Laplace_divu == 2 .and. min_level == 5 .and. max_level == 7
  call configure_boundary_cache (prefer_cached=qualified_solver)
  call configure_flux_exchange  (prefer_skip=qualified_solver)
  call configure_velocity_sweep (prefer_single=qualified_solver)
  call configure_rhs_batch      (prefer_batch=qualified_solver)

  call assign_functions
  call initialize_seed
  call initialize (run_id)
  call print_test_case_parameters

  ! Save initial tendencies in prognostic variables when testing topography
  if (topo_test .and. time_end < 1e-16_dp) then
     if (rank == 0) write (6,'(a)') "Saving trend data"

     call trend_ml (sol(1:N_VARIABLE,1:zlevels), trend(1:N_VARIABLE,1:zlevels))
     sol = trend
     call write_and_export (vtk_grid)
     
     ! Save checkpoint with trend data for spectrum computation
     call WT_after_step (sol, wav_coeff, level_start-1)
     call write_load_conn (0)
     call dump_adapt_mpi  (0)
  end if
  
  total_cpu_time = 0.0_dp
  open (unit = 12, file = trim(run_id)//'_log', action = 'WRITE', form = 'FORMATTED', position = 'APPEND')
  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Run simulation
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
  if (rank == 0) write (6,'(a)') &
       '----------------------------------------------------- Start simulation run &
       & ------------------------------------------------------'
  do while (time < time_end)
     call start_timing ; call time_step; call stop_timing
     call print_log
  end do
  close (12)
  if (rank == 0) write (6,'(a,es11.4)') 'Total cpu time = ', total_cpu_time
  call finalize
end program climate

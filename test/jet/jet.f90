program jet
  ! Baroclinic jet test case based on the beta plane configuration in Soufflet et al (Ocean Modelling 98, 36-50, 2016)
  
  use kind_mod
  use shared_mod
  use main_mod
  use time_integr_mod
  use test_case_mod
  
  implicit none

  integer :: cp_zonal ! checkpoint whose zonal means have been written
  logical :: resumed_zonal
  
  ! Initialize mpi, shared variables and domainss
  call init_arch_mod 
  call init_comm_mpi_mod

  ! Read test case parameters
  call read_test_case_parameters

  ! Parameters defining domain (based on beta-plane values)
  soufflet           = .false.                         ! set radius to exactly match Soufflet domain
  if (soufflet) then
     lat_c           = 30d0                            ! centre of zonal channel (in degrees)
     width           = 2000d0 * KM                     ! zonal channel width
     L_jet           = 0.8d0 * width                   ! width of jet transition region
     beta            = 1.6d-11 / (METRE * SECOND)      ! beta parameter
     f0              = 1d-4    / SECOND                ! Coriolis parameter
     omega           = f0 / (2d0*sin(lat_c*DEG))       ! planet rotation
     radius          = f0 / (beta * tan (lat_c*DEG))   ! planet radius to exactly match Soufflet beta plane
  else
     lat_c           = 30d0                            ! centre of zonal channel (in degrees)
     radius          = 1000d0 * KM                     ! meridional width of zonal channel
     width           = radius                          ! zonal channel width
     L_jet           = 0.4d0 * width                   ! width of jet transition region
     f0              = 1d-4  / SECOND                  ! Coriolis parameter
     omega           = f0 / (2d0*sin(lat_c*DEG))       ! planet rotation
     beta            = 2d0*omega*cos(lat_c*DEG)/radius ! beta parameter
  end if
  
  grav_accel         = 9.80616d0 * METRE/SECOND**2     ! gravitational acceleration 
  ref_density        = 1027.75d0 * KG/METRE**3         ! reference density at depth (maximum density)

  ! Numerical method parameters
  default_thresholds = .true.                          ! use default threshold
  log_min_mass       = .false.                         ! compute minimum mass and mass conservation (if true)
  penalize           = .true.                          ! penalize land regions
  porosity           = 1d-2                            ! porosity used in penalization
  npts_penal         = 4.5d0                           ! number of points to smooth over in penalization
  compressible       = .false.                         ! always run with incompressible equations
  remapscalar_type   = "PPR"                           ! optimal remapping scheme
  remapvelo_type     = "PPR"                           ! optimal remapping scheme
  irebalance         = 4                              ! rebalance interval using charm++/AMPI
  
  ! Time stepping parameters
  timeint_type       = "RK3"                           ! time integration scheme
  adapt_dt           = .false.                         ! adapt time step
  mode_split         = .true.                          ! split barotropic mode if true
  theta1             = 0.8d0                           ! external pressure gradient (1 = fully implicit, 0.5 = Crank-Nicolson) stable if > 0.75
  theta2             = 0.8d0                           ! barotropic flow divergence (1 = fully implicit, 0.5 = Crank-Nicolson) stable if > 0.75
  
  ! Vertical diffusion
  vert_diffuse       = .true.                       
  tke_closure        = .true.
         
  ! Depth and layer parameters
  sigma_z            = .true.                          ! use sigma-z Schepetkin/CROCO type vertical coordinates (pure sigma grid if false)
  coords             = "croco"                         ! grid type for pure sigma grid ("croco" or "uniform")
  max_depth          = -4000d0 * METRE                 ! total depth
  min_depth          = max_depth                       ! minimum depth
  Tcline             =  -100d0 * METRE                 ! thermocline

  ! Land mass parameter
  lat_width          = (width/radius)/DEG              ! width of zonal channel (in degrees)
  
  ! Bottom friction
  bottom_friction_case = 5d-3 / SECOND

  ! Relaxation to initial zonal flow (nudging)
  tau_nudge          = 50d0 * DAY

  ! Wind stress
  tau_0              = 0d0

  ! Equation of state variables
  a_0                = 0.28d0 / CELSIUS
  b_0                = 0d0
  mu_1               = 0d0
  mu_2               = 0d0
  mu_1               = 0d0
  mu_2               = 0d0
  T_ref              = 14d0   * CELSIUS
  
  ! Characteristic scales
  L_pyc              = dz_b(2)                                      ! pycnocline
  drho               = drho_surf(2)                                 ! magnitude of density perturbation
  grav_reduced       = grav_accel * drho/ref_density                ! reduced gravity
  wave_speed         = sqrt (grav_accel*abs(max_depth))             ! inertia-gravity wave speed
  drho_dz            = drho / abs (L_pyc)                           ! approximate density gradient
  bv                 = sqrt (grav_accel * abs(drho_dz)/ref_density) ! Brunt-Vaisala frequency
  
!!$  c1                 = bv * sqrt (abs(max_depth)/grav_accel)/MATH_PI * wave_speed ! first baroclinic mode speed for linear stratification
!!$  Rb                 = bv * abs(max_depth) / (MATH_PI*f0) ! first baroclinic Rossby radius of deformation
  c1                 = sqrt (grav_reduced *  L_pyc)                 ! first baroclinic mode speed for linear stratification
  Rb                 = c1 / f0                                      ! alternate definition of first baroclinic Rossby radius of deformation
  
  Rd                 = wave_speed / f0                              ! barotropic Rossby radius of deformation                    
  
  ! Dimensional scaling
  if (soufflet) then ! velocity scale
     Udim = 0.2d0 * METRE/SECOND              
  else
     Udim = 1d0 * METRE/SECOND
  end if
  Ldim               = L_jet                             ! length scale 
  Tdim               = Ldim/Udim                         ! time scale
  Hdim               = abs (max_depth)                   ! vertical length scale

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! Initialize functions
  call assign_functions
  
  ! Initialize variables
  call initialize (run_id)

  ! Initialize 2D projections and zonal averages
  Nproj = int(sqrt (20.0_dp * 4**min_level)) ! size of 2D projection: Nproj x Nproj/2
  call initialize_projection (Nproj)
  allocate (y2(Ny(1):Ny(2),1:zlevels,1:4),       y2_0(Ny(1):Ny(2),1:zlevels,1:4))
  allocate (zonal(Ny(1):Ny(2),1:zlevels,1:4), zonal_0(Ny(1):Ny(2),1:zlevels,1:4))
  ! Zonal means: the nudging target (zonal_0) and the current means (zonal), updated every 10 steps. A resume reads
  ! them as the saved run had them at its checkpoint
  resumed_zonal = .false.
  if (resume_init >= 0) resumed_zonal = read_zonal_state (cp_idx)
  if (.not. resumed_zonal) then
     call zonal_mean (zonal_0, y2_0) ; zonal = zonal_0 ; y2 = y2_0
  end if
  cp_zonal = cp_idx
  if (tau_nudge > 1e-16_dp .and. resume_init < 0 .and. cp_idx >= 0) call write_zonal_state (cp_idx)

  ! An evolved checkpoint is saved inside time_step, before the nudging: replay that step's nudging
  if (tau_nudge > 1e-16_dp .and. resume_init >= 0 .and. istep_cumul > 0) call nudge

  ! Initialize diagnostic variables
  call init_diagnostics

  ! Save initial conditions
  call print_test_case_parameters

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (rank == 0) write (6,'(A,/)') &
       '----------------------------------------------------- Start simulation run &
       &------------------------------------------------------'
  total_cpu_time = 0d0
  do while (time < time_end)
     call start_timing
     
     call time_step

     if (tau_nudge > 1e-16_dp) then
        if (cp_idx /= cp_zonal) then ! time_step saved a checkpoint: save the zonal means it needs with it
           call write_zonal_state (cp_idx)
           cp_zonal = cp_idx
        end if
        call nudge
     end if

     call stop_timing

     call update_diagnostics
 
     call print_log
  end do
  if (rank == 0) then
     write (6,'(A,ES11.4)') 'Total cpu time = ', total_cpu_time
  end if
  call finalize

contains

  subroutine nudge
    ! Relaxation to the initial zonal flow after a time step. The schedule counts all steps of the run (istep_cumul):
    ! istep restarts at every checkpoint. After a checkpoint, dt is the next step's size: use the step taken
    implicit none

    if (modulo (istep_cumul, 10) == 0) call zonal_mean (zonal, y2)
    call euler_split_step (sol, wav_coeff, trend_nudge, dt_taken) ! a split step (time_integr_mod)
  end subroutine nudge
end program jet




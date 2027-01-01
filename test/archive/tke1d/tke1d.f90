program tke1d
  ! Implements two 1D test cases for TKE closure scheme for vertical diffusion:
  ! Kato and Phillips (1969) boundary layer thickening due to wind stress forcing (no bottom friction)
  ! Willis and Deardorff (1974) free convection due to surface heat flux (no wind stress, no bottom friction)
  ! (see also Zilitinkevich, 1991; Mironov et al., 2000)

  use kind_mod
  use shared_mod
  use main_mod
  use time_integr_mod
  use test_case_mod

  implicit none

  ! Initialize mpi, shared variables and domains
  call init_arch_mod
  call init_comm_mpi_mod

  ! Read test case parameters
  call read_test_case_parameters

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Standard parameters
  radius             = 240     * KM
  omega              = 0       * RAD/SECOND
  grav_accel         = 9.81    * METRE/SECOND**2      ! gravitational acceleration
  p_top              = 0.0_8   * hPa                  ! pressure at free surface
  ref_density        = 1024    * KG/METRE**3          ! reference density at depth
  c_p                = 3991.86795711963 * JOULE/KG/CELSIUS ! specific heat capacity at constant pressure for seawater (TEOS10 value used in NEMO)

  ! Numerical method parameters
  compressible       = .false.                        ! always run with incompressible equations
  mode_split         = .false.                        ! single column: no barotropic mode splitting
  remap              = .false.
  adapt_dt           = .false.                        ! adapt time step
  penalize           = .false.                        ! penalize land regions
  vert_diffuse       = .true.                         ! include vertical diffusion
  tke_closure        = .true.                         ! use TKE closure to determine eddy viscosity and eddy diffusion

  ! No horizontal diffusion
  Laplace_sclr       = 0
  Laplace_divu       = 0
  Laplace_rotu       = 0

  tol = 5d-3

  ! Depth and layer parameters
  sigma_z            = .true.                         ! use sigma-z Schepetkin/CROCO type vertical coordinates (pure sigma grid if false)
  coords             = "croco"                        ! grid type for pure sigma grid ("croco" or "uniform")
  max_depth          = -50 * METRE                    ! total depth
  min_depth          = -50 * METRE                    ! minimum depth

  ! Bottom friction
  bottom_friction_case = 0 / SECOND

  ! Equation of state parameters
  a_0                = 2d-4 / CELSIUS * ref_density
  b_0                = 0.0_8
  lambda_1           = 0.0_8
  lambda_2           = 0.0_8
  mu_1               = 0.0_8
  mu_2               = 0.0_8

  if (kato) then
     u_0             = 0.01 * METRE/SECOND
     tau_0           = ref_density * u_0**2
     N_0             = 0.01 / SECOND
     T_ref           = 16 * CELSIUS
  else
     tau_0           =   0.0_8
     N_0             =   sqrt (a_0/ref_density * grav_accel/10)
     Q_0             = - 100 * WATT / METRE**2 ! Surface heat flux
     T_ref           =   22 * CELSIUS
  end if

  ! Characteristic scales
  wave_speed         = sqrt (grav_accel*abs(max_depth))  ! inertia-gravity wave speed
  drho               = ref_density * N_0**2 * abs(max_depth)/grav_accel ! density difference over the depth

  ! Dimensional scaling
  Udim               = 0.35_8                             ! velocity scale
  Ldim               = radius                             ! length scale
  Tdim               = Ldim/Udim                          ! time scale
  Hdim               = abs (max_depth)                    ! vertical length scale

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Initialize functions
  call assign_functions

  ! Initialize variables
  call initialize (run_id)

  ! Single columns: time_step applies vertical diffusion only
  dt_step => no_dynamics

  ! Save initial conditions
  call print_test_case_parameters

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (rank == 0) write (6,'(A,/)') &
       '----------------------------------------------------- Start simulation run &
       &------------------------------------------------------'
  open (unit=12, file=trim (run_id)//'_log', action='WRITE', form='FORMATTED', position='APPEND')
  total_cpu_time = 0.0_8
  do while (time < time_end)
     call start_timing
     call time_step
     call stop_timing

     call print_log
  end do

  if (rank == 0) then
     close (12)
     write (6,'(A,ES11.4)') 'Total cpu time = ', total_cpu_time
  end if
  call finalize
end program tke1d

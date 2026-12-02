program climate
  use mpi_f08, only : MPI_Wtime, MPI_Query_thread
  use iso_fortran_env, only : int64
  use multi_level_mod, only : configure_flux_exchange, flux_stats, configure_velocity_sweep
  use shared_mod, only : dt, tol, n_active, iremap, iwrite, max_level, threshold, level_end
  use comm_mpi_mod, only : get_timing
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Climate simulation using Held and Suarez (1994) or Simple Physics (Hourdin 1993) subgrid scale model
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use kind_mod,   only : dp
  use shared_mod, only : DAY, JOULE, KELVIN, KG, KM, METRE, N_VARIABLE, RAD, SECOND, &
       Hdim, Ldim, Mudim, Pdim, Tdim, Tempdim, Thetadim, Udim, &
       adapt_dt, c_g, c_p, c_s, c_v, compressible, default_thresholds, gamma, grav_accel, &
       kappa, level_start, log_min_mass, max_depth, omega, p_0, physics_model, physics_type, R_d, radius, &
       ref_density, ref_density_air, run_id, time, time_end, uniform, vtk_grid, wave_speed, zlevels

  use adapt_mod,           only : WT_after_step 
  use arch_mod,            only : finalize, init_arch_mod, rank
  use comm_mpi_mod,        only : init_comm_mpi_mod, start_timing, stop_timing, write_load_conn
  use domain_mod,          only : sol, trend, wav_coeff, grid
  use init_physics_mod,    only : convecAdj_model, diurnal, obliquity, radiation_model, soil_model, turbulence_model
  use checkpoint_mod,      only : dump_adapt_mpi 
  use io_vtk_mod,          only : write_and_export
  use main_mod,            only : initialize, time_step
  use multi_level_mod,     only : trend_ml, rhs_seconds, scalar_seconds, rhs_calls
  use std_atm_profile_mod, only : std_surf_pres

  use test_case_mod,       only : assign_functions, dz, initialize_seed, print_log, print_test_case_parameters,  &
       read_test_case_parameters, T_0, topo_test, total_cpu_time, u_0

  implicit none
  integer, parameter :: control_steps = 40
  integer :: step, unit, mpi_support, level, restore_iwrite
  integer :: mesh(8,0:control_steps), calls(control_steps)
  integer(int64) :: exchange_stats(5,control_steps)
  real(dp) :: started, startup, clocks(3,control_steps), trajectory(2,0:control_steps)
  real(dp), allocatable :: thresholds(:,:,:)
  character(40) :: receipt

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
  call assign_functions
  started = MPI_Wtime()
  call initialize_seed
  call initialize (run_id)
  startup = MPI_Wtime() - started
  call MPI_Query_thread(mpi_support)
  if (abs(tol-0.050000000000000003_dp) > epsilon(tol) .or. adapt_dt .or. abs(dt-103.56320214342861_dp) > 1e-9_dp) &
       error stop 'unexpected area L2 control tolerance or timestep'
  restore_iwrite = iwrite
  call configure_flux_exchange
  call configure_velocity_sweep
  allocate(thresholds(size(threshold,1),zlevels,0:control_steps))
  call record_mesh(0)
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
  do step = 1, control_steps
     if (time >= time_end) error stop 'control reached time_end early'
     rhs_seconds = 0.0_dp
     scalar_seconds = 0.0_dp
     rhs_calls = 0
     flux_stats = 0_int64
     call start_timing
     call time_step
     call stop_timing
     exchange_stats(:,step) = flux_stats
     if (iwrite /= restore_iwrite) error stop 'unexpected output inside the control window'
     clocks(:,step) = [get_timing(), rhs_seconds, scalar_seconds]
     calls(step) = rhs_calls
     call record_mesh(step)
     call print_log
  end do
  write(receipt,'(a,i0,a)') 'control-rank-', rank, '.txt'
  open(newunit=unit,file=trim(receipt),status='new',action='write')
  write(unit,*) rank, mpi_support, startup
  do step = 0, control_steps
     write(unit,*) step, mesh(:,step), trajectory(:,step)
     if (step > 0) write(unit,*) calls(step), clocks(:,step)
  end do
  close(unit)
  write(receipt,'(a,i0,a)') 'flux-969-rank-', rank, '.txt'
  open(newunit=unit,file=trim(receipt),status='new',action='write')
  do step = 1, control_steps
     write(unit,*) step, exchange_stats(:,step)
  end do
  close(unit)
  if (rank == 0) then
     open(newunit=unit,file='thresholds.txt',status='new',action='write')
     do step = 0, control_steps
        do level = 1, zlevels
           write(unit,*) step, level, thresholds(:,level,step)
        end do
     end do
     close(unit)
  end if
  call dump_adapt_mpi(9901)
  close (12)
  if (rank == 0) write (6,'(a,es11.4)') 'Total cpu time = ', total_cpu_time
  call finalize
contains

  subroutine record_mesh(step)
    integer, intent(in) :: step
    integer :: domain, level

    mesh(:,step) = [n_active, level_end, iremap, 0, 0, 0, 0]
    if (size(grid) /= 1 .or. level_start /= 5 .or. max_level /= 7) &
         error stop 'unexpected Domain ownership or levels'
    do domain = 1, size(grid)
       do level = 4, 7
          mesh(level+1,step) = mesh(level+1,step) + grid(domain)%lev(level)%length
       end do
    end do
    trajectory(:,step) = [time, dt]
    thresholds(:,:,step) = threshold(:,1:zlevels)
  end subroutine record_mesh

end program climate

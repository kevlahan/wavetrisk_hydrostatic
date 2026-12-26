module test_case_mod
  
  use mpi_f08
  
  use kind_mod
  use shared_mod
  use arch_mod
  use comm_mpi_mod
  use domain_mod
  use domain_ops_mod
  use geom_mod
  use init_mod
  use utils_mod
  use vert_diffusion_mod
  
  implicit none

  ! Standard variables
  integer  :: resume_init
  real(dp) :: dt_cfl, total_cpu_time 
  real(dp) :: g_earth, H_earth, H_norm, L_norm, U_norm, T_norm

  ! Local variables
  real(dp)                              :: beta, bv, delta_I, delta_M, delta_S, delta_sm
  real(dp)                              :: drho, f0, h_linear, Ku, k_T, lambda0, lambda1, Rd, Rey, Ro, radius_earth
  real(dp)                              :: omega_earth, scale, scale_omega, tau_0, u_wbc, z_linear
  real(dp),                      target :: bottom_friction_case
  real(dp), allocatable, dimension(:,:) :: analytic_data
  logical                               :: aligned
  logical                               :: piecewise_density = .true.
  logical                               :: normalized

  ! Floor of the dynamic Theta thresholds (set_thresholds_case): per unit of mass, no layer's threshold is below theta_floor
  ! times the column's largest. Only layers with (almost) no stratification reach it
  real(dp), parameter                   :: theta_floor = 1e-3_dp

  real(dp)                              :: C_Drake = 0.3_dp
  character(255)                        :: coords         = "uniform" ! not used if sigma_z = .true.
  character(10)                         :: stratification = "tanh"
  
  ! Drake land boundaries
  real(dp),                   parameter  :: lat_max = 60*DEG, lat_min = -35*DEG, lon_min = -15*DEG, lon_max = 15*DEG

  ! Etopo data (etopo smoothing not yet implemented)
  integer                               :: bathy_per_deg
  integer                               :: etopo_res   = 4
  real(4), allocatable, dimension(:,:)  :: etopo_data
  logical                               :: etopo_bathy = .false.
  logical                               :: etopo_coast = .false.


contains

  
  subroutine assign_functions
    ! Assigns generic pointer functions to functions defined in test cases
    implicit none

    ! Standard functions
    apply_initial_conditions => apply_initial_conditions_case
    dump                     => dump_case
    load                     => load_case
    initialize_a_b_vert      => initialize_a_b_vert_case
    initialize_dt_viscosity  => initialize_dt_viscosity_case
    initialize_thresholds    => initialize_thresholds_case
    physics_scalar_flux      => physics_scalar_flux_case
    physics_velo_source      => physics_velo_source_case
    set_thresholds           => set_thresholds_case
    surf_geopot              => surf_geopot_case
    update                   => update_case
    z_coords                 => z_coords_case

    ! Needed for vertical diffusion
    bottom_friction          => bottom_friction_case
    bottom_buoy_flux         => bottom_buoy_flux_case
    top_buoy_flux            => top_buoy_flux_case
    wind_flux                => wind_flux_case
    tau_mag                  => tau_mag_case
  end subroutine assign_functions


  subroutine read_test_case_parameters
    implicit none
    integer, parameter :: fid = 500
    character(255)     :: filename, varname

    ! Find input parameters file name
    if (command_argument_count() >= 1) then
       CALL getarg (1, filename)
    else
       filename = "test_case.in"
    end if
    if (rank == 0) then
       write (6,'(a,a)') "Input file = ", trim (filename)
       open(unit=fid, file=filename, action='READ')
       
       read (fid,*) varname, test_case
       read (fid,*) varname, run_id
       read (fid,*) varname, scale
       read (fid,*) varname, scale_omega
       read (fid,*) varname, stratification
       read (fid,*) varname, max_level
       read (fid,*) varname, zlevels
       read (fid,*) varname, tol
       read (fid,*) varname, dt_write
       read (fid,*) varname, CP_EVERY
       read (fid,*) varname, time_end
       read (fid,*) varname, resume_init
       call read_solver_tol (fid)
       close(fid)
    end if

    call MPI_Bcast (test_case,        255, MPI_BYTE,    0, MPI_COMM_WORLD)
    call MPI_Bcast (run_id,           255, MPI_BYTE,    0, MPI_COMM_WORLD)    
    call MPI_Bcast (scale,              1, MPI_DP,      0, MPI_COMM_WORLD)
    call MPI_Bcast (scale_omega,        1, MPI_DP,      0, MPI_COMM_WORLD)
    call MPI_Bcast (stratification,   255, MPI_BYTE,    0, MPI_COMM_WORLD) 
    call MPI_Bcast (max_level,          1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (zlevels,            1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (tol,                1, MPI_DP,      0, MPI_COMM_WORLD)
    call MPI_Bcast (dt_write,           1, MPI_DP,      0, MPI_COMM_WORLD)
    call MPI_Bcast (CP_EVERY,           1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (time_end,           1, MPI_DP,      0, MPI_COMM_WORLD)
    call MPI_Bcast (resume_init,        1, MPI_INTEGER, 0, MPI_COMM_WORLD) 
    call MPI_Bcast (fine_tol,           1, MPI_DP,      0, MPI_COMM_WORLD)
    call MPI_Bcast (coarse_tol,         1, MPI_DP,      0, MPI_COMM_WORLD)
    
    dt_write = dt_write * DAY
    time_end = time_end * DAY
    resume   = resume_init
  end subroutine read_test_case_parameters


  subroutine read_solver_tol (fid)
    ! Optional line "solver_tol <value>" after the last standard line of the input file: sets both tolerances of the
    ! free-surface solver (fine_tol, coarse_tol). Without it they keep their defaults (shared_mod)
    implicit none
    integer, intent(in) :: fid

    integer        :: ios
    real(dp)       :: val
    character(255) :: line, varname

    do
       read (fid,'(a)',iostat=ios) line
       if (ios /= 0) exit ! end of file
       read (line,*,iostat=ios) varname
       if (ios /= 0) cycle ! blank line
       if (trim (varname) /= "solver_tol") cycle

       read (line,*,iostat=ios) varname, val
       if (ios /= 0) val = -1.0_dp
       if (.not. (val > 0.0_dp .and. val < 1.0_dp)) then
          write (6,'(a,a)') "Input file: solver_tol must be between 0 and 1: ", trim (line)
          call abort_run
       end if
       fine_tol   = val
       coarse_tol = val
    end do
  end subroutine read_solver_tol


  subroutine print_test_case_parameters
    use init_mod
    implicit none

    if (rank==0) then
       write (6,'(a)') &
            '********************************************************** Parameters &
            &************************************************************'
       write (6,'(a)')        "RUN PARAMETERS"
       write (6,'(a,a)')      "test_case                      = ", trim (test_case)
       write (6,'(a,a)')      "run_id                         = ", trim (run_id)
       write (6,'(a,es10.4)') "scale                          = ", scale
       write (6,'(a,es10.4)') "scale_omega                    = ", scale_omega
       write (6,'(a,L1)')     "compressible                   = ", compressible
       write (6,'(a,L1)')     "split_mean_perturbation        = ", split_mean_perturbation
       write (6,'(a,L1)')     "mode_split                     = ", mode_split
       write (6,'(a,L1)')     "penalize                       = ", penalize
       write (6,'(a,es11.4)') "porosity                       = ", porosity
       write (6,'(a,i3)')     "min_level                      = ", min_level
       write (6,'(a,i3)')     "max_level                      = ", max_level
       write (6,'(a,i3)')     "level_fill                     = ", level_fill
       write (6,'(a,i5)')     "number of domains              = ", N_GLO_DOMAIN
       write (6,'(a,i5)')     "number of processors           = ", n_process
       write (6,'(a,i5)')     "DOMAIN_LEVEL                   = ", DOMAIN_LEVEL
       write (6,'(a,i5)')     "PATCH_LEVEL                    = ", PATCH_LEVEL
       write (6,'(a,i3)')     "zlevels                        = ", zlevels
       write (6,'(a,L1)')     "remap                          = ", remap
       write (6,'(a,i3)')     "iremap                         = ", iremap
       write (6,'(a,L1)')     "default_thresholds             = ", default_thresholds
       write (6,'(a,es10.4)') "tolerance                      = ", tol
       write (6,'(a,es10.4)') "Theta threshold floor          = ", theta_floor
       write (6,'(a,i1)')     "optimize_grid                  = ", optimize_grid
       write (6,'(a,L1)')     "adapt_dt                       = ", adapt_dt
       write (6,'(a,es10.4)') "cfl_safety                        = ", cfl_safety
       write (6,'(a,a)')      "timeint_type                   = ", trim (timeint_type)

       write (6,'(/,3(a,i1))') "Laplace_sclr = ", Laplace_sclr, " Laplace_divu = ", Laplace_divu, " Laplace_rotu = ", Laplace_rotu
       if (Laplace_sclr /= 0) &
            write (6,'(3(a,es8.2))') "C_sclr = ",  &
            C_visc(S_MASS,1), " nu_sclr = ", nu_scale (S_MASS,1), " tau_sclr = ", dt_init / C_visc(S_MASS,1) / HOUR
       if (Laplace_divu /= 0) &
            write (6,'(3(a,es8.2))') "C_divu = ",  &
            C_visc(S_DIVU,1), " nu_divu = ", nu_scale (S_DIVU,1), " tau_divu = ", dt_init / C_visc(S_DIVU,1) / HOUR
       if (Laplace_rotu /= 0) &
            write (6,'(3(a,es8.2))') "C_rotu = ",  &
            C_visc(S_ROTU,1), " nu_rotu = ", nu_scale (S_ROTU,1), " tau_rotu = ", dt_init / C_visc(S_ROTU,1) / HOUR

       write (6,'(/,a,L1)')   "vert_diffuse                   = ", vert_diffuse
       write (6,'(a,L1)')     "tke_closure                    = ", tke_closure
       write (6,'(a,es10.4)') "dt_write [d]                   = ", dt_write/DAY
       write (6,'(a,i6)')     "CP_EVERY                       = ", CP_EVERY
       write (6,'(a,es10.4)') "time_end [d]                   = ", time_end/DAY
       write (6,'(a,i6)')     "resume                         = ", resume_init
       write (6,'(a,i3)')     "etopo_res                      = ", etopo_res

       write (6,'(/,a)')      "STANDARD PARAMETERS"
       write (6,'(a,es10.4)') "radius                   [km]  = ", radius / KM
       write (6,'(a,es10.4)') "omega                 [rad/s]  = ", omega
       write (6,'(a,es10.4)') "ref density          [kg/m^3]  = ", ref_density
       write (6,'(a,es10.4)') "grav accel            [m/s^2]  = ", grav_accel

       write (6,'(/,a)')      "TEST CASE PARAMETERS"
       write (6,'(a,a)')      "Linear solver                  = ", linear_solver
       write (6,'(a,es10.4)') "Linear solver tolerance fine   = ", fine_tol
       write (6,'(a,es10.4)') "Linear solver tolerance coarse = ", coarse_tol
       write (6,'(a,a)')      "Stratification                 = ", trim (stratification)
       write (6,'(a,es11.4)') "z_mixed                   [m]  = ", z_mixed
       write (6,'(a,es11.4)') "z_linear                  [m]  = ", z_linear
       write (6,'(a,es11.4)') "max_depth                 [m]  = ", max_depth
       if (sigma_z) then
          write (6, '(a)')    "vertical coordinates           =  hybrid sigma-z"
       else
          write (6,'(a,a)')   "vertical coordinates           = ", trim (coords)
       end if
       write (6,'(a,es11.4)') "density perturbation [kg/m^3]  = ", drho
       write (6,'(a,es11.4)') "Brunt-Vaisala freq      [1/s]  = ", bv
       write (6,'(a,es11.4)') "c0 wave speed           [m/s]  = ", wave_speed
       write (6,'(a,es11.4)') "c1 linear-stratification est.  = ", c1
       if (zlevels >= 2) write (6,'(a,es11.4)') "c1 discrete layer mode  [m/s]  = ", layer_mode_speed (2)
       write (6,'(a,es11.4)') "max wind stress       [N/m^2]  = ", tau_0
       write (6,'(a,es11.4)') "bottom friction         [m/s]  = ", bottom_friction_case
       write (6,'(a,es11.4)') "bottom drag decay time    [d]  = ", abs(max_depth)/bottom_friction_case / DAY
       if (vert_diffuse)  then
          write (6,'(a,l1)')     "tke_closure                    = ", tke_closure
          if (tke_closure) then
             write (6,'(a,es11.4)') "e_min               [m^2/s^2]  = ", e_min
             write (6,'(a,es11.4)') "Kt_min              [m^2/s]    = ", Kt_min
             write (6,'(a,es11.4)') "Kt_max              [m^2/s]    = ", Kt_max
             write (6,'(a,es11.4)') "Kv_min              [m^2/s]    = ", Kv_min
             write (6,'(a,es11.4)') "Kv_max              [m^2/s]    = ", Kv_max
             write (6,'(a,l1)')     "patankar                       = ", patankar
             write (6,'(a,l1)')     "enhance_diff                   = ", enhance_diff
          end if
       elseif (zlevels == 2) then
          write (6,'(a,es11.4)') "Ku                    [m^2/s]  = ", Ku
       end if
       write (6,'(a,es11.4)') "buoyancy relaxation       [d]  = ", 1/k_T / DAY
       write (6,'(a,es8.2)') "Q_sr                   [W/m^2]  = ", Q_sr
       if (abs(Q_sr) <= eps (1.0_dp)) then
          write (6,'(a,es8.2)') "R_lw                            = ", R_lw
          write (6,'(a,es8.2)') "xi_lw                      [m]  = ", xi_lw
          write (6,'(a,es8.2)') "xi_sw                      [m]  = ", xi_sw
       end if
       write (6,'(a,es11.4)') "f0 at 45 deg          [rad/s]  = ", f0
       write (6,'(a,es11.4,/)') "beta at 45 deg       [rad/ms]  = ", beta
       write (6,'(a,es11.4)') "dx_max                   [km]  = ", dx_avg(min_level) / KM
       write (6,'(a,es11.4)') "dx_avg(max_level)        [km]  = ", dx_avg(max_level) / KM
       write (6,'(a,es11.4)') "dt_init                   [s]  = ", dt_init
       write (6,'(/,a,es11.4)') "External scale l0        [km]  = ", lambda0  / KM
       write (6,'(a,es11.4)') "Internal scale l1        [km]  = ", lambda1  / KM
       write (6,'(a,es11.4)') "Inertial layer           [km]  = ", delta_I  / KM
       write (6,'(a,es11.4)') "Munk layer               [km]  = ", delta_M  / KM
       write (6,'(a,es11.4)') "Stommel layer            [km]  = ", delta_S  / KM
       write (6,'(a,es11.4)') "submesoscale             [km]  = ", delta_sm / KM
       write (6,'(a,es11.4)') "Rossby number                  = ", Ro
       write (6,'(a,es11.4)') "Re (delta_I u_wbc / nu)        = ", Rey 
       write (6,'(a,es11.4)') "Resolution of Munk layer       = ", delta_M / dx_avg(max_level)
       write (6,'(a,es11.4)') "Resolution of Taylor scale     = ", delta_I / sqrt(Rey) / dx_avg(max_level)
       write (6,'(a)') &
            '*********************************************************************&
            &************************************************************'

       call print_density
    end if
  end subroutine print_test_case_parameters


  subroutine print_density
    implicit none
    integer                       :: k
    real(dp)                       :: bv, c_k, c1, drho, dz_l, eta, lat, rho, rho_above, z_k, z_s, z_above
    real(dp), dimension(1:zlevels) :: dz
    real(dp), dimension(0:zlevels) :: z
    type(Coord)                   :: x_i

    lat = 0.0_dp ! latitude to evaluate buoyancy
    
    eta = 0.0_dp
    z_s = max_depth
    x_i = sph2cart (0.0_dp, 0.0_dp)

    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = a_vert * eta + b_vert * z_s
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)

    write (6,'(a)') " Layer      z         dz         drho "
    do k = 1, zlevels
       z_k = interp (z(k-1), z(k))
       write (6, '(2x, i2, 4x, 2(es9.2, 1x), es12.5)') &
            k, z_k, dz(k), -ref_density * buoyancy_init (x_i, z_k)
    end do
    
    write (6,'(/,a)') " Interface     z"
    do k = 0, zlevels
       write (6, '(3x, i3, 5x, es9.2)') k, z(k)
    end do

    write (6,'(/,a)') " Interface      V        c1      CFL_c1"
    c1 = 0.0_dp
    do k = 1, zlevels-1
       z_above = interp (z(k),   z(k+1))
       z_k     = interp (z(k-1), z(k))
       dz_l    = z_above - z_k
       
       rho_above = ref_density * (1.0_dp - buoyancy_init (x_i, z_above))
       rho       = ref_density * (1.0_dp - buoyancy_init (x_i, z_k))
       drho      = rho_above - rho
       
       bv = sqrt(grav_accel * abs(drho)/dz_l/rho)
       c_k = bv * abs(max_depth) / MATH_PI
       c1 = max (c1, c_k)
       
       write (6, '(3x, i3, 5x,3(es9.2,1x))') k, bv, c_k, c_k*dt_init/dx_avg(max_level)
    end do
    write (6,'(/,a)') "(c1 above: local N at each interface times the full depth / pi, an upper estimate, not a mode speed)"
    write (6,'(a,2(es10.4,1x))') "Discrete layer modes: external, first baroclinic speed [m/s] = ", &
         layer_mode_speed (1), layer_mode_speed (2)
    write (6,'(a,es8.2)')   "First baroclinic CFL number (dt_init) = ", layer_mode_speed (2)*dt_init/dx_avg(max_level)
    write (6,'(A)') &
         '*********************************************************************&
         &*************************************************************'
  end subroutine print_density


  subroutine print_log
    ! Prints out and saves logged data to a file
    use main_mod, only : dt_taken ! the step just taken (after a checkpoint, dt is the next step's size)
    implicit none

    real(dp) :: timing

    timing = get_timing(); total_cpu_time = total_cpu_time + timing

    if (rank == 0) then
       open (unit=12, file=trim (run_id)//'_log', action='WRITE', form='FORMATTED', position='APPEND')
       write (6,'(a,f10.4,a,f8.1, a,i2,a,i12,a,es9.2)') &
            'time [d] = ', time / DAY, &
            ' dt [s] = ', dt_taken, &
            ' Jmax = ',    level_end, &
            ' dof = ',     sum (n_active), &
            ' cpu = ',     timing

       write (12,'(5(es15.9,1x),i2,1x,i12,1x,es15.9)')  time/DAY, dt_taken, &
            threshold(S_MASS,zlevels), threshold(S_TEMP,zlevels), threshold(S_VELO,zlevels), &
            level_end, sum (n_active), timing
       close (12)
    end if
  end subroutine print_log


  subroutine read_etopo_data
    ! Read in etopo bathymetry data
    implicit none
    integer :: k

    bathy_per_deg  = 60/etopo_res                     ! bathymetry data poin
    
    if (rank == 0) write(6,'(a)') 'Reading bathymetry data ...'
    
    allocate (etopo_data(-180*bathy_per_deg:180*bathy_per_deg, -90*bathy_per_deg:90*bathy_per_deg))
    
    open (unit=1086,file='bathymetry')
    
    do k = ubound (etopo_data,2), lbound (etopo_data,2), -1 ! north to south (as read from file)
       read (1086,*) etopo_data(:,k)
    end do
    close (1086)
  end subroutine read_etopo_data


  subroutine analytic_topo_data
    implicit none
    integer            :: ii, jj, nlat, nlon
    integer, parameter :: npts = 1, nsmth = 22 ! yes, but internal grid refinement
    !integer, parameter :: npts = 2, nsmth = 12 ! yes, but internal grid refinement 
    !integer, parameter :: npts = 3, nsmth = 8 ! yes
    !integer, parameter :: nsmth = 20 ! shapiro
    real(dp)            :: lat, lon

    bathy_per_deg  = 60/etopo_res ! topography data per degree

    ! Set up land data
    nlat = 180 * BATHY_PER_DEG
    nlon = 360 * BATHY_PER_DEG

    allocate (analytic_data(nlon,nlat))

    do jj = 1, nlat
       lat = -90.0_dp + dble (jj-1) / dble (BATHY_PER_DEG)
       do ii = 1, nlon
          lon = -180.0_dp + dble (ii-1) / dble (BATHY_PER_DEG)

          analytic_data(ii,jj) = drake_land (lon*DEG, lat*DEG)
       end do
    end do

    call smoothing_rbf (dx_avg(max_level), npts, nsmth, analytic_data)
  end subroutine analytic_topo_data


  subroutine init_sol (dom, i, j, zlev, offs, dims)
    ! Initialize mean values for an entire vertical column
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                       :: d, id, id_i, k 
    real(dp)                       :: eta, rho, z_k, z_s
    real(dp), dimension(1:zlevels) :: dz
    real(dp), dimension(0:zlevels) :: z

    type(Coord) :: x_i
    
    d    = dom%id + 1
    id   = idx (i, j, offs, dims) 
    id_i = id + 1
    x_i  = dom%node%elts(id_i)

    z_s = topography%data(d)%elts(id_i)
    eta = 0.0_dp

    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = a_vert * eta + b_vert * z_s
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)

    do k = 1, zlevels
       rho = porous_density (d, id_i, k)
       z_k = interp (z(k-1), z(k))

       if (k == zlevels) then
          sol(S_MASS,k)%data(d)%elts(id_i) = rho * eta
       else
          sol(S_MASS,k)%data(d)%elts(id_i) = 0.0_dp
       end if
       sol(S_TEMP,k)%data(d)%elts(id_i)        = 0.0_dp
       sol(S_VELO,k)%data(d)%elts(id_edge(id)) = 0.0_dp
    end do

    if (mode_split) then
       sol(S_MASS,zlevels+1)%data(d)%elts(id_i)        = eta
       sol(S_TEMP,zlevels+1)%data(d)%elts(id_i)        = 0.0_dp
       sol(S_VELO,zlevels+1)%data(d)%elts(id_edge(id)) = 0.0_dp
    end if
  end subroutine init_sol


  subroutine init_mean (dom, i, j, zlev, offs, dims)
    ! Initialize mean values for an entire vertical column
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                       :: d, id, id_i, k 
    real(dp)                       :: eta, rho, rho_dz, z_k, z_s
    real(dp), dimension(1:zlevels) :: dz
    real(dp), dimension(0:zlevels) :: z

    type(Coord) :: x_i

    d    = dom%id+1
    id   = idx (i, j, offs, dims) 
    id_i = id + 1
    x_i  = dom%node%elts(id_i)

    eta = 0.0_dp
    z_s = topography%data(d)%elts(id_i)
    
    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = a_vert * eta + b_vert * z_s
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)

    do k = 1, zlevels
       rho = porous_density (d, id_i, k)
       z_k = interp (z(k-1), z(k))
       rho_dz = rho * dz(k)
       
       sol_mean(S_MASS,k)%data(d)%elts(id_i)        = rho_dz
       sol_mean(S_TEMP,k)%data(d)%elts(id_i)        = rho_dz * buoyancy_init (x_i, z_k)
       sol_mean(S_VELO,k)%data(d)%elts(id_edge(id)) = 0.0_dp
    end do

    if (mode_split) then
       sol_mean(S_MASS,zlevels+1)%data(d)%elts(id_i)        = 0.0_dp
       sol_mean(S_TEMP,zlevels+1)%data(d)%elts(id_i)        = 0.0_dp
       sol_mean(S_VELO,zlevels+1)%data(d)%elts(id_edge(id)) = 0.0_dp
    end if
  end subroutine init_mean


  function surf_geopot_case (d, id) result(val)
    ! Surface geopotential: postive if greater than mean seafloor
    implicit none
    integer, intent(in) :: d, id
    real(dp)            :: val

    val = grav_accel * 0.0_dp
  end function surf_geopot_case


  subroutine init_tke (dom, i, j, zlev, offs, dims)
    ! Initialize TKE
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer :: d, id, k

    d  = dom%id+1
    id = idx (i, j, offs, dims) + 1

    do k = 1, zlevels
       tke(k)%data(d)%elts(id) = e_min
    end do
  end subroutine init_tke


  function buoyancy_init (x_i, z) result(val)
    ! Buoyancy profile
    ! buoyancy = (ref_density - density)/ref_density
    implicit none
    real(dp),    intent(in) :: z
    type(Coord), intent(in) :: x_i
    real(dp)                :: val

    real(dp) :: lat, lon
    
    call cart2sph (x_i, lon, lat)

    select case (zlevels)
    case (1)
      val = 0.0_dp
    case (2)
       if (z >= z_mixed) then
          val = - drho / ref_density
       else
          val = 0.0_dp
       end if
    case default ! zlevels >= 3
       val = (ref_density - density (z)) / ref_density
    end select
  end function buoyancy_init


  function density (z) result(val)
    implicit none
    real(dp), intent(in) :: z
    real(dp)             :: val
    
    real(dp) :: eps_l ! thickness of linear stratification layer

    select case (stratification)
    case ("linear")
       if (z >= z_mixed) then ! constant density perturbation near surface
          val = ref_density + drho
       else                   ! linear stratification
          val = ref_density + drho * (1.0_dp - (z_mixed - z) / (z_mixed - max_depth))
       end if
    case ("tanh")
       eps_l = (z_mixed - z_linear) / 3 
       val = ref_density + drho * ( 1.0_dp + tanh ( (z - z_mixed + 2 * eps_l) / eps_l) ) / 2
    case default
       eps_l = (z_mixed - z_linear) / 3 
       val = ref_density + drho * ( 1.0_dp + tanh ( (z - z_mixed + 2 * eps_l) / eps_l) ) / 2
    end select
  end function density


  subroutine initialize_thresholds_case
    ! Set default thresholds based on dimensional scalings of norms
    implicit none
    integer     :: k
    real(dp)    :: dz, b, rho_dz, z
    type(Coord) :: x_i

    x_i = Coord (0.0_dp, 0.0_dp, radius)

    if (abs(tol) <= eps (1.0_dp)) then
       threshold_def = 0.0_dp
    else
       threshold_def = 1e16_dp
       do k = 1, zlevels
          dz     = b_vert_mass(k) * max_depth
          z      = 0.5 * (b_vert(k) + b_vert(k-1)) * max_depth
          rho_dz = ref_density * dz
          b      = abs (buoyancy_init (x_i, z))

          threshold_def(S_MASS,k) = tol * rho_dz
          if (b > 1e-10_dp) threshold_def(S_TEMP,k) = tol * (rho_dz * b)
          threshold_def(S_VELO,k) = tol * Udim
       end do
    end if
  end subroutine initialize_thresholds_case


  subroutine set_thresholds_case
    ! Set thresholds dynamically
    use lnorms_mod
    implicit none

    threshold = threshold_def

    if (.not. default_thresholds) then
       call cal_lnorm ("2")
       threshold = tol * lnorm
       call floor_theta_thresholds
    end if
  end subroutine set_thresholds_case


  subroutine floor_theta_thresholds
    ! A layer without stratification has a Theta norm of round-off size: below the pycnocline the initial buoyancy is
    ! exactly zero (layer 1), or 1e-6 of the surface's (layer 2), and Theta = rho_dz b is then round-off left by the
    ! dynamics. Its threshold tol * norm would refine the grid on that round-off (it triggered most of the finest-level
    ! refinement of production drake). Each layer's Theta threshold is held to at least theta_floor times the column's
    ! largest, per unit of mass (Theta/mu is the layer's buoyancy scale):
    !   threshold(S_TEMP,k) >= theta_floor * max_j (threshold(S_TEMP,j) / lnorm(S_MASS,j)) * lnorm(S_MASS,k)
    ! A stratified layer is far above it, so its threshold is unchanged. The masses' norms (rho_dz) are never small, and
    ! the velocity's threshold is zero only at a start from rest, where it refines the first step's grid on purpose
    implicit none
    integer  :: k
    real(dp) :: b_max

    b_max = 0.0_dp
    do k = 1, zlevels
       b_max = max (b_max, threshold(S_TEMP,k) / lnorm(S_MASS,k))
    end do
    if (b_max <= 0.0_dp) then ! Theta is zero in every layer (zlevels = 1: no buoyancy at all): it gives no threshold
       threshold(S_TEMP,:) = threshold_def(S_TEMP,:)
       return
    end if
    do k = 1, zlevels
       threshold(S_TEMP,k) = max (threshold(S_TEMP,k), theta_floor * b_max * lnorm(S_MASS,k))
    end do
  end subroutine floor_theta_thresholds


  subroutine initialize_dt_viscosity_case
    ! Evaluate viscosity time steps (for finest grid) 
    implicit none

    dt_init = cfl_safety * dx_avg(max_level) / (u_wbc + wave_speed)
    dt = dt_init

    ! Diffusion number of one step per type (utils.f90, nu_scale; manual 7.12): accuracy against a run one level finer at
    ! acceptable cost, with a margin below the measured stability ceiling (J6J8, dt_rule "baroclinic"); the same values
    ! without mode_split
    C_visc(S_MASS:S_TEMP,:) = 0.552_dp ! scalars mu and Theta together: a uniform theta stays uniform
    C_visc(S_DIVU,:)        = 0.5_dp
    C_visc(S_ROTU,:)        = C_Drake

    ! First baroclinic mode speed of the initial layers (dt_rule "baroclinic")
    if (zlevels >= 2) then
       c_baroclinic = layer_mode_speed (2)
    else
       c_baroclinic = 0.0_dp
    end if
  end subroutine initialize_dt_viscosity_case


  real(dp) function layer_mode_speed (m)
    ! Speed of gravity mode m (1 external, 2 first baroclinic, ...) of the initial layers at the reference column (as
    ! print_density): c^2 are the eigenvalues of G H, G_ij = g rho_upper(i,j)/ref_density, H = diag(dz) (hydrostatic Boussinesq
    ! layers), computed from the symmetric H^1/2 G H^1/2 by cyclic Jacobi rotations
    implicit none
    integer, intent(in) :: m

    integer                                :: i, j, p, q, sweep
    real(dp)                               :: a_pq, cs, eta, off, sn, t, tau, z_s
    real(dp), dimension(1:zlevels)         :: dz, ev, rho
    real(dp), dimension(0:zlevels)         :: z
    real(dp), dimension(1:zlevels,1:zlevels) :: A
    type(Coord)                            :: x_i

    eta = 0.0_dp
    z_s = max_depth
    x_i = sph2cart (0.0_dp, 0.0_dp)
    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = a_vert * eta + b_vert * z_s
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)
    do i = 1, zlevels
       rho(i) = ref_density * (1.0_dp - buoyancy_init (x_i, interp (z(i-1), z(i))))
    end do

    do j = 1, zlevels
       do i = 1, zlevels
          A(i,j) = sqrt (dz(i) * dz(j)) * grav_accel * rho(max (i, j)) / ref_density ! layer zlevels is the top
       end do
    end do

    do sweep = 1, 100
       off = 0.0_dp
       do q = 2, zlevels
          do p = 1, q-1
             off = off + A(p,q)**2
          end do
       end do
       if (off <= 1e-30_dp * sum ([(A(i,i)**2, i = 1, zlevels)])) exit
       do q = 2, zlevels
          do p = 1, q-1
             a_pq = A(p,q)
             if (abs (a_pq) <= 0.0_dp) cycle
             tau = (A(q,q) - A(p,p)) / (2 * a_pq)
             t   = sign (1.0_dp, tau) / (abs (tau) + sqrt (1 + tau**2))
             cs  = 1 / sqrt (1 + t**2)
             sn  = t * cs
             do i = 1, zlevels ! A <- A J
                a_pq   = A(i,p)
                A(i,p) = cs * a_pq - sn * A(i,q)
                A(i,q) = sn * a_pq + cs * A(i,q)
             end do
             do i = 1, zlevels ! A <- J^T A
                a_pq   = A(p,i)
                A(p,i) = cs * a_pq - sn * A(q,i)
                A(q,i) = sn * a_pq + cs * A(q,i)
             end do
          end do
       end do
    end do

    ev = [(A(i,i), i = 1, zlevels)]
    do i = 1, m-1 ! drop the m-1 largest
       ev(maxloc (ev, 1)) = -huge (1.0_dp)
    end do
    layer_mode_speed = sqrt (max (maxval (ev), 0.0_dp))
  end function layer_mode_speed


  subroutine set_bathymetry (dom, i, j, zlev, offs, dims)
    ! Set depth
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    integer :: id, id_i

    id = idx (i, j, offs, dims)
    id_i = id + 1

    ! Set bathymetry
    if (etopo_bathy) then ! set bathymetry coordinates using etopo data
       call etopo_topography    (dom, i, j, z_null, offs, dims, "bathymetry")
    else
       call analytic_topography (dom, i, j, z_null, offs, dims, "bathymetry")
    end if
  end subroutine set_bathymetry


  subroutine set_penal (dom, i, j, zlev, offs, dims)
    ! Set penalization mask
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, k

    d   = dom%id + 1
    id   = idx (i, j, offs, dims)

    do k = 1, zmax
       if (penalize) then
          if (etopo_coast) then
             call etopo_topography    (dom, i, j, k, offs, dims, "penalize")
          else
             call analytic_topography (dom, i, j, k, offs, dims, "penalize")
          end if
       else
          penal_node(k)%data(d)%elts(id+1)        = 0.0_dp
          penal_edge(k)%data(d)%elts(id_edge(id)) = 0.0_dp
       end if
    end do
  end subroutine set_penal


  subroutine analytic_topography (dom, i, j, zlev, offs, dims, itype)
    ! Only sets penal_node
    use coord_arithmetic_mod
    use utils_mod
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    character(*), intent(in)    :: itype
   
    integer     :: d, id, idE, idNE, idN
    type(coord) :: p, pE, pNE, pN

    d  = dom%id + 1
    id = idx (i, j, offs, dims)
    
    p  = dom%node%elts(id+1)

    select case (itype)
    case ("bathymetry")
       topography%data(d)%elts(id+1) = max_depth + surf_geopot_case (d, id+1) / grav_accel
    case ("penalize")
       idE  = idx (i+1, j,   offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idN  = idx (i,   j+1, offs, dims)
       
       pE  = dom%node%elts(idE +1)
       pNE = dom%node%elts(idNE+1)
       pN  = dom%node%elts(idN +1)
    
       penal_node(zlev)%data(d)%elts(id+1) = penal (p)

       penal_edge(zlev)%data(d)%elts(EDGE*id+RT+1) = 0.5 * (penal (p) + penal (pE))
       penal_edge(zlev)%data(d)%elts(EDGE*id+DG+1) = 0.5 * (penal (p) + penal (pNE))
       penal_edge(zlev)%data(d)%elts(EDGE*id+UP+1) = 0.5 * (penal (p) + penal (pN))
    end select
  end subroutine analytic_topography


  function penal (p) result(val)
    ! Smooth mask over dx_min grid points
    implicit none
    type(coord), intent(in) :: p
    real(dp)                :: val

    real(dp) :: lat, lon, shift, smth_dtheta
    
    smth_dtheta = dx_avg(max_level) / radius ! smooth over about two grid points (radians)
    
    shift = 2.5 * smth_dtheta

    call cart2sph (p, lon, lat)

    val = profile1d (lat, lat_min+shift, lat_max-shift) * profile1d (lon, lon_min+shift, lon_max-shift)

  contains

    function profile1d (theta, theta_min, theta_max) result(val)
      implicit none
      real(dp), intent(in) :: theta, theta_min, theta_max
      real(dp)             :: val

      val = prof (theta, theta_max) - prof (theta, theta_min)
    end function profile1d


    function prof (theta, theta0) result(val)
      implicit none
      real(dp), intent(in) :: theta, theta0
      real(dp)             :: val

      val = 0.5 * (1.0_dp - tanh ((theta - theta0)/smth_dtheta))
    end function prof

  end function penal


  function drake_land (lon, lat) result(val)
    implicit none
    real(dp), intent(in) :: lat, lon
    real(dp)             :: val

    if ((lat<lat_max .and. lat>lat_min) .and. (lon<lon_max .and. lon>lon_min)) then
       val = 1.0_dp
    else
       val = 0.0_dp
    end if
  end function drake_land


  subroutine etopo_topography (dom, i, j, zlev, offs, dims, itype)
    ! Returns penalization mask for land penal and bathymetry coordinate topo using etopo data 
    ! uses radial basis function for smoothing (if specified)
    implicit none
      
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    character(*), intent(in)    :: itype

    integer  :: d, id, id_i, idE, idNE, idN
    real(dp) :: mask

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_i = id + 1

    mask = etopo_value (dom%node%elts(id_i), itype)

    select case (itype)
    case ("bathymetry")
       topography%data(d)%elts(id_i) = mask
    case ("penalize") ! node mask, and at the edges the mean of the masks of their two end nodes (as the analytic coast)
       idE  = idx (i+1, j,   offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idN  = idx (i,   j+1, offs, dims)

       penal_node(zlev)%data(d)%elts(id_i) = mask

       penal_edge(zlev)%data(d)%elts(EDGE*id+RT+1) = 0.5 * (mask + etopo_value (dom%node%elts(idE +1), itype))
       penal_edge(zlev)%data(d)%elts(EDGE*id+DG+1) = 0.5 * (mask + etopo_value (dom%node%elts(idNE+1), itype))
       penal_edge(zlev)%data(d)%elts(EDGE*id+UP+1) = 0.5 * (mask + etopo_value (dom%node%elts(idN +1), itype))
    end select
  end subroutine etopo_topography


  function etopo_value (p, itype) result(val)
    ! etopo bathymetry or land mask at the data point nearest to p
    implicit none
    type(Coord),  intent(in) :: p
    character(*), intent(in) :: itype
    real(dp)                 :: val

    real(dp) :: lat, lon

    call cart2sph (p, lon, lat)
    val = topo_value (nint (lon/DEG * BATHY_PER_DEG), nint (lat/DEG * BATHY_PER_DEG), itype)
  end function etopo_value


  function topo_value (s, t, itype) result(val)
    implicit none
    integer,      intent(in) :: s, t
    character(*), intent(in) :: itype
    real(dp)                 :: val

    select case (itype)
    case ("bathymetry")
       if (etopo_data(s, t) > 0.0_dp) then ! land
          val = min_depth
       else ! sea: topography is less than zero
          val = max (min (etopo_data(s, t), min_depth), max_depth)
       end if
    case ("penalize")
       if (etopo_data(s, t) > 0.0_dp) then ! land
          val = 1.0_dp
       else ! sea: topography is less than zero
          val = 0.0_dp
       end if
    case default
       val  = 0.0_dp
    end select
  end function topo_value


  function proj_lon_lat (i, j) result(val)
    integer, intent(in) :: i, j
    type(Coord) :: val

    real(dp) :: lon, lat

    lon = dble(i) * (BATHY_PER_DEG * DEG)
    lat = dble(j) * (BATHY_PER_DEG * DEG)

    val = sph2cart (lon, lat)
  end function proj_lon_lat


  subroutine apply_initial_conditions_case
    implicit none

    ! Initialize topography and land penalization
    call apply_bdry (set_bathymetry, z_null, 0, 1)
    call apply_bdry (set_penal,      z_null, 0, 1)
    topography%bdry_uptodate = .false.
    penal_node%bdry_uptodate = .false.
    penal_edge%bdry_uptodate = .false.
    
    call update_bdry (topography, NONE)
    call update_bdry (penal_node, NONE)
    call update_bdry (penal_edge, NONE)

    ! Initialize variables
    call apply_bdry (init_mean, z_null, 0, 1)
    call apply_bdry (init_sol,  z_null, 0, 1)
    sol%bdry_uptodate        = .false.
    sol_mean%bdry_uptodate   = .false.

    call update_bdry (sol,        NONE) 
    call update_bdry (sol_mean,   NONE)

    ! Initialize tke
    if (vert_diffuse) then
       call apply_bdry (init_tke, z_null, 0, 1)
       tke%bdry_uptodate = .false.
       call update_bdry (tke, NONE)
    end if
  end subroutine apply_initial_conditions_case


  subroutine update_case
    ! Update sol_mean and topography on new grid
    implicit none
    integer :: d, p
    
    if (istep /= 0) then
       do d = 1, size(grid)
          do p = n_patch_old(d)+1, grid(d)%patch%length
             call apply_onescale_to_patch (set_bathymetry, grid(d), p-1, z_null, 0, 1)
             call apply_onescale_to_patch (set_penal,      grid(d), p-1, z_null, 0, 1)
             call apply_onescale_to_patch (init_mean,      grid(d), p-1, z_null, 0, 1)
          end do
       end do
    else ! need to set values over entire grid on restart
       call apply_bdry (set_bathymetry, z_null, 0, 1)
       call apply_bdry (set_penal,      z_null, 0, 1)
       call apply_bdry (init_mean,      z_null, 0, 1)
    end if
    ! Stale only if written here (HALO RULES 2): on a step without new patches these fields are unchanged and the
    ! exchanges below return at once. A patch added on any rank advances halo_epoch on all, so all ranks exchange then
    if (istep == 0 .or. any (grid%patch%length > n_patch_old)) then
       topography%bdry_uptodate = .false.
       penal_node%bdry_uptodate = .false.
       penal_edge%bdry_uptodate = .false.
       sol_mean%bdry_uptodate   = .false.
    end if

    call update_bdry (topography, NONE)
    call update_bdry (penal_node, NONE)
    call update_bdry (penal_edge, NONE)
    call update_bdry (sol_mean,   NONE)
  end subroutine update_case


  subroutine update_diagnostics
    ! Update diagnostics
    implicit none

  end subroutine update_diagnostics


  subroutine init_diagnostics
    ! Initialize diagnostics
    implicit none 

  end subroutine init_diagnostics


  subroutine initialize_a_b_vert_case
    ! Initialize hybrid sigma-coordinate vertical grid
    implicit none
    integer :: k

    allocate (a_vert(0:zlevels), b_vert(0:zlevels))
    allocate (a_vert_mass(1:zlevels), b_vert_mass(1:zlevels))

    if (zlevels == 1) then
       a_vert(0) = 0.0_dp; a_vert(1) = 1.0_dp
       b_vert(0) = 1.0_dp; b_vert(1) = 0.0_dp
    elseif (zlevels == 2) then 
       a_vert(0) = 0.0_dp; a_vert(1) = 0.0_dp;            a_vert(2) = 1.0_dp
       b_vert(0) = 1.0_dp; b_vert(1) = z_mixed/max_depth; b_vert(2) = 0.0_dp
    elseif (zlevels >= 3) then
       if (trim (coords) == "chebyshev") then
          do k = 0, zlevels
             b_vert(k) = (1.0_dp + cos (dble(k)/dble(zlevels) * MATH_PI)) / 2
          end do
       elseif (trim (coords) == "chebyshev_half") then
          do k = 0, zlevels
             b_vert(k) = 1.0_dp - sin (dble(k)/dble(zlevels) * MATH_PI/2)
          end do
       else ! default coordinates are uniform (not used if sigma_z = .true.)
          coords = "uniform"
          do k = 0, zlevels
             b_vert(k) = 1.0_dp - dble(k)/dble(zlevels)
          end do
       end if
       a_vert = 1.0_dp - b_vert
    end if

    ! Vertical grid spacing
    a_vert_mass = a_vert(1:zlevels) - a_vert(0:zlevels-1)
    b_vert_mass = b_vert(1:zlevels) - b_vert(0:zlevels-1)
  end subroutine initialize_a_b_vert_case


  subroutine dump_case (fid)
    implicit none
    integer, intent(in) :: fid
    
    write (fid) iwrite
    write (fid) threshold
  end subroutine dump_case


  subroutine load_case (fid)
    implicit none
    integer, intent(in) :: fid

    read (fid) iwrite
    read (fid) threshold
  end subroutine load_case


  subroutine relax_step (h)
    ! The relaxation to the mean stratification as a split step (time_integr_mod's Euler_split_step), with the step's size h:
    ! main_mod's split_step_case, taken by time_step's split steps after the vertical diffusion
    use time_integr_mod, only : Euler_split_step
    implicit none
    real(dp), intent(in) :: h

    call Euler_split_step (sol, wav_coeff, trend_relax, h)
  end subroutine relax_step


  subroutine trend_relax (q, dq)
    ! Trend relaxation to mean buoyancy
    implicit none
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    type(Float_Field), target, intent(inout) :: dq(1:N_VARIABLE,1:zlevels)

    integer :: d, k, p

    ! Pointwise (each node's own values): q is not exchanged; the step's WT_after_step exchanges the result before
    ! anything reads its halo

    do k = 1, zlevels
       ! Scalars
       do d = 1, size(grid)
          mass   =>  q(S_MASS,k)%data(d)%elts
          temp   =>  q(S_TEMP,k)%data(d)%elts
          mean_m =>  sol_mean(S_MASS,k)%data(d)%elts
          mean_t =>  sol_mean(S_TEMP,k)%data(d)%elts
          dmass  => dq(S_MASS,k)%data(d)%elts
          dtemp  => dq(S_TEMP,k)%data(d)%elts
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_onescale_to_patch (trend_scalars, grid(d), p-1, k, 0, 1)
          end do
          nullify (dmass, dscalar, mass, temp, mean_m, mean_t)
       end do

       ! Velocity and mass 
       do d = 1, size(grid)
          dvelo => dq(S_VELO,k)%data(d)%elts
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_owned_onescale_to_patch (trend_velo, grid(d), p-1, k, 0, 0)
          end do
          nullify (dvelo)
       end do
    end do
    dq%bdry_uptodate = .false.
  end subroutine trend_relax


  subroutine trend_scalars (dom, i, j, zlev, offs, dims)
    ! Relax buoyancy to mean
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id_i

    id_i = idx (i, j, offs, dims) + 1

    dmass(id_i) = 0.0_dp
    dtemp(id_i) = - k_T * (temp(id_i) - mass(id_i) * mean_t(id_i)/mean_m(id_i))
  end subroutine trend_scalars


  subroutine trend_velo (dom, i, j, zlev, offs, dims)
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims)

    dvelo(id_edge(id)) = 0.0_dp
  end subroutine trend_velo


  function z_coords_case (eta_surf, z_s) result(val)
    ! Hybrid sigma-z vertical coordinates to minimize inclination of layers to geopotential
    ! near the free surface over strong bathymetry gradients.
    ! Reference: similar to Shchepetkin and McWilliams (JCP vol 228, 8985-9000, 2009)
    !
    ! Sets the a_vert parameter that depends on eta_surf (but not b_vert).
    implicit none
    real(dp), intent (in) :: eta_surf, z_s ! free surface and bathymetry
    real(dp)              :: val(0:zlevels) 

    integer  :: k
    real(dp) :: cff, cff1, cff2, hc, z_0
    real(dp) :: Cs(0:zlevels), sc(0:zlevels)

    real(dp), parameter            :: theta_b = 0.0_dp, theta_s = 7.0_dp
    real(dp), parameter            :: hc_min = -200 * METRE ! minimum depth of uniform layer region

    select case (stratification)
    case ("linear")
       hc = abs (min (z_mixed, hc_min))
    case ("tanh")
       hc = abs (min (z_linear, hc_min))
    case default
       hc = abs (min (z_linear, hc_min))
    end select
    
    cff1 = 1.0_dp / sinh (theta_s)
    cff2 = 0.5 / tanh (0.5 * theta_s)
    
    sc(0) = -1.0_dp
    Cs(0) = -1.0_dp
    cff = 1.0_dp / dble(zlevels)
    do k = 1, zlevels
       sc(k) = cff * dble (k - zlevels)
       Cs(k) = (1.0_dp - theta_b) * cff1 * sinh (theta_s * sc(k)) + theta_b * (cff2 * tanh (theta_s * (sc(k) + 0.5_dp)) - 0.5_dp)
    end do

    val(0) = z_s
    do k = 1, zlevels
       cff = hc * (sc(k) - Cs(k))
       z_0 = cff - Cs(k) * z_s
       a_vert(k) = 1.0_dp - z_0 / z_s
      val(k) = eta_surf * a_vert(k) + z_0
    end do
  end function z_coords_case


  function physics_scalar_flux_case (q, dom, id, idE, idNE, idN, v, zlev, type) result(flux)
    ! Scalar diffusion flux
    !
    ! NOTE: call with arguments (d, id, idW, idSW, idS, type) if type = .true. to compute gradient at soutwest edges W, SW, S

    implicit none

    type(Float_Field), intent(inout)        :: q(1:N_VARIABLE,1:zlevels)
    type(domain),      intent(inout)        :: dom
    integer,           intent(in)           :: id, idE, idNE, idN, v, zlev
    logical,           intent(in), optional :: type
    real(dp)                                :: flux(EDGE)

    integer  :: d
    real(dp) :: d_e(EDGE), grad(EDGE), l_e(EDGE)
    real(dp) :: s(0:EDGE) ! the scalar at nodes id, idE, idNE, idN
    logical  :: local_type

    if (present(type)) then
       local_type = type
    else
       local_type = .false.
    end if

    d = dom%id + 1

    flux = 0.0_dp
    
    if (Laplace_sclr /= 0) then
       if (.not.local_type) then ! usual flux at edges E, NE, N
          l_e = dom%pedlen%elts(EDGE*id+RT+1:EDGE*id+UP+1)
          d_e = dom%len%elts   (EDGE*id+RT+1:EDGE*id+UP+1)
       else ! flux at SW corner
          l_e(RT+1) = dom%pedlen%elts(EDGE*idE +RT+1)
          l_e(DG+1) = dom%pedlen%elts(EDGE*idNE+DG+1)
          l_e(UP+1) = dom%pedlen%elts(EDGE*idN +UP+1)
          
          d_e(RT+1) =  - dom%len%elts(EDGE*idE +RT+1)
          d_e(DG+1) =  - dom%len%elts(EDGE*idNE+DG+1)
          d_e(UP+1) =  - dom%len%elts(EDGE*idN +UP+1)
       end if
       ! Calculate gradients (here and not in a function of the field, which the compiler does not inline)
       if (Laplace_sclr == 1) then
          associate (x => q(v,zlev)%data(d)%elts)
            s = [x(id+1), x(idE+1), x(idNE+1), x(idN+1)]
          end associate
       else
          associate (x => Laplacian_scalar(v)%data(d)%elts)
            s = [x(id+1), x(idE+1), x(idNE+1), x(idN+1)]
          end associate
       end if
       grad(RT+1) = (s(1) - s(0)) / d_e(RT+1)
       grad(DG+1) = (s(0) - s(2)) / d_e(DG+1)
       grad(UP+1) = (s(3) - s(0)) / d_e(UP+1)

       flux = (-1)**Laplace_sclr * nu_trend(v,zlev) * grad * l_e
    end if
  end function physics_scalar_flux_case


  function physics_velo_source_case (dom, i, j, zlev, offs, dims) result(source)
    ! Additional physics for the source term of the velocity trend
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: source(EDGE)

    integer                    :: d, id, idE, idN, idNE
    real(dp), dimension(1:EDGE) :: horiz_diffusion, h_bot, h_top, penal, u_bot, u_top, vert_diffusion

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    
    idE   = idx (i+1, j,   offs, dims)
    idNE  = idx (i+1, j+1, offs, dims)
    idN   = idx (i,   j+1, offs, dims)

    horiz_diffusion = 0.0_dp
    
    if (Laplace_divu /= 0) horiz_diffusion = &  
         + (-1)**(Laplace_divu-1) * nu_trend(S_DIVU,zlev) * grad_divu ()

    if (Laplace_rotu /= 0) horiz_diffusion =  horiz_diffusion  + &
         - (-1)**(Laplace_rotu-1) * nu_trend(S_ROTU,zlev) * curl_rotu ()

    ! Vertical diffusion
    if (vert_diffuse) then ! using vertical diffusion module
       vert_diffusion = 0.0_dp
    else
       ! Layer thicknesses and velocities
       if (zlevels == 1) then
          h_bot = dz_e (dom, i, j, 1, offs, dims, sol)
          h_top = dz_e (dom, i, j, 1, offs, dims, sol)
          
          u_bot = sol(S_VELO,1)%data(d)%elts(id_edge(id))
          u_top = sol(S_VELO,1)%data(d)%elts(id_edge(id))  
       else
          h_bot = dz_e (dom, i, j, 1,       offs, dims, sol)
          h_top = dz_e (dom, i, j, zlevels, offs, dims, sol)
          
          u_bot = sol(S_VELO,1      )%data(d)%elts(id_edge(id))
          u_top = sol(S_VELO,zlevels)%data(d)%elts(id_edge(id))  
       end if

       ! Vertical diffusion
       if (zlevels == 1) then
          vert_diffusion = bottom_drag () + wind_drag ()
       elseif (zlevels == 2) then
          if (zlev == 1) then
             vert_diffusion = - Ku / (h_bot * (h_bot + h_top)/2) * (u_bot - u_top) + bottom_drag ()
          elseif (zlev == 2) then
             vert_diffusion = - Ku / (h_top * (h_bot + h_top)/2) * (u_top - u_bot) + wind_drag ()
          end if
       else
          if (zlev == 1) then
             vert_diffusion = bottom_drag ()
          elseif (zlev == zlevels) then
             vert_diffusion = wind_drag ()
          else
             vert_diffusion = 0.0_dp
          end if
       end if
    end if

    ! Penalization (friction = 1/dt)
    penal = - penal_edge(zlev)%data(d)%elts(EDGE*id+RT+1:EDGE*id+UP+1) / dt * velo(EDGE*id+RT+1:EDGE*id+UP+1)

    source = horiz_diffusion + vert_diffusion + penal
    
  contains
    
    function bottom_drag () result(val)
      implicit none
      real(dp) :: val(EDGE)

     val= - phi_edge (d, id, zlev) * bottom_friction * u_bot / h_bot
    end function bottom_drag


    function wind_drag () result(val)
      implicit none
      real(dp) :: val(EDGE)

      real(dp) :: tau_wind(EDGE)

      tau_wind(RT+1) = proj_vel (wind_stress, dom%node%elts(id+1),   dom%node%elts(idE+1))
      tau_wind(DG+1) = proj_vel (wind_stress, dom%node%elts(idNE+1), dom%node%elts(id+1))
      tau_wind(UP+1) = proj_vel (wind_stress, dom%node%elts(id+1),   dom%node%elts(idN+1))

     val = phi_edge (d, id, zlevels) * tau_wind / (ref_density * h_top) ! flux phi_edge tau/rho0 over the top layer
    end function wind_drag


    function grad_divu () result(val)
      implicit none
      real(dp) :: val(EDGE)

      val(RT+1) = (divu(idE+1) - divu(id+1))   / dom%len%elts(EDGE*id+RT+1)
      val(DG+1) = (divu(id+1)  - divu(idNE+1)) / dom%len%elts(EDGE*id+DG+1)
      val(UP+1) = (divu(idN+1) - divu(id+1))   / dom%len%elts(EDGE*id+UP+1)
    end function grad_divu


    function curl_rotu () result(val)
      implicit none
      real(dp) :: val(EDGE)

      integer :: idS, idW

      idS  = idx (i,   j-1, offs, dims)
      idW  = idx (i-1, j,   offs, dims)

      val(RT+1) = (vort(TRIAG*id +LORT+1) - vort(TRIAG*idS+UPLT+1)) / dom%pedlen%elts(EDGE*id+RT+1)
      val(DG+1) = (vort(TRIAG*id +LORT+1) - vort(TRIAG*id +UPLT+1)) / dom%pedlen%elts(EDGE*id+DG+1)
      val(UP+1) = (vort(TRIAG*idW+LORT+1) - vort(TRIAG*id +UPLT+1)) / dom%pedlen%elts(EDGE*id+UP+1)
    end function curl_rotu
    
  end function physics_velo_source_case


  function bottom_buoy_flux_case (dom, i, j, z_null, offs, dims) result(val)
    ! Bottom boundary condition for vertical diffusion of buoyancy (e.g. heat source)
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, z_null
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    val = 0.0_dp
  end function bottom_buoy_flux_case


  function top_buoy_flux_case (dom, i, j, z_null, offs, dims) result(val)
    ! Top boundary condition for vertical diffusion of buoyancy (e.g. heat source)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, z_null
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    val = 0.0_dp
  end function top_buoy_flux_case


  function wind_flux_case (dom, i, j, zlev, offs, dims) result(val)
    ! Wind stress velocity source term evaluated at edges (top boundary condition for vertical diffusion of velocity):
    ! the kinematic flux phi_edge tau/rho0, applied over the top layer as the surface flux condition (as NEMO, MOM6, ROMS).
    ! phi_edge acts as the velocity mask; the top layer's thickness (porous, mu/(rho0 phi)) divides it in the solve, as
    ! wind_drag divides it by h_top in the explicit path, so both paths give du_top/dt = phi_edge tau/(rho0 h_top).
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val(EDGE)

    integer  :: d, id, idE, idN, idNE
    real(dp) :: tau_wind(EDGE)

    id = idx (i, j, offs, dims)

    d = dom%id + 1
    idE  = idx (i+1, j,   offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    idNE = idx (i+1, j+1, offs, dims)

    tau_wind(RT+1) = proj_vel (wind_stress, dom%node%elts(id+1),   dom%node%elts(idE+1))
    tau_wind(DG+1) = proj_vel (wind_stress, dom%node%elts(idNE+1), dom%node%elts(id+1))
    tau_wind(UP+1) = proj_vel (wind_stress, dom%node%elts(id+1),   dom%node%elts(idN+1))

    val = 0.0_dp
    if (zlev == zlevels) val = phi_edge (d, id, zlevels) * tau_wind / ref_density
  end function wind_flux_case


  subroutine wind_stress (lon, lat, tau_zonal, tau_merid)
    ! Idealized zonally and temporally averaged zonal and meridional wind stresses
    ! (based on Figure 4 from Ferreira et al J Climate 24, 992-1012 (2011) and Figure 4 from Gille J Atmos Ocean Tech 22, 1353-1372 respectively)

    implicit none
    
    real(dp), intent(in)  :: lat, lon
    real(dp), intent(out) :: tau_zonal, tau_merid

    real(dp) :: peak
    logical, parameter :: merid_stress = .false.

    peak = (abs(lat) * 180/MATH_PI - 35.0_dp) / 20
    tau_zonal = -tau_0 * 1.2 * exp (-peak**2) * sin (abs(lat)*6) - 5e-3 * exp (-(lat * 180/MATH_PI/10)**2)

    if (merid_stress) then
       peak = lat * 180/MATH_PI / 15
       tau_merid = -tau_0 * 2.5 * exp (-peak**2) * sin (2*lat) * peak**2
    else
       tau_merid = 0.0_dp
    end if
  end subroutine wind_stress


  function tau_mag_case (p) result(val)
    ! Magnitude of wind stress at node p
    implicit none
    
    type(Coord), intent(in) :: p
    real(dp)                :: val

    real(dp) :: lat, lon, tau_zonal, tau_merid

    call cart2sph (p, lon, lat)

    call wind_stress (lon, lat, tau_zonal, tau_merid)

   val = sqrt (tau_zonal**2 + tau_merid**2)
 end function tau_mag_case
 
end module test_case_mod

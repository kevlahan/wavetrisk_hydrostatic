Module test_case_mod

  use mpi_f08

  use kind_mod
  use shared_mod
  use arch_mod
  use comm_mpi_mod
  use domain_mod
  use domain_ops_mod
  use geom_mod
  use init_mod
  use lnorms_mod
  use utils_mod
  use horiz_diffusion_mod, only : scalar_diffusion_flux, velo_diffusion
  use vert_diffusion_mod
  use equation_of_state_mod

  implicit none

  ! Standard variables
  integer                              :: npts_penal, resume_init
  real(8)                              :: total_cpu_time

  ! Local variables
  real(8)                              :: beta, drho, f0, Rd
  real(8)                              :: r_max, r_max_loc
  real(8)                              :: n_smth_N, n_smth_S, width_N, width_S
  real(8)                              :: lat_c, lat_width, tau_0, Tcline, width
  real(8), target                      :: bottom_friction_case
  character(255)                       :: coords

  real(8), parameter :: slope = 1.75d-4 ! slope parameter (larger value -> steeper slope)
  real(8), parameter :: shift = 8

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
    physics_scalar_flux      => scalar_diffusion_flux
    physics_velo_source      => physics_velo_source_case
    surf_geopot              => surf_geopot_case
    update                   => update_case
    z_coords                 => z_coords_case

    ! Needed for vertical diffusion
    bottom_friction  => bottom_friction_case
    bottom_buoy_flux => bottom_buoy_flux_case
    top_buoy_flux    => top_buoy_flux_case
    wind_flux        => wind_flux_case
    tau_mag          => tau_mag_case
  end subroutine assign_functions


  function physics_velo_source_case (dom, i, j, zlev, offs, dims) result(source)
    ! Additional physics for the source term of the velocity trend: horizontal diffusion, and the friction of the land
    ! (penalization with permeability dt, manual 6.3). Wind stress and bottom friction are surface fluxes of the vertical
    ! diffusion split step
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: source(EDGE)

    integer :: id

    id = idx (i, j, offs, dims)

    source = velo_diffusion (dom, i, j, zlev, offs, dims) &
         - penal_edge(zlev)%data(dom%id+1)%elts(EDGE*id+RT+1:EDGE*id+UP+1) / dt * velo(EDGE*id+RT+1:EDGE*id+UP+1)
  end function physics_velo_source_case

  subroutine read_test_case_parameters
    implicit none
    integer, parameter :: fid = 500
    character(255)     :: filename, varname

    ! Find input parameters file name
    if (command_argument_count() >= 1) then
       CALL getarg (1, filename)
    else
       filename = 'test_case.in'
    end if
    if (rank == 0) then
       write (6,'(A,A)') "Input file = ", trim (filename)
       open (unit=fid, file=filename, action='READ')
       read (fid,*) varname, test_case
       read (fid,*) varname, run_id
       read (fid,*) varname, max_level
       read (fid,*) varname, zlevels
       read (fid,*) varname, remap
       read (fid,*) varname, iremap_max
       read (fid,*) varname, log_iter
       read (fid,*) varname, tol
       read (fid,*) varname, cfl_safety
       read (fid,*) varname, dt_write
       read (fid,*) varname, CP_EVERY
       read (fid,*) varname, time_end
       read (fid,*) varname, resume_init
       close (fid)
    end if

    call MPI_Bcast (test_case, len (test_case), MPI_CHARACTER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (run_id, len (run_id), MPI_CHARACTER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (max_level, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (zlevels, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (remap, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (iremap_max, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (log_iter, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (tol, 1, MPI_DP, 0, MPI_COMM_WORLD)
    call MPI_Bcast (cfl_safety, 1, MPI_DP, 0, MPI_COMM_WORLD)
    call MPI_Bcast (dt_write, 1, MPI_DP, 0, MPI_COMM_WORLD)
    call MPI_Bcast (CP_EVERY, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (time_end, 1, MPI_DP, 0, MPI_COMM_WORLD)
    call MPI_Bcast (resume_init, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)

    dt_write = dt_write * DAY
    time_end = time_end * DAY
    resume   = resume_init
  end subroutine read_test_case_parameters


  subroutine print_test_case_parameters
    implicit none

    call cal_r_max

    if (rank==0) then
       write (6,'(A)') &
            '********************************************************** Parameters &
            &************************************************************'
       write (6,'(A)')        "RUN PARAMETERS"
       write (6,'(A,A)')      "test_case                      = ", trim (test_case)
       write (6,'(A,A)')      "run_id                         = ", trim (run_id)
       write (6,'(A,L1)')     "compressible                   = ", compressible
       write (6,'(A,L1)')     "mode_split                     = ", mode_split
       write (6,'(A,L1)')     "penalize                       = ", penalize
       write (6,'(A,i3)')     "npts_penal                     = ", npts_penal
       write (6,'(A,i3)')     "min_level                      = ", min_level
       write (6,'(A,i3)')     "max_level                      = ", max_level
       write (6,'(A,i3)')     "level_fill                     = ", level_fill
       write (6,'(A,i5)')     "number of domains              = ", N_GLO_DOMAIN
       write (6,'(A,i5)')     "number of processors           = ", n_process
       write (6,'(A,i5)')     "DOMAIN_LEVEL                   = ", DOMAIN_LEVEL
       write (6,'(A,i5)')     "PATCH_LEVEL                    = ", PATCH_LEVEL
       write (6,'(A,i3)')     "zlevels                        = ", zlevels
       write (6,'(A,L1)')     "remap                          = ", remap
       write (6,'(A,L1)')     "sigma_z                        = ", sigma_z
       write (6,'(a,i3)')     "iremap_max                     = ", iremap_max
       write (6,'(A,L1)')     "default_thresholds             = ", default_thresholds
       write (6,'(A,es10.4)') "tolerance                      = ", tol
       write (6,'(A,i1)')     "optimize_grid                  = ", optimize_grid
       write (6,'(A,L1)')     "adapt_dt                       = ", adapt_dt
       write (6,'(A,es10.4)') "cfl_safety                        = ", cfl_safety
       write (6,'(a,a)')      "timeint_type                   = ", trim (timeint_type)
       write (6,'(A,es10.4)') "dt_write [d]                   = ", dt_write/DAY
       write (6,'(A,i6)')     "CP_EVERY                       = ", CP_EVERY
       write (6,'(A,es10.4)') "time_end [d]                   = ", time_end/DAY
       write (6,'(A,i6)')     "resume                         = ", resume_init

       write (6,'(/,A)')      "STANDARD PARAMETERS"
       write (6,'(A,es10.4)') "radius                   [km]  = ", radius / KM
       write (6,'(A,es11.4)') "omega                 [rad/s]  = ", omega
       write (6,'(A,es10.4)') "ref density          [kg/m^3]  = ", ref_density
       write (6,'(A,es10.4)') "grav accel            [m/s^2]  = ", grav_accel

       write (6,'(/,A)')      "TEST CASE PARAMETERS"
       write (6,'(A,es11.4)') "max_depth                 [m]  = ", max_depth
       write (6,'(A,es11.4)') "min_depth                 [m]  = ", min_depth
       write (6,'(A,es11.4)') "thermocline               [m]  = ", Tcline
       write (6,'(A,es11.4)') "c0 wave speed           [m/s]  = ", wave_speed
       write (6,'(A,es11.4)') "max wind stress       [N/m^2]  = ", tau_0
       write (6,'(A,es11.4)') "porosity                       = ", porosity
       write (6,'(A,es11.4)') "bottom friction         [m/s]  = ", bottom_friction_case
       if (bottom_friction_case > 0) &
            write (6,'(A,es11.4)') "bottom drag decay         [d]  = ", abs (max_depth)/bottom_friction_case / DAY
       write (6,'(A,es11.4)') "f0 at 45 deg          [rad/s]  = ", f0
       write (6,'(A,es11.4,/)') "beta at 45 deg       [rad/ms]  = ", beta
       write (6,'(A,es11.4)') "dx_max                   [km]  = ", dx_avg(min_level)   / KM
       write (6,'(A,es11.4)') "dx_avg                   [km]  = ", dx_avg(max_level)   / KM
       write (6,'(A,es11.4)') "barotropic Rossby radius [km]  = ", Rd / KM
       write (6,'(a,es11.4)') "r_max                          = ", r_max
       write (6,'(A)') &
            '*********************************************************************&
            &************************************************************'

       call print_density
    end if
  end subroutine print_test_case_parameters

  subroutine print_log
    ! Prints out and saves logged data to a file
    use main_mod, only : dt_taken ! the step just taken (after a checkpoint, dt is the next step's size)
    implicit none

    integer :: min_load, max_load
    real(8) :: avg_load, rel_imbalance, timing

    timing = get_timing(); total_cpu_time = total_cpu_time + timing

    call cal_load_balance (min_load, avg_load, max_load, rel_imbalance)

    if (rank == 0) then
       write (6,'(a,es12.6,4(a,es8.2),a,i2,a,i12,4(a,es9.2,1x))') &
            'time [d] = ', time/DAY, &
            ' dt [s] = ', dt_taken, &
            '  mass threshold = ', sum (threshold(S_MASS,:))/zlevels, &
            ' temp threshold = ', sum (threshold(S_TEMP,:))/zlevels, &
            ' velo threshold = ', sum (threshold(S_VELO,:))/zlevels, &
            ' Jmax = ', level_end, &
            ' dof = ', sum (n_active), &
            ' min rel mass = ', min_mass, &
            ' mass error = ', mass_error, &
            ' balance = ', rel_imbalance, &
            ' cpu = ', timing

       write (12,'(5(es15.9,1x),i2,1x,i12,1x,4(es15.9,1x))')  time/DAY, dt_taken, &
            threshold(S_MASS,zlevels), threshold(S_TEMP,zlevels), threshold(S_VELO,zlevels), &
            level_end, sum (n_active), min_mass, mass_error, rel_imbalance, timing
    end if
  end subroutine print_log


  subroutine apply_initial_conditions_case
    implicit none

    call initialize_land_mask

    ! Bathymetry and land mask
    call apply_bdry (set_bathymetry, z_null, 0, 1)
    call apply_bdry (set_penal,      z_null, 0, 1)
    topography%bdry_uptodate = .false.
    penal_node%bdry_uptodate = .false.
    penal_edge%bdry_uptodate = .false.
    call update_bdry (topography, NONE)
    call update_bdry (penal_node, NONE)
    call update_bdry (penal_edge, NONE)

    call apply_bdry (init_mean, z_null, 0, 1)
    call apply_bdry (init_sol, z_null, 0, 1)
    sol%bdry_uptodate = .false.
    sol_mean%bdry_uptodate = .false.
    call update_bdry (sol, NONE)
    call update_bdry (sol_mean, NONE)

    ! Turbulent kinetic energy
    if (vert_diffuse) then
       call apply_bdry (init_tke, z_null, 0, 1)
       tke%bdry_uptodate = .false.
       call update_bdry (tke, NONE)
    end if
  end subroutine apply_initial_conditions_case


  subroutine update_case
    ! Update means, bathymetry and penalization mask
    implicit none
    integer :: d, p

    call initialize_land_mask

    if (istep /= 0) then
       do d = 1, size(grid)
          do p = n_patch_old(d)+1, grid(d)%patch%length
             call apply_onescale_to_patch (set_bathymetry, grid(d), p-1, z_null, 0, 1)
             call apply_onescale_to_patch (set_penal, grid(d), p-1, z_null, 0, 1)
             call apply_onescale_to_patch (init_mean, grid(d), p-1, z_null, 0, 1)
          end do
       end do
    else ! need to set values over entire grid on restart
       call apply_bdry (set_bathymetry, z_null, 0, 1)
       call apply_bdry (set_penal, z_null, 0, 1)
       call apply_bdry (init_mean, z_null, 0, 1)
    end if
    ! Stale only if written here (HALO RULES 2): without new patches these fields are unchanged and the exchanges return at once
    if (istep == 0 .or. any (grid%patch%length > n_patch_old)) then
       topography%bdry_uptodate = .false.
       penal_node%bdry_uptodate = .false.
       penal_edge%bdry_uptodate = .false.
       sol_mean%bdry_uptodate = .false.
    end if

    call update_bdry (topography, NONE)
    call update_bdry (penal_node, NONE)
    call update_bdry (penal_edge, NONE)
    call update_bdry (sol_mean, NONE)
  end subroutine update_case


  subroutine init_sol (dom, i, j, zlev, offs, dims)
    ! Initial perturbation to mean for an entire vertical column
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                       :: d, id, id_i, k
    real(8)                       :: eta, phi, rho, z_k, z_s
    real(8), dimension(1:zlevels) :: dz
    real(8), dimension(0:zlevels) :: z

    d    = dom%id+1
    id   = idx (i, j, offs, dims)
    id_i = id + 1

    eta = init_free_surface (dom%node%elts(id_i))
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

       if (k == zlevels) then
          sol(S_MASS,zlevels)%data(d)%elts(id_i) = rho * eta
       else
          sol(S_MASS,k)%data(d)%elts(id_i) = 0d0
       end if
       sol(S_TEMP,k)%data(d)%elts(id_i)                      = rho * dz(k) * buoyancy_init (z_k)
       sol(S_VELO,k)%data(d)%elts(id_edge(id)) = 0d0
    end do

    if (mode_split) then
       phi = phi_node (d, id_i, zlevels)
       sol(S_MASS,zlevels+1)%data(d)%elts(id_i) = phi * eta ! free surface perturbation
       sol(S_TEMP,zlevels+1)%data(d)%elts(id_i) = 0d0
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
    real(8)                       :: eta, rho, z_s
    real(8), dimension(1:zlevels) :: dz
    real(8), dimension(0:zlevels) :: z

    d    = dom%id+1
    id   = idx (i, j, offs, dims)
    id_i = id + 1

    eta = 0d0
    z_s = topography%data(d)%elts(id_i)

    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = a_vert * eta + b_vert * z_s
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)

    do k = 1, zlevels
       rho = porous_density (d, id_i, k)

       sol_mean(S_MASS,k)%data(d)%elts(id_i)                      = rho * dz(k)
       sol_mean(S_TEMP,k)%data(d)%elts(id_i)                      = 0d0
       sol_mean(S_VELO,k)%data(d)%elts(id_edge(id)) = 0d0
    end do

    if (mode_split) then
       sol_mean(S_MASS,zlevels+1)%data(d)%elts(id_i) = 0d0
       sol_mean(S_TEMP,zlevels+1)%data(d)%elts(id_i) = 0d0
    end if
  end subroutine init_mean

  subroutine initialize_a_b_vert_case
    ! Initialize hybrid sigma-coordinate vertical grid
    ! (a_vert, b_vert not used if sigma_z = .true.)
    implicit none
    integer               :: k
    real(8)               :: z
    real(8), dimension(6) :: p

    allocate (a_vert(0:zlevels), b_vert(0:zlevels))
    allocate (a_vert_mass(1:zlevels), b_vert_mass(1:zlevels))

    b_vert(0) = 1d0 ; b_vert(zlevels) = 0d0
    if (trim (coords) == "uniform") then
       do k = 1, zlevels-1
          b_vert(k) = 1d0 - dble(k)/dble(zlevels)
       end do
    elseif (trim(coords) == "croco") then
       p = (/ -5.7831d0,  18.9754d0, -24.6521d0,  16.1698d0, -5.7092d0, 0.9972d0 /)
       do k = 1, zlevels-1
          z = dble(k)/dble(zlevels)
          b_vert(k) = p(1)*z**5 + p(2)*z**4 + p(3)*z**3 + p(4)*z**2 + p(5)*z + p(6)
       end do
    end if
    a_vert = 1d0 - b_vert

    ! Vertical grid spacing
    a_vert_mass = a_vert(1:zlevels) - a_vert(0:zlevels-1)
    b_vert_mass = b_vert(1:zlevels) - b_vert(0:zlevels-1)
  end subroutine initialize_a_b_vert_case

  subroutine init_tke (dom, i, j, zlev, offs, dims)
    ! Initialize TKE for an entire vertical column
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


  real(8) function surf_geopot_case (d, id)
    ! Surface geopotential: postive if greater than mean seafloor
    implicit none
    integer, intent(in) :: d, id

    surf_geopot_case = surf_geopot_point (grid(d)%node%elts(id))
  end function surf_geopot_case


  real(8) function surf_geopot_point (p)
    ! Surface geopotential: postive if greater than mean seafloor
    ! Gives minimum depth of approximately 24 m
    implicit none
    type(Coord), intent(in) :: p

    real(8)     :: amp, b_max, lat, lon, y

    call cart2sph (p, lon, lat)

    b_max = abs (max_depth - min_depth)
    lat = lat / DEG

    if (abs(lat-lat_c) <= lat_width/2d0) then
       amp = b_max / (1d0 - tanh (-slope*width/shift))
       y = (lat - (lat_c - lat_width/2d0))/180d0 * MATH_PI*radius ! y = 0 at low latitude boundary of channel
       surf_geopot_point = amp * (1d0 - tanh (slope * (f(y) - width/shift)))
    else
       surf_geopot_point = b_max
    end if
    surf_geopot_point = grav_accel * surf_geopot_point
  end function surf_geopot_point

  real(8) function f (y)
    implicit none
    real(8) :: y

    if (y <= width/2d0) then
       f = y
    else
       f = width - y
    end if
  end function f

  real(8) function init_free_surface (x_i)
    ! Free surface perturbation
    implicit none
    type(Coord) :: x_i

    init_free_surface = 0d0
  end function init_free_surface

  real(8) function buoyancy_init (z)
    ! Initial buoyancy at depth z
    ! buoyancy = (ref_density - density)/ref_density
    implicit none
    real(8) :: z

    real(8) :: rho

    rho = density_eos (S_ref, temp_init (z), z)
    buoyancy_init = (ref_density - rho) / ref_density
  end function buoyancy_init

  real(8) function temp_init (z)
    implicit none
    real(8) :: z

    real(8)            :: hz, strat, z0, z1
    real(8), parameter :: h0 = 150d0, hz_0 = 6.5d0, z0_0 = -35d0, z1_0 = -75d0

    strat = abs(max_depth)
    hz = hz_0 * abs(max_depth/h0)
    z0 = z0_0 * abs(max_depth/h0)
    z1 = z1_0 * abs(max_depth/h0)

    temp_init = T_ref + 4d0*tanh ((z - z0) / hz) + (z - z1) / strat
  end function temp_init

  subroutine print_density
    implicit none
    integer                       :: k
    real(8)                       :: bv, c_k, c1, drho, dz_l, eta, rho, rho_above, z_k, z_s, z_above
    real(8), dimension(1:zlevels) :: dz
    real(8), dimension(0:zlevels) :: z

    eta = 0d0
    z_s = max_depth

    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = a_vert * eta + b_vert * z_s
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)

    write (6,'(a)') " Layer      z         dz         rho "
    do k = 1, zlevels
       z_k = interp (z(k-1), z(k))
       write (6, '(2x, i2, 4x, 2(es9.2, 1x), es11.5)') &
            k, z_k, dz(k), ref_density * (1d0 - buoyancy_init (z_k))
    end do

    write (6,'(/,a)') " Interface     z"
    do k = 0, zlevels
       write (6, '(3x, i3, 5x, es9.2)') k, z(k)
    end do

    write (6,'(/,a)') " Interface      V        c1      CFL_c1"
    c1 = 0d0
    do k = 1, zlevels-1
       z_above = interp (z(k),   z(k+1))
       z_k     = interp (z(k-1), z(k))
       dz_l    = z_above - z_k

       rho_above = ref_density * (1d0 - buoyancy_init (z_above))
       rho  = ref_density * (1d0 - buoyancy_init (z_k))
       drho = rho_above - rho

       bv = sqrt(- grav_accel * drho/dz_l/rho)
       c_k = bv * abs(max_depth) / MATH_PI
       c1 = max (c1, c_k)

       write (6, '(3x, i3, 5x,3(es9.2,1x))') k, bv, c_k, c1*dt_init/dx_avg(max_level)
    end do
    write (6,'(/,a,es10.4)') "Maximum internal wave speed = ", c1
    write (6,'(A)') &
         '*********************************************************************&
         &************************************************************'
  end subroutine print_density


  subroutine initialize_thresholds_case
    ! Set default thresholds based on dimensional scalings of norms
    implicit none
    integer                       :: k
    real(8)                       :: eta, z_s
    real(8), dimension(1:zlevels) :: dz
    real(8), dimension(0:zlevels) :: z

    eta = 0d0
    z_s = max_depth

    if (sigma_z) then
       z = z_coords_case (eta, z_s)
    else
       z = eta * a_vert + z_s * b_vert
    end if
    dz = z(1:zlevels) - z(0:zlevels-1)

    do k = 1, zlevels
       lnorm(S_MASS,k) = ref_density * dz(k)
       lnorm(S_TEMP,k) = drho * dz(k)
       lnorm(S_VELO,k) = Udim
    end do

    if (mode_split) lnorm(:,zlevels+1) = lnorm(:,zlevels) ! not used

    threshold_def = tol * lnorm
  end subroutine initialize_thresholds_case

  subroutine initialize_dt_viscosity_case
    ! Time step (the largest: adapt_dt reduces it) and non-dimensional viscosities
    implicit none

    dt_init = min (cfl_safety * dx_avg(max_level) / wave_speed, 1.4_8 * dx_avg(max_level) / Udim, 1.2_8 * dx_avg(max_level) / c1)
    dt      = dt_init

    ! Diffusion number of one step per type (nu_scale, horiz_diffusion_mod). In the units of versions before 3.0, nu dt/dx^(2L):
    ! 5e-3 (scalars and div u) and 5e-3/4 (rot u)
    C_visc(S_MASS:S_TEMP,:) = 0.022_8 ! scalars mu and Theta together: a uniform theta stays uniform
    C_visc(S_DIVU,:)        = 0.022_8
    C_visc(S_ROTU,:)        = 0.025_8
  end subroutine initialize_dt_viscosity_case

  subroutine initialize_land_mask
    ! Grid spacing is available before the first mask construction on either startup path.
    implicit none
    real(8) :: dlat

    dlat = 0.5d0*dble(npts_penal+2) * (dx_avg(min_level)/radius) / DEG ! widen channel to account for boundary smoothing

    width_S = 90d0 + (lat_c - (lat_width/2 + dlat))
    width_N = 90d0 - (lat_c + (lat_width/2 + dlat))

    ! Smoothing exponent for land mass
    n_smth_S = 4d0*radius * width_S*DEG / (dx_avg(min_level) * dble(npts_penal+2))
    n_smth_N = 4d0*radius * width_N*DEG / (dx_avg(min_level) * dble(npts_penal+2))
  end subroutine initialize_land_mask

  subroutine set_bathymetry (dom, i, j, zlev, offs, dims)
    ! Set bathymetry (z of the sea floor, negative)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer, parameter :: n_coarse = 8 ! points of the coarsest grid to smooth over: ensures that r_max is small enough

    integer :: d, id

    d  = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    topography%data(d)%elts(id) = max_depth + &
         smooth (surf_geopot_point, dom%node%elts(id), dx_avg(min_level), n_coarse) / grav_accel
  end subroutine set_bathymetry

  subroutine set_penal (dom, i, j, zlev, offs, dims)
    ! Set penalization mask for an entire vertical column
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer     :: d, id, idE, idN, idNE, k
    real(8)     :: m, m_e(1:EDGE)

    d  = dom%id + 1
    id = idx (i, j, offs, dims)

    if (penalize) then
       idE  = idx (i+1, j,   offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idN  = idx (i,   j+1, offs, dims)

       ! The mask at an edge is the mean of its values at the two end nodes
       m         = land_mask (dom%node%elts(id+1))
       m_e(RT+1) = interp (m, land_mask (dom%node%elts(idE +1)))
       m_e(DG+1) = interp (m, land_mask (dom%node%elts(idNE+1)))
       m_e(UP+1) = interp (m, land_mask (dom%node%elts(idN +1)))
    else
       m   = 0.0_8
       m_e = 0.0_8
    end if

    do k = 1, zmax
       penal_node(k)%data(d)%elts(id+1)        = m
       penal_edge(k)%data(d)%elts(id_edge(id)) = m_e
    end do
  end subroutine set_penal


  real(8) function land_mask (p)
    ! Analytic land mask at point p, smoothed over npts_penal points of the coarsest grid
    implicit none
    type(Coord), intent(in) :: p

    land_mask = smooth (mask, p, dx_avg(min_level), npts_penal)
  end function land_mask


  real(8) function smooth (fun, p, dx, npts)
    ! Smooth function fun at point p using radial basis functions of width npts dx/2, sampled every dx. The same samples for
    ! all levels: a point then has the same value at each level that it belongs to
    implicit none
    type(Coord), intent(in) :: p
    real(8),     intent(in) :: dx
    integer,     intent(in) :: npts

    integer     :: ii, jj
    real(8)     :: dtheta, lat, lat0, lon, lon0, nrm, r, rbf, wgt
    type(Coord) :: q

    interface
       real(8) function fun (p)
         use shared_mod, only : Coord
         implicit none
         type(Coord), intent(in) :: p
       end function fun
    end interface

    if (npts == 0) then
       smooth = fun (p)
    else
       dtheta = dx/radius
       call cart2sph (p, lon0, lat0)
       nrm = 0d0
       rbf = 0d0
       do ii = -npts, npts
          lat = lat0 + dtheta * ii
          do jj = -npts, npts
             lon = lon0 + dtheta * jj

             q = sph2cart(lon, lat)
             r = norm (vector(p, q))
             wgt = radial_basis_fun ()

             nrm = nrm + wgt
             rbf = rbf + wgt * fun (q)
          end do
       end do
       smooth = rbf /nrm
    end if
  contains
    real(8) function radial_basis_fun ()
      ! Radial basis function for smoothing topography
      implicit none

      radial_basis_fun = exp (-(r/(dble(npts)*dx/2d0))**2)
    end function radial_basis_fun
  end function smooth


  real(8) function mask (p)
    ! Land mask at point p: 1 on land, 0 in the channel
    implicit none
    type(Coord), intent(in) :: p

    real(8) :: lat, lon

    call cart2sph (p, lon, lat)

    mask = exp (- abs((lat/DEG+90d0)/width_S)**n_smth_S) + exp (- abs((lat/DEG-90d0)/width_N)**n_smth_N)
  end function mask


  subroutine wind_stress (lon, lat, tau_zonal, tau_merid)
    implicit none
    real(8), intent(in) :: lat, lon
    real(8), intent(out) ::tau_zonal, tau_merid

    if (time/DAY <= 2d0) then
       tau_zonal = tau_0 * sin (MATH_PI/4d0 * time/DAY)
    else
       tau_zonal = tau_0
    end if
    tau_merid = 0d0
  end subroutine wind_stress


  real(8) function tau_mag_case (p)
    ! Magnitude of wind stress at node p
    implicit none
    type(Coord), intent(in) :: p

    real(8) :: lat, lon, tau_zonal, tau_merid

    call cart2sph (p, lon, lat)

    call wind_stress (lon, lat, tau_zonal, tau_merid)

    tau_mag_case = sqrt (tau_zonal**2 + tau_merid**2)
  end function tau_mag_case


  function z_coords_case (eta_surf, z_s)
    ! Hybrid sigma-z vertical coordinates to minimize inclination of layers to geopotential
    ! near the free surface over strong bathymetry gradients.
    ! Reference: similar to Shchepetkin and McWilliams (JCP vol 228, 8985-9000, 2009)
    !
    ! Sets the a_vert parameter that depends on eta_surf (but not b_vert).
    implicit none
    real(8), intent(in)           :: eta_surf, z_s ! free surface and bathymetry
    real(8), dimension(0:zlevels) :: z_coords_case

    integer                       :: k
    real(8)                       :: cff, cff1, cff2, hc, z_0
    real(8), parameter            :: theta_b = 0d0, theta_s = 7d0
    real(8), dimension(0:zlevels) :: Cs, sc

    hc = min (abs(min_depth), abs(Tcline))

    cff1 = 1d0 / sinh (theta_s)
    cff2 = 0.5d0 / tanh (0.5d0 * theta_s)

    sc(0) = -1d0
    Cs(0) = -1d0
    cff = 1d0 / dble(zlevels)
    do k = 1, zlevels
       sc(k) = cff * dble (k - zlevels)
       Cs(k) = (1d0 - theta_b) * cff1 * sinh (theta_s * sc(k)) + theta_b * (cff2 * tanh (theta_s * (sc(k) + 0.5d0)) - 0.5d0)
    end do

    z_coords_case(0) = z_s
    do k = 1, zlevels
       cff = hc * (sc(k) - Cs(k))
       z_0 = cff - Cs(k) * z_s
       a_vert(k) = 1d0 - z_0 / z_s
       z_coords_case(k) = eta_surf * a_vert(k) + z_0
    end do
  end function z_coords_case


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

  subroutine cal_r_max
    ! Largest relative jump of layer thickness between neighbouring nodes
    implicit none
    integer :: k, l

    call update_bdry (sol,      NONE)
    call update_bdry (sol_mean, NONE)

    r_max_loc = 1d-16
    do l = level_start, level_end
       do k = 1, zlevels
          call apply_onescale (cal_rmax_loc, l, k, 0, 0)
       end do
    end do

    call MPI_Allreduce (r_max_loc, r_max, 1, MPI_DP, MPI_MAX, MPI_COMM_WORLD)
  end subroutine cal_r_max


  subroutine cal_rmax_loc (dom, i, j, zlev, offs, dims)
    ! Largest relative jump of layer thickness between a node and its neighbours

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, idE, idN, idNE
    real(8) :: dz0, dz_e, r_loc

    id   = idx (i,   j,   offs, dims)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    d    = dom%id + 1

    ! Reduction domain (mask logic): the active nodes
    if (dom%mask_n%elts(id+1) >= ADJZONE .and. penal_node(zlev)%data(d)%elts(id+1) < 1d-3) then
       dz0  = (sol(S_MASS,zlev)%data(d)%elts(id+1) + sol_mean(S_MASS,zlev)%data(d)%elts(id+1)) &
            / porous_density (d, id+1, zlev)

       dz_e = (sol(S_MASS,zlev)%data(d)%elts(idE+1) + sol_mean(S_MASS,zlev)%data(d)%elts(idE+1)) &
            / porous_density (d, idE+1, zlev)
       r_loc = abs (dz0 - dz_e) / (dz0 + dz_e)
       r_max_loc = max (r_max_loc, r_loc)

       dz_e = (sol(S_MASS,zlev)%data(d)%elts(idNE+1) + sol_mean(S_MASS,zlev)%data(d)%elts(idNE+1)) &
            / porous_density (d, idNE+1, zlev)
       r_loc = abs (dz0 - dz_e) / (dz0 + dz_e)
       r_max_loc = max (r_max_loc, r_loc)

       dz_e = (sol(S_MASS,zlev)%data(d)%elts(idN+1)  + sol_mean(S_MASS,zlev)%data(d)%elts(idN+1)) &
            / porous_density(d, idN+1, zlev)
       r_loc = abs (dz0 - dz_e) / (dz0 + dz_e)
       r_max_loc = max (r_max_loc, r_loc)
    end if
  end subroutine cal_rmax_loc


  real(8) function bottom_buoy_flux_case (dom, i, j, zlev, offs, dims)
    ! Bottom boundary condition for vertical diffusion of buoyancy (e.g. heat source)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    bottom_buoy_flux_case= 0d0
  end function bottom_buoy_flux_case


  real(8) function top_buoy_flux_case (dom, i, j, zlev, offs, dims)
    ! Top boundary condition for vertical diffusion of buoyancy (e.g. heat source)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    top_buoy_flux_case = 0d0
  end function top_buoy_flux_case


  function wind_flux_case (dom, i, j, zlev, offs, dims)
    ! Wind stress velocity source term evaluated at edges (top boundary condition for vertical diffusion of velocity)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    real(8), dimension(1:EDGE)     :: wind_flux_case

    integer                    :: d, id, idE, idN, idNE
    real(8)                    :: rho
    real(8), dimension(1:EDGE) :: tau_wind

    id = idx (i, j, offs, dims)

    d = dom%id + 1
    idE  = idx (i+1, j,   offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    idNE = idx (i+1, j+1, offs, dims)

    tau_wind(RT+1) = proj_vel (wind_stress, dom%node%elts(id+1),   dom%node%elts(idE+1))
    tau_wind(DG+1) = proj_vel (wind_stress, dom%node%elts(idNE+1), dom%node%elts(id+1))
    tau_wind(UP+1) = proj_vel (wind_stress, dom%node%elts(id+1),   dom%node%elts(idN+1))

    rho = porous_density (d, id+1, zlevels)

    wind_flux_case = tau_wind / rho  * (1d0 - penal_edge(zlevels)%data(d)%elts(id_edge(id)))
  end function wind_flux_case
end module test_case_mod


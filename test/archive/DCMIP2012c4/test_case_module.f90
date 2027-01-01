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
  use horiz_diffusion_mod, only : scalar_diffusion_flux, velo_diffusion
  use vert_diffusion_mod

  implicit none

  ! Standard variables
  integer :: resume_init
  real(8) :: total_cpu_time, dPdim, specvoldim, dTempdim

  ! Test case variables
  real(8) :: delta_T, sigma, sigma_t, sigma_v, sigma_0, gamma_T, lat_c, lon_c, R_pert, T_0, u_p, u_0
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
    physics_velo_source      => velo_diffusion
    surf_geopot              => surf_geopot_case
    update                   => update_case
    z_coords                 => z_coords_case
  end subroutine assign_functions

  subroutine init_sol (dom, i, j, zlev, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    type(Coord) :: x_i, x_E, x_N, x_NE
    integer     :: id, d, idN, idE, idNE
    real(8)     :: p, p_s, pot_temp

    d = dom%id+1

    id   = idx(i,   j,   offs, dims)
    idN  = idx(i,   j+1, offs, dims)
    idE  = idx(i+1, j,   offs, dims)
    idNE = idx(i+1, j+1, offs, dims)

    x_i  = dom%node%elts(id+1)
    x_E  = dom%node%elts(idE+1)
    x_N  = dom%node%elts(idN+1)
    x_NE = dom%node%elts(idNE+1)

    ! Surface pressure
    dom%surf_press%elts(id+1) = surf_pressure (d, id+1)
    p_s = dom%surf_press%elts(id+1)

    ! Pressure at level zlev
    p = 0.5 * (a_vert(zlev-1)+a_vert(zlev) + (b_vert(zlev-1)+b_vert(zlev))*p_s)

    ! Normalized pressure
    sigma = p / p_s
    sigma_v = (sigma - sigma_0) * MATH_PI/2

    ! Mass/Area = rho*dz at level zlev
    sol(S_MASS,zlev)%data(d)%elts(id+1) = a_vert_mass(zlev) + b_vert_mass(zlev)*p_s/grav_accel

    ! Potential temperature
    pot_temp =  set_temp(x_i) * (p/p_0)**(-kappa)

    ! Mass-weighted potential temperature
    sol(S_TEMP,zlev)%data(d)%elts(id+1) = sol(S_MASS,zlev)%data(d)%elts(id+1) * pot_temp

    ! Set initial velocity field
    call vel2uvw (dom, i, j, zlev, offs, dims, vel_fun)
  end subroutine init_sol


  subroutine init_mean (dom, i, j, zlev, offs, dims)
    ! Means are zero (entire vertical column)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, k

    d  = dom%id + 1
    id = idx (i, j, offs, dims)

    do k = 1, zlevels
       sol_mean(S_MASS,k)%data(d)%elts(id+1)        = 0.0_8
       sol_mean(S_TEMP,k)%data(d)%elts(id+1)        = 0.0_8
       sol_mean(S_VELO,k)%data(d)%elts(id_edge(id)) = 0.0_8
    end do
  end subroutine init_mean


  subroutine set_topography (dom, i, j, zlev, offs, dims)
    ! Topography height (the dynamics takes the surface geopotential from surf_geopot; the exports and z_i read this)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d  = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    topography%data(d)%elts(id) = surf_geopot_case (d, id) / grav_accel
  end subroutine set_topography

  real(8) function set_temp (x_i)
    implicit none
    type(Coord) :: x_i

    real(8) :: cs2, lon, lat, sn2, Tmean

    call cart2sph (x_i, lon, lat)
    sn2 = sin(lat)**2
    cs2 = cos(lat)**2

    if (sigma >= sigma_t) then
       Tmean = T_0*sigma**(R_d*Gamma_T/grav_accel)
    else
       Tmean = T_0*sigma**(R_d*Gamma_T/grav_accel) + delta_T * (sigma_t - sigma)**5
    end if

    set_temp = Tmean + 0.75_8 * sigma*MATH_PI*u_0/R_d * sin(sigma_v) * sqrt(cos(sigma_v)) * &
         (2*u_0*cos(sigma_v)**1.5*(-2*sn2**3*(cs2+1/3.0_8) + 10/63.0_8) &
         + radius*omega*(8/5.0_8*cs2**1.5*(sn2+2/3.0_8) - MATH_PI/4))
  end function set_temp

  real(8) function surf_geopot_case (d, id)
    ! Surface geopotential
    implicit none
    integer, intent(in) :: d, id

    type(Coord) :: x_i
    real(8)     :: c1, cs2, lon, lat, sn2

    x_i = grid(d)%node%elts(id)

    ! Find latitude and longitude from Cartesian coordinates
    call cart2sph (x_i, lon, lat)
    cs2 = cos(lat)**2
    sn2 = sin(lat)**2

    c1 = u_0*cos((1.0_8-sigma_0)*MATH_PI/2)**1.5
    surf_geopot_case =  c1*(c1*(-2*sn2**3*(cs2 + 1/3.0_8) + 10/63.0_8) &
         + radius*omega*(8/5.0_8*cs2**1.5*(sn2 + 2/3.0_8) - MATH_PI/4))
  end function surf_geopot_case

  real(8) function surf_pressure (d, id)
    ! Surface pressure
    implicit none
    integer :: d, id

    surf_pressure = p_0
  end function surf_pressure

  subroutine vel_fun (lon, lat, u, v)
    ! Zonal latitude-dependent wind
    implicit none
    real(8) :: lon, lat, u, v

    real(8) :: rgrc

    ! Great circle distance
    rgrc = radius*acos(sin(lat_c)*sin(lat)+cos(lat_c)*cos(lat)*cos(lon-lon_c))

    u = u_0*cos(sigma_v)**1.5*sin(2*lat)**2 + u_p*exp(-(rgrc/R_pert)**2)  ! Zonal velocity component
    v = 0.0_8         ! Meridional velocity component
  end subroutine vel_fun

  subroutine initialize_a_b_vert_case
    implicit none
    integer :: k

    ! Allocate vertical grid parameters
    allocate (a_vert(0:zlevels), b_vert(0:zlevels))
    allocate (a_vert_mass(1:zlevels), b_vert_mass(1:zlevels))

    if (uniform) then
       do k = 0, zlevels
          a_vert(k) = dble(k)/dble(zlevels) * p_top
          b_vert(k) = 1.0_8 - dble(k)/dble(zlevels)
       end do
    else
       if (zlevels==18) then
          a_vert=(/0.00251499_8, 0.00710361_8, 0.01904260_8, 0.04607560_8, 0.08181860_8, &
               0.07869805_8, 0.07463175_8, 0.06955308_8, 0.06339061_8, 0.05621774_8, 0.04815296_8, &
               0.03949230_8, 0.03058456_8, 0.02193336_8, 0.01403670_8, 0.007458598_8, 0.002646866_8, &
               0.0_8, 0.0_8 /)
          b_vert=(/0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.03756984_8, 0.08652625_8, 0.1476709_8, 0.221864_8, &
               0.308222_8, 0.4053179_8, 0.509588_8, 0.6168328_8, 0.7209891_8, 0.816061_8, 0.8952581_8, &
               0.953189_8, 0.985056_8, 1.0_8 /)
       elseif (zlevels==26) then
          a_vert=(/0.002194067_8, 0.004895209_8, 0.009882418_8, 0.01805201_8, 0.02983724_8, 0.04462334_8, 0.06160587_8, &
               0.07851243_8, 0.07731271_8, 0.07590131_8, 0.07424086_8, 0.07228744_8, 0.06998933_8, 0.06728574_8, 0.06410509_8, &
               0.06036322_8, 0.05596111_8, 0.05078225_8, 0.04468960_8, 0.03752191_8, 0.02908949_8, 0.02084739_8, 0.01334443_8, &
               0.00708499_8, 0.00252136_8, 0.0_8, 0.0_8 /)
          b_vert=(/0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.01505309_8, 0.03276228_8, 0.05359622_8, &
               0.07810627_8, 0.1069411_8, 0.1408637_8, 0.1807720_8, 0.2277220_8, 0.2829562_8, 0.3479364_8, 0.4243822_8, &
               0.5143168_8, 0.6201202_8, 0.7235355_8, 0.8176768_8, 0.8962153_8, 0.9534761_8, 0.9851122_8, 1.0_8 /)
       elseif (zlevels==30) then
          a_vert = (/ 0.00225523952394724, 0.00503169186413288, 0.0101579474285245, 0.0185553170740604, 0.0306691229343414, &
               0.0458674766123295, 0.0633234828710556, 0.0807014182209969, 0.0949410423636436, 0.11169321089983, &
               0.131401270627975, 0.154586806893349, 0.181863352656364, 0.17459799349308, 0.166050657629967, &
               0.155995160341263, 0.14416541159153, 0.130248308181763, 0.113875567913055, 0.0946138575673103, &
               0.0753444507718086, 0.0576589405536652, 0.0427346378564835, 0.0316426791250706, 0.0252212174236774, &
               0.0191967375576496, 0.0136180268600583, 0.00853108894079924, 0.00397881818935275, 0.0, 0.0 /)
          b_vert = (/ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0393548272550106, &
               0.0856537595391273, 0.140122056007385, 0.204201176762581, 0.279586911201477, 0.368274360895157,  &
               0.47261056303978, 0.576988518238068, 0.672786951065063, 0.753628432750702, 0.813710987567902, &
               0.848494648933411, 0.881127893924713, 0.911346435546875, 0.938901245594025, 0.963559806346893, &
               0.985112190246582, 1.0 /)
       elseif (zlevels==49) then
          a_vert=(/0.002251865_8, 0.003983890_8, 0.006704364_8, 0.01073231_8, 0.01634233_8, 0.02367119_8, &
               0.03261456_8, 0.04274527_8, 0.05382610_8, 0.06512175_8, 0.07569850_8, 0.08454283_8, &
               0.08396310_8, 0.08334103_8, 0.08267352_8, 0.08195725_8, 0.08118866_8, 0.08036393_8, &
               0.07947895_8, 0.07852934_8, 0.07751036_8, 0.07641695_8, 0.07524368_8, 0.07398470_8, &
               0.07263375_8, 0.07118414_8, 0.06962863_8, 0.06795950_8, 0.06616846_8, 0.06424658_8, &
               0.06218433_8, 0.05997144_8, 0.05759690_8, 0.05504892_8, 0.05231483_8, 0.04938102_8, &
               0.04623292_8, 0.04285487_8, 0.03923006_8, 0.03534049_8, 0.03116681_8, 0.02668825_8, &
               0.02188257_8, 0.01676371_8, 0.01208171_8, 0.007959612_8, 0.004510297_8, 0.001831215_8, &
               0.0_8, 0.0_8 /)
          b_vert=(/0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, 0.0_8, &
               0.006755112_8, 0.01400364_8, 0.02178164_8, 0.03012778_8, 0.03908356_8, 0.04869352_8, &
               0.05900542_8, 0.07007056_8, 0.08194394_8, 0.09468459_8, 0.1083559_8, 0.1230258_8, &
               0.1387673_8, 0.1556586_8, 0.1737837_8, 0.1932327_8, 0.2141024_8, 0.2364965_8, &
               0.2605264_8, 0.2863115_8, 0.3139801_8, 0.3436697_8, 0.3755280_8, 0.4097133_8, &
               0.4463958_8, 0.4857576_8, 0.5279946_8, 0.5733168_8, 0.6219495_8, 0.6741346_8, &
               0.7301315_8, 0.7897776_8, 0.8443334_8, 0.8923650_8, 0.9325572_8, 0.9637744_8, &
               0.9851122_8, 1.0_8/)
       else
          write (0,*) "For this number of zlevels, no rule has been defined for a_vert and b_vert"
          stop
       end if

       ! DCMIP order is opposite to ours
       a_vert = a_vert(zlevels:0:-1) * p_0
       b_vert = b_vert(zlevels:0:-1)
    end if

    ! Set pressure at infinity
    p_top = a_vert(zlevels) ! note that b_vert at top level is 0, a_vert is small but non-zero

    ! Set mass coefficients
    a_vert_mass = (a_vert(0:zlevels-1) - a_vert(1:zlevels)) / grav_accel
    b_vert_mass =  b_vert(0:zlevels-1) - b_vert(1:zlevels)
  end subroutine initialize_a_b_vert_case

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
       read (fid,*) varname, compressible
       read (fid,*) varname, max_level
       read (fid,*) varname, zlevels
       read (fid,*) varname, uniform
       read (fid,*) varname, remap
       read (fid,*) varname, iremap_max
       read (fid,*) varname, default_thresholds
       read (fid,*) varname, tol
       read (fid,*) varname, optimize_grid
       read (fid,*) varname, adapt_dt
       read (fid,*) varname, cfl_safety
       read (fid,*) varname, timeint_type
       read (fid,*) varname, dt_write
       read (fid,*) varname, CP_EVERY
       read (fid,*) varname, time_end
       read (fid,*) varname, resume_init
       close (fid)
    end if

    call MPI_Bcast (test_case, len (test_case), MPI_CHARACTER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (run_id, len (run_id), MPI_CHARACTER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (compressible, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (max_level, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (zlevels, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (uniform, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (remap, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (iremap_max, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (default_thresholds, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (tol, 1, MPI_DP, 0, MPI_COMM_WORLD)
    call MPI_Bcast (optimize_grid, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
    call MPI_Bcast (adapt_dt, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD)
    call MPI_Bcast (cfl_safety, 1, MPI_DP, 0, MPI_COMM_WORLD)
    call MPI_Bcast (timeint_type, len (timeint_type), MPI_CHARACTER, 0, MPI_COMM_WORLD)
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

    if (rank==0) then
       write (6,'(A)') &
            '********************************************************** Parameters &
            &************************************************************'
       write (6,'(A)')        "RUN PARAMETERS"
       write (6,'(A,A)')      "test_case           = ", trim (test_case)
       write (6,'(A,A)')      "run_id              = ", trim (run_id)
       write (6,'(A,L1)')     "compressible        = ", compressible
       write (6,'(A,i3)')     "min_level           = ", min_level
       write (6,'(A,i3)')     "max_level           = ", max_level
       write (6,'(A,i5)')     "number of domains   = ", N_GLO_DOMAIN
       write (6,'(A,i5)')     "number of processors = ", n_process
       write (6,'(A,i5)')     "DOMAIN_LEVEL        = ", DOMAIN_LEVEL
       write (6,'(A,i5)')     "PATCH_LEVEL         = ", PATCH_LEVEL
       write (6,'(A,i3)')     "zlevels             = ", zlevels
       write (6,'(A,L1)')     "uniform             = ", uniform
       write (6,'(A,L1)')     "remap               = ", remap
       write (6,'(a,i3)')     "iremap_max          = ", iremap_max
       write (6,'(A,L1)')     "default_thresholds  = ", default_thresholds
       write (6,'(A,es10.4)') "tolerance           = ", tol
       write (6,'(A,i1)')     "optimize_grid       = ", optimize_grid
       write (6,'(A,L1)')     "adapt_dt            = ", adapt_dt
       write (6,'(A,es10.4)') "cfl_safety             = ", cfl_safety
       write (6,'(a,a)')      "timeint_type        = ", trim (timeint_type)
       write (6,'(A,es10.4)') "dt_write (days)     = ", dt_write/DAY
       write (6,'(A,i6)')     "CP_EVERY            = ", CP_EVERY
       write (6,'(A,es10.4)') "time_end (days)     = ", time_end/DAY
       write (6,'(A,i6)')     "resume              = ", resume_init

       write (6,'(/,A)')      "STANDARD PARAMETERS"
       write (6,'(A,es10.4)') "radius              = ", radius
       write (6,'(A,es10.4)') "omega               = ", omega
       write (6,'(A,es10.4)') "p_0   (hPa)         = ", p_0/100
       write (6,'(A,es10.4)') "p_top (hPa)         = ", p_top/100
       write (6,'(A,es10.4)') "R_d                 = ", R_d
       write (6,'(A,es10.4)') "c_p                 = ", c_p
       write (6,'(A,es10.4)') "c_v                 = ", c_v
       write (6,'(A,es10.4)') "gamma               = ", gamma
       write (6,'(A,es10.4)') "kappa               = ", kappa

       write (6,'(/,A)')      "TEST CASE PARAMETERS"
       write (6,'(A,es10.4)') "u_0                  = ", u_0
       write (6,'(A,es10.4)') "u_p                  = ", u_p
       write (6,'(A,es10.4)') "R_pert               = ", R_pert
       write (6,'(A,es10.4)') "T_0                  = ", T_0
       write (6,'(A,es10.4)') "gamma_T              = ", gamma_T
       write (6,'(A,es10.4)') "delta_T              = ", delta_T
       write (6,'(A,es10.4)') "sigma_0              = ", sigma_0
       write (6,'(A,es10.4)') "sigma_t              = ", sigma_t
       write (6,'(A,es10.4)') "lon_c                = ", lon_c
       write (6,'(A,es10.4)') "lat_c                = ", lat_c

       write (6,'(A)') &
            '*********************************************************************&
            &************************************************************'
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
       write (6,'(a,es12.6,4(a,es8.2),a,i2,a,i12,4(a,es8.2,1x))') &
            'time [d] = ', time/DAY, &
            ' dt [s] = ', dt_taken, &
            '  mass tol = ', sum (threshold(S_MASS,:))/zlevels, &
            ' temp tol = ', sum (threshold(S_TEMP,:))/zlevels, &
            ' velo tol = ', sum (threshold(S_VELO,:))/zlevels, &
            ' Jmax = ', level_end, &
            ' dof = ', sum (n_active), &
            ' min rel mass = ', min_mass, &
            ' mass error = ', mass_error, &
            ' balance = ', rel_imbalance, &
            ' cpu = ', timing

       write (12,'(5(es15.9,1x),i2,1x,i12,1x,4(es15.9,1x))')  &
            time/DAY, dt_taken, sum (threshold(S_MASS,:))/zlevels, sum (threshold(S_TEMP,:))/zlevels, &
            sum (threshold(S_VELO,:))/zlevels, level_end, sum (n_active), min_mass, mass_error, rel_imbalance, timing
    end if
  end subroutine print_log

  subroutine initialize_thresholds_case
    ! Set default thresholds based on dimensional scalings of norms
    implicit none
    integer :: k

    lnorm(S_MASS,:) = dPdim/grav_accel
    do k = 1, zlevels
       lnorm(S_TEMP,k) = (a_vert_mass(k) + b_vert_mass(k)*Pdim/grav_accel)*dTempdim
    end do
    lnorm(S_TEMP,:) = lnorm(S_TEMP,:) + Tempdim*lnorm(S_MASS,:) ! Add component due to tendency in mass
    lnorm(S_VELO,:) = Udim
    threshold_def = tol * lnorm
  end subroutine initialize_thresholds_case

  subroutine initialize_dt_viscosity_case
    ! Time step (the largest: adapt_dt reduces it) and non-dimensional viscosities
    implicit none

    dt_init = 0.85_8 * cfl_safety * dx_avg(max_level) / (wave_speed + Udim)
    dt      = dt_init

    ! Diffusion number of one step per type (nu_scale, horiz_diffusion_mod). In the units of versions before 3.0, nu dt/dx^(2L):
    ! 2e-3 (scalars and div u) and 2e-3/16 (rot u)
    C_visc(S_MASS:S_TEMP,:) = 0.077_8 ! scalars mu and Theta together: a uniform theta stays uniform
    C_visc(S_DIVU,:)        = 0.077_8
    C_visc(S_ROTU,:)        = 0.098_8
  end subroutine initialize_dt_viscosity_case

  subroutine apply_initial_conditions_case
    implicit none
    integer :: k

    call apply_bdry (set_topography, z_null, 0, 1)
    call apply_bdry (init_mean,      z_null, 0, 1)
    do k = 1, zlevels
       call apply_bdry (init_sol, k, 0, 1)
    end do
    topography%bdry_uptodate = .false.
    sol%bdry_uptodate = .false.
    sol_mean%bdry_uptodate = .false.
    call update_bdry (topography, NONE)
    call update_bdry (sol, NONE)
    call update_bdry (sol_mean, NONE)
  end subroutine apply_initial_conditions_case

  subroutine update_case
    ! Update sol_mean and topography on new grid
    implicit none
    integer :: d, p

    if (istep /= 0) then
       do d = 1, size(grid)
          do p = n_patch_old(d)+1, grid(d)%patch%length
             call apply_onescale_to_patch (set_topography, grid(d), p-1, z_null, 0, 1)
             call apply_onescale_to_patch (init_mean, grid(d), p-1, z_null, 0, 1)
          end do
       end do
    else ! need to set values over entire grid on restart
       call apply_bdry (set_topography, z_null, 0, 1)
       call apply_bdry (init_mean, z_null, 0, 1)
    end if
    ! Stale only if written here (HALO RULES 2): without new patches these fields are unchanged and the exchanges return at once
    if (istep == 0 .or. any (grid%patch%length > n_patch_old)) then
       topography%bdry_uptodate = .false.
       sol_mean%bdry_uptodate = .false.
    end if

    call update_bdry (topography, NONE)
    call update_bdry (sol_mean, NONE)
  end subroutine update_case

  subroutine vel2uvw (dom, i, j, zlev, offs, dims, vel_fun)
    ! Sets the velocities on the computational grid given a function vel_fun that provides zonal and meridional velocities
    implicit none
    type (Domain)                   :: dom
    integer                         :: i, j, zlev
    integer, dimension (N_BDRY+1)   :: offs
    integer, dimension (2,N_BDRY+1) :: dims
    external                        :: vel_fun

    integer      :: d, id, idE, idN, idNE
    type (Coord) :: x_i, x_E, x_N, x_NE

    d = dom%id+1

    id   = idx(i,   j,   offs, dims)
    idN  = idx(i,   j+1, offs, dims)
    idE  = idx(i+1, j,   offs, dims)
    idNE = idx(i+1, j+1, offs, dims)

    x_i  = dom%node%elts(id+1)
    x_E  = dom%node%elts(idE+1)
    x_N  = dom%node%elts(idN+1)
    x_NE = dom%node%elts(idNE+1)

    sol(S_VELO,zlev)%data(d)%elts(EDGE*id+RT+1) = proj_vel(vel_fun, x_i,  x_E)
    sol(S_VELO,zlev)%data(d)%elts(EDGE*id+DG+1) = proj_vel(vel_fun, x_NE, x_i)
    sol(S_VELO,zlev)%data(d)%elts(EDGE*id+UP+1) = proj_vel(vel_fun, x_i,  x_N)
  end subroutine vel2uvw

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

  function z_coords_case (eta_surf, z_s)
    ! Dummy routine
    ! (see upwelling test case for example)
    implicit none
    real(8), intent(in)           :: eta_surf, z_s ! free surface and bathymetry
    real(8), dimension(0:zlevels) :: z_coords_case

    z_coords_case = 0.0_8
  end function z_coords_case
end module test_case_mod

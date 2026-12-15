program j5_root
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   J5 root tool (built in place of test/climate/climate.f90, TEST_CASE=climate).
  !   Sets up the climate case grid only (init_basic and init_structures), then:
  !
  !   PARAM=param_J5 (legacy grid, ROOT_LEVEL = MIN_LEVEL-1): writes the J5 root file
  !      grids/<grid_type>_root_J05_D0640.bin read by PARAM=param_J5_640 (node coordinates and the
  !      static wavelet weights overl_areas and I_u_wgt at J5, see coarse_grid_mod read_root_file)
  !
  !   Both grids: writes j5geom-RRRR.bin, the J5 geometry, weights, masks and levels of each of the
  !      640 J5 root-sized patches over i,j = -BDRY_THICKNESS..PATCH_SIZE+BDRY_THICKNESS-1 (tools/j5_root/compare.py)
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL, BDRY_THICKNESS, EDGE, N_BDRY, TRIAG, N_SUB_DOM, N_SUB_DOM_PER_DIM, N_GLO_DOMAIN, &
       min_level, grid_type, theta_grid
  use patch_mod,  only : PATCH_SIZE
  use domain_mod, only : grid, get_offs_Domain, idx, chd_offs
  use arch_mod,   only : barrier, glo_id, n_process
  use main_mod,   only : init_basic, init_structures
  use shared_mod, only : DAY, JOULE, KELVIN, KG, KM, METRE, N_VARIABLE, RAD, SECOND, &
       Hdim, Ldim, Mudim, Pdim, Tdim, Tempdim, Thetadim, Udim, &
       adapt_dt, c_g, c_p, c_s, c_v, compressible, default_thresholds, gamma, grav_accel, &
       kappa, level_start, log_min_mass, max_depth, omega, p_0, physics_model, physics_type, R_d, radius, &
       ref_density, ref_density_air, run_id, time, time_end, uniform, vtk_grid, wave_speed, zlevels

  use adapt_mod,           only : WT_after_step 
  use arch_mod,            only : finalize, init_arch_mod, rank
  use comm_mpi_mod,        only : init_comm_mpi_mod, start_timing, stop_timing, write_load_conn
  use domain_mod,          only : sol, trend, wav_coeff
  use init_physics_mod,    only : convecAdj_model, diurnal, obliquity, radiation_model, soil_model, turbulence_model
  use checkpoint_mod,      only : dump_adapt_mpi 
  use io_vtk_mod,          only : write_and_export
  use main_mod,            only : initialize, time_step
  use multi_level_mod,     only : trend_ml
  use std_atm_profile_mod, only : std_surf_pres

  use test_case_mod,       only : assign_functions, dz, initialize_seed, print_log, print_test_case_parameters,  &
       read_test_case_parameters, T_0, topo_test, total_cpu_time, u_0

  implicit none

  integer,    parameter :: VERSION = 4, NREC = 18, NG = 55, NBELOW = 35, NG4 = 47
  integer(8), parameter :: HEADER_BYTES = 24

  ! Initialize mpi, shared variables and domains
  call init_arch_mod 
  call init_comm_mpi_mod
  call read_test_case_parameters   

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Numerical method parameters
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !Laplace_divu = 1
  adapt_dt                 = .true.                          ! adapt time step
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
  call initialize_seed
  call init_basic
  call init_structures

  if (ROOT_LEVEL < min_level) call write_root_file
  call write_geometry

  call barrier
  if (rank == 0) write (6,'(a)') 'j5_root: done'
  call finalize

contains

  subroutine new_domains (d, n, dnew, pnew)
    ! The 640-Domain root patches held by local Domain d: global id and patch here
    implicit none
    integer, intent(in)  :: d
    integer, intent(out) :: n, dnew(4), pnew(4)

    integer :: c, d_glo, i0, j0, loz, split

    d_glo = glo_id(rank+1, d)
    if (ROOT_LEVEL == min_level) then
       n = 1 ; dnew(1) = d_glo ; pnew(1) = 1
    else
       if (N_GLO_DOMAIN /= 160 .or. ROOT_LEVEL /= 4) error stop 'j5_root: legacy grid must be param_J5'
       loz = d_glo / N_SUB_DOM ; split = modulo (d_glo, N_SUB_DOM)
       i0 = modulo (split, N_SUB_DOM_PER_DIM) ; j0 = split / N_SUB_DOM_PER_DIM
       n = 4
       do c = 1, 4
          pnew(c) = grid(d)%patch%elts(1+1)%children(c)
          dnew(c) = 4*N_SUB_DOM*loz + 2*N_SUB_DOM_PER_DIM * (2*j0 + chd_offs(2,c)/(PATCH_SIZE/2)) &
               + 2*i0 + chd_offs(1,c)/(PATCH_SIZE/2)
       end do
    end if
  end subroutine new_domains

  subroutine write_root_file
    implicit none
    integer, parameter :: NB = PATCH_SIZE + 2*BDRY_THICKNESS
    integer        :: c, d, dnew(4), e, i, id, j, k, n, pnew(4), r, t, u
    integer(8)     :: pos
    integer        :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    real(dp)       :: rec(NREC), below(NBELOW), h(NG4)
    character(999) :: filename

    write (filename, '(a,a,a,i2.2,a,i4.4,a)') "grids/", trim (grid_type), "_root_J", min_level, "_D", 640, ".bin"
    do r = 1, n_process
       if (r /= rank+1) then
          call barrier
          cycle
       end if
       if (rank == 0) then
          open (newunit = u, file = trim (filename), status = "new", form = "unformatted", access = "stream", action = "write")
          write (u) [VERSION, min_level, 640, PATCH_SIZE], theta_grid
       else
          open (newunit = u, file = trim (filename), status = "old", form = "unformatted", access = "stream", action = "readwrite")
       end if
       do d = 1, size(grid)
          call new_domains (d, n, dnew, pnew)
          do c = 1, n
             call get_offs_Domain (grid(d), pnew(c), offs, dims)
             do j = 0, PATCH_SIZE-1
                do i = 0, PATCH_SIZE-1
                   id = idx (i, j, offs, dims) + 1
                   rec(1:3)   = [grid(d)%node%elts(id)%x, grid(d)%node%elts(id)%y, grid(d)%node%elts(id)%z]
                   rec(4:7)   = grid(d)%overl_areas%elts(id)%a
                   rec(8:9)   = grid(d)%overl_areas%elts(id)%split
                   rec(10:18) = grid(d)%I_u_wgt%elts(id)%enc
                   pos = 1 + HEADER_BYTES + 8_8 * NREC * (int (dnew(c), 8) * PATCH_SIZE**2 + j * PATCH_SIZE + i)
                   write (u, pos=pos) rec
                end do
             end do
             do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                   id = idx (i, j, offs, dims) + 1
                   pos = 1 + HEADER_BYTES + 8_8 * NREC * 640 * PATCH_SIZE**2 &
                        + 8_8 * 3 * (int (dnew(c), 8) * NB**2 + (j + BDRY_THICKNESS) * NB + i + BDRY_THICKNESS)
                   write (u, pos=pos) grid(d)%node%elts(id)%x, grid(d)%node%elts(id)%y, grid(d)%node%elts(id)%z
                   ! section 4: derived geometry and weights at the same position
                   associate (dom => grid(d), i0 => id-1)
                     do e = 0, EDGE-1
                        h(1+3*e:3+3*e) = [dom%midpt%elts(EDGE*i0+e+1)%x, dom%midpt%elts(EDGE*i0+e+1)%y, &
                             dom%midpt%elts(EDGE*i0+e+1)%z]
                        h(16+e) = dom%len%elts(EDGE*i0+e+1)
                        h(19+e) = dom%pedlen%elts(EDGE*i0+e+1)
                     end do
                     do t = 0, TRIAG-1
                        h(10+3*t:12+3*t) = [dom%ccentre%elts(TRIAG*i0+t+1)%x, dom%ccentre%elts(TRIAG*i0+t+1)%y, &
                             dom%ccentre%elts(TRIAG*i0+t+1)%z]
                        h(22+t) = dom%triarea%elts(TRIAG*i0+t+1)
                        h(24+t) = dom%coriolis%elts(TRIAG*i0+t+1)
                     end do
                     h(26:31) = dom%areas%elts(id)%part
                     h(32)    = dom%areas%elts(id)%hex_inv
                     h(33:36) = dom%overl_areas%elts(id)%a
                     h(37:38) = dom%overl_areas%elts(id)%split
                     h(39:47) = dom%I_u_wgt%elts(id)%enc
                   end associate
                   pos = 1 + HEADER_BYTES + 8_8 * NREC * 640 * PATCH_SIZE**2 + 8_8 * 3 * 640 * NB**2 + 8_8 * NBELOW * 640 &
                        + 8_8 * NG4 * (int (dnew(c), 8) * NB**2 + (j + BDRY_THICKNESS) * NB + i + BDRY_THICKNESS)
                   write (u, pos=pos) h
                end do
             end do
             ! level below the new root: block of the legacy root patch under child c
             call get_offs_Domain (grid(d), 1, offs, dims)
             k = 0
             do j = 0, 2
                do i = 0, 2
                   id = idx (chd_offs(1,c)+i, chd_offs(2,c)+j, offs, dims)
                   do e = 1, EDGE
                      k = k + 1 ; below(k) = grid(d)%len%elts(EDGE*id+e)
                   end do
                end do
             end do
             do j = 0, 1
                do i = 0, 1
                   id = idx (chd_offs(1,c)+i, chd_offs(2,c)+j, offs, dims)
                   do t = 1, TRIAG
                      k = k + 1 ; below(k) = grid(d)%triarea%elts(TRIAG*id+t)
                   end do
                end do
             end do
             pos = 1 + HEADER_BYTES + 8_8 * NREC * 640 * PATCH_SIZE**2 + 8_8 * 3 * 640 * NB**2 + 8_8 * NBELOW * dnew(c)
             write (u, pos=pos) below
          end do
       end do
       close (u)
    end do
  end subroutine write_root_file

  subroutine write_geometry
    implicit none
    integer        :: c, d, dnew(4), e, i, id, j, n, pnew(4), t, u, valid
    integer        :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    real(dp)       :: g(NG)
    character(64)  :: filename

    write (filename, '(a,i4.4,a)') "j5geom-", rank, ".bin"
    open (newunit = u, file = trim (filename), status = "new", form = "unformatted", access = "stream", action = "write")
    do d = 1, size(grid)
       call new_domains (d, n, dnew, pnew)
       do c = 1, n
          call get_offs_Domain (grid(d), pnew(c), offs, dims)
          do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
             do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                id = idx (i, j, offs, dims)
                g = 0.0_dp
                valid = 0
                if (id >= 0 .and. id < grid(d)%node%length) then
                   valid = 1
                   associate (dom => grid(d))
                     g(1:3) = [dom%node%elts(id+1)%x, dom%node%elts(id+1)%y, dom%node%elts(id+1)%z]
                     do e = 0, EDGE-1
                        g(4+3*e:6+3*e) = [dom%midpt%elts(EDGE*id+e+1)%x, dom%midpt%elts(EDGE*id+e+1)%y, &
                             dom%midpt%elts(EDGE*id+e+1)%z]
                        g(19+e) = dom%len%elts(EDGE*id+e+1)
                        g(22+e) = dom%pedlen%elts(EDGE*id+e+1)
                        g(52+e) = real (dom%mask_e%elts(EDGE*id+e+1), dp)
                     end do
                     do t = 0, TRIAG-1
                        g(13+3*t:15+3*t) = [dom%ccentre%elts(TRIAG*id+t+1)%x, dom%ccentre%elts(TRIAG*id+t+1)%y, &
                             dom%ccentre%elts(TRIAG*id+t+1)%z]
                        g(25+t) = dom%triarea%elts(TRIAG*id+t+1)
                        g(27+t) = dom%coriolis%elts(TRIAG*id+t+1)
                     end do
                     g(29:34) = dom%areas%elts(id+1)%part
                     g(35)    = dom%areas%elts(id+1)%hex_inv
                     g(36:39) = dom%overl_areas%elts(id+1)%a
                     g(40:41) = dom%overl_areas%elts(id+1)%split
                     g(42:50) = dom%I_u_wgt%elts(id+1)%enc
                     g(51)    = real (dom%mask_n%elts(id+1), dp)
                     g(55)    = real (dom%level%elts(id+1), dp)
                   end associate
                end if
                write (u) dnew(c), i, j, valid, g
             end do
          end do
       end do
    end do
    close (u)
  end subroutine write_geometry
end program j5_root

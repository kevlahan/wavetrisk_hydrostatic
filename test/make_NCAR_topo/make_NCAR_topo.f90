module make_NCAR_topo_procs_mod
  ! These routines are passed to apply_onescale: module procedures, not internal ones of the program, since
  ! gfortran passes an internal procedure through a trampoline on the stack at -O0, which faults on a
  ! non-executable stack (-z noexecstack)
  use shared_mod,           only : N_BDRY
  use domain_mod,           only : Domain, exner_fun, idx, topography
  use std_atm_profile_mod,  only : std_surf_pres
  implicit none
contains
  subroutine surface_pressure (dom, i, j, zlev, offs, dims)

    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d = dom%id+1
    id = idx (i, j, offs, dims) + 1

    call std_surf_pres (topography%data(d)%elts(id), exner_fun(1)%data(d)%elts(id))
  end subroutine surface_pressure


  subroutine sub_surface_pressure (dom, i, j, zlev, offs, dims)
    ! Subtracts the standard atmosphere surface pressure of the current height from exner_fun(1) (before smoothing)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: d, id
    real(8)  :: p_s

    d = dom%id+1
    id = idx (i, j, offs, dims) + 1

    call std_surf_pres (topography%data(d)%elts(id), p_s)
    exner_fun(1)%data(d)%elts(id) = exner_fun(1)%data(d)%elts(id) - p_s
  end subroutine sub_surface_pressure


  subroutine add_surface_pressure (dom, i, j, zlev, offs, dims)
    ! Adds the standard atmosphere surface pressure of the current height to exner_fun(1) (after smoothing)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: d, id
    real(8)  :: p_s

    d = dom%id+1
    id = idx (i, j, offs, dims) + 1

    call std_surf_pres (topography%data(d)%elts(id), p_s)
    exner_fun(1)%data(d)%elts(id) = exner_fun(1)%data(d)%elts(id) + p_s
  end subroutine add_surface_pressure
end module make_NCAR_topo_procs_mod

program make_NCAR_topo
  ! Computes and saves NCAR topography data
  
  use kind_mod
  use shared_mod
  use diagnostics_mod
  use domain_mod
  use integrate_mod
  use main_mod
  use NCAR_topo_mod
  use sso_statistics_mod, only : cal_sso_statistics
  use time_integr_mod
  use test_case_mod
  use topo_grid_descriptor_mod
  use wavelet_mod
  use make_NCAR_topo_procs_mod, only : add_surface_pressure, sub_surface_pressure, surface_pressure
  
  implicit none
  
  integer         :: d, l, status
  real(8)         :: fine_mass
  character(9999) :: cmd, del_files, grid_name, jmin_txt, jmax_txt, smth_txt, topo_desc 

  ! Initialize mpi, shared variables and domains
  call init_arch_mod 
  call init_comm_mpi_mod  
  
  if (n_process > 1) then
     if (rank == 0) write (6,'(/,a,/)') '!!! Must run make_NCAR_topo on a single core ... aborting !!!'
     call abort_run
  end if

  ! Read test case parameters
  call read_test_case_parameters

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Standard (shared) parameter values for the simulation
  test_case     = 'make_NCAR_topo'
  zlevels       = 1
  radius        = 6371d0    * KM              ! mean radius of the Earth
  grav_accel    = 9.80616d0 * METRE/SECOND**2 ! gravitational acceleration 
  tol           = 0d0                         ! non-adaptive grid
  resume        = -1                          ! fresh start
  analytic_topo = .false.                     ! use analytic topography
  sso           = .true.                      ! save the statistics of the subgrid scale orography as well

  ! Initialize functions
  call assign_functions

  ! Initialize variables
  call initialize ('topo')
  
  call print_test_case_parameters
 
  if (analytic_topo) then ! analytic topography (restricted from finest level)
     topo_file = "analytic_topo"
     call apply_onescale (init_topo, max_level, z_null, 0, 1)
  else                    ! NCAR topography
     ! Write out grid coordinates for NCAR data
     write (jmin_txt,'(i2.2)') min_level
     write (jmax_txt,'(i2.2)') max_level
     grid_name = trim(run_id)//'_J'//trim(jmin_txt)//'J'//trim(jmax_txt)
     topo_desc = trim(grid_name)//'_topo_grid'

     call write_grid_coords (topo_desc)

     topo_desc = trim(grid_name)//'_topo_grid'

     write (smth_txt,'(f5.1)') smth_scl
     smth_txt = repeat ('0', 5-len_trim(adjustl(smth_txt))) // adjustl(smth_txt) ! add leading zeros

     ! Generate smoothed NCAR topography using cube_to_target
     write (cmd,'(a)') &
          "./cube_to_target &
          
          &--no_ridges --smoothing_over_ocean &
          
          &--grid_descriptor_file="//"'"//trim(topo_desc)//"' &
          
          &--intermediate_cs_name="//"'"//trim(topo_data)//"' &
          
          &--output_grid="//"'"//trim(grid_name)//"' &
          
          &--smoothing_scale="//trim(smth_txt)// &
          
          " -u Nicholas Kevlahan kevlahan@mcmaster.ca -q"//" ." 

     call execute_command_line (trim (cmd), exitstat=status)
     if (status /= 0) then
        write (0,'(/,a,i0,a,/)') "ERROR: cube_to_target failed (exit status ", status, ") ... aborting"
        call abort_run
     end if

     ! Assign to grid topography at max_level
     topo_file = trim(grid_name)//"_"//trim(smth_txt)//"km"
     call assign_height (trim (topo_file))
  end if

  ! Set surface pressure at max_level to standard atmosphere value (stored in exner_fun(1))
  call apply_onescale (surface_pressure, max_level, z_null, 0, 1)
  exner_fun(1)%bdry_uptodate = .false.

  ! Restrict topography and surface pressure to each coarser level l from level l+1, then (optionally) smooth the
  ! topography at level l. The smoothing is applied after the restriction, so it is kept in the saved level l and is
  ! carried to the coarser levels by their restriction from level l. Surface pressure follows the heights: it is
  ! restricted with them, and where the smoothing changes the height h it changes by the same change in the standard
  ! atmosphere surface pressure, p_s(h_smoothed) - p_s(h). Without smoothing both are the restrictions of the
  ! max_level values.
  do l = max_level-1, min_level, -1
     call scalar_restriction (topography,   restrict_type, fine=l+1, coarse=l)
     call scalar_restriction (exner_fun(1), restrict_type, fine=l+1, coarse=l)
     if (nsmth_Laplace /= 0) then
        call apply_onescale (sub_surface_pressure, l, z_null, 0, 1)
        call smooth_topo (l)
        call apply_onescale (add_surface_pressure, l, z_null, 0, 1)
        exner_fun(1)%bdry_uptodate = .false.
     end if
  end do
  topography%bdry_uptodate = .false.
  call update_bdry (topography, NONE)
  exner_fun(1)%bdry_uptodate = .false.
  call update_bdry (exner_fun(1), NONE)

  ! Compute topography gradients at edges (stored in sol(S_VELO,1))
  do l = max_level, min_level, -1
     do d = 1, size(grid)
        scalar => topography%data(d)%elts
        velo   => sol(S_VELO,1)%data(d)%elts
        call apply_onescale_d (cal_grad_topo, grid(d), l, z_null, 0, 1)
        nullify (scalar, velo)
     end do
  end do
  sol(S_VELO,1)%bdry_uptodate = .false.
  call update_bdry (sol(S_VELO,1), NONE)

  ! Interpolate topography gradients to nodes
  do l = max_level, min_level, -1
     do d = 1, size(grid)
        velo  => sol(S_VELO,1)%data(d)%elts
        velo1 => grid(d)%u_zonal%elts
        velo2 => grid(d)%v_merid%elts
        call apply_onescale_d (interp_UVW_latlon, grid(d), l, z_null, 0, 1)
        nullify (velo1, velo2)
     end do
  end do
  
  ! Statistics of the subgrid scale orography at every level, from the heights and slopes at max_level
  call cal_sso_statistics

  ! Check mass conservation
  fine_mass = integrate_hex (topo, z_null, max_level)
  do l = max_level-1, min_level, -1
     write (6,'(a,i2,a,es10.4)') &
          "Relative mass error at level ", l, " = ", abs (integrate_hex (topo, z_null, l) - fine_mass)/fine_mass
  end do

  ! Save topography data on all non-adaptive levels
  call save_topo

  ! Delete temporary files (none with analytic topography)
  if (rank == 0 .and. .not. analytic_topo) then
     write (del_files, '(a,a)') trim (topo_file)//'.nc ', trim (topo_desc)//'.nc'
     cmd = 'bash -c "\rm '//trim(del_files)//'"'
     call execute_command_line (trim (cmd))
  end if

  call finalize
  
contains
  
end program make_NCAR_topo

module main_mod

  use, intrinsic :: ieee_arithmetic

  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL, init_checkpoint
  use shared_mod, only : ADJZONE, AT_NODE, AT_EDGE, BDRY_THICKNESS, CP_EVERY, DATA_GRID, DAY, EDGE, MATH_PI, N_BDRY, &
       N_GLO_DOMAIN, N_VARIABLE, NCAR_topo, NONE, &
       S_DIVU, S_ROTU, S_MASS, S_TEMP, S_VELO, TRIAG, TRSK, XU_GRID, RT, DG, UP, LORT, UPLT, &
       Laplace_divu, Laplace_rotu, Laplace_sclr, adapt_dt, Area_avg, C_visc, diffusion_scheme, a_vert, a_vert_mass, b_vert, b_vert_mass, cfl_safety, compressible, cp_idx, &
       dt, dt_init, dt_write, dx_avg, gamma, grav_accel, iremap, iremap_max, istep, istep_cumul, itime, iwrite, &
       linear_solver, level_start, level_end, log_min_mass, log_total_mass, match_time, &
       min_mass, min_mass_remap, min_level, max_level, mode_split, n_active, n_domain, n_node_old, n_patch_old, optimize_grid, &
       P_top, penta_node, penta_node_std, physics_type, physics_model, r_adv, r_dif, radius, regrid_gap, regrid_ratio, remap, &
       R_d, run_id, sigma_z, resume, scalars, sso, test_case, theta_grid, threshold, threshold_def, threshold_scale, &
       time, time_end, timeint_type, tke_closure, vert_diffuse, vtk_grid, wave_speed, z_null, zlevels, zmin, zmax, &
       dt_rule, c_baroclinic, cfl_baroclinic

  use arch_mod,           only : abort_run, barrier, distribute_grid, glo_id, init_arch_mod, n_process, rank
  use adapt_mod,          only : adapt, compress_wavelets_scalar, split_scalar_end, split_scalar_start, split_step_end, &
       split_step_start, tke_inv_pending
  use coarse_grid_mod,    only : read_optim_grid, smooth_Xu, update_geom_check_grid, zrotate
  use root_startup_mod,   only : make_root_level, copy_root_part
  use comm_mod,           only : get_coord, set_coord
  use comm_mpi_mod,       only : init_comm_mpi_mod
  use zero_poison_mod,    only : check_computed, check_computed1, poison_zero, poison_zero1
  use diagnostics_mod,    only : rho_dz_i, theta_i, theta2temp
  use domain_ops_mod,     only : apply_interscale, apply_no_bdry,  apply_onescale2
  use geom_mod,           only : number_hex
  use init_mod,           only : z_coords
  use integrate_mod,      only : integrate_hex, integrate_tri
  use checkpoint_mod,     only : CP_KEPT, CP_PHASE, dump_adapt_mpi, load_adapt_mpi, loaded_version, read_checkpoint_directory
  use io_vtk_mod,         only : write_and_export
  use horiz_diffusion_mod, only : nu_scale
  use lin_solve_mod,      only : Full_Multigrid, Scheduled_Relaxation_Jacobi
  use lnorms_mod,         only : lnorm
  use mask_mod,           only : init_masks, keep_level
  use multi_level_mod,    only : trend_ml, free_layer_scratch
  use NCAR_topo_mod,      only : load_topo
#ifdef PHYSICS
  use sso_mod,            only : sso_step
#endif
  use patch_mod,          only : PATCH_SIZE
  use refine_patch_mod,   only : add_second_level, comm_root_areas
  use remap_mod,          only : remap_vertical_coordinates
  use save_index_mod,     only : index_checkpoint
  use utils_mod,          only : hex_len, hex_pedlen, interp, porous_density, tri_perim
  use vert_diffusion_mod, only : vertical_diffusion
  use wavelet_mod,        only : forward_scalar_transform, forward_wavelet_transform, init_wavelets, inverse_scalar_transform, &
                                 inverse_wavelet_transform
  
  use comm_mpi_mod, only : comm_nodes3_mpi, init_comm_mpi, recv_lengths, recv_offsets, req, send_lengths, send_offsets, &
       sum_int,  sync_max_int, sync_min_real, write_load_conn

  use domain_mod, only : Domain, bernoulli, divu, dscalar, grid, &
       dvelo, exner, exner_fun, h_flux, horiz_flux, ke, qe, scalar, mass, temp, velo, vort, wc_s, wc_u, &
       Kt, Kv, Laplacian_scalar, Laplacian_vector, penal_edge, penal_node, sso_param, &
       sol, sol_mean, tke, topography, topography_data, trend, wav_coeff, wav_tke, id_edge, idx

  use init_mod, only : apply_initial_conditions, elliptic_solver, init_geometry, init_grid, &
       initialize_a_b_vert, initialize_thresholds, initialize_dt_viscosity, &
       precompute_geometry, set_level

  use time_integr_mod, only : dt_step, dt_step_split, horiz_diffusion_step, init_RK_mem, q1, q2, q3, q4, dq1, &
       Euler, Euler_split, Euler_split_step, RK2_split, RK3, RK3_split, RK33_opt, RK34_opt, RK4, RK4_split, RK45_opt

  use coord_arithmetic_mod

#ifdef PHYSICS
  use init_physics_mod,  only : init_physics, init_soil_grid, physics_initialized
  use physics_simple_mod,      only : physics_simple_step
  use physics_Held_Suarez_mod, only : trend_physics_Held_Suarez
  use callkeys, only : lverbose
#endif

  implicit none

  private
  public :: cpt_min_mass, initialize, init_basic, init_structures, restart, time_step
  public :: dt_taken, split_step_case
  protected :: dt_taken

  ! A driver's own split step (drake's relaxation, jet's nudging): split_steps takes it last, with the step's size h.
  ! Null unless the driver sets it
  abstract interface
     subroutine split_step_sub (h)
       import :: dp
       real(dp), intent(in) :: h
     end subroutine split_step_sub
  end interface
  procedure (split_step_sub), pointer :: split_step_case => null ()

  integer, dimension(:), allocatable :: n_active_edges, n_active_nodes, node_level_start, edge_level_start
  real(dp)                           :: dt_new, initial_total_mass, time_mult
  logical                            :: mass_reference_set = .false. ! initial_total_mass is set
  real(dp)                           :: dt_loc, min_mass_loc
  integer                            :: dt_kind                  ! dt_rule: 0 "edge", 1 "gershgorin", 2 "baroclinic"

  ! Size of the step time_step took last (0 before the first step). print_log reports it, not dt: a checkpoint's restart
  ! sets dt to the next step's size. A restart leaves it unchanged (checkpoints do not hold it: a new process resuming
  ! takes a step before it logs)
  real(dp)                           :: dt_taken = 0.0_dp

  ! The regrid (regrid_due): all ranks' stored nodes and the busiest rank's stored nodes per active node right after the
  ! last regrid (-1 before the first)
  integer                            :: regrid_stored = -1
  real(dp)                           :: regrid_busiest = -1.0_dp
  ! The cumulative step of the last load (restart): regrid_due counts the steps since
  integer                            :: load_step = 0

  
  type Initial_State
     integer                                          :: n_patch, n_bdry_patch, n_node, n_edge, n_tria
     integer, dimension(AT_NODE:AT_EDGE,N_GLO_DOMAIN) :: pack_len, unpk_len
  end type Initial_State
  
  type(Initial_State), dimension(:), allocatable :: ini_st

  
contains

  
  subroutine initialize (run_id) 
    ! Initialize from checkpoint or adapt to initialize conditions
    ! (solution is saved and restarted to balance load)
    implicit none
    character(*), intent(in) :: run_id

    ! Mode splitting applies only to incompressible dynamics (before set_time_integrator, which uses it)
    if (compressible) mode_split = .false.

    if (max_level < min_level) then
       if (rank == 0) then
          write (6,'(//,a)') "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          write (6,'(a)') "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          write (6,'(a)')   "!!                                                                                 !!"
          write (6,'(2(a,i2),a)') "!!                max_level < min_level: ", max_level, " < ", min_level, &
               " ... aborting                      !!"
          write (6,'(a)')   "!!                                                                                 !!"
          write (6,'(a)') "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          write (6,'(a,//)') "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
       end if
       call abort_run
    end if

#ifdef PHYSICS
    if (physics_model .and. physics_type == "Simple") call init_soil_grid
#endif

    ! Linear solver
    select case (linear_solver)
    case ("FMG")
       elliptic_solver => Full_Multigrid
    case ("SRJ")
       elliptic_solver => Scheduled_Relaxation_Jacobi
    end select

    call set_time_integrator

    ! Ensure data and check point is saved at least once
    if (dt_write > time_end) then
       dt_write = time_end
       CP_EVERY = 1
    end if

    if (resume >= 0) then
       cp_idx = resume
       call read_checkpoint_directory (cp_idx)
       call restart
       if (trim (test_case) /= "spherical_harmonics") call index_checkpoint (cp_idx) ! an earlier run may have no index
    else
       call init_basic
       call init_structures

       if (rank == 0) write (6,'(/,a,/)') &
            '----------------------------------------------------- Adapting initial grid &
            &------------------------------------------------------'
       if (NCAR_topo) call load_topo

       ! Apply initial conditions 
       call count_active

       ! A start from rest (drake) refines to max_level: the velocity norms are zero, so with dynamic thresholds (tol
       ! times the norm) the velocity threshold is zero, and the test abs (wavelet) >= threshold (here and in the masks)
       ! keeps every edge active. Intended: the first step runs on the full grid, and its adapt then coarsens it.
       ! climate floors its velocity thresholds (u_floor), so its initial grid follows the mass and Theta thresholds
       do while (level_end < max_level)
          if (rank == 0) write (6,'(a,i2,a,i2)') 'Initial refinement Level ', level_end, ' -> ', level_end+1

          ! Set current number of nodes
          node_level_start = grid%node%length+1; edge_level_start = grid%midpt%length+1
          n_patch_old      = grid%patch%length;  n_node_old       = grid%node%length

          call adapt        ! extend grid
          call count_active ! apply initial conditions on new grid and count new active wavelets

          if (n_active(AT_NODE) == 0 .and. n_active(AT_EDGE) == 0) exit ! no further active grid points
       end do

       if (rank == 0) write (6,'(a,/)') &
            '------------------------------------------------- Finished adapting initial grid &
            &-------------------------------------------------'

       call adapt ; dt_new = cpt_dt ()
       ! n_active as counted by cpt_dt, the dof of the log
       if (rank == 0) write (6,'(a,i12,/)') 'Initial number of active nodes and edges = ', sum (n_active)
       call count_active

       if (trim (test_case) /= "make_NCAR_topo" .and. init_checkpoint) then
          call write_checkpoint
       else if (log_total_mass) then
          call cal_total_mass (.true.) ! reference for the mass log, which the restart sets after an initial checkpoint
       end if
    end if
    if (trim (test_case) /= "make_NCAR_topo" .and. trim (test_case) /= "spherical_harmonics") call write_and_export (vtk_grid)
    call barrier

    call initialize_dt_viscosity
    call initialize_thresholds

#ifdef PHYSICS
    ! (once per process)
    if (physics_model .and. physics_type == "Simple" .and. .not. physics_initialized) call init_physics
#endif
  end subroutine initialize


  subroutine count_active
    ! Apply initial conditions and count the wavelets above threshold in the new patches: the sum over the layers and scalars,
    ! with the halo copies. Only zero or not zero matters (initialize); the number of active points is counted by cpt_dt
    implicit none
    integer :: d, i, k, v

    call apply_initial_conditions
    call forward_wavelet_transform (sol, wav_coeff) 

    ! Initialize thresholds to default values for this grid (possibly based on mean values)
    call initialize_thresholds

    if (level_end /= level_start) then
       n_active = 0
       ! The model layers only, as the masks (mask_tol_vars). The other layers (soil, drake's free surface zlevels+1)
       ! have fields that are zero with a zero threshold (tol times a zero norm), so all of those wavelets counted as
       ! active and the initial refinement never stopped before max_level
       do k = 1, zlevels
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                wc_s => wav_coeff(v,k)%data(d)%elts
                do i = node_level_start(d), grid(d)%node%length
                   if (abs (wc_s(i)) >= threshold(v,k) * threshold_scale(grid(d)%level%elts(i))) &
                        n_active(AT_NODE) = n_active(AT_NODE) + 1
                end do
                nullify (wc_s)
             end do
             wc_u => wav_coeff(S_VELO,k)%data(d)%elts
             do i = edge_level_start(d), grid(d)%midpt%length
                if (abs (wc_u(i)) >= threshold(S_VELO,k) * threshold_scale(grid(d)%level%elts((i-1)/EDGE+1))) &
                     n_active(AT_EDGE) = n_active(AT_EDGE) + 1
             end do
             nullify (wc_u)
          end do
       end do

       ! Sum results over all ranks
       n_active(AT_NODE) = sum_int (n_active(AT_NODE)) ; n_active(AT_EDGE) = sum_int(n_active(AT_EDGE))

       if (rank == 0) write (6,'(a,i2,1x,2(a,i12,1x),/)') &
            'Level = ', level_end, 'new wavelets above threshold, sum over layers and halos: nodes = ', n_active(AT_NODE), &
            'edges = ', n_active(AT_EDGE)
    end if
  end subroutine count_active


  subroutine record_init_state (init_state)
    implicit none
    type(Initial_State), allocatable, intent(out) :: init_state(:)

    integer :: d, i, v

    allocate (init_state(size(grid)))

    do d = 1, size(grid)
       init_state(d)%n_patch      = grid(d)%patch%length
       init_state(d)%n_bdry_patch = grid(d)%bdry_patch%length
       init_state(d)%n_node       = grid(d)%node%length
       init_state(d)%n_edge       = grid(d)%midpt%length
       init_state(d)%n_tria       = grid(d)%ccentre%length
       do i = 1, N_GLO_DOMAIN
          do v = AT_NODE, AT_EDGE
             init_state(d)%pack_len(v,i) = grid(d)%pack(v,i)%length 
             init_state(d)%unpk_len(v,i) = grid(d)%unpk(v,i)%length 
          end do
       end do
    end do
  end subroutine record_init_state


  subroutine set_time_integrator
    ! Sets time integration scheme and associated stability factors as specified in test case
    implicit none

    if (all (trim (diffusion_scheme) /= ["dynamics  ", "split_step"])) then
       if (rank == 0) write (6,'(3a)') 'diffusion_scheme = "', trim (diffusion_scheme), '" is neither "dynamics" nor "split_step"'
       call abort_run
    end if

    if (mode_split) then 
       select case (timeint_type)
       case ("Euler")
          dt_step_split => Euler_split
          r_adv = 1.0_dp
          r_dif = 2.0_dp
       case ("RK2")
          dt_step_split => RK2_split
          r_adv = 1.0_dp
          r_dif = 2.0_dp
       case ("RK3")
          dt_step_split => RK3_split
          r_adv = sqrt (3.0_dp)
          r_dif = 2.51_dp
       case ("RK4")
          dt_step_split => RK4_split
          r_adv = 2 * sqrt (2.0_dp)
          r_dif = 2.77_dp
       case default
          dt_step_split => RK3_split
          r_adv = sqrt (3.0_dp)
          r_dif = 2.51_dp
       end select
    else
       select case (timeint_type)
       case ("Euler")
          dt_step => Euler
          r_adv = 1.0_dp
          r_dif = 2.0_dp
       case ("RK3")
          dt_step => RK3
          r_adv = sqrt (3.0_dp)
          r_dif = 2.5_dp
       case ("RK4")
          dt_step => RK4
          r_adv = 2 * sqrt (2.0_dp)
          r_dif = 2.77_dp
       case default
          dt_step => RK3
          r_adv = sqrt (3.0_dp)
          r_dif = 2.5_dp
       case ("RK33")
          dt_step => RK33_opt
          r_adv = sqrt (3.0_dp)
       case ("RK34")
          dt_step => RK34_opt
          r_adv = 2.0_dp
       case ("RK45")
          dt_step => RK45_opt
          r_adv = 3.28_dp
       end select
    end if

    ! Diffusion as a split step is one forward Euler step, whatever the scheme of the dynamics
    if (trim (diffusion_scheme) == "split_step") r_dif = 2.0_dp
  end subroutine set_time_integrator


  subroutine write_checkpoint 
    implicit none

    cp_idx = cp_idx + 1
    if (rank == 0) then
       write (6,'(/,a,/)') &
            '************************************************************************&
            &**********************************************************'
       write (6,'(a,i4,a,es10.4,/)') 'Saving checkpoint ', cp_idx, ' at time [day] = ', time / DAY
    end if

    call dump_adapt_mpi (cp_idx, prepare_load=.true.) ! restart loads it next
    call restart

  end subroutine write_checkpoint


  subroutine restart (from_memory)
    ! Fresh restart from checkpoint data (all structures reset). With from_memory, from the records the regrid keeps in
    ! memory: the same restart, which logs one line instead of its banners
    use shared_mod, only : MIN_LEVEL_PATCH

    implicit none
    logical, intent(in), optional :: from_memory

    integer(8) :: itime_from_time
    logical    :: quiet

    quiet = .false.
    if (present (from_memory)) quiet = from_memory

    call deallocate_structures  ! deallocate all dynamic arrays and variables
    call init_basic

    if (rank == 0 .and. .not. quiet) then
       write (6,'(a,/)') &
            '********************************************************* Begin Restart &
            &**********************************************************'
       write (6,'(a,i4,/)') 'Restarting from checkpoint ', cp_idx
    end if
    call barrier

    call init_structures          ! initialize coarsest grid and distribute load
    call load_adapt_mpi (cp_idx) ! load checkpoint data
    load_step = istep_cumul ! the checkpoint's step (regrid_due counts the steps since)
    if (NCAR_topo) call load_topo ! load topography data

    ! The masks: those saved, or, from a checkpoint without them, set from the saved wavelets
    call adapt (.false., loaded_version >= CP_KEPT)
    ! A checkpoint of a layout whose root is below MIN_LEVEL (MIN_LEVEL_PATCH > 1) holds the live MIN_LEVEL
    ! values: the inverse transform starts there. A legacy checkpoint holds only their restriction onto the
    ! root, from which MIN_LEVEL is rebuilt as before; a computational root (MIN_LEVEL_PATCH = 1) holds MIN_LEVEL
    ! itself. A checkpoint is the state at the end of a step (time_step): nothing is pending
    if (loaded_version >= CP_PHASE .and. MIN_LEVEL_PATCH > 1) then
       call inverse_wavelet_transform (wav_coeff, sol, jmin_in=level_start)
       if (vert_diffuse) call inverse_scalar_transform (wav_tke, tke, jmin_in=level_start)
    else
       call inverse_wavelet_transform (wav_coeff, sol, jmin_in=max (level_start-1, ROOT_LEVEL))
       if (vert_diffuse) call inverse_scalar_transform (wav_tke, tke, jmin_in=max (level_start-1, ROOT_LEVEL))
    end if
    call poison_zero (sol) ! ZERO-node poison build only (zero_poison_mod)
    if (vert_diffuse) call poison_zero1 (tke)

    if (trim(test_case) /= "spherical_harmonics") then
       call initialize_dt_viscosity
       call initialize_thresholds

       ! Reference of the mass log: set once in a run, so that the log also shows a change of mass in a save or a regrid
       if (log_total_mass .and. .not. mass_reference_set) call cal_total_mass (.true.)

       ! The checkpoint holds the exact step counter (load_adapt_mpi read it). Recomputed from time it is off by up to a
       ! few hundred ticks once itime passes 2^53 (a double's mantissa): later steps' time then moves by an ulp, and a
       ! restarted run no longer matches one that never stopped. Keep it, unless time_end (and with it time_mult) has
       ! changed since the save: then the two disagree beyond rounding, and time sets the counter as before
       itime_from_time = nint (time * time_mult, 8)
       if (abs (real (itime_from_time - itime, kind=dp)) > 4 * epsilon (1.0_dp) * time * time_mult + 1) &
            itime = itime_from_time

       dt_new = cpt_dt ()
       dt = dt_new

       if (rank == 0 .and. .not. quiet) then
          write (6,'(/,A,es12.6,3(A,es8.2),A,I2,A,I9,/)') &
               'time [d] = ', time/DAY, &
               '  mass threshold = ', sum (threshold(S_MASS,1:zlevels)) / dble (zlevels), &
               ' temp threshold = ', sum (threshold(S_TEMP,1:zlevels)) / dble (zlevels), &
               ' velo threshold = ', sum (threshold(S_VELO,1:zlevels)) / dble (zlevels), &
               ' Jmax = ', level_end, &
               '  dof = ', sum (n_active)
          write (6,'(A)') &
               '********************************************************** End Restart &
               &***********************************************************'
       end if
    end if
  end subroutine restart


  subroutine time_step 
    implicit none
    integer(8) :: idt, ialign
    logical    :: save_data

    ! New time step
    istep       = istep       + 1
    istep_cumul = istep_cumul + 1
    dt          = dt_new
    idt         = nint (dt * time_mult, 8)

    ! Check whether to save data
    save_data = .false.
    if (dt_write <= time_end) then
       ialign = nint (dt_write * time_mult, 8)
       if (ialign > 0 .and. istep > 1) then
          save_data = (modulo (itime+idt, ialign) < modulo (itime, ialign))
       else
          save_data = .false.
       end if

       if (save_data .and. match_time) then ! adjust time step to match save time exactly
          idt = ialign - modulo (itime,ialign)
          dt = idt / time_mult
       end if
    end if
    dt_taken = dt ! the step's size, which print_log needs after time_step (a checkpoint's restart below changes dt)

    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    Split steps (physics or vertical diffusion and TKE, then a driver's own), on the state the last step ended with
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    call split_steps (dt)

    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    Dynamics time step
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! The dynamics' last transform is forward only: adapt_grid follows (after the remap, which takes the inverse transform
    ! first when due), and its inverse transform rebuilds the finer levels from the same coarse values and wavelets. The
    ! adapt's thresholds read sol before that projection
    if (mode_split) then
       call dt_step_split (dt, inverse = .false.)
    else
       call dt_step (sol(1:N_VARIABLE,1:zlevels), wav_coeff(1:N_VARIABLE,1:zlevels), trend_ml, dt, inverse = .false.)
    end if

    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    Vertical remap when due, at the end of the dynamics
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    call remap_step
    if (log_total_mass) call cal_total_mass (.false.) ! change in total mass

    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    Grid adaptation, on the dynamics' (and remap's) wavelets: the split steps of the next step act on this grid and
    !    do not refine it
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    call adapt_grid

    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    End of the step: update time, then save (checkpoint, export) or regrid
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    itime  = itime + idt
    time   = itime / time_mult

    ! A checkpoint holds the state at the end of the step, on the grid the adapt just set, which a restart rebuilds exactly
    ! from the saved wavelets: nothing is pending, so a run that saves continues exactly as one that does not. The regrid
    ! is the same save and restart with the records kept in memory (no file, no export): the restart rebuilds the grid
    ! the adapt needs, so the patches it no longer needs are freed, and rebalances the Domains over the ranks
    if (save_data) then
       call print_computed_nodes
       iwrite = iwrite + 1
       if (modulo (iwrite, CP_EVERY) == 0) then
          call write_checkpoint ! its restart sets dt_new
       else
          dt_new = cpt_dt ()
       end if
       call write_and_export (vtk_grid)
    else if (regrid_due ()) then
       call regrid ! its restart sets dt_new
    else
       dt_new = cpt_dt ()
    end if
    call check_computed (sol, 'sol') ! ZERO-node poison build only (zero_poison_mod)
    if (tke_closure) call check_computed1 (tke, 'tke')
  end subroutine time_step


  subroutine print_computed_nodes
    ! Prints the number of computed nodes (domain_ops_mod, COMPUTED NODES), the measure of the cost of a step: over all levels, per
    ! task, and on the busiest task with those of its halo, which it computes or exchanges as well. The parallel efficiency
    ! that the distribution of the grid allows is their mean per task over the largest number with the halo
    implicit none
    integer :: d, i, id, n_all, n_halo, n_loc, n_max

    n_loc  = 0
    n_halo = 0
    do d = 1, size (grid)
       n_halo = n_halo + count (grid(d)%mask_n%elts(1:grid(d)%node%length) >= TRSK .and. &
            grid(d)%level%elts(1:grid(d)%node%length) >= level_start)
       do i = 2, grid(d)%patch%length
          if (grid(d)%patch%elts(i)%level < level_start) cycle
          id    = grid(d)%patch%elts(i)%elts_start
          n_loc = n_loc + count (grid(d)%mask_n%elts(id+1:id+PATCH_SIZE**2) >= TRSK)
       end do
    end do
    n_all  = sum_int (n_loc)
    n_max  = sync_max_int (n_loc)
    n_halo = sync_max_int (n_halo)
    if (rank == 0) write (6,'(a,i0,3(a,i0),a,f5.3)') 'Computed nodes = ', n_all, ': per task ', n_all/n_process, &
         ', largest ', n_max, ', largest with halo ', n_halo, ', efficiency of the distribution = ', &
         real (n_all, dp) / n_process / n_halo
  end subroutine print_computed_nodes


  logical function regrid_due ()
    ! Whether time_step regrids at this step. Patches are freed only when the grid is rebuilt (a save's or the regrid's
    ! restart), and a step costs what the busiest rank stores. So regrid when, since the last regrid, the stored nodes
    ! have grown by regrid_ratio either over all ranks (the grid grew) or on the busiest rank per active node of the grid
    ! (the active grid shrank or moved between ranks). Never in the first regrid_gap steps after a load (a save's,
    ! a resume's or a regrid's restart: load_step), and at the first check after it if no regrid has happened yet: a
    ! fresh start stores its whole initial grid. The regrid is exact, so this decides only the cost (two reductions per step)
    implicit none
    integer  :: d, n_loc, n_all, n_max
    real(dp) :: busiest

    regrid_due = .false.
    if (regrid_ratio <= 0.0_dp .or. istep_cumul - load_step <= max (regrid_gap, 1)) return

    n_loc = 0
    do d = 1, size(grid)
       n_loc = n_loc + grid(d)%node%length
    end do
    n_all   = sum_int (n_loc)
    n_max   = sync_max_int (n_loc)
    busiest = real (n_max, dp) / real (max (1, n_active(AT_NODE)), dp)

    regrid_due = regrid_stored < 0 .or. n_all > regrid_ratio * regrid_stored .or. busiest > regrid_ratio * regrid_busiest
  end function regrid_due


  subroutine regrid
    ! Rebuild the grid in memory: dump_adapt_mpi keeps the records, restart reloads them (load_adapt_mpi takes them from
    ! the ranks that held them) on the Domain layout balanced by stored bytes. Records the counts regrid_due compares with
    implicit none
    integer :: d, n_loc, n_before, step, istep_run

    n_loc = 0
    do d = 1, size(grid)
       n_loc = n_loc + grid(d)%node%length
    end do
    n_before = sum_int (n_loc)
    step     = istep_cumul

    istep_run = istep
    call dump_adapt_mpi (cp_idx, in_memory=.true.)
    call restart (from_memory=.true.) ! sets dt_new
    ! The restart counts the steps from 0 again (init_basic), as a save's does, and runs with istep = 0 (update_case then
    ! sets its fields on the whole grid). A run without the regrid goes on counting: time_step's save test (no save at
    ! the first step after a load) must see the same count, or a save due right after the regrid is skipped
    istep = istep_run

    n_loc = 0
    do d = 1, size(grid)
       n_loc = n_loc + grid(d)%node%length
    end do
    regrid_stored  = sum_int (n_loc)
    regrid_busiest = real (sync_max_int (n_loc), dp) / real (max (1, n_active(AT_NODE)), dp) ! counted by the restart
    if (rank == 0) write (6,'(a,i9,a,i12,a,i12)') 'Regrid at step ', step, ': stored nodes ', n_before, ' -> ', regrid_stored
  end subroutine regrid


  subroutine adapt_grid
    ! Adapt the grid on the current wavelets, then rebuild the finer levels on it
    implicit none

    call adapt
    call inverse_wavelet_transform (wav_coeff, sol)
    if (tke_closure) then ! as adapt and the inverse transform do for sol: inactive wavelets to zero, finer levels rebuilt
       call compress_wavelets_scalar (wav_tke)
       call inverse_scalar_transform (wav_tke, tke)
       tke_inv_pending = .false. ! the inverse transform split_scalar_end deferred is this one
    end if
    call poison_zero (sol) ! ZERO-node poison build only (zero_poison_mod)
    if (tke_closure) call poison_zero1 (tke)
  end subroutine adapt_grid


  subroutine split_steps (h)
    ! The split steps of a time step of size h, at the start of the step, before the dynamics: vertical diffusion and the
    ! TKE closure (ocean) or the physics, then the mountain drag (atmosphere), then a driver's own split step
    ! (split_step_case), then horizontal diffusion (diffusion_scheme "split_step"). They act on the grid the last step's
    ! adapt set, and do not refine it
    implicit none
    real(dp), intent(in) :: h

    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !    Physics split step
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    ! Ocean (incompressible) 
    if (vert_diffuse) then ! ocean (incompressible) models
       ! A split step: it updates each level's columns on their own. Its increments are restricted onto the coarser
       ! levels, then transformed (split_step_end), so that the coarse levels are again the restriction of the finer ones.
       ! The TKE closure's tke likewise (split_scalar_end): it follows the adaptive grid as sol does, and a save
       ! (coarse tke + wav_tke) keeps it exactly
       call split_step_start (sol(:,1:zlevels))
       if (tke_closure) call split_scalar_start (tke)
       call vertical_diffusion
       call split_step_end (sol(:,1:zlevels), wav_coeff(:,1:zlevels))
       if (tke_closure) call split_scalar_end (tke, wav_tke)
    end if

    ! Atmosphere (compressible) 
#ifdef PHYSICS
    if (physics_model) then
       select case (physics_type)
       case ("Held_Suarez")
          call Euler_split_step (sol(1:N_VARIABLE,1:zlevels), wav_coeff(1:N_VARIABLE,1:zlevels), &
               trend_physics_Held_Suarez, h)
       case ("Simple")
          ! A split step (soil levels zmin:0 included): its increments are restricted, then transformed (split_step_end)
          call split_step_start (sol(:,zmin:zlevels))
          call physics_simple_step (h)
          call split_step_end (sol(:,zmin:zlevels), wav_coeff(:,zmin:zlevels))
       end select
       if (sso) call sso_step (h) ! drag of the subgrid scale orography
    end if
#endif 

    ! The driver's own split step (drake's relaxation, jet's nudging)
    if (associated (split_step_case)) call split_step_case (h)

    ! Horizontal diffusion, if it is not part of the dynamics
    if (trim (diffusion_scheme) == "split_step") call horiz_diffusion_step (h)
  end subroutine split_steps


  subroutine remap_step
    ! Vertical remapping when due (remap = .true.): minimum relative mass below min_mass_remap, or every iremap_max steps.
    ! A split step: the remap moves the nodes where the dynamics computes trends (mask >= TRSK, remap.f90); the increments
    ! of the nodes split_col flags are restricted, then transformed (split_step_end), which rebuilds the other nodes from
    ! them, so that no trend reads values still on the old vertical grid. The TKE closure's tke likewise (remap_tke moves
    ! it at the same nodes). The remap follows the dynamics, whose last transform was forward only, and precedes the
    ! adapt. The inverse transform then runs first (the remap reads every level), and the remap's own transform is forward
    ! only, as the dynamics' (the adapt's inverse transform rebuilds the finer levels)
    implicit none

    if (remap_due ()) then ! without remap, never (was every iremap_max)
       if (rank == 0 .and. log_min_mass) write (6,'(a)') 'Remapping vertical coordinates ...'
       call inverse_wavelet_transform (wav_coeff, sol)
       call split_step_start (sol(:,1:zlevels))
       if (tke_closure) call split_scalar_start (tke)
       call remap_vertical_coordinates
       call split_step_end (sol(:,1:zlevels), wav_coeff(:,1:zlevels), inverse = .false.)
       if (tke_closure) call split_scalar_end (tke, wav_tke)
       iremap = 1
    else
       iremap = iremap + 1
    end if
  end subroutine remap_step


  logical function remap_due ()
    ! Whether the vertical remap is due: remap = .true. and the minimum relative mass is below min_mass_remap, or
    ! iremap_max steps since the last. After the dynamics (remap_step) the mass is read at the active nodes (mask >=
    ! ADJZONE), which the dynamics computed: the inverse transform is not needed for the decision
    implicit none
    min_mass  = cpt_min_mass ()
    remap_due = remap .and. (min_mass < min_mass_remap .or. iremap >= iremap_max)
  end function remap_due


  subroutine init_basic
    
    implicit none
    
    integer :: l

    call initialize_a_b_vert

    allocate (n_active_edges(min_level-1:max_level), n_active_nodes(min_level-1:max_level))
    n_active_edges = 0; n_active_nodes = 0

    allocate (dx_avg(min_level-1:max_level), Area_avg(min_level-1:max_level))
    do l = min_level-1, max_level
       Area_avg(l) = 4*MATH_PI * radius**2 / number_hex (l)
       dx_avg(l)   = sqrt (2 / sqrt(3.0_dp) * Area_avg(l))
    end do
    allocate (threshold_scale(min_level-1:max_level))
    threshold_scale(:) = sqrt (Area_avg(max_level) / Area_avg)

    istep     = 0
    time_mult = 1.0_dp
  end subroutine init_basic


  subroutine init_structures
    ! Initialize dynamical arrays and structures
    implicit none
    integer :: d, ip

    level_start = min_level
    level_end   = level_start

    ! Distribute and balance grid over processors (necessary for correct restart!)
    call distribute_grid (cp_idx)

    call init_grid
    call init_comm_mpi
    call init_geometry
    call update_geom_check_grid

    ! Computational grid at min_level
    if (ROOT_LEVEL == MIN_LEVEL) then
       ! made as the legacy layout makes it (root_startup_mod; at an in-run restart from what the process kept),
       ! copied in four parts
       call make_root_level
       call copy_root_part (1) ! interior nodes
    else
       select case (optimize_grid)
       case (XU_GRID)
          call smooth_Xu
       case (DATA_GRID)
          call read_optim_grid
       end select
    end if

    ! Coordinates of pentagon nodes
    do ip = 1, 12
       call zrotate (penta_node_std(ip), penta_node(ip), theta_grid)
       penta_node(ip) = radius * penta_node(ip)
    end do

    call comm_nodes3_mpi (get_coord, set_coord)
    if (ROOT_LEVEL == MIN_LEVEL) then
       call copy_root_part (3) ! legacy halo nodes (after the exchange)
       do d = 1, size(grid)
          grid(d)%triarea%elts = 1.0_dp ! as the legacy grid at MIN_LEVEL where triangle areas are not computed
       end do
    end if
    call precompute_geometry

    allocate (node_level_start(size(grid)), edge_level_start(size(grid)))
    edge_level_start = 0
    node_level_start = 0

    if (rank == 0) write (6,'(a,i2,a)') 'Make level J_min = ', min_level, ' ...'

    call init_wavelets
    call init_masks
    if (ROOT_LEVEL < MIN_LEVEL) then
       call add_second_level
    else
       call comm_root_areas
       call copy_root_part (2) ! interior weights, geometry of the level below
       call copy_root_part (4) ! legacy values where the legacy grid has interior cells of sibling patches
    end if

    call apply_onescale2 (set_level, level_start, z_null, -BDRY_THICKNESS, BDRY_THICKNESS)
    if (ROOT_LEVEL < MIN_LEVEL) then
       call keep_level (level_start)
    else
       call root_masks_adjzone
    end if

    call record_init_state (ini_st)

    if (time_end > 0.0_dp) then
       time_mult = 0.5_dp * real( huge(itime), kind=dp ) / time_end
    else
       time_mult = 0.0_dp
    end if

    allocate (n_patch_old(size(grid)), n_node_old(size(grid))); n_patch_old = 2

    call init_RK_mem

    allocate (threshold(1:N_VARIABLE,zmin:zmax), threshold_def(1:N_VARIABLE,zmin:zmax))
  end subroutine init_structures


  subroutine root_masks_adjzone
    ! Masks of a computational root level as they are at that level in the legacy grid after
    ! init_structures, where every node of the fully active level below puts its children in the adjacent zone
    implicit none
    integer :: d

    do d = 1, size(grid)
       grid(d)%mask_n%elts(2:grid(d)%mask_n%length)      = ADJZONE
       grid(d)%mask_e%elts(EDGE+1:grid(d)%mask_e%length) = ADJZONE
    end do
  end subroutine root_masks_adjzone


  subroutine cal_total_mass (initialize_total_mass)
    ! Compute total mass over all vertical layers
    implicit none
    logical, intent(in) :: initialize_total_mass

    integer      :: k
    real(dp)     :: total_mass, mass_error
    character(3) :: int_type = "hex"

    total_mass = 0.0_dp
    do k = 1, zlevels
       select case (int_type)
       case ("hex") ! coarsest level only
          total_mass = total_mass + integrate_hex (rho_dz_i, k, level_start)
       case ("tri") ! all levels
          total_mass = total_mass + integrate_tri (rho_dz_i, k)
       end select
    end do
    if (initialize_total_mass) then
       initial_total_mass = total_mass
       mass_reference_set = .true.
    end if

    mass_error =  (total_mass - initial_total_mass) / initial_total_mass

    if (rank == 0 .and. .not. initialize_total_mass) then
       select case (int_type)
       case ("hex") 
          write (6,'(a,es11.4)') "Relative total mass error on coarsest level (hexagons) = ", mass_error
       case ("tri")
          write (6,'(a,es11.4)') "Relative total mass error on adaptive grid (triangles) = ", mass_error
       end select
    end if
  end subroutine cal_total_mass


  real(dp) function cpt_dt ()
    ! Calculates time step, minimum relative mass and active nodes and edges
    implicit none
    integer, dimension(2) :: n_active_loc

    if (adapt_dt) then
       dt_loc = 1e16_dp
       select case (trim (dt_rule))
       case ("edge")
          dt_kind = 0
       case ("gershgorin")
          dt_kind = 1
       case ("baroclinic")
          dt_kind = 2
          if (compressible .or. .not. mode_split) then
             if (rank == 0) write (6,'(a)') 'dt_rule "baroclinic" needs an incompressible mode_split run'
             call abort_run
          end if
          ! The test case sets c_baroclinic in initialize_dt_viscosity: the initial grid's step, before it, is the edge rule's
          if (c_baroclinic <= 0) dt_kind = 0
       case default
          if (rank == 0) write (6,'(a)') 'dt_rule must be "edge", "gershgorin" or "baroclinic"'
          call abort_run
       end select
    end if
    n_active_nodes = 0
    n_active_edges = 0

    ! Calculate minimum time step, number of active nodes and edges
    call apply_no_bdry (cal_min_dt, z_null)

    ! Time step
    if (adapt_dt) then
       cpt_dt = sync_min_real (dt_loc)
    else
       cpt_dt = dt_init
    end if

    ! Active nodes and edges
    n_active_loc = (/ sum (n_active_nodes(level_start:level_end)), sum(n_active_edges(level_start:level_end)) /)
    n_active = sum_int (n_active_loc)
    level_end = sync_max_int (level_end)
  end function cpt_dt


  subroutine cal_min_dt (dom, i, j, zlev, offs, dims)
    ! Calculates time step and number of active nodes and edges
    ! (uses exact local CFL stability formula for hexagons/pentagons)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                         :: d, e, id, id_i, k, l, lev
    integer,  dimension(1:EDGE)     :: ide
    real(dp)                        :: c, dt_adv, dt_cap, P_k, rho_dz, sqrt_G, T, theta
    real(dp), dimension(0:zlevels)  :: P
    real(dp), dimension(1:EDGE)     :: dx, speed

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_i = id + 1
    ide  = id_edge (id)

    lev  = dom%level%elts(id_i)

    ! Reduction domain (mask logic): the time step and the active counts read the active nodes only
    if (dom%mask_n%elts(id_i) >= ADJZONE) then
       n_active_nodes(lev) = n_active_nodes(lev) + 1

       dx = dom%len%elts(ide)

       if (adapt_dt) then
          ! The Gershgorin and baroclinic rules (shared.f90, dt_rule): the cell's bound sqrt(G_i) (static geometry of its six
          ! edges)
          sqrt_G = 0.0_dp
          if (dt_kind > 0) sqrt_G = sqrt (2 * sum (hex_pedlen (dom, i, j, offs, dims) / hex_len (dom, i, j, offs, dims)) &
               * dom%areas%elts(id_i)%hex_inv)
          select case (dt_kind)
          case (0)
             dt_cap = dt_init
          case (1)
             dt_cap = sqrt (2.0_dp) * dt_init
          case default
             dt_cap = 1e16_dp ! the baroclinic step is finite at rest (c_baroclinic > 0); dt_init is the external mode's
          end select

          if (compressible) P(zlevels) = p_top
          do k = zlevels, 1, -1
             ! Wave speed of the layer: acoustic (compressible) or the test case's (incompressible)
             if (compressible) then
                l = k - 1
                rho_dz = sol_mean(S_MASS,k)%data(d)%elts(id_i) + sol(S_MASS,k)%data(d)%elts(id_i)
                P(l)   = P(l+1) + grav_accel * rho_dz
                P_k    = interp (P(l), P(l+1))

                theta  = theta_i (dom, i, j, k, offs, dims)
                T      = theta2temp (theta, P_k)
                c      = sqrt (gamma * R_d * T)
             else
                c      = wave_speed
             end if

             ! |u| of the node's own three edges only (all rules): the cell's other three belong to its neighbours, may be halo
             ! slots that only some runs feed (a save's restart does not rebuild them), and are checked in their own cells
             speed = abs (sol(S_VELO,k)%data(d)%elts(ide))
             select case (dt_kind)
             case (0)
                dt_adv = cfl_safety * minval (r_adv * dx/4 / (speed + c))
             case (1)
                dt_adv = cfl_safety * r_adv / ((maxval (speed) + c) * sqrt_G)
             case default ! the external mode is implicit (mode_split): the first baroclinic mode and advection
                dt_adv = cfl_baroclinic * r_adv / ((maxval (speed) + c_baroclinic) * sqrt_G)
             end select
             dt_loc = min (dt_cap, dt_loc, dt_adv)
          end do
       end if
    end if

    do e = 1, EDGE
       ! Active count (mask logic)
       if (dom%mask_e%elts(ide(e)) >= ADJZONE) n_active_edges(lev) = n_active_edges(lev) + 1
    end do
  contains
    ! Routines to compute exact amplification factors for diffusive stability on adaptive grid
    ! Example: dt_dif = r_dif / theta_max_sclr ()**Laplace_sclr / nu_scale (S_MASS,1)

    function dt_max_diffusive () 
      ! Maximum diffusive time step: r_dif is the limit of the scheme that applies diffusion (set_time_integrator)
      implicit none
      real(dp), dimension(3) :: dt_max_diffusive

      dt_max_diffusive = [ &
           r_dif / theta_max_sclr ()**Laplace_sclr / nu_scale (S_MASS,1), &
           r_dif / theta_max_divu ()**Laplace_divu / nu_scale (S_DIVU,1), &
           r_dif / theta_max_rotu ()**Laplace_rotu / nu_scale (S_ROTU,1) ]
    end function dt_max_diffusive


    real(dp) function theta_max_sclr ()
      ! Maximum amplification factor for scalar diffusion
      ! (conservative Gershgorin bounds to include irregular pentagons:
      ! about 33% too conservative compared to sharp bounds for regular hexagons)
      implicit none
      real(dp) :: sigma

      sigma = sum (hex_pedlen (dom, i, j, offs, dims) / hex_len (dom, i, j, offs, dims)) * dom%areas%elts(id+1)%hex_inv 

      theta_max_sclr = 2.0_dp * sigma
    end function theta_max_sclr


    real(dp) function theta_max_divu ()
      ! Maximum amplification factor for divergence diffusion
      ! (conservative Gershgorin bounds to include irregular pentagons:
      ! about 33% too conservative compared to sharp bounds for regular hexagons)
      implicit none
      integer                     :: idE, idNE, idN
      real(dp)                    :: chi, chiE, chiNE, chiN
      real(dp), dimension(1:EDGE) :: theta

      idE  = idx (i+1, j,   offs, dims)
      idNE = idx (i+1, j+1, offs, dims)
      idN  = idx (i,   j+1, offs, dims)

      chi   = sum (hex_pedlen (dom, i,   j,   offs, dims)) * dom%areas%elts(id  +1)%hex_inv
      chiE  = sum (hex_pedlen (dom, i+1, j,   offs, dims)) * dom%areas%elts(idE +1)%hex_inv
      chiNE = sum (hex_pedlen (dom, i+1, j+1, offs, dims)) * dom%areas%elts(idNE+1)%hex_inv
      chiN  = sum (hex_pedlen (dom, i,   j+1, offs, dims)) * dom%areas%elts(idN +1)%hex_inv

      theta(RT+1) = (chi + chiE ) / dom%len%elts(EDGE*id+RT+1)
      theta(DG+1) = (chi + chiNE) / dom%len%elts(EDGE*id+DG+1)
      theta(UP+1) = (chi + chiN ) / dom%len%elts(EDGE*id+UP+1)

      theta_max_divu = maxval (theta)
    end function theta_max_divu


    real(dp) function theta_max_rotu ()
      ! Maximum amplification factor for curl-curl diffusion
      ! (conservative Gershgorin bounds to include irregular pentagons:
      ! about 15% too conservative compared to sharp bounds for regular hexagons)
      implicit none
      integer                     :: id, idW, idS
      real(dp)                    :: chi_LORT, chi_LORT_W, chi_UPLT, chi_UPLT_S
      real(dp), dimension(1:EDGE) :: theta

      id  = idx (i,   j,   offs, dims)
      idW = idx (i-1, j,   offs, dims)
      idS = idx (i,   j-1, offs, dims)

      chi_UPLT_S = tri_perim (dom, i,   j-1, UPLT, offs, dims) / dom%triarea%elts(TRIAG*idS+UPLT+1)
      chi_LORT   = tri_perim (dom, i,   j,   LORT, offs, dims) / dom%triarea%elts(TRIAG*id +LORT+1)
      chi_UPLT   = tri_perim (dom, i,   j,   UPLT, offs, dims) / dom%triarea%elts(TRIAG*id +UPLT+1)
      chi_LORT_W = tri_perim (dom, i-1, j,   LORT, offs, dims) / dom%triarea%elts(TRIAG*idW+LORT+1)

      theta(RT+1) = (chi_UPLT_S + chi_LORT  ) / dom%pedlen%elts(EDGE*id+RT+1)
      theta(DG+1) = (chi_LORT   + chi_UPLT  ) / dom%pedlen%elts(EDGE*id+DG+1)
      theta(UP+1) = (chi_UPLT   + chi_LORT_W) / dom%pedlen%elts(EDGE*id+UP+1)

      theta_max_rotu = maxval (theta)
    end function theta_max_rotu
  end subroutine cal_min_dt


  real(dp) function cpt_min_mass ()
    ! Calculates minimum relative mass over the active nodes (mask >= ADJZONE, as cpt_dt counts them), and checks them
    ! for a collapsed layer
    implicit none

    min_mass_loc = 1e16_dp
    call apply_no_bdry (cal_min_mass, z_null)

    cpt_min_mass = sync_min_real (min_mass_loc)

    if (log_min_mass .and. rank == 0) write (6,'(a,es11.4)') "Minimum relative mass = ", cpt_min_mass
  end function cpt_min_mass


  subroutine cal_min_mass (dom, i, j, zlev, offs, dims)
    ! Minimum mass compared to initial mass in a vertical column

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                        :: d, id, k
    real(dp)                       :: mass_ratio, P_s, z_s
    real(dp), dimension(0:zlevels) :: z
    real(dp), dimension(1:zlevels) :: dz, init_rho_dz, rho_dz

    id = idx (i, j, offs, dims) + 1
    d  = dom%id + 1

    ! Only the active nodes hold values the dynamics computed from computed values. It runs after the dynamics, whose
    ! last transform is forward only (remap_due): until the next inverse transform, a ZERO or CARRIER node holds an
    ! older interpolated value and a TRSK-only node a value computed from CARRIER nodes. A save also deletes the patches
    ! of some inactive nodes
    if (dom%mask_n%elts(id) < ADJZONE) return

    do k = 1, zlevels
       rho_dz(k) = sol(S_MASS,k)%data(d)%elts(id) + sol_mean(S_MASS,k)%data(d)%elts(id)
    end do

    if (compressible) then
       P_s = grav_accel * sum (rho_dz) + P_top ! surface pressure
       init_rho_dz = a_vert_mass + b_vert_mass * P_s / grav_accel
    else
       z_s = topography%data(d)%elts(id)
       if (sigma_z) then
          z = z_coords (0.0_dp, z_s)
       else
          z = b_vert * z_s ! assumes zero free surface perturbation initial condition
       end if
       dz = z(1:zlevels) - z(0:zlevels-1)

       do k = 1, zlevels
          init_rho_dz(k) = porous_density (d, id, k) * dz(k)
       end do
    end if

    mass_ratio = minval (rho_dz / abs (init_rho_dz))

    if (mass_ratio <= 0.0_dp .or. ieee_is_nan (mass_ratio)) then
       write (6,'(a)') "A layer has collapsed ... aborting"
       call abort_run
    else
       min_mass_loc = min (min_mass_loc, mass_ratio)
    end if
  end subroutine cal_min_mass


  subroutine deallocate_structures
    ! Deallocate all dynamic arrays and structures for clean restart
    implicit none

    integer :: d, i, k, l, v, r
    integer :: istat
    character(len=256) :: emsg

    if (.not. allocated (grid)) return
    if (size(grid) <= 0) return

    if (allocated (Area_avg)) deallocate (Area_avg)
    if (allocated (threshold_scale)) deallocate (threshold_scale)
    if (allocated (C_visc))   deallocate (C_visc)
    if (allocated (dx_avg))   deallocate (dx_avg)

    ! Deallocate init_RK_mem allocations
    do k = 1, zmax
       do d = 1, n_domain(rank+1)
          do v = 1, N_VARIABLE
             if (allocated (q1(v,k)%data(d)%elts))  deallocate (q1(v,k)%data(d)%elts)
             if (allocated (q2(v,k)%data(d)%elts))  deallocate (q2(v,k)%data(d)%elts)
             if (allocated (q3(v,k)%data(d)%elts))  deallocate (q3(v,k)%data(d)%elts)
             if (allocated (q4(v,k)%data(d)%elts))  deallocate (q4(v,k)%data(d)%elts)
             if (allocated (dq1(v,k)%data(d)%elts)) deallocate (dq1(v,k)%data(d)%elts)
          end do
       end do
       do v = 1, N_VARIABLE
          if (allocated (q1(v,k)%data))  deallocate (q1(v,k)%data)
          if (allocated (q2(v,k)%data))  deallocate (q2(v,k)%data)
          if (allocated (q3(v,k)%data))  deallocate (q3(v,k)%data)
          if (allocated (q4(v,k)%data))  deallocate (q4(v,k)%data)
          if (allocated (dq1(v,k)%data)) deallocate (dq1(v,k)%data)
       end do
    end do

    if (allocated (q1))  deallocate (q1)
    if (allocated (q2))  deallocate (q2)
    if (allocated (q3))  deallocate (q3)
    if (allocated (q4))  deallocate (q4)
    if (allocated (dq1)) deallocate (dq1)

    ! Deallocate grid structure elements
    do d = 1, size(grid)
       if (allocated (grid(d)%mask_n%elts))             deallocate (grid(d)%mask_n%elts)
       if (allocated (grid(d)%mask_e%elts))             deallocate (grid(d)%mask_e%elts)

       if (allocated(grid(d)%level%elts)) then
          deallocate(grid(d)%level%elts, stat=istat, errmsg=emsg)
          if (istat /= 0) then
             write(*,*) "rank", rank, "d", d, "dealloc level%elts failed:", trim(emsg)
             error stop
          end if
       end if

       if (allocated (grid(d)%level%elts))              deallocate (grid(d)%level%elts)

       if (allocated (grid(d)%R_F_wgt%elts))            deallocate (grid(d)%R_F_wgt%elts)
       if (allocated (grid(d)%I_u_wgt%elts))            deallocate (grid(d)%I_u_wgt%elts)

       if (allocated (grid(d)%overl_areas%elts))        deallocate (grid(d)%overl_areas%elts)
       if (allocated (grid(d)%triarea%elts))            deallocate (grid(d)%triarea%elts)
       if (allocated (grid(d)%len%elts))                deallocate (grid(d)%len%elts)
       if (allocated (grid(d)%pedlen%elts))             deallocate (grid(d)%pedlen%elts)
       if (allocated (grid(d)%areas%elts))              deallocate (grid(d)%areas%elts)
       if (allocated (grid(d)%midpt%elts))              deallocate (grid(d)%midpt%elts)
       if (allocated (grid(d)%ccentre%elts))            deallocate (grid(d)%ccentre%elts)

       if (allocated (grid(d)%surf_press%elts))         deallocate (grid(d)%surf_press%elts)
       if (allocated (grid(d)%press%elts))              deallocate (grid(d)%press%elts)
       if (allocated (grid(d)%geopot%elts))             deallocate (grid(d)%geopot%elts)
       if (allocated (grid(d)%u_zonal%elts))            deallocate (grid(d)%u_zonal%elts)
       if (allocated (grid(d)%v_merid%elts))            deallocate (grid(d)%v_merid%elts)
       if (allocated (grid(d)%press_lower%elts))        deallocate (grid(d)%press_lower%elts)
       if (allocated (grid(d)%geopot_lower%elts))       deallocate (grid(d)%geopot_lower%elts)
       if (allocated (grid(d)%vort%elts))               deallocate (grid(d)%vort%elts)
       if (allocated (grid(d)%qe%elts))                 deallocate (grid(d)%qe%elts)
       if (allocated (grid(d)%bernoulli%elts))          deallocate (grid(d)%bernoulli%elts)
       if (allocated (grid(d)%ke%elts))                 deallocate (grid(d)%ke%elts)
       if (allocated (grid(d)%divu%elts))               deallocate (grid(d)%divu%elts)
       if (allocated (grid(d)%coriolis%elts))           deallocate (grid(d)%coriolis%elts)

       if (allocated (grid(d)%node%elts))               deallocate (grid(d)%node%elts) 
       if (allocated (grid(d)%bdry_patch%elts))         deallocate (grid(d)%bdry_patch%elts) 
       if (allocated (grid(d)%patch%elts))              deallocate (grid(d)%patch%elts) 
       if (allocated (grid(d)%neigh_pa_over_pole%elts)) deallocate (grid(d)%neigh_pa_over_pole%elts)
       if (allocated (grid(d)%send_pa_all%elts))        deallocate (grid(d)%send_pa_all%elts)

       do i = 1, N_GLO_DOMAIN
          if (allocated (grid(d)%recv_pa(i)%elts))   deallocate (grid(d)%recv_pa(i)%elts)
          if (allocated (grid(d)%send_conn(i)%elts)) deallocate (grid(d)%send_conn(i)%elts)
          do k = AT_NODE, AT_EDGE
             if (allocated(grid(d)%pack(k,i)%elts)) deallocate (grid(d)%pack(k,i)%elts)
             if (allocated(grid(d)%unpk(k,i)%elts)) deallocate (grid(d)%unpk(k,i)%elts)
             if (allocated(grid(d)%pack_rows(k,i)%elts)) deallocate (grid(d)%pack_rows(k,i)%elts)
             if (allocated(grid(d)%unpk_rows(k,i)%elts)) deallocate (grid(d)%unpk_rows(k,i)%elts)
          end do
       end do

       do i = lbound(grid(d)%lev,1), ubound(grid(d)%lev,1)
          if (allocated (grid(d)%lev(i)%elts)) deallocate (grid(d)%lev(i)%elts)
       end do
       deallocate (grid(d)%lev)

       do l = min_level, max_level
          do r = 1, n_process
             if (allocated (grid(d)%src_patch(r,l)%elts)) deallocate (grid(d)%src_patch(r,l)%elts) 
          end do
       end do
       deallocate (grid(d)%src_patch)

       if (allocated(Laplacian_vector(S_DIVU)%data(d)%elts)) deallocate (Laplacian_vector(S_DIVU)%data(d)%elts)
       if (allocated(Laplacian_vector(S_ROTU)%data(d)%elts)) deallocate (Laplacian_vector(S_ROTU)%data(d)%elts)

       do v = scalars(1), scalars(2)
          if (allocated(horiz_flux(v)%data(d)%elts))       deallocate (horiz_flux(v)%data(d)%elts)
          if (allocated(Laplacian_scalar(v)%data(d)%elts)) deallocate (Laplacian_scalar(v)%data(d)%elts)
       end do

       do k = zmin, zmax
          if (allocated(penal_node(k)%data(d)%elts))  deallocate (penal_node(k)%data(d)%elts)
          if (allocated (penal_edge(k)%data(d)%elts)) deallocate (penal_edge(k)%data(d)%elts)
          if (allocated (exner_fun(k)%data(d)%elts))  deallocate (exner_fun(k)%data(d)%elts)
       end do
       if (allocated (exner_fun(zmax+1)%data(d)%elts)) deallocate (exner_fun(zmax+1)%data(d)%elts)

       do v = 1, N_VARIABLE
          do k = zmin, zmax
             if (allocated(sol(v,k)%data(d)%elts))       deallocate (sol(v,k)%data(d)%elts)
             if (allocated(sol_mean(v,k)%data(d)%elts))  deallocate (sol_mean(v,k)%data(d)%elts)
             if (allocated(wav_coeff(v,k)%data(d)%elts)) deallocate (wav_coeff(v,k)%data(d)%elts)
          end do
          do k = 1, zlevels
             if (allocated(trend(v,k)%data(d)%elts)) deallocate (trend(v,k)%data(d)%elts)
          end do
       end do

       if (vert_diffuse) then
          if (allocated (Kt(0)%data(d)%elts)) deallocate (Kt(0)%data(d)%elts)
          if (allocated (Kv(0)%data(d)%elts)) deallocate (Kv(0)%data(d)%elts)
          do k = 1, zlevels
             if (allocated (Kt(k)%data(d)%elts))      deallocate (Kt(k)%data(d)%elts)
             if (allocated (Kv(k)%data(d)%elts))      deallocate (Kv(k)%data(d)%elts)
             if (allocated (tke(k)%data(d)%elts))     deallocate (tke(k)%data(d)%elts)
             if (allocated (wav_tke(k)%data(d)%elts)) deallocate (wav_tke(k)%data(d)%elts)
          end do
       end if

       if (NCAR_topo) then
          do l = min_level, max_level
             if (allocated (topography_data(l,d)%node)) deallocate (topography_data(l,d)%node)
             if (allocated (topography_data(l,d)%elts)) deallocate (topography_data(l,d)%elts)
             if (allocated (topography_data(l,d)%sso))  deallocate (topography_data(l,d)%sso)
          end do
       end if
    end do

    deallocate (topography%data)
    if (sso) then
       do k = 1, 4
          if (allocated (sso_param(k)%data)) deallocate (sso_param(k)%data)
       end do
    end if
    if (NCAR_topo .and. allocated (topography_data)) deallocate (topography_data)

    if (allocated (Laplacian_vector(S_DIVU)%data))  deallocate (Laplacian_vector(S_DIVU)%data)
    if (allocated (Laplacian_vector(S_ROTU)%data))  deallocate (Laplacian_vector(S_ROTU)%data)

    do k = zmin, zmax
       if (allocated(penal_node(k)%data)) deallocate (penal_node(k)%data)
       if (allocated(penal_edge(k)%data)) deallocate (penal_edge(k)%data)
       if (allocated(exner_fun(k)%data))  deallocate (exner_fun(k)%data)
    end do
    if (allocated(exner_fun(zmax+1)%data)) deallocate (exner_fun(zmax+1)%data)

    do v = scalars(1), scalars(2)
       if (allocated (horiz_flux(v)%data))       deallocate (horiz_flux(v)%data)
       if (allocated (Laplacian_scalar(v)%data)) deallocate (Laplacian_scalar(v)%data)
    end do

    do v = 1, N_VARIABLE
       do k = zmin, zmax
          if (allocated (sol(v,k)%data))       deallocate (sol(v,k)%data)
          if (allocated (sol_mean(v,k)%data))  deallocate (sol_mean(v,k)%data)
          if (allocated (wav_coeff(v,k)%data)) deallocate (wav_coeff(v,k)%data)
       end do
       do k = 1, zlevels
          if (allocated (trend(v,k)%data)) deallocate (trend(v,k)%data)
       end do
    end do

    if (vert_diffuse) then
       if (allocated (Kv(0)%data)) deallocate (Kv(0)%data)
       if (allocated (Kt(0)%data)) deallocate (Kt(0)%data)
       do k = 1, zlevels
          if (allocated (Kv(k)%data))      deallocate (Kv(k)%data)
          if (allocated (Kt(k)%data))      deallocate (Kt(k)%data)
          if (allocated (tke(k)%data))     deallocate (tke(k)%data)
          if (allocated (wav_tke(k)%data)) deallocate (wav_tke(k)%data)
       end do
    end if

    if (allocated (grid))             deallocate (grid)
    if (allocated (n_node_old))       deallocate (n_node_old)
    if (allocated (n_patch_old))      deallocate (n_patch_old)
    if (allocated (edge_level_start)) deallocate (edge_level_start)
    if (allocated (node_level_start)) deallocate (node_level_start)
    if (allocated (n_active_edges))   deallocate (n_active_edges)
    if (allocated (n_active_nodes))   deallocate (n_active_nodes)
    if (allocated (a_vert))           deallocate (a_vert)
    if (allocated (b_vert))           deallocate (b_vert)
    if (allocated (a_vert_mass))      deallocate (a_vert_mass)
    if (allocated (b_vert_mass))      deallocate (b_vert_mass)
    if (allocated (threshold))        deallocate (threshold)
    if (allocated (threshold_def))    deallocate (threshold_def)
    if (allocated (sol))              deallocate (sol)
    if (allocated (sol_mean))         deallocate (sol_mean)
    if (allocated (trend))            deallocate (trend)
    if (allocated (wav_coeff))        deallocate (wav_coeff)
    if (allocated (exner_fun))        deallocate (exner_fun)
    if (allocated (horiz_flux))       deallocate (horiz_flux)
    if (allocated (Laplacian_scalar)) deallocate (Laplacian_scalar)
    if (allocated (Laplacian_vector)) deallocate (Laplacian_vector)
    if (allocated (lnorm))            deallocate (lnorm)
    if (allocated (penal_edge))       deallocate (penal_edge)
    if (allocated (penal_node))       deallocate (penal_node)
    if (allocated (glo_id))           deallocate (glo_id)
    if (allocated (ini_st))           deallocate (ini_st)
    if (allocated (recv_lengths))     deallocate (recv_lengths)
    if (allocated (recv_offsets))     deallocate (recv_offsets)
    if (allocated (req))              deallocate (req)
    if (allocated (send_lengths))     deallocate (send_lengths)
    if (allocated (send_offsets))     deallocate (send_offsets)

    if (vert_diffuse) then
       if (allocated (Kv))      deallocate (Kv)
       if (allocated (Kt))      deallocate (Kt)
       if (allocated (tke))     deallocate (tke)
       if (allocated (wav_tke)) deallocate (wav_tke)
    end if

    nullify (mass, dscalar, h_flux, velo, dvelo, bernoulli, divu, exner, ke, qe, scalar, temp, vort, wc_s, wc_u)

    call free_layer_scratch
  end subroutine deallocate_structures
end module main_mod

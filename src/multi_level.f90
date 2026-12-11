module multi_level_mod
  use mpi_f08, only : MPI_Wtime
  use iso_fortran_env, only : int64, error_unit
  use arch_mod, only : rank, abort_run

  use kind_mod,   only : dp
  use shared_mod, only : bfly_no2, nghb_pt, hex_sides, hex_s_offs, N_VARIABLE, zlevels, N_BDRY,  N_CHDRN, &
       LORT, UPLT, TRIAG, &
       ADJZONE, EDGE, MM, MP, PM, PP, UMZ, UPZ, UZM, UZP, VMM, VMPP, VMP, VPM, VPMM, VPP, WMM, WMP, WPM, WPP, WMMM, WPPP, &
       level_end, level_start, max_level, min_level, NONE,RT, DG, UP, z_null, RESTRCT, S_MASS, S_TEMP, S_VELO, S_DIVU, S_ROTU, &
       Laplace_divu, Laplace_rotu, Laplace_sclr, AT_EDGE, AT_NODE, scalars, eps, radius

  use comm_mpi_mod,    only : update_bdry, update_bdry__start, update_bdry__finish, send_lengths
  use diagnostics_mod, only : cal_div, cal_surf_press, integrate_pressure_up, post_vort
  use domain_ops_mod,  only : apply_interscale_to_patch, apply_interscale_to_patch3, apply_onescale_to_patch, apply_to_penta_d 
  use init_mod,        only : u_source    
  use ops_mod,         only : du_grad, du_source, post_step1, scalar_trend, step1
  use patch_mod,       only : PATCH_SIZE
  use utils_mod,       only : zero_float
  
  use dyn_arrays, only : Float_Array
  use domain_mod, only : Domain, Float_Field, grid, bernoulli, exner, exner_fun, ke, qe, mean_m, mean_t, sol, sol_mean, &
       horiz_flux, h_mflux, h_flux, divu, dvelo, mass, temp, velo, scalar, vort, &
       Laplacian_scalar, Laplacian_vector, dscalar, Laplacian, &
       ed_idx, idx, idx2, chd_offs, get_offs_Domain

    
  implicit none

  private
  public :: cpt_or_restr_flux, trend_ml, cal_divu_ml
  public :: rhs_seconds, scalar_seconds, rhs_calls
  real(dp) :: rhs_seconds = 0.0_dp, scalar_seconds = 0.0_dp
  integer :: rhs_calls = 0
  logical :: single_velocity_sweep = .false.
  public :: configure_velocity_sweep
  integer, parameter :: keep_969 = 0, check_969 = 1, skip_969 = 2
  integer :: flux_mode = keep_969
  integer(int64), public :: flux_stats(5) = 0_int64
  public :: configure_flux_exchange
  ! Layer-batched Laplacian pre-pass and fused flux/rot(vorticity) publication
  logical :: batch_rhs = .false., batch_layers = .false.
  public :: configure_rhs_batch
  type(Float_Field), allocatable, target :: layer_flux(:,:), layer_lap(:,:), layer_lapdivu(:), layer_divu(:)
  ! Per-layer storage for the main level loop when it is also batched over layers
  type(Float_Field), allocatable, target :: layer_rotu(:), layer_bern(:), layer_ke(:), layer_vort(:), layer_qe(:)

  type :: restriction_edge
     integer :: stencil(20), center, mz, pz, mp, pp, pm, mm, mm2, pm2, pp2, mp2
  end type

  type :: restriction_point
     integer :: parent, center, east, northeast, north, southeast, south2east, west2, north_west2
     logical :: active(RT:UP)
     type(restriction_edge) :: edge(RT:UP)
  end type

  type :: restriction_plan
     type(restriction_point), allocatable :: point(:)
  end type
  type(restriction_plan), allocatable :: rhs_plan(:,:)

  
contains

  
  subroutine trend_ml (q, dq)
    ! Compute trends of prognostic variables assuming Lagrangian vertical coordinates
    
    implicit none
    
    type(Float_Field), intent(inout), target :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)

    integer :: k, l
    logical :: batched, flux_published
    real(dp) :: started

    started = MPI_Wtime()
    rhs_calls = rhs_calls + 1
    call update_bdry (q, NONE, 967)

    ! Initialize trends
    call zero_float (dq)

    ! Compute surface pressure on all grids
    call cal_surf_press (q(1:N_VARIABLE,1:zlevels))

    ! Topology and restriction masks are fixed throughout this RHS evaluation.
    allocate(rhs_plan(size(grid),level_start:level_end))

    ! The batched pre-pass computes the Laplacian terms of all layers level by level, so each
    ! level exchanges all layers in one round. Each layer's results are swapped into the shared
    ! fields before its trend evaluation.
    batched = batch_rhs .and. Laplace_sclr == 2 .and. Laplace_divu == 2
    if (batched) call laplacian_prepass (q)

    if (batched .and. batch_layers .and. Laplace_rotu == 2 .and. level_start /= level_end) then
       call layered_trend (q, dq)
       deallocate(rhs_plan)
       dq%bdry_uptodate = .false.
       rhs_seconds = rhs_seconds + (MPI_Wtime() - started)
       return
    end if

    ! Compute each vertical level starting from surface
    do k = 1, zlevels
       if (batched) then
          call swap_layer (k)
       else
          if (Laplace_divu /= 0) call cal_divu_ml (q(S_VELO,k))
          if (Laplace_sclr == 2) call cal_Laplacian_scalars (q, k)
          if (Laplace_divu == 2) call cal_Laplacian_divu ! requires divu
       end if

       ! Calculate trend on all scales, from fine to coarse
       do l = level_end, level_start, -1
          ! Finish non-blocking communication of dq from level (l+1)
          if (l < level_end) call update_bdry__finish (dq(scalars(1):scalars(2),k),l+1) 

          call basic_operators (q, dq, k, l, flux_published)
          call cal_scalar_trend (q, dq, k, l, flux_published)

          ! Start non-blocking communication of dq for use at next level (l-1)
          if (level_start /= level_end .and. l > level_start) call update_bdry__start (dq(scalars(1):scalars(2),k),l) 

          call velocity_trend_source (q, dq, k, l)
       end do
       call velocity_trend_grad (q, dq, k)
    end do
    deallocate(rhs_plan)
    dq%bdry_uptodate = .false.
    rhs_seconds = rhs_seconds + (MPI_Wtime() - started)
  end subroutine trend_ml

  
  subroutine layered_trend (q, dq)
    ! The level loop of trend_ml with every layer processed at each level. Each layer keeps its
    ! own scratch (swapped in around each use), so per-element arithmetic and its order per layer
    ! are unchanged; each level exchanges fluxes, rot(vorticity) and scalar trends of all layers
    ! in one round each.
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer :: k, l
    logical :: flux_published

    call fit_main_scratch
    flux_published = .true.
    do l = level_end, level_start, -1
       if (l < level_end) call update_bdry__finish (dq(scalars(1):scalars(2),:), l+1)
       do k = 1, zlevels
          call swap_context (k)
          call basic_compute (q, dq, k, l)
          call cal_rot_vorticity (l)
          call swap_context (k)
       end do
       call publish_all_layers (l)
       do k = 1, zlevels
          call swap_context (k)
          call cal_rot_rot_vorticity (l)
          call cal_scalar_trend (q, dq, k, l, flux_published)
          call swap_context (k)
       end do
       if (l > level_start) call update_bdry__start (dq(scalars(1):scalars(2),:), l)
       do k = 1, zlevels
          call swap_context (k)
          call velocity_trend_source (q, dq, k, l)
          call swap_context (k)
       end do
    end do
    do k = 1, zlevels
       call swap_context (k)
       call velocity_trend_grad (q, dq, k)
       if (k < zlevels) call swap_context (k)
    end do
    ! The shared fields keep the top layer's values, as after the per-layer loop.
  end subroutine layered_trend

  subroutine publish_all_layers (l)
    ! Sites 968/973 for all layers: scalar fluxes and rot(vorticity) in one exchange round
    integer, intent(in) :: l
    type(Float_Field), allocatable :: pub(:,:)
    integer :: k, v, n

    n = scalars(2) - scalars(1) + 2
    allocate (pub(n,zlevels))
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          pub(v-scalars(1)+1,k)%pos = layer_flux(v,k)%pos
          call move_alloc (layer_flux(v,k)%data, pub(v-scalars(1)+1,k)%data)
       end do
       pub(n,k)%pos = layer_rotu(k)%pos
       call move_alloc (layer_rotu(k)%data, pub(n,k)%data)
    end do
    pub%bdry_uptodate = .false.

    call update_bdry (pub, l, 968)

    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          call move_alloc (pub(v-scalars(1)+1,k)%data, layer_flux(v,k)%data)
       end do
       call move_alloc (pub(n,k)%data, layer_rotu(k)%data)
    end do
    layer_flux%bdry_uptodate = .false.
    layer_rotu%bdry_uptodate = .false.
  end subroutine publish_all_layers

  subroutine fit_main_scratch
    integer :: d, k
    type(Float_Array), allocatable :: t_bern(:), t_ke(:), t_vort(:), t_qe(:)

    if (.not. allocated(layer_rotu)) &
         allocate (layer_rotu(zlevels), layer_bern(zlevels), layer_ke(zlevels), layer_vort(zlevels), layer_qe(zlevels))
    allocate (t_bern(size(grid)), t_ke(size(grid)), t_vort(size(grid)), t_qe(size(grid)))
    do d = 1, size(grid)
       allocate (t_bern(d)%elts(size(grid(d)%bernoulli%elts))); t_bern(d)%length = grid(d)%bernoulli%length
       allocate (t_ke(d)%elts(size(grid(d)%ke%elts)));          t_ke(d)%length   = grid(d)%ke%length
       allocate (t_vort(d)%elts(size(grid(d)%vort%elts)));      t_vort(d)%length = grid(d)%vort%length
       allocate (t_qe(d)%elts(size(grid(d)%qe%elts)));          t_qe(d)%length   = grid(d)%qe%length
    end do
    do k = 1, zlevels
       call fit_scratch (layer_rotu(k), Laplacian_vector(S_ROTU)%data, Laplacian_vector(S_ROTU)%pos)
       call fit_scratch (layer_bern(k), t_bern, AT_NODE)
       call fit_scratch (layer_ke(k),   t_ke,   AT_NODE)
       call fit_scratch (layer_vort(k), t_vort, AT_NODE)
       call fit_scratch (layer_qe(k),   t_qe,   AT_NODE)
    end do
  end subroutine fit_main_scratch

  subroutine swap_context (k)
    ! Exchange the shared per-layer fields with layer k's storage; a second call restores them
    integer, intent(in) :: k
    integer :: d

    call swap_layer (k)
    do d = 1, size(grid)
       call swap_array (Laplacian_vector(S_ROTU)%data(d), layer_rotu(k)%data(d))
       call swap_array (grid(d)%bernoulli,                layer_bern(k)%data(d))
       call swap_array (grid(d)%ke,                       layer_ke(k)%data(d))
       call swap_array (grid(d)%vort,                     layer_vort(k)%data(d))
       call swap_array (grid(d)%qe,                       layer_qe(k)%data(d))
    end do
    Laplacian_vector(S_ROTU)%bdry_uptodate = .false.
  end subroutine swap_context

  subroutine basic_operators (q, dq, k, l, flux_published)
    ! Evaluates basic operators on grid level l and computes/restricts Bernoulli, Exner and fluxes
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k, l

    logical, intent(out) :: flux_published

    call basic_compute (q, dq, k, l)
    flux_published = level_start /= level_end
    if (batch_rhs .and. flux_published .and. Laplace_rotu == 2) then
       ! rot(vorticity) needs only local vorticity, so it is published with the fluxes
       call cal_rot_vorticity (l)
       call publish_flux_and_rotu (l)
       call cal_rot_rot_vorticity (l)
    else
       if (flux_published) call update_bdry (horiz_flux, l, 968)
       if (Laplace_rotu == 2) call cal_Laplacian_vector_rot (l) ! requires vorticity
    end if
  end subroutine basic_operators

  subroutine basic_compute (q, dq, k, l)
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k, l
    integer :: d, j, v

    do d = 1, size(grid)
       mass      => q(S_MASS,k)%data(d)%elts
       temp      => q(S_TEMP,k)%data(d)%elts
       velo      => q(S_VELO,k)%data(d)%elts
       mean_m    => sol_mean(S_MASS,k)%data(d)%elts
       mean_t    => sol_mean(S_TEMP,k)%data(d)%elts
       exner     => exner_fun(k)%data(d)%elts
       bernoulli => grid(d)%bernoulli%elts
       ke        => grid(d)%ke%elts
       vort      => grid(d)%vort%elts
       qe        => grid(d)%qe%elts
       
       ! Compute horizontal fluxes, potential vorticity (qe), Bernoulli, Exner (incompressible case) etc
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (integrate_pressure_up, grid(d), grid(d)%lev(l)%elts(j), k, 0, 1)
          call step1 (dq, q, grid(d), grid(d)%lev(l)%elts(j), k, 0)
       end do
       call apply_to_penta_d (post_step1, grid(d), l, z_null)
       nullify (mass, velo, temp, mean_m, mean_t, ke, qe, vort)

       ! Compute or restrict Bernoulli, Exner and fluxes
       if (l < level_end) then
          scalar => grid(d)%bernoulli%elts
          call cpt_or_restr_scalar (grid(d), l)
          nullify (scalar)

          scalar => exner_fun(k)%data(d)%elts
          call cpt_or_restr_scalar (grid(d), l)
          nullify (scalar)
          
          do v = scalars(1), scalars(2)
             dscalar => dq(v,k)%data(d)%elts
             h_flux  => horiz_flux(v)%data(d)%elts
             call cpt_or_restr_flux (grid(d), l)  ! <= compute flux(l) using dscalar (l+1)
             nullify (dscalar, h_flux)
          end do
       end if
       nullify (bernoulli, exner)
    end do
    horiz_flux%bdry_uptodate = .false.
  end subroutine basic_compute

  subroutine publish_flux_and_rotu (l)
    ! One exchange round for the scalar fluxes (site 968) and rot(vorticity) (site 973)
    integer, intent(in) :: l
    type(Float_Field) :: both(3)
    integer :: v

    do v = scalars(1), scalars(2)
       both(v-scalars(1)+1)%pos = horiz_flux(v)%pos
       call move_alloc (horiz_flux(v)%data, both(v-scalars(1)+1)%data)
    end do
    both(3)%pos = Laplacian_vector(S_ROTU)%pos
    call move_alloc (Laplacian_vector(S_ROTU)%data, both(3)%data)
    both%bdry_uptodate = .false.

    call update_bdry (both, l, 968)

    do v = scalars(1), scalars(2)
       call move_alloc (both(v-scalars(1)+1)%data, horiz_flux(v)%data)
       horiz_flux(v)%bdry_uptodate = both(v-scalars(1)+1)%bdry_uptodate
       horiz_flux(v)%bdry_tag      = both(v-scalars(1)+1)%bdry_tag
    end do
    call move_alloc (both(3)%data, Laplacian_vector(S_ROTU)%data)
    Laplacian_vector(S_ROTU)%bdry_uptodate = both(3)%bdry_uptodate
    Laplacian_vector(S_ROTU)%bdry_tag      = both(3)%bdry_tag
  end subroutine publish_flux_and_rotu

  subroutine configure_rhs_batch (prefer_batch)
    ! Select layer batching of the RHS exchanges. 'batched': Laplacian pre-pass over all layers
    ! and the fused 968/973 exchange. 'layers': also the main level loop over all layers.
    ! WT_RHS_BATCH overrides the default, which is original unless the caller prefers layers.
    logical, intent(in), optional :: prefer_batch

    character(16) :: mode
    integer :: status

    call get_environment_variable('WT_RHS_BATCH', mode, status=status)
    if (status == 1) then
       mode = 'original'
       if (present(prefer_batch)) then
          if (prefer_batch) mode = 'layers'
       end if
    else if (status /= 0) then
       error stop 'cannot read WT_RHS_BATCH'
    end if
    select case (trim(mode))
    case ('original')
       batch_rhs = .false.
       batch_layers = .false.
    case ('batched')
       batch_rhs = .true.
       batch_layers = .false.
    case ('layers')
       batch_rhs = .true.
       batch_layers = .true.
    case default
       error stop 'unknown WT_RHS_BATCH mode'
    end select
    if (rank == 0) write(*,'(a,a)') 'rhs batch mode: ', trim(mode)
  end subroutine configure_rhs_batch

  subroutine fit_scratch (f, template, pos)
    ! Give scratch field f per-Domain storage of the template's size and length.
    type(Float_Field), intent(inout) :: f
    type(Float_Array), intent(in)    :: template(:)
    integer,           intent(in)    :: pos
    integer :: d, n

    if (.not. allocated(f%data)) then
       allocate (f%data(size(template)))
       f%pos = pos
    end if
    f%bdry_uptodate = .false.
    do d = 1, size(template)
       n = size(template(d)%elts)
       if (allocated(f%data(d)%elts)) then
          if (size(f%data(d)%elts) /= n) deallocate (f%data(d)%elts)
       end if
       if (.not. allocated(f%data(d)%elts)) then
          allocate (f%data(d)%elts(n))
          f%data(d)%elts = 0.0_dp
       end if
       f%data(d)%length = template(d)%length
    end do
  end subroutine fit_scratch

  subroutine fit_layer_scratch
    integer :: d, k, v
    type(Float_Array), allocatable :: divu_template(:)

    if (.not. allocated(layer_flux)) &
         allocate (layer_flux(scalars(1):scalars(2),zlevels), layer_lap(scalars(1):scalars(2),zlevels), &
         layer_lapdivu(zlevels), layer_divu(zlevels))
    allocate (divu_template(size(grid)))
    do d = 1, size(grid)
       allocate (divu_template(d)%elts(size(grid(d)%divu%elts)))
       divu_template(d)%length = grid(d)%divu%length
    end do
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          call fit_scratch (layer_flux(v,k), horiz_flux(v)%data,       horiz_flux(v)%pos)
          call fit_scratch (layer_lap(v,k),  Laplacian_scalar(v)%data, Laplacian_scalar(v)%pos)
       end do
       call fit_scratch (layer_lapdivu(k), Laplacian_vector(S_DIVU)%data, Laplacian_vector(S_DIVU)%pos)
       call fit_scratch (layer_divu(k),    divu_template,                 AT_NODE)
    end do
  end subroutine fit_layer_scratch

  subroutine swap_array (a, b)
    type(Float_Array), intent(inout) :: a, b
    real(dp), allocatable :: t(:)
    integer :: n

    call move_alloc (a%elts, t)
    call move_alloc (b%elts, a%elts)
    call move_alloc (t, b%elts)
    n = a%length; a%length = b%length; b%length = n
  end subroutine swap_array

  subroutine swap_layer (k)
    ! Install layer k's pre-pass results in the shared fields used by the trend evaluation
    integer, intent(in) :: k
    integer :: d, v

    do d = 1, size(grid)
       do v = scalars(1), scalars(2)
          call swap_array (horiz_flux(v)%data(d),       layer_flux(v,k)%data(d))
          call swap_array (Laplacian_scalar(v)%data(d), layer_lap(v,k)%data(d))
       end do
       call swap_array (Laplacian_vector(S_DIVU)%data(d), layer_lapdivu(k)%data(d))
       call swap_array (grid(d)%divu,                     layer_divu(k)%data(d))
    end do
    horiz_flux%bdry_uptodate = .false.
    Laplacian_scalar%bdry_uptodate = .false.
    Laplacian_vector(S_DIVU)%bdry_uptodate = .false.
  end subroutine swap_layer

  subroutine laplacian_prepass (q)
    ! cal_divu_ml, cal_Laplacian_scalars and cal_Laplacian_divu for all layers. Each chain keeps
    ! its native per-layer order of operations and storage; only the exchanges are batched.
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    integer :: d, j, k, l, v

    call fit_layer_scratch

    ! Divergence of velocity
    do l = level_end, level_start, -1
       do k = 1, zlevels
          do d = 1, size(grid)
             h_flux => layer_flux(S_MASS,k)%data(d)%elts
             velo   => q(S_VELO,k)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=5)
             end do
             nullify (velo)
             if (l < level_end) then
                dscalar => layer_divu(k)%data(d)%elts
                call cpt_or_restr_flux (grid(d), l)
                nullify (dscalar)
             end if
             nullify (h_flux)
          end do
       end do
       layer_flux(S_MASS,:)%bdry_uptodate = .false.
       call update_bdry (layer_flux(S_MASS,:), l, 977)
       do k = 1, zlevels
          do d = 1, size(grid)
             dscalar => layer_divu(k)%data(d)%elts
             h_flux  => layer_flux(S_MASS,k)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
             end do
             nullify (dscalar, h_flux)
          end do
       end do
    end do

    ! Laplacian of scalars
    do l = level_end, level_start, -1
       do k = 1, zlevels
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                scalar => q(v,k)%data(d)%elts
                h_flux => layer_flux(v,k)%data(d)%elts
                do j = 1, grid(d)%lev(l)%length
                   call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
                end do
                nullify (scalar, h_flux)
             end do
             if (l < level_end) then
                do v = scalars(1), scalars(2)
                   dscalar => layer_lap(v,k)%data(d)%elts
                   h_flux  => layer_flux(v,k)%data(d)%elts
                   call cpt_or_restr_flux (grid(d), l)
                   nullify (dscalar, h_flux)
                end do
             end if
          end do
       end do
       layer_flux%bdry_uptodate = .false.
       call update_bdry (layer_flux, l, 971)
       do k = 1, zlevels
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                dscalar => layer_lap(v,k)%data(d)%elts
                h_flux  => layer_flux(v,k)%data(d)%elts
                do j = 1, grid(d)%lev(l)%length
                   call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
                end do
                nullify (dscalar, h_flux)
             end do
          end do
       end do
       layer_lap%bdry_uptodate = .false.
       call update_bdry (layer_lap, l, 972)
    end do

    ! Laplacian of divergence
    do l = level_end, level_start, -1
       do k = 1, zlevels
          do d = 1, size(grid)
             scalar => layer_divu(k)%data(d)%elts
             h_flux => layer_flux(S_MASS,k)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
             end do
             nullify (scalar, h_flux)
             if (l < level_end) then
                dscalar => layer_lapdivu(k)%data(d)%elts
                h_flux  => layer_flux(S_MASS,k)%data(d)%elts
                call cpt_or_restr_flux (grid(d), l)
                nullify (dscalar, h_flux)
             end if
          end do
       end do
       layer_flux(S_MASS,:)%bdry_uptodate = .false.
       call update_bdry (layer_flux(S_MASS,:), l, 974)
       do k = 1, zlevels
          do d = 1, size(grid)
             dscalar => layer_lapdivu(k)%data(d)%elts
             h_flux  => layer_flux(S_MASS,k)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
             end do
             nullify (dscalar, h_flux)
          end do
       end do
       layer_lapdivu%bdry_uptodate = .false.
       call update_bdry (layer_lapdivu, l, 975)
    end do
  end subroutine laplacian_prepass

  
  subroutine cal_scalar_trend (q, dq, k, l, flux_published)
    ! Evaluate scalar trends at level l
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k, l

    logical, intent(in) :: flux_published
    integer :: d, j, v
    real(dp) :: started

    flux_stats(1) = flux_stats(1) + 1
    if (flux_published .and. flux_mode == skip_969) then
       flux_stats(3) = flux_stats(3) + 1
    else
       flux_stats(2) = flux_stats(2) + 1
       if (flux_published .and. flux_mode == check_969) then
          call check_flux_exchange(k, l)
       else
          call update_bdry (horiz_flux, l, 969)
       end if
    end if
    started = MPI_Wtime()
    
    do d = 1, size(grid)
       do v = scalars(1), scalars(2)
          dscalar => dq(v,k)%data(d)%elts
          h_flux  => horiz_flux(v)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (scalar_trend, grid(d), grid(d)%lev(l)%elts(j), k, 0, 1)
          end do
          nullify (dscalar, h_flux)
       end do
    end do
    dq(S_MASS:S_TEMP,k)%bdry_uptodate = .false.
    scalar_seconds = scalar_seconds + (MPI_Wtime() - started)
  end subroutine cal_scalar_trend

  subroutine configure_flux_exchange (prefer_skip)
    ! Select whether site 969 repeats a flux exchange already published at site 968.
    ! WT_FLUX_969 overrides the default, which keeps 969 unless the caller prefers to skip it.
    logical, intent(in), optional :: prefer_skip

    character(16) :: mode
    integer :: status

    call get_environment_variable('WT_FLUX_969', mode, status=status)
    if (status == 1) then
       mode = 'control'
       if (present(prefer_skip)) then
          if (prefer_skip) mode = 'candidate'
       end if
    else if (status /= 0) then
       error stop 'cannot read WT_FLUX_969'
    end if
    select case (trim(mode))
    case ('control')
       flux_mode = keep_969
    case ('verify')
       flux_mode = check_969
    case ('candidate')
       flux_mode = skip_969
    case default
       error stop 'unknown WT_FLUX_969 mode'
    end select
    if (present(prefer_skip) .and. rank == 0) write(*,'(a,a)') 'flux 969 mode: ', trim(mode)
  end subroutine configure_flux_exchange

  subroutine check_flux_exchange(k, l)
    ! Compare all live field slots, including signed and local boundary aliases.
    integer, intent(in) :: k, l
    integer :: d, v, n, lo, hi, entries
    integer(int64), allocatable :: before(:)
    integer :: tags(scalars(1):scalars(2))
    logical :: fresh(scalars(1):scalars(2))

    entries = 0
    do v = scalars(1), scalars(2)
       entries = entries + sum(horiz_flux(v)%data%length)
    end do
    allocate(before(entries))
    tags = horiz_flux%bdry_tag
    fresh = horiz_flux%bdry_uptodate
    if (all(fresh)) error stop 'site 969 would bypass the observed exchange'

    lo = 1
    do v = scalars(1), scalars(2)
       do d = 1, size(grid)
          n = horiz_flux(v)%data(d)%length
          hi = lo + n - 1
          before(lo:hi) = transfer(horiz_flux(v)%data(d)%elts(1:n), 0_int64, n)
          lo = hi + 1
       end do
    end do

    call update_bdry (horiz_flux, l, 969)

    if (any(tags /= horiz_flux%bdry_tag) .or. any(fresh .neqv. horiz_flux%bdry_uptodate)) then
       write(error_unit,*) 'site 969 changed halo metadata: rank, layer, level', rank, k, l
       call abort_run
    end if
    lo = 1
    do v = scalars(1), scalars(2)
       do d = 1, size(grid)
          n = horiz_flux(v)%data(d)%length
          hi = lo + n - 1
          if (any(before(lo:hi) /= transfer(horiz_flux(v)%data(d)%elts(1:n), 0_int64, n))) then
             write(error_unit,*) 'site 969 changed flux bits: rank, layer, level, field, Domain', rank, k, l, v, d
             call abort_run
          end if
          lo = hi + 1
       end do
    end do
    flux_stats(4) = flux_stats(4) + 1
    flux_stats(5) = flux_stats(5) + sum(int(send_lengths, int64))
  end subroutine check_flux_exchange

  
  subroutine velocity_trend_source (q, dq, k, l)
    ! Evaluate source part of velocity trends at level l
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer,                    intent(in)   :: k, l

    integer :: d, j

    u_source => du_source

    do d = 1, size(grid)
       mass    => q(S_MASS,k)%data(d)%elts
       velo    => q(S_VELO,k)%data(d)%elts
       mean_m  => sol_mean(S_MASS,k)%data(d)%elts
       dvelo   => dq(S_VELO,k)%data(d)%elts
       h_mflux => horiz_flux(S_MASS)%data(d)%elts
       ke      => grid(d)%ke%elts
       qe      => grid(d)%qe%elts
       vort    => grid(d)%vort%elts
       
       if (Laplace_divu == 2) then
          divu => Laplacian_vector(S_DIVU)%data(d)%elts
       else
          divu => grid(d)%divu%elts
       end if

       if (l < level_end) then
          if (single_velocity_sweep) then
             call once_velocity_sweep(grid(d), k, l)
          else
             call cpt_or_restr_u_source (grid(d), k, l)
          end if
       else
          do j = 1, grid(d)%lev(level_end)%length
             call apply_onescale_to_patch (u_source, grid(d), grid(d)%lev(level_end)%elts(j), k, 0, 0)
          end do
       end if

       nullify (mass, velo, mean_m, dvelo, h_mflux, divu, ke, qe, vort)
    end do
    dq(S_VELO,k)%bdry_uptodate = .false.

    nullify (u_source)
  end subroutine velocity_trend_source

  
  subroutine velocity_trend_grad (q, dq, k)
    ! Evaluate complete velocity trend by adding gradient terms to previously calculated source terms on entire grid
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k

    integer :: d, p

    do d = 1, size(grid)
       mass      => q(S_MASS,k)%data(d)%elts
       temp      => q(S_TEMP,k)%data(d)%elts
       mean_m    => sol_mean(S_MASS,k)%data(d)%elts
       mean_t    => sol_mean(S_TEMP,k)%data(d)%elts
       dvelo     => dq(S_VELO,k)%data(d)%elts
       exner     => exner_fun(k)%data(d)%elts
       bernoulli => grid(d)%bernoulli%elts
       do p = 3, grid(d)%patch%length
          call apply_onescale_to_patch (du_grad, grid(d), p-1, k, 0, 0)
       end do
       nullify (mass, temp, mean_m, mean_t, dvelo, exner, bernoulli)
    end do
    dq(S_VELO,k)%bdry_uptodate = .false.
  end subroutine velocity_trend_grad

  
  subroutine cal_Laplacian_scalars (q, k)
    ! Computes Laplacian of scalars q, div(grad q)
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k
    
    integer :: d, j, l, v

    call update_bdry (q(scalars(1):scalars(2),k), NONE, 970)
    
    do l = level_end, level_start, -1
       ! Compute scalar fluxes
       do d = 1, size(grid)
          do v = scalars(1), scalars(2)
             scalar => q(v,k)%data(d)%elts
             h_flux => horiz_flux(v)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
             end do
             nullify (scalar, h_flux)
          end do

          ! Compute or restrict fluxes
          if (l < level_end) then
             do v = scalars(1), scalars(2)
                dscalar => Laplacian_scalar(v)%data(d)%elts
                h_flux  => horiz_flux(v)%data(d)%elts
                call cpt_or_restr_flux (grid(d), l)  ! <= compute flux(l) using dscalar (l+1)
                nullify (dscalar, h_flux)
             end do
          end if
       end do
       horiz_flux%bdry_uptodate = .false.
       call update_bdry (horiz_flux, l, 971)

       do d = 1, size(grid)
          do v = scalars(1), scalars(2)
             dscalar => Laplacian_scalar(v)%data(d)%elts
             h_flux  => horiz_flux(v)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
             end do
             nullify (dscalar, h_flux)
          end do
       end do
       Laplacian_scalar%bdry_uptodate = .false.
       call update_bdry (Laplacian_scalar, l, 972)
    end do
  end subroutine cal_Laplacian_scalars

  
  subroutine cal_Laplacian_vector_rot (l)
    ! Computes rot(rot(vorticity)) needed for second-order vector Laplacian
    
    implicit none
    
    integer, intent(in) :: l

    call cal_rot_vorticity (l)
    call update_bdry (Laplacian_vector(S_ROTU), l, 973)
    call cal_rot_rot_vorticity (l)
  end subroutine cal_Laplacian_vector_rot

  subroutine cal_rot_vorticity (l)
    integer, intent(in) :: l
    integer :: d, j

    ! Compute rot(vorticity)
    do d = 1, size(grid)
       vort      => grid(d)%vort%elts
       Laplacian => Laplacian_vector(S_ROTU)%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (cal_Laplacian_rotu, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 0)
       end do
       nullify (vort, Laplacian)
    end do
    Laplacian_vector(S_ROTU)%bdry_uptodate = .false.
  end subroutine cal_rot_vorticity

  subroutine cal_rot_rot_vorticity (l)
    integer, intent(in) :: l
    integer :: d, j

    ! Compute rot(rot(vorticity)) using previous result for rot(vorticity)
    !!! grid(d)%vort is now rot(rot(vorticity)), not vorticity !!!
    do d = 1, size(grid)
       velo => Laplacian_vector(S_ROTU)%data(d)%elts
       vort => grid(d)%vort%elts
       do j = 1, grid(d)%lev(l)%length
          call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=8)
       end do
       call apply_to_penta_d (post_vort, grid(d), l, z_null)
       nullify (velo, vort)
    end do
  end subroutine cal_rot_rot_vorticity

  
  subroutine cal_Laplacian_divu
    ! Computes Laplacian of divu, div(grad divu)
    
    implicit none
    
    integer :: d, j, l

    do l = level_end, level_start, -1
       ! Compute scalar fluxes
       do d = 1, size(grid)
          scalar => grid(d)%divu%elts
          h_flux => horiz_flux(S_MASS)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
          end do
          nullify (scalar, h_flux)

          ! Compute or restrict fluxes
          if (l < level_end) then
             dscalar => Laplacian_vector(S_DIVU)%data(d)%elts
             h_flux  => horiz_flux(S_MASS)%data(d)%elts
             call cpt_or_restr_flux (grid(d), l)  ! <= compute flux(l) using dscalar (l+1)
             nullify (dscalar, h_flux)
          end if
       end do
       horiz_flux(S_MASS)%bdry_uptodate = .false.
       call update_bdry (horiz_flux(S_MASS), l, 974)

       do d = 1, size(grid)
          dscalar => Laplacian_vector(S_DIVU)%data(d)%elts
          h_flux  => horiz_flux(S_MASS)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
          end do
          nullify (dscalar, h_flux)
       end do
       Laplacian_vector(S_DIVU)%bdry_uptodate = .false.
       call update_bdry (Laplacian_vector(S_DIVU), l, 975)
    end do
  end subroutine cal_Laplacian_divu


  subroutine cal_Laplacian_rotu (dom, i, j, zlev, offs, dims)
    ! Curl of vorticity given at triangle circumcentres x_v, i.e. rotational part of vector Laplacian
    ! output is at edges x_e

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idS, idW

    id   = idx (i,   j,   offs, dims)
    idS  = idx (i,   j-1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)

    Laplacian(EDGE*id+RT+1) = - (vort(TRIAG*id+LORT+1) - vort(TRIAG*idS+UPLT+1)) / dom%pedlen%elts(EDGE*id+RT+1)

    if (dom%pedlen%elts(EDGE*id+DG+1) > eps (radius)) then
       Laplacian(EDGE*id+DG+1) = - (vort(TRIAG*id+LORT+1) - vort(TRIAG*id+UPLT+1)) / dom%pedlen%elts(EDGE*id+DG+1)
    else
       Laplacian(EDGE*id+DG+1) = 0.0_dp
    end if

    Laplacian(EDGE*id+UP+1) = - (vort(TRIAG*idW+LORT+1) - vort(TRIAG*id+UPLT+1)) / dom%pedlen%elts(EDGE*id+UP+1)
  end subroutine cal_Laplacian_rotu


  subroutine cpt_or_restr_scalar (dom, l)
    ! Restrict scalar if possible for grad(scalar) computation

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l

    integer                     :: j, p_par, c, p_chd
    logical, dimension(N_CHDRN) :: restrict

    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)
       restrict = .false.
       do c = 1, N_CHDRN
          p_chd = dom%patch%elts(p_par+1)%children(c)
          if (p_chd > 0) restrict(c) = .true.
       end do
       do c = 1, N_CHDRN
          if (restrict(c)) then
             call apply_interscale_to_patch3 (scalar_cpt_restr, dom, p_par, c, z_null, 0, 1)
          end if
       end do
    end do
  end subroutine cpt_or_restr_scalar

  
  subroutine scalar_cpt_restr (dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_chd, i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_par, id_chd

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    id_par = idx (i_par, j_par, offs_par, dims_par)

    if (dom%mask_n%elts(id_par+1) >= RESTRCT) scalar(id_par+1) = scalar(id_chd+1)
  end subroutine scalar_cpt_restr

  
  subroutine configure_velocity_sweep (prefer_single)
    ! Select the parent velocity-source sweep. WT_VELOCITY_SWEEP overrides the default.
    ! Without it the original sweep is used, unless the caller prefers the single sweep
    ! and the configuration is the checked one (J5-J7 with Laplace_divu = 2).
    logical, intent(in), optional :: prefer_single

    character(16) :: mode
    integer :: status
    logical :: checked

    checked = Laplace_divu == 2 .and. min_level == 5 .and. max_level == 7
    call get_environment_variable('WT_VELOCITY_SWEEP', mode, status=status)
    if (status == 1) then
       mode = 'original'
       if (present(prefer_single)) then
          if (prefer_single .and. checked) mode = 'single'
       end if
    else if (status /= 0) then
       error stop 'cannot read WT_VELOCITY_SWEEP'
    end if
    select case (trim(mode))
    case ('original')
       single_velocity_sweep = .false.
    case ('single')
       if (.not. checked) error stop 'single velocity sweep outside checked configuration'
       single_velocity_sweep = .true.
    case default
       error stop 'unknown WT_VELOCITY_SWEEP mode'
    end select
    if (rank == 0) write(*,'(a,a)') 'velocity sweep mode: ', trim(mode)
  end subroutine configure_velocity_sweep

  subroutine once_velocity_sweep(dom, zlev, l)
    type(Domain), intent(inout) :: dom
    integer, intent(in) :: zlev, l
    integer :: j, p_par
    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)
       if (any(dom%patch%elts(p_par+1)%children == 0)) &
            call apply_onescale_to_patch (u_source, dom, p_par, zlev, 0, 0)
       call apply_interscale_to_patch (u_source_cpt_restr, dom, p_par, zlev, 0, 0)
    end do
  end subroutine once_velocity_sweep

  subroutine cpt_or_restr_u_source (dom, zlev, l)
    ! Restrict velocity source if possible term u_source(velo)
    ! u_source is a pointer function
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: zlev, l

    integer :: c, j, p_par, p_chd

    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)
       do c = 1, N_CHDRN
          p_chd = dom%patch%elts(p_par+1)%children(c)
          if (p_chd == 0) call apply_onescale_to_patch (u_source, dom, p_par, zlev, 0, 0)
       end do
       call apply_interscale_to_patch (u_source_cpt_restr, dom, dom%lev(l)%elts(j), zlev, 0, 0)
    end do
  end subroutine cpt_or_restr_u_source

  
  subroutine u_source_cpt_restr (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
  
    integer :: id_par, id_chd, idE_chd, idNE_chd, idN_chd

    id_par = idx (i_par, j_par, offs_par, dims_par)

    id_chd   = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    if (minval(dom%mask_e%elts(EDGE*id_chd+RT+1:EDGE*id_chd+UP+1)) < ADJZONE) &
         call u_source (dom, i_par, j_par, zlev, offs_par, dims_par)

    if (dom%mask_e%elts(EDGE*id_chd+RT+1) >= ADJZONE) &
         dvelo(EDGE*id_par+RT+1) = dvelo(EDGE*id_chd+RT+1) + dvelo(EDGE*idE_chd+RT+1)

    if (dom%mask_e%elts(EDGE*id_chd+DG+1) >= ADJZONE) &
         dvelo(EDGE*id_par+DG+1) = dvelo(EDGE*id_chd+DG+1) + dvelo(EDGE*idNE_chd+DG+1)

    if (dom%mask_e%elts(EDGE*id_chd+UP+1) >= ADJZONE) &
         dvelo(EDGE*id_par+UP+1) = dvelo(EDGE*id_chd+UP+1) + dvelo(EDGE*idN_chd+UP+1)
  end subroutine u_source_cpt_restr

  
  subroutine cpt_or_restr_flux (dom, l)
    ! Restrict flux if possible for dscalar = div(h_flux) computation
    ! requires dscalar = div(h_flux) in addition to h_flux
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l

    type(restriction_plan) :: one_pass

    if (allocated(rhs_plan)) then
       associate(plan => rhs_plan(dom%id+1,l))
         if (.not.allocated(plan%point)) call build_restriction_plan(dom, l, plan)
         call apply_restriction_plan(dom, plan)
       end associate
    else
       ! Standalone callers have no enclosing fixed-grid lifetime.
       call build_restriction_plan(dom, l, one_pass)
       call apply_restriction_plan(dom, one_pass)
    end if
  end subroutine cpt_or_restr_flux

  subroutine build_restriction_plan(dom, l, plan)
    type(Domain), intent(inout) :: dom
    integer, intent(in) :: l
    type(restriction_plan), intent(out) :: plan
    integer :: pass, n, patch, c, p_par, p_chd, i, j, parent
    integer :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1), dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    logical :: active(RT:UP)

    ! Count first so storage scales with eligible destinations on this Domain.
    do pass = 1, 2
       n = 0
       do patch = 1, dom%lev(l)%length
          p_par = dom%lev(l)%elts(patch)
          call get_offs_Domain(dom, p_par, offs_par, dims_par)
          do c = 1, N_CHDRN
             p_chd = dom%patch%elts(p_par+1)%children(c)
             if (p_chd <= 0) cycle
             if (pass == 2) call get_offs_Domain(dom, p_chd, offs_chd, dims_chd)
             ! The native traversal excludes child coordinates >= PATCH_SIZE on both axes.
             do j = 0, PATCH_SIZE/2-1
                do i = 0, PATCH_SIZE/2-1
                   parent = EDGE*idx(i+chd_offs(1,c), j+chd_offs(2,c), offs_par, dims_par)+1
                   active = dom%mask_e%elts(parent+RT:parent+UP) >= RESTRCT
                   if (.not.any(active)) cycle
                   n = n+1
                   if (pass == 2) call restriction_indices(dom, plan%point(n), parent, active, 2*i, 2*j, offs_chd, dims_chd)
                end do
             end do
          end do
       end do
       if (pass == 1) allocate(plan%point(n))
    end do
  end subroutine build_restriction_plan

  subroutine restriction_indices(dom, point, parent, active, i_chd, j_chd, offs_chd, dims_chd)
    type(Domain), intent(in) :: dom
    type(restriction_point), intent(out) :: point
    integer, intent(in) :: parent, i_chd, j_chd, offs_chd(N_BDRY+1), dims_chd(2,N_BDRY+1)
    logical, intent(in) :: active(RT:UP)
    integer :: e, i, j

    point%parent = parent
    point%active = active
    i = i_chd
    j = j_chd
    point%center = idx(i,j,offs_chd,dims_chd)
    point%east = idx(i+1,j,offs_chd,dims_chd)
    point%northeast = idx(i+1,j+1,offs_chd,dims_chd)
    point%north = idx(i,j+1,offs_chd,dims_chd)
    point%southeast = idx(i+1,j-1,offs_chd,dims_chd)
    point%south2east = idx(i+1,j-2,offs_chd,dims_chd)
    point%west2 = idx(i-2,j,offs_chd,dims_chd)
    point%north_west2 = idx(i-2,j+1,offs_chd,dims_chd)
    do e = RT, UP
       i = i_chd + merge(0, 1, e == UP)
       j = j_chd + merge(0, 1, e == RT)
       ! Interpolation always uses RT and UP, including for a DG-only write.
       if (active(e) .or. e /= DG) call get_indices(dom, i, j, e, offs_chd, dims_chd, point%edge(e)%stencil)
       if (active(e)) call coarse_indices(i, j, e, offs_chd, dims_chd, point%edge(e))
    end do
  end subroutine restriction_indices

  subroutine coarse_indices(i, j, e, offs, dims, edge)
    integer, intent(in) :: i, j, e, offs(N_BDRY+1), dims(2,N_BDRY+1)
    type(restriction_edge), intent(inout) :: edge

    edge%mz = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 1 + 1), offs, dims)
    edge%pz = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 4 + 1), offs, dims)
    edge%mp = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 0 + 1), offs, dims)
    edge%pp = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 5 + 1), offs, dims)
    edge%pm = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 3 + 1), offs, dims)
    edge%mm = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 2 + 1), offs, dims)

    edge%mm2 = idx2 (i, j, bfly_no2(:,1,e+1), offs, dims)
    edge%pm2 = idx2 (i, j, bfly_no2(:,2,e+1), offs, dims)
    edge%pp2 = idx2 (i, j, bfly_no2(:,3,e+1), offs, dims)
    edge%mp2 = idx2 (i, j, bfly_no2(:,4,e+1), offs, dims)

    edge%center = idx (i, j, offs, dims)

  end subroutine coarse_indices

  subroutine apply_restriction_plan(dom, plan)
    type(Domain), intent(in) :: dom
    type(restriction_plan), intent(in) :: plan
    integer :: n, e
    real(dp) :: sm_flux(4), p_flux, c_flux

    do n = 1, size(plan%point)
       associate(point => plan%point(n))
         sm_flux = interp_flux(dom, point)
         do e = RT, UP
            if (.not.point%active(e)) cycle
            p_flux = part_coarse_flux(dom, point%edge(e))
            c_flux = coarse_flux(dom, point%edge(e))
            h_flux(point%parent+e) = p_flux + c_flux + sm_flux(e+1) + sm_flux(e+2)
         end do
       end associate
    end do
  end subroutine apply_restriction_plan

  function interp_flux(dom, point) result(val)
    type(Domain), intent(in) :: dom
    type(restriction_point), intent(in) :: point
    real(dp) :: val(4)

    val(1) = - sum (h_flux(point%edge(RT)%stencil([WPM,UZM,VMM]+1)+1) * dom%R_F_wgt%elts(point%south2east+1)%enc) &
         - sum ((h_flux(point%edge(RT)%stencil([VPM,WMMM,UMZ]+1)+1) - h_flux(point%edge(RT)%stencil([UPZ,VPMM,WMM]+1)+1)) * &
         dom%R_F_wgt%elts(point%southeast+1)%enc) ! UPLT S

    val(2) = sum (h_flux(point%edge(RT)%stencil([WMP,UZP,VPP]+1)+1)* dom%R_F_wgt%elts(point%center+1)%enc) &
         + sum ((h_flux(point%edge(RT)%stencil([VMP,WPPP,UPZ]+1)+1) - h_flux(point%edge(RT)%stencil([UMZ,VMPP,WPP]+1)+1))* &
         dom%R_F_wgt%elts(point%north+1)%enc) ! LORT


    val(3) = - sum (h_flux(point%edge(UP)%stencil([UZM,VMM,WPM]+1)+1) * dom%R_F_wgt%elts(point%east+1)%enc) &
         - sum ((h_flux(point%edge(UP)%stencil([WMMM,UMZ,VPM]+1)+1) - h_flux(point%edge(UP)%stencil([VPMM,WMM,UPZ]+1)+1))* &
         dom%R_F_wgt%elts(point%northeast+1)%enc) ! UPLT

    val(4) = sum (h_flux(point%edge(UP)%stencil([UZP,VPP,WMP]+1)+1) * dom%R_F_wgt%elts(point%west2+1)%enc) &
         + sum ((h_flux(point%edge(UP)%stencil([WPPP,UPZ,VMP]+1)+1) - h_flux(point%edge(UP)%stencil([VMPP,WPP,UMZ]+1)+1))* &
         dom%R_F_wgt%elts(point%north_west2+1)%enc) ! LORT W
  end function interp_flux

  function part_coarse_flux(dom, edge) result(val)
    type(Domain), intent(in) :: dom
    type(restriction_edge), intent(in) :: edge
    real(dp) :: val, area(2), ol_area(4)

    area         = dom%overl_areas%elts(edge%center+1)%a(1:2)
    ol_area(1:2) = dom%overl_areas%elts(edge%center+1)%split
    ol_area(3:4) = dom%overl_areas%elts(edge%center+1)%a(3:4) - ol_area(1:2)

    area(1) = area(1) + ol_area(1) + ol_area(4)
    area(2) = area(2) + ol_area(2) + ol_area(3)
    area = area / sum(area)

    ol_area(1) = dom%overl_areas%elts(edge%stencil(PP+1)+1)%split(1)
    ol_area(2) = dom%overl_areas%elts(edge%stencil(MM+1)+1)%split(2)
    ol_area(3) = dom%overl_areas%elts(edge%stencil(MP+1)+1)%a(3) - dom%overl_areas%elts(edge%stencil(MP+1)+1)%split(1)
    ol_area(4) = dom%overl_areas%elts(edge%stencil(PM+1)+1)%a(4) - dom%overl_areas%elts(edge%stencil(PM+1)+1)%split(2)

    val = sum (h_flux(edge%stencil([UPZ,UMZ]+1)+1)*area) - sum (h_flux(edge%stencil([VMM,WMP]+1)+1))*area(2) &
         - sum (h_flux(edge%stencil([WPM,VPP]+1)+1))*area(1) &
         + ol_area(3) * dscalar(edge%stencil(MP+1)+1) - ol_area(4) * dscalar(edge%stencil(PM+1)+1)  &
         - ol_area(1) * dscalar(edge%stencil(PP+1)+1) + ol_area(2) * dscalar(edge%stencil(MM+1)+1)
  end function part_coarse_flux

  function coarse_flux(dom, edge) result(val)
    type(Domain), intent(in) :: dom
    type(restriction_edge), intent(in) :: edge
    real(dp) :: val

    val = (dom%overl_areas%elts(edge%center+1)%a(1)*dom%overl_areas%elts(edge%center+1)%a(2)*dom%areas%elts(edge%center+1)%hex_inv &
         + dom%overl_areas%elts(edge%mp+1)%a(2)*dom%overl_areas%elts(edge%mp+1)%a(3)*dom%areas%elts(edge%mp+1)%hex_inv &
         + dom%overl_areas%elts(edge%pp+1)%a(1)*dom%overl_areas%elts(edge%pp+1)%a(3)*dom%areas%elts(edge%pp+1)%hex_inv &
         + dom%overl_areas%elts(edge%pm+1)%a(1)*dom%overl_areas%elts(edge%pm+1)%a(4)*dom%areas%elts(edge%pm+1)%hex_inv &
         + dom%overl_areas%elts(edge%mm+1)%a(2)*dom%overl_areas%elts(edge%mm+1)%a(4)*dom%areas%elts(edge%mm+1)%hex_inv) &
         * (dscalar(edge%pz+1) - dscalar(edge%mz+1)) + &
         dom%overl_areas%elts(edge%pp+1)%a(3)*dom%overl_areas%elts(edge%pp+1)%a(4)*dom%areas%elts(edge%pp+1)%hex_inv &
         * 0.5_dp * (dscalar(edge%pp2+1) - dscalar(edge%mz+1)) + &
         dom%overl_areas%elts(edge%pm+1)%a(3)*dom%overl_areas%elts(edge%pm+1)%a(4)*dom%areas%elts(edge%pm+1)%hex_inv &
         * 0.5_dp * (dscalar(edge%pm2+1) - dscalar(edge%mz+1)) + &
         dom%overl_areas%elts(edge%mp+1)%a(3)*dom%overl_areas%elts(edge%mp+1)%a(4)*dom%areas%elts(edge%mp+1)%hex_inv &
         * 0.5_dp * (dscalar(edge%pz+1) - dscalar(edge%mp2+1)) + &
         dom%overl_areas%elts(edge%mm+1)%a(3)*dom%overl_areas%elts(edge%mm+1)%a(4)*dom%areas%elts(edge%mm+1)%hex_inv &
         * 0.5_dp * (dscalar(edge%pz+1) - dscalar(edge%mm2+1))
  end function coarse_flux

  
  subroutine cal_divu_ml (q)
    ! Returns flux divergence of velocity in divF using solution q, stored in dom%divu
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q
    
    integer :: d, j, l

    call update_bdry (q, NONE, 976)

    do l = level_end, level_start, -1
       ! Calculate velocity flux
       do d = 1, size(grid)
          h_flux => horiz_flux(S_MASS)%data(d)%elts
          velo   => q%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=5)
          end do
          nullify (velo)
          if (l < level_end) then
             dscalar => grid(d)%divu%elts
             call cpt_or_restr_flux (grid(d), l) ! restrict flux if possible
             nullify (dscalar)
          end if
          nullify (h_flux)
       end do
       horiz_flux(S_MASS)%bdry_uptodate = .false.
       call update_bdry (horiz_flux(S_MASS), l, 977)

       ! Calculate divergence of velocity flux
       do d = 1, size(grid)
          dscalar => grid(d)%divu%elts
          h_flux  => horiz_flux(S_MASS)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
          end do
          nullify (dscalar, h_flux)
       end do
    end do
  end subroutine cal_divu_ml

  
  subroutine get_indices (dom, i, j, e, offs, dims, id_edges)
    
    implicit none
    
    type(Domain), intent(in)  :: dom
    integer,      intent(in)  :: i, j, e
    integer,      intent(in)  :: offs(N_BDRY+1) 
    integer,      intent(in)  :: dims(2,N_BDRY+1)
    integer,      intent(out) :: id_edges(20)

    integer, dimension(2) :: ij_mp, ij_pp, ij_pm, ij_mm

    id_edges(UMZ+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 1 + 1), offs, dims)
    id_edges(UPZ+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 4 + 1), offs, dims)
    id_edges(WMP+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 0 + 1), offs, dims)
    id_edges(VPP+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 5 + 1), offs, dims)
    id_edges(WPM+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 3 + 1), offs, dims)
    id_edges(VMM+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 2 + 1), offs, dims)

    ij_mp = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 0 + 1)
    id_edges(MP+1) = idx (ij_mp(1), ij_mp(2), offs, dims)

    ij_pp = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 5 + 1)
    id_edges(PP+1) = idx (ij_pp(1), ij_pp(2), offs, dims)

    ij_pm = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 3 + 1)
    id_edges(PM+1) = idx (ij_pm(1), ij_pm(2), offs, dims)

    ij_mm = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 2 + 1)

    id_edges(MM+1)   = idx (ij_mm(1), ij_mm(2), offs, dims)

    id_edges(VMP+1)  = ed_idx (ij_mp(1), ij_mp(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 2 + 1), offs, dims)
    id_edges(VMPP+1) = ed_idx (ij_mp(1), ij_mp(2), hex_sides (:, hex_s_offs(e+1) + 1  + 4 + 1), offs, dims)
    id_edges(UZP+1)  = ed_idx (ij_mp(1), ij_mp(2), hex_sides (:, hex_s_offs(e+1) + 0  + 4 + 1), offs, dims)
    id_edges(WPPP+1) = ed_idx (ij_pp(1), ij_pp(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 4 + 1), offs, dims)
    id_edges(WPP+1)  = ed_idx (ij_pp(1), ij_pp(2), hex_sides (:, hex_s_offs(e+1) + 1  + 2 + 1), offs, dims)
    id_edges(VPM+1)  = ed_idx (ij_pm(1), ij_pm(2), hex_sides (:, hex_s_offs(e+1) + 1  + 4 + 1), offs, dims)
    id_edges(VPMM+1) = ed_idx (ij_pm(1), ij_pm(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 2 + 1), offs, dims)
    id_edges(UZM+1)  = ed_idx (ij_pm(1), ij_pm(2), hex_sides (:,(hex_s_offs(e+1) + 3) - 2 + 1), offs, dims)
    id_edges(WMMM+1) = ed_idx (ij_mm(1), ij_mm(2), hex_sides (:, hex_s_offs(e+1) + 1  + 2 + 1), offs, dims)
    id_edges(WMM+1)  = ed_idx (ij_mm(1), ij_mm(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 4 + 1), offs, dims)
  end subroutine get_indices

  
end module multi_level_mod

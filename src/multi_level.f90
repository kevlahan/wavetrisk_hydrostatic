module multi_level_mod
  use arch_mod,   only : rank
  use kind_mod,   only : dp
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL
  use shared_mod, only : bfly_no2, nghb_pt, hex_sides, hex_s_offs, N_VARIABLE, zlevels, N_BDRY,  N_CHDRN, &
       LORT, UPLT, TRIAG, &
       ADJZONE, EDGE, MM, MP, PM, PP, UMZ, UPZ, UZM, UZP, VMM, VMPP, VMP, VPM, VPMM, VPP, WMM, WMP, WPM, WPP, WMMM, WPPP, &
       IJPLUS, level_end, level_start, max_level, min_level, NONE,RT, DG, UP, z_null, &
       S_MASS, S_TEMP, S_VELO, S_DIVU, S_ROTU, &
       Laplace_divu, Laplace_rotu, Laplace_sclr, AT_EDGE, AT_NODE, scalars, eps, radius

  use comm_mpi_mod,    only : ALL_ROWS, Halo_Rows, TREND_ROWS, update_bdry, update_bdry__start, update_bdry__finish
  use diagnostics_mod, only : cal_div, cal_surf_press, integrate_pressure_up, post_vort
  use domain_ops_mod,  only : apply_interscale_to_patch, apply_interscale_to_patch3, apply_to_penta_d, apply_interscale_d, &
       compute_onescale_to_patch, compute_owned_onescale_to_patch, kept_owner, apply_onescale_to_patch, &
       compute_patch_and_pole
  use init_mod,        only : u_source    
  use mask_mod,        only : restricted_edge, restricted_node
  use ops_mod,         only : du_grad, du_source, post_step1, scalar_trend, step1, rskip, rskip_on, &
       RSKIP_STEP1, RSKIP_FLUX, RSKIP_GRAD
  use patch_mod,       only : PATCH_SIZE
  use utils_mod,       only : set_nu_trend
  use zero_poison_mod, only : poison_trend
  use computed_runs_mod, only : zero_unfed_halo
  
  use dyn_arrays, only : Float_Array
  use domain_mod, only : Domain, Float_Field, grid, bernoulli, exner, exner_fun, ke, qe, mean_m, mean_t, sol, sol_mean, &
       horiz_flux, h_mflux, h_flux, divu, dvelo, mass, temp, velo, scalar, vort, &
       Laplacian_scalar, Laplacian_vector, dscalar, Laplacian, &
       ed_idx, idx, idx2, chd_offs, get_offs_Domain

    
  implicit none

  private
  public :: cpt_or_restr_flux, trend_ml, cal_divu_ml, free_layer_scratch
  public :: restrict_edge_field

  ! What a field passed to cpt_or_restr_flux holds: the tendency - div F (scalar_trend) or the divergence + div F (cal_div)
  real(dp), parameter, public :: MINUS_DIV = -1.0_dp, PLUS_DIV = 1.0_dp

  ! Per-layer storage for the layer-batched RHS
  type(Float_Field), allocatable, target :: layer_flux(:,:), layer_lap(:,:), layer_lapdivu(:), layer_divu(:)
  type(Float_Field), allocatable, target :: layer_rotu(:), layer_bern(:), layer_ke(:), layer_vort(:), layer_qe(:)

  ! Restriction plan: the indices and the geometric factors of the flux restriction at each parent edge it sets
  type :: restriction_edge
     integer  :: stencil(20), mz, pz, mm2, pm2, pp2, mp2
     real(dp) :: area(2), ol_area(4) ! factors of the fine fluxes and of div_fine in part_coarse_flux
     real(dp) :: ol_flux(5)          ! factors of the differences of div_fine in coarse_flux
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

  ! Restriction-covered coarse nodes (ops_mod, RESTRICTION-COVERED COARSE WORK): per Domain, one integer of bits per node,
  ! built by build_rskip at each trend evaluation. Bits B_A + e: owned edge e is an R_F edge; B_V + e: owned edge e is a
  ! restricted parent edge of the velocity trend; B_NR: scalar-restriction node; B_S: u_source computed; B_QN: qe read
  ! by a u_source; then the RSKIP_* bits of ops_mod
  type :: rskip_flags
     integer, allocatable :: f(:)
  end type rskip_flags
  type(rskip_flags), allocatable, target :: rflags(:)
  integer, pointer :: fl(:) => null()
  integer, parameter :: B_A = 0, B_V = 3, B_NR = 6, B_S = 7, B_QN = 8

  
contains

  
  subroutine trend_ml (q, dq)
    ! Compute trends of prognostic variables assuming Lagrangian vertical coordinates
    
    implicit none
    
    type(Float_Field), intent(inout), target :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)

    call update_bdry (q, NONE, 967, rows=[TREND_ROWS])

    ! The trends are computed at the computed nodes and edges only (domain_ops_mod, COMPUTED NODES): no zero is written
    ! elsewhere, and nothing reads the trend there (the Runge-Kutta updates of time_integr_mod skip those slots)
    call poison_trend (dq) ! ZERO-node poison build only (zero_poison_mod): NaN in the trend where it is not computed
    call zero_unfed_halo (dq) ! the unfed halo slots that the flux restriction reads hold zero (computed_runs_mod)

    call set_nu_trend ! the viscosities of this evaluation

    ! Compute surface pressure on all grids
    call cal_surf_press (q(1:N_VARIABLE,1:zlevels))

    ! Topology and restriction masks are fixed throughout this RHS evaluation.
    allocate(rhs_plan(size(grid),level_start:level_end))
    call build_rskip

    ! Divergence and Laplacians of every layer, then the trends of every layer level by level,
    ! from fine to coarse. Each layer keeps its own arithmetic, in its own order; the boundary
    ! exchanges are made for all layers at once.
    call laplacian_prepass (q)
    call layered_trend (q, dq)

    deallocate(rhs_plan)
    dq%bdry_uptodate = .false.
  end subroutine trend_ml


  subroutine layered_trend (q, dq)
    ! Trends on all scales, from fine to coarse, with every layer processed at each level. Each
    ! layer keeps its own scratch (swapped in around each use), so its arithmetic and its order
    ! do not depend on the other layers. Each level exchanges the fluxes and rot(vorticity) of
    ! all layers in one round, and the scalar trends of all layers in another.
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer :: k, l

    call fit_main_scratch
    do l = level_end, level_start, -1
       if (l < level_end) call update_bdry__finish (dq(scalars(1):scalars(2),:), l+1)
       do k = 1, zlevels
          call swap_context (k)
          call basic_compute (q, dq, k, l)
          if (Laplace_rotu == 2) call cal_rot_vorticity (l)
          call swap_context (k)
       end do
       call publish_all_layers (l)
       do k = 1, zlevels
          call swap_context (k)
          if (Laplace_rotu == 2) call cal_rot_rot_vorticity (l)
          call cal_scalar_trend (q, dq, k, l)
          call swap_context (k)
       end do
       if (l > level_start) call update_bdry__start (dq(scalars(1):scalars(2),:), l, rows=[ALL_ROWS])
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
    call restrict_velocity_trend (dq)
  end subroutine layered_trend


  subroutine restrict_edge_field (f)
    ! R_u of an edge field, on every parent edge whose child half-edges are kept, from level_end-1 down (as
    ! restrict_velocity_trend). barotropic_2d's u_star takes it for the explicit free-surface gradient of the RK stages, so
    ! that the coarse velocity update is the restriction of the fine one
    type(Float_Field), target, intent(inout) :: f
    integer :: d, l
    do l = level_end-1, level_start, -1
       do d = 1, size (grid)
          dvelo => f%data(d)%elts
          call apply_interscale_d (du_restr, grid(d), l, z_null, 0, 0)
          nullify (dvelo)
       end do
    end do
    f%bdry_uptodate = .false.
  end subroutine restrict_edge_field


  subroutine restrict_velocity_trend (dq)
    ! The complete velocity trend (source and gradient terms, theta_e grad(Exner) included) on every parent edge whose child
    ! half-edges are kept (the gate of u_source_cpt_restr) is replaced by R_u of the fine trend, the mean of its two
    ! half-edges, from level_end-1 down. The coarse velocity update of each RK stage is then the restriction of the fine
    ! one, as for the scalars (whose flux divergence is restricted): coarse = restricted fine after every stage
    type(Float_Field), target, intent(inout) :: dq(1:N_VARIABLE,1:zlevels)
    integer :: d, k, l

    do k = 1, zlevels
       do l = level_end-1, level_start, -1
          do d = 1, size (grid)
             dvelo => dq(S_VELO,k)%data(d)%elts
             call apply_interscale_d (du_restr, grid(d), l, z_null, 0, 0)
             nullify (dvelo)
          end do
       end do
       dq(S_VELO,k)%bdry_uptodate = .false.
    end do
  end subroutine restrict_velocity_trend


  subroutine du_restr (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! R_u of an edge field (dvelo) at parent edge (i_par, j_par): the mean of its two child half-edges, where they are kept
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    integer :: id_par, id_chd, idE_chd, idNE_chd, idN_chd

    id_par   = idx (i_par,   j_par,   offs_par, dims_par)
    id_chd   = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    ! Restriction (mask logic): kept child half-edges (ADJZONE) are restricted onto the parent edge
    if (dom%mask_e%elts(EDGE*id_chd+RT+1) >= ADJZONE) &
         dvelo(EDGE*id_par+RT+1) = 0.5_dp * (dvelo(EDGE*id_chd+RT+1) + dvelo(EDGE*idE_chd+RT+1))
    if (dom%mask_e%elts(EDGE*id_chd+DG+1) >= ADJZONE) &
         dvelo(EDGE*id_par+DG+1) = 0.5_dp * (dvelo(EDGE*id_chd+DG+1) + dvelo(EDGE*idNE_chd+DG+1))
    if (dom%mask_e%elts(EDGE*id_chd+UP+1) >= ADJZONE) &
         dvelo(EDGE*id_par+UP+1) = 0.5_dp * (dvelo(EDGE*id_chd+UP+1) + dvelo(EDGE*idN_chd+UP+1))
  end subroutine du_restr


  subroutine publish_all_layers (l)
    ! Scalar fluxes and, for the second-order vector Laplacian, rot(vorticity) of all layers in
    ! one exchange round
    integer, intent(in) :: l
    type(Float_Field), allocatable :: pub(:,:)
    type(Halo_Rows),   allocatable :: rows(:)
    integer :: k, v, n, nflux

    nflux = scalars(2) - scalars(1) + 1
    n = nflux; if (Laplace_rotu == 2) n = nflux + 1
    allocate (pub(n,zlevels))
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          pub(v-scalars(1)+1,k)%pos = layer_flux(v,k)%pos
          call move_alloc (layer_flux(v,k)%data, pub(v-scalars(1)+1,k)%data)
       end do
       if (Laplace_rotu == 2) then
          pub(n,k)%pos = layer_rotu(k)%pos
          call move_alloc (layer_rotu(k)%data, pub(n,k)%data)
       end if
    end do
    pub%bdry_uptodate = .false.

    allocate (rows(n))
    rows          = Halo_Rows (1, 1) ! rot(u)
    rows(1:nflux) = Halo_Rows (2, 1) ! the fluxes
    call update_bdry (pub, l, 968, rows=rows)

    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          call move_alloc (pub(v-scalars(1)+1,k)%data, layer_flux(v,k)%data)
       end do
       if (Laplace_rotu == 2) call move_alloc (pub(n,k)%data, layer_rotu(k)%data)
    end do
    call zero_degenerate_fluxes (l)
    layer_flux%bdry_uptodate = .false.
    layer_rotu%bdry_uptodate = .false.
  end subroutine publish_all_layers


  subroutine zero_degenerate_fluxes (l)
    ! No flux passes through a pentagon's edge of zero dual length. At a Domain corner IJPLUS that edge, DG of
    ! (PATCH_SIZE,PATCH_SIZE), is a fed halo slot which receives the value of a real edge, so its flux is set to zero after
    ! each flux exchange: Qperp reads it. At the other corners the slot is unfed and its flux is zero as computed.
    integer, intent(in) :: l
    integer :: d, k, v

    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          do d = 1, size(grid)
             if (.not. grid(d)%penta(IJPLUS)) cycle
             h_flux => layer_flux(v,k)%data(d)%elts
             call apply_to_penta_d (zero_degenerate_flux, grid(d), l, z_null)
             nullify (h_flux)
          end do
       end do
    end do
  end subroutine zero_degenerate_fluxes


  subroutine zero_degenerate_flux (dom, p, c, offs, dims, zlev)
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, c, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    if (c == IJPLUS) h_flux(EDGE*idx (PATCH_SIZE, PATCH_SIZE, offs, dims)+DG+1) = 0.0_dp
  end subroutine zero_degenerate_flux


  subroutine free_layer_scratch
    ! Free the per-layer scratch of the batched RHS. Called at a restart so that the rebuilt grid
    ! gets fresh scratch: fields that keep their size would otherwise hold pre-restart values.
    if (allocated (layer_flux))    deallocate (layer_flux)
    if (allocated (layer_lap))     deallocate (layer_lap)
    if (allocated (layer_lapdivu)) deallocate (layer_lapdivu)
    if (allocated (layer_divu))    deallocate (layer_divu)
    if (allocated (layer_rotu))    deallocate (layer_rotu)
    if (allocated (layer_bern))    deallocate (layer_bern)
    if (allocated (layer_ke))      deallocate (layer_ke)
    if (allocated (layer_vort))    deallocate (layer_vort)
    if (allocated (layer_qe))      deallocate (layer_qe)
  end subroutine free_layer_scratch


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
       if (Laplace_rotu == 2) call swap_array (Laplacian_vector(S_ROTU)%data(d), layer_rotu(k)%data(d))
       call swap_array (grid(d)%bernoulli,                layer_bern(k)%data(d))
       call swap_array (grid(d)%ke,                       layer_ke(k)%data(d))
       call swap_array (grid(d)%vort,                     layer_vort(k)%data(d))
       call swap_array (grid(d)%qe,                       layer_qe(k)%data(d))
    end do
    Laplacian_vector(S_ROTU)%bdry_uptodate = .false.
  end subroutine swap_context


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
       call rskip_set (d, l)
       do j = 1, grid(d)%lev(l)%length
          call compute_onescale_to_patch (integrate_pressure_up, grid(d), grid(d)%lev(l)%elts(j), k, 0, 1)
          call step1 (dq, q, grid(d), grid(d)%lev(l)%elts(j), k, 0)
       end do
       rskip_on = .false.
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
             h_flux => horiz_flux(v)%data(d)%elts
             call cpt_or_restr_flux (grid(d), l, dq(v,k)%data(d)%elts, MINUS_DIV) ! the tendency at level l+1
             nullify (h_flux)
          end do
       end if
       nullify (bernoulli, exner)
    end do
    horiz_flux%bdry_uptodate = .false.
  end subroutine basic_compute


  subroutine fit_scratch (f, template, pos)
    ! Give scratch field f per-Domain storage of the template's size and length. The number of
    ! Domains on this rank can change when a restart redistributes them.
    type(Float_Field), intent(inout) :: f
    type(Float_Array), intent(in)    :: template(:)
    integer,           intent(in)    :: pos
    integer :: d, n

    if (allocated(f%data)) then
       if (size(f%data) /= size(template)) deallocate (f%data)
    end if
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
    ! Install layer k's pre-pass results in the shared fields used by the trend evaluation.
    ! Fields the pre-pass does not compute for the chosen Laplacians are left in place.
    integer, intent(in) :: k
    integer :: d, v

    do d = 1, size(grid)
       do v = scalars(1), scalars(2)
          call swap_array (horiz_flux(v)%data(d), layer_flux(v,k)%data(d))
          if (Laplace_sclr == 2) call swap_array (Laplacian_scalar(v)%data(d), layer_lap(v,k)%data(d))
       end do
       if (Laplace_divu == 2) call swap_array (Laplacian_vector(S_DIVU)%data(d), layer_lapdivu(k)%data(d))
       if (Laplace_divu /= 0) call swap_array (grid(d)%divu,                     layer_divu(k)%data(d))
    end do
    horiz_flux%bdry_uptodate = .false.
    Laplacian_scalar%bdry_uptodate = .false.
    Laplacian_vector(S_DIVU)%bdry_uptodate = .false.
  end subroutine swap_layer


  subroutine laplacian_prepass (q)
    ! Divergence of velocity (Laplace_divu /= 0), Laplacian of the scalars (Laplace_sclr == 2) and
    ! Laplacian of the divergence (Laplace_divu == 2) for all layers. Each chain keeps its per-layer
    ! order of operations and storage; only the exchanges are batched.
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    integer :: d, j, k, l, v

    call fit_layer_scratch

    ! Divergence of velocity
    if (Laplace_divu /= 0) then
       do l = level_end, level_start, -1
          do k = 1, zlevels
             do d = 1, size(grid)
                h_flux => layer_flux(S_MASS,k)%data(d)%elts
                velo   => q(S_VELO,k)%data(d)%elts
                call rskip_set (d, l)
                do j = 1, grid(d)%lev(l)%length
                   call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=5)
                end do
                rskip_on = .false.
                nullify (velo)
                if (l < level_end) then
                   call cpt_or_restr_flux (grid(d), l, layer_divu(k)%data(d)%elts, PLUS_DIV)
                end if
                nullify (h_flux)
             end do
          end do
          layer_flux(S_MASS,:)%bdry_uptodate = .false.
          call update_bdry (layer_flux(S_MASS,:), l, 977, rows=Halo_Rows (2, 1))
          do k = 1, zlevels
             do d = 1, size(grid)
                dscalar => layer_divu(k)%data(d)%elts
                h_flux  => layer_flux(S_MASS,k)%data(d)%elts
                do j = 1, grid(d)%lev(l)%length
                   call compute_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
                end do
                nullify (dscalar, h_flux)
             end do
          end do
          ! cal_div fills only interior nodes and the first north/east halo row at Domain sides, but the flux
          ! restriction of the next coarser level reads this level's divergence at a +-2 child stencil, i.e. in
          ! Domain halos: exchange so every halo holds the owner's value whatever the Domain layout
          layer_divu%bdry_uptodate = .false.
          call update_bdry (layer_divu, l, 980, rows=ALL_ROWS)
       end do
    end if

    ! Laplacian of scalars
    if (Laplace_sclr == 2) then
       do l = level_end, level_start, -1
          do k = 1, zlevels
             do d = 1, size(grid)
                do v = scalars(1), scalars(2)
                   scalar => q(v,k)%data(d)%elts
                   h_flux => layer_flux(v,k)%data(d)%elts
                   call rskip_set (d, l)
                   do j = 1, grid(d)%lev(l)%length
                      call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
                   end do
                   rskip_on = .false.
                   nullify (scalar, h_flux)
                end do
                if (l < level_end) then
                   do v = scalars(1), scalars(2)
                      h_flux => layer_flux(v,k)%data(d)%elts
                      call cpt_or_restr_flux (grid(d), l, layer_lap(v,k)%data(d)%elts, PLUS_DIV)
                      nullify (h_flux)
                   end do
                end if
             end do
          end do
          layer_flux%bdry_uptodate = .false.
          call update_bdry (layer_flux, l, 971, rows=[Halo_Rows (2, 1)])
          do k = 1, zlevels
             do d = 1, size(grid)
                do v = scalars(1), scalars(2)
                   dscalar => layer_lap(v,k)%data(d)%elts
                   h_flux  => layer_flux(v,k)%data(d)%elts
                   do j = 1, grid(d)%lev(l)%length
                      call compute_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
                   end do
                   nullify (dscalar, h_flux)
                end do
             end do
          end do
          layer_lap%bdry_uptodate = .false.
          call update_bdry (layer_lap, l, 972, rows=[ALL_ROWS])
       end do
    end if

    ! Laplacian of divergence
    if (Laplace_divu == 2) then
       do l = level_end, level_start, -1
          do k = 1, zlevels
             do d = 1, size(grid)
                scalar => layer_divu(k)%data(d)%elts
                h_flux => layer_flux(S_MASS,k)%data(d)%elts
                call rskip_set (d, l)
                do j = 1, grid(d)%lev(l)%length
                   call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
                end do
                rskip_on = .false.
                nullify (scalar, h_flux)
                if (l < level_end) then
                   h_flux => layer_flux(S_MASS,k)%data(d)%elts
                   call cpt_or_restr_flux (grid(d), l, layer_lapdivu(k)%data(d)%elts, PLUS_DIV)
                   nullify (h_flux)
                end if
             end do
          end do
          layer_flux(S_MASS,:)%bdry_uptodate = .false.
          call update_bdry (layer_flux(S_MASS,:), l, 974, rows=Halo_Rows (2, 1))
          do k = 1, zlevels
             do d = 1, size(grid)
                dscalar => layer_lapdivu(k)%data(d)%elts
                h_flux  => layer_flux(S_MASS,k)%data(d)%elts
                do j = 1, grid(d)%lev(l)%length
                   call compute_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
                end do
                nullify (dscalar, h_flux)
             end do
          end do
          layer_lapdivu%bdry_uptodate = .false.
          call update_bdry (layer_lapdivu, l, 975, rows=ALL_ROWS)
       end do
    end if
  end subroutine laplacian_prepass


  subroutine cal_scalar_trend (q, dq, k, l)
    ! Evaluate scalar trends at level l (the fluxes were exchanged by publish_all_layers)
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k, l

    integer :: d, j, v

    do d = 1, size(grid)
       do v = scalars(1), scalars(2)
          dscalar => dq(v,k)%data(d)%elts
          h_flux  => horiz_flux(v)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             ! The patch nodes and the poles: no trend at the first north/east halo row (computed_runs_mod, zero_unfed_halo)
             call compute_patch_and_pole (scalar_trend, grid(d), grid(d)%lev(l)%elts(j), k)
          end do
          nullify (dscalar, h_flux)
       end do
    end do
    dq(S_MASS:S_TEMP,k)%bdry_uptodate = .false.
  end subroutine cal_scalar_trend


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
          call once_velocity_sweep (grid(d), k, l)
       else
          do j = 1, grid(d)%lev(level_end)%length
             call compute_owned_onescale_to_patch (u_source, grid(d), grid(d)%lev(level_end)%elts(j), k, 0, 0)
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
       call rskip_set (d, level_start) ! the flags are zero at level_end
       do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
          call compute_owned_onescale_to_patch (du_grad, grid(d), p-1, k, 0, 0)
       end do
       rskip_on = .false.
       nullify (mass, temp, mean_m, mean_t, dvelo, exner, bernoulli)
    end do
    dq(S_VELO,k)%bdry_uptodate = .false.
  end subroutine velocity_trend_grad


  subroutine cal_rot_vorticity (l)
    integer, intent(in) :: l
    integer :: d, j

    ! Compute rot(vorticity)
    do d = 1, size(grid)
       vort      => grid(d)%vort%elts
       Laplacian => Laplacian_vector(S_ROTU)%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call compute_owned_onescale_to_patch (cal_Laplacian_rotu, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 0)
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

    ! Copy the child value to the parents that the restriction sets (mask_mod set_restriction)
    if (restricted_node (dom, id_par)) scalar(id_par+1) = scalar(id_chd+1)
  end subroutine scalar_cpt_restr


  subroutine once_velocity_sweep (dom, zlev, l)
    ! Velocity source on the patches of level l: computed where a child patch is missing, and
    ! computed or restricted from the children in a single sweep of each parent patch
    type(Domain), intent(inout) :: dom
    integer, intent(in) :: zlev, l
    integer :: j, p_par
    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)
       if (any(dom%patch%elts(p_par+1)%children == 0)) &
            call compute_owned_onescale_to_patch (u_source, dom, p_par, zlev, 0, 0)
       call apply_interscale_to_patch (u_source_cpt_restr, dom, p_par, zlev, 0, 0)
    end do
  end subroutine once_velocity_sweep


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

    ! Computed at the parent (if it owns a kept edge) where a child half-edge is not kept, restricted below where it is
    if (minval(dom%mask_e%elts(EDGE*id_chd+RT+1:EDGE*id_chd+UP+1)) < ADJZONE .and. kept_owner (dom, id_par)) &
         call u_source (dom, i_par, j_par, zlev, offs_par, dims_par)

    ! Restriction (mask logic): kept child half-edges (ADJZONE) are restricted onto the parent edge
    if (dom%mask_e%elts(EDGE*id_chd+RT+1) >= ADJZONE) &
         dvelo(EDGE*id_par+RT+1) = dvelo(EDGE*id_chd+RT+1) + dvelo(EDGE*idE_chd+RT+1)

    if (dom%mask_e%elts(EDGE*id_chd+DG+1) >= ADJZONE) &
         dvelo(EDGE*id_par+DG+1) = dvelo(EDGE*id_chd+DG+1) + dvelo(EDGE*idNE_chd+DG+1)

    if (dom%mask_e%elts(EDGE*id_chd+UP+1) >= ADJZONE) &
         dvelo(EDGE*id_par+UP+1) = dvelo(EDGE*id_chd+UP+1) + dvelo(EDGE*idN_chd+UP+1)
  end subroutine u_source_cpt_restr


  subroutine cpt_or_restr_flux (dom, l, div_fine, div_sign)
    ! Flux restriction R_F: sets h_flux at the restricted edges of level l (mask_mod) from level l+1, so that the divergence
    ! at level l is the scalar restriction R_p of the divergence at level l+1: div (R_F F) = R_p (div F) at a coarse node
    ! whose edges are all restricted.
    !    R_F F = P(F) + S(F) - C(div F)
    ! P + S are sums of fine fluxes (part_coarse_flux, interp_flux). C moves the divergence of the fine cells that two
    ! coarse cells share into the flux between these two (the overlap area terms of part_coarse_flux, and coarse_flux).
    ! C needs - div F. The model stores both signs: a tendency is - div F (scalar_trend), a divergence or a Laplacian is
    ! + div F (cal_div). So the caller passes the field and says which it is:
    !    div_fine = div_sign * div (h_flux) at level l+1, valid in the halo; div_sign = MINUS_DIV or PLUS_DIV.
    ! With the wrong sign the total is still conserved, but the coarse divergence is no longer the restriction of the fine.
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l
    real(dp),     intent(in), contiguous :: div_fine(:)
    real(dp),     intent(in)    :: div_sign

    type(restriction_plan) :: one_pass
    real(dp), pointer, contiguous :: flux(:) ! h_flux: a pointer not known to be contiguous would be copied at the call

    flux => h_flux
    if (allocated(rhs_plan)) then
       associate(plan => rhs_plan(dom%id+1,l))
         if (.not.allocated(plan%point)) call build_restriction_plan(dom, l, plan)
         call apply_restriction_plan(dom, plan, flux, div_fine, div_sign)
       end associate
    else
       ! Standalone callers have no enclosing fixed-grid lifetime.
       call build_restriction_plan(dom, l, one_pass)
       call apply_restriction_plan(dom, one_pass, flux, div_fine, div_sign)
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
             ! The original traversal excludes child coordinates >= PATCH_SIZE on both axes.
             do j = 0, PATCH_SIZE/2-1
                do i = 0, PATCH_SIZE/2-1
                   parent = EDGE*idx(i+chd_offs(1,c), j+chd_offs(2,c), offs_par, dims_par)+1
                   ! Restriction plan: the parent edges that the restriction sets (mask_mod set_restriction)
                   active = [restricted_edge (dom, parent-1+RT), restricted_edge (dom, parent-1+DG), &
                        restricted_edge (dom, parent-1+UP)]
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
       if (active(e)) call coarse_factors(dom, i, j, e, offs_chd, dims_chd, point%edge(e))
    end do
  end subroutine restriction_indices


  subroutine coarse_factors(dom, i, j, e, offs, dims, edge)
    ! Indices and geometric factors of part_coarse_flux and coarse_flux, from the overlap areas of the fine cells
    type(Domain), intent(in) :: dom
    integer, intent(in) :: i, j, e, offs(N_BDRY+1), dims(2,N_BDRY+1)
    type(restriction_edge), intent(inout) :: edge
    integer  :: id, id_mp, id_pp, id_pm, id_mm
    real(dp) :: area(2), ol_area(4)

    id    = idx (i, j, offs, dims)
    id_mp = edge%stencil(MP+1)
    id_pp = edge%stencil(PP+1)
    id_pm = edge%stencil(PM+1)
    id_mm = edge%stencil(MM+1)

    edge%mz  = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 1 + 1), offs, dims)
    edge%pz  = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 4 + 1), offs, dims)
    edge%mm2 = idx2 (i, j, bfly_no2(:,1,e+1), offs, dims)
    edge%pm2 = idx2 (i, j, bfly_no2(:,2,e+1), offs, dims)
    edge%pp2 = idx2 (i, j, bfly_no2(:,3,e+1), offs, dims)
    edge%mp2 = idx2 (i, j, bfly_no2(:,4,e+1), offs, dims)

    associate (ol => dom%overl_areas%elts, hex => dom%areas%elts)
      area         = ol(id+1)%a(1:2)
      ol_area(1:2) = ol(id+1)%split
      ol_area(3:4) = ol(id+1)%a(3:4) - ol_area(1:2)

      area(1) = area(1) + ol_area(1) + ol_area(4)
      area(2) = area(2) + ol_area(2) + ol_area(3)
      edge%area = area / sum(area)

      edge%ol_area(1) = ol(id_pp+1)%split(1)
      edge%ol_area(2) = ol(id_mm+1)%split(2)
      edge%ol_area(3) = ol(id_mp+1)%a(3) - ol(id_mp+1)%split(1)
      edge%ol_area(4) = ol(id_pm+1)%a(4) - ol(id_pm+1)%split(2)

      edge%ol_flux(1) = ol(id+1)%a(1)*ol(id+1)%a(2)*hex(id+1)%hex_inv &
           + ol(id_mp+1)%a(2)*ol(id_mp+1)%a(3)*hex(id_mp+1)%hex_inv &
           + ol(id_pp+1)%a(1)*ol(id_pp+1)%a(3)*hex(id_pp+1)%hex_inv &
           + ol(id_pm+1)%a(1)*ol(id_pm+1)%a(4)*hex(id_pm+1)%hex_inv &
           + ol(id_mm+1)%a(2)*ol(id_mm+1)%a(4)*hex(id_mm+1)%hex_inv
      edge%ol_flux(2) = ol(id_pp+1)%a(3)*ol(id_pp+1)%a(4)*hex(id_pp+1)%hex_inv * 0.5_dp
      edge%ol_flux(3) = ol(id_pm+1)%a(3)*ol(id_pm+1)%a(4)*hex(id_pm+1)%hex_inv * 0.5_dp
      edge%ol_flux(4) = ol(id_mp+1)%a(3)*ol(id_mp+1)%a(4)*hex(id_mp+1)%hex_inv * 0.5_dp
      edge%ol_flux(5) = ol(id_mm+1)%a(3)*ol(id_mm+1)%a(4)*hex(id_mm+1)%hex_inv * 0.5_dp
    end associate

    ! Beside a pentagon a second neighbour can be a slot that stands for no node: its weight is zero, and its value may be
    ! invalid (HALO RULES 6 (b)). A term of zero weight reads mz or pz instead
    if (edge%ol_flux(2) == 0.0_dp) edge%pp2 = edge%mz
    if (edge%ol_flux(3) == 0.0_dp) edge%pm2 = edge%mz
    if (edge%ol_flux(4) == 0.0_dp) edge%mp2 = edge%pz
    if (edge%ol_flux(5) == 0.0_dp) edge%mm2 = edge%pz
  end subroutine coarse_factors


  subroutine apply_restriction_plan(dom, plan, flux, div_fine, div_sign)
    ! Sets flux (h_flux) at the parent edges of the plan. The order of the operations decides the last bits of the result.
    type(Domain), intent(in) :: dom
    type(restriction_plan), intent(in) :: plan
    real(dp), intent(inout), contiguous :: flux(:)
    real(dp), intent(in), contiguous :: div_fine(:) ! as cpt_or_restr_flux
    real(dp), intent(in) :: div_sign
    integer :: n, e
    real(dp) :: sm_flux(4), p_flux, c_flux

    do n = 1, size(plan%point)
       associate(point => plan%point(n))
         sm_flux = interp_flux(dom, point, flux)
         do e = RT, UP
            if (.not.point%active(e)) cycle
            p_flux = part_coarse_flux(point%edge(e), flux, div_fine, div_sign)
            c_flux = coarse_flux(point%edge(e), div_fine, div_sign)
            flux(point%parent+e) = p_flux + c_flux + sm_flux(e+1) + sm_flux(e+2)
         end do
       end associate
    end do
  end subroutine apply_restriction_plan


  pure function interp_flux(dom, point, flux) result(val)
    type(Domain), intent(in) :: dom
    type(restriction_point), intent(in) :: point
    real(dp), intent(in), contiguous :: flux(:)
    real(dp) :: val(4)

    associate (s => point%edge(RT)%stencil, wgt => dom%R_F_wgt%elts)
      val(1) = - wgt_sum (wgt(point%south2east+1)%enc, flux(s(WPM+1)+1), flux(s(UZM+1)+1), flux(s(VMM+1)+1)) &
           - wgt_sum (wgt(point%southeast+1)%enc, flux(s(VPM+1)+1) - flux(s(UPZ+1)+1), &
           flux(s(WMMM+1)+1) - flux(s(VPMM+1)+1), flux(s(UMZ+1)+1) - flux(s(WMM+1)+1)) ! UPLT S

      val(2) = wgt_sum (wgt(point%center+1)%enc, flux(s(WMP+1)+1), flux(s(UZP+1)+1), flux(s(VPP+1)+1)) &
           + wgt_sum (wgt(point%north+1)%enc, flux(s(VMP+1)+1) - flux(s(UMZ+1)+1), &
           flux(s(WPPP+1)+1) - flux(s(VMPP+1)+1), flux(s(UPZ+1)+1) - flux(s(WPP+1)+1)) ! LORT
    end associate

    associate (s => point%edge(UP)%stencil, wgt => dom%R_F_wgt%elts)
      val(3) = - wgt_sum (wgt(point%east+1)%enc, flux(s(UZM+1)+1), flux(s(VMM+1)+1), flux(s(WPM+1)+1)) &
           - wgt_sum (wgt(point%northeast+1)%enc, flux(s(WMMM+1)+1) - flux(s(VPMM+1)+1), &
           flux(s(UMZ+1)+1) - flux(s(WMM+1)+1), flux(s(VPM+1)+1) - flux(s(UPZ+1)+1)) ! UPLT

      val(4) = wgt_sum (wgt(point%west2+1)%enc, flux(s(UZP+1)+1), flux(s(VPP+1)+1), flux(s(WMP+1)+1)) &
           + wgt_sum (wgt(point%north_west2+1)%enc, flux(s(WPPP+1)+1) - flux(s(VMPP+1)+1), &
           flux(s(UPZ+1)+1) - flux(s(WPP+1)+1), flux(s(VMP+1)+1) - flux(s(UMZ+1)+1)) ! LORT W
    end associate
  end function interp_flux


  pure real(dp) function wgt_sum(wgt, f1, f2, f3)
    real(dp), intent(in) :: wgt(3), f1, f2, f3

    wgt_sum = f1*wgt(1) + f2*wgt(2) + f3*wgt(3)
  end function wgt_sum


  pure function part_coarse_flux(edge, flux, div_fine, div_sign) result(val)
    type(restriction_edge), intent(in) :: edge
    real(dp), intent(in), contiguous :: flux(:), div_fine(:) ! as cpt_or_restr_flux
    real(dp), intent(in) :: div_sign
    real(dp) :: val, ol_area(4)

    ol_area = - div_sign * edge%ol_area ! C needs - div F

    ! 0 + ...: a zero sum has the sign +, which makes every zero of the restricted flux + 0
    associate (s => edge%stencil, area => edge%area)
      val = (0.0_dp + flux(s(UPZ+1)+1)*area(1) + flux(s(UMZ+1)+1)*area(2)) &
           - (flux(s(VMM+1)+1) + flux(s(WMP+1)+1))*area(2) - (flux(s(WPM+1)+1) + flux(s(VPP+1)+1))*area(1) &
           + ol_area(3) * div_fine(s(MP+1)+1) - ol_area(4) * div_fine(s(PM+1)+1) &
           - ol_area(1) * div_fine(s(PP+1)+1) + ol_area(2) * div_fine(s(MM+1)+1)
    end associate
  end function part_coarse_flux


  pure function coarse_flux(edge, div_fine, div_sign) result(val)
    type(restriction_edge), intent(in) :: edge
    real(dp), intent(in), contiguous :: div_fine(:) ! as cpt_or_restr_flux
    real(dp), intent(in) :: div_sign
    real(dp) :: val, div_mz, div_pz

    div_mz = div_fine(edge%mz+1)
    div_pz = div_fine(edge%pz+1)
    val = edge%ol_flux(1) * (div_pz - div_mz) &
         + edge%ol_flux(2) * (div_fine(edge%pp2+1) - div_mz) &
         + edge%ol_flux(3) * (div_fine(edge%pm2+1) - div_mz) &
         + edge%ol_flux(4) * (div_pz - div_fine(edge%mp2+1)) &
         + edge%ol_flux(5) * (div_pz - div_fine(edge%mm2+1))
    val = - div_sign * val ! C needs - div F
  end function coarse_flux


  subroutine cal_divu_ml (q)
    ! Returns flux divergence of velocity in divF using solution q, stored in dom%divu
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q
    
    integer :: d, j, l
    type(Float_Field), target, save :: divu_f ! dom%divu as a field, so it can be exchanged

    allocate (divu_f%data(size(grid)))
    divu_f%pos = AT_NODE
    do d = 1, size(grid)
       call swap_array (divu_f%data(d), grid(d)%divu)
    end do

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
             call cpt_or_restr_flux (grid(d), l, divu_f%data(d)%elts, PLUS_DIV)
          end if
          nullify (h_flux)
       end do
       horiz_flux(S_MASS)%bdry_uptodate = .false.
       call update_bdry (horiz_flux(S_MASS), l, 977)

       ! Calculate divergence of velocity flux
       do d = 1, size(grid)
          dscalar => divu_f%data(d)%elts
          h_flux  => horiz_flux(S_MASS)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call compute_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
          end do
          nullify (dscalar, h_flux)
       end do
       ! cal_div fills only interior nodes and the first north/east halo row at Domain sides, but the flux
       ! restriction of the next coarser level reads this level's divergence at a +-2 child stencil, i.e. in
       ! Domain halos: exchange so every halo holds the owner's value whatever the Domain layout
       divu_f%bdry_uptodate = .false.
       call update_bdry (divu_f, l, 981)
    end do

    do d = 1, size(grid)
       call swap_array (divu_f%data(d), grid(d)%divu)
    end do
    deallocate (divu_f%data)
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


  subroutine rskip_set (d, l)
    ! Skip the restriction-covered coarse nodes of Domain d in the next kernel calls at level l < level_end
    integer, intent(in) :: d, l

    rskip    => rflags(d)%f
    rskip_on = l < level_end
  end subroutine rskip_set


  subroutine build_rskip
    ! Mark the restriction-covered coarse nodes (ops_mod, RESTRICTION-COVERED COARSE WORK) of every Domain, at the levels
    ! level_start..level_end-1, from the masks of this trend evaluation. Each mark repeats the gate of the restriction or of
    ! the kernel it stands for, through the same traversal:
    !   B_A  the R_F edges: build_restriction_plan (the restricted parent edges of a child patch)
    !   B_NR the nodes cpt_or_restr_scalar sets: scalar_cpt_restr through apply_interscale_to_patch3 (0, 1)
    !   B_V  the parent edges restrict_velocity_trend sets: du_restr through apply_interscale_d (0, 0)
    !   B_S  the nodes where velocity_trend_source calls u_source: once_velocity_sweep and u_source_cpt_restr
    !   B_QN the nodes whose qe a u_source reads: Qperp at node (i,j) reads the qe of the edges owned by (i+-1, j+-1)
    integer :: c, d, e, i, j, jp, l, n, id, p_chd, p_par
    integer :: offs_par(N_BDRY+1), dims_par(2,N_BDRY+1)

    if (allocated (rflags)) then
       if (size (rflags) /= size (grid)) deallocate (rflags)
    end if
    if (.not. allocated (rflags)) allocate (rflags(size(grid)))

    do d = 1, size(grid)
       n = grid(d)%node%length
       if (allocated (rflags(d)%f)) then
          if (size (rflags(d)%f) < n) deallocate (rflags(d)%f)
       end if
       if (.not. allocated (rflags(d)%f)) allocate (rflags(d)%f(n))
       rflags(d)%f = 0
       fl => rflags(d)%f

       do l = level_start, level_end-1
          do jp = 1, grid(d)%lev(l)%length
             p_par = grid(d)%lev(l)%elts(jp)
             call get_offs_Domain (grid(d), p_par, offs_par, dims_par)
             do c = 1, N_CHDRN
                p_chd = grid(d)%patch%elts(p_par+1)%children(c)
                if (p_chd <= 0) cycle
                do j = 0, PATCH_SIZE/2-1
                   do i = 0, PATCH_SIZE/2-1
                      id = idx (i+chd_offs(1,c), j+chd_offs(2,c), offs_par, dims_par)
                      do e = RT, UP
                         if (restricted_edge (grid(d), EDGE*id+e)) fl(id+1) = ibset (fl(id+1), B_A+e)
                      end do
                   end do
                end do
                call apply_interscale_to_patch3 (mark_nr, grid(d), p_par, c, z_null, 0, 1)
             end do
             call apply_interscale_to_patch (mark_vs, grid(d), p_par, z_null, 0, 0)
             if (any (grid(d)%patch%elts(p_par+1)%children == 0)) &
                  call compute_owned_onescale_to_patch (mark_s, grid(d), p_par, z_null, 0, 0)
          end do
          do jp = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (mark_qn, grid(d), grid(d)%lev(l)%elts(jp), z_null, 0, 0)
          end do
          do jp = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (mark_skip, grid(d), grid(d)%lev(l)%elts(jp), z_null, 0, 0)
          end do
       end do
       nullify (fl)
    end do
  end subroutine build_rskip


  subroutine mark_nr (dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! B_NR: the gate of scalar_cpt_restr
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_chd, i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    integer :: id_par

    id_par = idx (i_par, j_par, offs_par, dims_par)
    if (restricted_node (dom, id_par)) fl(id_par+1) = ibset (fl(id_par+1), B_NR)
  end subroutine mark_nr


  subroutine mark_vs (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! B_S: the gate of u_source in u_source_cpt_restr; B_V: the gate of du_restr
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    integer :: e, id_par, id_chd

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    if (minval (dom%mask_e%elts(EDGE*id_chd+RT+1:EDGE*id_chd+UP+1)) < ADJZONE .and. kept_owner (dom, id_par)) &
         fl(id_par+1) = ibset (fl(id_par+1), B_S)
    do e = RT, UP
       if (dom%mask_e%elts(EDGE*id_chd+e+1) >= ADJZONE) fl(id_par+1) = ibset (fl(id_par+1), B_V+e)
    end do
  end subroutine mark_vs


  subroutine mark_s (dom, i, j, zlev, offs, dims)
    ! B_S: u_source on a whole patch with a missing child (once_velocity_sweep)
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    integer :: id

    id = idx (i, j, offs, dims)
    if (kept_owner (dom, id)) fl(id+1) = ibset (fl(id+1), B_S)
  end subroutine mark_s


  subroutine mark_qn (dom, i, j, zlev, offs, dims)
    ! B_QN: Qperp at a B_S node (i,j) reads the qe of the edges owned by the nodes (i+-1, j+-1)
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    integer :: di, dj, id

    if (.not. btest (fl(idx (i, j, offs, dims)+1), B_S)) return
    do dj = -1, 1
       do di = -1, 1
          id = idx (i+di, j+dj, offs, dims)
          fl(id+1) = ibset (fl(id+1), B_QN)
       end do
    end do
  end subroutine mark_qn


  subroutine mark_skip (dom, i, j, zlev, offs, dims)
    ! The RSKIP_* bits of an owned node from its marks
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    integer :: id, f
    logical :: a3

    id = idx (i, j, offs, dims)
    f  = fl(id+1)
    a3 = btest (f, B_A+RT) .and. btest (f, B_A+DG) .and. btest (f, B_A+UP)
    if (a3) f = ibset (f, RSKIP_FLUX)
    if (a3 .and. btest (f, B_NR) .and. .not. btest (f, B_QN)) f = ibset (f, RSKIP_STEP1)
    if (btest (f, B_V+RT) .and. btest (f, B_V+DG) .and. btest (f, B_V+UP)) f = ibset (f, RSKIP_GRAD)
    fl(id+1) = f
  end subroutine mark_skip

end module multi_level_mod

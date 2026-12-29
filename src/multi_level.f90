module multi_level_mod
  ! Trends of the prognostic variables on the adaptive grid: of the dynamics (trend_ml) and of horizontal diffusion alone
  ! (trend_diffusion, for the split step). The flux restriction is in flux_restriction_mod and
  ! horizontal diffusion in horiz_diffusion_mod.
  use kind_mod,   only : dp
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL
  use shared_mod, only : N_VARIABLE, zlevels, N_BDRY, N_CHDRN, ADJZONE, EDGE, IJPLUS, level_end, level_start, NONE, RT, DG, &
       UP, z_null, S_MASS, S_TEMP, S_VELO, diffusion_scheme, Laplace_rotu, Laplace_sclr, AT_NODE, scalars

  use comm_mpi_mod,         only : ALL_ROWS, Halo_Rows, TREND_ROWS, update_bdry, update_bdry__start, update_bdry__finish
  use computed_runs_mod,    only : zero_unfed_halo
  use diagnostics_mod,      only : cal_surf_press, integrate_pressure_up
  use domain_ops_mod,       only : apply_interscale_to_patch, apply_interscale_to_patch3, apply_to_penta_d, apply_interscale_d, &
       compute_onescale_to_patch, compute_owned_onescale_to_patch, kept_owner, compute_patch_and_pole
  use flux_restriction_mod, only : cpt_or_restr_flux, end_flux_restriction, MINUS_DIV, rskip_set, start_flux_restriction
  use horiz_diffusion_mod,  only : cal_rot_rot_vorticity, cal_rot_vorticity, cal_vorticity, diffuse, fit_diffusion_scratch, &
       free_diffusion_scratch, laplacian_prepass, layer_lap, layer_rotu, nu_trend, set_divu, set_nu_trend, &
       swap_diffusion_layer, velo_diffusion
  use init_mod,             only : u_source
  use mask_mod,             only : restricted_node
  use ops_mod,              only : du_grad, du_source, post_step1, Qperp, rskip, RSKIP_GRAD, rskip_on, scalar_trend, step1
  use patch_mod,            only : PATCH_SIZE
  use utils_mod,            only : fit_scratch, swap_array
  use zero_poison_mod,      only : poison_trend

  use dyn_arrays, only : Float_Array
  use domain_mod, only : Domain, Float_Field, grid, bernoulli, exner, exner_fun, ke, qe, mean_m, mean_t, sol_mean, &
       horiz_flux, h_mflux, h_flux, divu, dvelo, mass, temp, velo, scalar, vort, dscalar, idx

  implicit none

  private
  public :: free_layer_scratch, restrict_edge_field, trend_diffusion, trend_ml

  ! Per-layer storage for the layer-batched RHS (that of the diffusion fields is in horiz_diffusion_mod)
  type(Float_Field), allocatable, target :: layer_flux(:,:), layer_bern(:), layer_ke(:), layer_vort(:), layer_qe(:)

  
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

    diffuse = trim (diffusion_scheme) == "dynamics" ! else the split step applies it
    call set_nu_trend ! the viscosities of this evaluation

    ! Compute surface pressure on all grids
    call cal_surf_press (q(1:N_VARIABLE,1:zlevels))

    ! Topology and restriction masks are fixed throughout this RHS evaluation.
    call start_flux_restriction

    ! Divergence and Laplacians of every layer, then the trends of every layer level by level,
    ! from fine to coarse. Each layer keeps its own arithmetic, in its own order; the boundary
    ! exchanges are made for all layers at once.
    call fit_layer_scratch
    if (diffuse) then
       call laplacian_prepass (q, layer_flux)
    else
       call fit_diffusion_scratch ! swap_context swaps it in
    end if
    call layered_trend (q, dq)

    call end_flux_restriction
    dq%bdry_uptodate = .false.
  end subroutine trend_ml


  subroutine trend_diffusion (q, dq)
    ! Trends of horizontal diffusion alone (horiz_diffusion_mod), with the operators, the restriction (R_F of the scalar
    ! fluxes, R_u of the velocity trend) and the viscosities that trend_ml has with diffusion_scheme "dynamics"
    implicit none

    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)

    call update_bdry (q, NONE, 985, rows=[TREND_ROWS])

    call poison_trend (dq)
    call zero_unfed_halo (dq)

    diffuse = .true.
    call set_nu_trend
    call start_flux_restriction
    call fit_layer_scratch
    call laplacian_prepass (q, layer_flux)
    if (Laplace_sclr == 2) then
       call scalar_diffusion_trend (layer_lap, dq)
    else
       call scalar_diffusion_trend (q(scalars(1):scalars(2),:), dq)
    end if
    call velocity_diffusion_trend (q, dq)
    call end_flux_restriction
    dq%bdry_uptodate = .false.
  end subroutine trend_diffusion


  subroutine scalar_diffusion_trend (s, dq)
    ! dq = (-1)^L nu (-div (grad s)): s is the scalar itself (L = Laplace_sclr = 1) or its Laplacian (L = 2). nu is the same at
    ! every node of a layer, so it multiplies the trend at the end
    type(Float_Field), target, intent(in)    :: s(scalars(1):,1:)
    type(Float_Field), target, intent(inout) :: dq(1:N_VARIABLE,1:zlevels)
    integer  :: d, j, k, l, v
    real(dp) :: nu

    if (Laplace_sclr /= 0) then
       do l = level_end, level_start, -1
          do k = 1, zlevels
             do d = 1, size(grid)
                do v = scalars(1), scalars(2)
                   scalar => s(v,k)%data(d)%elts
                   h_flux => layer_flux(v,k)%data(d)%elts
                   call rskip_set (d, l)
                   do j = 1, grid(d)%lev(l)%length
                      call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
                   end do
                   rskip_on = .false.
                   if (l < level_end) call cpt_or_restr_flux (grid(d), l, dq(v,k)%data(d)%elts, MINUS_DIV)
                   nullify (scalar, h_flux)
                end do
             end do
          end do
          layer_flux%bdry_uptodate = .false.
          call update_bdry (layer_flux, l, 986, rows=[Halo_Rows (2, 1)])
          call zero_degenerate_fluxes (l)
          do k = 1, zlevels
             do d = 1, size(grid)
                do v = scalars(1), scalars(2)
                   dscalar => dq(v,k)%data(d)%elts
                   h_flux  => layer_flux(v,k)%data(d)%elts
                   do j = 1, grid(d)%lev(l)%length
                      call compute_patch_and_pole (scalar_trend, grid(d), grid(d)%lev(l)%elts(j), k)
                   end do
                   nullify (dscalar, h_flux)
                end do
             end do
          end do
          dq(scalars(1):scalars(2),:)%bdry_uptodate = .false.
          if (l > level_start) call update_bdry (dq(scalars(1):scalars(2),:), l, 987, rows=[ALL_ROWS])
       end do
    end if

    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          nu = 0.0_dp; if (Laplace_sclr /= 0) nu = (-1)**Laplace_sclr * nu_trend(v,k)
          do d = 1, size(grid)
             if (Laplace_sclr /= 0) then
                dq(v,k)%data(d)%elts = nu * dq(v,k)%data(d)%elts
             else
                dq(v,k)%data(d)%elts = 0.0_dp
             end if
          end do
       end do
    end do
  end subroutine scalar_diffusion_trend


  subroutine velocity_diffusion_trend (q, dq)
    ! Diffusion of div u and rot u (velo_diffusion), and - Qperp of the diffusive mass flux, which scalar_diffusion_trend left
    ! in layer_flux at every level: the dynamics has it because the mass flux of its Qperp includes the diffusive flux, and
    ! without it the diffusion of mass would change the potential vorticity. Then R_u of the finer level where it is kept
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer :: d, k, l, p

    ! rot(vorticity): no level reads another's, so one exchange serves all levels
    if (Laplace_rotu == 2) then
       do k = 1, zlevels
          call swap_diffusion_layer (k)
          do l = level_end, level_start, -1
             call cal_vorticities (q, k, l)
             call cal_rot_vorticity (l)
          end do
          call swap_diffusion_layer (k)
       end do
       layer_rotu%bdry_uptodate = .false.
       call update_bdry (layer_rotu, NONE, 988, rows=Halo_Rows (1, 1))
    end if

    do k = 1, zlevels
       call swap_diffusion_layer (k)
       do l = level_end, level_start, -1
          if (Laplace_rotu == 2) then
             call cal_rot_rot_vorticity (l)
          else
             call cal_vorticities (q, k, l)
          end if
       end do
       do d = 1, size(grid)
          dvelo   => dq(S_VELO,k)%data(d)%elts
          h_mflux => layer_flux(S_MASS,k)%data(d)%elts
          qe      => layer_qe(k)%data(d)%elts
          vort    => grid(d)%vort%elts
          call set_divu (d)
          call rskip_set (d, level_start) ! the flags are zero at level_end
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_owned_onescale_to_patch (du_diffusion, grid(d), p-1, k, 0, 0)
          end do
          rskip_on = .false.
          nullify (divu, dvelo, h_mflux, qe, vort)
       end do
       call swap_diffusion_layer (k)
    end do
    call restrict_velocity_trend (dq)
  end subroutine velocity_diffusion_trend


  subroutine du_diffusion (dom, i, j, zlev, offs, dims)
    ! Velocity trend of horizontal diffusion at the edges of a node that owns a kept edge
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id
    real(dp) :: nu

    id = idx (i, j, offs, dims)
    if (.not. kept_owner (dom, id)) return ! KEPT EDGES
    if (rskip_on) then
       if (btest (rskip(id+1), RSKIP_GRAD)) return ! restrict_velocity_trend sets the trend (ops_mod)
    end if

    dvelo(EDGE*id+RT+1:EDGE*id+UP+1) = velo_diffusion (dom, i, j, zlev, offs, dims)
    if (Laplace_sclr /= 0) then
       nu = (-1)**Laplace_sclr * nu_trend(S_MASS,zlev)
       dvelo(EDGE*id+RT+1:EDGE*id+UP+1) = dvelo(EDGE*id+RT+1:EDGE*id+UP+1) &
            - nu * Qperp (dom, i, j, z_null, offs, dims) / dom%len%elts(EDGE*id+RT+1:EDGE*id+UP+1)
    end if
  end subroutine du_diffusion


  subroutine cal_vorticities (q, k, l)
    ! Vorticity (grid%vort) and potential vorticity (layer_qe) of layer k at level l, as the dynamics computes them
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    integer,                   intent(in)    :: k, l
    integer :: d, j

    if (Laplace_sclr == 0) then ! no diffusive mass flux
       if (Laplace_rotu /= 0) call cal_vorticity (q(S_VELO,k), l)
       return
    end if

    do d = 1, size(grid)
       mass   => q(S_MASS,k)%data(d)%elts
       mean_m => sol_mean(S_MASS,k)%data(d)%elts
       velo   => q(S_VELO,k)%data(d)%elts
       qe     => layer_qe(k)%data(d)%elts
       vort   => grid(d)%vort%elts
       call rskip_set (d, l)
       do j = 1, grid(d)%lev(l)%length
          call step1 (q=q, dom=grid(d), p=grid(d)%lev(l)%elts(j), zlev=k, itype=9)
       end do
       rskip_on = .false.
       call apply_to_penta_d (post_step1, grid(d), l, z_null)
       nullify (mass, mean_m, velo, qe, vort)
    end do
  end subroutine cal_vorticities


  subroutine layered_trend (q, dq)
    ! Trends on all scales, from fine to coarse, with every layer processed at each level. Each
    ! layer keeps its own scratch (swapped in around each use), so its arithmetic and its order
    ! do not depend on the other layers. Each level exchanges the fluxes and rot(vorticity) of
    ! all layers in one round, and the scalar trends of all layers in another.
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels), dq(1:N_VARIABLE,1:zlevels)
    integer :: k, l

    do l = level_end, level_start, -1
       if (l < level_end) call update_bdry__finish (dq(scalars(1):scalars(2),:), l+1)
       do k = 1, zlevels
          call swap_context (k)
          call basic_compute (q, dq, k, l)
          if (diffuse .and. Laplace_rotu == 2) call cal_rot_vorticity (l)
          call swap_context (k)
       end do
       call publish_all_layers (l)
       do k = 1, zlevels
          call swap_context (k)
          if (diffuse .and. Laplace_rotu == 2) call cal_rot_rot_vorticity (l)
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
    logical :: rotu

    rotu = diffuse .and. Laplace_rotu == 2
    nflux = scalars(2) - scalars(1) + 1
    n = nflux; if (rotu) n = nflux + 1
    allocate (pub(n,zlevels))
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          pub(v-scalars(1)+1,k)%pos = layer_flux(v,k)%pos
          call move_alloc (layer_flux(v,k)%data, pub(v-scalars(1)+1,k)%data)
       end do
       if (rotu) then
          pub(n,k)%pos = layer_rotu(k)%pos
          call move_alloc (layer_rotu(k)%data, pub(n,k)%data)
       end if
    end do
    pub%bdry_uptodate = .false.

    allocate (rows(n))
    rows          = Halo_Rows (1, 1) ! rot(vorticity)
    rows(1:nflux) = Halo_Rows (2, 1) ! the fluxes
    call update_bdry (pub, l, 968, rows=rows)

    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          call move_alloc (pub(v-scalars(1)+1,k)%data, layer_flux(v,k)%data)
       end do
       if (rotu) call move_alloc (pub(n,k)%data, layer_rotu(k)%data)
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
    call free_diffusion_scratch
    if (allocated (layer_flux)) deallocate (layer_flux)
    if (allocated (layer_bern)) deallocate (layer_bern)
    if (allocated (layer_ke))   deallocate (layer_ke)
    if (allocated (layer_vort)) deallocate (layer_vort)
    if (allocated (layer_qe))   deallocate (layer_qe)
  end subroutine free_layer_scratch


  subroutine fit_layer_scratch
    ! Storage of the trend fields of every layer for the present grid
    integer :: d, k, v
    type(Float_Array), allocatable :: t_bern(:), t_ke(:), t_vort(:), t_qe(:)

    if (.not. allocated(layer_flux)) &
         allocate (layer_flux(scalars(1):scalars(2),zlevels), layer_bern(zlevels), layer_ke(zlevels), layer_vort(zlevels), &
         layer_qe(zlevels))
    allocate (t_bern(size(grid)), t_ke(size(grid)), t_vort(size(grid)), t_qe(size(grid)))
    do d = 1, size(grid)
       allocate (t_bern(d)%elts(size(grid(d)%bernoulli%elts))); t_bern(d)%length = grid(d)%bernoulli%length
       allocate (t_ke(d)%elts(size(grid(d)%ke%elts)));          t_ke(d)%length   = grid(d)%ke%length
       allocate (t_vort(d)%elts(size(grid(d)%vort%elts)));      t_vort(d)%length = grid(d)%vort%length
       allocate (t_qe(d)%elts(size(grid(d)%qe%elts)));          t_qe(d)%length   = grid(d)%qe%length
    end do
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          call fit_scratch (layer_flux(v,k), horiz_flux(v)%data, horiz_flux(v)%pos)
       end do
       call fit_scratch (layer_bern(k), t_bern, AT_NODE)
       call fit_scratch (layer_ke(k),   t_ke,   AT_NODE)
       call fit_scratch (layer_vort(k), t_vort, AT_NODE)
       call fit_scratch (layer_qe(k),   t_qe,   AT_NODE)
    end do
  end subroutine fit_layer_scratch


  subroutine swap_context (k)
    ! Exchange the shared per-layer fields with layer k's storage; a second call restores them
    integer, intent(in) :: k
    integer :: d, v

    call swap_diffusion_layer (k)
    do d = 1, size(grid)
       do v = scalars(1), scalars(2)
          call swap_array (horiz_flux(v)%data(d), layer_flux(v,k)%data(d))
       end do
       call swap_array (grid(d)%bernoulli, layer_bern(k)%data(d))
       call swap_array (grid(d)%ke,        layer_ke(k)%data(d))
       call swap_array (grid(d)%vort,      layer_vort(k)%data(d))
       call swap_array (grid(d)%qe,        layer_qe(k)%data(d))
    end do
    horiz_flux%bdry_uptodate = .false.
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
       call set_divu (d)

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

end module multi_level_mod

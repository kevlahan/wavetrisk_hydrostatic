module horiz_diffusion_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Provides horizontal diffusion of the scalars (mass and temp variables), of the divergent part of velocity (div u) and
  !   of its rotational part (rot u). The order of each is set by Laplace_sclr, Laplace_divu and Laplace_rotu:
  !          0 = none, 1 = Laplacian diffusion, 2 = iterated Laplacian hyperdiffusion.
  !
  !   The viscosities (nu_scale) follow the time step: the diffusion numbers C_visc of one step are set by the test case.
  !
  !   Diffusion is explicit. diffusion_scheme (shared_mod) says where it is applied:
  !          "dynamics"              in the trend that trend_ml (multi_level_mod) computes at each Runge-Kutta stage
  !          "split_step"            one forward Euler step per time step (time_integr_mod, horiz_diffusion_step), with the
  !                                  trend of diffusion alone (multi_level_mod, trend_diffusion)
  !          set_nu_trend            the viscosities of this evaluation
  !          laplacian_prepass       div u, and the Laplacians of the scalars and of div u, on all levels and layers
  !          rotational_diffusion    the trend of the diffusion of rot u, on all levels and layers
  !          scalar_diffusion_flux, velo_diffusion
  !                                  the diffusive flux and velocity trend at a node, from these fields
  !
  !   User must set the following procedure pointers in test_case_mod.f90 (called by the kernels of ops_mod):
  !          physics_scalar_flux     additional scalar flux:     => scalar_diffusion_flux for horizontal diffusion
  !          physics_velo_source     additional velocity source: => velo_diffusion, or a function that calls it
  !   scalar_diffusion_flux and velo_diffusion return zero in the trend of the dynamics with "split_step" (diffuse = .false.),
  !   so the test case sets the same pointers for both schemes.
  !
  !   ROT U. The viscous operator is the one of the energy that rot u loses on the adaptive grid: each triangle (each edge of
  !   the first curl, for the iterated Laplacian) counts at its own level only, the finest at which it is resolved, as in the norm
  !   of velo_projection_mod. The trend is the projection of this operator on the velocities that the kept wavelets represent.
  !   So diffusion never adds energy, whatever the grid, and it is that of the uniform grid wherever that is resolved.
  !
  !   Every layer has its own storage for the diffusion fields, swapped into the shared fields (Laplacian_scalar,
  !   Laplacian_vector, dom%divu) while the trend works on that layer (swap_diffusion_layer).
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,   only : dp
  use shared_mod, only : C_visc, EDGE, N_BDRY, N_VARIABLE, LORT, UPLT, TRIAG, RT, DG, UP, NONE, AT_NODE, &
       S_MASS, S_TEMP, S_VELO, S_DIVU, S_ROTU, Laplace_divu, Laplace_rotu, Laplace_sclr, MIN_LEVEL_PATCH, &
       dt, dx_avg, level_end, level_start, max_level, r_dif, scalars, z_null, zlevels

  use comm_mpi_mod,         only : add_halo, ALL_ROWS, Halo_Rows, update_bdry
  use diagnostics_mod,      only : cal_div, post_vort
  use domain_ops_mod,       only : apply_to_penta_d, compute_onescale_to_patch, compute_owned_onescale_to_patch
  use flux_restriction_mod, only : cpt_or_restr_flux, PLUS_DIV, rskip_set
  use ops_mod,              only : rskip_on, step1
  use utils_mod,            only : fit_scratch, swap_array
  use velo_projection_mod,  only : own_triangle, project_velo, rotu_weight

  use dyn_arrays, only : Float_Array
  use domain_mod, only : Domain, Float_Field, grid, divu, dscalar, h_flux, horiz_flux, Laplacian, Laplacian_scalar, &
       Laplacian_vector, scalar, velo, vort, idx

  implicit none

  private
  public :: cal_divu_ml, cal_vorticity, fit_diffusion_scratch, free_diffusion_scratch, laplacian_prepass, layer_lap
  public :: diffuse, nu_scale, nu_trend, rotational_diffusion, scalar_diffusion_flux, set_divu, set_nu_trend, swap_diffusion_layer
  public :: velo_diffusion

  ! nu_scale (type, zlev) of every type (S_MASS, S_TEMP, S_DIVU, S_ROTU) and layer, for the kernels of the trend: it is the
  ! same at every node. set_nu_trend sets it at the start of each trend evaluation (multi_level_mod, trend_ml), so it
  ! always belongs to the present dt
  real(dp), allocatable :: nu_trend(:,:) ! (type, layer)

  ! Whether scalar_diffusion_flux and velo_diffusion apply diffusion in the present trend evaluation (trend_ml, trend_diffusion)
  logical :: diffuse = .true.

  ! Per-layer storage: Laplacian of the scalars, Laplacian of div u, div u, trend of the diffusion of rot u
  type(Float_Field), allocatable, target :: layer_lap(:,:), layer_lapdivu(:), layer_divu(:), layer_rotu(:)

  ! cal_curl: the weights of the edges and the factor of the result
  real(dp), pointer :: weight(:)
  real(dp)          :: factor


contains


  function nu_scale (type, zlev, dx_loc) result(val)
    ! Viscosity for diffusion on hexagonal C-grids
    ! include dom, id for scale-aware viscosity
    ! (conservative Gershgorin estimate to be consisistent with pentagons and irregular grid
    ! uses 1/8 factor instead of 1/6 for regular hexagonal grid)
    ! C_visc is relative to r_dif, the stability limit of the scheme that applies diffusion: 2 for "split_step"
    implicit none
    integer,  intent(in)           :: type, zlev
    real(dp), intent(in), optional :: dx_loc
    real(dp)                       :: val

    real(dp) :: dx

    ! Correction factors for irregular grid
    ! (determined by experiment to satisfy local stability on adaptive grids)
    real(dp), parameter :: rho_sclr = 1.10_dp
    real(dp), parameter :: rho_divu = 1.10_dp 
    real(dp), parameter :: rho_rotu = 1.65_dp 

    if (present(dx_loc)) then
       dx = dx_loc
    else
       dx = dx_avg(max_level)
    end if
    
    select case (type)
    case (S_MASS)
       val = C_visc(S_MASS,zlev) * r_dif/dt * (dx**2/8  / rho_sclr)**Laplace_sclr
    case (S_TEMP)
       val = C_visc(S_TEMP,zlev) * r_dif/dt * (dx**2/8  / rho_sclr)**Laplace_sclr
    case (S_DIVU)
       val = C_visc(S_DIVU,zlev) * r_dif/dt * (dx**2/8  / rho_divu)**Laplace_divu
    case (S_ROTU)
       val = C_visc(S_ROTU,zlev) * r_dif/dt * (dx**2/24 / rho_rotu)**Laplace_rotu
    case default
       val = 0.0_dp
    end select
  end function nu_scale


  subroutine set_nu_trend
    ! Sets nu_trend, the viscosities that the kernels of the trend use
    implicit none
    integer :: k, type

    if (.not. allocated (nu_trend)) allocate (nu_trend(size (C_visc,1),zlevels))
    do k = 1, zlevels
       do type = 1, size (C_visc,1)
          nu_trend(type,k) = nu_scale (type, k)
       end do
    end do
  end subroutine set_nu_trend


  function scalar_diffusion_flux (q, dom, id, idE, idNE, idN, v, zlev, type) result(flux)
    ! Scalar diffusion flux. Its interface is that of physics_scalar_flux, which can point to it directly (a function in
    ! between would copy the result once more)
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
    
    if (diffuse .and. Laplace_sclr /= 0) then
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
  end function scalar_diffusion_flux


  function velo_diffusion (dom, i, j, zlev, offs, dims) result(source)
    ! Horizontal diffusion of velocity at the three edges of a node: the gradient of div u (or of its Laplacian), and the trend
    ! of the diffusion of rot u (rotational_diffusion). Its interface is that of physics_velo_source
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: source(EDGE)

    integer :: id, idE, idN, idNE

    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    source = 0.0_dp
    if (.not. diffuse) return

    if (Laplace_divu /= 0) source = (-1)**(Laplace_divu-1) * nu_trend(S_DIVU,zlev) * grad_divu ()
    if (Laplace_rotu /= 0) source = source + Laplacian_vector(S_ROTU)%data(dom%id+1)%elts(EDGE*id+RT+1:EDGE*id+UP+1)

  contains

    function grad_divu () result(val)
      implicit none
      real(dp) :: val(EDGE)

      val(RT+1) = (divu(idE+1) - divu(id  +1)) / dom%len%elts(EDGE*id+RT+1)
      val(DG+1) = (divu(id +1) - divu(idNE+1)) / dom%len%elts(EDGE*id+DG+1)
      val(UP+1) = (divu(idN+1) - divu(id  +1)) / dom%len%elts(EDGE*id+UP+1)
    end function grad_divu
  end function velo_diffusion


  subroutine laplacian_prepass (q, flux)
    ! Divergence of velocity (Laplace_divu /= 0), Laplacian of the scalars (Laplace_sclr == 2) and
    ! Laplacian of the divergence (Laplace_divu == 2) for all layers. Each chain keeps its per-layer
    ! order of operations and storage; only the exchanges are batched. Between start_flux_restriction and
    ! end_flux_restriction only (it uses the marks). flux is work space of the caller: horiz_flux of every layer
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    type(Float_Field), target, intent(inout) :: flux(scalars(1):,1:)
    integer :: d, j, k, l, v

    call fit_diffusion_scratch

    ! Divergence of velocity
    if (Laplace_divu /= 0) then
       do l = level_end, level_start, -1
          do k = 1, zlevels
             do d = 1, size(grid)
                h_flux => flux(S_MASS,k)%data(d)%elts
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
          flux(S_MASS,:)%bdry_uptodate = .false.
          call update_bdry (flux(S_MASS,:), l, 977, rows=Halo_Rows (2, 1))
          do k = 1, zlevels
             do d = 1, size(grid)
                dscalar => layer_divu(k)%data(d)%elts
                h_flux  => flux(S_MASS,k)%data(d)%elts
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
                   h_flux => flux(v,k)%data(d)%elts
                   call rskip_set (d, l)
                   do j = 1, grid(d)%lev(l)%length
                      call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
                   end do
                   rskip_on = .false.
                   nullify (scalar, h_flux)
                end do
                if (l < level_end) then
                   do v = scalars(1), scalars(2)
                      h_flux => flux(v,k)%data(d)%elts
                      call cpt_or_restr_flux (grid(d), l, layer_lap(v,k)%data(d)%elts, PLUS_DIV)
                      nullify (h_flux)
                   end do
                end if
             end do
          end do
          flux%bdry_uptodate = .false.
          call update_bdry (flux, l, 971, rows=[Halo_Rows (2, 1)])
          do k = 1, zlevels
             do d = 1, size(grid)
                do v = scalars(1), scalars(2)
                   dscalar => layer_lap(v,k)%data(d)%elts
                   h_flux  => flux(v,k)%data(d)%elts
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
                h_flux => flux(S_MASS,k)%data(d)%elts
                call rskip_set (d, l)
                do j = 1, grid(d)%lev(l)%length
                   call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
                end do
                rskip_on = .false.
                nullify (scalar, h_flux)
                if (l < level_end) then
                   h_flux => flux(S_MASS,k)%data(d)%elts
                   call cpt_or_restr_flux (grid(d), l, layer_lapdivu(k)%data(d)%elts, PLUS_DIV)
                   nullify (h_flux)
                end if
             end do
          end do
          flux(S_MASS,:)%bdry_uptodate = .false.
          call update_bdry (flux(S_MASS,:), l, 974, rows=Halo_Rows (2, 1))
          do k = 1, zlevels
             do d = 1, size(grid)
                dscalar => layer_lapdivu(k)%data(d)%elts
                h_flux  => flux(S_MASS,k)%data(d)%elts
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


  subroutine set_divu (d)
    ! Points divu, which velo_diffusion reads, to div u or to its Laplacian on Domain d
    integer, intent(in) :: d

    if (Laplace_divu == 2) then
       divu => Laplacian_vector(S_DIVU)%data(d)%elts
    else
       divu => grid(d)%divu%elts
    end if
  end subroutine set_divu


  subroutine rotational_diffusion (u, vorticity)
    ! The trend of the diffusion of rot u for all layers, in layer_rotu (ROT U). vorticity holds that of the velocity u of each
    ! layer at all levels, and is work space afterwards
    implicit none
    type(Float_Field),         intent(in)    :: u(:)
    type(Float_Field), target, intent(inout) :: vorticity(:)

    integer :: d, k, l

    if (Laplace_rotu == 0) return

    if (Laplace_rotu == 2) then
       ! The Laplacian times the weights, and its vorticity. No level reads another's, so one exchange serves all levels
       do k = 1, zlevels
          call cal_curl (layer_rotu(k), vorticity(k), 1.0_dp, weighted = .true.)
       end do
       layer_rotu%bdry_uptodate = .false.
       call update_bdry (layer_rotu, NONE, 988, rows=Halo_Rows (1, 1))
       do k = 1, zlevels
          ! The triangles that are not computed have no edge with a weight: their vorticity is zero
          do d = 1, size (grid)
             vorticity(k)%data(d)%elts = 0.0_dp
          end do
          do l = level_start, level_end
             call cal_vorticity (layer_rotu(k), vorticity(k), l)
          end do
          call cal_curl (layer_rotu(k), vorticity(k), - nu_trend(S_ROTU,k), weighted = .false.)
       end do
    else
       call cal_curl_own (vorticity)
    end if
    layer_rotu%bdry_uptodate = .false.

    call project_velo (layer_rotu, u)
  end subroutine rotational_diffusion


  subroutine cal_curl (f, vorticity, c, weighted)
    ! f = - c curl (vorticity) at the computed edges of all levels, times their weights in the norm if weighted
    implicit none
    type(Float_Field), target, intent(inout) :: f
    type(Float_Field), target, intent(in)    :: vorticity
    real(dp),                  intent(in)    :: c
    logical,                   intent(in)    :: weighted

    integer :: d, p

    factor = c
    do d = 1, size (grid)
       Laplacian => f%data(d)%elts
       vort      => vorticity%data(d)%elts
       if (weighted) call rotu_weight (d, weight)
       Laplacian = 0.0_dp
       do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
          if (weighted) then
             call compute_owned_onescale_to_patch (weighted_curl, grid(d), p-1, z_null, 0, 0)
          else
             call compute_owned_onescale_to_patch (curl, grid(d), p-1, z_null, 0, 0)
          end if
       end do
       nullify (Laplacian, vort, weight)
    end do
  end subroutine cal_curl


  subroutine curl (dom, i, j, zlev, offs, dims)
    ! Laplacian = - factor x the curl of the vorticity, given at the triangles, at the three edges of a node: the rotational part
    ! of the vector Laplacian if factor = 1
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idS, idW

    id  = idx (i,   j,   offs, dims)
    idS = idx (i,   j-1, offs, dims)
    idW = idx (i-1, j,   offs, dims)
    Laplacian(EDGE*id+RT+1) = - factor * ((vort(TRIAG*id+LORT+1)  - vort(TRIAG*idS+UPLT+1)) / dom%pedlen%elts(EDGE*id+RT+1))
    Laplacian(EDGE*id+DG+1) = - factor * ((vort(TRIAG*id+LORT+1)  - vort(TRIAG*id +UPLT+1)) / dom%pedlen%elts(EDGE*id+DG+1))
    Laplacian(EDGE*id+UP+1) = - factor * ((vort(TRIAG*idW+LORT+1) - vort(TRIAG*id +UPLT+1)) / dom%pedlen%elts(EDGE*id+UP+1))
  end subroutine curl


  subroutine weighted_curl (dom, i, j, zlev, offs, dims)
    ! curl times the weights of the edges. An edge without weight may lie at a triangle that is not computed
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: e, id

    call curl (dom, i, j, zlev, offs, dims)
    id = idx (i, j, offs, dims)
    do e = EDGE*id+RT+1, EDGE*id+UP+1
       if (weight(e) == 0.0_dp) then
          Laplacian(e) = 0.0_dp
       else
          Laplacian(e) = weight(e) * Laplacian(e)
       end if
    end do
  end subroutine weighted_curl


  subroutine cal_curl_own (vorticity)
    ! layer_rotu = - nu curl (vorticity), where only the triangles at their own level count. The owner of a triangle knows its
    ! level: it adds the vorticity to the three edges, and add_halo takes the terms to the owners of the edges
    implicit none
    type(Float_Field), target, intent(in) :: vorticity(:)

    integer :: d, j, k, l

    do k = 1, zlevels
       do d = 1, size (grid)
          Laplacian => layer_rotu(k)%data(d)%elts
          vort      => vorticity(k)%data(d)%elts
          Laplacian = 0.0_dp
          do l = level_start, level_end
             do j = 1, grid(d)%lev(l)%length
                call compute_owned_onescale_to_patch (add_vorticity, grid(d), grid(d)%lev(l)%elts(j), l, 0, 0)
             end do
          end do
          nullify (Laplacian, vort)
       end do
    end do
    do l = level_start, level_end
       call add_halo (layer_rotu, l, Halo_Rows (1, 1))
    end do
    do k = 1, zlevels
       factor = - nu_trend(S_ROTU,k)
       do d = 1, size (grid)
          Laplacian => layer_rotu(k)%data(d)%elts
          do j = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_owned_onescale_to_patch (divide_pedlen, grid(d), j-1, z_null, 0, 0)
          end do
          nullify (Laplacian)
       end do
    end do
  end subroutine cal_curl_own


  subroutine add_vorticity (dom, i, j, l, offs, dims)
    ! cal_curl_own: the terms of the two triangles of a node of level l
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, l
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: e(EDGE), id

    id = idx (i, j, offs, dims)
    if (own_triangle (dom%id+1, TRIAG*id+LORT+1, l)) then
       e = [EDGE*id+RT, EDGE*id+DG, EDGE*idx (i+1, j, offs, dims)+UP] + 1
       Laplacian(e) = Laplacian(e) + vort(TRIAG*id+LORT+1)
    end if
    if (own_triangle (dom%id+1, TRIAG*id+UPLT+1, l)) then
       e = [EDGE*id+UP, EDGE*id+DG, EDGE*idx (i, j+1, offs, dims)+RT] + 1
       Laplacian(e) = Laplacian(e) - vort(TRIAG*id+UPLT+1)
    end if
  end subroutine add_vorticity


  subroutine divide_pedlen (dom, i, j, zlev, offs, dims)
    ! cal_curl_own: factor / dual length times the sum of the terms
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: e, id

    id = idx (i, j, offs, dims)
    do e = EDGE*id+RT+1, EDGE*id+UP+1
       Laplacian(e) = factor * (Laplacian(e) / dom%pedlen%elts(e))
    end do
  end subroutine divide_pedlen


  subroutine cal_vorticity (u, vorticity, l)
    ! Vorticity of the edge field u at level l
    type(Float_Field), target, intent(in)    :: u
    type(Float_Field), target, intent(inout) :: vorticity
    integer,                   intent(in)    :: l
    integer :: d, j

    do d = 1, size(grid)
       velo => u%data(d)%elts
       vort => vorticity%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=8)
       end do
       call apply_to_penta_d (post_vort, grid(d), l, z_null)
       nullify (velo, vort)
    end do
  end subroutine cal_vorticity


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


  subroutine fit_diffusion_scratch
    ! Storage of the diffusion fields of every layer for the present grid
    integer :: d, k, v
    type(Float_Array), allocatable :: divu_template(:)

    if (.not. allocated(layer_lap)) &
         allocate (layer_lap(scalars(1):scalars(2),zlevels), layer_lapdivu(zlevels), layer_divu(zlevels), layer_rotu(zlevels))
    allocate (divu_template(size(grid)))
    do d = 1, size(grid)
       allocate (divu_template(d)%elts(size(grid(d)%divu%elts)))
       divu_template(d)%length = grid(d)%divu%length
    end do
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          call fit_scratch (layer_lap(v,k), Laplacian_scalar(v)%data, Laplacian_scalar(v)%pos)
       end do
       call fit_scratch (layer_lapdivu(k), Laplacian_vector(S_DIVU)%data, Laplacian_vector(S_DIVU)%pos)
       call fit_scratch (layer_divu(k),    divu_template,                 AT_NODE)
       call fit_scratch (layer_rotu(k),    Laplacian_vector(S_ROTU)%data, Laplacian_vector(S_ROTU)%pos)
    end do
  end subroutine fit_diffusion_scratch


  subroutine free_diffusion_scratch
    ! Free the per-layer storage (multi_level_mod, free_layer_scratch)
    if (allocated (layer_lap))     deallocate (layer_lap)
    if (allocated (layer_lapdivu)) deallocate (layer_lapdivu)
    if (allocated (layer_divu))    deallocate (layer_divu)
    if (allocated (layer_rotu))    deallocate (layer_rotu)
  end subroutine free_diffusion_scratch


  subroutine swap_diffusion_layer (k)
    ! Exchange the shared diffusion fields with layer k's storage; a second call restores them.
    ! Fields that are not computed for the chosen Laplacians are left in place.
    integer, intent(in) :: k
    integer :: d, v

    do d = 1, size(grid)
       if (Laplace_sclr == 2) then
          do v = scalars(1), scalars(2)
             call swap_array (Laplacian_scalar(v)%data(d), layer_lap(v,k)%data(d))
          end do
       end if
       if (Laplace_divu == 2) call swap_array (Laplacian_vector(S_DIVU)%data(d), layer_lapdivu(k)%data(d))
       if (Laplace_divu /= 0) call swap_array (grid(d)%divu,                     layer_divu(k)%data(d))
       if (Laplace_rotu /= 0) call swap_array (Laplacian_vector(S_ROTU)%data(d), layer_rotu(k)%data(d))
    end do
    Laplacian_scalar%bdry_uptodate = .false.
    Laplacian_vector%bdry_uptodate = .false.
  end subroutine swap_diffusion_layer

end module horiz_diffusion_mod

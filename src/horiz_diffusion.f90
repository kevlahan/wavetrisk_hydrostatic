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
  !          cal_rot_vorticity, cal_rot_rot_vorticity
  !                                  second-order rot u, level by level with the trend, whose vorticity they need and
  !                                  whose flux exchange carries layer_rotu (multi_level_mod, publish_all_layers)
  !          scalar_diffusion_flux, velo_diffusion
  !                                  the diffusive flux and velocity trend at a node, from these fields
  !
  !   User must set the following procedure pointers in test_case_mod.f90 (called by the kernels of ops_mod):
  !          physics_scalar_flux     additional scalar flux:     => scalar_diffusion_flux for horizontal diffusion
  !          physics_velo_source     additional velocity source: => velo_diffusion, or a function that calls it
  !          nu_divu_case            optional: the viscosity of div u at a node, if it is not nu_trend(S_DIVU,zlev)
  !   scalar_diffusion_flux and velo_diffusion return zero in the trend of the dynamics with "split_step" (diffuse = .false.),
  !   so the test case sets the same pointers for both schemes.
  !
  !   Every layer has its own storage for the diffusion fields, swapped into the shared fields (Laplacian_scalar,
  !   Laplacian_vector, dom%divu) while the trend works on that layer (swap_diffusion_layer).
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,   only : dp
  use shared_mod, only : C_visc, EDGE, N_BDRY, N_VARIABLE, LORT, UPLT, TRIAG, RT, DG, UP, NONE, AT_NODE, &
       S_MASS, S_TEMP, S_VELO, S_DIVU, S_ROTU, Laplace_divu, Laplace_rotu, Laplace_sclr, &
       dt, dx_avg, eps, level_end, level_start, max_level, r_dif, radius, scalars, z_null, zlevels

  use comm_mpi_mod,         only : ALL_ROWS, Halo_Rows, update_bdry
  use diagnostics_mod,      only : cal_div, post_vort
  use domain_ops_mod,       only : apply_to_penta_d, compute_onescale_to_patch, compute_owned_onescale_to_patch
  use flux_restriction_mod, only : cpt_or_restr_flux, PLUS_DIV, rskip_set
  use ops_mod,              only : rskip_on, step1
  use utils_mod,            only : fit_scratch, swap_array

  use dyn_arrays, only : Float_Array
  use domain_mod, only : Domain, Float_Field, grid, divu, dscalar, h_flux, horiz_flux, Laplacian, Laplacian_scalar, &
       Laplacian_vector, scalar, velo, vort, idx

  implicit none

  private
  public :: cal_divu_ml, cal_vorticity, cal_rot_rot_vorticity, cal_rot_vorticity, fit_diffusion_scratch, free_diffusion_scratch
  public :: laplacian_prepass, layer_lap, layer_rotu
  public :: diffuse, nu_divu_case, nu_scale, nu_trend, scalar_diffusion_flux, set_divu, set_nu_trend, swap_diffusion_layer, velo_diffusion

  ! nu_scale (type, zlev) of every type (S_MASS, S_TEMP, S_DIVU, S_ROTU) and layer, for the kernels of the trend: it is the
  ! same at every node. set_nu_trend sets it at the start of each trend evaluation (multi_level_mod, trend_ml), so it
  ! always belongs to the present dt
  real(dp), allocatable :: nu_trend(:,:) ! (type, layer)

  ! Whether scalar_diffusion_flux and velo_diffusion apply diffusion in the present trend evaluation (trend_ml, trend_diffusion)
  logical :: diffuse = .true.

  abstract interface
     function nu_node (dom, i, j, zlev, offs, dims) result(val)
       use kind_mod,   only : dp
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none
       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: i, j, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
       real(dp)                    :: val
     end function nu_node
  end interface
  procedure (nu_node), pointer :: nu_divu_case => null ()

  ! Per-layer storage: Laplacian of the scalars, Laplacian of div u, div u, rot(vorticity)
  type(Float_Field), allocatable, target :: layer_lap(:,:), layer_lapdivu(:), layer_divu(:), layer_rotu(:)

  
contains


  function nu_scale (type, zlev, dx_loc) result(val)
    ! Viscosity for diffusion on hexagonal C-grids
    ! include dom, id for scale-aware viscosity
    ! (conservative Gershgorin estimate to be consisistent with pentagons and irregular grid
    ! uses 1/8 factor instead of 1/6 for regular hexagonal grid)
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
    ! Horizontal diffusion of velocity at the three edges of a node, from divu and vort (the Laplacian of div u and
    ! rot(rot(vorticity)) for second-order diffusion). Its interface is that of physics_velo_source
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: source(EDGE)

    integer  :: id, idE, idN, idNE
    real(dp) :: nu

    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    source = 0.0_dp
    if (.not. diffuse) return

    if (Laplace_divu /= 0) then
       nu = nu_trend(S_DIVU,zlev)
       if (associated (nu_divu_case)) nu = nu_divu_case (dom, i, j, zlev, offs, dims)
       source = (-1)**(Laplace_divu-1) * nu * grad_divu ()
    end if

    if (Laplace_rotu /= 0) source = source - (-1)**(Laplace_rotu-1) * nu_trend(S_ROTU,zlev) * curl_rotu ()

  contains

    function grad_divu () result(val)
      implicit none
      real(dp) :: val(EDGE)

      val(RT+1) = (divu(idE+1) - divu(id  +1)) / dom%len%elts(EDGE*id+RT+1)
      val(DG+1) = (divu(id +1) - divu(idNE+1)) / dom%len%elts(EDGE*id+DG+1)
      val(UP+1) = (divu(idN+1) - divu(id  +1)) / dom%len%elts(EDGE*id+UP+1)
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
    ! Compute rot(rot(vorticity)) using previous result for rot(vorticity)
    !!! grid(d)%vort is now rot(rot(vorticity)), not vorticity !!!
    integer, intent(in) :: l

    call cal_vorticity (Laplacian_vector(S_ROTU), l)
  end subroutine cal_rot_rot_vorticity


  subroutine cal_vorticity (u, l)
    ! Vorticity of the edge field u at level l, in grid(d)%vort
    type(Float_Field), target, intent(in) :: u
    integer,                   intent(in) :: l
    integer :: d, j

    do d = 1, size(grid)
       velo => u%data(d)%elts
       vort => grid(d)%vort%elts
       do j = 1, grid(d)%lev(l)%length
          call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=8)
       end do
       call apply_to_penta_d (post_vort, grid(d), l, z_null)
       nullify (velo, vort)
    end do
  end subroutine cal_vorticity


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
       if (Laplace_rotu == 2) call swap_array (Laplacian_vector(S_ROTU)%data(d), layer_rotu(k)%data(d))
    end do
    Laplacian_scalar%bdry_uptodate = .false.
    Laplacian_vector%bdry_uptodate = .false.
  end subroutine swap_diffusion_layer

end module horiz_diffusion_mod

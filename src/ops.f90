module ops_mod

  ! Routines used to compute multiscale trend

  use kind_mod,   only : dp
  use shared_mod, only : EDGE, N_BDRY, N_VARIABLE, EAST, NORTH, NORTHEAST, NORTHWEST, SOUTH, SOUTHEAST, SOUTHWEST, WEST, &
       S_MASS, S_VELO, IJMINUS, IJPLUS, IMINUSJPLUS, IPLUSJMINUS, &
       compressible, zlevels, zmax, c_p, grav_accel, &
       kappa, p_0, p_top, ref_density, radius, RT, DG, UP, S_TEMP, TRIAG, LORT, UPLT, TRSK, mode_split, scalars, z_null

  use diagnostics_mod, only : cal_surf_press, cal_vort, div_at, integrate_pressure_up
  use domain_ops_mod,  only : apply, apply_onescale_to_patch, computed_owner, computed_patch, kept_owner
  use patch_mod,       only : LAST, PATCH_SIZE
  use utils_mod,       only : interp, phi_node, porous_density
  use init_mod,        only : physics_scalar_flux, physics_velo_source, surf_geopot
  
  use domain_mod, only : bernoulli, Domain, Float_Field, grid, sides_dims, exner, exner_fun, h_flux, h_mflux, horiz_flux, ke, &
       mass, mean_m, temp, mean_t, dvelo, scalar, sol, sol_mean, topography, Laplacian, qe, velo, vort, idx
  use zero_poison_mod, only : ZERO_POISON_BUILD
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan

  implicit none

  private
  public :: post_step1, step1, flux_div, scalar_trend, du_physics, du_trend, Qperp, Qperp_at, Qperp_sum
  public :: MAX_FLUX_BLOCK, set_flux_block

  ! BLOCKS OF FIELDS (as in wavelet_mod). The neighbours, lengths and area of a node are the same for every layer and variable, so
  ! step1 (itype 1, 5 and 8), flux_div and scalar_trend, and the curls of horiz_diffusion_mod, visit a node once for the fields
  ! flux_blk(1:n_flux_blk): every variable of a block of layers, which set_flux_block chooses (one Domain's part of them). No
  ! field reads another, so the results do not depend on the block
  type :: Flux_Field
     real(dp), pointer, contiguous :: flux(:) => null () ! horizontal flux, or vorticity (itype 8), or curl of a vorticity
     real(dp), pointer, contiguous :: x(:)    => null () ! its source: scalar (step1 itype 1), velocity (5, 8) or vorticity
     real(dp), pointer, contiguous :: div(:)  => null () ! + div (flux) (flux_div) or - div (flux) (scalar_trend)
  end type Flux_Field
  integer, parameter       :: MAX_FLUX_BLOCK = 16
  type(Flux_Field), public :: flux_blk(MAX_FLUX_BLOCK)
  integer,          public :: n_flux_blk = 0

  ! The same for the kernels of the velocity trend (du_trend, and in multi_level_mod du_restr, scalar_cpt_restr and
  ! du_mass_diffusion): one Domain's part of the layers velo_blk(1:n_velo_blk), set by the caller
  type :: Velo_Layer
     real(dp), pointer, contiguous :: dvelo(:) => null (), mass(:) => null (), mean_m(:) => null (), temp(:) => null (), &
          mean_t(:) => null (), bernoulli(:) => null (), exner(:) => null (), h_mflux(:) => null (), qe(:) => null ()
     integer :: k = 0 ! the layer
  end type Velo_Layer
  integer, parameter, public :: MAX_VELO_BLOCK = 16
  type(Velo_Layer),   public :: velo_blk(MAX_VELO_BLOCK)
  integer,            public :: n_velo_blk = 0

  ! The edges that Qperp sums at the edges RT, DG, UP of a node, and their weights (Qperp_at)
  type, public :: Qperp_Stencil
     integer  :: edge(10,EDGE), own(EDGE) ! edge indices (from 1)
     real(dp) :: wgt(10,EDGE)
  end type Qperp_Stencil

  interface set_flux_block
     procedure :: set_flux_block_0, set_flux_block_1, set_flux_block_2
  end interface set_flux_block

  ! RESTRICTION-COVERED COARSE WORK. At a level l < level_end, restriction overwrites the coarse values below a refined region
  ! before anything reads them: the scalar fluxes at the edges of the flux restriction R_F (cpt_or_restr_flux), Bernoulli and
  ! Exner at the nodes of the scalar restriction (restrict_bernoulli_exner) and the velocity trend at the parent edges whose child
  ! half-edges are kept (restrict_velocity_trend). flux_restriction_mod (build_rskip) marks, once per trend evaluation, the coarse
  ! nodes whose results are all overwritten or unread, and these kernels skip them while rskip_on is set:
  !   RSKIP_STEP1 step1 itype 0 and 9: the three owned edges are R_F edges, the node is a scalar-restriction node, and no coarse
  !               velocity trend (du_trend) within one node reads its qe. Only the vorticity is computed there, where it is
  !               read (step1, VORTICITY)
  !   RSKIP_FLUX  step1 itype 1 and 5 (fluxes of the Laplacian pre-pass): the three owned edges are R_F edges
  !   RSKIP_GRAD  du_physics, du_trend: the three owned edges are restricted parent edges of the velocity trend
  ! KEPT EDGES. Nothing reads the velocity trend, or its Runge-Kutta update, at an edge of mask < ADJZONE (the inverse wavelet
  ! transform rebuilds the velocity there), so du_physics and du_trend run only at the nodes that own a kept edge
  ! (domain_ops_mod kept_owner), and the update stops at the kept edges (computed_runs_mod).
  !
  ! A node on a south or west Domain boundary whose comp_SW writes edges across that boundary is never skipped. In the
  ! ZERO-node poison build the skipped outputs are written as NaN instead, which shows any reader.
  integer, parameter, public :: RSKIP_STEP1 = 9, RSKIP_FLUX = 10, RSKIP_GRAD = 11
  logical,            public :: rskip_on = .false.
  integer, pointer,   public :: rskip(:) => null()

  
contains
  
  
  subroutine step1 (dq, q, dom, p, zlev, itype)
    ! itype = 0 is standard computation of all quantities
    ! itype = 1 computes only the gradient flux of the scalars of flux_blk, itype = 5 the flux of its velocities,
    ! itype = 8 the vorticity of its velocities (BLOCKS OF FIELDS)
    ! itype = 9 computes only the vorticity and the potential vorticity (qe) of itype 0, with the same arithmetic
    !
    ! Computes at the computed nodes only (domain_ops_mod, COMPUTED NODES): comput runs at node id where the node or one
    ! of the edges it owns has mask >= TRSK (the owner rule: the values at its edges and triangles); at a node on the south
    ! or west Domain boundary also where one of the edges comp_SW writes across that boundary does (comput, then comp_SW,
    ! which reads the values comput sets). A patch with no computed node or edge is skipped unless it lies on a Domain
    ! boundary (whose rows step1 computes beyond the patch).
    !
    ! TRIANGLES SHARED BY TWO NODES (itype 0 and 9). comput needs the potential vorticity of four triangles: LORT and UPLT of its
    ! node, LORT of the node W and UPLT of the node S. In a patch W and S are computed before the node itself (rows from
    ! south to north, each from west to east), with the same terms in the same order, so their values are kept in pv_patch
    ! and used again, and their vorticity is not written a second time. Only for two nodes of the patch itself, and only
    ! where comput set the values (pv_kept: not at a node that is not computed or is restriction-covered); all others,
    ! those on the patch's south and west sides and beyond the patch included, compute all four triangles.
    !
    ! VORTICITY. With itype 9 (split-step diffusion) the rot Laplacian reads the vorticity of every triangle. With itype 0 only
    ! post_step1 reads it, at the triangles of a pentagon, so it is set only on the Domains that have a pentagon (with_vort); in
    ! the ZERO-node poison build it is NaN on the others.
    
    implicit none
    
    integer,           intent(in)              :: itype, p
    integer,           intent(in), optional    :: zlev
    type(Domain),      intent(inout)           :: dom
    type(Float_Field), intent(inout), optional :: dq(1:N_VARIABLE,1:zmax), q(1:N_VARIABLE,1:zmax)

    integer :: j, id,  n, e, s, w, ne, sw, v
    integer :: offs(0:N_BDRY) 
    integer :: dims(2,N_BDRY)

    real(dp) :: u_prim_UP, u_dual_UP, u_prim_DG, u_prim_DG_S, u_prim_DG_W, u_dual_DG, u_prim_RT, u_dual_RT
    real(dp) :: u_prim_UP_S, u_dual_UP_S, u_prim_DG_SW, u_dual_DG_SW, u_prim_RT_W, u_dual_RT_W
    real(dp) :: circ_S_UPLT, circ_W_LORT, pv_LORT, pv_UPLT, pv_S_UPLT, pv_SW_LORT, pv_SW_UPLT, pv_W_LORT

    real(dp), dimension(0:N_BDRY,scalars(1):scalars(2)) :: rho_dz
    real(dp), dimension(1:EDGE)                         :: physics_flux

    real(dp), dimension(LORT:UPLT,0:PATCH_SIZE**2-1) :: pv_patch ! potential vorticity of the triangles of the patch's nodes
    logical,  dimension(0:PATCH_SIZE**2-1)           :: pv_kept  ! pv_patch is set at the node

    logical :: S_bdry, W_bdry
    logical :: with_vort ! itype 0 and 9: the vorticity is read (VORTICITY)

    call comp_offs3 (dom, p, offs, dims)

    S_bdry = (dom%patch%elts(p+1)%neigh(SOUTH) < 0)
    if (S_bdry) S_bdry = (dom%bdry_patch%elts(-dom%patch%elts(p+1)%neigh(SOUTH)+1)%side > 0)

    W_bdry = (dom%patch%elts(p+1)%neigh(WEST)  < 0)
    if (W_bdry) W_bdry = (dom%bdry_patch%elts(-dom%patch%elts(p+1)%neigh(WEST)+1)%side > 0)

    if (.not. (S_bdry .or. W_bdry .or. domain_bdry (NORTH) .or. domain_bdry (EAST))) then
       if (.not. computed_patch (dom, p, .true.)) return
    end if

    with_vort = itype == 9 .or. any (dom%penta)

    pv_kept = .false.

    id = offs(0)

    n = PATCH_SIZE       ; ne = n+1
    w = offs(WEST)       ; e =  +1
    sw = offs(SOUTHWEST) ; s = offs(SOUTH)

    call comput (W_bdry .or. S_bdry)

    w = -1; sw = s+w
    do id = offs(0)+1, offs(0)+LAST-1
       call comput (S_bdry)
    end do

    e = offs(EAST); ne = dims(1,EAST) + e
    id = offs(0)+LAST
    call comput (S_bdry)

    s = -PATCH_SIZE
    do j = 2, PATCH_SIZE-1
       id = offs(0) + PATCH_SIZE*(j-1)
       e = +1; ne = n+e
       w = offs(WEST) + (dims(1,WEST)-PATCH_SIZE)*(j-1) ! Correct for dimension smaller than patch if boundary
       sw = w-dims(1,WEST)
       call comput (W_bdry)

       w = -1; sw = s+w; ne = n+e
       do id = offs(0)+PATCH_SIZE*(j-1)+1, offs(0)+PATCH_SIZE*(j-1)+LAST-1
          call comput
       end do

       id = offs(0)+PATCH_SIZE*j-1
       e = offs(EAST) + (dims(1,EAST)-PATCH_SIZE)*(j-1); ne = e+dims(1,EAST)
       call comput
    end do

    id = offs(0)+PATCH_SIZE*LAST
    n = offs(NORTH)
    w = offs(WEST) + (dims(1,WEST)-PATCH_SIZE)*LAST
    sw = w-dims(1,WEST)
    e = +1; ne = n+e
    call comput (W_bdry)

    w = -1; sw = s+w
    do id = offs(0)+PATCH_SIZE*LAST+1, offs(0)+PATCH_SIZE*PATCH_SIZE-2
       call comput
    end do

    id = offs(0)+PATCH_SIZE*PATCH_SIZE-1
    ne = offs(NORTHEAST)
    e = offs(EAST) + (dims(1,EAST)-PATCH_SIZE)*LAST
    call comput

    if (dom%patch%elts(p+1)%neigh(NORTH) < 0) then ! Neighbour is boundary
       if (dom%bdry_patch%elts(-dom%patch%elts(p+1)%neigh(NORTH)+1)%side > 0) then ! Domain boundary
          id = offs(0)+PATCH_SIZE*LAST + offs(NORTH) ! id + n
          s =                                   - offs(NORTH) ! relative to current id
          w = offs(NORTHWEST)                   - offs(NORTH) 
          sw = offs(WEST) + (dims(1,WEST)-PATCH_SIZE)*LAST - offs(NORTH)
          e = 1
          n = dims(1,NORTH)
          ne = n+e
          call comput (W_bdry)

          w = -1
          sw = -offs(NORTH) + w
          do id = offs(0)+PATCH_SIZE*LAST+1+offs(NORTH), offs(0)+PATCH_SIZE*PATCH_SIZE+offs(NORTH)-2
             call comput
          end do

          e = offs(NORTHEAST)              - offs(NORTH) 
          ne = e+dims(1,NORTHEAST)
          id = offs(0)+PATCH_SIZE*PATCH_SIZE+offs(NORTH)-1
          call comput

          ! NORTHEAST point
          id = offs(0)+PATCH_SIZE*PATCH_SIZE+offs(NORTHEAST)-1
          s = -offs(NORTHEAST) + offs(EAST) + (dims(1,EAST)-PATCH_SIZE)*LAST
          sw= -offs(NORTHEAST)
          w = -offs(NORTHEAST) + offs(NORTH)
          n = dims(1,NORTHEAST)
          e = 1
          ne = n+e
          call comput
       end if
    end if

    if (dom%patch%elts(p+1)%neigh(EAST) < 0) then ! neighbour is boundary
       if (dom%bdry_patch%elts(-dom%patch%elts(p+1)%neigh(EAST)+1)%side <= 0) return ! not domain bdry
       id = offs(0) + LAST + offs(EAST) ! id + n
       w  =                - offs(EAST) ! relative to current id
       s  = offs(SOUTHEAST)- offs(EAST) 
       sw = offs(SOUTH)    - offs(EAST)
       n  = dims(1,EAST)
       e  = 1
       ne = n+e
       call comput (S_bdry)

       s = -dims(1,EAST)
       do j = 1, LAST-1
          id = offs(0) + LAST + offs(EAST) + j*dims(1,EAST)
          w  =                - offs(EAST) + j*(PATCH_SIZE-dims(1,EAST))
          sw = w-PATCH_SIZE
          call comput
       end do

       id = offs(0) + LAST + offs(EAST) + LAST*dims(1,EAST)
       n  =   offs(NORTHEAST) + LAST*(PATCH_SIZE-dims(1,EAST)) - offs(EAST)
       w  = - offs(EAST)      + LAST*(PATCH_SIZE-dims(1,EAST))
       sw = w-PATCH_SIZE
       ne = n+e
       call comput
    end if
    
  contains

    logical function domain_bdry (side)
      ! The neighbour of patch p on this side is a Domain boundary
      integer, intent(in) :: side

      domain_bdry = dom%patch%elts(p+1)%neigh(side) < 0
      if (domain_bdry) domain_bdry = dom%bdry_patch%elts(-dom%patch%elts(p+1)%neigh(side)+1)%side > 0
    end function domain_bdry


    logical function in_patch (node)
      ! Node (from 0) is one of the PATCH_SIZE**2 nodes of patch p
      integer, intent(in) :: node

      in_patch = node >= offs(0) .and. node < offs(0) + PATCH_SIZE**2
    end function in_patch


    logical function kept_triangles (node)
      ! The potential vorticity of the neighbour node (W or S) is in pv_patch, for use at node id of the same patch
      integer, intent(in) :: node

      kept_triangles = in_patch (id) .and. in_patch (node)
      if (kept_triangles) kept_triangles = pv_kept(node-offs(0))
    end function kept_triangles


    subroutine set_vort (it, circ)
      ! The vorticity of triangle it from its circulation, if it is read (VORTICITY)
      integer,  intent(in) :: it
      real(dp), intent(in) :: circ

      if (with_vort) then
         vort(it) = circ / dom%triarea%elts(it)
      elseif (ZERO_POISON_BUILD) then
         vort(it) = ieee_value (1.0_dp, ieee_quiet_nan)
      end if
    end subroutine set_vort


    subroutine comput (with_SW)
      ! Computes physical quantities during upward integration; then, if with_SW (a node on the south or west Domain
      ! boundary), comp_SW, which reads the values comput sets (pv_W_LORT, pv_S_UPLT, the dual velocities)
      
      implicit none

      logical, intent(in), optional :: with_SW
      
      integer  :: idE, idN, idNE, idS, idSW, idW
      integer  :: d, id_i, idE_i, idN_i, idNE_i, idS_i, idW_i, k, m
      real(dp) :: circ_LORT, circ_UPLT, Phi_k, dz, dz0
      real(dp) :: u_prim_UP_E, u_prim_RT_N
      real(dp) :: csq(0:EDGE) , phi(0:EDGE) 
      real(dp) :: le(EDGE), pe(EDGE) ! primal and dual lengths of the node's edges
      real(dp) :: le_vort(9)         ! lengths of the edges of the node's four triangles
      real(dp) :: pv_mass(4)
      logical  :: do_SW

      d = dom%id + 1

      idN  = id+N
      idE  = id+E
      idS  = id+S
      idW  = id+W
      idNE = id+NE
      idSW = id+SW

      ! Not a computed node (COMPUTED NODES, the owner rule): neither node id nor an edge it owns, nor, with comp_SW, an
      ! edge comp_SW writes across the Domain boundary
      do_SW = .false.
      if (present (with_SW)) do_SW = with_SW
      if (do_SW) do_SW = max (dom%mask_e%elts(EDGE*idW+RT+1), dom%mask_e%elts(EDGE*idSW+DG+1), &
           dom%mask_e%elts(EDGE*idS+UP+1)) >= TRSK .or. computed_owner (dom, id)
      if (.not. (do_SW .or. computed_owner (dom, id))) return

      ! Restriction-covered coarse node (RESTRICTION-COVERED COARSE WORK)
      if (rskip_on .and. .not. do_SW) then
         if ((itype == 1 .or. itype == 5) .and. btest (rskip(id+1), RSKIP_FLUX)) then
            if (ZERO_POISON_BUILD) then
               do m = 1, n_flux_blk
                  flux_blk(m)%flux(EDGE*id+RT+1:EDGE*id+UP+1) = ieee_value (1.0_dp, ieee_quiet_nan)
               end do
            end if
            return
         elseif ((itype == 0 .or. itype == 9) .and. btest (rskip(id+1), RSKIP_STEP1)) then
            call comput_vort_only
            return
         end if
      end if

      id_i   = id+1
      idE_i  = idE+1
      idN_i  = idN+1
      idNE_i = idNE+1
      idS_i  = idS+1
      idW_i  = idW+1

      if ((itype == 2 .or. itype == 3) .and. mode_split) then ! only these use phi
         phi(0) = phi_node (d, id_i,   zlevels)
         phi(1) = phi_node (d, idE_i,  zlevels)
         phi(2) = phi_node (d, idNE_i, zlevels)
         phi(3) = phi_node (d, idN_i,  zlevels)
      else
         phi = 1.0_dp
      end if

      if (itype == 1) then ! scalar gradient flux
         le = dom%len%elts   (EDGE*id+RT+1:EDGE*id+UP+1)
         pe = dom%pedlen%elts(EDGE*id+RT+1:EDGE*id+UP+1)
         do m = 1, n_flux_blk
            associate (x => flux_blk(m)%x, flux => flux_blk(m)%flux)
              flux(EDGE*id+RT+1) = (x(idE_i) - x(id_i))   / le(RT+1) * pe(RT+1)
              flux(EDGE*id+DG+1) = (x(id_i)  - x(idNE_i)) / le(DG+1) * pe(DG+1)
              flux(EDGE*id+UP+1) = (x(idN_i) - x(id_i))   / le(UP+1) * pe(UP+1)
            end associate
         end do
      elseif (itype == 2) then ! external pressure gradient flux, (H + eta^n) grad(eta^(n+1)) * edge_length, in elliptic operator
         csq(0) = abs (topography%data(d)%elts(id_i))   * phi(0) + mass(id_i)
         csq(1) = abs (topography%data(d)%elts(idE_i))  * phi(1) + mass(idE_i)
         csq(2) = abs (topography%data(d)%elts(idNE_i)) * phi(2) + mass(idNE_i)
         csq(3) = abs (topography%data(d)%elts(idN_i))  * phi(3) + mass(idN_i)
         csq = grav_accel * csq
         
         h_flux(EDGE*id+RT+1) = interp (csq(0), csq(1)) * &
              (scalar(idE_i)/phi(1) - scalar(id_i)/phi(0))   / dom%len%elts(EDGE*id+RT+1) * dom%pedlen%elts(EDGE*id+RT+1) 

         h_flux(EDGE*id+DG+1) = interp (csq(0), csq(2)) * &
              (scalar(id_i)/phi(0)  - scalar(idNE_i)/phi(2)) / dom%len%elts(EDGE*id+DG+1) * dom%pedlen%elts(EDGE*id+DG+1) 

         h_flux(EDGE*id+UP+1) = interp (csq(0), csq(3)) * &
              (scalar(idN_i)/phi(3) - scalar(id_i)/phi(0))   / dom%len%elts(EDGE*id+UP+1) * dom%pedlen%elts(EDGE*id+UP+1)
      elseif (itype == 3) then ! external pressure gradient
         h_flux(EDGE*id+RT+1) = grav_accel * (scalar(idE_i)/phi(1) - scalar(id_i)/phi(0))   / dom%len%elts(EDGE*id+RT+1) 
         h_flux(EDGE*id+DG+1) = grav_accel * (scalar(id_i)/phi(0)  - scalar(idNE_i)/phi(2)) / dom%len%elts(EDGE*id+DG+1) 
         h_flux(EDGE*id+UP+1) = grav_accel * (scalar(idN_i)/phi(3) - scalar(id_i)/phi(0))   / dom%len%elts(EDGE*id+UP+1)
      elseif (itype == 4) then ! sum vertical flux
         h_flux(EDGE*id+RT+1:EDGE*id+UP+1) = 0.0_dp
         do k = 1, zlevels
            dz0 = q(S_MASS,k)%data(d)%elts(id_i) + sol_mean(S_MASS,k)%data(d)%elts(id_i)

            dz = interp (dz0, q(S_MASS,k)%data(d)%elts(idE_i) + sol_mean(S_MASS,k)%data(d)%elts(idE_i))
            h_flux(EDGE*id+RT+1) = h_flux(EDGE*id+RT+1) + q(S_VELO,k)%data(d)%elts(EDGE*id+RT+1) * dz

            dz = interp (dz0, q(S_MASS,k)%data(d)%elts(idNE_i) + sol_mean(S_MASS,k)%data(d)%elts(idNE_i))
            h_flux(EDGE*id+DG+1) = h_flux(EDGE*id+DG+1) + q(S_VELO,k)%data(d)%elts(EDGE*id+DG+1) * dz

            dz = interp (dz0, q(S_MASS,k)%data(d)%elts(idN_i) + sol_mean(S_MASS,k)%data(d)%elts(idN_i))
            h_flux(EDGE*id+UP+1) = h_flux(EDGE*id+UP+1) + q(S_VELO,k)%data(d)%elts(EDGE*id+UP+1) * dz
         end do
         h_flux(EDGE*id+RT+1:EDGE*id+UP+1) = h_flux(EDGE*id+RT+1:EDGE*id+UP+1) * dom%pedlen%elts(EDGE*id+RT+1:EDGE*id+UP+1) 
      elseif (itype == 5) then ! divu
         pe = dom%pedlen%elts(EDGE*id+RT+1:EDGE*id+UP+1)
         do m = 1, n_flux_blk
            associate (u => flux_blk(m)%x, flux => flux_blk(m)%flux)
              flux(EDGE*id+RT+1) = u(EDGE*id+RT+1) * pe(RT+1)
              flux(EDGE*id+DG+1) = u(EDGE*id+DG+1) * pe(DG+1)
              flux(EDGE*id+UP+1) = u(EDGE*id+UP+1) * pe(UP+1)
            end associate
         end do
      elseif (itype == 7) then ! mass flux (for vertical velocity)
         dz0 = mass(id+1) + mean_m(id+1)

         dz = interp (dz0, mass(idE+1) + mean_m(idE+1))
         h_flux(EDGE*id+RT+1) = velo(EDGE*id+RT+1) * dom%pedlen%elts(EDGE*id+RT+1) * dz

         dz = interp (dz0, mass(idNE+1) + mean_m(idNE+1)) 
         h_flux(EDGE*id+DG+1) = velo(EDGE*id+DG+1) * dom%pedlen%elts(EDGE*id+DG+1) * dz

         dz = interp (dz0, mass(idN+1) + mean_m(idN+1)) 
         h_flux(EDGE*id+UP+1) = velo(EDGE*id+UP+1) * dom%pedlen%elts(EDGE*id+UP+1) * dz

      elseif (itype == 8) then ! vorticity
         le_vort = dom%len%elts([EDGE*id+RT, EDGE*idN+RT, EDGE*idW+RT, EDGE*id+DG, EDGE*idS+DG, EDGE*idW+DG, EDGE*id+UP, &
              EDGE*idE+UP, EDGE*idS+UP] + 1)
         do m = 1, n_flux_blk
            associate (u => flux_blk(m)%x, vort => flux_blk(m)%flux)
              u_prim_RT    = u(EDGE*id  +RT+1) * le_vort(1)
              u_prim_RT_N  = u(EDGE*idN +RT+1) * le_vort(2)
              u_prim_RT_W  = u(EDGE*idW +RT+1) * le_vort(3)
              u_prim_DG    = u(EDGE*id  +DG+1) * le_vort(4)
              u_prim_DG_S  = u(EDGE*idS +DG+1) * le_vort(5)
              u_prim_DG_W  = u(EDGE*idW +DG+1) * le_vort(6)
              u_prim_UP    = u(EDGE*id  +UP+1) * le_vort(7)
              u_prim_UP_E  = u(EDGE*idE +UP+1) * le_vort(8)
              u_prim_UP_S  = u(EDGE*idS +UP+1) * le_vort(9)

              circ_LORT   =   u_prim_RT   + u_prim_UP_E + u_prim_DG 
              ! Summed in the order of every other writer of this triangle (circ_S_UPLT at the node above and comp_SW), so its
              ! vorticity, PV and qe have the same bits whatever the writer, patch order or Domain layout
              circ_UPLT   = -(u_prim_RT_N + u_prim_DG   + u_prim_UP)
              circ_W_LORT =   u_prim_RT_W + u_prim_UP   + u_prim_DG_W
              circ_S_UPLT = -(u_prim_RT   + u_prim_DG_S + u_prim_UP_S)

              vort(TRIAG*id +LORT+1) = circ_LORT   / dom%triarea%elts(TRIAG*id +LORT+1) 
              vort(TRIAG*id +UPLT+1) = circ_UPLT   / dom%triarea%elts(TRIAG*id +UPLT+1)
              vort(TRIAG*idW+LORT+1) = circ_W_LORT / dom%triarea%elts(TRIAG*idW+LORT+1)
              vort(TRIAG*idS+UPLT+1) = circ_S_UPLT / dom%triarea%elts(TRIAG*idS+UPLT+1)
            end associate
         end do
      elseif (itype == 0 .or. itype == 9) then ! standard; vorticity and potential vorticity only
         do v = scalars(1), scalars(2) ! written out node by node: an index array costs more than the sums
            associate (s_pert => q(v,zlev)%data(d)%elts, s_mean => sol_mean(v,zlev)%data(d)%elts)
              rho_dz(0,        v) = s_pert(id_i  ) + s_mean(id_i  )
              rho_dz(NORTH,    v) = s_pert(idN_i ) + s_mean(idN_i )
              rho_dz(EAST,     v) = s_pert(idE_i ) + s_mean(idE_i )
              rho_dz(SOUTH,    v) = s_pert(idS_i ) + s_mean(idS_i )
              rho_dz(WEST,     v) = s_pert(idW_i ) + s_mean(idW_i )
              rho_dz(NORTHEAST,v) = s_pert(idNE_i) + s_mean(idNE_i)
            end associate
         end do

         u_dual_RT    = velo(EDGE*id+RT+1)   * dom%pedlen%elts(EDGE*id+RT+1)
         u_dual_DG    = velo(EDGE*id+DG+1)   * dom%pedlen%elts(EDGE*id+DG+1)
         u_dual_UP    = velo(EDGE*id+UP+1)   * dom%pedlen%elts(EDGE*id+UP+1)
         u_dual_RT_W  = velo(EDGE*idW +RT+1) * dom%pedlen%elts(EDGE*idW +RT+1)
         u_dual_DG_SW = velo(EDGE*idSW+DG+1) * dom%pedlen%elts(EDGE*idSW+DG+1)         
         u_dual_UP_S  = velo(EDGE*idS +UP+1) * dom%pedlen%elts(EDGE*idS +UP+1)

         u_prim_RT    = velo(EDGE*id  +RT+1) * dom%len%elts(EDGE*id  +RT+1)
         u_prim_RT_N  = velo(EDGE*idN +RT+1) * dom%len%elts(EDGE*idN +RT+1)
         u_prim_RT_W  = velo(EDGE*idW +RT+1) * dom%len%elts(EDGE*idW +RT+1)
         u_prim_DG    = velo(EDGE*id  +DG+1) * dom%len%elts(EDGE*id  +DG+1)
         u_prim_DG_SW = velo(EDGE*idSW+DG+1) * dom%len%elts(EDGE*idSW+DG+1)
         u_prim_UP    = velo(EDGE*id  +UP+1) * dom%len%elts(EDGE*id  +UP+1)
         u_prim_UP_E  = velo(EDGE*idE +UP+1) * dom%len%elts(EDGE*idE +UP+1)
         u_prim_UP_S  = velo(EDGE*idS +UP+1) * dom%len%elts(EDGE*idS +UP+1)

         ! Potential vorticity
         circ_LORT   =   u_prim_RT   + u_prim_UP_E + u_prim_DG 
         ! Summed in the order of every other writer of this triangle (circ_S_UPLT at the node above and comp_SW), so its
         ! vorticity, PV and qe have the same bits whatever the writer, patch order or Domain layout
         circ_UPLT   = -(u_prim_RT_N + u_prim_DG   + u_prim_UP)

         pv_mass(1) = &
              rho_dz(0,        S_MASS) * dom%areas%elts(id_i  )%part(1) + &
              rho_dz(EAST,     S_MASS) * dom%areas%elts(idE_i )%part(3) + &
              rho_dz(NORTHEAST,S_MASS) * dom%areas%elts(idNE_i)%part(5)

         pv_mass(2) = &
              rho_dz(0,        S_MASS) * dom%areas%elts(id_i  )%part(2) + &
              rho_dz(NORTHEAST,S_MASS) * dom%areas%elts(idNE_i)%part(4) + &
              rho_dz(NORTH,    S_MASS) * dom%areas%elts(idN_i )%part(6)

         pv_LORT   = (dom%coriolis%elts(TRIAG*id +LORT+1) + circ_LORT  ) / pv_mass(1)
         pv_UPLT   = (dom%coriolis%elts(TRIAG*id +UPLT+1) + circ_UPLT  ) / pv_mass(2)

         call set_vort (TRIAG*id+LORT+1, circ_LORT)
         call set_vort (TRIAG*id+UPLT+1, circ_UPLT)

         ! The triangles LORT of node W and UPLT of node S: taken from that node if it is in this patch and was computed
         ! (TRIANGLES SHARED BY TWO NODES), else computed here
         if (kept_triangles (idW)) then
            pv_W_LORT = pv_patch(LORT,idW-offs(0))
         else
            u_prim_DG_W = velo(EDGE*idW+DG+1) * dom%len%elts(EDGE*idW+DG+1)
            circ_W_LORT = u_prim_RT_W + u_prim_UP + u_prim_DG_W
            pv_mass(3) = &
                 rho_dz(WEST, S_MASS) * dom%areas%elts(idW_i)%part(1) + &
                 rho_dz(0,    S_MASS) * dom%areas%elts(id_i )%part(3) + &
                 rho_dz(NORTH,S_MASS) * dom%areas%elts(idN_i)%part(5)
            pv_W_LORT = (dom%coriolis%elts(TRIAG*idW+LORT+1) + circ_W_LORT) / pv_mass(3)
            call set_vort (TRIAG*idW+LORT+1, circ_W_LORT)
         end if

         if (kept_triangles (idS)) then
            pv_S_UPLT = pv_patch(UPLT,idS-offs(0))
         else
            u_prim_DG_S = velo(EDGE*idS+DG+1) * dom%len%elts(EDGE*idS+DG+1)
            circ_S_UPLT = -(u_prim_RT + u_prim_DG_S + u_prim_UP_S)
            pv_mass(4) = &
                 rho_dz(SOUTH,S_MASS)  * dom%areas%elts(idS_i)%part(2) + &
                 rho_dz(EAST, S_MASS)  * dom%areas%elts(idE_i)%part(4) + &
                 rho_dz(0,    S_MASS)  * dom%areas%elts(id_i )%part(6)
            pv_S_UPLT = (dom%coriolis%elts(TRIAG*idS+UPLT+1) + circ_S_UPLT) / pv_mass(4)
            call set_vort (TRIAG*idS+UPLT+1, circ_S_UPLT)
         end if

         if (in_patch (id)) then
            pv_patch(LORT,id-offs(0)) = pv_LORT
            pv_patch(UPLT,id-offs(0)) = pv_UPLT
            pv_kept(id-offs(0)) = .true.
         end if

         qe(EDGE*id+RT+1) = interp (pv_S_UPLT, pv_LORT)
         qe(EDGE*id+DG+1) = interp (pv_UPLT,   pv_LORT)
         qe(EDGE*id+UP+1) = interp (pv_UPLT,   pv_W_LORT)
      end if

      if (itype == 0) then
         ! Kinetic energy (TRiSK formula) 
         ke(id_i) = (u_prim_UP   * u_dual_UP   + u_prim_DG    * u_dual_DG    + u_prim_RT   * u_dual_RT +  &
                     u_prim_UP_S * u_dual_UP_S + u_prim_DG_SW * u_dual_DG_SW + u_prim_RT_W * u_dual_RT_W) &
              * dom%areas%elts(id_i)%hex_inv/4

         ! Interpolate geopotential from interfaces to level
         Phi_k = interp (dom%geopot%elts(id_i), dom%geopot_lower%elts(id_i))

         ! Bernoulli function
         if (compressible) then 
            bernoulli(id_i) = ke(id_i) + Phi_k
         else
            bernoulli(id_i) = ke(id_i) + Phi_k + dom%press%elts(id_i) / (ref_density * phi_node (d, id_i, zlev))
         end if

         ! Exner function in incompressible case from geopotential
         if (.not. compressible) exner(id_i) = -Phi_k

         do v = scalars(1), scalars(2)
            physics_flux = physics_scalar_flux (q(:,1:zlevels), dom, id, idE, idNE, idN, v, zlev)

            horiz_flux(v)%data(d)%elts(EDGE*id+RT+1) = u_dual_RT * interp (rho_dz(0,v), rho_dz(EAST,     v)) + physics_flux(RT+1)
            horiz_flux(v)%data(d)%elts(EDGE*id+DG+1) = u_dual_DG * interp (rho_dz(0,v), rho_dz(NORTHEAST,v)) + physics_flux(DG+1)
            horiz_flux(v)%data(d)%elts(EDGE*id+UP+1) = u_dual_UP * interp (rho_dz(0,v), rho_dz(NORTH,    v)) + physics_flux(UP+1)
         end do
      end if
      if (do_SW) call comp_SW
    end subroutine comput


    subroutine comput_vort_only
      ! comput (itype 0 and 9) at a restriction-covered coarse node: the vorticity only, if it is read, with the same arithmetic
      ! as comput
      implicit none

      integer  :: v, d
      integer  :: idE, idN, idS, idW
      real(dp) :: circ_LORT, circ_UPLT, u_prim_RT_N, u_prim_UP_E
      real(dp) :: nan

      if (.not. (with_vort .or. ZERO_POISON_BUILD)) return

      d = dom%id + 1

      idN  = id+N
      idE  = id+E
      idS  = id+S
      idW  = id+W

      u_prim_RT    = velo(EDGE*id  +RT+1) * dom%len%elts(EDGE*id  +RT+1)
      u_prim_RT_N  = velo(EDGE*idN +RT+1) * dom%len%elts(EDGE*idN +RT+1)
      u_prim_RT_W  = velo(EDGE*idW +RT+1) * dom%len%elts(EDGE*idW +RT+1)
      u_prim_DG    = velo(EDGE*id  +DG+1) * dom%len%elts(EDGE*id  +DG+1)
      u_prim_DG_S  = velo(EDGE*idS +DG+1) * dom%len%elts(EDGE*idS +DG+1)
      u_prim_DG_W  = velo(EDGE*idW +DG+1) * dom%len%elts(EDGE*idW +DG+1)
      u_prim_UP    = velo(EDGE*id  +UP+1) * dom%len%elts(EDGE*id  +UP+1)
      u_prim_UP_E  = velo(EDGE*idE +UP+1) * dom%len%elts(EDGE*idE +UP+1)
      u_prim_UP_S  = velo(EDGE*idS +UP+1) * dom%len%elts(EDGE*idS +UP+1)

      circ_LORT   =   u_prim_RT   + u_prim_UP_E + u_prim_DG
      circ_UPLT   = -(u_prim_RT_N + u_prim_DG   + u_prim_UP)
      circ_W_LORT =   u_prim_RT_W + u_prim_UP   + u_prim_DG_W
      circ_S_UPLT = -(u_prim_RT   + u_prim_DG_S + u_prim_UP_S)

      call set_vort (TRIAG*id +LORT+1, circ_LORT)
      call set_vort (TRIAG*id +UPLT+1, circ_UPLT)
      call set_vort (TRIAG*idW+LORT+1, circ_W_LORT)
      call set_vort (TRIAG*idS+UPLT+1, circ_S_UPLT)

      if (ZERO_POISON_BUILD) then
         nan = ieee_value (1.0_dp, ieee_quiet_nan)
         qe(EDGE*id+RT+1:EDGE*id+UP+1) = nan
         if (itype == 9) return
         ke(id+1)        = nan
         bernoulli(id+1) = nan
         if (.not. compressible) exner(id+1) = nan
         do v = scalars(1), scalars(2)
            horiz_flux(v)%data(d)%elts(EDGE*id+RT+1:EDGE*id+UP+1) = nan
         end do
      end if
    end subroutine comput_vort_only


    subroutine comp_SW
      
      implicit none
      
      integer  :: d, idS, idSW, idW
      integer  :: id_i, idS_i, idSW_i, idW_i, k, m
      integer  :: id_rhodz(0:SOUTHWEST)
      real(dp) :: circ_SW_LORT, circ_SW_UPLT, u_prim_RT_SW, u_prim_UP_SW, dz, dz0
      real(dp) :: csq(0:EDGE), phi(0:EDGE)
      real(dp) :: le(EDGE), pe(EDGE) ! primal and dual lengths of the edges W, SW and S
      real(dp) :: pv_mass(2)

      d = dom%id + 1

      idW  = id+W
      idSW = id+SW
      idS  = id+S

      id_i   = id+1
      idW_i  = idW+1
      idSW_i = idSW+1
      idS_i  = idS+1

      if ((itype == 2 .or. itype == 3) .and. mode_split) then ! only these use phi
         phi(0) = phi_node (d, id_i,   zlevels)
         phi(1) = phi_node (d, idW_i,  zlevels)
         phi(2) = phi_node (d, idSW_i, zlevels)
         phi(3) = phi_node (d, idS_i,  zlevels)
      else
         phi = 1.0_dp
      end if

      if (itype == 1) then ! scalar gradient flux
         le = [dom%len%elts   (EDGE*idW+RT+1), dom%len%elts   (EDGE*idSW+DG+1), dom%len%elts   (EDGE*idS+UP+1)]
         pe = [dom%pedlen%elts(EDGE*idW+RT+1), dom%pedlen%elts(EDGE*idSW+DG+1), dom%pedlen%elts(EDGE*idS+UP+1)]
         do m = 1, n_flux_blk
            associate (x => flux_blk(m)%x, flux => flux_blk(m)%flux)
              flux(EDGE*idW +RT+1) = -(x(idW_i) - x(id_i))   / le(RT+1) * pe(RT+1)
              flux(EDGE*idSW+DG+1) = -(x(id_i)  - x(idSW_i)) / le(DG+1) * pe(DG+1)
              flux(EDGE*idS +UP+1) = -(x(idS_i) - x(id_i))   / le(UP+1) * pe(UP+1)
            end associate
         end do
      elseif (itype == 2) then ! external pressure gradient flux, (H + eta^n) grad(eta^(n+1)) * edge_length, in elliptic operator
         csq(0) = abs (topography%data(d)%elts(id_i))   * phi(0) + mass(id_i)
         csq(1) = abs (topography%data(d)%elts(idW_i))  * phi(1) + mass(idW_i)
         csq(2) = abs (topography%data(d)%elts(idSW_i)) * phi(2) + mass(idSW_i)
         csq(3) = abs (topography%data(d)%elts(idS_i))  * phi(3) + mass(idS_i)
         csq = grav_accel * csq

         h_flux(EDGE*idW+RT+1)  = - interp (csq(0), csq(1)) * &
              (scalar(idW_i)/phi(1) - scalar(id_i)/phi(0))/dom%len%elts(EDGE*idW+RT+1) * dom%pedlen%elts(EDGE*idW+RT+1)
         
         h_flux(EDGE*idSW+DG+1) = - interp (csq(0), csq(2)) * &
              (scalar(id_i)/phi(0)  - scalar(idSW_i)/phi(2))/dom%len%elts(EDGE*idSW+DG+1) * dom%pedlen%elts(EDGE*idSW+DG+1) 

         h_flux(EDGE*idS+UP+1)  = - interp (csq(0), csq(3)) * &
              (scalar(idS_i)/phi(3) - scalar(id_i)/phi(0))/dom%len%elts(EDGE*idS+UP+1) * dom%pedlen%elts(EDGE*idS+UP+1)
      elseif (itype == 3) then ! external pressure gradient
         h_flux(EDGE*idW+RT+1)  = - grav_accel * (scalar(idW_i)/phi(1) - scalar(id_i)/phi(0))   / dom%len%elts(EDGE*idW+RT+1) 
         h_flux(EDGE*idSW+DG+1) = - grav_accel * (scalar(id_i)/phi(0)  - scalar(idSW_i)/phi(2)) / dom%len%elts(EDGE*idSW+DG+1) 
         h_flux(EDGE*idS+UP+1)  = - grav_accel * (scalar(idS_i)/phi(3) - scalar(id_i)/phi(0))   / dom%len%elts(EDGE*idS+UP+1)
      elseif (itype == 4) then ! sum vertical flux
         h_flux(EDGE*idW+RT+1)  = 0.0_dp
         h_flux(EDGE*idSW+DG+1) = 0.0_dp
         h_flux(EDGE*idS+UP+1)  = 0.0_dp
         do k = 1, zlevels
            dz0 = q(S_MASS,k)%data(d)%elts(id_i) + sol_mean(S_MASS,k)%data(d)%elts(id_i)

            dz = interp (dz0, q(S_MASS,k)%data(d)%elts(idW_i) + sol_mean(S_MASS,k)%data(d)%elts(idW_i))
            h_flux(EDGE*idW+RT+1) = h_flux(EDGE*idW+RT+1) + q(S_VELO,k)%data(d)%elts(EDGE*idW+RT+1) * dz

            dz = interp (dz0, q(S_MASS,k)%data(d)%elts(idSW_i) + sol_mean(S_MASS,k)%data(d)%elts(idSW_i))
            h_flux(EDGE*idSW+DG+1) = h_flux(EDGE*idSW+DG+1) + q(S_VELO,k)%data(d)%elts(EDGE*idSW+DG+1) * dz

            dz = interp (dz0, q(S_MASS,k)%data(d)%elts(idS_i) + sol_mean(S_MASS,k)%data(d)%elts(idS_i))
            h_flux(EDGE*idS+UP+1) = h_flux(EDGE*idS+UP+1) + q(S_VELO,k)%data(d)%elts(EDGE*idS+UP+1) * dz
         end do
         h_flux(EDGE*idW+RT+1)  = h_flux(EDGE*idW+RT+1)  * dom%pedlen%elts(EDGE*idW+RT+1) 
         h_flux(EDGE*idSW+DG+1) = h_flux(EDGE*idSW+DG+1) * dom%pedlen%elts(EDGE*idSW+DG+1) 
         h_flux(EDGE*idS+UP+1)  = h_flux(EDGE*idS+UP+1)  * dom%pedlen%elts(EDGE*idS+UP+1)  
      elseif (itype == 5) then ! divu
         do m = 1, n_flux_blk
            associate (u => flux_blk(m)%x, flux => flux_blk(m)%flux)
              flux(EDGE*idW +RT+1) = u(EDGE*idW +RT+1) * dom%pedlen%elts(EDGE*idW +RT+1)
              flux(EDGE*idSW+DG+1) = u(EDGE*idSW+DG+1) * dom%pedlen%elts(EDGE*idSW+DG+1)
              flux(EDGE*idS +UP+1) = u(EDGE*idS +UP+1) * dom%pedlen%elts(EDGE*idS +UP+1)
            end associate
         end do
      elseif (itype == 7) then ! mass flux for vertical velocity
         dz0 = mass(id+1) + mean_m(id+1)

         dz = interp (dz0, mass(idW+1) + mean_m(idW+1)) 
         h_flux(EDGE*idW+RT+1) = velo(EDGE*idW+RT+1) * dom%pedlen%elts(EDGE*idW+RT+1) * dz

         dz = interp (dz0, mass(idSW+1) + mean_m(idSW+1)) 
         h_flux(EDGE*idSW+DG+1) = velo(EDGE*idSW+DG+1) * dom%pedlen%elts(EDGE*idSW+DG+1) * dz

         dz = interp (dz0, mass(idS+1) + mean_m(idS+1))
         h_flux(EDGE*idS+UP+1) = velo(EDGE*idS+UP+1) * dom%pedlen%elts(EDGE*idS+UP+1) * dz
      elseif (itype == 8) then ! vorticity
         do m = 1, n_flux_blk
            associate (u => flux_blk(m)%x, vort => flux_blk(m)%flux)
              u_prim_RT_W  = u(EDGE*idW +RT+1) * dom%len%elts(EDGE*idW +RT+1)
              u_prim_RT_SW = u(EDGE*idSW+RT+1) * dom%len%elts(EDGE*idSW+RT+1)
              u_prim_DG_SW = u(EDGE*idSW+DG+1) * dom%len%elts(EDGE*idSW+DG+1)
              u_prim_UP_S  = u(EDGE*idS +UP+1) * dom%len%elts(EDGE*idS +UP+1)
              u_prim_UP_SW = u(EDGE*idSW+UP+1) * dom%len%elts(EDGE*idSW+UP+1)

              circ_SW_LORT =   u_prim_RT_SW + u_prim_UP_S  + u_prim_DG_SW
              circ_SW_UPLT = -(u_prim_RT_W  + u_prim_DG_SW + u_prim_UP_SW)

              vort(TRIAG*idSW+LORT+1) = circ_SW_LORT / dom%triarea%elts(TRIAG*idSW+LORT+1)
              vort(TRIAG*idSW+UPLT+1) = circ_SW_UPLT / dom%triarea%elts(TRIAG*idSW+UPLT+1)
            end associate
         end do
      elseif (itype == 0 .or. itype == 9) then ! standard; vorticity and potential vorticity only
         id_rhodz = [ id, id, id, idS, idW, id, id, idSW ]
         do v = scalars(1), scalars(2)
            rho_dz(0:SOUTHWEST,v) = q(v,zlev)%data(d)%elts(id_rhodz+1) + sol_mean(v,zlev)%data(d)%elts(id_rhodz+1)
         end do

         u_prim_RT_W  = velo(EDGE*idW +RT+1) * dom%len%elts(EDGE*idW +RT+1)
         u_prim_DG_SW = velo(EDGE*idSW+DG+1) * dom%len%elts(EDGE*idSW+DG+1)
         u_prim_UP_S  = velo(EDGE*idS +UP+1) * dom%len%elts(EDGE*idS +UP+1)
         u_prim_RT_SW = velo(EDGE*idSW+RT+1) * dom%len%elts(EDGE*idSW+RT+1)
         u_prim_UP_SW = velo(EDGE*idSW+UP+1) * dom%len%elts(EDGE*idSW+UP+1)

         ! Potential vorticity
         circ_SW_LORT =   u_prim_RT_SW + u_prim_UP_S  + u_prim_DG_SW
         circ_SW_UPLT = -(u_prim_RT_W  + u_prim_DG_SW + u_prim_UP_SW)

         pv_mass(1) = &
              rho_dz(SOUTHWEST,S_MASS) * dom%areas%elts(idSW_i)%part(1) + &
              rho_dz(SOUTH,    S_MASS) * dom%areas%elts(idS_i )%part(3) + &
              rho_dz(0,        S_MASS) * dom%areas%elts(id_i  )%part(5)

         pv_mass(2) = &
              rho_dz(SOUTHWEST,S_MASS) * dom%areas%elts(idSW_i)%part(2) + &
              rho_dz(0,        S_MASS) * dom%areas%elts(id_i  )%part(4) + &
              rho_dz(WEST,     S_MASS) * dom%areas%elts(idW_i )%part(6)

         pv_SW_LORT = (dom%coriolis%elts(TRIAG*idSW+LORT+1) + circ_SW_LORT) / pv_mass(1)
         pv_SW_UPLT = (dom%coriolis%elts(TRIAG*idSW+UPLT+1) + circ_SW_UPLT) / pv_mass(2)

         qe(EDGE*idW +RT+1) = interp (pv_W_LORT , pv_SW_UPLT)
         qe(EDGE*idSW+DG+1) = interp (pv_SW_LORT, pv_SW_UPLT)
         qe(EDGE*idS +UP+1) = interp (pv_SW_LORT, pv_S_UPLT)

         call set_vort (TRIAG*idSW+LORT+1, circ_SW_LORT)
         call set_vort (TRIAG*idSW+UPLT+1, circ_SW_UPLT)
      end if

      if (itype == 0) then
         ! Scalar fluxes
         do v = scalars(1), scalars(2)
            physics_flux = physics_scalar_flux (q(:,1:zlevels), dom, id, idW, idSW, idS, v, zlev, .true.)

            horiz_flux(v)%data(d)%elts(EDGE*idW+RT +1) = u_dual_RT_W  * interp (rho_dz(0,v), rho_dz(WEST,     v)) &
                 + physics_flux(RT+1)
            
            horiz_flux(v)%data(d)%elts(EDGE*idSW+DG+1) = u_dual_DG_SW * interp (rho_dz(0,v), rho_dz(SOUTHWEST,v)) &
                 + physics_flux(DG+1)
            
            horiz_flux(v)%data(d)%elts(EDGE*idS+UP +1) = u_dual_UP_S  * interp (rho_dz(0,v), rho_dz(SOUTH,    v)) &
                 + physics_flux(UP+1)
         end do
      end if
    end subroutine comp_SW
  end subroutine step1


  subroutine post_step1 (dom, p, c, offs, dims, zlev)
    ! Correct values for vorticity and qe at pentagon points: the circulation, mass and Coriolis term of the merged triangle
    ! (init_mod/merged_triangle), whose two halves both hold the values of the whole triangle
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, c, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id, idS, idW, idSW, idN, idE, idNE
    integer  :: id_rhodz(8)
    real(dp) :: circ_LORT, circ_UPLT, circ_S_UPLT, circ_SW_LORT, circ_SW_UPLT, circ_W_LORT
    real(dp) :: pv_LORT, pv_UPLT, pv_S_UPLT, pv_SW_LORT, pv_SW_UPLT, pv_W_LORT
    real(dp) :: u_prim_RT, u_prim_RT_N, u_prim_RT_SW, u_prim_RT_W
    real(dp) :: u_prim_DG_SW, u_prim_UP, u_prim_UP_S, u_prim_UP_SW
    real(dp) :: pv_mass(3)
    real(dp) :: rho_dz(0:N_BDRY) 

    ! Parts 4, 5 of hexagon IJMINUS  (lower left corner of lozenge) combined to form pentagon
    ! Note that pedlen(EDGE*idSW+DG+1) = 0 in this case
    if (c == IJMINUS) then
       id   = idx ( 0,  0, offs, dims)
       idN  = idx ( 0,  1, offs, dims)
       idE  = idx ( 1,  0, offs, dims)      
       idS  = idx ( 0, -1, offs, dims)
       idW  = idx (-1,  0, offs, dims)
       idSW = idx (-1, -1, offs, dims)

       id_rhodz = [ id, idN, idE, idS, idW, id, id, idSW ]
       rho_dz(0:SOUTHWEST) = mass(id_rhodz+1) + mean_m(id_rhodz+1)

       u_prim_RT_W  = velo(EDGE*idW +RT+1) * dom%len%elts(EDGE*idW +RT+1)
       u_prim_RT_SW = velo(EDGE*idSW+RT+1) * dom%len%elts(EDGE*idSW+RT+1) 
       u_prim_UP_S  = velo(EDGE*idS +UP+1) * dom%len%elts(EDGE*idS +UP+1)

       circ_SW_LORT = u_prim_UP_S - u_prim_RT_W + u_prim_RT_SW
       circ_W_LORT  = vort(TRIAG*idW+LORT+1) * dom%triarea%elts(TRIAG*idW+LORT+1)
       circ_S_UPLT  = vort(TRIAG*idS+UPLT+1) * dom%triarea%elts(TRIAG*idS+UPLT+1)

       vort(TRIAG*idSW+LORT+1) = circ_SW_LORT / dom%triarea%elts(TRIAG*idSW+LORT+1)
       vort(TRIAG*idSW+UPLT+1) = vort(TRIAG*idSW+LORT+1)

       pv_mass(1) = &
            rho_dz(WEST)  * dom%areas%elts(idW+1)%part(6) + &
            rho_dz(0)     * sum(dom%areas%elts(id+1)%part(4:5)) + &
            rho_dz(SOUTH) * dom%areas%elts(idS+1)%part(3)
      
       pv_mass(2) = &
            rho_dz(WEST)  * dom%areas%elts(idW+1)%part(1) + &
            rho_dz(0)     * dom%areas%elts(id+1)%part(3) + &
            rho_dz(NORTH) * dom%areas%elts(idN+1)%part(5)
       
       pv_mass(3) = &
            rho_dz(SOUTH) * dom%areas%elts(idS+1)%part(2) + &
            rho_dz(EAST)  * dom%areas%elts(idE+1)%part(4) + &
            rho_dz(0)     * dom%areas%elts(id+1)%part(6)

       pv_SW_LORT = (dom%coriolis%elts(TRIAG*idSW+LORT+1) + circ_SW_LORT) / pv_mass(1)
       pv_W_LORT  = (dom%coriolis%elts(TRIAG*idW+LORT +1) + circ_W_LORT ) / pv_mass(2)
       pv_S_UPLT  = (dom%coriolis%elts(TRIAG*idS+UPLT +1) + circ_S_UPLT ) / pv_mass(3)

       pv_SW_UPLT = pv_SW_LORT

       qe(EDGE*idW+RT+1) = interp (pv_W_LORT, pv_SW_UPLT)
       qe(EDGE*idS+UP+1) = interp (pv_S_UPLT, pv_SW_LORT)
    end if

    ! Parts 5, 6 of hexagon IPLUSJMINUS (lower right corner of lozenge) combined to form pentagon
    ! Note that pedlen(EDGE*idS+UP+1) = 0 in this case
    if (c == IPLUSJMINUS) then 
       id   = idx (PATCH_SIZE,    0, offs, dims)
       idE  = idx (PATCH_SIZE+1,  0, offs, dims)
       idS  = idx (PATCH_SIZE,   -1, offs, dims)
       idW  = idx (PATCH_SIZE-1,  0, offs, dims)
       idNE = idx (PATCH_SIZE+1,  1, offs, dims)
       idSW = idx (PATCH_SIZE-1, -1, offs, dims)

       id_rhodz = [ id, id, idE, idS, idW, idNE, id, idSW ]
       rho_dz(0:SOUTHWEST) = mass(id_rhodz+1) + mean_m(id_rhodz+1)

       u_prim_RT_SW = velo(EDGE*idSW+RT+1) * dom%len%elts(EDGE*idSW+RT+1)
       u_prim_DG_SW = velo(EDGE*idSW+DG+1) * dom%len%elts(EDGE*idSW+DG+1)
       u_prim_RT    = velo(EDGE*id  +RT+1) * dom%len%elts(EDGE*id  +RT+1)

       circ_SW_LORT = - u_prim_RT + u_prim_RT_SW + u_prim_DG_SW
       circ_LORT    = vort(TRIAG*id  +LORT+1) * dom%triarea%elts(TRIAG*id  +LORT+1)
       circ_SW_UPLT = vort(TRIAG*idSW+UPLT+1) * dom%triarea%elts(TRIAG*idSW+UPLT+1)
       
       vort(TRIAG*idSW+LORT+1) = circ_SW_LORT / dom%triarea%elts(TRIAG*idSW+LORT+1)
       vort(TRIAG*idS +UPLT+1) = vort(TRIAG*idSW+LORT+1)

       pv_mass(1) = &
            rho_dz(SOUTHWEST) * dom%areas%elts(idSW+1)%part(1) + &
            rho_dz(EAST)      * dom%areas%elts(idE +1)%part(4) + &
            rho_dz(0)         * sum(dom%areas%elts(id+1)%part(5:6))

       pv_mass(2) = &
            rho_dz(0)         * dom%areas%elts(id  +1)%part(1) + &
            rho_dz(EAST)      * dom%areas%elts(idE +1)%part(3) + &
            rho_dz(NORTHEAST) * dom%areas%elts(idNE+1)%part(5)

       pv_mass(3) = &
            rho_dz(SOUTHWEST) * dom%areas%elts(idSW+1)%part(2) + &
            rho_dz(0)         * dom%areas%elts(id  +1)%part(4) + &
            rho_dz(WEST)      * dom%areas%elts(idW +1)%part(6)

       pv_SW_LORT = (dom%coriolis%elts(TRIAG*idSW+LORT+1) + circ_SW_LORT) / pv_mass(1)
       pv_LORT    = (dom%coriolis%elts(TRIAG*id+LORT  +1) + circ_LORT   ) / pv_mass(2)
       pv_SW_UPLT = (dom%coriolis%elts(TRIAG*idSW+UPLT+1) + circ_SW_UPLT) / pv_mass(3)

       pv_S_UPLT = pv_SW_LORT

       qe(EDGE*id  +RT+1) = interp (pv_S_UPLT,  pv_LORT)
       qe(EDGE*idSW+DG+1) = interp (pv_SW_LORT, pv_SW_UPLT)
    end if

    ! Parts 3, 4 of hexagon IMINUSJPLUS (upper left corner of lozenge) combined to form pentagon
    ! Note that pedlen(EDGE*idW+RT+1) = 0 in this case
    if (c == IMINUSJPLUS) then
       id   = idx ( 0, PATCH_SIZE,   offs, dims)
       idN  = idx ( 0, PATCH_SIZE+1, offs, dims)
       idS  = idx ( 0, PATCH_SIZE-1, offs, dims)
       idW  = idx (-1, PATCH_SIZE,   offs, dims)
       idNE = idx ( 1, PATCH_SIZE+1, offs, dims)
       idSW = idx (-1, PATCH_SIZE-1, offs, dims)

       id_rhodz = [ id, idN, id, idS, idW, idNE, id, idSW ]
       rho_dz(0:SOUTHWEST) = mass(id_rhodz+1) + mean_m(id_rhodz+1)

       u_prim_UP    = velo(EDGE*id  +UP+1) * dom%len%elts(EDGE*id  +UP+1)
       u_prim_DG_SW = velo(EDGE*idSW+DG+1) * dom%len%elts(EDGE*idSW+DG+1)
       u_prim_UP_SW = velo(EDGE*idSW+UP+1) * dom%len%elts(EDGE*idSW+UP+1)

       circ_SW_UPLT = u_prim_UP - u_prim_DG_SW - u_prim_UP_SW
       circ_UPLT    = vort(TRIAG*id  +UPLT+1) * dom%triarea%elts(TRIAG*id  +UPLT+1)
       circ_SW_LORT = vort(TRIAG*idSW+LORT+1) * dom%triarea%elts(TRIAG*idSW+LORT+1)

       vort(TRIAG*idSW+UPLT+1) = circ_SW_UPLT / dom%triarea%elts(TRIAG*idSW+UPLT+1)  
       vort(TRIAG*idW +LORT+1) = vort(TRIAG*idSW+UPLT+1)

       pv_mass(1) = &
            rho_dz(SOUTHWEST) * dom%areas%elts(idSW+1)%part(2) + &
            rho_dz(0)         * sum(dom%areas%elts(id+1)%part(3:4)) + &
            rho_dz(NORTH)     * dom%areas%elts(idN+1)%part(5)

       pv_mass(2) = &
            rho_dz(0)         * dom%areas%elts(id  +1)%part(2) + &
            rho_dz(NORTHEAST) * dom%areas%elts(idNE+1)%part(4) + &
            rho_dz(NORTH)     * dom%areas%elts(idN +1)%part(6)

       pv_mass(3) = &
            rho_dz(SOUTHWEST) * dom%areas%elts(idSW+1)%part(1) + &
            rho_dz(SOUTH)     * dom%areas%elts(idS +1)%part(3) + &
            rho_dz(0)         * dom%areas%elts(id  +1)%part(5)
       
       pv_SW_UPLT = (dom%coriolis%elts(TRIAG*idSW+UPLT+1) + circ_SW_UPLT) / pv_mass(1)
       pv_UPLT    = (dom%coriolis%elts(TRIAG*id+UPLT  +1) + circ_UPLT   ) / pv_mass(2)
       pv_SW_LORT = (dom%coriolis%elts(TRIAG*idSW+LORT+1) + circ_SW_LORT) / pv_mass(3)           

       pv_W_LORT = pv_SW_UPLT

       qe(EDGE*id  +UP+1) = interp (pv_W_LORT,  pv_UPLT)
       qe(EDGE*idSW+DG+1) = interp (pv_SW_LORT, pv_SW_UPLT)
    end if

    ! Parts 1, 2 of hexagon IJPLUS (upper right corner of lozenge) combined to form pentagon
    ! Note that pedlen(EDGE*id+DG+1) = 0 in this case
    if (c == IJPLUS) then 
       id  = idx (PATCH_SIZE,   PATCH_SIZE,   offs, dims)
       idN = idx (PATCH_SIZE,   PATCH_SIZE+1, offs, dims)
       idE = idx (PATCH_SIZE+1, PATCH_SIZE,   offs, dims)
       idS = idx (PATCH_SIZE,   PATCH_SIZE-1, offs, dims)
       idW = idx (PATCH_SIZE-1, PATCH_SIZE,   offs, dims)

       id_rhodz(1:5) = [ id, idN, idE, idS, idW ]
       rho_dz(0:WEST) = mass(id_rhodz(1:5)+1) + mean_m(id_rhodz(1:5)+1)

       u_prim_RT   = velo(EDGE*id +RT+1) * dom%len%elts(EDGE*id +RT+1)
       u_prim_RT_N = velo(EDGE*idN+RT+1) * dom%len%elts(EDGE*idN+RT+1)
       u_prim_UP   = velo(EDGE*id +UP+1) * dom%len%elts(EDGE*id +UP+1)

       circ_LORT   = u_prim_RT - u_prim_RT_N - u_prim_UP
       circ_W_LORT = vort(TRIAG*idW+LORT+1) * dom%triarea%elts(TRIAG*idW+LORT+1)
       circ_S_UPLT = vort(TRIAG*idS+UPLT+1) * dom%triarea%elts(TRIAG*idS+UPLT+1)

       vort(TRIAG*id+LORT+1) = circ_LORT / dom%triarea%elts(TRIAG*id+LORT+1)
       vort(TRIAG*id+UPLT+1) = vort(TRIAG*id+LORT+1)

       pv_mass(1) = &
            rho_dz(EAST)  * dom%areas%elts(idE+1)%part(3) + &
            rho_dz(0)     * sum(dom%areas%elts(id+1)%part(1:2)) + &
            rho_dz(NORTH) * dom%areas%elts(idN+1)%part(6)

       pv_mass(2) = &
            rho_dz(WEST)  * dom%areas%elts(idW+1)%part(1) + &
            rho_dz(0)     * dom%areas%elts(id +1)%part(3) + &
            rho_dz(NORTH) * dom%areas%elts(idN+1)%part(5)

       pv_mass(3) = &
            rho_dz(SOUTH) * dom%areas%elts(idS+1)%part(2) + &
            rho_dz(EAST)  * dom%areas%elts(idE+1)%part(4) + &
            rho_dz(0)     * dom%areas%elts(id +1)%part(6)

       pv_LORT   = (dom%coriolis%elts(TRIAG*id+LORT +1) + circ_LORT  ) / pv_mass(1)                   
       pv_W_LORT = (dom%coriolis%elts(TRIAG*idW+LORT+1) + circ_W_LORT) / pv_mass(2)
       pv_S_UPLT = (dom%coriolis%elts(TRIAG*idS+UPLT+1) + circ_S_UPLT) / pv_mass(3)

       pv_UPLT = pv_LORT

       qe(EDGE*id+RT+1) = interp (pv_LORT, pv_S_UPLT)
       qe(EDGE*id+UP+1) = interp (pv_UPLT, pv_W_LORT)
    end if
  end subroutine post_step1


  subroutine flux_div (dom, i, j, zlev, offs, dims)
    ! Divergence of the fluxes: + div (flux) (PLUS_DIV of cpt_or_restr_flux) (BLOCKS OF FIELDS)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id, idS, idSW, idW, m
    real(dp) :: hex_inv

    id   = idx (i,   j,   offs, dims)
    idS  = idx (i,   j-1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    hex_inv = dom%areas%elts(id+1)%hex_inv

    do m = 1, n_flux_blk
       flux_blk(m)%div(id+1) = div_at (flux_blk(m)%flux, id, idW, idS, idSW, hex_inv)
    end do
  end subroutine flux_div


  subroutine scalar_trend (dom, i, j, zlev, offs, dims)
    ! Tendencies of scalars from their fluxes: - div (flux) (MINUS_DIV of cpt_or_restr_flux) (BLOCKS OF FIELDS)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, m

    call flux_div (dom, i, j, zlev, offs, dims)
    id = idx (i, j, offs, dims)
    do m = 1, n_flux_blk
       flux_blk(m)%div(id+1) = - flux_blk(m)%div(id+1)
    end do
  end subroutine scalar_trend


  subroutine set_flux_block_0 (flux, d, x)
    ! The block of fields is one flux on Domain d and the field x it is computed from
    implicit none
    type(Float_Field), intent(in), target :: flux, x
    integer,           intent(in)         :: d

    n_flux_blk = 1
    flux_blk(1)%flux => flux%data(d)%elts
    flux_blk(1)%x    => x%data(d)%elts
  end subroutine set_flux_block_0


  subroutine set_flux_block_1 (flux, k1, d, x)
    ! The block of fields is layers k1, k1+1, .. (at most MAX_FLUX_BLOCK) of flux and x on Domain d
    implicit none
    type(Float_Field), intent(in), target :: flux(:), x(:)
    integer,           intent(in)         :: d, k1

    integer :: m

    n_flux_blk = min (MAX_FLUX_BLOCK, size (flux)-k1+1)
    do m = 1, n_flux_blk
       flux_blk(m)%flux => flux(k1+m-1)%data(d)%elts
       flux_blk(m)%x    => x(k1+m-1)%data(d)%elts
    end do
  end subroutine set_flux_block_1


  subroutine set_flux_block_2 (flux, k1, d, x, div)
    ! The block of fields is every variable of layers k1, k1+1, .. on Domain d (at most MAX_FLUX_BLOCK/number of variables
    ! layers): the fluxes with the fields x they are computed from or their divergences div
    implicit none
    type(Float_Field), intent(in), target           :: flux(:,:)
    integer,           intent(in)                   :: d, k1
    type(Float_Field), intent(in), target, optional :: x(:,:), div(:,:)

    integer :: k, v

    n_flux_blk = 0
    do k = k1, min (k1 + MAX_FLUX_BLOCK/size (flux,1) - 1, size (flux,2))
       do v = 1, size (flux,1)
          n_flux_blk = n_flux_blk + 1
          flux_blk(n_flux_blk)%flux => flux(v,k)%data(d)%elts
          if (present (x))   flux_blk(n_flux_blk)%x   => x(v,k)%data(d)%elts
          if (present (div)) flux_blk(n_flux_blk)%div => div(v,k)%data(d)%elts
       end do
    end do
  end subroutine set_flux_block_2


  subroutine du_physics (dom, i, j, zlev, offs, dims)
    ! The test case's source of the velocity trend (physics_velo_source) of one layer, edge integrated: dvelo, which du_trend
    ! completes
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id
    real(dp) :: physics(EDGE)
    
    id = idx (i, j, offs, dims)
    if (.not. kept_owner (dom, id)) return ! KEPT EDGES
    if (rskip_on) then
       if (btest (rskip(id+1), RSKIP_GRAD)) return
    end if

    physics = physics_velo_source (dom, i, j, zlev, offs, dims)
    dvelo(EDGE*id+RT+1:EDGE*id+UP+1) = physics * dom%len%elts(EDGE*id+RT+1:EDGE*id+UP+1)
  end subroutine du_physics


  subroutine du_trend (dom, i, j, physics, offs, dims)
    ! Velocity trend: - Qperp + physics (du_physics, already in dvelo; zero if the argument physics = 0), edge integrated [Aechtner
    ! thesis page 56, Kevlahan, Dubos and Aechtner (2015)], and the gradients of Bernoulli and Exner [DYNAMICO (23)-(25)]
    ! (BLOCKS OF FIELDS)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, physics
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer             :: e, id, id_i, idE_i, idN_i, idNE_i, m
    real(dp)            :: gradB(EDGE), gradE(EDGE), le(EDGE), phys(EDGE), Q(EDGE), theta_e(EDGE)
    real(dp)            :: theta(0:EDGE) ! at nodes id, idE, idNE, idN
    type(Qperp_Stencil) :: st

    id = idx (i, j, offs, dims)
    if (.not. kept_owner (dom, id)) return ! KEPT EDGES

    ! Restricted parent edges (RESTRICTION-COVERED COARSE WORK): restrict_velocity_trend sets the trend
    if (rskip_on) then
       if (btest (rskip(id+1), RSKIP_GRAD)) then
          if (ZERO_POISON_BUILD) then
             do m = 1, n_velo_blk
                velo_blk(m)%dvelo(EDGE*id+RT+1:EDGE*id+UP+1) = ieee_value (1.0_dp, ieee_quiet_nan)
             end do
          end if
          return
       end if
    end if
    
    id_i   = id + 1
    idE_i  = idx (i+1, j,   offs, dims) + 1
    idNE_i = idx (i+1, j+1, offs, dims) + 1
    idN_i  = idx (i,   j+1, offs, dims) + 1
    le     = dom%len%elts(EDGE*id+RT+1:EDGE*id+UP+1)
    st     = Qperp_at (dom, i, j, offs, dims)
    phys   = 0.0_dp

    do m = 1, n_velo_blk
       associate (b => velo_blk(m))
         Q = Qperp_sum (st, b%h_mflux, b%qe)
         if (physics /= 0) phys = b%dvelo(EDGE*id+RT+1:EDGE*id+UP+1)

         ! See DYNAMICO between (23)-(25), geopotential still known from step1_up
         ! the theta multiplying the Exner gradient is the edge-averaged non-mass-weighted potential temperature
         theta(0) = (b%mean_t(id_i)   + b%temp(id_i))   / (b%mean_m(id_i)   + b%mass(id_i))
         theta(1) = (b%mean_t(idE_i)  + b%temp(idE_i))  / (b%mean_m(idE_i)  + b%mass(idE_i))
         theta(2) = (b%mean_t(idNE_i) + b%temp(idNE_i)) / (b%mean_m(idNE_i) + b%mass(idNE_i))
         theta(3) = (b%mean_t(idN_i)  + b%temp(idN_i))  / (b%mean_m(idN_i)  + b%mass(idN_i))

         ! Interpolate potential temperature to edges
         theta_e(RT+1) = interp (theta(0), theta(1))
         theta_e(DG+1) = interp (theta(0), theta(2))
         theta_e(UP+1) = interp (theta(0), theta(3))

         ! Calculate gradients
         gradB(RT+1) = (b%bernoulli(idE_i) - b%bernoulli(id_i))   / le(RT+1)
         gradB(DG+1) = (b%bernoulli(id_i)  - b%bernoulli(idNE_i)) / le(DG+1)
         gradB(UP+1) = (b%bernoulli(idN_i) - b%bernoulli(id_i))   / le(UP+1)

         gradE(RT+1) = (b%exner(idE_i) - b%exner(id_i))   / le(RT+1)
         gradE(DG+1) = (b%exner(id_i)  - b%exner(idNE_i)) / le(DG+1)
         gradE(UP+1) = (b%exner(idN_i) - b%exner(id_i))   / le(UP+1)

         ! Trend
         do e = 1, EDGE
            b%dvelo(EDGE*id+e) = (- Q(e) + phys(e)) / le(e) - gradB(e) - theta_e(e) * gradE(e)
         end do
       end associate
    end do
  end subroutine du_trend


  function Qperp (dom, i, j, zlev, offs, dims) result(val)
    ! Compute energy-conserving edge integrated Qperp [Aechtner thesis page 44] of the mass flux h_mflux and qe
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val(EDGE)
    
    val = Qperp_sum (Qperp_at (dom, i, j, offs, dims), h_mflux, qe)
  end function Qperp


  function Qperp_at (dom, i, j, offs, dims) result(st)
    ! The edges and weights of Qperp at the edges of node (i,j): five edges of its own hexagon, then five of the one across the edge
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: i, j
    integer,      intent(in) :: offs(N_BDRY+1)
    integer,      intent(in) :: dims(2,N_BDRY+1)
    type(Qperp_Stencil)      :: st

    integer  :: c, e, idE, idN, idNE, idNW, idS, idSE, idSW, idW
    real(dp) :: wgt1(EDGE,5), wgt2(EDGE,5) ! weights of the hexagon of the node and of the hexagon across each edge

    c    = EDGE*idx (i,   j,   offs, dims) + 1
    idNW = EDGE*idx (i-1, j+1, offs, dims) + 1
    idN  = EDGE*idx (i,   j+1, offs, dims) + 1
    idNE = EDGE*idx (i+1, j+1, offs, dims) + 1
    idW  = EDGE*idx (i-1, j,   offs, dims) + 1
    idE  = EDGE*idx (i+1, j,   offs, dims) + 1
    idSW = EDGE*idx (i-1, j-1, offs, dims) + 1
    idS  = EDGE*idx (i,   j-1, offs, dims) + 1
    idSE = EDGE*idx (i+1, j-1, offs, dims) + 1

    st%own = c + [RT, DG, UP]
    st%edge(:,RT+1) = [c  +DG, c  +UP, idW+RT, idSW+DG, idS+UP, idS+DG, idSE+UP, idE +RT, idE +DG, idE+UP]
    st%edge(:,DG+1) = [c  +UP, idW+RT, idSW+DG, idS+UP, c  +RT, idE+UP, idNE+RT, idNE+DG, idNE+UP, idN+RT]
    st%edge(:,UP+1) = [idW+RT, idSW+DG, idS+UP, c  +RT, c  +DG, idN+RT, idN +DG, idN +UP, idNW+RT, idW+DG]

    call get_weights (dom, (c-1)/EDGE, (idE-1)/EDGE, (idNE-1)/EDGE, (idN-1)/EDGE, wgt1, wgt2)
    do e = 1, EDGE
       st%wgt(1:5, e) = wgt1(e,:)
       st%wgt(6:10,e) = wgt2(e,:)
    end do
  end function Qperp_at


  pure function Qperp_sum (st, h_mflux, qe) result(val)
    ! Qperp of one layer at the edges of the stencil's node, from its mass flux and qe
    implicit none
    type(Qperp_Stencil), intent(in) :: st
    real(dp),            intent(in) :: h_mflux(:), qe(:)
    real(dp)                        :: val(EDGE)

    integer :: e, n

    do e = 1, EDGE
       val(e) = term (1)
       do n = 2, 10
          val(e) = val(e) + term (n)
       end do
    end do
  contains
    pure real(dp) function term (n)
      integer, intent(in) :: n
      term = h_mflux(st%edge(n,e)) * (0.5_dp * (qe(st%edge(n,e)) + qe(st%own(e)))) * st%wgt(n,e)
    end function term
  end function Qperp_sum


  subroutine get_weights (dom, id, idE, idNE, idN, wgt1, wgt2)
    ! Weights for Qperp computation [Aechtner thesis page 44] of the edges RT, DG, UP of node id: at the k-th edge met when
    ! turning around a hexagon from edge e, +-(1/2 - the part of the hexagon's area passed so far). wgt1(e,:) turns around
    ! hexagon id, wgt2(e,:) around the hexagon across edge e. The parts are added in the order met, which decides the last bits.
    
    implicit none
    
    type(Domain), intent(in)  :: dom
    integer,      intent(in)  :: id, idE, idNE, idN
    real(dp),     intent(out) :: wgt1(EDGE,5), wgt2(EDGE,5)

    real(dp) :: hex_inv, hex_inv2(EDGE), s(EDGE)

    associate (a => dom%areas%elts(id+1)%part)
      hex_inv = dom%areas%elts(id+1)%hex_inv
      s = [a(1), a(2), a(3)]
      wgt1(:,1) =    0.5_dp - s*hex_inv
      s = s + [a(2), a(3), a(4)]
      wgt1(:,2) = - (0.5_dp - s*hex_inv)
      s = s + [a(3), a(4), a(5)]
      wgt1(:,3) =    0.5_dp - s*hex_inv
      s = s + [a(4), a(5), a(6)]
      wgt1(:,4) = - (0.5_dp - s*hex_inv)
      s = s + [a(5), a(6), a(1)]
      wgt1(:,5) =    0.5_dp - s*hex_inv
    end associate

    associate (aE => dom%areas%elts(idE+1)%part, aNE => dom%areas%elts(idNE+1)%part, aN => dom%areas%elts(idN+1)%part)
      hex_inv2 = [dom%areas%elts(idE+1)%hex_inv, dom%areas%elts(idNE+1)%hex_inv, dom%areas%elts(idN+1)%hex_inv]
      s = [aE(4), aNE(5), aN(6)]
      wgt2(:,1) =    0.5_dp - s*hex_inv2
      s = s + [aE(5), aNE(6), aN(1)]
      wgt2(:,2) = - (0.5_dp - s*hex_inv2)
      s = s + [aE(6), aNE(1), aN(2)]
      wgt2(:,3) =    0.5_dp - s*hex_inv2
      s = s + [aE(1), aNE(2), aN(3)]
      wgt2(:,4) = - (0.5_dp - s*hex_inv2)
      s = s + [aE(2), aNE(3), aN(4)]
      wgt2(:,5) =    0.5_dp - s*hex_inv2
    end associate
  end subroutine get_weights


  subroutine comp_offs3 (dom, p, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p
    integer,      intent(out)   :: offs(0:N_BDRY)
    integer,      intent(out)   :: dims(2,N_BDRY)

    integer :: i, n

    offs(0) = dom%patch%elts(p+1)%elts_start
    do i = 1, N_BDRY
       n = dom%patch%elts(p+1)%neigh(i)
       if (n > 0) then ! regular patch
          offs(i)  = dom%patch%elts(n+1)%elts_start
          dims(:,i) = PATCH_SIZE
       elseif (n < 0) then
          offs(i)  = dom%bdry_patch%elts(-n+1)%elts_start
          dims(:,i) = sides_dims(:,abs(dom%bdry_patch%elts(-n+1)%side)+1)
       end if
    end do

    offs(1:N_BDRY)  = offs(1:N_BDRY)  - offs(0) ! make relative
    offs(SOUTH)     = offs(SOUTH)     + dims(1,SOUTH)*(dims(2,SOUTH)-1)
    offs(SOUTHEAST) = offs(SOUTHEAST) + dims(1,SOUTHEAST)*(dims(2,SOUTHEAST)-1)
    offs(WEST)      = offs(WEST)      + (dims(1,WEST)-1)
    offs(NORTHWEST) = offs(NORTHWEST) + (dims(1,NORTHWEST)-1)
    offs(SOUTHWEST) = offs(SOUTHWEST) + dims(1,SOUTHWEST)*dims(2,SOUTHWEST) - 1
    offs(NORTH)     = offs(NORTH)     - PATCH_SIZE*(PATCH_SIZE-1) 
    offs(NORTHWEST) = offs(NORTHWEST) - PATCH_SIZE*(PATCH_SIZE-1) 
    offs(EAST)      = offs(EAST)      - (PATCH_SIZE-1)
    offs(SOUTHEAST) = offs(SOUTHEAST) - (PATCH_SIZE-1)
    offs(NORTHEAST) = offs(NORTHEAST) - (PATCH_SIZE*PATCH_SIZE-1)
  end subroutine comp_offs3
end module ops_mod

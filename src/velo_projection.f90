module velo_projection_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Projection of velocity fields on the velocities that the kept wavelets (mask >= ADJZONE) can represent: the closest one in
  !   the energy norm. It is used twice in a time step:
  !          project_velo     the trend of the diffusion of rot u (multi_level_mod, rotational_diffusion). A velocity u that the
  !                           kept wavelets represent then loses the same energy to the projected trend P f as to f itself,
  !                           <u, P f> = <u, f>: the loss is that of the viscous operator, and never a gain.
  !          project_drop     the velocity that the adapt loses with the wavelets it drops (adapt_mod). Set to zero, they would
  !                           take energy from the kept velocity, to which they are not orthogonal. Their projection is given
  !                           back to the kept wavelets, and only the energy of the part that these cannot represent is lost.
  !
  !   NORM. Every triangle of the sphere has its own level: the finest at which it is resolved. A triangle of level l is refined
  !   if one of the nine finer edges on it is kept (or, for project_drop, was kept until now), or if one of its four parts is
  !   refined. The triangles that are not refined, but whose parent is (all of them at level_start), cover the sphere once. The
  !   norm is the sum over them of half the area, length x dual length, of each of their edges times u^2 at their level. So an
  !   edge has the weight 0, 1/2 or 1 (weight) times its area. If every wavelet is kept this is the energy of the finest level.
  !
  !   UNKNOWNS. The velocity is given by its values at the leaves: the kept edges (every edge at level_start) whose two halves
  !   are not kept. There are as many as kept wavelets. The other values follow from them: a coarse edge whose halves are kept has
  !   their mean, and an edge that is not kept the value interpolated from the coarser level (wavelet_mod, Interp_outer_velo and
  !   Interp_inner_velo with zero wavelets). Let E be this map from the leaves to all edges and M the weighted areas. The projection
  !   v of f solves
  !          E^T M E v = E^T M f.
  !   A leaf that no interpolated edge of the norm depends on is not coupled to the others, and there v = f. The coupled leaves
  !   lie along the edge of the refined regions. Only for these is the system solved, by conjugate gradients, layer by layer,
  !   with the areas as preconditioner. The iterations keep the residual orthogonal to the velocity u of the kept wavelets, so
  !   that the scalar product <u, v> = <u, f>, the energy that u loses, is exact whatever the tolerance of the solver.
  !   The interpolated edges and the means that E needs are listed once per grid
  !   (type Projection, set_lists), with their stencils. If every wavelet is kept there are none, and nothing is solved.
  !
  !   SAME RESULT ON ANY NUMBER OF TASKS and after a restart. The terms of E^T are added in an order that depends on the numbering
  !   of the patches and on the exchange (comm_mpi_mod, add_halo). Each term is therefore rounded to a multiple of one unit, 2^-38
  !   times the largest term of the right side in the layer: sums of such numbers are exact, so that their order does not matter
  !   (round_to_unit). The scalar products are exact sums (xsum_add).
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,       only : dp
  use shared_mod,     only : ADJZONE, AT_EDGE, DG, EDGE, end_pt, hex_s_offs, hex_sides, IJMINUS, IMINUSJPLUS, IPLUSJMINUS, &
       Laplace_rotu, level_end, level_start, LORT, max_level, min_level, N_BDRY, NONE, opp_no, RT, S_VELO, TRIAG, TRSK, UP, &
       UPLT, z_null, zlevels

  use arch_mod,       only : rank
  use comm_mpi_mod,   only : add_halo, ALL_ROWS, halo_epoch, Halo_Rows, sum_int, sync_max_real, update_bdry, update_bdry1, &
       xsum_add, xsum_global_n, XSUM_LIMBS
  use domain_mod,     only : Domain, ed_idx, Float_Field, get_offs_Domain, grid, idx, velo, wav_coeff, wc_u
  use domain_ops_mod, only : apply_interscale_d, apply_onescale_d, apply_to_penta_d
  use dyn_arrays,     only : Int_Array
  use patch_mod,      only : LAST, PATCH_SIZE
  use utils_mod,      only : fit_scratch
  use wavelet_mod,    only : Compute_velo_wavelets, Compute_velo_wavelets_penta, Inner_Stencil, inner_velo_stencil, &
       inverse_velo_transform, Iu_Base_Wgt, Outer_Stencil, outer_velo_stencil, zero_penta_corners

  implicit none

  private
  public :: own_triangle, project_drop, project_velo, rotu_weight, set_projection

  ! Edges with values that follow from those of other edges: e(1:n_e,n) = sum_i wgt(i,n) u(src(i,n)), i = 1 .. n_src.
  !   outer  n_e = 2: the second and the first half of a coarse edge, src(1,n). The sum gives the second; the first is
  !                   twice the value of the coarse edge minus the second
  !   penta  n_e = 2: one further term at a pentagon for the same two halves, added to the second and subtracted from the first
  !   inner  n_e = 1: an edge between the middles of two coarse edges
  !   mean   n_e = 3: a coarse edge and its two halves, whose mean it has
  ! norm and rhs are the areas of the edges e times their weights in the norm and on the right side
  type :: Edge_List
     integer               :: n = 0
     integer,  allocatable :: e(:,:), src(:,:)
     real(dp), allocatable :: wgt(:,:), norm(:,:), rhs(:,:)
  end type Edge_List

  type :: Level_Lists
     type(Edge_List) :: outer, penta, inner ! edges of this level that are interpolated from the level below
     type(Edge_List) :: mean                ! edges of this level that have the mean of the level above
  end type Level_Lists

  type :: Leaf_List
     integer               :: n = 0, first = 0 ! the leaves of a Domain are elements first+1 .. first+n of the solver's vectors
     integer,  allocatable :: e(:)
     real(dp), allocatable :: area(:), norm(:), rhs(:)
  end type Leaf_List

  type :: Projection
     type(Float_Field)              :: weight(1), rhs(1) ! weight of an edge in the norm, and of f on the right side
     type(Int_Array),   allocatable :: triangle(:)       ! REFINED and PARENT_REFINED flags of the triangles, per Domain
     type(Level_Lists), allocatable :: level(:,:)        ! (Domain, level)
     type(Leaf_List),   allocatable :: leaf(:)           ! coupled leaves, per Domain
     integer                        :: n_leaf = 0        ! their number on this rank
     logical,           allocatable :: interpolated(:)   ! whether any rank has an interpolated edge at the level
  end type Projection
  type(Projection), target  :: rotu_projection, drop_projection
  type(Projection), pointer :: pr => null () ! the one that the kernels work on

  integer, parameter :: REFINED = 1, PARENT_REFINED = 2 ! bits

  real(dp), parameter        :: TOLERANCE      = 1.0e-2_dp ! reduction of the residual
  integer,  parameter        :: MAX_ITERATIONS = 50
  type(Halo_Rows), parameter :: NEAR = Halo_Rows (1, 1)    ! the rows that the interpolations and the triangles read

  ! Work fields. kept: 1 at the edges that refine their triangles. need: 1 at the edges whose values E needs, -1 at those of them
  ! that have the mean of their halves
  type(Float_Field), target              :: kept(1), need(1)
  type(Float_Field), allocatable, target :: u(:), ut(:)               ! arguments and results of E and E^T, per layer
  type(Float_Field), allocatable, target :: wav_drop(:), velo_drop(:) ! project_drop
  integer                                :: epoch = -1                ! halo_epoch for which u and ut were set to zero
  real(dp), allocatable                  :: round_to(:)               ! round_to_unit, per layer

contains


  subroutine set_projection
    ! The projection of the trend of the diffusion of rot u for the present masks. The edges at which it reads the velocity or the
    ! trend are labelled TRSK. Called by the adapt once the masks of the active and the adjacent zone are final
    implicit none
    integer :: d

    if (Laplace_rotu == 0) return
    pr => rotu_projection
    call fit_fields

    do d = 1, size (grid)
       associate (n => grid(d)%mask_e%length)
         kept(1)%data(d)%elts(1:n) = merge (1.0_dp, 0.0_dp, grid(d)%mask_e%elts(1:n) >= ADJZONE)
       end associate
    end do
    call set_weights
    call set_read_edges
    call set_lists
    nullify (pr)
  end subroutine set_projection


  subroutine rotu_weight (d, w)
    ! The weights of the edges of Domain d in the norm of rotu_projection
    implicit none
    integer,           intent(in)  :: d
    real(dp), pointer, intent(out) :: w(:)

    w => rotu_projection%weight(1)%data(d)%elts
  end subroutine rotu_weight


  logical function own_triangle (d, t, l)
    ! Whether triangle t (from 1) of Domain d is at its own level l in rotu_projection
    implicit none
    integer, intent(in) :: d, l, t

    own_triangle = own_level (rotu_projection%triangle(d)%elts(t), l)
  end function own_triangle


  pure logical function own_level (flags, l)
    implicit none
    integer, intent(in) :: flags, l

    own_level = .not. btest (flags, REFINED) .and. (l == level_start .or. btest (flags, PARENT_REFINED))
  end function own_level


  subroutine project_velo (f, u_kept)
    ! Replaces f, for each layer a trend of the velocity u_kept given at the leaves and at the edges of set_read_edges, by its
    ! projection, at the leaves. The values at the other edges are not set: the coarse edges with kept halves take the mean of
    ! these afterwards
    implicit none
    type(Float_Field), intent(inout) :: f(:)
    type(Float_Field), intent(in)    :: u_kept(:)

    integer  :: d, k
    real(dp) :: w(rotu_projection%n_leaf,size (f))

    pr => rotu_projection
    do k = 1, size (f)
       do d = 1, size (grid)
          associate (leaf => pr%leaf(d))
            w(leaf%first+1:leaf%first+leaf%n,k) = u_kept(k)%data(d)%elts(leaf%e)
          end associate
       end do
    end do
    call solve_leaves (f, w)
    nullify (pr)
  end subroutine project_velo


  subroutine project_drop (wav, q)
    ! Sets the velocity wavelets that are no longer kept to zero, and adds the projection of their velocity to the kept wavelets
    ! wav and to the velocity q at level_start. At the finer levels q is then valid at the kept edges only, until the inverse
    ! transform that follows the adapt. Nothing changes if every wavelet to be dropped is zero
    implicit none
    type(Float_Field), intent(inout), target :: q(:), wav(:)

    integer               :: d, i, i1, i2, k, l, p
    real(dp)              :: largest
    real(dp), allocatable :: w(:,:) ! the velocity of the kept wavelets at the leaves

    if (level_end == level_start) return
    pr => drop_projection
    call fit_fields
    call fit_layers (wav_drop, size (wav))
    call fit_layers (velo_drop, size (wav))

    largest = 0.0_dp
    do d = 1, size (grid)
       kept(1)%data(d)%elts = 0.0_dp
       do k = 1, size (wav)
          wav_drop(k)%data(d)%elts  = 0.0_dp
          velo_drop(k)%data(d)%elts = 0.0_dp
       end do
       do p = 2, grid(d)%patch%length
          if (grid(d)%patch%elts(p)%level <= level_start) cycle
          call patch_edges (d, p, i1, i2)
          do k = 1, size (wav)
             do i = i1, i2
                if (grid(d)%mask_e%elts(i) >= ADJZONE) then
                   kept(1)%data(d)%elts(i) = 1.0_dp
                else if (wav(k)%data(d)%elts(i) /= 0.0_dp) then
                   kept(1)%data(d)%elts(i)     = 1.0_dp
                   wav_drop(k)%data(d)%elts(i) = wav(k)%data(d)%elts(i)
                   wav(k)%data(d)%elts(i)      = 0.0_dp
                   largest = max (largest, abs (wav_drop(k)%data(d)%elts(i)))
                end if
             end do
          end do
       end do
    end do
    if (sync_max_real (largest) > 0.0_dp) then
       wav_drop%bdry_uptodate  = .false.
       velo_drop%bdry_uptodate = .false.
       call inverse_velo_transform (wav_drop, velo_drop)
       wav%bdry_uptodate = .false.
       call inverse_velo_transform (wav, q)

       kept%bdry_uptodate = .false.
       call update_bdry (kept, NONE, 1010, rows=NEAR)
       call set_weights
       do d = 1, size (grid)
          pr%rhs(1)%data(d)%elts = pr%weight(1)%data(d)%elts
       end do
       call set_lists
       allocate (w(pr%n_leaf,size (wav)))
       do k = 1, size (wav)
          do d = 1, size (grid)
             associate (leaf => pr%leaf(d))
               w(leaf%first+1:leaf%first+leaf%n,k) = q(k)%data(d)%elts(leaf%e)
             end associate
          end do
       end do
       call solve_leaves (velo_drop, w)

       ! The velocity at the coarse edges with kept halves, then the wavelets
       do l = level_end-1, level_start, -1
          do d = 1, size (grid)
             do k = 1, size (wav)
                velo => velo_drop(k)%data(d)%elts
                call apply_interscale_d (mean_of_halves, grid(d), l, z_null, 0, 0)
             end do
          end do
       end do
       nullify (velo)
       velo_drop%bdry_uptodate = .false.
       call update_bdry (velo_drop, NONE, 1011, rows=NEAR)
       do k = 1, size (wav)
          do d = 1, size (grid)
             velo => velo_drop(k)%data(d)%elts
             wc_u => wav_drop(k)%data(d)%elts
             do l = level_start, level_end-1
                call apply_to_penta_d (zero_penta_corners, grid(d), l, z_null)
                call apply_interscale_d (Compute_velo_wavelets, grid(d), l, z_null, 0, 0)
                call apply_to_penta_d (Compute_velo_wavelets_penta, grid(d), l, z_null)
             end do
             nullify (velo, wc_u)

             do p = 2, grid(d)%patch%length
                l = grid(d)%patch%elts(p)%level
                if (l < level_start) cycle
                call patch_edges (d, p, i1, i2)
                do i = i1, i2
                   if (l > level_start .and. grid(d)%mask_e%elts(i) < ADJZONE) cycle
                   q(k)%data(d)%elts(i) = q(k)%data(d)%elts(i) + velo_drop(k)%data(d)%elts(i)
                   if (l > level_start) wav(k)%data(d)%elts(i) = wav(k)%data(d)%elts(i) + wav_drop(k)%data(d)%elts(i)
                end do
             end do
          end do
       end do
       q%bdry_uptodate   = .false.
       wav%bdry_uptodate = .false.
    end if
    nullify (pr)
  end subroutine project_drop


  subroutine mean_of_halves (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! project_drop: velo at a coarse edge is the mean of its two halves, where these are kept
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: e, h(2), id_par

    id_par = idx (i_par, j_par, offs_par, dims_par)
    do e = 1, EDGE
       h = halves (i_chd, j_chd, e, offs_chd, dims_chd)
       if (dom%mask_e%elts(h(1)) >= ADJZONE) velo(EDGE*id_par+e) = 0.5_dp * (velo(h(1)) + velo(h(2)))
    end do
  end subroutine mean_of_halves


  pure function halves (i_chd, j_chd, e, offs_chd, dims_chd) result (h)
    ! The second and the first half (indices from 1) of the coarse edge e = 1, 2, 3 (RT, DG, UP) of the node with first child
    ! (i_chd, j_chd). The second half has the independent wavelet (wavelet_mod, Reconstruct_outer_velo)
    implicit none
    integer, intent(in) :: e, i_chd, j_chd
    integer, intent(in) :: offs_chd(N_BDRY+1)
    integer, intent(in) :: dims_chd(2,N_BDRY+1)
    integer             :: h(2)

    h(1) = EDGE*idx (i_chd + end_pt(1,2,e), j_chd + end_pt(2,2,e), offs_chd, dims_chd) + e
    h(2) = EDGE*idx (i_chd + end_pt(1,1,e), j_chd + end_pt(2,1,e), offs_chd, dims_chd) + e
  end function halves


  subroutine patch_edges (d, p, i1, i2)
    ! The edges i1 .. i2 of patch p (from 1) of Domain d
    implicit none
    integer, intent(in)  :: d, p
    integer, intent(out) :: i1, i2

    i1 = EDGE * grid(d)%patch%elts(p)%elts_start + 1
    i2 = i1 + EDGE*PATCH_SIZE**2 - 1
  end subroutine patch_edges


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Storage
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine fit_fields
    ! Storage for the present grid. After a change of the grid u and ut are zero: E never sets the corner slots of the pentagons
    ! that no exchange feeds, and reads them as zero (wavelet_mod, zero_penta_corners); E^T adds to them, and nothing reads the sum
    implicit none
    integer :: d, k

    call fit_one (kept(1))
    call fit_one (need(1))
    call fit_one (pr%weight(1))
    call fit_one (pr%rhs(1))
    call fit_layers (u, zlevels)
    call fit_layers (ut, zlevels)
    if (epoch /= halo_epoch) then
       epoch = halo_epoch
       do k = 1, zlevels
          do d = 1, size (grid)
             u(k)%data(d)%elts  = 0.0_dp
             ut(k)%data(d)%elts = 0.0_dp
          end do
       end do
    end if
  end subroutine fit_fields


  subroutine fit_one (f)
    implicit none
    type(Float_Field), intent(inout) :: f

    call fit_scratch (f, wav_coeff(S_VELO,1)%data, AT_EDGE)
  end subroutine fit_one


  subroutine fit_layers (f, n)
    implicit none
    type(Float_Field), allocatable, intent(inout) :: f(:)
    integer,                        intent(in)    :: n
    integer :: k

    if (.not. allocated (f)) allocate (f(n))
    do k = 1, n
       call fit_one (f(k))
    end do
  end subroutine fit_layers


  subroutine append_edges (list, e, src, wgt)
    ! One more entry of a list, whose storage doubles when it is full
    implicit none
    type(Edge_List), intent(inout) :: list
    integer,         intent(in)    :: e(:), src(:)
    real(dp),        intent(in)    :: wgt(:)

    integer               :: n
    integer,  allocatable :: i2(:,:)
    real(dp), allocatable :: r2(:,:)

    if (.not. allocated (list%e)) then
       n = 64
       allocate (list%e(size (e),n), list%src(size (src),n), list%wgt(size (src),n))
    else if (list%n == size (list%e,2)) then
       n = 2 * list%n
       allocate (i2(size (e),n));   i2(:,1:list%n) = list%e;   call move_alloc (i2, list%e)
       allocate (i2(size (src),n)); i2(:,1:list%n) = list%src; call move_alloc (i2, list%src)
       allocate (r2(size (src),n)); r2(:,1:list%n) = list%wgt; call move_alloc (r2, list%wgt)
    end if
    list%n = list%n + 1
    list%e(:,list%n)   = e
    list%src(:,list%n) = src
    list%wgt(:,list%n) = wgt
  end subroutine append_edges


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    The norm
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine set_weights
    ! The flags of the triangles and the weights of the edges (NORM), from the field kept, whose halo is current
    implicit none
    integer :: d, l, n

    if (allocated (pr%triangle)) then
       if (size (pr%triangle) /= size (grid)) deallocate (pr%triangle)
    end if
    if (.not. allocated (pr%triangle)) allocate (pr%triangle(size (grid)))
    do d = 1, size (grid)
       n = TRIAG * grid(d)%node%length
       if (allocated (pr%triangle(d)%elts)) then
          if (size (pr%triangle(d)%elts) < n) deallocate (pr%triangle(d)%elts)
       end if
       if (.not. allocated (pr%triangle(d)%elts)) allocate (pr%triangle(d)%elts(n))
       pr%triangle(d)%length = n
       pr%triangle(d)%elts   = 0
       pr%weight(1)%data(d)%elts = 0.0_dp
    end do

    do l = level_end-1, level_start, -1
       do d = 1, size (grid)
          call apply_interscale_d (refine_triangles, grid(d), l, z_null, 0, 0)
       end do
    end do
    do l = level_start, level_end
       do d = 1, size (grid)
          call apply_onescale_d (weigh_edges, grid(d), l, l, 0, 0)
       end do
       call add_halo (pr%weight, l, NEAR, unsigned = .true.)
    end do
  end subroutine set_weights


  subroutine refine_triangles (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Flags the two triangles of a coarse node that are refined, and their parts. All nine finer edges on a triangle are
    ! in the reach of the halo, and its four parts belong to the children of the node
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: c(4), e(9), id, idE, idE2, idN, idN2, idN2E, idNE, id2NE, id_par, t

    id_par = idx (i_par,   j_par,   offs_par, dims_par)
    id     = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idE    = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE   = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN    = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idE2   = idx (i_chd+2, j_chd,   offs_chd, dims_chd)
    idN2   = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    idN2E  = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE  = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    associate (flags => pr%triangle(dom%id+1)%elts, x => kept(1)%data(dom%id+1)%elts)
      do t = LORT, UPLT
         if (t == LORT) then
            e = [EDGE*id+RT,  EDGE*idE+RT, EDGE*idE2+UP, EDGE*idN2E+UP, EDGE*id+DG, EDGE*idNE+DG, &
                 EDGE*idE+UP, EDGE*idE+DG, EDGE*idNE+RT]
            c = [TRIAG*id+LORT, TRIAG*idE+LORT, TRIAG*idNE+LORT, TRIAG*idE+UPLT]
         else
            e = [EDGE*id+UP,  EDGE*idN+UP, EDGE*idN2+RT, EDGE*id2NE+RT, EDGE*id+DG, EDGE*idNE+DG, &
                 EDGE*idN+RT, EDGE*idN+DG, EDGE*idNE+UP]
            c = [TRIAG*id+UPLT, TRIAG*idN+UPLT, TRIAG*idNE+UPLT, TRIAG*idN+LORT]
         end if
         if (any (x(e+1) /= 0.0_dp) .or. any (btest (flags(c+1), REFINED))) then
            flags(TRIAG*id_par+t+1) = ibset (flags(TRIAG*id_par+t+1), REFINED)
            flags(c+1)              = ibset (flags(c+1), PARENT_REFINED)
         end if
      end do
    end associate
  end subroutine refine_triangles


  subroutine weigh_edges (dom, i, j, l, offs, dims)
    ! Adds 1/2 to the weight of the three edges of each triangle of the node that is at its own level l
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, l
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: e(3), id, t

    id = idx (i, j, offs, dims)
    do t = LORT, UPLT
       if (.not. own_level (pr%triangle(dom%id+1)%elts(TRIAG*id+t+1), l)) cycle
       if (t == LORT) then
          e = [EDGE*id+RT, EDGE*id+DG, EDGE*idx (i+1, j, offs, dims)+UP] + 1
       else
          e = [EDGE*id+UP, EDGE*id+DG, EDGE*idx (i, j+1, offs, dims)+RT] + 1
       end if
       associate (w => pr%weight(1)%data(dom%id+1)%elts)
         w(e) = w(e) + 0.5_dp
       end associate
    end do
  end subroutine weigh_edges


  subroutine set_read_edges
    ! rhs = 1 at the edges at which the trend of the diffusion of rot u is not zero because of the norm, and at which it reads the
    ! velocity: those with a weight for the Laplacian, and for the iterated Laplacian also the other edges of their two
    ! triangles. They are labelled TRSK, so that the kernels of the diffusion compute there
    implicit none
    integer :: d, l

    pr%weight(1)%bdry_uptodate = .false.
    call update_bdry (pr%weight, NONE, 1012, rows=NEAR)
    do d = 1, size (grid)
       pr%rhs(1)%data(d)%elts = 0.0_dp
       do l = level_start, level_end
          call apply_onescale_d (read_edges, grid(d), l, z_null, 0, 0)
       end do
    end do
    pr%rhs(1)%bdry_uptodate = .false.
    call update_bdry (pr%rhs, NONE, 1013, rows=ALL_ROWS)
    do d = 1, size (grid)
       associate (n => grid(d)%mask_e%length)
         where (pr%rhs(1)%data(d)%elts(1:n) /= 0.0_dp) grid(d)%mask_e%elts(1:n) = max (grid(d)%mask_e%elts(1:n), TRSK)
       end associate
    end do
  end subroutine set_read_edges


  subroutine read_edges (dom, i, j, zlev, offs, dims)
    ! set_read_edges at the edges of a node (the exchange changes the sign of the weight at some halo edges)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idN, idS, idW
    logical :: on(EDGE)

    id = idx (i, j, offs, dims)
    associate (w => pr%weight(1)%data(dom%id+1)%elts, r => pr%rhs(1)%data(dom%id+1)%elts)
      on = w(EDGE*id+RT+1:EDGE*id+UP+1) /= 0.0_dp
      if (Laplace_rotu == 2) then
         idE = idx (i+1, j,   offs, dims)
         idN = idx (i,   j+1, offs, dims)
         idW = idx (i-1, j,   offs, dims)
         idS = idx (i,   j-1, offs, dims)
         on(RT+1) = any (w([EDGE*id+RT, EDGE*id+DG, EDGE*idE+UP, EDGE*idS+UP, EDGE*idS+DG]+1) /= 0.0_dp)
         on(DG+1) = any (w([EDGE*id+DG, EDGE*id+RT, EDGE*idE+UP, EDGE*id +UP, EDGE*idN+RT]+1) /= 0.0_dp)
         on(UP+1) = any (w([EDGE*id+UP, EDGE*id+DG, EDGE*idN+RT, EDGE*idW+RT, EDGE*idW+DG]+1) /= 0.0_dp)
      end if
      where (on) r(EDGE*id+RT+1:EDGE*id+UP+1) = 1.0_dp
    end associate
  end subroutine read_edges


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    The lists of the map E
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine set_lists
    ! The lists of the interpolated edges, the means and the coupled leaves. The edges that are not kept and have a weight in the
    ! norm or on the right side are interpolated. From the finest level down, the edges that the interpolations read are needed as
    ! well: they are interpolated themselves if they are not kept. Then, from the coarsest level up, a needed edge whose
    ! halves are kept has their mean, and needs them. The needed edges that remain are the coupled leaves
    implicit none
    integer :: d, i, i1, i2, l, n_int(level_start:level_end), p

    if (allocated (pr%level)) deallocate (pr%level)
    if (allocated (pr%leaf))  deallocate (pr%leaf)
    allocate (pr%level(size (grid),min_level:max_level), pr%leaf(size (grid)))

    do d = 1, size (grid)
       need(1)%data(d)%elts = 0.0_dp
       do p = 2, grid(d)%patch%length
          if (grid(d)%patch%elts(p)%level <= level_start) cycle
          call patch_edges (d, p, i1, i2)
          where (grid(d)%mask_e%elts(i1:i2) < ADJZONE .and. &
               (pr%weight(1)%data(d)%elts(i1:i2) /= 0.0_dp .or. pr%rhs(1)%data(d)%elts(i1:i2) /= 0.0_dp)) &
               need(1)%data(d)%elts(i1:i2) = 1.0_dp
       end do
    end do

    do l = level_end-1, level_start, -1
       do d = 1, size (grid)
          call apply_interscale_d (list_inner, grid(d), l, l+1, 0, 0)
       end do
       call add_halo (need, l+1, NEAR, unsigned = .true.)
       do d = 1, size (grid)
          call apply_interscale_d (list_outer, grid(d), l, l+1, 0, 0)
          call apply_to_penta_d (list_penta, grid(d), l, l+1)
       end do
       call add_halo (need, l, NEAR, unsigned = .true.)
    end do
    do l = level_start, level_end-1
       do d = 1, size (grid)
          call apply_interscale_d (list_means, grid(d), l, l, 0, 0)
       end do
    end do

    pr%n_leaf = 0
    do d = 1, size (grid)
       do l = level_start, level_end
          associate (lists => pr%level(d,l))
            call set_areas (d, lists%outer)
            call set_areas (d, lists%inner)
            call set_areas (d, lists%mean)
          end associate
       end do
       associate (leaf => pr%leaf(d), x => need(1)%data(d)%elts, mask => grid(d)%mask_e%elts)
         leaf%first = pr%n_leaf
         allocate (leaf%e(0))
         do p = 2, grid(d)%patch%length
            l = grid(d)%patch%elts(p)%level
            if (l < level_start) cycle
            call patch_edges (d, p, i1, i2)
            leaf%e = [leaf%e, pack ([(i, i = i1, i2)], x(i1:i2) > 0.0_dp .and. (l == level_start .or. mask(i1:i2) >= ADJZONE))]
         end do
         leaf%n    = size (leaf%e)
         leaf%area = grid(d)%len%elts(leaf%e) * grid(d)%pedlen%elts(leaf%e)
         leaf%norm = leaf%area * pr%weight(1)%data(d)%elts(leaf%e)
         leaf%rhs  = leaf%area * pr%rhs(1)%data(d)%elts(leaf%e)
         pr%n_leaf = pr%n_leaf + leaf%n
       end associate
    end do

    do l = level_start, level_end
       n_int(l) = sum (pr%level(:,l)%outer%n) + sum (pr%level(:,l)%inner%n)
    end do
    n_int = sum_int (n_int)
    if (allocated (pr%interpolated)) deallocate (pr%interpolated)
    allocate (pr%interpolated(level_start:level_end+1))
    pr%interpolated = [n_int > 0, .false.]
  end subroutine set_lists


  subroutine set_areas (d, list)
    ! norm and rhs of a list
    implicit none
    integer,         intent(in)    :: d
    type(Edge_List), intent(inout) :: list
    integer :: i, n

    if (list%n == 0) return
    allocate (list%norm(size (list%e,1),list%n), list%rhs(size (list%e,1),list%n))
    do n = 1, list%n
       do i = 1, size (list%e,1)
          associate (e => list%e(i,n))
            list%norm(i,n) = grid(d)%len%elts(e) * grid(d)%pedlen%elts(e) * pr%weight(1)%data(d)%elts(e)
            list%rhs(i,n)  = grid(d)%len%elts(e) * grid(d)%pedlen%elts(e) * pr%rhs(1)%data(d)%elts(e)
          end associate
       end do
    end do
  end subroutine set_areas


  logical function interpolate (dom, e)
    ! Whether edge e (from 1) is needed and not kept
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: e

    interpolate = need(1)%data(dom%id+1)%elts(e) > 0.0_dp .and. dom%mask_e%elts(e) < ADJZONE
  end function interpolate


  subroutine list_inner (dom, i_par, j_par, i_chd, j_chd, l, offs_par, dims_par, offs_chd, dims_chd)
    ! The interpolated edges of level l between the middles of coarse edges (wavelet_mod, Interp_inner_velo)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, l
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer             :: d, e(6), idE, idN, idNE, n, src(5), t
    real(dp)            :: wgt(5)
    type(Inner_Stencil) :: st

    d    = dom%id + 1
    idE  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    e    = [EDGE*idE+UP, EDGE*idE+DG, EDGE*idNE+RT, EDGE*idN+RT, EDGE*idN+DG, EDGE*idNE+UP] + 1
    if (all (need(1)%data(d)%elts(e) <= 0.0_dp)) return

    st = inner_velo_stencil (dom, i_par, j_par, offs_par, dims_par, i_chd, j_chd, offs_chd, dims_chd)
    do n = 1, 6
       if (.not. interpolate (dom, st%edge(n))) cycle
       t   = merge (LORT, UPLT, n <= 3)
       src = [st%par(:,t), st%a(n), st%b(n)]
       wgt = [st%triarea(n) * st%len_par(:,t) / st%triarea_par(t), - st%len_a(n), - st%len_b(n)] / st%len(n)
       call append_edges (pr%level(d,l)%inner, [st%edge(n)], src, wgt)
       need(1)%data(d)%elts(src) = 1.0_dp
    end do
  end subroutine list_inner


  subroutine list_outer (dom, i_par, j_par, i_chd, j_chd, l, offs_par, dims_par, offs_chd, dims_chd)
    ! The interpolated halves, of level l, of coarse edges (wavelet_mod, Interp_outer_velo)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, l
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer             :: d, e, h(2)
    real(dp)            :: wgt(13)
    type(Outer_Stencil) :: st

    d = dom%id + 1
    do e = 1, EDGE
       h = halves (i_chd, j_chd, e, offs_chd, dims_chd)
       if (.not. (interpolate (dom, h(1)) .or. interpolate (dom, h(2)))) cycle
       need(1)%data(d)%elts(h) = 1.0_dp
       st = outer_velo_stencil (dom, i_par, j_par, (h(1)-1)/EDGE, e, offs_par, dims_par)
       wgt(1:5)     =   st%wgt(1:5)
       wgt(6:12:2)  =   st%wgt(6:9)
       wgt(7:13:2)  = - st%wgt(6:9)
       call append_edges (pr%level(d,l)%outer, h, st%edge, wgt)
       need(1)%data(d)%elts(st%edge) = 1.0_dp
    end do
  end subroutine list_outer


  subroutine list_penta (dom, p, c, offs, dims, l)
    ! The further terms of the interpolated halves at a pentagon, those of wavelet_mod Reconstruct_velo_penta
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: c, l, p
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idN, p_chd
    integer :: offs_chd(N_BDRY+1), dims_chd(2,N_BDRY+1)

    p_chd = dom%patch%elts(p+1)%children(c-4)
    if (p_chd == 0) return
    call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

    select case (c)
    case (IMINUSJPLUS)
       id  = idx (0, LAST-1, offs_chd, dims_chd)
       idN = idx (0, LAST,   offs_chd, dims_chd)
       call terms ([idN, id], UP, 8, [EDGE*idx (0, PATCH_SIZE, offs, dims)+UP, EDGE*idx (-1, PATCH_SIZE, offs, dims)+RT], &
            [1.0_dp, 1.0_dp])
    case (IPLUSJMINUS)
       id  = idx (LAST-1, 0, offs_chd, dims_chd)
       idE = idx (LAST,   0, offs_chd, dims_chd)
       call terms ([idE, id], RT, 7, [EDGE*idx (PATCH_SIZE, 0, offs, dims)+RT, EDGE*idx (PATCH_SIZE, -1, offs, dims)+UP], &
            [-1.0_dp, -1.0_dp])
    case (IJMINUS)
       id  = idx (0, 0, offs_chd, dims_chd)
       idN = idx (0, 1, offs_chd, dims_chd)
       idE = idx (1, 0, offs_chd, dims_chd)
       call terms ([idN, id], UP, 9, [EDGE*idx (0, -1, offs, dims)+UP, EDGE*idx (-1, -1, offs, dims)+RT, &
            ed_idx (end_pt(1,1,UP+1), end_pt(2,1,UP+1), hex_sides(:,hex_s_offs(UP+1)+1), offs, dims), &
            ed_idx (opp_no(1,2,UP+1), opp_no(2,2,UP+1), hex_sides(:,hex_s_offs(UP+1)+2), offs, dims)], &
            [-1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp])
       call terms ([idE, id], RT, 6, [EDGE*idx (-1, -1, offs, dims)+RT, EDGE*idx (-1, 0, offs, dims)+RT, &
            ed_idx (opp_no(1,1,RT+1), opp_no(2,1,RT+1), hex_sides(:,hex_s_offs(RT+1)+2), offs, dims), &
            ed_idx (end_pt(1,1,RT+1), end_pt(2,1,RT+1), hex_sides(:,hex_s_offs(RT+1)+3), offs, dims)], &
            [1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp])
    end select
  contains
    subroutine terms (node, e, n, src, sgn)
      ! sgn x weight n of the edges src (from 0), for the halves e at the nodes node
      integer,  intent(in) :: e, n, node(2), src(:)
      real(dp), intent(in) :: sgn(:)
      integer  :: h(2), i
      real(dp) :: wgt

      h = EDGE*node + e + 1
      if (.not. interpolate (dom, h(1))) return
      wgt = Iu_Base_Wgt(n) + real (dom%I_u_wgt%elts(node(1)+1)%enc(n), dp)
      do i = 1, size (src)
         call append_edges (pr%level(dom%id+1,l)%penta, h, [src(i)+1], [sgn(i) * wgt])
         need(1)%data(dom%id+1)%elts(src(i)+1) = 1.0_dp
      end do
    end subroutine terms
  end subroutine list_penta


  subroutine list_means (dom, i_par, j_par, i_chd, j_chd, l, offs_par, dims_par, offs_chd, dims_chd)
    ! The edges of level l whose halves are kept, if they are needed or have a weight on the right side
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, l
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: d, e, e_par, h(2)

    d = dom%id + 1
    do e = 1, EDGE
       h = halves (i_chd, j_chd, e, offs_chd, dims_chd)
       if (dom%mask_e%elts(h(1)) < ADJZONE) cycle
       e_par = EDGE*idx (i_par, j_par, offs_par, dims_par) + e
       if (need(1)%data(d)%elts(e_par) == 0.0_dp .and. pr%rhs(1)%data(d)%elts(e_par) == 0.0_dp) cycle
       call append_edges (pr%level(d,l)%mean, [e_par, h], [integer ::], [real(dp) ::])
       need(1)%data(d)%elts(h)     =  1.0_dp
       need(1)%data(d)%elts(e_par) = -1.0_dp
    end do
  end subroutine list_means


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    The solver
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine solve_leaves (f, w)
    ! Solves E^T M E v = E^T M f at the coupled leaves, where f takes the value v. The residual stays orthogonal to w, the velocity
    ! of the kept wavelets at these leaves: conjugate gradients in which w is the first search direction, and each further
    ! one is made conjugate to it (deflation). w is scaled
    implicit none
    type(Float_Field), intent(inout) :: f(:)
    real(dp),          intent(inout) :: w(:,:)

    integer                                 :: d, it, k
    logical                                 :: active(size (f))
    real(dp), dimension(size (f))           :: g, g_new, goal, step, waw, waz
    real(dp), dimension(pr%n_leaf,size (f)) :: aw, p, q, r, v, z

    if (.not. any (pr%interpolated)) return

    call right_side (f, r)
    v = 0.0_dp
    call precondition
    goal = TOLERANCE**2 * scalar_products (r, z)

    call scale_to_unit (w)
    call apply_normal (w, aw, spread (.true., 1, size (f)))
    call scalar_products_2 (w, aw, r, waw, step)
    do k = 1, size (f)
       if (waw(k) <= 0.0_dp) cycle ! no velocity
       step(k) = step(k) / waw(k)
       v(:,k) = step(k) * w(:,k)
       r(:,k) = r(:,k) - step(k) * aw(:,k)
    end do

    p = 0.0_dp
    g = 1.0_dp
    active = .true.
    do it = 0, MAX_ITERATIONS
       call precondition
       call scalar_products_2 (z, r, aw, g_new, waz)
       active = g_new > goal
       if (.not. any (active) .or. it == MAX_ITERATIONS) exit
       do k = 1, size (f)
          if (.not. active(k)) cycle
          p(:,k) = z(:,k) + g_new(k) / g(k) * p(:,k)
          if (waw(k) > 0.0_dp) p(:,k) = p(:,k) - waz(k) / waw(k) * w(:,k)
       end do
       g = g_new
       call apply_normal (p, q, active)
       step = scalar_products (p, q)
       do k = 1, size (f)
          if (.not. active(k)) cycle
          step(k) = g(k) / step(k)
          v(:,k) = v(:,k) + step(k) * p(:,k)
          r(:,k) = r(:,k) - step(k) * q(:,k)
       end do
    end do
    if (rank == 0 .and. any (active)) write (6,'(a,i0,a,es8.2)') "WARNING: velocity projection not converged after ", &
         MAX_ITERATIONS, " iterations: residual / right side = ", sqrt (maxval (g_new / goal, mask = active)) * TOLERANCE

    do k = 1, size (f)
       do d = 1, size (grid)
          associate (leaf => pr%leaf(d))
            f(k)%data(d)%elts(leaf%e) = v(leaf%first+1:leaf%first+leaf%n,k)
          end associate
       end do
    end do
    f%bdry_uptodate = .false.
  contains
    subroutine precondition
      ! z = r / area
      integer :: d, k

      do k = 1, size (f)
         do d = 1, size (grid)
            associate (leaf => pr%leaf(d))
              z(leaf%first+1:leaf%first+leaf%n,k) = r(leaf%first+1:leaf%first+leaf%n,k) / leaf%area
            end associate
         end do
      end do
    end subroutine precondition
  end subroutine solve_leaves


  subroutine scale_to_unit (w)
    ! Multiplies w by a power of two, so that its products with the areas are as large as the terms of the right side, whose size
    ! sets the unit of the sums (round_to_unit). Zero in a layer with a zero right side
    implicit none
    real(dp), intent(inout) :: w(:,:)

    integer  :: d, k
    real(dp) :: largest(size (w,2))

    largest = 0.0_dp
    do k = 1, size (w,2)
       do d = 1, size (grid)
          associate (leaf => pr%leaf(d))
            if (leaf%n > 0) largest(k) = max (largest(k), maxval (leaf%area * abs (w(leaf%first+1:leaf%first+leaf%n,k))))
          end associate
       end do
    end do
    largest = sync_max_real (largest)
    do k = 1, size (w,2)
       if (largest(k) > 0.0_dp .and. round_to(k) > 0.0_dp) then
          w(:,k) = scale (w(:,k), exponent (round_to(k)) - 15 - exponent (largest(k)))
       else
          w(:,k) = 0.0_dp
       end if
    end do
  end subroutine scale_to_unit


  function scalar_products (x, y) result (s)
    ! The exact sum of x y over the leaves of all ranks, for each layer
    implicit none
    real(dp), intent(in) :: x(:,:), y(:,:)
    real(dp)             :: s(size (x,2))
    integer              :: i, k
    integer(8)           :: acc(0:XSUM_LIMBS,size (x,2))

    acc = 0
    do k = 1, size (x,2)
       do i = 1, size (x,1)
          call xsum_add (acc(:,k), x(i,k) * y(i,k))
       end do
    end do
    call xsum_global_n (size (x,2), acc, s)
  end function scalar_products


  subroutine scalar_products_2 (x, y1, y2, s1, s2)
    ! s1 = scalar_products (x, y1) and s2 = scalar_products (x, y2) in one global sum
    implicit none
    real(dp), intent(in)  :: x(:,:), y1(:,:), y2(:,:)
    real(dp), intent(out) :: s1(:), s2(:)
    integer               :: i, k, n
    integer(8)            :: acc(0:XSUM_LIMBS,2*size (x,2))
    real(dp)              :: s(2*size (x,2))

    n = size (x,2)
    acc = 0
    do k = 1, n
       do i = 1, size (x,1)
          call xsum_add (acc(:,k),   x(i,k) * y1(i,k))
          call xsum_add (acc(:,n+k), x(i,k) * y2(i,k))
       end do
    end do
    call xsum_global_n (2*n, acc, s)
    s1 = s(1:n)
    s2 = s(n+1:2*n)
  end subroutine scalar_products_2


  elemental real(dp) function round_to_unit (x, big)
    ! x rounded to a multiple of the unit of the layer, big = 1.5 x 2^52 units
    implicit none
    real(dp), intent(in) :: big, x

    round_to_unit = (x + big) - big
  end function round_to_unit


  subroutine right_side (f, b)
    ! b = E^T M f. Sets the unit of each layer (SAME RESULT ON ANY NUMBER OF TASKS): the sums have 2^14 units of room above
    ! the largest term
    implicit none
    type(Float_Field), intent(in)  :: f(:)
    real(dp),          intent(out) :: b(:,:)

    integer  :: d, i, k, l
    real(dp) :: largest(size (f))

    largest = 0.0_dp
    do k = 1, size (f)
       do d = 1, size (grid)
          associate (x => f(k)%data(d)%elts, y => ut(k)%data(d)%elts, leaf => pr%leaf(d))
            do l = level_start, level_end
               call set_terms (pr%level(d,l)%outer, x, y, largest(k))
               call set_terms (pr%level(d,l)%inner, x, y, largest(k))
               call set_terms (pr%level(d,l)%mean,  x, y, largest(k))
            end do
            do i = 1, leaf%n
               y(leaf%e(i)) = leaf%rhs(i) * x(leaf%e(i))
               largest(k)   = max (largest(k), abs (y(leaf%e(i))))
            end do
          end associate
       end do
    end do
    largest = sync_max_real (largest)
    if (.not. allocated (round_to)) allocate (round_to(size (f)))
    round_to = 0.0_dp
    where (largest > 0.0_dp) round_to = 1.5_dp * scale (1.0_dp, exponent (largest) + 14)

    do k = 1, size (f)
       do d = 1, size (grid)
          associate (y => ut(k)%data(d)%elts, leaf => pr%leaf(d))
            do l = level_start, level_end
               call round_terms (pr%level(d,l)%outer, y, round_to(k))
               call round_terms (pr%level(d,l)%inner, y, round_to(k))
               call round_terms (pr%level(d,l)%mean,  y, round_to(k), 1)
            end do
            y(leaf%e) = round_to_unit (y(leaf%e), round_to(k))
          end associate
       end do
    end do
    call interpolate_transpose (b, spread (.true., 1, size (f)))
  end subroutine right_side


  subroutine set_terms (list, x, y, largest)
    ! right_side: y = rhs x at the edges of a list (at the coarse edge only, for a mean), and the largest of these terms
    implicit none
    type(Edge_List), intent(in)    :: list
    real(dp),        intent(in)    :: x(:)
    real(dp),        intent(inout) :: largest, y(:)
    integer :: i, n, n_e

    if (list%n == 0) return
    n_e = size (list%e,1)
    if (n_e == 3) n_e = 1
    do n = 1, list%n
       do i = 1, n_e
          y(list%e(i,n)) = list%rhs(i,n) * x(list%e(i,n))
          largest = max (largest, abs (y(list%e(i,n))))
       end do
    end do
  end subroutine set_terms


  subroutine round_terms (list, y, big, n_first)
    ! Rounds y at the edges of a list (at the first n_first of each entry) to the unit
    implicit none
    type(Edge_List),   intent(in)    :: list
    real(dp),          intent(inout) :: y(:)
    real(dp),          intent(in)    :: big
    integer, optional, intent(in)    :: n_first
    integer :: i, n, n_e

    if (list%n == 0) return
    n_e = size (list%e,1)
    if (present (n_first)) n_e = n_first
    do n = 1, list%n
       do i = 1, n_e
          y(list%e(i,n)) = round_to_unit (y(list%e(i,n)), big)
       end do
    end do
  end subroutine round_terms


  subroutine apply_normal (p, q, active)
    ! q = E^T M E p, for the active layers
    implicit none
    real(dp), intent(in)  :: p(:,:)
    real(dp), intent(out) :: q(:,:)
    logical,  intent(in)  :: active(:)

    integer :: d, i, k, l, n

    call interpolate_leaves (p, active)
    do k = 1, size (p,2)
       if (.not. active(k)) cycle
       do d = 1, size (grid)
          associate (x => u(k)%data(d)%elts, y => ut(k)%data(d)%elts, leaf => pr%leaf(d), big => round_to(k))
            do l = level_start+1, level_end
               associate (outer => pr%level(d,l)%outer, inner => pr%level(d,l)%inner)
                 do n = 1, outer%n
                    do i = 1, 2
                       y(outer%e(i,n)) = round_to_unit (outer%norm(i,n) * x(outer%e(i,n)), big)
                    end do
                 end do
                 do n = 1, inner%n
                    y(inner%e(1,n)) = round_to_unit (inner%norm(1,n) * x(inner%e(1,n)), big)
                 end do
               end associate
            end do
            do i = 1, leaf%n
               y(leaf%e(i)) = round_to_unit (leaf%norm(i) * x(leaf%e(i)), big)
            end do
          end associate
       end do
    end do
    call interpolate_transpose (q, active)
  end subroutine apply_normal


  subroutine interpolate_leaves (v, active)
    ! u = E v at the needed edges, for the active layers
    implicit none
    real(dp), intent(in) :: v(:,:)
    logical,  intent(in) :: active(:)

    integer  :: d, i, k, l, n
    real(dp) :: s

    do k = 1, size (v,2)
       if (.not. active(k)) cycle
       do d = 1, size (grid)
          associate (x => u(k)%data(d)%elts, leaf => pr%leaf(d))
            do i = 1, leaf%n
               x(leaf%e(i)) = v(leaf%first+i,k)
            end do
            do l = level_end-1, level_start, -1
               associate (mean => pr%level(d,l)%mean)
                 do n = 1, mean%n
                    x(mean%e(1,n)) = 0.5_dp * (x(mean%e(2,n)) + x(mean%e(3,n)))
                 end do
               end associate
            end do
          end associate
       end do
    end do

    do l = level_start, level_end
       if (pr%interpolated(l)) then
          do k = 1, size (v,2)
             if (.not. active(k)) cycle
             do d = 1, size (grid)
                associate (x => u(k)%data(d)%elts, outer => pr%level(d,l)%outer, penta => pr%level(d,l)%penta)
                  do n = 1, outer%n
                     s = 0.0_dp
                     do i = 1, 13
                        s = s + outer%wgt(i,n) * x(outer%src(i,n))
                     end do
                     x(outer%e(1,n)) = s
                     x(outer%e(2,n)) = 2 * x(outer%src(1,n)) - s
                  end do
                  do n = 1, penta%n
                     s = penta%wgt(1,n) * x(penta%src(1,n))
                     x(penta%e(1,n)) = x(penta%e(1,n)) + s
                     x(penta%e(2,n)) = x(penta%e(2,n)) - s
                  end do
                end associate
             end do
          end do
          call exchange (l)
          do k = 1, size (v,2)
             if (.not. active(k)) cycle
             do d = 1, size (grid)
                associate (x => u(k)%data(d)%elts, inner => pr%level(d,l)%inner)
                  do n = 1, inner%n
                     s = 0.0_dp
                     do i = 1, 5
                        s = s + inner%wgt(i,n) * x(inner%src(i,n))
                     end do
                     x(inner%e(1,n)) = s
                  end do
                end associate
             end do
          end do
       end if
       if (pr%interpolated(l+1)) call exchange (l)
    end do
  contains
    subroutine exchange (l)
      integer, intent(in) :: l

      u%bdry_uptodate = .false.
      call update_bdry1 (u(1:size (v,2)), l, l, 1014, rows=NEAR)
    end subroutine exchange
  end subroutine interpolate_leaves


  subroutine interpolate_transpose (v, active)
    ! v = E^T ut, for the active layers: the steps of interpolate_leaves in reverse, each transposed. Every edge passes its
    ! value on to those it was computed from, and becomes zero, so that ut is zero at the needed edges at the end
    implicit none
    real(dp), intent(out) :: v(:,:)
    logical,  intent(in)  :: active(:)

    integer  :: d, i, k, l, n
    real(dp) :: s

    do l = level_end, level_start, -1
       if (pr%interpolated(l+1)) call add_halo (ut(1:size (v,2)), l, NEAR)
       if (.not. pr%interpolated(l)) cycle
       do k = 1, size (v,2)
          if (.not. active(k)) cycle
          do d = 1, size (grid)
             associate (y => ut(k)%data(d)%elts, inner => pr%level(d,l)%inner, big => round_to(k))
               do n = 1, inner%n
                  s = y(inner%e(1,n))
                  y(inner%e(1,n)) = 0.0_dp
                  do i = 1, 5
                     y(inner%src(i,n)) = y(inner%src(i,n)) + round_to_unit (inner%wgt(i,n) * s, big)
                  end do
               end do
             end associate
          end do
       end do
       call add_halo (ut(1:size (v,2)), l, NEAR)
       do k = 1, size (v,2)
          if (.not. active(k)) cycle
          do d = 1, size (grid)
             associate (y => ut(k)%data(d)%elts, outer => pr%level(d,l)%outer, penta => pr%level(d,l)%penta, big => round_to(k))
               do n = 1, penta%n
                  s = y(penta%e(1,n)) - y(penta%e(2,n))
                  y(penta%src(1,n)) = y(penta%src(1,n)) + round_to_unit (penta%wgt(1,n) * s, big)
               end do
               do n = 1, outer%n
                  s = y(outer%e(1,n)) - y(outer%e(2,n))
                  y(outer%src(1,n)) = y(outer%src(1,n)) + 2 * y(outer%e(2,n))
                  y(outer%e(:,n))   = 0.0_dp
                  do i = 1, 13
                     y(outer%src(i,n)) = y(outer%src(i,n)) + round_to_unit (outer%wgt(i,n) * s, big)
                  end do
               end do
             end associate
          end do
       end do
    end do

    v = 0.0_dp
    do k = 1, size (v,2)
       if (.not. active(k)) cycle
       do d = 1, size (grid)
          associate (y => ut(k)%data(d)%elts, leaf => pr%leaf(d), big => round_to(k))
            do l = level_start, level_end-1
               associate (mean => pr%level(d,l)%mean)
                 do n = 1, mean%n
                    s = round_to_unit (0.5_dp * y(mean%e(1,n)), big)
                    y(mean%e(1,n)) = 0.0_dp
                    y(mean%e(2,n)) = y(mean%e(2,n)) + s
                    y(mean%e(3,n)) = y(mean%e(3,n)) + s
                 end do
               end associate
            end do
            do i = 1, leaf%n
               v(leaf%first+i,k) = y(leaf%e(i))
               y(leaf%e(i)) = 0.0_dp
            end do
          end associate
       end do
    end do
  end subroutine interpolate_transpose


end module velo_projection_mod

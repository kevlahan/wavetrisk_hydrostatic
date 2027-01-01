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
  !   If every wavelet is kept there are none, and nothing is solved.
  !
  !   COST. The edges that E needs, along the edge of the refined regions, are listed once per grid with their stencils (type
  !   Projection, set_lists). The solver works on vectors over this list, with all layers of an edge together, and exchanges
  !   only the halo edges in it (comm_mpi_mod, HALO RULES 16).
  !
  !   SAME RESULT ON ANY NUMBER OF TASKS and after a restart. The terms of E^T are added in an order that depends on the
  !   numbering of the patches and on the exchange (comm_mpi_mod, add_edge_exchange). Each term is therefore rounded to a
  !   multiple of one unit, 2^-38 times the largest term of the right side in the layer: sums of such numbers are exact, so that
  !   their order does not matter (round_to_unit). The scalar products are exact sums (xsum_add).
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,       only : dp
  use shared_mod,     only : ADJZONE, AT_EDGE, DG, EDGE, end_pt, hex_s_offs, hex_sides, IJMINUS, IMINUSJPLUS, IPLUSJMINUS, &
       is_zero, Laplace_rotu, level_end, level_start, LORT, max_level, min_level, N_BDRY, NONE, opp_no, RT, S_VELO, TRIAG, &
       TRSK, UP, UPLT, z_null, zlevels

  use arch_mod,       only : rank
  use comm_mpi_mod,   only : add_edge_exchange, add_halo, ALL_ROWS, Edge_Exchange, exchange_edges, Halo_Rows, &
       list_edge_exchange, sum_int, sync_max_real, update_bdry, xsum_add, xsum_global_n, XSUM_LIMBS
  use domain_mod,     only : Domain, ed_idx, Float_Field, get_offs_Domain, grid, idx, wav_coeff
  use domain_ops_mod, only : apply_interscale_d, apply_onescale_d, apply_to_penta_d
  use dyn_arrays,     only : Int_Array
  use ops_mod,        only : MAX_VELO_BLOCK, n_velo_blk, velo_blk
  use patch_mod,      only : LAST, PATCH_SIZE
  use utils_mod,      only : fit_scratch
  use wavelet_mod,    only : Inner_Stencil, inner_velo_stencil, inverse_velo_transform, Iu_Base_Wgt, Outer_Stencil, &
       outer_velo_stencil, velo_wavelets

  implicit none

  private
  public :: own_triangle, project_drop, project_velo, rotu_weight, set_projection

  ! The solver works on vectors x(:,i), all layers of one edge together, of the edges that E needs on this rank, halo edges
  ! included: i is the place of the edge in this list (type Projection, at). An Edge_List holds places: the edges with values that
  ! follow from those of other edges, x(e(1:n_e,n)) = sum_i wgt(i,n) x(src(i,n)), i = 1 .. n_src.
  !   outer  n_e = 2: the second and the first half of a coarse edge, src(1,n). The sum gives the second; the first is
  !                   twice the value of the coarse edge minus the second
  !   penta  n_e = 2: one further term at a pentagon for the same two halves, added to the second and subtracted from the first
  !   inner  n_e = 1: an edge between the middles of two coarse edges
  !   mean   n_e = 3: a coarse edge and its two halves, whose mean it has
  type :: Edge_List
     integer               :: n = 0
     integer,  allocatable :: e(:,:), src(:,:)
     real(dp), allocatable :: wgt(:,:)
  end type Edge_List

  type :: Level_Lists
     type(Edge_List)     :: outer, penta, inner ! edges of this level that are interpolated from the level below
     type(Edge_List)     :: mean                ! edges of this level that have the mean of the level above
     type(Edge_Exchange) :: halves              ! the halo edges of this level that inner reads (after outer and penta)
     type(Edge_Exchange) :: coarse              ! those that the interpolations of the next level read
  end type Level_Lists

  type :: Projection
     type(Float_Field)              :: weight(1), rhs(1) ! weight of an edge in the norm, and of f on the right side
     type(Int_Array),   allocatable :: triangle(:)       ! REFINED and PARENT_REFINED flags of the triangles, per Domain
     type(Level_Lists), allocatable :: level(:)
     logical,           allocatable :: interpolated(:)   ! whether any rank has an interpolated edge at the level
     integer                        :: n = 0             ! number of the edges that E needs on this rank
     integer,           allocatable :: at(:,:)           ! their Domain and index
     real(dp),          allocatable :: m_norm(:)         ! their areas times the weights in the norm and on the right side
     real(dp),          allocatable :: m_rhs(:)
     integer                        :: n_leaf = 0        ! the coupled leaves, their places and areas
     integer,           allocatable :: leaf(:)
     real(dp),          allocatable :: area(:)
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
  type(Float_Field), allocatable, target :: wav_drop(:), velo_drop(:) ! project_drop
  type(Int_Array),   allocatable         :: place(:)                  ! set_lists: place of an edge in the list, 0 if not in it
  logical,           allocatable         :: read_halves(:), read_coarse(:) ! set_lists: places that inner reads at its own
                                                                           ! level, and that the next level reads
  real(dp),          allocatable         :: x(:,:), y(:,:)            ! arguments and results of E and E^T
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

    pr => rotu_projection
    call solve_leaves (f, u_kept)
    nullify (pr)
  end subroutine project_velo


  subroutine project_drop (wav, q)
    ! Sets the velocity wavelets that are no longer kept to zero, and adds the projection of their velocity to the kept wavelets
    ! wav and to the velocity q at level_start. At the finer levels q is then valid at the kept edges only, until the inverse
    ! transform that follows the adapt. Nothing changes if every wavelet to be dropped is zero
    implicit none
    type(Float_Field), intent(inout), target :: q(:), wav(:)

    integer  :: d, i, i1, i2, k, l, p
    real(dp) :: largest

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
          do p = 2, grid(d)%patch%length
             if (grid(d)%patch%elts(p)%level <= level_start) cycle
             call patch_edges (d, p, i1, i2)
             do i = i1, i2
                if (grid(d)%mask_e%elts(i) >= ADJZONE) then
                   kept(1)%data(d)%elts(i) = 1.0_dp
                else if (.not. is_zero (wav(k)%data(d)%elts(i))) then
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
       call solve_leaves (velo_drop, q)

       ! The velocity at the coarse edges with kept halves, then the wavelets
       do l = level_end-1, level_start, -1
          do d = 1, size (grid)
             do k = 1, size (wav), MAX_VELO_BLOCK
                n_velo_blk = min (MAX_VELO_BLOCK, size (wav)-k+1)
                do i = 1, n_velo_blk
                   velo_blk(i)%dvelo => velo_drop(k+i-1)%data(d)%elts
                end do
                call apply_interscale_d (mean_of_halves, grid(d), l, z_null, 0, 0)
             end do
          end do
       end do
       velo_drop%bdry_uptodate = .false.
       call update_bdry (velo_drop, NONE, 1011, rows=NEAR)
       do l = level_start, level_end-1
          do d = 1, size (grid)
             call velo_wavelets (velo_drop, wav_drop, d, l)
          end do
       end do
       do k = 1, size (wav)
          do d = 1, size (grid)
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
    ! project_drop: the velocities dvelo of velo_blk (ops_mod) at a coarse edge are the mean of its two halves, where these are kept
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: e, h(2), id_par, m

    id_par = idx (i_par, j_par, offs_par, dims_par)
    do e = 1, EDGE
       h = halves (i_chd, j_chd, e, offs_chd, dims_chd)
       if (dom%mask_e%elts(h(1)) < ADJZONE) cycle
       do m = 1, n_velo_blk
          velo_blk(m)%dvelo(EDGE*id_par+e) = 0.5_dp * (velo_blk(m)%dvelo(h(1)) + velo_blk(m)%dvelo(h(2)))
       end do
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
    ! Storage for the present grid
    implicit none

    call fit_one (kept(1))
    call fit_one (need(1))
    call fit_one (pr%weight(1))
    call fit_one (pr%rhs(1))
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
    integer,         intent(in)    :: e(:), src(:) ! places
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


  integer function place_of (d, e)
    ! The place in the list of edge e (from 1) of Domain d, which is added if it is not there yet
    implicit none
    integer, intent(in) :: d, e

    integer              :: n
    integer, allocatable :: at(:,:)
    logical, allocatable :: r(:)

    if (place(d)%elts(e) == 0) then
       n = size (pr%at,2)
       if (pr%n == n) then
          allocate (at(2,2*n));               at(:,1:n) = pr%at;      call move_alloc (at, pr%at)
          allocate (r(2*n), source = .false.); r(1:n)   = read_halves; call move_alloc (r, read_halves)
          allocate (r(2*n), source = .false.); r(1:n)   = read_coarse; call move_alloc (r, read_coarse)
       end if
       pr%n = pr%n + 1
       pr%at(:,pr%n) = [d, e]
       place(d)%elts(e) = pr%n
    end if
    place_of = place(d)%elts(e)
  end function place_of


  function places (d, e)
    ! place_of of several edges
    implicit none
    integer, intent(in) :: d, e(:)
    integer             :: i, places(size (e))

    do i = 1, size (e)
       places(i) = place_of (d, e(i))
    end do
  end function places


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
         if (any (.not. is_zero (x(e+1))) .or. any (btest (flags(c+1), REFINED))) then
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
         where (.not. is_zero (pr%rhs(1)%data(d)%elts(1:n))) grid(d)%mask_e%elts(1:n) = max (grid(d)%mask_e%elts(1:n), TRSK)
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
      on = .not. is_zero (w(EDGE*id+RT+1:EDGE*id+UP+1))
      if (Laplace_rotu == 2) then
         idE = idx (i+1, j,   offs, dims)
         idN = idx (i,   j+1, offs, dims)
         idW = idx (i-1, j,   offs, dims)
         idS = idx (i,   j-1, offs, dims)
         on(RT+1) = any (.not. is_zero (w([EDGE*id+RT, EDGE*id+DG, EDGE*idE+UP, EDGE*idS+UP, EDGE*idS+DG]+1)))
         on(DG+1) = any (.not. is_zero (w([EDGE*id+DG, EDGE*id+RT, EDGE*idE+UP, EDGE*id +UP, EDGE*idN+RT]+1)))
         on(UP+1) = any (.not. is_zero (w([EDGE*id+UP, EDGE*id+DG, EDGE*idN+RT, EDGE*idW+RT, EDGE*idW+DG]+1)))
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
    integer              :: d, e, i1, i2, l, n_int(level_start:level_end), p
    integer, allocatable :: leaf(:)

    if (allocated (pr%level)) deallocate (pr%level)
    allocate (pr%level(min_level:max_level))
    call start_list

    do d = 1, size (grid)
       need(1)%data(d)%elts = 0.0_dp
       do p = 2, grid(d)%patch%length
          if (grid(d)%patch%elts(p)%level <= level_start) cycle
          call patch_edges (d, p, i1, i2)
          where (grid(d)%mask_e%elts(i1:i2) < ADJZONE .and. &
               .not. (is_zero (pr%weight(1)%data(d)%elts(i1:i2)) .and. is_zero (pr%rhs(1)%data(d)%elts(i1:i2)))) &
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

    allocate (leaf(1024))
    pr%n_leaf = 0
    do d = 1, size (grid)
       do p = 2, grid(d)%patch%length
          l = grid(d)%patch%elts(p)%level
          if (l < level_start) cycle
          call patch_edges (d, p, i1, i2)
          do e = i1, i2
             if (need(1)%data(d)%elts(e) <= 0.0_dp) cycle
             if (l > level_start .and. grid(d)%mask_e%elts(e) < ADJZONE) cycle
             if (pr%n_leaf == size (leaf)) leaf = [leaf, leaf]
             pr%n_leaf = pr%n_leaf + 1
             leaf(pr%n_leaf) = place_of (d, e)
          end do
       end do
    end do
    pr%leaf = leaf(:pr%n_leaf)

    do l = level_start, level_end
       n_int(l) = pr%level(l)%outer%n + pr%level(l)%inner%n
    end do
    n_int = sum_int (n_int)
    if (allocated (pr%interpolated)) deallocate (pr%interpolated)
    allocate (pr%interpolated(level_start:level_end+1))
    pr%interpolated = [n_int > 0, .false.]
    do l = level_start, level_end
       if (pr%interpolated(l))   call list_edge_exchange (pr%level(l)%halves, l, place, read_halves(:pr%n))
       if (pr%interpolated(l+1)) call list_edge_exchange (pr%level(l)%coarse, l, place, read_coarse(:pr%n))
    end do
    call set_areas
  end subroutine set_lists


  subroutine start_list
    ! An empty list of the edges that E needs
    implicit none
    integer, parameter :: N_START = 1024
    integer            :: d

    if (allocated (place)) deallocate (place)
    allocate (place(size (grid)))
    do d = 1, size (grid)
       allocate (place(d)%elts(size (need(1)%data(d)%elts)), source = 0)
    end do
    if (allocated (pr%at)) deallocate (pr%at)
    if (allocated (read_halves)) deallocate (read_halves, read_coarse)
    allocate (pr%at(2,N_START))
    allocate (read_halves(N_START), read_coarse(N_START), source = .false.)
    pr%n = 0
  end subroutine start_list


  subroutine set_areas
    ! The areas of the edges of the list times their weights, zero at the halo edges, and those of the leaves
    implicit none
    integer  :: i, l
    real(dp) :: area

    pr%m_norm = spread (0.0_dp, 1, pr%n)
    pr%m_rhs  = pr%m_norm
    do l = level_start, level_end
       associate (lists => pr%level(l))
         do i = 1, lists%outer%n
            call set_area (lists%outer%e(1,i))
            call set_area (lists%outer%e(2,i))
         end do
         do i = 1, lists%inner%n
            call set_area (lists%inner%e(1,i))
         end do
         do i = 1, lists%mean%n
            call set_area (lists%mean%e(1,i))
            pr%m_norm(lists%mean%e(1,i)) = 0.0_dp
         end do
       end associate
    end do
    pr%area = spread (0.0_dp, 1, pr%n_leaf)
    do i = 1, pr%n_leaf
       call set_area (pr%leaf(i))
       pr%area(i) = area
    end do
  contains
    subroutine set_area (n)
      integer, intent(in) :: n

      associate (d => pr%at(1,n), e => pr%at(2,n))
        area = grid(d)%len%elts(e) * grid(d)%pedlen%elts(e)
        pr%m_norm(n) = area * pr%weight(1)%data(d)%elts(e)
        pr%m_rhs(n)  = area * pr%rhs(1)%data(d)%elts(e)
      end associate
    end subroutine set_area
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

    integer             :: at(5), d, e(6), idE, idN, idNE, n, src(5), t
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
       at  = places (d, src)
       call append_edges (pr%level(l)%inner, [place_of (d, st%edge(n))], at, wgt)
       read_coarse(at(1:3)) = .true.
       read_halves(at(4:5)) = .true.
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

    integer             :: at(13), d, e, h(2)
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
       at = places (d, st%edge)
       call append_edges (pr%level(l)%outer, places (d, h), at, wgt)
       read_coarse(at) = .true.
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
      integer  :: at(1), h(2), i
      real(dp) :: wgt

      h = EDGE*node + e + 1
      if (.not. interpolate (dom, h(1))) return
      wgt = Iu_Base_Wgt(n) + real (dom%I_u_wgt%elts(node(1)+1)%enc(n), dp)
      do i = 1, size (src)
         at = places (dom%id+1, [src(i)+1])
         call append_edges (pr%level(l)%penta, places (dom%id+1, h), at, [sgn(i) * wgt])
         read_coarse(at) = .true.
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
       if (is_zero (need(1)%data(d)%elts(e_par)) .and. is_zero (pr%rhs(1)%data(d)%elts(e_par))) cycle
       call append_edges (pr%level(l)%mean, places (d, [e_par, h]), [integer ::], [real(dp) ::])
       need(1)%data(d)%elts(h)     =  1.0_dp
       need(1)%data(d)%elts(e_par) = -1.0_dp
    end do
  end subroutine list_means


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    The solver
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine solve_leaves (f, u_kept)
    ! Solves E^T M E v = E^T M f at the coupled leaves, where f takes the value v. The residual stays orthogonal to w, the velocity
    ! u_kept of the kept wavelets at these leaves: conjugate gradients in which w is the first search direction, and each further
    ! one is made conjugate to it (deflation)
    implicit none
    type(Float_Field), intent(inout) :: f(:)
    type(Float_Field), intent(in)    :: u_kept(:)

    integer                                 :: i, it, k
    logical                                 :: active(size (f))
    real(dp), dimension(size (f))           :: beta, g, g_new, gamma, goal, step, waw, waz
    real(dp), dimension(size (f),pr%n_leaf) :: aw, p, q, r, v, w, z

    if (.not. any (pr%interpolated)) return
    if (allocated (x)) deallocate (x, y)
    allocate (x(size (f),pr%n), y(size (f),pr%n), source = 0.0_dp)

    call right_side (f, r)
    v = 0.0_dp
    call precondition
    goal = TOLERANCE**2 * scalar_products (r, z)

    do k = 1, size (f)
       do i = 1, pr%n_leaf
          w(k,i) = u_kept(k)%data(pr%at(1,pr%leaf(i)))%elts(pr%at(2,pr%leaf(i)))
       end do
    end do
    call scale_to_unit (w)
    call apply_normal (w, aw)
    call scalar_products_2 (w, aw, r, waw, step)
    where (waw > 0.0_dp)
       step = step / waw
    elsewhere ! no velocity
       step = 0.0_dp
    end where
    do i = 1, pr%n_leaf
       v(:,i) = step * w(:,i)
       r(:,i) = r(:,i) - step * aw(:,i)
    end do

    p = 0.0_dp
    g = 1.0_dp
    do it = 0, MAX_ITERATIONS
       call precondition
       call scalar_products_2 (z, r, aw, g_new, waz)
       active = g_new > goal
       if (.not. any (active) .or. it == MAX_ITERATIONS) exit
       ! A layer that is not active, perhaps with a zero right side, keeps v and r: its step is zero, and p must be finite
       beta  = 0.0_dp
       gamma = 0.0_dp
       where (active) beta = g_new / g
       where (active .and. waw > 0.0_dp) gamma = waz / waw
       do i = 1, pr%n_leaf
          p(:,i) = z(:,i) + beta * p(:,i) - gamma * w(:,i)
       end do
       g = g_new
       call apply_normal (p, q)
       step = scalar_products (p, q)
       where (active)
          step = g / step
       elsewhere
          step = 0.0_dp
       end where
       do i = 1, pr%n_leaf
          v(:,i) = v(:,i) + step * p(:,i)
          r(:,i) = r(:,i) - step * q(:,i)
       end do
    end do
    if (rank == 0 .and. any (active)) write (6,'(a,i0,a,es8.2)') "WARNING: velocity projection not converged after ", &
         MAX_ITERATIONS, " iterations: residual / right side = ", sqrt (maxval (g_new / goal, mask = active)) * TOLERANCE

    do k = 1, size (f)
       do i = 1, pr%n_leaf
          f(k)%data(pr%at(1,pr%leaf(i)))%elts(pr%at(2,pr%leaf(i))) = v(k,i)
       end do
    end do
    f%bdry_uptodate = .false.
    deallocate (x, y)
  contains
    subroutine precondition
      ! z = r / area
      integer :: i

      do i = 1, pr%n_leaf
         z(:,i) = r(:,i) / pr%area(i)
      end do
    end subroutine precondition
  end subroutine solve_leaves


  subroutine scale_to_unit (w)
    ! Multiplies w by a power of two, so that its products with the areas are as large as the terms of the right side, whose size
    ! sets the unit of the sums (round_to_unit). Zero in a layer with a zero right side
    implicit none
    real(dp), intent(inout) :: w(:,:)

    integer  :: i, k
    real(dp) :: factor(size (w,1)), largest(size (w,1))

    largest = 0.0_dp
    do i = 1, pr%n_leaf
       largest = max (largest, pr%area(i) * abs (w(:,i)))
    end do
    largest = sync_max_real (largest)
    factor = 0.0_dp
    do k = 1, size (w,1)
       if (largest(k) > 0.0_dp .and. round_to(k) > 0.0_dp) &
            factor(k) = scale (1.0_dp, exponent (round_to(k)) - 15 - exponent (largest(k)))
    end do
    do i = 1, pr%n_leaf
       w(:,i) = factor * w(:,i)
    end do
  end subroutine scale_to_unit


  function scalar_products (a, b) result (s)
    ! The exact sum of a b over the leaves of all ranks, for each layer
    implicit none
    real(dp), intent(in) :: a(:,:), b(:,:)
    real(dp)             :: s(size (a,1))
    integer              :: i, k
    integer(8)           :: acc(0:XSUM_LIMBS,size (a,1))

    acc = 0
    do i = 1, size (a,2)
       do k = 1, size (a,1)
          call xsum_add (acc(:,k), a(k,i) * b(k,i))
       end do
    end do
    call xsum_global_n (size (a,1), acc, s)
  end function scalar_products


  subroutine scalar_products_2 (a, b1, b2, s1, s2)
    ! s1 = scalar_products (a, b1) and s2 = scalar_products (a, b2) in one global sum
    implicit none
    real(dp), intent(in)  :: a(:,:), b1(:,:), b2(:,:)
    real(dp), intent(out) :: s1(:), s2(:)
    integer               :: i, k, n
    integer(8)            :: acc(0:XSUM_LIMBS,2*size (a,1))
    real(dp)              :: s(2*size (a,1))

    n = size (a,1)
    acc = 0
    do i = 1, size (a,2)
       do k = 1, n
          call xsum_add (acc(:,k),   a(k,i) * b1(k,i))
          call xsum_add (acc(:,n+k), a(k,i) * b2(k,i))
       end do
    end do
    call xsum_global_n (2*n, acc, s)
    s1 = s(1:n)
    s2 = s(n+1:2*n)
  end subroutine scalar_products_2


  elemental real(dp) function round_to_unit (a, big)
    ! a rounded to a multiple of the unit of the layer, big = 1.5 x 2^52 units
    implicit none
    real(dp), intent(in) :: a, big

    round_to_unit = (a + big) - big
  end function round_to_unit


  subroutine right_side (f, b)
    ! b = E^T M f. Sets the unit of each layer (SAME RESULT ON ANY NUMBER OF TASKS): the sums have 2^14 units of room above
    ! the largest term
    implicit none
    type(Float_Field), intent(in)  :: f(:)
    real(dp),          intent(out) :: b(:,:)

    integer  :: i, k
    real(dp) :: largest(size (f))

    largest = 0.0_dp
    do k = 1, size (f)
       do i = 1, pr%n
          if (is_zero (pr%m_rhs(i))) cycle ! f may not be set there
          y(k,i) = pr%m_rhs(i) * f(k)%data(pr%at(1,i))%elts(pr%at(2,i))
          largest(k) = max (largest(k), abs (y(k,i)))
       end do
    end do
    largest = sync_max_real (largest)
    if (allocated (round_to)) deallocate (round_to)
    allocate (round_to(size (f)), source = 0.0_dp)
    where (largest > 0.0_dp) round_to = 1.5_dp * scale (1.0_dp, exponent (largest) + 14)
    do i = 1, pr%n
       y(:,i) = round_to_unit (y(:,i), round_to)
    end do
    call interpolate_transpose (b)
  end subroutine right_side


  subroutine apply_normal (a, b)
    ! b = E^T M E a
    implicit none
    real(dp), intent(in)  :: a(:,:)
    real(dp), intent(out) :: b(:,:)
    integer :: i

    call interpolate_leaves (a)
    do i = 1, pr%n
       y(:,i) = round_to_unit (pr%m_norm(i) * x(:,i), round_to)
    end do
    call interpolate_transpose (b)
  end subroutine apply_normal


  subroutine interpolate_leaves (v)
    ! x = E v at the edges of the list
    implicit none
    real(dp), intent(in) :: v(:,:)

    integer  :: i, l, n
    real(dp) :: s(size (v,1))

    do i = 1, pr%n_leaf
       x(:,pr%leaf(i)) = v(:,i)
    end do
    do l = level_end-1, level_start, -1
       associate (mean => pr%level(l)%mean)
         do n = 1, mean%n
            x(:,mean%e(1,n)) = 0.5_dp * (x(:,mean%e(2,n)) + x(:,mean%e(3,n)))
         end do
       end associate
    end do

    do l = level_start, level_end
       associate (lists => pr%level(l))
         if (pr%interpolated(l)) then
            associate (outer => lists%outer, penta => lists%penta, inner => lists%inner)
              do n = 1, outer%n
                 s = 0.0_dp
                 do i = 1, 13
                    s = s + outer%wgt(i,n) * x(:,outer%src(i,n))
                 end do
                 x(:,outer%e(1,n)) = s
                 x(:,outer%e(2,n)) = 2 * x(:,outer%src(1,n)) - s
              end do
              do n = 1, penta%n
                 s = penta%wgt(1,n) * x(:,penta%src(1,n))
                 x(:,penta%e(1,n)) = x(:,penta%e(1,n)) + s
                 x(:,penta%e(2,n)) = x(:,penta%e(2,n)) - s
              end do
              call exchange_edges (lists%halves, x)
              do n = 1, inner%n
                 s = 0.0_dp
                 do i = 1, 5
                    s = s + inner%wgt(i,n) * x(:,inner%src(i,n))
                 end do
                 x(:,inner%e(1,n)) = s
              end do
            end associate
         end if
         if (pr%interpolated(l+1)) call exchange_edges (lists%coarse, x)
       end associate
    end do
  end subroutine interpolate_leaves


  subroutine interpolate_transpose (v)
    ! v = E^T y: the steps of interpolate_leaves in reverse, each transposed. Every edge passes its value on to those it was
    ! computed from
    implicit none
    real(dp), intent(out) :: v(:,:)

    integer  :: i, l, n
    real(dp) :: s(size (v,1))

    do l = level_end, level_start, -1
       associate (lists => pr%level(l))
         if (pr%interpolated(l+1)) call add_edge_exchange (lists%coarse, y)
         if (.not. pr%interpolated(l)) cycle
         associate (outer => lists%outer, penta => lists%penta, inner => lists%inner)
           do n = 1, inner%n
              s = y(:,inner%e(1,n))
              do i = 1, 5
                 y(:,inner%src(i,n)) = y(:,inner%src(i,n)) + round_to_unit (inner%wgt(i,n) * s, round_to)
              end do
           end do
           call add_edge_exchange (lists%halves, y)
           do n = 1, penta%n
              s = y(:,penta%e(1,n)) - y(:,penta%e(2,n))
              y(:,penta%src(1,n)) = y(:,penta%src(1,n)) + round_to_unit (penta%wgt(1,n) * s, round_to)
           end do
           do n = 1, outer%n
              s = y(:,outer%e(1,n)) - y(:,outer%e(2,n))
              y(:,outer%src(1,n)) = y(:,outer%src(1,n)) + 2 * y(:,outer%e(2,n))
              do i = 1, 13
                 y(:,outer%src(i,n)) = y(:,outer%src(i,n)) + round_to_unit (outer%wgt(i,n) * s, round_to)
              end do
           end do
         end associate
       end associate
    end do

    do l = level_start, level_end-1
       associate (mean => pr%level(l)%mean)
         do n = 1, mean%n
            s = round_to_unit (0.5_dp * y(:,mean%e(1,n)), round_to)
            y(:,mean%e(2,n)) = y(:,mean%e(2,n)) + s
            y(:,mean%e(3,n)) = y(:,mean%e(3,n)) + s
         end do
       end associate
    end do
    do i = 1, pr%n_leaf
       v(:,i) = y(:,pr%leaf(i))
    end do
  end subroutine interpolate_transpose


end module velo_projection_mod

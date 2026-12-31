module wavelet_mod
  
  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL, NORTHEAST, NORTHWEST, N_SUB_DOM_PER_DIM
  use shared_mod, only : ADJZONE, EDGE, TRSK, ZERO, Coord, scalars, hex_sides, hex_s_offs, nghb_pt, adj_tri, &
       no_adj_tri, bfly_tri, &
       end_pt, opp_no, N_BDRY, ORIGIN, IJMINUS, IJPLUS, IMINUS, IMINUSJPLUS, IPLUS, IPLUSJMINUS, JMINUS, JPLUS, RT, DG, UP, &
       Z_NULL, INSIDE, OUTER1, OUTER2, N_VARIABLE, vert_diffuse, zmin, zmax, zlevels, AT_NODE, radius, &
       UPZ, UZM, UZP, VMM, VMP, VMPP, VPP, UMZ, VPM, VPMM, WMM, WMMM, WMP, WPM, WPP, WPPP, &
       S_VELO, TRIAG, FROZEN, LORT, UPLT, NONE, POSIT, level_start, level_end, eps, N_CHDRN, min_level, max_level


  use arch_mod,       only : abort_run, glo_id, rank
  use comm_mod,       only : halo_edge_fed, halo_slot_fed, root_corner_e
  use comm_mpi_mod,   only : FORWARD_SCALAR, FORWARD_VELO, halo_current, halo_epoch, Halo_Rows, keep_halo_below, state_rows, &
       TREND_ROWS, sum_int, update_bdry, update_bdry1, update_bdry__finish, &
       update_bdry__start
  use domain_mod,     only : chd_offs, get_offs_Domain, init_Field
  use domain_ops_mod, only : apply_interscale_d, apply_interscale_d2, apply_onescale_d, apply_onescale_to_patch, &
       apply_to_penta_d
  use dyn_arrays,     only : init
  use geom_mod,       only : arc_intersect_test, cross, direction, dist, inner, mid_pt, normalize_Coord, vector, triarea
  use patch_mod,      only : init_Overl_Area, init_Iu_Wgt, init_RF_Wgt, Iu_wgt, LAST, LAST_BDRY, PATCH_SIZE
  use utils_mod,      only : zero_float
  use zero_poison_mod, only : ZERO_POISON_BUILD
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan

  use domain_mod, only : Domain, Float_Field, grid, velo, wav_coeff, wav_tke, wc_s, wc_u, scalar, idx, is_penta, &
       nidx, tri_idx, idx2, idx__fast, ed_idx
  use domain_mod, only : root_below_len, root_below_triarea

  implicit none

  
  private
  public :: forward_wavelet_transform, forward_scalar_transform
  public :: inverse_wavelet_transform, inverse_scalar_transform, inverse_velo_transform
  public :: Compute_scalar_wavelets, Restrict_velo, velo_wavelets
  public :: Restrict_scalar, scalar_restriction, init_wavelets, set_RF_wgts, set_WT_wgts
  public :: check_m, Prolong_full_weighting, Iu_Base_Wgt
  public :: root_scalar_wavelets, root_velo_wavelets, prepare_root_corner_velo
  public :: split_increment, restrict_increment
  public :: split_col, split_interp_init
  public :: Inner_Stencil, inner_velo_stencil, Outer_Stencil, outer_velo_stencil ! also velo_projection_mod
  type :: col_flags
     logical, allocatable :: v(:)
  end type col_flags
  type(col_flags), allocatable :: colf(:) ! split_col's flags, per Domain (split_interp_init)

  ! Split steps (restrict_increment): the state on which the increment is being restricted
  real(dp), dimension(:), pointer :: sstate => null ()

  ! BLOCKS OF FIELDS. The neighbours and the interpolation weights of a cell are the same for every layer and variable, and
  ! finding them costs as much as the arithmetic. So the kernels of the inverse transforms (Prolong_scalar,
  ! Reconstruct_scalar, Reconstruct_outer_velo, Reconstruct_inner_velo) and of the forward velocity transform
  ! (Compute_velo_wavelets) visit a cell once for a block of fields: they find the indices and weights, then do the
  ! arithmetic of the fields blk(1:n_blk), one after the other. set_block chooses the fields (one Domain's part of them).
  ! No field reads another, so the results do not depend on the size of the block.
  type :: Block_Field
     real(dp), pointer, contiguous :: x(:)  => null () ! values (scalar or velocity)
     real(dp), pointer, contiguous :: wc(:) => null () ! their wavelets
  end type Block_Field
  integer, parameter :: MAX_BLOCK = 16
  type(Block_Field)  :: blk(MAX_BLOCK)
  integer            :: n_blk = 0

  interface set_block
     procedure :: set_block_0, set_block_1, set_block_2
  end interface set_block

  ! The parent edges and weights that interpolate the velocity at an outer fine edge (outer_velo_stencil)
  type :: Outer_Stencil
     integer  :: edge(13) ! index (from 1) of the parent edge itself, then of its 12 neighbours
     real(dp) :: wgt(9)
  end type Outer_Stencil

  ! The edges that interpolate the velocity at the six inner fine edges of a parent cell (inner_velo_stencil): the
  ! circulation around each of the two parent triangles t gives that around its fine triangles, and each of these the
  ! velocity at its inner edge from those at its two other edges a and b
  type :: Inner_Stencil
     integer  :: par(3,LORT:UPLT), edge(6), a(6), b(6)                 ! edge indices (from 1)
     real(dp) :: len_par(3,LORT:UPLT), len(6), len_a(6), len_b(6)      ! edge lengths
     real(dp) :: triarea_par(LORT:UPLT), triarea(6)                    ! triangle areas
  end type Inner_Stencil

  ! Diagnostic of fill_unowned_even: number of unfed halo slots whose parent is itself unfed and odd, in the last
  ! inverse_wavelet_transform on this rank
  integer :: unfed_odd_parents = 0
  logical :: unfed_reported    = .false.
  ! Its sum over all ranks, for the grid of halo_epoch unfed_epoch and the levels unfed_jmin .. unfed_jmax
  integer :: unfed_total = 0, unfed_epoch = 0, unfed_jmin = 0, unfed_jmax = 0

  ! fill_unowned_even's slots per local Domain and level l. They depend only on the grid and its receive lists, so they
  ! are listed once per halo_epoch (HALO RULES 5) instead of found by a scan of every child patch at each call
  type :: Unowned_Even_List
     logical              :: found = .false.
     integer, allocatable :: chd(:), par(:) ! node index (from 0) of the level l+1 halo slot and of its level l parent
     logical, allocatable :: set(:)         ! slot at -2: set to its parent's value (at PATCH_SIZE: counted only)
     logical, allocatable :: odd(:)         ! parent odd and in an unfed halo slot: counted in unfed_odd_parents
  end type Unowned_Even_List
  type(Unowned_Even_List), allocatable, target :: unowned_even(:,:) ! (local Domain, min_level-1:max_level)
  integer                                      :: unowned_epoch = 0 ! halo_epoch of unowned_even

  ! inverse_wavelet_transform's extra-row visits of Prolong_scalar and Reconstruct_outer_velo, per local Domain and
  ! level l (extra_row_visits). Like fill_unowned_even's slots they depend only on the grid and its receive lists, so
  ! they are listed once per halo_epoch (HALO RULES 5)
  type :: Visit_List
     integer, allocatable :: p_par(:), c(:)     ! level l patch and number of its child patch
     integer, allocatable :: i_chd(:), j_chd(:) ! the visit's node in the child patch (one or both are PATCH_SIZE)
     integer, allocatable :: zero_e(:)          ! u only: bit e-1 set if the first half of edge e is set to zero after the visit
  end type Visit_List
  type :: Extra_Row_List
     logical          :: found = .false.
     type(Visit_List) :: s ! Prolong_scalar
     type(Visit_List) :: u ! Reconstruct_outer_velo
  end type Extra_Row_List
  type(Extra_Row_List), allocatable, target :: extra_row(:,:)      ! (local Domain, min_level-1:max_level)
  integer                                   :: extra_row_epoch = 0 ! halo_epoch of extra_row

  
  real(dp), parameter :: Iu_Base_Wgt(9) = [16.0_dp, -1.0_dp, 1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp] / 16.0_dp
  
  logical,  parameter :: lapack = .true. ! use lapack or local LU routine

  ! Velocity at the level below a computational root level, nodes -1..PATCH_SIZE/2 around the block of
  ! PATCH_SIZE/2 x PATCH_SIZE/2 nodes under the root patch (restricted from the root level, see root_velo_wavelets)
  real(dp) :: below_velo(EDGE,-1:PATCH_SIZE/2,-1:PATCH_SIZE/2)

  ! Velocities of the level below at the root-patch slots of the pole and pentagon corner communication
  ! (see prepare_root_corner_velo)
  type(Float_Field), allocatable :: corner_velo(:)

  
  interface
     
     subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
       use kind_mod, only : dp
       implicit none

       integer, intent(in)    :: n
       integer, intent(in)    :: nrhs
       integer, intent(in)    :: lda
       integer, intent(in)    :: ldb

       real(dp), intent(inout) :: a(lda,*)
       integer,  intent(out)   :: ipiv(*)
       real(dp), intent(inout) :: b(ldb,*)

       integer, intent(out) :: info
     end subroutine dgesv
     
  end interface

  interface forward_scalar_transform
     procedure :: forward_scalar_transform_0, forward_scalar_transform_1
  end interface forward_scalar_transform

  interface inverse_scalar_transform
     procedure :: inverse_scalar_transform_0, inverse_scalar_transform_1
  end interface inverse_scalar_transform

  interface split_increment
     procedure :: split_increment_1, split_increment_2
  end interface split_increment

  interface restrict_increment
     procedure :: restrict_increment_1, restrict_increment_2
  end interface restrict_increment

  interface inverse_velo_transform
     procedure inverse_velo_transform_0, inverse_velo_transform_1
  end interface inverse_velo_transform

  
contains
  

  subroutine forward_wavelet_transform (scaling, wavelet, jmin_in, jmax_in)
    ! Forward wavelet transform
    implicit none

    type(Float_Field), intent(inout), target :: scaling(:,:), wavelet(:,:)
    integer, optional, intent(in)            :: jmin_in, jmax_in
    
    integer :: d, jmin, jmax, k, l, v
    
    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if
    
    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine .. abort"
       call abort_run
    end if

    call zero_float (wavelet)
    wavelet%bdry_uptodate = .false.
    
    do l = jmax-1, max (jmin-1, ROOT_LEVEL), -1
       ! Compute scalar wavelet coefficients
       call update_bdry (scaling(scalars(1):scalars(2),:), l+1, 918)

       do k = 1, size(scaling,2)
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                scalar => scaling(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call apply_interscale_d (Compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
                nullify (scalar, wc_s)
             end do
          end do
       end do
       call update_bdry (wavelet(scalars(1):scalars(2),:), l+1, 919)

       ! Restrict scalars (sub-sample and lift) and velocity (average) from fine grid l+1 to coarse grid l
       do k = 1, size(scaling,2)
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                scalar => scaling(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call apply_interscale_d (Restrict_scalar, grid(d), l, z_null, 0, 1) ! +1 to include poles
                nullify (scalar, wc_s)
             end do
             velo => scaling(S_VELO,k)%data(d)%elts
             call apply_interscale_d (Restrict_velo, grid(d), l, z_null, 0, 0)
             nullify (velo)
          end do
       end do
       ! Restriction changed the scalars at level l (and l+1 at poles): their halos must be exchanged again before use.
       ! (Without this, a field whose halos were current on entry kept its pre-restriction halo values, so the
       ! wavelets depended on where Domain boundaries lie.)
       scaling(scalars(1):scalars(2),:)%bdry_uptodate = .false.
    end do

    if (jmin-1 < ROOT_LEVEL) then ! computational root: scalar wavelets of jmin relative to the level below
       call update_bdry (scaling(scalars(1):scalars(2),:), jmin, 918)
       do k = 1, size(scaling,2)
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                scalar => scaling(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call root_scalar_wavelets (grid(d))
                nullify (scalar, wc_s)
             end do
          end do
       end do
       call update_bdry (wavelet(scalars(1):scalars(2),:), jmin, 919)
    end if

    scaling%bdry_uptodate                          = .false.
    wavelet(scalars(1):scalars(2),:)%bdry_uptodate = .false.

    call update_bdry (scaling(S_VELO,:), NONE, 920)

    ! Compute vector wavelet coefficients
    do l = jmax-1, max (jmin-1, ROOT_LEVEL), -1
       do d = 1, size(grid)
          call velo_wavelets (scaling(S_VELO,:), wavelet(S_VELO,:), d, l)
       end do
    end do

    if (jmin-1 < ROOT_LEVEL) then ! computational root: velocity wavelets of jmin relative to the level below
       call prepare_root_corner_velo (scaling(S_VELO,:))
       do k = 1, size(scaling,2)
          do d = 1, size(grid)
             wc_u => wavelet(S_VELO,k)%data(d)%elts
             velo => scaling(S_VELO,k)%data(d)%elts
             call root_velo_wavelets (grid(d), d, k)
             nullify (wc_u, velo)
          end do
       end do
    end if
    wavelet(S_VELO,:)%bdry_uptodate = .false.
  end subroutine forward_wavelet_transform


  subroutine forward_scalar_transform_0 (scaling, wavelet, jmin_in, jmax_in)
    ! Forward scalar wavelet transform
    implicit none

    type(Float_Field), intent(inout), target :: scaling, wavelet
    integer, optional, intent(in)            :: jmin_in, jmax_in

    integer :: d, jmin, jmax, l

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine .. abort"
       call abort_run
    end if

    call zero_float (wavelet)
    wavelet%bdry_uptodate = .false.

    ! Down to the root level at the lowest, as forward_wavelet_transform: no level exists below ROOT_LEVEL (level_start)
    do l = jmax-1, max (jmin-1, ROOT_LEVEL), -1
       call update_bdry (scaling, l+1, 921, rows=Halo_Rows (2, 1))

       ! Compute scalar wavelet coefficients
       do d = 1, size(grid)
          scalar => scaling%data(d)%elts
          wc_s   => wavelet%data(d)%elts
          call apply_interscale_d (Compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
          nullify (scalar, wc_s)
       end do
       call update_bdry (wavelet, l+1, 922, rows=Halo_Rows (2, 2))

       ! Restrict scalars (sub-sample and lift) from fine grid l+1 to coarse grid l
       do d = 1, size(grid)
          scalar => scaling%data(d)%elts
          wc_s   => wavelet%data(d)%elts
          call apply_interscale_d (Restrict_scalar, grid(d), l, z_null, 0, 1) ! +1 to include poles
          nullify (scalar, wc_s)
       end do
       scaling%bdry_uptodate = .false.
       wavelet%bdry_uptodate = .false.
    end do
  end subroutine forward_scalar_transform_0


  subroutine forward_scalar_transform_1 (scaling, wavelet, jmin_in, jmax_in)
    ! Forward scalar wavelet transform
    implicit none

    type(Float_Field), intent(inout), target :: scaling(:), wavelet(:)
    integer, optional, intent(in)            :: jmin_in, jmax_in

    integer :: d, jmin, jmax, k, l

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine .. abort"
       call abort_run
    end if

    call zero_float (wavelet)
    wavelet%bdry_uptodate = .false.
    
    ! Down to the root level at the lowest (see forward_scalar_transform_0)
    do l = jmax-1, max (jmin-1, ROOT_LEVEL), -1
       call update_bdry (scaling, l+1, 923, rows=Halo_Rows (2, 1))

       ! Compute scalar wavelet coefficients
       do k = 1, size(scaling)
          do d = 1, size(grid)
             scalar => scaling(k)%data(d)%elts
             wc_s   => wavelet(k)%data(d)%elts
             call apply_interscale_d (Compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
             nullify (scalar, wc_s)
          end do
       end do
       call update_bdry (wavelet, l+1, 924, rows=Halo_Rows (2, 2))

       ! Restrict scalars (sub-sample and lift) from fine grid l+1 to coarse grid l
       do k = 1, size(scaling)
          do d = 1, size(grid)
             scalar => scaling(k)%data(d)%elts
             wc_s   => wavelet(k)%data(d)%elts
             call apply_interscale_d (Restrict_scalar, grid(d), l, z_null, 0, 1) ! +1 to include poles
             nullify (scalar, wc_s)
          end do
       end do
       scaling%bdry_uptodate = .false.
       wavelet%bdry_uptodate = .false.
    end do
  end subroutine forward_scalar_transform_1


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Split steps: increment form (adapt_mod's split_step_start / split_step_end)
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! A split step (Simple physics, vertical diffusion and TKE, the vertical remap, a pointwise Euler forcing) changes each
  ! level's columns on their own. Its increment delta = q* - q^n is kept at the nodes split_col flags (mask >= ADJZONE, and the
  ! TRSK-only nodes read before the inverse transform rebuilds them) and the three edges each owns (RT, DG, UP, as du_source),
  ! and set to zero elsewhere, where the inverse transform interpolates. It is then restricted from level_end down to
  ! level_start-1 with the operators the inverse transform inverts:
  ! R_p for node fields (subsample and lift, Restrict_scalar: where the even child was computed) and R_u for velocity (mean of
  ! the two child half-edges, where the half-edge that carries the wavelet is kept). So the coarse levels are the restriction of
  ! the finer ones again, as after an RK stage (whose trends are restricted, Dubos and Kevlahan 2013, Algorithm 2), and
  ! WT_after_step then reproduces every computed fine value that the adaptive grid keeps.

  subroutine split_increment_2 (q, q0)
    ! On entry q0 holds the state before the split step (q^n) and q the state after it (q*). On return q0 holds the increment
    ! delta = q - q0 at the nodes split_col flags and at the edges they own, and zero elsewhere, where q is reset to q^n.
    ! Every stored point of every level, halos included (a halo the step did not write keeps delta = 0; the owners' values
    ! arrive by exchange before anything reads them). Each point is one element of the Domain's arrays, so the flags
    ! (colf) apply to the arrays element by element: node id carries the flag of its column, edge EDGE*id+e that of its
    ! owner id
    implicit none
    type(Float_Field), intent(inout), target :: q(:,:), q0(:,:)

    integer :: d, e, k, n, v

    do k = 1, size (q,2)
       do d = 1, size (grid)
          n = grid(d)%node%length
          do v = scalars(1), scalars(2)
             call increment_array (q(v,k)%data(d)%elts(1:n), q0(v,k)%data(d)%elts(1:n), colf(d)%v(1:n))
          end do
          do e = 1, EDGE
             call increment_array (q(S_VELO,k)%data(d)%elts(e:EDGE*n:EDGE), q0(S_VELO,k)%data(d)%elts(e:EDGE*n:EDGE), &
                  colf(d)%v(1:n))
          end do
       end do
    end do
    q%bdry_uptodate  = .false.
    q0%bdry_uptodate = .false.
  end subroutine split_increment_2


  subroutine split_increment_1 (q, q0)
    ! split_increment_2 for a node field of its own (the TKE closure's tke)
    implicit none
    type(Float_Field), intent(inout), target :: q(:), q0(:)

    integer :: d, k, n

    do k = 1, size (q)
       do d = 1, size (grid)
          n = grid(d)%node%length
          call increment_array (q(k)%data(d)%elts(1:n), q0(k)%data(d)%elts(1:n), colf(d)%v(1:n))
       end do
    end do
    q%bdry_uptodate  = .false.
    q0%bdry_uptodate = .false.
  end subroutine split_increment_1


  subroutine increment_array (a, a0, comp)
    ! split_increment on one array: a holds q*, a0 q^n (on return the increment); comp the column flags
    implicit none
    real(dp), intent(inout) :: a(:), a0(:)
    logical,  intent(in)    :: comp(:)

    integer :: i

    do i = 1, size (a)
       if (comp(i)) then
          a0(i) = a(i) - a0(i)
       else
          a(i)  = a0(i)
          a0(i) = 0.0_dp
       end if
    end do
  end subroutine increment_array


  integer function inc_level_lo ()
    ! The lowest level the split-step increment is formed and restricted on: level_start-1 where the grid stores a level
    ! below level_start (the legacy layout: Domain%lev from min_level-1), else level_start (a layout whose lowest stored
    ! level is level_start, as the 640 build's computational root, where level_start is authoritative)
    inc_level_lo = max (level_start-1, lbound (grid(1)%lev, 1))
  end function inc_level_lo


  subroutine split_interp_init
    ! Sets the split steps' column flags (split_col) on the current masks. split_step_start calls it
    ! at every split step: the masks change at each adapt
    integer :: d, l

    if (allocated (colf)) deallocate (colf)
    allocate (colf(size (grid)))
    do d = 1, size (grid)
       colf(d)%v = grid(d)%mask_n%elts(1:grid(d)%node%length) >= TRSK ! slots set below keep this (computed)
       do l = level_start, level_end
          call apply_onescale_d (set_col, grid(d), l, z_null, -1, 1)
       end do
    end do
  end subroutine split_interp_init


  subroutine set_col (dom, i, j, zlev, offs, dims)
    ! split_col's flag at node (i,j): nodes with mask >= ADJZONE, and of the TRSK-only nodes only those whose value a kept
    ! wavelet reads before the inverse transform rebuilds it:
    !   - an even node (a parent's even child) with a kept odd node (mask >= ADJZONE) among its 12 odd neighbours: these
    !     are the Interp_node stencils that read it (Compute_scalar_wavelets) and Restrict_scalar's lift stencil;
    !   - a node owning a kept edge (mask_e >= ADJZONE): the edge's value comes from its owner's column.
    ! The other TRSK-only nodes take the values the inverse transform gives them (interpolation, zero wavelet)
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims

    integer, parameter :: OFF(2,12) = reshape ([1,0, -1,0, -1,-2, 1,2, 1,1, -1,-1, -1,1, 1,-1, 0,1, 0,-1, 2,1, -2,-1], [2,12])
    integer :: e, id, m, n

    id = idx (i, j, offs, dims)
    m  = dom%mask_n%elts(id+1)
    if (m >= ADJZONE .or. m < TRSK) return
    do e = 1, EDGE
       if (dom%mask_e%elts(EDGE*id+e) >= ADJZONE) return
    end do
    if (modulo (i, 2) == 0 .and. modulo (j, 2) == 0) then
       do n = 1, 12
          if (dom%mask_n%elts(idx (i+OFF(1,n), j+OFF(2,n), offs, dims)+1) >= ADJZONE) return
       end do
    end if
    colf(dom%id+1)%v(id+1) = .false.
  end subroutine set_col


  logical function split_col (dom, i, j, offs, dims)
    ! Whether a split step computes the column of node (i,j) (its scalars and its three edges RT, DG, UP): the flags set_col
    ! sets, that is every node with mask >= ADJZONE and the TRSK-only nodes read before the inverse transform rebuilds them.
    ! The other TRSK-only nodes are interpolated, as they serve only the TRSK stencils of the dynamics
    type(Domain),                   intent(in) :: dom
    integer,                        intent(in) :: i, j
    integer, dimension(N_BDRY+1),   intent(in) :: offs
    integer, dimension(2,N_BDRY+1), intent(in) :: dims

    split_col = colf(dom%id+1)%v(idx (i, j, offs, dims)+1)
  end function split_col


  subroutine restrict_increment_2 (q, inc, wavelet)
    ! Restrict the increment inc (split_increment) from level_end down to level_start-1 and add each coarse value's change to q.
    ! wavelet is scratch (the caller's WT_after_step recomputes it). Its scalar part holds the increment's wavelets, computed only
    ! at odd nodes with mask >= ADJZONE (the others stay zero, as compress_wavelets leaves them), so that the lift is the one the
    ! inverse transform undoes.
    !
    ! HALOS: each level's scalar increments are exchanged (1001) before their wavelets are computed, and the wavelets (1002)
    ! before the lift reads them. The velocity restriction reads interior child edges only. q's halos are stale on return
    implicit none
    type(Float_Field), intent(inout), target :: q(:,:), inc(:,:), wavelet(:,:)

    integer :: d, k, l, v

    call zero_float (wavelet(scalars(1):scalars(2),:))
    do l = level_end-1, inc_level_lo (), -1
       call update_bdry (inc(scalars(1):scalars(2),:), l+1, 1001, rows=[Halo_Rows (2, 1)]) ! Interp_node reads i-2 .. i+2
       do k = 1, size (q,2)
          do d = 1, size (grid)
             do v = scalars(1), scalars(2)
                scalar => inc(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call apply_interscale_d (Compute_scalar_wavelets_inc, grid(d), l, z_null, 0, 0)
             end do
          end do
       end do
       wavelet(scalars(1):scalars(2),:)%bdry_uptodate = .false.
       call update_bdry (wavelet(scalars(1):scalars(2),:), l+1, 1002, rows=[Halo_Rows (2, 2)])

       do k = 1, size (q,2)
          do d = 1, size (grid)
             do v = scalars(1), scalars(2)
                sstate => q(v,k)%data(d)%elts
                scalar => inc(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call apply_interscale_d (Restrict_scalar_inc, grid(d), l, z_null, 0, 1) ! +1 to include poles
             end do
             sstate => q(S_VELO,k)%data(d)%elts
             velo   => inc(S_VELO,k)%data(d)%elts
             call apply_interscale_d (Restrict_velo_inc, grid(d), l, z_null, 0, 0)
          end do
       end do
       inc%bdry_uptodate = .false. ! level l changed
    end do
    nullify (sstate, scalar, velo, wc_s)
    q%bdry_uptodate       = .false.
    wavelet%bdry_uptodate = .false.
  end subroutine restrict_increment_2


  subroutine Compute_scalar_wavelets_inc (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Compute_scalar_wavelets for restrict_increment: at the odd children with mask >= ADJZONE (the kept wavelets, the ones
    ! WT_after_step's inverse transform reads)
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_chd, idN_chd, idE_chd, idNE_chd, id2N_chd, id2E_chd, id2S_chd, id2W_chd, id2NE_chd

    id_chd    = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idN_chd   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idE_chd   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    id2N_chd  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    id2E_chd  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)
    id2S_chd  = idx (i_chd,   j_chd-2, offs_chd, dims_chd)
    id2W_chd  = idx (i_chd-2, j_chd,   offs_chd, dims_chd)
    id2NE_chd = idx (i_chd+2, j_chd+2, offs_chd, dims_chd)

    if (dom%mask_n%elts(idE_chd+1) >= ADJZONE) &
         wc_s(idE_chd+1)  = scalar(idE_chd+1)  - Interp_node (node_weights (dom, idE_chd), &
              scalar(id_chd+1), scalar(id2E_chd+1), scalar(id2NE_chd+1), scalar(id2S_chd+1))
    if (dom%mask_n%elts(idNE_chd+1) >= ADJZONE) &
         wc_s(idNE_chd+1) = scalar(idNE_chd+1) - Interp_node (node_weights (dom, idNE_chd), &
              scalar(id2NE_chd+1), scalar(id_chd+1), scalar(id2E_chd+1), scalar(id2N_chd+1))
    if (dom%mask_n%elts(idN_chd+1) >= ADJZONE) &
         wc_s(idN_chd+1)  = scalar(idN_chd+1)  - Interp_node (node_weights (dom, idN_chd), &
              scalar(id_chd+1), scalar(id2N_chd+1), scalar(id2W_chd+1), scalar(id2NE_chd+1))
  end subroutine Compute_scalar_wavelets_inc


  subroutine restrict_increment_1 (q, inc, wavelet)
    ! restrict_increment_2 for a node field of its own (the TKE closure's tke)
    implicit none
    type(Float_Field), intent(inout), target :: q(:), inc(:), wavelet(:)

    integer :: d, k, l

    call zero_float (wavelet)
    do l = level_end-1, inc_level_lo (), -1
       call update_bdry (inc, l+1, 1003, rows=Halo_Rows (2, 1))
       do k = 1, size (q)
          do d = 1, size (grid)
             scalar => inc(k)%data(d)%elts
             wc_s   => wavelet(k)%data(d)%elts
             call apply_interscale_d (Compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
          end do
       end do
       wavelet%bdry_uptodate = .false.
       call update_bdry (wavelet, l+1, 1004, rows=Halo_Rows (2, 2))
       do k = 1, size (q)
          do d = 1, size (grid)
             sstate => q(k)%data(d)%elts
             scalar => inc(k)%data(d)%elts
             wc_s   => wavelet(k)%data(d)%elts
             call apply_interscale_d (Restrict_scalar_inc, grid(d), l, z_null, 0, 1) ! +1 to include poles
          end do
       end do
       inc%bdry_uptodate = .false.
    end do
    nullify (sstate, scalar, wc_s)
    q%bdry_uptodate       = .false.
    wavelet%bdry_uptodate = .false.
  end subroutine restrict_increment_1


  subroutine Restrict_scalar_inc (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! R_p of the increment (scalar) onto the parent where its even child was computed (Restrict_scalar's gate: child
    ! mask >= TRSK); the parent's state (sstate) changes by as much as its increment
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer  :: id_par
    real(dp) :: old

    id_par = idx (i_par, j_par, offs_par, dims_par) + 1
    if (.not. split_col (dom, i_chd, j_chd, offs_chd, dims_chd)) return ! the parent keeps its own increment
    old = scalar(id_par)
    call Restrict_scalar (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    sstate(id_par) = sstate(id_par) + (scalar(id_par) - old)
  end subroutine Restrict_scalar_inc


  subroutine Restrict_velo_inc (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! R_u of the velocity increment (velo) onto each parent edge whose wavelet half-edge (id2 of Compute_velo_wavelets: the
    ! odd child's RT and UP edges, the even child's DG edge) is kept (mask >= ADJZONE): there the inverse transform rebuilds
    ! both half-edges from the parent and that wavelet, exactly when the parent is their mean. The parent's state (sstate)
    ! changes by as much as its increment
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_par, id_chd, idE_chd, idN_chd, idNE_chd

    id_par   = idx (i_par,   j_par,   offs_par, dims_par)
    id_chd   = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    ! Both halves must have been computed (split_col): otherwise the parent keeps its own increment
    if (dom%mask_e%elts(EDGE*idE_chd+RT+1) >= ADJZONE .and. split_col (dom, i_chd, j_chd, offs_chd, dims_chd) .and. &
         split_col (dom, i_chd+1, j_chd, offs_chd, dims_chd)) call mean (RT, id_chd, idE_chd)
    if (dom%mask_e%elts(EDGE*id_chd +DG+1) >= ADJZONE .and. split_col (dom, i_chd, j_chd, offs_chd, dims_chd) .and. &
         split_col (dom, i_chd+1, j_chd+1, offs_chd, dims_chd)) call mean (DG, idNE_chd, id_chd)
    if (dom%mask_e%elts(EDGE*idN_chd+UP+1) >= ADJZONE .and. split_col (dom, i_chd, j_chd, offs_chd, dims_chd) .and. &
         split_col (dom, i_chd, j_chd+1, offs_chd, dims_chd)) call mean (UP, id_chd, idN_chd)
  contains
    subroutine mean (e, id1, id2)
      integer, intent(in) :: e, id1, id2

      integer  :: ip
      real(dp) :: new

      ip  = EDGE*id_par + e + 1
      new = 0.5_dp * (velo(EDGE*id1+e+1) + velo(EDGE*id2+e+1))
      sstate(ip) = sstate(ip) + (new - velo(ip))
      velo(ip)   = new
    end subroutine mean
  end subroutine Restrict_velo_inc


  integer function first_read_level (jmin, jmax)
    ! An inverse transform from level jmin to jmax exchanges the halos of its input at levels first_read_level .. jmin. It reads
    ! level jmin only: it computes each finer level and exchanges it before reading its halo. Up to level_end the coarser
    ! levels are exchanged too, so that on exit every level below jmax is current (keep_halo_below, HALO RULES 13). A
    ! transform that stops below level_end (the multigrid's) leaves such levels only if every level was current on entry
    implicit none
    integer, intent(in) :: jmin, jmax

    first_read_level = jmin
    if (jmax == level_end) first_read_level = min (jmin, max (level_start-1, ROOT_LEVEL))
  end function first_read_level


  subroutine set_block_0 (scaling, wavelet, d)
    ! The block of fields is one field on Domain d
    implicit none
    type(Float_Field), intent(in), target :: scaling, wavelet
    integer,           intent(in)         :: d

    n_blk = 1
    blk(1)%x  => scaling%data(d)%elts
    blk(1)%wc => wavelet%data(d)%elts
  end subroutine set_block_0


  subroutine set_block_1 (scaling, wavelet, k1, d)
    ! The block of fields is layers k1, k1+1, .. of a field on Domain d (at most MAX_BLOCK)
    implicit none
    type(Float_Field), intent(in), target :: scaling(:), wavelet(:)
    integer,           intent(in)         :: d, k1

    integer :: m

    n_blk = min (MAX_BLOCK, size (scaling) - k1 + 1)
    do m = 1, n_blk
       blk(m)%x  => scaling(k1+m-1)%data(d)%elts
       blk(m)%wc => wavelet(k1+m-1)%data(d)%elts
    end do
  end subroutine set_block_1


  subroutine set_block_2 (scaling, wavelet, k1, d)
    ! The block of fields is every variable of layers k1, k1+1, .. on Domain d (at most MAX_BLOCK/number of variables)
    implicit none
    type(Float_Field), intent(in), target :: scaling(:,:), wavelet(:,:)
    integer,           intent(in)         :: d, k1

    integer :: k, v

    n_blk = 0
    do k = k1, min (k1 + MAX_BLOCK/size (scaling,1) - 1, size (scaling,2))
       do v = 1, size (scaling,1)
          n_blk = n_blk + 1
          blk(n_blk)%x  => scaling(v,k)%data(d)%elts
          blk(n_blk)%wc => wavelet(v,k)%data(d)%elts
       end do
    end do
  end subroutine set_block_2


  subroutine block_to_penta (routine, d, l)
    ! Applies a routine that works on velo and wc_u to the level l pentagon patches of Domain d, for each field of the block
    implicit none
    procedure(zero_penta_corners) :: routine
    integer, intent(in)           :: d, l

    integer :: m

    do m = 1, n_blk
       velo => blk(m)%x
       wc_u => blk(m)%wc
       call apply_to_penta_d (routine, grid(d), l, z_null)
    end do
    nullify (velo, wc_u)
  end subroutine block_to_penta


  subroutine velo_wavelets (scaling, wavelet, d, l)
    ! Velocity wavelets of level l+1 on Domain d, for every layer of the field
    implicit none
    type(Float_Field), intent(in), target :: scaling(:), wavelet(:)
    integer,           intent(in)         :: d, l

    integer :: k

    do k = 1, size(scaling), MAX_BLOCK
       call set_block (scaling, wavelet, k, d)
       call block_to_penta (zero_penta_corners, d, l) ! Compute_velo_wavelets reads them at level l
       call apply_interscale_d (Compute_velo_wavelets, grid(d), l, z_null, 0, 0)
       call block_to_penta (Compute_velo_wavelets_penta, d, l)
    end do
  end subroutine velo_wavelets


  subroutine inverse_wavelet_transform (wavelet, scaling, jmin_in, jmax_in)
    ! Inverse wavelet transform
    implicit none
    integer, optional                         :: jmin_in, jmax_in
    type(Float_Field), dimension(:,:), target :: scaling, wavelet

    integer :: d, jmin, jmax, k, l, n_scalars, n_unfed, v
    logical :: current(size(scaling,1),size(scaling,2))
    type(Halo_Rows) :: rows_in(N_VARIABLE)

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine ... abort"
       call abort_run
    end if

    ! The wavelets' halos: the scalar wavelets only, from level jmin+1 on (level l+1 is rebuilt from the values of level l and
    ! the wavelets of level l+1). Prolong_scalar reads the scalar wavelets around every even node.
    ! The kernels read a velocity wavelet only at an edge they write, which lies in the patch itself except at the
    ! extra-row visits of Reconstruct_outer_velo, made only where an edge they write is unfed (extra_row_visits). Such
    ! a visit reads the wavelet of the second half of each parent edge and derives both halves from it:
    ! - where the second half is unfed, no exchange brings its wavelet;
    ! - where both halves are fed, the exchange of the velocity at level l+1 replaces them before anything reads them;
    ! - where the second half is fed and the first is not (beyond a pole corner: 10 visits a level where the grid is
    !   refined there), the first half would depend on the wavelet's halo. It is a corner halo edge of the kind that
    !   the halo-row parents of a pentagon corner write (zero_penta_corners, group 2), with no value of its own, and
    !   nothing reads it: extra_row_visits sets it to zero, so that it does not depend on what an earlier exchange
    !   left in the halo (in the ZERO-node poison build to NaN, which a reader would spread into the results).
    ! So no velocity wavelet from a fed halo slot is needed. The halos of the velocity wavelets stay marked as not
    ! current (HALO RULES 1: a later reader exchanges them).
    call update_bdry1 (wavelet(scalars(1):scalars(2),:), max (jmin+1, level_start), jmax, 802, &
         rows=[Halo_Rows (2, 2)])
    rows_in = state_rows (FORWARD_SCALAR, FORWARD_VELO)
    do v = 1, size (scaling,1)
       current(v,:) = halo_current (scaling(v,:), rows_in(v)) .or. jmax == level_end
    end do
    call update_bdry1 (scaling, first_read_level (jmin, jmax), jmin, 803, rows=rows_in)

    if (jmin < jmax) scaling%bdry_uptodate = .false. ! else no level is written
    unfed_odd_parents = 0
    n_scalars = scalars(2) - scalars(1) + 1
    do l = jmin, jmax-1
       ! Prolong scalars to finer nodes existing at coarser grid (undo lifting)
       do d = 1, size(grid)
          do k = 1, size(scaling,2), MAX_BLOCK/n_scalars
             call set_block (scaling(scalars(1):scalars(2),:), wavelet(scalars(1):scalars(2),:), k, d)
             call apply_interscale_d2 (Prolong_scalar, grid(d), l, z_null, 0, 0)
             call extra_row_visits (grid(d), l, velocity = .false.) ! the slots at PATCH_SIZE that nothing else writes
             call fill_unowned_even (grid(d), l, count_parents = k == 1) ! Reconstruct_scalar reads them
          end do
       end do

       if (l > jmin) call update_bdry__finish (scaling(S_VELO,:), l) ! for next outer velocity

       call update_bdry__start (scaling(scalars(1):scalars(2),:), l+1, rows=[Halo_Rows (2, 1)]) ! for Reconstruct_scalar

       ! Prolong outer velocities at finer edges (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          do k = 1, size(scaling,2), MAX_BLOCK
             call set_block (scaling(S_VELO,:), wavelet(S_VELO,:), k, d)
             call block_to_penta (zero_penta_corners, d, l) ! Reconstruct_outer_velo reads them at level l
             call apply_interscale_d2 (Reconstruct_outer_velo, grid(d), l, z_null, 0, 0)
             call extra_row_visits (grid(d), l, velocity = .true.) ! the edges at PATCH_SIZE that nothing else writes
             call block_to_penta (Reconstruct_velo_penta, d, l)
          end do
       end do

       call update_bdry__finish (scaling(scalars(1):scalars(2),:), l+1)
       call update_bdry__start (scaling(S_VELO,:), l+1, rows=Halo_Rows (1, 1)) ! for Reconstruct_inner_velo

       ! Prolong scalars at finer nodes not existing at coarser grid (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          do k = 1, size(scaling,2), MAX_BLOCK/n_scalars
             call set_block (scaling(scalars(1):scalars(2),:), wavelet(scalars(1):scalars(2),:), k, d)
             call apply_interscale_d (Reconstruct_scalar, grid(d), l, z_null, 0, 0)
          end do
       end do

       call update_bdry__finish (scaling(S_VELO,:), l+1)

       ! The next level's Prolong_scalar reads level l+1 scalars in the halo (parents of its +1 row): exchange them now
       ! that Reconstruct_scalar has computed the odd nodes (after the velocity exchange above has finished: one at a time)
       if (l < jmax-1) call update_bdry (scaling(scalars(1):scalars(2),:), l+1, 826, rows=[TREND_ROWS])

       ! Prolong inner velocities at finer edges (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          do k = 1, size(scaling,2), MAX_BLOCK
             call set_block (scaling(S_VELO,:), wavelet(S_VELO,:), k, d)
             call apply_interscale_d (Reconstruct_inner_velo, grid(d), l, z_null, 0, 0)
          end do
       end do

       scaling%bdry_uptodate = .false. ! level l+1 was written above (marked before the split exchange opens)

       if (l < jmax-1) call update_bdry__start (scaling(S_VELO,:), l+1, rows=TREND_ROWS) ! for next outer velocity
    end do

    do v = 1, size (scaling,1)
       call keep_halo_below (scaling(v,:), jmin, jmax, rows_in(v), TREND_ROWS, current(v,:))
    end do

    ! Diagnostic: unfed halo slots whose parent is itself unfed and odd (not set by anything). Printed at the first
    ! transform and whenever it is not zero. The count depends only on the grid (no mask is ever FROZEN) and on jmin
    ! and jmax, which every rank has alike: summed once per grid change and level range (HALO RULES 5)
    if (unfed_epoch /= halo_epoch .or. unfed_jmin /= jmin .or. unfed_jmax /= jmax) then
       unfed_total = sum_int (unfed_odd_parents)
       unfed_epoch = halo_epoch
       unfed_jmin  = jmin
       unfed_jmax  = jmax
    end if
    n_unfed = unfed_total
    if (rank == 0 .and. (n_unfed /= 0 .or. .not. unfed_reported)) &
         write (6,'(a,i0)') "inverse_wavelet_transform: unfed halo slots with an unfed odd parent = ", n_unfed
    unfed_reported = .true.
  end subroutine inverse_wavelet_transform


  subroutine inverse_scalar_transform_0 (wavelet, scaling, jmin_in, jmax_in)
    ! Inverse scalar wavelet transform
    implicit none

    integer, optional, intent(in)            :: jmin_in, jmax_in
    type(Float_Field), intent(inout), target :: scaling, wavelet

    integer :: d, jmin, jmax, l
    logical :: current

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine ... abort"
       call abort_run
    end if

    call update_bdry1 (wavelet, max (jmin+1, level_start), jmax, 809, rows=Halo_Rows (2, 2))
    current = halo_current (scaling, FORWARD_SCALAR) .or. jmax == level_end
    call update_bdry1 (scaling, first_read_level (jmin, jmax), jmin, 810, rows=FORWARD_SCALAR)

    if (jmin < jmax) scaling%bdry_uptodate = .false. ! else no level is written
    do l = jmin, jmax-1
       ! Prolong scalar to finer nodes existing at coarser grid (undo lifting)
       do d = 1, size(grid)
          call set_block (scaling, wavelet, d)
          call apply_interscale_d2 (Prolong_scalar, grid(d), l, z_null, 0, 1) ! needs wc
          call fill_unowned_even (grid(d), l, count_parents = .false.) ! Reconstruct_scalar reads them
       end do
       call update_bdry (scaling, l+1, 925, rows=Halo_Rows (2, 1)) ! for Reconstruct_scalar

       ! Prolong scalars at finer nodes not existing at coarser grid (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          call set_block (scaling, wavelet, d)
          call apply_interscale_d (Reconstruct_scalar, grid(d), l, z_null, 0, 0)
       end do
       scaling%bdry_uptodate = .false.
       if (l < jmax-1) call update_bdry (scaling, l+1, 827, rows=TREND_ROWS) ! next level's Prolong_scalar reads these too
    end do
    call keep_halo_below (scaling, jmin, jmax, FORWARD_SCALAR, TREND_ROWS, current)
  end subroutine inverse_scalar_transform_0


  subroutine inverse_scalar_transform_1 (wavelet, scaling, jmin_in, jmax_in)
    ! Inverse scalar wavelet transform
    implicit none

    integer, optional, intent(in)            :: jmin_in, jmax_in
    type(Float_Field), intent(inout), target :: scaling(:), wavelet(:)

    integer :: d, jmin, jmax, k, l
    logical :: current(size(scaling))

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine ... abort"
       call abort_run
    end if

    call update_bdry1 (wavelet, max (jmin+1, level_start), jmax, 811, rows=Halo_Rows (2, 2))
    current = halo_current (scaling, FORWARD_SCALAR) .or. jmax == level_end
    call update_bdry1 (scaling, first_read_level (jmin, jmax), jmin, 812, rows=FORWARD_SCALAR)

    if (jmin < jmax) scaling%bdry_uptodate = .false. ! else no level is written
    do l = jmin, jmax-1
       ! Prolong scalar to finer nodes existing at coarser grid (undo lifting)
       do d = 1, size(grid)
          do k = 1, size(scaling), MAX_BLOCK
             call set_block (scaling, wavelet, k, d)
             call apply_interscale_d2 (Prolong_scalar, grid(d), l, z_null, 0, 1) ! needs wc
             call fill_unowned_even (grid(d), l, count_parents = .false.) ! Reconstruct_scalar reads them
          end do
       end do
       call update_bdry (scaling, l+1, 926, rows=Halo_Rows (2, 1)) ! for Reconstruct_scalar

       ! Prolong scalars at finer nodes not existing at coarser grid (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          do k = 1, size(scaling), MAX_BLOCK
             call set_block (scaling, wavelet, k, d)
             call apply_interscale_d (Reconstruct_scalar, grid(d), l, z_null, 0, 0)
          end do
       end do
       scaling%bdry_uptodate = .false.
       if (l < jmax-1) call update_bdry (scaling, l+1, 828, rows=TREND_ROWS) ! next level's Prolong_scalar reads these too
    end do
    call keep_halo_below (scaling, jmin, jmax, FORWARD_SCALAR, TREND_ROWS, current)
  end subroutine inverse_scalar_transform_1


  subroutine inverse_velo_transform_0 (wavelet, scaling, jmin_in, jmax_in)
    ! Inverse velocity wavelet transform
    implicit none
    integer, optional         :: jmin_in, jmax_in
    type(Float_Field), target :: scaling, wavelet
    
    integer :: d, jmin, jmax, l
    logical :: current

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine ... abort"
       call abort_run
    end if

    call update_bdry1 (wavelet, max (jmin+1, level_start), jmax, 813, rows=Halo_Rows (2, 2))
    current = halo_current (scaling, FORWARD_VELO) .or. jmax == level_end
    call update_bdry1 (scaling, first_read_level (jmin, jmax), jmin, 814, rows=FORWARD_VELO)

    if (jmin < jmax) scaling%bdry_uptodate = .false. ! else no level is written
    do l = jmin, jmax-1
       if (l > jmin) call update_bdry__finish (scaling, l) ! for next outer velocity

       ! Prolong outer velocities at finer edges (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          call set_block (scaling, wavelet, d)
          call block_to_penta (zero_penta_corners, d, l) ! Reconstruct_outer_velo reads them at level l
          call apply_interscale_d2 (Reconstruct_outer_velo, grid(d), l, z_null, 0, 1) ! needs val
          call block_to_penta (Reconstruct_velo_penta, d, l)
       end do

       call update_bdry (scaling, l+1, 927, rows=Halo_Rows (1, 1)) ! for Reconstruct_inner_velo

       ! Prolong inner velocities at finer edges (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          call set_block (scaling, wavelet, d)
          call apply_interscale_d (Reconstruct_inner_velo, grid(d), l, z_null, 0, 0)
       end do

       scaling%bdry_uptodate = .false. ! level l+1 was written above (marked before the split exchange opens)

       if (l < jmax-1) call update_bdry__start (scaling, l+1, rows=TREND_ROWS) ! for next outer velocity
    end do
    call keep_halo_below (scaling, jmin, jmax, FORWARD_VELO, TREND_ROWS, current)
  end subroutine inverse_velo_transform_0


  subroutine inverse_velo_transform_1 (wavelet, scaling, jmin_in, jmax_in)
    ! Inverse velocity wavelet transform
    implicit none

    integer, optional, intent(in)            :: jmin_in, jmax_in
    type(Float_Field), intent(inout), target :: scaling(:), wavelet(:)

    integer :: d, jmin, jmax, k, l
    logical :: current(size(scaling))

    if (present(jmin_in)) then
       jmin = jmin_in
    else
       jmin = level_start
    end if

    if (present(jmax_in)) then
       jmax = jmax_in
    else
       jmax = level_end
    end if

    if (jmax < jmin) then
       write (6,'(a)') "ERROR: jmax < jmin in wavelet routine ... abort"
       call abort_run
    end if

    call update_bdry1 (wavelet, max (jmin+1, level_start), jmax, 817, rows=Halo_Rows (2, 2))
    current = halo_current (scaling, FORWARD_VELO) .or. jmax == level_end
    call update_bdry1 (scaling, first_read_level (jmin, jmax), jmin, 818, rows=FORWARD_VELO)

    if (jmin < jmax) scaling%bdry_uptodate = .false. ! else no level is written
    do l = jmin, jmax-1
       if (l > jmin) call update_bdry__finish (scaling, l) ! for next outer velocity

       ! Prolong outer velocities at finer edges (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          do k = 1, size(scaling), MAX_BLOCK
             call set_block (scaling, wavelet, k, d)
             call block_to_penta (zero_penta_corners, d, l) ! Reconstruct_outer_velo reads them at level l
             call apply_interscale_d2 (Reconstruct_outer_velo, grid(d), l, z_null, 0, 1) ! needs val
             call block_to_penta (Reconstruct_velo_penta, d, l)
          end do
       end do

       call update_bdry (scaling, l+1, 928, rows=Halo_Rows (1, 1)) ! for Reconstruct_inner_velo

       ! Prolong inner velocities at finer edges (interpolate and add wavelet coefficients)
       do d = 1, size(grid)
          do k = 1, size(scaling), MAX_BLOCK
             call set_block (scaling, wavelet, k, d)
             call apply_interscale_d (Reconstruct_inner_velo, grid(d), l, z_null, 0, 0)
          end do
       end do

       scaling%bdry_uptodate = .false. ! level l+1 was written above (marked before the split exchange opens)

       if (l < jmax-1) call update_bdry__start (scaling, l+1, rows=TREND_ROWS) ! for next outer velocity
    end do
    call keep_halo_below (scaling, jmin, jmax, FORWARD_VELO, TREND_ROWS, current)
  end subroutine inverse_velo_transform_1


  subroutine Restrict_scalar ( &
       dom, i_par, j_par, i_chd, j_chd, zlev, &
       offs_par, dims_par, offs_chd, dims_chd)

    ! Restrict scalar variables by subsampling and lifting.
    implicit none

    type(Domain), intent(inout) :: dom

    integer, intent(in) :: i_par, j_par
    integer, intent(in) :: i_chd, j_chd
    integer, intent(in) :: zlev

    integer, intent(in) :: offs_par(N_BDRY+1)
    integer, intent(in) :: offs_chd(N_BDRY+1)

    integer, intent(in) :: dims_par(2,N_BDRY+1)
    integer, intent(in) :: dims_chd(2,N_BDRY+1)

    integer :: id_chd, id_par

    id_chd = idx(i_chd, j_chd, offs_chd, dims_chd)

    if (dom%mask_n%elts(id_chd+1) < TRSK) return ! children the dynamics computes only (not ZERO, not CARRIER)

    id_par = idx(i_par, j_par, offs_par, dims_par)

    scalar(id_par+1) = restrict_s()

  contains

    function restrict_s() result(val)
      ! Restriction operator at nodes: subsample and lift.
      implicit none

      real(dp) :: val

      integer :: idE, idNE, idN2E, id2NE
      integer :: idN, idW, idNW, idS2W
      integer :: idSW, idS, id2SW, idSE

      idE = idx( &
           i_chd+1, j_chd, offs_chd, dims_chd)

      idNE = idx( &
           i_chd+1, j_chd+1, offs_chd, dims_chd)

      idN2E = idx( &
           i_chd+2, j_chd+1, offs_chd, dims_chd)

      id2NE = idx( &
           i_chd+1, j_chd+2, offs_chd, dims_chd)

      idN = idx( &
           i_chd, j_chd+1, offs_chd, dims_chd)

      idW = idx( &
           i_chd-1, j_chd, offs_chd, dims_chd)

      idNW = idx( &
           i_chd-1, j_chd+1, offs_chd, dims_chd)

      idS2W = idx( &
           i_chd-2, j_chd-1, offs_chd, dims_chd)

      idSW = idx( &
           i_chd-1, j_chd-1, offs_chd, dims_chd)

      idS = idx( &
           i_chd, j_chd-1, offs_chd, dims_chd)

      id2SW = idx( &
           i_chd-1, j_chd-2, offs_chd, dims_chd)

      idSE = idx( &
           i_chd+1, j_chd-1, offs_chd, dims_chd)

      val = scalar(id_chd+1) + ( &
           wc_s(idE+1)   * dom%overl_areas%elts(idE+1)%a(1)   + &
           wc_s(idNE+1)  * dom%overl_areas%elts(idNE+1)%a(2)  + &
           wc_s(idN2E+1) * dom%overl_areas%elts(idN2E+1)%a(3) + &
           wc_s(id2NE+1) * dom%overl_areas%elts(id2NE+1)%a(4) + &
           wc_s(idN+1)   * dom%overl_areas%elts(idN+1)%a(1)   + &
           wc_s(idW+1)   * dom%overl_areas%elts(idW+1)%a(2)   + &
           wc_s(idNW+1)  * dom%overl_areas%elts(idNW+1)%a(3)  + &
           wc_s(idS2W+1) * dom%overl_areas%elts(idS2W+1)%a(4) + &
           wc_s(idSW+1)  * dom%overl_areas%elts(idSW+1)%a(1)  + &
           wc_s(idS+1)   * dom%overl_areas%elts(idS+1)%a(2)   + &
           wc_s(id2SW+1) * dom%overl_areas%elts(id2SW+1)%a(3) + &
           wc_s(idSE+1)  * dom%overl_areas%elts(idSE+1)%a(4)  &
           ) * dom%areas%elts(id_par+1)%hex_inv
    end function restrict_s

  end subroutine Restrict_scalar


  subroutine Prolong_scalar (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Prolong scalars to fine points existing at coarse scale by undoing lifting (BLOCKS OF FIELDS)
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_par, id_chd, idE, idNE, idN2E, id2NE, idN, idW, idNW, idS2W, idSW, idS, id2SW, idSE
    integer  :: m
    real(dp) :: hex_inv, wgt(12)

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    if (dom%mask_n%elts(id_chd+1) == FROZEN) return ! FROZEN mask -> do not overide with wrong value

    idE   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN2E = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    idN   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW   = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idNW  = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idS2W = idx (i_chd-2, j_chd-1, offs_chd, dims_chd)
    idSW  = idx (i_chd-1, j_chd-1, offs_chd, dims_chd)
    idS   = idx (i_chd,   j_chd-1, offs_chd, dims_chd)
    id2SW = idx (i_chd-1, j_chd-2, offs_chd, dims_chd)
    idSE  = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)

    ! The same 12 update terms as Restrict_scalar, so that Prolong_scalar inverts it. The id2NE slot (i_chd+1, j_chd+2)
    ! lies in the patch or in its NORTH, EAST or NORTHEAST halo (offset <= 2 < BDRY_THICKNESS), which every patch has,
    ! and holds the wavelet of the level l+1 node there, or zero where no patch holds that node (no exchange feeds it)
    associate (ov => dom%overl_areas%elts)
      wgt = [ &
           ov(idE+1)  %a(1), ov(idNE+1) %a(2), ov(idN2E+1)%a(3), ov(id2NE+1)%a(4), &
           ov(idN+1)  %a(1), ov(idW+1)  %a(2), ov(idNW+1) %a(3), ov(idS2W+1)%a(4), &
           ov(idSW+1) %a(1), ov(idS+1)  %a(2), ov(id2SW+1)%a(3), ov(idSE+1) %a(4) ]
    end associate
    hex_inv = dom%areas%elts(id_par+1)%hex_inv

    do m = 1, n_blk
       associate (x => blk(m)%x, wc => blk(m)%wc)
         x(id_chd+1) = x(id_par+1) - ( &
              wc(idE+1)   * wgt(1) + &
              wc(idNE+1)  * wgt(2) + &
              wc(idN2E+1) * wgt(3) + &
              wc(id2NE+1) * wgt(4) + &
              wc(idN+1)   * wgt(5) + &
              wc(idW+1)   * wgt(6) + &
              wc(idNW+1)  * wgt(7) + &
              wc(idS2W+1) * wgt(8) + &
              wc(idSW+1)  * wgt(9) + &
              wc(idS+1)   * wgt(10) + &
              wc(id2SW+1) * wgt(11) + &
              wc(idSE+1)  * wgt(12) &
              ) * hex_inv
       end associate
    end do

    ! ZERO-node poison build: nothing may read an even node of mask ZERO (a node the transform reads is a CARRIER at
    ! least, mask_mod mask_carriers)
    if (ZERO_POISON_BUILD) then
       if (dom%mask_n%elts(id_chd+1) == ZERO) then
          do m = 1, n_blk
             blk(m)%x(id_chd+1) = ieee_value (1.0_dp, ieee_quiet_nan)
          end do
       end if
    end if
  end subroutine Prolong_scalar


  subroutine extra_row_visits (dom, l, velocity)
    ! inverse_wavelet_transform: Prolong_scalar (velocity false) or Reconstruct_outer_velo (velocity true), on the block of
    ! fields (BLOCKS OF FIELDS), at the visits of the extra row that are needed.
    !
    ! A visit at child node (i_chd, j_chd) writes the scalar at that node, or the six outer edges at that node and its
    ! E, NE and N neighbours. The transform visits i_chd, j_chd = 0, 2, .., PATCH_SIZE-2 of every child patch: the slots
    ! of the patch itself. The visits of the extra row (i_chd or j_chd = PATCH_SIZE) write the first row or column of
    ! the neighbouring patch (regions JPLUS, IPLUS, IJPLUS), and all but a few of them compute values that are never
    ! read:
    ! - where that neighbour is a patch of this Domain (neigh > 0), it is a child of a level l patch as well, so the
    !   loop over the patches computes the same slots in it, from the same parent values and wavelets;
    ! - where it is a halo strip (neigh < 0) and every slot the visit writes is fed (halo_slot_fed, halo_edge_fed),
    !   the exchange of level l+1 that follows in inverse_wavelet_transform replaces what the visit wrote before
    !   anything reads it, and a send list never holds a halo slot (HALO RULES 2).
    ! Only the other visits are made here: those that write an unfed halo slot, which nothing else sets (HALO RULES 6:
    ! Reconstruct_scalar and the next level's stencils read them), and those of a region without storage, as before.
    ! find_extra_rows lists them once per grid change.
    !
    ! Reconstruct_outer_velo derives both halves of a parent edge from the wavelet of the second half. Where that half
    ! is fed and the first is not, the first half would depend on a velocity wavelet in the halo, which is not
    ! exchanged (inverse_wavelet_transform): it is set to zero here instead (zero_e, zero_first_halves).
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l
    logical,      intent(in)    :: velocity

    integer                        :: c, i_par, j_par, m, p_chd, p_par
    integer, dimension(N_BDRY+1)   :: offs_chd, offs_par
    integer, dimension(2,N_BDRY+1) :: dims_chd, dims_par
    type(Extra_Row_List), pointer  :: rows
    type(Visit_List),     pointer  :: visits

    rows => extra_rows (dom, l)
    if (velocity) then
       visits => rows%u
    else
       visits => rows%s
    end if

    p_par = -1
    c     = -1
    do m = 1, size (visits%p_par)
       if (visits%p_par(m) /= p_par .or. visits%c(m) /= c) then ! the visits of a child patch follow each other
          p_par = visits%p_par(m)
          c     = visits%c(m)
          p_chd = dom%patch%elts(p_par+1)%children(c)
          call get_offs_Domain (dom, p_par, offs_par, dims_par)
          call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)
       end if
       i_par = visits%i_chd(m)/2 + chd_offs(1,c)
       j_par = visits%j_chd(m)/2 + chd_offs(2,c)

       if (velocity) then
          call Reconstruct_outer_velo (dom, i_par, j_par, visits%i_chd(m), visits%j_chd(m), z_null, &
               offs_par, dims_par, offs_chd, dims_chd)
          if (visits%zero_e(m) /= 0) call zero_first_halves (visits%i_chd(m), visits%j_chd(m), visits%zero_e(m))
       else
          call Prolong_scalar (dom, i_par, j_par, visits%i_chd(m), visits%j_chd(m), z_null, &
               offs_par, dims_par, offs_chd, dims_chd)
       end if
    end do
  contains
    subroutine zero_first_halves (i_chd, j_chd, zero_e)
      ! Zero (NaN in the ZERO-node poison build) at the first halves of the edges e of zero_e, at the visit (i_chd, j_chd)
      use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
      integer, intent(in) :: i_chd, j_chd, zero_e

      integer  :: e, id1, m
      real(dp) :: val

      if (ZERO_POISON_BUILD) then
         val = ieee_value (1.0_dp, ieee_quiet_nan)
      else
         val = 0.0_dp
      end if
      do e = 1, EDGE
         if (.not. btest (zero_e, e-1)) cycle
         id1 = idx (i_chd + end_pt(1,1,e), j_chd + end_pt(2,1,e), offs_chd, dims_chd)
         do m = 1, n_blk
            blk(m)%x(EDGE*id1+e) = val
         end do
      end do
    end subroutine zero_first_halves
  end subroutine extra_row_visits


  function extra_rows (dom, l) result (rows)
    ! extra_row_visits' lists of Domain dom at level l, made at the first call after each grid change
    implicit none

    type(Domain),         intent(in) :: dom
    integer,              intent(in) :: l
    type(Extra_Row_List), pointer    :: rows

    if (allocated (extra_row)) then
       if (extra_row_epoch /= halo_epoch .or. size (extra_row,1) /= size (grid)) deallocate (extra_row)
    end if
    if (.not. allocated (extra_row)) then
       allocate (extra_row(size(grid),min_level-1:max_level))
       extra_row_epoch = halo_epoch
    end if

    rows => extra_row(dom%id+1,l)
    if (.not. rows%found) call find_extra_rows (dom, l, rows)
  end function extra_rows


  subroutine find_extra_rows (dom, l, rows)
    ! The visits of extra_row_visits, in the order of the former loop over (0,1): for each child of a level l patch, the
    ! visits with i_chd or j_chd = PATCH_SIZE whose region (JPLUS, IPLUS or IJPLUS: every slot a visit writes lies in
    ! one region) is not a patch of this Domain and, if it is a halo strip, holds a slot the visit writes that is unfed
    implicit none

    type(Domain),         intent(in)    :: dom
    integer,              intent(in)    :: l
    type(Extra_Row_List), intent(inout) :: rows

    integer                        :: c, d, e, i_chd, id1, id2, j, j_chd, m_s, m_u, n, p_chd, p_par, s, zero_e
    integer, dimension(N_BDRY+1)   :: offs_chd
    integer, dimension(2,N_BDRY+1) :: dims_chd
    logical                        :: keep_s, keep_u

    n = dom%lev(l)%length * N_CHDRN * (PATCH_SIZE+1) ! at most PATCH_SIZE+1 extra-row visits per child patch (trimmed below)
    allocate (rows%s%p_par(n), rows%s%c(n), rows%s%i_chd(n), rows%s%j_chd(n))
    allocate (rows%u%p_par(n), rows%u%c(n), rows%u%i_chd(n), rows%u%j_chd(n), rows%u%zero_e(n))

    d   = dom%id + 1
    m_s = 0
    m_u = 0
    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)

       do c = 1, N_CHDRN
          p_chd = dom%patch%elts(p_par+1)%children(c)
          if (p_chd == 0) cycle
          call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

          do j_chd = 0, PATCH_SIZE, 2
             do i_chd = 0, PATCH_SIZE, 2
                if (i_chd < PATCH_SIZE .and. j_chd < PATCH_SIZE) cycle ! inside the patch

                if (i_chd < PATCH_SIZE) then
                   s = JPLUS
                else
                   s = merge (IPLUS, IJPLUS, j_chd < PATCH_SIZE)
                end if
                n = dom%patch%elts(p_chd+1)%neigh(s)
                if (n > 0) cycle ! a patch of this Domain: it computes these slots itself

                keep_s = .true.
                keep_u = .true.
                zero_e = 0
                if (n < 0) then ! a halo strip: needed if a slot the visit writes is unfed
                   keep_s = .not. halo_slot_fed (d, idx (i_chd, j_chd, offs_chd, dims_chd))
                   keep_u = .false.
                   do e = 1, EDGE
                      id1 = idx (i_chd + end_pt(1,1,e), j_chd + end_pt(2,1,e), offs_chd, dims_chd)
                      id2 = idx (i_chd + end_pt(1,2,e), j_chd + end_pt(2,2,e), offs_chd, dims_chd)
                      if (.not. (halo_edge_fed (d, EDGE*id1+e-1) .and. halo_edge_fed (d, EDGE*id2+e-1))) keep_u = .true.
                      ! an unfed first half that the visit derives from the wavelet of a fed second half (extra_row_visits)
                      if (halo_edge_fed (d, EDGE*id2+e-1) .and. .not. halo_edge_fed (d, EDGE*id1+e-1)) zero_e = ibset (zero_e, e-1)
                   end do
                end if

                if (keep_s) then
                   m_s = m_s + 1
                   rows%s%p_par(m_s) = p_par
                   rows%s%c(m_s)     = c
                   rows%s%i_chd(m_s) = i_chd
                   rows%s%j_chd(m_s) = j_chd
                end if
                if (keep_u) then
                   m_u = m_u + 1
                   rows%u%p_par(m_u) = p_par
                   rows%u%c(m_u)     = c
                   rows%u%i_chd(m_u) = i_chd
                   rows%u%j_chd(m_u) = j_chd
                   rows%u%zero_e(m_u) = zero_e
                end if
             end do
          end do
       end do
    end do

    rows%s%p_par = rows%s%p_par(1:m_s)
    rows%s%c     = rows%s%c(1:m_s)
    rows%s%i_chd = rows%s%i_chd(1:m_s)
    rows%s%j_chd = rows%s%j_chd(1:m_s)
    rows%u%p_par = rows%u%p_par(1:m_u)
    rows%u%c     = rows%u%c(1:m_u)
    rows%u%i_chd = rows%u%i_chd(1:m_u)
    rows%u%j_chd = rows%u%j_chd(1:m_u)
    rows%u%zero_e = rows%u%zero_e(1:m_u)
    rows%found = .true.
  end subroutine find_extra_rows


  subroutine fill_unowned_even (dom, l, count_parents)
    ! Prolong_scalar with zero wavelets, for slots outside Prolong_scalar's range that no exchange feeds (BLOCKS OF FIELDS).
    !
    ! Reconstruct_scalar reads the even level l+1 nodes at -2 and PATCH_SIZE around each patch. Prolong_scalar
    ! (range 0..PATCH_SIZE) writes those at PATCH_SIZE, with the update step of this patch's own wavelets. The
    ! ones at -2 (x = -2 or y = -2) are written only by the exchange. Where no patch exists at level l+1 (in this
    ! Domain or in another) they are in no receive list, so they are set here to the value of the level l node
    ! at the same place: Prolong_scalar with the missing patch's wavelets taken as zero (it drops the update
    ! terms of any wavelet in the stencil that does belong to an existing patch). The corners (-2,-2),
    ! (-2,PATCH_SIZE) and (PATCH_SIZE,-2) are not read and are left alone. A halo index that lies in a real
    ! patch of this Domain (neigh > 0) is that patch's own node and is left alone.
    ! Which slots these are depends only on the grid: find_unowned_even lists them once per grid change.
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l
    logical,      intent(in)    :: count_parents ! add to unfed_odd_parents (once per transform: first block only)

    integer                          :: m, n
    type(Unowned_Even_List), pointer :: slots

    slots => unowned_even_slots (dom, l)
    do m = 1, size (slots%chd)
       if (dom%mask_n%elts(slots%chd(m)+1) == FROZEN) cycle ! as Prolong_scalar
       if (slots%set(m)) then
          do n = 1, n_blk
             blk(n)%x(slots%chd(m)+1) = blk(n)%x(slots%par(m)+1)
          end do
       end if
       if (count_parents .and. slots%odd(m)) unfed_odd_parents = unfed_odd_parents + 1
    end do
  end subroutine fill_unowned_even


  function unowned_even_slots (dom, l) result (slots)
    ! fill_unowned_even's slots of Domain dom at level l, listed at the first call after each grid change
    implicit none

    type(Domain),            intent(in) :: dom
    integer,                 intent(in) :: l
    type(Unowned_Even_List), pointer    :: slots

    if (allocated (unowned_even)) then
       if (unowned_epoch /= halo_epoch .or. size (unowned_even,1) /= size (grid)) deallocate (unowned_even)
    end if
    if (.not. allocated (unowned_even)) then
       allocate (unowned_even(size(grid),min_level-1:max_level))
       unowned_epoch = halo_epoch
    end if

    slots => unowned_even(dom%id+1,l)
    if (.not. slots%found) call find_unowned_even (dom, l, slots)
  end function unowned_even_slots


  subroutine find_unowned_even (dom, l, slots)
    ! The slots of fill_unowned_even, in the order it handles them: the even level l+1 halo slots at -2 and PATCH_SIZE
    ! around each child of a level l patch that lie in no patch of this Domain and in no receive list, with their
    ! level l parents. A slot is listed if fill_unowned_even sets it (at -2) or counts it (its parent is odd and in an
    ! unfed halo slot); it does nothing with the others.
    implicit none

    type(Domain),            intent(in)    :: dom
    integer,                 intent(in)    :: l
    type(Unowned_Even_List), intent(inout) :: slots

    integer                        :: c, d, i_par, id_chd, id_par, j, j_par, m, n, p_chd, p_par, s, s_par, x, y
    integer, dimension(N_BDRY+1)   :: offs_chd, offs_par
    integer, dimension(2,N_BDRY+1) :: dims_chd, dims_par
    logical                        :: odd_par, set_slot

    m = dom%lev(l)%length * N_CHDRN * (PATCH_SIZE/2+2)**2 ! at most one entry per slot scanned (trimmed below)
    allocate (slots%chd(m), slots%par(m), slots%set(m), slots%odd(m))

    d = dom%id + 1
    m = 0
    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)
       call get_offs_Domain (dom, p_par, offs_par, dims_par)

       do c = 1, N_CHDRN
          p_chd = dom%patch%elts(p_par+1)%children(c)
          if (p_chd == 0) cycle
          call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

          do y = -2, PATCH_SIZE, 2
             do x = -2, PATCH_SIZE, 2
                if (x == -2 .and. (y == -2 .or. y == PATCH_SIZE)) cycle ! corners Reconstruct_scalar does not read
                if (y == -2 .and. x == PATCH_SIZE) cycle

                s = halo_side (x, y)
                if (s == 0) cycle                                  ! inside the patch
                if (dom%patch%elts(p_chd+1)%neigh(s) >= 0) cycle   ! a real patch of this Domain (or no storage)

                id_chd = idx (x, y, offs_chd, dims_chd)
                if (halo_slot_fed (d, id_chd)) cycle               ! an exchange writes it

                i_par = x/2 + chd_offs(1,c)
                j_par = y/2 + chd_offs(2,c)
                id_par = idx (i_par, j_par, offs_par, dims_par)

                ! Slots at PATCH_SIZE were written by Prolong_scalar from the same parent: only counted
                set_slot = x == -2 .or. y == -2

                odd_par = .false.
                if (modulo (i_par, 2) == 1 .or. modulo (j_par, 2) == 1) then
                   s_par = halo_side (i_par, j_par)
                   if (s_par /= 0) then
                      n = dom%patch%elts(p_par+1)%neigh(s_par)
                      odd_par = n < 0 .and. .not. halo_slot_fed (d, id_par)
                   end if
                end if

                if (.not. (set_slot .or. odd_par)) cycle
                m = m + 1
                slots%chd(m) = id_chd
                slots%par(m) = id_par
                slots%set(m) = set_slot
                slots%odd(m) = odd_par
             end do
          end do
       end do
    end do

    slots%chd = slots%chd(1:m)
    slots%par = slots%par(1:m)
    slots%set = slots%set(1:m)
    slots%odd = slots%odd(1:m)
    slots%found = .true.
  contains
    pure integer function halo_side (i, j)
      ! Side (NORTH..NORTHWEST numbering of patch%neigh) of the halo region holding node (i,j); 0 inside the patch
      integer, intent(in) :: i, j

      if (i < 0) then
         halo_side = merge (IJMINUS, merge (IMINUSJPLUS, IMINUS, j >= PATCH_SIZE), j < 0)
      else if (i >= PATCH_SIZE) then
         halo_side = merge (IPLUSJMINUS, merge (IJPLUS, IPLUS, j >= PATCH_SIZE), j < 0)
      else
         halo_side = merge (JMINUS, merge (JPLUS, 0, j >= PATCH_SIZE), j < 0)
      end if
    end function halo_side
  end subroutine find_unowned_even


  subroutine Reconstruct_scalar (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Prolong scalars to fine nodes not existing at coarse scale by interpolating and adding wavelet coefficients (BLOCKS
    ! OF FIELDS)
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_chd, idN_chd, idE_chd, idNE_chd, id2N_chd, id2E_chd, id2S_chd, id2W_chd, id2NE_chd
    integer  :: m
    real(dp) :: wgt_E(5), wgt_NE(5), wgt_N(5)

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    idE_chd   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    id2N_chd  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    id2E_chd  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)
    id2S_chd  = idx (i_chd,   j_chd-2, offs_chd, dims_chd)
    id2W_chd  = idx (i_chd-2, j_chd,   offs_chd, dims_chd)
    id2NE_chd = idx (i_chd+2, j_chd+2, offs_chd, dims_chd)

    wgt_E  = node_weights (dom, idE_chd)
    wgt_NE = node_weights (dom, idNE_chd)
    wgt_N  = node_weights (dom, idN_chd)

    ! Interpolate scalars and add wavelets to reconstruct values at fine scale
    do m = 1, n_blk
       associate (x => blk(m)%x, wc => blk(m)%wc)
         x(idE_chd +1) = Interp_node (wgt_E,  x(id_chd   +1), x(id2E_chd+1), x(id2NE_chd+1), x(id2S_chd +1)) + wc(idE_chd +1)
         x(idNE_chd+1) = Interp_node (wgt_NE, x(id2NE_chd+1), x(id_chd  +1), x(id2E_chd +1), x(id2N_chd +1)) + wc(idNE_chd+1)
         x(idN_chd +1) = Interp_node (wgt_N,  x(id_chd   +1), x(id2N_chd+1), x(id2W_chd +1), x(id2NE_chd+1)) + wc(idN_chd +1)
       end associate
    end do
  end subroutine Reconstruct_scalar


  subroutine Compute_scalar_wavelets (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Compute wavelet coefficients for scalars
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd
    
    integer :: id_chd, idN_chd, idE_chd, idNE_chd, id2N_chd, id2E_chd, id2S_chd, id2W_chd, id2NE_chd

    id_chd    = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idN_chd   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idE_chd   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    id2N_chd  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    id2E_chd  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)
    id2S_chd  = idx (i_chd,   j_chd-2, offs_chd, dims_chd)
    id2W_chd  = idx (i_chd-2, j_chd,   offs_chd, dims_chd)
    id2NE_chd = idx (i_chd+2, j_chd+2, offs_chd, dims_chd)

    if (dom%mask_n%elts(idE_chd+1) >= ADJZONE) &
         wc_s(idE_chd+1) = scalar(idE_chd+1) - Interp_node (node_weights (dom, idE_chd), &
              scalar(id_chd+1), scalar(id2E_chd+1), scalar(id2NE_chd+1), scalar(id2S_chd+1))

    if (dom%mask_n%elts(idNE_chd+1) >= ADJZONE) &
         wc_s(idNE_chd+1) = scalar(idNE_chd+1) - Interp_node (node_weights (dom, idNE_chd), &
              scalar(id2NE_chd+1), scalar(id_chd+1), scalar(id2E_chd+1), scalar(id2N_chd+1))

    if (dom%mask_n%elts(idN_chd+1) >= ADJZONE) &
         wc_s(idN_chd+1) = scalar(idN_chd+1) - Interp_node (node_weights (dom, idN_chd), &
              scalar(id_chd+1), scalar(id2N_chd+1), scalar(id2W_chd+1), scalar(id2NE_chd+1))
  end subroutine Compute_scalar_wavelets


  subroutine Compute_velo_wavelets (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Compute velocity wavelet coefficients (except at pentagons) (BLOCKS OF FIELDS)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer             :: e, idN_chd, idE_chd, idNE_chd, id1, id2, m, n
    integer             :: id_in(6) ! the 6 inner child edges (from 1)
    logical             :: kept(6)
    real(dp)            :: u_inner(6)
    type(Inner_Stencil) :: st_inner
    type(Outer_Stencil) :: st_outer

    ! Velocity wavelets at 6 outer child edges
    do e = 1, EDGE
       id1 = idx (i_chd + end_pt(1,1,e), j_chd + end_pt(2,1,e), offs_chd, dims_chd)
       id2 = idx (i_chd + end_pt(1,2,e), j_chd + end_pt(2,2,e), offs_chd, dims_chd)

       if (dom%mask_e%elts(EDGE*id2+e) < ADJZONE) cycle

       st_outer = outer_velo_stencil (dom, i_par, j_par, id2, e, offs_par, dims_par)

       do m = 1, n_blk
          associate (u => blk(m)%x, wc => blk(m)%wc)
            wc(EDGE*id2+e) = u(EDGE*id2+e) - Interp_outer_velo (st_outer, u)
            wc(EDGE*id1+e) = - wc(EDGE*id2+e) ! to ensure Restriction(Prolongation) = Identity
          end associate
       end do
    end do

    ! Velocity wavelets at 6 inner child edges. Interp_inner_velo has no side effect and its values are used only at
    ! edges whose wavelet is kept, so it is skipped where none is (e.g. the cells of patches left inactive)
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    id_in = [EDGE*idE_chd+UP+1, EDGE*idE_chd+DG+1, EDGE*idNE_chd+RT+1, &
         EDGE*idN_chd+RT+1, EDGE*idN_chd+DG+1, EDGE*idNE_chd+UP+1]
    do n = 1, 6
       kept(n) = dom%mask_e%elts(id_in(n)) >= ADJZONE
    end do
    if (.not. any (kept)) return

    st_inner = inner_velo_stencil (dom, i_par, j_par, offs_par, dims_par, i_chd, j_chd, offs_chd, dims_chd) ! same edges

    do m = 1, n_blk
       associate (u => blk(m)%x, wc => blk(m)%wc)
         u_inner = Interp_inner_velo (st_inner, u)
         do n = 1, 6
            if (kept(n)) wc(id_in(n)) = u(id_in(n)) - u_inner(n)
         end do
       end associate
    end do
  end subroutine Compute_velo_wavelets


  subroutine root_scalar_wavelets (dom)
    ! Scalar wavelets at a computational root level (ROOT_LEVEL == MIN_LEVEL): as Compute_scalar_wavelets at the
    ! level below on legacy grids, which uses only root-level values (pointers scalar and wc_s)
    implicit none
    type(Domain), intent(inout) :: dom

    integer :: i, j
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    call get_offs_Domain (dom, 1, offs, dims)
    do j = 0, PATCH_SIZE/2-1
       do i = 0, PATCH_SIZE/2-1
          call Compute_scalar_wavelets (dom, i, j, 2*i, 2*j, z_null, offs, dims, offs, dims)
       end do
    end do
  end subroutine root_scalar_wavelets


  subroutine prepare_root_corner_velo (velo_field)
    ! Velocities of the level below a computational root level at the degenerate halo slots of pole and pentagon
    ! corners. A legacy grid (one Domain per 2x2 block of these Domains) holds that level as a patch whose corner
    ! halo slots are filled by the pole and pentagon corner communication at that level. That communication copies
    ! slots at the same positions relative to the corner at every level, and the Domains meeting at a corner are
    ! the corner blocks of the legacy Domains meeting there. So the root-level corner communication carries those
    ! values if each source slot holds the restricted velocity of the legacy slot at its position: the slot
    ! (i, j) of the root patch of a Domain in block position (iq, jq) of its legacy Domain is node
    ! (i - H iq, j - H jq) of the block of H x H nodes below (H = PATCH_SIZE/2). The velocity halo of the root level
    ! must be up to date.
    implicit none
    type(Float_Field), intent(in) :: velo_field(:)

    integer  :: d, glo, i, ib, id, iq, j, jb, jq, k
    integer  :: offs(N_BDRY+1)
    integer  :: dims(2,N_BDRY+1)
    real(dp) :: u(EDGE)

    corner_velo = velo_field

    do k = 1, size(velo_field)
       do d = 1, size(grid)
          glo = glo_id(rank+1,d)
          iq  = modulo (glo, 2)
          jq  = modulo (glo/N_SUB_DOM_PER_DIM, 2)
          call get_offs_Domain (grid(d), 1, offs, dims)
          do j = 0, PATCH_SIZE-1
             jb = j - (PATCH_SIZE/2)*jq
             if (jb < -1 .or. jb > PATCH_SIZE/2) cycle
             do i = 0, PATCH_SIZE-1
                ib = i - (PATCH_SIZE/2)*iq
                if (ib < -1 .or. ib > PATCH_SIZE/2) cycle
                u  = below_restrict (velo_field(k)%data(d)%elts, ib, jb, offs, dims)
                id = idx (i, j, offs, dims)
                corner_velo(k)%data(d)%elts(EDGE*id+1:EDGE*id+EDGE) = u
             end do
          end do
       end do
       corner_velo(k)%bdry_uptodate = .false.
    end do
    call update_bdry1 (corner_velo, ROOT_LEVEL, ROOT_LEVEL)
  end subroutine prepare_root_corner_velo


  function below_restrict (v, i, j, offs, dims) result(u)
    ! Velocity of node (i, j) of the level below a computational root level, restricted as Restrict_velo
    implicit none
    real(dp), intent(in) :: v(:)
    integer,  intent(in) :: i, j
    integer,  intent(in) :: offs(N_BDRY+1)
    integer,  intent(in) :: dims(2,N_BDRY+1)
    real(dp)             :: u(EDGE)

    integer :: id, idE, idN, idNE

    id   = idx (2*i,   2*j,   offs, dims)
    idE  = idx (2*i+1, 2*j,   offs, dims)
    idNE = idx (2*i+1, 2*j+1, offs, dims)
    idN  = idx (2*i,   2*j+1, offs, dims)
    u(RT+1) = 0.5 * (v(EDGE*id+RT+1)   + v(EDGE*idE+RT+1))
    u(DG+1) = 0.5 * (v(EDGE*idNE+DG+1) + v(EDGE*id+DG+1))
    u(UP+1) = 0.5 * (v(EDGE*id+UP+1)   + v(EDGE*idN+UP+1))
  end function below_restrict


  subroutine root_velo_wavelets (dom, d, k)
    ! Velocity wavelets at a computational root level (ROOT_LEVEL == MIN_LEVEL), as Compute_velo_wavelets and
    ! Compute_velo_wavelets_penta at the level below on legacy grids (pointers velo and wc_u).
    ! The velocities at the level below are restricted here from root-level velocities, as Restrict_velo does:
    ! the stencils reach nodes -1..PATCH_SIZE/2 of that level, whose halves (root nodes -2..PATCH_SIZE+1) lie in the
    ! root patch and its halo, which must be up to date. Its static edge lengths and triangle areas are made at
    ! start-up (root_startup_mod, root_below_len and root_below_triarea).
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: d, k ! local Domain and vertical level (of corner_velo)

    integer, parameter :: B = PATCH_SIZE/2 ! corner of the block under the root in coordinates of the legacy root
    integer  :: c, e, glo, i, i_chd, id, id1, id2, idE, idN, idNE, iq, j, j_chd, jq, n, slot
    integer  :: offs(N_BDRY+1)
    integer  :: dims(2,N_BDRY+1)
    real(dp) :: u, v
    real(dp) :: u_inner(6), u2(2)

    call get_offs_Domain (dom, 1, offs, dims)

    do j = -1, PATCH_SIZE/2
       do i = -1, PATCH_SIZE/2
          below_velo(:,i,j) = below_restrict (velo, i, j, offs, dims)
       end do
    end do

    ! Degenerate corner slots: as the corner communication of the level below (see prepare_root_corner_velo)
    glo = glo_id(rank+1,d)
    iq  = modulo (glo, 2)
    jq  = modulo (glo/N_SUB_DOM_PER_DIM, 2)
    do n = 1, root_corner_e(d)%length
       slot = abs (root_corner_e(d)%elts(n))
       do j = -1, PATCH_SIZE/2
          do i = -1, PATCH_SIZE/2
             id = idx (i + (PATCH_SIZE/2)*iq, j + (PATCH_SIZE/2)*jq, offs, dims)
             e  = slot - EDGE*id
             if (e >= 0 .and. e < EDGE) below_velo(e+1,i,j) = corner_velo(k)%data(d)%elts(slot+1)
          end do
       end do
    end do

    ! The edge missing at a pentagon corner of the level below (zero length; the pentagon corrections below remove its
    ! contribution): no communication fills its halo slot, which stays zero on legacy grids. Its root-level halo slots
    ! are not filled either, but time stepping can write there (drake's barotropic velocity update), and restricting
    ! them gave wavelets that differ from legacy in the last bits.
    if (dom%penta(IMINUSJPLUS)) below_velo(RT+1, -1,  B) = 0.0_dp
    if (dom%penta(IPLUSJMINUS)) below_velo(UP+1,  B, -1) = 0.0_dp
    if (dom%penta(IJMINUS))     below_velo(DG+1, -1, -1) = 0.0_dp
    ! As zero_penta_corners at the level below on legacy grids: UP(-1,-1) is zero there unless an exchange feeds it,
    ! which is the case exactly when its two root-level halves UP(-2,-2) and UP(-2,-1) are fed. One test is enough:
    ! the same WEST entries (rot = 1) feed both, (-2,-2) with i = 1, j = 0 and (-2,-1) with i = 1, j = 1.
    if (dom%penta(IJMINUS)) then
       if (.not. halo_edge_fed (d, EDGE*idx (-2, -2, offs, dims)+UP)) below_velo(UP+1, -1, -1) = 0.0_dp
    end if

    do j = 0, PATCH_SIZE/2-1
       j_chd = 2*j
       do i = 0, PATCH_SIZE/2-1
          i_chd = 2*i

          ! Velocity wavelets at 6 outer child edges
          do e = 1, EDGE
             id1 = idx (i_chd + end_pt(1,1,e), j_chd + end_pt(2,1,e), offs, dims)
             id2 = idx (i_chd + end_pt(1,2,e), j_chd + end_pt(2,2,e), offs, dims)

             if (dom%mask_e%elts(EDGE*id2+e) < ADJZONE) cycle

             u = root_outer_velo (dom, i, j, id2, e)

             wc_u(EDGE*id2+e) = velo(EDGE*id2+e) - u
             wc_u(EDGE*id1+e) = - wc_u(EDGE*id2+e) ! to ensure Restriction(Prolongation) = Identity
          end do

          ! Velocity wavelets at 6 inner child edges
          u_inner = root_inner_velo (dom, d, i, j, i_chd, j_chd, offs, dims)

          idE  = idx (i_chd+1, j_chd,   offs, dims)
          idNE = idx (i_chd+1, j_chd+1, offs, dims)
          idN  = idx (i_chd,   j_chd+1, offs, dims)

          if (dom%mask_e%elts(EDGE*idE +UP+1) >= ADJZONE) wc_u(EDGE*idE +UP+1) = velo(EDGE*idE +UP+1) - u_inner(1)
          if (dom%mask_e%elts(EDGE*idE +DG+1) >= ADJZONE) wc_u(EDGE*idE +DG+1) = velo(EDGE*idE +DG+1) - u_inner(2)
          if (dom%mask_e%elts(EDGE*idNE+RT+1) >= ADJZONE) wc_u(EDGE*idNE+RT+1) = velo(EDGE*idNE+RT+1) - u_inner(3)
          if (dom%mask_e%elts(EDGE*idN +RT+1) >= ADJZONE) wc_u(EDGE*idN +RT+1) = velo(EDGE*idN +RT+1) - u_inner(4)
          if (dom%mask_e%elts(EDGE*idN +DG+1) >= ADJZONE) wc_u(EDGE*idN +DG+1) = velo(EDGE*idN +DG+1) - u_inner(5)
          if (dom%mask_e%elts(EDGE*idNE+UP+1) >= ADJZONE) wc_u(EDGE*idNE+UP+1) = velo(EDGE*idNE+UP+1) - u_inner(6)
       end do
    end do

    ! Pentagons (as Compute_velo_wavelets_penta; legacy root coordinates (x, PATCH_SIZE) are (x, B) here)
    do c = NORTHEAST, NORTHWEST
       if (.not. dom%penta(c)) cycle

       if (c == IMINUSJPLUS) then
          id  = idx(0, LAST-1, offs, dims)
          idN = idx(0, LAST,   offs, dims)

          v = -( &
               Iu_Base_Wgt(8) + &
               real(dom%I_u_wgt%elts(idN+1)%enc(8), kind=dp) &
               ) * ( &
               below_velo(UP+1, 0, B) + &
               below_velo(RT+1,-1, B)   &
               )

          if (dom%mask_e%elts(EDGE*id+UP+1) >= ADJZONE) then
             wc_u(EDGE*id +UP+1) = &
                  wc_u(EDGE*id +UP+1) - v

             wc_u(EDGE*idN+UP+1) = &
                  wc_u(EDGE*idN+UP+1) + v
          end if

       else if (c == IPLUSJMINUS) then
          id  = idx(LAST-1, 0, offs, dims)
          idE = idx(LAST,   0, offs, dims)

          v = ( &
               Iu_Base_Wgt(7) + &
               real(dom%I_u_wgt%elts(idE+1)%enc(7), kind=dp) &
               ) * ( &
               below_velo(RT+1, B,  0) + &
               below_velo(UP+1, B, -1)   &
               )

          if (dom%mask_e%elts(EDGE*id+RT+1) >= ADJZONE) then
             wc_u(EDGE*id +RT+1) = &
                  wc_u(EDGE*id +RT+1) - v

             wc_u(EDGE*idE+RT+1) = &
                  wc_u(EDGE*idE+RT+1) + v
          end if
       end if

       if (c /= IJMINUS) cycle

       id  = idx(0, 0, offs, dims)
       idN = idx(0, 1, offs, dims)
       idE = idx(1, 0, offs, dims)

       u2 = root_penta_corr (dom, offs, dims)

       if (dom%mask_e%elts(EDGE*id+UP+1) >= ADJZONE) then
          wc_u(EDGE*id +UP+1) = &
               wc_u(EDGE*id +UP+1) + u2(1)

          wc_u(EDGE*idN+UP+1) = &
               wc_u(EDGE*idN+UP+1) - u2(1)
       end if

       if (dom%mask_e%elts(EDGE*id+RT+1) >= ADJZONE) then
          wc_u(EDGE*id +RT+1) = &
               wc_u(EDGE*id +RT+1) + u2(2)

          wc_u(EDGE*idE+RT+1) = &
               wc_u(EDGE*idE+RT+1) - u2(2)
       end if
    end do
  end subroutine root_velo_wavelets


  function bv (i, j, ed) result(val)
    ! Velocity at the level below the root on edge ed of node (i,j), as velo(ed_idx(i, j, ed, offs, dims)+1)
    implicit none
    integer, intent(in) :: i, j
    integer, intent(in) :: ed(3)
    real(dp)            :: val

    val = below_velo(ed(3)+1, i+ed(1), j+ed(2))
  end function bv


  function root_outer_velo (dom, i_par, j_par, ide, e) result(val)
    ! As Interp_outer_velo, with velocities at the level below from below_velo
    implicit none

    type(Domain), intent(in) :: dom
    integer,      intent(in) :: i_par, j_par, ide, e
    real(dp)                 :: val

    real(dp), dimension(9) :: wgt

    wgt = Iu_Base_Wgt + real (dom%I_u_wgt%elts(ide+1)%enc, kind=dp)

   val = sum (wgt * [ &
         below_velo(e, i_par, j_par), &
         bv(i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+2+1)), &
         bv(i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+3+1)), &
         bv(i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+5+1)), &
         bv(i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+0+1)), &
         
         bv(i_par + opp_no(1,1,e), j_par + opp_no(2,1,e), hex_sides(:,hex_s_offs(e)+1+1)) - &
         bv(i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+2+1)), &
         
         bv(i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+3+1)) - &
         bv(i_par + opp_no(1,1,e), j_par + opp_no(2,1,e), hex_sides(:,hex_s_offs(e)+4+1)), &
         
         bv(i_par + opp_no(1,2,e), j_par + opp_no(2,2,e), hex_sides(:,hex_s_offs(e)+4+1)) - &
         bv(i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+5+1)), &
         
         bv(i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+0+1)) - &
         bv(i_par + opp_no(1,2,e), j_par + opp_no(2,2,e), hex_sides(:,hex_s_offs(e)+1+1)) ])
  end function root_outer_velo


  function root_inner_velo (dom, d, i_par, j_par, i_chd, j_chd, offs_chd, dims_chd) result(val)
    ! As Interp_inner_velo, with velocities, edge lengths and triangle areas at the level below from
    ! below_velo, root_below_len and root_below_triarea
    implicit none
    
    type(Domain), intent (in) :: dom
    integer,      intent(in)  :: d, i_par, j_par, i_chd, j_chd
    integer,      intent(in)  :: offs_chd(N_BDRY+1)
    integer,      intent(in)  :: dims_chd(2,N_BDRY+1)
    real(dp)                  :: val(6)
    
    integer                        :: id, t, idN, idE, idNE, idN2E, id2NE, idN2, idE2
    real(dp), dimension(LORT:UPLT) :: curl_u

    curl_u = 0.0_dp
    do t = LORT, UPLT
       curl_u(t) = (below_velo(DG+1,i_par,j_par)*root_below_len(DG+1,i_par,j_par,d) &
                  + below_velo(UP+1,i_par-t+1,j_par)*root_below_len(UP+1,i_par-t+1,j_par,d) &
                  + below_velo(RT+1,i_par,j_par+t)*root_below_len(RT+1,i_par,j_par+t,d)) &
                  / root_below_triarea(t+1,i_par,j_par,d)
    end do

    id = idx (i_chd, j_chd, offs_chd, dims_chd)
    
    idE   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    idN2E = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    idN2  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    idE2  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)

    val(1) = (dom%triarea%elts(TRIAG*id+LORT+1) * curl_u(LORT) &
         - velo(EDGE*id+RT+1) * dom%len%elts(EDGE*id+RT+1) - velo(EDGE*id+DG+1) * dom%len%elts(EDGE*id+DG+1)) &
         / dom%len%elts(EDGE*idE+UP+1)

    val(2) = (dom%triarea%elts(TRIAG*idE+LORT+1) * curl_u(LORT) &
         - velo(EDGE*idE+RT+1) * dom%len%elts(EDGE*idE+RT+1) - velo(EDGE*idE2+UP+1) * dom%len%elts(EDGE*idE2+UP+1)) &
         / dom%len%elts(EDGE*idE+DG+1)

    val(3) = (dom%triarea%elts(TRIAG*idNE+LORT+1) * curl_u(LORT) &
         - velo(EDGE*idNE+DG+1) * dom%len%elts(EDGE*idNE+DG+1) - velo(EDGE*idN2E+UP+1) * dom%len%elts(EDGE*idN2E+UP+1)) &
         / dom%len%elts(EDGE*idNE+RT+1)

    val(4) = (dom%triarea%elts(TRIAG*id+UPLT+1) * curl_u(UPLT) &
         - velo(EDGE*id+UP+1) * dom%len%elts(EDGE*id+UP+1) - velo(EDGE*id+DG+1) * dom%len%elts(EDGE*id+DG+1)) &
         / dom%len%elts(EDGE*idN+RT+1)

    val(5) = (dom%triarea%elts(TRIAG*idN+UPLT+1) * curl_u(UPLT) &
         - velo(EDGE*idN+UP+1) * dom%len%elts(EDGE*idN+UP+1) - velo(EDGE*idN2+RT+1) * dom%len%elts(EDGE*idN2+RT+1)) &
         / dom%len%elts(EDGE*idN+DG+1)

    val(6) = (dom%triarea%elts(TRIAG*idNE+UPLT+1) * curl_u(UPLT) &
         - velo(EDGE*idNE+DG+1) * dom%len%elts(EDGE*idNE+DG+1) - velo(EDGE*id2NE+RT+1) * dom%len%elts(EDGE*id2NE+RT+1)) &
         / dom%len%elts(EDGE*idNE+UP+1)
  end function root_inner_velo


  function root_penta_corr (dom, offs_chd, dims_chd) result(val)
    ! As velo_interp_penta_corr, with velocities at the level below from below_velo
    implicit none

    type(Domain),                   intent(in) :: dom
    integer, dimension(N_BDRY+1),   intent(in) :: offs_chd
    integer, dimension(2,N_BDRY+1), intent(in) :: dims_chd
    real(dp)                                   :: val(2)
    
    integer :: i, j, i_chd, j_chd

    i     = 0
    j     = 0
    i_chd = 0
    j_chd = 0

    val = [  &
         (Iu_Base_Wgt(9) &
         + real (dom%I_u_wgt%elts(idx__fast(i_chd+end_pt(1,2,UP+1), j_chd+end_pt(2,2,UP+1), offs_chd(1))+1)%enc(9),kind=dp)) * &
         ((-below_velo(UP+1,0,-1) - (-below_velo(1,-1,-1))) - &
          (bv(i+end_pt(1,1,UP+1), j+end_pt(2,1,UP+1), hex_sides(:,hex_s_offs(UP+1)+0+1)) - &
           bv(i+opp_no(1,2,UP+1), j+opp_no(2,2,UP+1), hex_sides(:,hex_s_offs(UP+1)+1+1)))), &
         (Iu_Base_Wgt(6) &
         + real (dom%I_u_wgt%elts(idx__fast(i_chd + end_pt(1,2,RT+1), j_chd + end_pt(2,2,RT+1), offs_chd(1))+1)%enc(6),kind=dp)) * &
         (below_velo(1,-1,-1) + below_velo(RT+1,-1,0) &
         - (bv(i+opp_no(1,1,RT+1), j+opp_no(2,1,RT+1), hex_sides(:,hex_s_offs(RT+1)+1+1)) &
         -  bv(i+end_pt(1,1,RT+1), j+end_pt(2,1,RT+1), hex_sides(:,hex_s_offs(RT+1)+2+1)))) ]
  end function root_penta_corr


  subroutine Compute_velo_wavelets_penta (dom, p, c, offs, dims, zlev)
    ! Compute velocity wavelet coefficients at pentagons.
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, c, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id_chd, idE_chd, idN_chd, p_chd
    integer :: offs_chd(N_BDRY+1)
    integer :: dims_chd(2,N_BDRY+1)

    real(dp) :: v
    real(dp) :: u(2)

    p_chd = dom%patch%elts(p+1)%children(c-4)

    if (p_chd == 0) return

    call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

    if (c == IMINUSJPLUS) then
       ! Parts 3 and 4 of hexagon IMINUSJPLUS, at the upper-left
       ! corner of the lozenge, combine to form a pentagon.
       !
       ! pedlen(EDGE*idW + RT + 1) = 0 in this case.
       id_chd  = idx(0, LAST-1, offs_chd, dims_chd)
       idN_chd = idx(0, LAST,   offs_chd, dims_chd)

       v = -( &
            Iu_Base_Wgt(8) + &
            real(dom%I_u_wgt%elts(idN_chd+1)%enc(8), kind=dp) &
            ) * ( &
            velo(idx(0,  PATCH_SIZE, offs, dims)*EDGE + UP + 1) + &
            velo(idx(-1, PATCH_SIZE, offs, dims)*EDGE + RT + 1)   &
            )

       if (dom%mask_e%elts(EDGE*id_chd+UP+1) >= ADJZONE) then
          wc_u(EDGE*id_chd +UP+1) = &
               wc_u(EDGE*id_chd +UP+1) - v

          wc_u(EDGE*idN_chd+UP+1) = &
               wc_u(EDGE*idN_chd+UP+1) + v
       end if

    else if (c == IPLUSJMINUS) then
       ! Parts 5 and 6 of hexagon IPLUSJMINUS, at the lower-right
       ! corner of the lozenge, combine to form a pentagon.
       !
       ! pedlen(EDGE*idS + UP + 1) = 0 in this case.
       id_chd  = idx(LAST-1, 0, offs_chd, dims_chd)
       idE_chd = idx(LAST,   0, offs_chd, dims_chd)

       v = ( &
            Iu_Base_Wgt(7) + &
            real(dom%I_u_wgt%elts(idE_chd+1)%enc(7), kind=dp) &
            ) * ( &
            velo(idx(PATCH_SIZE,  0, offs, dims)*EDGE + RT + 1) + &
            velo(idx(PATCH_SIZE, -1, offs, dims)*EDGE + UP + 1)   &
            )

       if (dom%mask_e%elts(EDGE*id_chd+RT+1) >= ADJZONE) then
          wc_u(EDGE*id_chd +RT+1) = &
               wc_u(EDGE*id_chd +RT+1) - v

          wc_u(EDGE*idE_chd+RT+1) = &
               wc_u(EDGE*idE_chd+RT+1) + v
       end if
    end if

    if (c /= IJMINUS) return

    ! Parts 4 and 5 of hexagon IJMINUS, at the lower-left corner
    ! of the lozenge, combine to form a pentagon.
    !
    ! pedlen(EDGE*idSW + DG + 1) = 0 in this case.
    id_chd  = idx(0, 0, offs_chd, dims_chd)
    idN_chd = idx(0, 1, offs_chd, dims_chd)
    idE_chd = idx(1, 0, offs_chd, dims_chd)

    u = velo_interp_penta_corr (dom, offs, dims, offs_chd, dims_chd)

    if (dom%mask_e%elts(EDGE*id_chd+UP+1) >= ADJZONE) then
       wc_u(EDGE*id_chd +UP+1) = &
            wc_u(EDGE*id_chd +UP+1) + u(1)

       wc_u(EDGE*idN_chd+UP+1) = &
            wc_u(EDGE*idN_chd+UP+1) - u(1)
    end if

    if (dom%mask_e%elts(EDGE*id_chd+RT+1) >= ADJZONE) then
       wc_u(EDGE*id_chd +RT+1) = &
            wc_u(EDGE*id_chd +RT+1) + u(2)

       wc_u(EDGE*idE_chd+RT+1) = &
            wc_u(EDGE*idE_chd+RT+1) - u(2)
    end if
  end subroutine Compute_velo_wavelets_penta


  subroutine scalar_restriction (q, itype, fine, coarse)
    ! Restrict scalar data from level fine to level coarse.
    ! Defaults to level_end and level_start when limits are omitted.
    !
    ! itype = "ss" : subsamplings
    ! itype = "fw" : full-weighting restriction
    implicit none

    type(Float_Field), intent(inout), target :: q
    character(len=*),  intent(in)            :: itype
    integer, optional, intent(in)            :: fine, coarse

    integer :: d, jmax, jmin, l

    jmax = level_end
    if (present(fine)) jmax = fine

    jmin = level_start
    if (present(coarse)) jmin = coarse

    if (jmax < jmin) then
       write(6,'(A)') &
            "ERROR: fine level is less than coarse level in scalar_restriction"
       call abort_run()
    end if

    do l = jmax-1, jmin, -1
       call update_bdry(q, l+1, 929)

       do d = 1, size(grid)
          scalar => q%data(d)%elts

          select case (itype)
          case ("fw")
             ! Full-weighting restriction; en=1 includes poles.
             call apply_interscale_d( &
                  Restrict_fwr, grid(d), l, z_null, 0, 1)

          case ("ss")
             ! Subsampling restriction; en=1 includes poles.
             call apply_interscale_d( &
                  Restrict_ss, grid(d), l, z_null, 0, 1)

          case default
             nullify(scalar)

             write(6,'(A,A)') &
                  "ERROR: invalid restriction type in scalar_restriction: ", &
                  trim(itype)

             call abort_run()
          end select

          nullify(scalar)
       end do

       q%bdry_uptodate = .false.
    end do
  end subroutine scalar_restriction


  subroutine Restrict_ss (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Sub sampling restriction, as for Bernoulli and Exner functions
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_par, id_chd

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    id_par = idx (i_par, j_par, offs_par, dims_par)

    scalar(id_par+1) = scalar(id_chd+1)
  end subroutine Restrict_ss


  subroutine Restrict_fwr (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Full weighting (mass conserving) restriction as alternative to sub-sampling for topography
    
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_chd, id_par
    integer :: idE, idNE, idN2E, id2NE, idN, idW, idNW, idS2W, idSW, idS, id2SW, idSE

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    if (dom%mask_n%elts(id_chd+1) < TRSK) return ! children the dynamics computes only (not ZERO, not CARRIER)

    id_par = idx (i_par, j_par, offs_par, dims_par)

    idE   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN2E = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    idN   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW   = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idNW  = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idS2W = idx (i_chd-2, j_chd-1, offs_chd, dims_chd)
    idSW  = idx (i_chd-1, j_chd-1, offs_chd, dims_chd)
    idS   = idx (i_chd,   j_chd-1, offs_chd, dims_chd)
    id2SW = idx (i_chd-1, j_chd-2, offs_chd, dims_chd)
    idSE  = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)

    scalar(id_par+1) = (scalar(id_chd+1)/dom%areas%elts(id_chd+1)%hex_inv + &
         scalar(idE+1)   * dom%overl_areas%elts(idE+1)%a(1)   + &
         scalar(idNE+1)  * dom%overl_areas%elts(idNE+1)%a(2)  + &
         scalar(idN2E+1) * dom%overl_areas%elts(idN2E+1)%a(3) + &
         scalar(id2NE+1) * dom%overl_areas%elts(id2NE+1)%a(4) + &
         scalar(idN+1)   * dom%overl_areas%elts(idN+1)%a(1)   + &
         scalar(idW+1)   * dom%overl_areas%elts(idW+1)%a(2)   + &
         scalar(idNW+1)  * dom%overl_areas%elts(idNW+1)%a(3)  + &
         scalar(idS2W+1) * dom%overl_areas%elts(idS2W+1)%a(4) + &
         scalar(idSW+1)  * dom%overl_areas%elts(idSW+1)%a(1)  + &
         scalar(idS+1)   * dom%overl_areas%elts(idS+1)%a(2)   + &
         scalar(id2SW+1) * dom%overl_areas%elts(id2SW+1)%a(3) + &
         scalar(idSE+1)  * dom%overl_areas%elts(idSE+1)%a(4) ) * dom%areas%elts(id_par+1)%hex_inv
  end subroutine Restrict_fwr


  subroutine Prolong_full_weighting (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Prolong scalars to fine points existing at coarse scale by undoing lifting
    
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd
  
    integer :: id_par, id_chd, idE, idNE, idN2E, id2NE, idN, idW, idNW, idS2W, idSW, idS, id2SW, idSE

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    if (dom%mask_n%elts(id_chd+1) == FROZEN) return ! FROZEN mask -> do not overide with wrong value

    idE   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN2E = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    idN   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW   = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idNW  = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idS2W = idx (i_chd-2, j_chd-1, offs_chd, dims_chd)
    idSW  = idx (i_chd-1, j_chd-1, offs_chd, dims_chd)
    idS   = idx (i_chd,   j_chd-1, offs_chd, dims_chd)
    id2SW = idx (i_chd-1, j_chd-2, offs_chd, dims_chd)
    idSE  = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)

    scalar(id_chd+1) = (scalar(id_par+1)/dom%areas%elts(id_par+1)%hex_inv - &
         (scalar(idE+1)  * dom%overl_areas%elts(idE+1)%a(1)   + &
         scalar(idNE+1)  * dom%overl_areas%elts(idNE+1)%a(2)  + &
         scalar(idN2E+1) * dom%overl_areas%elts(idN2E+1)%a(3) + &
         scalar(id2NE+1) * dom%overl_areas%elts(id2NE+1)%a(4) + &
         scalar(idN+1)   * dom%overl_areas%elts(idN+1)%a(1)   + &
         scalar(idW+1)   * dom%overl_areas%elts(idW+1)%a(2)   + &
         scalar(idNW+1)  * dom%overl_areas%elts(idNW+1)%a(3)  + &
         scalar(idS2W+1) * dom%overl_areas%elts(idS2W+1)%a(4) + &
         scalar(idSW+1)  * dom%overl_areas%elts(idSW+1)%a(1)  + &
         scalar(idS+1)   * dom%overl_areas%elts(idS+1)%a(2)   + &
         scalar(id2SW+1) * dom%overl_areas%elts(id2SW+1)%a(3) + &
         scalar(idSE+1)  * dom%overl_areas%elts(idSE+1)%a(4))) * dom%areas%elts(id_chd+1)%hex_inv
  end subroutine Prolong_full_weighting


  function velo_interp_penta_corr (dom, offs, dims, offs_chd, dims_chd) result(val)
    
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer, dimension(N_BDRY+1),   intent(in)    :: offs, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims, dims_chd
    real(dp)                                      :: val(2)
    
    integer :: i, j, i_chd, j_chd

    i     = 0
    j     = 0
    i_chd = 0
    j_chd = 0

    val = [  &
         (Iu_Base_Wgt(9) &
         + real (dom%I_u_wgt%elts(idx__fast(i_chd+end_pt(1,2,UP+1), j_chd+end_pt(2,2,UP+1), offs_chd(1))+1)%enc(9),kind=dp)) * &
         ((-velo(idx(0, -1, offs, dims)*EDGE+UP+1) - (-velo(idx(-1, -1, offs, dims)*EDGE+1))) - &
          (velo(ed_idx(i+end_pt(1,1,UP+1), j+end_pt(2,1,UP+1), hex_sides(:,hex_s_offs(UP+1)+0+1), offs, dims)+1) - &
           velo(ed_idx(i+opp_no(1,2,UP+1), j+opp_no(2,2,UP+1), hex_sides(:,hex_s_offs(UP+1)+1+1), offs, dims)+1))), &
         (Iu_Base_Wgt(6) &
         + real (dom%I_u_wgt%elts(idx__fast(i_chd + end_pt(1,2,RT+1), j_chd + end_pt(2,2,RT+1), offs_chd(1))+1)%enc(6),kind=dp)) * &
         (velo(idx(-1, -1, offs, dims)*EDGE+1) + velo(idx(-1, 0, offs, dims)*EDGE + RT+1) &
         - (velo(ed_idx(i+opp_no(1,1,RT+1), j+opp_no(2,1,RT+1), hex_sides(:,hex_s_offs(RT+1)+1+1), offs, dims)+1) &
         -  velo(ed_idx(i+end_pt(1,1,RT+1), j+end_pt(2,1,RT+1), hex_sides(:,hex_s_offs(RT+1)+2+1), offs, dims)+1))) ]
  end function velo_interp_penta_corr


  subroutine Reconstruct_outer_velo (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Reconstruct velocity at 6 outer fine edges by interpolating and adding wavelet coefficients (BLOCKS OF FIELDS)
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer             :: e, id_par, id1, id2, m
    type(Outer_Stencil) :: st
    
    id_par = idx (i_par, j_par, offs_par, dims_par)

    do e = 1, EDGE
       id1 = idx (i_chd + end_pt(1,1,e), j_chd + end_pt(2,1,e), offs_chd, dims_chd)
       id2 = idx (i_chd + end_pt(1,2,e), j_chd + end_pt(2,2,e), offs_chd, dims_chd)

       st = outer_velo_stencil (dom, i_par, j_par, id2, e, offs_par, dims_par)

       do m = 1, n_blk
          associate (u => blk(m)%x, wc => blk(m)%wc)
            u(EDGE*id2+e) = Interp_outer_velo (st, u) + wc(EDGE*id2+e)
            u(EDGE*id1+e) = 2 * u(EDGE*id_par+e) - u(EDGE*id2+e) ! to ensure Restriction(Prolongation) = Identity
          end associate
       end do
    end do
  end subroutine Reconstruct_outer_velo


  subroutine Reconstruct_inner_velo (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Reconstruct velocity at 6 inner fine edges by interpolating and adding wavelet coefficients (BLOCKS OF FIELDS)
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer             :: m, n
    real(dp)            :: u_inner(6)
    type(Inner_Stencil) :: st

    st = inner_velo_stencil (dom, i_par, j_par, offs_par, dims_par, i_chd, j_chd, offs_chd, dims_chd)

    do m = 1, n_blk
       associate (u => blk(m)%x, wc => blk(m)%wc)
         u_inner = Interp_inner_velo (st, u)
         do n = 1, 6
            u(st%edge(n)) = u_inner(n) + wc(st%edge(n))
         end do
       end associate
    end do
  end subroutine Reconstruct_inner_velo


  pure function inner_velo_stencil (dom, i_par, j_par, offs_par, dims_par, i_chd, j_chd, offs_chd, dims_chd) result (st)
    ! Edges, lengths and areas that interpolate the velocity to the 6 inner fine edges of a parent cell: UP and DG of node
    ! idE and RT of node idNE (parent triangle LORT), RT and DG of node idN and UP of node idNE (parent triangle UPLT)
    implicit none
    
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: i_par, j_par, i_chd, j_chd
    integer,      intent(in) :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in) :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    type(Inner_Stencil)      :: st
    
    integer :: id, id_par, id1_par, id2_par, n, t, idN, idE, idNE, idN2E, id2NE, idN2, idE2

    id_par = idx (i_par, j_par, offs_par, dims_par)

    do t = LORT, UPLT
       id1_par = idx (i_par-t+1, j_par,   offs_par, dims_par)
       id2_par = idx (i_par,     j_par+t, offs_par, dims_par)
       st%par(:,t) = [EDGE*id_par+DG+1, EDGE*id1_par+UP+1, EDGE*id2_par+RT+1]
       st%triarea_par(t) = dom%triarea%elts(TRIAG*id_par+t+1)
       do n = 1, 3
          st%len_par(n,t) = dom%len%elts(st%par(n,t))
       end do
    end do

    id    = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    
    idE   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    idN2E = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    idN2  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    idE2  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)

    st%edge = [EDGE*idE+UP+1, EDGE*idE +DG+1, EDGE*idNE +RT+1, EDGE*idN+RT+1, EDGE*idN +DG+1, EDGE*idNE +UP+1]
    st%a    = [EDGE*id +RT+1, EDGE*idE +RT+1, EDGE*idNE +DG+1, EDGE*id +UP+1, EDGE*idN +UP+1, EDGE*idNE +DG+1]
    st%b    = [EDGE*id +DG+1, EDGE*idE2+UP+1, EDGE*idN2E+UP+1, EDGE*id +DG+1, EDGE*idN2+RT+1, EDGE*id2NE+RT+1]

    associate (area => dom%triarea%elts)
      st%triarea = [area(TRIAG*id+LORT+1), area(TRIAG*idE+LORT+1), area(TRIAG*idNE+LORT+1), &
                    area(TRIAG*id+UPLT+1), area(TRIAG*idN+UPLT+1), area(TRIAG*idNE+UPLT+1)]
    end associate

    do n = 1, 6
       st%len(n)   = dom%len%elts(st%edge(n))
       st%len_a(n) = dom%len%elts(st%a(n))
       st%len_b(n) = dom%len%elts(st%b(n))
    end do
  end function inner_velo_stencil


  pure function Interp_inner_velo (st, u) result (val)
    ! Interpolate the velocity u to the 6 inner fine edges of a parent cell
    implicit none
    type(Inner_Stencil), intent(in) :: st
    real(dp),            intent(in) :: u(:)
    real(dp)                        :: val(6)

    integer  :: n, t
    real(dp) :: curl_u(LORT:UPLT)

    do t = LORT, UPLT
       curl_u(t) = (u(st%par(1,t)) * st%len_par(1,t) &
                  + u(st%par(2,t)) * st%len_par(2,t) &
                  + u(st%par(3,t)) * st%len_par(3,t)) / st%triarea_par(t)
    end do

    do n = 1, 6
       t = merge (LORT, UPLT, n <= 3)
       val(n) = (st%triarea(n) * curl_u(t) - u(st%a(n)) * st%len_a(n) - u(st%b(n)) * st%len_b(n)) / st%len(n)
    end do
  end function Interp_inner_velo


  pure function outer_velo_stencil (dom, i_par, j_par, ide, e, offs, dims) result (st)
    ! Parent edges and weights that interpolate the velocity at the outer fine edge EDGE*ide + e
    implicit none
    
    type(Domain),                   intent(in) :: dom
    integer,                        intent(in) :: i_par, j_par, ide, e
    integer, dimension(N_BDRY+1),   intent(in) :: offs
    integer, dimension(2,N_BDRY+1), intent(in) :: dims
    type(Outer_Stencil)                        :: st

    st%wgt = Iu_Base_Wgt + real (dom%I_u_wgt%elts(ide+1)%enc, kind=dp)

    st%edge(1) = EDGE * idx (i_par, j_par, offs, dims) + e
    st%edge(2) = ed_idx (i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+2+1), offs, dims) + 1
    st%edge(3) = ed_idx (i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+3+1), offs, dims) + 1
    st%edge(4) = ed_idx (i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+5+1), offs, dims) + 1
    st%edge(5) = ed_idx (i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+0+1), offs, dims) + 1
    st%edge(6) = ed_idx (i_par + opp_no(1,1,e), j_par + opp_no(2,1,e), hex_sides(:,hex_s_offs(e)+1+1), offs, dims) + 1
    st%edge(7) = ed_idx (i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+2+1), offs, dims) + 1
    st%edge(8) = ed_idx (i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+3+1), offs, dims) + 1
    st%edge(9) = ed_idx (i_par + opp_no(1,1,e), j_par + opp_no(2,1,e), hex_sides(:,hex_s_offs(e)+4+1), offs, dims) + 1
    st%edge(10)= ed_idx (i_par + opp_no(1,2,e), j_par + opp_no(2,2,e), hex_sides(:,hex_s_offs(e)+4+1), offs, dims) + 1
    st%edge(11)= ed_idx (i_par + end_pt(1,2,e), j_par + end_pt(2,2,e), hex_sides(:,hex_s_offs(e)+5+1), offs, dims) + 1
    st%edge(12)= ed_idx (i_par + end_pt(1,1,e), j_par + end_pt(2,1,e), hex_sides(:,hex_s_offs(e)+0+1), offs, dims) + 1
    st%edge(13)= ed_idx (i_par + opp_no(1,2,e), j_par + opp_no(2,2,e), hex_sides(:,hex_s_offs(e)+1+1), offs, dims) + 1
  end function outer_velo_stencil


  pure real(dp) function Interp_outer_velo (st, u)
    ! Interpolate the velocity u to an outer fine edge. The sum starts from zero, which decides the sign of a zero result
    implicit none
    type(Outer_Stencil), intent(in) :: st
    real(dp),            intent(in) :: u(:)

    Interp_outer_velo = 0.0_dp &
         + st%wgt(1) *  u(st%edge(1)) &
         + st%wgt(2) *  u(st%edge(2)) &
         + st%wgt(3) *  u(st%edge(3)) &
         + st%wgt(4) *  u(st%edge(4)) &
         + st%wgt(5) *  u(st%edge(5)) &
         + st%wgt(6) * (u(st%edge(6))  - u(st%edge(7))) &
         + st%wgt(7) * (u(st%edge(8))  - u(st%edge(9))) &
         + st%wgt(8) * (u(st%edge(10)) - u(st%edge(11))) &
         + st%wgt(9) * (u(st%edge(12)) - u(st%edge(13)))
  end function Interp_outer_velo


  subroutine zero_penta_corners (dom, p, c, offs, dims, zlev)
    ! Sets to zero the corner edges of pentagon patch p that Interp_outer_velo reads and no exchange feeds
    ! (HALO RULES, rule 6: an unfed slot is set before it is read). A fed edge is never touched.
    !
    ! At a pentagon one of the six directions is missing, so the regular stencil reads edges of a corner node that
    ! is a duplicate (SE: (PATCH_SIZE,-1), NW: (-1,PATCH_SIZE), NE: (PATCH_SIZE+1,PATCH_SIZE+1)) or does not
    ! exist (SW: (-1,-1)). Whole-array updates of the velocity (e.g. u_star) leave values in these slots, so
    ! they are zeroed each time, just before the stencil runs. The slots fall into two groups.
    !
    ! 1. Slots whose stencil term a pentagon correction cancels (Reconstruct_velo_penta,
    !    Compute_velo_wavelets_penta, velo_interp_penta_corr). With s the slot, x the other member of its term,
    !    w the weight and r the real edge that belongs there:
    !      SE  UP(PATCH_SIZE,-1), term 7 of parent (PATCH_SIZE-1,0) RT:  w7*(s - x) - w7*(r + s) = w7*(-r - x)
    !      NW  RT(-1,PATCH_SIZE), term 8 of parent (0,PATCH_SIZE-1) UP:  w8*(s - x) - w8*(r + s) = w8*(-r - x)
    !      SW  DG(-1,-1) (terms 9 and 6) and UP(-1,-1) (term 9) of the parents at (0,0): the whole term is
    !          replaced, and RT(-1,-1) stays in it as a real (fed) edge.
    !    The cancellation is exact in floating point for s = 0. Where the slot is
    !    fed it is left alone: SW UP(-1,-1) is fed when the WEST neighbour is rotated; the cancellation is then
    !    algebraic, not bitwise, but s is the owner's value, so the result is deterministic and does not depend
    !    on where the Domains are placed.
    ! 2. Slots read only by the halo-row parents (PATCH_SIZE,0), (0,PATCH_SIZE) and (PATCH_SIZE,PATCH_SIZE) of the
    !    inverse transform (range 0..PATCH_SIZE): SE RT, DG, UP(PATCH_SIZE,-1) and UP(PATCH_SIZE+1,-1); NW RT, DG,
    !    UP(-1,PATCH_SIZE) and RT(-1,PATCH_SIZE+1); NE RT and UP(PATCH_SIZE+1,PATCH_SIZE+1) (RT terms 8, DG terms
    !    6 and 9, UP term 7 of parent (PATCH_SIZE,PATCH_SIZE)). Those parents write only halo edges at level l+1,
    !    which the l+1 exchange overwrites where fed. No correction applies; zeroing these slots only makes the
    !    unfed fine halo values deterministic.
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, c, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims

    if (dom%patch%elts(p+1)%neigh(c) >= 0) return ! not corner storage (cannot happen at a pentagon)

    select case (c)
    case (IPLUSJMINUS) ! SE
       call zero_unfed (idx (PATCH_SIZE,   -1, offs, dims), RT)
       call zero_unfed (idx (PATCH_SIZE,   -1, offs, dims), DG)
       call zero_unfed (idx (PATCH_SIZE,   -1, offs, dims), UP)
       call zero_unfed (idx (PATCH_SIZE+1, -1, offs, dims), UP)
    case (IMINUSJPLUS) ! NW
       call zero_unfed (idx (-1, PATCH_SIZE,   offs, dims), RT)
       call zero_unfed (idx (-1, PATCH_SIZE,   offs, dims), DG)
       call zero_unfed (idx (-1, PATCH_SIZE,   offs, dims), UP)
       call zero_unfed (idx (-1, PATCH_SIZE+1, offs, dims), RT)
    case (IJMINUS)     ! SW: RT(-1,-1) is fed and is read by velo_interp_penta_corr as a real edge
       call zero_unfed (idx (-1, -1, offs, dims), DG)
       call zero_unfed (idx (-1, -1, offs, dims), UP)
    case (IJPLUS)      ! NE: DG(PATCH_SIZE+1,PATCH_SIZE+1) is not read
       call zero_unfed (idx (PATCH_SIZE+1, PATCH_SIZE+1, offs, dims), RT)
       call zero_unfed (idx (PATCH_SIZE+1, PATCH_SIZE+1, offs, dims), UP)
    end select
  contains
    subroutine zero_unfed (id, e)
      integer, intent(in) :: id, e

      if (.not. halo_edge_fed (dom%id+1, EDGE*id+e)) velo(EDGE*id+e+1) = 0.0_dp
    end subroutine zero_unfed
  end subroutine zero_penta_corners


  subroutine Reconstruct_velo_penta (dom, p, c, offs, dims, z_null)
    ! Interpolate velocity to fine edges at pentagons
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, c, z_null
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims

    integer                        :: id_chd,  idE_chd, idN_chd, p_chd
    integer, dimension(N_BDRY+1)   :: offs_chd
    integer, dimension(2,N_BDRY+1) :: dims_chd
    real(dp)                       :: v
    real(dp), dimension(2)         :: u

    p_chd = dom%patch%elts(p+1)%children(c-4)

    if (p_chd == 0) return

    call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

    if (c == IMINUSJPLUS) then
       id_chd  = idx (0, LAST-1, offs_chd, dims_chd)
       idN_chd = idx (0, LAST,   offs_chd, dims_chd)

       v = (Iu_Base_Wgt(8) + real (dom%I_u_wgt%elts(idN_chd+1)%enc(8),kind=dp))*( &
              velo(EDGE*idx( 0, PATCH_SIZE, offs, dims)+UP+1) &
            + velo(EDGE*idx(-1, PATCH_SIZE, offs, dims)+RT+1))

       velo(EDGE*id_chd+UP+1)  = velo(EDGE*id_chd +UP+1) - v
       velo(EDGE*idN_chd+UP+1) = velo(EDGE*idN_chd+UP+1) + v
    else
       if (c == IPLUSJMINUS) then
          id_chd  = idx (LAST-1, 0, offs_chd, dims_chd)
          idE_chd = idx (LAST,   0, offs_chd, dims_chd)

          v = -(Iu_Base_Wgt(7) + real (dom%I_u_wgt%elts(idE_chd+1)%enc(7),kind=dp))*( &
                 velo(EDGE*idx(PATCH_SIZE,  0, offs, dims)+RT+1) &
               + velo(EDGE*idx(PATCH_SIZE, -1, offs, dims)+UP+1))

          velo(EDGE*id_chd +RT+1) = velo(EDGE*id_chd +RT+1) - v
          velo(EDGE*idE_chd+RT+1) = velo(EDGE*idE_chd+RT+1) + v
       end if
    end if

    if (.not. c == IJMINUS) return

    id_chd  = idx (0, 0, offs_chd, dims_chd)
    idN_chd = idx (0, 1, offs_chd, dims_chd)
    idE_chd = idx (1, 0, offs_chd, dims_chd)

    u = velo_interp_penta_corr (dom, offs, dims, offs_chd, dims_chd)

    velo(EDGE*id_chd +UP+1) = velo(EDGE*id_chd +UP+1) - u(1)
    velo(EDGE*idN_chd+UP+1) = velo(EDGE*idN_chd+UP+1) + u(1)
    velo(EDGE*id_chd +RT+1) = velo(EDGE*id_chd +RT+1) - u(2)
    velo(EDGE*idE_chd+RT+1) = velo(EDGE*idE_chd+RT+1) + u(2)
  end subroutine Reconstruct_velo_penta


  subroutine Restrict_velo (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Circulation conserving velocity  restriction (note that fine edges are exact bisections of coarse edges)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_chd, idN_chd, idE_chd, idNE_chd, id_par

    id_par   = idx (i_par, j_par, offs_par, dims_par)
    id_chd   = idx (i_chd, j_chd, offs_chd, dims_chd)
    
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

    if (dom%mask_e%elts(EDGE*id_chd+RT+1) > 0) velo(EDGE*id_par+RT+1) = 0.5 * (velo(EDGE*id_chd+RT+1)   + velo(EDGE*idE_chd+RT+1))
    if (dom%mask_e%elts(EDGE*id_chd+DG+1) > 0) velo(EDGE*id_par+DG+1) = 0.5 * (velo(EDGE*idNE_chd+DG+1) + velo(EDGE*id_chd+DG+1))
    if (dom%mask_e%elts(EDGE*id_chd+UP+1) > 0) velo(EDGE*id_par+UP+1) = 0.5 * (velo(EDGE*id_chd+UP+1)   + velo(EDGE*idN_chd+UP+1))
  end subroutine Restrict_velo


  subroutine basic_F_restr_wgt (dom, i_par, j_par, e, offs_par, dims_par, i0, j0, offs, dims, typ, do_k1, do_k0)
    ! Flux-restriction weights of parent edge e: block k=1 (written at id_enc(1:2)) if do_k1, block k=0 (id_enc(3:4)) if do_k0
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, e, i0, j0
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par
    integer, dimension(2),          intent(in)    :: typ
    logical,                        intent(in)    :: do_k1, do_k0

    integer                        :: i, j, k

    integer, dimension(N_BDRY+1)   :: offs
    integer, dimension(2,N_BDRY+1) :: dims
    integer, dimension(3,16)       :: ije

    integer, dimension(2)          :: ij_nbp_mp, ij_nbp_pp, ij_nbp_pm, ij_nbp_mm
    integer, dimension(3)          :: ije_lcsd
    integer, dimension(4)          :: id_enc
    real(dp), dimension(6)         :: wgt

    if (e == UP) then
       id_enc = [idx(i0-2, j0, offs, dims), idx(i0-2,j0+1, offs, dims), idx(i0+1, j0, offs, dims), idx(i0+1, j0+1, offs, dims)]
       i = i0
       j = j0+1
    elseif (e == RT) then
       id_enc = [idx(i0, j0, offs, dims), idx(i0, j0+1, offs, dims), idx(i0+1, j0-2, offs, dims), idx(i0+1, j0-1, offs, dims)]
       i = i0+1
       j = j0
    else
       write(0,'(a)') 'Error 447: R_F_wgts'
       stop
    end if

    ije(:,UMZ+1) = [i, j, 0] + hex_sides(:,hex_s_offs(e+1)+1+1)
    ije(:,UPZ+1) = [i, j, 0] + hex_sides(:,hex_s_offs(e+1)+4+1)
    ije(:,WMP+1) = [i, j, 0] + hex_sides(:,hex_s_offs(e+1)+0+1)
    ije(:,VPP+1) = [i, j, 0] + hex_sides(:,hex_s_offs(e+1)+5+1)
    ije(:,WPM+1) = [i, j, 0] + hex_sides(:,hex_s_offs(e+1)+3+1)
    ije(:,VMM+1) = [i, j, 0] + hex_sides(:,hex_s_offs(e+1)+2+1)

    ij_nbp_mp = [i, j] + nghb_pt(:,hex_s_offs(e+1)+0+1)
    ij_nbp_pp = [i, j] + nghb_pt(:,hex_s_offs(e+1)+5+1)
    ij_nbp_pm = [i, j] + nghb_pt(:,hex_s_offs(e+1)+3+1)
    ij_nbp_mm = [i, j] + nghb_pt(:,hex_s_offs(e+1)+2+1)

    ije(:,VMP +1) = [ij_nbp_mp(1), ij_nbp_mp(2), 0] + hex_sides (:,hex_s_offs(e+1)+4-2+1)
    ije(:,VMPP+1) = [ij_nbp_mp(1), ij_nbp_mp(2), 0] + hex_sides (:,hex_s_offs(e+1)+1+4+1)
    ije(:,UZP +1) = [ij_nbp_mp(1), ij_nbp_mp(2), 0] + hex_sides (:,hex_s_offs(e+1)+0+4+1)
    ije(:,WPPP+1) = [ij_nbp_pp(1), ij_nbp_pp(2), 0] + hex_sides (:,hex_s_offs(e+1)+4-4+1)
    ije(:,WPP +1) = [ij_nbp_pp(1), ij_nbp_pp(2), 0] + hex_sides (:,hex_s_offs(e+1)+1+2+1)
    ije(:,VPM +1) = [ij_nbp_pm(1), ij_nbp_pm(2), 0] + hex_sides (:,hex_s_offs(e+1)+1+4+1)
    ije(:,VPMM+1) = [ij_nbp_pm(1), ij_nbp_pm(2), 0] + hex_sides (:,hex_s_offs(e+1)+4-2+1)
    ije(:,UZM +1) = [ij_nbp_pm(1), ij_nbp_pm(2), 0] + hex_sides (:,hex_s_offs(e+1)+3-2+1)
    ije(:,WMMM+1) = [ij_nbp_mm(1), ij_nbp_mm(2), 0] + hex_sides (:,hex_s_offs(e+1)+1+2+1)
    ije(:,WMM +1) = [ij_nbp_mm(1), ij_nbp_mm(2), 0] + hex_sides (:,hex_s_offs(e+1)+4-4+1)

    k = 1
    if (.not. do_k1) then
       continue
    else if (dist(dom%ccentre%elts(tri_idx(i_par,j_par,adj_tri(:,k+1,e+1),offs_par, dims_par)+1), &
         dom%ccentre%elts(tri_idx(ije(1,UZP+1),ije(2,UZP+1), &
         adj_tri(:,-k+2,ije(3,UZP+1)+1),offs,dims)+1)) < eps(radius)) then ! COINCIDE
       dom%R_F_wgt%elts(id_enc(1)+1)%enc = 0.0_dp
       dom%R_F_wgt%elts(id_enc(2)+1)%enc = 0.0_dp
    else

       if (typ(k+1) == OUTER1) then
          ije_lcsd = ije(:,VPP+1)
       else if (typ(k+1) == OUTER2) then
          ije_lcsd = ije(:,WMP+1)
       else ! INSIDE
          ije_lcsd = ije(:,UZP+1)
       end if

       wgt = interp_F_wgts (e, k, ije_lcsd, dom%ccentre%elts(tri_idx(i_par, j_par, adj_tri(:,k+1,e+1), offs_par, dims_par)+1), &
            ije, [VPP, WMP, UZP, UPZ, WPP, VMP, UMZ, WPPP, VMPP])

       if (e == RT) then
          wgt = [wgt(2), wgt(3), wgt(1), wgt(5), wgt(6), wgt(4)]
       else if (e == UP) then
          wgt = [wgt(3), wgt(1), wgt(2), wgt(6), wgt(4), wgt(5)]
       end if

       dom%R_F_wgt%elts(id_enc(1)+1)%enc = wgt(1:3)
       dom%R_F_wgt%elts(id_enc(2)+1)%enc = wgt(4:6)
    end if

    k = 0
    if (.not. do_k0) then
       continue
    else if (dist (&
         dom%ccentre%elts(tri_idx(i_par,j_par,adj_tri(:,k+1,e+1),offs_par, dims_par)+1), &
         dom%ccentre%elts(tri_idx(ije(1,UZM+1),ije(2,UZM+1), adj_tri(:,-k+2,ije(3,UZM+1)+1),offs,dims)+1)) &
         < eps(radius)) then ! Coincide
       dom%R_F_wgt%elts(id_enc(3)+1)%enc = 0.0_dp
       dom%R_F_wgt%elts(id_enc(4)+1)%enc = 0.0_dp
    else

       if (typ(k+1) == OUTER1) then
          ije_lcsd = ije(:,VMM+1)
       else if (typ(k+1) == OUTER2) then
          ije_lcsd = ije(:,WPM+1)
       else ! INSIDE
          ije_lcsd = ije(:,UZM+1)
       end if

       wgt = interp_F_wgts (e, k, ije_lcsd, dom%ccentre%elts(tri_idx(i_par, j_par, adj_tri(:,k+1,e+1), offs_par, dims_par)+1), &
            ije, [VMM, WPM, UZM, UMZ, WMM, VPM, UPZ, WMMM, VPMM])

       if (e == UP) then
          wgt = [wgt(3), wgt(1), wgt(2), wgt(6), wgt(4), wgt(5)]
       else if (e == RT) then
          wgt = [wgt(2), wgt(3), wgt(1), wgt(5), wgt(6), wgt(4)]
       end if

       dom%R_F_wgt%elts(id_enc(3)+1)%enc = wgt(1:3)
       dom%R_F_wgt%elts(id_enc(4)+1)%enc = wgt(4:6)
    end if
    
  contains
    
    function interp_F_wgts (e, k1, ije_lcsd, endpt_o, ije, stencil) result(val)

      implicit none

      integer,     intent(in) :: e, k1
      integer,     intent(in) :: ije_lcsd(3)
      integer,     intent(in) :: ije(3,16)
      integer,     intent(in) :: stencil(9)
      type(Coord), intent(in) :: endpt_o
      real(dp)                :: val(6)
      
      integer                  :: id_tri, info
      integer,  dimension(6)   :: ipiv

      real(dp), dimension(6,6) :: G
      real(dp), dimension(6)   :: b
      type(Coord)              :: endpt, x, y

      id_tri = tri_idx (ije_lcsd(1), ije_lcsd(2), adj_tri(:,-k1+2,ije_lcsd(3)+1), offs, dims)

      call local_coord (dom%ccentre%elts(id_tri+1), dom%ccentre%elts(id_tri+1), &
           dom%midpt%elts(ed_idx(0, 0, ije_lcsd, offs, dims)+1), x, y)

      G(:,1) = coords_to_row (ije(:,stencil(1)+1), x, y)
      G(:,2) = coords_to_row (ije(:,stencil(2)+1), x, y)
      G(:,3) = coords_to_row (ije(:,stencil(3)+1), x, y)
      G(:,4) = coords_to_row (ije(:,stencil(4)+1), x, y) - coords_to_row (ije(:,stencil(5)+1), x, y)
      G(:,5) = coords_to_row (ije(:,stencil(6)+1), x, y) - coords_to_row (ije(:,stencil(7)+1), x, y)
      G(:,6) = coords_to_row (ije(:,stencil(8)+1), x, y) - coords_to_row (ije(:,stencil(9)+1), x, y)

      endpt = endpt_o
      b = coords_to_row_perp ([dom%ccentre%elts(id_tri+1), endpt], x, y)

      if (lapack) then
         call dgesv (6, 1, G, 6, ipiv, b, 6, info)
      else
         call LU (6, G, b, info)
      end if
     
      val = b
    end function interp_F_wgts


    function coords_to_row_perp (coords, x, y) result(val)
      
      implicit none

      type(Coord), intent(in) :: coords(2)
      type(Coord), intent(in) :: x, y
      real(dp)                :: val(6)
      
      type(Coord) :: dirvec, midpt

      midpt = mid_pt (coords(1), coords(2))
      dirvec = cross (vector(coords(1), coords(2)), midpt)
      
      val = coords_to_rowd (midpt, dirvec, x, y) * dist (coords(1), coords(2))
    end function coords_to_row_perp


    function coords_to_row (ije0, x, y) result(val)

      implicit none

      integer,     intent(in) :: ije0(3)
      type(Coord), intent(in) :: x, y
      real(dp)                :: val(6)
      
      integer     :: i, j, e
      type(Coord) :: endpt1, endpt2, midpt
      real(dp)    :: pedlen

      i = ije0(1)
      j = ije0(2)
      e = ije0(3)

      endpt1 = dom%node%elts(idx(i + end_pt(1,1,e+1), j + end_pt(2,1,e+1), offs, dims)+1)
      endpt2 = dom%node%elts(idx(i + end_pt(1,2,e+1), j + end_pt(2,2,e+1), offs, dims)+1)

      pedlen = dist(dom%ccentre%elts(tri_idx(i, j, adj_tri(:,1,e+1), offs, dims)+1), &
          dom%ccentre%elts(tri_idx(i, j, adj_tri(:,2,e+1), offs, dims)+1))

      midpt = mid_pt (endpt1, endpt2)

      val = coords_to_rowd (midpt, vector(endpt1, endpt2), x, y)*pedlen
    end function coords_to_row
  end subroutine basic_F_restr_wgt


  subroutine init_wavelets
    implicit none
    integer :: d, i, k, num, v

    do k = zmin, zmax
       do v = 1, N_VARIABLE
          call init_Field (wav_coeff(v,k), POSIT(v))
       end do
    end do
    
    if (vert_diffuse) then
       do k = 1, zlevels
          call init_Field (wav_tke(k), AT_NODE)
       end do
    end if

    do d = 1, size(grid)
       num = grid(d)%node%length
       call init (grid(d)%overl_areas, num)
       call init (grid(d)%I_u_wgt, num)

       do i = 1, num
          call init_Iu_Wgt (grid(d)%I_u_wgt%elts(i), Iu_Base_Wgt)
       end do

       call init (grid(d)%R_F_wgt, num)

       do i = 1, num
          call init_RF_Wgt (grid(d)%R_F_wgt%elts(i), [0.0_dp, 0.0_dp, 0.0_dp])
       end do

       do k = zmin, zmax
          do v = scalars(1), scalars(2)
             call init (wav_coeff(v,k)%data(d), num)
          end do
          call init (wav_coeff(S_VELO,k)%data(d), EDGE*num)
       end do
       
       if (vert_diffuse) then
          do k = 1, zlevels
             call init (wav_tke(k)%data(d), num)
          end do
       end if
    end do
  end subroutine init_wavelets


  subroutine get_overl_areas (dom, i_par, j_par, i_chd, j_chd, offs_par, dims_par, offs_chd, dims_chd, e, area, typ)
    implicit none
    
    type(Domain),                   intent(in)  :: dom
    integer,                        intent(in)  :: e, i_par, j_par, i_chd, j_chd
    integer, dimension(N_BDRY+1),   intent(in)  :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)  :: dims_par, dims_chd
    integer, dimension(2),          intent(out) :: typ
    real(dp), dimension(8),         intent(out) :: area

    type(Coord), dimension(6)   :: hex
    type(Coord), dimension(3,2) :: tri
    type(Coord)                 :: intersection_pt0, intersection_pt1, pt
    integer                     :: i, id_chd
    logical                     :: intersects0, intersects1, degenerate

    area = 0.0_dp
    typ = 0

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    hex = [ (dom%ccentre%elts(tri_idx(i_chd, j_chd, no_adj_tri(:,i + &
         hex_s_offs(-e+3)+1), offs_chd, dims_chd)+1), i = 0, 6-1) ]

    tri = reshape([dom%ccentre%elts(tri_idx(i_par, j_par, bfly_tri(:,4,e+1), &
         offs_par, dims_par)+1), dom%ccentre%elts(tri_idx(i_par, j_par, adj_tri(:,2,e+1), offs_par, dims_par)+1), &
         dom%ccentre%elts(tri_idx(i_par, j_par, bfly_tri(:,3,e+1), &
         offs_par, dims_par)+1), dom%ccentre%elts(tri_idx(i_par, j_par, bfly_tri(:,2,e+1), offs_par, dims_par)+1), &
         dom%ccentre%elts(tri_idx(i_par, j_par, adj_tri(:,1,e+1), offs_par, dims_par)+1), &
         dom%ccentre%elts(tri_idx(i_par, j_par, bfly_tri(:,1,e+1), offs_par, dims_par)+1)], [3, 2])

    pt = dom%node%elts(id_chd+1)

    area(1) = triarea(hex(6), hex(1), pt)
    area(2) = triarea(hex(3), hex(4), pt)

    do i = 1, 2
       call arc_intersect_test (tri(1,i), tri(2,i), hex(3*i-2), hex(3*i-1), intersection_pt0, intersects0, degenerate)
       call arc_intersect_test (tri(3,i), tri(2,i), hex(3*i),   hex(3*i-1), intersection_pt1, intersects1, degenerate)
       if (intersects0 .and. intersects1) then
          area(i+4) = triarea(intersection_pt0, tri(2,i), hex(3*i-1))
          area(i+6) = triarea(tri(2,i), hex(3*i-1), intersection_pt1)
          area(i+2) = area(i+4) + area(i+6)
          area(i) = area(i) + triarea(hex(3*i-2), intersection_pt0, pt)     + triarea(intersection_pt0, pt, tri(2,i))
          area(-i+3) = area(-i+3) + triarea(intersection_pt1, hex(3*i), pt) + triarea(tri(2,i), pt, intersection_pt1)
          typ(-i+3) = INSIDE
       else
          if (.not. intersects0 .and. .not. intersects1) then
             area(i+2) = 0.0_dp
             call arc_intersect_test (tri(2,1), tri(2,2), hex(3*i-2), hex(3*i-1), intersection_pt0, intersects0, degenerate)
             call arc_intersect_test (tri(2,2), tri(2,1), hex(3*i-1), hex(3*i),   intersection_pt1, intersects1, degenerate)
             if (.not. intersects0 .and. intersects1) then
                area(i) = area(i) + triarea(hex(3*i-2), hex(3*i-1), pt) + triarea(hex(3*i-1), intersection_pt1, pt)
                area(-i+3) = area(-i+3) + triarea(intersection_pt1, hex(3*i), pt)
                typ(-i+3) = OUTER2
             else
                if (intersects0 .and. .not. intersects1) then
                   area(i) = area(i) + triarea(hex(3*i-2), intersection_pt0, pt)
                   area(-i+3) = area(-i+3) + triarea(hex(3*i-1), hex(3*i), pt) + triarea(intersection_pt0, hex(3*i-1), pt)
                   typ(-i+3) = OUTER1
                else
                   write(0,*) 'ERROR: overlap area', dom%id, offs_chd(1), i_chd, j_chd, 'A', intersects0, intersects1
                end if
             end if
          else
             write(0,*) 'ERROR: overlap area', dom%id, offs_chd(1), i_chd, j_chd, 'B', intersects0, intersects1
          end if
       end if
    end do
    return
  end subroutine get_overl_areas


  subroutine normalize2 (q, u, v)
    implicit none
    real(dp), dimension(2), intent(in)  :: q
    real(dp),               intent(out) :: u, v

    real(dp) :: nrm

    nrm = sqrt (q(1)**2 + q(2)**2)
    u = q(1)/nrm
    v = q(2)/nrm
  end subroutine normalize2


  pure function node_weights (dom, id) result (wgt)
    ! Weights of Interp_node at node id (from 0)
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: id
    real(dp)                 :: wgt(5)

    wgt(1:4) = dom%overl_areas%elts(id+1)%a(1:4)
    wgt(5)   = dom%areas%elts(id+1)%hex_inv
  end function node_weights


  pure real(dp) function Interp_node (wgt, x1, x2, x3, x4)
    ! Interpolation at a node from the values at four nodes, with the weights of node_weights
    implicit none
    real(dp), intent(in) :: wgt(5), x1, x2, x3, x4

    Interp_node = (wgt(1) * x1 + wgt(2) * x2 + wgt(3) * x3 + wgt(4) * x4) * wgt(5)
  end function Interp_node


  subroutine local_coord (midpt, endpt1, endpt2, x, y)
    ! Local coordinate (x,y) on a tangent plane
    implicit none
    
    type(Coord), intent(in)  :: midpt, endpt1, endpt2
    type(Coord), intent(out) :: x, y

    type(Coord) :: y0

    x = direction (endpt1, endpt2)
    y0 = cross (x, midpt)
    y = normalize_Coord (y0)
  end subroutine local_coord


  subroutine set_RF_wgts (dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd,  p_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer                :: id_chd, idN_chd, idE_chd, idNE_chd
    integer,  dimension(2) :: typ, typ_nb
    real(dp), dimension(8) :: area, area_nb

    id_chd   = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)

    call get_overl_areas (dom, i_par, j_par, i_chd+1, j_chd, offs_par, dims_par, offs_chd, dims_chd, RT, area, typ)
    call init_Overl_Area (dom%overl_areas%elts(idE_chd+1), area)
    ! Each child position gets its R_F_wgt from one canonical computation: RT block k=1 of the parent (i_chd/2, j_chd/2)
    ! for even i_chd, UP block k=0 of the parent ((i_chd-1)/2, j_chd/2) for odd i_chd. The RT k=0 and UP k=1 blocks of
    ! this parent cover positions owned by the parents (i_par, j_par-1) and (i_par-1, j_par): those owners' computations
    ! are evaluated here instead, so every writer of a position gives the same bits whatever the patch order or Domain
    ! layout (previously the last of two computations, equal only to a few ulp, was kept).
    call basic_F_restr_wgt (dom, i_par, j_par, RT, offs_par, dims_par, i_chd, j_chd, offs_chd, dims_chd, typ, .true., .false.)
    call get_overl_areas (dom, i_par, j_par-1, i_chd, j_chd-1, offs_par, dims_par, offs_chd, dims_chd, UP, area_nb, typ_nb)
    call basic_F_restr_wgt (dom, i_par, j_par-1, UP, offs_par, dims_par, i_chd, j_chd-2, offs_chd, dims_chd, typ_nb, &
         .false., .true.)

    call get_overl_areas (dom, i_par, j_par, i_chd+1, j_chd+1, offs_par, dims_par, offs_chd, dims_chd, DG, area, typ)
    call init_Overl_Area (dom%overl_areas%elts(idNE_chd+1), area)

    call get_overl_areas (dom, i_par, j_par, i_chd, j_chd+1, offs_par, dims_par, offs_chd, dims_chd, UP, area, typ)
    call init_Overl_Area (dom%overl_areas%elts(idN_chd+1), area)
    call basic_F_restr_wgt (dom, i_par, j_par, UP, offs_par, dims_par, i_chd, j_chd, offs_chd, dims_chd, typ, .false., .true.)
    call get_overl_areas (dom, i_par-1, j_par, i_chd-1, j_chd, offs_par, dims_par, offs_chd, dims_chd, RT, area_nb, typ_nb)
    call basic_F_restr_wgt (dom, i_par-1, j_par, RT, offs_par, dims_par, i_chd-2, j_chd, offs_chd, dims_chd, typ_nb, &
         .true., .false.)
  end subroutine set_RF_wgts


  subroutine set_WT_wgts (dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Sets local weights used in outer velocity interpolation when refining the grid
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p_chd, i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_chd, idN_chd, idE_chd

    id_chd  = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idN_chd = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idE_chd = idx (i_chd+1, j_chd,   offs_chd, dims_chd)

    dom%I_u_wgt%elts(idE_chd+1) = outer_velo_weights (dom, p_chd, i_par, j_par, RT, offs_par, dims_par)
    dom%I_u_wgt%elts(id_chd+1)  = outer_velo_weights (dom, p_chd, i_par, j_par, DG, offs_par, dims_par)
    dom%I_u_wgt%elts(idN_chd+1) = outer_velo_weights (dom, p_chd, i_par, j_par, UP, offs_par, dims_par)
  end subroutine set_WT_wgts


  function outer_velo_weights (dom, p, i0, j0, e0, offs, dims) result(val)
    
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, i0, j0, e0
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    type(Iu_Wgt)                                  :: val

    integer                  :: k, id, info
    integer,  dimension(6)   :: ipiv
    real(dp), dimension(9)   :: weights
    real(dp), dimension(6)   :: b
    real(dp), dimension(6,6) :: G
    type(Coord)              :: x, y
    
    call local_coord (&
         dom%midpt%elts(idx(i0, j0, offs, dims)*EDGE + e0 + 1), &
         dom%node%elts(idx(i0 + end_pt(1,1,e0+1), j0 + end_pt(2,1,e0+1), offs, dims) + 1), &
         dom%node%elts(idx(i0 + end_pt(1,2,e0+1), j0 + end_pt(2,2,e0+1), offs, dims) + 1), x, y)

    weights = 0.0_dp

    do k = 1, 2
       id = idx (i0, j0, offs, dims)

       G = 0.0_dp

       G(:,1) = coords_to_row (i0, j0, [0, 0], [0, 0, e0], e0)

       G(:,2) = coords_to_row (i0, j0, end_pt(:,-k+3,e0+1), hex_sides(:,hex_s_offs(e0+1)+2+3*k-3+1), e0)

       G(:,3) = coords_to_row (i0, j0, end_pt(:,k,e0+1),    hex_sides(:,(hex_s_offs(e0+1)+3)-(3*k-3)+1), e0)

       G(:,4) = coords_to_row (i0, j0, opp_no(:,k,e0+1), hex_sides(:,hex_s_offs(e0+1)+1+3*k-3+1), e0) - &
                coords_to_row (i0, j0, end_pt(:,k,e0+1), hex_sides(:,hex_s_offs(e0+1)+2+3*k-3+1), e0)

       G(:,5) = coords_to_row (i0, j0, end_pt(:,-k+3,e0+1), hex_sides(:,(hex_s_offs(e0+1)+3)-(3*k-3)+1), e0) - &
                coords_to_row (i0, j0, opp_no(:, k,  e0+1), hex_sides(:,(hex_s_offs(e0+1)+4)-(3*k-3)+1), e0)

       G(:,6) = coords_to_row (i0, j0, end_pt(:, k,  e0+1), hex_sides(:,(hex_s_offs(e0+1)+5)-(3*k-3)+1), e0) - &
                coords_to_row (i0, j0, end_pt(:,-k+3,e0+1), hex_sides(:, hex_s_offs(e0+1)+0+3*k-3+1),    e0)

       b = coords_to_rowd (mid_pt(dom%midpt%elts(EDGE*id+e0+1), dom%node%elts(idx2(i0, j0, end_pt(:,2,e0+1), offs, dims) + 1)), &
            vector (dom%node%elts(idx2(i0, j0, end_pt(:,1,e0+1), offs, dims)+1), &
            dom%node%elts(idx2(i0, j0, end_pt(:,2,e0+1), offs, dims)+1)), x, y)

       if (lapack) then
          call dgesv (6, 1, G, 6, ipiv, b, 6, info)
       else
          call LU (6, G, b, info)
       end if
       
       weights(1)           = weights(1) + b(1)
       weights(2*k:2*k+1)   = weights(2*k:2*k+1) + b(2:3)
       weights(2*k+4:2*k+5) = b(4:5)
       weights(-2*k+6)      = weights(-2*k+6) + b(6)
       weights(-2*k+7)      = weights(-2*k+7) - b(6)
    end do

    val = Iu_wgt (0.5 * weights - Iu_Base_Wgt)
    
  contains
    
    function coords_to_row (i00, j00, n_offs1, n_offs2, e00) result(val)

      implicit none
      
      integer, intent(in) :: e00, i00, j00
      integer, intent(in) :: n_offs1(2)
      integer, intent(in) :: n_offs2(3)
      real(dp)            :: val(6)
      
      type(Coord) :: endpt1, endpt2
      integer     :: i, j, e

      i = i00 + n_offs1(1) + n_offs2(1)
      j = j00 + n_offs1(2) + n_offs2(2)

      e = n_offs2(3)
      
      endpt1 = get_coord (i + end_pt(1,1,e+1), j + end_pt(2,1,e+1), e00)
      endpt2 = get_coord (i + end_pt(1,2,e+1), j + end_pt(2,2,e+1), e00)

      val = coords_to_rowd (mid_pt(endpt1, endpt2), vector(endpt1, endpt2), x, y)
    end function coords_to_row


    function get_coord (i, j, e) result(val)
      integer, intent(in) :: i, j, e
      type(Coord)         :: val

      integer :: id
      
      id = idx (i, j, offs, dims)

      val = ORIGIN

      if (i == -1) then
         if (j == -1 .and. is_penta (dom, p, IJMINUS-1)) then
            if (e == RT) then
               val = dom%node%elts(nidx(LAST_BDRY, 0, IMINUS, offs, dims)+1)
               return
            else
               if (e == UP) then
                  val = dom%node%elts(nidx(0, LAST_BDRY, JMINUS, offs, dims)+1)
                  return
               end if
            end if
         else
            if (j == PATCH_SIZE .and. is_penta(dom, p, IMINUSJPLUS-1)) then
               val = dom%node%elts(nidx(0, 1, JPLUS, offs, dims)+1)
               return
            else
               val = dom%node%elts(id+1)
               return
            end if
         end if
      else
         if (i == PATCH_SIZE .and. j == -1 .and. is_penta(dom, p, IPLUSJMINUS-1)) then
            val = dom%node%elts(nidx(1, 0, IPLUS, offs, dims)+1)
            return
         else
            if (i == PATCH_SIZE+1 .and. j == PATCH_SIZE+1 .and. is_penta(dom, p, IJPLUS-1)) then
               val = dom%node%elts(nidx(1, 0, IJPLUS, offs, dims)+1)
               return
            else
               val = dom%node%elts(id+1)
               return
            end if
         end if
      end if
    end function get_coord
    
  end function outer_velo_weights


  subroutine check_m (dom, i_par, j_par, i_chd, j_chd, offs_par, dims_par,  offs_chd, dims_chd)
    ! Check that scalar is indeed conserved by restriction
    implicit none
    
    type(Domain),                   intent(in) :: dom
    integer,                        intent(in) :: i_par, j_par, i_chd, j_chd
    integer, dimension(N_BDRY+1),   intent(in) :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in) :: dims_par, dims_chd

    integer  :: id_chd, id_par, idE, idNE, idN2E, id2NE, idN, idW, idNW, idS2W, idSW, idS, id2SW, idSE
    real(dp) :: ratio

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    id_par = idx (i_par, j_par, offs_par, dims_par)

    idE   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN2E = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    idN   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW   = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idNW  = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idS2W = idx (i_chd-2, j_chd-1, offs_chd, dims_chd)
    idSW  = idx (i_chd-1, j_chd-1, offs_chd, dims_chd)
    idS   = idx (i_chd,   j_chd-1, offs_chd, dims_chd)
    id2SW = idx (i_chd-1, j_chd-2, offs_chd, dims_chd)
    idSE  = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)

    ratio = (1.0_dp/dom%areas%elts(id_chd+1)%hex_inv + &
         dom%overl_areas%elts(idE+1)%a(1) + &
         dom%overl_areas%elts(idNE+1)%a(2) + &
         dom%overl_areas%elts(idN2E+1)%a(3) + &
         dom%overl_areas%elts(id2NE+1)%a(4) + &
         dom%overl_areas%elts(idN+1)%a(1) + &
         dom%overl_areas%elts(idW+1)%a(2) + &
         dom%overl_areas%elts(idNW+1)%a(3) + &
         dom%overl_areas%elts(idS2W+1)%a(4) + &
         dom%overl_areas%elts(idSW+1)%a(1) + &
         dom%overl_areas%elts(idS+1)%a(2) + &
         dom%overl_areas%elts(id2SW+1)%a(3) + &
         dom%overl_areas%elts(idSE+1)%a(4))*dom%areas%elts(id_par+1)%hex_inv
  end subroutine check_m


  function coord2local (c, x, y) result(val)

    implicit none
    
    type(Coord), intent(in) :: c, x, y
    real(dp)                :: val(2)
    
    val = [inner(c, x), inner(c, y)]
  end function coord2local


  function coords_to_rowd (midpt, dirvec, x, y) result(val)

    implicit none
    
    type(Coord), intent(in) :: dirvec, x, y
    real(dp)                :: val(6)
    
    type(Coord)            :: midpt
    real(dp)               :: u, v
    real(dp), dimension(2) :: xy

    call normalize2 (coord2local (dirvec, x, y), u, v)
    
    xy = coord2local (midpt, x, y)
    
    val = [u, u*xy(1), u*xy(2), v, v*xy(1), v*xy(2)]
  end function coords_to_rowd


  subroutine LU (n, A, b, info)
    ! Solve linear system using LU decomposition with partial pivoting
    ! result is returned in b and A is replaced by the factors L and U from the factorization
    ! A = P L U (the unit diagonal elements of L are not stored).
    implicit none
    integer, intent(in)    :: n
    integer, intent(out)   :: info
    real(8), intent(inout) :: A(n,n), b(n)

    integer  :: i, j, k, p
    integer  :: ipiv(n)
    real(dp) :: tmp, pivot_abs, cand_abs

    info = 0
    ipiv = 0

    ! Argument checks 
    if (n <  0) then; info = -1;  return; end if
    if (n == 0) return

    ! LU factorization (A = P * L * U) with partial pivoting
    do k = 1, n
       ! pivot index p = argmax_{i=k..n} |A(i,k)|
        p  = k
        pivot_abs = abs (A(k,k))
        do i = k+1, n
          cand_abs = abs (A(i,k))
          if (cand_abs > pivot_abs) then
            pivot_abs = cand_abs
            p = i
          end if
        end do
        ipiv(k) = p

        ! Singular if pivot is zero
        if (abs (A(p,k)) <= eps (1.0_dp)) then
          info = k
          return
        end if

        ! Swap rows p and k in A
        if (p /= k) then
          do j = 1, n
            tmp = A(p,j);  A(p,j) = A(k,j);  A(k,j) = tmp
          end do
        end if

        ! Compute multipliers below the pivot
        A(k+1:n,k) = A(k+1:n,k) / A(k,k)

        ! Rank-1 update of the trailing submatrix
        do i = k+1, n
          tmp = A(i,k)
          if (abs (tmp) > eps (1.0_dp)) A(i,k+1:n) = A(i,k+1:n) - tmp * A(k,k+1:n)
        end do
    end do

    ! Apply row permutations to B  (B := P * B)
    do k = 1, n
       p = ipiv(k)
       if (p /= k) then
          tmp = b(p);  b(p) = b(k);  b(k) = tmp
       end if
    end do

    ! Solve L * Y = B  (unit-lower L in A)
    do k = 1, n-1
      do i = k+1, n
         tmp = A(i,k)
         if (abs(tmp) > eps (1.0_dp)) b(i) = b(i) - tmp * b(k)
      end do
    end do
    
    ! Solve U * X = Y  (upper U in A), result X overwrites B
    do i = n, 1, -1
       ! divide row i
       b(i) = b(i) / A(i,i)
       ! eliminate above
       do k = 1, i-1
          tmp = A(k,i)
          if (abs(tmp) > eps (1.0_dp)) b(k) = b(k) - tmp * b(i)
       end do
    end do
  end subroutine LU

  
end module wavelet_mod


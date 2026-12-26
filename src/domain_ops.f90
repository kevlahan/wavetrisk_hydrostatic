
! ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   !! Subroutines for applying a routine to domains, patches, ...  !!
! ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module domain_ops_mod

  use kind_mod,    only : dp

  use shared_mod, only : N_BDRY, BDRY_THICKNESS, EDGE, level_start, level_end, IMINUS, IPLUS, JMINUS, JPlUS,  N_CHDRN, &
       NONE, NORTHEAST, NORTHWEST, POLE, SOUTHEAST, TRSK, ADJZONE, RT, DG, UP

  use domain_mod, only : chd_offs, Domain, get_offs_Domain, get_offs_Domain5, grid, idx
  use patch_mod,  only : PATCH_SIZE

  implicit none

  private
  public :: fun3, fun4, sub4, sub5, sub6, sub7, sub8, sub9, sub10
  public :: apply, apply_bdry, apply_onescale, apply_onescale__int, apply_onescale_to_patch__int, apply_no_bdry
  public :: apply_no_bdry_to_patch, apply_no_bdry2, apply_d, apply_onescale_to_patch, apply_onescale_d, apply_onescale2
  public :: apply_onescale_to_patch5, apply_onescale_to_patch2, apply_interscale, apply_interscale_d, apply_interscale_d2
  public :: apply_interscale_to_patch, apply_interscale_to_patch2, apply_interscale_to_patch22, apply_interscale_to_patch3
  public :: apply_to_pole, apply_to_pole_d, apply_to_pole_patch, apply_to_pole2, apply_to_penta, apply_to_penta_d
  public :: compute_onescale, compute_onescale_to_patch, compute_owned_onescale_to_patch, computed_node, computed_owner, kept_owner
  public :: computed_patch, compute_onescale_and_pole, compute_patch_and_pole, apply_patch_and_pole

  ! COMPUTED NODES. The dynamics and the split steps compute values only at the nodes and edges of mask >= TRSK; nothing
  ! computes, writes or reads a value at a node or edge of mask ZERO but the inverse wavelet transform, which writes the
  ! interpolated values there and reads them only to compute other ZERO nodes. The nodes of mask CARRIER (mask_mod
  ! mask_carriers) hold the values the inverse transform reads to compute the nodes of mask >= CARRIER: Prolong_scalar
  ! writes them, Reconstruct_scalar and the next level's Prolong_scalar read them, and nothing else does. The apply_*
  ! helpers visit every stored node: they serve the mask computations, the wavelet transforms, initialisation,
  ! regridding, input/output and diagnostics.
  ! The compute_* helpers visit only the computed nodes, so a kernel needs no mask test of its own:
  !   compute_onescale_to_patch       kernels whose results lie at the node (i,j): called where mask_n >= TRSK;
  !   compute_owned_onescale_to_patch kernels whose results include the edges RT, DG, UP that node (i,j) owns (and its
  !                                   triangles LORT, UPLT): called where the node or one of its edges has mask >= TRSK
  !                                   (the owner rule: an edge is computed by the call at the node that owns it).
  ! Both skip a whole patch when none of its own nodes (or edges) is computed and the range has no boundary rows.
  ! The kernels of the velocity trend skip further computed nodes, those without a kept edge (ops_mod, KEPT EDGES).

  
  interface

     function fun3 (dom, i, j, zlev, offs, dims) result(val)
       use kind_mod,   only : dp
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: i, j, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
       
       real(dp) :: val
     end function fun3

     function fun4 (dom, i, j, zlev, offs, dims) result(val)
       use kind_mod,   only : dp
       use shared_mod, only : EDGE, N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: i, j, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)

       real(dp) :: val(EDGE)
     end function fun4

     subroutine sub4 (dom, i, j, zlev, offs, dims)
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: i, j, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
     end subroutine sub4

     subroutine sub5 (dom, p, i, j, zlev, offs, dims)
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: p, i, j, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
     end subroutine sub5

     subroutine sub6 (  &
          dom, i_par, j_par, i_chd, j_chd, zlev, &
          offs_par, dims_par, offs_chd, dims_chd)

       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: i_par, j_par
       integer,      intent(in)    :: i_chd, j_chd, zlev
       integer,      intent(in)    :: offs_par(N_BDRY+1)
       integer,      intent(in)    :: dims_par(2,N_BDRY+1)
       integer,      intent(in)    :: offs_chd(N_BDRY+1)
       integer,      intent(in)    :: dims_chd(2,N_BDRY+1)
     end subroutine sub6

     subroutine sub7 ( &
          dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, &
          offs_par, dims_par, offs_chd, dims_chd)

       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: p_chd
       integer,      intent(in)    :: i_par, j_par
       integer,      intent(in)    :: i_chd, j_chd, zlev
       integer,      intent(in)    :: offs_par(N_BDRY+1)
       integer,      intent(in)    :: dims_par(2,N_BDRY+1)
       integer,      intent(in)    :: offs_chd(N_BDRY+1)
       integer,      intent(in)    :: dims_chd(2,N_BDRY+1)
     end subroutine sub7

     subroutine sub8 (dom, p, i, j, zlev, offs, dims, ival)
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: p, i, j, zlev, ival
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
     end subroutine sub8

     subroutine sub9 (dom, p, c, offs, dims, zlev)
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: p, c, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
     end subroutine sub9


     subroutine sub10 (dom, p, i, j, zlev, offs, dims)
       use shared_mod, only : N_BDRY
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: p, i, j, zlev
       integer,      intent(in)    :: offs(N_BDRY+1)
       integer,      intent(in)    :: dims(2,N_BDRY+1)
     end subroutine sub10
     
  end interface

  
contains

  
  subroutine apply (routine, zlev)
    ! Apply routine over all levels and the full boundary range.
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: zlev

    integer :: l

    do l = level_start, level_end
       call apply_onescale (routine, l, zlev, -BDRY_THICKNESS, BDRY_THICKNESS)
    end do
  end subroutine apply

  
  subroutine apply_bdry (routine, zlev, st, en)
    ! Apply routine at all levels, including boundary cells
    ! specified by the range (st,en).
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: zlev, st, en

    integer :: l

    do l = level_start, level_end
       call apply_onescale (routine, l, zlev, st, en)
    end do
  end subroutine apply_bdry

  
  subroutine apply_onescale(routine, l, zlev, st, en)
    ! Apply routine at level l, including boundary cells
    ! specified by the range (st,en).
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: l, zlev, st, en

    integer :: d, j

    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (routine, grid(d), grid(d)%lev(l)%elts(j), zlev, st, en)
       end do
    end do
  end subroutine apply_onescale

  
  subroutine apply_onescale__int(routine, l, zlev, st, en, ival)
    ! Apply routine at level l, including boundary cells specified
    ! by (st,en), and pass integer ival to routine.
    implicit none

    procedure(sub8)     :: routine
    integer, intent(in) :: l, zlev, st, en, ival

    integer :: d, j

    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch__int( &
               routine, grid(d), grid(d)%lev(l)%elts(j), &
               zlev, st, en, ival)
       end do
    end do
  end subroutine apply_onescale__int

  
  subroutine apply_onescale_to_patch__int (routine, dom, p, zlev, st, en, ival)

    implicit none

    procedure(sub8)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en, ival

    integer :: i, j
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    call get_offs_Domain(dom, p, offs, dims)

    do j = st+1, PATCH_SIZE+en
       do i = st+1, PATCH_SIZE+en
          call routine( &
               dom, p, i-1, j-1, zlev, offs, dims, ival)
       end do
    end do
  end subroutine apply_onescale_to_patch__int


  subroutine apply_no_bdry(routine, zlev)
    ! Apply routine at all levels, excluding boundary cells, and at each pole in the Domain that owns it only
    ! (HALO RULES, rule 7): over all Domains every node is visited once, so counts and sums over these nodes are exact.
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: zlev

    integer :: l

    do l = level_start, level_end
       call apply_onescale(routine, l, zlev, 0, 0)
       call apply_to_pole2(routine, l, zlev, .false.)
    end do
  end subroutine apply_no_bdry

  
  subroutine apply_no_bdry_to_patch(routine, dom, p, zlev)
    ! Apply routine to one patch, excluding boundary cells, and to the pole if patch p holds it and this Domain
    ! owns it: over all Domains every node is visited once (used for global sums).
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev

    call apply_onescale_to_patch (routine, dom, p, zlev, 0, 0)
    call apply_to_pole_one_patch (routine, dom, p, zlev)
  end subroutine apply_no_bdry_to_patch

  
  subroutine apply_to_pole_one_patch (routine, dom, p, zlev)
    ! Apply routine to the pole point of patch p, provided p lies on one of the Domain's pole branches and
    ! the Domain owns that pole (HALO RULES, rule 7): the other four Domains hold copies, which are not counted.
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev

    integer :: c, p_cur
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    do c = SOUTHEAST, NORTHWEST, 2
       if (.not. dom%penta(c)) cycle
       if (dom%neigh(c) /= POLE) cycle
       if (.not. dom%pole_master(c/2-2)) cycle ! a copy

       ! Follow the refinement branch containing this pole.
       p_cur = 1

       do while (p_cur > 0)
          if (p_cur == p) then
             call get_offs_Domain (dom, p, offs, dims)

             select case (c)
             case (NORTHWEST)
                call routine (dom, 0, PATCH_SIZE, zlev, offs, dims)

             case (SOUTHEAST)
                call routine (dom, PATCH_SIZE, 0, zlev, offs, dims)
             end select

             return
          end if

          p_cur = dom%patch%elts(p_cur+1)%children(c-4)
       end do
    end do
  end subroutine apply_to_pole_one_patch

  
  subroutine apply_no_bdry2 (routine, zlev)
    ! Apply routine at all levels, excluding boundary cells.
    !
    ! is_pole is zero for ordinary points and one for pole points.
    implicit none

    procedure(sub8)     :: routine
    integer, intent(in) :: zlev

    integer :: l

    do l = level_start, level_end
       call apply_onescale__int (routine, l, zlev, 0, 0, 0)
       call apply_to_pole (routine, l, zlev, 1, .true.)
    end do
  end subroutine apply_no_bdry2

  
  subroutine apply_d (routine, dom, zlev, st, en)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: zlev, st, en

    integer :: j, l

    do l = level_start, level_end
       do j = 1, dom%lev(l)%length
          call apply_onescale_to_patch (routine, dom, dom%lev(l)%elts(j), zlev, st, en)
       end do
    end do
  end subroutine apply_d

  
  subroutine apply_onescale_to_patch (routine, dom, p, zlev, st, en)
    ! Apply routine to the nodes/edges associated with patch p,
    ! including boundary cells specified by (st,en).
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en

    integer :: i, j
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)
    logical :: inner_bdry(JPLUS:IMINUS)

    call get_offs_Domain (dom, p, offs, dims, inner_bdry)

    bdry = [en, en, st, st]

    where (inner_bdry)
       bdry = 0
    end where

    do j = bdry(JMINUS)+1, PATCH_SIZE+bdry(JPLUS)
       do i = bdry(IMINUS)+1, PATCH_SIZE+bdry(IPLUS)
          call routine (dom, i-1, j-1, zlev, offs, dims)
       end do
    end do
  end subroutine apply_onescale_to_patch

  
  logical function computed_node (dom, id)
    ! Node id (from 0) is computed: mask_n >= TRSK (COMPUTED NODES)
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: id

    computed_node = dom%mask_n%elts(id+1) >= TRSK
  end function computed_node


  logical function computed_owner (dom, id)
    ! Node id (from 0) or one of the edges it owns is computed (COMPUTED NODES, the owner rule)
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: id

    ! max of the values: maxval of the section is a loop, and this is called at every node, layer and stage
    computed_owner = max (dom%mask_n%elts(id+1), &
         dom%mask_e%elts(EDGE*id+RT+1), dom%mask_e%elts(EDGE*id+DG+1), dom%mask_e%elts(EDGE*id+UP+1)) >= TRSK
  end function computed_owner


  logical function kept_owner (dom, id)
    ! Node id (from 0) owns an edge of mask >= ADJZONE: the velocity trend is computed there (ops_mod, KEPT EDGES)
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: id

    kept_owner = max ( &
         dom%mask_e%elts(EDGE*id+RT+1), dom%mask_e%elts(EDGE*id+DG+1), dom%mask_e%elts(EDGE*id+UP+1)) >= ADJZONE
  end function kept_owner


  logical function computed_patch (dom, p, owned)
    ! Patch p holds a computed node (or, if owned, a node or an edge it owns) among its own PATCH_SIZE**2 nodes
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: p
    logical,      intent(in) :: owned

    integer :: n0

    n0 = dom%patch%elts(p+1)%elts_start
    computed_patch = maxval (dom%mask_n%elts(n0+1:n0+PATCH_SIZE**2)) >= TRSK
    if (owned .and. .not. computed_patch) &
         computed_patch = maxval (dom%mask_e%elts(EDGE*n0+1:EDGE*(n0+PATCH_SIZE**2))) >= TRSK
  end function computed_patch


  subroutine compute_onescale (routine, l, zlev, st, en)
    ! As apply_onescale, at the computed nodes only (COMPUTED NODES)
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: l, zlev, st, en

    integer :: d, j

    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call compute_onescale_to_patch (routine, grid(d), grid(d)%lev(l)%elts(j), zlev, st, en)
       end do
    end do
  end subroutine compute_onescale


  subroutine compute_onescale_to_patch (routine, dom, p, zlev, st, en)
    ! As apply_onescale_to_patch, at the computed nodes only: routine computes values at node (i,j) (COMPUTED NODES)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en

    call visit_computed (routine, dom, p, zlev, st, en, .false.)
  end subroutine compute_onescale_to_patch


  subroutine compute_owned_onescale_to_patch (routine, dom, p, zlev, st, en)
    ! As apply_onescale_to_patch, where node (i,j) or one of the edges it owns is computed: routine computes values at
    ! the edges node (i,j) owns (COMPUTED NODES, the owner rule)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en

    call visit_computed (routine, dom, p, zlev, st, en, .true.)
  end subroutine compute_owned_onescale_to_patch


  subroutine visit_computed (routine, dom, p, zlev, st, en, owned)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en
    logical,      intent(in)    :: owned

    integer :: i, id, j
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)
    logical :: inner_bdry(JPLUS:IMINUS)

    call get_offs_Domain (dom, p, offs, dims, inner_bdry)

    bdry = [en, en, st, st]

    where (inner_bdry)
       bdry = 0
    end where

    if (all (bdry == 0)) then
       if (.not. computed_patch (dom, p, owned)) return
    end if

    do j = bdry(JMINUS)+1, PATCH_SIZE+bdry(JPLUS)
       do i = bdry(IMINUS)+1, PATCH_SIZE+bdry(IPLUS)
          id = idx (i-1, j-1, offs, dims)
          if (owned) then
             if (.not. computed_owner (dom, id)) cycle
          else
             if (.not. computed_node (dom, id)) cycle
          end if
          call routine (dom, i-1, j-1, zlev, offs, dims)
       end do
    end do
  end subroutine visit_computed


  subroutine compute_onescale_and_pole (routine, l, zlev)
    ! As compute_onescale (routine, l, zlev, 0, 0), plus the pole slots (compute_patch_and_pole)
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: l, zlev

    integer :: d, j

    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call compute_patch_and_pole (routine, grid(d), grid(d)%lev(l)%elts(j), zlev)
       end do
    end do
  end subroutine compute_onescale_and_pole


  subroutine compute_patch_and_pole (routine, dom, p, zlev)
    ! Routine at the computed nodes of patch p itself (no halo row) and, if p holds a pole slot, at the pole when it is
    ! computed. A kernel that writes only at node (i,j) then writes no halo slot but the pole, which is part of the
    ! solution (HALO RULES 7 in comm_mpi): the patch-and-pole form of a (0,1) range, whose first north/east halo row
    ! holds no value the dynamics needs (the unfed slots there are never read, the fed ones are replaced by the next
    ! exchange). As with a (0,1) range the pole is computed in all five Domains that hold its slot: in the owner it is
    ! the pole, in the four others a halo value that the exchange replaces
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev

    call visit_computed (routine, dom, p, zlev, 0, 0, .false.)
    call visit_pole (routine, dom, p, zlev, .true.)
  end subroutine compute_patch_and_pole


  subroutine apply_patch_and_pole (routine, dom, p, zlev)
    ! As compute_patch_and_pole at every node (apply_onescale_to_patch (routine, dom, p, zlev, 0, 0) and the pole)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev

    call apply_onescale_to_patch (routine, dom, p, zlev, 0, 0)
    call visit_pole (routine, dom, p, zlev, .false.)
  end subroutine apply_patch_and_pole


  subroutine visit_pole (routine, dom, p, zlev, computed)
    ! Routine at the pole slot of patch p, if p is the corner patch of a pole at its level: (PATCH_SIZE,0) of the
    ! SOUTHEAST chain, (0,PATCH_SIZE) of the NORTHWEST one, in every Domain that holds the slot. computed: only if the
    ! pole is a computed node (COMPUTED NODES)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev
    logical,      intent(in)    :: computed

    integer :: c, i, j, p_cur
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    do c = SOUTHEAST, NORTHWEST, 2
       if (.not. dom%penta(c)) cycle
       if (dom%neigh(c) /= POLE) cycle

       p_cur = 1
       do while (p_cur > 0 .and. p_cur /= p)
          p_cur = dom%patch%elts(p_cur+1)%children(c-4)
       end do
       if (p_cur /= p) cycle

       if (c == NORTHWEST) then
          i = 0; j = PATCH_SIZE
       else
          i = PATCH_SIZE; j = 0
       end if
       call get_offs_Domain (dom, p, offs, dims)
       if (computed) then
          if (.not. computed_node (dom, idx (i, j, offs, dims))) cycle
       end if
       call routine (dom, i, j, zlev, offs, dims)
    end do
  end subroutine visit_pole


  subroutine apply_onescale_d (routine, dom, l, zlev, st, en)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l, zlev, st, en

    integer :: j

    do j = 1, dom%lev(l)%length
       call apply_onescale_to_patch (routine, dom, dom%lev(l)%elts(j), zlev, st, en)
    end do
  end subroutine apply_onescale_d

  
  subroutine apply_onescale2 (routine, l, zlev, st, en)
    implicit none

    procedure(sub5)     :: routine
    integer, intent(in) :: l, zlev, st, en

    integer :: d, j

    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch2 ( &
               routine, grid(d), grid(d)%lev(l)%elts(j), &
               zlev, st, en)
       end do
    end do
  end subroutine apply_onescale2

  
  subroutine apply_onescale_to_patch5 (routine, dom, p, zlev, st, en)
    implicit none

    procedure(sub5)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en

    integer :: i, j
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)
    logical :: inner_patch(JPLUS:IMINUS)

    call get_offs_Domain5 (dom, p, offs, dims, inner_patch)

    bdry = [en, en, st, st]

    where (inner_patch)
       bdry = 0
    end where

    do j = bdry(JMINUS)+1, PATCH_SIZE+bdry(JPLUS)
       do i = bdry(IMINUS)+1, PATCH_SIZE+bdry(IPLUS)
          call routine (dom, p, i-1, j-1, zlev, offs, dims)
       end do
    end do
  end subroutine apply_onescale_to_patch5

  
  subroutine apply_onescale_to_patch2 (routine, dom, p, zlev, st, en)
    implicit none

    procedure(sub5)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, zlev, st, en

    integer :: i, j
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    call get_offs_Domain( dom, p, offs, dims)

    do j = st+1, PATCH_SIZE+en
       do i = st+1, PATCH_SIZE+en
          call routine (dom, p, i-1, j-1, zlev, offs, dims)
       end do
    end do
  end subroutine apply_onescale_to_patch2

  
  subroutine apply_interscale (routine, l, zlev, st, en)
    ! Apply an interscale routine to coarse level l and fine level l+1.
    implicit none

    procedure(sub6)     :: routine
    integer, intent(in) :: l, zlev, st, en

    integer :: d

    do d = 1, size(grid)
       call apply_interscale_d (routine, grid(d), l, zlev, st, en)
    end do
  end subroutine apply_interscale

  
  subroutine apply_interscale_d (routine, dom, l, zlev, st, en)
    implicit none

    procedure(sub6)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l, zlev, st, en

    integer :: j

    do j = 1, dom%lev(l)%length
       call apply_interscale_to_patch (routine, dom, dom%lev(l)%elts(j), zlev, st, en)
    end do
  end subroutine apply_interscale_d

  
  subroutine apply_interscale_d2 (routine, dom, l, zlev, st, en)
    implicit none

    procedure(sub6)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l, zlev, st, en

    integer :: j

    do j = 1, dom%lev(l)%length
       call apply_interscale_to_patch22 (routine, dom, dom%lev(l)%elts(j), zlev, st, en)
    end do
  end subroutine apply_interscale_d2

  
  subroutine apply_interscale_to_patch (routine, dom, p_par, zlev, st, en)
    implicit none

    procedure(sub6)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, zlev, st, en

    integer :: c, i, j
    integer :: i_chd, i_par, j_chd, j_par, p_chd
    integer :: offs_chd(N_BDRY+1), offs_par(N_BDRY+1)
    integer :: dims_chd(2,N_BDRY+1), dims_par(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)
    logical :: inner_bdry(JPLUS:IMINUS)

    call get_offs_Domain (dom, p_par, offs_par, dims_par)

    do c = 1, N_CHDRN
       p_chd = dom%patch%elts(p_par+1)%children(c)
       if (p_chd == 0) cycle

       call get_offs_Domain (dom, p_chd, offs_chd, dims_chd, inner_bdry)

       bdry = [en, en, st, st]

       where (inner_bdry)
          bdry = 0
       end where

       do j = bdry(JMINUS)+1, PATCH_SIZE/2+bdry(JPLUS)
          j_chd = 2*(j-1)
          j_par = j-1 + chd_offs(2,c)

          do i = bdry(IMINUS)+1, PATCH_SIZE/2+bdry(IPLUS)
             i_chd = 2*(i-1)
             i_par = i-1 + chd_offs(1,c)

             call routine( &
                  dom, i_par, j_par, i_chd, j_chd, zlev, &
                  offs_par, dims_par, offs_chd, dims_chd)
          end do
       end do
    end do
  end subroutine apply_interscale_to_patch

  
  subroutine apply_interscale_to_patch2 (routine, dom, p_par, zlev, st, en)
    implicit none

    procedure(sub7)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, zlev, st, en

    integer :: c, i, j
    integer :: i_chd, i_par, j_chd, j_par, p_chd
    integer :: offs_chd(N_BDRY+1), offs_par(N_BDRY+1)
    integer :: dims_chd(2,N_BDRY+1), dims_par(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)
    logical :: inner_bdry(JPLUS:IMINUS)

    call get_offs_Domain (dom, p_par, offs_par, dims_par)

    do c = 1, N_CHDRN
       p_chd = dom%patch%elts(p_par+1)%children(c)
       if (p_chd == 0) cycle

       call get_offs_Domain( &
            dom, p_chd, offs_chd, dims_chd, inner_bdry)

       bdry = [en, en, st, st]

       where (inner_bdry)
          bdry = 0
       end where

       do j = bdry(JMINUS)+1, PATCH_SIZE/2+bdry(JPLUS)
          j_chd = 2*(j-1)
          j_par = j-1 + chd_offs(2,c)

          do i = bdry(IMINUS)+1, PATCH_SIZE/2+bdry(IPLUS)
             i_chd = 2*(i-1)
             i_par = i-1 + chd_offs(1,c)

             call routine( &
                  dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, &
                  offs_par, dims_par, offs_chd, dims_chd)
          end do
       end do
    end do
  end subroutine apply_interscale_to_patch2

  
  subroutine apply_interscale_to_patch22 (routine, dom, p_par, zlev, st, en)
    implicit none

    procedure(sub6)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, zlev, st, en

    integer :: c, i, j
    integer :: i_chd, i_par, j_chd, j_par, p_chd
    integer :: offs_chd(N_BDRY+1), offs_par(N_BDRY+1)
    integer :: dims_chd(2,N_BDRY+1), dims_par(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)

    call get_offs_Domain (dom, p_par, offs_par, dims_par)

    do c = 1, N_CHDRN
       p_chd = dom%patch%elts(p_par+1)%children(c)
       if (p_chd == 0) cycle

       call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

       bdry = [en, en, st, st]

       do j = bdry(JMINUS)+1, PATCH_SIZE/2+bdry(JPLUS)
          j_chd = 2*(j-1)
          j_par = j-1 + chd_offs(2,c)

          do i = bdry(IMINUS)+1, PATCH_SIZE/2+bdry(IPLUS)
             i_chd = 2*(i-1)
             i_par = i-1 + chd_offs(1,c)

             call routine ( &
                  dom, i_par, j_par, i_chd, j_chd, zlev, &
                  offs_par, dims_par, offs_chd, dims_chd)
          end do
       end do
    end do
  end subroutine apply_interscale_to_patch22

  
  subroutine apply_interscale_to_patch3 (routine, dom, p_par, c, zlev, st, en)
    implicit none

    procedure(sub7)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, c, zlev, st, en

    integer :: i, j
    integer :: i_chd, i_par, j_chd, j_par, p_chd
    integer :: offs_chd(N_BDRY+1), offs_par(N_BDRY+1)
    integer :: dims_chd(2,N_BDRY+1), dims_par(2,N_BDRY+1)
    integer :: bdry(JPLUS:IMINUS)
    logical :: inner_bdry(JPLUS:IMINUS)

    call get_offs_Domain (dom, p_par, offs_par, dims_par)

    p_chd = dom%patch%elts(p_par+1)%children(c)
    if (p_chd == 0) return

    call get_offs_Domain (dom, p_chd, offs_chd, dims_chd, inner_bdry)

    bdry = [en, en, st, st]

    where (inner_bdry)
       bdry = 0
    end where

    do j = bdry(JMINUS)+1, PATCH_SIZE/2+bdry(JPLUS)
       j_chd = 2*(j-1)
       j_par = j-1 + chd_offs(2,c)

       do i = bdry(IMINUS)+1, PATCH_SIZE/2+bdry(IPLUS)
          i_chd = 2*(i-1)
          i_par = i-1 + chd_offs(1,c)

          call routine ( &
               dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, &
               offs_par, dims_par, offs_chd, dims_chd)
       end do
    end do
  end subroutine apply_interscale_to_patch3

  
  subroutine apply_to_pole (routine, l, zlev, ival, to_all)
    implicit none

    procedure(sub8)     :: routine
    integer, intent(in) :: l, zlev, ival
    logical, intent(in) :: to_all

    integer :: d

    do d = 1, size(grid)
       call apply_to_pole_d (routine, grid(d), l, zlev, ival, to_all)
    end do
  end subroutine apply_to_pole

  
  subroutine apply_to_pole_d (routine, dom, l, zlev, ival, to_all)
    implicit none

    procedure(sub8)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l, zlev, ival
    logical,      intent(in)    :: to_all

    integer :: c, l_cur, p, p_par
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    do c = SOUTHEAST, NORTHWEST, 2
       if (.not. to_all .and. .not. dom%pole_master(c/2-2)) cycle
       if (.not. dom%penta(c)) cycle
       if (dom%neigh(c) /= POLE) cycle

       p = 1

       do while (p > 0)
          p_par = p
          p = dom%patch%elts(p_par+1)%children(c-4)

          if (l /= NONE) then
             l_cur = dom%patch%elts(p_par+1)%level

             if (l_cur < l) then
                cycle
             else if (l_cur > l) then
                exit
             end if
          end if

          call get_offs_Domain (dom, p_par, offs, dims)

          select case (c)
          case (NORTHWEST)
             call routine (dom, p_par, 0, PATCH_SIZE, zlev, offs, dims, ival)

          case (SOUTHEAST)
             call routine (dom, p_par, PATCH_SIZE, 0, zlev, offs, dims, ival)
          end select
       end do
    end do
  end subroutine apply_to_pole_d

  
  subroutine apply_to_pole_patch (routine, dom, p_start, zlev)
    implicit none

    procedure(sub4)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_start, zlev

    integer :: c, p, p_par
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    do c = SOUTHEAST, NORTHWEST, 2
       if (.not. dom%penta(c)) cycle
       if (dom%neigh(c) /= POLE) cycle

       p = p_start

       do while (p > 0)
          p_par = p
          p = dom%patch%elts(p_par+1)%children(c-4)

          call get_offs_Domain(dom, p_par, offs, dims)

          select case (c)
          case (NORTHWEST)
             call routine (dom, 0, PATCH_SIZE, zlev, offs, dims)

          case (SOUTHEAST)
             call routine (dom, PATCH_SIZE, 0, zlev, offs, dims)
          end select
       end do
    end do
  end subroutine apply_to_pole_patch

  
  subroutine apply_to_pole2 (routine, l, zlev, to_all)
    ! Apply routine at the pole slots of level l (all levels if l = NONE). to_all: in all five Domains that hold a pole
    ! slot (the four copies write halo values); otherwise in the pole's owner only (pole_master), as sums need
    implicit none

    procedure(sub4)     :: routine
    integer, intent(in) :: l, zlev
    logical, intent(in) :: to_all

    integer :: c, d, l_cur, p, p_par
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    do d = 1, size(grid)
       do c = SOUTHEAST, NORTHWEST, 2
          if (.not. grid(d)%penta(c)) cycle
          if (grid(d)%neigh(c) /= POLE) cycle
          if (.not. to_all .and. .not. grid(d)%pole_master(c/2-2)) cycle ! a copy

          p = 1

          do while (p > 0)
             p_par = p
             p = grid(d)%patch%elts(p_par+1)%children(c-4)

             if (l /= NONE) then
                l_cur = grid(d)%patch%elts(p_par+1)%level

                if (l_cur < l) then
                   cycle
                else if (l_cur > l) then
                   exit
                end if
             end if

             call get_offs_Domain (grid(d), p_par, offs, dims)

             select case (c)
             case (NORTHWEST)
                call routine (grid(d), 0, PATCH_SIZE, zlev, offs, dims)

             case (SOUTHEAST)
                call routine (grid(d), PATCH_SIZE, 0, zlev, offs, dims)
             end select
          end do
       end do
    end do
  end subroutine apply_to_pole2

  
  subroutine apply_to_penta (routine, l, zlev)
    implicit none

    procedure(sub9)     :: routine
    integer, intent(in) :: l, zlev

    integer :: d

    do d = 1, size(grid)
       call apply_to_penta_d (routine, grid(d), l, zlev)
    end do
  end subroutine apply_to_penta

  
  subroutine apply_to_penta_d (routine, dom, l, zlev)
    implicit none

    procedure(sub9)             :: routine
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l, zlev

    integer :: c, l_cur, p, p_par
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    do c = NORTHEAST, NORTHWEST
       if (.not. dom%penta(c)) cycle

       p = 1

       do while (p > 0)
          p_par = p
          p = dom%patch%elts(p_par+1)%children(c-4)

          if (l /= NONE) then
             l_cur = dom%patch%elts(p_par+1)%level

             if (l_cur < l) then
                cycle
             else if (l_cur > l) then
                exit
             end if
          end if

          call get_offs_Domain (dom, p_par, offs, dims)
          call routine (dom, p_par, c, offs, dims, zlev)
       end do
    end do
  end subroutine apply_to_penta_d

  
end module domain_ops_mod

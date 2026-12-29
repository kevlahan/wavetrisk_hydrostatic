module comm_mod
  use kind_mod,   only : dp

  use shared_mod, only : ADJZONE, AT_EDGE, AT_NODE, Coord, EDGE, MIN_LEVEL_PATCH, NODE, NONE, &
       EAST, NORTH, NORTHEAST, NORTHWEST, SOUTH, SOUTHEAST, SOUTHWEST, WEST, POLE, RT, DG, UP, N_BDRY, BDRY_THICKNESS, &
       IJMINUS, IMINUSJPLUS, JMINUS

  use arch_mod,   only : glo_id, loc_id, owner, rank
  use domain_mod, only : add_partner, get_offs_domain, grid, Domain, Float_Field, idx, idx__fast, nidx, is_penta, &
       find_neigh_patch_Domain, sides_dims
  use dyn_arrays, only : append, extend, init, Int_Array
  use patch_mod,  only : LAST, LAST_BDRY, PATCH_SIZE

  implicit none

  
  private
  public :: comm_communication, comm_edges, comm_nodes, comm_nodes3, comm_nodes9, comm_patch_conn
  public :: create_comm, create_comm_pole, init_comm, update_comm
  public :: coord_get, coord_set, get_coord, set_coord, get9, set9, ROW_CODES, unpack, unpack_comm_struct
  public :: domain_load, rot_direction, sync_val
  public :: comm_masks
  public :: halo_edge_fed, halo_slot_fed, set_halo_fed
  public :: root_corner_e

  
  ! update_comm: STRIP_FED times the strip state is added to c in a record (feed_absent_strip): STRIP_NONE nothing fed
  ! yet, STRIP_PART some slots left out for lack of storage (fed again at the next call), STRIP_FULL the whole strip
  integer, parameter  :: STRIP_FED = 8, STRIP_NONE = 0, STRIP_PART = 1, STRIP_FULL = 2

  ! HALO RULES 11 (feed_absent_strip, update_comm). absent_strip: the patch whose strip gets entries does not exist, so
  ! a slot in a neighbour region that holds no storage yet is left out, and strip_short is set. skip_fed: a slot that
  ! is already fed is left out (part of the strip was fed before). All are false outside those calls.
  logical :: absent_strip = .false., skip_fed = .false., strip_short = .false.
  integer, parameter  :: shift_arr(4,4) = reshape ([ 0, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0 ], [ 4, 4 ])
  
  real(dp) :: sync_val

  ! halo_fed(d)%elts(id+1) is true if node slot id of local Domain d is in a receive list, i.e. an exchange
  ! writes it (from a Domain on this rank or on another). Rebuilt by set_halo_fed with the exchange plans.
  type Logical_List
     logical, allocatable :: elts(:)
  end type Logical_List

  type(Logical_List), allocatable :: halo_fed(:)
  type(Logical_List), allocatable :: halo_fed_e(:) ! the same for edge slots: elts(EDGE*id+e+1)

  
  abstract interface

     type(Coord) function coord_get (dom, id) 
       use shared_mod, only : Coord
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(in) :: dom
       integer,      intent(in) :: id
     end function coord_get

     subroutine coord_set (dom, id, val)
       use shared_mod, only : Coord
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: id
       type(Coord),  intent(in)    :: val
     end subroutine coord_set

     real(dp) function real_get (dom, id)
       use kind_mod,   only : dp
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(in) :: dom
       integer,      intent(in) :: id
     end function real_get

     subroutine real_set (dom, id, val)
       use kind_mod,   only : dp
       use domain_mod, only : Domain
       implicit none

       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: id
       real(dp),     intent(in)    :: val
     end subroutine real_set

     subroutine get9 (dom, id, val)
       use kind_mod,   only : dp
       use domain_mod, only : Domain
       implicit none

       type(Domain),           intent(in)  :: dom
       integer,                intent(in)  :: id
       real(dp), dimension(7), intent(out) :: val
     end subroutine get9

     subroutine set9 (dom, id, val)
       use kind_mod,   only : dp
       use domain_mod, only : Domain
       implicit none

       type(Domain),           intent(inout) :: dom
       integer,                intent(in)    :: id
       real(dp), dimension(7), intent(in)    :: val
     end subroutine set9

     subroutine unpack (dom, src, i, j, p, e)
       use domain_mod, only : Domain
       implicit none
       type(Domain), intent(inout) :: dom
       integer,      intent(in)    :: e, i, j, p, src
     end subroutine unpack

  end interface

  ! Velocity halo slots of the root patch of each local Domain filled by the pole and pentagon corner
  ! communication (signed edge ids as in unpk). A computational root level (ROOT_LEVEL == MIN_LEVEL)
  ! uses them to reproduce the corner values of the level below (see prepare_root_corner_velo).
  type(Int_Array), allocatable :: root_corner_e(:)
  logical :: corner_root = .false., corner_record = .false.
  integer :: corner_d = 0

  ! The halo rows of a slot (HALO RULES 12): row_code = m + 4*p, 0 <= m, p <= BDRY_THICKNESS = 3, for a slot in row -m across a
  ! south or west side of its Domain and in row +p across a north or east side (0: not across such a side). A connection
  ! request carries it with the patch: ROW_CODES*patch + row_code
  integer, parameter :: ROW_CODES = 16
  integer :: row_code = 0 ! of the slot being given a receive entry (create_comm_strip_e)


contains


  subroutine init_comm
    implicit none

    integer :: d, k, s

    if (allocated (root_corner_e)) deallocate (root_corner_e)
    allocate (root_corner_e(size(grid)))

    do d = 1, size(grid)
       call init (root_corner_e(d), 0)
       corner_d = d
       do s = 1, N_BDRY
          if (is_penta (grid(d), 1, s-1)) then
             corner_record = .true.
             do k = 0, 1
                call create_comm_pole (grid(d), 1, s, k)
             end do
             corner_record = .false.
          else
             corner_root = .true.
             call create_comm (grid(d), 1, s)
             corner_root = .false.
          end if
       end do
    end do
  end subroutine init_comm


  subroutine comm_nodes (get, set)
    implicit none

    procedure(real_get) :: get
    procedure(real_set) :: set

    integer :: i, k
    integer :: dest_id, dest_glo, dest_loc
    integer :: src_id, src_glo, src_loc
    integer :: n_pack, n_unpk

    do src_loc = 1, size(grid)
       src_glo = glo_id(rank+1, src_loc)

       do k = 1, grid(src_loc)%partners%length ! the other Domains have no entries (add_partner)
          dest_glo = grid(src_loc)%partners%elts(k) - 1
          if (owner(dest_glo+1) /= rank) cycle
          dest_loc = loc_id(dest_glo+1) + 1

          n_pack = grid(src_loc)%pack(AT_NODE,dest_glo+1)%length
          n_unpk = grid(dest_loc)%unpk(AT_NODE,src_glo+1)%length

          if (n_pack /= n_unpk) then
             error stop "comm_nodes: pack/unpack length mismatch"
          end if

          do i = 1, n_pack
             src_id = &
                  grid(src_loc)%pack(AT_NODE,dest_glo+1)%elts(i)

             dest_id = &
                  grid(dest_loc)%unpk(AT_NODE,src_glo+1)%elts(i)

             call set ( &
                  grid(dest_loc), dest_id, &
                  get(grid(src_loc), src_id))
          end do
       end do
    end do
  end subroutine comm_nodes


  subroutine comm_nodes3 (get, set)
    implicit none

    procedure(coord_get) :: get
    procedure(coord_set) :: set

    integer :: i, k
    integer :: dest_id, dest_glo, dest_loc
    integer :: src_id, src_glo, src_loc
    integer :: n_pack, n_unpk
    type(Coord) :: value

    do src_loc = 1, size(grid)
       src_glo = glo_id(rank+1, src_loc)

       do k = 1, grid(src_loc)%partners%length ! the other Domains have no entries (add_partner)
          dest_glo = grid(src_loc)%partners%elts(k) - 1
          if (owner(dest_glo+1) /= rank) cycle
          dest_loc = loc_id(dest_glo+1) + 1

          n_pack = grid(src_loc)%pack(AT_NODE,dest_glo+1)%length
          n_unpk = grid(dest_loc)%unpk(AT_NODE,src_glo+1)%length

          if (n_pack /= n_unpk) then
             error stop "comm_nodes3: pack/unpack length mismatch"
          end if

          do i = 1, n_pack
             src_id = &
                  grid(src_loc)%pack(AT_NODE,dest_glo+1)%elts(i)

             dest_id = &
                  grid(dest_loc)%unpk(AT_NODE,src_glo+1)%elts(i)

             value = get(grid(src_loc), src_id)
             call set(grid(dest_loc), dest_id, value)
          end do
       end do
    end do
  end subroutine comm_nodes3


  subroutine comm_nodes9 (get, set)
    implicit none

    procedure(get9) :: get
    procedure(set9) :: set

    integer, parameter :: NVAL = 7

    integer :: i, k
    integer :: dest_id, dest_glo, dest_loc
    integer :: src_id, src_glo, src_loc
    integer :: n_pack, n_unpk

    real(dp) :: val(NVAL)

    do src_loc = 1, size(grid)
       src_glo = glo_id(rank+1, src_loc)

       do k = 1, grid(src_loc)%partners%length ! the other Domains have no entries (add_partner)
          dest_glo = grid(src_loc)%partners%elts(k) - 1
          if (owner(dest_glo+1) /= rank) cycle
          dest_loc = loc_id(dest_glo+1) + 1

          n_pack = grid(src_loc)%pack(AT_NODE,dest_glo+1)%length
          n_unpk = grid(dest_loc)%unpk(AT_NODE,src_glo+1)%length

          if (n_pack /= n_unpk) then
             error stop "comm_nodes9: pack/unpack length mismatch"
          end if

          do i = 1, n_pack
             src_id = &
                  grid(src_loc)%pack(AT_NODE,dest_glo+1)%elts(i)

             dest_id = &
                  grid(dest_loc)%unpk(AT_NODE,src_glo+1)%elts(i)

             call get(grid(src_loc), src_id, val)
             call set(grid(dest_loc), dest_id, val)
          end do
       end do
    end do
  end subroutine comm_nodes9


  function get_coord (dom, id) result(val)
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: id
    type(Coord)              :: val

    val = dom%node%elts(id+1)
  end function get_coord


  subroutine set_coord (dom, id, val)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: id
    type(Coord),  intent(in)    :: val

    dom%node%elts(abs(id)+1) = val
  end subroutine set_coord


  subroutine create_pack_st2 (dom, src, i, j, pa, e, id, e_pack, orient)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: src, i, j, pa
    integer,      intent(in)    :: e, id, e_pack, orient

    ! For PATCH_SIZE == 4 and BDRY_THICKNESS == 3, a few halo
    ! cells have no partner on an adjacent patch. They are unused.
    if (i < 0 .or. i >= PATCH_SIZE) return
    if (j < 0 .or. j >= PATCH_SIZE) return

    if (id < 0) return ! absent_strip: the slot has no storage yet (create_comm_strip_e)
    if (skip_fed) then
       if (fed_before (dom, e, id)) return
    end if

    if (e == NODE) then
       call create_pack_st (dom, AT_NODE, src, i, j, pa, e, id*orient)
    else
       call create_pack_st( &
            dom, AT_EDGE, src, i, j, pa, e_pack, &
            orient*(EDGE*id + e))
    end if
  end subroutine create_pack_st2


  subroutine create_comm_e (dom, p, s, e)
    ! Receive entries for component e of the boundary patch on side s of patch p (create_comm_strip_e)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, s, e

    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    call get_offs_Domain(dom, p, offs, dims)

    ! Create_comm_e is meaningful only when side s refers to a
    ! boundary patch, represented by a negative neighbour index.
    if (dom%patch%elts(p+1)%neigh(s) >= 0) then
       error stop "create_comm_e: side is not a boundary patch"
    end if

    call create_comm_strip_e (dom, offs, dims, -dom%patch%elts(p+1)%neigh(s), s, e)
  end subroutine create_comm_e


  subroutine create_comm_strip_e (dom, offs, dims, b, s, e)
    ! Receive entries for component e (NODE, or the edges RT, DG, UP) of boundary patch b, which lies on side s of a
    ! patch whose index offsets are offs, dims (get_offs_Domain). Only offs(s+1), dims(:,s+1) are read, so the patch
    ! itself need not exist (feed_absent_strip).
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    integer,      intent(in)    :: b, s, e

    integer :: e_pack
    integer :: i, i_pack, i_recv
    integer :: j, j_pack, j_recv
    integer :: ngb_pa
    integer :: orient, rot
    integer :: s_adj, shift
    integer :: src
    integer :: t_last, t_next, typ

    logical :: last_rotated, next_rotated

    typ = dom%bdry_patch%elts(b+1)%side

    if (typ < 1) return

    src = dom%neigh(typ)
    if (src == NONE) return

    rot    = dom%neigh_rot(typ)
    ngb_pa = dom%bdry_patch%elts(b+1)%neigh

    ! Equivalent to (-1)**rot, but explicit about rotation parity.
    if (modulo(rot,2) == 0) then
       orient = 1
    else
       orient = -1
    end if

    s_adj  = 0
    shift  = 0
    e_pack = e

    t_last = 0
    t_next = 0

    last_rotated = .false.
    next_rotated = .false.

    if (s > WEST) then
       t_last = typ - 4
       t_next = modulo(typ-4,4) + 1

       last_rotated = dom%neigh_rot(t_last) == 1
       next_rotated = dom%neigh_rot(t_next) == 1

       if (last_rotated) then
          s_adj  = s - 4
          shift  = shift_arr(e+1,s_adj)
          e_pack = modulo( &
               e + rot*(modulo(s_adj,2)+1), EDGE)

       else if (next_rotated) then
          s_adj  = modulo(s-4,4) + 1
          shift  = shift_arr(e+1,s_adj)
          e_pack = modulo( &
               e + rot*(modulo(s_adj,2)+1), EDGE)
       end if

    else
       shift  = shift_arr(e+1,s)
       e_pack = modulo(e + rot*(modulo(s,2)+1), EDGE)
    end if

    select case (s)

    case (NORTH)
       do j = 1, BDRY_THICKNESS
          do i = 1, PATCH_SIZE
             call pack_idx( &
                  i-1, j-1, rot, s, shift, &
                  i_recv, j_recv, i_pack, j_pack)

             call create_pack_st2( &
                  dom, src, i_pack, j_pack, ngb_pa, e, &
                  slot_id (i_recv, j_recv), e_pack, orient)
          end do
       end do

    case (EAST)
       do i = 1, BDRY_THICKNESS
          do j = 1, PATCH_SIZE
             call pack_idx( &
                  i-1, j-1, rot, s, shift, &
                  i_recv, j_recv, i_pack, j_pack)

             call create_pack_st2( &
                  dom, src, i_pack, j_pack, ngb_pa, e, &
                  slot_id (i_recv, j_recv), e_pack, orient)
          end do
       end do

    case (SOUTH)
       do j = 1, BDRY_THICKNESS
          do i = 1, PATCH_SIZE
             call pack_idx( &
                  i-1, j-1, rot, s, shift, &
                  i_recv, j_recv, i_pack, j_pack)

             call create_pack_st2( &
                  dom, src, i_pack, j_pack, ngb_pa, e, &
                  slot_id (i_recv, j_recv), e_pack, orient)
          end do
       end do

    case (WEST)
       do i = 1, BDRY_THICKNESS
          do j = 1, PATCH_SIZE
             call pack_idx( &
                  i-1, j-1, rot, s, shift, &
                  i_recv, j_recv, i_pack, j_pack)

             call create_pack_st2( &
                  dom, src, i_pack, j_pack, ngb_pa, e, &
                  slot_id (i_recv, j_recv), e_pack, orient)
          end do
       end do

    case (NORTHEAST)
       if (last_rotated) then
          do j = 1, BDRY_THICKNESS
             do i = 1, &
                  BDRY_THICKNESS - rot*(j+shift-1)

                call pack_idx( &
                     i-1, j-1, rot, s_adj, shift, &
                     i_recv, j_recv, i_pack, j_pack)

                i_recv = i_recv + PATCH_SIZE

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else if (next_rotated) then
          do i = 1, BDRY_THICKNESS
             do j = 1, &
                  BDRY_THICKNESS - rot*(i+shift-1)

                call pack_idx( &
                     i-1, j-1, rot, s_adj, shift, &
                     i_recv, j_recv, i_pack, j_pack)

                j_recv = j_recv + PATCH_SIZE

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else
          do j = 1, BDRY_THICKNESS
             do i = 1, BDRY_THICKNESS
                i_recv = i-1 + PATCH_SIZE
                j_recv = j-1 + PATCH_SIZE
                i_pack = i-1
                j_pack = j-1

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do
       end if

    case (SOUTHEAST)
       if (last_rotated) then
          do i = 1, BDRY_THICKNESS
             do j = 1, &
                  BDRY_THICKNESS + rot*(i+shift-1)

                i_recv = i-1 + PATCH_SIZE
                j_recv = -j + rot*(i+shift-1)
                i_pack = j-1
                j_pack = i-1

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else if (next_rotated) then
          do j = 1, BDRY_THICKNESS
             do i = 1, &
                  BDRY_THICKNESS + rot*(j+shift-1)

                i_recv = PATCH_SIZE+i-1 - rot*(j+shift-1)
                j_recv = -j
                i_pack = LAST-(j-1)
                j_pack = LAST-(i-1)

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else
          do j = 1, BDRY_THICKNESS
             do i = 1, BDRY_THICKNESS
                i_recv = i-1 + PATCH_SIZE
                j_recv = -j
                i_pack = i-1
                j_pack = LAST-(j-1)

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do
       end if

    case (SOUTHWEST)
       if (last_rotated) then
          do j = 1, BDRY_THICKNESS
             do i = 1, &
                  BDRY_THICKNESS - rot*(j+shift-1)

                i_recv = -i - rot*(j+shift-1)
                j_recv = -j
                i_pack = LAST-(j-1)
                j_pack = i-1

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else if (next_rotated) then
          do i = 1, BDRY_THICKNESS
             do j = 1, &
                  BDRY_THICKNESS - rot*(i+shift-1)

                i_recv = -i
                j_recv = -j - rot*(i+shift-1)
                i_pack = j-1
                j_pack = LAST-(i-1)

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else
          do j = 1, BDRY_THICKNESS
             do i = 1, &
                  BDRY_THICKNESS - rot*(j+shift-1)

                i_recv = -i
                j_recv = -j
                i_pack = LAST-(i-1)
                j_pack = LAST-(j-1)

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do
       end if

    case (NORTHWEST)
       if (last_rotated) then
          do i = 1, BDRY_THICKNESS
             do j = 1, &
                  BDRY_THICKNESS + rot*(i+shift-1)

                i_recv = -i
                j_recv = PATCH_SIZE+j-1 - rot*(i+shift-1)
                i_pack = LAST-(j-1)
                j_pack = LAST-(i-1)

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else if (next_rotated) then
          do j = 1, BDRY_THICKNESS
             do i = 1, &
                  BDRY_THICKNESS + rot*(j+shift-1)

                i_recv = -i + rot*(j+shift-1)
                j_recv = j-1 + PATCH_SIZE
                i_pack = j-1
                j_pack = i-1

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do

       else
          do i = 1, BDRY_THICKNESS
             do j = 1, BDRY_THICKNESS
                i_recv = -i
                j_recv = j-1 + PATCH_SIZE
                i_pack = LAST-(i-1)
                j_pack = j-1

                call create_pack_st2( &
                     dom, src, i_pack, j_pack, ngb_pa, e, &
                     slot_id (i_recv, j_recv), &
                     e_pack, orient)
             end do
          end do
       end if

    case default
       error stop "create_comm_strip_e: invalid side index"
    end select
    row_code = 0

  contains

    integer function slot_id (i, j)
      ! The slot at (i, j) of the patch frame (idx); with absent_strip -1 where that neighbour region has no storage.
      ! Sets row_code. The rows are counted across the side s only: a slot beyond the end of a strip (rotated sides) is also
      ! a slot of the next patch along the side, in the same row across it
      integer, intent(in) :: i, j

      integer :: m, p_row, r

      slot_id = -1

      m = 0
      p_row = 0
      if (s /= SOUTH .and. s /= NORTH) then ! across a west or east side
         m     = max (m,     -i)
         p_row = max (p_row, i - LAST)
      end if
      if (s /= WEST .and. s /= EAST) then   ! across a south or north side
         m     = max (m,     -j)
         p_row = max (p_row, j - LAST)
      end if
      row_code = m + 4*p_row

      if (absent_strip) then
         if (i < 0) then
            r = merge (IJMINUS, merge (IMINUSJPLUS, WEST, j >= PATCH_SIZE), j < 0)
         else if (i >= PATCH_SIZE) then
            r = merge (SOUTHEAST, merge (NORTHEAST, EAST, j >= PATCH_SIZE), j < 0)
         else
            r = merge (JMINUS, merge (NORTH, 0, j >= PATCH_SIZE), j < 0)
         end if
         if (offs(r+1) < 0) then
            strip_short = .true.
            return
         end if
      end if

      slot_id = idx (i, j, offs, dims)
    end function slot_id
  end subroutine create_comm_strip_e


  logical function fed_before (dom, e, id)
    ! True if slot id (e = NODE: a node, else edge e of node id) of dom was in a receive list when the fed map was last
    ! built (set_halo_fed). A slot added since is not in the map and is not fed.
    implicit none

    type(Domain), intent(in) :: dom
    integer,      intent(in) :: e, id

    integer :: d, k

    fed_before = .false.
    if (.not. allocated (halo_fed)) return

    d = dom%id + 1
    if (d > size (halo_fed)) return

    if (e == NODE) then
       if (id+1 <= size (halo_fed(d)%elts)) fed_before = halo_fed(d)%elts(id+1)
    else
       k = EDGE*id + e
       if (k+1 <= size (halo_fed_e(d)%elts)) fed_before = halo_fed_e(d)%elts(k+1)
    end if
  end function fed_before


  function rot_direction (dom, typ) result(val)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: typ
    integer                     :: val

    integer :: t_last, t_next

    t_last = 0
    t_next = 0
    if (typ <= 4) then
       val = modulo(typ, 2)
       return
    else
       t_last = typ - 4
       if (dom%neigh_rot(t_last) == 1) then
          val = modulo (t_last, 2)
          return
       else
          t_next = (modulo (typ, 4) + 1) - 4
          val = modulo (t_next, 2)
          return
       end if
    end if
  end function rot_direction


  subroutine comm_communication
    implicit none

    integer, parameter :: RECORD_SIZE = 4

    integer :: i, k
    integer :: dest_glo, dest_loc
    integer :: src_glo, src_loc
    integer :: n_conn
    integer :: st(RECORD_SIZE)

    do src_loc = 1, size(grid)
       src_glo = glo_id(rank+1, src_loc)

       do k = 1, grid(src_loc)%partners%length ! the other Domains have no entries (add_partner)
          dest_glo = grid(src_loc)%partners%elts(k) - 1
          if (owner(dest_glo+1) /= rank) cycle
          dest_loc = loc_id(dest_glo+1) + 1

          n_conn = grid(src_loc)%send_conn(dest_glo+1)%length

          if (mod(n_conn, RECORD_SIZE) /= 0) then
             error stop &
                  "comm_communication: send_conn length not divisible by 4"
          end if

          do i = 1, n_conn, RECORD_SIZE
             st = grid(src_loc)%send_conn(dest_glo+1)%elts(i:i+3)

             call unpack_comm_struct( &
                  grid(dest_loc), src_glo, &
                  st(1), st(2), st(3), st(4))
          end do

          grid(src_loc)%send_conn(dest_glo+1)%length = 0
       end do
    end do
  end subroutine comm_communication


  subroutine create_comm (dom, p, s)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, s

    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    integer :: b, e, pa, rot, src, typ

    call get_offs_Domain (dom, p, offs, dims)

    b   = -dom%patch%elts(p+1)%neigh(s)
    typ = dom%bdry_patch%elts(b+1)%side

    if (typ < 1) return

    src = dom%neigh(typ)
    rot = dom%neigh_rot(typ)
    pa  = dom%bdry_patch%elts(b+1)%neigh

    do e = 0, EDGE
       call create_comm_e(dom, p, s, e)
    end do

    ! A Domain side that ends at a pole (EAST, SOUTH at SOUTHEAST; NORTH, WEST at NORTHWEST): the corner patch
    ! receives its pole slot across that side if the neighbour there owns the pole
    if (s == typ .and. src /= NONE) then
       if ((typ == EAST  .or. typ == SOUTH) .and. is_penta (dom, p, SOUTHEAST-1)) &
            call create_comm_pole_node (dom, p, SOUTHEAST, src, pa)
       if ((typ == NORTH .or. typ == WEST)  .and. is_penta (dom, p, NORTHWEST-1)) &
            call create_comm_pole_node (dom, p, NORTHWEST, src, pa)
    end if

    corner_record = corner_root ! pentagon corner packs of the root patch (init_comm)

    if (rot == 1 .and. typ == WEST) then
       if (is_penta(dom, p, SOUTHWEST-1)) then
          call create_pack_st ( &
               dom, AT_EDGE, src, LAST, LAST, pa, RT, &
               nidx(LAST_BDRY, LAST_BDRY, SOUTHWEST, offs, dims)*EDGE)
       end if
    end if

    if (rot == 1 .and. typ == SOUTH) then
       if (is_penta(dom, p, SOUTHWEST-1)) then
          call create_pack_st ( &
               dom, AT_EDGE, src, LAST, LAST, pa, UP, &
               -nidx(LAST_BDRY, LAST_BDRY, SOUTHWEST, offs, dims)*EDGE)
       end if
    end if

    if (rot == 0 .and. typ == EAST) then
       if (is_penta(dom, p, SOUTHEAST-1)) then
          call create_pack_st ( &
               dom, AT_NODE, src, 1, 0, pa, NODE, &
               nidx(0, LAST_BDRY, SOUTHEAST, offs, dims))
       end if
    end if

    if (rot == 0 .and. typ == NORTH) then
       if (is_penta(dom, p, NORTHWEST-1)) then
          call create_pack_st ( &
               dom, AT_NODE, src, 0, 1, pa, NODE, &
               nidx(LAST_BDRY, 0, NORTHWEST, offs, dims))
       end if
    end if

    if (rot == 1 .and. typ == EAST) then
       if (is_penta(dom, p, NORTHEAST-1)) then
          call create_pack_st ( &
               dom, AT_NODE, src, 0, 1, pa, NODE, &
               nidx(0, 1, NORTHEAST, offs, dims))

          call create_pack_st ( &
               dom, AT_NODE, src, 1, 1, pa, NODE, &
               -nidx(1, 0, NORTHEAST, offs, dims))

          call create_pack_st ( &
               dom, AT_EDGE, src, 0, 1, pa, RT, &
               nidx(0, 1, NORTHEAST, offs, dims)*EDGE + RT)

          call create_pack_st ( &
               dom, AT_EDGE, src, 0, 0, pa, DG, &
               -(nidx(0, 0, NORTHEAST, offs, dims)*EDGE + RT))

          call create_pack_st ( &
               dom, AT_EDGE, src, 0, 0, pa, UP, &
               nidx(0, 0, NORTHEAST, offs, dims)*EDGE + UP)
       end if
    end if

    if (rot == 1 .and. typ == NORTH) then
       if (is_penta(dom, p, NORTHEAST-1)) then
          call create_pack_st ( &
               dom, AT_NODE, src, 1, 0, pa, NODE, &
               nidx(1, 0, NORTHEAST, offs, dims))

          call create_pack_st ( &
               dom, AT_NODE, src, 1, 1, pa, NODE, &
               -nidx(0, 1, NORTHEAST, offs, dims))

          call create_pack_st ( &
               dom, AT_EDGE, src, 1, 0, pa, UP, &
               -(nidx(0, 1, NORTHEAST, offs, dims)*EDGE + RT))

          call create_pack_st ( &
               dom, AT_EDGE, src, 0, 0, pa, DG, &
               -(nidx(0, 0, NORTHEAST, offs, dims)*EDGE + UP))

          call create_pack_st ( &
               dom, AT_EDGE, src, 0, 0, pa, RT, &
               nidx(0, 0, NORTHEAST, offs, dims)*EDGE + RT)
       end if
    end if
    corner_record = .false.
  end subroutine create_comm


  subroutine create_comm_pole_node (dom, p, c, src, pa)
    ! The pole node (HALO RULES, rule 7). Corner patch p of dom touches the pole at Domain corner c (SOUTHEAST or
    ! NORTHWEST); pa is the corner patch of Domain src at the same level. If src owns this pole, the pole slot of p
    ! becomes a fed halo slot: it receives the owner's pole slot, which the owner holds at the same position,
    ! (PATCH_SIZE,0) or (0,PATCH_SIZE). The entry is a node entry like any other, so every node exchange carries the
    ! pole: fields, masks (comm_masks), areas (comm_nodes9) and coordinates (comm_nodes3).
    ! The id is positive, so values are copied as they are. Of the node data only overl_areas depends on the
    ! orientation of the Domain that holds it, and overl_areas is read at odd nodes only, never at the pole.
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, c, src, pa

    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)
    integer :: ij(2)

    if (dom%neigh(c) /= POLE)            return ! corner c of this Domain is not a pole
    if (src /= dom%pole_owner(c/2-2))    return ! src holds a copy, as dom does

    if (pa <= 0) error stop "create_comm_pole_node: the owner's corner patch is not known"

    ij = merge ([PATCH_SIZE, 0], [0, PATCH_SIZE], c == SOUTHEAST)

    call get_offs_Domain (dom, p, offs, dims)

    call create_pack_st (dom, AT_NODE, src, ij(1), ij(2), pa, NODE, idx (ij(1), ij(2), offs, dims))
  end subroutine create_comm_pole_node


  subroutine create_comm_pole (dom, p, s, i)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, s, i

    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)
    integer :: ij_node(2), ij_send(2)

    integer :: b, lev, pa, src, typ
    integer :: s_side, s_side_second

    ! This routine is called for every boundary side. Only these two
    ! corner sides correspond to pole communication.
    select case (s)
    case (NORTHWEST)
       s_side        = NORTH
       s_side_second = WEST

    case (SOUTHEAST)
       s_side        = EAST
       s_side_second = SOUTH

    case default
       return
    end select

    ! Side s of patch p is a pole, and the i-th connection over
    ! this pole is available.
    b   = -dom%patch%elts(p+1)%neigh(s)
    typ = dom%bdry_patch%elts(b+1)%side

    if (typ < 1) return
    if (dom%neigh(typ) /= POLE) return

    lev = dom%patch%elts(p+1)%level
    src = dom%neigh_over_pole(i+1)
    pa  = dom%neigh_pa_over_pole%elts(i + 2*lev + 1)

    call get_offs_Domain(dom, p, offs, dims)

    call create_comm_pole_node (dom, p, s, src, pa) ! the pole slot itself, if this neighbour over the pole owns it

    if (i == 0) then
       ij_node = [0, 1]
       ij_send = [0, LAST]

       ! At the south pole (SOUTHEAST) the receiving node and the send position are both swapped, as in every other
       ! entry of this routine: the DG edge at (LAST, 0) of the owner's corner patch feeds the UP edge at
       ! (PATCH_SIZE+1, 0) here. (Before, the send position stayed (0, LAST), so that slot received the wrong edge.)
       if (s == SOUTHEAST) then
          ij_node = [ij_node(2), ij_node(1)]
          ij_send = [ij_send(2), ij_send(1)]
       end if

       call create_pack_st ( &
            dom, AT_EDGE, src, ij_send(1), ij_send(2), pa, DG, &
            nidx(ij_node(1), ij_node(2), s_side, offs, dims)*EDGE &
            + 2*s_side - 2)

       ij_node = [LAST_BDRY, 1]
       ij_send = [1, LAST]

       if (s == SOUTHEAST) then
          ij_node = [ij_node(2), ij_node(1)]
          ij_send = [ij_send(2), ij_send(1)]
       end if

       call create_pack_st ( &
            dom, AT_NODE, src, ij_send(1), ij_send(2), pa, NODE, &
            -nidx(ij_node(1), ij_node(2), s, offs, dims))
    end if

    if (i == 1) then
       ij_node = [LAST_BDRY, 0]
       ij_send = [0, LAST]

       if (s == SOUTHEAST) then
          ij_node = [ij_node(2), ij_node(1)]
          ij_send = [ij_send(2), ij_send(1)]
       end if

       call create_pack_st ( &
            dom, AT_NODE, src, ij_send(1), ij_send(2), pa, NODE, &
            nidx(ij_node(1), ij_node(2), s, offs, dims))
    end if

    ij_node = [1-i, 1]
    ij_send = [0, LAST]

    if (s == SOUTHEAST) then
       ij_node = [ij_node(2), ij_node(1)]
       ij_send = [ij_send(2), ij_send(1)]
    end if

    call create_pack_st ( &
         dom, AT_NODE, src, ij_send(1), ij_send(2), pa, NODE, &
         (-1)**i*nidx( &
         ij_node(1), ij_node(2), s_side, offs, dims))
    
    call create_pack_st ( &
         dom, AT_EDGE, src, ij_send(1), ij_send(2), pa, &
         UP - 2*s_side + 2, &
         (-1)**i*( &
         nidx(0, 0, s_side, offs, dims)*EDGE + DG &
         + i*(-2*s_side + 3)))

    if (i == 0) return

    s_side = s_side_second

    ij_node = [LAST_BDRY-1, LAST]
    ij_send = [1, LAST]

    if (s == SOUTHEAST) then
       ij_node = [ij_node(2), ij_node(1)]
       ij_send = [ij_send(2), ij_send(1)]
    end if

    call create_pack_st ( &
         dom, AT_NODE, src, ij_send(1), ij_send(2), pa, NODE, &
         nidx(ij_node(1), ij_node(2), s_side, offs, dims))

    ij_node = [LAST, LAST_BDRY]

    if (s == NORTHWEST) then
       ij_node = [ij_node(2), ij_node(1)]
    end if

    call create_pack_st ( &
         dom, AT_EDGE, src, &
         LAST*(-s_side + 4), LAST*(s_side - 3), pa, DG, &
         nidx(ij_node(1), ij_node(2), s_side, offs, dims)*EDGE &
         + 2*s_side - 6)
  end subroutine create_comm_pole


  subroutine comm_masks (l, l_last, edges)
    ! Copies the masks of levels l .. l_last (every level if l = NONE) between Domains on this rank: those of the nodes and,
    ! if edges, those of the edges
    implicit none

    integer, intent(in) :: l, l_last
    logical, intent(in) :: edges

    integer :: dest_glo, dest_id, dest_loc
    integer :: src_glo, src_id, src_loc
    integer :: i, k

    do src_loc = 1, size(grid)
       src_glo = glo_id(rank+1, src_loc)

       do k = 1, grid(src_loc)%partners%length ! the other Domains have no entries (add_partner)
          dest_glo = grid(src_loc)%partners%elts(k) - 1
          if (owner(dest_glo+1) /= rank) cycle
          dest_loc = loc_id(dest_glo+1) + 1

          do i = 1, grid(src_loc)%pack(AT_NODE,dest_glo+1)%length
             src_id = &
                  grid(src_loc)%pack(AT_NODE,dest_glo+1)%elts(i)

             dest_id = &
                  grid(dest_loc)%unpk(AT_NODE,src_glo+1)%elts(i)

             if (.not. in_range (dest_loc, abs(dest_id))) cycle

             grid(dest_loc)%mask_n%elts(abs(dest_id)+1) = &
                  grid(src_loc)%mask_n%elts(abs(src_id)+1)
          end do

          if (.not. edges) cycle
          do i = 1, grid(src_loc)%pack(AT_EDGE,dest_glo+1)%length
             src_id = &
                  grid(src_loc)%pack(AT_EDGE,dest_glo+1)%elts(i)

             dest_id = &
                  grid(dest_loc)%unpk(AT_EDGE,src_glo+1)%elts(i)

             if (.not. in_range (dest_loc, abs(dest_id)/EDGE)) cycle

             grid(dest_loc)%mask_e%elts(abs(dest_id)+1) = &
                  grid(src_loc)%mask_e%elts(abs(src_id)+1)
          end do
       end do
    end do
  contains
    logical function in_range (d, id)
      ! True if the masks of node id of Domain d (or of its edges) are copied; the level is read only if needed
      integer, intent(in) :: d, id

      if (l == NONE) then
         in_range = .true.
      else
         in_range = grid(d)%level%elts(id+1) >= l .and. grid(d)%level%elts(id+1) <= l_last
      end if
    end function in_range
  end subroutine comm_masks


  subroutine comm_edges (get, set)
    implicit none

    procedure(real_get) :: get
    procedure(real_set) :: set

    integer :: dest_glo, dest_id, dest_loc
    integer :: src_glo, src_id, src_loc
    integer :: i, k

    do src_loc = 1, size(grid)
       src_glo = glo_id(rank+1, src_loc)

       do k = 1, grid(src_loc)%partners%length ! the other Domains have no entries (add_partner)
          dest_glo = grid(src_loc)%partners%elts(k) - 1
          if (owner(dest_glo+1) /= rank) cycle
          dest_loc = loc_id(dest_glo+1) + 1

          do i = 1, grid(src_loc)%pack(AT_EDGE,dest_glo+1)%length
             src_id = &
                  grid(src_loc)%pack(AT_EDGE,dest_glo+1)%elts(i)

             dest_id = &
                  grid(dest_loc)%unpk(AT_EDGE,src_glo+1)%elts(i)

             call set ( &
                  grid(dest_loc), dest_id, &
                  get(grid(src_loc), src_id))
          end do
       end do
    end do
  end subroutine comm_edges


  subroutine unpack_comm_struct (dom, src, i, j, pa, e)
    ! Adds to the send list of dom for Domain src the slot (i, j) of patch p (node, or edge e); pa = ROW_CODES*p + row_code of
    ! the halo slot of src that it feeds (create_pack_st)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: src, i, j, pa, e

    integer :: c, offs, p
    integer :: offs_p(N_BDRY+1)
    integer :: dims_p(2,N_BDRY+1)

    if (dom%pack(AT_NODE,src+1)%length == 0 .and. dom%pack(AT_EDGE,src+1)%length == 0) call add_partner (dom, src+1)

    p = pa/ROW_CODES
    call append (dom%pack_rows(merge (AT_NODE, AT_EDGE, e == NODE),src+1), mod (pa, ROW_CODES))

    ! The pole (HALO RULES, rule 7): the one halo slot that is ever sent. Its owner holds it at (PATCH_SIZE,0) or
    ! (0,PATCH_SIZE) of its corner patch, outside the range of idx__fast, so the slot is found with idx.
    ! Every other request is for an interior slot.
    if (e == NODE .and. ((i == PATCH_SIZE .and. j == 0) .or. (i == 0 .and. j == PATCH_SIZE))) then
       c = merge (SOUTHEAST, NORTHWEST, j == 0)

       if (dom%neigh(c) /= POLE .or. .not. dom%pole_master(c/2-2)) &
            error stop "unpack_comm_struct: pole slot requested from a Domain that does not own the pole"
       if (p < 1 .or. p >= dom%patch%length) error stop "unpack_comm_struct: pole slot requested from a patch that does not exist"
       if (.not. is_penta (dom, p, c-1))     error stop "unpack_comm_struct: pole slot requested from a patch away from the pole"

       call get_offs_Domain (dom, p, offs_p, dims_p)
       call append (dom%pack(AT_NODE,src+1), idx (i, j, offs_p, dims_p))
       return
    end if

    if (i < 0 .or. i >= PATCH_SIZE .or. j < 0 .or. j >= PATCH_SIZE) &
         error stop "unpack_comm_struct: only interior slots (and the owner's pole slot) are sent"

    offs = dom%patch%elts(p+1)%elts_start

    if (e == NODE) then
       call append ( &
            dom%pack(AT_NODE,src+1), &
            idx__fast(i, j, offs))
    else
       call append ( &
            dom%pack(AT_EDGE,src+1), &
            idx__fast(i, j, offs)*EDGE + e)
    end if
  end subroutine unpack_comm_struct


  subroutine pack_idx (i, j, rot, s, shift, i_recv, j_recv, i_pack, j_pack)
    implicit none

    integer, intent(in)  :: i, j, rot, s, shift
    integer, intent(out) :: i_recv, j_recv, i_pack, j_pack

    if (s == NORTH) then
       i_recv = i + rot*(j + shift)
       j_recv = j + PATCH_SIZE

       if (rot == 1) then
          i_pack = j
          j_pack = LAST - i
       else
          i_pack = i
          j_pack = j
       end if
    end if

    if (s == EAST) then
       i_recv = i + PATCH_SIZE
       j_recv = j + rot*(i + shift)

       if (rot == 1) then
          i_pack = LAST - j
          j_pack = i
       else
          i_pack = i
          j_pack = j
       end if
    end if

    if (s == SOUTH) then
       i_recv = i - rot*(j + shift)
       j_recv = -1 - j

       if (rot == 1) then
          i_pack = LAST - j
          j_pack = LAST - i
       else
          i_pack = i
          j_pack = LAST - j
       end if
    end if

    if (s == WEST) then
       i_recv = -1 - i
       j_recv = j - rot*(i + shift)

       if (rot == 1) then
          i_pack = LAST - j
          j_pack = LAST - i
       else
          i_pack = LAST - i
          j_pack = j
       end if
    end if
  end subroutine pack_idx


  subroutine update_comm (dom)
    ! Installs the connections that other Domains announced (comm_patch_conn): record [ngb_pa, c, p_par, s] says that
    ! patch ngb_pa of Domain src_glo lies across side s of child c of patch p_par, at the same level. A record whose
    ! child does not exist yet is kept for a later call. HALO RULES 11: its strip is fed all the same where a neighbour
    ! of the absent child already holds it (feed_absent_strip); the record then keeps c + STRIP_FED*state, a strip fed
    ! in part is fed again at each call until it is whole, and when the child appears, create_comm leaves out the slots
    ! fed meanwhile (skip_fed).
    implicit none

    type(Domain), intent(inout) :: dom

    integer :: c, ii, k, lev
    integer, allocatable :: from(:)
    integer :: n_chd, n_par, ngb_pa
    integer :: p_chd, p_par, s
    integer :: src_glo, typ
    integer :: unused_elements
    integer :: state

    ! The Domains that sent records are among the partners (add_partner). create_comm can add partners below: they sent none
    from = dom%partners%elts(1:dom%partners%length)

    do k = 1, size (from)
       src_glo = from(k)
       unused_elements = 0

       do ii = 1, dom%recv_pa(src_glo)%length, 4
          ngb_pa = dom%recv_pa(src_glo)%elts(ii)
          c      = dom%recv_pa(src_glo)%elts(ii+1)
          p_par  = dom%recv_pa(src_glo)%elts(ii+2)
          s      = dom%recv_pa(src_glo)%elts(ii+3)

          state = c / STRIP_FED
          c     = modulo (c, STRIP_FED)

          n_par = -dom%patch%elts(p_par+1)%neigh(s+1)
          typ   = dom%bdry_patch%elts(n_par+1)%side

          if (typ < 1) error stop "update_comm: a deferred connection points to a boundary patch with side < 1"

          if (dom%neigh(typ) == POLE) then
             p_chd = dom%patch%elts(p_par+1)%children(s-3)
          else
             p_chd = dom%patch%elts(p_par+1)%children(c+1)
          end if

          if (p_chd == 0) then
             if (state /= STRIP_FULL .and. dom%neigh(typ) /= POLE) &
                  state = feed_absent_strip (dom, ngb_pa, p_par, c, s, typ, state)

             dom%recv_pa(src_glo)%elts( &
                  unused_elements+1:unused_elements+4) = &
                  [ngb_pa, c + STRIP_FED*state, p_par, s]

             unused_elements = unused_elements + 4
             cycle
          end if

          if (dom%neigh(typ) == POLE) then
             lev = dom%patch%elts(p_chd+1)%level

             if (2*lev + 2 > dom%neigh_pa_over_pole%length) then
                call extend (dom%neigh_pa_over_pole, 2, 0)
             end if

             dom%neigh_pa_over_pole%elts((1-c)+2*lev+1) = ngb_pa

             call create_comm_pole (dom, p_chd, s+1, 1-c)
             cycle
          end if

          n_chd = -dom%patch%elts(p_chd+1)%neigh(s+1)
          dom%bdry_patch%elts(n_chd+1)%neigh = ngb_pa

          if (.not. is_penta(dom, p_chd, s)) then
             skip_fed = state /= STRIP_NONE
             call create_comm (dom, p_chd, s+1)
             skip_fed = .false.
          end if
       end do

       dom%recv_pa(src_glo)%length = unused_elements
    end do
  end subroutine update_comm


  integer function feed_absent_strip (dom, ngb_pa, p_par, c, s, typ, state0) result(state)
    ! HALO RULES 11. Child c of p_par does not exist, but patch ngb_pa of the Domain across Domain side typ lies across
    ! its side s. If a neighbour of the child along that side already holds the child's strip on side s (a corner
    ! boundary patch laid out as that strip, found as attach_bdry would find it), give the strip its receive entries
    ! now, as create_comm_e would for the child: which halo slots are fed then depends on what the owner holds, not on
    ! which patches of this Domain exist. Across a rotated side the strip also reaches the child's corner regions: those
    ! held by a neighbour are fed too, the others hold no storage yet and are left out (absent_strip): the strip is
    ! then STRIP_PART and is fed again at the next call, leaving out what is fed already (skip_fed). Returns the new
    ! state (state0 if nothing holds the strip); the child, if it appears, takes the same boundary patches
    ! (find_neigh_patch_Domain).
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: ngb_pa, p_par, c, s, typ, state0

    integer :: b, e, n, k
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    state = state0

    if (s > 3)          return ! a Domain corner: not a strip
    if (dom%penta(typ)) return ! as update_comm: is_penta for the child

    n = find_neigh_patch_Domain (dom, p_par, c, s)
    if (n >= 0) return         ! no neighbour holds the strip: nothing to feed
    b = -n
    if (dom%bdry_patch%elts(b+1)%side /= typ) return

    ! The child's index frame, as get_offs_Domain would give it once the child exists. The child's own slots are
    ! never addressed (offs(1) is not read).
    offs = -1
    dims = 0
    do k = 1, N_BDRY
       n = find_neigh_patch_Domain (dom, p_par, c, k-1)
       if (n > 0) then
          offs(k+1)   = dom%patch%elts(n+1)%elts_start
          dims(:,k+1) = PATCH_SIZE
       else if (n < 0) then
          offs(k+1)   = dom%bdry_patch%elts(-n+1)%elts_start
          dims(:,k+1) = sides_dims(:,abs (dom%bdry_patch%elts(-n+1)%side)+1)
       end if
    end do

    dom%bdry_patch%elts(b+1)%neigh = ngb_pa

    absent_strip = .true.
    skip_fed     = state0 /= STRIP_NONE
    strip_short  = .false.
    do e = 0, EDGE
       call create_comm_strip_e (dom, offs, dims, b, s+1, e)
    end do
    state = merge (STRIP_PART, STRIP_FULL, strip_short)
    absent_strip = .false.
    skip_fed     = .false.
    strip_short  = .false.
  end function feed_absent_strip


  subroutine comm_patch_conn
    implicit none

    integer :: b, c, dest, i, l_par
    integer :: ngh_pa, p_chd
    integer :: rot, rot_shift, s
    integer :: src, src_glo, typ
    integer :: unused_elements
    logical :: is_pole

    do src = 1, size(grid)
       unused_elements = 0
       src_glo = glo_id(rank+1, src)

       do i = 1, grid(src)%send_pa_all%length, 4
          b     = grid(src)%send_pa_all%elts(i)
          c     = grid(src)%send_pa_all%elts(i+1)
          p_chd = grid(src)%send_pa_all%elts(i+2)
          s     = grid(src)%send_pa_all%elts(i+3)

          typ = grid(src)%bdry_patch%elts(b+1)%side

          if (typ < 1) error stop "comm_patch_conn: a pending connection points to a boundary patch with side < 1"

          dest = grid(src)%neigh(typ)
          is_pole = dest == POLE

          if (is_pole) then
             dest = grid(src)%neigh_over_pole(c+1)
             l_par = grid(src)%patch%elts(p_chd+1)%level - 1

             if (grid(src)%neigh_pa_over_pole%length < &
                  2*l_par + c + 1) then
                ngh_pa = 0
             else
                ngh_pa = grid(src)%neigh_pa_over_pole%elts( &
                     2*l_par + c + 1)
             end if
          else
             ngh_pa = grid(src)%bdry_patch%elts(b+1)%neigh
          end if

          if (ngh_pa == 0) then
             grid(src)%send_pa_all%elts( &
                  unused_elements+1:unused_elements+4) = &
                  [b, c, p_chd, s]

             unused_elements = unused_elements + 4
             cycle
          else
             if (dest == NONE) cycle
          end if

          ! Skip if destination is not on this rank.
          if (owner(dest+1) /= rank) cycle

          dest = loc_id(dest+1)
          rot = grid(src)%neigh_rot(typ)
          rot_shift = &
               (2*rot_direction(grid(src),typ)-1)*rot

          call add_partner (grid(dest+1), src_glo+1)
          call append ( &
               grid(dest+1)%recv_pa(src_glo+1), p_chd)

          if (is_pole) then
             call append ( &
                  grid(dest+1)%recv_pa(src_glo+1), c)
          else
             call append ( &
                  grid(dest+1)%recv_pa(src_glo+1), &
                  modulo(c + rot_shift, 4))
          end if

          call append ( &
               grid(dest+1)%recv_pa(src_glo+1), ngh_pa)

          if (is_pole) then
             call append ( &
                  grid(dest+1)%recv_pa(src_glo+1), s)
          else
             call append ( &
                  grid(dest+1)%recv_pa(src_glo+1), &
                  modulo(rot_shift + s + 2, 4) + 4*(s/4))
          end if
       end do

       grid(src)%send_pa_all%length = unused_elements
    end do
  end subroutine comm_patch_conn


  subroutine set_halo_fed
    ! Marks the node and edge slots that some exchange writes: every entry of every receive list
    implicit none

    integer :: d, i, k, src

    ! Rebuilt from scratch: a restart that rebalances changes the number of local Domains
    if (allocated (halo_fed))   deallocate (halo_fed)
    if (allocated (halo_fed_e)) deallocate (halo_fed_e)
    allocate (halo_fed(size(grid)), halo_fed_e(size(grid)))

    do d = 1, size(grid)
       allocate (halo_fed(d)%elts(grid(d)%node%length))
       halo_fed(d)%elts = .false.

       do k = 1, grid(d)%partners%length ! the Domains that feed d
          src = grid(d)%partners%elts(k)
          do i = 1, grid(d)%unpk(AT_NODE,src)%length
             halo_fed(d)%elts(abs(grid(d)%unpk(AT_NODE,src)%elts(i))+1) = .true.
          end do
       end do

       allocate (halo_fed_e(d)%elts(EDGE*grid(d)%node%length))
       halo_fed_e(d)%elts = .false.

       do k = 1, grid(d)%partners%length ! the Domains that feed d
          src = grid(d)%partners%elts(k)
          do i = 1, grid(d)%unpk(AT_EDGE,src)%length
             halo_fed_e(d)%elts(abs(grid(d)%unpk(AT_EDGE,src)%elts(i))+1) = .true.
          end do
       end do
    end do
  end subroutine set_halo_fed


  pure logical function halo_slot_fed (d, id)
    ! True if an exchange writes node slot id of local Domain d. Stops if the map does not cover the slot (not built,
    ! or patches added since set_halo_fed): answering .false. there would let a caller overwrite a fed slot.
    implicit none

    integer, intent(in) :: d, id

    if (.not. allocated (halo_fed)) error stop "halo_slot_fed: map not built (set_halo_fed)"
    if (id < 0 .or. id+1 > size (halo_fed(d)%elts)) error stop "halo_slot_fed: slot outside the map (stale map?)"

    halo_slot_fed = halo_fed(d)%elts(id+1)
  end function halo_slot_fed


  pure logical function halo_edge_fed (d, ide)
    ! True if an exchange writes edge slot ide = EDGE*id + e (e = RT, DG, UP) of local Domain d. Stops if the map
    ! does not cover the slot, as halo_slot_fed.
    implicit none

    integer, intent(in) :: d, ide

    if (.not. allocated (halo_fed_e)) error stop "halo_edge_fed: map not built (set_halo_fed)"
    if (ide < 0 .or. ide+1 > size (halo_fed_e(d)%elts)) error stop "halo_edge_fed: slot outside the map (stale map?)"

    halo_edge_fed = halo_fed_e(d)%elts(ide+1)
  end function halo_edge_fed


  subroutine create_pack_st (dom, unpk_pos, src, i, j, pa, e, id)
    ! Adds slot id to the receive list for Domain src, and to the requests for src the record of the slot that feeds it:
    ! (i, j) of patch pa, component e, with the halo rows of the slot (row_code)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: unpk_pos
    integer,      intent(in)    :: src, i, j, pa, e, id

    if (dom%unpk(unpk_pos,src+1)%length == 0) call add_partner (dom, src+1)

    call append(dom%send_conn(src+1), i)
    call append(dom%send_conn(src+1), j)
    call append(dom%send_conn(src+1), ROW_CODES*pa + row_code)
    call append(dom%send_conn(src+1), e)

    call append(dom%unpk(unpk_pos,src+1), id)
    call append(dom%unpk_rows(unpk_pos,src+1), row_code)

    if (corner_record .and. unpk_pos == AT_EDGE) call append (root_corner_e(corner_d), id)
  end subroutine create_pack_st


  pure function domain_load (dom) result(load)
    ! Load of a Domain: its active nodes and edges (mask > ADJZONE). Checkpoints save it, and distribute_grid balances the
    ! tasks with it (next-fit) at every restart.
    ! With a computational root (MIN_LEVEL_PATCH = 1) the root patch is the Domain's MIN_LEVEL: it has no wavelets, so
    ! its mask never marks it active, and a Domain with nothing above MIN_LEVEL would weigh 0. Next-fit then gives a run
    ! of such Domains to one task, which carries them all once they refine (17 Dec 2026: 1100 Domains on one task of
    ! 160, 8 GB, steps 80 times slower). Every interior node and edge of the root patch counts as active, as MIN_LEVEL
    ! does in the legacy layout, where it carries wavelets against the root below it.
    implicit none

    type(Domain), intent(in) :: dom
    integer                  :: load

    integer :: n0, n1

    ! Load (mask logic): the nodes and edges above ADJZONE
    load = count( &
         abs(dom%mask_n%elts(2:dom%node%length)) > ADJZONE) &
         + count( &
         abs(dom%mask_e%elts(EDGE+1:dom%midpt%length)) > ADJZONE)

    if (MIN_LEVEL_PATCH == 1) then
       n0 = dom%patch%elts(MIN_LEVEL_PATCH+1)%elts_start ! the root patch's first node (from 0)
       n1 = n0 + PATCH_SIZE**2
       load = load &
            + count (abs(dom%mask_n%elts(n0+1:n1)) <= ADJZONE) &
            + count (abs(dom%mask_e%elts(EDGE*n0+1:EDGE*n1)) <= ADJZONE)
    end if
  end function domain_load
end module comm_mod

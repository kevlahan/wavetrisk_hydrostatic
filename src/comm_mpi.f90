! HALO RULES
!
! Each Float_Field has a flag, bdry_uptodate, an epoch, bdry_epoch, and, for each level, the halo rows that are current,
! bdry_minus and bdry_plus (rule 13). They count only when the flag is set and the epoch equals halo_epoch. Then every fed halo
! slot of a level within these rows holds its owner's value; a slot outside them must not be read (rule 12).
!
! 1. Readers. A routine that reads a field's halo calls update_bdry on it first, and asks for the rows that it reads (rule
!    14). update_bdry returns at once when these rows are current, so the call is cheap and is never left out "because the
!    caller has done it".
! 2. Writers. A routine that changes a field's values sets bdry_uptodate = .false. when it has finished writing,
!    whatever it wrote and at whatever level. Nothing else clears the flag: never clear it just to force an
!    exchange. If an exchange is skipped wrongly, a writer is missing its mark; fix the writer.
!    Only this module reads the flag or sets it true.
!    One exception: setting the unfed slots of rule 6 (a) and (b) needs no mark, because they are never sent.
!    Send lists hold only interior slots (create_pack_st2 keeps 0 <= i, j < PATCH_SIZE; pack uses idx__fast on the
!    patch) and the owner's pole slot, rule 6 (c). The owner's pole slot is sent, so writing it needs the mark like
!    any interior value.
! 3. Full and ranged exchanges. update_bdry (f, NONE) exchanges levels max (level_start-1, ROOT_LEVEL) .. level_end
!    (coarser levels are never exchanged) and makes the halos current. update_bdry (f, l) and update_bdry1 (f, l1,
!    l2) exchange those levels only, between Domains on the same rank (copy_local_cached) and on different ranks (MPI)
!    alike, and leave the flag clear unless the range covers every level. Use a ranged exchange inside a level loop;
!    the reader after the loop still calls update_bdry (f, NONE). Masks follow the same rule: comm_masks_mpi (l)
!    moves level l only, comm_masks_mpi (l1, l2) levels l1 .. l2 and comm_masks_mpi (NONE) every level.
! 4. Split exchanges. update_bdry__start packs and sends; update_bdry__finish receives and installs. Work on
!    other fields may run between them. Only ONE split exchange may be open at a time (the buffers and requests
!    are shared), and the field must not be written, nor its flag changed, between start and finish.
! 5. Grid changes. When patches are added the receive lists and plans are rebuilt (comm_communication_mpi).
!    That advances halo_epoch, so no exchange made before the change counts, for any field; nobody marks fields.
!    halo_epoch advances on every rank together. What depends only on the grid and its receive lists may be kept
!    until it changes (other modules read it, only this module changes it): get_halo_free_runs and the Domain pair
!    lists (domain_pairs) here, and in wavelet_mod the slot lists of fill_unowned_even, the visit lists of
!    extra_row_visits and the global count of inverse_wavelet_transform's diagnostic.
! 6. Unfed slots. A halo slot is unfed when it is in no receive list (halo_slot_fed, halo_edge_fed in comm_mod are
!    false), so no exchange writes it. There are three kinds: (a) slots with no patch at their level in any Domain (rule 11);
!    (b) the degenerate corner slots of a pentagon, which duplicate a node or stand for one that does not exist;
!    (c) the pole slot of the Domain that owns the pole (rule 7), which that Domain computes and sends.
!    A routine may read a slot of kind (a) or (b) only if something sets it first:
!    in the inverse wavelet transforms Prolong_scalar sets the even scalar slots at PATCH_SIZE and
!    fill_unowned_even those at -2, which are the ones Reconstruct_scalar reads. inverse_wavelet_transform makes
!    the visits at PATCH_SIZE only where they write such a slot (extra_row_visits): in a patch of the same Domain
!    the slot is that patch's own, and a fed slot is replaced by the exchange that follows.
!    The velocity transforms set to zero the unfed pentagon corner edges that Interp_outer_velo reads
!    (zero_penta_corners): where a pentagon correction cancels the term this makes the cancellation exact, elsewhere
!    it makes the unfed fine halo values deterministic.
!    inverse_wavelet_transform exchanges only the scalar wavelets: the one kind of edge whose value would depend on a
!    velocity wavelet in the halo (an unfed first half beside a fed second half, beyond a pole corner) is set to
!    zero by extra_row_visits; nothing reads it (the ZERO-node poison build writes NaN there).
! 7. The poles. Five Domains meet at each pole and none holds it as an interior node: it is the halo slot
!    (PATCH_SIZE,0) of the SOUTHEAST corner patch, or (0,PATCH_SIZE) of the NORTHWEST one. One Domain owns the pole
!    (pole_master; Domain%pole_owner names it on all five) and computes it there: most writers reach it through
!    the (0,1) ranges, some use (0,0) plus apply_to_pole or apply_to_pole2 with to_all. Either way the writer runs in
!    all five Domains: in the owner it computes the pole, in the other four it writes a halo value.
!    In the other four the pole is a fed halo slot that receives the owner's slot (create_comm_pole_node).
!    What a non-owner computes at its pole slot is a halo value: it is replaced by the next exchange of that field
!    and level, and the five values are identical only after that exchange. So rules 1 and 2 apply to the pole as
!    to any halo slot. One addition for masks: after a pass that pushes marks onto neighbours, the pole takes the
!    largest mark of the five copies (sync_pole_masks), because the owner cannot see every node that marks it.
!    Carried by an exchange: every Float_Field passed to update_bdry, mask_n (comm_masks), and
!    hex_inv and overl_areas (comm_nodes9, each time patches are added). The node coordinate is exchanged at
!    initialisation only (comm_nodes3) and inherited by child patches. Not exchanged, so per copy: areas%part and any
!    field that is never passed to update_bdry (e.g. diagnostics computed over (0,1) and used in place).
!    Sums over all nodes count the pole once, in its owner (integrate_hex, apply_to_pole_one_patch, apply_no_bdry).
!    With a computational root level (ROOT_LEVEL == MIN_LEVEL) the root halo coordinates and geometry are those the
!    legacy layout has, copied after the exchanges (root_startup_mod, copy_root_part parts 3 and 4). They are made at
!    start-up with this rule (create_comm_pole on the legacy scaffolds), so the pole copies are identical there too.
!    The five corner patches at a pole exist at a level together (complete_pole_rings in post_refine, pole_ring_required
!    in the checkpoint save): the owner's stencil at the pole takes a node and an edge from each of the five.
! 8. Runge-Kutta updates. RK_sub_step, RK_sub_step1, RK_sub_step2 and RK_sub_step4 (time_integr) leave out the fed halo
!    slots at levels max (level_start-1, ROOT_LEVEL) .. level_end (get_halo_free_runs), because every caller runs WT_after_step
!    next, whose update_bdry (f, NONE) writes those slots before anything reads them (its velocity restriction on a
!    final stage reads interior child nodes only). Until that exchange they hold their previous values; the RK update
!    marks the field stale as usual (rule 2). Slots on a send list (the owner's pole slot) and unfed slots are updated.
!    Euler_split_step (time_integr) is the one other caller: split_step_end runs next, and the exchanges of its
!    restriction (rule 9) come before anything reads those slots. A fed halo slot keeps q^n, so its increment is zero.
! 9. Split steps. A step that changes the solution outside the RK stages (Simple physics, vertical diffusion and the
!    TKE step, the vertical remap, an Euler step with a pointwise trend: drake relaxation, jet nudging, Held-Suarez)
!    updates each level's columns on their own, between split_step_start and split_step_end (adapt_mod), or
!    split_scalar_start and split_scalar_end for tke. split_step_end forms the increment (zero where the step did not
!    compute), restricts it from level_end down (restrict_increment: tags 1001 and 1002 per level for the scalars,
!    1003 and 1004 for tke; velocity reads interior child edges only), then runs WT_after_step (.., level_start-1).
!    No split step ends with a bare transform. q^n is kept in adapt_mod's q_split (tke_split), which keeps its own halos.
! 10. Marks for owners. A mask routine that marks the neighbours of a node relies on the owner of each neighbour
!    seeing that node in its own halo and making the same mark itself (second_neigh: marks set at halo slots are
!    discarded by the next mask exchange). Where the owner cannot (near a pentagon the owner's halo does not hold
!    every node whose stencil reaches its nodes), the marks are sent to the owner instead: merge_halo_marks sends the
!    mark of each fed halo slot along the receive lists, in reverse, and the owner keeps the largest. The
!    flux-restriction support does so (mask_mod mask_restriction_support). The poles have their own merge (rule 7).
! 11. Which slots are fed. Across a Domain side, a halo slot is fed exactly when the Domain across that side has a
!    patch there at that level (the cousin), whichever patches of this Domain exist, so the fed set depends on the
!    current grid only, not on how it was built (never-save, restart, regrid). The strip of halo slots across side s
!    of patch p is the boundary patch on side s of p, and gets its receive entries in update_comm (comm_mod) once the
!    cousin is announced. The same strip can be held without p: a neighbour of p along the Domain side keeps the slots
!    beyond its corner in a boundary patch laid out as p's strip (find_neigh_bdry_patch_Domain), which p takes over
!    when it is created. Such a strip is fed as soon as the cousin is announced, whether p exists or not
!    (feed_absent_strip), including the slots the strip reaches in the corner regions of p on a rotated side (a
!    region that holds no storage yet is fed at a later call, once a neighbour holds it); when p appears,
!    create_comm adds only the slots not fed already (skip_fed). Not covered: Domain corners (sides 5 to 8) and
!    the poles, which have their own entries, and the pentagon slots of rule 6 (b).
! 12. Halo rows. The halo has the rows -1 .. -3 across the south and west sides of a Domain, counted outwards, and +1 .. +3
!    across the north and east sides; a corner slot lies in a row across each of its two sides. The send and receive lists
!    hold every row, each slot with its row_code (comm_mod; pack_rows, unpk_rows), and masks and geometry are exchanged
!    in all of them. The plans of the Float_Fields (compile_boundary_groups, compile_local_copies) hold the slots within
!    Halo_Rows (minus, plus) only: at most rows -minus and +plus across both sides. The pole and pentagon entries have no
!    row and are always sent.
!    Row -3 is read by no operator (a routine reads the variables of its two nearest neighbours only) and is never sent
!    for a Float_Field (ALL_ROWS). The other rows are sent if the call asks for them.
!    The halo poison build (make HALO_POISON=true) tests this: each exchange writes an invalid value at the fed slots of
!    the levels it sends that it leaves out (poison_unsent), so a routine that reads one changes the results.
! 13. What is sent. An exchange sends only what is stale: of an array, the fields with a level where fewer rows are current than
!    the call asks for (first_stale_level), and of such a field the levels from the lowest of these on. It then marks the rows
!    sent as current (set_halo_marks). A reader of more rows than an earlier reader asked for therefore exchanges again, and
!    is never given a row that was not sent.
!    An inverse wavelet transform exchanges each level below its finest one after the last write to it, so on exit only the
!    finest level is stale, if the levels it does not write are current: it exchanges those on entry, and no other
!    (wavelet_mod first_read_level). It says so with keep_halo_below: if current, the flag is set and the rows of each level
!    below the finest are marked. The next exchange then sends the finest level only.
!    A transform that has no finer level to rebuild (jmin = jmax: a uniform grid) writes nothing and leaves the marks as
!    they are: the state exchange before it (904) then serves the next trend too.
!    After the last exchange of a level the transform may write only unfed slots there (zero_penta_corners). A writer
!    needs nothing new: bdry_uptodate = .false. (rule 2) makes every level stale. The marks and the levels are
!    alike on all ranks, so sender and receiver leave out the same fields, levels and rows.
! 14. Which rows to ask for. The rows are those that the routines after the call read, counted from the deepest index: a range
!    (0,1) with neighbours i-1, i+1 reads rows -1 .. +2. They are given at the call (rows=Halo_Rows (minus, plus); for an array
!    of rank 2 one for each value of the first index, the variable), not deduced from the label. Without rows an
!    exchange sends ALL_ROWS, which is always right: use it for a field that is exchanged once (static fields, initial state).
!    Because of the marks, a call that asks for fewer rows than a later reader needs costs an exchange, not a wrong result; a
!    call that asks for fewer rows than its own readers need gives wrong results. After any change of a stencil or of a
!    range run suite group halo. The calls made in a time step, and the readers that set their rows (s: scalars, u: velocity):
!      967, 968-971 state before a trend       TREND_ROWS -2..+2  Qperp and both Laplacians of the (0,1) ranges (trend_ml)
!      985          the same, split diffusion  TREND_ROWS -2..+2  the same, of trend_diffusion (diffusion_scheme "split_step")
!      904, 803     state before a transform   s -2..+1           compute_scalar_wavelets: even nodes at i-2, i+2
!                                              u -1..+1           Interp_outer_velo, Interp_inner_velo
!                   the same up to level_start -2..+2             the trend, which finds that level current
!      802, 809-817 wavelets                   -2..+2             Prolong_scalar; +2 at its extra-row visits only
!      in the inverse transform, level l+1:    s -2..+1           Reconstruct_scalar
!                                              u -1..+1           Reconstruct_inner_velo
!         last exchange of the level, 826 ...  TREND_ROWS         every reader after the transform, so that none exchanges again
!      1001, 1003   split-step increments      -2..+1             Compute_scalar_wavelets: even nodes at i-2, i+2
!      1002, 1004   their wavelets             -2..+2             Restrict_scalar_inc
!      968, 977, 971, 974, 986 fluxes          -2..+1             restriction (cpt_or_restr_flux) and divergence over (0,1)
!      988          Laplacian of rot u         -1..+1             its vorticity (rotational_diffusion)
!      1010-1013    velocity projection        -1..+1             Interp_outer_velo, Interp_inner_velo, triangles; 1013 (marks) all
!      dq, 980, 972, 975, 987 divergences      ALL_ROWS -2..+3    flux restriction of the coarser level
!      982          state, vertical diffusion  s -1..+2, u -1..+1 Kv over (-1,2); shear
!      983, 984     tke; Kv                    -1..+2; -1..+1     Kv over (-1,2); both ends of an edge
!      978          velocity, Simple physics   -1..+1             wind of a column; +1 at the poles
!      942          velocity, mountain drag    -1..0              wind of a column (sso_mod)
!      900, 979     remap: mass; thresholds    0..+1              both ends of an edge; triangle averages
!      829, 830, 910, 932-940 2D fields        -1..+1             two ends of an edge; divergence at the poles
!    At the extra-row visits of the inverse transform (parent in row +1) Interp_outer_velo reads the parent velocity at row
!    +2: TREND_ROWS and the rows up to level_start of FORWARD_VELO include it.
! 15. The transposed exchange. add_halo (f, l, rows) is the transpose of the exchange of level l: it adds the value of every fed
!    halo slot within rows to its owner's value, with the sign of the exchange, and sets the slot to zero. The transpose of a
!    routine that reads halo values adds to those slots; add_halo then takes the terms to the owners (velo_projection_mod).
!    The order of the terms depends on the Domains and ranks: a sum that must not depend on it needs terms whose sums are
!    exact. A slot outside rows keeps its value, so rows must hold every slot that was added to. add_halo is a writer (rule 2).
!    Its calls: velo_projection_mod, -1..+1 (Interp_outer_velo, Interp_inner_velo and the edges of a triangle).
! 16. The exchange of listed edges. list_edge_exchange makes, for one level, the exchange of only those halo edges that a routine
!    reads, exchange_edges makes the exchange, and add_edge_exchange its transpose (rule 15). They work on vectors x(layer, edge)
!    of the edges in a list of the rank, not on Float_Fields: no flag or mark is involved, and rows play no part, because each
!    edge that is read is asked for by name. A read edge that no exchange feeds (the pentagon slots of rule 6 (b)) keeps its value.
!    The lists hold for one grid and one list of edges. Their calls: velo_projection_mod, in each iteration of the solver.

module comm_mpi_mod

  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
  use mpi_f08

  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL
  use shared_mod, only : AT_NODE, AT_EDGE, Coord, EDGE, N_BDRY, N_GLO_DOMAIN, NONE, POLE, level_start, level_end, run_id, is_zero, &
       n_domain, N_VARIABLE, S_VELO

  use arch_mod,       only : abort_run, barrier, comm, MPI_IN, MPI_DP, MPI_SP, glo_id, loc_id, n_process, owner, rank
  use comm_mod,       only : init_comm
  use patch_mod,      only : PATCH_SIZE
  use shared_mod,     only : NORTHWEST, SOUTHEAST, ZERO, max_level, min_level
  use dyn_arrays,     only : Int_Array, Float_Array, append, extend, init
  use domain_mod,     only : add_partner, Domain, Float_Field, MAX_HALO_LEVEL, get_offs_Domain, grid, idx
  use domain_ops_mod, only : apply_onescale, apply_onescale__int, apply_to_pole, sub8

  use comm_mod,       only : coord_get, coord_set, get9, set9, sync_val, rot_direction, domain_load, &
       comm_communication, comm_masks, comm_nodes3, comm_nodes9, comm_patch_conn, set_halo_fed, unpack, &
       unpack_comm_struct

  implicit none

  private
  public :: merge_halo_marks, sync_pole_masks
  public :: cal_load_balance, check_alltoall_lengths, init_comm_mpi, init_comm_mpi_mod
  public :: get_timing, start_timing, stop_timing
  public :: comm_communication_mpi, comm_masks_mpi, comm_nodes3_mpi, comm_nodes9_mpi, comm_patch_conn_mpi
  public :: recv_lengths, send_lengths,recv_offsets, send_offsets, req
  public :: gather_int, gather_vec, sum_int, sync_array, sync_max_real, sync_max_int, sync_min_int, sync_min_real, sum_real
  public :: XSUM_LIMBS, xsum_add, xsum_global, xsum_global_n
  public :: add_halo, add_edge_exchange, Edge_Exchange, exchange_edges, list_edge_exchange
  public :: update_bdry, update_bdry1, update_bdry__finish, update_bdry__start
  public :: Halo_Free_Runs, get_halo_free_runs, halo_current, halo_epoch, keep_halo_below
  public :: Halo_Rows, ALL_ROWS, FORWARD_SCALAR, FORWARD_VELO, TREND_ROWS, state_rows
  public :: write_level_mpi, write_load_conn

  integer                         :: nreq
  type(Int_Array)                 :: recv_buf_i, send_buf_i
  type(Float_Array)               :: recv_buf,   send_buf
  real(dp),           allocatable, asynchronous :: recv_layers(:,:), send_layers(:,:) ! post_edges
  type(MPI_Request),  allocatable :: req(:)
  integer,            allocatable :: recv_lengths(:), recv_offsets(:), send_lengths(:), send_offsets(:)
  real(dp), dimension(2)          :: times

  integer,            parameter   :: TAG_BDRY_S = 1100
  integer,            parameter   :: TAG_BDRY_V = 1101
  integer,            parameter   :: TAG_BDRY_A = 1102
  integer,            parameter   :: TAG_ADD_HALO = 1103
  integer,            parameter   :: TAG_EDGES    = 1104
  logical,            parameter   :: deadlock = .false. ! test for communication deadlocks (use for debug only as it is slow)

  ! Exact global sums (xsum_add, xsum_global). An accumulator integer(8) acc(0:XSUM_LIMBS) holds a sum of reals exactly,
  ! as a fixed-point number in units of 2**-1074 (the smallest subnormal) with 32-bit limbs acc(0:XSUM_LIMBS-1), and
  ! counts its non-finite terms in acc(XSUM_LIMBS). The global sum does not depend on the order of the terms or on how
  ! they are distributed among Domains and ranks. 66 limbs span the range of doubles; two more take carries and the
  ! sign. A term adds less than 2**33 to a limb, so a global sum may have up to 2**30 terms.
  integer,            parameter   :: XSUM_LIMBS = 68

  interface sum_real
     procedure :: sum_real_0, sum_real_1
  end interface sum_real

  interface sum_int
     procedure :: sum_int_0, sum_int_1
  end interface sum_int

  interface sync_max_real
     procedure :: sync_max_real_0, sync_max_real_1
  end interface sync_max_real

  interface sync_min_real
     procedure :: sync_min_real_0, sync_min_real_1
  end interface sync_min_real

  interface update_bdry
     procedure :: update_bdry_0, update_bdry_1, update_bdry_2
  end interface update_bdry

  interface update_bdry1
     procedure :: update_bdry1_0, update_bdry1_1, update_bdry1_2
  end interface update_bdry1

  interface update_bdry__start
     procedure :: update_bdry__start_0, update_bdry__start_1, update_bdry__start_2
  end interface update_bdry__start

  interface update_bdry__start1 
     procedure :: update_bdry__start1_0, update_bdry__start1_1, update_bdry__start1_2
  end interface update_bdry__start1

  interface update_bdry__finish
     procedure :: update_bdry__finish_0, update_bdry__finish_1, update_bdry__finish_2
  end interface update_bdry__finish

  interface update_bdry__finish1 
     procedure :: update_bdry__finish1_0, update_bdry__finish1_1, update_bdry__finish1_2
  end interface update_bdry__finish1

  interface gather_vec
     procedure :: gatherv_int, gatherv_real4, gatherv_real8
  end interface gather_vec

  ! Boundary exchange routes cached by level interval. Plans are rebuilt after each change of
  ! the communication structure. Field pointers are valid only for the current exchange.
  type :: Boundary_Group
     integer :: peer, domain
     type(Int_Array) :: slots(AT_NODE:AT_EDGE)
     ! The slots as storage indices from 1 (abs (slot) + 1), and, for a received edge list, whether the value arrives with
     ! the opposite sign (slot < 0): the copy loops of prepare/install_cached_boundary then need no index arithmetic or test
     type(Int_Array) :: idx(AT_NODE:AT_EDGE)
     logical, allocatable :: neg(:)
  end type Boundary_Group

  ! Storage runs (indices from 1) of one Domain and position, from ibeg to iend, without the halo slots that
  ! update_bdry (f, NONE) writes before anything reads them: the receive destinations (MPI and same-rank) whose level
  ! lies in lo = max (level_start-1, ROOT_LEVEL) .. hi = level_end and that no send list reads (HALO RULES 8).
  ! Dropped with the boundary plans (every grid change), rebuilt when ibeg, iend, lo or hi change.
  type :: Halo_Free_Runs
     integer :: ibeg = -1, iend = -1, lo = -1, hi = -1
     integer, allocatable :: first(:), last(:)
  end type Halo_Free_Runs

  ! Same-rank copies of one plan: the halo slots (to) of Domain dest that Domain src (both on this rank) feeds from its
  ! interior slots (from), at the plan's levels (of the destination slot), in the order of the pack/unpk lists
  type :: Local_Copy
     integer :: src, dest
     type(Int_Array) :: from(AT_NODE:AT_EDGE), to(AT_NODE:AT_EDGE)
  end type Local_Copy

  ! Rows of the halo that an exchange sends (HALO RULES 12, 14): -minus .. -1 across south and west sides, +1 .. +plus across
  ! north and east sides; at the levels up to level_start at least start_minus and start_plus
  type :: Halo_Rows
     integer :: minus, plus
     integer :: start_minus = 0, start_plus = 0
  end type Halo_Rows
  type(Halo_Rows), parameter :: ALL_ROWS   = Halo_Rows (2, 3) ! every row that a Float_Field can have (the default)
  type(Halo_Rows), parameter :: TREND_ROWS = Halo_Rows (2, 2) ! the state, for every reader of it between two updates
  ! The state before the forward transform reads it. The inverse transform that follows sends TREND_ROWS of the levels that it
  ! rebuilds, but not of level_start, which it does not write: that level gets them here
  type(Halo_Rows), parameter :: FORWARD_SCALAR = Halo_Rows (2, 1, 2, 2), FORWARD_VELO = Halo_Rows (1, 1, 2, 2)

#ifdef HALO_POISON
  logical, parameter :: HALO_POISON_BUILD = .true.
#else
  logical, parameter :: HALO_POISON_BUILD = .false.
#endif

  type :: Boundary_Plan
     integer :: first_level, last_level
     integer :: start           ! level_start when the plan was made: the levels up to it have rows%start_minus, start_plus
     type(Halo_Rows) :: rows
     type(Boundary_Group), allocatable :: outgoing(:), incoming(:)
     type(Local_Copy), allocatable :: local(:)
     integer, allocatable :: outgoing_count(:,:), incoming_count(:,:)
     integer, allocatable :: send_peers(:), recv_peers(:)
     type(Boundary_Group), allocatable :: unsent(:) ! halo poison build: the fed slots at these levels that the plan leaves out
     type(Boundary_Plan), pointer :: next => null()
  end type Boundary_Plan

  ! The exchange of some of the edges of one level (HALO RULES 16), given by their places in a list of the rank's edges.
  ! send, recv: the owners' edges and the halo edges, by rank, send_count and recv_count of each. from, to: the same, both on
  ! this rank. sgn, sgn_to: the sign that the exchange gives to a halo edge
  type :: Edge_Exchange
     integer,  allocatable :: from(:), recv(:), recv_count(:), send(:), send_count(:), to(:)
     real(dp), allocatable :: sgn(:), sgn_to(:)
  end type Edge_Exchange

  type :: Boundary_Field
     type(Float_Field),   pointer :: field => null()
     type(Boundary_Plan), pointer :: plan  => null() ! the levels and rows of this field that the exchange sends
     type(Halo_Rows)              :: rows = ALL_ROWS ! the rows that the call asks for
     integer                      :: place = 0       ! of the field in the call's array
  end type Boundary_Field

  ! The exchange between update_bdry__start and update_bdry__finish: the fields sent (their place and plan) and the call's size
  type(Boundary_Field), allocatable :: open_exchange(:)
  integer :: open_size = 0

  type(Boundary_Plan), pointer :: boundary_plans => null()
  type(Halo_Free_Runs), allocatable, target :: halo_free(:,:)

  ! The Domain pairs that exchange anything: a pair (Domain of this rank, Domain of rank r) is listed if one of its
  ! lists (node or edge) is not empty. send_*: pack lists, in the order rank r, local Domain, Domain of r; recv_*:
  ! unpk lists, in the order rank r, Domain of r, local Domain. Entry k: loc = local Domain, glo = global id + 1 of
  ! the other Domain, idx = its index on rank r (glo_id(r,idx) = glo-1); rank r's entries are first(r)..first(r+1)-1.
  ! Every rank is listed, this one included (same-rank pairs). A loop over the listed pairs visits the non-empty lists
  ! in the order of the loop over all pairs it replaces, and an unlisted pair has only empty lists, so the loops give
  ! the same results; their cost is the number of neighbouring pairs, not of all pairs (Domains on this rank x all
  ! Domains). Built at the first use after a change of the communication structure (halo_epoch, rule 5) or of the
  ! Domain distribution (n_domain, glo_id); the lists only grow between two changes, both ways together, so a list
  ! that is empty at the build stays empty until the next change. The build looks at the partners of each Domain
  ! (domain_mod add_partner) only. WT_PAIRS_CHECK=1 (test) rebuilds the lists from all pairs of Domains at every use and
  ! stops if the kept lists differ.
  type :: Pair_Lists
     integer :: epoch = -1, n_grid = -1
     integer, allocatable :: n_dom(:), glo_ids(:,:), send_first(:), recv_first(:)
     type(Int_Array) :: send_loc, send_glo, send_idx, recv_loc, recv_glo, recv_idx
  end type Pair_Lists
  type(Pair_Lists), target :: domain_pairs
  integer :: pairs_check = -1 ! WT_PAIRS_CHECK: -1 not read yet, 0 off, 1 on

  ! Counts the changes of the communication structure (new patches, so new halo slots and new plans).
  ! A field's halos are current only if its last full exchange was made in the present epoch.
  integer, protected :: halo_epoch = 1

contains


  elemental logical function halo_current (field, rows)
    ! True if every fed halo slot of the field within rows holds its owner's value
    type(Float_Field), intent(in) :: field
    type(Halo_Rows),   intent(in) :: rows

    halo_current = first_stale_level (field, rows, max (level_start-1, ROOT_LEVEL), level_end) > level_end
  end function halo_current


  elemental integer function first_stale_level (field, rows, l_start, l_end)
    ! The lowest level of l_start .. l_end where a halo slot within rows is not current, or l_end+1: l_start if the field was
    ! written since its last full exchange (bdry_uptodate) or the communication structure changed since then (bdry_epoch),
    ! else the first level whose current rows (bdry_minus, bdry_plus) are fewer
    type(Float_Field), intent(in) :: field
    type(Halo_Rows),   intent(in) :: rows
    integer,           intent(in) :: l_start, l_end

    first_stale_level = l_start
    if (.not. marks_valid (field)) return
    do while (first_stale_level <= l_end)
       if (field%bdry_minus(first_stale_level) < minus_at (rows, first_stale_level) .or. &
           field%bdry_plus (first_stale_level) < plus_at  (rows, first_stale_level)) return
       first_stale_level = first_stale_level + 1
    end do
  end function first_stale_level


  elemental logical function marks_valid (field)
    ! True if bdry_minus and bdry_plus tell the current rows of the field's halos; else no level is current
    type(Float_Field), intent(in) :: field

    marks_valid = field%bdry_uptodate .and. field%bdry_epoch == halo_epoch
  end function marks_valid


  elemental integer function minus_at (rows, l)
    ! The rows -minus_at .. -1 of rows at level l
    type(Halo_Rows), intent(in) :: rows
    integer,         intent(in) :: l

    minus_at = rows%minus
    if (l <= level_start) minus_at = max (rows%minus, rows%start_minus)
  end function minus_at


  elemental integer function plus_at (rows, l)
    ! The rows +1 .. +plus_at of rows at level l
    type(Halo_Rows), intent(in) :: rows
    integer,         intent(in) :: l

    plus_at = rows%plus
    if (l <= level_start) plus_at = max (rows%plus, rows%start_plus)
  end function plus_at


  function state_rows (scalar, velo) result (rows)
    ! The rows of the state variables, for a field array whose first index is the variable: scalar for the scalars, velo for the
    ! velocity
    type(Halo_Rows), intent(in) :: scalar, velo
    type(Halo_Rows)             :: rows(N_VARIABLE)

    rows         = scalar
    rows(S_VELO) = velo
  end function state_rows


  elemental subroutine set_halo_marks (field, rows, l_start, l_end)
    ! The halo rows of the field within rows are current at levels l_start .. l_end
    type(Float_Field), intent(inout) :: field
    type(Halo_Rows),   intent(in)    :: rows
    integer,           intent(in)    :: l_start, l_end
    integer :: l

    if (.not. marks_valid (field)) then ! no level was current
       field%bdry_minus    = -1
       field%bdry_plus     = -1
       field%bdry_uptodate = .true.
       field%bdry_epoch    = halo_epoch
    end if
    do l = l_start, l_end
       field%bdry_minus(l) = minus_at (rows, l)
       field%bdry_plus (l) = plus_at  (rows, l)
    end do
  end subroutine set_halo_marks


  elemental subroutine keep_halo_below (field, jmin, jmax, rows_in, rows_out, current)
    ! For an inverse wavelet transform from level jmin to jmax (HALO RULES 13), whose exchanges sent rows_in of the levels up to
    ! jmin and rows_out of each finer level below jmax: if current, those rows hold their owners' values, and levels jmax and
    ! finer are stale
    type(Float_Field), intent(inout) :: field
    integer,           intent(in)    :: jmin, jmax
    type(Halo_Rows),   intent(in)    :: rows_in, rows_out
    logical,           intent(in)    :: current

    if (jmin == jmax .or. .not. current) return ! jmin = jmax: no level was rebuilt, the marks stay as they are
    field%bdry_uptodate = .false.
    call set_halo_marks (field, rows_in,  max (level_start-1, ROOT_LEVEL), min (jmin, jmax-1))
    call set_halo_marks (field, rows_out, jmin+1, jmax-1)
  end subroutine keep_halo_below


  subroutine invalidate_boundary_plans
    type(Boundary_Plan), pointer :: old

    halo_epoch = halo_epoch + 1 ! every exchange made before this change is out of date

    do while (associated(boundary_plans))
       old => boundary_plans
       boundary_plans => old%next
       deallocate(old)
    end do
    if (allocated(halo_free)) deallocate(halo_free)
    domain_pairs%epoch = -1
  end subroutine invalidate_boundary_plans


  subroutine ensure_domain_pairs
    ! Makes domain_pairs current (see Pair_Lists)
    type(Pair_Lists) :: fresh
    character(len=8)   :: val
    integer            :: st

    if (pairs_check < 0) then
       call get_environment_variable ('WT_PAIRS_CHECK', val, status = st)
       pairs_check = 0
       if (st == 0) then
          if (trim (val) == '1') pairs_check = 1
       end if
    end if
    if (pairs_current ()) then
       if (pairs_check == 1) then
          call build_domain_pairs (fresh, all_pairs = .true.)
          if (.not. same_pairs (fresh, domain_pairs)) error stop 'domain_pairs: kept lists differ from a rebuild'
       end if
       return
    end if
    call build_domain_pairs (domain_pairs)
  contains
    logical function pairs_current ()
      pairs_current = .false.
      if (domain_pairs%epoch /= halo_epoch .or. domain_pairs%n_grid /= size(grid)) return
      if (.not. allocated(domain_pairs%n_dom) .or. .not. allocated(domain_pairs%glo_ids)) return
      if (size(domain_pairs%n_dom) /= size(n_domain)) return
      if (any (domain_pairs%n_dom /= n_domain)) return
      if (any (shape (domain_pairs%glo_ids) /= shape (glo_id))) return
      if (any (domain_pairs%glo_ids /= glo_id)) return
      pairs_current = .true.
    end function pairs_current


    logical function same_pairs (a, b)
      type(Pair_Lists), intent(in) :: a, b

      same_pairs = all (a%send_first == b%send_first) .and. all (a%recv_first == b%recv_first) &
           .and. same_list (a%send_loc, b%send_loc) .and. same_list (a%send_glo, b%send_glo) &
           .and. same_list (a%send_idx, b%send_idx) .and. same_list (a%recv_loc, b%recv_loc) &
           .and. same_list (a%recv_glo, b%recv_glo) .and. same_list (a%recv_idx, b%recv_idx)
    end function same_pairs


    logical function same_list (a, b)
      type(Int_Array), intent(in) :: a, b

      same_list = a%length == b%length
      if (same_list) same_list = all (a%elts(1:a%length) == b%elts(1:b%length))
    end function same_list
  end subroutine ensure_domain_pairs


  subroutine build_domain_pairs (pairs, all_pairs)
    ! The Domain pairs with a non-empty list, in the orders Pair_Lists gives. all_pairs (test, WT_PAIRS_CHECK): look at
    ! every Domain, not at the partners only
    type(Pair_Lists), intent(inout) :: pairs
    logical, intent(in), optional   :: all_pairs

    integer :: d, glo, k, n
    logical :: every

    every = .false.
    if (present (all_pairs)) every = all_pairs

    pairs%epoch  = halo_epoch
    pairs%n_grid = size(grid)
    pairs%n_dom  = n_domain
    pairs%glo_ids = glo_id
    call init (pairs%send_loc, 0); call init (pairs%send_glo, 0)
    call init (pairs%recv_loc, 0); call init (pairs%recv_glo, 0)

    do d = 1, size(grid)
       n = merge (N_GLO_DOMAIN, grid(d)%partners%length, every)
       do k = 1, n
          if (every) then
             glo = k
          else
             glo = grid(d)%partners%elts(k)
          end if
          if (grid(d)%pack(AT_NODE,glo)%length > 0 .or. grid(d)%pack(AT_EDGE,glo)%length > 0) then
             call append (pairs%send_loc, d)
             call append (pairs%send_glo, glo)
          end if
          if (grid(d)%unpk(AT_NODE,glo)%length > 0 .or. grid(d)%unpk(AT_EDGE,glo)%length > 0) then
             call append (pairs%recv_loc, d)
             call append (pairs%recv_glo, glo)
          end if
       end do
    end do

    ! From the order local Domain, other Domain. The index of a Domain on its rank increases with its global id
    call sort_pairs_by_rank (pairs%send_loc, pairs%send_glo, pairs%send_first)
    call sort_pairs_by_domain (pairs%recv_loc, pairs%recv_glo)
    call sort_pairs_by_rank (pairs%recv_loc, pairs%recv_glo, pairs%recv_first)
    call set_index (pairs%send_glo, pairs%send_idx)
    call set_index (pairs%recv_glo, pairs%recv_idx)
  contains
    subroutine set_index (glos, idxs)
      type(Int_Array), intent(in)    :: glos
      type(Int_Array), intent(inout) :: idxs

      integer :: i

      call init (idxs, glos%length)
      do i = 1, glos%length
         idxs%elts(i) = loc_id(glos%elts(i)) + 1
      end do
    end subroutine set_index
  end subroutine build_domain_pairs


  subroutine sort_pairs_by_rank (loc, glo, first)
    ! Sorts Domain pairs (local Domain loc, global id + 1 of the other Domain glo) by the rank that owns the other
    ! Domain, keeping their order within a rank. first(r) is the place of the first pair of rank r, 1 <= r <= n_process,
    ! and first(n_process+1) is one more than the number of pairs
    type(Int_Array),      intent(inout) :: loc, glo
    integer, allocatable, intent(out)   :: first(:)

    integer :: key(glo%length)

    allocate (first(n_process+1))
    key = owner(glo%elts(1:glo%length)) + 1
    call counting_sort (key, loc, glo, first)
  end subroutine sort_pairs_by_rank


  subroutine sort_pairs_by_domain (loc, glo)
    ! Sorts Domain pairs by the other Domain (glo), keeping their order within a Domain
    type(Int_Array), intent(inout) :: loc, glo

    integer :: first(N_GLO_DOMAIN+1), key(glo%length)

    key = glo%elts(1:glo%length) ! a copy: the sort changes glo
    call counting_sort (key, loc, glo, first)
  end subroutine sort_pairs_by_domain


  subroutine counting_sort (key, loc, glo, first)
    ! Stable sort of the pairs (loc, glo) by key, 1 <= key <= size (first) - 1; first(k): place of the first pair of key k
    integer,         intent(in)    :: key(:)
    type(Int_Array), intent(inout) :: loc, glo
    integer,         intent(out)   :: first(:)

    integer :: i, k
    integer :: next(size(first)), loc0(size(key)), glo0(size(key))

    next = 0
    do i = 1, size (key)
       next(key(i)+1) = next(key(i)+1) + 1
    end do
    next(1) = 1
    do k = 2, size (next)
       next(k) = next(k) + next(k-1)
    end do
    first = next

    loc0 = loc%elts(1:size(key))
    glo0 = glo%elts(1:size(key))
    do i = 1, size (key)
       loc%elts(next(key(i))) = loc0(i)
       glo%elts(next(key(i))) = glo0(i)
       next(key(i)) = next(key(i)) + 1
    end do
  end subroutine counting_sort


  function get_halo_free_runs (d, pos, ibeg, iend) result (runs)
    ! Runs of Domain d and position pos from ibeg to iend that update_bdry (f, NONE) does not write (HALO RULES 8)
    integer, intent(in) :: d, pos, ibeg, iend
    type(Halo_Free_Runs), pointer :: runs

    integer :: hi, lo

    if (allocated(halo_free)) then
       if (size(halo_free,2) /= size(grid)) deallocate(halo_free)
    end if
    if (.not. allocated(halo_free)) allocate(halo_free(AT_NODE:AT_EDGE,size(grid)))
    lo = max (level_start-1, ROOT_LEVEL)
    hi = level_end
    runs => halo_free(pos,d)
    if (runs%ibeg == ibeg .and. runs%iend == iend .and. runs%lo == lo .and. runs%hi == hi) return
    call build_halo_free_runs (d, pos, ibeg, iend, lo, hi, runs)
  end function get_halo_free_runs


  subroutine build_halo_free_runs (d, pos, ibeg, iend, lo, hi, runs)
    integer,              intent(in)    :: d, pos, ibeg, iend, lo, hi
    type(Halo_Free_Runs), intent(inout) :: runs

    integer :: i, id, k, level, n, src, width
    logical, allocatable :: keep(:)
    integer, allocatable :: first(:), last(:)

    call ensure_domain_pairs
    width = merge (EDGE, 1, pos == AT_EDGE)
    allocate (keep(ibeg:iend), first(iend-ibeg+1), last(iend-ibeg+1))
    keep = .true.
    ! Receive destinations at levels lo..hi: the exchange writes them
    do k = 1, domain_pairs%recv_loc%length ! the Domains that feed d (any rank)
       if (domain_pairs%recv_loc%elts(k) /= d) cycle
       src = domain_pairs%recv_glo%elts(k)
       do i = 1, grid(d)%unpk(pos,src)%length
          id = abs (grid(d)%unpk(pos,src)%elts(i)) + 1
          if (id < ibeg .or. id > iend) cycle
          level = grid(d)%level%elts((id-1)/width+1)
          if (level < lo .or. level > hi) cycle
          keep(id) = .false.
       end do
    end do
    ! A slot that an exchange reads (a send list: MPI packing or same-rank copy source) keeps its update
    do k = 1, domain_pairs%send_loc%length ! the Domains that d feeds (any rank)
       if (domain_pairs%send_loc%elts(k) /= d) cycle
       src = domain_pairs%send_glo%elts(k)
       do i = 1, grid(d)%pack(pos,src)%length
          id = grid(d)%pack(pos,src)%elts(i) + 1
          if (id >= ibeg .and. id <= iend) keep(id) = .true.
       end do
    end do
    n = 0
    do i = ibeg, iend
       if (.not. keep(i)) cycle
       if (n > 0) then
          if (last(n) == i-1) then
             last(n) = i
             cycle
          end if
       end if
       n = n + 1
       first(n) = i
       last(n)  = i
    end do
    runs%first = first(:n)
    runs%last  = last(:n)
    runs%ibeg = ibeg; runs%iend = iend; runs%lo = lo; runs%hi = hi
  end subroutine build_halo_free_runs


  function get_boundary_plan(first_level, last_level, asked) result(plan)
    ! The plan that sends rows asked of levels first_level .. last_level
    integer,         intent(in)  :: first_level, last_level
    type(Halo_Rows), intent(in)  :: asked
    type(Boundary_Plan), pointer :: plan

    type(Halo_Rows) :: rows

    ! The same slots are asked for in one way only: the start rows count only if some levels, not all, lie above level_start
    rows = Halo_Rows (minus_at (asked, last_level),  plus_at (asked, last_level), &
                      minus_at (asked, first_level), plus_at (asked, first_level))

    plan => boundary_plans
    do while (associated(plan))
       if (plan%first_level == first_level .and. plan%last_level == last_level .and. plan%start == level_start .and. &
           plan%rows%minus == rows%minus .and. plan%rows%start_minus == rows%start_minus .and. &
           plan%rows%plus  == rows%plus  .and. plan%rows%start_plus  == rows%start_plus) return
       plan => plan%next
    end do

    allocate(plan)
    plan%first_level = first_level
    plan%last_level = last_level
    plan%start = level_start
    plan%rows  = rows
    call compile_boundary_groups(first_level, last_level, rows, .true., plan%outgoing, plan%outgoing_count, plan%send_peers)
    call compile_boundary_groups(first_level, last_level, rows, .false., plan%incoming, plan%incoming_count, plan%recv_peers)
    call compile_local_copies(first_level, last_level, rows, plan%local)
    if (HALO_POISON_BUILD) call compile_unsent (first_level, last_level, rows, plan%unsent)
    plan%next => boundary_plans
    boundary_plans => plan
  end function get_boundary_plan


  subroutine compile_boundary_groups(first_level, last_level, rows, outgoing, groups, counts, peers)
    integer, intent(in) :: first_level, last_level
    type(Halo_Rows), intent(in) :: rows
    logical, intent(in) :: outgoing
    type(Boundary_Group), allocatable, intent(out) :: groups(:)
    integer, allocatable, intent(out) :: counts(:,:), peers(:)

    type(Boundary_Group), allocatable :: work(:)
    integer :: peer, k, remote, local, kind, used
    integer :: all_peers(n_process)

    ! The Domain pairs of the loops source x dest (outgoing: local x remote; incoming: remote x local) that have a
    ! non-empty list, in that order (domain_pairs)
    call ensure_domain_pairs
    allocate(work(max(1, merge(domain_pairs%send_loc%length, domain_pairs%recv_loc%length, outgoing))))
    allocate(counts(AT_NODE:AT_EDGE,n_process))
    counts = 0
    used = 0
    do peer = 1, n_process
       if (peer == rank+1) cycle
       associate (first => merge(domain_pairs%send_first(peer), domain_pairs%recv_first(peer), outgoing), &
                  after => merge(domain_pairs%send_first(peer+1), domain_pairs%recv_first(peer+1), outgoing))
       do k = first, after-1
             if (outgoing) then
                local  = domain_pairs%send_loc%elts(k)
                remote = domain_pairs%send_glo%elts(k)
             else
                local  = domain_pairs%recv_loc%elts(k)
                remote = domain_pairs%recv_glo%elts(k)
             end if
             do kind = AT_NODE, AT_EDGE
                if (outgoing) then
                   call filter_boundary_slots(grid(local)%pack(kind,remote), grid(local)%pack_rows(kind,remote), &
                                              grid(local)%level, kind, &
                                              first_level, last_level, rows, work(used+1)%slots(kind))
                else
                   call filter_boundary_slots(grid(local)%unpk(kind,remote), grid(local)%unpk_rows(kind,remote), &
                                              grid(local)%level, kind, &
                                              first_level, last_level, rows, work(used+1)%slots(kind))
                end if
             end do
             if (all(work(used+1)%slots%length == 0)) cycle
             used = used+1
             work(used)%peer = peer
             work(used)%domain = local
             do kind = AT_NODE, AT_EDGE
                work(used)%idx(kind)%length = work(used)%slots(kind)%length
                work(used)%idx(kind)%elts   = abs(work(used)%slots(kind)%elts(:work(used)%slots(kind)%length)) + 1
             end do
             if (.not. outgoing) work(used)%neg = work(used)%slots(AT_EDGE)%elts(:work(used)%slots(AT_EDGE)%length) < 0
             counts(:,peer) = counts(:,peer) + work(used)%slots%length
       end do
       end associate
    end do
    groups = work(:used)
    all_peers = [(peer, peer=1,n_process)]
    peers = pack(all_peers, any(counts > 0, dim=1))
  end subroutine compile_boundary_groups


  subroutine filter_boundary_slots(raw, codes, levels, kind, first_level, last_level, rows, filtered)
    ! The entries of list raw (row codes: codes) at levels first_level..last_level within rows (HALO RULES 12)
    type(Int_Array), intent(in) :: raw, codes, levels
    integer, intent(in) :: kind, first_level, last_level
    type(Halo_Rows), intent(in) :: rows
    type(Int_Array), intent(out) :: filtered
    integer :: i, level, width
    integer :: kept(raw%length)

    width = merge(EDGE, 1, kind == AT_EDGE)
    filtered%length = 0
    do i = 1, raw%length
       level = levels%elts(abs(raw%elts(i))/width+1)
       if (level < first_level .or. level > last_level) cycle
       if (.not. in_rows (codes%elts(i), rows, level)) cycle
       filtered%length = filtered%length+1
       kept(filtered%length) = raw%elts(i)
    end do
    filtered%elts = kept(:filtered%length)
  end subroutine filter_boundary_slots


  subroutine compile_local_copies(first_level, last_level, rows, copies)
    ! The same-rank copies of levels first_level..last_level: for each pair (src, dest) of Domains on this rank, in the
    ! order src then dest, the entries of src's pack list for dest whose destination slot (dest's unpk list for src) lies
    ! at those levels within rows (HALO RULES 12), in list order
    integer, intent(in) :: first_level, last_level
    type(Halo_Rows), intent(in) :: rows
    type(Local_Copy), allocatable, intent(out) :: copies(:)

    type(Local_Copy), allocatable :: work(:)
    integer :: dest, dest_glo, i, k, kind, level, n, src, src_glo, used, width
    integer, allocatable :: from(:), to(:)

    ! The same-rank pairs src x dest with a non-empty pack list, in that order (domain_pairs)
    call ensure_domain_pairs
    allocate(work(max(1, domain_pairs%send_first(rank+2) - domain_pairs%send_first(rank+1))))
    used = 0
    do k = domain_pairs%send_first(rank+1), domain_pairs%send_first(rank+2) - 1
       src  = domain_pairs%send_loc%elts(k)
       dest = domain_pairs%send_idx%elts(k)
       src_glo  = glo_id(rank+1, src)
       dest_glo = glo_id(rank+1, dest)
          do kind = AT_NODE, AT_EDGE
             width = merge(EDGE, 1, kind == AT_EDGE)
             associate(pk => grid(src)%pack(kind,dest_glo+1), up => grid(dest)%unpk(kind,src_glo+1), &
                  codes => grid(dest)%unpk_rows(kind,src_glo+1))
               allocate(from(pk%length), to(pk%length))
               n = 0
               do i = 1, pk%length
                  level = grid(dest)%level%elts(abs(up%elts(i))/width+1)
                  if (level < first_level .or. level > last_level) cycle
                  if (.not. in_rows (codes%elts(i), rows, level)) cycle
                  n = n+1
                  from(n) = pk%elts(i)
                  to(n)   = up%elts(i)
               end do
             end associate
             work(used+1)%from(kind)%length = n
             work(used+1)%from(kind)%elts   = from(:n)
             work(used+1)%to(kind)%length   = n
             work(used+1)%to(kind)%elts     = to(:n)
             deallocate(from, to)
          end do
          if (all(work(used+1)%to%length == 0)) cycle
          used = used+1
          work(used)%src  = src
          work(used)%dest = dest
    end do
    copies = work(:used)
  end subroutine compile_local_copies


  logical function in_rows (code, rows, l)
    ! True if a slot of level l and row_code code lies within rows
    integer,         intent(in) :: code, l
    type(Halo_Rows), intent(in) :: rows

    in_rows = mod (code, 4) <= minus_at (rows, l) .and. code/4 <= plus_at (rows, l)
    if (HALO_POISON_BUILD) in_rows = in_rows .and. within_test_rows (code)
  end function in_rows


  logical function within_test_rows (code)
    ! Halo poison build with WT_HALO_ROWS='m p': true if a slot of row_code code lies in rows -m .. +p. An exchange then sends
    ! fewer rows than the call asks for, a wrong depth on purpose, to show that the test finds it
    integer, intent(in) :: code

    integer, save     :: minus = -1, plus = 3
    character(len=16) :: val
    integer           :: st

    if (minus < 0) then
       minus = 3
       call get_environment_variable ('WT_HALO_ROWS', val, status = st)
       if (st == 0) read (val,*) minus, plus
    end if
    within_test_rows = mod (code, 4) <= minus .and. code/4 <= plus
  end function within_test_rows


  subroutine compile_unsent (first_level, last_level, rows, groups)
    ! Halo poison build: the fed halo slots at levels first_level..last_level that lie outside rows, for each pair of
    ! Domains (any rank)
    integer,                           intent(in)  :: first_level, last_level
    type(Halo_Rows),                   intent(in)  :: rows
    type(Boundary_Group), allocatable, intent(out) :: groups(:)

    integer :: i, k, kind, level, src

    call ensure_domain_pairs
    allocate (groups(domain_pairs%recv_loc%length))
    do k = 1, size (groups)
       groups(k)%domain = domain_pairs%recv_loc%elts(k)
       src              = domain_pairs%recv_glo%elts(k)
       do kind = AT_NODE, AT_EDGE
          call init (groups(k)%idx(kind), 0)
          associate (dom => grid(groups(k)%domain))
            do i = 1, dom%unpk(kind,src)%length
               level = dom%level%elts(abs (dom%unpk(kind,src)%elts(i))/merge (EDGE, 1, kind == AT_EDGE) + 1)
               if (level < first_level .or. level > last_level) cycle
               if (in_rows (dom%unpk_rows(kind,src)%elts(i), rows, level)) cycle
               call append (groups(k)%idx(kind), abs (dom%unpk(kind,src)%elts(i)) + 1)
            end do
          end associate
       end do
    end do
  end subroutine compile_unsent


  subroutine poison_unsent (fields)
    ! Halo poison build: write an invalid value (WT_HALO_POISON: nan, the default, or a number) at the fed halo slots of each
    ! field that its plan leaves out. Called before the plan's slots are written: a slot with two entries keeps the one sent
    type(Boundary_Field), intent(in) :: fields(:)

    logical, save     :: told = .false.
    character(len=16) :: val
    integer           :: f, g, i, kind, st
    real(dp)          :: bad

    call get_environment_variable ('WT_HALO_POISON', val, status = st)
    if (st /= 0 .or. val == 'nan') then
       bad = ieee_value (1.0_dp, ieee_quiet_nan)
    else
       read (val,*) bad
    end if
    if (rank == 0 .and. .not. told) write (6,'(a,es10.2)') 'HALO POISON build: halo slots not sent are set to ', bad
    told = .true.

    do f = 1, size (fields)
       kind = fields(f)%field%pos
       do g = 1, size (fields(f)%plan%unsent)
          associate (slots => fields(f)%plan%unsent(g))
            do i = 1, slots%idx(kind)%length
               fields(f)%field%data(slots%domain)%elts(slots%idx(kind)%elts(i)) = bad
            end do
          end associate
       end do
    end do
  end subroutine poison_unsent


  subroutine copy_local_cached(fields)
    ! Copies the halo slots of each field's plan between Domains on this rank, field by field, pair by pair in the plan's
    ! order (where two writes meet, the last one stands)
    type(Boundary_Field), intent(in) :: fields(:)

    integer :: f, g, i, id, kind, s, d

    do f = 1, size(fields)
       kind = fields(f)%field%pos
       associate (local => fields(f)%plan%local)
       do g = 1, size(local)
          s = local(g)%src
          d = local(g)%dest
          do i = 1, local(g)%to(kind)%length
             id = local(g)%to(kind)%elts(i)
             fields(f)%field%data(d)%elts(abs(id)+1) = fields(f)%field%data(s)%elts(local(g)%from(kind)%elts(i)+1)
             if (id < 0 .and. kind == AT_EDGE) &
                  fields(f)%field%data(d)%elts(abs(id)+1) = -fields(f)%field%data(d)%elts(abs(id)+1)
          end do
       end do
       end associate
    end do
  end subroutine copy_local_cached


  subroutine prepare_cached_boundary(fields)
    ! Sets the message lengths and offsets of every rank (zero for a rank that is no peer) and packs the send buffer. The
    ! message to a rank holds the fields in turn, and for each field the slots of the outgoing groups (Domain pairs) of its
    ! plan, in the plan's order
    type(Boundary_Field), intent(in) :: fields(:)

    integer :: f, group, i, kind, m, peer
    integer :: place(n_process) ! where the next slots for each rank go

    send_lengths = 0
    recv_lengths = 0
    do f = 1, size(fields)
       kind = fields(f)%field%pos
       associate (plan => fields(f)%plan)
         do i = 1, size(plan%send_peers)
            peer = plan%send_peers(i)
            send_lengths(peer) = send_lengths(peer) + plan%outgoing_count(kind,peer)
         end do
         do i = 1, size(plan%recv_peers)
            peer = plan%recv_peers(i)
            recv_lengths(peer) = recv_lengths(peer) + plan%incoming_count(kind,peer)
         end do
       end associate
    end do
    send_buf%length = 0
    recv_buf%length = 0
    do peer = 1, n_process
       send_offsets(peer) = send_buf%length
       recv_offsets(peer) = recv_buf%length
       send_buf%length = send_buf%length + send_lengths(peer)
       recv_buf%length = recv_buf%length + recv_lengths(peer)
    end do
    if (allocated(send_buf%elts)) then
       if (size(send_buf%elts) < send_buf%length) deallocate(send_buf%elts)
    end if
    if (.not. allocated(send_buf%elts)) allocate(send_buf%elts(send_buf%length))

    place = send_offsets(1:n_process)
    do f = 1, size(fields)
       kind = fields(f)%field%pos
       do group = 1, size(fields(f)%plan%outgoing)
          associate(g => fields(f)%plan%outgoing(group))
            m = g%slots(kind)%length
            if (m == 0) cycle
            call gather_slots(fields(f)%field%data(g%domain)%elts, g%idx(kind)%elts, &
                              send_buf%elts(place(g%peer)+1:place(g%peer)+m), m)
            place(g%peer) = place(g%peer) + m
          end associate
       end do
    end do
    if (any(place /= send_offsets(1:n_process) + send_lengths(1:n_process))) error stop 'cached boundary send count mismatch'
  end subroutine prepare_cached_boundary


  subroutine install_cached_boundary(fields)
    ! Unpacks the receive buffer (laid out as prepare_cached_boundary lays out the send buffer), field by field: within a
    ! field the groups, and the slots of a group, are written in the plan's order, so a slot written twice keeps the last value
    type(Boundary_Field), intent(in) :: fields(:)

    integer :: f, group, kind, m, n
    integer :: place(n_process)

    place = recv_offsets(1:n_process)
    do f = 1, size(fields)
       kind = fields(f)%field%pos
       do group = 1, size(fields(f)%plan%incoming)
          associate(g => fields(f)%plan%incoming(group))
            m = g%slots(kind)%length
            if (m == 0) cycle
            n = place(g%peer)
            if (kind == AT_EDGE) then
               call scatter_slots_signed(fields(f)%field%data(g%domain)%elts, g%idx(kind)%elts, g%neg, recv_buf%elts(n+1:n+m), m)
            else
               call scatter_slots(fields(f)%field%data(g%domain)%elts, g%idx(kind)%elts, recv_buf%elts(n+1:n+m), m)
            end if
            place(g%peer) = n + m
          end associate
       end do
    end do
    if (any(place /= recv_offsets(1:n_process) + recv_lengths(1:n_process))) error stop 'cached boundary receive count mismatch'
  end subroutine install_cached_boundary


  subroutine gather_slots(data, idx, buf, m)
    ! buf(i) = data(idx(i)): explicit shapes, so the loop is a plain gather
    integer,  intent(in)  :: m, idx(m)
    real(dp), intent(in)  :: data(*)
    real(dp), intent(out) :: buf(m)
    integer :: i

    do i = 1, m
       buf(i) = data(idx(i))
    end do
  end subroutine gather_slots


  subroutine scatter_slots(data, idx, buf, m)
    ! data(idx(i)) = buf(i), in order of i
    integer,  intent(in)    :: m, idx(m)
    real(dp), intent(inout) :: data(*)
    real(dp), intent(in)    :: buf(m)
    integer :: i

    do i = 1, m
       data(idx(i)) = buf(i)
    end do
  end subroutine scatter_slots


  subroutine scatter_slots_signed(data, idx, neg, buf, m)
    ! data(idx(i)) = -buf(i) where neg(i), else buf(i), in order of i (the sign is flipped exactly, as before)
    integer,  intent(in)    :: m, idx(m)
    logical,  intent(in)    :: neg(m)
    real(dp), intent(inout) :: data(*)
    real(dp), intent(in)    :: buf(m)
    integer :: i

    do i = 1, m
       data(idx(i)) = merge(-buf(i), buf(i), neg(i))
    end do
  end subroutine scatter_slots_signed


  subroutine post_boundary_exchange(tag)
    ! Size the receive buffer and post all receives, then all sends, in ascending rank order
    integer, intent(in) :: tag

    if (.not. allocated(recv_buf%elts)) then
       allocate(recv_buf%elts(recv_buf%length))
    else if (size(recv_buf%elts) < recv_buf%length) then
       deallocate(recv_buf%elts)
       allocate(recv_buf%elts(recv_buf%length))
    end if

    nreq = 0
    call post_boundary_requests(tag, .true.)
    call post_boundary_requests(tag, .false.)
  end subroutine post_boundary_exchange


  subroutine post_boundary_requests(tag, incoming)
    integer, intent(in) :: tag
    logical, intent(in) :: incoming
    integer :: peer, offset, length

    do peer = 1, n_process
       if (peer == rank+1) cycle
       if (incoming) then
          length = recv_lengths(peer)
          if (length == 0) cycle
          offset = recv_offsets(peer)
          nreq = nreq+1
          call MPI_Irecv(recv_buf%elts(offset+1:offset+length), length, MPI_DP, peer-1, tag, comm, req(nreq))
       else
          length = send_lengths(peer)
          if (length == 0) cycle
          offset = send_offsets(peer)
          nreq = nreq+1
          call MPI_Isend(send_buf%elts(offset+1:offset+length), length, MPI_DP, peer-1, tag, comm, req(nreq))
       end if
    end do
  end subroutine post_boundary_requests


  subroutine init_comm_mpi
    implicit none
    
    allocate (recv_lengths(n_process), recv_offsets(n_process))
    allocate (send_lengths(n_process), send_offsets(n_process))
    allocate (req(2*n_process))
    recv_lengths = 0
    recv_offsets = 0
    send_lengths = 0
    send_offsets = 0
    req = MPI_REQUEST_NULL
    
    call init_comm
    call comm_communication_mpi
  end subroutine init_comm_mpi


  subroutine write_load_conn (id)
    implicit none

    integer, intent(in) :: id

    integer, parameter :: fid = 599

    integer :: d, i, r, sz, n_tot, gid
    integer :: ierr, io_stat
    integer :: displs(n_process)
    integer :: rcounts(n_process)

    integer, allocatable :: gid_loc(:)
    integer, allocatable :: gid_glo(:)
    integer, allocatable :: load_loc(:)
    integer, allocatable :: load_glo(:)
    integer, allocatable :: load_recv(:)

    logical, allocatable :: domain_seen(:)

    character(len=255) :: filename
    character(len=256) :: io_msg

    ! Number of domains owned by this MPI rank.
    sz = size(grid)

    ! Gather number of domains contributed by each rank.
    call MPI_Gather (sz, 1, MPI_IN, &
         rcounts, 1, MPI_IN, 0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "write_load_conn: MPI_Gather failed"
    end if

    ! Construct local global-domain IDs and corresponding loads.
    allocate (gid_loc(sz), load_loc(sz))

    do d = 1, sz
       gid_loc(d)  = glo_id(rank+1,d)
       load_loc(d) = domain_load(grid(d))
    end do

    ! Construct receive layout on rank 0.
    if (rank == 0) then

       displs(1) = 0

       do r = 2, n_process
          displs(r) = displs(r-1) + rcounts(r-1)
       end do

       n_tot = sum(rcounts)

       if (n_tot /= N_GLO_DOMAIN) then
          write(*,'(A,I0,A,I0)') &
               "write_load_conn: expected ", N_GLO_DOMAIN, &
               " domains, received ", n_tot
          error stop
       end if

       allocate (gid_glo(n_tot))
       allocate (load_recv(n_tot))

    else

       ! These arguments are ignored by MPI_Gatherv on non-root ranks.
       displs  = 0
       rcounts = 0

       allocate (gid_glo(0))
       allocate (load_recv(0))

    end if

    ! Gather global domain IDs.
    call MPI_Gatherv ( &
         gid_loc, sz, MPI_IN, &
         gid_glo, rcounts, displs, MPI_IN, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "write_load_conn: MPI_Gatherv of domain IDs failed"
    end if

    ! Gather corresponding loads.
    call MPI_Gatherv ( &
         load_loc, sz, MPI_IN, &
         load_recv, rcounts, displs, MPI_IN, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "write_load_conn: MPI_Gatherv of loads failed"
    end if

    deallocate (gid_loc, load_loc)

    if (rank == 0) then

       allocate (load_glo(N_GLO_DOMAIN))
       allocate (domain_seen(N_GLO_DOMAIN))

       load_glo    = 0
       domain_seen = .false.

       ! Reconstruct load vector explicitly in global-domain order.
       do i = 1, n_tot

          gid = gid_glo(i)

          if (gid < 0 .or. gid >= N_GLO_DOMAIN) then
             write(*,'(A,I0)') &
                  "write_load_conn: invalid global domain ID ", gid
             error stop
          end if

          if (domain_seen(gid+1)) then
             write(*,'(A,I0)') &
                  "write_load_conn: duplicate global domain ID ", gid
             error stop
          end if

          load_glo(gid+1) = load_recv(i)
          domain_seen(gid+1) = .true.

       end do

       ! Check that every global domain occurred exactly once.
       if (.not. all(domain_seen)) then
          write(*,'(A)') &
               "write_load_conn: one or more global domains are missing"
          error stop
       end if

       write(filename, '(A,A,I4.4)') &
            trim(run_id), "_conn.", id

       open( &
            unit=fid, file=trim(filename), status="replace", &
            action="write", form="formatted", &
            iostat=io_stat, iomsg=io_msg)

       if (io_stat /= 0) then
          write(*,'(A)') &
               "write_load_conn: unable to open "//trim(filename)
          write(*,'(A)') trim(io_msg)
          error stop
       end if

       ! One load value per global domain, in global-domain order.
       do d = 1, N_GLO_DOMAIN

          write(fid, '(I10)', iostat=io_stat, iomsg=io_msg) &
               load_glo(d)

          if (io_stat /= 0) then
             write(*,'(A)') &
                  "write_load_conn: error writing "//trim(filename)
             write(*,'(A)') trim(io_msg)
             close(fid)
             error stop
          end if

       end do

       close(fid, iostat=io_stat, iomsg=io_msg)

       if (io_stat /= 0) then
          write(*,'(A)') &
               "write_load_conn: error closing "//trim(filename)
          write(*,'(A)') trim(io_msg)
          error stop
       end if

       deallocate (load_glo, domain_seen)

    end if

    deallocate (gid_glo, load_recv)

  end subroutine write_load_conn


  subroutine cal_load_balance (min_load, avg_load, max_load, rel_imbalance)
    ! Compute the minimum, average, and maximum processor loads,
    ! together with the maximum-to-average load ratio.
    implicit none

    integer,  intent(out) :: min_load, max_load
    real(dp), intent(out) :: avg_load, rel_imbalance

    call get_load_balance(min_load, avg_load, max_load)

    if (avg_load > 0.0_dp) then
       rel_imbalance = real(max_load, kind=dp)/avg_load
    else
       rel_imbalance = 1.0_dp
    end if
  end subroutine cal_load_balance


  subroutine get_load_balance (mini, avg, maxi)
    implicit none

    integer,  intent(out) :: mini, maxi
    real(dp), intent(out) :: avg

    integer :: d
    integer :: load, load_sum

    load = 0

    do d = 1, size(grid)
       load = load + domain_load(grid(d))
    end do

    call MPI_Allreduce (load, maxi,     1, MPI_IN, MPI_MAX, comm)
    call MPI_Allreduce (load, mini,     1, MPI_IN, MPI_MIN, comm)
    call MPI_Allreduce (load, load_sum, 1, MPI_IN, MPI_SUM, comm)

    avg = real (load_sum, kind=dp)/real(n_process, kind=dp)
  end subroutine get_load_balance


  subroutine write_level_mpi (routine, l, zlev, eval_pole, filename)
    implicit none

    procedure(sub8)              :: routine
    integer,          intent(in) :: l, zlev
    logical,          intent(in) :: eval_pole
    character(len=*), intent(in) :: filename

    integer, parameter :: funit = 300

    integer :: r
    integer :: io_stat
    character(len=256) :: io_msg

    do r = 1, n_process
       if (r == rank+1) then
          ! The first process replaces any existing file. Subsequent
          ! processes append their records after the preceding process
          ! has closed the file.
          if (r == 1) then
             open( &
                  unit=funit, file=trim(filename), &
                  form="unformatted", status="replace", action="write", &
                  iostat=io_stat, iomsg=io_msg)
          else
             open( &
                  unit=funit, file=trim(filename), &
                  form="unformatted", status="old", position="append", &
                  action="write", iostat=io_stat, iomsg=io_msg)
          end if

          if (io_stat /= 0) then
             write(*,'(A,I0,A)') &
                  "write_level_mpi: rank ", rank, &
                  " could not open "//trim(filename)
             write(*,'(A)') trim(io_msg)
             error stop
          end if

          if (eval_pole) then
             call apply_to_pole (routine, l, zlev, funit, .true.)
          end if

          call apply_onescale__int (routine, l, zlev, 0, 0, funit)

          close(funit, iostat=io_stat, iomsg=io_msg)

          if (io_stat /= 0) then
             write(*,'(A,I0,A)') &
                  "write_level_mpi: rank ", rank, &
                  " could not close "//trim(filename)
             write(*,'(A)') trim(io_msg)
             error stop
          end if
       end if

       ! Every rank reaches exactly one barrier for each value of r.
       ! This serializes access to the shared output file.
       call barrier
    end do
  end subroutine write_level_mpi


  subroutine init_comm_mpi_mod()
    implicit none

    call init(send_buf_i, 0)
    call init(recv_buf_i, 0)
    call init(send_buf,   0)
    call init(recv_buf,   0)
  end subroutine init_comm_mpi_mod


  subroutine comm_communication_mpi()
    implicit none

    call alltoall_dom(unpack_comm_struct, 4)
    call comm_communication()
    call recreate_send_patch_lists()
    call invalidate_boundary_plans
    call set_halo_fed ! the receive lists changed: mark again the halo slots that an exchange writes
  end subroutine comm_communication_mpi


  subroutine recreate_send_patch_lists()
    implicit none

    integer :: d, d_neigh
    integer :: i, k, l, n, p, r, s, typ

    do l = level_start, level_end
       do d = 1, size(grid)

          do r = 1, n_process
             grid(d)%src_patch(r,l)%length = 0
          end do

          do k = 1, grid(d)%lev(l)%length
             p = grid(d)%lev(l)%elts(k)

             do s = 1, N_BDRY
                n = grid(d)%patch%elts(p+1)%neigh(s)

                if (n >= 0) cycle

                n   = -n
                typ = grid(d)%bdry_patch%elts(n+1)%side

                if (typ < 1) cycle

                d_neigh = grid(d)%neigh(typ)

                select case (d_neigh)
                case (POLE)
                   do i = 1, 2
                      call handle_neigh( &
                           grid(d), grid(d)%neigh_over_pole(i))
                   end do

                case (NONE)
                   cycle

                case default
                   call handle_neigh(grid(d), d_neigh)
                end select
             end do
          end do
       end do
    end do

  contains

    subroutine handle_neigh (dom, d0)
      implicit none

      type(Domain), intent(inout) :: dom
      integer,      intent(in)    :: d0

      integer :: r0

      r0 = owner(d0+1) + 1

      if (r0 == rank+1) return

      if (dom%src_patch(r0,l)%length > 0) then
         if (dom%src_patch(r0,l)%elts( &
              dom%src_patch(r0,l)%length) == p) return
      end if

      call append(dom%src_patch(r0,l), p)
    end subroutine handle_neigh

  end subroutine recreate_send_patch_lists


  subroutine check_alltoall_lengths
    implicit none

    integer :: ierr
    integer :: test_recv_len(n_process)

    call MPI_Alltoall ( &
         send_lengths, 1, MPI_INTEGER, &
         test_recv_len, 1, MPI_INTEGER, &
         comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "check_alltoall_lengths: MPI_Alltoall failed"
    end if

    write(3000+rank,*) test_recv_len - recv_lengths
    close(3000+rank)

    call MPI_Barrier (comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "check_alltoall_lengths: MPI_Barrier failed"
    end if
  end subroutine check_alltoall_lengths


  subroutine alltoall_dom (unpack_rout, n_values)
    ! Sends each connection request (send_conn, n_values integers) to the Domain it names on another rank, where
    ! unpack_rout installs it. One record per Domain pair that has requests: the index of the destination Domain on its
    ! rank, the global id of the source Domain, the number of integers that follow, and the requests. A pair with none
    ! sends nothing, so a rank sends only to the ranks that own neighbours of its Domains. The records of a rank are in
    ! the order source Domain, destination Domain, and are installed in that order.
    implicit none

    procedure(unpack)     :: unpack_rout
    integer, intent(in)   :: n_values

    integer, parameter :: HEADER = 3

    integer :: d_dest, d_src
    integer :: dest, src
    integer :: i, i_end, k, n_record, r_dest, r_src
    integer, allocatable :: first(:), values(:)
    type(Int_Array)      :: loc, glo

    if (n_values /= 4) then
       error stop "alltoall_dom: unpack interface requires 4 integers"
    end if

    allocate(values(n_values))

    ! The pairs that have requests, by rank (domain_pairs is of no use here: the requests are what changes it)
    call init (loc, 0)
    call init (glo, 0)
    do d_src = 1, size(grid)
       do k = 1, grid(d_src)%partners%length
          dest = grid(d_src)%partners%elts(k)
          if (grid(d_src)%send_conn(dest)%length == 0) cycle
          call append (loc, d_src)
          call append (glo, dest)
       end do
    end do
    call sort_pairs_by_rank (loc, glo, first)

    send_buf_i%length = 0

    do r_dest = 1, n_process
       send_offsets(r_dest) = send_buf_i%length

       if (r_dest /= rank+1) then
          do k = first(r_dest), first(r_dest+1) - 1
             d_src = loc%elts(k)
             dest  = glo%elts(k)

             n_record = grid(d_src)%send_conn(dest)%length

             if (mod(n_record, n_values) /= 0) then
                error stop &
                     "alltoall_dom: send_conn length not divisible by record size"
             end if

             call append (send_buf_i, loc_id(dest)+1)
             call append (send_buf_i, glo_id(rank+1,d_src))
             call append (send_buf_i, n_record)

             do i = 1, n_record
                call append (send_buf_i, grid(d_src)%send_conn(dest)%elts(i))
             end do

             grid(d_src)%send_conn(dest)%length = 0
          end do
       end if

       send_lengths(r_dest) = send_buf_i%length - send_offsets(r_dest)
    end do

    call alltoall

    do r_src = 1, n_process
       i     = recv_offsets(r_src) + 1
       i_end = recv_offsets(r_src) + recv_lengths(r_src)

       do while (i <= i_end)
          if (i+HEADER-1 > i_end) then
             error stop "alltoall_dom: truncated record header"
          end if

          d_dest   = recv_buf_i%elts(i)
          src      = recv_buf_i%elts(i+1)
          n_record = recv_buf_i%elts(i+2)
          i = i + HEADER

          if (d_dest < 1 .or. d_dest > size(grid)) then
             error stop "alltoall_dom: invalid destination domain"
          end if

          if (src < 0 .or. src >= N_GLO_DOMAIN) then
             error stop "alltoall_dom: invalid source domain"
          end if

          if (n_record < 1 .or. mod(n_record, n_values) /= 0) then
             error stop &
                  "alltoall_dom: received length not a positive multiple of the record size"
          end if

          if (i+n_record-1 > i_end) then
             error stop "alltoall_dom: receive buffer truncated"
          end if

          do k = 1, n_record, n_values
             values = recv_buf_i%elts( &
                  i+k-1:i+k+n_values-2)

             call unpack_rout ( &
                  grid(d_dest), src, &
                  values(1), values(2), values(3), values(4))
          end do

          i = i + n_record
       end do
    end do

    deallocate (values)
  end subroutine alltoall_dom


  subroutine alltoall
    implicit none

    integer :: i

    call MPI_Alltoall ( &
         send_lengths, 1, MPI_IN, &
         recv_lengths, 1, MPI_IN, comm)

    recv_offsets(1) = 0

    do i = 2, n_process
       recv_offsets(i) = &
            recv_offsets(i-1) + recv_lengths(i-1)
    end do

    recv_buf_i%length = sum(recv_lengths)

    if (.not. allocated(recv_buf_i%elts)) then
       allocate(recv_buf_i%elts(recv_buf_i%length))

    else if (size(recv_buf_i%elts) < recv_buf_i%length) then
       deallocate(recv_buf_i%elts)
       allocate(recv_buf_i%elts(recv_buf_i%length))
    end if

    if (recv_buf_i%length > 0) recv_buf_i%elts = 0

    call MPI_Alltoallv ( &
         send_buf_i%elts, send_lengths, send_offsets, MPI_IN, &
         recv_buf_i%elts, recv_lengths, recv_offsets, MPI_IN, comm)
  end subroutine alltoall


  subroutine merge_halo_marks (mark_n, mark_e)
    ! Gives each node and edge the largest mark that any Domain holds at it: each Domain sends the marks of its fed
    ! halo slots to the slots' owners (HALO RULES 10). The reverse of a mask exchange, along the same lists: the halo
    ! slot unpk(:,own)%elts(i) of Domain hold is the copy of the interior slot pack(:,hold)%elts(i) of Domain own.
    ! Between Domains on other ranks in one collective, on this rank in place. Sent slots are halo slots and received
    ! ones interior slots, so no slot is both (rule 2) and the result does not depend on the order of the Domains.
    ! Only the owners' marks change; a halo slot keeps its own. Without mark_e, nodes only.
    implicit none
    type(Int_Array), intent(inout)           :: mark_n(:)
    type(Int_Array), intent(inout), optional :: mark_e(:)

    integer :: d_hold, d_own, hold, i, ierr, k, kk, own, r_hold, r_own
    logical :: edges

    edges = present (mark_e)

    ! The pairs of Domains are taken in the order owner, holder on both sides (domain_pairs)
    call ensure_domain_pairs

    send_buf_i%length = 0
    do r_own = 1, n_process
       send_offsets(r_own) = send_buf_i%length
       if (r_own /= rank+1) then
          do k = domain_pairs%recv_first(r_own), domain_pairs%recv_first(r_own+1) - 1
             d_hold = domain_pairs%recv_loc%elts(k)
             own    = domain_pairs%recv_glo%elts(k)
             do i = 1, grid(d_hold)%unpk(AT_NODE,own)%length
                call append (send_buf_i, mark_n(d_hold)%elts(abs (grid(d_hold)%unpk(AT_NODE,own)%elts(i))+1))
             end do
             if (edges) then
                do i = 1, grid(d_hold)%unpk(AT_EDGE,own)%length
                   call append (send_buf_i, mark_e(d_hold)%elts(abs (grid(d_hold)%unpk(AT_EDGE,own)%elts(i))+1))
                end do
             end if
          end do
       end if
       send_lengths(r_own) = send_buf_i%length - send_offsets(r_own)
    end do

    recv_buf_i%length = 0
    do r_hold = 1, n_process
       recv_offsets(r_hold) = recv_buf_i%length
       if (r_hold /= rank+1) then
          do k = domain_pairs%send_first(r_hold), domain_pairs%send_first(r_hold+1) - 1
             d_own = domain_pairs%send_loc%elts(k)
             hold  = domain_pairs%send_glo%elts(k)
             recv_buf_i%length = recv_buf_i%length + grid(d_own)%pack(AT_NODE,hold)%length
             if (edges) recv_buf_i%length = recv_buf_i%length + grid(d_own)%pack(AT_EDGE,hold)%length
          end do
       end if
       recv_lengths(r_hold) = recv_buf_i%length - recv_offsets(r_hold)
    end do

    if (.not. allocated (recv_buf_i%elts)) then
       allocate (recv_buf_i%elts(max (1, recv_buf_i%length)))
    else if (size (recv_buf_i%elts) < recv_buf_i%length) then
       deallocate (recv_buf_i%elts)
       allocate (recv_buf_i%elts(max (1, recv_buf_i%length)))
    end if

    call MPI_Alltoallv (send_buf_i%elts, send_lengths, send_offsets, MPI_IN, &
         recv_buf_i%elts, recv_lengths, recv_offsets, MPI_IN, comm, ierr)
    if (ierr /= MPI_SUCCESS) error stop "merge_halo_marks: MPI_Alltoallv failed"

    ! Domains on this rank
    do k = domain_pairs%send_first(rank+1), domain_pairs%send_first(rank+2) - 1
       d_own  = domain_pairs%send_loc%elts(k)
       d_hold = domain_pairs%send_idx%elts(k)
       own  = glo_id(rank+1,d_own)  + 1
       hold = glo_id(rank+1,d_hold) + 1
       do i = 1, grid(d_own)%pack(AT_NODE,hold)%length
          call keep_max (mark_n(d_own)%elts(abs (grid(d_own)%pack(AT_NODE,hold)%elts(i))+1), &
               mark_n(d_hold)%elts(abs (grid(d_hold)%unpk(AT_NODE,own)%elts(i))+1))
       end do
       if (.not. edges) cycle
       do i = 1, grid(d_own)%pack(AT_EDGE,hold)%length
          call keep_max (mark_e(d_own)%elts(abs (grid(d_own)%pack(AT_EDGE,hold)%elts(i))+1), &
               mark_e(d_hold)%elts(abs (grid(d_hold)%unpk(AT_EDGE,own)%elts(i))+1))
       end do
    end do

    ! Domains on other ranks, in the order they were sent
    kk = 0
    do r_hold = 1, n_process
       if (r_hold == rank+1) cycle
       do k = domain_pairs%send_first(r_hold), domain_pairs%send_first(r_hold+1) - 1
          d_own = domain_pairs%send_loc%elts(k)
          hold  = domain_pairs%send_glo%elts(k)
          do i = 1, grid(d_own)%pack(AT_NODE,hold)%length
             kk = kk + 1
             call keep_max (mark_n(d_own)%elts(abs (grid(d_own)%pack(AT_NODE,hold)%elts(i))+1), recv_buf_i%elts(kk))
          end do
          if (.not. edges) cycle
          do i = 1, grid(d_own)%pack(AT_EDGE,hold)%length
             kk = kk + 1
             call keep_max (mark_e(d_own)%elts(abs (grid(d_own)%pack(AT_EDGE,hold)%elts(i))+1), recv_buf_i%elts(kk))
          end do
       end do
    end do
    if (kk /= recv_buf_i%length) error stop "merge_halo_marks: receive buffer length mismatch"
  contains
    subroutine keep_max (m, received)
      integer, intent(inout) :: m
      integer, intent(in)    :: received

      m = max (m, received)
    end subroutine keep_max
  end subroutine merge_halo_marks


  subroutine sync_pole_masks
    ! Gives the pole slot of all five Domains, at every level, the largest node mask that any of them holds there
    ! (HALO RULES, rule 7).
    ! A mask routine that pushes marks from a node to its neighbours relies on the owner of each neighbour seeing the
    ! same source nodes in its own halo. The owner of a pole does not: over the pole its halo holds only the first
    ! ring of the two opposite Domains, so a mark that one of them pushes onto the pole from further out never
    ! reaches the owner, and the next mask exchange would replace it by the owner's smaller mask.
    ! Call it after such a pass (mask_second_neighbours). One reduction for both poles and all levels, made by every
    ! rank; the result does not depend on the Domain layout.
    implicit none

    integer :: m(2,min_level-1:max_level), m_glo(2,min_level-1:max_level)

    m = ZERO
    call pole_masks (.false.)
    call MPI_Allreduce (m, m_glo, size (m), MPI_IN, MPI_MAX, comm)
    call pole_masks (.true.)
  contains
    subroutine pole_masks (set)
      ! Collects (set false) or sets (set true) mask_n at the pole slot of every local corner patch at a pole
      logical, intent(in) :: set

      integer :: c, d, i, id, k, l, p
      integer :: offs(N_BDRY+1)
      integer :: dims(2,N_BDRY+1)

      do d = 1, size(grid)
         do c = SOUTHEAST, NORTHWEST, 2
            if (grid(d)%neigh(c) /= POLE) cycle
            k = c/2 - 2
            i = merge (PATCH_SIZE, 0, c == SOUTHEAST)

            p = 1
            do while (p > 0)
               call get_offs_Domain (grid(d), p, offs, dims)
               id = idx (i, PATCH_SIZE-i, offs, dims) + 1
               l  = grid(d)%patch%elts(p+1)%level

               if (set) then
                  grid(d)%mask_n%elts(id) = m_glo(k,l)
               else
                  m(k,l) = max (m(k,l), grid(d)%mask_n%elts(id))
               end if

               p = grid(d)%patch%elts(p+1)%children(c-4)
            end do
         end do
      end do
    end subroutine pole_masks
  end subroutine sync_pole_masks


  subroutine comm_masks_mpi (l, l_last, nodes_only)
    ! Communicates the node and edge masks of levels l .. l_last (level l alone if l_last is absent, every level if
    ! l = NONE) between Domains, on other ranks and on this rank, in one collective.
    ! An exchange reads only sent slots and writes only received ones, and no slot is both (HALO RULES 2 and 6 (c)).
    ! So one exchange of several levels gives the same masks as one exchange per level with no pass in between.
    ! With nodes_only the edge masks are left out (mask_mod exchange_marks).
    implicit none

    integer, intent(in)           :: l
    integer, intent(in), optional :: l_last
    logical, intent(in), optional :: nodes_only

    integer :: d_dest, d_src, dest, src
    integer :: i, id, k, kk, l_hi
    integer :: r_dest, r_src
    integer :: ierr
    logical :: edges

    l_hi = l
    if (present (l_last)) l_hi = l_last
    edges = .true.
    if (present (nodes_only)) edges = .not. nodes_only

    call ensure_domain_pairs ! the loops over Domain pairs visit the pairs with a non-empty list (domain_pairs)
    send_buf_i%length = 0

    ! Pack data for remote processes.
    do r_dest = 1, n_process
       send_offsets(r_dest) = send_buf_i%length

       if (r_dest /= rank+1) then
          do k = domain_pairs%send_first(r_dest), domain_pairs%send_first(r_dest+1) - 1 ! local x Domains of r_dest
                d_src = domain_pairs%send_loc%elts(k)
                dest  = domain_pairs%send_glo%elts(k)

                do i = 1, grid(d_src)%pack(AT_NODE,dest)%length
                   id = grid(d_src)%pack(AT_NODE,dest)%elts(i)

                   if (in_range (d_src, abs(id))) then

                      call append (send_buf_i, grid(d_src)%mask_n%elts(abs(id)+1))
                   end if
                end do

                if (.not. edges) cycle
                do i = 1, grid(d_src)%pack(AT_EDGE,dest)%length
                   id = grid(d_src)%pack(AT_EDGE,dest)%elts(i)

                   if (in_range (d_src, abs(id)/EDGE)) then

                      call append (send_buf_i, grid(d_src)%mask_e%elts(abs(id)+1))
                   end if
                end do
          end do
       end if

       send_lengths(r_dest) = send_buf_i%length - send_offsets(r_dest)
    end do

    ! Determine receive lengths and offsets.
    recv_buf_i%length = 0

    do r_src = 1, n_process
       recv_offsets(r_src) = recv_buf_i%length

       if (r_src /= rank+1) then
          do k = domain_pairs%recv_first(r_src), domain_pairs%recv_first(r_src+1) - 1 ! Domains of r_src x local
                src    = domain_pairs%recv_glo%elts(k)
                d_dest = domain_pairs%recv_loc%elts(k)
                do i = 1, grid(d_dest)%unpk(AT_NODE,src)%length
                   id = abs(grid(d_dest)%unpk(AT_NODE,src)%elts(i))

                   if (in_range (d_dest, id)) then
                      recv_buf_i%length = recv_buf_i%length + 1
                   end if
                end do

                if (.not. edges) cycle
                do i = 1, grid(d_dest)%unpk(AT_EDGE,src)%length
                   id = abs(grid(d_dest)%unpk(AT_EDGE,src)%elts(i))

                   if (in_range (d_dest, id/EDGE)) then
                      recv_buf_i%length = recv_buf_i%length + 1
                   end if
                end do
          end do
       end if

       recv_lengths(r_src) = &
            recv_buf_i%length - recv_offsets(r_src)
    end do

    ! Ensure the receive buffer is large enough.
    if (.not. allocated(recv_buf_i%elts)) then
       allocate (recv_buf_i%elts(max(1,recv_buf_i%length)))

    else if (size(recv_buf_i%elts) < recv_buf_i%length) then
       deallocate (recv_buf_i%elts)
       allocate (recv_buf_i%elts(max(1,recv_buf_i%length)))
    end if

    if (recv_buf_i%length > 0) then
       recv_buf_i%elts(1:recv_buf_i%length) = 0
    end if

    ! Optional diagnostic:
    ! call check_alltoall_lengths()

    call MPI_Alltoallv ( &
         send_buf_i%elts, send_lengths, send_offsets, MPI_IN, &
         recv_buf_i%elts, recv_lengths, recv_offsets, MPI_IN, &
         comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "comm_masks_mpi: MPI_Alltoallv failed"
    end if

    ! Communicate between domains owned by the same process.
    call comm_masks (l, l_hi, edges) ! Domains on this rank: the same levels as between ranks

    ! Unpack data received from remote processes.
    kk = 0

    do r_src = 1, n_process
       if (r_src == rank+1) cycle

       do k = domain_pairs%recv_first(r_src), domain_pairs%recv_first(r_src+1) - 1 ! Domains of r_src x local
             src    = domain_pairs%recv_glo%elts(k)
             d_dest = domain_pairs%recv_loc%elts(k)
             do i = 1, grid(d_dest)%unpk(AT_NODE,src)%length
                id = grid(d_dest)%unpk(AT_NODE,src)%elts(i)

                if (in_range (d_dest, abs(id))) then

                   kk = kk + 1

                   if (kk > recv_buf_i%length) then
                      error stop &
                           "comm_masks_mpi: node receive buffer overrun"
                   end if

                   grid(d_dest)%mask_n%elts(abs(id)+1) = &
                        recv_buf_i%elts(kk)
                end if
             end do

             if (.not. edges) cycle
             do i = 1, grid(d_dest)%unpk(AT_EDGE,src)%length
                id = grid(d_dest)%unpk(AT_EDGE,src)%elts(i)

                if (in_range (d_dest, abs(id)/EDGE)) then

                   kk = kk + 1

                   if (kk > recv_buf_i%length) then
                      error stop &
                           "comm_masks_mpi: edge receive buffer overrun"
                   end if

                   grid(d_dest)%mask_e%elts(abs(id)+1) = recv_buf_i%elts(kk)
                end if
             end do
       end do
    end do

    if (kk /= recv_buf_i%length) then
       error stop "comm_masks_mpi: receive buffer length mismatch"
    end if
  contains
    logical function in_range (d, id)
      ! True if the masks of node id of Domain d (or of its edges) are exchanged; the level is read only if needed
      integer, intent(in) :: d, id

      if (l == NONE) then
         in_range = .true.
      else
         in_range = grid(d)%level%elts(id+1) >= l .and. grid(d)%level%elts(id+1) <= l_hi
      end if
    end function in_range
  end subroutine comm_masks_mpi


  subroutine deadlock_test (flag)
    implicit none
    integer, intent(in) :: flag

    logical  :: all_done
    real(dp) :: now, t_start
    real(dp), parameter :: timeout_time = 100.0_dp  ! seconds

    ! Nothing to wait for
    if (nreq <= 0) return

    t_start = MPI_Wtime ()

    do
       call MPI_Testall (nreq, req(1:nreq), all_done, MPI_STATUSES_IGNORE)
       if (all_done) exit

       now = MPI_Wtime ()
       if ((now - t_start) >= timeout_time) then
          write (6,'(a,i0,a,i0)') &
               "ERROR: boundary update deadlocked at call ", flag, &
               " on rank ", rank
          call abort_run
       end if
    end do
  end subroutine deadlock_test


  subroutine update_bdry1_0 (field, l_start, l_end, flag_in, rows)
    implicit none

    type(Float_Field), intent(inout) :: field
    integer,           intent(in)    :: l_start, l_end
    integer, optional, intent(in)    :: flag_in
    type(Halo_Rows), optional, intent(in) :: rows

    integer :: flag

    flag = 9999
    if (present(flag_in)) flag = flag_in

    call update_bdry__start1 (field, l_start, l_end, rows)

    if (deadlock) call deadlock_test (flag)

    call update_bdry__finish1 (field, l_start, l_end)
  end subroutine update_bdry1_0


  subroutine update_bdry1_1 (field, l_start, l_end, flag_in, rows)
    implicit none

    type(Float_Field), intent(inout) :: field(:)
    integer,           intent(in)    :: l_start, l_end
    integer, optional, intent(in)    :: flag_in
    type(Halo_Rows), optional, intent(in) :: rows

    integer :: flag

    flag = 9999
    if (present(flag_in)) flag = flag_in

    call update_bdry__start1 (field, l_start, l_end, rows)

    if (deadlock) call deadlock_test (flag)

    call update_bdry__finish1 (field, l_start, l_end)
  end subroutine update_bdry1_1


  subroutine update_bdry1_2 (field, l_start, l_end, flag_in, rows)
    implicit none

    type(Float_Field), intent(inout) :: field(:,:)
    integer,           intent(in)    :: l_start, l_end
    integer, optional, intent(in)    :: flag_in
    type(Halo_Rows), optional, intent(in) :: rows(:)

    integer :: flag

    flag = 9999
    if (present(flag_in)) flag = flag_in

    call update_bdry__start1 (field, l_start, l_end, rows)

    if (deadlock) call deadlock_test(flag)

    call update_bdry__finish1 (field, l_start, l_end)
  end subroutine update_bdry1_2


  subroutine update_bdry_0 (field, l, flag_in, rows)
    implicit none

    type(Float_Field), intent(inout) :: field
    integer,           intent(in)    :: l
    integer, optional, intent(in)    :: flag_in
    type(Halo_Rows), optional, intent(in) :: rows

    integer :: flag

    if (present(flag_in)) then
       flag = flag_in
    else
       flag = 9999
    end if

    call update_bdry__start (field, l, rows)
    if (deadlock) call deadlock_test(flag)
    call update_bdry__finish( field, l)
  end subroutine update_bdry_0


  subroutine update_bdry_1 (field, l, flag_in, rows)
    ! Update a rank-1 field array.
    implicit none

    type(Float_Field), intent(inout) :: field(:)
    integer,           intent(in)    :: l
    integer, optional, intent(in)    :: flag_in
    type(Halo_Rows), optional, intent(in) :: rows

    integer :: flag

    if (present(flag_in)) then
       flag = flag_in
    else
       flag = 9999
    end if

    call update_bdry__start (field, l, rows)
    if (deadlock) call deadlock_test (flag)
    call update_bdry__finish (field, l)
  end subroutine update_bdry_1


  subroutine update_bdry_2 (field, l, flag_in, rows)
    ! Update a rank-2 field array.
    implicit none

    type(Float_Field), intent(inout) :: field(:,:)
    integer,           intent(in)    :: l
    integer, optional, intent(in)    :: flag_in
    type(Halo_Rows), optional, intent(in) :: rows(:)

    integer :: flag

    if (present(flag_in)) then
       flag = flag_in
    else
       flag = 9999
    end if

    call update_bdry__start (field, l, rows)
    if (deadlock) call deadlock_test(flag)
    call update_bdry__finish (field, l)
  end subroutine update_bdry_2


  subroutine update_bdry__start_0(field, l, rows)
    implicit none

    type(Float_Field), intent(inout) :: field
    integer,           intent(in)    :: l
    type(Halo_Rows), optional, intent(in) :: rows

    if (l == NONE) then
       call update_bdry__start1(field, max (level_start-1, ROOT_LEVEL), level_end, rows)
    else
       call update_bdry__start1(field, l, l, rows)
    end if
  end subroutine update_bdry__start_0


  subroutine update_bdry__start_1 (field, l, rows)
    implicit none

    type(Float_Field), intent(inout) :: field(:)
    integer,           intent(in)    :: l
    type(Halo_Rows), optional, intent(in) :: rows

    if (l == NONE) then
       call update_bdry__start1 (field, max (level_start-1, ROOT_LEVEL), level_end, rows)
    else
       call update_bdry__start1 (field, l, l, rows)
    end if
  end subroutine update_bdry__start_1


  subroutine update_bdry__start_2 (field, l, rows)
    implicit none

    type(Float_Field), intent(inout) :: field(:,:)
    integer,           intent(in)    :: l
    type(Halo_Rows), optional, intent(in) :: rows(:)

    if (l == NONE) then
       call update_bdry__start1 (field, max (level_start-1, ROOT_LEVEL), level_end, rows)
    else
       call update_bdry__start1 (field, l, l, rows)
    end if
  end subroutine update_bdry__start_2


  subroutine update_bdry__start1_0( field, l_start, l_end, rows)
    implicit none

    type(Float_Field), intent(inout), target :: field
    integer,           intent(in)            :: l_start, l_end
    type(Halo_Rows), optional, intent(in) :: rows

    type(Boundary_Field) :: fields(1)

    fields(1)%field => field
    fields(1)%place = 1
    if (present (rows)) fields(1)%rows = rows
    call start_exchange (fields, l_start, l_end, TAG_BDRY_S)
  end subroutine update_bdry__start1_0


  subroutine update_bdry__start1_1 (field, l_start, l_end, rows)
    implicit none

    type(Float_Field), intent(inout), target :: field(:)
    integer,           intent(in)            :: l_start, l_end
    type(Halo_Rows), optional, intent(in) :: rows

    type(Boundary_Field) :: fields(size(field))

    call list_fields_1 (field, fields, rows)
    call start_exchange (fields, l_start, l_end, TAG_BDRY_V)
  end subroutine update_bdry__start1_1


  subroutine update_bdry__start1_2 (field, l_start, l_end, rows)
    implicit none

    type(Float_Field), intent(inout), target :: field(:,:)
    integer,           intent(in)            :: l_start, l_end
    type(Halo_Rows), optional, intent(in) :: rows(:)

    type(Boundary_Field) :: fields(size(field))

    call list_fields_2 (field, fields, rows)
    call start_exchange (fields, l_start, l_end, TAG_BDRY_A)
  end subroutine update_bdry__start1_2


  subroutine list_fields_1 (field, fields, rows)
    type(Float_Field),         intent(inout), target :: field(:)
    type(Boundary_Field),      intent(out)           :: fields(:)
    type(Halo_Rows), optional, intent(in)            :: rows
    integer :: a

    do a = 1, size(field)
       fields(a)%field => field(a)
       fields(a)%place = a
       if (present (rows)) fields(a)%rows = rows
    end do
  end subroutine list_fields_1


  subroutine list_fields_2 (field, fields, rows)
    ! rows: one for each value of the first index (the variable), or one for all
    type(Float_Field),         intent(inout), target :: field(:,:)
    type(Boundary_Field),      intent(out)           :: fields(:)
    type(Halo_Rows), optional, intent(in)            :: rows(:)
    integer :: a, b, i

    if (present (rows)) then
       if (size (rows) /= 1 .and. size (rows) /= size (field,1)) error stop "update_bdry: rows does not fit the field array"
    end if
    do b = 1, size(field,2)
       do a = 1, size(field,1)
          i = (b-1)*size(field,1) + a
          fields(i)%field => field(a,b)
          fields(i)%place = i
          if (present (rows)) fields(i)%rows = rows(min (a, size (rows)))
       end do
    end do
  end subroutine list_fields_2


  subroutine select_stale (fields, l_start, l_end, n)
    ! Keeps in fields(1:n), in order, the fields with a stale level in l_start .. l_end, each with the plan of its stale
    ! levels and the rows asked for (HALO RULES 13). If some of those levels are current in other rows, the plan sends the
    ! larger number of rows on each side, so that two readers of different rows do not make each other exchange again
    type(Boundary_Field), intent(inout) :: fields(:)
    integer,              intent(in)    :: l_start, l_end
    integer,              intent(out)   :: n
    integer         :: f, first, l
    type(Halo_Rows) :: rows

    n = 0
    do f = 1, size(fields)
       associate (field => fields(f)%field)
         rows  = fields(f)%rows
         first = first_stale_level (field, rows, l_start, l_end)
         if (first > l_end) cycle
         if (marks_valid (field)) then
            do l = first, l_end
               if (l <= level_start) then
                  rows%start_minus = max (rows%start_minus, field%bdry_minus(l))
                  rows%start_plus  = max (rows%start_plus,  field%bdry_plus(l))
               else
                  rows%minus = max (rows%minus, field%bdry_minus(l))
                  rows%plus  = max (rows%plus,  field%bdry_plus(l))
               end if
            end do
         end if
       end associate
       n = n + 1
       if (n < f) fields(n) = fields(f)
       fields(n)%plan => get_boundary_plan (first, l_end, rows)
    end do
  end subroutine select_stale


  subroutine start_exchange (fields, l_start, l_end, tag)
    ! Sends the stale levels of l_start .. l_end of the fields, all in one message per pair of ranks, and copies them
    ! between the Domains on this rank
    type(Boundary_Field), intent(inout) :: fields(:)
    integer,              intent(in)    :: l_start, l_end, tag
    integer :: f, n

    open_size = size (fields)
    call select_stale (fields, l_start, l_end, n)
    open_exchange = fields(1:n)
    if (n == 0) return

    do f = 1, n
       fields(f)%field%bdry_tag = tag
    end do
    if (HALO_POISON_BUILD) call poison_unsent (fields(1:n))
    call prepare_cached_boundary (fields(1:n))
    call post_boundary_exchange (tag)
    call copy_local_cached (fields(1:n))
  end subroutine start_exchange


  subroutine finish_exchange (fields, l_start, l_end)
    ! Receives what start_exchange sent for the same fields and levels
    type(Boundary_Field), intent(inout) :: fields(:)
    integer,              intent(in)    :: l_start, l_end
    integer :: f, n

    if (open_size /= size (fields)) error stop "update_bdry__finish: not the fields of the start"
    n = size (open_exchange)
    if (n == 0) return

    do f = 1, n ! open_exchange(f)%place >= f
       fields(f)%field => fields(open_exchange(f)%place)%field
       fields(f)%plan  => open_exchange(f)%plan
       if (fields(f)%field%bdry_tag == -1) error stop "update_bdry__finish: finish without matching start"
    end do

    if (nreq > 0) call MPI_Waitall (nreq, req(1:nreq), MPI_STATUSES_IGNORE)
    call install_cached_boundary (fields(1:n))

    ! The rows sent are current now, unless the field was written and the range leaves out some levels (HALO RULES 3)
    do f = 1, n
       associate (field => fields(f)%field, plan => fields(f)%plan)
         if (marks_valid (field) .or. (l_start <= max (level_start-1, ROOT_LEVEL) .and. l_end >= level_end)) &
              call set_halo_marks (field, plan%rows, plan%first_level, plan%last_level)
         field%bdry_tag = -1
       end associate
    end do
    nreq = 0
  end subroutine finish_exchange


  subroutine add_halo (field, l, rows, unsigned)
    ! The transpose of the exchange of level l for edge fields (HALO RULES 15): adds the value of each fed halo slot within rows
    ! to its owner's value, with the sign of the exchange, then sets the slot to zero. unsigned: without the sign, for fields
    ! that have no direction (weights, marks)
    implicit none
    type(Float_Field), intent(inout) :: field(:)
    integer,           intent(in)    :: l
    type(Halo_Rows),   intent(in)    :: rows
    logical, optional, intent(in)    :: unsigned

    integer                      :: f, g, i, id, m, n
    integer                      :: place(n_process)
    logical                      :: signed
    real(dp)                     :: val
    type(Boundary_Plan), pointer :: plan

    signed = .true.
    if (present (unsigned)) signed = .not. unsigned
    plan => get_boundary_plan (l, l, rows)

    ! The exchange's message lengths, with the senders and receivers exchanged
    send_lengths = size (field) * plan%incoming_count(AT_EDGE,:)
    recv_lengths = size (field) * plan%outgoing_count(AT_EDGE,:)
    send_buf%length = sum (send_lengths)
    recv_buf%length = sum (recv_lengths)
    send_offsets(1) = 0
    recv_offsets(1) = 0
    do i = 2, n_process
       send_offsets(i) = send_offsets(i-1) + send_lengths(i-1)
       recv_offsets(i) = recv_offsets(i-1) + recv_lengths(i-1)
    end do
    if (allocated (send_buf%elts)) then
       if (size (send_buf%elts) < send_buf%length) deallocate (send_buf%elts)
    end if
    if (.not. allocated (send_buf%elts)) allocate (send_buf%elts(send_buf%length))

    ! A slot that is listed twice is sent once: it is zero the second time
    place = send_offsets(1:n_process)
    do f = 1, size (field)
       do g = 1, size (plan%incoming)
          associate (h => plan%incoming(g))
            m = h%slots(AT_EDGE)%length
            if (m == 0) cycle
            n = place(h%peer)
            associate (x => field(f)%data(h%domain)%elts, slot => h%idx(AT_EDGE)%elts)
              do i = 1, m
                 send_buf%elts(n+i) = merge (-x(slot(i)), x(slot(i)), signed .and. h%neg(i))
                 x(slot(i)) = 0.0_dp
              end do
            end associate
            place(h%peer) = n + m
          end associate
       end do
    end do
    call post_boundary_exchange (TAG_ADD_HALO)

    do f = 1, size (field)
       do g = 1, size (plan%local)
          associate (h => plan%local(g))
            do i = 1, h%to(AT_EDGE)%length
               id  = h%to(AT_EDGE)%elts(i)
               val = field(f)%data(h%dest)%elts(abs (id)+1)
               field(f)%data(h%dest)%elts(abs (id)+1) = 0.0_dp
               if (signed .and. id < 0) val = - val
               associate (own => field(f)%data(h%src)%elts(h%from(AT_EDGE)%elts(i)+1))
                 own = own + val
               end associate
            end do
          end associate
       end do
    end do

    if (nreq > 0) call MPI_Waitall (nreq, req(1:nreq), MPI_STATUSES_IGNORE)
    nreq = 0
    place = recv_offsets(1:n_process)
    do f = 1, size (field)
       do g = 1, size (plan%outgoing)
          associate (h => plan%outgoing(g))
            m = h%slots(AT_EDGE)%length
            if (m == 0) cycle
            n = place(h%peer)
            associate (x => field(f)%data(h%domain)%elts, slot => h%idx(AT_EDGE)%elts)
              do i = 1, m
                 x(slot(i)) = x(slot(i)) + recv_buf%elts(n+i)
              end do
            end associate
            place(h%peer) = n + m
          end associate
       end do
    end do
    field%bdry_uptodate = .false.
  end subroutine add_halo


  subroutine list_edge_exchange (ex, l, place, read)
    ! The exchange that feeds the halo edges of level l marked in read. place: the place of each edge of a Domain in the
    ! list of the rank's edges, 0 if it is not in the list. An edge that is fed must be in the list of its owner too
    implicit none
    type(Edge_Exchange), intent(out) :: ex
    integer,             intent(in)  :: l
    type(Int_Array),     intent(in)  :: place(:)
    logical,             intent(in)  :: read(:)

    integer                      :: at, g, i, n, n_recv, n_send, n_to
    logical                      :: open(size (read)) ! read, and not yet fed
    type(Boundary_Plan), pointer :: plan

    plan => get_boundary_plan (l, l, ALL_ROWS)
    allocate (ex%recv_count(n_process), ex%send_count(n_process), ex%recv(size (read)), ex%sgn(size (read)))
    open = read

    ! Ask for the edges: one number per slot of the exchange, in its order, back to the owners
    send_lengths = plan%incoming_count(AT_EDGE,:)
    recv_lengths = plan%outgoing_count(AT_EDGE,:)
    send_buf%length = sum (send_lengths)
    recv_buf%length = sum (recv_lengths)
    send_offsets(1) = 0
    recv_offsets(1) = 0
    do i = 2, n_process
       send_offsets(i) = send_offsets(i-1) + send_lengths(i-1)
       recv_offsets(i) = recv_offsets(i-1) + recv_lengths(i-1)
    end do
    if (allocated (send_buf%elts)) then
       if (size (send_buf%elts) < send_buf%length) deallocate (send_buf%elts)
    end if
    if (.not. allocated (send_buf%elts)) allocate (send_buf%elts(send_buf%length))

    ex%recv_count = 0
    n = 0
    n_recv = 0
    do g = 1, size (plan%incoming)
       associate (h => plan%incoming(g))
         do i = 1, h%slots(AT_EDGE)%length
            n = n + 1
            send_buf%elts(n) = 0.0_dp
            at = place(h%domain)%elts(h%idx(AT_EDGE)%elts(i))
            if (at == 0) cycle
            if (.not. open(at)) cycle
            open(at) = .false.
            send_buf%elts(n) = 1.0_dp
            n_recv = n_recv + 1
            ex%recv(n_recv) = at
            ex%sgn(n_recv)  = merge (-1.0_dp, 1.0_dp, h%neg(i))
            ex%recv_count(h%peer) = ex%recv_count(h%peer) + 1
         end do
       end associate
    end do
    call post_boundary_exchange (TAG_ADD_HALO)

    n = 0
    do g = 1, size (plan%local)
       n = n + plan%local(g)%to(AT_EDGE)%length
    end do
    allocate (ex%from(n), ex%to(n), ex%sgn_to(n))
    n_to = 0
    do g = 1, size (plan%local)
       associate (h => plan%local(g))
         do i = 1, h%to(AT_EDGE)%length
            at = place(h%dest)%elts(abs (h%to(AT_EDGE)%elts(i))+1)
            if (at == 0) cycle
            if (.not. open(at)) cycle
            open(at) = .false.
            n_to = n_to + 1
            ex%to(n_to)     = at
            ex%from(n_to)   = place(h%src)%elts(h%from(AT_EDGE)%elts(i)+1)
            ex%sgn_to(n_to) = merge (-1.0_dp, 1.0_dp, h%to(AT_EDGE)%elts(i) < 0)
         end do
       end associate
    end do

    if (nreq > 0) call MPI_Waitall (nreq, req(1:nreq), MPI_STATUSES_IGNORE)
    nreq = 0
    allocate (ex%send(recv_buf%length))
    ex%send_count = 0
    n = 0
    n_send = 0
    do g = 1, size (plan%outgoing)
       associate (h => plan%outgoing(g))
         do i = 1, h%slots(AT_EDGE)%length
            n = n + 1
            if (is_zero (recv_buf%elts(n))) cycle
            n_send = n_send + 1
            ex%send(n_send) = place(h%domain)%elts(h%idx(AT_EDGE)%elts(i))
            ex%send_count(h%peer) = ex%send_count(h%peer) + 1
         end do
       end associate
    end do
    ex%from   = ex%from(:n_to)
    ex%recv   = ex%recv(:n_recv)
    ex%send   = ex%send(:n_send)
    ex%sgn    = ex%sgn(:n_recv)
    ex%sgn_to = ex%sgn_to(:n_to)
    ex%to     = ex%to(:n_to)
    if (any (ex%send == 0) .or. any (ex%from == 0)) error stop 'list_edge_exchange: an edge is not in the list of its owner'
  end subroutine list_edge_exchange


  subroutine exchange_edges (ex, x)
    ! Gives the halo edges of ex the values of their owners. x(:,i): the values, one per layer, of edge i of the list
    implicit none
    type(Edge_Exchange), intent(in)    :: ex
    real(dp),            intent(inout) :: x(:,:)

    integer :: i

    call post_edges (size (x,1), ex%send, spread (1.0_dp, 1, size (ex%send)), ex%send_count, ex%recv_count, x)
    do i = 1, size (ex%to)
       x(:,ex%to(i)) = ex%sgn_to(i) * x(:,ex%from(i))
    end do
    if (nreq > 0) call MPI_Waitall (nreq, req(1:nreq), MPI_STATUSES_IGNORE)
    nreq = 0
    do i = 1, size (ex%recv)
       x(:,ex%recv(i)) = ex%sgn(i) * recv_layers(:,i)
    end do
  end subroutine exchange_edges


  subroutine add_edge_exchange (ex, x)
    ! The transpose of exchange_edges: adds the values of the halo edges to those of their owners, and sets them to zero
    implicit none
    type(Edge_Exchange), intent(in)    :: ex
    real(dp),            intent(inout) :: x(:,:)

    integer :: i

    call post_edges (size (x,1), ex%recv, ex%sgn, ex%recv_count, ex%send_count, x)
    do i = 1, size (ex%to)
       x(:,ex%from(i)) = x(:,ex%from(i)) + ex%sgn_to(i) * x(:,ex%to(i))
       x(:,ex%to(i))   = 0.0_dp
    end do
    do i = 1, size (ex%recv)
       x(:,ex%recv(i)) = 0.0_dp
    end do
    if (nreq > 0) call MPI_Waitall (nreq, req(1:nreq), MPI_STATUSES_IGNORE)
    nreq = 0
    do i = 1, size (ex%send)
       x(:,ex%send(i)) = x(:,ex%send(i)) + recv_layers(:,i)
    end do
  end subroutine add_edge_exchange


  subroutine post_edges (nz, list, sgn, n_out, n_in, x)
    ! Sends the values x of the edges of list times sgn, n_out(i) of them to rank i-1, and posts the receives of n_in(i)
    ! from it into recv_layers
    implicit none
    integer,  intent(in) :: nz, list(:), n_in(:), n_out(:)
    real(dp), intent(in) :: sgn(:), x(:,:)

    integer :: i, n_r, n_s

    n_r = max (1, sum (n_in))
    n_s = max (1, size (list))
    call fit_layers (recv_layers, n_r)
    call fit_layers (send_layers, n_s)
    do i = 1, size (list)
       send_layers(:,i) = sgn(i) * x(:,list(i))
    end do
    nreq = 0
    n_r  = 0
    do i = 1, n_process
       if (n_in(i) == 0) cycle
       nreq = nreq + 1
       call MPI_Irecv (recv_layers(1,n_r+1), nz * n_in(i), MPI_DP, i-1, TAG_EDGES, comm, req(nreq))
       n_r = n_r + n_in(i)
    end do
    n_s = 0
    do i = 1, n_process
       if (n_out(i) == 0) cycle
       nreq = nreq + 1
       call MPI_Isend (send_layers(1,n_s+1), nz * n_out(i), MPI_DP, i-1, TAG_EDGES, comm, req(nreq))
       n_s = n_s + n_out(i)
    end do
  contains
    subroutine fit_layers (buffer, n)
      real(dp), allocatable, intent(inout) :: buffer(:,:)
      integer,               intent(in)    :: n

      if (allocated (buffer)) then
         if (size (buffer,1) /= nz .or. size (buffer,2) < n) deallocate (buffer)
      end if
      if (.not. allocated (buffer)) allocate (buffer(nz,n))
    end subroutine fit_layers
  end subroutine post_edges


  subroutine update_bdry__finish_0(field, l)
    implicit none

    type(Float_Field), intent(inout) :: field
    integer,           intent(in)    :: l

    if (l == NONE) then
       call update_bdry__finish1 (field, max (level_start-1, ROOT_LEVEL), level_end)
    else
       call update_bdry__finish1 (field, l, l)
    end if
  end subroutine update_bdry__finish_0


  subroutine update_bdry__finish_1(field, l)
    ! Finish boundary updates for a rank-1 field array.
    implicit none

    type(Float_Field), intent(inout) :: field(:)
    integer,           intent(in)    :: l

    if (l == NONE) then
       call update_bdry__finish1 (field, max (level_start-1, ROOT_LEVEL), level_end)
    else
       call update_bdry__finish1 (field, l, l)
    end if
  end subroutine update_bdry__finish_1


  subroutine update_bdry__finish_2 (field, l)
    ! Finish boundary updates for a rank-2 field array.
    implicit none

    type(Float_Field), intent(inout) :: field(:,:)
    integer,           intent(in)    :: l

    if (l == NONE) then
       call update_bdry__finish1 (field, max (level_start-1, ROOT_LEVEL), level_end)
    else
       call update_bdry__finish1 (field, l, l)
    end if
  end subroutine update_bdry__finish_2


  subroutine update_bdry__finish1_0 (field, l_start, l_end)
    implicit none

    type(Float_Field), intent(inout), target :: field
    integer,           intent(in)            :: l_start, l_end

    type(Boundary_Field) :: fields(1)

    fields(1)%field => field
    call finish_exchange (fields, l_start, l_end)
  end subroutine update_bdry__finish1_0


  subroutine update_bdry__finish1_1 (field, l_start, l_end)
    ! Complete boundary communication for a rank-1 field array.
    implicit none

    type(Float_Field), intent(inout), target :: field(:)
    integer,           intent(in)            :: l_start, l_end

    type(Boundary_Field) :: fields(size(field))

    call list_fields_1 (field, fields)
    call finish_exchange (fields, l_start, l_end)
  end subroutine update_bdry__finish1_1


  subroutine update_bdry__finish1_2 (field, l_start, l_end)
    ! Complete boundary communication for a rank-2 field array.
    implicit none

    type(Float_Field), intent(inout), target :: field(:,:)
    integer,           intent(in)            :: l_start, l_end

    type(Boundary_Field) :: fields(size(field))

    call list_fields_2 (field, fields)
    call finish_exchange (fields, l_start, l_end)
  end subroutine update_bdry__finish1_2


  subroutine comm_nodes3_mpi(get, set)
    implicit none

    procedure(coord_get) :: get
    procedure(coord_set) :: set

    integer :: r_dest, r_src
    integer :: d_src, d_dest, dest, src
    integer :: id, i, k, m, ierr
    type(Coord) :: c

    call ensure_domain_pairs ! the loops over Domain pairs visit the pairs with a non-empty list (domain_pairs)
    send_buf%length = 0

    ! Pack data for remote processes.
    do r_dest = 1, n_process
       send_offsets(r_dest) = send_buf%length

       if (r_dest /= rank+1) then
          do m = domain_pairs%send_first(r_dest), domain_pairs%send_first(r_dest+1) - 1
             d_src = domain_pairs%send_loc%elts(m)
             dest  = domain_pairs%send_glo%elts(m)

             do i = 1, grid(d_src)%pack(AT_NODE,dest)%length
                id = grid(d_src)%pack(AT_NODE,dest)%elts(i)
                c  = get(grid(d_src), id)

                k = send_buf%length
                call extend(send_buf, 3, 0.0_dp)

                send_buf%elts(k+1:k+3) = [c%x, c%y, c%z]
             end do
          end do
       end if

       send_lengths(r_dest) = &
            send_buf%length - send_offsets(r_dest)
    end do

    ! Determine receive lengths and offsets.
    recv_buf%length = 0

    do r_src = 1, n_process
       recv_offsets(r_src) = recv_buf%length

       if (r_src /= rank+1) then
          do m = domain_pairs%recv_first(r_src), domain_pairs%recv_first(r_src+1) - 1
             src    = domain_pairs%recv_glo%elts(m)
             d_dest = domain_pairs%recv_loc%elts(m)
             recv_buf%length = recv_buf%length + &
                  3*grid(d_dest)%unpk(AT_NODE,src)%length
          end do
       end if

       recv_lengths(r_src) = &
            recv_buf%length - recv_offsets(r_src)
    end do

    if (.not. allocated(recv_buf%elts)) then
       allocate(recv_buf%elts(max(1,recv_buf%length)))

    else if (size(recv_buf%elts) < recv_buf%length) then
       deallocate(recv_buf%elts)
       allocate(recv_buf%elts(max(1,recv_buf%length)))
    end if

    if (recv_buf%length > 0) then
       recv_buf%elts(1:recv_buf%length) = 0.0_dp
    end if

    call MPI_Alltoallv( &
         send_buf%elts, send_lengths, send_offsets, MPI_DP, &
         recv_buf%elts, recv_lengths, recv_offsets, MPI_DP, &
         comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "comm_nodes3_mpi: MPI_Alltoallv failed"
    end if

    ! Communicate between domains on this MPI process.
    call comm_nodes3(get, set)

    ! Unpack remote data.
    k = 0

    do r_src = 1, n_process
       if (r_src == rank+1) cycle

       do m = domain_pairs%recv_first(r_src), domain_pairs%recv_first(r_src+1) - 1
          src    = domain_pairs%recv_glo%elts(m)
          d_dest = domain_pairs%recv_loc%elts(m)
          do i = 1, grid(d_dest)%unpk(AT_NODE,src)%length
             if (k+3 > recv_buf%length) then
                error stop "comm_nodes3_mpi: receive buffer overrun"
             end if

             id = grid(d_dest)%unpk(AT_NODE,src)%elts(i)

             c%x = recv_buf%elts(k+1)
             c%y = recv_buf%elts(k+2)
             c%z = recv_buf%elts(k+3)

             call set(grid(d_dest), id, c)

             k = k + 3
          end do
       end do
    end do

    if (k /= recv_buf%length) then
       error stop "comm_nodes3_mpi: receive buffer length mismatch"
    end if
  end subroutine comm_nodes3_mpi


  subroutine comm_nodes9_mpi (get, set)
    implicit none

    procedure(get9)    :: get
    procedure(set9)    :: set

    integer, parameter :: NVAL = 7

    real(dp) :: val(NVAL)

    integer :: r_dest, r_src
    integer :: d_src, d_dest, dest, src
    integer :: id, i, k, m, ierr

    call ensure_domain_pairs ! the loops over Domain pairs visit the pairs with a non-empty list (domain_pairs)
    send_buf%length = 0

    do r_dest = 1, n_process
       send_offsets(r_dest) = send_buf%length

       if (r_dest /= rank+1) then
          do m = domain_pairs%send_first(r_dest), domain_pairs%send_first(r_dest+1) - 1
             d_src = domain_pairs%send_loc%elts(m)
             dest  = domain_pairs%send_glo%elts(m)

             do i = 1, grid(d_src)%pack(AT_NODE,dest)%length
                id = grid(d_src)%pack(AT_NODE,dest)%elts(i)

                call get(grid(d_src), id, val)

                k = send_buf%length
                call extend(send_buf, NVAL, 0.0_dp)

                send_buf%elts(k+1:k+NVAL) = val
             end do
          end do
       end if

       send_lengths(r_dest) = &
            send_buf%length - send_offsets(r_dest)
    end do

    recv_buf%length = 0

    do r_src = 1, n_process
       recv_offsets(r_src) = recv_buf%length

       if (r_src /= rank+1) then
          do m = domain_pairs%recv_first(r_src), domain_pairs%recv_first(r_src+1) - 1
             src    = domain_pairs%recv_glo%elts(m)
             d_dest = domain_pairs%recv_loc%elts(m)
             recv_buf%length = recv_buf%length + &
                  NVAL*grid(d_dest)%unpk(AT_NODE,src)%length
          end do
       end if

       recv_lengths(r_src) = &
            recv_buf%length - recv_offsets(r_src)
    end do

    if (.not. allocated(recv_buf%elts)) then
       allocate(recv_buf%elts(max(1,recv_buf%length)))

    else if (size(recv_buf%elts) < recv_buf%length) then
       deallocate(recv_buf%elts)
       allocate(recv_buf%elts(max(1,recv_buf%length)))
    end if

    if (recv_buf%length > 0) then
       recv_buf%elts(1:recv_buf%length) = 0.0_dp
    end if

    call MPI_Alltoallv( &
         send_buf%elts, send_lengths, send_offsets, MPI_DP, &
         recv_buf%elts, recv_lengths, recv_offsets, MPI_DP, &
         comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       error stop "comm_nodes9_mpi: MPI_Alltoallv failed"
    end if

    call comm_nodes9(get, set)

    k = 0

    do r_src = 1, n_process
       if (r_src == rank+1) cycle

       do m = domain_pairs%recv_first(r_src), domain_pairs%recv_first(r_src+1) - 1
          src    = domain_pairs%recv_glo%elts(m)
          d_dest = domain_pairs%recv_loc%elts(m)
          do i = 1, grid(d_dest)%unpk(AT_NODE,src)%length
             if (k+NVAL > recv_buf%length) then
                error stop "comm_nodes9_mpi: receive buffer overrun"
             end if

             id = grid(d_dest)%unpk(AT_NODE,src)%elts(i)

             call set( &
                  grid(d_dest), id, &
                  recv_buf%elts(k+1:k+NVAL))

             k = k + NVAL
          end do
       end do
    end do

    if (k /= recv_buf%length) then
       error stop "comm_nodes9_mpi: receive buffer length mismatch"
    end if
  end subroutine comm_nodes9_mpi


  subroutine comm_patch_conn_mpi
    ! Announces the new patch connections (send_pa_all) to the Domains across the boundary on other ranks, then to those
    ! on this rank (comm_patch_conn), where they are appended to recv_pa. One pass over each Domain's connections; the
    ! records are then put in the order of the ranks they go to, keeping their order within a rank. The receiver keeps
    ! one list per source Domain, so each list gets its records in the order of send_pa_all.
    implicit none

    integer, parameter :: SEND_RECORD_SIZE = 6
    integer, parameter :: RECV_DATA_SIZE   = 4

    integer :: r_src, r_dest
    integer :: d_src, d_glo
    integer :: i, b, c, p, s, k, n
    integer :: rot, rot_shift
    integer :: d, ngh_pa, typ, l_par

    integer :: next(n_process), st(RECV_DATA_SIZE)
    integer, allocatable :: rec(:,:), to(:)
    logical :: is_pole

    n = 0
    do d_src = 1, size(grid)
       n = n + grid(d_src)%send_pa_all%length/4
    end do
    allocate (rec(SEND_RECORD_SIZE,n), to(n))

    n = 0
    do d_src = 1, size(grid)
       if (mod(grid(d_src)%send_pa_all%length, 4) /= 0) then
          error stop &
               "comm_patch_conn_mpi: send_pa_all has invalid length"
       end if

       do i = 1, grid(d_src)%send_pa_all%length, 4
          b = grid(d_src)%send_pa_all%elts(i)
          c = grid(d_src)%send_pa_all%elts(i+1)
          p = grid(d_src)%send_pa_all%elts(i+2)
          s = grid(d_src)%send_pa_all%elts(i+3)

          typ = grid(d_src)%bdry_patch%elts(b+1)%side

          if (typ < 1) cycle

          d_glo   = grid(d_src)%neigh(typ)
          is_pole = d_glo == POLE

          if (is_pole) then
             d_glo = grid(d_src)%neigh_over_pole(c+1)
             l_par = grid(d_src)%patch%elts(p+1)%level - 1

             if (grid(d_src)%neigh_pa_over_pole%length < &
                  2*l_par+c+1) then
                ngh_pa = 0
             else
                ngh_pa = grid(d_src)%neigh_pa_over_pole%elts( &
                     2*l_par+c+1)
             end if
          else
             ngh_pa = grid(d_src)%bdry_patch%elts(b+1)%neigh
          end if

          if (ngh_pa == 0) cycle
          if (d_glo < 0) cycle            ! no Domain there
          if (owner(d_glo+1) == rank) cycle ! comm_patch_conn

          rot = grid(d_src)%neigh_rot(typ)
          rot_shift = &
               (2*rot_direction(grid(d_src),typ)-1)*rot

          n = n + 1
          to(n) = owner(d_glo+1) + 1

          if (is_pole) then
             rec(:,n) = [loc_id(d_glo+1)+1, glo_id(rank+1,d_src), p, c, ngh_pa, s]
          else
             rec(:,n) = [loc_id(d_glo+1)+1, glo_id(rank+1,d_src), p, modulo(c+rot_shift,4), ngh_pa, &
                  modulo(s+rot_shift+2,4) + 4*(s/4)]
          end if
       end do
    end do

    ! The records by rank
    send_lengths = 0
    do i = 1, n
       send_lengths(to(i)) = send_lengths(to(i)) + SEND_RECORD_SIZE
    end do
    send_offsets(1) = 0
    do r_dest = 2, n_process
       send_offsets(r_dest) = send_offsets(r_dest-1) + send_lengths(r_dest-1)
    end do
    if (size(send_buf_i%elts) < SEND_RECORD_SIZE*n) then
       deallocate (send_buf_i%elts)
       allocate (send_buf_i%elts(SEND_RECORD_SIZE*n))
    end if
    send_buf_i%length = SEND_RECORD_SIZE*n
    next = send_offsets
    do i = 1, n
       send_buf_i%elts(next(to(i))+1:next(to(i))+SEND_RECORD_SIZE) = rec(:,i)
       next(to(i)) = next(to(i)) + SEND_RECORD_SIZE
    end do
    deallocate (rec, to)

    call alltoall

    call comm_patch_conn

    do r_src = 1, n_process
       if (r_src == rank+1) cycle

       if (mod(recv_lengths(r_src),SEND_RECORD_SIZE) /= 0) then
          error stop &
               "comm_patch_conn_mpi: invalid received record length"
       end if

       do k = recv_offsets(r_src)+1, &
            recv_offsets(r_src)+recv_lengths(r_src), &
            SEND_RECORD_SIZE

          if (k+SEND_RECORD_SIZE-1 > recv_buf_i%length) then
             error stop &
                  "comm_patch_conn_mpi: receive buffer overrun"
          end if

          d     = recv_buf_i%elts(k)
          d_src = recv_buf_i%elts(k+1) + 1
          st    = recv_buf_i%elts(k+2:k+5)

          if (d < 1 .or. d > size(grid)) then
             error stop &
                  "comm_patch_conn_mpi: invalid destination domain"
          end if

          if (d_src < 1 .or. d_src > N_GLO_DOMAIN) then
             error stop &
                  "comm_patch_conn_mpi: invalid source domain"
          end if

          call add_partner (grid(d), d_src)
          call append (grid(d)%recv_pa(d_src), st(1))
          call append (grid(d)%recv_pa(d_src), st(2))
          call append (grid(d)%recv_pa(d_src), st(3))
          call append (grid(d)%recv_pa(d_src), st(4))
       end do
    end do
  end subroutine comm_patch_conn_mpi


  function sync_max_int (val) result(value)
    implicit none
    integer, intent(in) :: val
    integer             :: value

    integer :: val_glo

    call MPI_Allreduce (val, val_glo, 1, MPI_IN, MPI_MAX, comm)
    value = val_glo
  end function sync_max_int


  function sync_min_int (val) result(value)
    implicit none
    integer, intent(in) :: val
    integer             :: value

    integer :: val_glo

    call MPI_Allreduce (val, val_glo, 1, MPI_IN, MPI_MIN, comm)
    value = val_glo
  end function sync_min_int


  function sync_max_real_0 (val) result(value)
    implicit none
    real(dp), intent(in) :: val
    real(dp)             :: value

    real(dp) :: val_glo

    call MPI_Allreduce (val, val_glo, 1, MPI_DP, MPI_MAX, comm)
    value = val_glo
  end function sync_max_real_0


  function sync_max_real_1 (val) result(value)
    implicit none
    real(dp), intent(in)  :: val(:)
    real(dp), allocatable :: value(:)

    integer                             :: n
    real(dp), dimension(:), allocatable :: val_glo

    n = size (val,1)
    allocate (value(n), val_glo(n))

    call MPI_Allreduce (val, val_glo, n, MPI_DP, MPI_MAX, comm)
    value = val_glo
  end function sync_max_real_1


  function sync_min_real_0 (val) result(value)
    implicit none
    real(dp), intent(in) :: val
    real(dp)             ::  value

    real(dp) :: val_glo

    call MPI_Allreduce (val, val_glo, 1, MPI_DP, MPI_MIN, comm)
    value = val_glo
  end function sync_min_real_0


  function sync_min_real_1 (val) result(value)
    implicit none

    real(dp), intent(in)  :: val(:)
    real(dp), allocatable :: value(:)

    integer                             :: n
    real(dp), dimension(:), allocatable :: val_glo

    n = size (val,1)
    allocate (value(n), val_glo(n))

    call MPI_Allreduce (val, val_glo, n, MPI_DP, MPI_MIN, comm)
    value = val_glo
  end function sync_min_real_1


  subroutine xsum_add (acc, x)
    ! Add x exactly to the accumulator acc (see XSUM_LIMBS)
    implicit none
    integer(8), dimension(0:XSUM_LIMBS), intent(inout) :: acc
    real(dp),                            intent(in)    :: x

    integer(8), parameter :: M32 = 4294967295_8 ! 2**32 - 1
    integer(8)            :: a0, a1, a2, b, m, t1, t2
    integer               :: eb, k, p, s

    b = transfer (x, 0_8)
    if (ibclr (b, 63) == 0_8) return ! +0 or -0

    eb = int (ibits (b, 52, 11)) ! biased exponent
    if (eb == 2047) then ! infinity or NaN
       acc(XSUM_LIMBS) = acc(XSUM_LIMBS) + 1
       return
    end if

    m = ibits (b, 0, 52)
    if (eb == 0) then ! subnormal: |x| = m * 2**-1074
       p = 0
    else              ! normal:    |x| = (2**52 + m) * 2**(eb-1075)
       m = ibset (m, 52)
       p = eb - 1
    end if

    ! |x| = m * 2**(32*k + s) units: add m * 2**s to limbs k, k+1 and k+2
    k = p / 32; s = mod (p, 32)
    t1 = ishft (iand (m, M32), s)  ! low 32 bits of m, shifted (< 2**63)
    t2 = ishft (ishft (m, -32), s) ! high 21 bits of m, shifted (< 2**52)
    a0 = iand (t1, M32)
    a1 = ishft (t1, -32) + iand (t2, M32)
    a2 = ishft (t2, -32)
    if (btest (b, 63)) then
       acc(k) = acc(k) - a0; acc(k+1) = acc(k+1) - a1; acc(k+2) = acc(k+2) - a2
    else
       acc(k) = acc(k) + a0; acc(k+1) = acc(k+1) + a1; acc(k+2) = acc(k+2) + a2
    end if
  end subroutine xsum_add


  real(dp) function xsum_global (acc)
    ! Exact sum of the accumulators acc of all ranks (see XSUM_LIMBS), converted to real in one fixed way, so that the
    ! result depends only on the exact sum. NaN if any term is not finite.
    implicit none
    integer(8), dimension(0:XSUM_LIMBS), intent(in) :: acc

    integer(8), dimension(0:XSUM_LIMBS) :: g

    call MPI_Allreduce (acc, g, XSUM_LIMBS+1, MPI_INTEGER8, MPI_SUM, comm)

    xsum_global = xsum_to_real (g)
  end function xsum_global


  subroutine xsum_global_n (n, acc, vals)
    ! xsum_global for the n accumulators acc(:,1:n) in one reduction: vals(j) is xsum_global (acc(:,j)), bit for bit
    ! (the limbs sum exactly, whatever the grouping)
    implicit none
    integer,                                intent(in)  :: n
    integer(8), dimension(0:XSUM_LIMBS, n), intent(in)  :: acc
    real(dp),   dimension(n),               intent(out) :: vals

    integer                                 :: j
    integer(8), dimension(:,:), allocatable :: g

    allocate (g(0:XSUM_LIMBS, n))
    call MPI_Allreduce (acc, g, (XSUM_LIMBS+1)*n, MPI_INTEGER8, MPI_SUM, comm)

    do j = 1, n
       vals(j) = xsum_to_real (g(:,j))
    end do
  end subroutine xsum_global_n


  real(dp) function xsum_to_real (g_in)
    ! The exact global sum g_in (summed limbs), converted to real in one fixed way. NaN if any term was not finite.
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    implicit none
    integer(8), dimension(0:XSUM_LIMBS), intent(in) :: g_in

    integer                             :: k
    integer(8)                          :: c
    integer(8), dimension(0:XSUM_LIMBS) :: g
    logical                             :: neg

    g = g_in

    if (g(XSUM_LIMBS) /= 0_8) then
       xsum_to_real = ieee_value (xsum_to_real, ieee_quiet_nan)
       return
    end if

    call normalize
    neg = g(XSUM_LIMBS-1) < 0_8
    if (neg) then ! convert the magnitude
       g(0:XSUM_LIMBS-1) = - g(0:XSUM_LIMBS-1)
       call normalize
    end if

    xsum_to_real = 0.0_dp
    do k = XSUM_LIMBS-1, 0, -1
       if (g(k) /= 0_8) xsum_to_real = xsum_to_real + scale (real (g(k), dp), 32*k - 1074)
    end do
    if (neg) xsum_to_real = - xsum_to_real
  contains
    subroutine normalize
      ! Carry so that limbs 0 to XSUM_LIMBS-2 lie in [0, 2**32): unique for a given sum, with the sign in the top limb
      do k = 0, XSUM_LIMBS-2
         c      = shifta (g(k), 32)
         g(k)   = g(k)   - ishft (c, 32)
         g(k+1) = g(k+1) + c
      end do
    end subroutine normalize
  end function xsum_to_real


  function sum_real_0 (val) result(value)
    implicit none
    real(dp), intent(in) :: val
    real(dp) :: value

    real(dp) :: val_glo

    call MPI_Allreduce (val, val_glo, 1, MPI_DP, MPI_SUM, comm)
    value = val_glo
  end function sum_real_0


  function sum_real_1 (val) result(value)
    implicit none
    real(dp), intent(in)  :: val(:)
    real(dp), allocatable :: value(:)

    integer                             :: n
    real(dp), dimension(:), allocatable :: val_glo

    n = size (val,1)
    allocate (value(n), val_glo(n))

    call MPI_Allreduce (val, val_glo, n, MPI_DP, MPI_SUM, comm)
    value = val_glo
  end function sum_real_1


  function sum_int_0 (val) result(value)
    implicit none
    integer, intent(in) :: val
    integer             :: value

    integer :: val_glo

    call MPI_Allreduce (val, val_glo, 1, MPI_IN, MPI_SUM, comm)
    value = val_glo
  end function sum_int_0


  function sum_int_1 (val) result(value)
    implicit none
    integer, intent(in)  :: val(:)
    integer, allocatable :: value(:)

    integer                            :: n
    integer, dimension(:), allocatable :: val_glo

    n = size (val,1)
    allocate (value(n), val_glo(n))

    call MPI_Allreduce (val, val_glo, n, MPI_IN, MPI_SUM, comm)
    value = val_glo
  end function sum_int_1


  subroutine start_timing
    implicit none
    times(1) = MPI_Wtime () 
  end subroutine start_timing


  subroutine stop_timing
    implicit none
    times(2) = MPI_Wtime ()  
  end subroutine stop_timing


  real(dp) function get_timing ()
    implicit none
    get_timing = times(2) - times(1)
  end function get_timing


  subroutine sync_array (arr, n)
    implicit none
    integer,  intent(in)    :: n
    real(dp), intent(inout) :: arr(n)

    real(dp), allocatable :: vloc(:), vmax(:)
    integer,  allocatable :: mloc(:), mmax(:)
    integer               :: i

    allocate (vloc(n), vmax(n), mloc(n), mmax(n))

    do i = 1, n
       if (.not. is_zero (arr(i) - sync_val)) then ! set by this task
          mloc(i) = 1
          vloc(i) = arr(i)
       else
          mloc(i) = 0
          vloc(i) = -huge(1.0_dp)   ! neutral element for MAX
       end if
    end do

    call MPI_Allreduce (mloc, mmax, n, MPI_IN, MPI_MAX, comm)
    call MPI_Allreduce (vloc, vmax, n, MPI_DP, MPI_MAX, comm)

    do i = 1, n
       if (mmax(i) == 1) then
          arr(i) = vmax(i)
       else
          arr(i) = sync_val
       end if
    end do

    deallocate (vloc, vmax, mloc, mmax)
  end subroutine sync_array


  subroutine gatherv_int(n_loc, n_glo, vec_loc, vec_glo)
    implicit none

    integer,              intent(in)  :: n_loc
    integer,              intent(out) :: n_glo(n_process)
    integer,              intent(in)  :: vec_loc(n_loc)
    integer, allocatable, intent(out) :: vec_glo(:)

    integer :: displs(n_process)
    integer :: n_tot

    call gather_int(n_loc, n_glo, displs)

    if (rank == 0) then
       n_tot = sum(n_glo)
    else
       n_tot = 0
    end if

    allocate(vec_glo(n_tot))

    call MPI_Gatherv( &
         vec_loc, n_loc,         MPI_IN, &
         vec_glo, n_glo, displs, MPI_IN, &
         0, comm)
  end subroutine gatherv_int


  subroutine gatherv_real4 (n_loc, n_glo, vec_loc, vec_glo)
    implicit none

    integer,              intent(in)  :: n_loc
    integer,              intent(out) :: n_glo(n_process)
    real(4),              intent(in)  :: vec_loc(n_loc)
    real(4), allocatable, intent(out) :: vec_glo(:)

    integer :: displs(n_process)
    integer :: n_tot

    call gather_int(n_loc, n_glo, displs)

    if (rank == 0) then
       n_tot = sum(n_glo)
    else
       n_tot = 0
    end if

    allocate(vec_glo(n_tot))

    call MPI_Gatherv( &
         vec_loc, n_loc,         MPI_SP, &
         vec_glo, n_glo, displs, MPI_SP, &
         0, comm)
  end subroutine gatherv_real4


  subroutine gatherv_real8 (n_loc, n_glo, vec_loc, vec_glo)
    implicit none

    integer,              intent(in)  :: n_loc
    integer,              intent(out) :: n_glo(n_process)
    real(dp),             intent(in)  :: vec_loc(n_loc)
    real(dp), allocatable, intent(out) :: vec_glo(:)

    integer :: displs(n_process)
    integer :: n_tot

    call gather_int(n_loc, n_glo, displs)

    if (rank == 0) then
       n_tot = sum(n_glo)
    else
       n_tot = 0
    end if

    allocate(vec_glo(n_tot))

    call MPI_Gatherv( &
         vec_loc, n_loc,         MPI_DP, &
         vec_glo, n_glo, displs, MPI_DP, &
         0, comm)
  end subroutine gatherv_real8


  subroutine gather_int(n_loc, n_glo, displs)
    implicit none

    integer, intent(in)  :: n_loc
    integer, intent(out) :: n_glo(n_process)
    integer, intent(out) :: displs(n_process)

    integer :: r

    ! Only rank 0 initially receives valid n_glo from MPI_Gather.
    call MPI_Gather(n_loc, 1, MPI_IN, n_glo, 1, MPI_IN, 0, comm)

    if (rank == 0) then
       displs(1) = 0

       do r = 2, n_process
          displs(r) = displs(r-1) + n_glo(r-1)
       end do
    end if

    ! Define both arrays on every rank.
    call MPI_Bcast(n_glo,  n_process, MPI_IN, 0, comm)
    call MPI_Bcast(displs, n_process, MPI_IN, 0, comm)
  end subroutine gather_int


end module comm_mpi_mod

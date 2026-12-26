module root_startup_mod
  ! Coarsest level of a computational-root layout (ROOT_LEVEL = MIN_LEVEL, N_GLO_DOMAIN Domains), made at start-up bit for
  ! bit as the legacy layout with the same MIN_LEVEL (ROOT_LEVEL = MIN_LEVEL-1, N_GLO_DOMAIN/4 Domains) makes it.
  !
  ! Each Domain of the computational-root layout is one MIN_LEVEL child of the root patch of a legacy Domain. The legacy
  ! layout builds its root patches (level MIN_LEVEL-1) from the coarse grid, exchanges their halos, computes their geometry
  ! and refines them to MIN_LEVEL; near the poles and pentagons the MIN_LEVEL values it gets this way are not those of the
  ! neighbouring interior. This module repeats that start-up on every rank, with the legacy routines, on scaffolds: Domain
  ! objects outside grid that hold the root patch (and its halo) of one legacy Domain.
  !
  ! Step 1 (build_scaffold_nodes): the node state of the root patch of every legacy Domain at each halo exchange of the
  ! legacy start-up (snapshots), from the icosahedral grid and then the coarse grid file:
  !    init_grid (assign_coord) -> exchange -> update_geom_check_grid (check_grid may move interior nodes) -> exchange
  !    [DATA_GRID: file -> exchange -> update_geom_check_grid -> exchange]
  ! The halo exchange is the legacy one: its slots and sources are those init_comm records for the legacy Domain
  ! (create_comm, create_comm_pole), and the values are copied in the order of the legacy exchange.
  ! Step 2 (replay_scaffold): the geometry of one legacy root patch, by the legacy kernels and ranges in the legacy order,
  ! from the snapshots (values the legacy start-up leaves where later passes do not write are kept).
  ! Step 3 (build_scaffolds, finish_scaffold): each legacy root patch refined to MIN_LEVEL as add_second_level does
  ! (refine_scaffold), then the MIN_LEVEL halo exchange of the overlap areas and hex_inv, emulated from what every legacy
  ! Domain sends (its border band, keep_refined) and area_post_comm.
  ! Step 4 (make_root_level, copy_root_part): the MIN_LEVEL root patches of this rank's Domains are copied into grid at
  ! four points of init_structures.
  ! Every rank holds the node state of every legacy Domain (a few arrays) and builds one full Domain object at a time.
  !
  ! In-run restarts: every checkpoint save calls restart, which calls init_structures and so make_root_level, and load
  ! balancing may then move Domains between ranks. The state of steps 1 and 3 (snap, hmap, last_snap, leg_areas, conn)
  ! and the sections of this rank's Domains (rsec1-4, rsec_id) are module state kept for the life of the process: not
  ! freed at a restart (deallocate_structures does not touch them) nor at finalize, but at exit, like the rest of the
  ! process. A Domain the rank already had keeps its sections; the legacy parents of the Domains new to the rank are
  ! refined and finished again from the kept state (finish_scaffold only reads it), as a rebuild would do. A launch,
  ! also one that resumes from a checkpoint, builds everything. Held between saves, per task: the kept state, about 2 MB
  ! at J5, 9 MB at J6, 21 MB at J7, 50 MB at J8 and 130 MB at J9, plus the sections of the rank's Domains, 43 KB
  ! (PATCH_SIZE 4) to 736 KB (PATCH_SIZE 32) per Domain.
  !
  ! XU_GRID is not supported: it is a global iteration (the build aborts).
  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL, MIN_LEVEL
  use shared_mod, only : BDRY_THICKNESS, Coord, DOMAIN_LEVEL, EDGE, N_BDRY, N_ICOSAH_LOZENGE, N_SUB_DOM_PER_DIM, PATCH_LEVEL, &
       TRIAG, LORT, UPLT, RT, DG, UP, NODE, AT_NODE, NONE, POLE, NORTH, EAST, SOUTH, WEST, NORTHEAST, SOUTHEAST, SOUTHWEST, &
       NORTHWEST, IJPLUS, IPLUSJMINUS, IJMINUS, IMINUSJPLUS, MATH_PI, ORIGIN, z_null, grid_type, theta_grid, radius, &
       optimize_grid, XU_GRID, DATA_GRID, TOLRNZ, N_GLO_DOMAIN, N_CHDRN
  use patch_mod,      only : PATCH_SIZE, init_Iu_Wgt, init_RF_Wgt
  use arch_mod,       only : abort_run, loc_id, owner, rank
  use dyn_arrays,     only : Int_Array, append, extend, init
  use domain_mod,     only : Domain, grid, add_bdry_patch_Domain, add_partner, add_patch_Domain, chd_offs, extend_fields, &
       get_offs_Domain, idx, idx__fast, is_penta, set_neigh_Domain, root_below_len, root_below_triarea
  use domain_ops_mod, only : apply_onescale_to_patch, apply_onescale_to_patch2, apply_to_penta_d
  use geom_mod,       only : mid_pt, project_on_sphere, sph2cart
  use init_mod,       only : assign_coord, ccentre, ccentre_penta, check_grid, coriolis, cpt_areas, cpt_triarea, lengths, &
       merged_triangle, midpt
  use comm_mod,       only : create_comm, create_comm_pole, rot_direction, ROW_CODES, update_comm
  use comm_mpi_mod,   only : sum_int
  use coarse_grid_mod, only : dom_id_from_HR_id, zrotate
  use refine_patch_mod, only : area_post_comm, connect_children, get_areas, refine_patch1, refine_patch2, set_areas
  use wavelet_mod,     only : Iu_Base_Wgt

  use coord_arithmetic_mod

  implicit none

  private
  public :: make_root_level, copy_root_part

  ! The legacy layout with the same MIN_LEVEL (meaningful only when ROOT_LEVEL == MIN_LEVEL)
  integer, parameter :: LEG_LEVEL = MIN_LEVEL - 1                        ! its ROOT_LEVEL
  integer, parameter :: LEG_DL    = max (DOMAIN_LEVEL - 1, 0)            ! its DOMAIN_LEVEL
  integer, parameter :: LEG_NPD   = max (N_SUB_DOM_PER_DIM, 2) / 2       ! its N_SUB_DOM_PER_DIM
  integer, parameter :: LEG_NSUB  = LEG_NPD**2                           ! its N_SUB_DOM
  integer, parameter :: LEG_NDOM  = N_ICOSAH_LOZENGE * LEG_NSUB          ! its N_GLO_DOMAIN

  ! Node storage of a legacy Domain after init_grid: placeholder node, boundary patches, root patch
  integer, parameter :: NSTORE = 1 + N_BDRY * BDRY_THICKNESS * PATCH_SIZE + PATCH_SIZE**2

  ! Node snapshots (after the exchanges of the legacy start-up)
  integer, parameter :: ICO_PRE = 1, ICO_POST = 2, FILE_PRE = 3, FILE_POST = 4, N_SNAP = 4
  real(dp), parameter :: YANGLE = 0.0_dp ! init_mod: rotation angle of pentagon about pole

  type(Coord),     allocatable :: snap(:,:,:) ! (NSTORE, 0:LEG_NDOM-1, N_SNAP)
  type(Int_Array), allocatable :: hmap(:)     ! (0:LEG_NDOM-1): halo slot, source Domain, source slot (node ids from 0)
  integer :: last_snap = 0

  ! After refinement (build_scaffolds), for every legacy Domain: the get_areas values its neighbours' MIN_LEVEL halo
  ! takes from it, which lie in the band of BDRY_THICKNESS nodes along its border (band_index) plus its pole slots,
  ! and the child-patch connections it receives (comm_patch_conn)
  integer, parameter :: N2    = 2*PATCH_SIZE                                    ! MIN_LEVEL nodes along a legacy Domain
  integer, parameter :: NBAND = 2*BDRY_THICKNESS*N2 + (N2 - 2*BDRY_THICKNESS) * 2*BDRY_THICKNESS
  real(dp),        allocatable :: leg_areas(:,:,:) ! (7, 0:NBAND+1, 0:LEG_NDOM-1): band, then pole slots SE and NW
  type(Int_Array), allocatable :: conn(:)         ! (0:LEG_NDOM-1): source, p_chd, c, ngh_pa, s

  ! Steps 1 and 3 have run in this process (build_scaffolds): their state is kept for the in-run restarts
  logical :: scaffolds_built = .false.

  ! Root-level values of this rank's Domains (make_root_level), copied into grid at four points of init_structures
  ! (copy_root_part), in four parts (root_sections: sections 1-4), by local Domain; rsec_id: the global id (from 0) of
  ! each. Kept until the next make_root_level of the process (in-run restart), which reuses those of the Domains the
  ! rank still has.
  real(dp), allocatable :: rsec1(:,:,:,:), rsec2(:,:,:,:), rsec3(:,:), rsec4(:,:,:,:)
  integer,  allocatable :: rsec_id(:)

  ! Values per root patch of the computational-root layout (sections 1, 3 and 4 of root_sections)
  integer, parameter :: ROOT_NREC = 18, ROOT_NG4 = 47
  integer, parameter :: ROOT_NBELOW = EDGE*(PATCH_SIZE/2+1)**2 + TRIAG*(PATCH_SIZE/2)**2

contains

  subroutine build_scaffold_nodes
    ! Step 1: node snapshots of the root patches of all legacy Domains
    implicit none
    integer :: d
    type(Domain), allocatable :: work ! (allocatable: a Domain is too large for the stack)
    type(Coord),  allocatable :: own(:,:)

    if (ROOT_LEVEL /= MIN_LEVEL) then
       if (rank == 0) write (0,'(a)') "build_scaffold_nodes: only for a computational-root layout ... aborting"
       call abort_run
    end if
    if (optimize_grid == XU_GRID) then
       if (rank == 0) write (0,'(a)') "A computational-root layout (ROOT_LEVEL = MIN_LEVEL) does not support optimize_grid &
            &= XU_GRID: its coarsest level is made as the legacy layout makes it, and the Xu smoothing of the legacy layout &
            &is a global iteration ... aborting"
       call abort_run
    end if

    allocate (snap(NSTORE,0:LEG_NDOM-1,N_SNAP), own(NSTORE,0:LEG_NDOM-1), hmap(0:LEG_NDOM-1), work)

    ! init_grid and init_comm of every legacy Domain: icosahedral nodes and halo exchange slots
    do d = 0, LEG_NDOM-1
       call setup_scaffold (work, d)
       call scaffold_halo_map (work, d)
       call scaffold_ico_coords (work, d)
       own(:,d) = work%node%elts(1:NSTORE)
    end do

    ! update_geom_check_grid on the icosahedral grid
    call exchange (own, snap(:,:,ICO_PRE))
    do d = 0, LEG_NDOM-1
       call setup_scaffold (work, d)
       call init_scaffold_geometry (work)
       work%node%elts(1:NSTORE) = snap(:,d,ICO_PRE)
       call geom_check_pass (work)
       own(:,d) = work%node%elts(1:NSTORE)
    end do
    call exchange (own, snap(:,:,ICO_POST))
    last_snap = ICO_POST

    if (optimize_grid == DATA_GRID) then
       ! read_optim_grid: interior nodes from the file, then update_geom_check_grid
       own = snap(:,:,ICO_POST)
       call read_scaffold_file (work, own)
       call exchange (own, snap(:,:,FILE_PRE))
       do d = 0, LEG_NDOM-1
          call setup_scaffold (work, d)
          call init_scaffold_geometry (work)
          work%node%elts(1:NSTORE) = snap(:,d,FILE_PRE)
          call geom_check_pass (work)
          own(:,d) = work%node%elts(1:NSTORE)
       end do
       call exchange (own, snap(:,:,FILE_POST))
       last_snap = FILE_POST
    end if
    deallocate (own, work)
  end subroutine build_scaffold_nodes


  subroutine replay_scaffold (dom, d_leg)
    ! Step 2: the root patch of legacy Domain d_leg and its geometry as the legacy start-up leaves them after
    ! precompute_geometry (init_structures)
    implicit none
    type(Domain), intent(out) :: dom
    integer,      intent(in)  :: d_leg

    call setup_scaffold (dom, d_leg)
    call init_scaffold_geometry (dom)

    ! update_geom_check_grid on the icosahedral grid (its node changes are those of the next snapshot)
    dom%node%elts(1:NSTORE) = snap(:,d_leg,ICO_PRE)
    call geom_check_pass (dom)

    if (last_snap == FILE_POST) then ! read_optim_grid
       dom%node%elts(1:NSTORE) = snap(:,d_leg,ICO_POST)
       call grid_error_pass (dom)
       dom%node%elts(1:NSTORE) = snap(:,d_leg,FILE_PRE)
       call geom_check_pass (dom)
       dom%node%elts(1:NSTORE) = snap(:,d_leg,FILE_POST)
       call grid_error_pass (dom)
    end if

    ! precompute_geometry
    dom%node%elts(1:NSTORE) = snap(:,d_leg,last_snap)
    call apply_onescale_to_patch2 (ccentre,     dom, 1, z_null, -2, 1)
    call ccentre_penta (dom, 1)
    call apply_onescale_to_patch2 (midpt,       dom, 1, z_null, -1, 2)
    call apply_onescale_to_patch2 (lengths,     dom, 1, z_null, -1, 2)
    call apply_onescale_to_patch2 (cpt_areas,   dom, 1, z_null, -1, 2)
    call apply_onescale_to_patch  (cpt_triarea, dom, 1, z_null, -1, 1)
    call apply_onescale_to_patch  (coriolis,    dom, 1, z_null, -1, 1)
    call merged_triangle (dom, 1)
  end subroutine replay_scaffold


  subroutine geom_check_pass (dom)
    ! update_geom_check_grid between its two exchanges, on one root patch
    implicit none
    type(Domain), intent(inout) :: dom

    call apply_onescale_to_patch2 (ccentre,    dom, 1, z_null, -2, 1)
    call ccentre_penta (dom, 1)
    call apply_onescale_to_patch2 (midpt,      dom, 1, z_null, -1, 2)
    call apply_onescale_to_patch2 (check_grid, dom, 1, z_null,  0, 0)
  end subroutine geom_check_pass


  subroutine grid_error_pass (dom)
    ! grid_error after its exchange, on one root patch (its error measure changes nothing)
    implicit none
    type(Domain), intent(inout) :: dom

    call apply_onescale_to_patch2 (ccentre, dom, 1, z_null, -(BDRY_THICKNESS-1), BDRY_THICKNESS-1)
    call apply_onescale_to_patch2 (midpt,   dom, 1, z_null, -(BDRY_THICKNESS-1), BDRY_THICKNESS-1)
  end subroutine grid_error_pass


  subroutine setup_scaffold (dom, d_leg)
    ! A legacy Domain as init_grid sets it up (root patch at LEG_LEVEL, boundary patches, connections, pentagons),
    ! without the field arrays (extend_fields) and with exchange lists for the legacy Domains only
    implicit none
    type(Domain), intent(out) :: dom
    integer,      intent(in)  :: d_leg

    integer :: b, i_, k, l, p, s

    call init (dom%patch, 1)
    call init (dom%bdry_patch, 1)
    call init (dom%node, 1)
    call init (dom%level, 1)
    allocate (dom%lev(LEG_LEVEL:MIN_LEVEL))
    do l = LEG_LEVEL, MIN_LEVEL
       call init (dom%lev(l), 0)
    end do
    do i_ = 1, LEG_NDOM
       call init (dom%send_conn(i_), 0)
       call init (dom%recv_pa(i_), 0)
       do k = 1, 2
          call init (dom%pack(k,i_), 0)
          call init (dom%unpk(k,i_), 0)
          call init (dom%pack_rows(k,i_), 0)
          call init (dom%unpk_rows(k,i_), 0)
       end do
    end do
    call init (dom%send_pa_all, 0)
    call init (dom%partners, 0)
    dom%pole_master = .false.
    dom%pole_owner  = -1
    dom%id          = -1

    extend_fields = .false.
    do s = 1, N_BDRY
       b = add_bdry_patch_Domain (dom, s)
    end do
    dom%penta = .false.
    p = add_patch_Domain (dom, LEG_LEVEL)
    extend_fields = .true.

    dom%patch%elts(p+1)%children = 0
    dom%offs_stored = .false.
    dom%patch%elts(p+1)%neigh    = [ ( i_ , i_ = -1, -N_BDRY, -1 ) ]

    if (dom%node%length /= NSTORE) error stop "setup_scaffold: node storage of the root patch is not NSTORE"

    call scaffold_penta (dom, d_leg)
    call scaffold_connections (dom, d_leg)
  end subroutine setup_scaffold


  subroutine init_scaffold_geometry (dom)
    ! init_geometry for one Domain
    implicit none
    type(Domain), intent(inout) :: dom

    call init (dom%ccentre,  dom%node%length * TRIAG)
    call init (dom%midpt,    dom%node%length * EDGE)
    call init (dom%areas,    dom%node%length        )
    call init (dom%pedlen,   dom%node%length * EDGE )
    call init (dom%len,      dom%node%length * EDGE )
    call init (dom%triarea,  dom%node%length * TRIAG)
    call init (dom%coriolis, dom%node%length * TRIAG)
  end subroutine init_scaffold_geometry


  subroutine scaffold_penta (dom, d_glo)
    ! set_penta of init_grid for legacy Domain d_glo
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: d_glo

    integer :: split

    split = modulo (d_glo, LEG_NSUB)
    if (split == 0)                  dom%penta(SOUTHWEST) = .true.
    if (split == LEG_NPD - 1)        dom%penta(SOUTHEAST) = .true.
    if (split == LEG_NSUB - LEG_NPD) dom%penta(NORTHWEST) = .true.
    if (split == LEG_NSUB - 1)       dom%penta(NORTHEAST) = .true.
  end subroutine scaffold_penta


  subroutine scaffold_connections (dom, d_glo)
    ! init_connections for legacy Domain d_glo (legacy numbering)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: d_glo

    integer :: first_pole_dom(2), neigh_over_pole(2)
    integer :: i, ii, j, jj, loz, ngb_loz, rot, s, split

    loz   = d_glo / LEG_NSUB
    split = modulo (d_glo, LEG_NSUB)
    i     = modulo (split, LEG_NPD) + 1
    j     = split / LEG_NPD + 1
    ii    = loz / 5 + 1
    jj    = modulo (loz, 5) + 1

    ! First Domain at each pole in the (global) loop order of init_connections, which owns the pole:
    ! 1 = NORTHWEST pole (ii = 2, jj = 1, i = 1, j = LEG_NPD), 2 = SOUTHEAST pole (ii = 1, jj = 1, i = LEG_NPD, j = 1)
    first_pole_dom(1) = LEG_NSUB * 5 + LEG_NPD * (LEG_NPD - 1)
    first_pole_dom(2) = LEG_NPD - 1

    dom%neigh = NONE

    neigh_over_pole = [ 5*ii - 5 + modulo (jj+1, 5), 5*ii - 5 + modulo (jj - 3, 5) ]

    if (ii-1 == 1 .and. i-1 == 0 .and. j-1 == LEG_NPD - 1) then
       dom%neigh(NORTHWEST)  = POLE
       dom%neigh_over_pole   = LEG_NSUB*neigh_over_pole + split
       dom%pole_master(2)    = d_glo == first_pole_dom(1)
       dom%pole_owner(2)     = first_pole_dom(1)
    else
       if (ii-1 == 0 .and. j-1 == 0 .and. i-1 == LEG_NPD - 1) then
          dom%neigh(SOUTHEAST) = POLE
          dom%neigh_over_pole  = LEG_NSUB*neigh_over_pole + split
          dom%pole_master(1)   = d_glo == first_pole_dom(2)
          dom%pole_owner(1)    = first_pole_dom(2)
       end if
    end if

    call init (dom%neigh_pa_over_pole, 2*LEG_LEVEL+2)

    dom%neigh_pa_over_pole%elts(2*LEG_LEVEL+1:2*LEG_LEVEL+2) = 1
    dom%neigh_rot = 0

    dom%neigh(NORTH) = LEG_NSUB*loz + LEG_NPD * j     + i-1
    dom%neigh(EAST)  = LEG_NSUB*loz + LEG_NPD * (j-1) + i-1 + 1
    dom%neigh(SOUTH) = LEG_NSUB*loz + LEG_NPD * (j-2) + i-1
    dom%neigh(WEST)  = LEG_NSUB*loz + LEG_NPD * (j-1) + i-1 - 1

    if (i < LEG_NPD) then
       if (j < LEG_NPD) dom%neigh(IJPLUS)      = LEG_NSUB * loz + LEG_NPD * j     + i-1 + 1
       if (j-1 > 0)     dom%neigh(IPLUSJMINUS) = LEG_NSUB * loz + LEG_NPD * (j-2) + i-1 + 1
    end if

    if (i-1 > 0) then
       if (j < LEG_NPD) dom%neigh(IMINUSJPLUS) = (LEG_NSUB * loz + LEG_NPD * j+i    -1) - 1
       if (j-1 > 0)     dom%neigh(IJMINUS)     = (LEG_NSUB * loz + LEG_NPD * (j-2)+i-1) - 1
    end if

    if (j == LEG_NPD) then
       rot = ii-1
       ngb_loz = LEG_NSUB * (5 + modulo(ii + jj - 2, 5))
       call set_neigh (NORTH, ngb_loz, i-1, 0, NORTH, rot)
       if (i < LEG_NPD) call set_neigh (IJPLUS,      ngb_loz, i,   0, NORTH, rot)
       if (i-1 > 0)     call set_neigh (IMINUSJPLUS, ngb_loz, i-2, 0, NORTH, rot)
    end if

    if (i == LEG_NPD) then
       rot = 1 - (ii-1)
       ngb_loz = LEG_NSUB * (0 + modulo(jj, 5))
       call set_neigh (EAST, ngb_loz, 0, j-1, EAST, rot)
       if (j < LEG_NPD) call set_neigh (IJPLUS,      ngb_loz, 0, j,   EAST, rot)
       if (j-1 > 0)     call set_neigh (IPLUSJMINUS, ngb_loz, 0, j-2, EAST, rot)
    end if

    if (j-1 == 0) then
       rot = 1 - (ii-1)
       ngb_loz = LEG_NSUB * (0 + modulo(ii + jj - 3, 5))
       call set_neigh (SOUTH, ngb_loz, i-1, LEG_NPD-1, SOUTH, rot)
       if (i < LEG_NPD) call set_neigh (IPLUSJMINUS, ngb_loz, i,   LEG_NPD-1, SOUTH, rot)
       if (i-1 > 0)     call set_neigh (IJMINUS,     ngb_loz, i-2, LEG_NPD-1, SOUTH, rot)
    end if

    if (i-1 == 0) then
       rot = ii-1
       ngb_loz = LEG_NSUB * (5 + modulo(jj - 2, 5))
       call set_neigh (WEST, ngb_loz, LEG_NPD-1, j-1, WEST, rot)
       if (j < LEG_NPD) call set_neigh (IMINUSJPLUS, ngb_loz, LEG_NPD-1, j,   WEST, rot)
       if (j-1 > 0)     call set_neigh (IJMINUS,     ngb_loz, LEG_NPD-1, j-2, WEST, rot)
    end if

    do s = 1, N_BDRY
       dom%bdry_patch%elts(s+1)%neigh = 1
    end do
  contains
    subroutine set_neigh (s, ngb_loz, i, j, s1, rot)
      ! set_dom_neigh and sub_dom_id of init_mod, legacy numbering
      integer, intent(in) :: s, ngb_loz, i, j, s1, rot
      integer :: ij(2)

      ij = [ i, j ]
      if (rot == 1) then
         ij(modulo (s1-1, 2) + 1) = LEG_NPD - 1 - ij(modulo (s1-1, 2) + 1)
         ij = [ij(2), ij(1)]
      end if
      call set_neigh_Domain (dom, s, ngb_loz + ij(2) * LEG_NPD + ij(1), rot)
    end subroutine set_neigh
  end subroutine scaffold_connections


  subroutine scaffold_halo_map (dom, d_glo)
    ! The node slots init_comm creates for the root patch of legacy Domain d_glo, and their sources, in the order of the
    ! legacy exchange (comm_nodes3: source Domains in increasing order, each in the order of its entries)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: d_glo

    integer :: e, i, j, k, n, pa, r, s, src
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    do s = 1, N_BDRY
       if (is_penta (dom, 1, s-1)) then
          do k = 0, 1
             call create_comm_pole (dom, 1, s, k)
          end do
       else
          call create_comm (dom, 1, s)
       end if
    end do

    call get_offs_Domain (dom, 1, offs, dims)
    call init (hmap(d_glo), 0)
    do src = 0, LEG_NDOM-1
       n = 0
       do r = 1, dom%send_conn(src+1)%length, 4
          i  = dom%send_conn(src+1)%elts(r)
          j  = dom%send_conn(src+1)%elts(r+1)
          pa = dom%send_conn(src+1)%elts(r+2)/ROW_CODES
          e  = dom%send_conn(src+1)%elts(r+3)
          if (e /= NODE) cycle
          n = n + 1
          if (pa /= 1) error stop "scaffold_halo_map: a root-patch slot fed from a patch other than the root"
          call append (hmap(d_glo), abs (dom%unpk(AT_NODE,src+1)%elts(n)))
          call append (hmap(d_glo), src)
          if ((i == PATCH_SIZE .and. j == 0) .or. (i == 0 .and. j == PATCH_SIZE)) then ! the pole slot of its owner
             call append (hmap(d_glo), idx (i, j, offs, dims))
          else
             call append (hmap(d_glo), idx__fast (i, j, offs(1)))
          end if
       end do
       if (n /= dom%unpk(AT_NODE,src+1)%length) error stop "scaffold_halo_map: node records and slots do not match"
    end do
  end subroutine scaffold_halo_map


  subroutine exchange (own, cur)
    ! comm_nodes3 among the legacy root patches: cur = own with the fed halo slots copied from their sources
    implicit none
    type(Coord), intent(in)  :: own(NSTORE,0:LEG_NDOM-1)
    type(Coord), intent(out) :: cur(NSTORE,0:LEG_NDOM-1)

    integer :: d, k

    cur = own
    do d = 0, LEG_NDOM-1
       do k = 1, hmap(d)%length, 3
          cur(hmap(d)%elts(k)+1,d) = own(hmap(d)%elts(k+2)+1,hmap(d)%elts(k+1))
       end do
    end do
  end subroutine exchange


  subroutine scaffold_ico_coords (dom, d_glo)
    ! init_coordinates for legacy Domain d_glo: icosahedral nodes of its root patch
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: d_glo

    integer                     :: i, ii, j, jj, k, loz, split
    real(dp),    dimension(4)   :: lat
    real(dp),    dimension(10)  :: lon
    type(Coord)                 :: ne, se, sw, nw
    type(Coord), dimension(2,2) :: cnr

    loz   = d_glo / LEG_NSUB
    split = modulo (d_glo, LEG_NSUB)
    i     = modulo (split, LEG_NPD) + 1
    j     = split / LEG_NPD + 1
    ii    = loz / 5 + 1
    jj    = modulo (loz, 5) + 1

    lat = [ - MATH_PI/2, - atan (0.5_dp), atan (0.5_dp), MATH_PI/2 ]
    lon = [ ((MATH_PI * real(k,kind=dp))/5, k = 0, 10-1) ]

    ne = sph2cart (lon(modulo(ii + 2*jj - 2, 10) + 1), lat(ii+1)) / radius
    se = sph2cart (lon(ii+2*jj-2),                     lat(ii)  ) / radius
    sw = sph2cart (lon(modulo(ii + 2*jj - 4, 10) + 1), lat(ii+1)) / radius
    nw = sph2cart (lon(ii+2*jj-2),                     lat(ii+2)) / radius

    call yrotate (nw, cnr(1,2), YANGLE); call yrotate (ne, cnr(2,2), YANGLE)
    call yrotate (sw, cnr(1,1), YANGLE); call yrotate (se, cnr(2,1), YANGLE)

    call assign_coord (dom, 1, &
         get_J0_coord (i,   j,   LEG_DL), &
         get_J0_coord (i,   j-1, LEG_DL), &
         get_J0_coord (i-1, j-1, LEG_DL), &
         get_J0_coord (i-1, j,   LEG_DL))
  contains
    subroutine  yrotate (c_in, c_out, angle)
      implicit none
      real(dp),    intent(in)  :: angle
      type(Coord), intent(in)  :: c_in
      type(Coord), intent(out) :: c_out

      c_out%x =  c_in%x*cos(angle) - c_in%z*sin(angle)
      c_out%y =  c_in%y
      c_out%z =  c_in%x*sin(angle) + c_in%z*cos(angle)
    end subroutine yrotate


    recursive function get_J0_coord (i, j, l) result(c)
      implicit none
      integer, intent(in) :: i, j, l
      type(Coord)         :: c

      if (l > 0) then
         c = mid_pt (get_J0_coord (i/2, j/2, l-1), get_J0_coord ((i+1)/2, (j+1)/2, l-1))
         return
      else
         c = cnr (i+1,j+1)
         return
      end if
    end function get_J0_coord
  end subroutine scaffold_ico_coords


  subroutine read_scaffold_file (dom, own)
    ! read_optim_grid: the interior nodes of every legacy root patch from grids/<grid_type>_WT_<LEG_LEVEL>
    implicit none
    type(Domain), intent(inout) :: dom
    type(Coord),  intent(inout) :: own(NSTORE,0:LEG_NDOM-1)

    integer        :: d_glo, d_HR, d_sub, fid, ios, loz
    integer        :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    character(999) :: filename

    call setup_scaffold (dom, 0)
    call get_offs_Domain (dom, 1, offs, dims)

    write (filename, '(a,a,a,i3.3)')  "grids/", trim (grid_type), "_WT_", LEG_LEVEL
    open (newunit = fid, file = trim(filename), status = "old", form = "formatted", access = "stream", action = "read", &
         iostat = ios)
    if (ios /= 0) then
       write (0,'(a)') "read_scaffold_file: cannot open "//trim (filename)//" ... aborting"
       call abort_run
    end if

    do d_HR = 1, N_ICOSAH_LOZENGE
       loz = dom_id_from_HR_id (d_HR)
       do d_sub = 1, LEG_NSUB
          d_glo = loz * LEG_NSUB + leg_sub_dom_id_from_HR_sub_id (d_sub)
          call coord_from_file (d_glo, PATCH_LEVEL, [0, 0])
       end do
    end do
    close (fid)
  contains
    recursive subroutine coord_from_file (d_glo, l, ij0)
      ! coord_from_file of coarse_grid_mod, into own
      integer, intent(in) :: d_glo, l
      integer, intent(in) :: ij0(2)

      integer, dimension(2,4), parameter :: HR_offs = reshape ( [0,0, 1,0, 1,1, 0,1], [2,4] )
      integer     :: id, k
      integer     :: ij(2)
      type(Coord) :: node, node_rot

      do k = 1, 4
         ij = ij0 + HR_offs(:,k)*2**(l-1)
         id = idx(ij(1), ij(2), offs, dims)

         if (l == 1) then
            read(fid,*) node

            call zrotate (node, node_rot, theta_grid)

            own(id+1,d_glo) = project_on_sphere (node_rot)
         else
            call coord_from_file (d_glo, l-1, ij)
         end if
      end do
    end subroutine coord_from_file
  end subroutine read_scaffold_file


  function leg_sub_dom_id_from_HR_sub_id (sub_id) result(val)
    ! sub_dom_id_from_HR_sub_id of coarse_grid_mod for the legacy layout
    implicit none
    integer, intent(in) :: sub_id
    integer             :: val

    integer :: id, i, j, halv_sub_dom, l, jdiv, idiv, l_top, n_sub

    l_top = LEG_DL - 1 ! (variables: with the parameters the compiler folds the legacy-build case, where this is unused)
    n_sub = LEG_NSUB

    i = 0
    j = 0
    id = sub_id - 1
    halv_sub_dom = n_sub/2

    do l = l_top, 0, -1
       jdiv = id/halv_sub_dom
       j = j + jdiv*2**l
       id = modulo (id+4**l,4**(l+1))
       idiv = id/halv_sub_dom
       i = i + idiv*2**l
       halv_sub_dom = halv_sub_dom/4
       id = modulo (id,4**l)
    end do

    val = j * LEG_NPD + i
  end function leg_sub_dom_id_from_HR_sub_id


  subroutine build_scaffolds
    ! Steps 1 and 3: every legacy Domain refined to MIN_LEVEL on its scaffold; keeps what the MIN_LEVEL exchange of
    ! add_second_level needs (finish_scaffold)
    implicit none
    integer :: d
    type(Domain), allocatable :: work

    call build_scaffold_nodes
    allocate (work, conn(0:LEG_NDOM-1), leg_areas(7,0:NBAND+1,0:LEG_NDOM-1))
    do d = 0, LEG_NDOM-1
       call init (conn(d), 0)
    end do

    do d = 0, LEG_NDOM-1
       call refine_scaffold (work, d)
       call keep_refined (work, d)
       call scaffold_patch_conn (work, d)
    end do
    deallocate (work)
  end subroutine build_scaffolds


  subroutine refine_scaffold (dom, d_leg)
    ! Legacy Domain d_leg as init_structures leaves it after add_second_level has refined it, before the exchanges:
    ! init_wavelets, init_masks, refine_patch1 and refine_patch2 of the four children, connect_children
    implicit none
    type(Domain), intent(out) :: dom
    integer,      intent(in)  :: d_leg

    integer :: c, i, num

    call replay_scaffold (dom, d_leg)

    ! init_wavelets
    num = dom%node%length
    call init (dom%overl_areas, num)
    call init (dom%I_u_wgt, num)
    do i = 1, num
       call init_Iu_Wgt (dom%I_u_wgt%elts(i), Iu_Base_Wgt)
    end do
    call init (dom%R_F_wgt, num)
    do i = 1, num
       call init_RF_Wgt (dom%R_F_wgt%elts(i), [0.0_dp, 0.0_dp, 0.0_dp])
    end do

    ! init_masks
    call init (dom%mask_n, 1)
    call init (dom%mask_e, EDGE)
    call init (dom%level,  1)
    num = dom%node%length-1
    call extend (dom%mask_n, num,        TOLRNZ)
    call extend (dom%mask_e, EDGE * num, TOLRNZ)
    call extend (dom%level,  num,        LEG_LEVEL)

    ! add_second_level
    extend_fields = .false.
    do c = 1, 4
       call refine_patch1 (dom, 1, c-1)
    end do
    do c = 1, 4
       call refine_patch2 (dom, 1, c-1)
    end do
    call connect_children (dom, 1)
    extend_fields = .true.
  end subroutine refine_scaffold


  subroutine keep_refined (dom, d_leg)
    ! What the MIN_LEVEL exchange takes from legacy Domain d_leg: get_areas in its border band and at its pole slots
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: d_leg

    integer :: c, i, j, k, n
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    if (any (dom%patch%elts(1+1)%children /= [2, 3, 4, 5])) &
         error stop "keep_refined: the children of the legacy root patch are not patches 2-5"
    n = dom%node%length
    leg_areas(:,:,d_leg) = 0.0_dp
    do c = 1, N_CHDRN
       call get_offs_Domain (dom, c+1, offs, dims)
       do j = 0, PATCH_SIZE-1
          do i = 0, PATCH_SIZE-1
             k = band_index (2*chd_offs(1,c) + i, 2*chd_offs(2,c) + j)
             if (k >= 0) call get_areas (dom, idx__fast (i, j, offs(1)), leg_areas(:,k,d_leg))
          end do
       end do
       ! pole slots (unpack_comm_struct): (PATCH_SIZE,0) of the SE child, (0,PATCH_SIZE) of the NW child
       if (c == 2 .and. dom%neigh(SOUTHEAST) == POLE) &
            call get_areas (dom, idx (PATCH_SIZE, 0, offs, dims), leg_areas(:,NBAND,d_leg))
       if (c == 4 .and. dom%neigh(NORTHWEST) == POLE) &
            call get_areas (dom, idx (0, PATCH_SIZE, offs, dims), leg_areas(:,NBAND+1,d_leg))
    end do
  end subroutine keep_refined


  integer function band_index (i, j)
    ! Position (i, j) of the MIN_LEVEL nodes of a legacy Domain (0..2 PATCH_SIZE-1) in its border band, or -1
    implicit none
    integer, intent(in) :: i, j
    integer, parameter  :: BT = BDRY_THICKNESS

    if (j < BT) then
       band_index = j*N2 + i
    else if (j >= N2-BT) then
       band_index = BT*N2 + (j-(N2-BT))*N2 + i
    else if (i < BT) then
       band_index = 2*BT*N2 + (j-BT)*2*BT + i
    else if (i >= N2-BT) then
       band_index = 2*BT*N2 + (j-BT)*2*BT + BT + i-(N2-BT)
    else
       band_index = -1
    end if
  end function band_index


  subroutine scaffold_patch_conn (dom, d_leg)
    ! comm_patch_conn for source legacy Domain d_leg: the child-patch connections its neighbours receive (recv_pa)
    implicit none
    type(Domain), intent(inout) :: dom ! inout only for rot_direction
    integer,      intent(in) :: d_leg

    integer :: b, c, dest, i, l_par, ngh_pa, p_chd, rot, rot_shift, s, typ
    logical :: is_pole

    do i = 1, dom%send_pa_all%length, 4
       b     = dom%send_pa_all%elts(i)
       c     = dom%send_pa_all%elts(i+1)
       p_chd = dom%send_pa_all%elts(i+2)
       s     = dom%send_pa_all%elts(i+3)

       typ = dom%bdry_patch%elts(b+1)%side
       if (typ < 1) error stop "scaffold_patch_conn: a pending connection points to a boundary patch with side < 1"

       dest = dom%neigh(typ)
       is_pole = dest == POLE

       if (is_pole) then
          dest = dom%neigh_over_pole(c+1)
          l_par = dom%patch%elts(p_chd+1)%level - 1
          if (dom%neigh_pa_over_pole%length < 2*l_par + c + 1) then
             ngh_pa = 0
          else
             ngh_pa = dom%neigh_pa_over_pole%elts(2*l_par + c + 1)
          end if
       else
          ngh_pa = dom%bdry_patch%elts(b+1)%neigh
       end if
       if (ngh_pa == 0) cycle ! kept for a later level by legacy
       if (dest == NONE) cycle

       rot = dom%neigh_rot(typ)
       rot_shift = (2*rot_direction(dom,typ)-1)*rot

       call append (conn(dest), d_leg)
       call append (conn(dest), p_chd)
       if (is_pole) then
          call append (conn(dest), c)
       else
          call append (conn(dest), modulo(c + rot_shift, 4))
       end if
       call append (conn(dest), ngh_pa)
       if (is_pole) then
          call append (conn(dest), s)
       else
          call append (conn(dest), modulo(rot_shift + s + 2, 4) + 4*(s/4))
       end if
    end do
  end subroutine scaffold_patch_conn


  subroutine finish_scaffold (dom, d_leg)
    ! Legacy Domain d_leg as init_structures leaves it after add_second_level: refined (refine_scaffold), then the
    ! MIN_LEVEL halo slots of its child patches get their exchanges (update_comm, comm_nodes9 of the overlap areas and
    ! hex_inv, in legacy order) and area_post_comm. The MIN_LEVEL-1 entries of comm_nodes9 are left out: they write the
    ! halo of the root patch, whose areas are not used.
    implicit none
    type(Domain), intent(out) :: dom
    integer,      intent(in)  :: d_leg

    integer  :: c, e, i, j, k, n, pa, r, src

    call refine_scaffold (dom, d_leg)

    ! comm_patch_conn: what dom receives
    do i = 1, N_GLO_DOMAIN
       call init (dom%recv_pa(i), 0)
    end do
    do k = 1, conn(d_leg)%length, 5
       src = conn(d_leg)%elts(k)
       call add_partner (dom, src+1)
       call append (dom%recv_pa(src+1), conn(d_leg)%elts(k+1))
       call append (dom%recv_pa(src+1), conn(d_leg)%elts(k+2))
       call append (dom%recv_pa(src+1), conn(d_leg)%elts(k+3))
       call append (dom%recv_pa(src+1), conn(d_leg)%elts(k+4))
    end do

    call update_comm (dom)

    ! comm_nodes9 (get_areas, set_areas): the MIN_LEVEL slots, sources in increasing order
    do src = 0, LEG_NDOM-1
       n = 0
       do r = 1, dom%send_conn(src+1)%length, 4
          i  = dom%send_conn(src+1)%elts(r)
          j  = dom%send_conn(src+1)%elts(r+1)
          pa = dom%send_conn(src+1)%elts(r+2)/ROW_CODES
          e  = dom%send_conn(src+1)%elts(r+3)
          if (e /= NODE) cycle
          n = n + 1
          if (pa < 2 .or. pa > 5) error stop "finish_scaffold: a MIN_LEVEL slot fed from a patch other than a child"
          c = pa - 1 ! keep_refined: children 1-4 are patches 2-5
          if (i == PATCH_SIZE .and. j == 0) then ! the pole slot of its owner (unpack_comm_struct)
             if (c /= 2) error stop "finish_scaffold: pole slot (PATCH_SIZE,0) requested away from the SE child"
             k = NBAND
          else if (i == 0 .and. j == PATCH_SIZE) then
             if (c /= 4) error stop "finish_scaffold: pole slot (0,PATCH_SIZE) requested away from the NW child"
             k = NBAND + 1
          else
             k = band_index (2*chd_offs(1,c) + i, 2*chd_offs(2,c) + j)
             if (k < 0) error stop "finish_scaffold: a MIN_LEVEL slot requested outside the border band"
          end if
          call set_areas (dom, dom%unpk(AT_NODE,src+1)%elts(n), leg_areas(:,k,src))
       end do
       if (n /= dom%unpk(AT_NODE,src+1)%length) error stop "finish_scaffold: node records and slots do not match"
    end do

    call apply_to_penta_d (area_post_comm, dom, NONE, z_null)
  end subroutine finish_scaffold


  subroutine root_sections (dom, c, sec1, sec2, sec3, sec4)
    ! The values the computational-root layout takes for the root patch that is child c of the root patch of the
    ! legacy Domain dom (finish_scaffold), packed in four sections: 1 interior nodes, overlap areas and wavelet
    ! weights; 2 node coordinates of the root patch and its halo; 3 edge lengths and triangle areas of the level below
    ! under the root patch; 4 geometry and weights of the root patch and its halo
    implicit none
    type(Domain), intent(in)  :: dom
    integer,      intent(in)  :: c
    real(dp),     intent(out) :: sec1(ROOT_NREC,0:PATCH_SIZE-1,0:PATCH_SIZE-1)
    real(dp),     intent(out) :: sec2(3,0:PATCH_SIZE+2*BDRY_THICKNESS-1,0:PATCH_SIZE+2*BDRY_THICKNESS-1)
    real(dp),     intent(out) :: sec3(ROOT_NBELOW)
    real(dp),     intent(out) :: sec4(ROOT_NG4,0:PATCH_SIZE+2*BDRY_THICKNESS-1,0:PATCH_SIZE+2*BDRY_THICKNESS-1)

    integer :: e, i, id, j, k, t
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    call get_offs_Domain (dom, dom%patch%elts(1+1)%children(c), offs, dims)
    ! section 1: interior nodes
    do j = 0, PATCH_SIZE-1
       do i = 0, PATCH_SIZE-1
          id = idx (i, j, offs, dims) + 1
          sec1(1:3,i,j)   = [dom%node%elts(id)%x, dom%node%elts(id)%y, dom%node%elts(id)%z]
          sec1(4:7,i,j)   = dom%overl_areas%elts(id)%a
          sec1(8:9,i,j)   = dom%overl_areas%elts(id)%split
          sec1(10:18,i,j) = dom%I_u_wgt%elts(id)%enc
       end do
    end do
    ! sections 2 and 4: the root patch and its halo
    do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
       do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
          id = idx (i, j, offs, dims)
          associate (s => sec4(:,i+BDRY_THICKNESS,j+BDRY_THICKNESS))
            sec2(:,i+BDRY_THICKNESS,j+BDRY_THICKNESS) = [dom%node%elts(id+1)%x, dom%node%elts(id+1)%y, &
                 dom%node%elts(id+1)%z]
            do e = 0, EDGE-1
               s(1+3*e:3+3*e) = [dom%midpt%elts(EDGE*id+e+1)%x, dom%midpt%elts(EDGE*id+e+1)%y, &
                    dom%midpt%elts(EDGE*id+e+1)%z]
               s(16+e) = dom%len%elts(EDGE*id+e+1)
               s(19+e) = dom%pedlen%elts(EDGE*id+e+1)
            end do
            do t = 0, TRIAG-1
               s(10+3*t:12+3*t) = [dom%ccentre%elts(TRIAG*id+t+1)%x, dom%ccentre%elts(TRIAG*id+t+1)%y, &
                    dom%ccentre%elts(TRIAG*id+t+1)%z]
               s(22+t) = dom%triarea%elts(TRIAG*id+t+1)
               s(24+t) = dom%coriolis%elts(TRIAG*id+t+1)
            end do
            s(26:31) = dom%areas%elts(id+1)%part
            s(32)    = dom%areas%elts(id+1)%hex_inv
            s(33:36) = dom%overl_areas%elts(id+1)%a
            s(37:38) = dom%overl_areas%elts(id+1)%split
            s(39:47) = dom%I_u_wgt%elts(id+1)%enc
          end associate
       end do
    end do
    ! section 3: the level below the new root, the block of the legacy root patch under child c
    call get_offs_Domain (dom, 1, offs, dims)
    k = 0
    do j = 0, PATCH_SIZE/2
       do i = 0, PATCH_SIZE/2
          id = idx (chd_offs(1,c)+i, chd_offs(2,c)+j, offs, dims)
          do e = 1, EDGE
             k = k + 1 ; sec3(k) = dom%len%elts(EDGE*id+e)
          end do
       end do
    end do
    do j = 0, PATCH_SIZE/2-1
       do i = 0, PATCH_SIZE/2-1
          id = idx (chd_offs(1,c)+i, chd_offs(2,c)+j, offs, dims)
          do t = 1, TRIAG
             k = k + 1 ; sec3(k) = dom%triarea%elts(TRIAG*id+t)
          end do
       end do
    end do
  end subroutine root_sections


  integer function new_root_id (d_leg, c)
    ! Domain of the computational-root layout whose root patch is child c of the root patch of legacy Domain d_leg
    ! (same lozenge, sub-Domain row and column doubled)
    implicit none
    integer, intent(in) :: d_leg, c

    integer :: i0, j0, loz, split

    loz = d_leg / LEG_NSUB ; split = modulo (d_leg, LEG_NSUB)
    i0 = modulo (split, LEG_NPD) ; j0 = split / LEG_NPD
    new_root_id = 4*LEG_NSUB*loz + 2*LEG_NPD * (2*j0 + chd_offs(2,c)/(PATCH_SIZE/2)) + 2*i0 + chd_offs(1,c)/(PATCH_SIZE/2)
  end function new_root_id


  subroutine make_root_level
    ! Computational-root layout (ROOT_LEVEL = MIN_LEVEL), in init_structures: the root patches of this rank's Domains as
    ! the legacy layout with the same MIN_LEVEL makes them at MIN_LEVEL (its root patches' children), bit for bit, kept
    ! in rsec1-4 (the parts copy_root_part copies into grid). The first call of the process builds every legacy Domain
    ! (build_scaffolds) and keeps that state. Each call reuses the sections of the Domains the rank had at the previous
    ! call (an in-run restart) and finishes the legacy parents of the Domains new to the rank (all of them at the first
    ! call) from the kept state.
    implicit none
    integer, parameter :: NB = PATCH_SIZE + 2*BDRY_THICKNESS

    integer :: c, d, d_glo, d_leg, k, n_made, n_reused
    integer,  allocatable :: had(:), old_id(:)
    real(dp), allocatable :: o1(:,:,:,:), o2(:,:,:,:), o3(:,:), o4(:,:,:,:)
    type(Domain), allocatable :: dom

    if (.not. scaffolds_built) then
       call build_scaffolds
       scaffolds_built = .true.
    end if

    ! had(d_glo): local index of Domain d_glo in the sections of the previous call, 0 if the rank did not have it
    allocate (had(0:N_GLO_DOMAIN-1))
    had = 0
    if (allocated (rsec_id)) then
       call move_alloc (rsec1, o1)
       call move_alloc (rsec2, o2)
       call move_alloc (rsec3, o3)
       call move_alloc (rsec4, o4)
       call move_alloc (rsec_id, old_id)
       do k = 1, size(old_id)
          had(old_id(k)) = k
       end do
    end if

    allocate (rsec1(ROOT_NREC,0:PATCH_SIZE-1,0:PATCH_SIZE-1,size(grid)), rsec2(3,0:NB-1,0:NB-1,size(grid)), &
         rsec3(ROOT_NBELOW,size(grid)), rsec4(ROOT_NG4,0:NB-1,0:NB-1,size(grid)), rsec_id(size(grid)))
    n_reused = 0
    do d_glo = 0, N_GLO_DOMAIN-1
       if (owner(d_glo+1) /= rank) cycle
       d = loc_id(d_glo+1) + 1
       rsec_id(d) = d_glo
       k = had(d_glo)
       if (k == 0) cycle
       rsec1(:,:,:,d) = o1(:,:,:,k)
       rsec2(:,:,:,d) = o2(:,:,:,k)
       rsec3(:,d)     = o3(:,k)
       rsec4(:,:,:,d) = o4(:,:,:,k)
       n_reused = n_reused + 1
    end do
    if (allocated (o1)) deallocate (o1, o2, o3, o4, old_id)

    ! The Domains new to the rank: their legacy parents finished from the kept state
    allocate (dom)
    do d_leg = 0, LEG_NDOM-1
       if (.not. any ([(new_here (new_root_id (d_leg, c)), c = 1, N_CHDRN)])) cycle
       call finish_scaffold (dom, d_leg)
       do c = 1, N_CHDRN
          d_glo = new_root_id (d_leg, c)
          if (.not. new_here (d_glo)) cycle
          d = loc_id(d_glo+1) + 1
          call root_sections (dom, c, rsec1(:,:,:,d), rsec2(:,:,:,d), rsec3(:,d), rsec4(:,:,:,d))
       end do
    end do
    deallocate (dom, had)

    n_made   = sum_int (size(grid) - n_reused)
    n_reused = sum_int (n_reused)
    if (rank == 0) write (6,'(a,i0,a,i0,a)') 'Coarsest level: ', n_made, ' Domains made, ', n_reused, &
         ' kept (all ranks)'
  contains
    logical function new_here (d_glo)
      ! Domain d_glo is this rank's and its sections are not kept from the previous call
      integer, intent(in) :: d_glo
      new_here = owner(d_glo+1) == rank .and. had(d_glo) == 0
    end function new_here
  end subroutine make_root_level


  subroutine copy_root_part (part)
    ! Copies part of the root-level values of make_root_level into the root patches of grid, at the points of
    ! init_structures, with these rules:
    ! part = 1: interior node coordinates (before the node exchange)
    !        3: halo node coordinates (after the node exchange)
    !        2: interior overlap areas and wavelet weights; length and triangle areas at the level below the root
    !           (root_below_len, root_below_triarea)
    !        4: halo geometry and weights, except at storage shared by several halo positions, which keeps its value
    implicit none
    integer, intent(in) :: part

    integer, parameter :: NLEN = EDGE*(PATCH_SIZE/2+1)**2

    integer :: d, e, i, id, j, t
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    integer :: visits(-BDRY_THICKNESS:PATCH_SIZE+BDRY_THICKNESS-1,-BDRY_THICKNESS:PATCH_SIZE+BDRY_THICKNESS-1)

    if (.not. allocated (rsec1)) error stop "copy_root_part: make_root_level has not run"

    if (part == 2) then
       if (allocated (root_below_len))     deallocate (root_below_len)
       if (allocated (root_below_triarea)) deallocate (root_below_triarea)
       allocate (root_below_len(EDGE,0:PATCH_SIZE/2,0:PATCH_SIZE/2,size(grid)))
       allocate (root_below_triarea(TRIAG,0:PATCH_SIZE/2-1,0:PATCH_SIZE/2-1,size(grid)))
    end if

    do d = 1, size(grid)
       call get_offs_Domain (grid(d), 1, offs, dims)
       associate (dom => grid(d))
         select case (part)
         case (1)
            do j = 0, PATCH_SIZE-1
               do i = 0, PATCH_SIZE-1
                  id = idx (i, j, offs, dims) + 1
                  dom%node%elts(id) = Coord (rsec1(1,i,j,d), rsec1(2,i,j,d), rsec1(3,i,j,d))
               end do
            end do
         case (2)
            root_below_len(:,:,:,d)     = reshape (rsec3(1:NLEN,d), [EDGE,PATCH_SIZE/2+1,PATCH_SIZE/2+1])
            root_below_triarea(:,:,:,d) = reshape (rsec3(NLEN+1:,d), [TRIAG,PATCH_SIZE/2,PATCH_SIZE/2])
            do j = 0, PATCH_SIZE-1
               do i = 0, PATCH_SIZE-1
                  id = idx (i, j, offs, dims) + 1
                  dom%overl_areas%elts(id)%a     = rsec1(4:7,i,j,d)
                  dom%overl_areas%elts(id)%split = rsec1(8:9,i,j,d)
                  dom%I_u_wgt%elts(id)%enc       = rsec1(10:18,i,j,d)
               end do
            end do
         case (3)
            do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
               do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                  if (i >= 0 .and. i < PATCH_SIZE .and. j >= 0 .and. j < PATCH_SIZE) cycle
                  id = idx (i, j, offs, dims) + 1
                  dom%node%elts(id) = Coord (rsec2(1,i+BDRY_THICKNESS,j+BDRY_THICKNESS,d), &
                       rsec2(2,i+BDRY_THICKNESS,j+BDRY_THICKNESS,d), rsec2(3,i+BDRY_THICKNESS,j+BDRY_THICKNESS,d))
               end do
            end do
         case (4)
            do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
               do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                  visits(i,j) = count_storage (idx (i, j, offs, dims))
               end do
            end do
            do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
               do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                  if (i >= 0 .and. i < PATCH_SIZE .and. j >= 0 .and. j < PATCH_SIZE) cycle
                  if (visits(i,j) /= 1) cycle
                  id = idx (i, j, offs, dims)
                  associate (h => rsec4(:,i+BDRY_THICKNESS,j+BDRY_THICKNESS,d))
                    do e = 0, EDGE-1
                       dom%midpt%elts(EDGE*id+e+1) = Coord (h(1+3*e), h(2+3*e), h(3+3*e))
                       dom%len%elts(EDGE*id+e+1)    = h(16+e)
                       dom%pedlen%elts(EDGE*id+e+1) = h(19+e)
                    end do
                    do t = 0, TRIAG-1
                       dom%ccentre%elts(TRIAG*id+t+1)  = Coord (h(10+3*t), h(11+3*t), h(12+3*t))
                       dom%triarea%elts(TRIAG*id+t+1)  = h(22+t)
                       dom%coriolis%elts(TRIAG*id+t+1) = h(24+t)
                    end do
                    dom%areas%elts(id+1)%part        = h(26:31)
                    dom%areas%elts(id+1)%hex_inv     = h(32)
                    dom%overl_areas%elts(id+1)%a     = h(33:36)
                    dom%overl_areas%elts(id+1)%split = h(37:38)
                    dom%I_u_wgt%elts(id+1)%enc       = h(39:47)
                  end associate
               end do
            end do
         case default
            error stop "copy_root_part: part must be 1-4"
         end select
       end associate
    end do
  contains
    integer function count_storage (id0)
      ! Number of positions of the root patch and its halo whose storage is node id0
      integer, intent(in) :: id0
      integer :: ii, jj
      count_storage = 0
      do jj = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
         do ii = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
            if (idx (ii, jj, offs, dims) == id0) count_storage = count_storage + 1
         end do
      end do
    end function count_storage
  end subroutine copy_root_part

end module root_startup_mod

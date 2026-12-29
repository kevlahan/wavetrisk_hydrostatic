module refine_patch_mod
  use kind_mod,   only : dp
  
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL
  
  use shared_mod, only : ADJSPACE, BDRY_THICKNESS, EDGE, N_BDRY, N_CHDRN, IMINUSJPLUS, IPLUSJMINUS, N_CHDRN, NONE, POLE, RESTRCT, &
       IJMINUS, JMINUS, WEST, EAST, NORTH, NORTHEAST, &
       min_level, NORTHWEST, SOUTHEAST, z_null, S_DIVU, S_ROTU, S_VELO, RT, DG, UP, ORIGIN, TRIAG, ZERO, FALSE, TRUE, sso,  &
      level_start, level_end, max_level, scalars, vert_diffuse, zlevels, zmin, zmax, n_domain

  use arch_mod,       only : rank
  use comm_mod,       only : halo_slot_fed, update_comm
  use dyn_arrays,     only : append, extend, init, Int_Array
  use geom_mod,       only : init_Coord, mid_pt
  use init_mod,       only : Areas, ccentre,  ccentre_penta, coriolis, cpt_areas, cpt_triarea, lengths, &
       merged_triangle, midpt
  use patch_mod,      only : Iu_wgt, RF_Wgt, Overl_Area, PATCH_SIZE
  use wavelet_mod,    only : set_RF_wgts, set_WT_wgts

  use comm_mpi_mod,   only : comm_masks_mpi, comm_communication_mpi, comm_nodes9_mpi, comm_patch_conn_mpi, &
       merge_halo_marks, sum_int, sync_max_int

  use domain_mod, only : add_patch_Domain, chd_offs, extend_fields, get_offs_Domain, store_offs_Domain, grid, Domain, exner_fun, penal_node, &
       penal_edge, idx, &
       id_edge, is_penta, Kt, Kv, sso_param, tke, wav_tke, &
       topography, trend, wav_coeff, horiz_flux, Laplacian_scalar, Laplacian_vector, &
       find_neigh_patch_Domain, add_bdry_patch_Domain

  use mask_mod,       only : N_SUPP, RING_NODE, SUPP, hex_dist, restricted_edge, restricted_edges, stored
  use domain_ops_mod, only : apply_onescale_to_patch, apply_onescale_to_patch2, apply_onescale2, apply_interscale_to_patch3, &
       apply_to_penta

  implicit none

  private
  public :: refine, refine_patch, refine_patch1, refine_patch2
  public :: add_second_level, check_child_required, comm_root_areas, kept_storage, max_level_exceeded, post_refine
  public :: fill_up_level, supp_refresh
  public :: area_post_comm, connect_children, get_areas, set_areas
  public :: check_pole_rings, pole_ring_exists, pole_ring_required, pole_rings_on
  
  integer, parameter :: DOF_PER_PATCH = PATCH_SIZE * PATCH_SIZE * (EDGE + 1)
  logical            :: max_level_exceeded = .false.

  ! The pole rule (HALO RULES, rule 7) is applied in post_refine unless this is false. Only the checkpoint load
  ! clears it, while it rebuilds the saved grid level by level, and sets it again before its last post_refine.
  logical            :: pole_rings_on = .true.

  ! Support flags. A child is also required where the flux restriction (R_F) of a restricted parent edge reads or marks
  ! its nodes (mask_mod mask_restriction_support), whichever Domain holds the edge; otherwise those marks would land in
  ! a patch that a save does not keep, stay unlabelled, and R_F would read ZERO nodes. The owner's box test
  ! (box_required) cannot see every such edge: its halo is BDRY_THICKNESS parent rows deep, across a rotated Domain side
  ! the support of an edge reaches one parent cell further in the owner's frame (ring 4), and near a Domain corner only
  ! a third Domain holds both the edge (in its halo) and the quadrant. So each Domain flags, at parent level, the nodes
  ! whose quadrant children the restricted edges it stores reach (supp_reach), halo slots included, and
  ! merge_halo_marks takes the flags to the owners (supp_flag, 1 if flagged). The sources are those of mask_mod
  ! restriction_flags: in refine every stored restricted parent node; in kept_storage (and so the save) not those in
  ! own patches that a save does not keep. supp_flag is valid (supp_valid) from supp_flags_compute until the grid or
  ! the masks change: in refine's first loop, and after kept_storage for the save
  logical                      :: supp_init = .false., supp_valid = .false.
  logical                      :: supp_reach(-3:3,-3:3,RT:UP)
  type(Int_Array), allocatable :: supp_flag(:)
  
  
contains
  
  
  function refine () result(val)
    ! Determines where new patches are needed when grid is refineds

    implicit none

    logical :: val
    
    integer              :: c, d, did_refine, old_n_patch, p_chd, p_par
    integer, allocatable :: marked(:), bdry_marked(:)
    logical              :: required


    ! Use threshold mask to call refine patch where necessary. The test reads the masks only for a child that does not
    ! exist, and only if a patch its box reaches holds a mark (box_marked; the same decision, without the scan)
    did_refine = FALSE
    call supp_flags_compute (.false.)
    do d = 1, size(grid)
       old_n_patch = grid(d)%patch%length
       allocate (marked(old_n_patch), bdry_marked(grid(d)%bdry_patch%length))
       marked = -1; bdry_marked = -1
       do p_par = MIN_LEVEL_PATCH+1, grid(d)%patch%length
          do c = 1, N_CHDRN
             p_chd = grid(d)%patch%elts(p_par)%children(c)
             
             required = .false.
             if (p_chd <= 0) then                                      ! is child (finer grid) required?
                if (box_marked (grid(d), p_par-1, c-1, marked, bdry_marked) .or. supp_quadrant (grid(d), p_par-1, c-1)) &
                     required = check_child_required (grid(d), p_par-1, c-1)
             end if
             
             if (required .and. p_chd <= 0) then                       ! new patch required that does not yet exist
                if (grid(d)%patch%elts(p_par)%level == max_level) then ! cannot refine further
                   max_level_exceeded = .true.
                else
                   call refine_patch1 (grid(d), p_par-1, c-1)
                   did_refine = TRUE
                end if
             end if
          end do
       end do
       deallocate (marked, bdry_marked)
       
       do p_par = 2, old_n_patch
          do c = 1, N_CHDRN
             p_chd = grid(d)%patch%elts(p_par)%children(c)
             if (p_chd+1 > old_n_patch) call refine_patch2 (grid(d), p_par-1, c-1)
          end do
       end do
       
    end do
    supp_valid = .false.
    val = sync_max_int (did_refine) == TRUE
    return
  end function refine
  

  subroutine post_refine
    ! Connects the patches added since the last call and rebuilds the exchange lists. Called on every rank the same
    ! number of times. The pole rule (HALO RULES, rule 7: the five corner patches at a pole exist at a level
    ! together) is applied here, which covers adaptive refinement (refine) and fill_up_level. The two other ways
    ! patches are created do not need it: add_second_level creates every child of every root patch, and the
    ! checkpoint load rebuilds a saved grid with the rule switched off and applies it once at the end.
    ! Precondition of the loop: when complete_pole_rings adds a corner patch, its parent is already connected to
    ! the other four Domains, i.e. the parent went through an earlier pass or call. complete_pole_rings ensures it
    ! by completing only the lowest incomplete level per pass, and asserts it where it can (the parent's pole slot
    ! is fed).
    implicit none

    integer :: d, p
    logical :: more

    do
       more = .false.
       if (pole_rings_on) more = complete_pole_rings ()

       call comm_masks_mpi (NONE)

       level_end = sync_max_int (level_end)

       do d = 1, n_domain(rank+1)
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call connect_children (grid(d), p-1)
          end do
          call store_offs_Domain (grid(d)) ! the patches of this pass are connected
       end do

       call comm_patch_conn_mpi

       do d = 1, size(grid)
          call update_comm (grid(d))
       end do

       call comm_communication_mpi
       call comm_nodes9_mpi (get_areas, set_areas)
       call apply_to_penta (area_post_comm, NONE, z_null)

       if (.not. more) exit ! one level per pass: a new patch is connected through its parent's connections
    end do

    if (pole_rings_on) call check_pole_rings
  end subroutine post_refine


  function pole_ring_exists () result(n)
    ! n(k,l) = number of Domains, over all ranks, that hold the corner patch at pole k (1 = SOUTHEAST, 2 = NORTHWEST)
    ! at level l. One reduction, made by every rank whether or not it holds a pole Domain.
    implicit none

    integer :: n(2,min_level-1:max_level)

    integer :: c, d, k, p
    integer :: n_loc(2*(max_level-min_level+2))

    n = 0
    do d = 1, size(grid)
       do c = SOUTHEAST, NORTHWEST, 2
          if (grid(d)%neigh(c) /= POLE) cycle
          k = c/2 - 2

          p = 1
          do while (p > 0)
             n(k,grid(d)%patch%elts(p+1)%level) = n(k,grid(d)%patch%elts(p+1)%level) + 1
             p = grid(d)%patch%elts(p+1)%children(c-4)
          end do
       end do
    end do

    n_loc = reshape (n, [size(n_loc)])
    n     = reshape (sum_int (n_loc), shape (n))
  end function pole_ring_exists


  function pole_ring_required () result(req)
    ! req(k,l) is true if the corner patches at pole k and level l are kept when the grid is saved (the pole rule
    ! for the save). Level by level: the patches at l+1 are kept if those at l are kept and at least one of the five
    ! Domains requires its own (check_child_required). One reduction, made by every rank.
    implicit none

    logical :: req(2,min_level-1:max_level)

    integer :: c, d, k, l, p_chd, p_par
    integer :: n(2,min_level-1:max_level)
    integer :: n_loc(2*(max_level-min_level+2))

    n = 0
    do d = 1, size(grid)
       do c = SOUTHEAST, NORTHWEST, 2
          if (grid(d)%neigh(c) /= POLE) cycle
          k = c/2 - 2

          p_par = 1
          do while (p_par > 0)
             p_chd = grid(d)%patch%elts(p_par+1)%children(c-4)
             if (p_chd <= 0) exit
             if (box_required (grid(d), p_par, c-5)) n(k,grid(d)%patch%elts(p_chd+1)%level) = 1
             p_par = p_chd
          end do
       end do
    end do

    n_loc = reshape (n, [size(n_loc)])
    n     = reshape (sum_int (n_loc), shape (n))

    req(:,min_level-1:min_level) = .true. ! the save keeps every patch up to level min_level
    do l = min_level, max_level-1
       req(:,l+1) = req(:,l) .and. n(:,l+1) > 0
    end do
  end function pole_ring_required


  function complete_pole_rings () result(more)
    ! The pole rule: if any of the five Domains at a pole holds its corner patch at level l, all five do.
    ! The pole has one owner (pole_master) whose value the other four receive; the owner's stencil takes one node
    ! and one edge from each of the five Domains, so its value is right only if all five patches exist. The usual
    ! refinement rule (check_child_required) cannot ensure this: over a pole a Domain sees only the first ring of
    ! its neighbours, not BDRY_THICKNESS rows.
    ! Each call completes, at each pole, the lowest incomplete level only: its parents, one level down, form a
    ! complete ring that an earlier pass or call has connected. more is true (on every rank: it is computed from
    ! the global counts) if a higher level is still incomplete. After refine, fill_up_level and init at most one
    ! level is incomplete; several can be only after loading a checkpoint written before this rule.
    implicit none

    logical :: more

    integer :: c, d, i, k, l, p_chd, p_par
    integer :: l_grow(2)
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)
    integer :: n(2,min_level-1:max_level)

    n = pole_ring_exists ()

    ! Lowest incomplete level at each pole (NONE if all complete)
    more   = .false.
    l_grow = NONE
    do k = 1, 2
       do l = min_level-1, max_level
          if (n(k,l) == 0 .or. n(k,l) == 5) cycle
          if (l_grow(k) == NONE) then
             l_grow(k) = l
          else
             more = .true.
          end if
       end do
    end do

    do d = 1, size(grid)
       do c = SOUTHEAST, NORTHWEST, 2
          if (grid(d)%neigh(c) /= POLE) cycle
          k = c/2 - 2
          if (l_grow(k) == NONE) cycle

          ! Corner patch of this Domain at the level below the one to complete
          p_par = 1
          do while (grid(d)%patch%elts(p_par+1)%level < l_grow(k)-1)
             p_par = grid(d)%patch%elts(p_par+1)%children(c-4)
             if (p_par <= 0) error stop "complete_pole_rings: a pole ring below the lowest incomplete level is incomplete"
          end do
          p_chd = grid(d)%patch%elts(p_par+1)%children(c-4)
          if (p_chd > 0) cycle ! this Domain has the patch

          ! The parent is connected (see post_refine). Asserted on the four copies, whose parent pole slot is then
          ! fed; the owner has no such mark.
          if (.not. grid(d)%pole_master(k)) then
             call get_offs_Domain (grid(d), p_par, offs, dims)
             i = merge (PATCH_SIZE, 0, c == SOUTHEAST)
             if (.not. halo_slot_fed (d, idx (i, PATCH_SIZE-i, offs, dims))) &
                  error stop "complete_pole_rings: the parent of a new corner patch at a pole is not connected"
          end if

          call refine_patch (grid(d), p_par, c-5)
       end do
    end do
  end function complete_pole_rings


  subroutine check_pole_rings
    ! Stops unless every pole ring is complete (0 or 5 corner patches per pole and level), the pole slot of every
    ! copy is in a receive list and the owner's is in none (HALO RULES, rule 6 (c)). That the entry comes from the owner's
    ! pole slot is not checked here: the only routine that makes such an entry is create_comm_pole_node, and the sender
    ! checks it (unpack_comm_struct).
    ! Both conditions hold by construction (complete_pole_rings, create_comm_pole_node); nothing is repaired here.
    implicit none

    integer :: c, d, i, j, k, p
    integer :: n(2,min_level-1:max_level)
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    n = pole_ring_exists ()

    if (any (n /= 0 .and. n /= 5)) then
       if (rank == 0) write (6,'(a,/,(2(i3,1x)))') &
            "ERROR: pole corner patches per level (SE, NW), each must be 0 or 5:", n
       error stop "check_pole_rings: the corner patches at a pole do not exist at a level together"
    end if

    do d = 1, size(grid)
       do c = SOUTHEAST, NORTHWEST, 2
          if (grid(d)%neigh(c) /= POLE) cycle
          k = c/2 - 2

          i = merge (PATCH_SIZE, 0, c == SOUTHEAST)
          j = PATCH_SIZE - i

          p = 1
          do while (p > 0)
             call get_offs_Domain (grid(d), p, offs, dims)
             if (grid(d)%pole_master(k)) then ! the owner computes the pole: nothing may overwrite it
                if (halo_slot_fed (d, idx (i, j, offs, dims))) &
                     error stop "check_pole_rings: the pole slot of the owner is in a receive list"
             else
                if (.not. halo_slot_fed (d, idx (i, j, offs, dims))) &
                     error stop "check_pole_rings: the pole slot of a copy is in no receive list"
             end if
             p = grid(d)%patch%elts(p+1)%children(c-4)
          end do
       end do
    end do
  end subroutine check_pole_rings
  

  subroutine refine_patch1 (dom, p_par, c0)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, c0
    
    integer                   :: c, lev, num, p_chd
    
    !  Main difficulty: in order to precompute geometry, weights etc
    !         nodes outside the patch are needed that might not be part of the grid yet
    !         Better compute them temporarily than adding additional patches
    !         that are empty in terms of evaluating operators and slow down the inner loops
    !         Stategy A: use temporary bdry_patch

    lev = dom%patch%elts(p_par+1)%level
    
    if (lev       == max_level) return
    if (level_end == lev) level_end = level_end + 1

    num = dom%node%length 
    p_chd = add_patch_Domain (dom, lev+1)
    
    c = c0 + 1

    dom%patch%elts(p_par+1)%children(c) = p_chd
    num = dom%node%length - num

    call extend (dom%level, num, dom%patch%elts(p_chd+1)%level)
  end subroutine refine_patch1
  

  subroutine refine_patch2 (dom, p_par, c0)
    ! Sets and initializes all structures for new patches
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, c0
    
    integer, dimension(N_BDRY+1)   :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1) :: dims_par, dims_chd
    integer                        :: c, i, i_chd, i_par, j, j_chd, j_par, k, lev, num, p_chd
    integer                        :: id_chd, idE_chd, idNE_chd, idN_chd
    integer                        :: id_par, idE_par, idNE_par, idN_par

    call get_offs_Domain (dom, p_par, offs_par, dims_par)

    ! Build patch structures
    lev = dom%patch%elts(p_par+1)%level
    c = c0 + 1
    p_chd = dom%patch%elts(p_par+1)%children(c)
    do k = 1, 2
       call attach_bdry    (dom, p_par, c-1,   modulo (c+k-2, N_CHDRN), side (dom, p_par, modulo (c+k-2, N_CHDRN)))
       call attach_bdry    (dom, p_par, c-1,   modulo (c+k,   N_CHDRN), - (modulo (c+k,   N_CHDRN) + 1))
       call connect_cousin (dom, p_par, p_chd, modulo (c+k-2, N_CHDRN),    modulo (c+k-2, N_CHDRN), modulo (c-2*k+2, N_CHDRN))
    end do

    call attach_bdry    (dom, p_par, c-1, c+3, side (dom, p_par, c+3))
    call connect_cousin (dom, p_par, p_chd, c+3, c+3, modulo (c+1, N_CHDRN))

    call attach_bdry (dom, p_par, c-1, modulo (c+1, N_CHDRN)+4, -(modulo (c+1, N_CHDRN)+4 + 1))
    call attach_bdry (dom, p_par, c-1, modulo (c,   N_CHDRN)+4, side (dom, p_par, modulo (c,   N_CHDRN)))
    call attach_bdry (dom, p_par, c-1, modulo (c+2, N_CHDRN)+4, side (dom, p_par, modulo (c-1, N_CHDRN)))

    call get_offs_Domain (dom, p_chd, offs_chd, dims_chd)

    ! Set refined cell nodes and edges
    do j = -1, PATCH_SIZE/2
       j_chd = 2 * j
       j_par = j + chd_offs(2,c)
       do i = -1, PATCH_SIZE/2
          i_chd = 2 * i
          i_par = i + chd_offs(1,c)

          id_par = idx (i_par, j_par, offs_par, dims_par)
          id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
          
          idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
          idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
          idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)

          dom%node%elts(id_chd+1) = dom%node%elts(id_par+1)            
          
          dom%node%elts(idE_chd +1) = dom%midpt%elts(EDGE*id_par+RT+1)
          dom%node%elts(idNE_chd+1) = dom%midpt%elts(EDGE*id_par+DG+1)
          dom%node%elts(idN_chd +1) = dom%midpt%elts(EDGE*id_par+UP+1)
       end do
    end do

    ! Set pentagon nodes
    if (is_penta (dom, p_chd, IPLUSJMINUS-1)) then
       id_chd  = idx (PATCH_SIZE,  -1, offs_chd, dims_chd)
       
       idE_par = idx (PATCH_SIZE+1, 0, offs_par, dims_par)
       idN_par = idx (PATCH_SIZE,   0, offs_par, dims_par) 

       dom%node%elts(id_chd+1) = mid_pt (dom%node%elts(idE_par+1), dom%node%elts(idN_par+1))
    end if

    if (is_penta (dom, p_chd, IMINUSJPLUS-1)) then
       id_chd   = idx (-1, PATCH_SIZE,   offs_chd, dims_chd)
       
       idE_par  = idx ( 0, PATCH_SIZE,   offs_par, dims_par)
       idNE_par = idx ( 0, PATCH_SIZE+1, offs_par, dims_par)
         
       dom%node%elts(id_chd+1) = mid_pt (dom%node%elts(idE_par+1), dom%node%elts(idNE_par+1))
    end if

    ! Set geometric quantities
    ! (circumcentres, midpoints, primal/dual edge lengths, areas, hexagon/triangle areas and coriolis)
    num = dom%node%length - dom%areas%length

    call extend (dom%ccentre,  TRIAG*num,  ORIGIN)
    call extend (dom%midpt,     EDGE*num,  ORIGIN)
    call extend (dom%pedlen,    EDGE*num,  0.0_dp)
    call extend (dom%len,       EDGE*num,  0.0_dp)
    call extend (dom%areas,          num,  Areas (0.0_dp, 0.0_dp))
    call extend (dom%triarea,   EDGE*num,  1.0_dp)
    call extend (dom%coriolis, TRIAG*num,  0.0_dp)

    call apply_onescale_to_patch2 (ccentre,     dom, p_chd, z_null, -2, 1)
    call ccentre_penta (dom, p_chd)
    call apply_onescale_to_patch2 (midpt,       dom, p_chd, z_null, -1, 2)
    call apply_onescale_to_patch2 (lengths,     dom, p_chd, z_null, -1, 2)
    call apply_onescale_to_patch2 (cpt_areas,   dom, p_chd, z_null, -1, 2)
    call apply_onescale_to_patch  (cpt_triarea, dom, p_chd, z_null, -1, 1)
    call apply_onescale_to_patch  (coriolis,    dom, p_chd, z_null, -1, 1)
    call merged_triangle (dom, p_chd)

    ! Field arrays of the new nodes (not for the scaffolds of root_startup_mod, which have none)
    if (extend_fields) call extend_patch_fields (dom, num)

    ! Initialize mask and wavelet variables to zero
    call extend (dom%overl_areas, EDGE*num, Overl_Area(0.0_dp, 0.0_dp))
    call extend (dom%I_u_wgt,     EDGE*num, Iu_Wgt (0.0_dp))
    call extend (dom%R_F_wgt,          num, RF_Wgt (0.0_dp))
    call extend (dom%mask_n,           num, ZERO)
    call extend (dom%mask_e,      EDGE*num, ZERO)
    
    call apply_interscale_to_patch3 (set_WT_wgts, dom, p_par, c, z_null, 0, 0)
    call apply_interscale_to_patch3 (set_RF_wgts, dom, p_par, c, z_null, 0, 0)

    ! Extend patch level variable
    num = dom%node%length - dom%level%length
    call extend (dom%level, num, dom%patch%elts(p_chd+1)%level)
  end subroutine refine_patch2


  subroutine extend_patch_fields (dom, num)
    ! Field arrays of the num nodes refine_patch2 adds to dom, initialized to zero
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: num

    integer :: d, k, v

    d = dom%id + 1

    ! Initialize domain variables to zero
    call extend (dom%surf_press,     num, 0.0_dp)
    call extend (dom%press,          num, 0.0_dp)
    call extend (dom%geopot,         num, 0.0_dp)
    call extend (dom%u_zonal,        num, 0.0_dp)
    call extend (dom%v_merid,        num, 0.0_dp)
    call extend (dom%press_lower,    num, 0.0_dp)
    call extend (dom%geopot_lower,   num, 0.0_dp)
    call extend (dom%bernoulli,      num, 0.0_dp)
    call extend (dom%ke,             num, 0.0_dp)
    call extend (dom%divu,           num, 0.0_dp)
    call extend (dom%qe,        EDGE*num, 0.0_dp)
    call extend (dom%vort,     TRIAG*num, 0.0_dp)
    call extend (topography%data(d), num, 0.0_dp)

    ! Initialize float fields and float arrays to zero
    if (sso) then
       do k = 1, 4
          call extend (sso_param(k)%data(d), num, 0.0_dp)
       end do
    end if
    
    do k = zmin, zmax
       call extend (penal_node(k)%data(d),      num, 0.0_dp)
       call extend (penal_edge(k)%data(d), EDGE*num, 0.0_dp)
       call extend (exner_fun(k)%data(d),       num, 0.0_dp)
       
       do v = scalars(1), scalars(2)
          if (k > 0) call extend (trend(v,k)%data(d), num, 0.0_dp)
          call extend (wav_coeff(v,k)%data(d), num, 0.0_dp)
       end do
       if (k > 0) call extend (trend(S_VELO,k)%data(d), EDGE*num, 0.0_dp)
       call extend (wav_coeff(S_VELO,k)%data(d), EDGE*num, 0.0_dp)
    end do
    call extend (exner_fun(zmax+1)%data(d), num, 0.0_dp)

    ! Initialize vertical diffusion variables to zero
    if (vert_diffuse) then
       call extend (Kt(0)%data(d), num, 0.0_dp)
       call extend (Kv(0)%data(d), num, 0.0_dp)
       do k = 1, zlevels
          call extend (Kt(k)%data(d),      num, 0.0_dp)
          call extend (Kv(k)%data(d),      num, 0.0_dp)
          call extend (tke(k)%data(d),     num, 0.0_dp)
          call extend (wav_tke(k)%data(d), num, 0.0_dp)
       end do
    end if

    ! Initialize Laplacian diffusion variables to zero
    call extend (Laplacian_vector(S_DIVU)%data(d),      num, 0.0_dp)
    call extend (Laplacian_vector(S_ROTU)%data(d), EDGE*num, 0.0_dp)
    do v = scalars(1), scalars(2)
       call extend (horiz_flux(v)%data(d),       EDGE*num, 0.0_dp)
       call extend (Laplacian_scalar(v)%data(d),      num, 0.0_dp)
    end do
    
  end subroutine extend_patch_fields
  

  subroutine add_second_level
    
    implicit none
    
    integer :: c, d

    do d = 1, size(grid)
       do c = 1, N_CHDRN
          call refine_patch1 (grid(d), 1, c-1)
       end do
       do c = 1, N_CHDRN
          call refine_patch2 (grid(d), 1, c-1)
       end do
       call connect_children (grid(d), 1)
    end do

    call comm_patch_conn_mpi

    do d = 1, size(grid)
       call update_comm (grid(d))
    end do

    call comm_communication_mpi
    call comm_nodes9_mpi (get_areas, set_areas)
    call apply_to_penta (area_post_comm, NONE, z_null)
  end subroutine add_second_level


  subroutine comm_root_areas
    ! Hexagon areas in the halo of the root patches when the root is the coarsest computational level
    ! (as add_second_level does for the patches it creates at that level)
    implicit none

    call comm_nodes9_mpi (get_areas, set_areas)
    call apply_to_penta (area_post_comm, NONE, z_null)
  end subroutine comm_root_areas
  

  subroutine kept_storage (keep)
    ! Labels the node storage of each Domain: 2 in a patch that a checkpoint save keeps, 1 in another patch of the
    ! Domain, 0 in a halo (boundary) patch. The save's rule (checkpoint_mod dump_domain): every patch up to min_level is
    ! kept; a child is kept if its parent is and check_child_required, or, for a corner patch at a pole, if any of the
    ! five Domains requires its own (pole_ring_required). A restart rebuilds exactly the kept patches; a run that never
    ! saves also holds patches that only its history made (until a regrid rebuilds the grid).
    ! The support flags of the kept patches enter check_child_required, so the rule is iterated from the box rule to
    ! its fixed point (the kept set only grows). It ends when the global count is unchanged, or when no newly kept patch
    ! holds a restricted node (the sources, and so the flags, are those of the last pass: usually after two passes);
    ! supp_flag then holds the flags of the final kept set. Collective (a reduction and a flag merge per pass)
    implicit none
    type(Int_Array), intent(inout) :: keep(:)

    integer              :: c, cp, d, iter, j, l, n_prev, p, p_chd, p_par, n_loc(2)
    logical              :: req(2,min_level-1:max_level), k
    logical, allocatable :: kept(:)
    type(Int_Array)      :: kp(size(grid)) ! the kept patches of the previous pass (1 if kept)

    req = pole_ring_required ()
    supp_valid = .false.
    n_prev   = -1
    do iter = 1, 50
       n_loc = 0
       do d = 1, size(grid)
          call init (keep(d), grid(d)%mask_n%length)
          allocate (kept(grid(d)%patch%length))
          do p = 1, grid(d)%patch%length
             kept(p) = grid(d)%patch%elts(p)%level <= min_level
          end do
          do l = min_level, level_end-1
             do j = 1, grid(d)%lev(l)%length
                p_par = grid(d)%lev(l)%elts(j)
                if (.not. kept(p_par+1)) cycle
                do c = 1, N_CHDRN
                   p_chd = grid(d)%patch%elts(p_par+1)%children(c)
                   if (p_chd <= 0) cycle
                   k = check_child_required (grid(d), p_par, c-1)
                   do cp = SOUTHEAST, NORTHWEST, 2
                      if (c /= cp-4 .or. grid(d)%neigh(cp) /= POLE) cycle
                      if (is_penta (grid(d), p_par, cp-1)) k = req(cp/2-2,l+1)
                   end do
                   kept(p_chd+1) = k
                end do
             end do
          end do
          do p = 1, grid(d)%patch%length
             keep(d)%elts(grid(d)%patch%elts(p)%elts_start+1:grid(d)%patch%elts(p)%elts_start+PATCH_SIZE**2) = &
                  merge (2, 1, kept(p))
          end do
          n_loc(1) = n_loc(1) + count (kept)
          if (iter > 1) then ! newly kept patches with a restricted node (new sources)
             do p = 1, grid(d)%patch%length
                if (kept(p) .and. kp(d)%elts(p) == 0) then
                   if (supp_restricted (grid(d), p-1)) n_loc(2) = n_loc(2) + 1
                end if
             end do
          end if
          call init (kp(d), grid(d)%patch%length)
          kp(d)%elts(1:grid(d)%patch%length) = merge (1, 0, kept)
          deallocate (kept)
       end do
       n_loc = sum_int (n_loc)
       if (n_loc(1) == n_prev .or. (iter > 1 .and. n_loc(2) == 0)) exit
       if (iter == 50) error stop "kept_storage: the kept set did not converge"
       n_prev = n_loc(1)
       call supp_flags_compute (.true., keep)
    end do
  end subroutine kept_storage


  function check_child_required (dom, p_par, c) result(val)
    ! Determines where child (finer grid) is required: the box rule (box_required), or a flux-restriction support flag
    ! in the quadrant (supp_quadrant)
    implicit none

    type(Domain), intent(in) :: dom
    integer,      intent(in) :: c, p_par
    logical                  :: val

    val = box_required (dom, p_par, c)
    if (.not. val) val = supp_quadrant (dom, p_par, c)
  end function check_child_required


  function box_required (dom, p_par, c) result(val)
    ! Determines where child (finer grid) is required based on mask value for parent
    ! child is required if parent node is in the adjacent zone or parent edge can be obtained by restriction
    
    implicit none
    
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: c, p_par
    logical                  :: val

    integer :: j0, j_par, i0, i_par, id_par
    integer :: st, en
    integer :: offs_par(N_BDRY+1) 
    integer :: dims_par(2,N_BDRY+1)
    logical :: required

    st = -BDRY_THICKNESS
    en =  BDRY_THICKNESS

    call get_offs_Domain (dom, p_par, offs_par, dims_par)

    do j0 = st + 1, PATCH_SIZE/2 + en
       j_par = j0 - 1 + chd_offs(2,c+1)
       do i0 = st + 1, PATCH_SIZE/2 + en
          i_par = i0 - 1 + chd_offs(1,c+1)
          
          id_par = idx (i_par, j_par, offs_par, dims_par) 

          required = dom%mask_n%elts(id_par+1) >= ADJSPACE .or. maxval (dom%mask_e%elts(id_edge(id_par))) >= RESTRCT 

          if (required) then
             val = .true.
             return
          end if
       end do
    end do
    val = .false.
  end function box_required


  function supp_quadrant (dom, p_par, c) result(val)
    ! .true. if a parent node of quadrant c of patch p_par carries a support flag (supp_flag), while the flags are valid
    implicit none

    type(Domain), intent(in) :: dom
    integer,      intent(in) :: c, p_par
    logical                  :: val

    integer :: i, j, id
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    val = .false.
    if (.not. supp_valid) return
    call get_offs_Domain (dom, p_par, offs, dims)
    do j = chd_offs(2,c+1), chd_offs(2,c+1) + PATCH_SIZE/2 - 1
       do i = chd_offs(1,c+1), chd_offs(1,c+1) + PATCH_SIZE/2 - 1
          id = idx (i, j, offs, dims)
          if (id+1 > size (supp_flag(dom%id+1)%elts)) cycle
          if (supp_flag(dom%id+1)%elts(id+1) == 1) then
             val = .true.
             return
          end if
       end do
    end do
  end function supp_quadrant


  subroutine supp_setup
    ! Builds supp_reach once: (a, b, e) is set if a parent node at offset (a, b) from a parent node
    ! with a restricted edge e has a child that the restriction marks (mask_mod mask_support_ring: the nodes within hex
    ! distance RING_NODE of a SUPP node, and the owners of edges with an endpoint there, offsets -RING_NODE-1..RING_NODE).
    ! A child at child offset x belongs to the quadrant of parent floor(x/2) in this Domain's frame, but a child at an
    ! edge midpoint may belong to either endpoint's quadrant in another Domain's frame: both are flagged
    implicit none

    integer            :: e, n, ox, oy, r, x, y, a, b
    integer, parameter :: STEP(2,RT:UP) = reshape ([1,0, 1,1, 0,1], [2,3]) ! the far endpoint of edge RT, DG, UP

    if (supp_init) return
    supp_init = .true.

    supp_reach = .false.
    do r = RT, UP
       do n = 1, N_SUPP
          do oy = -RING_NODE-1, RING_NODE
             do ox = -RING_NODE-1, RING_NODE
                if (min (hex_dist (ox, oy), minval ([(hex_dist (ox+STEP(1,e), oy+STEP(2,e)), e = RT, UP)])) > RING_NODE) cycle
                x = SUPP(1,n,r) + ox; y = SUPP(2,n,r) + oy
                do b = floor (y/2.0), ceiling (y/2.0)
                   do a = floor (x/2.0), ceiling (x/2.0)
                      supp_reach(a,b,r) = .true.
                   end do
                end do
             end do
          end do
       end do
    end do
  end subroutine supp_setup


  subroutine supp_flags_compute (kept_only, keep)
    ! supp_flag from the restricted parent nodes (mask_mod restricted_edges) of every patch below max_level and its
    ! halo, the sources of mask_mod restriction_flags: a Domain marks the children of halo parents too, and near a Domain
    ! corner only a third Domain holds both the edge and the quadrant. kept_only: not at nodes of own patches that a
    ! save does not keep (keep = 1), as restriction_flags. Then merged to the owners. Collective; sets supp_valid
    implicit none
    logical,                   intent(in) :: kept_only
    type(Int_Array), optional, intent(in) :: keep(:)

    integer, parameter :: B1 = BDRY_THICKNESS, B2 = BDRY_THICKNESS + 3 ! the halo of the sources, and of the flags they set
    integer :: a, b, d, e, i, id, j, p
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    integer :: ids(-B2:PATCH_SIZE-1+B2,-B2:PATCH_SIZE-1+B2) ! the node at (i, j) of the patch, -1 if not stored
    logical :: ids_set

    call supp_setup
    supp_valid = .false.

    if (allocated (supp_flag)) deallocate (supp_flag)
    allocate (supp_flag(size(grid)))
    do d = 1, size(grid)
       call init (supp_flag(d), grid(d)%mask_n%length)
       do p = 1, grid(d)%patch%length
          if (grid(d)%patch%elts(p)%level >= max_level) cycle
          call get_offs_Domain (grid(d), p-1, offs, dims)
          ids_set = .false.
          do j = -B1, PATCH_SIZE-1+B1
             do i = -B1, PATCH_SIZE-1+B1
                if (.not. stored (i, j, dims)) cycle
                id = idx (i, j, offs, dims)
                if (kept_only) then
                   if (keep(d)%elts(id+1) == 1) cycle
                end if
                if (.not. restricted_edges (grid(d), id)) cycle
                if (.not. ids_set) then
                   do b = -B2, PATCH_SIZE-1+B2
                      do a = -B2, PATCH_SIZE-1+B2
                         ids(a,b) = -1
                         if (stored (a, b, dims)) ids(a,b) = idx (a, b, offs, dims)
                      end do
                   end do
                   ids_set = .true.
                end if
                do e = RT, UP
                   if (.not. restricted_edge (grid(d), EDGE*id+e)) cycle
                   do b = -3, 3
                      do a = -3, 3
                         if (supp_reach(a,b,e) .and. ids(i+a,j+b) >= 0) supp_flag(d)%elts(ids(i+a,j+b)+1) = 1
                      end do
                   end do
                end do
             end do
          end do
       end do
    end do
    call merge_halo_marks (supp_flag)
    supp_valid = .true.
  end subroutine supp_flags_compute


  logical function supp_restricted (dom, p)
    ! Whether patch p, below max_level, holds a node with a restricted edge (a source of supp_flags_compute)
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: p

    integer :: i, id, j
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    supp_restricted = .false.
    if (dom%patch%elts(p+1)%level >= max_level) return
    call get_offs_Domain (dom, p, offs, dims)
    do j = 0, PATCH_SIZE-1
       do i = 0, PATCH_SIZE-1
          id = idx (i, j, offs, dims)
          if (restricted_edges (dom, id)) then
             supp_restricted = .true.
             return
          end if
       end do
    end do
  end function supp_restricted


  subroutine supp_refresh
    ! Recomputes the kept set and its support flags on the current masks (the save calls it before dump_domain).
    ! Collective
    implicit none
    type(Int_Array), allocatable :: keep(:)

    allocate (keep(size(grid)))
    call kept_storage (keep)
    deallocate (keep)
  end subroutine supp_refresh
  

  function box_marked (dom, p_par, c, marked, bdry_marked) result(val)
    ! .false. only if check_child_required (dom, p_par, c) is .false.: no patch that the child's box of parent nodes
    ! reaches holds a node with mask_n >= ADJSPACE or an edge with mask_e >= RESTRCT. The box covers up to nine patches
    ! (the parent and its neighbours, or their boundary patches). Whether one holds a mark is computed over its whole
    ! storage, a superset of the box, once per refine (marked, bdry_marked: -1 not yet known, 0 no, 1 yes). A box part
    ! that reads outside its patch's storage, or a missing neighbour, gives .true., and so the full test. Valid while
    ! refine's first loop runs: refine_patch1 adds patches but changes no mask or neighbour of an existing patch
    implicit none

    type(Domain), intent(in)    :: dom
    integer,      intent(in)    :: c, p_par
    integer,      intent(inout) :: marked(:), bdry_marked(:)
    logical                     :: val

    integer :: a, b, i_lo, i_hi, j_lo, j_hi, id_lo, id_hi, n, r, sz
    integer :: i_rng(2,3), j_rng(2,3)
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    ! region (a, b) of the box: a, b = 1 below 0, 2 in 0:PATCH_SIZE-1, 3 above, for i and j; 0 is the patch itself
    integer, parameter :: region(3,3) = reshape ([IJMINUS, JMINUS, IPLUSJMINUS, WEST, 0, EAST, IMINUSJPLUS, NORTH, NORTHEAST], &
         [3, 3])

    val = .true.

    call get_offs_Domain (dom, p_par, offs, dims)

    i_lo = chd_offs(1,c+1) - BDRY_THICKNESS
    i_hi = chd_offs(1,c+1) + PATCH_SIZE/2 + BDRY_THICKNESS - 1
    j_lo = chd_offs(2,c+1) - BDRY_THICKNESS
    j_hi = chd_offs(2,c+1) + PATCH_SIZE/2 + BDRY_THICKNESS - 1

    i_rng(:,1) = [i_lo, min (i_hi, -1)]
    i_rng(:,2) = [max (i_lo, 0), min (i_hi, PATCH_SIZE-1)]
    i_rng(:,3) = [max (i_lo, PATCH_SIZE), i_hi]
    j_rng(:,1) = [j_lo, min (j_hi, -1)]
    j_rng(:,2) = [max (j_lo, 0), min (j_hi, PATCH_SIZE-1)]
    j_rng(:,3) = [max (j_lo, PATCH_SIZE), j_hi]

    do b = 1, 3
       if (j_rng(1,b) > j_rng(2,b)) cycle
       do a = 1, 3
          if (i_rng(1,a) > i_rng(2,a)) cycle
          r = region(a,b)
          if (r == 0) then
             sz = PATCH_SIZE**2
             n  = p_par
          else
             n = dom%patch%elts(p_par+1)%neigh(r)
             if (n == 0) return
             sz = dims(1,r+1) * dims(2,r+1)
          end if
          ! the box part reads nodes id_lo to id_hi at most (idx grows with i and with j in a region)
          id_lo = idx (i_rng(1,a), j_rng(1,b), offs, dims)
          id_hi = idx (i_rng(2,a), j_rng(2,b), offs, dims)
          if (id_lo < offs(r+1) .or. id_hi >= offs(r+1) + sz) return
          if (r == 0 .or. n > 0) then
             if (n+1 > size(marked)) return
             if (marked(n+1) < 0) marked(n+1) = storage_mark (dom, offs(r+1), sz)
             if (marked(n+1) == 1) return
          else
             if (-n+1 > size(bdry_marked)) return
             if (bdry_marked(-n+1) < 0) bdry_marked(-n+1) = storage_mark (dom, offs(r+1), sz)
             if (bdry_marked(-n+1) == 1) return
          end if
       end do
    end do
    val = .false.
  end function box_marked


  integer function storage_mark (dom, start, sz)
    ! 1 if a node start to start+sz-1 has mask_n >= ADJSPACE or one of its edges has mask_e >= RESTRCT (as in
    ! check_child_required), else 0
    implicit none

    type(Domain), intent(in) :: dom
    integer,      intent(in) :: start, sz

    storage_mark = 0
    if (any (dom%mask_n%elts(start+1:start+sz) >= ADJSPACE) .or. &
         any (dom%mask_e%elts(EDGE*start+1:EDGE*(start+sz)) >= RESTRCT)) storage_mark = 1
  end function storage_mark


  function side (dom, p, s) result(val)
    
    implicit none
    
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: p, s
    integer                  :: val
    
    integer :: n

    n = dom%patch%elts(p+1)%neigh(s+1)
    if (n >= 0) then
       val = -s - 1
       return
    else
       val = dom%bdry_patch%elts(-n+1)%side
       return
    end if
  end function side
  

  subroutine connect_cousin (dom, p_par, p_chd, s_par, s_chd, c)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: c, p_par, p_chd, s_par, s_chd

    integer :: n, typ
    
    !  c: which child on neighbour

    n = dom%patch%elts(p_par+1)%neigh(s_par+1)
    if (n < 0) then
       n = -n
       typ = dom%bdry_patch%elts(n+1)%side
       if (.not. s_chd == typ - 1) return
       if (dom%neigh(typ) == POLE) then
          call connect_pole (dom, n, p_chd, s_par)
          return
       end if
       call append (dom%send_pa_all, n)
       call append (dom%send_pa_all, c)
       call append (dom%send_pa_all, p_chd)
       call append (dom%send_pa_all, s_par)
    end if
  end subroutine connect_cousin
  

  subroutine connect_pole (dom, n, p_chd, s_par)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: n, p_chd, s_par

    integer :: i
    do i = 1, 2
       call append (dom%send_pa_all, n)
       call append (dom%send_pa_all, i - 1)
       call append (dom%send_pa_all, p_chd)
       call append (dom%send_pa_all, s_par)
    end do
  end subroutine connect_pole
  

  subroutine connect_children (dom, p_par)
    ! children of patch `p_par` are connected to neighbours on same level if they exist
    !        and temporary boundaries are removed
    !        considers the case that not all four children are present
    ! update: still used to connect old patches to new patches (new patches already connected now)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par

    integer :: children(N_CHDRN)
    integer :: c, n_chd, n_tmp, p_chd, s

    children = dom%patch%elts(p_par+1)%children
    do c = 1, N_CHDRN
       p_chd = children(c)
       if (p_chd == 0) cycle
       do s = 1, N_BDRY
          n_tmp = dom%patch%elts(p_chd+1)%neigh(s)
          if (n_tmp >= 1) cycle ! already connected
          n_chd = find_neigh_patch_Domain(dom, p_par, c-1, s-1)
          if (n_chd == 0) then
             cycle
          else
             if (.not. n_chd == n_tmp) then
                dom%offs_stored = .false.
                dom%bdry_patch%elts(-n_tmp+1)%side = 0
                dom%patch%elts(p_chd+1)%neigh(s) = n_chd
             end if
          end if
       end do
    end do
  end subroutine connect_children
  

  subroutine set_areas (dom, id, val)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: id
    real(dp),     intent(in)    :: val(7)

    real(dp) :: area(4), split(2)

    area  = val(1:4)
    split = val(5:6)
    if (id < 0) then ! rotated neighbour: split(1:2) belong to a(3:4) and are swapped with them
       area  = (/area(2), area(1), area(4), area(3)/)
       split = (/split(2), split(1)/)
    end if

    dom%overl_areas%elts(abs(id) + 1)%a     = area
    dom%overl_areas%elts(abs(id) + 1)%split = split
    dom%areas%elts(abs(id) + 1)%hex_inv     = val(7)
  end subroutine set_areas
  

  subroutine get_areas (dom, id, val)
    
    implicit none
    
    type(Domain), intent(in)  :: dom
    integer,      intent(in)  :: id
    real(dp),     intent(out) :: val(7)
    
    real(dp)  :: area(7)

    area = 0.0_dp
    
    area(1:4) = dom%overl_areas%elts(id+1)%a
    area(5:6) = dom%overl_areas%elts(id+1)%split
    area(7)   = dom%areas%elts(id+1)%hex_inv
    val       = area
    return
  end subroutine get_areas
  

  subroutine area_post_comm (dom, p, c, offs, dims, zlev)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: c, p, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    if (c == IPLUSJMINUS) then
       id = idx (PATCH_SIZE, -1, offs, dims)
       dom%overl_areas%elts(id+1)%a = 0.0_dp
    end if
    if (c == IMINUSJPLUS) then
       id = idx (-1, PATCH_SIZE, offs, dims)
       dom%overl_areas%elts(id+1)%a = 0.0_dp
    end if
  end subroutine area_post_comm
  

  subroutine attach_bdry (dom, p_par, c, s, side)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_par, c, s, side

    integer :: n_chd, p_chd

    n_chd = find_neigh_patch_Domain(dom, p_par, c, s)

    if (n_chd == 0) n_chd = - add_bdry_patch_Domain (dom, side)

    p_chd = dom%patch%elts(p_par+1)%children(c+1)
    dom%offs_stored = .false.
    dom%patch%elts(p_chd+1)%neigh(s+1) = n_chd
  end subroutine attach_bdry
  

  subroutine fill_up_level
    ! Fills up level level_start+1 and increases level_start
    
    implicit none
    
    integer :: d, j, p_par, c, p_chd

    do d = 1, size(grid)
       do j = 1, grid(d)%lev(level_start)%length
          p_par = grid(d)%lev(level_start)%elts(j)
          do c = 1, N_CHDRN
             p_chd = grid(d)%patch%elts(p_par+1)%children(c)
             if (p_chd == 0) call refine_patch (grid(d), p_par, c-1)
          end do
       end do
    end do
    call post_refine
    level_start = level_start+1
  end subroutine fill_up_level
  

  subroutine refine_patch (dom, p, c0)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, c0

    call refine_patch1 (dom, p, c0)
    call refine_patch2 (dom, p, c0)
  end subroutine refine_patch

  
end module refine_patch_mod

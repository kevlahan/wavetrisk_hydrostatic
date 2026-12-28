module mask_mod
  ! Module containing routines that define masks on adaptive grid.
  ! (required by adapt_mod and refine_patch_mod)

  use kind_mod,       only : dp
  use comm_mpi_mod,   only : comm_masks_mpi, merge_halo_marks, sync_pole_masks
  use dyn_arrays,     only : extend, init, Int_Array
  use domain_mod,     only : Domain, grid, wav_coeff, idx, id_edge
  use domain_ops_mod, only : apply_bdry, apply_interscale, apply_onescale, apply_onescale__int
  use patch_mod,      only : PATCH_SIZE
  
  use shared_mod, only : ROOT_LEVEL
  use shared_mod, only : ADJSPACE, ADJZONE, BDRY_THICKNESS, EDGE, N_BDRY, TOLRNZ, RT, DG, UP, TRSK, RESTRCT, ZERO, z_null, &
       CARRIER, IJMINUS, IJPLUS, IMINUS, IMINUSJPLUS, IPLUS, IPLUSJMINUS, JMINUS, JPLUS, &
       min_level, Laplace_rotu, Laplace_sclr, level_fill, S_VELO, FROZEN, NONE, level_start, level_end, max_level, &
       zlevels, scalars, threshold, radius

  
  private
  public :: init_masks_zero, mask_active, mask_adj_child, mask_adj_same_scale, mask_restrict_same_scale, mask_adj_finer_scale
  public :: init_masks, mask_carriers, mask_second_neighbours, complete_masks, mask_trsk
  public :: N_SUPP, RING_NODE, SUPP, hex_dist, stored ! also refine_patch_mod supp_setup

  ! mask_restriction_support, per Domain, at every level: the nodes whose scalar trends a flux restriction reads
  ! (support, 1 if flagged), and the nodes and edges to be labelled TRSK (mark_n, mark_e, 1 if marked)
  type(Int_Array), allocatable :: support(:), mark_n(:), mark_e(:)
  type(Int_Array), pointer     :: kept(:) => null() ! the patches a save keeps: 2 (kept), 1 (not kept), 0 (halo)

  ! mask_carriers, per Domain, at the level being marked: the nodes to be labelled CARRIER (1 if marked)
  type(Int_Array), allocatable :: carry(:)

  ! The flux restriction of the edges of a parent node reads the scalar trends (divergences) of these N_SUPP child
  ! nodes, as offsets from the child base (i_chd, j_chd): for each child edge, RT at (1,0), DG at (1,1), UP at (0,1),
  ! its node and the nodes mz, pz, mp, pp, pm, mm, mm2, pm2, pp2, mp2 of multi_level_mod coarse_factors. It also reads
  ! the fluxes of the edges of its stencils (get_indices), whose endpoints all lie within hex distance 2 of the child
  ! base. A node whose divergence is read needs the operators within hex distance RING_NODE of it (mask_support_ring).
  ! Hex distance: the number of grid steps (E, NE, N and their opposites) between two nodes, max (|di|, |dj|, |di-dj|).
  ! It is the same in every Domain's frame; an index box is not (it reaches twice as far along (1,-1))
  integer, parameter :: N_SUPP = 20, RING_NODE = 2
  integer, parameter :: SUPP(2,N_SUPP) = reshape ([-2,-2, -2,0, -2,2, -1,0, -1,1, 0,-2, 0,-1, 0,0, 0,1, 0,2, &
       1,-1, 1,0, 1,1, 1,2, 2,-2, 2,0, 2,1, 2,2, 2,4, 4,2], [2,N_SUPP])
  
contains

  
  subroutine init_masks_zero
    ! Initialize all node and edge masks to ZERO at finer scales
    implicit none
    integer :: l

    do l = level_start+1, level_end
       call apply_onescale__int (set_masks, l, z_null, -BDRY_THICKNESS, BDRY_THICKNESS, ZERO)
    end do
  end subroutine init_masks_zero

  
  subroutine mask_active
    ! Determine active mask
    implicit none
    integer :: l

    ! The wavelets' halos are not exchanged. mask_tol_vars sets a mask from the wavelets of its own node and edges only, so
    ! what it sets in the halo is not reliable; comm_masks_mpi replaces it by the owner's mask before anything reads it: at
    ! level l+1 before the parent passes of level l, and at every level at the end

    ! Set active grid at finest scale
    call apply_onescale (mask_tol_vars, level_end, z_null, 0, 1)

    ! Set active grid at coarser scales
    do l = level_end-1, level_start, -1
       call comm_masks_mpi (l+1) ! the parent passes below read the masks of halo children
       call apply_onescale (mask_tol_vars, l, z_null, -1, 2)

       ! Add  parents to active mask at scale l if any of 6 child neighbours at scale l+1 are in active mask
       call apply_interscale (mask_parent_nodes, l, z_null, 0, 1) ! also modifies child mask
       call apply_interscale (mask_parent_edges, l, z_null, 0, 0)
    end do
    call comm_masks_mpi (NONE) ! also level_start, whose halos nothing reads before
  end subroutine mask_active

  
  subroutine mask_adj_same_scale
    ! Add nearest neighbour wavelets of active nodes and edges at same scale
    implicit none
    integer :: l

    do l = level_start, level_end
       call apply_onescale (mask_adj_same_scale_nodes_edges, l, z_null, 0, 1)
    end do
    call comm_masks_mpi (NONE)
  end subroutine mask_adj_same_scale

  
  subroutine mask_restrict_same_scale
    ! Needed if bdry is only 2 layers for scenario:
    ! scalar wavelet coefficient > threshold @ PATCH_SIZE + 2 => flux restr @ PATCH_SIZE + 1
    ! => patch needed (contains flux for corrective part of R_F)
    implicit none
    integer :: l

    do l = level_start, min (level_end, max_level-1)
       call apply_onescale (mask_restrict_flux, l, z_null, 0, 0)
    end do
    call comm_masks_mpi (NONE)
  end subroutine mask_restrict_same_scale

  
  subroutine mask_adj_finer_scale
    ! Add adjacent mask at finer scale
    ! The child passes at level l read level l and write levels l and l+1; mask_edges_if_both_nodes at level l+1 reads
    ! and writes level l+1 only. So running the child passes of all levels first, then one exchange of levels
    ! level_start+1 .. level_end, gives the same masks as an exchange of each level between the passes.
    implicit none
    integer :: l

    do l = level_end-1, level_start, -1
       call apply_interscale (mask_adj_child,           l,   z_null,  0, 1)
       call apply_interscale (mask_adj_child_halo,      l,   z_null, -1, 0)
    end do

    ! mask_edges_if_both_nodes reads the node masks of halo children
    if (level_start < level_end) call comm_masks_mpi (level_start+1, level_end)

    do l = level_end-1, level_start, -1
       call apply_onescale   (mask_edges_if_both_nodes, l+1, z_null,  0, 0)
    end do
    call comm_masks_mpi (NONE)
  end subroutine mask_adj_finer_scale

  
  subroutine complete_masks
    ! Ensure consistency between node and edge masks
    implicit none
    integer :: l

    do l = level_end-1, level_start+1, -1
       call apply_interscale (mask_edges_consist,  l, z_null, 0, 1) ! adds child/parent edge to adjacent mask if any of neighbour edges in adjacent mask
       call comm_masks_mpi (l+1)
       call apply_interscale (mask_edges_consist2, l, z_null, 0, 0) ! adds parent edge to adjacent mask if any of second neighbour child edges in adjacent mask
       call comm_masks_mpi (l)
    end do

    ! The passes after this block read and write levels level_start+1 .. level_end only: level_start goes with the final
    ! exchange
    if (level_start < level_end) then
       call apply_interscale (mask_edges_consist, level_start, z_null, 0, 1) 
       call comm_masks_mpi (level_start+1)
    end if

    do l = level_end-1, level_start+1, -1
       call apply_onescale   (mask_nodes_if_all_edges, l+1, z_null, 0, 1) ! add node to adjacent mask if all neighbour edges in adjacent mask
       call apply_interscale (prolong_node_adjzone,    l,   z_null, 0, 1) ! add parent to adjacent mask if child is in adjacent mask
    end do
    if (level_start+1 <= level_end) call apply_onescale (mask_nodes_if_all_edges, level_start+1, z_null, 0, 1)
    call comm_masks_mpi (NONE) 
  end subroutine complete_masks

  
  subroutine mask_tol_vars (dom, i, j, zlev, offs, dims)
    ! Add nodes/edges to active mask
    ! (do not adapt on soil layers zmin<=k<=0)
    use utils_mod
    implicit none
    type(Domain), intent(inout) :: dom
    integer, intent(in) :: i, j, zlev
    integer, dimension(N_BDRY+1), intent(in) :: offs
    integer, dimension(2,N_BDRY+1), intent(in) :: dims

    integer  :: d, e, id, id_e, id_i, k, l, v
    real(dp) :: wc
    logical  :: active

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_i = id + 1
    l    = dom%level%elts(id_i)

    if (dom%mask_n%elts(id_i) == FROZEN) return

    ! Scalars
    active = .false.
    do k = 1, zlevels
       do v = scalars(1), scalars(2)
          wc = wav_coeff(v,k)%data(d)%elts(id_i)
          
          if (abs (wc) >= threshold(v,k) .or. l < level_fill) active = .true.
       end do
    end do

    if (active) then
       dom%mask_n%elts(id_i) = TOLRNZ
    else
       if (dom%mask_n%elts(id_i) > ADJZONE) dom%mask_n%elts(id_i) = ADJZONE
    end if

    ! Vectors
    do e = 1, EDGE
       id_e = EDGE*id + e

       active = .false.
       do k = 1, zlevels
          wc = wav_coeff(S_VELO,k)%data(d)%elts(id_e)
          
          if (abs (wc) >= threshold(S_VELO,k) .or. l < level_fill) active = .true.
       end do

       if (active) then
          dom%mask_e%elts(id_e) = TOLRNZ
       else
          if (dom%mask_e%elts(id_e) > ADJZONE) dom%mask_e%elts(id_e) = ADJZONE
       end if
    end do
  end subroutine mask_tol_vars

  
  subroutine mask_parent_nodes (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Add parent node to active mask if any of its 6 child neighbours is in active mas
    ! (also ensures child is added to active mask if its direct parent is made active)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_par, id_chd, idN_chd, idE_chd, idNE_chd, idSW_chd, idS_chd, idW_chd

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW_chd  = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idSW_chd = idx (i_chd-1, j_chd-1, offs_chd, dims_chd)
    idS_chd  = idx (i_chd,   j_chd-1, offs_chd, dims_chd)

    if ( dom%mask_n%elts(idE_chd +1) == TOLRNZ .or. &
         dom%mask_n%elts(idNE_chd+1) == TOLRNZ .or. &
         dom%mask_n%elts(idN_chd +1) == TOLRNZ .or. &
         dom%mask_n%elts(idW_chd +1) == TOLRNZ .or. &
         dom%mask_n%elts(idSW_chd+1) == TOLRNZ .or. &
         dom%mask_n%elts(idS_chd +1) == TOLRNZ ) then

       call set_at_least (dom%mask_n%elts(id_par+1), TOLRNZ)
       call set_at_least (dom%mask_n%elts(id_chd+1), TOLRNZ) ! ensure child is in active zone if parent is
    end if
  end subroutine mask_parent_nodes

  
  subroutine mask_parent_edges (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Add parent edge to active mask if any of its 6 child neighbours is in active mask
     
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_chd, id_par, idE_chd, idN_chd, idNE_chd, idNW_chd, idS_chd, idSE_chd, idW_chd

    id_par = idx (i_par, j_par, offs_par, dims_par) 
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd) 

    ! Three neighbours of child node
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW_chd  = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idS_chd  = idx (i_chd,   j_chd-1, offs_chd, dims_chd)
    idNW_chd = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idSE_chd = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)

    ! Check six child edges neighbouring each parent edge to see if at least one is active
    if ( dom%mask_e%elts(EDGE*id_chd  +RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_chd +RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idS_chd +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_chd +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_chd +UP+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idSE_chd+UP+1) == TOLRNZ ) &
         call set_at_least (dom%mask_e%elts(EDGE*id_par+RT+1), TOLRNZ)

    if ( dom%mask_e%elts(EDGE*idN_chd +RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idNE_chd+RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_chd  +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idNE_chd+DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idNE_chd+UP+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_chd +UP+1) == TOLRNZ ) &
         call set_at_least(dom%mask_e%elts(EDGE*id_par+DG+1), TOLRNZ)

    if ( dom%mask_e%elts(EDGE*idN_chd +RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idNW_chd+RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN_chd +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idW_chd +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_chd  +UP+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN_chd +UP+1) == TOLRNZ ) &
         call set_at_least (dom%mask_e%elts(EDGE*id_par+UP+1), TOLRNZ)
  end subroutine mask_parent_edges

  
  subroutine mask_adj_same_scale_nodes_edges (dom, i, j, zlev, offs, dims)
    ! Add nearest neighbours of active nodes/edges at same scale to adjacent ask
    ! (at least one of 6 neighbouring nodes/edges must be active)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idN, idNE, idS, idW, idSW

    id  = idx (i, j, offs, dims)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    idS  = idx (i,   j-1, offs, dims)

    ! Add node to adjacent mask if at least one of 6 neighbouring nodes is in active mask
    if ( dom%mask_n%elts(idE +1) == TOLRNZ .or. &
         dom%mask_n%elts(idNE+1) == TOLRNZ .or. &
         dom%mask_n%elts(idN +1) == TOLRNZ .or. &
         dom%mask_n%elts(idW +1) == TOLRNZ .or. &
         dom%mask_n%elts(idSW+1) == TOLRNZ .or. &
         dom%mask_n%elts(idS +1) == TOLRNZ ) &
         call set_at_least (dom%mask_n%elts(id+1), ADJSPACE)
    
    ! Add edges to adjacent mask if at least one of 4 neighouring edges is in active mask
    if ( dom%mask_e%elts(EDGE*id +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idS+UP+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idS+DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE+UP+1) == TOLRNZ ) &
         call set_at_least (dom%mask_e%elts(EDGE*id+RT+1), ADJSPACE)

    if ( dom%mask_e%elts(EDGE*id +UP+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id +RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE+UP+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN+RT+1) == TOLRNZ ) &
         call set_at_least (dom%mask_e%elts(EDGE*id+DG+1), ADJSPACE)

    if ( dom%mask_e%elts(EDGE*id +DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idW+RT+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idW+DG+1) == TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN+RT+1) == TOLRNZ ) &
         call set_at_least (dom%mask_e%elts(EDGE*id+UP+1), ADJSPACE)
  end subroutine mask_adj_same_scale_nodes_edges

  
  subroutine mask_restrict_flux (dom, i_par, j_par, zlev, offs_par, dims_par)
    ! Add edges required for flux restriction
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1)
   
    integer :: id_par, idE_par, idN_par, idNE_par

    id_par = idx (i_par, j_par, offs_par, dims_par)
    
    idE_par  = idx (i_par+1, j_par,   offs_par, dims_par)
    idNE_par = idx (i_par+1, j_par+1, offs_par, dims_par)
    idN_par  = idx (i_par,   j_par+1, offs_par, dims_par)

    if (dom%mask_n%elts(id_par+1) >= ADJSPACE) then
       call set_at_least (dom%mask_e%elts(EDGE*id_par+RT+1), RESTRCT)
       call set_at_least (dom%mask_e%elts(EDGE*id_par+DG+1), RESTRCT)
       call set_at_least (dom%mask_e%elts(EDGE*id_par+UP+1), RESTRCT)
    else
       if (dom%mask_n%elts(idE_par +1) >= ADJSPACE) call set_at_least (dom%mask_e%elts(EDGE*id_par+RT+1), RESTRCT)
       if (dom%mask_n%elts(idNE_par+1) >= ADJSPACE) call set_at_least (dom%mask_e%elts(EDGE*id_par+DG+1), RESTRCT)
       if (dom%mask_n%elts(idN_par +1) >= ADJSPACE) call set_at_least (dom%mask_e%elts(EDGE*id_par+UP+1), RESTRCT)
    end if
  end subroutine mask_restrict_flux

  
  subroutine mask_adj_child_halo (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! mask_adj_child marks children up to two cells from an active parent. From a parent in the last row or column of a
    ! Domain, the marks two cells across (idN2E, id2NE) land in the neighbouring Domain's halo copy, which the mask
    ! exchange overwrites. Make those two marks from this Domain's halo parents (row or column -1) instead: they reach
    ! its own children (row or column 0).
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    if (i_chd >= 0 .and. j_chd >= 0) return ! not a halo parent
    if (dom%mask_n%elts(idx (i_par, j_par, offs_par, dims_par)+1) < TOLRNZ) return

    if (i_chd < 0 .and. j_chd >= 0) call set_at_least (dom%mask_n%elts(idx (i_chd+2, j_chd+1, offs_chd, dims_chd)+1), ADJZONE)
    if (j_chd < 0 .and. i_chd >= 0) call set_at_least (dom%mask_n%elts(idx (i_chd+1, j_chd+2, offs_chd, dims_chd)+1), ADJZONE)
  end subroutine mask_adj_child_halo


  subroutine mask_adj_child (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Add nearest node/edge child neighbours at finer scale to adjacent mask if parent is active
    ! (includes some edge->node and node->edge cross masking)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_par, idS_par, idW_par, idSW_par, idE_par, idN_par, idNE_par
    integer :: id_chd, idE_chd, idNE_chd, idN2E_chd, id2NE_chd, idN_chd, idW_chd, idNW_chd
    integer :: idS2W_chd, idSW_chd, idS_chd, id2SW_chd, idSE_chd

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    id_par = idx (i_par, j_par, offs_par, dims_par)
    
    idE_chd   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idW_chd   = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idSW_chd  = idx (i_chd-1, j_chd-1, offs_chd, dims_chd)
    idS_chd   = idx (i_chd,   j_chd-1, offs_chd, dims_chd)

    idNW_chd  = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idSE_chd  = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)
    
    idN2E_chd = idx (i_chd+2, j_chd+1, offs_chd, dims_chd)
    id2NE_chd = idx (i_chd+1, j_chd+2, offs_chd, dims_chd)
    id2SW_chd = idx (i_chd-1, j_chd-2, offs_chd, dims_chd)
    idS2W_chd = idx (i_chd-2, j_chd-1, offs_chd, dims_chd)

    idE_par  = idx (i_par+1, j_par,   offs_par, dims_par)
    idNE_par = idx (i_par+1, j_par+1, offs_par, dims_par)
    idN_par  = idx (i_par,   j_par+1, offs_par, dims_par)
    idW_par  = idx (i_par-1, j_par,   offs_par, dims_par)
    idSW_par = idx (i_par-1, j_par-1, offs_par, dims_par)
    idS_par  = idx (i_par,   j_par-1, offs_par, dims_par)
  
    if (dom%mask_n%elts(id_par+1) >= TOLRNZ) then
       ! Nearest neighbour nodes in same cell at finer scale
       call set_at_least (dom%mask_n%elts(id_chd  +1),  ADJZONE)
       call set_at_least (dom%mask_n%elts(idE_chd+ 1),  ADJZONE)
       call set_at_least (dom%mask_n%elts(idNE_chd+1),  ADJZONE)
       call set_at_least (dom%mask_n%elts(idN_chd +1),  ADJZONE)

       ! Needed for prolongation of scalars
       call set_at_least (dom%mask_n%elts(idW_chd  +1), ADJZONE)
       call set_at_least (dom%mask_n%elts(idSW_chd +1), ADJZONE)
       call set_at_least (dom%mask_n%elts(idS_chd  +1), ADJZONE)
       call set_at_least (dom%mask_n%elts(idNW_chd +1), ADJZONE)
       call set_at_least (dom%mask_n%elts(idSE_chd +1), ADJZONE)

       call set_at_least (dom%mask_n%elts(idN2E_chd+1), ADJZONE)
       call set_at_least (dom%mask_n%elts(id2NE_chd+1), ADJZONE)
       call set_at_least (dom%mask_n%elts(id2SW_chd+1), ADJZONE)
       call set_at_least (dom%mask_n%elts(idS2W_chd+1), ADJZONE)

       ! Nearest neighbour edges at same scale (also necessary for gradi_e operator)
       ! (at same position as neighbour nodes at finer scale, therefore needed for restriction to coarse node)
       call set_at_least (dom%mask_e%elts(EDGE*id_par+UP+1), RESTRCT)
       call set_at_least (dom%mask_e%elts(EDGE*id_par+DG+1), RESTRCT)
       call set_at_least (dom%mask_e%elts(EDGE*id_par+RT+1), RESTRCT)
    else
       ! If parent node is not active, check three neighbours of parent node
       ! If active, add associated child node and parent edge joining neighbour and node we are checking
       if (dom%mask_n%elts(idN_par+1) >= TOLRNZ) then
          call set_at_least (dom%mask_n%elts(idN_chd+1),        ADJZONE)
          call set_at_least (dom%mask_e%elts(EDGE*id_par+UP+1), RESTRCT)
       end if
       if (dom%mask_n%elts(idNE_par+1) >= TOLRNZ) then
          call set_at_least (dom%mask_n%elts(idNE_chd+1),       ADJZONE)
          call set_at_least (dom%mask_e%elts(EDGE*id_par+DG+1), RESTRCT)
       end if
       if (dom%mask_n%elts(idE_par+1) >= TOLRNZ) then
          call set_at_least (dom%mask_n%elts(idE_chd+1),        ADJZONE)
          call set_at_least (dom%mask_e%elts(EDGE*id_par+RT+1), RESTRCT)
       end if
    end if

    if (dom%mask_e%elts(EDGE*id_par+UP+1) >= TOLRNZ) then
       call set_at_least (dom%mask_n%elts(idN_chd +1), ADJZONE) ! add associated chid node
       if (dom%mask_e%elts(EDGE*idS_par +UP+1) >= TOLRNZ) call set_at_least (dom%mask_n%elts(id_chd+1), ADJZONE) 
    end if

    if (dom%mask_e%elts(EDGE*id_par+DG+1) >= TOLRNZ) then
       call set_at_least (dom%mask_n%elts(idNE_chd+1), ADJZONE) ! add associated chid node
       if (dom%mask_e%elts(EDGE*idSW_par+DG+1) >= TOLRNZ) call set_at_least (dom%mask_n%elts(id_chd+1), ADJZONE)  
    end if

    if (dom%mask_e%elts(EDGE*id_par+RT+1) >= TOLRNZ) then
       call set_at_least (dom%mask_n%elts(idE_chd +1), ADJZONE) ! add associated chid node
       if (dom%mask_e%elts(EDGE*idW_par +RT+1) >= TOLRNZ) call set_at_least (dom%mask_n%elts(id_chd+1), ADJZONE)  
    end if

    ! Add two child edges if at least one neighbouring parent edge is active
    if ( dom%mask_e%elts(EDGE*id_par +UP+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_par +DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idW_par+RT+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idW_par+DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN_par+RT+1) >= TOLRNZ ) then
       call set_at_least (dom%mask_e%elts(EDGE*id_chd +UP+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idN_chd+UP+1), ADJZONE)
    end if

    ! Check all five UPLT and LORT triangle edges
    if ( dom%mask_e%elts(EDGE*id_par +DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_par +UP+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_par +RT+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_par+UP+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN_par+RT+1) >= TOLRNZ ) then
       call set_at_least (dom%mask_e%elts(EDGE*id_chd +DG+1),  ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idNE_chd+DG+1), ADJZONE)
    end if

    ! Check all five triangle edges of LORT triangle of current cell and UPLT triangle of southern neighbour
    if  (dom%mask_e%elts(EDGE*id_par +RT+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_par +DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idS_par+UP+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idS_par+DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_par+UP+1) >= TOLRNZ ) then

       call set_at_least (dom%mask_e%elts(EDGE*id_chd+ RT+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idE_chd+RT+1), ADJZONE)
    end if

    if ( dom%mask_e%elts(EDGE*id_par +UP+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_par +DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idN_par+RT+1) >= TOLRNZ ) then

       call set_at_least (dom%mask_e%elts(EDGE*idN_chd +RT+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idN_chd +DG+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idNE_chd+UP+1), ADJZONE)
    end if

    if ( dom%mask_e%elts(EDGE*id_par +RT+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*id_par +DG+1) >= TOLRNZ .or. &
         dom%mask_e%elts(EDGE*idE_par+UP+1) >= TOLRNZ ) then

       call set_at_least (dom%mask_e%elts(EDGE*idE_chd +UP+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idE_chd +DG+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idNE_chd+RT+1), ADJZONE)
    end if

    ! Add node to restrict mask at coarse scale if at least one of six neighbouring edges at coarse scale is active
    ! (at positions corresponding to neighbouring nodes at finer scale)
    if ( dom%mask_e%elts(EDGE*id_par  +RT+1) >= ADJSPACE .or. &
         dom%mask_e%elts(EDGE*id_par  +DG+1) >= ADJSPACE .or. &
         dom%mask_e%elts(EDGE*id_par  +UP+1) >= ADJSPACE .or. &
         dom%mask_e%elts(EDGE*idW_par +RT+1) >= ADJSPACE .or. &
         dom%mask_e%elts(EDGE*idSW_par+DG+1) >= ADJSPACE .or. &
         dom%mask_e%elts(EDGE*idS_par +UP+1) >= ADJSPACE ) &
         call set_at_least (dom%mask_n%elts(id_par+1), RESTRCT)
  end subroutine mask_adj_child

  
  subroutine mask_edges_consist (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Ensures consistency of adjacent zone edge mask for nearest neighbours.
    ! Adds child/parent edge to adjacent mask if any of 6 nearest neighbour edges are in adjacent mask.
    ! (modifies child E, NE, N neighbour edges and parent edges)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_chd, id_par, idN_chd, idS_chd, idE_chd, idW_chd, idNE_chd, idNW_chd, idSE_chd

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    idS_chd  = idx (i_chd,   j_chd-1, offs_chd, dims_chd)
    idW_chd  = idx (i_chd-1, j_chd,   offs_chd, dims_chd)
    idNW_chd = idx (i_chd-1, j_chd+1, offs_chd, dims_chd)
    idSE_chd = idx (i_chd+1, j_chd-1, offs_chd, dims_chd)

    ! RT child/parent edges
    if ( dom%mask_e%elts(EDGE*id_chd  +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idS_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idSE_chd+UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +UP+1) >= ADJZONE ) then

       call set_at_least(dom%mask_e%elts(EDGE*id_chd +RT+1), ADJZONE)
       call set_at_least(dom%mask_e%elts(EDGE*idE_chd+RT+1), ADJZONE)
       call set_at_least(dom%mask_e%elts(EDGE*id_par +RT+1), ADJZONE)
    end if

    ! DG child/parent edges
    if ( dom%mask_e%elts(EDGE*idN_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+UP+1) >= ADJZONE ) then

       call set_at_least(dom%mask_e%elts(EDGE*id_chd  +DG+1), ADJZONE)
       call set_at_least(dom%mask_e%elts(EDGE*idNE_chd+DG+1), ADJZONE)
       call set_at_least(dom%mask_e%elts(EDGE*id_par  +DG+1), ADJZONE)
    end if

    ! UP child/parent edges
    if ( dom%mask_e%elts(EDGE*idNW_chd+RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idW_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +UP+1) >= ADJZONE ) then

       call set_at_least (dom%mask_e%elts(EDGE*id_chd +UP+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*idN_chd+UP+1), ADJZONE)
       call set_at_least (dom%mask_e%elts(EDGE*id_par +UP+1), ADJZONE)
    end if
  end subroutine mask_edges_consist

  
  subroutine mask_edges_consist2 (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Make parent edge active if any of 12 second neighouring child edges is active
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_chd, id_par, idN_chd, idE_chd, idS_chd, idW_chd, idNE_chd, idSW_chd, idNW_chd, idSE_chd

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    idE_chd  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+2, j_chd+2, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    idW_chd  = idx (i_chd-2, j_chd,   offs_chd, dims_chd)
    idSW_chd = idx (i_chd-2, j_chd-2, offs_chd, dims_chd)
    idS_chd  = idx (i_chd,   j_chd-2, offs_chd, dims_chd)
    idNW_chd = idx (i_chd-2, j_chd+2, offs_chd, dims_chd)
    idSE_chd = idx (i_chd+2, j_chd-2, offs_chd, dims_chd)
    
    ! RT parent edge
    if ( dom%mask_e%elts(EDGE*idSW_chd+RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idS_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+RT+1) >= ADJZONE .or. &
         
         dom%mask_e%elts(EDGE*idSW_chd+DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idS_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +DG+1) >= ADJZONE .or. &
         
         dom%mask_e%elts(EDGE*idS_chd +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idSE_chd+UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +UP+1) >= ADJZONE ) then

       call set_at_least (dom%mask_e%elts(EDGE*id_par+RT+1), ADJZONE)
    end if

    ! DG parent edge
    if ( dom%mask_e%elts(EDGE*idW_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+RT+1) >= ADJZONE .or. &
         
         dom%mask_e%elts(EDGE*idS_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idW_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +DG+1) >= ADJZONE .or. &
         
         dom%mask_e%elts(EDGE*idS_chd +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idE_chd +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+UP+1) >= ADJZONE ) then

       call set_at_least (dom%mask_e%elts(EDGE*id_par+DG+1), ADJZONE)
    end if

    ! UP parent edge
    if ( dom%mask_e%elts(EDGE*id_chd  +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idN_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idW_chd +RT+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNW_chd+RT+1) >= ADJZONE .or. &
         
         dom%mask_e%elts(EDGE*idN_chd +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*id_chd  +DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idSW_chd+DG+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idW_chd +DG+1) >= ADJZONE .or. &
         
         dom%mask_e%elts(EDGE*idE_chd +UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idNE_chd+UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idSW_chd+UP+1) >= ADJZONE .or. &
         dom%mask_e%elts(EDGE*idW_chd +UP+1) >= ADJZONE ) then

       call set_at_least (dom%mask_e%elts(EDGE*id_par+UP+1), ADJZONE)
    end if
  end subroutine mask_edges_consist2

  
  subroutine mask_edges_if_both_nodes (dom, i, j, zlev, offs, dims)
    ! Add edge to adjacent mask if both neighbouring nodes are active
    ! (also needed for div and gradv_e operator)
    ! Add edges required for flux restriction

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idN, idNE

    id = idx (i, j, offs, dims)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    if (dom%mask_n%elts(id +1) >= ADJZONE) then
       if (dom%mask_n%elts(idE +1) >= ADJZONE) call set_at_least (dom%mask_e%elts(EDGE*id+RT+1), ADJZONE)
       if (dom%mask_n%elts(idNE+1) >= ADJZONE) call set_at_least (dom%mask_e%elts(EDGE*id+DG+1), ADJZONE)
       if (dom%mask_n%elts(idN +1) >= ADJZONE) call set_at_least (dom%mask_e%elts(EDGE*id+UP+1), ADJZONE)
    end if
  end subroutine mask_edges_if_both_nodes

  
  subroutine mask_nodes_if_all_edges (dom, i, j, zlev, offs, dims)
    ! Add node to adjacent mask if all neighbouring edges are active: 6, or 5 at a pentagon, whose sixth edge slot stands for no
    ! edge (dual length zero to round-off) and need not be marked
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idW, idS, idSW

    id = idx (i, j, offs, dims)
    
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    idS  = idx (i,   j-1, offs, dims)

    if ( kept_or_null (EDGE*id  +RT+1) .and. &
         kept_or_null (EDGE*id  +DG+1) .and. &
         kept_or_null (EDGE*id  +UP+1) .and. &
         kept_or_null (EDGE*idW +RT+1) .and. &
         kept_or_null (EDGE*idSW+DG+1) .and. &
         kept_or_null (EDGE*idS +UP+1) ) then

       call set_at_least (dom%mask_n%elts(id+1), ADJZONE)
    end if

  contains

    logical function kept_or_null (e)
      integer, intent(in) :: e

      kept_or_null = dom%mask_e%elts(e) >= ADJZONE .or. dom%pedlen%elts(e) < 1.0e-9_dp * radius
    end function kept_or_null
  end subroutine mask_nodes_if_all_edges

  
  subroutine prolong_node_adjzone (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Add parent to adjacent mask if child is in adjacent mask for prolongation of nodal quantities in inverse wavelet transform
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_chd, id_par

    id_par = idx (i_par, j_par, offs_par, dims_par) 
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd) 

    if (dom%mask_n%elts(id_chd+1) >= ADJZONE) call set_at_least (dom%mask_n%elts(id_par+1), ADJZONE)
  end subroutine prolong_node_adjzone

  
  subroutine set_masks (dom, p, i, j, zlev, offs, dims, mask)
    ! Sets all nodes and edges to value mask
     
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, mask, p, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims)

    dom%mask_n%elts(id+1)        = mask
    dom%mask_e%elts(id_edge(id)) = mask
  end subroutine set_masks

  
  subroutine init_masks
    implicit none
    integer :: d, num

    do d = 1, size(grid)
       call init (grid(d)%mask_n, 1)
       call init (grid(d)%mask_e, EDGE)
       call init (grid(d)%level,  1)
    end do

    do d = 1, size(grid)
       num = grid(d)%node%length-1
       call extend (grid(d)%mask_n, num,        TOLRNZ)
       call extend (grid(d)%mask_e, EDGE * num, TOLRNZ)
       call extend (grid(d)%level,  num,        ROOT_LEVEL)
    end do
  end subroutine init_masks

  
  subroutine set_at_least (mask, typ)
    implicit none
    integer, intent(inout) :: mask
    integer, intent(in)    :: typ

    if (mask < typ) mask = typ
  end subroutine set_at_least 

  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Second neighbour operator stencils for trend computation 
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine mask_second_neighbours (keep)
    ! Label nodes/edges that are up to second nearest neighbours of adajcent zone nodes as TRSK, and the support of the
    ! flux restriction (mask_restriction_support)
    implicit none
    type(Int_Array), intent(in) :: keep(:) ! the patches a save keeps (refine_patch_mod kept_storage)

    ! Halo nodes within two cells push their marks too, so the owners of all nodes in reach are marked whatever the
    ! Domain layout (marks pushed into a halo are discarded by the next mask exchange)
    call apply_bdry (second_neigh, z_null, -2, 2)

    call mask_restriction_support (keep)

    ! A pole is within two cells of nodes that its owner does not hold, even in its halo: collect the marks of all five
    ! Domains (otherwise the owner would not compute a pole value that the stencils of the others read)
    call sync_pole_masks

    ! No mask exchange follows: a halo copy keeps the marks that this Domain's own stencils set there, which are the
    ! ones its halo-row computations need (the (0,1) loops through domain_ops_mod visit_computed, cal_surf_press, the
    ! Runge-Kutta updates of computed_runs_mod, split_interp_init). The marks that an owner took from other Domains
    ! (mask_restriction_support) are not sent back to the other copies, so a halo copy may lack a TRSK mark of its owner;
    ! a value another Domain needs is computed by its owner, which has the merged marks, and reaches it by exchange
  end subroutine mask_second_neighbours


  subroutine mask_carriers
    ! Labels CARRIER every node of mask ZERO whose value the inverse wavelet transform reads to compute a node of mask
    ! >= CARRIER. The transform (wavelet_mod inverse_wavelet_transform) sets each level l+1 from level l: Prolong_scalar
    ! gives every even node (a node of level l) its parent's value minus the lifting terms of the 12 odd neighbours'
    ! wavelets, then Reconstruct_scalar gives every odd node Interp_node of 4 even nodes plus its own wavelet. An odd node
    ! with mask TRSK has no wavelet (zero below ADJZONE), so its value is the interpolation of its 4 even neighbours,
    ! and some of those may have mask ZERO: such an even node carries the coarse value to the odd node. Its own value is
    ! its parent's (Prolong_scalar), so the parent is a carrier too where it has mask ZERO, and so on to level_start,
    ! whose nodes all have mask >= ADJZONE (mask_tol_vars). From the finest level to the coarsest, at level l+1:
    ! 1. mark the 4 Interp_node stencil nodes of every odd node of mask >= CARRIER (the visits of Reconstruct_scalar),
    !    halo slots included; each owner takes the marks other Domains set at its halo copies (merge_halo_marks: an even
    !    node in a fed halo slot gets its owner's value by the exchange that follows Prolong_scalar), and every marked
    !    node of mask ZERO is labelled CARRIER;
    ! 2. label CARRIER the parent (level l) of every even node of mask >= CARRIER where the parent has mask ZERO (the
    !    visits of Prolong_scalar, its extra row included). The parent of a node lies in the same Domain, in its interior
    !    if the node is, so the owner labels it from its own copy of the node.
    ! The odd nodes labelled at level l in step 2 take part in step 1 at level l.
    ! CARRIER is below TRSK: nothing but the inverse transform computes or reads a carrier (domain_ops_mod COMPUTED
    ! NODES); the forward transform does not restrict from it (Restrict_scalar, Restrict_fwr: children of mask >= TRSK).
    ! The ZERO-node poison build checks the closure: Prolong_scalar writes NaN at the even nodes of mask ZERO
    ! (zero_poison_mod). Called by the adapt after mask_second_neighbours, on the final masks.
    implicit none
    integer :: d, l

    allocate (carry(size (grid)))
    do d = 1, size (grid)
       call init (carry(d), grid(d)%mask_n%length)
    end do

    do l = level_end-1, level_start, -1
       do d = 1, size (grid)
          carry(d)%elts = 0
       end do
       call apply_interscale (carrier_stencils, l, z_null, 0, 0)
       call merge_halo_marks (carry)
       do d = 1, size (grid)
          where (carry(d)%elts == 1 .and. grid(d)%mask_n%elts(1:carry(d)%length) == ZERO) &
               grid(d)%mask_n%elts(1:carry(d)%length) = CARRIER
       end do
       call apply_interscale (carrier_parents, l, z_null, 0, 1)
    end do

    ! The five copies of a pole slot hold the same mask (sync_pole_masks, as in mask_second_neighbours)
    call sync_pole_masks

    deallocate (carry)
  end subroutine mask_carriers


  subroutine carrier_stencils (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! mask_carriers step 1: the Interp_node stencil nodes of the odd nodes of Reconstruct_scalar's visit (i_chd, j_chd)
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: d, id_chd, idN_chd, idE_chd, idNE_chd, id2N_chd, id2E_chd, id2S_chd, id2W_chd, id2NE_chd

    d = dom%id + 1

    id_chd    = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idE_chd   = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd  = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd   = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
    id2N_chd  = idx (i_chd,   j_chd+2, offs_chd, dims_chd)
    id2E_chd  = idx (i_chd+2, j_chd,   offs_chd, dims_chd)
    id2S_chd  = idx (i_chd,   j_chd-2, offs_chd, dims_chd)
    id2W_chd  = idx (i_chd-2, j_chd,   offs_chd, dims_chd)
    id2NE_chd = idx (i_chd+2, j_chd+2, offs_chd, dims_chd)

    ! The stencils of Reconstruct_scalar's Interp_node calls
    if (dom%mask_n%elts(idE_chd+1)  >= CARRIER) carry(d)%elts([id_chd,    id2E_chd, id2NE_chd, id2S_chd]+1)  = 1
    if (dom%mask_n%elts(idNE_chd+1) >= CARRIER) carry(d)%elts([id2NE_chd, id_chd,   id2E_chd,  id2N_chd]+1)  = 1
    if (dom%mask_n%elts(idN_chd+1)  >= CARRIER) carry(d)%elts([id_chd,    id2N_chd, id2W_chd,  id2NE_chd]+1) = 1
  end subroutine carrier_stencils


  subroutine carrier_parents (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! mask_carriers step 2: the parent of the even node of Prolong_scalar's visit (i_chd, j_chd)
    implicit none
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: id_chd, id_par

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    id_par = idx (i_par, j_par, offs_par, dims_par)

    if (dom%mask_n%elts(id_chd+1) >= CARRIER .and. dom%mask_n%elts(id_par+1) == ZERO) dom%mask_n%elts(id_par+1) = CARRIER
  end subroutine carrier_parents

  
  subroutine mask_restriction_support (keep)
    ! Labels TRSK every node and edge whose value the flux restriction reads, directly or through the trend it reads,
    ! so that no computation that reaches the solution reads a ZERO node (the restriction would otherwise read values
    ! that the dynamics does not compute: interpolated values, or a zero trend).
    !
    ! The flux restriction R_F (multi_level_mod cpt_or_restr_flux, apply_restriction_plan) gives a coarse edge with
    ! mask >= RESTRCT the flux that conserves mass with the finer level. It reads, at level l+1, the fluxes of a 16-edge
    ! stencil and the scalar trends (divergences) of N_SUPP child nodes (SUPP), within hex distance 4 of the child base
    ! (i_chd, j_chd). Those children are computed values only where the mask is >= TRSK. TRSK, not RESTRCT:
    ! RESTRCT means "this flux comes from a finer level", whereas these values are computed at level l+1 itself.
    !
    ! 1. Flag the SUPP nodes of every parent node with an edge of mask >= RESTRCT (restriction_flags), halo parents and
    !    halo children included.
    ! 2. A flagged node's divergence reads the fluxes of its six edges; the scalar flux reads the Laplacian at both
    !    endpoints (Laplace_sclr = 2) and the velocity trend the divergence of the neighbours (lap(divu)). So around
    !    each flagged node, mark the nodes within hex distance RING_NODE and the edges with an endpoint there
    !    (mask_support_ring), halo slots included.
    ! 3. Each owner takes the marks that any Domain set at its halo copies (merge_halo_marks, HALO RULES 10), and every
    !    marked node and edge is labelled TRSK. Without step 3 the owner of a node would have to see in its own halo
    !    every coarse edge that marks it; near a pentagon it does not.
    ! Own patches that a checkpoint save does not keep (keep = 1, refine_patch_mod kept_storage) take no part: their
    ! parents flag nothing, their nodes are not flagged and not labelled. A run that never saves holds such patches that
    ! only its history made, a restart (or regrid) does not; marks inside them would make the TRSK set, and so the
    ! mode_split free-surface solve over it, depend on the history.
    ! Every mark lies within hex distance 4 + RING_NODE = 6 child cells of the child base of a restricted edge.
    implicit none
    type(Int_Array), intent(in), target :: keep(:)

    integer :: d, id, l

    kept => keep
    allocate (support(size (grid)), mark_n(size (grid)), mark_e(size (grid)))
    do d = 1, size (grid)
       call init (support(d), grid(d)%mask_n%length)
       call init (mark_n(d),  grid(d)%mask_n%length)
       call init (mark_e(d),  grid(d)%mask_e%length)
    end do

    do l = level_start, level_end-1
       call apply_interscale (restriction_flags, l, z_null, -BDRY_THICKNESS, BDRY_THICKNESS)
    end do
    do d = 1, size (grid)
       where (keep(d)%elts(1:grid(d)%mask_n%length) == 1) support(d)%elts(1:grid(d)%mask_n%length) = 0
    end do
    do l = level_start+1, level_end
       call apply_onescale (mask_support_ring, l, z_null, -BDRY_THICKNESS, BDRY_THICKNESS)
    end do

    call merge_halo_marks (mark_n, mark_e)

    do d = 1, size (grid)
       do id = 1, grid(d)%mask_n%length
          if (mark_n(d)%elts(id) == 1 .and. keep(d)%elts(id) /= 1) call set_at_least (grid(d)%mask_n%elts(id), TRSK)
       end do
       do id = 1, grid(d)%mask_e%length
          if (mark_e(d)%elts(id) == 1 .and. keep(d)%elts((id-1)/EDGE+1) /= 1) &
               call set_at_least (grid(d)%mask_e%elts(id), TRSK)
       end do
    end do

    deallocate (support, mark_n, mark_e)
    nullify (kept)
  end subroutine mask_restriction_support


  subroutine restriction_flags (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Flags the child nodes that the flux restriction of the edges of parent (i_par, j_par) reads, if any of them is
    ! restricted (mask >= RESTRCT)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)

    integer :: id_par, ii, jj, n

    id_par = idx (i_par, j_par, offs_par, dims_par)
    if (maxval (dom%mask_e%elts(EDGE*id_par+RT+1:EDGE*id_par+UP+1)) < RESTRCT) return
    if (kept(dom%id+1)%elts(id_par+1) == 1) return

    do n = 1, N_SUPP
       ii = i_chd + SUPP(1,n); jj = j_chd + SUPP(2,n)
       if (stored (ii, jj, dims_chd)) support(dom%id+1)%elts(idx (ii, jj, offs_chd, dims_chd)+1) = 1
    end do
  end subroutine restriction_flags


  subroutine mask_support_ring (dom, i, j, zlev, offs, dims)
    ! Around a flagged node: marks the nodes within hex distance RING_NODE and the edges with an endpoint within it (the
    ! edges RT, DG, UP of node (ii,jj) join it to its neighbours (ii+1,jj), (ii+1,jj+1), (ii,jj+1), so their owners lie
    ! within -RING_NODE-1..RING_NODE of the flagged node)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer            :: d, di, dj, e, id, ii, jj
    integer, parameter :: STEP(2,RT:UP) = reshape ([1,0, 1,1, 0,1], [2,3]) ! the far endpoint of edge RT, DG, UP

    d = dom%id + 1
    if (support(d)%elts(idx (i, j, offs, dims)+1) == 0) return

    do jj = j-RING_NODE-1, j+RING_NODE
       do ii = i-RING_NODE-1, i+RING_NODE
          if (.not. stored (ii, jj, dims)) cycle
          id = idx (ii, jj, offs, dims)
          di = ii - i; dj = jj - j
          if (hex_dist (di, dj) <= RING_NODE) mark_n(d)%elts(id+1) = 1
          do e = RT, UP
             if (min (hex_dist (di, dj), hex_dist (di+STEP(1,e), dj+STEP(2,e))) <= RING_NODE) mark_e(d)%elts(EDGE*id+e+1) = 1
          end do
       end do
    end do
  end subroutine mask_support_ring


  integer function hex_dist (di, dj)
    ! The number of grid steps between two nodes (i, j) and (i+di, j+dj): the steps are (1,0), (1,1), (0,1) and their
    ! opposites
    implicit none
    integer, intent(in) :: di, dj

    hex_dist = max (abs (di), abs (dj), abs (di-dj))
  end function hex_dist


  logical function stored (i, j, dims)
    ! Whether node (i, j) of a patch is stored: in the patch or within the stored part of a neighbouring patch region
    implicit none
    integer, intent(in) :: i, j, dims(2,N_BDRY+1)

    integer            :: r, si, sj
    integer, parameter :: REG(-1:1,-1:1) = reshape ([IJMINUS, JMINUS, IPLUSJMINUS, IMINUS, 0, IPLUS, IMINUSJPLUS, &
         JPLUS, IJPLUS], [3,3]) ! the boundary region of (si, sj), as idx

    si = 0; sj = 0
    if (i < 0)           si = -1
    if (i >= PATCH_SIZE) si =  1
    if (j < 0)           sj = -1
    if (j >= PATCH_SIZE) sj =  1
    stored = .true.
    if (si == 0 .and. sj == 0) return

    r = REG(si,sj) + 1
    stored = dims(1,r) > 0 .and. dims(2,r) > 0
    if (si < 0) stored = stored .and. -i <= dims(1,r)
    if (si > 0) stored = stored .and. i-PATCH_SIZE < dims(1,r)
    if (sj < 0) stored = stored .and. -j <= dims(2,r)
    if (sj > 0) stored = stored .and. j-PATCH_SIZE < dims(2,r)
  end function stored


  subroutine second_neigh (dom, i, j, zlev,  offs, dims)
    ! Second neighbours (uses qe stencil)
     
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer :: id, ii, jj
  
    id = idx (i, j, offs, dims)

    if (maxval (dom%mask_e%elts(id_edge(id))) >= ADJZONE) then
       do ii = -1, 1
          do jj = -1, 1
             ! stencils centred more than two cells into the halo reach only halo nodes (and beyond the halo)
             if (min (i+ii, j+jj) < -2 .or. max (i+ii, j+jj) > PATCH_SIZE+1) cycle
             call qe_trsk (dom, i+ii, j+jj, zlev, offs, dims)
          end do
       end do
    end if
  end subroutine second_neigh

  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    TRiSK operator stencils 
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine mask_trsk
    ! Label nodes/edges required to compute TRiSK operators for active nodes and edges
    ! (used for testing)
    implicit none

    call apply_bdry (nodes_trsk, z_null, 0, 1)
    call apply_bdry (edges_trsk, z_null, 0, 0) 
  end subroutine mask_trsk

  
  subroutine nodes_trsk (dom, i, j, zlev, offs, dims)
    ! TRISK operator stencils needed for acive nodes
     
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims)
    
    if (dom%mask_n%elts(id+1) >= ADJZONE) then
       call remap_trsk (dom, i, j, zlev,  offs, dims)

       if (Laplace_sclr == 1) call Laplacian_sclr_trsk      (dom, i, j, zlev, offs, dims) 
       if (Laplace_sclr == 2) call hyperLaplacian_sclr_trsk (dom, i, j, zlev, offs, dims)
    end if
  end subroutine nodes_trsk

  
  subroutine edges_trsk (dom, i, j, zlev, offs, dims)
    ! TRISK operator stencils needed for active edges
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    integer :: id

    id = idx (i, j, offs, dims)

    if (maxval (dom%mask_e%elts(id_edge(id))) >= ADJZONE) then
       call gradB_trsk (dom, i, j, zlev,  offs, dims) ! gradient of Bernoulli function
       call gradK_trsk (dom, i, j, zlev,  offs, dims) ! gradient of kinetic energy
       call Qperp_trsk (dom, i, j, zlev,  offs, dims) ! Qperp

       if (Laplace_rotu == 1) call      Laplacian_u_trsk (dom, i, j, zlev,  offs, dims)
       if (Laplace_rotu == 2) call hyperLaplacian_u_trsk (dom, i, j, zlev,  offs, dims)
    end if
  end subroutine edges_trsk

  
  subroutine gradB_trsk (dom, i, j, zlev,  offs, dims)
    ! Gradient of Bernoulli function
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    integer :: id

    id = idx (i, j, offs, dims)
    
    call set_at_least (dom%mask_e%elts(EDGE*id+RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id+DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id+UP+1), TRSK)
  end subroutine gradB_trsk

  
  subroutine gradK_trsk (dom, i, j, zlev,  offs, dims)
    ! Gradient of kinetic energy
     
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    call ke_trsk (dom, i,   j,   zlev, offs, dims)
    call ke_trsk (dom, i+1, j,   zlev, offs, dims)
    call ke_trsk (dom, i+1, j+1, zlev, offs, dims)
    call ke_trsk (dom, i,   j+1, zlev, offs, dims)
  end subroutine gradK_trsk

  
  subroutine Qperp_trsk (dom, i, j, zlev,  offs, dims)
    ! Gradient of kinetic energy
      
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer :: ii, jj

    call div_grad_trsk (dom, i+1, j,   zlev, offs, dims)
    call div_grad_trsk (dom, i+1, j+1, zlev, offs, dims)
    call div_grad_trsk (dom, i,   j+1, zlev, offs, dims)

    do ii = -1, 1
       do jj = -1, 1
          call qe_trsk (dom, i+ii, j+jj, zlev, offs, dims)
       end do
    end do
  end subroutine Qperp_trsk

  
  subroutine remap_trsk (dom, i, j, zlev,  offs, dims)
    ! Remap stencil
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer :: idE, idNE, idN

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    call set_at_least (dom%mask_n%elts(idE +1), TRSK)
    call set_at_least (dom%mask_n%elts(idNE+1), TRSK)
    call set_at_least (dom%mask_n%elts(idN +1), TRSK)
  end subroutine remap_trsk

  
  subroutine ke_trsk (dom, i, j, zlev,  offs, dims)
    ! Kinetic energy stencil
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer :: id, idS, idSW, idW

    id   = idx (i,   j,   offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    idS  = idx (i,   j-1, offs, dims)

    call set_at_least (dom%mask_e%elts(EDGE*id  +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id  +DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id  +UP+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idW +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idSW+DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idS +UP+1), TRSK)
  end subroutine ke_trsk

  
  subroutine qe_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil for qe
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer :: id, idE, idN, idNE, idS, idSE, idW

    id     = idx (i,   j,   offs, dims)
    idE    = idx (i+1, j,   offs, dims)
    idNE   = idx (i+1, j+1, offs, dims)
    idN    = idx (i,   j+1, offs, dims)
    idW    = idx (i-1, j,   offs, dims)
    idS    = idx (i,   j-1, offs, dims)
    idSE   = idx (i+1, j-1, offs, dims)

    ! Circulation stencil
    call set_at_least (dom%mask_e%elts(EDGE*id +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id +DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id +UP+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idE+UP+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idN+RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idW+DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idW+RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idS+DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idS+UP+1), TRSK)

    ! Potential vorticity stencil
    call set_at_least (dom%mask_n%elts(id  +1), TRSK)
    call set_at_least (dom%mask_n%elts(idE +1), TRSK)
    call set_at_least (dom%mask_n%elts(idNE+1), TRSK)
    call set_at_least (dom%mask_n%elts(idN +1), TRSK)
    call set_at_least (dom%mask_n%elts(idW +1), TRSK)
    call set_at_least (dom%mask_n%elts(idSE+1), TRSK)
  end subroutine qe_trsk

  
  subroutine Laplacian_sclr_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil of Laplacian hyperdiffusion of scalars
      
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    call div_grad_trsk (dom, i, j, zlev,  offs, dims)
  end subroutine Laplacian_sclr_trsk

  
  subroutine hyperLaplacian_sclr_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil of Laplacian hyperdiffusion of scalars
       
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    integer :: ii, jj
    
    do ii = -1, 1
       do jj = -1, 1
          call div_grad_trsk (dom, i+ii, j+jj, zlev, offs, dims)
       end do
    end do
  end subroutine hyperLaplacian_sclr_trsk

  
  subroutine hyperLaplacian_u_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil of Laplacian hyperdiffusion of velocity
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    integer :: ii, jj

    do ii = -1, 1
       do jj = -1, 1
          call Laplacian_u_trsk (dom, i+ii, j+jj, zlev, offs, dims)
       end do
    end do
  end subroutine hyperLaplacian_u_trsk

  
  subroutine Laplacian_u_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil for Laplacian(u) operators
     
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
  
    call divu_trsk (dom, i,   j,   zlev, offs, dims)
    call divu_trsk (dom, i+1, j,   zlev, offs, dims)
    call divu_trsk (dom, i+1, j+1, zlev, offs, dims)
    call divu_trsk (dom, i,   j+1, zlev, offs, dims)
  end subroutine Laplacian_u_trsk

  
  subroutine divu_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil for divu operator
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idNE, idN, idW, idS, idSW

    id     = idx (i,   j,   offs, dims)
    idE    = idx (i+1, j,   offs, dims)
    idNE   = idx (i+1, j+1, offs, dims)
    idN    = idx (i,   j+1, offs, dims)
    idW    = idx (i-1, j,   offs, dims)
    idSW   = idx (i-1, j-1, offs, dims)
    idS    = idx (i,   j-1, offs, dims)

    call set_at_least (dom%mask_e%elts(EDGE*id  +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id  +DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id  +UP+1), TRSK) 
    call set_at_least (dom%mask_e%elts(EDGE*idW +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idSW+DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idS +UP+1), TRSK)
  end subroutine divu_trsk

  
  subroutine div_grad_trsk (dom, i, j, zlev,  offs, dims)
    ! Stencil for flux-divergence operator
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idNE, idN, idW, idSW, idS

    id     = idx (i,   j,   offs, dims)
    idE    = idx (i+1, j,   offs, dims)
    idNE   = idx (i+1, j+1, offs, dims)
    idN    = idx (i,   j+1, offs, dims)
    idW    = idx (i-1, j,   offs, dims)
    idSW   = idx (i-1, j-1, offs, dims)
    idS    = idx (i,   j-1, offs, dims)

    call set_at_least (dom%mask_n%elts(id  +1), TRSK)
    call set_at_least (dom%mask_n%elts(idE +1), TRSK)
    call set_at_least (dom%mask_n%elts(idNE+1), TRSK)
    call set_at_least (dom%mask_n%elts(idN +1), TRSK)
    call set_at_least (dom%mask_n%elts(idW +1), TRSK)
    call set_at_least (dom%mask_n%elts(idSW+1), TRSK)
    call set_at_least (dom%mask_n%elts(idS +1), TRSK)

    call set_at_least (dom%mask_e%elts(EDGE*id  +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id  +DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*id  +UP+1), TRSK) 
    call set_at_least (dom%mask_e%elts(EDGE*idW +RT+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idSW+DG+1), TRSK)
    call set_at_least (dom%mask_e%elts(EDGE*idS +UP+1), TRSK)
  end subroutine div_grad_trsk

  
end module mask_mod

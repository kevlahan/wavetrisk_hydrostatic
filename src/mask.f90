module mask_mod
  ! Module containing routines that define masks on adaptive grid.
  ! (required by adapt_mod and refine_patch_mod)

  use kind_mod,       only : dp
  use comm_mpi_mod,   only : comm_masks_mpi, sync_pole_masks, update_bdry1
  use dyn_arrays,     only : extend, init
  use domain_mod,     only : Domain, grid, wav_coeff, idx, id_edge
  use domain_ops_mod, only : apply_bdry, apply_interscale, apply_onescale, apply_onescale__int 
  use patch_mod,      only : PATCH_SIZE
  
  use shared_mod, only : ROOT_LEVEL
  use shared_mod, only : ADJSPACE, ADJZONE, BDRY_THICKNESS, EDGE, N_BDRY, TOLRNZ, RT, DG, UP, TRSK, RESTRCT, ZERO, z_null, &
       min_level, Laplace_rotu, Laplace_sclr, level_fill, S_VELO, FROZEN, NONE, level_start, level_end, max_level, &
       zlevels, scalars, threshold

  
  private
  public :: init_masks_zero, mask_active, mask_adj_child, mask_adj_same_scale, mask_restrict_same_scale, mask_adj_finer_scale
  public :: init_masks, mask_second_neighbours, complete_masks, mask_trsk

  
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

    call update_bdry1 (wav_coeff, level_start, level_end, 910)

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
       call apply_interscale (mask_edges_consist2, l, z_null, 0, 0) ! adds child/parent edge to adjacent mask if any of second neighbour edges in adjacent mask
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
    ! Add node to adjacent mask if all 6 neighbouring edges are active
    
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

    if ( dom%mask_e%elts(EDGE*id  +RT+1) >= ADJZONE .and. &
         dom%mask_e%elts(EDGE*id  +DG+1) >= ADJZONE .and. &
         dom%mask_e%elts(EDGE*id  +UP+1) >= ADJZONE .and. &
         dom%mask_e%elts(EDGE*idW +RT+1) >= ADJZONE .and. &
         dom%mask_e%elts(EDGE*idSW+DG+1) >= ADJZONE .and. &
         dom%mask_e%elts(EDGE*idS +UP+1) >= ADJZONE ) then

       call set_at_least (dom%mask_n%elts(id+1), ADJZONE)
    end if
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
  subroutine mask_second_neighbours
    ! Label nodes/edges that are up to second nearest neighbours of adajcent zone nodes as TRSK
    implicit none

    ! Halo nodes within two cells push their marks too, so the owners of all nodes in reach are marked whatever the
    ! Domain layout (marks pushed into a halo are discarded by the next mask exchange)
    call apply_bdry (second_neigh, z_null, -2, 2)

    ! A pole is within two cells of nodes that its owner does not hold, even in its halo: collect the marks of all five
    ! Domains (otherwise the owner would not compute a pole value that the stencils of the others read)
    call sync_pole_masks
  end subroutine mask_second_neighbours

  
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

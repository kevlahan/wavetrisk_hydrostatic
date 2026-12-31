module adapt_mod
  use kind_mod,         only : dp
  use shared_mod,       only : ROOT_LEVEL
  
  use shared_mod,       only : ADJZONE, EDGE, level_start, level_end, N_BDRY, n_node_old, n_patch_old, NONE, &
       scalars, S_VELO, z_null, zlevels
  
  use arch_mod,         only : rank
  use comm_mpi_mod,     only : comm_masks_mpi, FORWARD_SCALAR, FORWARD_VELO, state_rows, update_bdry
  use domain_ops_mod,   only : apply_interscale_d, apply_onescale_d, apply_to_penta_d
  use init_mod,         only : update
  use dyn_arrays,       only : Int_Array
  use refine_patch_mod, only : fill_up_level, kept_storage, max_level_exceeded, post_refine, refine
  use utils_mod,        only : zero_float
  use velo_projection_mod, only : project_drop, set_projection
  use zero_poison_mod,  only : poison_zero, poison_zero1


  use domain_mod,  only :  Domain, Float_Field, grid, idx, scalar, sol, velo, &
       wav_coeff, wc_s, wc_u, wav_tke

  use mask_mod,    only : complete_masks, init_masks_zero, mask_active, mask_adjacent, mask_second_neighbours, mask_carriers, &
       set_restriction, unset_restriction

  use wavelet_mod, only : compute_scalar_wavelets, compute_velo_wavelets, compute_velo_wavelets_penta, zero_penta_corners, &
       inverse_scalar_transform, inverse_velo_transform, inverse_wavelet_transform, restrict_velo, &
       root_scalar_wavelets, root_velo_wavelets, prepare_root_corner_velo, restrict_increment, split_increment, &
       split_interp_init

  implicit none

  private
  public :: adapt, compress_wavelets_scalar, fill_up_grid_and_IWT
  public :: WT_after_scalar, WT_after_step, WT_after_velo
  public :: split_step_start, split_step_end, split_scalar_start, split_scalar_end
  
  interface compress_wavelets_scalar
     procedure :: compress_wavelets_scalar_0, compress_wavelets_scalar_1
  end interface compress_wavelets_scalar
  
  interface WT_after_scalar
     procedure :: WT_after_scalar_0, WT_after_scalar_1
  end interface WT_after_scalar

  ! The state before a split step (split_step_start), then its increment (split_step_end); tke likewise
  ! q^n of the current split step (split_step_start) and the TKE closure's tke^n (split_scalar_start). Kept allocated between
  ! split steps (keep_copy reuses their storage while the grid's sizes do not change)
  type(Float_Field), allocatable, target :: q_split(:,:), tke_split(:)

  ! The TKE closure's tke at the finer levels is stale: its last split step (split_scalar_end) left the inverse transform
  ! to the next reader of tke (split_scalar_start) or to the next adapt (main_mod's adapt_grid), whichever comes first.
  ! Both rebuild tke from the same coarse values and wavelets, so deferring changes no value
  logical, public :: tke_inv_pending = .false.

  
contains
  
  subroutine adapt (type, kept_known)
    ! Determines significant wavelets, adaptive grid and all masks associated with adaptive grid
    
    implicit none
    
    logical, intent(in), optional :: type       ! recalculate thresholds
    logical, intent(in), optional :: kept_known ! the masks of the active and adjacent zones are set (a checkpoint's)
    
    logical :: known, local_type
    type(Int_Array), allocatable :: keep(:)

    n_patch_old = grid%patch%length
    n_node_old  = grid%node%length

    ! Recalculate thresholds
    if (present(type)) then
       local_type = type
    else
       local_type = .true.
    end if

    known = .false.
    if (present (kept_known)) known = kept_known

    if (local_type) call set_thresholds

    ! The restriction marks of the last grid no longer hold
    call unset_restriction

    if (known) then
       call comm_masks_mpi (NONE)
    else
       ! Initialize all masks to ZERO at scales > level_start
       call init_masks_zero

       ! Active zone at all scales
       call mask_active
    end if

    ! Adjacent zone, and the consistency of the node and edge masks, on every patch that they reach: they are set again until
    ! refine adds no patch. No mark is lost then. A point with a mark in a missing patch would be a neighbour of a kept point
    ! (the limits of mask_adjacent's rings rise outwards) whose parent is kept, and refine asks for the patches of the
    ! children within BDRY_THICKNESS parent nodes of every kept point
    do
       if (.not. known) then
          call mask_adjacent
          call complete_masks
       end if
       if (.not. refine ()) exit
       call post_refine
       call comm_masks_mpi (NONE)
    end do

    ! The coarse values restricted from the kept wavelets, and the missing patches in the surroundings of the restricted edges
    call set_restriction
    do while (refine ())
       call post_refine
       call comm_masks_mpi (NONE)
       call set_restriction
    end do

    ! Label ZERO mask nodes/edges that are second nearest neighbours of nodes in adjacent zone mask where trends are be computed
    allocate (keep(size(grid)))
    call kept_storage (keep)
    call mask_second_neighbours (keep)
    deallocate (keep)

    ! The projection of the diffusion of rot u on the kept wavelets, whose stencils are labelled TRSK
    call set_projection

    ! Label CARRIER the ZERO nodes whose values the inverse wavelet transform reads to compute the others
    call mask_carriers

    ! Set insignificant wavelet coefficients to zero. The part of their velocity that the kept wavelets represent goes to these
    if (local_type) then
       call project_drop (wav_coeff(S_VELO,1:zlevels), sol(S_VELO,1:zlevels))
       call compress_wavelets (wav_coeff)
    end if
    
    ! Evaluate sol_mean, topography and penalization (as defined in test case) on new grid
    call update 
  end subroutine adapt


  subroutine set_thresholds
    ! Sets the thresholds of the wavelets, per variable and layer: with default_thresholds the fixed scales threshold_def that the
    ! test case gives (initialize_thresholds), otherwise tol times the current l2 norm of the variable in the layer.
    !
    ! They are the thresholds of max_level. Those of level l are threshold_scale(l) (init_basic) times as large, the square root
    ! of the ratio of the mean cell areas, about 2^(l-max_level): a wavelet of a coarser level covers more area, and with this
    ! factor tol controls the l2 norm of what the drop of the smaller wavelets removes, in the same measure on every level.
    !
    ! u_floor and theta_floor (shared_mod, set by the test case, 0 = off) hold the dynamic thresholds above a minimum
    use lnorms_mod, only : cal_lnorm
    use shared_mod, only : default_thresholds, lnorm, theta_floor, threshold, threshold_def, tol, u_floor, zlevels
    implicit none

    threshold = threshold_def

    if (.not. default_thresholds) then
       call cal_lnorm ("2")
       threshold = tol * lnorm
       ! A layer's velocity threshold is tol times its rms velocity, held to at least tol times u_floor. The floor acts
       ! only while a layer's rms velocity is below u_floor: during the spin-up from rest, and never in a developed
       ! circulation, whose thresholds are then tol times the norm exactly
       threshold(S_VELO,1:zlevels) = tol * max (lnorm(S_VELO,1:zlevels), u_floor)
       if (theta_floor > 0.0_dp) call floor_theta_thresholds
    end if
  end subroutine set_thresholds


  subroutine floor_theta_thresholds
    ! A layer without stratification has a Theta norm of round-off size: below the pycnocline the initial buoyancy is
    ! exactly zero (layer 1), or 1e-6 of the surface's (layer 2), and Theta = rho_dz b is then round-off left by the
    ! dynamics. Its threshold tol * norm would refine the grid on that round-off (it triggered most of the finest-level
    ! refinement of production drake). Each layer's Theta threshold is held to at least theta_floor times the column's
    ! largest, per unit of mass (Theta/mu is the layer's buoyancy scale):
    !   threshold(S_TEMP,k) >= theta_floor * max_j (threshold(S_TEMP,j) / lnorm(S_MASS,j)) * lnorm(S_MASS,k)
    ! A stratified layer is far above it, so its threshold is unchanged. The masses' norms (rho_dz) are never small, and
    ! the velocity's threshold is zero only at a start from rest, where it refines the first step's grid on purpose
    use shared_mod, only : lnorm, S_MASS, S_TEMP, theta_floor, threshold, threshold_def, zlevels
    implicit none
    integer  :: k
    real(dp) :: b_max

    b_max = 0.0_dp
    do k = 1, zlevels
       b_max = max (b_max, threshold(S_TEMP,k) / lnorm(S_MASS,k))
    end do
    if (b_max <= 0.0_dp) then ! Theta is zero in every layer (zlevels = 1: no buoyancy at all): it gives no threshold
       threshold(S_TEMP,:) = threshold_def(S_TEMP,:)
       return
    end if
    do k = 1, zlevels
       threshold(S_TEMP,k) = max (threshold(S_TEMP,k), theta_floor * b_max * lnorm(S_MASS,k))
    end do
  end subroutine floor_theta_thresholds


  subroutine compress_wavelets (wav)
    ! Sets wavelets associated with inactive grid points to zero
    
    implicit none
    
    type(Float_Field), intent(inout), target :: wav(:,:)

    integer :: d, k, l, v

    ! No exchange: compress reads only the masks and writes zeros (HALO RULES 1 and 2), and the caller's inverse
    ! transform exchanges the wavelets before reading them
    
    do k = 1, size (wav, 2)
       do l = level_start+1, level_end
          do d = 1, size (grid)
             do v = scalars(1), scalars(2)
                wc_s => wav(v,k)%data(d)%elts
                call apply_onescale_d (compress_scalar, grid(d), l, z_null, 0, 1)
                nullify (wc_s)
             end do
             wc_u => wav(S_VELO,k)%data(d)%elts
             call apply_onescale_d (compress_vector, grid(d), l, z_null, 0, 0)
             nullify (wc_u)
          end do
       end do
    end do
    wav%bdry_uptodate = .false.
  end subroutine compress_wavelets


  subroutine compress_wavelets_scalar_0 (wav)
    ! Sets scalar wavelets associated with inactive grid points to zero
    
    implicit none
    
    type(Float_Field), intent(inout), target :: wav

    integer :: d, l

    ! No exchange: compress reads only the masks and writes zeros (HALO RULES 1 and 2), and the caller's inverse
    ! transform exchanges the wavelets before reading them
    do d = 1, size (grid)
       do l = level_start+1, level_end
          wc_s => wav%data(d)%elts
          call apply_onescale_d (compress_scalar, grid(d), l, z_null, 0, 1)
          nullify (wc_s)
       end do
    end do
    wav%bdry_uptodate = .false.
  end subroutine compress_wavelets_scalar_0


  subroutine compress_wavelets_scalar_1 (wav)
    ! Sets scalar wavelets associated with inactive grid points to zero
    
    implicit none
    
    type(Float_Field), intent(inout), target :: wav(:)

    integer :: d, k, l

    ! No exchange: compress reads only the masks and writes zeros (HALO RULES 1 and 2), and the caller's inverse
    ! transform exchanges the wavelets before reading them
    do k = 1, size(wav)
       do d = 1, size (grid)
          do l = level_start+1, level_end
             wc_s => wav(k)%data(d)%elts
             call apply_onescale_d (compress_scalar, grid(d), l, z_null, 0, 1)
             nullify (wc_s)
          end do
       end do
    end do
    wav%bdry_uptodate = .false.
  end subroutine compress_wavelets_scalar_1


  subroutine compress_wavelets_velo (wav)
    ! Sets wavelets associated with inactive grid points to zero
    
    implicit none
    
    type(Float_Field), intent(inout), target :: wav(:)

    integer :: d, k, l
    
    do k = 1, size(wav)
       do d = 1, size (grid)
          do l = level_start+1, level_end
             wc_u => wav(k)%data(d)%elts
             call apply_onescale_d (compress_vector, grid(d), l, z_null, 0, 0)
             nullify (wc_u)
          end do
       end do
    end do
    wav%bdry_uptodate = .false.
  end subroutine compress_wavelets_velo


  subroutine compress_scalar (dom, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    
    integer :: id_i

    id_i = idx (i, j, offs, dims) + 1
    
    ! Wavelet compression (mask logic): the wavelets of inactive nodes are zero
    if (dom%mask_n%elts(id_i) < ADJZONE) wc_s(id_i) = 0.0_dp
  end subroutine compress_scalar


  subroutine compress_vector (dom, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer :: e, id

    id = idx (i, j, offs, dims)
    
    do e = 1, EDGE
       ! Wavelet compression (mask logic): the wavelets of inactive edges are zero
       if (dom%mask_e%elts(EDGE*id+e) < ADJZONE) wc_u(EDGE*id+e) = 0.0_dp
    end do
  end subroutine compress_vector


  subroutine WT_after_step (scaling, wavelet, l_start0, inverse)
    ! Compute wavelets and interpolate solution onto adaptive grid (including ZERO mask cells)
    ! inverse = .false.: the forward transform only. The dynamics' last call takes it, as main_mod's
    ! adapt_grid follows at once: the adapt reads these wavelets (and its thresholds the values in scaling before the
    ! inverse transform), then its own inverse transform rebuilds the finer levels from the same coarse values and wavelets
    
    implicit none
    
    type(Float_Field), target,   intent(inout) :: scaling(:,:), wavelet(:,:)
    integer,           optional, intent(in)    :: l_start0
    logical,           optional, intent(in)    :: inverse

    integer :: d, k, l, l_start, v
    logical :: root_details

    ! l_start0 = level_start-1 also computes the wavelets of level_start (relative to the level below)
    root_details = .false.
    if (present(l_start0)) then
       l_start = l_start0
       if (l_start0 < level_start) then
          if (ROOT_LEVEL < level_start) then ! restrict velocity onto the scaffold level below level_start
             do k = 1, size(scaling,2)
                do d = 1, size(grid)
                   velo => scaling(S_VELO,k)%data(d)%elts
                   call apply_interscale_d (restrict_velo, grid(d), level_start-1, k, 0, 0)
                   nullify (velo)
                end do
             end do
             scaling(S_VELO,:)%bdry_uptodate = .false. ! restriction changed level_start-1
          else ! computational root level: no level below (see root_scalar_wavelets and root_velo_wavelets)
             root_details = .true.
             l_start      = level_start
          end if
       end if
    else
       l_start = level_start
    end if

    call update_bdry (scaling, NONE, 904, rows=state_rows (FORWARD_SCALAR, FORWARD_VELO))
    if (root_details) call prepare_root_corner_velo (scaling(S_VELO,:))

    ! One layer at a time, so that a layer's wavelets stay in the cache throughout. Layers are independent of each other.
    !
    ! No compress_wavelets afterwards: it would find nothing to set to zero. zero_float clears every wavelet, and the
    ! kernels below write a wavelet only where the mask is >= ADJZONE: each scalar and inner-edge wavelet under its own
    ! mask, the two halves of an outer edge (and their pentagon corrections) under the mask of one half. The other half
    ! has the same mask: mask_mod marks the two halves of a parent edge together, and their wavelets are opposite, so
    ! the tolerance test marks both or neither.
    do k = 1, size(scaling,2)
       call zero_float (wavelet(:,k))

       if (root_details) then
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                scalar => scaling(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call root_scalar_wavelets (grid(d))
                nullify (scalar, wc_s)
             end do
             velo => scaling(S_VELO,k)%data(d)%elts
             wc_u => wavelet(S_VELO,k)%data(d)%elts
             call root_velo_wavelets (grid(d), d, k)
             nullify (velo, wc_u)
          end do
          wavelet(:,k)%bdry_uptodate = .false.
       end if
       do l = l_start, level_end-1
          do d = 1, size(grid)
             do v = scalars(1), scalars(2)
                scalar => scaling(v,k)%data(d)%elts
                wc_s   => wavelet(v,k)%data(d)%elts
                call apply_interscale_d (compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
                nullify (scalar, wc_s)
             end do
             velo => scaling(S_VELO,k)%data(d)%elts
             wc_u => wavelet(S_VELO,k)%data(d)%elts
             call apply_to_penta_d (zero_penta_corners, grid(d), l, z_null) ! Interp_outer_velo reads them at level l
             call apply_interscale_d (compute_velo_wavelets, grid(d), l, z_null, 0, 0)
             call apply_to_penta_d (compute_velo_wavelets_penta, grid(d), l, z_null)
             nullify (velo, wc_u)
          end do
          wavelet(:,k)%bdry_uptodate = .false.
       end do

       wavelet(:,k)%bdry_uptodate = .false. ! zero_float wrote the layer (HALO RULES 2)
    end do
    if (present (inverse)) then
       if (.not. inverse) then
          call poison_zero (scaling) ! ZERO-node poison build only (zero_poison_mod)
          return
       end if
    end if
    call inverse_wavelet_transform (wavelet, scaling)
    call poison_zero (scaling)
  end subroutine WT_after_step


  subroutine split_step_start (q)
    ! Start a split step: every change of the solution outside the RK stages (Simple physics and its soil, ocean vertical
    ! diffusion and the TKE step, the vertical remap, a pointwise Euler forcing). Keeps q^n and sets the column flags
    ! (wavelet_mod's split_col). The step itself then changes q, at least at every flagged node and the edges it owns;
    ! split_step_end finishes it
    implicit none
    type(Float_Field), intent(in) :: q(:,:)

    call split_interp_init ! split_col's flags on the current masks
    call keep_copy_2 (q_split, q)
  end subroutine split_step_start


  subroutine split_step_end (q, wav, inverse)
    ! Finish a split step, in increment form (wavelet_mod's split_increment and restrict_increment):
    !   1. delta = q* - q^n at the nodes split_col flags (mask >= ADJZONE and the TRSK-only nodes read before the inverse
    !      transform) and the edges they own, zero elsewhere;
    !   2. delta restricted from level_end down to level_start-1: R_p (subsample and lift) for every node field, R_u (half-edge
    !      mean) for velocity, so that each coarse value is the restriction of the finer level, as after an RK stage;
    !   3. q = q^n + delta, then WT_after_step (.., level_start-1): wavelets, compression, inverse transform.
    ! The inverse transform then reproduces every computed value the adaptive grid keeps (mask >= ADJZONE), and rebuilds the
    ! others from the coarser levels, as after an RK stage. q and wav: the same levels as at split_step_start.
    ! inverse = .false.: the forward transform and the compression only, for a split step the adapt follows at once (the
    ! remap after the dynamics), as WT_after_step's inverse argument
    implicit none
    type(Float_Field), intent(inout), target :: q(:,:), wav(:,:)
    logical, optional,  intent(in)            :: inverse

    call split_increment (q, q_split)
    call restrict_increment (q, q_split, wav)
    call WT_after_step (q, wav, level_start-1, inverse)
  end subroutine split_step_end


  subroutine keep_copy_2 (dst, src)
    ! dst = src, in dst's own storage when it has src's shape and sizes (no reallocation), else by intrinsic assignment
    implicit none
    type(Float_Field), allocatable, intent(inout) :: dst(:,:)
    type(Float_Field),              intent(in)    :: src(:,:)
    integer :: k, v

    if (.not. same_sizes_2 (dst, src)) then
       dst = src
       return
    end if
    do k = 1, size (src,2)
       do v = 1, size (src,1)
          call copy_field (dst(v,k), src(v,k))
       end do
    end do
  end subroutine keep_copy_2


  subroutine keep_copy_1 (dst, src)
    ! keep_copy_2 for a field list (the TKE closure's tke)
    implicit none
    type(Float_Field), allocatable, intent(inout) :: dst(:)
    type(Float_Field),              intent(in)    :: src(:)
    integer :: k
    logical :: same

    same = allocated (dst)
    if (same) same = size (dst) == size (src)
    if (same) then
       do k = 1, size (src)
          same = same_field (dst(k), src(k))
          if (.not. same) exit
       end do
    end if
    if (.not. same) then
       dst = src
       return
    end if
    do k = 1, size (src)
       call copy_field (dst(k), src(k))
    end do
  end subroutine keep_copy_1


  logical function same_sizes_2 (dst, src)
    implicit none
    type(Float_Field), allocatable, intent(in) :: dst(:,:)
    type(Float_Field),              intent(in) :: src(:,:)
    integer :: k, v

    same_sizes_2 = allocated (dst)
    if (.not. same_sizes_2) return
    same_sizes_2 = all (shape (dst) == shape (src))
    do k = 1, size (src,2)
       do v = 1, size (src,1)
          if (.not. same_sizes_2) return
          same_sizes_2 = same_field (dst(v,k), src(v,k))
       end do
    end do
  end function same_sizes_2


  logical function same_field (a, b)
    ! a and b have allocated data of the same sizes
    implicit none
    type(Float_Field), intent(in) :: a, b
    integer :: d

    same_field = allocated (a%data) .and. allocated (b%data)
    if (.not. same_field) return
    same_field = size (a%data) == size (b%data)
    do d = 1, size (b%data)
       if (.not. same_field) return
       same_field = allocated (a%data(d)%elts) .and. allocated (b%data(d)%elts)
       if (same_field) same_field = size (a%data(d)%elts) == size (b%data(d)%elts)
    end do
  end function same_field


  subroutine copy_field (dst, src)
    ! dst = src for fields of the same sizes (same_field), every component, without reallocation
    implicit none
    type(Float_Field), intent(inout) :: dst
    type(Float_Field), intent(in)    :: src
    integer :: d, n

    dst%pos           = src%pos
    dst%bdry_tag      = src%bdry_tag
    dst%bdry_uptodate = src%bdry_uptodate
    dst%bdry_epoch    = src%bdry_epoch
    dst%bdry_minus    = src%bdry_minus
    dst%bdry_plus     = src%bdry_plus
    do d = 1, size (src%data)
       n = src%data(d)%length ! the storage beyond it is spare (dyn_arrays grown_size) and is never read
       dst%data(d)%length    = n
       dst%data(d)%elts(1:n) = src%data(d)%elts(1:n)
    end do
  end subroutine copy_field


  subroutine split_scalar_start (q)
    ! split_step_start for a node field of its own (the TKE closure's tke)
    implicit none
    type(Float_Field), intent(inout), target :: q(:)

    if (tke_inv_pending) then ! this split step reads tke at every level, so the deferred inverse transform runs first
       call inverse_scalar_transform (wav_tke, q)
       tke_inv_pending = .false.
    end if
    call keep_copy_1 (tke_split, q)
  end subroutine split_scalar_start


  subroutine split_scalar_end (q, wav)
    ! split_step_end for a node field of its own (the TKE closure's tke). Its inverse transform starts at level_start, so its
    ! wavelets are needed from level_start+1 on: WT_after_scalar's default. The inverse transform waits for the next reader
    ! of tke (split_scalar_start) or is left to the next adapt (tke_inv_pending)
    implicit none
    type(Float_Field), intent(inout), target :: q(:), wav(:)

    call split_increment (q, tke_split)
    call restrict_increment (q, tke_split, wav)
    call WT_after_scalar (q, wav, inverse = .false.)
    call poison_zero1 (q) ! ZERO-node poison build only (zero_poison_mod)
    tke_inv_pending = .true.
  end subroutine split_scalar_end


  subroutine WT_after_scalar_0 (scaling, wavelet, l_start0)
    ! Compute wavelets and interpolate solution onto adaptive grid (including ZERO mask cells)
    
    implicit none
    
    type(Float_Field), target,   intent(inout) :: scaling, wavelet
    integer,           optional, intent(in)    :: l_start0

    integer :: d, l, l_start

    call zero_float (wavelet)

    if (.not. present(l_start0)) then
       l_start = level_start
    else
       l_start = l_start0
    end if

    call update_bdry (scaling, NONE, 905, rows=FORWARD_SCALAR)

    do l = l_start, level_end-1
       do d = 1, size(grid)
          scalar => scaling%data(d)%elts
          wc_s   => wavelet%data(d)%elts
          call apply_interscale_d (compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
          nullify (scalar, wc_s)
       end do
       wavelet%bdry_uptodate = .false.
    end do
    call compress_wavelets_scalar (wavelet)
    call inverse_scalar_transform (wavelet, scaling)
  end subroutine WT_after_scalar_0


  subroutine WT_after_scalar_1 (scaling, wavelet, l_start0, inverse)
    ! Compute wavelets and interpolate solution onto adaptive grid (including ZERO mask cells)
    
    implicit none

    type(Float_Field), target,   intent(inout) :: scaling(:), wavelet(:)
    integer,           optional, intent(in)    :: l_start0
    logical,           optional, intent(in)    :: inverse ! .false.: the forward transform and the compression only
    
    integer :: d, k, l, l_start

    if (.not. present(l_start0)) then
       l_start = level_start
    else
       l_start = l_start0
    end if

    call update_bdry (scaling, NONE, 906, rows=FORWARD_SCALAR)

    do k = 1, size (scaling) ! one layer at a time (WT_after_step)
       call zero_float (wavelet(k))
       do l = l_start, level_end-1
          do d = 1, size(grid)
             scalar => scaling(k)%data(d)%elts
             wc_s   => wavelet(k)%data(d)%elts
             call apply_interscale_d (compute_scalar_wavelets, grid(d), l, z_null, 0, 0)
             nullify (scalar, wc_s)
          end do
          wavelet(k)%bdry_uptodate = .false.
       end do
       call compress_wavelets_scalar (wavelet(k))
    end do
    if (present (inverse)) then
       if (.not. inverse) return
    end if
    call inverse_scalar_transform (wavelet, scaling)
  end subroutine WT_after_scalar_1


  subroutine WT_after_velo (scaling, wavelet, l_start0)
    ! Compute wavelets and interpolate solution onto adaptive grid (including ZERO mask cells)
    
    implicit none

    type(Float_Field), target,   intent(inout) :: scaling(:), wavelet(:)
    integer,           optional, intent(in)    :: l_start0
    
    integer :: d, k, l, l_start

    call zero_float (wavelet)

    if (.not. present(l_start0)) then
       l_start = level_start
    else
       l_start = l_start0
       if (l_start0 < level_start) then ! restrict velocity onto the scaffold level below level_start
       do k = 1, size(scaling)
          do d = 1, size(grid)
             velo => scaling(k)%data(d)%elts
             call apply_interscale_d (restrict_velo, grid(d), level_start-1, k, 0, 0)
             nullify (velo)
          end do
       end do
       scaling%bdry_uptodate = .false. ! restriction changed level_start-1
       end if
    end if

    call update_bdry (scaling, NONE, 907, rows=FORWARD_VELO)

    do k = 1, size(scaling)
       do l = l_start, level_end-1
          do d = 1, size(grid)
             velo => scaling(k)%data(d)%elts
             wc_u => wavelet(k)%data(d)%elts
             call apply_to_penta_d (zero_penta_corners, grid(d), l, z_null) ! Interp_outer_velo reads them at level l
             call apply_interscale_d (compute_velo_wavelets, grid(d), l, z_null, 0, 0)
             call apply_to_penta_d (compute_velo_wavelets_penta, grid(d), l, z_null)
             nullify (velo, wc_u)
          end do
          wavelet(k)%bdry_uptodate = .false.
       end do
    end do
    call compress_wavelets_velo (wavelet)
    call inverse_velo_transform (wavelet, scaling)
  end subroutine WT_after_velo


  subroutine fill_up_grid_and_IWT (l)
    ! Fills grid up to level l and does inverse wavelet transform of solution onto grid
    
    implicit none
    
    integer, intent(in) :: l
    
    integer :: old_level_start
    
    old_level_start = level_start
    do while (level_start < l)
       if (rank == 0) write(6,'(a,i2)') 'Filling up level ', level_start+1
       call fill_up_level
    end do
    call inverse_wavelet_transform (wav_coeff, sol, jmin_in=old_level_start)
    
    call update_bdry (sol, NONE, 908)
  end subroutine fill_up_grid_and_IWT

  
end module adapt_mod

module zero_poison_mod
  ! ZERO-node poison build (make ZERO_POISON=true, which defines ZERO_POISON): a check that no computation writes or reads
  ! the nodes and edges of mask ZERO (domain_ops_mod, COMPUTED NODES). Without the option every routine here returns at
  ! once and the build is unchanged.
  !
  ! With it:
  !   poison_zero, poison_zero1 (after every wavelet transform of sol and tke: WT_after_step, its forward-only path
  !        included, split_scalar_end, the adapt's inverse transform, a restart's (checkpoint or regrid) inverse transform)
  !        write a quiet NaN at the owned nodes and edges of mask ZERO; the halos follow by exchange (bdry_uptodate is
  !        cleared). The inverse transform rebuilds those values from the coarser ones, so a value read there before the
  !        next inverse transform is the NaN
  !   Prolong_scalar (wavelet_mod, in every inverse transform) writes NaN at the even nodes of mask ZERO: the transform
  !        reads only the nodes of mask >= CARRIER (mask_mod mask_carriers), so a NaN that reaches a node of mask
  !        >= CARRIER shows a read of a ZERO node inside the transform
  !   poison_trend (at the start of a trend evaluation) writes NaN in the trend at every owned node and edge that is not
  !        computed (mask < TRSK): the trends are computed at mask >= TRSK only, and the Runge-Kutta updates read them
  !        there only (computed_runs_mod)
  !   check_computed, check_computed1 (at the end of each time step) count the NaN at the owned nodes and edges of mask
  !        > ZERO by class, lo (CARRIER), T (TRSK <= mask < ADJZONE) and A (mask >= ADJZONE), and print the first of
  !        each (ZXNAN lines). A clean run prints none: the log rows of a poison build then match those of a plain build
  !        byte for byte
  !   extra_row_visits (wavelet_mod, in inverse_wavelet_transform) writes NaN instead of zero at the corner halo edges
  !        whose value would depend on a velocity wavelet in the halo, which is not exchanged: nothing may read them
  ! Owned slots are the patch interior, i, j = 0..PATCH_SIZE-1, of the patches of levels level_start..level_end
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
  use kind_mod,   only : dp
  use shared_mod, only : ADJZONE, AT_EDGE, CARRIER, AT_NODE, EDGE, istep_cumul, level_end, level_start, N_BDRY, TRSK, ZERO
  use patch_mod,  only : PATCH_SIZE
  use arch_mod,   only : rank
  use domain_mod, only : Float_Field, get_offs_Domain, grid, idx
  implicit none
  private
  public :: check_computed, check_computed1, poison_trend, poison_zero, poison_zero1, ZERO_POISON_BUILD

#ifdef ZERO_POISON
  logical, parameter :: ZERO_POISON_BUILD = .true.
#else
  logical, parameter :: ZERO_POISON_BUILD = .false.
#endif
  integer, parameter :: MAXLINES = 8 ! ZXNAN lines per rank
  integer, save      :: nlines   = 0

contains

  subroutine poison_zero (q)
    ! NaN at the owned ZERO nodes and edges of every field of q
    type(Float_Field), intent(inout) :: q(:,:)
    integer :: k, v

    if (.not. ZERO_POISON_BUILD) return
    do k = 1, size (q,2)
       do v = 1, size (q,1)
          call poison_field (q(v,k), CARRIER)
       end do
    end do
  end subroutine poison_zero


  subroutine poison_zero1 (q)
    type(Float_Field), intent(inout) :: q(:)
    integer :: k

    if (.not. ZERO_POISON_BUILD) return
    do k = 1, size (q)
       call poison_field (q(k), CARRIER)
    end do
  end subroutine poison_zero1


  subroutine poison_trend (dq)
    ! NaN at the owned nodes and edges where the trend is not computed (nodes of mask < TRSK, edges of mask < ADJZONE)
    type(Float_Field), intent(inout) :: dq(:,:)
    integer :: k, v

    if (.not. ZERO_POISON_BUILD) return
    do k = 1, size (dq,2)
       do v = 1, size (dq,1)
          call poison_field (dq(v,k), merge (ADJZONE, TRSK, dq(v,k)%pos == AT_EDGE))
       end do
    end do
  end subroutine poison_trend


  subroutine poison_field (f, below)
    ! NaN at the owned nodes (node field) or edges (edge field) of mask < below
    type(Float_Field), intent(inout) :: f
    integer,           intent(in)    :: below

    integer  :: d, e, i, id, j, jp, l, p
    integer  :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    real(dp) :: qnan

    if (.not. allocated (f%data)) return
    qnan = ieee_value (0.0_dp, ieee_quiet_nan)
    do d = 1, size (grid)
       if (.not. allocated (f%data(d)%elts)) cycle
       do l = level_start, level_end
          do jp = 1, grid(d)%lev(l)%length
             p = grid(d)%lev(l)%elts(jp)
             call get_offs_Domain (grid(d), p, offs, dims)
             do j = 0, PATCH_SIZE-1
                do i = 0, PATCH_SIZE-1
                   id = idx (i, j, offs, dims)
                   if (f%pos == AT_NODE) then
                      if (id+1 > size (f%data(d)%elts)) cycle
                      if (grid(d)%mask_n%elts(id+1) < below) f%data(d)%elts(id+1) = qnan
                   else if (f%pos == AT_EDGE) then
                      do e = 1, EDGE
                         if (EDGE*id+e > size (f%data(d)%elts)) cycle
                         if (grid(d)%mask_e%elts(EDGE*id+e) < below) f%data(d)%elts(EDGE*id+e) = qnan
                      end do
                   end if
                end do
             end do
          end do
       end do
    end do
    f%bdry_uptodate = .false.
  end subroutine poison_field


  subroutine check_computed (q, tag)
    type(Float_Field), intent(in) :: q(:,:)
    character(len=*),  intent(in) :: tag
    integer :: k, v

    if (.not. ZERO_POISON_BUILD) return
    do k = 1, size (q,2)
       do v = 1, size (q,1)
          call check_field (q(v,k), tag, v, k)
       end do
    end do
  end subroutine check_computed


  subroutine check_computed1 (q, tag)
    type(Float_Field), intent(in) :: q(:)
    character(len=*),  intent(in) :: tag
    integer :: k

    if (.not. ZERO_POISON_BUILD) return
    do k = 1, size (q)
       call check_field (q(k), tag, 1, k)
    end do
  end subroutine check_computed1


  subroutine check_field (f, tag, v, k)
    ! Count the NaN at the owned nodes or edges of mask > ZERO by class; print the first of each class
    type(Float_Field), intent(in) :: f
    character(len=*),  intent(in) :: tag
    integer,           intent(in) :: v, k

    integer          :: c, cnt(3), d, e, first(5,3), i, id, j, jp, l, m, p
    integer          :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    real(dp)         :: x
    character(len=2), parameter :: CNAME(3) = ['lo', 'T ', 'A ']

    if (.not. allocated (f%data)) return
    cnt = 0; first = -1
    do d = 1, size (grid)
       if (.not. allocated (f%data(d)%elts)) cycle
       do l = level_start, level_end
          do jp = 1, grid(d)%lev(l)%length
             p = grid(d)%lev(l)%elts(jp)
             call get_offs_Domain (grid(d), p, offs, dims)
             do j = 0, PATCH_SIZE-1
                do i = 0, PATCH_SIZE-1
                   id = idx (i, j, offs, dims)
                   do e = 1, merge (EDGE, 1, f%pos == AT_EDGE)
                      if (f%pos == AT_NODE) then
                         if (id+1 > size (f%data(d)%elts)) cycle
                         m = grid(d)%mask_n%elts(id+1); x = f%data(d)%elts(id+1)
                      else
                         if (EDGE*id+e > size (f%data(d)%elts)) cycle
                         m = grid(d)%mask_e%elts(EDGE*id+e); x = f%data(d)%elts(EDGE*id+e)
                      end if
                      if (m <= ZERO .or. .not. ieee_is_nan (x)) cycle
                      c = 1
                      if (m >= TRSK)    c = 2
                      if (m >= ADJZONE) c = 3
                      cnt(c) = cnt(c) + 1
                      if (first(1,c) < 0) first(:,c) = [l, d, i, j, m]
                   end do
                end do
             end do
          end do
       end do
    end do
    do c = 1, 3
       if (cnt(c) == 0 .or. nlines >= MAXLINES) cycle
       nlines = nlines + 1
       write (6,'(a,i0,a,i0,3a,i0,a,i0,3a,i0,a,5(1x,i0))') 'ZXNAN rank ', rank, ' step ', istep_cumul, ' ', trim (tag), &
            ' v ', v, ' k ', k, ' class ', CNAME(c), ' n ', cnt(c), ' first (l d i j mask)', first(:,c)
    end do
  end subroutine check_field
end module zero_poison_mod

module computed_runs_mod
  ! The storage runs that a whole-field update (the Runge-Kutta updates of time_integr_mod, the explicit free-surface
  ! updates of barotropic_2d_mod) writes, per position (AT_NODE, AT_EDGE) of one Domain: from the first slot of the
  ! storage advanced in time (first_step_node: level_start-1, or the root patch and its boundary patches with a
  ! computational root) to the end of the field, the runs of get_halo_free_runs (HALO RULES 8 in comm_mpi: every
  ! caller runs WT_after_step next, whose exchange writes the fed halo slots) restricted to the slots whose trend is
  ! computed: mask_n >= TRSK at nodes (domain_ops_mod, COMPUTED NODES) and mask_e >= ADJZONE at edges (ops_mod, KEPT EDGES).
  ! The other slots keep their values until the next inverse wavelet transform rebuilds them.
  use kind_mod,     only : dp
  use shared_mod,   only : ADJZONE, AT_EDGE, AT_NODE, EDGE, TRSK
  use domain_mod,   only : Float_Field, first_step_node, grid
  use patch_mod,    only : PATCH_SIZE
  use comm_mod,     only : halo_edge_fed, halo_slot_fed
  use comm_mpi_mod, only : Halo_Free_Runs, get_halo_free_runs, halo_epoch
  implicit none
  private
  public :: Slot_Runs, computed_runs, set_computed_runs, zero_unfed_halo

  type :: Slot_Runs
     integer :: n = 0
     integer, allocatable :: first(:), last(:)
  end type Slot_Runs

  type(Slot_Runs), target, save :: computed_runs(AT_NODE:AT_EDGE)

  ! The unfed halo slots of each Domain (HALO RULES 6 in comm_mpi): in no patch interior and in no receive list. Listed
  ! once per halo_epoch (HALO RULES 5)
  type(Slot_Runs), allocatable, save :: unfed_halo(:,:) ! (AT_NODE:AT_EDGE, Domain)
  integer,                      save :: unfed_epoch = 0

contains

  subroutine set_computed_runs (d, n_edge, n_node)
    ! computed_runs of Domain d for edge fields of length n_edge and node fields of length n_node. Built on the current
    ! masks at every call: a call costs one pass over the masks, which the update it serves repeats for every field
    integer, intent(in) :: d, n_edge, n_node

    call build (AT_NODE, n_node)
    call build (AT_EDGE, n_edge)
  contains
    subroutine build (pos, iend)
      integer, intent(in) :: pos, iend

      integer :: i, ibeg, n, r
      logical :: on
      type(Halo_Free_Runs), pointer :: hf

      ibeg = (1+2*(pos-1)) * first_step_node (grid(d)) + 1
      hf => get_halo_free_runs (d, pos, ibeg, iend)
      associate (cr => computed_runs(pos))
        if (.not. allocated (cr%first)) allocate (cr%first(256), cr%last(256))
        n = 0
        do r = 1, size(hf%first)
           on = .false.
           do i = hf%first(r), hf%last(r)
              if (computed (pos, i)) then
                 if (on) then
                    cr%last(n) = i
                 else
                    n = n + 1
                    if (n > size(cr%first)) call grow (cr)
                    cr%first(n) = i; cr%last(n) = i
                    on = .true.
                 end if
              else
                 on = .false.
              end if
           end do
        end do
        cr%n = n
      end associate
    end subroutine build


    logical function computed (pos, i)
      integer, intent(in) :: pos, i

      if (pos == AT_NODE) then
         computed = .false.
         if (i <= grid(d)%mask_n%length) computed = grid(d)%mask_n%elts(i) >= TRSK
      else
         computed = .false.
         if (i <= grid(d)%mask_e%length) computed = grid(d)%mask_e%elts(i) >= ADJZONE
      end if
    end function computed
  end subroutine set_computed_runs


  subroutine zero_unfed_halo (dq)
    ! Zero at the unfed halo slots of the trend. No exchange writes them and the dynamics computes no value there, but
    ! the flux restriction reads some (the pentagon corner slots, HALO RULES 6 (b), and the slots of patches that exist
    ! on no Domain, 6 (a)). They held zero when the whole trend was zeroed before each evaluation; this keeps that value
    ! there, and only there, so that what the restriction reads does not depend on an earlier evaluation
    type(Float_Field), intent(inout) :: dq(:,:)

    integer :: d, k, n, pos, r, v

    if (allocated (unfed_halo)) then
       if (unfed_epoch /= halo_epoch .or. size (unfed_halo,2) /= size (grid)) deallocate (unfed_halo)
    end if
    if (.not. allocated (unfed_halo)) then
       allocate (unfed_halo(AT_NODE:AT_EDGE,size(grid)))
       do d = 1, size (grid)
          call list_unfed (d)
       end do
       unfed_epoch = halo_epoch
    end if

    do k = 1, size (dq,2)
       do v = 1, size (dq,1)
          if (.not. allocated (dq(v,k)%data)) cycle
          pos = dq(v,k)%pos
          do d = 1, size (grid)
             n = size (dq(v,k)%data(d)%elts)
             associate (u => unfed_halo(pos,d))
               do r = 1, u%n
                  if (u%first(r) > n) exit
                  dq(v,k)%data(d)%elts(u%first(r):min (u%last(r), n)) = 0.0_dp
               end do
             end associate
          end do
       end do
    end do
  end subroutine zero_unfed_halo


  subroutine list_unfed (d)
    ! unfed_halo(:,d): the runs of node slots, and of edge slots, outside every patch interior and fed by no exchange
    integer, intent(in) :: d

    integer :: i, n_node, p, s
    logical, allocatable :: interior(:)

    n_node = grid(d)%node%length
    allocate (interior(n_node))
    interior = .false.
    do p = 1, grid(d)%patch%length
       s = grid(d)%patch%elts(p)%elts_start
       interior(s+1:min (s+PATCH_SIZE**2, n_node)) = .true.
    end do

    call runs (unfed_halo(AT_NODE,d), n_node, 1)
    call runs (unfed_halo(AT_EDGE,d), EDGE*n_node, EDGE)
    deallocate (interior)
  contains
    subroutine runs (cr, m, stride)
      type(Slot_Runs), intent(inout) :: cr
      integer,         intent(in)    :: m, stride

      integer :: n
      logical :: on, unfed

      allocate (cr%first(256), cr%last(256))
      n = 0; on = .false.
      do i = 1, m
         unfed = .not. interior((i-1)/stride+1)
         if (unfed) then
            if (stride == 1) then
               unfed = .not. halo_slot_fed (d, i-1)
            else
               unfed = .not. halo_edge_fed (d, i-1)
            end if
         end if
         if (unfed) then
            if (on) then
               cr%last(n) = i
            else
               n = n + 1
               if (n > size(cr%first)) call grow (cr)
               cr%first(n) = i; cr%last(n) = i
               on = .true.
            end if
         else
            on = .false.
         end if
      end do
      cr%n = n
    end subroutine runs
  end subroutine list_unfed


  subroutine grow (cr)
    type(Slot_Runs), intent(inout) :: cr
    integer, allocatable :: a(:), b(:)

    allocate (a(2*size(cr%first)), b(2*size(cr%first)))
    a(1:size(cr%first)) = cr%first; b(1:size(cr%last)) = cr%last
    call move_alloc (a, cr%first); call move_alloc (b, cr%last)
  end subroutine grow
end module computed_runs_mod

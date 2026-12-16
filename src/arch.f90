module arch_mod

  use mpi_f08
  use iso_fortran_env, only : int64

  use kind_mod,   only : dp
  use shared_mod, only : MIN_LEVEL, N_GLO_DOMAIN, N_SUB_DOM, N_SUB_DOM_PER_DIM, n_domain, ROOT_LEVEL, run_id

  implicit none

  private
  public :: MPI_IN, MPI_DP, MPI_SP
  public :: abort_run, barrier, comm, cp_load, cp_nbytes, distribute_grid, glo_id, finalize, init_arch_mod, loc_id, n_process, &
       owner, rank

  type(MPI_Comm)                :: comm
  type(MPI_Datatype), parameter :: MPI_IN = MPI_INTEGER
  type(MPI_Datatype), parameter :: MPI_DP = MPI_DOUBLE_PRECISION
  type(MPI_Datatype), parameter :: MPI_SP = MPI_REAL
  
  integer                       :: n_process, rank
  integer                       :: loc_id(N_GLO_DOMAIN), owner(N_GLO_DOMAIN) 
  integer,          allocatable :: glo_id(:,:)
  integer,          allocatable :: cp_load(:)   ! checkpoint directory: load of each global domain
  integer(int64),   allocatable :: cp_nbytes(:) ! checkpoint directory: serialized size (bytes) of each global domain
  
  
contains

  subroutine init_arch_mod
    
    implicit none
    
    logical, save :: initialized = .false.

    if (initialized) return ! initialize only once

    call MPI_Init 

    comm = MPI_COMM_WORLD

    call MPI_Comm_Size (comm, n_process)
    call MPI_Comm_Rank (comm, rank)

    allocate (n_domain(n_process))
    n_domain = 0

    initialized = .true.

    if (n_process > N_GLO_DOMAIN) then
       if (rank == 0) then
          write (6,'(/,a)') "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          write (6,'(2(a,i4),a)') "!!          Number of cores ", n_process, " > number of domains ", N_GLO_DOMAIN, &
               " ... aborting             !!"
          write (6,'(a,/)') "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
       end if
       call abort_run
    end if
  end subroutine init_arch_mod
  

  subroutine distribute_grid (cp_idx)
    ! Uses simple next-fit algorithm to allocate each domain to a processor.
    ! Attempts to balance the total load using load data stored in the
    ! checkpoint directory: cp_load (active nodes and edges) for a scaffold
    ! root; cp_nbytes (stored data) for a computational root, whose domains
    ! cost about the same whatever their active count when they store the
    ! same patches.
    !
    ! For cp_idx < 0, or when balancing is not appropriate, domains are
    ! distributed equally by number.
    !
    ! Both walk the domains in the order given by domain_order, so that
    ! each rank receives a contiguous run of that order.

    implicit none

    integer, intent(in) :: cp_idx

    integer                            :: d, r, n_domain_floor
    integer                            :: order(N_GLO_DOMAIN)
    real(dp), dimension(:), allocatable :: wgt_d
    logical                            :: next_fit

    real(dp)                           :: balanced_wgt
    real(dp)                           :: imbalance_goal
    real(dp), dimension(n_process)     :: wgt_cur_rank

    real(dp), parameter :: init_goal = 0.05_dp
    real(dp), parameter :: incr_goal = 1.20_dp

    allocate(wgt_d(N_GLO_DOMAIN))

    if (rank == 0) then

       call domain_order (order)

       next_fit = cp_idx >= 0 .and. &
            n_process > 1 .and. &
            n_process < N_GLO_DOMAIN

       if (next_fit) then

          !
          ! Load values have already been read from the checkpoint
          ! directory by read_checkpoint_directory().
          !
          if (.not. allocated(cp_load)) then
             error stop "distribute_grid: cp_load is not allocated"
          end if

          if (size(cp_load) /= N_GLO_DOMAIN) then
             error stop "distribute_grid: wrong size for cp_load"
          end if

          if (ROOT_LEVEL == MIN_LEVEL) then
             if (.not. allocated(cp_nbytes)) then
                error stop "distribute_grid: cp_nbytes is not allocated"
             end if
             if (size(cp_nbytes) /= N_GLO_DOMAIN) then
                error stop "distribute_grid: wrong size for cp_nbytes"
             end if
             wgt_d = real(cp_nbytes, kind=dp)
          else
             wgt_d = real(cp_load, kind=dp) ! integer sums are exact in dp: the same balance as before
          end if

          balanced_wgt = &
               sum(wgt_d) / real(n_process, kind=dp)

          !
          ! With every weight zero no domain reaches the balanced
          ! weight: next-fit would never place one and would raise its
          ! imbalance goal forever. Split equally, as a fresh start does.
          !
          next_fit = balanced_wgt > 0.0_dp

          if (.not. next_fit) write(6,'(a,/)') &
               'distribute_grid: every domain weight is zero; domains split equally'

       end if

       if (next_fit) then

          !
          ! Use a variant of next-fit to maximize balance subject to:
          !
          !   - every rank receives at least one domain
          !   - every domain is assigned to a rank
          !
          d = 0
          imbalance_goal = init_goal

          do while (d < N_GLO_DOMAIN)

             d = 0
             wgt_cur_rank = 0.0_dp

             do r = 1, n_process

                do while ( &
                     wgt_cur_rank(r) < balanced_wgt .and. &
                     N_GLO_DOMAIN - d > n_process - r)

                   owner(order(d+1)) = r - 1

                   wgt_cur_rank(r) = &
                        wgt_cur_rank(r) + wgt_d(order(d+1))

                   d = d + 1

                end do

                !
                ! If the final domain makes this rank too heavy,
                ! move that domain to the next rank.
                !
                if (d > 0) then
                   if (wgt_cur_rank(r) > &
                        balanced_wgt * (1.0_dp + imbalance_goal)) then

                      wgt_cur_rank(r) = &
                           wgt_cur_rank(r) - wgt_d(order(d))

                      d = d - 1

                   end if
                end if

             end do

             !
             ! If all domains could not be fitted, relax the
             ! imbalance tolerance and try again.
             !
             if (d < N_GLO_DOMAIN) then
                imbalance_goal = imbalance_goal * incr_goal
             end if

          end do

          write(6,'(a,es8.2,/)') &
               'New maximum load imbalance = ', &
               maxval(wgt_cur_rank) / balanced_wgt

       else

          !
          ! Equal distribution by number of domains.
          !
          n_domain_floor = N_GLO_DOMAIN / n_process

          d = 0

          do r = 1, n_process

             if (n_domain_floor > 0) then
                owner(order(d+1:d+n_domain_floor)) = r - 1
                d = d + n_domain_floor
             end if

             if (r <= N_GLO_DOMAIN - n_process*n_domain_floor) then
                owner(order(d+1)) = r - 1
                d = d + 1
             end if

          end do

       end if

    end if

    !
    ! Every rank now receives the new ownership map.
    !
    call MPI_Bcast( &
         owner, N_GLO_DOMAIN, MPI_IN, 0, comm)

    !
    ! Construct local domain numbering for the new distribution.
    !
    n_domain = 0

    do d = 1, N_GLO_DOMAIN

       r = owner(d)

       loc_id(d) = n_domain(r+1)

       n_domain(r+1) = n_domain(r+1) + 1

    end do

    !
    ! Construct global-domain ID list for each rank.
    !
    if (allocated(glo_id)) deallocate(glo_id)

    allocate(glo_id(n_process, maxval(n_domain)))

    glo_id = 0

    do d = 1, N_GLO_DOMAIN

       glo_id( &
            owner(d)+1, &
            loc_id(d)+1) = d - 1

    end do

    deallocate(wgt_d)

  end subroutine distribute_grid

  subroutine domain_order (order)
    ! Order in which distribute_grid walks the domains (order(k) is the k-th domain, numbered from 1).
    !
    ! Scaffold root (ROOT_LEVEL < MIN_LEVEL): global id order, i.e. the rows of each lozenge (unchanged).
    !
    ! Computational root (ROOT_LEVEL == MIN_LEVEL): lozenge by lozenge, a Hilbert curve through the
    ! N_SUB_DOM_PER_DIM x N_SUB_DOM_PER_DIM domains of the lozenge. Consecutive domains on the curve are
    ! neighbours, so a rank's contiguous run is a connected block; with equal loads, 2^(2m) consecutive domains form
    ! an aligned square (2x2 for 4 domains per rank) and 2^(2m+1) an aligned 2:1 rectangle.
    implicit none
    integer, intent(out) :: order(N_GLO_DOMAIN)

    integer :: k, loz, h, s, t, x, y, rx, ry, tmp

    if (ROOT_LEVEL /= MIN_LEVEL) then
       order = [(k, k = 1, N_GLO_DOMAIN)]
       return
    end if

    k = 0
    do loz = 0, N_GLO_DOMAIN/N_SUB_DOM - 1
       do h = 0, N_SUB_DOM - 1
          ! Position h on the curve -> domain (x, y) of the lozenge, x the fastest index of the global id
          x = 0
          y = 0
          t = h
          s = 1
          do while (s < N_SUB_DOM_PER_DIM)
             rx = iand (1, t/2)
             ry = iand (1, ieor (t, rx))
             if (ry == 0) then
                if (rx == 1) then
                   x = s - 1 - x
                   y = s - 1 - y
                end if
                tmp = x
                x   = y
                y   = tmp
             end if
             x = x + s*rx
             y = y + s*ry
             t = t/4
             s = 2*s
          end do
          k = k + 1
          order(k) = loz*N_SUB_DOM + N_SUB_DOM_PER_DIM*y + x + 1
       end do
    end do
  end subroutine domain_order


  subroutine finalize
    call MPI_Finalize
  end subroutine finalize


  subroutine barrier
    call MPI_Barrier (comm)
  end subroutine barrier


  subroutine abort_run
    call MPI_Abort (comm, 1)
  end subroutine abort_run


end module arch_mod

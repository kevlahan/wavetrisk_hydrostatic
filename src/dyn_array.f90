module dyn_arrays
  use kind_mod,   only : dp
  use shared_mod, only : Areas, Coord, N_BDRY, N_CHDRN, ORIGIN
  
  use patch_mod, only : BDRY_patch, Iu_wgt, RF_wgt, Overl_Area, patch
  
  implicit none

  private
  public :: append, extend, init
  public :: Areas_Array, Bdry_Patch_Array, Coord_Array, Float_Array, Int_Array, Iu_Wgt_Array
  public :: Logical_Array, Overl_Area_Array, Patch_Array, RF_Wgt_Array, Topo_Array
  
  type Int_Array
     integer, dimension(:), allocatable :: elts
     integer                            :: length
  end type Int_Array
  
  type Float_Array
     real(dp), dimension(:), allocatable :: elts
     integer                             :: length
  end type Float_Array

  type Logical_Array
     logical, dimension(:), allocatable :: elts
     integer                            :: length
  end type Logical_Array

  type Topo_Array
     real(dp),    dimension(:), allocatable :: elts ! four values of each node (NCAR_topo_mod)
     real(dp),    dimension(:), allocatable :: sso  ! with the SSO drag, four statistics of each node (sso_statistics_mod)
     type(Coord), dimension(:), allocatable :: node
  end type Topo_Array

  type Coord_Array
     type(Coord), dimension(:), allocatable :: elts
     integer                                :: length
  end type Coord_Array

  type Areas_Array
     type(Areas), dimension(:), allocatable :: elts
     integer                                :: length
  end type Areas_Array

  type Overl_Area_Array
     type(Overl_Area), dimension(:), allocatable :: elts
     integer                                     :: length
  end type Overl_Area_Array

  type Iu_Wgt_Array
     type(Iu_Wgt), dimension(:), allocatable :: elts
     integer                                 :: length
  end type Iu_Wgt_Array

  type RF_Wgt_Array
     type(RF_Wgt), dimension(:), allocatable :: elts
     integer                                 :: length
  end type RF_Wgt_Array

  type Patch_Array
     type(Patch), dimension(:), allocatable :: elts
     integer                                :: length
  end type Patch_Array

  type Bdry_Patch_Array
     type(Bdry_Patch), dimension(:), allocatable :: elts
     integer                                     :: length
  end type Bdry_Patch_Array

  interface init
     module procedure init_Float_Array, init_Int_Array, init_Logical_Array, &
           init_Coord_Array, init_Areas_Array, &
          init_Overl_Area_Array, init_Iu_Wgt_Array, init_RF_Wgt_Array, &
          init_Patch_Array, init_Bdry_Patch_Array
  end interface init

  interface append
     module procedure append_Int_Array, append_Float_Array, append_Coord_Array, &
          append_Areas_Array, &
          append_Overl_Area_Array, append_Iu_Wgt_Array, append_RF_Wgt_Array, &
          append_Patch_Array, append_Bdry_Patch_Array
  end interface append

  interface extend
     module procedure extend_Int_Array, extend_Float_Array, extend_Coord_Array, &
          extend_Areas_Array, &
          extend_Overl_Area_Array, extend_Iu_Wgt_Array, extend_RF_Wgt_Array, &
          extend_Patch_Array, extend_Bdry_Patch_Array
  end interface extend

  interface dbl_alloc
     module procedure dbl_alloc_Int_Array, dbl_alloc_Float_Array, &
          dbl_alloc_Coord_Array, &
          dbl_alloc_Areas_Array, dbl_alloc_Overl_Area_Array, &
          dbl_alloc_Iu_Wgt_Array, dbl_alloc_RF_Wgt_Array, &
          dbl_alloc_Patch_Array, dbl_alloc_Bdry_Patch_Array
  end interface dbl_alloc

  
contains


  subroutine init_Float_Array (arr, N)
    implicit none
    type(Float_Array), intent(out) :: arr
    integer,           intent(in)    :: N

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    arr%elts = 0.0_dp
  end subroutine init_Float_Array


  subroutine init_Int_Array (arr, N)
    implicit none
    type(Int_Array), intent(out) :: arr
    integer,         intent(in)  :: N

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    arr%elts = 0
  end subroutine init_Int_Array


  subroutine init_Logical_Array (arr, N)
    implicit none
    type(Logical_Array), intent(out) :: arr
    integer,             intent(in)  :: N

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    arr%elts = .false.
  end subroutine init_Logical_Array


  subroutine init_Coord_Array (arr, N)
    implicit none
    type(Coord_Array), intent(out) :: arr
    integer,           intent(in)  :: N

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    arr%elts = ORIGIN
  end subroutine init_Coord_Array


  subroutine init_Areas_Array (arr, N)
    type(Areas_Array), intent(out) :: arr
    integer,           intent(in)  :: N

    integer :: i

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    do i = 1, 6
       arr%elts%part(i) = 0.0_dp
    end do
    arr%elts%hex_inv = 0.0_dp
  end subroutine init_Areas_Array


  subroutine init_Overl_Area_Array (arr, N)
    implicit none
    type(Overl_Area_Array), intent(out) :: arr
    integer,                intent(in)  :: N

    integer :: i

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    do i = 1, 4
       arr%elts%a(i) = 0.0_dp
    end do
    do i = 1, 2
       arr%elts%split(i) = 0.0_dp
    end do
  end subroutine init_Overl_Area_Array


  subroutine init_Iu_Wgt_Array (arr, N)
    implicit none
    type(Iu_Wgt_Array), intent(out) :: arr
    integer,            intent(in)  :: N

    integer :: i

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    do i = 1, 9
       arr%elts%enc(i) = 0.0_dp
    end do
  end subroutine init_Iu_Wgt_Array


  subroutine init_RF_Wgt_Array (arr, N)
    implicit none
    type(RF_Wgt_Array), intent(out) :: arr
    integer,            intent(in)  :: N

    integer :: i

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    do i = 1, 3
       arr%elts%enc(i) = 0.0_dp
    end do
  end subroutine init_RF_Wgt_Array


  subroutine init_Patch_Array (arr, N)
    implicit none
    type(Patch_Array), intent(out) :: arr
    integer,           intent(in)  :: N

    integer :: i

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    arr%elts%elts_start = 0
    arr%elts%level      = 0
    do i = 1, N_CHDRN
       arr%elts%children(i) = 0
    end do
    do i = 1, N_BDRY
       arr%elts%neigh(i) = 0
    end do
    arr%elts%active  = 0
    arr%elts%deleted = .false.
  end subroutine init_Patch_Array


  subroutine init_Bdry_Patch_Array (arr, N)
    implicit none
    type(Bdry_Patch_Array), intent(out) :: arr
    integer,                intent(in)  :: N

    arr%length = N
    allocate(arr%elts(max(N,1))) ! min. 1 -> no 0 alloc
    arr%elts%elts_start = 0
    arr%elts%side       = 0
    arr%elts%neigh      = 0
  end subroutine init_Bdry_Patch_Array


  subroutine append_Int_Array (arr, item)
    type(Int_Array), intent(inout) :: arr
    integer,         intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_Int_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Int_Array


  subroutine append_Float_Array (arr, item)
    implicit none
    type(Float_Array), intent(inout) :: arr
    real(dp),          intent(in)    :: item

    if (arr%length ==  size(arr%elts)) call dbl_alloc_Float_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Float_Array


  subroutine append_Coord_Array (arr, item)
    implicit none
    type(Coord_Array), intent(inout) :: arr
    type(Coord),       intent(in)    ::  item

    if (arr%length == size(arr%elts)) call dbl_alloc_Coord_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Coord_Array


  subroutine append_Areas_Array (arr, item)
    implicit none
    type(Areas_Array), intent(inout) :: arr
    type(Areas),       intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_Areas_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Areas_Array


  subroutine append_Overl_Area_Array (arr, item)
    implicit none
    type(Overl_Area_Array), intent(inout) :: arr
    type(Overl_Area),       intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_Overl_Area_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Overl_Area_Array


  subroutine append_Iu_Wgt_Array (arr, item)
    implicit none
    type(Iu_Wgt_Array), intent(inout) :: arr
    type(Iu_Wgt),       intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_Iu_Wgt_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Iu_Wgt_Array


  subroutine append_RF_Wgt_Array (arr, item)
    implicit none
    type(RF_Wgt_Array), intent(inout) :: arr
    type(RF_Wgt),       intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_RF_Wgt_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_RF_Wgt_Array


  subroutine append_Patch_Array (arr, item)
    implicit none
    type(Patch_Array), intent(inout) :: arr
    type(Patch),       intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_Patch_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Patch_Array


  subroutine append_Bdry_Patch_Array(arr, item)
    implicit none
    type(Bdry_Patch_Array), intent(inout) :: arr
    type(Bdry_Patch),       intent(in)    :: item

    if (arr%length == size(arr%elts)) call dbl_alloc_Bdry_Patch_Array (arr, arr%length + 1)

    arr%length = arr%length + 1
    arr%elts(arr%length) = item
  end subroutine append_Bdry_Patch_Array


  subroutine extend_Int_Array (arr, N, items)
    implicit none
    type(Int_Array), intent(inout) :: arr
    integer,         intent(in)    :: items, N

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Int_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Int_Array


  subroutine extend_Float_Array (arr, N, items)
    type(Float_Array), intent(inout) :: arr
    integer,           intent(in)    :: N
    real(dp),          intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Float_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Float_Array


  subroutine extend_Coord_Array (arr, N, items)
    implicit none
    type(Coord_Array), intent(inout) :: arr
    integer,           intent(in)    :: N
    type(Coord),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Coord_Array(arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Coord_Array


  subroutine extend_Areas_Array (arr, N, items)
    implicit none
    type(Areas_Array), intent(inout) :: arr
    integer,           intent(in)    :: N
    type(Areas),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Areas_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Areas_Array


  subroutine extend_Overl_Area_Array (arr, N, items)
    implicit none
    type(Overl_Area_Array), intent(inout) :: arr
    integer,                intent(in)    :: N
    type(Overl_Area),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Overl_Area_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Overl_Area_Array


  subroutine extend_Iu_Wgt_Array (arr, N, items)
    implicit none
    type(Iu_Wgt_Array), intent(inout) :: arr
    integer,            intent(in)    :: N
    type(Iu_Wgt),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Iu_Wgt_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Iu_Wgt_Array


  subroutine extend_RF_Wgt_Array (arr, N, items)
    implicit none
    type(RF_Wgt_Array), intent(inout) :: arr
    integer,            intent(in)    :: N
    type(RF_Wgt),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_RF_Wgt_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_RF_Wgt_Array


  subroutine extend_Patch_Array (arr, N, items)
    implicit none
    type(Patch_Array), intent(inout) :: arr
    integer,           intent(in)    :: N
    type(Patch),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Patch_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Patch_Array


  subroutine extend_Bdry_Patch_Array (arr, N, items)
    implicit none
    type(Bdry_Patch_Array), intent(inout) :: arr
    integer,                intent(in)    :: N
    type(Bdry_Patch),       intent(in)    :: items

    if (arr%length + N > size(arr%elts)) call dbl_alloc_Bdry_Patch_Array (arr, arr%length + N)

    arr%elts(arr%length+1:arr%length+N) = items
    arr%length = arr%length + N
  end subroutine extend_Bdry_Patch_Array


  pure integer function grown_size (N)
    ! Storage of an array that must hold N elements: a quarter to spare, so that adding patches one at a time does not
    ! reallocate each time. The spare part costs time in every whole-array operation (zero_float, assignment of a field)
    ! until the next regrid gives the arrays their exact size again, so it is kept small
    integer, intent(in) :: N

    grown_size = N + max (N/4, 16)
  end function grown_size


  subroutine dbl_alloc_Int_Array (arr, N)
    ! More storage for arr, room for N elements and as much again (the lists grow by single appends): one copy, the new
    ! part set to the default
    implicit none
    type(Int_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: ierr, m
    integer, allocatable :: tmparr(:)

    allocate (tmparr(2*N), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    tmparr(m+1:) = 0
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Int_Array


  subroutine dbl_alloc_Float_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Float_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: ierr, m
    real(dp), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    tmparr(m+1:) = 0.0_dp
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Float_Array


  subroutine dbl_alloc_Coord_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Coord_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: ierr, m
    type(Coord), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    tmparr(m+1:) = ORIGIN
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Coord_Array


  subroutine dbl_alloc_Areas_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Areas_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: i, ierr, m
    type(Areas), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    do i = 1, 6
       tmparr(m+1:)%part(i) = 0.0_dp
    end do
    tmparr(m+1:)%hex_inv = 0.0_dp
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Areas_Array


  subroutine dbl_alloc_Overl_Area_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Overl_Area_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: i, ierr, m
    type(Overl_Area), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    do i = 1, 4
       tmparr(m+1:)%a(i) = 0.0_dp
    end do
    do i = 1, 2
       tmparr(m+1:)%split(i) = 0.0_dp
    end do
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Overl_Area_Array


  subroutine dbl_alloc_Iu_Wgt_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Iu_Wgt_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: i, ierr, m
    type(Iu_Wgt), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    do i = 1, 9
       tmparr(m+1:)%enc(i) = 0.0_dp
    end do
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Iu_Wgt_Array


  subroutine dbl_alloc_RF_Wgt_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(RF_Wgt_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: i, ierr, m
    type(RF_Wgt), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    do i = 1, 3
       tmparr(m+1:)%enc(i) = 0.0_dp
    end do
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_RF_Wgt_Array


  subroutine dbl_alloc_Patch_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Patch_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: i, ierr, m
    type(Patch), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    tmparr(m+1:)%elts_start = 0
    tmparr(m+1:)%level      = 0
    do i = 1, N_CHDRN
       tmparr(m+1:)%children(i) = 0
    end do
    do i = 1, N_BDRY
       tmparr(m+1:)%neigh(i) = 0
    end do
    tmparr(m+1:)%active  = 0
    tmparr(m+1:)%deleted = .false.
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Patch_Array


  subroutine dbl_alloc_Bdry_Patch_Array (arr, N)
    ! More storage for arr, room for N elements and some to spare (grown_size): one copy, the new part set to the default
    implicit none
    type(Bdry_Patch_Array), intent(inout) :: arr
    integer, intent(in) :: N

    integer :: ierr, m
    type(Bdry_Patch), allocatable :: tmparr(:)

    allocate (tmparr(grown_size (N)), stat=ierr)
    if (ierr /= 0) then
       write(0,'(A)') "ERROR: not enough memory"
       stop
    endif
    m = size (arr%elts)
    tmparr(1:m) = arr%elts
    tmparr(m+1:)%elts_start = 0
    tmparr(m+1:)%side       = 0
    tmparr(m+1:)%neigh      = 0
    call move_alloc (tmparr, arr%elts)
  end subroutine dbl_alloc_Bdry_Patch_Array


end module dyn_arrays

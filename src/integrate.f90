module integrate_mod
  
  ! Routines for integrating over hexagonal and triangular grid and for determing equivalent adaptive triangular grid
  
  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL
  use shared_mod, only : ADJZONE, AT_NODE, EDGE, N_BDRY, LORT, UPLT, RT, DG, UP, TRIAG, NORTHWEST, SOUTHEAST, &
       level_start, level_end, z_null

  use arch_mod,       only : rank
  use comm_mpi_mod,   only : sum_real, XSUM_LIMBS, xsum_add, xsum_global_n
  use domain_mod,     only : Domain, Init_Field, Int_Field, Logical_Field, get_offs_Domain, grid, idx_hex_lort, idx_hex_uplt, idx
  use domain_ops_mod, only : apply_interscale, apply_onescale, fun3
  use dyn_arrays,     only : init
  use patch_mod,      only : PATCH_SIZE

  implicit none

  private
  public :: active_level, pre_levelout, post_levelout, save_tri
  public :: integrate_hex, integrate_tri, integrate_tri3

  
  real(dp)                                  :: integral
  type(Int_Field)                           :: active_level
  type(Logical_Field), dimension(LORT:UPLT) :: save_tri   


  procedure (fun3), pointer :: hex_fun => null ()

  ! Exact accumulators of the three integrals of integrate_tri3
  integer(8), dimension(0:XSUM_LIMBS,3) :: xsum3

  ! Integrand values cached per node by integrate_tri3 (the integrands depend only on the node)
  type Node_Memo
     real(dp), dimension(:,:), allocatable :: val
     logical,  dimension(:),   allocatable :: set
  end type Node_Memo
  type(Node_Memo), dimension(:), allocatable :: memo
  procedure (fun3), pointer :: tri_fun1 => null (), tri_fun2 => null (), tri_fun3 => null ()

  
contains

  
  function integrate_hex (fun, zlev, level) result(val)
    ! Integrate over the hexagons of a single level, where the integrand hex_fun is defined by the routine fun:
    ! over level if it is present, otherwise over the coarsest level level_start.
    implicit none
    integer, intent(in)           :: zlev
    integer, intent(in), optional :: level
    real(dp)                      :: val
    procedure(fun3)               :: fun

    hex_fun => fun

    integral = 0.0_dp

    if (present (level)) then ! integrate over a single scales
       call integrate_hex_scale (level, zlev)
    else                      ! integrate over coarsest scale
       call integrate_hex_scale (level_start, zlev)
    end if

    val = sum_real (integral)

    nullify (hex_fun)
  end function integrate_hex


  subroutine integrate_hex_scale (l, zlev)
    ! Integrate function pointer hex_fun over hexagons at a single scale l
    implicit none
    integer, intent(in) :: l, zlev

    integer :: c, d, i, id, j, jj, p
    integer :: offs(N_BDRY+1) 
    integer :: dims(2,N_BDRY+1)

    do d = 1, size(grid)
       ! Regular hexagons/pentagons
       do jj = 1, grid(d)%lev(l)%length
          p = grid(d)%lev(l)%elts(jj)
          call get_offs_Domain (grid(d), p, offs, dims)
          do j = 1, PATCH_SIZE
             do i = 1, PATCH_SIZE
                id = idx (i-1, j-1, offs, dims)
                integral = integral + hex_fun (grid(d), i-1, j-1, zlev, offs, dims) / grid(d)%areas%elts(id+1)%hex_inv
             end do
          end do
       end do

       ! Check domain d to see if its SOUTHEAST or NORTHWEST corners have associated poles
       do c = SOUTHEAST, NORTHWEST, 2
          if (.not. grid(d)%pole_master(c/2-2) .or. .not. grid(d)%penta(c)) cycle
          p = 1
          do while (grid(d)%patch%elts(p+1)%level < l)
             p = grid(d)%patch%elts(p+1)%children(c-4)
             if (p == 0) then
                write (6,'(A, i4, A)') "ERROR(rank = ", rank, "): integrate_hex: level incomplete"
                return
             end if
          end do
          call get_offs_Domain (grid(d), p, offs, dims)

          if (c == NORTHWEST) then     ! north pole
             id = idx (0, PATCH_SIZE, offs, dims)
             integral = integral + hex_fun (grid(d), 0, PATCH_SIZE, zlev, offs, dims) / grid(d)%areas%elts(id+1)%hex_inv
          elseif (c == SOUTHEAST) then ! south pole
             id = idx (PATCH_SIZE, 0, offs, dims)
             integral = integral + hex_fun (grid(d), PATCH_SIZE, 0, zlev, offs, dims) / grid(d)%areas%elts(id+1)%hex_inv
          end if

       end do
    end do
  end subroutine integrate_hex_scale


  function integrate_tri (fun, zlev) result(val)
    ! Integrate a function defined by fun over complete (non-overlapping) adaptive triangular grid.
    implicit none
    integer, intent(in) :: zlev
    real(dp)            :: val
    procedure(fun3) :: fun
    
    integer :: l

    interface
     
    end interface
    
    hex_fun => fun

    call pre_levelout
    
    integral = 0.0_dp
    do l = level_start, level_end
       call apply_onescale (fdA_tri, l, zlev, 0, 1)
    end do

    val = sum_real (integral)
    nullify (hex_fun)

    call post_levelout
  end function integrate_tri

  
  subroutine integrate_tri3 (fun1, fun2, fun3_, zlo, zhi, vals)
    ! Integrate three functions over the complete adaptive triangular grid on layers zlo..zhi.
    !
    ! The triangle mask is built once, the three integrands share one traversal, and each
    ! integrand is evaluated once per node and layer instead of once per adjacent triangle
    ! pair. The integrands must depend only on the node (as the L2 norm integrands do).
    ! Each integral is summed exactly (xsum_add, xsum_global), so it does not depend on the
    ! order of the triangles or on the Domain layout (integrate_tri rounds as it sums).
    ! The accumulators of all layers go into one global reduction (xsum_global_n).
    implicit none
    procedure(fun3)                              :: fun1, fun2, fun3_
    integer,                         intent(in)  :: zlo, zhi
    real(dp), dimension(3, zlo:zhi), intent(out) :: vals

    integer                                  :: d, k, l
    integer(8), dimension(:,:), allocatable  :: acc
    real(dp),   dimension(3*(zhi-zlo+1))     :: v

    tri_fun1 => fun1; tri_fun2 => fun2; tri_fun3 => fun3_

    call pre_levelout

    allocate (memo(size(grid)))
    do d = 1, size(grid)
       allocate (memo(d)%val(3, grid(d)%node%length), memo(d)%set(grid(d)%node%length))
    end do

    allocate (acc(0:XSUM_LIMBS, 3*(zhi-zlo+1))) ! columns 3(k-zlo)+1 .. 3(k-zlo)+3: the three integrals of layer k
    do k = zlo, zhi
       do d = 1, size(grid)
          memo(d)%set = .false.
       end do
       xsum3 = 0_8
       do l = level_start, level_end
          call apply_onescale (fdA_tri3, l, k, 0, 1)
       end do
       acc(:, 3*(k-zlo)+1:3*(k-zlo)+3) = xsum3
    end do
    call xsum_global_n (size (acc, 2), acc, v)
    vals = reshape (v, [3, zhi-zlo+1])

    call post_levelout

    deallocate (memo)

    nullify (tri_fun1, tri_fun2, tri_fun3)
  end subroutine integrate_tri3


  subroutine fdA_tri3 (dom, i, j, zlev, offs, dims)
    ! fdA_tri for the three integrands of integrate_tri3
    implicit none

    type (Domain),                  intent(inout) :: dom
    integer,                        intent(in)    :: i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims

    integer                        :: d, id, idE, idN, idNE, m, n
    integer, dimension(0:EDGE)     :: ids, ii, jj
    logical                        :: keep_lort, keep_uplt
    real(dp), dimension(LORT:UPLT) :: FdTri, tri_area
    real(dp), dimension(2*EDGE)    :: hex_area
    real(dp), dimension(0:EDGE)    :: val

    d = dom%id + 1

    id   = idx(i,   j,   offs, dims)

    idE  = idx(i+1, j,   offs, dims)
    idNE = idx(i+1, j+1, offs, dims)
    idN  = idx(i,   j+1, offs, dims)

    tri_area(LORT) = dom%triarea%elts(TRIAG*id+LORT+1)
    tri_area(UPLT) = dom%triarea%elts(TRIAG*id+UPLT+1)

    hex_area(1) = dom%areas%elts(id+1  )%part(1)
    hex_area(2) = dom%areas%elts(id+1  )%part(2)
    hex_area(3) = dom%areas%elts(idE+1 )%part(3)
    hex_area(4) = dom%areas%elts(idNE+1)%part(4)
    hex_area(5) = dom%areas%elts(idNE+1)%part(5)
    hex_area(6) = dom%areas%elts(idN+1 )%part(6)

    keep_lort = save_tri(LORT)%data(d)%elts(id+1)
    keep_uplt = save_tri(UPLT)%data(d)%elts(id+1)

    ! A node that owns no counted triangle is not evaluated. That is every node of the halo row (i or j = PATCH_SIZE,
    ! visited because the range is (0,1)): save_tri is set at patch nodes only. Its triangles belong to the
    ! neighbouring patch, and their vertices at PATCH_SIZE+1 can be slots that no exchange feeds (HALO RULES, rule 6).
    if (.not. (keep_lort .or. keep_uplt)) return

    ! Nodes of val(0), val(RT+1), val(DG+1) and val(UP+1), as in fdA_tri
    ids = [id, idE, idNE, idN]
    ii  = [i,  i+1, i+1,  i  ]
    jj  = [j,  j,   j+1,  j+1]
    do m = 0, EDGE
       if (.not. memo(d)%set(ids(m)+1)) then
          memo(d)%val(1,ids(m)+1) = tri_fun1 (dom, ii(m), jj(m), zlev, offs, dims)
          memo(d)%val(2,ids(m)+1) = tri_fun2 (dom, ii(m), jj(m), zlev, offs, dims)
          memo(d)%val(3,ids(m)+1) = tri_fun3 (dom, ii(m), jj(m), zlev, offs, dims)
          memo(d)%set(ids(m)+1)   = .true.
       end if
    end do

    do n = 1, 3
       val = memo(d)%val(n, ids+1)

       FdTri = hex2tri3 (val, hex_area, tri_area)

       if (keep_lort) call xsum_add (xsum3(:,n), FdTri(LORT))
       if (keep_uplt) call xsum_add (xsum3(:,n), FdTri(UPLT))
    end do
  end subroutine fdA_tri3


  subroutine fdA_tri (dom, i, j, zlev, offs, dims)
    ! Integrate over adaptive triangle grid.

    implicit none

    type (Domain),                  intent(inout) :: dom
    integer,                        intent(in)    :: i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims

    integer                        :: d, id, idE, idN, idNE
    real(dp), dimension(LORT:UPLT) :: FdTri, tri_area
    real(dp), dimension(2*EDGE)    :: hex_area
    real(dp), dimension(0:EDGE)    :: val

    d = dom%id + 1

    id   = idx(i,   j,   offs, dims)

    idE  = idx(i+1, j,   offs, dims)
    idNE = idx(i+1, j+1, offs, dims)
    idN  = idx(i,   j+1, offs, dims)

    tri_area(LORT) = dom%triarea%elts(TRIAG*id+LORT+1)
    tri_area(UPLT) = dom%triarea%elts(TRIAG*id+UPLT+1)

    hex_area(1) = dom%areas%elts(id+1  )%part(1)
    hex_area(2) = dom%areas%elts(id+1  )%part(2)
    hex_area(3) = dom%areas%elts(idE+1 )%part(3)
    hex_area(4) = dom%areas%elts(idNE+1)%part(4)
    hex_area(5) = dom%areas%elts(idNE+1)%part(5)
    hex_area(6) = dom%areas%elts(idN+1 )%part(6)

    ! A node that owns no counted triangle is not evaluated. That is every node of the halo row (i or j = PATCH_SIZE,
    ! visited because the range is (0,1)): save_tri is set at patch nodes only. Its triangles belong to the
    ! neighbouring patch, and their vertices at PATCH_SIZE+1 can be slots that no exchange feeds (HALO RULES, rule 6).
    if (.not. (save_tri(LORT)%data(d)%elts(id+1) .or. save_tri(UPLT)%data(d)%elts(id+1))) return

    val(0)    = hex_fun (dom, i,   j,   zlev, offs, dims)
    val(RT+1) = hex_fun (dom, i+1, j,   zlev, offs, dims)
    val(DG+1) = hex_fun (dom, i+1, j+1, zlev, offs, dims)
    val(UP+1) = hex_fun (dom, i,   j+1, zlev, offs, dims)

    FdTri = hex2tri3 (val, hex_area, tri_area)  
    
    if (save_tri(LORT)%data(d)%elts(id+1)) integral = integral + FdTri(LORT)
    if (save_tri(UPLT)%data(d)%elts(id+1)) integral = integral + FdTri(UPLT)
  end subroutine fdA_tri


  function hex2tri3 (sclr, hex_area, tri_area) result(val)
    ! Integrates sclr given at hexagons over triangles

    implicit none

    real(dp), intent(in) :: sclr(0:EDGE)
    real(dp), intent(in) :: hex_area(2*EDGE)
    real(dp), intent(in) :: tri_area(LORT:UPLT)

    real(dp) :: val(LORT:UPLT) 

    val(LORT) = sclr(0) * hex_area(1) + sclr(1) * hex_area(3) + sclr(2) * hex_area(5)
    val(UPLT) = sclr(0) * hex_area(2) + sclr(2) * hex_area(4) + sclr(3) * hex_area(6) 
  end function hex2tri3


  subroutine pre_levelout
    implicit none
    integer :: d, i, j, l, num, t
    integer :: offs(N_BDRY+1)
    integer :: dims(2,N_BDRY+1)

    ! FIXME cleaner would be to use init_io routine
    call init_Field (active_level,   AT_NODE)
    call init_Field (save_tri(LORT), AT_NODE)
    call init_Field (save_tri(UPLT), AT_NODE)

    do d = 1, size(grid)
       num = grid(d)%node%length
       call init (active_level%data(d), num)

       do t = LORT, UPLT
          call init (save_tri(t)%data(d), num)
          save_tri(t)%data(d)%elts(1:num) = .false.
       end do

       active_level%data(d)%elts = grid(d)%level%elts
    end do

    do l = level_end-1, max (level_start-1, ROOT_LEVEL), -1
       call apply_interscale (mark_save_chd, l, z_null, 0, 0)
    end do

    if (level_start == ROOT_LEVEL) then ! computational root: mark its triangles as the legacy pass at the level below does
       do d = 1, size(grid)
          call get_offs_Domain (grid(d), 1, offs, dims)
          do j = 0, PATCH_SIZE/2-1
             do i = 0, PATCH_SIZE/2-1
                call mark_save_chd (grid(d), i, j, 2*i, 2*j, z_null, offs, dims, offs, dims)
             end do
          end do
       end do
    end if
    
    do l = level_start, level_end-1
       call apply_interscale (mark_save_par, l, z_null, 0, 0)
    end do
  end subroutine pre_levelout

  subroutine post_levelout
    implicit none
    integer :: d, t

    do d = 1, size(grid)
       deallocate (active_level%data(d)%elts)
       do t = LORT, UPLT
          deallocate (save_tri(t)%data(d)%elts)
       end do
    end do
    deallocate (active_level%data)

    do t = LORT, UPLT
       deallocate (save_tri(t)%data)
    end do
  end subroutine post_levelout

  
  subroutine mark_save_chd (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Mark active child triangles
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer                    :: d, id_chd, idE_chd, idNE_chd, idN_chd
    integer                    :: mask_LORT, mask_UPLT
    integer, dimension(2*EDGE) :: id_LORT, id_UPLT
    
    d = dom%id + 1

    id_chd   = idx (i_chd,   j_chd,   offs_chd, dims_chd)
    idE_chd  = idx (i_chd+1, j_chd,   offs_chd, dims_chd)
    idNE_chd = idx (i_chd+1, j_chd+1, offs_chd, dims_chd)
    idN_chd  = idx (i_chd,   j_chd+1, offs_chd, dims_chd)
   
    id_LORT = idx_hex_LORT (i_chd, j_chd, offs_chd, dims_chd)
    id_UPLT = idx_hex_UPLT (i_chd, j_chd, offs_chd, dims_chd)

    mask_LORT = minval (dom%mask_n%elts(id_LORT+1))
    ! Mask logic: the save keeps the children of active (ADJZONE) hexagons, not a computation guard
    if (mask_LORT >= ADJZONE) then
       save_tri(LORT)%data(d)%elts([id_chd, idE_chd, idNE_chd]+1) = .true.
       save_tri(UPLT)%data(d)%elts(idE_chd+1)                     = .true.
    end if

    mask_UPLT = minval (dom%mask_n%elts(id_UPLT+1))
    if (mask_UPLT >= ADJZONE) then
       save_tri(LORT)%data(d)%elts(idN_chd+1)                     = .true.
       save_tri(UPLT)%data(d)%elts([id_chd, idNE_chd, idN_chd]+1) = .true.
    end if
  end subroutine mark_save_chd

  
  subroutine mark_save_par (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs_par, offs_chd
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims_par, dims_chd

    integer :: d, id_par, id_chd

    d = dom%id + 1

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)

    if (save_tri(LORT)%data(d)%elts(id_chd+1)) save_tri(LORT)%data(d)%elts(id_par+1) = .false.
    if (save_tri(UPLT)%data(d)%elts(id_chd+1)) save_tri(UPLT)%data(d)%elts(id_par+1) = .false.
  end subroutine mark_save_par

  
end module integrate_mod

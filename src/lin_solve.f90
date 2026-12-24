module lin_solve_mod
  ! Module providing two adaptive multi-grid linear equation solvers: Full Multigrid and Scheduled Relaxation Jacobi
  !
  ! Halo exchanges (HALO RULES in comm_mpi). Only the operator Lu and the transfers between scales (restrict, prolong,
  ! prol_fun) read halo values, and each exchanges what it reads: Lu its argument and the flux it computes, the
  ! transforms their operands. Everything else here is pointwise on the patch nodes and the poles (lc, the Jacobi update,
  ! residual: apply_patch_and_pole, which computes the pole in every Domain that holds its slot) or a sum over the nodes
  ! each Domain owns (l2 and the dot products: the (0,0) range and the pole in the Domain that owns it). None of these
  ! reads a halo value, so their operands are not exchanged and their results are only marked stale: the halo values of
  ! a pointwise result are not its owner's until the next exchange of that field, which every reader of its halo makes
  ! first.
  use kind_mod,   only : dp
  use shared_mod, only : ADJZONE, AT_NODE, coarse_tol, Coord, EDGE, eps, fine_tol, level_start, level_end, log_iter, &
       MATH_PI, N_BDRY, NONE, RT, DG, UP, S_MASS, S_TEMP, z_null

  use arch_mod,       only : rank
  use comm_mpi_mod,   only : update_bdry, XSUM_LIMBS, xsum_add, xsum_global, xsum_global_n
  use geom_mod,       only : geodesic, sph2cart
  use domain_mod,     only : Domain, Float_Field, grid, h_flux, horiz_flux, idx, scalar, wav_coeff
  use domain_ops_mod, only : apply_no_bdry_to_patch, apply_onescale_to_patch, apply_patch_and_pole
  use utils_mod,      only : zero_float_field
  use wavelet_mod,    only : forward_scalar_transform, inverse_scalar_transform

  implicit none

  private
  public :: Full_Multigrid, Scheduled_Relaxation_Jacobi
  public :: elliptic_fun, elliptic_fun_diag, relative_error
  
  logical, parameter :: test_elliptic = .false.   ! run elliptic test case

  ! Linear solver parameters (the tolerances fine_tol and coarse_tol are run parameters, in shared_mod)
  integer, parameter  :: coarse_iter   = 50       ! maximum number of coarse scale bicgstab iterations for elliptic solver

  ! Full multigrid parameters
  integer, parameter  :: max_vcycle    = 3        ! maximum number of each V-cycle iterations
  integer, parameter  :: down_iter     = 2        ! down V-cycle smoothing iterations
  integer, parameter  :: up_iter       = 2        ! up V-cycle smoothing iterations
  integer, parameter  :: post_iter     = 4        ! post V-cycle smoothing iterations
  integer, parameter  :: pre_iter      = 2        ! pre V-cycle smoothing iterations

  ! Scheduled Relaxation Jacobi parameters
  integer             :: max_srj_iter  = 200      ! maximum number of SRJ iterations
  integer,  parameter :: m             = 8        ! number of distinct relaxation parameters
  real(dp), parameter :: k1            = 3e-2_dp  ! empirically optimized, 0 < k1 <= k2
  real(dp), parameter :: k2            = 1.8_dp

  integer(8)                      :: xsum(0:XSUM_LIMBS) ! exact accumulator of l2 and dot_product_ff
  integer(8)                      :: xsum2(0:XSUM_LIMBS,2) ! the two accumulators of dot_products2 and l2_dot
  real(dp)                        :: s_test
  real(dp), pointer               :: mu1, mu2
  real(dp), dimension(:), pointer :: scalar1, scalar2, scalar3, scalar4

  ! Operands of cal_jacobi and cal_res, set before each traversal. Module procedures that read
  ! them need no trampolines, which would fail on a non-executable stack.
  real(dp)                   :: jac_wgt_cur
  type(Float_Field), pointer :: Au_cur, diag_cur, f_cur, res_cur, u_cur

  ! The same for div_flux, cal_elliptic_fun_diag and cal_err (the test elliptic problem)
  type(Float_Field), pointer :: test_err_cur, test_u_cur, test_val_cur

  ! Diagonal of the operator at each scale, computed once per solve. The diagonal does not depend
  ! on the field it is applied to, and the operator does not change during a solve.
  logical,           dimension(:), allocatable         :: diag_cached
  type(Float_Field), dimension(:), allocatable, target :: diag_cache

  
contains

  
  subroutine Full_Multigrid (u, f, Lu, Lu_diag)
    ! Solves linear equation L(u) = f using the Full Multigrid algorithm with V-cycles
    
    implicit none
    
    type(Float_Field), intent(inout) :: f, u
    
    integer                                        :: iter, l
    integer,  dimension(level_start:level_end)     :: iterations
    real(dp)                                       :: rel_err
    real(dp), dimension(level_start:level_end)     :: nrm_f
    real(dp), dimension(level_start:level_end,1:2) :: nrm_res
    type(Float_Field)                              :: res
    
    interface
       function Lu (u, l)
         ! Linear operator applied to u at scale l
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
       function Lu_diag (u, l)
         ! Diagonal of linear operator applied to u at scale l
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu_diag
       end function Lu_diag
    end interface

    res = u; call zero_float_field (res, AT_NODE)
    call zero_float_field (wav_coeff(S_MASS,1), AT_NODE)
    call init_diag_cache
    
    iterations = 0; nrm_res = 0.0_dp
    do l = level_start, level_end
       nrm_f(l) = l2 (f, l); if (nrm_f(l) <= eps(1.0_dp)) nrm_f(l) = 1.0_dp
       call res_err (f, u, Lu, nrm_f(l), l, nrm_res(l,1))
    end do

    ! Full multigrid iterations
    l = level_start
    call bicgstab (u, f, nrm_f(l), Lu, l, coarse_tol, coarse_iter, nrm_res(l,2), iterations(l))
    do l = l+1, level_end
       if (nrm_res(l,1) < fine_tol) cycle
       call prolong (u, l)
       call Jacobi (u, f, Lu, Lu_diag, l, pre_iter) ! pre-smooth to reduce zero eigenvalue error mode
       do iter = 1, max_vcycle
          call v_cycle
          iterations(l) = iter; if (nrm_res(l,2) <= fine_tol) exit
       end do
    end do

    if (log_iter) then
       if (test_elliptic) then
          if (rank == 0) write (6,'(a)') "Scale     Initial residual   Final residual    Relative error      Iterations"
          do l = level_start, level_end
             rel_err = relative_error (u, l)
             if (rank == 0) write (6,'(i2,12x,3(es8.2,10x),i4)') l, nrm_res(l,:), rel_err, iterations(l)
          end do
       else
          if (rank == 0) write (6,'(a)') "Scale     Initial residual   Final residual     Iterations"
          do l = level_start, level_end
             if (rank == 0) write (6,'(i2,12x,2(es8.2,10x),i4)') l, nrm_res(l,:), iterations(l)
          end do
       end if
    end if

    call free_diag_cache
  contains
    
    subroutine v_cycle 
      ! Standard V-cycle iterations

      implicit none

      integer           :: j
      real(dp)          :: nrm_rhs
      type(Float_Field) :: corr, rhs

      ! Initialize
      corr = u; call zero_float_field (corr, AT_NODE, level_start, l)

      ! Down V-cycle. The sweep overwrites res(j) with the residual left after pre-smoothing (restricted to j-1 as
      ! the coarser level's right-hand side): keep each level's own right-hand side in rhs for its post-smoothing
      call residual (f, u, Lu, l, res)
      rhs = res
      do j = l, level_start+1, -1
         call Jacobi (corr, res, Lu, Lu_diag, j, down_iter)
         call lc (rhs, 1.0_dp, res, 0.0_dp, res, j)
         call residual (res, corr, Lu, j, res)
         call restrict (res, j-1)
      end do

      ! Coarsest scale
      j = level_start
      nrm_rhs = l2 (res, j); if (nrm_rhs <= eps(1.0_dp)) nrm_rhs = 1.0_dp
      call bicgstab (corr, res, nrm_rhs, Lu, j, coarse_tol, coarse_iter) ! exact solution on coarsest grid

      ! Up V-cycle
      do j = level_start+1, l
         call lc (corr, 1.0_dp, corr, 1.0_dp, prol_fun(corr,j), j)
         call Jacobi (corr, rhs, Lu, Lu_diag, j, up_iter)                ! post-smoother on level j's own equation
      end do

      call lc (u, 1.0_dp, u, 1.0_dp, corr, l)                            ! V-cycle correction to solution
      call Jacobi (u, f, Lu, Lu_diag, l, post_iter)                      ! post-smooth to reduce zero eigenvalue error mode
      call res_err (f, u, Lu, nrm_f(l), l, nrm_res(l,2))                 ! normalized residual error
    end subroutine v_cycle

  end subroutine Full_Multigrid

  
  subroutine Scheduled_Relaxation_Jacobi (u, f, Lu, Lu_diag)
    ! Solves linear equation L(u) = f using a simple multiscale algorithm with scheduled relaxation Jacobi (SRJ) iterations 
    ! (Adsuara et al J Comput Phys v 332, 2017)
    ! parameters m, k1 and k2 were chosen empirically to give optimal convergence on fine non uniform grids

    implicit none

    type(Float_Field), intent(inout) :: f, u
    
    integer                                        :: l, n
    integer,  dimension(level_start:level_end)     :: iterations
    real(dp), dimension(1:m)                       :: w
    real(dp), dimension(level_start:level_end)     :: nrm_f
    real(dp), dimension(level_start:level_end,1:2) :: nrm_res

    interface
       function Lu (u, l)
         ! Linear operator Lu applied to u at scale l
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
       function Lu_diag (u, l)
         ! Diagonal of linear operator applied to u at scale l
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu_diag
       end function Lu_diag
    end interface

    call zero_float_field (wav_coeff(S_MASS,1), AT_NODE)
    call init_diag_cache

    iterations = 0; ; nrm_res = 0.0_dp
    do l = level_start, level_end
       nrm_f(l) = l2 (f, l); if (nrm_f(l) <= eps(1.0_dp)) nrm_f(l) = 1.0_dp
       if (log_iter) call res_err (f, u, Lu, nrm_f(l), l, nrm_res(l,1))
    end do

    if (max_srj_iter < m) then ! do not use SRJ
       w = 1.0_dp
    else 
       max_srj_iter = m * (max_srj_iter / m) ! ensure that max_srj_iter is an integer multiple of m
       do n = 1, m
          w(n) = 2.0_dp / (k1 + k2 - (k2 - k1) * cos (MATH_PI * (2.0_dp*real(n,kind=dp) - 1.0_dp)/(2.0_dp*dble(m))))
       end do
    end if

    l = level_start
    call bicgstab (u, f, nrm_f(l), Lu, l, coarse_tol, coarse_iter, nrm_res(l,2), iterations(l))
    do l = l+1, level_end
       call prolong (u, l)
       call SRJ_iter
    end do
    
    if (log_iter) then
       if (rank == 0) write (6,'(a)') "Scale     Initial residual   Final residual    Iterations"
       do l = level_start, level_end
          if (rank == 0) write (6,'(i2,12x,2(es8.2,10x),i4)') l, nrm_res(l,:), iterations(l)
       end do
    end if
    
    call free_diag_cache
  contains
    
    subroutine SRJ_iter
      ! Jacobi iterations for smoothing multigrid iterations
      ! uses Scheduled Relaxation Jacobi (SRJ) iterations (Yang and Mittal JCP 274, 2014)
      
      implicit none
      
      integer :: ii, iter

      ii = 0
      do iter = 1, max_srj_iter
         ii = ii + 1
         if (ii > m) then
            if (nrm_res(l,2) < fine_tol) then ! avoid starting a new SRJ cycle if error is small enough
               exit
            else
               ii = 1
            end if
         end if

         call Jacobi_iteration (u, f, w(ii), Lu, Lu_diag, l)
         
         call res_err (f, u, Lu, nrm_f(l), l, nrm_res(l,2))
         iterations(l) = iter; if (nrm_res(l,2) <= fine_tol) exit
      end do
    end subroutine SRJ_iter
    
  end subroutine Scheduled_Relaxation_Jacobi

  
  subroutine restrict (scaling, coarse)
    ! Wavelet restriction from scale coarse+1 to scale coarse
    
    implicit none
    
    integer,           intent(in)    :: coarse
    type(Float_Field), intent(inout) :: scaling

    ! forward_scalar_transform (jmin, jmax) restricts down to jmin-1, so jmin = coarse+1 stops at coarse
    call forward_scalar_transform (scaling, wav_coeff(S_TEMP,1), coarse+1, coarse+1)
  end subroutine restrict

  
  subroutine prolong (scaling, fine)
    ! Prolong from coarse scale fine-1 to scale fine

    implicit none

    integer,           intent(in)    :: fine
    type(Float_Field), intent(inout) :: scaling

    call inverse_scalar_transform (wav_coeff(S_MASS,1), scaling, fine-1, fine)
  end subroutine prolong

  
  function prol_fun (scaling, fine) result(val)
    ! Prolong from coarse scale fine-1 to scale fine
    implicit none

    integer,           intent(in) :: fine
    type(Float_Field), intent(in) :: scaling
    type(Float_Field)             :: val

    call zero_float_field (wav_coeff(S_TEMP,1), AT_NODE, fine)

    val = scaling
    call inverse_scalar_transform (wav_coeff(S_TEMP,1), val, fine-1, fine)
  end function prol_fun

  
  subroutine Jacobi (u, f, Lu, Lu_diag, l, iter_max)
    ! Damped Jacobi iterations
    
    implicit none
    
    integer,           intent(in)    :: l, iter_max
    type(Float_Field), intent(inout) :: f, u

    integer             :: iter
    real(dp), parameter :: jac_wgt = 1.0_dp

    interface
       function Lu (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
       function Lu_diag (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu_diag
       end function Lu_diag
    end interface

    do iter = 1, iter_max
       call Jacobi_iteration (u, f, jac_wgt, Lu, Lu_diag, l)
    end do
  end subroutine Jacobi

  
  subroutine Jacobi_iteration (u, f, jac_wgt, Lu, Lu_diag, l)
    ! Performs a single weighted Jacobi iteration for equation Lu(u) = f
    
    implicit none
    
    integer,                   intent(in)    :: l
    real(dp),          target, intent(in)    :: jac_wgt ! weight
    type(Float_Field), target, intent(in)    :: f
    type(Float_Field), target, intent(inout) :: u

    integer                   :: d, j
    type(Float_Field), target :: Au

    interface
       function Lu (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
       function Lu_diag (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu_diag
       end function Lu_diag
    end interface

    Au = Lu (u, l)
    if (.not. diag_cached(l)) then
       diag_cache(l) = Lu_diag (u, l)
       diag_cached(l) = .true.
    end if

    jac_wgt_cur = jac_wgt
    call point_to (Au_cur, Au); diag_cur => diag_cache(l); f_cur => f; u_cur => u
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_patch_and_pole (cal_jacobi, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
    end do
    nullify (Au_cur, diag_cur, f_cur, u_cur)
    u%bdry_uptodate = .false.
  end subroutine Jacobi_iteration

  subroutine cal_jacobi (dom, i, j, zlev, offs, dims)
    ! Weighted Jacobi update of u_cur
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    ! Solve domain (mask logic): the Jacobi update at the active nodes
    if (dom%mask_n%elts(id) >= ADJZONE) &
         u_cur%data(d)%elts(id) = u_cur%data(d)%elts(id) &
         + jac_wgt_cur * (f_cur%data(d)%elts(id) - Au_cur%data(d)%elts(id)) / diag_cur%data(d)%elts(id)
  end subroutine cal_jacobi

  
  subroutine bicgstab (u, f, nrm_f, Lu, l, tol_bicgstab, iter_max, err_out, iter_out)
    ! Solves the linear system Lu(u) = f at scale l using bi-cgstab algorithm (van der Vorst 1992).
    ! This is a conjugate gradient type algorithm.
    
    implicit none
    
    integer,            intent(in)    :: l, iter_max
    integer, optional,  intent(out)   :: iter_out
    real(dp),           intent(in)    :: nrm_f, tol_bicgstab
    real(dp), optional, intent(out)   :: err_out
    type(Float_Field),  intent(inout) :: f, u

    integer           :: iter
    real(dp)          :: alph, b, err, omga, rho, rho_old
    real(dp)          :: sums(2)
    type(Float_Field) :: Ap, As, corr, res, res0, p, s

    interface
       function Lu (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
    end interface

    res  = u; call zero_float_field (res,  AT_NODE, lmin_in=level_start)
    corr = u; call zero_float_field (corr, AT_NODE, lmin_in=level_start)

    ! Initialize float fields
    call residual (f, u, Lu, l, res)

    ! The sums below read no halo value (see the head of this module); the two reductions of an iteration that need
    ! the same operands are made together (dot_products2, l2_dot), with the same exact sums as one at a time
    res0 = res
    p    = res0
    s    = res0
    Ap   = Lu (p, l)
    As   = Ap

    rho  = dot_product_ff (res0, res, l)

    ! An initial residual of exactly zero (rho = (res, res) = 0: e.g. a fluid at rest without forcing) makes the first step
    ! 0/0: u already solves the system. The sums are exact, so this tests res = 0 on every rank alike
    ! (rho >= 0, so <= tests rho = 0 exactly, and a NaN rho still goes on into the iteration)
    if (rho <= 0.0_dp) then
       if (present(err_out))  err_out  = 0.0_dp
       if (present(iter_out)) iter_out = 0
       return
    end if

    err = 1.0e16_dp
    do iter = 1, iter_max
       alph = rho / dot_product_ff (Ap, res0, l)

       call lc (s, 1.0_dp, res, -alph, Ap, l)
       As = Lu (s, l)

       call dot_products2 (As, s, As, As, l, sums)
       ! (As, As) = 0 only if s = 0: the step alph p has solved the system, and omga = 0 leaves res = s = 0 (exit below)
       if (sums(2) <= 0.0_dp) then ! (As, As) >= 0: tests exactly 0
          omga = 0.0_dp
       else
          omga = sums(1) / sums(2) ! (As, s) / (As, As)
       end if

       call lc (corr, alph, p, omga, s, l)
       call lc (u, 1.0_dp, u, 1.0_dp, corr, l)

       call lc (res, 1.0_dp, s, -omga, As, l)

       call l2_dot (res, res0, res, l, sums)
       err = sqrt (sums(1)) / nrm_f ! l2 (res, l) / nrm_f
       if (err <= tol_bicgstab) exit

       rho_old = rho
       rho = sums(2) ! (res0, res)
       
       b = (alph/omga) * (rho/rho_old)

       call lc (corr, 1.0_dp, p, -omga, Ap,   l)
       call lc (p,    1.0_dp, res,   b, corr, l)
       Ap = Lu (p, l)
    end do

    if (present(err_out))  err_out  = err
    if (present(iter_out)) iter_out = iter
  end subroutine bicgstab

  
  function l2 (s, l) result(val)
    ! Returns l_2 norm of scalar s at scale l
    ! (exact sum over the nodes of the adjacent zone, each counted once, the poles in their owner only:
    ! independent of the Domain layout)
    
    implicit none
    
    integer,                   intent(in) :: l
    type(Float_Field), target, intent(in) :: s
    real(dp)                              :: val

    integer :: d, j

    xsum = 0_8
    do d = 1, size(grid)
       scalar => s%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call apply_no_bdry_to_patch (cal_l2, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
       nullify (scalar)
    end do
    val = sqrt (xsum_global (xsum))
  end function l2

  
  subroutine cal_l2 (dom, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims) + 1

    ! Norm over the solve domain (mask logic)
    if (dom%mask_n%elts(id) >= ADJZONE) call xsum_add (xsum, scalar(id)**2)
  end subroutine cal_l2

  
  function dot_product_ff (s1, s2, l) result(val)
    ! Calculates dot product of s1 and s2 at scale l
    ! (exact sum over the nodes, each counted once, the poles in their owner only: independent of the Domain layout)
    ! (reads no halo value: the (0,0) range and the pole in its owner)
    implicit none
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: s1, s2
    real(dp)                                 :: val

    integer :: d, j

    xsum = 0_8
    do d = 1, size(grid)
       scalar1 => s1%data(d)%elts
       scalar2 => s2%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call apply_no_bdry_to_patch (cal_dotproduct, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
       nullify (scalar1, scalar2)
    end do

    val = xsum_global (xsum)
  end function dot_product_ff

  
  subroutine cal_dotproduct (dom, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims) + 1

    call xsum_add (xsum, scalar1(id) * scalar2(id))
  end subroutine cal_dotproduct


  subroutine dot_products2 (s1, s2, s3, s4, l, vals)
    ! vals = [dot_product_ff (s1, s2, l), dot_product_ff (s3, s4, l)], bit for bit, in one global reduction
    implicit none
    integer,                   intent(in)  :: l
    type(Float_Field), target, intent(in)  :: s1, s2, s3, s4
    real(dp),                  intent(out) :: vals(2)

    integer :: d, j

    xsum2 = 0_8
    do d = 1, size(grid)
       scalar1 => s1%data(d)%elts; scalar2 => s2%data(d)%elts
       scalar3 => s3%data(d)%elts; scalar4 => s4%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call apply_no_bdry_to_patch (cal_dotproduct2, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
       nullify (scalar1, scalar2, scalar3, scalar4)
    end do
    call xsum_global_n (2, xsum2, vals)
  end subroutine dot_products2


  subroutine cal_dotproduct2 (dom, i, j, zlev, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims) + 1

    call xsum_add (xsum2(:,1), scalar1(id) * scalar2(id))
    call xsum_add (xsum2(:,2), scalar3(id) * scalar4(id))
  end subroutine cal_dotproduct2


  subroutine l2_dot (s, s1, s2, l, vals)
    ! vals = [l2 (s, l)**2 before the square root, dot_product_ff (s1, s2, l)], bit for bit, in one global reduction
    ! (the sum of squares over the adjacent zone, as l2; the dot product over all nodes, as dot_product_ff)
    implicit none
    integer,                   intent(in)  :: l
    type(Float_Field), target, intent(in)  :: s, s1, s2
    real(dp),                  intent(out) :: vals(2)

    integer :: d, j

    xsum2 = 0_8
    do d = 1, size(grid)
       scalar => s%data(d)%elts; scalar1 => s1%data(d)%elts; scalar2 => s2%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call apply_no_bdry_to_patch (cal_l2_dot, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
       nullify (scalar, scalar1, scalar2)
    end do
    call xsum_global_n (2, xsum2, vals)
  end subroutine l2_dot


  subroutine cal_l2_dot (dom, i, j, zlev, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims) + 1

    ! Norm over the solve domain (mask logic)
    if (dom%mask_n%elts(id) >= ADJZONE) call xsum_add (xsum2(:,1), scalar(id)**2)
    call xsum_add (xsum2(:,2), scalar1(id) * scalar2(id))
  end subroutine cal_l2_dot

  
  subroutine lc (s, a1, s1, a2, s2, l)
    ! Calculates linear combination of scalars s = a1*s1 + a2*s2 at scale l
    
    implicit none
    
    integer,                   intent(in)    :: l
    real(dp),          target, intent(in)    :: a1, a2
    type(Float_Field), target, intent(inout) :: s
    type(Float_Field), target, intent(in)    :: s1, s2

    integer :: d, j

    do d = 1, size(grid)
       mu1     => a1
       mu2     => a2
       scalar  =>  s%data(d)%elts
       scalar1 => s1%data(d)%elts
       scalar2 => s2%data(d)%elts

       do j = 1, grid(d)%lev(l)%length
          call apply_patch_and_pole (cal_lc, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
       nullify (scalar, scalar1, scalar2, mu1, mu2)
    end do
    s%bdry_uptodate = .false. ! pointwise: not exchanged (see the head of this module)
  end subroutine lc

  
  subroutine cal_lc (dom, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims) + 1
    
    scalar(id) = mu1 * scalar1(id) + mu2 * scalar2(id)
  end subroutine cal_lc

  
  subroutine residual (f, u, Lu, l, res)
    ! Residual f - Lu(u) at scale l
    
    implicit none
    
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: f, u
    type(Float_Field), target, intent(inout) :: res

    integer                   :: d, j
    type(Float_Field), target :: Au

    interface
       function Lu (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
    end interface

    Au = Lu (u, l)

    call point_to (Au_cur, Au); f_cur => f; res_cur => res
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_patch_and_pole (cal_res, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
    end do
    nullify (Au_cur, f_cur, res_cur)

    res%bdry_uptodate = .false.
  end subroutine residual

  subroutine cal_res (dom, i, j, zlev, offs, dims)
    ! Residual f_cur - Au_cur, stored in res_cur
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    ! Residual on the solve domain (mask logic)
    if (dom%mask_n%elts(id) >= ADJZONE) res_cur%data(d)%elts(id) = f_cur%data(d)%elts(id) - Au_cur%data(d)%elts(id)
  end subroutine cal_res

  subroutine init_diag_cache
    ! Empties the cache of operator diagonals at the start of a solve
    implicit none

    call free_diag_cache
    allocate (diag_cache(level_start:level_end), diag_cached(level_start:level_end))
    diag_cached = .false.
  end subroutine init_diag_cache

  subroutine free_diag_cache
    implicit none

    if (allocated (diag_cache))  deallocate (diag_cache)
    if (allocated (diag_cached)) deallocate (diag_cached)
  end subroutine free_diag_cache

  subroutine point_to (ptr, field)
    ! Associates ptr with field. Passing a local or result field through a target dummy argument
    ! keeps the association valid until the caller nullifies ptr.
    implicit none
    type(Float_Field), pointer :: ptr
    type(Float_Field), target  :: field

    ptr => field
  end subroutine point_to

  
  subroutine res_err (f, u, Lu, nrm_f, l, err)
    ! Normalized residual error ||f - Lu(u)||/||f|| at scale l
    
    implicit none
    
    integer,           intent(in)    :: l
    real(dp),          intent(in)    :: nrm_f
    real(dp),          intent(out)   :: err
    type(Float_Field), intent(inout) :: f, u
    
    type(Float_Field) :: res

    interface
       function Lu (u, l)
         use domain_mod
         implicit none
         integer, intent(in) :: l
         type(Float_Field), target, intent(inout) :: u
         type(Float_Field), target :: Lu
       end function Lu
    end interface

    res = u; call zero_float_field (res, AT_NODE, l)

    call residual (f, u, Lu, l, res)

    err = l2 (res, l) / nrm_f
  end subroutine res_err

  
  function elliptic_fun (u, l) result(val)
    ! Test elliptic equation
    !
    ! L(u) = Laplacian (u) - 10/s_test^2 u
    
    use ops_mod
    
    implicit none
    
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: u
    type(Float_Field), target                :: val
    
    integer :: d, j

    call update_bdry (u, l, 959)

    val = u; call zero_float_field (val, AT_NODE, lmin_in=l)

    ! Compute scalar fluxes
    do d = 1, size(grid)
       scalar => u%data(d)%elts
       h_flux => horiz_flux(S_MASS)%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=1)
       end do
       nullify (scalar, h_flux)
    end do
    horiz_flux%bdry_uptodate = .false.
    call update_bdry (horiz_flux(S_MASS), l, 960)

    ! Compute divergence of fluxes
    call point_to (test_val_cur, val)
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (div_flux, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
       end do
    end do
    nullify (test_val_cur)

    ! Add constant term
    call lc (val, 1.0_dp, val, -10.0_dp/s_test**2, u, l)
  end function elliptic_fun

  subroutine div_flux (dom, i, j, zlev, offs, dims)
    ! Divergence of horiz_flux(S_MASS) into test_val_cur (module procedure: no trampoline, see cal_jacobi)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, idS, idW, idSW

    d = dom%id + 1

    id   = idx (i,   j,   offs, dims)
    idS  = idx (i,   j-1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)

    test_val_cur%data(d)%elts(id) = ( &
         horiz_flux(S_MASS)%data(d)%elts(EDGE*id  +RT+1) - horiz_flux(S_MASS)%data(d)%elts(EDGE*idW+RT+1) + &
         horiz_flux(S_MASS)%data(d)%elts(EDGE*idSW+DG+1) - horiz_flux(S_MASS)%data(d)%elts(EDGE*id +DG+1) +  &
         horiz_flux(S_MASS)%data(d)%elts(EDGE*id  +UP+1) - horiz_flux(S_MASS)%data(d)%elts(EDGE*idS+UP+1) ) &
         * dom%areas%elts(id+1)%hex_inv
  end subroutine div_flux

  
  function elliptic_fun_diag (q, l) result(val)
    ! Local approximation of diagonal of elliptic operator

    implicit none
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: q
    type(Float_Field), target                :: val
    integer :: d, j

    val = q

    call point_to (test_val_cur, val)
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (cal_elliptic_fun_diag, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
       end do
    end do
    nullify (test_val_cur)

    val%bdry_uptodate = .false.
    call update_bdry (val, l, 962)
  end function elliptic_fun_diag

  subroutine cal_elliptic_fun_diag  (dom, i, j, zlev, offs, dims)
    ! Diagonal of the test operator into test_val_cur (module procedure: no trampoline, see cal_jacobi)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer            :: d, id, id_i, idE, idNE, idN, idW, idSW, idS
    real(dp)           :: wgt
    logical, parameter :: exact = .false.

    d = dom%id + 1

    id = idx (i, j, offs, dims)
    id_i = id + 1

    if (exact) then ! true local value
       idE  = idx (i+1, j,   offs, dims) 
       idNE = idx (i+1, j+1, offs, dims) 
       idN  = idx (i,   j+1, offs, dims) 
       idW  = idx (i-1, j,   offs, dims) 
       idSW = idx (i-1, j-1, offs, dims) 
       idS  = idx (i,   j-1, offs, dims)
       wgt = &
            dom%pedlen%elts(EDGE*id  +RT+1) / dom%len%elts(EDGE*id  +RT+1) + &
            dom%pedlen%elts(EDGE*id  +DG+1) / dom%len%elts(EDGE*id  +DG+1) + &
            dom%pedlen%elts(EDGE*id  +UP+1) / dom%len%elts(EDGE*id  +UP+1) + &
            dom%pedlen%elts(EDGE*idW +RT+1) / dom%len%elts(EDGE*idW +RT+1) + &
            dom%pedlen%elts(EDGE*idSW+DG+1) / dom%len%elts(EDGE*idSW+DG+1) + &
            dom%pedlen%elts(EDGE*idS +UP+1) / dom%len%elts(EDGE*idS +UP+1)
    else ! average value (error less than about 5%)
       wgt = 2.0_dp * sqrt (3.0_dp)
    end if

    test_val_cur%data(d)%elts(id_i) = - wgt * dom%areas%elts(id_i)%hex_inv - 10.0_dp/s_test**2
  end subroutine cal_elliptic_fun_diag
  

  function relative_error (u, l) result(val)
    ! Relative error of test elliptic problem
    
    implicit none
    
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: u
    real(dp)                                 :: val

    integer                   :: d, j
    real(dp)                  :: nrm_err, nrm_sol
    type(Float_Field), target :: err

    call update_bdry (u, l, 963)

    err = u

    call point_to (test_err_cur, err); test_u_cur => u
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (cal_err, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
       end do
    end do
    nullify (test_err_cur, test_u_cur)

    ! Compute relative error
    nrm_sol = l2 (u,   l)
    nrm_err = l2 (err, l)
    val  = nrm_err / nrm_sol
  end function relative_error

  subroutine cal_err (dom, i, j, zlev, offs, dims)
    ! Pointwise error of test_u_cur into test_err_cur (module procedure: no trampoline, see cal_jacobi)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    test_err_cur%data(d)%elts(id) = test_u_cur%data(d)%elts(id) - exact_sol(dom%node%elts(id))
  end subroutine cal_err
  

  function exact_sol (p) result(val)
    
    implicit none
    
    type(Coord), intent(in) :: p
    real(dp)                :: val
    
    real(dp) :: r

    r = geodesic (p, sph2cart (0.0_dp, 0.0_dp))

    val = s_test**2 * exp (-(r/s_test)**2) 
  end function exact_sol

  
end module lin_solve_mod

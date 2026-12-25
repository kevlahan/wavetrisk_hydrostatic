module lnorms_mod

  use kind_mod,   only : dp
  use shared_mod, only : ADJZONE, Coord, EDGE, N_BDRY, RT, DG, UP, lnorm, S_TEMP, S_MASS, S_VELO, scalars
  use domain_mod, only : Domain, sol, sol_mean, idx
  use geom_mod,   only : direction, inner
 
  implicit none

  private
  public :: cal_lnorm, lnorm

contains

  subroutine cal_lnorm (order)
    ! Computes order = "1", "2", "inf", or "min" norm of prognostic variables.
    !
    ! The l1 and l2 norms are computed as area integrals over the adaptive triangular grid.
    !
    ! Only the model layers 1:zlevels: the thresholds made from the norms are read for those layers only (mask_tol_vars).
    ! The other layers (soil zmin:0, the free surface zlevels+1) keep the initial value below (0, or 1e16 for "min").
    
    use shared_mod,     only : MATH_PI, radius, zlevels
    use comm_mpi_mod,   only : Halo_Rows, sum_int, sum_real, sync_max_real, sync_min_real, update_bdry
    use shared_mod,     only : NONE
    use domain_ops_mod, only : apply, apply_bdry
    use integrate_mod,  only : integrate_tri, integrate_tri3
    
    implicit none

    character(len=*), intent(in) :: order

    integer                               :: k
    real(dp)                              :: Area
    real(dp), dimension(:,:), allocatable :: l2_sums
    
    Area = 4.0_dp*MATH_PI*radius**2

    ! The integrands read halo nodes (neighbours of patch boundary nodes)
    call update_bdry (sol(:,1:zlevels), NONE, 979, rows=[Halo_Rows (0, 1)])

    ! Initialize norms.
    select case (order)
    case ("1", "2", "inf")
       lnorm = 0.0_dp
    case ("min")
       lnorm = 1.0e16_dp
    end select

    if (order == "2") then
       ! All layers and variables in one pass, summed exactly (independent of the Domain layout)
       allocate (l2_sums(3, 1:zlevels))
       call integrate_tri3 (l2_mass_fun, l2_temp_fun, l2_velo_fun, 1, zlevels, l2_sums)
       do k = 1, zlevels
          lnorm(S_MASS, k) = sqrt (l2_sums(1,k) / Area)
          lnorm(S_TEMP, k) = sqrt (l2_sums(2,k) / Area)
          lnorm(S_VELO, k) = sqrt (l2_sums(3,k) / Area)
       end do
       return
    end if

    do k = 1, zlevels
       select case (order)
       case ("1")
          lnorm(S_MASS, k) = integrate_tri (l1_mass_fun, k) / Area
          lnorm(S_TEMP, k) = integrate_tri (l1_temp_fun, k) / Area
          lnorm(S_VELO, k) = integrate_tri (l1_velo_fun, k) / Area
       case ("inf")
          call apply_bdry (linf_scalar, k, 0, 1)
          call apply_bdry (linf_velo,   k, 0, 0)
          
          lnorm(:,k) = sync_max_real(lnorm(:,k))
       case ("min")
          call apply_bdry (lmin_scalar, k, 0, 1)
          call apply_bdry (lmin_velo,   k, 0, 0)
          
          lnorm(:,k) = sync_min_real(lnorm(:,k))
       end select
    end do
  end subroutine cal_lnorm


  function l1_mass_fun (dom, i, j, zlev, offs, dims) result(val)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    integer :: d, id

    d  = dom%id + 1
    id = idx(i, j, offs, dims)

    val = abs(sol_mean(S_MASS,zlev)%data(d)%elts(id+1) + sol(S_MASS,zlev)%data(d)%elts(id+1))
  end function l1_mass_fun

  
  function l1_temp_fun (dom, i, j, zlev, offs, dims) result(val)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    integer :: d, id

    d  = dom%id + 1
    id = idx(i, j, offs, dims)

    val = abs(sol_mean(S_TEMP,zlev)%data(d)%elts(id+1) + sol(S_TEMP,zlev)%data(d)%elts(id+1))
  end function l1_temp_fun


  function l1_velo_fun (dom, i, j, zlev, offs, dims) result(val)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    val = u_mag_active (dom, i, j, zlev, offs, dims)
  end function l1_velo_fun
  
  
  function l2_mass_fun (dom, i, j, zlev, offs, dims) result(val)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    integer :: d, id

    d  = dom%id + 1
    id = idx(i, j, offs, dims)

    val = (sol_mean(S_MASS,zlev)%data(d)%elts(id+1) + sol(S_MASS,zlev)%data(d)%elts(id+1))**2 
  end function l2_mass_fun

  
  function l2_temp_fun (dom, i, j, zlev, offs, dims) result(val)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    integer :: d, id

    d  = dom%id + 1
    id = idx(i, j, offs, dims)

    val = (sol_mean(S_TEMP,zlev)%data(d)%elts(id+1) + sol(S_TEMP,zlev)%data(d)%elts(id+1))**2 
  end function l2_temp_fun


  function l2_velo_fun (dom, i, j, zlev, offs, dims) result(val)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: val

    val = u_mag_active (dom, i, j, zlev, offs, dims)**2
  end function l2_velo_fun


  function u_mag_active (dom, i, j, zlev, offs, dims, has_active) result(val)
    ! Velocity magnitude at a node from its own three edges, as diagnostics_mod u_mag, but from the active edges only
    ! (mask_e >= ADJZONE). An active node on the rim of the active zone can hold edges that lead to inactive nodes.
    ! Nothing keeps the values there sound, and a wrong one would set the velocity threshold of the whole layer.
    ! With no inactive edge the result is u_mag's, bit for bit. One inactive edge leaves two components of the velocity,
    ! which determine it: with the unit vectors t_a, t_b along the two active edges and c = t_a . t_b,
    !    |u|^2 = (u_a^2 + u_b^2 - 2 c u_a u_b) / (1 - c^2)
    ! A single active edge gives one component: its weighted square stands for the cell (the mean over the directions is
    ! right, single values lie between 0 and 1.41 of the speed). No active edge: 0.
    ! has_active (optional) tells whether the node holds an active edge
    implicit none

    type(Domain),      intent(inout) :: dom
    integer,           intent(in)    :: i, j, zlev
    integer,           intent(in)    :: offs(N_BDRY+1)
    integer,           intent(in)    :: dims(2,N_BDRY+1)
    logical, optional, intent(out)   :: has_active
    real(dp)                         :: val

    integer     :: a, b, id, idE, idN, idNE
    logical     :: active(1:EDGE), live(1:EDGE)
    real(dp)    :: c, prim_dual(1:EDGE), u(1:EDGE)
    type(Coord) :: t(1:EDGE)

    id = idx (i, j, offs, dims)

    prim_dual = dom%len%elts(EDGE*id+RT+1:EDGE*id+UP+1) * dom%pedlen%elts(EDGE*id+RT+1:EDGE*id+UP+1)

    ! A pentagon's zero-length edge has no weight and is left out as well
    live   = prim_dual > 0.0_dp
    active = dom%mask_e%elts(EDGE*id+RT+1:EDGE*id+UP+1) >= ADJZONE .and. live

    if (present (has_active)) has_active = any (active)

    val = 0.0_dp
    if (.not. any (active)) return

    u = sol(S_VELO,zlev)%data(dom%id+1)%elts(EDGE*id+RT+1:EDGE*id+UP+1)

    if (count (active) == 2 .and. all (live)) then
       ! Unit vectors along the node's edges, in the direction of positive velocity: RT to the east node, DG from the
       ! north-east node, UP to the north node
       idE  = idx (i+1, j,   offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idN  = idx (i,   j+1, offs, dims)
       t(RT+1) = direction (dom%node%elts(id+1),   dom%node%elts(idE+1))
       t(DG+1) = direction (dom%node%elts(idNE+1), dom%node%elts(id+1))
       t(UP+1) = direction (dom%node%elts(id+1),   dom%node%elts(idN+1))

       a = findloc (active, .true., dim=1)
       b = findloc (active, .true., dim=1, back=.true.)
       c = inner (t(a), t(b))

       val = sqrt ((u(a)**2 + u(b)**2 - 2.0_dp * c * u(a) * u(b)) / (1.0_dp - c**2))
    else
       val = sqrt (sum (u**2 * prim_dual, mask=active) * (sum (prim_dual) / sum (prim_dual, mask=active)) &
            * dom%areas%elts(id+1)%hex_inv)
    end if
  end function u_mag_active


  subroutine linf_scalar (dom, i, j, zlev, offs, dims)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, v

    d  = dom%id + 1
    id = idx(i, j, offs, dims)

    ! Norm over the active nodes (mask logic)
    if (dom%mask_n%elts(id+1) >= ADJZONE) then
       do v = scalars(1), scalars(2)
          lnorm(v,zlev) = max ( &
               lnorm(v,zlev), &
               abs (sol_mean(v,zlev)%data(d)%elts(id+1) + sol(v,zlev)%data(d)%elts(id+1)))
       end do
    end if
  end subroutine linf_scalar


  subroutine lmin_scalar (dom, i, j, zlev, offs, dims)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, v

    d  = dom%id + 1
    id = idx(i, j, offs, dims)

    ! Norm over the active nodes (mask logic)
    if (dom%mask_n%elts(id+1) >= ADJZONE) then
       do v = scalars(1), scalars(2)
          lnorm(v,zlev) = min ( &
               lnorm(v,zlev), &
               abs(sol_mean(v,zlev)%data(d)%elts(id+1) + sol(v,zlev)%data(d)%elts(id+1)))
       end do
    end if
  end subroutine lmin_scalar


  subroutine linf_velo (dom, i, j, zlev, offs, dims)
    ! Largest velocity magnitude over the active nodes, each from its own active edges (u_mag_active, as the L1 and L2 norms)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx(i, j, offs, dims)

    ! Norm over the active nodes (mask logic)
    if (dom%mask_n%elts(id+1) >= ADJZONE) &
         lnorm(S_VELO,zlev) = max (lnorm(S_VELO,zlev), u_mag_active (dom, i, j, zlev, offs, dims))
  end subroutine linf_velo


  subroutine lmin_velo (dom, i, j, zlev, offs, dims)
    ! Smallest velocity magnitude over the active nodes, each from its own active edges (u_mag_active). A node that holds
    ! no active edge has no velocity of its own and is left out (u_mag_active would give 0)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer  :: id
    logical  :: has_active
    real(dp) :: val

    id = idx(i, j, offs, dims)

    ! Norm over the active nodes (mask logic)
    if (dom%mask_n%elts(id+1) >= ADJZONE) then
       val = u_mag_active (dom, i, j, zlev, offs, dims, has_active)
       if (has_active) lnorm(S_VELO,zlev) = min (lnorm(S_VELO,zlev), val)
    end if
  end subroutine lmin_velo

  
end module lnorms_mod


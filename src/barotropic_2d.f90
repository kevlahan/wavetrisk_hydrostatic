module barotropic_2d_mod
  
  ! Files needed to solve barotropic free surface
  
  use kind_mod,   only : dp
  use shared_mod, only : AT_NODE, EDGE, N_BDRY, N_CHDRN, N_VARIABLE, NONE, POSIT, S_MASS, S_TEMP, S_VELO, RT, DG, UP, &
       dt, grav_accel, level_start, level_end, ref_density, scalars, theta1, theta2, z_null, zlevels, zmax

  use comm_mpi_mod,    only : Halo_Rows, update_bdry
  use computed_runs_mod, only : Slot_Runs, computed_runs, set_computed_runs
  use diagnostics_mod, only : cal_div
  use domain_ops_mod,  only : apply_interscale_to_patch3, compute_onescale_and_pole, compute_patch_and_pole
  use init_mod,        only : elliptic_solver
  use mask_mod,        only : restricted_node
  use multi_level_mod, only : restrict_edge_field
  use ops_mod,         only : step1
  use utils_mod,       only : equals_float_field, interp, phi_node, porous_density

  use domain_mod, only : Domain, exner_fun, Float_Field, grid, dscalar, h_flux, horiz_flux, idx, laplacian_scalar, &
       mass, mean_m, temp, mean_t, scalar, scalar_2d, sol, sol_mean, topography, trend
  
  implicit none

  private
  public :: barotropic_correction, eta_update, flux_divergence, scalar_star, u_star, u_update

  ! Operands of complete_elliptic_lo and cal_elliptic_lo_diag, set before each traversal.
  ! Module procedures that read them need no trampolines, which would fail on a non-executable stack.
  type(Float_Field), pointer :: lo_q, lo_val
  
contains

  
  subroutine scalar_star (dt, q)
    ! Explicit Euler step for scalars
    
    implicit none
    
    real(dp),                  intent(in)    :: dt
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)

    integer :: d, i1, i2, k, r, v
    type(Slot_Runs), pointer :: runs

    ! At the computed nodes, without the fed halo slots (computed_runs_mod): WT_after_step follows
    do d = 1, size(grid)
       call set_computed_runs (d, sol(S_VELO,1)%data(d)%length, sol(S_MASS,1)%data(d)%length)
       runs => computed_runs(POSIT(S_MASS))
       do k = 1, zlevels
          do v = scalars(1), scalars(2)
             do r = 1, runs%n
                i1 = runs%first(r); i2 = runs%last(r)
                q(v,k)%data(d)%elts(i1:i2) = sol(v,k)%data(d)%elts(i1:i2) + dt * trend(v,k)%data(d)%elts(i1:i2)
             end do
          end do
       end do
    end do
    q(scalars(1):scalars(2),1:zlevels)%bdry_uptodate = .false.
  end subroutine scalar_star


  subroutine u_star (dt, q)
    ! Explicit Euler step for intermediate velocity u_star
    ! remove external pressure gradient
    
    implicit none
    
    real(dp),          intent(in)            :: dt
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)

    integer :: d, i1, i2, k, r
    type(Slot_Runs), pointer :: runs

    ! External pressure gradient
    call grad_eta
    ! Restricted at kept parent edges, as the velocity trend (multi_level_mod's restrict_velocity_trend), so that the coarse
    ! u_star is the restriction of the fine one
    call restrict_edge_field (horiz_flux(S_TEMP))

    ! At the computed edges, without the fed halo slots (computed_runs_mod): WT_after_step follows
    do d = 1, size(grid)
       call set_computed_runs (d, sol(S_VELO,1)%data(d)%length, sol(S_MASS,1)%data(d)%length)
       runs => computed_runs(POSIT(S_VELO))
       do k = 1, zlevels
          do r = 1, runs%n
             i1 = runs%first(r); i2 = runs%last(r)
             q(S_VELO,k)%data(d)%elts(i1:i2) = sol(S_VELO,k)%data(d)%elts(i1:i2) &
                  + dt * (trend(S_VELO,k)%data(d)%elts(i1:i2) + theta1 * horiz_flux(S_TEMP)%data(d)%elts(i1:i2))
          end do
       end do
    end do
    q(S_VELO,1:zlevels)%bdry_uptodate = .false.
  end subroutine u_star


  subroutine barotropic_correction (q)
    ! Update baroclinic variables mass and mass-weighted buoyancy with new free surface perturbation
    ! uses Bleck and Smith (J. Geophys. Res. 95, 3273–3285 1990) layer dilation method
    ! NOTE: individual layers no longer conserve mass (although total mass is conserved)
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zlevels)
    
    integer :: d, j, k, l

    ! Layers only: q is declared 1:zlevels. The loop reads q's mass and buoyancy pointwise (total_height and the
    ! correction at the same node), so q is not exchanged: its halo values are not its owners' until the next exchange
    ! (WT_after_step's, in free_surface_update). The free surface it reads is sol's, exchanged by the 830 call

    ! The loop below reads sol's free surface at the patch nodes and the poles (compute_patch_and_pole), whether or not
    ! q is sol
    call update_bdry (sol(S_MASS,zlevels+1), NONE, 830, rows=Halo_Rows (1, 1))
    do l = level_end, level_start, -1
       call total_height (q(S_MASS,1:zlevels), exner_fun(1), l) ! sum mass perturbations
       do d = 1, size(grid)
          scalar    => sol(S_MASS,zlevels+1)%data(d)%elts       ! free surface perturbation
          scalar_2d => exner_fun(1)%data(d)%elts                ! sum of mass perturbations
          do k = 1, zlevels
             mass   =>        q(S_MASS,k)%data(d)%elts
             temp   =>        q(S_TEMP,k)%data(d)%elts
             mean_m => sol_mean(S_MASS,k)%data(d)%elts
             mean_t => sol_mean(S_TEMP,k)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call compute_patch_and_pole (cal_barotropic_correction, grid(d), grid(d)%lev(l)%elts(j), k)
             end do
             nullify (mass, temp, mean_m, mean_t)
          end do
          nullify (scalar, scalar_2d)
       end do
    end do
    q(S_MASS:S_TEMP,:)%bdry_uptodate = .false.
  end subroutine barotropic_correction


  subroutine cal_barotropic_correction (dom, i, j, zlev, offs, dims)
    ! Correct baroclinic mass and buoyancy based on baroclinic estimate of free surface using layer dilation
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer  :: d, id
    real(dp) :: eta, rho_dz, rho_dz_theta, theta
    
    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1
    
    rho_dz       = mean_m(id) + mass(id)
    rho_dz_theta = mean_t(id) + temp(id)

    ! Full buoyancy
    theta = rho_dz_theta / rho_dz 

    ! Free surface perturbation    
    eta = scalar(id) / phi_node (d, id, zlevels) 

    ! Correct mass perturbation
    mass(id) = (eta - topography%data(d)%elts(id)) / scalar_2d(id) * rho_dz - mean_m(id)

    ! Update full mass
    rho_dz = mean_m(id) + mass(id)

    ! Correct mass-weighted buoyancy
    temp(id) = rho_dz * theta - mean_t(id)
  end subroutine cal_barotropic_correction


  subroutine eta_update
    ! Theta step for free surface update
    
    use lin_solve_mod
    
    implicit none

    ! RHS of elliptic equation
    call rhs_elliptic
    call equals_float_field (Laplacian_scalar(S_TEMP), sol(S_MASS,zlevels+1), AT_NODE) ! save old free surface height for elliptic operator
    
    ! Solve elliptic equation
    call elliptic_solver (sol(S_MASS,zlevels+1), sol(S_TEMP,zlevels+1), elliptic_lo, elliptic_lo_diag) 
  end subroutine eta_update


  subroutine u_update
    ! Explicit Euler velocity update with new external pressure gradient
    ! penalization is advanced using a backwards Euler scheme
    
    implicit none
    
    integer :: d, i1, i2, k, r
    type(Slot_Runs), pointer :: runs
    
    ! External pressure gradient, restricted at kept parent edges (R_u, as in u_star): the coarse velocity update is then
    ! the restriction of the fine one, so that the transform after the step keeps the velocity the fine levels computed
    call grad_eta
    call restrict_edge_field (horiz_flux(S_TEMP))
    
    ! At the computed edges, without the fed halo slots (computed_runs_mod): WT_after_step follows (free_surface_update)
    do d = 1, size(grid)
       call set_computed_runs (d, sol(S_VELO,1)%data(d)%length, sol(S_MASS,1)%data(d)%length)
       runs => computed_runs(POSIT(S_VELO))
       do k = 1, zlevels
          do r = 1, runs%n
             i1 = runs%first(r); i2 = runs%last(r)
             sol(S_VELO,k)%data(d)%elts(i1:i2) = sol(S_VELO,k)%data(d)%elts(i1:i2) &
                  - theta1 * dt * horiz_flux(S_TEMP)%data(d)%elts(i1:i2)
          end do
       end do
    end do
    sol(S_VELO,1:zlevels)%bdry_uptodate = .false.
  end subroutine u_update


  subroutine rhs_elliptic 
    ! Forms rhs of elliptic equation for free surface, -eta^* in q(S_TEMP_zlevels+1)
    ! trend(S_TEMP,zlevels+1) is flux divergence of vertically integrated velocity at previous time step
    ! (computed in RK routine)
    
    implicit none
    
    integer :: l

    call update_bdry (sol(S_MASS,zlevels+1), NONE, 932, rows=Halo_Rows (1, 1))
    
    ! Flux divergence of vertically integrated velocity u_star, stored in trend(S_MASS,zlevels+1)
    call flux_divergence (sol, trend(S_MASS,zlevels+1))
    
    ! RHS of elliptic equation, -eta^*
    do l = level_end, level_start, -1
       call compute_onescale_and_pole (cal_rhs_elliptic, l, z_null)
    end do
    sol(S_TEMP,zlevels+1)%bdry_uptodate = .false.
  end subroutine rhs_elliptic


  subroutine cal_rhs_elliptic (dom, i, j, zlev, offs, dims)
    ! -eta^* at one node. A module procedure, not an internal one: gfortran passes an internal procedure through a
    ! trampoline on the stack at -O0, which faults on a non-executable stack (-z noexecstack)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    sol(S_TEMP,zlevels+1)%data(d)%elts(id) = - sol(S_MASS,zlevels+1)%data(d)%elts(id) &
         + dt * (theta2 * trend(S_MASS,zlevels+1)%data(d)%elts(id) &
         + (1.0_dp - theta2) * trend(S_TEMP,zlevels+1)%data(d)%elts(id)) &
         / ref_density
  end subroutine cal_rhs_elliptic


  function elliptic_lo (q, l) result(val)
    ! Calculates linear operator L(eta) for barotropic elliptic equation for free surface perturbation at scale l
    
    implicit none
    
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: q
    type(Float_Field), target                :: val
    
    integer :: d, j

    call update_bdry (q, l, 933, rows=Halo_Rows (1, 1))

    val = q ! every computed node of level l is set below (complete_elliptic_lo); no other level or node of the result is read

    ! Calculate external pressure gradient flux
    do d = 1, size(grid)
       h_flux =>       horiz_flux(S_MASS)%data(d)%elts
       mass   => Laplacian_scalar(S_TEMP)%data(d)%elts ! old free surface perturbation
       scalar =>                        q%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=2)
       end do
       nullify (h_flux, mass, scalar)
    end do
    horiz_flux(S_MASS)%bdry_uptodate = .false.
    call update_bdry (horiz_flux(S_MASS), l, 934, rows=Halo_Rows (1, 1))

    ! Calculate divergence
    do d = 1, size(grid)
       dscalar => Laplacian_scalar(S_MASS)%data(d)%elts
       h_flux  =>       horiz_flux(S_MASS)%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call compute_patch_and_pole (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
       nullify (dscalar, h_flux)
    end do
    Laplacian_scalar(S_MASS)%bdry_uptodate = .false. ! read pointwise below: not exchanged

    ! Form complete linear operator
    lo_q => q; call point_to (lo_val, val)
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call compute_patch_and_pole (complete_elliptic_lo, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
    end do
    nullify (lo_q, lo_val)
    val%bdry_uptodate = .false.
  end function elliptic_lo


  subroutine complete_elliptic_lo (dom, i, j, zlev, offs, dims)
    ! Complete linear operator L(lo_q), stored in lo_val
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id

    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    lo_val%data(d)%elts(id) = theta1 * theta2 * dt**2 * Laplacian_scalar(S_MASS)%data(d)%elts(id) - lo_q%data(d)%elts(id)
  end subroutine complete_elliptic_lo


  function elliptic_lo_diag (q, l) result(val)
    ! Local approximation of diagonal of elliptic operator
    ! (Laplacian_scalar(S_TEMP) is the old free surface perturbation)
    ! ** using exact value of diagonal of Laplacian typically does NOT improve results **
    
    implicit none
    
    integer,                   intent(in)    :: l
    type(Float_Field), target, intent(inout) :: q
    type(Float_Field), target                :: val
    
    integer :: d, j

    val = q ! the diagonal is set at the computed nodes below; the Jacobi iteration reads it where mask >= ADJZONE only

    call point_to (lo_val, val)
    do d = 1, size(grid)
       do j = 1, grid(d)%lev(l)%length
          call compute_patch_and_pole (cal_elliptic_lo_diag, grid(d), grid(d)%lev(l)%elts(j), z_null)
       end do
    end do
    nullify (lo_val)
    val%bdry_uptodate = .false.
  end function elliptic_lo_diag


  subroutine cal_elliptic_lo_diag  (dom, i, j, zlev, offs, dims)
    ! Diagonal of the elliptic operator, stored in lo_val
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer            :: d, id, id_i, idE, idNE, idN, idW, idSW, idS
    real(dp)           :: depth, depth_e, Laplace_diag, wgt
    logical, parameter :: exact = .false.

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_i = id + 1

    depth = abs (topography%data(d)%elts(id_i)) + Laplacian_scalar(S_TEMP)%data(d)%elts(id_i) / phi_node (d, id_i, zlevels)

    if (.not. exact) then ! average value 
       wgt = 2 * sqrt (3.0_dp) * depth
    else ! true local value
       idE  = idx (i+1, j,   offs, dims) 
       idNE = idx (i+1, j+1, offs, dims) 
       idN  = idx (i,   j+1, offs, dims) 
       idW  = idx (i-1, j,   offs, dims) 
       idSW = idx (i-1, j-1, offs, dims) 
       idS  = idx (i,   j-1, offs, dims)

       depth_e = abs (topography%data(d)%elts(idE+1)) + dscalar(idE+1) / phi_node (d, idE+1, zlevels)
       wgt = dom%pedlen%elts(EDGE*id+RT+1) / dom%len%elts(EDGE*id+RT+1) * interp (depth_e, depth)

       depth_e = abs (topography%data(d)%elts(idNE+1)) + dscalar(idNE+1) / phi_node (d, idNE+1, zlevels)
       wgt = wgt + dom%pedlen%elts(EDGE*id+DG+1) / dom%len%elts(EDGE*id+DG+1) * interp (depth_e, depth)

       depth_e = abs (topography%data(d)%elts(idN+1)) + dscalar(idN+1) / phi_node (d, idN+1, zlevels)
       wgt = wgt + dom%pedlen%elts(EDGE*id+UP+1) / dom%len%elts(EDGE*id+UP+1) * interp (depth_e, depth)

       depth_e = abs (topography%data(d)%elts(idW+1)) + dscalar(idW+1) / phi_node (d, idW+1, zlevels)
       wgt = wgt + dom%pedlen%elts(EDGE*idW+RT+1) / dom%len%elts(EDGE*idW+RT+1) * interp (depth_e, depth)

       depth_e = abs (topography%data(d)%elts(idSW+1)) + dscalar(idSW+1) / phi_node (d, idSW+1, zlevels)
       wgt = wgt + dom%pedlen%elts(EDGE*idSW+DG+1) / dom%len%elts(EDGE*idSW+DG+1) * interp (depth_e, depth)

       depth_e = abs (topography%data(d)%elts(idS+1)) + dscalar(idS+1) / phi_node (d, idS+1, zlevels)
       wgt = wgt + dom%pedlen%elts(EDGE*idS+UP+1) / dom%len%elts(EDGE*idS+UP+1) * interp (depth_e, depth)
    end if

    Laplace_diag = - grav_accel * wgt * dt**2 * dom%areas%elts(id_i)%hex_inv
    
    lo_val%data(d)%elts(id_i) = theta1 * theta2 * Laplace_diag - 1.0_dp
  end subroutine cal_elliptic_lo_diag


  subroutine point_to (ptr, field)
    ! Associates ptr with field. Passing a local or result field through a target dummy argument
    ! keeps the association valid until the caller nullifies ptr.
    implicit none
    type(Float_Field), pointer :: ptr
    type(Float_Field), target  :: field

    ptr => field
  end subroutine point_to


  subroutine flux_divergence (q, div_flux)
    ! Returns in div_flux the divergence (+ div, by cal_div) of the vertically integrated velocity flux of solution q.
    !
    ! Each level computes its own flux: it is not restricted from the finer level (cpt_or_restr_flux). The free surface
    ! equation (Kevlahan & Lemarie 2022, eq. 18) is the velocity correction (eq. 17) inserted in the continuity equation, so
    ! its source, which uses this divergence, and its operator (elliptic_lo) need the same coarse flux; the operator uses each
    ! level's own. A restricted flux in the source alone makes the step unstable at small time steps or on many levels
    ! (manual 7.13).
    
    implicit none
    
    type(Float_Field), target, intent(inout) :: q(1:N_VARIABLE,1:zmax)
    type(Float_Field), target, intent(inout) :: div_flux

    integer :: d, j, l

    call update_bdry (q(S_MASS,1:zlevels), NONE, 936, rows=Halo_Rows (1, 1))
    call update_bdry (q(S_VELO,1:zlevels), NONE, 937, rows=Halo_Rows (1, 1))

    do l = level_end, level_start, -1
       ! Calculate vertically integrated velocity flux
       do d = 1, size(grid)
          h_flux => horiz_flux(S_MASS)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call step1 (q=q, dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=4)
          end do
          nullify (h_flux)
       end do
       horiz_flux(S_MASS)%bdry_uptodate = .false.
       call update_bdry (horiz_flux(S_MASS), l, 938, rows=Halo_Rows (1, 1))

       ! Calculate divergence of vertically integrated velocity flux
       do d = 1, size(grid)
          dscalar => div_flux%data(d)%elts
          h_flux  => horiz_flux(S_MASS)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call compute_patch_and_pole (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null)
          end do
          nullify (dscalar, h_flux)
       end do
       div_flux%bdry_uptodate = .false.
       call update_bdry (div_flux, l, 939, rows=Halo_Rows (1, 1))
    end do
  end subroutine flux_divergence


  subroutine total_height (q, q_2d, l)
    ! Total height q_2d computed from pseudo-densities q
    
    implicit none
    
    integer,            intent(in)    :: l
    type(Float_Field), intent(inout), target :: q_2d
    type(Float_Field), intent(in),    target :: q(:)

    integer :: d, j, k
    
    do d = 1, size(grid)
       scalar_2d => q_2d%data(d)%elts
       
       do k = 1, zlevels
          mass   =>               q(k)%data(d)%elts
          mean_m => sol_mean(S_MASS,k)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call compute_patch_and_pole (cal_height, grid(d), grid(d)%lev(l)%elts(j), k)
          end do
          nullify (mass, mean_m)
       end do
       nullify (scalar_2d)
    end do
    q_2d%bdry_uptodate = .false. ! the sum was written at level l
  end subroutine total_height


  subroutine cal_height (dom, i, j, zlev, offs, dims)
    ! Vertical integration of edge quantity
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer  :: d, id
    real(dp) :: dz, rho_dz
    
    d  = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    rho_dz = mean_m(id) + mass(id)
    
    dz = rho_dz / porous_density (d, id, zlev)
    
    if (zlev == 1) then ! the first layer starts the sum
       scalar_2d(id) = dz
    else
       scalar_2d(id) = scalar_2d(id) + dz
    end if
  end subroutine cal_height


  subroutine cpt_or_restr_eta (dom, l)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l

    integer                     :: j, p_par, c, p_chd
    logical, dimension(N_CHDRN) :: restrict

    do j = 1, dom%lev(l)%length
       p_par = dom%lev(l)%elts(j)
       restrict = .false.
       do c = 1, N_CHDRN
          p_chd = dom%patch%elts(p_par+1)%children(c)
          if (p_chd > 0) restrict(c) = .true.
       end do
       do c = 1, N_CHDRN
          if (restrict(c)) then
             call apply_interscale_to_patch3 (eta_cpt_restr, dom, p_par, c, z_null, 0, 1)
          end if
       end do
    end do
  end subroutine cpt_or_restr_eta


  subroutine eta_cpt_restr (dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! Compute or restrict eta for calculation of grad(eta)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_chd, i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    
    integer :: id_par, id_chd

    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd) + 1
    id_par = idx (i_par, j_par, offs_par, dims_par) + 1

    ! Copy the child value to the parents that the restriction sets (mask_mod set_restriction)
    if (restricted_node (dom, id_par-1)) scalar(id_par) = scalar(id_chd)
  end subroutine eta_cpt_restr


  subroutine grad_eta
    ! Calculates grad eta (external pressure gradient due to free surface perturbation)
    
    implicit none
    
    integer :: d, j, l

    call update_bdry (sol(S_MASS,zlevels+1), NONE, 940, rows=Halo_Rows (1, 1))

    call equals_float_field (sol(S_TEMP,zlevels+1), sol(S_MASS,zlevels+1), AT_NODE)

    ! Calculate external pressure gradient
    do l = level_end, level_start, -1 
       if (l < level_end) then
          ! Restrict eta at level l on every Domain, then exchange level l: step1 reads eta at neighbouring nodes,
          ! which may belong to another Domain
          do d = 1, size(grid)
             scalar => sol(S_TEMP,zlevels+1)%data(d)%elts
             call cpt_or_restr_eta (grid(d), l) ! restrict eta if possible
             nullify (scalar)
          end do
          sol(S_TEMP,zlevels+1)%bdry_uptodate = .false.    ! restriction changed eta
          call update_bdry (sol(S_TEMP,zlevels+1), l, 829, rows=Halo_Rows (1, 1)) ! step1 below reads eta in the halo at level l
       end if
       do d = 1, size(grid)
          h_flux => horiz_flux(S_TEMP)%data(d)%elts
          scalar => sol(S_TEMP,zlevels+1)%data(d)%elts
          do j = 1, grid(d)%lev(l)%length
             call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=3)
          end do
          nullify (h_flux, scalar)
       end do
    end do
    horiz_flux(S_TEMP)%bdry_uptodate = .false. ! step1 wrote the external pressure gradient
  end subroutine grad_eta
  
end module barotropic_2d_mod

module physics_Held_Suarez_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 
  !    Trend using Held and Suarez physics model
  !
  !    Bulletin of the American Meteorological Society 75 (10), 1825-1830
  !
  !    Newtonian relaxation of the temperature to T_eq = max (T_tropo, (T_mean - delta_T sin^2(lat)
  !    - delta_theta log (p/p_0) cos^2(lat)) (p/p_0)^kappa) at the rate k_T = k_a + (k_s - k_a) s cos^4(lat), and Rayleigh
  !    friction at the rate k_v = k_f s, where s = max (0, (sigma - sigma_b) / (1 - sigma_b)).
  !    Here sigma = (p - p_top) / (p_s - p_top), the model's own normalized pressure (the paper has sigma = p / p_s: the
  !    two agree for p_top = 0), and the edges RT, DG, UP of a node take the friction rate of that node.
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use kind_mod, only : dp
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL
  use shared_mod, only : DAY, EDGE, KELVIN, METRE, N_BDRY, N_VARIABLE, NONE, S_MASS, S_TEMP, S_VELO, &
       grav_accel, kappa, p_0, p_top, sso, zlevels, z_null

  use comm_mpi_mod,    only : Halo_Rows, update_bdry
  use diagnostics_mod, only : integrate_pressure_up
  use domain_mod,      only : DOMAIN, Float_Field, grid, dmass, dtemp, dvelo, exner, exner_fun, mass, temp, velo, mean_m, mean_t, &
       sol, sol_mean, id_edge, idx
  use domain_ops_mod,  only : compute_onescale_to_patch, compute_owned_onescale_to_patch
  use geom_mod,        only : cart2sph
  use init_mod,        only : surf_geopot
  use sso_mod,         only : sso_drag
  use wavelet_mod,     only : split_col ! the split step's columns (Euler_split_step keeps only their increments)
  
  implicit none

  private
  public :: trend_physics_Held_Suarez
  public :: cal_theta_eq, delta_T, delta_T2, delta_theta, gamma_T, k_a, k_f, k_s, sigma_b, sigma_0, sigma_t, T_mean, T_tropo

  ! Held-Suarez model parameters
  real(dp) :: T_mean         = 315.0_dp       * KELVIN              ! mean temperature
  real(dp) :: T_tropo        = 200.0_dp       * KELVIN              ! tropopause temperature
  real(dp) :: k_a            = 1.0_dp/40.0_dp / DAY                 ! cooling at free surface of atmosphere
  real(dp) :: k_f            = 1.0_dp         / DAY                 ! Rayleigh friction
  real(dp) :: k_s            = 0.25_dp        / DAY                 ! cooling at surface
  real(dp) :: delta_T        = 60.0_dp        * KELVIN              ! equator to pole temperature difference
  real(dp) :: delta_theta    = 10.0_dp        * KELVIN              ! vertical potential temperature difference
  real(dp) :: sigma_b        = 0.7_dp                               ! normalized tropopause pressure height
  real(dp) :: gamma_T        = 5e-3_dp        * KELVIN/METRE        ! temperature lapse rate
  real(dp) :: delta_T2       = 4.8e5_dp       * KELVIN              ! empirical temperature difference
  real(dp) :: sigma_0        = 0.252_dp                             ! value of sigma at reference level (level of the jet)
  real(dp) :: sigma_t        = 0.2_dp                               ! value of sigma at the tropopauses

  real(dp), dimension(:), allocatable :: cos2_lat, sin2_lat ! cos^2 and sin^2 of the latitude of the nodes of one Domain

  type(Float_Field), dimension(:,:), pointer :: sso_dq => null()   ! the trend trend_velo_sso adds the SSO drag to
contains
  subroutine trend_physics_Held_Suarez (q, dq)
    ! Trend for Held-Suarez physics, a split step (Euler_split_step): computed only in the columns split_col flags (nodes
    ! with mask >= ADJZONE and the TRSK-only nodes a kept wavelet reads) and at the edges they own, the only increments
    ! the split step keeps. No value is read at any other node (ZERO nodes in particular). Elsewhere dq keeps its last value:
    ! the update applies it at the other computed nodes (domain_ops_mod, COMPUTED NODES), and split_step_end discards it
    implicit none
    type(Float_Field), intent(inout), target  ::  q(1:N_VARIABLE,1:zlevels)
    type(Float_Field), intent(inout), target  :: dq(1:N_VARIABLE,1:zlevels)

    integer :: d, k, p

    call update_bdry (q, NONE, 941, rows=[Halo_Rows (0, 0)])

    ! Current surface pressure (as cal_surf_press, in the split step's columns only)
    do d = 1, size(grid)
       grid(d)%surf_press%elts = 0.0_dp
       do k = 1, zlevels
          mass   =>        q(S_MASS,k)%data(d)%elts
          mean_m => sol_mean(S_MASS,k)%data(d)%elts
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_onescale_to_patch (column_mass_split, grid(d), p-1, k, 0, 1)
          end do
          nullify (mass, mean_m)
       end do
       grid(d)%surf_press%elts  = grav_accel * grid(d)%surf_press%elts + p_top
       grid(d)%press_lower%elts = grid(d)%surf_press%elts
    end do

    do d = 1, size(grid)
       if (allocated (cos2_lat)) then
          if (size (cos2_lat) < grid(d)%node%length) deallocate (cos2_lat, sin2_lat)
       end if
       if (.not. allocated (cos2_lat)) allocate (cos2_lat(grid(d)%node%length), sin2_lat(grid(d)%node%length))
       do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
          call compute_onescale_to_patch (set_latitude, grid(d), p-1, z_null, 0, 1)
       end do

       do k = 1, zlevels
          mean_m => sol_mean(S_MASS,k)%data(d)%elts
          mean_t => sol_mean(S_TEMP,k)%data(d)%elts
          
          mass   =>        q(S_MASS,k)%data(d)%elts
          temp   =>        q(S_TEMP,k)%data(d)%elts
          velo   =>        q(S_VELO,k)%data(d)%elts
          
          dmass  =>       dq(S_MASS,k)%data(d)%elts
          dtemp  =>       dq(S_TEMP,k)%data(d)%elts
          dvelo  =>       dq(S_VELO,k)%data(d)%elts
          
          exner  =>       exner_fun(k)%data(d)%elts
          
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_onescale_to_patch       (pressure_up_split,     grid(d), p-1, k, 0, 1)
             call compute_onescale_to_patch       (trend_scalars,         grid(d), p-1, k, 0, 1)
             call compute_owned_onescale_to_patch (trend_velo,            grid(d), p-1, k, 0, 0)
          end do
          nullify (dmass, dtemp, dvelo, exner, mass, mean_m, mean_t, temp, velo)
       end do

       ! SSO drag: computed once per column, layer k's trend added to layer k (trend_velo_sso)
       if (sso) then
          sso_dq => dq
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_owned_onescale_to_patch (trend_velo_sso, grid(d), p-1, z_null, 0, 0)
          end do
          nullify (sso_dq)
       end if
    end do
    dq%bdry_uptodate = .false.
  end subroutine trend_physics_Held_Suarez


  subroutine column_mass_split (dom, i, j, zlev, offs, dims)
    ! Sum up the column mass (as diagnostics_mod's column_mass, compressible), in the split step's columns only; the first
    ! layer also sets the surface geopotential the upward integration starts from (as cal_surf_press's set_surf_geopot)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    if (.not. split_col (dom, i, j, offs, dims)) return
    id = idx (i, j, offs, dims) + 1
    if (zlev == 1) dom%geopot%elts(id) = surf_geopot (dom%id+1, id)
    dom%surf_press%elts(id) = dom%surf_press%elts(id) + (mean_m(id) + mass(id))
  end subroutine column_mass_split


  subroutine pressure_up_split (dom, i, j, zlev, offs, dims)
    ! integrate_pressure_up in the split step's columns only
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    if (split_col (dom, i, j, offs, dims)) call integrate_pressure_up (dom, i, j, zlev, offs, dims)
  end subroutine pressure_up_split


  subroutine set_latitude (dom, i, j, zlev, offs, dims)
    ! cos^2 and sin^2 of the latitude of the split step's columns, the same for every layer
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id
    real(dp) :: lat, lon

    if (.not. split_col (dom, i, j, offs, dims)) return
    id = idx (i, j, offs, dims) + 1
    call cart2sph (dom%node%elts(id), lon, lat)
    cos2_lat(id) = cos (lat)**2
    sin2_lat(id) = sin (lat)**2
  end subroutine set_latitude


  subroutine trend_scalars (dom, i, j, zlev, offs, dims)
    ! Trend for physics step (relaxation to equilibrium temperature)
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id
    real(dp) :: k_T, rho_dz, rho_dz_dtheta, theta_equil

    if (.not. split_col (dom, i, j, offs, dims)) return
    id = idx (i, j, offs, dims) + 1

    rho_dz        = mean_m(id) + mass(id)
    rho_dz_dtheta = mean_t(id) + temp(id)

    call theta_eq (dom%press%elts(id), dom%surf_press%elts(id), cos2_lat(id), sin2_lat(id), theta_equil, k_T)

    dmass(id) = 0.0_dp
    dtemp(id) = - k_T * (rho_dz_dtheta - rho_dz * theta_equil)
  end subroutine trend_scalars


  subroutine trend_velo (dom, i, j, zlev, offs, dims)
    ! Velocity trend for physics step (Rayleigh friction)
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)
   
    integer                    :: id, id_i
    integer, dimension(1:EDGE) :: id_e
    real(dp)                   :: k_v, sigma, sigma_c

    if (.not. split_col (dom, i, j, offs, dims)) return
    id   = idx (i, j, offs, dims)
    id_i = id + 1
    id_e = id_edge (id)

    sigma = (dom%press%elts(id_i) - p_top) / (dom%surf_press%elts(id_i) - p_top)
    sigma_c = 1.0_dp - sigma_b
    
    k_v = k_f * max (0.0_dp, (sigma - sigma_b) / sigma_c)
    
    dvelo(id_e) = - k_v * velo(id_e)
  end subroutine trend_velo


  subroutine trend_velo_sso (dom, i, j, zlev, offs, dims)
    ! Include SSO drag velocity trend. sso_drag gives the trend of every layer of the column at this node's edges,
    ! drag(k,:) that of layer k (blocking drag in the blocked layers, wave drag in layer 1): each is added to its own
    ! layer of the trend sso_dq (zlev is not used)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                               :: d, id, k
    integer,  dimension(1:EDGE)           :: id_e
    real(dp), dimension(1:zlevels,1:EDGE) :: drag

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_e = id_edge (id)

    drag = sso_drag (dom, i, j, z_null, offs, dims)
    do k = 1, zlevels
       sso_dq(S_VELO,k)%data(d)%elts(id_e) = sso_dq(S_VELO,k)%data(d)%elts(id_e) + drag(k,:)
    end do
  end subroutine trend_velo_sso


  subroutine cal_theta_eq (p, p_s, lat, theta_equil, k_T)
    ! Returns equilibrium potential temperature theta_equil and Newton cooling constant k_T at latitude lat
    implicit none
    real(dp), intent(in)  :: p, p_s, lat
    real(dp), intent(out) :: theta_equil, k_T

    call theta_eq (p, p_s, cos (lat)**2, sin (lat)**2, theta_equil, k_T)
  end subroutine cal_theta_eq


  subroutine theta_eq (p, p_s, cs2, sn2, theta_equil, k_T)
    ! As cal_theta_eq, from cs2 = cos^2 and sn2 = sin^2 of the latitude
    implicit none
    real(dp), intent(in)  :: p, p_s, cs2, sn2
    real(dp), intent(out) :: theta_equil, k_T

    real(dp) :: sigma, sigma_c, theta_force, theta_tropo

    sigma = (p - p_top) / (p_s - p_top)
    sigma_c = 1.0_dp - sigma_b

    k_T = k_a + (k_s - k_a) * max (0.0_dp, (sigma - sigma_b) / sigma_c) * cs2**2

    theta_tropo = T_tropo * (p / p_0)**(-kappa)  ! potential temperature at tropopause

    theta_force = T_mean - delta_T * sn2 - delta_theta * cs2 * log (p / p_0)

    theta_equil = max (theta_tropo, theta_force) ! equilibrium temperature
  end subroutine theta_eq
end module physics_Held_Suarez_mod

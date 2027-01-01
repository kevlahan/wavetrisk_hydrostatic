module sso_mod
  ! SSO (subgrid scale orography) parameterization based on Lott and Miller (QJR Meteorol Soc 123, 101-127 1997)

  use kind_mod,   only : dp
  use shared_mod, only : Coord, EDGE, MATH_PI, N_BDRY, S_GAMMA, S_MU, S_SIGMA, S_THETA, S_MASS, S_TEMP, S_VELO, RT, DG, UP, &
       gamma, is_zero, radius, topo_file, topo_max_level, zlevels

  use arch_mod,        only : abort_run, glo_id, rank

  use diagnostics_mod, only : density_i, N_i
  use domain_mod,      only : Domain, grid, sol, sol_mean, sso_param, topography, topography_data, id_edge, idx
  use geom_mod,        only : cart2sph, direction, dist, inner
  use patch_mod,       only : PATCH_SIZE
  use utils_mod,       only : dz_i, interp, uvw2zonal_merid

  use coord_arithmetic_mod
  
  implicit none

  private
  public :: sso_drag
  public :: blocking_drag, cal_sso_param, wave_drag
  
  logical :: circle        = .true. ! assume circular mountain (not enough SSO statistics)
  logical :: blocking_drag = .true. 
  logical :: wave_drag     = .false.

  
contains

  
  function sso_drag (dom, i, j, zlev, offs, dims)
    ! SSO block and wave drag at edges
    ! uses version from Japanese Meteorological Agency (2019) report

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(dp)                    :: sso_drag(1:zlevels,1:EDGE) 

    integer                            :: d, id, idE, idNE, idN, k, nlev
    integer, dimension(1:EDGE)         :: id_e

    real(dp)                           :: mu, gamma, sigma, theta
    real(dp)                           :: B, C, H, H_eff, H_env, H_peak, r, Z_block
    real(dp)                           :: N_above, N_below, N_av, phi_av, psi_av, rho_av, rho_dz
    real(dp)                           :: lat, lon
    real(dp), dimension(1:EDGE)        :: u_av
    real(dp), dimension(2)             :: vel
    real(dp), dimension(1:zlevels)     :: N_bv, phi, psi, rho, drag_block, drag_wave, umag
    real(dp), dimension(0:zlevels)     :: z

    type(Coord)                        :: e_zonal, e_merid, e_Uav, e_U, e_V, e_W

    real(dp), parameter                :: C_d    = 2.00_dp
    real(dp), parameter                :: H_crit = 0.50_dp
    real(dp), parameter                :: G      = 0.25_dp
    real(dp), parameter                :: n_eff  = 2.40_dp

    sso_drag   = 0.0_dp
    drag_block = 0.0_dp
    drag_wave  = 0.0_dp

    d    = dom%id + 1
    
    id   = idx (i, j, offs, dims)
    id_e = id_edge (id)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    ! SSO parameters
    mu    =    sso_param(S_MU)%data(d)%elts(id+1)    
    theta = sso_param(S_THETA)%data(d)%elts(id+1) 
    gamma = sso_param(S_GAMMA)%data(d)%elts(id+1) 
    sigma = sso_param(S_SIGMA)%data(d)%elts(id+1) 

    H_peak = 3 * mu ! maximum SSO peak height
    H_env  = 2 * mu ! SSO envelope

    B = 1.0_dp - 0.18 * gamma - 0.04 * gamma**2
    C =          0.48 * gamma + 0.30 * gamma**2

    Z_block = 0.0_dp

    ! Unit vectors
    call cart2sph (dom%node%elts(id+1), lon, lat)

    e_zonal = Coord (-sin(lon),           cos(lon),            0.0_dp) 
    e_merid = Coord (-cos(lon)*sin(lat), -sin(lon)*sin(lat), cos(lat))

    e_U = direction (dom%node%elts(id+1),   dom%node%elts(idE+1))
    e_V = direction (dom%node%elts(idNE+1), dom%node%elts(id+1))
    e_W = direction (dom%node%elts(id+1),   dom%node%elts(idN+1))

    ! Brunt-Vaisala frequency at layer centres
    N_bv(1) = N_i (dom, i, j, 1, offs, dims); N_below = N_bv(1)
    do k = 2, zlevels-1
       N_above = N_i (dom, i, j, k, offs, dims)
       N_bv(k) = interp (N_below, N_above)
       N_below = N_above
    end do
    N_bv(zlevels) = N_below   

    ! Save layer values
    z(0) = 0.0_dp
    do k = 1, zlevels
       rho(k)  = density_i (dom, i, j, k, offs, dims, sol(:,1:)) ! density (sol(:,1:): see dz_i below)
       vel     = uvw2zonal_merid (dom, i, j, k, offs, dims)    ! zonal and meridional velocities at node
       umag(k) = sqrt (sum (vel**2))                           ! velocity magnitude
       ! sol(:,1:): q(:,:) is re-based to 1, and sol starts at zmin (< 1 with soil levels)
       z(k)    = z(k-1) + dz_i (dom, i, j, k, offs, dims, sol(:,1:)) ! height of upper interface above topography

       if (.not. circle) then
          phi(k) = atan2 (vel(2), vel(1))                      ! angle of incident flow
          psi(k) = theta - phi(k)                              ! angle of incident flow with respect to principal axis of ellipse
       end if
    end do
    
    ! Find blocking height
    if (blocking_drag) then
       H = 0.0_dp
       do k = zlevels, 1, -1
          if (z(k) <= H_peak) then
             H = H + N_bv(k) * dz_i (dom, i, j, k, offs, dims, sol(:,1:)) / umag(k) ! non-dimensional height
             if (H >= H_crit) then
                Z_block = z(k)
                exit
             end if
          end if
       end do
    end if

    ! Compute mean values vertical layers mu <= z - z_s <= 2 mu
    N_av    = 0.0_dp
    u_av    = 0.0_dp
    rho_av  = 0.0_dp
    phi_av  = 0.0_dp
    psi_av  = 0.0_dp
    nlev = 0
    do k = 1, zlevels
       if (z(k-1) > mu .and. z(k) < H_env) then ! average over layers *between* mu and 2 mu
          nlev = nlev + 1
          N_av   = N_av   + N_bv(k)    
          rho_av = rho_av + rho(k)  
          u_av   = u_av   + sol(S_VELO,k)%data(d)%elts(id_e)
          if (.not. circle) phi_av = phi_av + phi(k)
       elseif (z(k) >= H_env) then
          exit
       end if
    end do

    if (nlev > 0) then
       N_av   = N_av   / dble (nlev)
       phi_av = phi_av / dble (nlev)
       rho_av = rho_av / dble (nlev)
       u_av   = u_av   / dble (nlev)
    end if
    if (.not. circle) then
       psi_av = theta - phi_av
       e_Uav = cos(phi_av) * e_zonal + sin(phi_av) * e_merid
    end if

    ! Compute gravity wave drag drag (non-zero in lowest layer only)
    if (wave_drag) then
       if (blocking_drag) then
          H_eff = n_eff * (H_peak - Z_block)
       else
          H_eff = H_peak
       end if
       rho_dz = sol_mean(S_MASS,1)%data(d)%elts(id+1) + sol(S_MASS,1)%data(d)%elts(id+1)

       if (circle) then ! circular mountain
          drag_wave(1) = - rho_av * N_av * (H_eff/3)**2 * sigma/mu * G  * 0.78 / rho_dz
       else
          drag_wave(1) = - rho_av * N_av * (H_eff/3)**2 * sigma/mu * G  &
               * ((B*cos(psi_av)**2 + C*sin(psi_av)**2) + (B-C)*sin(psi_av)*cos(psi_av)) / rho_dz
       end if
    end if

    ! Compute blocking drag magnitude
    if (blocking_drag) then
       do k = 1, zlevels
          if (z(k) <= Z_block) then
             if (circle) then ! circular mountain
                drag_block(k) = - 0.5 * C_d * 4  * sigma/H_env * sqrt ((Z_block - z(k))/(z(k) + mu)) * umag(k) * 0.78 
             else
                r = sqrt ( (cos(psi(k))**2 + gamma**2 * sin(psi(k))**2) / (gamma**2 * cos(psi(k))**2 + sin(psi(k))**2) )

                drag_block(k) = - 0.5 * C_d * max (5.0_dp - 1/r**3, 0.0_dp)  * sigma/H_env &
                     * sqrt ( (Z_block - z(k))/(z(k) + mu) ) * umag(k) * (B * cos(psi(k))**2  + C * sin(psi(k))**2)
             end if
          else 
             exit
          end if
       end do
    end if

    ! Complete drag
    do k = 1, zlevels
       if (blocking_drag) sso_drag(k,:) = drag_block(k) * sol(S_VELO,k)%data(d)%elts(id_e)

       if (wave_drag) then
          if (circle) then
             sso_drag(k,:) = sso_drag(k,:) + drag_wave(k) * u_av
          else
             sso_drag(k,RT+1) = sso_drag(k,RT+1) + inner (drag_wave(k)*e_Uav, e_U) 
             sso_drag(k,DG+1) = sso_drag(k,DG+1) + inner (drag_wave(k)*e_Uav, e_V) 
             sso_drag(k,UP+1) = sso_drag(k,UP+1) + inner (drag_wave(k)*e_Uav, e_W) 
          end if
       end if
    end do
  end function sso_drag
  

  subroutine cal_sso_param (dom, i, j, zlev, offs, dims)
    ! mu (standard deviation) of Subgrid Scale Orography (SSO) compared to Grid Scale Orography (GSO)
    ! Use area-weighted integral including approximate overlapping coarse-fine hexagonal cells for levels < max_level-1
    ! Stops if the disk of a node of the patch itself (not a halo copy) holds no finest-level topography node: the
    ! parameters would be 0/0 = NaN and the drag silently zero. This happens when the topography file was made for
    ! another grid (assign_NCAR_topo stops for that first) or when a node's edge length is not set

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1) 
    integer,      intent(in)    :: dims(2,N_BDRY+1)  

    integer  :: d, id, ii, jj, n_topo
    real(dp) :: distance, dx, h, hx, hy, h_sq, hx_sq, hy_sq, hxhy, total_area
    real(dp) :: K, L, M
    real(dp) :: theta, topo_Area_min

    d  = dom%id + 1
    id = idx (i, j, offs, dims)

    ! Include all finest grid topography in a disk of radius dx
    dx  = dom%len%elts(EDGE*id+RT+1) / sqrt(3.0_dp)                  ! current cell radius

    topo_Area_min = 4*MATH_PI * radius**2 / (10 * 4**topo_max_level) ! topography cell area

    h_sq       = 0.0_dp
    hx_sq      = 0.0_dp
    hy_sq      = 0.0_dp
    hxhy       = 0.0_dp

    total_area = 0.0_dp
    n_topo     = size (topography_data(topo_max_level,d)%node)

    ! Integrate finest resolution topography over current cell size
    do ii = 1, n_topo
       distance = dist (dom%node%elts(id+1), topography_data(topo_max_level,d)%node(ii))
       if (distance <= dx) then
          jj = 4*(ii-1) + 1 ! four values per node: h, dh/dx, dh/dy, surface pressure (NCAR_topo_mod load_topo)

          h  = topography_data(topo_max_level,d)%elts(jj) - topography%data(d)%elts(id+1)

          hx = topography_data(topo_max_level,d)%elts(jj+1)  ! topography gradient in longitude direction
          hy = topography_data(topo_max_level,d)%elts(jj+2)  ! topography gradient in latitude direction

          h_sq  = h_sq  + h**2
          hx_sq = hx_sq + hx**2
          hy_sq = hy_sq + hy**2
          hxhy  = hxhy  + hx * hy

          total_area = total_area + topo_Area_min
       end if
    end do

    if (is_zero (total_area) .and. iand (ior (i, j), -PATCH_SIZE) == 0) then ! empty disk at a node of the patch itself
       write (0,'(/,3a,i2,a,i6,a,es10.3,a,/)') "ERROR: SSO parameters: topography file ", trim (topo_file), &
            " has no finest-level node within the cell radius of a node at level ", dom%level%elts(id+1), " of domain ", &
            glo_id(rank+1,d)+1, " (radius ", dx, " m) ... aborting"
       call abort_run
    end if

    hx_sq = hx_sq * topo_Area_min / total_area
    hy_sq = hy_sq * topo_Area_min / total_area
    M     = hxhy  * topo_Area_min / total_area

    K = 0.5 * (hx_sq + hy_sq)
    L = 0.5 * (hx_sq - hy_sq) 

    ! SSO parameters
    sso_param(S_MU)%data(d)%elts(id+1) = sqrt (h_sq * topo_Area_min / total_area)
    sso_param(S_THETA)%data(d)%elts(id+1) = 0.5 * atan2 (M, L) ; theta = sso_param(S_THETA)%data(d)%elts(id+1)
    sso_param(S_GAMMA)%data(d)%elts(id+1) = sqrt ( (K - sqrt (L**2 + M**2)) / (K + sqrt (L**2 + M**2)) )
    if (circle) then
       sso_param(S_SIGMA)%data(d)%elts(id+1) = sqrt (hx_sq + hy_sq)
    else
       sso_param(S_SIGMA)%data(d)%elts(id+1) = sqrt (hx_sq * cos (theta) + hy_sq * sin (theta))
    end if
  end subroutine cal_sso_param

  
end module sso_mod

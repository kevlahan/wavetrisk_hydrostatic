module sso_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Drag of the subgrid scale orography (SSO) on the flow, for the compressible (atmosphere) model: the scheme of the
  !   Japan Meteorological Agency, "Outline of the operational numerical weather prediction at the JMA" (March 2026), Section
  !   3.2.8, which follows Lott and Miller (QJR Meteorol Soc 123, 101-127, 1997). Two parts:
  !
  !     blocked flow drag (blocking_drag): the air below the blocking height z_blk flows around the mountain
  !     gravity wave drag (wave_drag):     the air above it flows over the mountain and launches a wave, whose stress is
  !                                        constant with height up to where the wave breaks
  !
  !   The mountains of a cell are ellipses described by four statistics (sso_statistics_mod), sso_param: mu, the standard
  !   deviation of the height; theta, the direction of the short axis from east; gamma, the ratio of the short to the long
  !   axis; sigma, the rms slope along the short axis. Heights z are above the cell's mean topography, the peak is H = 3 mu.
  !
  !   The drag is a split step of its own (sso_step), after the physics. A node's three edges RT, DG, UP take the drag of
  !   the node's column. The kinetic energy lost is not returned as heat.
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,   only : dp
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL
  use shared_mod, only : Coord, EDGE, MATH_PI, N_BDRY, N_VARIABLE, NONE, S_GAMMA, S_MU, S_SIGMA, S_THETA, S_MASS, S_TEMP, &
       S_VELO, RT, DG, UP, c_p, grav_accel, kappa, p_0, p_top, zlevels, z_null

  use comm_mpi_mod,    only : Halo_Rows, update_bdry
  use domain_mod,      only : Domain, Float_Field, grid, id_edge, idx, sol, sol_mean, sso_param, wav_coeff
  use domain_ops_mod,  only : compute_onescale_to_patch, compute_owned_onescale_to_patch
  use geom_mod,        only : cart2sph, direction, inner
  use time_integr_mod, only : Euler_split_step
  use utils_mod,       only : uvw2zonal_merid
  use wavelet_mod,     only : split_col

  use coord_arithmetic_mod

  implicit none

  private
  public :: sso_column, sso_step
  public :: blocking_drag, wave_drag

  logical :: blocking_drag = .true.
  logical :: wave_drag     = .true.

  real(dp), parameter :: C_d    = 2.0_dp ! drag coefficient of the blocked flow
  real(dp), parameter :: H_crit = 0.5_dp ! non-dimensional height of the flow over the mountain
  real(dp), parameter :: G      = 0.6_dp ! coefficient of the wave stress
  real(dp), parameter :: n_eff  = 1.0_dp ! effective height of the flow over the mountain / (H - z_blk)

  real(dp), parameter :: mu_min = 1.0_dp ! [m]   no drag below this standard deviation (finest level, plains, ocean)
  real(dp), parameter :: u_min  = 0.1_dp ! [m/s] smallest wind in the blocking integral, and for a low level flow

  real(dp) :: dt_sso ! size of the split step

  type(Float_Field), dimension(:,:), pointer :: sso_dq => null() ! the trend that velo_trend_sso sets


contains


  subroutine sso_step (h)
    ! Drag of the subgrid scale orography on sol as a split step of size h
    implicit none
    real(dp), intent(in) :: h

    dt_sso = h
    call Euler_split_step (sol(1:N_VARIABLE,1:zlevels), wav_coeff(1:N_VARIABLE,1:zlevels), trend_sso, h)
  end subroutine sso_step


  subroutine trend_sso (q, dq)
    ! Trend of the split step (Euler_split_step): the drag in the columns split_col flags, no change of mass and temperature.
    ! q is sol
    implicit none
    type(Float_Field), intent(inout), target ::  q(1:N_VARIABLE,1:zlevels)
    type(Float_Field), intent(inout), target :: dq(1:N_VARIABLE,1:zlevels)

    integer :: d, p

    call update_bdry (q(S_VELO,:), NONE, 942, rows=Halo_Rows (1, 0)) ! uvw2zonal_merid reads the edges of W, SW and S

    sso_dq => dq
    do d = 1, size(grid)
       do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
          call compute_onescale_to_patch       (zero_scalar_trend, grid(d), p-1, z_null, 0, 1)
          call compute_owned_onescale_to_patch (velo_trend_sso,    grid(d), p-1, z_null, 0, 0)
       end do
    end do
    nullify (sso_dq)
    dq%bdry_uptodate = .false.
  end subroutine trend_sso


  subroutine zero_scalar_trend (dom, i, j, zlev, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, k

    if (.not. split_col (dom, i, j, offs, dims)) return
    id = idx (i, j, offs, dims) + 1
    do k = 1, zlevels
       sso_dq(S_MASS,k)%data(dom%id+1)%elts(id) = 0.0_dp
       sso_dq(S_TEMP,k)%data(dom%id+1)%elts(id) = 0.0_dp
    end do
  end subroutine zero_scalar_trend


  subroutine velo_trend_sso (dom, i, j, zlev, offs, dims)
    ! Velocity trend of every layer at the three edges of the node.
    ! Blocked flow: du/dt = - b |u| u, with |u| at the start of the step and u at its end (JMA 3.2.8.5). With the wave drag a
    ! as a forcing, the Euler step takes du/dt = (a - b |u| u) / (1 + dt b |u|)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                              :: d, e, id, idE, idN, idNE, k
    integer,     dimension(1:EDGE)       :: id_e
    real(dp)                             :: exner_p, lat, lon, mass, mu, p, p_lower, p_upper, sigma
    real(dp),    dimension(2)            :: vel
    real(dp),    dimension(1:zlevels)    :: dz, rate, rho_dz, theta_k
    real(dp),    dimension(2,1:zlevels)  :: u, wave
    type(Coord)                          :: a, e_zonal, e_merid
    type(Coord), dimension(1:EDGE)       :: e_edge

    if (.not. split_col (dom, i, j, offs, dims)) return

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_e = id_edge (id)

    mu    = sso_param(S_MU)%data(d)%elts(id+1)
    sigma = sso_param(S_SIGMA)%data(d)%elts(id+1)
    if (mu < mu_min .or. sigma <= 0.0_dp) then
       do k = 1, zlevels
          sso_dq(S_VELO,k)%data(d)%elts(id_e) = 0.0_dp
       end do
       return
    end if

    ! The column: mass, potential temperature and wind of each layer, and its thickness as the dynamics has it
    ! (integrate_pressure_up), from the pressure at the middle of the layer
    p_upper = p_top
    do k = zlevels, 1, -1
       mass       = sol_mean(S_MASS,k)%data(d)%elts(id+1) + sol(S_MASS,k)%data(d)%elts(id+1)
       rho_dz(k)  = mass
       theta_k(k) = (sol_mean(S_TEMP,k)%data(d)%elts(id+1) + sol(S_TEMP,k)%data(d)%elts(id+1)) / mass
       p_lower    = p_upper + grav_accel * mass
       p          = 0.5_dp * (p_lower + p_upper)
       exner_p    = c_p * (p/p_0)**kappa
       dz(k)      = kappa * mass * theta_k(k) * exner_p / p
       vel        = uvw2zonal_merid (dom, i, j, k, offs, dims)
       u(:,k)     = vel
       p_upper    = p_lower
    end do

    call sso_column (rho_dz, dz, theta_k, u, mu, sso_param(S_THETA)%data(d)%elts(id+1), &
         sso_param(S_GAMMA)%data(d)%elts(id+1), sigma, rate, wave)

    call cart2sph (dom%node%elts(id+1), lon, lat)
    e_zonal = Coord (-sin(lon),           cos(lon),            0.0_dp)
    e_merid = Coord (-cos(lon)*sin(lat), -sin(lon)*sin(lat), cos(lat))

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    e_edge(RT+1) = direction (dom%node%elts(id+1),   dom%node%elts(idE+1))
    e_edge(DG+1) = direction (dom%node%elts(idNE+1), dom%node%elts(id+1))
    e_edge(UP+1) = direction (dom%node%elts(id+1),   dom%node%elts(idN+1))

    do k = 1, zlevels
       a = wave(1,k) * e_zonal + wave(2,k) * e_merid
       do e = 1, EDGE
          sso_dq(S_VELO,k)%data(d)%elts(id_e(e)) = (inner (a, e_edge(e)) - rate(k) * sol(S_VELO,k)%data(d)%elts(id_e(e))) &
               / (1.0_dp + dt_sso * rate(k))
       end do
    end do
  end subroutine velo_trend_sso


  subroutine sso_column (rho_dz, dz, theta_k, u, mu, theta, gamma, sigma, rate, wave)
    ! Drag on one column, layers from the ground up: the rate b |u| [1/s] of the blocked flow drag - b |u| u (JMA 3.2.86
    ! divided by the density), and the acceleration wave [m/s^2] (east, north) of the gravity wave drag
    implicit none
    real(dp), intent(in)  :: rho_dz(:), dz(:) ! mass per area, thickness
    real(dp), intent(in)  :: theta_k(:)       ! potential temperature
    real(dp), intent(in)  :: u(:,:)           ! wind (east, north)
    real(dp), intent(in)  :: mu, theta, gamma, sigma
    real(dp), intent(out) :: rate(:), wave(:,:)

    integer                          :: k, n
    real(dp)                         :: B, C, N_av, phi_av, psi, rho_av, speed_av, w, z_blk
    real(dp), dimension(2)           :: u_av
    real(dp), dimension(1:size(dz))  :: N_sq, zm ! N^2 and height of the middle of each layer
    real(dp), dimension(0:size(dz))  :: N_sq_i, z ! N^2 and height of each interface

    n = size (dz)

    rate = 0.0_dp
    wave = 0.0_dp

    ! Heights, and N^2 = g/theta dtheta/dz: at an interface from the layers above and below, in a layer the mean of its two
    ! interfaces (of the only one in the lowest and highest layers). Zero where the stratification is unstable
    z(0) = 0.0_dp
    do k = 1, n
       z(k)  = z(k-1) + dz(k)
       zm(k) = 0.5_dp * (z(k-1) + z(k))
    end do
    N_sq_i = 0.0_dp
    do k = 1, n-1
       N_sq_i(k) = max (0.0_dp, 2*grav_accel * (theta_k(k+1) - theta_k(k)) / ((theta_k(k+1) + theta_k(k)) * (zm(k+1) - zm(k))))
    end do
    N_sq_i(0) = N_sq_i(1)
    N_sq_i(n) = N_sq_i(n-1)
    N_sq      = 0.5_dp * (N_sq_i(0:n-1) + N_sq_i(1:n))

    ! The low level flow: means between mu and 2 mu, each layer with the part of it that lies there
    u_av = 0.0_dp; N_av = 0.0_dp; rho_av = 0.0_dp
    do k = 1, n
       w = overlap (mu, 2*mu, k) / mu
       if (w > 0.0_dp) then
          u_av   = u_av   + w * u(:,k)
          N_av   = N_av   + w * sqrt (N_sq(k))
          rho_av = rho_av + w * rho_dz(k) / dz(k)
       end if
    end do
    speed_av = norm2 (u_av)
    if (speed_av < u_min) return ! no incident flow
    phi_av = atan2 (u_av(2), u_av(1))

    B = 1.0_dp - 0.18_dp * gamma - 0.04_dp * gamma**2
    C =          0.48_dp * gamma + 0.30_dp * gamma**2

    z_blk = 0.0_dp
    if (blocking_drag) then
       z_blk = blocking_height ()
       call blocked_flow
    end if
    if (wave_drag) call gravity_wave

  contains

    real(dp) function overlap (z1, z2, k)
      ! Thickness of the part of layer k between heights z1 and z2
      real(dp), intent(in) :: z1, z2
      integer,  intent(in) :: k

      overlap = max (0.0_dp, min (z2, z(k)) - max (z1, z(k-1)))
    end function overlap


    real(dp) function blocking_height ()
      ! Height z_blk where the integral of N/u_p from the peak H = 3 mu down reaches H_crit (JMA 3.2.85), zero if it does not
      ! above the ground. u_p is the wind along the low level flow; where it is opposite the air is blocked (u_min)
      integer  :: k
      real(dp) :: part, slope, total

      blocking_height = 0.0_dp
      total = 0.0_dp
      do k = n, 1, -1
         part = overlap (0.0_dp, 3*mu, k)
         if (part <= 0.0_dp) cycle
         slope = sqrt (N_sq(k)) / max (u_min, dot_product (u(:,k), u_av) / speed_av)
         if (total + slope * part >= H_crit) then
            blocking_height = z(k-1) + part - (H_crit - total) / slope
            return
         end if
         total = total + slope * part
      end do
    end function blocking_height


    subroutine blocked_flow
      ! rate = C_d max (5 - 1/r^3, 0) sigma/(2 mu) sqrt ((z_blk - z)/(z + mu)) (B cos^2 psi + C sin^2 psi) |u|/2, with the mean
      ! of the square root over the layer (zero above z_blk). psi is the angle of the layer's wind, r the aspect ratio of
      ! the mountain as the wind sees it
      integer  :: k
      real(dp) :: cos2, r_m2, root, sin2

      do k = 1, n
         if (z(k-1) >= z_blk) exit
         psi  = theta - atan2 (u(2,k), u(1,k))
         cos2 = cos (psi)**2
         sin2 = sin (psi)**2
         r_m2 = (gamma**2 * cos2 + sin2) / max (cos2 + gamma**2 * sin2, tiny (1.0_dp)**0.25_dp) ! 1/r^2
         root = (root_integral (min (z(k), z_blk)) - root_integral (z(k-1))) / dz(k)

         rate(k) = 0.5_dp * C_d * max (5.0_dp - r_m2**1.5_dp, 0.0_dp) * sigma/(2*mu) * root * (B*cos2 + C*sin2) * norm2 (u(:,k))
      end do
    end subroutine blocked_flow


    real(dp) function root_integral (height)
      ! Antiderivative of sqrt ((z_blk - z)/(z + mu)) at z = height
      real(dp), intent(in) :: height
      real(dp)             :: s

      s = min (1.0_dp, (height + mu) / (z_blk + mu))
      root_integral = (z_blk + mu) * (sqrt (s * (1.0_dp - s)) + asin (sqrt (s)))
    end function root_integral


    subroutine gravity_wave
      ! Wave stress at the ground (JMA 3.2.90), and its loss to the flow where the wave breaks.
      !
      ! The stress has the components D1 along the low level flow and D2 across it, to its left. It is constant up to the top
      ! of the low level flow z_gen. Above, at each interface, it cannot exceed the stress tau_sat of a wave whose
      ! amplitude brings the Richardson number down to 1/4, and it is zero above a level where the wind along the stress
      ! changes sign. What is lost across a layer decelerates the flow in a depth of one vertical wavelength 2 pi V/N. The
      ! paper does not say where this depth lies: it is centred on the layer here, cut at z_gen and at the top of the model,
      ! and is never less than the layer above z_gen. The loss per unit height is uniform in it. What is left at the top of
      ! the model leaves the column
      integer                :: k, m
      real(dp)               :: amplitude, D1, D2, D_norm, lambda, lost, rho, s, tau, tau_new, V, V_lower, V_upper, z1, z2, z_gen
      real(dp), dimension(2) :: e_tau, e_u

      psi    = theta - phi_av
      D1     = B * cos (psi)**2 + C * sin (psi)**2
      D2     = (B - C) * sin (psi) * cos (psi)
      D_norm = sqrt (D1**2 + D2**2)

      e_u   = u_av / speed_av
      e_tau = (D1 * e_u + D2 * [-e_u(2), e_u(1)]) / D_norm

      tau   = rho_av * speed_av * N_av * (n_eff * (3*mu - z_blk) / 3)**2 * sigma/mu * G * D_norm
      z_gen = max (2*mu, z_blk)

      do k = 1, n-1
         if (z(k) <= z_gen) cycle
         if (tau <= 0.0_dp) exit

         ! At the interface above layer k: wind along the stress, and the saturation stress
         V_lower = dot_product (u(:,k),   e_tau)
         V_upper = dot_product (u(:,k+1), e_tau)
         V       = 0.5_dp * (V_lower + V_upper)

         tau_new = 0.0_dp ! critical level, or no stable stratification
         if (min (V_lower, V_upper) > 0.0_dp .and. N_sq_i(k) > 0.0_dp) then
            s         = abs (V_upper - V_lower) / (zm(k+1) - zm(k)) / sqrt (N_sq_i(k)) ! Ri^(-1/2)
            amplitude = V / sqrt (N_sq_i(k)) * max (0.0_dp, 2 * sqrt (s + 2.0_dp) - (s + 2.0_dp))
            rho       = 0.5_dp * (rho_dz(k)/dz(k) + rho_dz(k+1)/dz(k+1))
            tau_new   = min (tau, rho * 0.5_dp * norm2 (u(:,k) + u(:,k+1)) * sqrt (N_sq_i(k)) * (amplitude/3)**2 * sigma/mu * G &
                 * D_norm)
         end if

         lost = tau - tau_new
         tau  = tau_new
         if (lost <= 0.0_dp) cycle

         lambda = 0.0_dp
         if (N_sq(k) > 0.0_dp) lambda = 2*MATH_PI * max (V_lower, 0.0_dp) / sqrt (N_sq(k))
         z1 = max (z_gen, min (z(k-1), zm(k) - 0.5_dp*lambda))
         z2 = min (z(n),  max (z(k),   zm(k) + 0.5_dp*lambda))
         do m = 1, n
            wave(:,m) = wave(:,m) - e_tau * lost * overlap (z1, z2, m) / (z2 - z1) / rho_dz(m)
         end do
      end do
    end subroutine gravity_wave
  end subroutine sso_column


end module sso_mod

module sso_statistics_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Statistics of the subgrid scale orography (SSO) that the drag of sso_mod uses. make_NCAR_topo computes them, on one
  !   task, and saves them with the topography (NCAR_topo_mod save_topo).
  !
  !   The mountains in the cell of a node are those of the topography at max_level in the disc about the node with the radius
  !   of its cell. With < > the area weighted mean over the disc (Japan Meteorological Agency, Outline of the operational
  !   numerical weather prediction, March 2026, Section 3.2.8, after Lott and Miller 1997):
  !
  !     mu^2    = <(h - <h>)^2>
  !     K, L, M = <hx^2 + hy^2>/2, <hx^2 - hy^2>/2, <hx hy>,  D = sqrt (L^2 + M^2)     hx, hy: slopes to the east and north
  !     theta   = atan2 (M, L)/2              direction of the largest mean square slope, K + D (the short axis of the mountain)
  !     gamma^2 = (K - D)/(K + D)             aspect ratio of the mountain
  !     sigma^2 = K + D                       mean square slope along the short axis
  !
  !   At max_level there is nothing below the grid scale: all four are zero, and there is no drag.
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,   only : dp
  use shared_mod, only : Coord, EDGE, MATH_PI, N_BDRY, NONE, RT, S_GAMMA, S_MU, S_SIGMA, S_THETA, max_level, min_level, &
       radius, z_null

  use comm_mpi_mod,   only : update_bdry
  use domain_mod,     only : Domain, grid, idx, sso_param, topography
  use domain_ops_mod, only : apply_onescale
  use geom_mod,       only : cart2sph, dist, inner

  use coord_arithmetic_mod

  implicit none

  private
  public :: cal_sso_statistics

  ! The nodes of max_level, each once: position, area, height and slope vector
  integer                  :: n_fine
  type(Coord), allocatable :: fine_node(:), fine_slope(:)
  real(dp),    allocatable :: fine_area(:), fine_h(:)

  ! The nodes sorted into bins of latitude and longitude, of a width of at least disc (the largest radius [rad] of a disc of the
  ! level): bin b holds the nodes list(first(b):first(b+1)-1)
  integer              :: n_lat, n_lon
  integer, allocatable :: first(:), list(:)
  real(dp)             :: disc


contains


  subroutine cal_sso_statistics
    ! Sets sso_param at every node of every level, from the heights (topography) and their slopes at the nodes (grid%u_zonal to
    ! the east, grid%v_merid to the north). Needs every Domain on this task
    implicit none
    integer :: l, v

    do v = 1, size (sso_param)
       call apply_onescale (zero_statistics, max_level, v, 0, 1)
    end do

    n_fine = 0
    call apply_onescale (count_fine, max_level, z_null, 0, 0)
    allocate (fine_node(n_fine), fine_slope(n_fine), fine_area(n_fine), fine_h(n_fine))
    n_fine = 0
    call apply_onescale (set_fine, max_level, z_null, 0, 0)

    do l = max_level-1, min_level, -1
       disc = 0.0_dp
       call apply_onescale (max_disc, l, z_null, 0, 0)
       disc = disc * (1.0_dp + 1e-9_dp) ! round-off of the distances
       call sort_fine
       call apply_onescale (statistics, l, z_null, 0, 0)
    end do
    deallocate (fine_node, fine_slope, fine_area, fine_h, first, list)

    sso_param%bdry_uptodate = .false.
    call update_bdry (sso_param, NONE)
  end subroutine cal_sso_statistics


  subroutine zero_statistics (dom, i, j, v, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, v
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    sso_param(v)%data(dom%id+1)%elts(idx (i, j, offs, dims)+1) = 0.0_dp
  end subroutine zero_statistics


  subroutine count_fine (dom, i, j, zlev, offs, dims)
    ! The range (0,0) visits each node once, except the two poles, which are left out: no slope is defined there
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    n_fine = n_fine + 1
  end subroutine count_fine


  subroutine set_fine (dom, i, j, zlev, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer     :: id
    type(Coord) :: e_merid, e_zonal

    id = idx (i, j, offs, dims) + 1
    call axes (dom%node%elts(id), e_zonal, e_merid)

    n_fine = n_fine + 1
    fine_node(n_fine)  = dom%node%elts(id)
    fine_slope(n_fine) = dom%u_zonal%elts(id) * e_zonal + dom%v_merid%elts(id) * e_merid
    fine_area(n_fine)  = 1.0_dp / dom%areas%elts(id)%hex_inv
    fine_h(n_fine)     = topography%data(dom%id+1)%elts(id)
  end subroutine set_fine


  subroutine axes (node, e_zonal, e_merid)
    ! Unit vectors to the east and to the north at a node
    implicit none
    type(Coord), intent(in)  :: node
    type(Coord), intent(out) :: e_merid, e_zonal

    real(dp) :: lat, lon

    call cart2sph (node, lon, lat)
    e_zonal = Coord (-sin(lon),           cos(lon),            0.0_dp)
    e_merid = Coord (-cos(lon)*sin(lat), -sin(lon)*sin(lat), cos(lat))
  end subroutine axes


  real(dp) function cell_radius (dom, id)
    ! Radius [m] of the cell of node id (from 0): that of the corners of a regular hexagon
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: id

    cell_radius = dom%len%elts(EDGE*id+RT+1) / sqrt (3.0_dp)
  end function cell_radius


  subroutine max_disc (dom, i, j, zlev, offs, dims)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    disc = max (disc, cell_radius (dom, idx (i, j, offs, dims)) / radius)
  end subroutine max_disc


  subroutine sort_fine
    ! Sort the nodes of max_level into the bins of this level
    implicit none
    integer              :: b, n
    integer, allocatable :: bin(:), next(:)
    real(dp)             :: lat, lon

    n_lat = max (1, int (MATH_PI / disc))
    n_lon = max (1, int (2*MATH_PI / disc))

    if (allocated (first)) deallocate (first, list)
    allocate (first(n_lat*n_lon+1), list(n_fine), bin(n_fine)); first = 0
    do n = 1, n_fine
       call cart2sph (fine_node(n), lon, lat)
       bin(n) = (lat_bin (lat) - 1) * n_lon + lon_bin (lon)
       first(bin(n)+1) = first(bin(n)+1) + 1
    end do
    first(1) = 1
    do b = 1, n_lat*n_lon
       first(b+1) = first(b+1) + first(b)
    end do
    next = first
    do n = 1, n_fine
       list(next(bin(n))) = n
       next(bin(n)) = next(bin(n)) + 1
    end do
  end subroutine sort_fine


  integer function lat_bin (lat)
    ! Bin 1 .. n_lat of a latitude (a latitude beyond a pole: the bin at the pole)
    implicit none
    real(dp), intent(in) :: lat

    lat_bin = min (n_lat, max (1, 1 + floor ((lat + MATH_PI/2) / MATH_PI * n_lat)))
  end function lat_bin


  integer function lon_bin (lon)
    ! Bin 1 .. n_lon of a longitude of any revolution
    implicit none
    real(dp), intent(in) :: lon

    lon_bin = 1 + modulo (floor ((lon + MATH_PI) / (2*MATH_PI) * n_lon), n_lon)
  end function lon_bin


  subroutine statistics (dom, i, j, zlev, offs, dims)
    ! The four statistics of one node
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer     :: b_lat, b_lon, d, id, m, n, n_half
    real(dp)    :: area, D_slope, h, h_mean, h_sq, hx, hx_sq, hxhy, hy, hy_sq, K, L, lat, lon, M_slope, r
    type(Coord) :: centre, e_merid, e_zonal

    d      = dom%id + 1
    id     = idx (i, j, offs, dims)
    centre = dom%node%elts(id+1)
    r      = cell_radius (dom, id)

    call cart2sph (centre, lon, lat)
    call axes (centre, e_zonal, e_merid)

    ! The bins on each side of the centre that the disc can reach: its half width in longitude is asin (sin disc / cos lat), all
    ! longitudes if it holds a pole
    n_half = n_lon
    if (abs (lat) + disc < MATH_PI/2) n_half = 1 + int (asin (sin (disc) / cos (lat)) / (2*MATH_PI) * n_lon)

    area = 0.0_dp; h_mean = 0.0_dp; h_sq = 0.0_dp; hx_sq = 0.0_dp; hy_sq = 0.0_dp; hxhy = 0.0_dp
    do b_lat = lat_bin (lat - disc), lat_bin (lat + disc)
       if (2*n_half + 1 >= n_lon) then
          do b_lon = 1, n_lon
             call add_bin
          end do
       else
          do m = -n_half, n_half
             b_lon = 1 + modulo (lon_bin (lon) - 1 + m, n_lon)
             call add_bin
          end do
       end if
    end do

    h_mean = h_mean / area
    K       = 0.5_dp * (hx_sq + hy_sq) / area
    L       = 0.5_dp * (hx_sq - hy_sq) / area
    M_slope = hxhy / area
    D_slope = sqrt (L**2 + M_slope**2)

    sso_param(S_MU)%data(d)%elts(id+1)    = sqrt (max (0.0_dp, h_sq / area - h_mean**2))
    sso_param(S_THETA)%data(d)%elts(id+1) = 0.5_dp * atan2 (M_slope, L)
    sso_param(S_GAMMA)%data(d)%elts(id+1) = sqrt (max (0.0_dp, K - D_slope) / max (K + D_slope, tiny (1.0_dp)))
    sso_param(S_SIGMA)%data(d)%elts(id+1) = sqrt (K + D_slope)

  contains

    subroutine add_bin
      ! Add the nodes of the bin that lie in the disc. Heights from that of the centre, so that the variance keeps its digits
      integer :: k

      do k = first((b_lat-1)*n_lon+b_lon), first((b_lat-1)*n_lon+b_lon+1) - 1
         n = list(k)
         if (dist (centre, fine_node(n)) > r) cycle

         h  = fine_h(n) - topography%data(d)%elts(id+1)
         hx = inner (fine_slope(n), e_zonal)
         hy = inner (fine_slope(n), e_merid)

         area   = area   + fine_area(n)
         h_mean = h_mean + fine_area(n) * h
         h_sq   = h_sq   + fine_area(n) * h**2
         hx_sq  = hx_sq  + fine_area(n) * hx**2
         hy_sq  = hy_sq  + fine_area(n) * hy**2
         hxhy   = hxhy   + fine_area(n) * hx * hy
      end do
    end subroutine add_bin
  end subroutine statistics


end module sso_statistics_mod

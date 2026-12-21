module init_mod
  use kind_mod,    only : dp
   use shared_mod, only : ROOT_LEVEL
  use shared_mod, only : Areas, Coord, C_visc, EDGE, lnorm, min_level, RT, DG, UP, TRIAG, LORT, UPLT, omega, radius, &
       IJMINUS, IJPLUS, IMINUSJPLUS, IPLUSJMINUS, N_SUB_DOM_PER_DIM, EAST, NORTH, SOUTH, WEST, SOUTHWEST, PATCH_LEVEL, N_SUB_DOM, &
       S_DIVU, S_ROTU, S_VELO, vert_diffuse, zlevels, zmin, zmax, sso, z_null, MATH_PI, AT_EDGE, AT_NODE, compressible, &
       Laplace_divu, mode_split, N_ICOSAH_LOZENGE, DOMAIN_LEVEL, N_VARIABLE, ref_density, ref_density_water, ref_density_air, O2, &
       dx_avg, radius, scalars, eps, n_domain, POSIT, N_BDRY, NONE, POLE, NORTHEAST, NORTHWEST, SOUTHEAST
   
   
   use arch_mod,       only : loc_id, owner, rank
   use domain_mod,     only : get_offs_domain, init_Domain, init_Field, set_neigh_domain
   use domain_ops_mod, only : apply_onescale, apply_onescale2, fun3, fun4, sub4
   use dyn_arrays,     only : init
   use patch_mod,      only : PATCH_SIZE

   use coord_arithmetic_mod

   use domain_mod, only : Domain, exner_fun, horiz_flux, is_penta, Laplacian_scalar, Laplacian_vector, penal_edge, penal_node, &
        sol, sol_mean, trend, wav_coeff, wav_tke,  Kt, Kv, tke, topography, sso_param, idx, add_patch_Domain, &
        add_bdry_patch_Domain, grid

   use geom_mod,       only : arc_intersect_test, circumcentre, dist, init_Areas, init_Coord,  mid_pt, &
        project_on_sphere, sph2cart, triarea

  implicit none

  private
  public :: Areas, assign_coord, ccentre, ccentre_penta, check_grid, coriolis, cpt_areas, cpt_triarea, init_geometry, init_grid
  public :: len, lengths, merged_triangle, midpt, pedlen
  public :: physics_scalar_flux, physics_velo_source, precompute_geometry, set_level, surf_geopot, u_source
  public :: fun1, fun2, fun5, coord_fun, int2_fun, noarg_sub, physics_fun, set_thresholds, solver, zcoords_fun
  public :: apply_initial_conditions, bottom_buoy_flux, bottom_friction, dump, elliptic_solver, initialize_a_b_vert
  public :: initialize_dt_viscosity, initialize_thresholds, load, tau_mag, top_buoy_flux, trend_physics, update
  public :: wind_flux, z_coords  
  
  real(dp), parameter :: YANGLE = 0.0_dp ! rotation angle of pentagon about pole
  
  abstract interface
     
     function fun1 (eta, ri, z) result(val)
       use kind_mod, only : dp
       
       implicit none
       real(dp), intent(in) :: eta, ri, z
       real(dp)             :: val
     end function fun1
     
     function fun2 (eta, ri, z) result(val)
       use kind_mod,   only : dp
       use shared_mod, only : EDGE
       
       implicit none
       real(dp), intent(in) :: eta(EDGE), z(EDGE)
       real(dp), intent(in) :: ri
       real(dp)             :: val(EDGE)
     end function fun2
     
     function fun5 (q, dom, id, idE, idNE, idN, v, zlev, type) result(value)
       use kind_mod,   only : dp
       use shared_mod, only : EDGE, N_VARIABLE, zlevels
       use domain_mod, only : domain, Float_Field
       
       implicit none
       type(Float_Field), intent(inout)        :: q(N_VARIABLE,1:zlevels)
       type(domain),      intent(inout)        :: dom
       integer,           intent(in)           :: id, idE, idNE, idN, v, zlev
       logical,           intent(in), optional :: type
       real(dp)                                :: value(EDGE)
     end function fun5
     
     function coord_fun (p) result(val)
       use kind_mod,   only : dp
       use shared_mod, only : Coord

       implicit none
       type(Coord), intent(in) :: p
       real(dp)                :: val
     end function coord_fun
     
     function int2_fun (d, id) result(val)
       use kind_mod, only : dp
       
       implicit none
       integer, intent(in) :: d, id
       real(dp)            :: val
     end function int2_fun

     subroutine io_sub (fid)
       implicit none
       integer, intent(in) :: fid
     end subroutine io_sub

     subroutine noarg_sub
       implicit none
     end subroutine noarg_sub

     function zcoords_fun (eta_surf, z_s) result(val)
       use shared_mod
       implicit none
       real(dp), intent(in) :: eta_surf, z_s 
       real(dp)             :: val(0:zlevels) 
     end function zcoords_fun

     subroutine solver (u, f, Lu, Lu_diag)
       use domain_mod
        implicit none
        type(Float_Field), intent(inout) :: f, u
        interface
           function Lu (u, l)
             use domain_mod
             implicit none
             integer,                   intent(in)    :: l
             type(Float_Field), target, intent(inout) :: u
             type(Float_Field), target                :: Lu
           end function Lu
           function Lu_diag (u, l)
             use domain_mod
             implicit none
             integer,                   intent(in)    :: l
             type(Float_Field), target, intent(inout) :: u
             type(Float_Field), target                :: Lu_diag
           end function Lu_diag
        end interface
      end subroutine solver
      
      subroutine physics_fun (q, dq)
        use shared_mod, only : N_VARIABLE, zlevels, zmin, zmax
        use domain_mod, only : Float_Field
        
        implicit none
        type(Float_Field), intent(inout), target :: q(N_VARIABLE,zmin:zmax), dq(N_VARIABLE,zlevels)
      end subroutine physics_fun
      
   end interface

  ! General procedure pointers
  procedure (sub4),        pointer :: u_source                 => null ()

  ! Pointers to variables and procedures that may be defined in test cases
  real(dp),                pointer :: bottom_friction
  procedure (noarg_sub),   pointer :: apply_initial_conditions => null ()
  procedure (fun3),        pointer :: bottom_buoy_flux         => null ()
  procedure (io_sub),      pointer :: dump                     => null ()
  procedure (io_sub),      pointer :: load                     => null ()
  procedure (noarg_sub),   pointer :: initialize_a_b_vert      => null ()
  procedure (noarg_sub),   pointer :: initialize_dt_viscosity  => null ()
  procedure (noarg_sub),   pointer :: initialize_thresholds    => null ()
  procedure (noarg_sub),   pointer :: set_thresholds           => null ()
  procedure (int2_fun),    pointer :: surf_geopot              => null ()
  procedure (coord_fun),   pointer :: tau_mag                  => null ()
  procedure (fun3),        pointer :: top_buoy_flux            => null ()
  procedure (noarg_sub),   pointer :: update                   => null ()
  procedure (fun4),        pointer :: wind_flux                => null ()
  procedure (fun4),        pointer :: physics_velo_source      => null ()
  procedure (fun5),        pointer :: physics_scalar_flux      => null ()
  procedure (zcoords_fun), pointer :: z_coords                 => null ()

  ! Elliptic solver 
  procedure (solver),      pointer :: elliptic_solver          => null ()

  ! Physics trend
  procedure (physics_fun), pointer :: trend_physics            => null ()

  
contains
  
  subroutine init_grid
    implicit none
    integer :: b, d, i_, k, loz, p, s, v

    if (mode_split) then ! separate free surface level at zlev = zlevels+1
       zmax = zlevels+1
    else
       zmax = zlevels
    end if

    if (ref_density <= eps (ref_density_air)) then ! ref_density not set in test case: choose correct default value
       if (compressible) then
          ref_density = ref_density_air
       else
          ref_density = ref_density_water
       end if
    end if

    allocate (C_visc(1:N_VARIABLE+2,zmin:zmax)); C_visc = 0.9_dp
    if (Laplace_divu == 1) C_visc(S_DIVU,:) = 0.1_dp

    allocate (grid(n_domain(rank+1)))
    allocate (sol(1:N_VARIABLE,zmin:zmax), sol_mean(1:N_VARIABLE,zmin:zmax), trend(1:N_VARIABLE,1:zmax))
    allocate (wav_coeff(1:N_VARIABLE,zmin:zmax))
    allocate (exner_fun(zmin:zmax+1))
    allocate (penal_node(zmin:zmax), penal_edge(zmin:zmax))
    allocate (horiz_flux(scalars(1):scalars(2)), Laplacian_scalar(scalars(1):scalars(2)))
    allocate (Laplacian_vector(S_DIVU:S_ROTU))
    allocate (lnorm(1:N_VARIABLE,zmin:zmax))
    if (vert_diffuse) allocate (Kt(0:zlevels), Kv(0:zlevels), tke(1:zlevels), wav_tke(1:zlevels))

    call init_Field (topography, AT_NODE)
    if (sso) then
       do k = 1, 4
          call init_Field (sso_param(k), AT_NODE)
       end do
    end if
    
    do k = zmin, zmax
       call init_Field (penal_node(k), AT_NODE)
       call init_Field (penal_edge(k), AT_EDGE)
       call init_Field (exner_fun(k),  AT_NODE)
       do v = 1, N_VARIABLE
          call init_Field (sol(v,k),      POSIT(v))
          call init_Field (sol_mean(v,k), POSIT(v))
          if (k > 0) call init_Field (trend(v,k), POSIT(v))
       end do
    end do
    call init_Field (exner_fun(zmax+1), AT_NODE)
    
    if (vert_diffuse) then
       call init_Field (Kv(0), AT_NODE)
       call init_Field (Kt(0), AT_NODE)
       do k = 1, zlevels
          call init_Field (Kv(k),  AT_NODE)
          call init_Field (Kt(k),  AT_NODE)
          call init_Field (tke(k), AT_NODE)
       end do
    end if

    call init_Field (Laplacian_vector(S_DIVU), AT_NODE)
    call init_Field (Laplacian_vector(S_ROTU), AT_EDGE)
    do v = scalars(1), scalars(2)
       call init_Field (horiz_flux(v),       AT_EDGE)
       call init_Field (Laplacian_scalar(v), AT_NODE)
    end do

    do d = 1, n_domain(rank+1)
       call init_Domain (grid(d))

       do k = zmin, zmax
          do v = scalars(1), scalars(2)
             call init (sol(v,k)%data(d),      1)
             call init (sol_mean(v,k)%data(d), 1)
          end do
          call init (sol(S_VELO,k)%data(d),      EDGE)
          call init (sol_mean(S_VELO,k)%data(d), EDGE)
       end do
    end do

    ! Initialize grid for icosahedron
    do d = 1, n_domain(rank+1)
       grid(d)%id = d-1

       do s = 1, N_BDRY
          b = add_bdry_patch_Domain (grid(d), s)
       end do

       grid(d)%penta = .false.

       p = add_patch_Domain (grid(d), ROOT_LEVEL)

       grid(d)%patch%elts(p+1)%children = 0
       grid(d)%patch%elts(p+1)%neigh    = [ ( i_ , i_ = -1, -N_BDRY, -1 ) ]
    end do

    do loz = 1, N_ICOSAH_LOZENGE
       call set_penta (N_SUB_DOM*(loz - 1),                                 SOUTHWEST)
       call set_penta (N_SUB_DOM*(loz - 1) + N_SUB_DOM_PER_DIM - 1,         SOUTHEAST)
       call set_penta (N_SUB_DOM*(loz - 1) + N_SUB_DOM - N_SUB_DOM_PER_DIM, NORTHWEST)
       call set_penta (N_SUB_DOM*(loz - 1) + N_SUB_DOM - 1,                 NORTHEAST)
    end do

    call init_connections
    call init_coordinates
  end subroutine init_grid

  subroutine init_coordinates
    implicit none
    integer                     :: d, d_glo, i, ii, j, jj, k, loz
    real(dp),    dimension(4)   :: lat
    real(dp),    dimension(10)  :: lon
    type(Coord)                 :: ne, se, sw, nw
    type(Coord), dimension(2,2) :: cnr

    lat = [ - MATH_PI/2, - atan (0.5_dp), atan (0.5_dp), MATH_PI/2 ]
    lon = [ ((MATH_PI * real(k,kind=dp))/5, k = 0, 10-1) ]

    do ii = 1, 2
       do jj = 1, 5
          loz = 5*ii - 5 + (jj-1)

          ne = sph2cart (lon(modulo(ii + 2*jj - 2, 10) + 1), lat(ii+1)) / radius
          se = sph2cart (lon(ii+2*jj-2),                     lat(ii)  ) / radius
          sw = sph2cart (lon(modulo(ii + 2*jj - 4, 10) + 1), lat(ii+1)) / radius
          nw = sph2cart (lon(ii+2*jj-2),                     lat(ii+2)) / radius

          call yrotate (nw, cnr(1,2), YANGLE); call yrotate (ne, cnr(2,2), YANGLE)
          call yrotate (sw, cnr(1,1), YANGLE); call yrotate (se, cnr(2,1), YANGLE)

          do j = 1, N_SUB_DOM_PER_DIM
             do i = 1, N_SUB_DOM_PER_DIM
                d_glo = N_SUB_DOM*loz + N_SUB_DOM_PER_DIM*(j-1) + (i-1)

                if (.not. owner(d_glo+1) == rank) cycle

                d = loc_id(d_glo+1)
                call assign_coord (grid(d+1), 1, &
                     get_J0_coord (i,   j,   DOMAIN_LEVEL), &
                     get_J0_coord (i,   j-1, DOMAIN_LEVEL), &
                     get_J0_coord (i-1, j-1, DOMAIN_LEVEL), &
                     get_J0_coord (i-1, j,   DOMAIN_LEVEL))
             end do
          end do
       end do
    end do
  contains
    subroutine  yrotate (c_in, c_out, angle)
      implicit none
      real(dp),    intent(in)  :: angle
      type(Coord), intent(in)  :: c_in
      type(Coord), intent(out) :: c_out

      c_out%x =  c_in%x*cos(angle) - c_in%z*sin(angle)
      c_out%y =  c_in%y
      c_out%z =  c_in%x*sin(angle) + c_in%z*cos(angle)
    end subroutine yrotate

    recursive function get_J0_coord (i, j, l) result(c)
      implicit none
      integer, intent(in) :: i, j, l
      type(Coord)         :: c

      if (l > 0) then
         c = mid_pt (get_J0_coord (i/2, j/2, l-1), get_J0_coord ((i+1)/2, (j+1)/2, l-1))
         return
      else
         c = cnr (i+1,j+1)
         return
      end if
    end function get_J0_coord

  end subroutine init_coordinates

  
  subroutine init_geometry
    implicit none
    integer :: d, i

    do d = 1, size(grid)
       call init (grid(d)%ccentre, grid(d)%node%length * TRIAG)
       do i = 1, grid(d)%node%length * TRIAG
          call init_Coord (grid(d)%ccentre%elts(i), 0.0_dp, 0.0_dp, 0.0_dp)
       end do
       
       call init (grid(d)%midpt, grid(d)%node%length * EDGE)
       do i = 1, grid(d)%node%length * EDGE
          call init_Coord (grid(d)%midpt%elts(i), 0.0_dp, 0.0_dp, 0.0_dp)
       end do

       call init (grid(d)%areas,    grid(d)%node%length        )
       call init (grid(d)%pedlen,   grid(d)%node%length * EDGE )
       call init (grid(d)%len,      grid(d)%node%length * EDGE )
       call init (grid(d)%triarea,  grid(d)%node%length * TRIAG)
       call init (grid(d)%coriolis, grid(d)%node%length * TRIAG)
    end do
    
  end subroutine init_geometry

  
  subroutine precompute_geometry
    implicit none
    integer :: d, k, v

    call apply_onescale2 (ccentre,     ROOT_LEVEL, z_null, -2, 1)
    do d = 1, size(grid)
       call ccentre_penta (grid(d), 1)
    end do
    call apply_onescale2 (midpt,       ROOT_LEVEL, z_null, -1, 2)
    call apply_onescale2 (lengths,     ROOT_LEVEL, z_null, -1, 2)
    call apply_onescale2 (cpt_areas,   ROOT_LEVEL, z_null, -1, 2)
    call apply_onescale  (cpt_triarea, ROOT_LEVEL, z_null, -1, 1)
    call apply_onescale  (coriolis,    ROOT_LEVEL, z_null, -1, 1)
    do d = 1, size(grid)
       call merged_triangle (grid(d), 1)
    end do
    
    do d = 1, size(grid)
       call init (grid(d)%surf_press,   grid(d)%node%length)
       call init (grid(d)%press,        grid(d)%node%length)
       call init (grid(d)%geopot,       grid(d)%node%length)
       call init (grid(d)%u_zonal,      grid(d)%node%length)
       call init (grid(d)%v_merid,      grid(d)%node%length)
       call init (grid(d)%press_lower,  grid(d)%node%length)
       call init (grid(d)%geopot_lower, grid(d)%node%length)
       call init (grid(d)%bernoulli,    grid(d)%node%length)
       call init (grid(d)%ke,           grid(d)%node%length)
       call init (grid(d)%divu,         grid(d)%node%length)
       call init (grid(d)%vort,         grid(d)%node%length * TRIAG)
       call init (grid(d)%qe,           grid(d)%node%length * EDGE)
       
       call init (Laplacian_vector(S_DIVU)%data(d), grid(d)%node%length)
       call init (Laplacian_vector(S_ROTU)%data(d), grid(d)%node%length * EDGE)
       
       do v = scalars(1), scalars(2)
          call init (horiz_flux(v)%data(d),       grid(d)%node%length * EDGE)
          call init (Laplacian_scalar(v)%data(d), grid(d)%node%length)
       end do
       
       call init (topography%data(d), grid(d)%node%length)
       if (sso) then
          do k = 1, 4
             call init (sso_param(k)%data(d), grid(d)%node%length)
          end do
       end if
       
       do k = zmin, zmax
          call init (penal_node(k)%data(d), grid(d)%node%length)
          call init (penal_edge(k)%data(d), grid(d)%node%length * EDGE)
          call init (exner_fun(k)%data(d),  grid(d)%node%length)
          if (k > 0) then
             do v = scalars(1), scalars(2)
                call init (trend(v,k)%data(d), grid(d)%node%length)
             end do
             call init (trend(S_VELO,k)%data(d), grid(d)%node%length * EDGE)
          end if
       end do
       call init (exner_fun(zmax+1)%data(d), grid(d)%node%length)
    end do

    if (vert_diffuse) then
       do d = 1, size(grid)
          call init (Kt(0)%data(d), grid(d)%node%length)
          call init (Kv(0)%data(d), grid(d)%node%length)
          do k = 1, zlevels
             call init (Kt(k)%data(d),  grid(d)%node%length)
             call init (Kv(k)%data(d),  grid(d)%node%length)
             call init (tke(k)%data(d), grid(d)%node%length)
          end do
       end do
    end if
  end subroutine precompute_geometry

  
  subroutine init_connections
    implicit none
    logical, dimension(2) :: pole_assigned
    ! Global id of the first Domain at each pole, which owns it (HALO RULES, rule 7). Indexed as pole_assigned:
    ! 1 = NORTHWEST pole, 2 = SOUTHEAST pole. Domain%pole_master and Domain%pole_owner use c/2-2: 1 = SOUTHEAST, 2 = NORTHWEST.
    integer, dimension(2) :: first_pole_dom
    integer, dimension(2) :: neigh_over_pole
    integer               :: d, d_glo, i, ii, j, jj, loz, ngb_loz, rot, s, split

    pole_assigned = .false.
    first_pole_dom = NONE

    do ii = 1, 2
       do jj = 1, 5
          loz = 5*ii - 5 + (jj-1)
          do i = 1, N_SUB_DOM_PER_DIM
             do j = 1, N_SUB_DOM_PER_DIM
                split = N_SUB_DOM_PER_DIM * (j-1) + (i-1)
                d_glo = N_SUB_DOM * loz + split

                if (.not. owner(d_glo+1) == rank) then ! check if pole master on other rank
                   if (ii-1 == 1 .and. i-1 == 0 .and. j-1 == N_SUB_DOM_PER_DIM - 1) then
                      if (.not. pole_assigned(1)) first_pole_dom(1) = d_glo
                      pole_assigned(1) = .true.
                   end if
                   if (ii-1 == 0 .and. j-1 == 0 .and. i-1 == N_SUB_DOM_PER_DIM - 1) then
                      if (.not. pole_assigned(2)) first_pole_dom(2) = d_glo
                      pole_assigned(2) = .true.
                   end if
                   cycle
                end if

                d = loc_id(d_glo+1)
                grid(d+1)%neigh = NONE

                neigh_over_pole = [ 5*ii - 5 + modulo (jj+1, 5), 5*ii - 5 + modulo (jj - 3, 5) ]

                if (ii-1 == 1 .and. i-1 == 0 .and. j-1 == N_SUB_DOM_PER_DIM - 1) then
                   grid(d+1)%neigh(NORTHWEST) = POLE
                   grid(d+1)%neigh_over_pole = N_SUB_DOM*neigh_over_pole + split

                   if (.not. pole_assigned(1)) then
                      grid(d+1)%pole_master(2) = .true.
                      pole_assigned(1)         = .true.
                      first_pole_dom(1)        = d_glo
                   end if
                   grid(d+1)%pole_owner(2) = first_pole_dom(1) ! the same Domain on every rank: the loop order is global
                else
                   if (ii-1 == 0 .and. j-1 == 0 .and. i-1 == N_SUB_DOM_PER_DIM - 1) then
                      grid(d+1)%neigh(SOUTHEAST) = POLE
                      grid(d+1)%neigh_over_pole = N_SUB_DOM*neigh_over_pole + split
                      if (.not. pole_assigned(2)) then
                         grid(d+1)%pole_master(1) = .true.
                         pole_assigned(2)         = .true.
                         first_pole_dom(2)        = d_glo
                      end if
                      grid(d+1)%pole_owner(1) = first_pole_dom(2)
                   end if
                end if

                call init (grid(d+1)%neigh_pa_over_pole, 2*ROOT_LEVEL+2)

                grid(d+1)%neigh_pa_over_pole%elts(2*ROOT_LEVEL+1:2*ROOT_LEVEL+2) = 1
                grid(d+1)%neigh_rot = 0

                grid(d+1)%neigh(NORTH) = N_SUB_DOM*loz + N_SUB_DOM_PER_DIM * j     + i-1
                grid(d+1)%neigh(EAST)  = N_SUB_DOM*loz + N_SUB_DOM_PER_DIM * (j-1) + i-1 + 1
                grid(d+1)%neigh(SOUTH) = N_SUB_DOM*loz + N_SUB_DOM_PER_DIM * (j-2) + i-1
                grid(d+1)%neigh(WEST)  = N_SUB_DOM*loz + N_SUB_DOM_PER_DIM * (j-1) + i-1 - 1

                if (i < N_SUB_DOM_PER_DIM) then
                   if (j < N_SUB_DOM_PER_DIM) grid(d+1)%neigh(IJPLUS)      = N_SUB_DOM * loz + N_SUB_DOM_PER_DIM * j     + i-1 + 1
                   if (j-1 > 0)               grid(d+1)%neigh(IPLUSJMINUS) = N_SUB_DOM * loz + N_SUB_DOM_PER_DIM * (j-2) + i-1 + 1
                end if

                if (i-1 > 0) then
                   if (j < N_SUB_DOM_PER_DIM) grid(d+1)%neigh(IMINUSJPLUS) = (N_SUB_DOM * loz + N_SUB_DOM_PER_DIM * j+i    -1) - 1
                   if (j-1 > 0)               grid(d+1)%neigh(IJMINUS)     = (N_SUB_DOM * loz + N_SUB_DOM_PER_DIM * (j-2)+i-1) - 1
                end if

                if (j == N_SUB_DOM_PER_DIM) then
                   rot = ii-1
                   ngb_loz = N_SUB_DOM * (5 + modulo(ii + jj - 2, 5))
                   call set_dom_neigh (d, NORTH, ngb_loz, i-1, 0, NORTH, rot)

                   if (i < N_SUB_DOM_PER_DIM) then
                      call set_dom_neigh (d, IJPLUS, ngb_loz, i, 0, NORTH, rot)
                   end if

                   if (i-1 > 0) then
                      call set_dom_neigh (d, IMINUSJPLUS, ngb_loz, i-2, 0, NORTH, rot)
                   end if
                end if

                if (i == N_SUB_DOM_PER_DIM) then
                   rot = 1 - (ii-1)
                   ngb_loz = N_SUB_DOM * (0 + modulo(jj, 5))
                   call set_dom_neigh (d, EAST, ngb_loz, 0, j-1, EAST, rot)

                   if (j < N_SUB_DOM_PER_DIM) call set_dom_neigh (d, IJPLUS,      ngb_loz, 0, j,   EAST, rot)
                   if (j-1 > 0)               call set_dom_neigh (d, IPLUSJMINUS, ngb_loz, 0, j-2, EAST, rot)
                end if

                if (j-1 == 0) then
                   rot = 1 - (ii-1)
                   ngb_loz = N_SUB_DOM * (0 + modulo(ii + jj - 3, 5))

                   call set_dom_neigh (d, SOUTH, ngb_loz, i-1, N_SUB_DOM_PER_DIM-1, SOUTH, rot)

                   if (i < N_SUB_DOM_PER_DIM) call set_dom_neigh (d, IPLUSJMINUS, ngb_loz, i,   N_SUB_DOM_PER_DIM-1, SOUTH, rot)
                   if (i-1 > 0)               call set_dom_neigh (d, IJMINUS,     ngb_loz, i-2, N_SUB_DOM_PER_DIM-1, SOUTH, rot)
                end if

                if (i-1 == 0) then
                   rot = ii-1
                   ngb_loz = N_SUB_DOM * (5 + modulo(jj - 2, 5))

                   call set_dom_neigh(d, WEST, ngb_loz, N_SUB_DOM_PER_DIM-1, j-1, WEST, rot)

                   if (j   < N_SUB_DOM_PER_DIM) call set_dom_neigh (d, IMINUSJPLUS, ngb_loz, N_SUB_DOM_PER_DIM-1, j,   WEST, rot)
                   if (j-1 > 0)                 call set_dom_neigh (d, IJMINUS,     ngb_loz, N_SUB_DOM_PER_DIM-1, j-2, WEST, rot)
                end if
                do s = 1, N_BDRY
                   grid(d+1)%bdry_patch%elts(s+1)%neigh = 1
                end do
             end do
          end do
       end do
    end do
  end subroutine init_connections

  
  subroutine set_penta (d_glo, side)
    implicit none
    integer, intent(in) :: d_glo, side

    if (owner(d_glo+1) == rank) grid(loc_id(d_glo+1)+1)%penta(side) = .true.
  end subroutine set_penta

  
  subroutine assign_coord (dom, p, ne, se, sw, nw)
    ! Assign coordinates on patches at all levels
    implicit none
    type(Domain) :: dom
    integer      :: p
    type(Coord)  :: ne, se, sw, nw

    integer, dimension(N_BDRY+1)   :: offs
    integer, dimension(2,N_BDRY+1) :: dims
    integer                        :: i, j, l, pc_incr, pf_offs
    integer                        :: id_par, idE_par, idNE_par, idN_par
    integer                        :: idE_chd, idNE_chd, idN_chd

    call get_offs_Domain (dom, p, offs, dims)

    dom%node%elts(offs(1)+1) = project_on_sphere (sw)
    
    dom%node%elts(offs(EAST     +1)+1) = project_on_sphere (se)
    dom%node%elts(offs(NORTHEAST+1)+1) = project_on_sphere (ne)
    dom%node%elts(offs(NORTH    +1)+1) = project_on_sphere (nw)

    do l = 1, PATCH_LEVEL
       pc_incr = 2**(PATCH_LEVEL-l+1) ! coarse (parent) index
       pf_offs = pc_incr/2            ! fine (child) index

       do j = 0, PATCH_SIZE-1, pc_incr
          do i = 0, PATCH_SIZE-1, pc_incr
             id_par = idx (i, j, offs, dims)
             
             idE_par  = idx (i+pc_incr, j,          offs, dims)
             idNE_par = idx (i+pc_incr, j+pc_incr, offs, dims)
             idN_par  = idx (i,         j+pc_incr, offs, dims)
             
             idE_chd  = idx (i+pf_offs, j,         offs, dims) 
             idNE_chd = idx (i+pf_offs, j+pf_offs, offs, dims)
             idN_chd  = idx (i,         j+pf_offs, offs, dims)
             
             dom%node%elts(idE_chd+1)  = mid_pt (dom%node%elts(idE_par +1), dom%node%elts(id_par+1))
             dom%node%elts(idNE_chd+1) = mid_pt (dom%node%elts(idNE_par+1), dom%node%elts(id_par+1))
             dom%node%elts(idN_chd+1)  = mid_pt (dom%node%elts(idN_par +1), dom%node%elts(id_par+1))
          end do

          i = PATCH_SIZE
          id_par  = idx (i, j,         offs, dims)
          idN_par = idx (i, j+pc_incr, offs, dims)
          idN_chd = idx (i, j+pf_offs, offs, dims)
          dom%node%elts(idN_chd+1) = mid_pt (dom%node%elts(idN_par+1), dom%node%elts(id_par+1))
       end do

       j = PATCH_SIZE
       do i = 0, PATCH_SIZE-1, pc_incr
          id_par  = idx (i,         j, offs, dims)
          idE_par = idx (i+pc_incr, j, offs, dims) 
          idE_chd = idx (i+pf_offs, j, offs, dims)
          dom%node%elts(idE_chd+1) = mid_pt (dom%node%elts(idE_par+1), dom%node%elts(id_par+1))
       end do
    end do
  end subroutine assign_coord

  
  subroutine cpt_areas (dom, p, i, j, zlev, offs, dims)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    
    integer     :: idNW, idN, idNE, idW, id, idE, idSW, idS, idSE
    type(Areas) :: area

    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    idS  = idx (i,   j-1, offs, dims)
    idNW = idx (i-1, j+1, offs, dims)
    idSE = idx (i+1, j-1, offs, dims)

    call init_Areas ( area, dom%node%elts(id+1), &
         
         [ dom%ccentre%elts(TRIAG*id  +LORT+1), &
            dom%ccentre%elts(TRIAG*id  +UPLT+1), &
            dom%ccentre%elts(TRIAG*idW +LORT+1), &
            dom%ccentre%elts(TRIAG*idSW+UPLT+1), &
            dom%ccentre%elts(TRIAG*idSW+LORT+1), &
            dom%ccentre%elts(TRIAG*idS +UPLT+1) ], &
         
         [ dom%midpt%elts(EDGE*id  +RT+1), &
            dom%midpt%elts(EDGE*id  +DG+1), &
            dom%midpt%elts(EDGE*id  +UP+1), &
            dom%midpt%elts(EDGE*idW +RT+1), &
            dom%midpt%elts(EDGE*idSW+DG+1), &
            dom%midpt%elts(EDGE*idS +UP+1) ] )

    if (j >= PATCH_SIZE + 1) then
       dom%areas%elts(id+1)%part(4:6) = area%part(4:6)
       return
    end if

    if (i >= PATCH_SIZE + 1) then
       dom%areas%elts(id+1)%part(3:5) = area%part(3:5)
       return
    end if

    dom%areas%elts(id+1) = area
  end subroutine cpt_areas

  
  function sub_dom_id (i, j, s, rot) result(val)
    implicit none
    integer, intent(in) :: i, j, s, rot
    integer             :: val
    
    integer, dimension(2) :: ij

    ij = [ i, j ]
    if (rot == 1) then
       ij(modulo (s, 2) + 1) = N_SUB_DOM_PER_DIM - 1 - ij(modulo (s, 2) + 1)
       ij = [ij(2), ij(1)]
    end if

   val = ij(2) * N_SUB_DOM_PER_DIM + ij(1)
 end function sub_dom_id
 

  subroutine ccentre (dom, p, i, j, zlev, offs, dims)
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    
    integer :: id, idE, idN, idNE

    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    dom%ccentre%elts(TRIAG*id+LORT+1) = circumcentre (dom%node%elts(id+1), dom%node%elts(idNE+1), dom%node%elts(idE +1))
    dom%ccentre%elts(TRIAG*id+UPLT+1) = circumcentre (dom%node%elts(id+1), dom%node%elts(idN +1), dom%node%elts(idNE+1))
  end subroutine ccentre
  

  subroutine ccentre_penta (dom, p)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p
    
    integer, dimension(N_BDRY + 1) :: offs
    integer, dimension(2,N_BDRY+1) :: dims
    type(Coord)                    :: pt3
    integer                        :: i, id, idN, idNE, idW, idE, idS, id_mm, id_0m1,id_m10, id_0m2,  id_m20, id_m12, id_m21, j

    call get_offs_Domain (dom, p, offs, dims)

    if (is_penta(dom, p, IJMINUS - 1)) then
       id_mm  = idx (-1, -1, offs, dims)
       id_0m1 = idx ( 0, -1, offs, dims)
       id_m10 = idx (-1,  0, offs, dims)

       dom%ccentre%elts(TRIAG*id_mm+LORT+1) = &
            circumcentre(dom%node%elts(idx(0,0,offs,dims)+1), dom%node%elts(id_0m1+1), dom%node%elts(id_m10+1))

       dom%ccentre%elts(TRIAG*id_mm+UPLT+1) = dom%ccentre%elts(TRIAG*id_mm+LORT+1)

       id_0m2 = idx ( 0, -2, offs, dims)
       id_m20 = idx (-2,  0, offs, dims)

       pt3 = mid_pt (dom%node%elts(id_0m2+1), dom%node%elts(id_m20+1))

       id_m12 = idx (-1, -2, offs, dims)
       id_m21 = idx (-2, -1, offs, dims)

       dom%ccentre%elts(TRIAG*id_m12+LORT+1) = circumcentre (dom%node%elts(id_0m1+1), dom%node%elts(id_0m2+1), pt3)
       dom%ccentre%elts(TRIAG*id_m21+UPLT+1) = circumcentre (pt3, dom%node%elts(id_m20+1), dom%node%elts(id_m10+1))
    end if

    if (is_penta(dom, p, IPLUSJMINUS - 1)) then
       i = PATCH_SIZE
       j = -1

       id   = idx (i,   j,   offs, dims)
       idN  = idx (i,   j+1, offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idW  = idx (i-1, j,   offs, dims)

       dom%ccentre%elts(TRIAG*idW+LORT+1) = circumcentre(dom%node%elts(idW+1), dom%node%elts(idN+1), dom%node%elts(idNE+1))
       dom%ccentre%elts(TRIAG*id +UPLT+1) = dom%ccentre%elts(TRIAG*idW+LORT+1)
    end if
    if (is_penta(dom, p, IMINUSJPLUS - 1)) then
       i = -1
       j = PATCH_SIZE

       id   = idx (i,   j,   offs, dims)
       idE  = idx (i+1, j,   offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idS  = idx (i,   j-1, offs, dims)

       dom%ccentre%elts(TRIAG*idS+UPLT+1) = circumcentre (dom%node%elts(idS+1), dom%node%elts(idNE+1), dom%node%elts(idE+1))
       dom%ccentre%elts(TRIAG*id +LORT+1) = dom%ccentre%elts(TRIAG*idS+UPLT+1)
    end if

    if (is_penta(dom, p, IJPLUS - 1)) then
       i = PATCH_SIZE
       j = PATCH_SIZE

       id  = idx (i,   j,   offs, dims)
       idN = idx (i,   j+1, offs, dims)
       idE = idx (i+1, j,   offs, dims)

       dom%ccentre%elts(TRIAG*id+LORT+1) = circumcentre (dom%node%elts(id+1), dom%node%elts(idN+1), dom%node%elts(idE+1))
       dom%ccentre%elts(TRIAG*id+UPLT+1) = dom%ccentre%elts(TRIAG*id+LORT+1)
    end if
  end subroutine ccentre_penta
  
  
  subroutine midpt (dom, p, i, j, zlev, offs, dims)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
     
    integer :: id, idN, idE, idNE

    id = idx (i, j, offs, dims)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    if (j >= PATCH_SIZE + 1) then
       dom%midpt%elts(EDGE*id+RT+1) = mid_pt (dom%node%elts(idE+1), dom%node%elts(id+1))
       return
    end if

    if (i >= PATCH_SIZE + 1) then
       dom%midpt%elts(EDGE*id+UP+1) = mid_pt (dom%node%elts(idN+1), dom%node%elts(id+1))
       return
    end if

    if (j == -1) then
       if (i == -1 .and. is_penta(dom, p, IJMINUS - 1)) then
          dom%midpt%elts(EDGE*id+DG+1) = dom%ccentre%elts(TRIAG*id+LORT+1)
          return
       else
          if (i == PATCH_SIZE .and. is_penta(dom, p, IPLUSJMINUS - 1)) then
             dom%midpt%elts(EDGE*id+UP+1) = dom%ccentre%elts(TRIAG*id+UPLT+1)
             return
          end if
       end if
    else
       if (j == PATCH_SIZE .and. is_penta(dom, p, IMINUSJPLUS - 1)) then
          if (i == -1) then
             dom%midpt%elts(EDGE*id+RT+1) = dom%ccentre%elts(TRIAG*id+LORT+1)
             return
          end if
       end if
    end if

    dom%midpt%elts(EDGE*id+RT+1) = mid_pt (dom%node%elts(idE +1), dom%node%elts(id+1))
    dom%midpt%elts(EDGE*id+DG+1) = mid_pt (dom%node%elts(idNE+1), dom%node%elts(id+1))
    dom%midpt%elts(EDGE*id+UP+1) = mid_pt (dom%node%elts(idN +1), dom%node%elts(id+1))

    if (j == PATCH_SIZE) then
       if (i == PATCH_SIZE .and. is_penta (dom, p, IJPLUS - 1)) dom%midpt%elts(EDGE*id+DG+1) = dom%ccentre%elts(TRIAG*id+LORT+1)
    end if
  end subroutine midpt
  

  subroutine lengths (dom, p, i, j, zlev, offs, dims)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: p, i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    
    integer :: id, idS, idW, idN, idE, idNE

    id = idx (i, j, offs, dims)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    if (j >= PATCH_SIZE+1) then
       dom%len%elts(EDGE*id+RT+1) = dist (dom%node%elts(id+1), dom%node%elts(idE+1))

       ! Outer edge of the merged triangle of a pentagon at IJPLUS: it joins (PATCH_SIZE,PATCH_SIZE+1) to
       ! (PATCH_SIZE+1,PATCH_SIZE), and its velocity is stored here (post_step1 and post_vort sum the circulation with it)
       if (i == PATCH_SIZE .and. is_penta (dom, p, IJPLUS-1)) &
            dom%len%elts(EDGE*id+RT+1) = dist (dom%node%elts(id+1), dom%node%elts(idx (i+1, j-1, offs, dims)+1))
       return
    end if

    if (i >= PATCH_SIZE+1) then
       dom%len%elts(EDGE*id+UP+1) = dist (dom%node%elts(id+1), dom%node%elts(idN+1))
       return
    end if

    dom%len%elts(EDGE*id+RT+1) = dist (dom%node%elts(id+1),   dom%node%elts(idE+1))
    dom%len%elts(EDGE*id+DG+1) = dist (dom%node%elts(idNE+1), dom%node%elts(id+1))
    dom%len%elts(EDGE*id+UP+1) = dist (dom%node%elts(id+1),   dom%node%elts(idN+1))

    idS  = idx (i,   j-1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)

    dom%pedlen%elts(EDGE*id+RT+1) = dist (dom%ccentre%elts(TRIAG*idS+UPLT+1), dom%ccentre%elts(TRIAG*id +LORT+1))
    dom%pedlen%elts(EDGE*id+DG+1) = dist (dom%ccentre%elts(TRIAG*id +UPLT+1), dom%ccentre%elts(TRIAG*id +LORT+1))
    dom%pedlen%elts(EDGE*id+UP+1) = dist (dom%ccentre%elts(TRIAG*id +UPLT+1), dom%ccentre%elts(TRIAG*idW+LORT+1))

    if (i == -1 .and. j == -1 .and. is_penta (dom, p, IJMINUS-1)) then
       dom%len%elts(EDGE*id+1) = dist (dom%node%elts(idE+1), dom%node%elts(idN+1))
       dom%pedlen%elts(EDGE*id+DG+1) = 0.0_dp
    end if

    if (i == PATCH_SIZE .and. j == PATCH_SIZE .and. is_penta (dom, p, IJPLUS-1)) &
       dom%len%elts(EDGE*id+DG+1) = dist (dom%node%elts(idE+1), dom%node%elts(idN+1))
  end subroutine lengths
  

  subroutine len (dom, p, i, j, zlev, offs, dims)
    implicit none
    type(Domain)                   :: dom
    integer                        :: p, i, j, zlev
    integer, dimension(N_BDRY+1)   :: offs
    integer, dimension(2,N_BDRY+1) :: dims
    
    integer :: id, idE, idN, idNE

    if (i >= PATCH_SIZE+1 .and. j >= PATCH_SIZE+1) return

    id = idx (i, j, offs, dims)
    
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    if (j >= PATCH_SIZE+1) then
       dom%len%elts(EDGE*id+RT+1) = dist (dom%node%elts(id+1), dom%node%elts(idE+1))
       return
    end if

    if (i >= PATCH_SIZE+1) then
       dom%len%elts(EDGE*id+UP+1) = dist (dom%node%elts(id+1), dom%node%elts(idN+1))
       return
    end if
   
    dom%len%elts(EDGE*id+RT+1) = dist (dom%node%elts(id  +1), dom%node%elts(idE+1))
    dom%len%elts(EDGE*id+DG+1) = dist (dom%node%elts(idNE+1), dom%node%elts(id +1))
    dom%len%elts(EDGE*id+UP+1) = dist (dom%node%elts(id  +1), dom%node%elts(idN+1))

    if (i == -1 .and. j == -1 .and. is_penta (dom, p, IJMINUS-1)) &
         dom%len%elts(EDGE*id+1) = dist (dom%node%elts(idE+1), dom%node%elts(idN+1))

    if (i == PATCH_SIZE .and. j == PATCH_SIZE .and. is_penta (dom, p, IJPLUS-1)) &
         dom%len%elts(EDGE*id+DG+1) = dist (dom%node%elts(idE+1), dom%node%elts(idN+1))
  end subroutine len
  

  subroutine pedlen (dom, p, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p, i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idS, idW

    if (i >= PATCH_SIZE+1 .or. j >= PATCH_SIZE+1) return

    id = idx (i, j, offs, dims)

    idS  = idx (i,   j-1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)

    dom%pedlen%elts(EDGE*id+RT+1) = dist (dom%ccentre%elts(TRIAG*idS+UPLT+1), dom%ccentre%elts(TRIAG*id +LORT+1))
    dom%pedlen%elts(EDGE*id+DG+1) = dist (dom%ccentre%elts(TRIAG*id +UPLT+1), dom%ccentre%elts(TRIAG*id +LORT+1))
    dom%pedlen%elts(EDGE*id+UP+1) = dist (dom%ccentre%elts(TRIAG*id +UPLT+1), dom%ccentre%elts(TRIAG*idW+LORT+1))

    if (i == -1 .and. j == -1 .and. is_penta (dom, p, IJMINUS-1)) dom%pedlen%elts(EDGE*id+DG+1) = 0.0_dp
  end subroutine pedlen
  

  subroutine cpt_triarea (dom, i, j, zlev, offs, dims)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    
    integer :: id, idN, idE, idNE

    id = idx (i, j, offs, dims)

    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    
    dom%triarea%elts(TRIAG*id+LORT+1) = &
         dom%areas%elts(id+1)%part(1) + dom%areas%elts(idE +1)%part(3) + dom%areas%elts(idNE+1)%part(5)
    dom%triarea%elts(TRIAG*id+UPLT+1) = &
         dom%areas%elts(id+1)%part(2) + dom%areas%elts(idNE+1)%part(4) + dom%areas%elts(idN +1)%part(6)
  end subroutine cpt_triarea
  

  subroutine coriolis (dom, i, j, zlev, offs, dims)
    implicit none

    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i, j, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
  
    integer :: id, idN, idE, idNE

    id = idx (i, j, offs, dims)
    
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    dom%coriolis%elts(TRIAG*id+LORT+1) = dom%ccentre%elts(TRIAG*id+LORT+1)%z/radius * 2*omega * &
         (dom%areas%elts(id+1)%part(1) + dom%areas%elts(idE+1)%part(3) + dom%areas%elts(idNE+1)%part(5))

    dom%coriolis%elts(TRIAG*id+UPLT+1) = dom%ccentre%elts(TRIAG*id+UPLT+1)%z/radius * 2*omega * &
         (dom%areas%elts(id+1)%part(2) + dom%areas%elts(idNE+1)%part(4) + dom%areas%elts(idN+1)%part(6))
  end subroutine coriolis
  

  subroutine merged_triangle (dom, p)
    ! Areas and Coriolis term of the merged triangle of each pentagon at a corner of patch p.
    !
    ! One of the five triangles around a pentagon lies between the two halo sides that meet at the corner. The regular
    ! (i,j) index stores it as two halves: two triangle slots with the same circumcentre, and between them an edge with
    ! zero dual length (ccentre_penta, midpt). The sums of cpt_areas, cpt_triarea and coriolis over regular neighbours do
    ! not hold there: they miss part of the kites of the two outer nodes, whose common edge is not in the regular index.
    !
    ! Set here, after those three routines:
    !   part of each outer node at its half: its whole kite in the merged triangle
    !   triarea of both halves:              the area of the merged triangle, i.e. the sum of its three kites
    !   coriolis of both halves:             f times that area
    ! The pentagon's own kite is the sum of its two parts there (cpt_areas). post_step1 weighs the mass with the same three
    ! kites, so area, Coriolis term and mass cover the same region and q = f/mu holds for a fluid at rest. Both halves hold
    ! the values of the whole triangle: a sum over triangles must count only one of them.
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p

    integer                        :: id
    integer, dimension(N_BDRY+1)   :: offs
    integer, dimension(2,N_BDRY+1) :: dims

    call get_offs_Domain (dom, p, offs, dims)

    if (is_penta (dom, p, IJMINUS-1)) then
       id = idx (-1, -1, offs, dims)
       call set_merged (idx (0, 0, offs, dims), [4, 5], idx (-1, 0, offs, dims), 6, idx (0, -1, offs, dims), 3, &
            TRIAG*id+LORT, TRIAG*id+UPLT)
    end if

    if (is_penta (dom, p, IPLUSJMINUS-1)) then
       id = idx (PATCH_SIZE-1, -1, offs, dims)
       call set_merged (idx (PATCH_SIZE, 0, offs, dims), [5, 6], id, 1, idx (PATCH_SIZE+1, 0, offs, dims), 4, &
            TRIAG*id+LORT, TRIAG*idx (PATCH_SIZE, -1, offs, dims)+UPLT)
    end if

    if (is_penta (dom, p, IMINUSJPLUS-1)) then
       id = idx (-1, PATCH_SIZE-1, offs, dims)
       call set_merged (idx (0, PATCH_SIZE, offs, dims), [3, 4], id, 2, idx (0, PATCH_SIZE+1, offs, dims), 5, &
            TRIAG*id+UPLT, TRIAG*idx (-1, PATCH_SIZE, offs, dims)+LORT)
    end if

    if (is_penta (dom, p, IJPLUS-1)) then
       id = idx (PATCH_SIZE, PATCH_SIZE, offs, dims)
       call set_merged (id, [1, 2], idx (PATCH_SIZE+1, PATCH_SIZE, offs, dims), 3, idx (PATCH_SIZE, PATCH_SIZE+1, offs, dims), 6, &
            TRIAG*id+LORT, TRIAG*id+UPLT)
    end if
  contains
    subroutine set_merged (id, parts, id_a, part_a, id_b, part_b, half_1, half_2)
      ! Pentagon id with its two parts, outer nodes id_a and id_b with their part, and the two triangle slots
      implicit none
      integer, intent(in) :: half_1, half_2, id, id_a, id_b, part_a, part_b, parts(2)

      type(Coord) :: a, b, centre, mid_ab, pentagon
      real(dp)    :: area, kite_a, kite_b

      pentagon = dom%node%elts(id+1)
      a        = dom%node%elts(id_a+1)
      b        = dom%node%elts(id_b+1)
      centre   = dom%ccentre%elts(half_1+1)
      mid_ab   = mid_pt (a, b)

      kite_a = triarea (a, centre, mid_pt (a, pentagon)) + triarea (a, centre, mid_ab)
      kite_b = triarea (b, centre, mid_pt (b, pentagon)) + triarea (b, centre, mid_ab)
      area   = sum (dom%areas%elts(id+1)%part(parts)) + kite_a + kite_b

      dom%areas%elts(id_a+1)%part(part_a)   = kite_a
      dom%areas%elts(id_b+1)%part(part_b)   = kite_b
      dom%triarea%elts([half_1, half_2]+1)  = area
      dom%coriolis%elts([half_1, half_2]+1) = centre%z/radius * 2*omega * area
    end subroutine set_merged
  end subroutine merged_triangle


  subroutine set_dom_neigh (d, s, ngb_loz, i, j, s1, rot)
    implicit none
    integer, intent(in) :: d, s, ngb_loz, i, j, s1, rot

    call set_neigh_Domain (grid(d+1), s, ngb_loz + sub_dom_id(i, j, s1 - 1, rot), rot)
  end subroutine set_dom_neigh
  

  subroutine set_level (dom, p, i, j, zlev, offs, dims)
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, p, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims)
    
    dom%level%elts(id+1) = dom%patch%elts(p+1)%level
  end subroutine set_level
  

  subroutine check_grid (dom, p, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain),                   intent(inout) :: dom
    integer,                        intent(in)    :: i, j, p, zlev
    integer, dimension(N_BDRY+1),   intent(in)    :: offs
    integer, dimension(2,N_BDRY+1), intent(in)    :: dims
    
    integer :: id, idE, idN, idNE, idS, idW

    id   = idx(i,   j,   offs, dims)
    idN  = idx(i,   j+1, offs, dims)
    idS  = idx(i,   j-1, offs, dims)
    idE  = idx(i+1, j,   offs, dims)
    idW  = idx(i-1, j,   offs, dims)
    idNE = idx(i+1, j+1, offs, dims)

    call check_triag (dom, &
         TRIAG*id + LORT, &
         (/ TRIAG*idE + UPLT, TRIAG*id + UPLT, TRIAG*idS + UPLT /), &
         (/ id, idE, idNE /), &
         (/ EDGE*idE + UP, EDGE*id + DG, EDGE*id + RT /) )
    
    call check_triag (dom, &
         TRIAG*id + UPLT, &
         (/ TRIAG*idN + LORT, TRIAG*idW + LORT, TRIAG*id + LORT /), &
         (/ id, idNE, idN /), &
         (/ EDGE*idN + RT, EDGE*id + UP, EDGE*id + DG /) )
  end subroutine check_grid
  

  subroutine check_triag (dom, id, id_neigh, id_cnr, id_side)
    ! Fix coarse/fine hexagon edge intersections problems

    implicit none
    type(Domain), intent(inout) :: dom
    integer ,     intent(in)    :: id
    integer,      intent(in)    :: id_neigh(3) , id_cnr(3) , id_side(3) 
    
    integer     :: i
    real(dp)    :: shift 
    type(Coord) :: cc_coarse, cc_coarse_neigh, cc_fine, cc_fine_neigh
    type(Coord) :: inters_pt(3) 
    logical     :: degenerate(3) , intersects(3) 

    cc_coarse = dom%ccentre%elts(id+1)
    cc_fine = circumcentre (dom%midpt%elts(id_side(1)+1), dom%midpt%elts(id_side(3)+1), dom%midpt%elts(id_side(2)+1))

    do i = 1, 3
       cc_coarse_neigh = dom%ccentre%elts(id_neigh(i)+1)
       cc_fine_neigh = circumcentre (dom%node%elts(id_cnr(i)+1),         &
                                     dom%midpt%elts(id_side(O2(1,i))+1), &
                                     dom%midpt%elts(id_side(O2(2,i))+1))
       call arc_intersect_test ( &
            cc_coarse, &
            cc_coarse_neigh, &
            cc_fine, &
            cc_fine_neigh, &
            inters_pt(i), &
            intersects(i), &
            degenerate(i) )
    end do 

    ! Shift x-coordinate of the node slightly to avoid coarse/fine hexagon edge intersections
    if (any (intersects) .or. any (degenerate)) then
       shift = 1e-6 * dx_avg(min_level-1)
       dom%node%elts(id_cnr(1)+1)%x = dom%node%elts(id_cnr(1)+1)%x + shift
       
       dom%node%elts(id_cnr(1)+1) = project_on_sphere (dom%node%elts(id_cnr(1)+1)) 
    end if
  end subroutine check_triag

  
end module init_mod

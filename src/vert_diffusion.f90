module vert_diffusion_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Provides backwards Euler and forwards Euler time stepping for vertical diffusion of buoyancy (temp variable) and
  !   velocity for ocean models. Backwards Euler is unconditionally stable and is the default choice.  Uses either a
  !   one-equation model turbulent kinetic energy closure scheme to compute eddy viscosity Kv and eddy diffusivity Kt if
  !   tke_closure = .true. (as in NEMO 10.1.3), or an analytic profile if tke_closure = .false.
  !
  !   Flux boundary conditions at bathymetry and free surface. N^2 of the TKE closure and the vertical diffusion of
  !   buoyancy both act on the total buoyancy, mean plus perturbation (sol_mean + sol). The mean sol_mean(S_TEMP,:) is
  !   time independent: the diffusion of a stratification held there (drake's initial stratification) goes into the
  !   perturbation sol(S_TEMP,:).
  !
  !   Eddy diffusivity and eddy viscosity may be computed either analytically (tke_closure=.false.) or
  !   using a TKE closure model (tke_closure=.true.).
  !
  !   User must supply the following functions in test_case_mod.f90:
  !          bottom_buoy_flux, top_buoy_flux (bottom and top buoyancy fluxes)
  !          wind_flux                       (magnitude of wind stress tau)
  !          bottom_friction                 (bottom friction)
  !
  !   Set tke_closure = .false. and Kt_const = Kv_bottom = 0 to turn off vertical diffusion
  !   but still include wind stress/bottom friction.
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  use kind_mod,   only : dp
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL
  use wavelet_mod, only : split_col ! the split steps' columns
  use shared_mod, only : Coord, EDGE, DG, RT, UP, METRE, N_BDRY, N_VARIABLE, a_0, c_p, dt, eps, grav_accel, level_start, &
       level_end, mode_split, ref_density, tke_closure, NONE, S_MASS, S_TEMP, S_VELO, zlevels, zmax, z_null

  use arch_mod,        only : rank
  use comm_mpi_mod,    only : Halo_Rows, state_rows, update_bdry
  use diagnostics_mod, only : free_surface
  use domain_ops_mod,  only : compute_onescale, compute_onescale_to_patch, compute_owned_onescale_to_patch, computed_node
  use init_mod,        only : bottom_buoy_flux, bottom_friction, tau_mag, top_buoy_flux, wind_flux
  use utils_mod,       only : dz_e, dz_i, interp, interp_e, phi_edge, phi_node, porous_density

  use domain_mod, only : Domain, Float_Field, grid, Kv, Kt, dtemp, dmass, dvelo, mass, temp, velo, mean_m, mean_t, &
       sol, sol_mean, tke, topography, id_edge, idx

  implicit none

  private
  public :: trend_vertical_diffusion, vertical_diffusion
  public :: enhance_diff, patankar, C_e, C_eps, C_l, C_k, C_srf, e_0, e_min, e_min_srf, eps_s, kappa_VK
  public :: Kt_enh, Kt_max, Kt_min, Kt_mol, Kv_max, Kv_min, Kv_mol, rb_0, l_0, l_min, Neps_sq, Nsq_min, z_0, z_mixed
  public :: Q_sr, R_lw, xi_lw, xi_sw, alpha_k

  
  ! Parameters for TKE closure 
  logical :: enhance_diff = .false.              ! enhanced vertical diffusion in unstable regions, Nsq <= Nsq_min 
  logical :: patankar     = .false.              ! ensure positivity of TKE using "Patankar trick" if shear is weak and stratification is strong (T)
                                                 ! or enforce minimum value e_0 of TKE (F) (can produce noisy solutions if velocity is very small)
  real(dp) :: C_e         = 1.0_dp               
  real(dp) :: C_eps       = 7.0e-1_dp            ! factor in Ekman depth equation
  real(dp) :: C_l         = 2.0e5_dp             ! Charnock constant
  real(dp) :: C_k         = 1.0e-1_dp            ! coefficient for eddy viscosity
  real(dp) :: C_srf       = 6.783e1_dp           ! coefficient of surface value for TKE 

  real(dp) :: e_0         = 1.0e-6/sqrt(2.0_dp)  ! bottom boundary condition for TKE: e_min/sqrt(2)
  real(dp) :: e_min       = 1.0e-6_dp            ! minimum TKE 
  real(dp) :: e_min_srf   = 1.0e-4_dp            ! minimum TKE at free surface

  real(dp) :: eps_s       = 1.0e-20_dp           ! background shear
  real(dp) :: kappa_VK    = 4.0e-1_dp            ! von Karman constant

  real(dp) :: Kt_enh      = 1.0_dp               ! enhanced eddy diffusion for Nsq <= Nsq_min
  real(dp) :: Kt_max      = 1.0e-2_dp            ! maximum eddy diffusion
  real(dp) :: Kt_min      = 1.2e-5_dp            ! minimum/initial eddy diffusion 
  real(dp) :: Kt_mol      = 1.0e-7_dp            ! molecular diffusivity of seawater (not used)

  real(dp) :: Kv_max      = 1.0e-2_dp            ! maximum eddy viscosity
  real(dp) :: Kv_min      = 1.2e-4_dp            ! minimum/initial eddy viscosity 
  real(dp) :: Kv_mol      = 1.0e-6_dp            ! molecular viscosity of seawater (not used)

  real(dp) :: z_mixed     =   -200 * METRE       ! lower boundary of mixed layer (used with tke_closure = .false.)
  
  real(dp) :: l_0         = 4.0e-2 * METRE       ! surface buoyancy minimum length scale
  real(dp) :: l_min       = 1.0e-2 * METRE       ! minimum mixing length: Kv_mol/(C_k sqrt(e_min)) 

  real(dp) :: Neps_sq     = 1.0e-20_dp           ! background shear
  real(dp) :: Nsq_min     = -1.0e-12_dp          ! threshold for enhanced diffusion: unstable N^2 (NEMO zdfevd: N^2 <= -1e-12)

  real(dp) :: rb_0        = 4.0e-4_dp            ! bottom friction
  real(dp) :: z_0         = 1.0e-1_dp            ! roughness parameter of free surface

  ! NEMO 2-band solar forcing (5.4) modified for buoyancy
  real(dp) :: Q_sr        = 0.0_dp               ! incoming solar heat flux (set to 171.25 W/m^2 average value to include solar forcing)
  real(dp) :: R_lw        = 0.58_dp              ! fraction of Qsr that in almost non-penetrative (longwave) wavebands
  real(dp) :: xi_lw       = 0.35 * METRE         ! longwave penetration depth 
  real(dp) :: xi_sw       =   23 * METRE         ! shortwave penetration depth (400 nm to 700 nm)
  real(dp) :: alpha_k                            ! thermal expansion coefficient

  ! Squared vertical shear of the edges, cached during the TKE solve pass (edge_shear): sq(l,eid) is
  ! ((u(l+1) - u(l)) / dz(l))^2 at interface l of edge eid, between its end nodes ends(1:2,eid) (from 0, the smaller
  ! first; -1 while not cached). The value depends only on the edge and its two end nodes (interp is symmetric), so
  ! the second column of an edge reuses it. Allocated for one call of vertical_diffusion
  type :: Edge_Shear_Cache
     real(dp), allocatable :: sq(:,:)
     integer,  allocatable :: ends(:,:)
  end type Edge_Shear_Cache
  type(Edge_Shear_Cache), allocatable :: shear_cache(:)

  
  interface
     
   subroutine dgtsv(n, nrhs, dl, d, du, b, ldb, info)
      use kind_mod, only : dp
      implicit none

      integer, intent(in)    :: n
      integer, intent(in)    :: nrhs
      integer, intent(in)    :: ldb

      real(dp), intent(inout) :: dl(*)
      real(dp), intent(inout) :: d(*)
      real(dp), intent(inout) :: du(*)
      real(dp), intent(inout) :: b(ldb,*)

      integer, intent(out) :: info
    end subroutine dgtsv
    
end interface


contains

  
  subroutine vertical_diffusion
    ! Backwards Euler split step for vertical diffusion
    use adapt_mod
    use time_integr_mod
    
    implicit none
    integer :: d, l

    alpha_k = a_0 / ref_density

    ! The velocity columns use the layer thicknesses at both ends of each edge (dz_e), which are halo copies along
    ! Domain boundaries: make the halos current (the dynamics step leaves them stale)
    call update_bdry (sol, NONE, 982, rows=state_rows (Halo_Rows (1, 2), Halo_Rows (1, 1)))

    ! Compute eddy diffusivity and eddy viscosity at nodes and layer interfaces at the computed nodes (mask >= TRSK,
    ! domain_ops_mod COMPUTED NODES). Kv and Kt are recomputed at every call from tke and the state (init_diffuse), so no
    ! value is carried from step to step; the vertical diffusion below reads them in the columns split_col flags and at
    ! the far ends of the edges those columns own. tke itself changes only where a split step computes (split_col:
    ! split_scalar_end keeps the increments of those columns)
    ! turbulent_diffusion also runs at the halo nodes of the (0,1) range and reads tke there: make its halos current
    ! (inverse_scalar_transform_1 leaves them stale)
    if (tke_closure) then
       call update_bdry (tke, NONE, 983, rows=Halo_Rows (1, 2))
       ! The shear production of a column reads Kv at the far ends of its six edges (NEMO zdf_sh2): first Kv from the
       ! current tke. The TKE solve below runs over the (0,1) range, so the far ends lie in the (-1,2) range: Kv is
       ! computed there in place, from the tke and sol halos just made current, instead of an exchange (halo
       ! values computed from the owner's inputs are the owner's values; the node coordinates are exchanged copies,
       ! HALO RULES 7). Kv is marked stale: its halos hold these values, not an exchange's
       do l = level_end, level_start, -1
          call compute_onescale (tke_viscosity, l, z_null, -1, 2)
       end do
       Kv%bdry_uptodate = .false.
       allocate (shear_cache(size(grid)))
       do d = 1, size(grid)
          allocate (shear_cache(d)%sq(1:zlevels-1, size(sol(S_VELO,1)%data(d)%elts)))
          allocate (shear_cache(d)%ends(2, size(sol(S_VELO,1)%data(d)%elts)))
          shear_cache(d)%ends = -1
       end do
    end if

    ! The TKE solve of each column writes tke and Kt from the new tke. It reads the Kv of the neighbouring columns, so
    ! the new Kv follows in a second pass (tke_viscosity), once every column is solved
    do l = level_end, level_start, -1
       call compute_onescale (turbulent_diffusion, l, z_null, 0, 1)
    end do
    if (tke_closure) then
       deallocate (shear_cache)
       do l = level_end, level_start, -1
          call compute_onescale (tke_viscosity, l, z_null, 0, 1)
       end do
    end if
    Kv%bdry_uptodate = .false.
    Kt%bdry_uptodate = .false.
    if (tke_closure) tke%bdry_uptodate = .false.

    ! The velocity of an edge diffuses with the mean of Kv at its two end nodes, and the far end may be a halo node:
    ! exchange the interfaces the velocity solve reads, so that every halo slot holds its owner's Kv
    call update_bdry (Kv(1:zlevels-1), NONE, 984, rows=Halo_Rows (1, 1))

    ! Apply vertical diffusion to each vertical column
    do l = level_end, level_start, -1
       call compute_onescale (backwards_euler_temp, l, z_null, 0, 1)
       call compute_onescale (backwards_euler_velo, l, z_null, 0, 0)
    end do
    sol%bdry_uptodate = .false.
  end subroutine vertical_diffusion
  

  subroutine turbulent_diffusion (dom, i, j, z_null, offs, dims)
    ! Backwards Euler step for TKE closure equation (or analytic)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, z_null
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                          :: d, id, info, l
    real(dp)                         :: diag_b, diag_t, eta, tau, turb, z
    real(dp), dimension(0:zlevels)   :: e, Kt_c, l_eps, l_k, Nsq, P_sh, sh2
    real(dp), dimension(1:zlevels)   :: dz
    real(dp), dimension(1:zlevels-1) :: dzl, diag, rhs, S1, S2
    real(dp), dimension(1:zlevels-2) :: diag_l, diag_u
    type(Coord)                      :: p

    id = idx (i, j, offs, dims) + 1
    d = dom%id + 1
    p = dom%node%elts(id)

    if (tke_closure) then ! TKE model for eddy diffusivity and eddy viscosity
       call init_diffuse

       ! RHS terms
       do l = 1, zlevels-1
          if (e(l) < eps (1.0_dp)) then
             turb = 0.0_dp
          else
             turb = C_eps * sqrt (e(l)) / l_eps(l)
          end if

          S1(l) = P_sh(l) - Kt_c(l) * Nsq(l)
          if (patankar .and. S1(l) <= 0.0_dp) then ! Patankar "trick"
             S1(l) = P_sh(l)
             S2(l) = - turb - Kt_c(l) * Nsq(l) / e(l)
          else
             S2(l) = - turb 
          end if
       end do

       ! Dirichlet boundary conditions at the bottom (interface 0) and the free surface (interface zlevels), at the new
       ! time level: they enter the first and last rows of the system (couplings diag_b, diag_t)
       e(0)       = e_0
       e(zlevels) = max (C_srf * tau / ref_density, e_min_srf)

       ! Tridiagonal matrix and rhs entries for linear system (one row per interior interface 1 .. zlevels-1)
       if (zlevels == 2) then ! a single interior interface: one row, coupled to both boundary values
          l = 1
          diag_b  = - coeff (dz(l),   interp (Kv(l)%data(d)%elts(id), Kv(l-1)%data(d)%elts(id)))      ! coupling to e(0)
          diag_t  = - coeff (dz(l+1), interp (Kv(l)%data(d)%elts(id), Kv(l+1)%data(d)%elts(id)))      ! coupling to e(2)
          diag(l) = 1.0_dp - diag_b - diag_t - dt * S2(l)
          rhs(l)  = e(l) + dt * S1(l) - diag_b * e(0) - diag_t * e(zlevels)
       else
          l = 1
          diag_b    = - coeff (dz(l),   interp (Kv(l)%data(d)%elts(id), Kv(l-1)%data(d)%elts(id)))      ! coupling to e(0)
          diag_u(l) = - coeff (dz(l+1), interp (Kv(l)%data(d)%elts(id), Kv(l+1)%data(d)%elts(id)))      ! super-diagonal
          diag(l)   = 1.0_dp - diag_u(l) - diag_b - dt * S2(l)
          rhs(l)    = e(l) + dt * S1(l) - diag_b * e(0)

          do l = 2, zlevels-2
             diag_u(l)   = - coeff (dz(l+1), interp (Kv(l)%data(d)%elts(id), Kv(l+1)%data(d)%elts(id))) ! super-diagonal
             diag_l(l-1) = - coeff (dz(l),   interp (Kv(l)%data(d)%elts(id), Kv(l-1)%data(d)%elts(id))) ! sub-diagonal
             diag(l)     = 1.0_dp - (diag_u(l) + diag_l(l-1)) - dt * S2(l)
             rhs(l)      = e(l) + dt * S1(l)
          end do

          l = zlevels-1
          diag_l(l-1) = - coeff (dz(l), interp (Kv(l)%data(d)%elts(id), Kv(l-1)%data(d)%elts(id)))      ! sub-diagonal
          diag_t      = - coeff (dz(l+1), interp (Kv(l)%data(d)%elts(id), Kv(l+1)%data(d)%elts(id)))    ! coupling to e(zlevels)
          diag(l)     = 1.0_dp - diag_l(l-1) - diag_t - dt * S2(l)
          rhs(l)      = e(l) + dt * S1(l) - diag_t * e(zlevels)
       end if

       ! Solve tridiagonal linear system
       call dgtsv (zlevels-1, 1, diag_l, diag, diag_u, rhs, zlevels-1, info)
       if (info /= 0) write (6,'(a,i2)') "Warning: dgtsv failed in TKE computation with info = ", info

       ! Backwards Euler step (e(0) and e(zlevels) hold the boundary values set above)
       do l = 1, zlevels-1
          e(l) = rhs(l)
          if (.not. patankar) e(l) = max (rhs(l), e_min)               ! ensure TKE is non-negative
       end do

       ! New tke, and Kt from it (the new Kv follows in tke_viscosity, once every column is solved)
       do l = 1, zlevels
          e(l) = max (e(l), e_min)
          tke(l)%data(d)%elts(id) = e(l)
       end do
       call l_scales (dz, Nsq, tau, e, l_eps, l_k)
       do l = 0, zlevels
          Kt(l)%data(d)%elts(id) = Kt_tke (C_k * l_k(l) * sqrt (e(l)), Richardson (Nsq(l), sh2(l)))
          ! Enhanced diffusion of buoyancy where the column is unstable, after the closure (NEMO zdfevd): the buoyancy
          ! sink of the TKE equation (Kt_c above) takes the closure's Kt
          if (enhance_diff .and. Nsq(l) <= Nsq_min) Kt(l)%data(d)%elts(id) = Kt_enh
       end do
    else ! analytic eddy diffusivity and eddy viscosity
       if (mode_split) then
          eta = sol(S_MASS,zlevels+1)%data(d)%elts(id) / phi_node (d, id, zlevels) ! the stored value is phi eta
       else
          eta = free_surface (dom, i, j, z_null, offs, dims, sol(:,1:))
       end if
       z = topography%data(d)%elts(id)

       Kt(0)%data(d)%elts(id) = Kt_analytic (z, eta)
       Kv(0)%data(d)%elts(id) = Kv_analytic (z, eta)
       do l = 1, zlevels
          z = z + dz_i (dom, i, j, l, offs, dims, sol(:,1:))
          Kt(l)%data(d)%elts(id) = Kt_analytic (z, eta)
          Kv(l)%data(d)%elts(id) = Kv_analytic (z, eta)
       end do
    end if
    
  contains
    
    subroutine init_diffuse
      ! Initializations: layer thicknesses, N^2, tke, length scales, the squared shear and the shear production
      ! Kv |du_h/dz|^2 at the interfaces from the edges (edge_shear, with Kv as tke_viscosity left it), and Kt for the
      ! buoyancy sink of the TKE equation

      implicit none

      integer  :: k, l

      do k = 1, zlevels
         dz(k) = dz_i (dom, i, j, k, offs, dims, sol(:,1:))
      end do

      do l = 1, zlevels-1
         dzl(l) = interp (dz(l), dz(l+1))
      end do

      Nsq = N_sq (dom, i, j, offs, dims, dz)

      e(0) = e_0
      do l = 1, zlevels
         e(l) = max (tke(l)%data(d)%elts(id), e_min)
      end do

      tau = tau_mag (p)
      call l_scales (dz, Nsq, tau, e, l_eps, l_k)

      call edge_shear (dom, i, j, offs, dims, dz, sh2, P_sh)

      do l = 1, zlevels-1
         Kt_c(l) = Kt_tke (C_k * l_k(l) * sqrt (e(l)), Richardson (Nsq(l), sh2(l)))
      end do
    end subroutine init_diffuse

    

    function coeff (dz, Kv) result(val)
      ! Computes entries of vertical Laplacian matrix
      
      implicit none
      
      real(dp), intent(in) :: dz  ! layer depth
      real(dp), intent(in) :: Kv  ! eddy diffusivity
      real(dp)             :: val

      val = dt * C_e * Kv / (dzl(l) * dz)
    end function coeff
  end subroutine turbulent_diffusion


  subroutine tke_viscosity (dom, i, j, z_null, offs, dims)
    ! Eddy viscosity Kv at the interfaces of node (i,j) from its stored tke and the state (as the TKE solve computes it)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, z_null
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                        :: d, id, k, l
    real(dp), dimension(0:zlevels) :: e, l_eps, l_k, Nsq
    real(dp), dimension(1:zlevels) :: dz

    id = idx (i, j, offs, dims) + 1
    d = dom%id + 1

    do k = 1, zlevels
       dz(k) = dz_i (dom, i, j, k, offs, dims, sol(:,1:))
    end do
    Nsq = N_sq (dom, i, j, offs, dims, dz)
    e(0) = e_0
    do l = 1, zlevels
       e(l) = max (tke(l)%data(d)%elts(id), e_min)
    end do
    call l_scales (dz, Nsq, tau_mag (dom%node%elts(id)), e, l_eps, l_k)

    do l = 0, zlevels
       Kv(l)%data(d)%elts(id) = Kv_tke (e(l), l_k(l), Nsq(l))
    end do
  end subroutine tke_viscosity


  subroutine edge_shear (dom, i, j, offs, dims, dz, sh2, P_sh)
    ! Squared vertical shear sh2 and shear production P_sh at the interfaces 0..zlevels of node (i,j), from the normal
    ! velocities of its six edges weighted as the TRiSK kinetic energy (sum_e len_e pedlen_e u_e^2/(4 A) = |u_h|^2/2):
    ! sh2 = sum_e w_e (du_e/dz)^2 with w_e = len_e pedlen_e/(2 A), the vector shear |du_h/dz|^2 on the C-grid, and
    ! P_sh = sum_e w_e Kv_e (du_e/dz)^2 with Kv_e the edge Kv of the velocity solve (mean of the two end nodes, the
    ! node's own where the far end is not computed): the shear production avm |du_h/dz|^2 of NEMO zdf_sh2, which
    ! averages avm (du/dz)^2 over the faces of the cell. dz: the layer thicknesses of node (i,j). Zero at the bottom
    ! and at the free surface. The squared shear of an edge is computed once, by the first of its two end columns, and
    ! cached (shear_cache)
    implicit none

    type(Domain), intent(in)  :: dom
    integer,      intent(in)  :: i, j
    integer,      intent(in)  :: offs(N_BDRY+1)
    integer,      intent(in)  :: dims(2,N_BDRY+1)
    real(dp),     intent(in)  :: dz(1:zlevels)
    real(dp),     intent(out) :: sh2(0:zlevels), P_sh(0:zlevels)

    integer  :: d, e, eid, id, k, l, n1, n2
    integer  :: idf(6), ifar(6), jfar(6)
    logical  :: far_computed
    real(dp) :: Kv_e, w
    real(dp) :: dze(1:zlevels), u(1:zlevels)

    d  = dom%id + 1
    id = idx (i, j, offs, dims)

    ! The six edges: RT, DG, UP of node id (far ends E, NE, N) and those of W, SW, S that end at node id
    ifar = [i+1, i+1, i, i-1, i-1, i  ]
    jfar = [j,   j+1, j+1, j, j-1, j-1]
    do e = 1, 6
       idf(e) = idx (ifar(e), jfar(e), offs, dims)
    end do

    sh2  = 0.0_dp
    P_sh = 0.0_dp
    do e = 1, 6
       select case (e)
       case (1); eid = EDGE*id     + RT + 1
       case (2); eid = EDGE*id     + DG + 1
       case (3); eid = EDGE*id     + UP + 1
       case (4); eid = EDGE*idf(4) + RT + 1
       case (5); eid = EDGE*idf(5) + DG + 1
       case (6); eid = EDGE*idf(6) + UP + 1
       end select
       w = dom%len%elts(eid) * dom%pedlen%elts(eid) * dom%areas%elts(id+1)%hex_inv / 2
       n1 = min (id, idf(e))
       n2 = max (id, idf(e))
       if (shear_cache(d)%ends(1,eid) /= n1 .or. shear_cache(d)%ends(2,eid) /= n2) then
          do k = 1, zlevels
             dze(k) = interp (dz(k), dz_i (dom, ifar(e), jfar(e), k, offs, dims, sol(:,1:)))
             u(k)   = sol(S_VELO,k)%data(d)%elts(eid)
          end do
          do l = 1, zlevels-1
             shear_cache(d)%sq(l,eid) = ((u(l+1) - u(l)) / interp (dze(l), dze(l+1)))**2
          end do
          shear_cache(d)%ends(:,eid) = [n1, n2]
       end if
       far_computed = computed_node (dom, idf(e))
       do l = 1, zlevels-1
          if (far_computed) then
             Kv_e = interp (Kv(l)%data(d)%elts(id+1), Kv(l)%data(d)%elts(idf(e)+1))
          else
             Kv_e = Kv(l)%data(d)%elts(id+1)
          end if
          sh2(l)  = sh2(l)  + w * shear_cache(d)%sq(l,eid)
          P_sh(l) = P_sh(l) + w * Kv_e * shear_cache(d)%sq(l,eid)
       end do
    end do
  end subroutine edge_shear
  

  subroutine backwards_euler_temp (dom, i, j, z_null, offs, dims)
    ! Backwards Euler step for buoyancy
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, z_null
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                          :: d, id, info, k, l
    real(dp)                         :: eta, rho_dz

    real(dp), dimension(0:zlevels)   :: z
    real(dp), dimension(1:zlevels)   :: b, diag, dz, rhs
    real(dp), dimension(1:zlevels-1) :: diag_l, diag_u, dzl

    id = idx (i, j, offs, dims) + 1
    d = dom%id + 1

    ! A split step: computed in the columns split_col flags (split_step_end keeps their increments only)
    if (.not. split_col (dom, i, j, offs, dims)) return

    if (mode_split) then
       eta = sol(S_MASS,zlevels+1)%data(d)%elts(id) / phi_node (d, id, zlevels) ! the stored value is phi eta
    else
       eta = free_surface (dom, i, j, z_null, offs, dims, sol(:,1:))
    end if

    ! Layer thicknesses and interface positions
    z(0) = topography%data(d)%elts(id)
    do k = 1, zlevels
       dz(k) = dz_i (dom, i, j, k, offs, dims, sol(:,1:))
       z(k) = z(k-1) + dz(k)
    end do

    do l = 1, zlevels-1
       dzl(l) = interp (dz(l), dz(l+1))
    end do

    ! Total buoyancy (mean + perturbation), as in N_sq: the closure mixes the total
    do k = 1, zlevels
       b(k) = (sol_mean(S_TEMP,k)%data(d)%elts(id) + sol(S_TEMP,k)%data(d)%elts(id)) &
            / (sol_mean(S_MASS,k)%data(d)%elts(id) + sol(S_MASS,k)%data(d)%elts(id))
    end do

    ! Backwards Euler for the increment db of the total buoyancy: (I - dt L) db = dt L b + dt (fluxes), with L the
    ! vertical Laplacian of Kt (flux boundary conditions). This is (I - dt L) b_new = b + dt (fluxes) solved for
    ! db = b_new - b, so that the mean stratification never enters in a difference with the much smaller perturbation

    ! Bottom layer: it absorbs all the solar radiation that reaches it, as in NEMO (traqsr) and ROMS, so that a column
    ! absorbs Q_sr exactly
    k = 1
    diag_u(k) = - coeff (1) ! super-diagonal
    diag(k)   = 1.0_dp - diag_u(k)
    rhs(k)    = coeff (1) * (b(k+1) - b(k)) &
         + dt * ( - bottom_buoy_flux (dom, i, j, z_null, offs, dims) &
         + irradiance (eta - z(k)) * alpha_k / (ref_density * c_p)) / dz(k)

    do k = 2, zlevels-1
       diag_u(k)   = - coeff ( 1) ! super-diagonal
       diag_l(k-1) = - coeff (-1) ! sub-diagonal
       diag(k)     = 1.0_dp - (diag_u(k) + diag_l(k-1))
       rhs(k)      = coeff (1) * (b(k+1) - b(k)) - coeff (-1) * (b(k) - b(k-1)) + dt * solar_flux () / dz(k)
    end do

    ! Top layer
    k = zlevels
    diag_l(k-1) = - coeff (-1) ! sub-diagonal
    diag(k)     = 1.0_dp - diag_l(k-1) ! the top layer's own coupling (was diag_u(k-1), the layer below's: not conservative)
    rhs(k)      = - coeff (-1) * (b(k) - b(k-1)) &
         + dt * (top_buoy_flux (dom, i, j, z_null, offs, dims) &
         + (Q_sr - irradiance (eta - z(k-1))) * alpha_k / (ref_density * c_p)) / dz(k) ! solar flux absorbed in the top layer

    ! Solve tridiagonal linear system for db
    call dgtsv (zlevels, 1, diag_l, diag, diag_u, rhs, zlevels, info)
    if (info /= 0) write (6,'(a,i2)') "Warning: dgtsv failed in vertical diffusion of buoyancy, info = ", info

    ! The mean sol_mean(S_TEMP,:) is time independent: the perturbation takes the whole increment (mass is not diffused)
    do k = 1, zlevels
       rho_dz = sol_mean(S_MASS,k)%data(d)%elts(id) + sol(S_MASS,k)%data(d)%elts(id)
       sol(S_TEMP,k)%data(d)%elts(id) = sol(S_TEMP,k)%data(d)%elts(id) + rho_dz * rhs(k)
    end do
    
  contains
    
    function coeff (l) result(val)
      ! Coefficient at interface above (l = 1) or below (l = -1) vertical level k for vertical Laplacian matrix
      implicit none
      integer, intent(in) :: l
      real(dp)            :: val
      
      integer :: kk

      kk = k + min (0,l)
      
      val = dt * Kt(kk)%data(d)%elts(id) / (dzl(kk) * dz(k))
    end function coeff

    function solar_flux () result(val)
      ! Net solar flux in layer 1 < k < zlevels from NEMO modified for buoyancy
      
      implicit none
      
      real(dp) :: val
      
      val = (irradiance (eta-z(k)) - irradiance (eta-z(k-1))) * alpha_k / (ref_density * c_p)
    end function solar_flux
  end subroutine backwards_euler_temp
  

  function irradiance (depth) result(val)
    ! Downward irradiance
    
    implicit none
    
    real(dp), intent(in) :: depth ! depth below free surface
    real(dp)             :: val

    val = Q_sr * (R_lw * exp (-depth/xi_lw) + (1.0_dp - R_lw) * exp (-depth/xi_sw))
  end function irradiance
  

  subroutine backwards_euler_velo (dom, i, j, z_null, offs, dims)
    ! Backwards Euler step for velocity variable
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, z_null
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer                                 :: d, e, id, idE, idN, idNE, info, k, l
    real(dp), dimension(1:EDGE,1:zlevels)   :: diag, dz, rhs
    real(dp), dimension(1:EDGE,1:zlevels-1) :: diag_l, diag_u, dzl
    real(dp), dimension(1:zlevels)          :: dd, r
    real(dp), dimension(1:zlevels-1)        :: dl, du

    d = dom%id + 1
    id = idx (i, j, offs, dims)

    ! A split step: computed at the edges of the nodes split_col flags (the edges a node owns, as du_source)
    if (.not. split_col (dom, i, j, offs, dims)) return

    ! Far end nodes of the edges RT, DG, UP that node id owns
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    ! Layer thicknesses
    do k = 1, zlevels
       dz(:,k) = dz_e (dom, i, j, k, offs, dims, sol(:,1:))
    end do

    do l = 1, zlevels-1
       dzl(:,l) = interp_e (dz(:,l), dz(:,l+1))
    end do

    ! Bottom layer
    k = 1
    diag_u(:,k) = - coeff (1) ! super-diagonal
    diag(:,k)   = 1.0_dp - diag_u(:,k) + dt * phi_edge (d, id, 1) * bottom_friction / dz(:,k)
    rhs(:,k)    = sol(S_VELO,k)%data(d)%elts(id_edge(id)) 

    do k = 2, zlevels-1
       diag_u(:,k)   = - coeff ( 1) ! super-diagonal
       diag_l(:,k-1) = - coeff (-1) ! sub-diagonal
       diag(:,k)     = 1.0_dp - (diag_u(:,k) + diag_l(:,k-1))
       rhs(:,k)      = sol(S_VELO,k)%data(d)%elts(id_edge(id))
    end do

    ! Top layer
    k = zlevels
    diag_l(:,k-1) = - coeff (-1) ! sub-diagonal
    diag(:,k)     = 1.0_dp - diag_l(:,k-1)
    rhs(:,k) = sol(S_VELO,k)%data(d)%elts(id_edge(id)) + dt * wind_flux (dom, i, j, zlevels, offs, dims) / dz(:,k)

    ! Solve tridiagonal linear system
    do e = 1, EDGE
       dl = diag_l(e,:); dd = diag(e,:); du = diag_u(e,:); r = rhs(e,:)
       call dgtsv (zlevels, 1, dl, dd, du, r, zlevels, info)
       if (info /= 0 .and. rank == 0) write (6,'(a,i2)') "Warning: dgtsv failed in vertical diffusion of velocity, info = ", info
       do k = 1, zlevels
          sol(S_VELO,k)%data(d)%elts(EDGE*id+e) = r(k)
       end do
    end do
    
  contains
    
    function coeff (l) result(val)
      ! Computes coefficient above (l = 1) or below (l = -1) for vertical Laplacian matrix
      
      implicit none
      
      integer, intent(in) :: l
      real(dp)            :: val(EDGE)

      integer :: kk

      kk = k + min (0, l)

      val = dt * Kv_edge (kk) / (dzl(:,kk) * dz(:,k))
    end function coeff

    function Kv_edge (kk) result(val)
      ! Eddy viscosity at interface kk of the edges RT, DG, UP: mean of the values at the edge's two end nodes. Kv is
      ! computed at the computed nodes only (mask >= TRSK): where the far end is not one (an edge of a TRSK-only column
      ! at the rim of the adaptive zone), the edge takes the value of its owner node
      implicit none
      integer, intent(in) :: kk
      real(dp)            :: val(EDGE)

      val(RT+1) = Kv_mean (kk, idE)
      val(DG+1) = Kv_mean (kk, idNE)
      val(UP+1) = Kv_mean (kk, idN)
    end function Kv_edge

    real(dp) function Kv_mean (kk, id_far)
      ! Mean of Kv at interface kk of node id and its neighbour id_far, or Kv at id if id_far is not computed
      implicit none
      integer, intent(in) :: kk, id_far

      if (computed_node (dom, id_far)) then
         Kv_mean = interp (Kv(kk)%data(d)%elts(id+1), Kv(kk)%data(d)%elts(id_far+1))
      else
         Kv_mean = Kv(kk)%data(d)%elts(id+1)
      end if
    end function Kv_mean
    
  end subroutine backwards_euler_velo
  

  function N_sq (dom, i, j, offs, dims, dz) result(val)
    ! Brunt-Vaisala frequency squared N^2 = -g drho/dz / rho0 at the interfaces 0..zlevels of node (i,j) from the total
    ! buoyancy (mean + perturbation); at the bottom and the free surface the value of the nearest interior interface
    implicit none

    type(Domain), intent(in) :: dom
    integer,      intent(in) :: i, j
    integer,      intent(in) :: offs(N_BDRY+1)
    integer,      intent(in) :: dims(2,N_BDRY+1)
    real(dp),     intent(in) :: dz(1:zlevels)
    real(dp)                 :: val(0:zlevels)

    integer  :: d, id, k, l
    real(dp) :: b(1:zlevels)

    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    do k = 1, zlevels
       b(k) = (sol_mean(S_TEMP,k)%data(d)%elts(id) + sol(S_TEMP,k)%data(d)%elts(id)) &
            / (sol_mean(S_MASS,k)%data(d)%elts(id) + sol(S_MASS,k)%data(d)%elts(id))
    end do

    do l = 1, zlevels-1
       val(l) = grav_accel * (b(l+1) - b(l)) / interp (dz(l), dz(l+1)) ! - g drho/dz / rho0
    end do
    val(0)       = val(1)
    val(zlevels) = val(zlevels-1)
  end function N_sq

  
  function Richardson (Nsq, dudzsq) result(val)
    ! Richardson number at interface  0 <= l <= zlevels
    
    implicit none
    
    real(dp), intent(in) :: Nsq, dudzsq
    real(dp)             :: val

   val= Nsq / (dudzsq + eps_s)
  end function Richardson

  
  function Prandtl (Ri) result(val)
    ! Computes Prandtl number given Richardson number
    
    implicit none
    
    real(dp), intent(in) :: Ri
    real(dp)             :: val

    real(dp) :: Ri_c ! critical Richardson number

    Ri_c = 2 / (2.0_dp + C_eps/C_k) 

    ! NEMO
    if (Ri < 0.2e0_dp) then
       val = 1.0_dp
    elseif (Ri >= 0.2_dp .and. Ri <= 2_dp) then
       val = 5 * Ri
    else
       val = 10.0_dp
    end if
!!$    val = max (0.1e0_dp, Ri_c / max (Ri_c, Ri)) ! CROCO
  end function Prandtl
  

  subroutine l_scales (dz, Nsq, tau, tke, l_eps, l_k)
    ! Computes length scales l_eps and l_m at interfaces 0:zlevels for TKE closure for a single vertical column
    
    implicit none
    
    real(dp),                       intent (in)  :: tau   ! wind stress
    real(dp), dimension(1:zlevels), intent (in)  :: dz    ! layer thicknesses
    real(dp), dimension(0:zlevels), intent (in)  :: Nsq   ! Brunt-Vaisala frequency
    real(dp), dimension(0:zlevels), intent (in)  :: tke   ! turbulent kinetic energy
    real(dp), dimension(0:zlevels), intent (out) :: l_k   ! dissipation length scale (velocity)
    real(dp), dimension(0:zlevels), intent (out) :: l_eps ! mixing length scale (buoyancy)

    integer  :: l
    real(dp) :: l_dwn(0:zlevels), l_up(0:zlevels)

    ! First order approximation for mixing length
    do l = 0, zlevels
       l_dwn(l) = sqrt (2 * tke(l) / max (Nsq(l), Neps_sq))
    end do
    l_up = l_dwn

    ! Upwards integration from bottom
    l_dwn(0) = l_0
    do l = 1, zlevels
       l_dwn(l) = min (l_dwn(l), l_dwn(l-1) + dz(l))
    end do

    ! Downward integration from surface
    l_up(zlevels) = max (l_0, kappa_VK * C_l / (ref_density * grav_accel) * tau)
    do l = zlevels-1, 0, -1
       l_up(l) = min (l_up(l), l_up(l+1) + dz(l+1)) 
    end do

    ! Returned mixing length scales
    l_eps = max (l_min, sqrt (l_up * l_dwn)) 
    l_k   = max (l_min, min  (l_up,  l_dwn))
  end subroutine l_scales

  
  function Kt_tke (Kv, Ri) result(val)
    ! TKE closure eddy diffusivity

    implicit none

    real(dp), intent(in) :: Kv  ! eddy viscosity C_k l_k sqrt(e) before its floor Kv_min
    real(dp), intent(in) :: Ri  ! Richardson number
    real(dp)             :: val

    ! As NEMO tke_avn: the floor Kt_min applies before and after the Prandtl number, to C_k l_k sqrt(e) and not to the
    ! eddy viscosity, whose floor Kv_min is ten times larger
    val = min (Kt_max, max (max (Kv, Kt_min) / Prandtl (Ri), Kt_min))
  end function Kt_tke
  

  function Kv_tke (e, l_k, Nsq) result(val)
    ! TKE closure eddy viscosity
    implicit none
    real(dp), intent(in) :: e   ! tke
    real(dp), intent(in) :: l_k ! mixing length for eddy viscosity dissipation
    real(dp), intent(in) :: Nsq ! Brunt-Vaisala frequency squared
    real(dp)             :: val

    val = min (Kv_max, max (C_k * l_k * sqrt(e), Kv_min))
  end function Kv_tke

  
  function Kt_analytic (z, eta) result(val)
    ! Analytic eddy diffusivity
    
    implicit none
    
    real(dp), intent(in) :: eta, z
    real(dp)             :: val
    
    val = Kt_min + Kt_max * exp (-20 * (z - eta) / z_mixed)
  end function Kt_analytic


  function Kv_analytic (z, eta) result(val)
    ! Analytic eddy viscosity

    implicit none

    real(dp), intent(in) :: eta, z
    real(dp)             :: val

    val = Kv_min + Kv_max * exp (-20 * (z - eta) / z_mixed)
  end function Kv_analytic

  
  subroutine trend_vertical_diffusion (q, dq)
    ! Trend for eddy diffusivity and eddy viscosity for forward Euler time step
    
    implicit none
    
    type(Float_Field), target, intent(in)    :: q(1:N_VARIABLE,1:zmax)
    type(Float_Field), target, intent(inout) :: dq(1:N_VARIABLE,1:zmax)

    integer :: d, k, p

    ! Scalars
    do d = 1, size(grid)
       do k = 1, zlevels
          mean_m => sol_mean(S_MASS,k)%data(d)%elts
          mean_t => sol_mean(S_TEMP,k)%data(d)%elts
          mass   =>  q(S_MASS,k)%data(d)%elts
          temp   =>  q(S_TEMP,k)%data(d)%elts
          velo   =>  q(S_VELO,k)%data(d)%elts
          dmass  => dq(S_MASS,k)%data(d)%elts
          dtemp  => dq(S_TEMP,k)%data(d)%elts
          dvelo  => dq(S_VELO,k)%data(d)%elts
          do p = MIN_LEVEL_PATCH+1, grid(d)%patch%length
             call compute_onescale_to_patch       (trend_scalars_vert_diffuse, grid(d), p-1, k, 0, 1)
             call compute_owned_onescale_to_patch (trend_velo_vert_diffuse,    grid(d), p-1, k, 0, 0)
          end do
          nullify (dmass, dtemp, dvelo, mass, mean_m, mean_t, temp, velo)
       end do
    end do
    dq%bdry_uptodate = .false.
  end subroutine trend_vertical_diffusion
  

  subroutine trend_scalars_vert_diffuse (dom, i, j, zlev, offs, dims)
    ! Vertical eddy diffusivity of buoyancy
    ! (layer height is not diffused)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: d, id_i
    real(dp) :: dz_k

    d = dom%id + 1
    id_i = idx (i, j, offs, dims) + 1

    dmass(id_i) = 0.0_dp

    dz_k = dz_i (dom, i, j, zlev, offs, dims, sol(:,1:))

    if (zlev > 1 .and. zlev < zlevels) then
       dtemp(id_i) = scalar_flux(1) - scalar_flux(-1)
    elseif (zlev == 1) then
       dtemp(id_i) = scalar_flux(1) - Kt(1)%data(d)%elts(id_i) * bottom_buoy_flux (dom, i, j, z_null, offs, dims)
    elseif (zlev == zlevels) then
       dtemp(id_i) = Kt(zlevels)%data(d)%elts(id_i) * top_buoy_flux (dom, i, j, z_null, offs, dims) - scalar_flux(-1)
    end if
    dtemp(id_i) = porous_density (d, id_i, zlev) * dtemp(id_i)
    
  contains
    
    function scalar_flux (l) result(val)
      ! Computes flux at interface below (l=-1) or above (l=1) vertical level zlev
      
      implicit none
      
      integer, intent(in) :: l
      real(dp)            :: val

      real(dp) :: b_0, b_l, dz_l, mass_0, mass_l, temp_0, temp_l, visc

      visc = Kt(zlev+min(0,l))%data(d)%elts(id_i)

      mass_0 = mean_m(id_i) + mass(id_i)
      temp_0 = mean_t(id_i) + temp(id_i)
      b_0 = temp_0 / mass_0

      mass_l = sol_mean(S_MASS,zlev+l)%data(d)%elts(id_i) + sol(S_MASS,zlev+l)%data(d)%elts(id_i)
      temp_l = sol_mean(S_TEMP,zlev+l)%data(d)%elts(id_i) + sol(S_TEMP,zlev+l)%data(d)%elts(id_i)
      b_l = temp_l / mass_l

      dz_l = interp (dz_k,  dz_i(dom, i, j, zlev+l, offs, dims, sol(:,1:))) ! thickness of layer centred on interface

      val = l * visc * (b_l - b_0) / dz_l
    end function scalar_flux
    
  end subroutine trend_scalars_vert_diffuse
  
  
  subroutine trend_velo_vert_diffuse (dom, i, j, zlev, offs, dims)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: d, id
    real(dp) :: dz_k(EDGE)

    d = dom%id + 1
    id = idx (i, j, offs, dims)

    dz_k = dz_e (dom, i, j, zlev, offs, dims, sol(:,1:))

    if (zlev > 1 .and. zlev < zlevels) then
       dvelo(id_edge(id)) = (velo_flux(1) - velo_flux(-1)) / dz_k
    elseif  (zlev == 1) then
       dvelo(id_edge(id)) = (velo_flux(1) - phi_edge (d, id, 1) * bottom_friction * velo(id_edge(id))) / dz_k
    elseif (zlev == zlevels) then
       dvelo(id_edge(id)) = (wind_flux (dom, i, j, z_null, offs, dims) - velo_flux(-1)) / dz_k 
    end if

  contains
    function velo_flux (l) result(val)
      ! Flux at upper interface (l=1) or lower interface (l=-1)

      implicit none

      integer, intent(in) :: l
      real(dp)            :: val(3)

      real(dp) :: dzl(3), visc(3)

      visc = Kv(zlev+min(0,l))%data(d)%elts(id+1)
      dzl = 0.5 * (dz_k + dz_e (dom, i, j, zlev+l, offs, dims, sol(:,1:))) ! thickness of layer centred on interface

      val= l * visc * (sol(S_VELO,zlev+l)%data(d)%elts(id_edge(id)) - velo(id_edge(id))) / dzl
    end function velo_flux

  end subroutine trend_velo_vert_diffuse


end module vert_diffusion_mod

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! File Name: physics_simple.f90
! Author: Gabrielle Ching-Johnson, Nicholas Kevlahan
!
! Date Revised: 2025-05
!
! Contains all subroutines needed to compute a Backwards Euler step using simple physics package
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
module physics_simple_mod
  
  use, intrinsic :: iso_c_binding, only : C_BOOL
  
  use kind_mod,   only : dp, sp
  use shared_mod, only : DAY, EDGE, N_BDRY, N_VARIABLE, zlevels, S_MASS, S_TEMP, S_VELO, RT, DG, UP, &
       Nsoil, dt, grav_accel, kappa, p_0, p_top, time, zlevels, zmin, z_null, NONE

  use diagnostics_mod,    only : cal_surf_press, kinetic_energy, integrate_pressure_up
  use domain_mod,         only : Domain, Float_Field, exner, exner_fun, mass, temp, mean_m, mean_t, grid, sol, sol_mean, &
       topography, id_edge, idx
  use domain_ops_mod,     only : apply_no_bdry2
  use comm_mpi_mod,       only : update_bdry
  use geom_mod,           only : cart2sph
  use init_physics_mod,   only : physics_firstcall_flag
  use single_column_mod,  only : change_latitude_longitude, physics_call_single_col
  use utils_mod,          only : interp

  implicit none

  private
  public :: physics_simple_step, Rayleigh_friction
  
  real(sp) :: phys_dt
  real(sp) :: nth_day, day_fraction ! the sun's position: day number and fraction of the day (physics_simple_step)

  ! Velocities after the physics step, written column by column: every column computes its wind speed from the
  ! velocities before the step (sol), whatever the order of columns, patches and Domains
  type(Float_Field), allocatable :: velo_new(:)
contains
  subroutine physics_simple_step (h)
    ! Uses simple physics modules to take a Backwards Euler step for physics using time step dt set by dynamics
    implicit none
    real(dp) :: h ! time step

    integer :: d, k

    phys_dt = real (h, kind=sp)

    ! The sun is placed at the time of the state the physics receives, time + h (the dynamics has advanced the state;
    ! time is advanced after the physics). This is the reference driver's convention: DYNAMICO calls the physics of
    ! iteration it after that iteration's dynamics, with time = it * dt. Day number and fraction in double precision
    nth_day      = real (floor ((time + h) / DAY), kind=sp)
    day_fraction = real ((time + h) / DAY - floor ((time + h) / DAY), kind=sp)
    
    call cal_surf_press (sol(1:N_VARIABLE,1:zlevels))

    ! Compute Simple Physics split step on all columns (the wind speed of a column reads neighbouring edges, halos included)
    call update_bdry (sol(S_VELO,1:zlevels), NONE, 978)
    velo_new = sol(S_VELO,1:zlevels)
    call apply_no_bdry2 (physics_call, z_null)
    do k = 1, zlevels
       do d = 1, size(grid)
          sol(S_VELO,k)%data(d)%elts = velo_new(k)%data(d)%elts
       end do
    end do

    sol%bdry_uptodate      = .false.
    physics_firstcall_flag = .false.   
  end subroutine physics_simple_step

  subroutine Rayleigh_friction (dom, i, j, zlev, offs, dims)
    ! Rayleigh friction in atmospheric boundary layer
    ! (based on Held-Suarez)
    implicit none
    type(Domain)                   :: dom
    integer                        :: i, j, zlev
    integer, dimension(N_BDRY+1)   :: offs
    integer, dimension(2,N_BDRY+1) :: dims

    character(5) :: smth = "tropo"          ! where to apply Rayleigh friction (tropo, strat)
    real(dp)     :: k_f     = 1.0_dp  / DAY ! Rayleigh friction
    real(dp)     :: sigma_b1 = 0.7_dp       ! normalized tropopause pressure height
    real(dp)     :: sigma_b2 = 0.1_dp       ! normalized stratosphere friction pressure height

    integer                        :: d, id, id_i, k, l
    integer,  dimension(1:EDGE)    :: id_e
    real(dp)                       :: k_v, rho_dz, sigma
    real(dp), dimension(0:zlevels) :: Pl
    real(dp), dimension(1:zlevels) :: Pk

    d = dom%id + 1
    
    id   = idx (i, j, offs, dims)
    id_i = id + 1
    id_e = id_edge (id)
    
    Pl(zlevels) = p_top
    do l = zlevels-1, 0, -1
       k = l + 1
       rho_dz = sol_mean(S_MASS,k)%data(d)%elts(id_i) + sol(S_MASS,k)%data(d)%elts(id_i) 
       Pl(l)  = Pl(l+1) + grav_accel * rho_dz
       Pk(k) = interp (Pl(l), Pl(l+1))
    end do

    do k = 1, zlevels
       sigma = (Pk(k) - p_top) / (Pl(0) - p_top)

       select case (smth)
       case ("tropo")
          k_v = k_f * max (0.0_dp,   (sigma - sigma_b1) / (1.0_dp - sigma_b1))
       case ("strat")
          k_v = k_f * max (0.0_dp, - (sigma - sigma_b2) / sigma_b2)
       case default
          k_v = 0.0_dp
       end select

       sol(S_VELO,k)%data(d)%elts(id_e) = (1.0_dp - dt * k_v) * sol(S_VELO,k)%data(d)%elts(id_e)
    end do
  end subroutine Rayleigh_friction

  subroutine physics_call (dom, p_null, i, j, zlev, offs, dims, is_pole)
    !-----------------------------------------------------------------------------------
    !
    !   Backwards Euler physics step on a single element/column
    !
    !-----------------------------------------------------------------------------------

    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, is_pole, p_null, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, id_i, k, mask

    ! Variables needed for simple physics
    real(sp), dimension(1:zlevels) :: phys_Play               ! pressure at layer centres
    real(sp), dimension(0:zlevels) :: phys_Pint               ! pressure at layer interfaces
    real(sp), dimension(1:1)       :: phys_Phisurf            ! surface geopotential

    real(sp), dimension(1:zlevels) :: phys_Theta              ! potential temperature
    real(sp), dimension(1:zlevels) :: phys_Phi                ! geopotential
    real(sp), dimension(1:zlevels) :: phys_U, phys_V, phys_W  ! velocities at edges
    real(sp), dimension(1:zlevels) :: phys_Umag               ! speed at nodes
    real(sp), dimension(1:zlevels) :: phys_dU2                ! |u_k - u_(k-1)|^2 at nodes (element 1 unused)
    real(sp), dimension(1:Nsoil+1) :: Tsoil                   ! surface temp and soil temperatures
    real(sp), dimension(1:zlevels) :: U0, V0, W0, Theta0      ! phys_U, phys_V, phys_W, phys_Theta as passed

    real(dp)                       :: latitude, longitude     ! coordinates of the column
    real(dp), dimension(1:zlevels) :: rho_dz
    real(dp)                       :: theta_fac               ! (p_s/p_0)**kappa (see pack_physics_vars)
    
    logical(kind=C_BOOL)           :: lastcall_flag = .false.

    d    = dom%id + 1
    id   = idx (i, j, offs, dims)
    id_i = id + 1

    ! Save prognostic variables in physics data structure
    call pack_physics_vars

    ! Get latitude and longitude of the column
    call cart2sph (dom%node%elts(id_i), longitude, latitude)

    ! Update physics latitude and longitude
    call change_latitude_longitude (real (latitude, kind=sp), real (longitude, kind=sp))

    ! Surface geopotential for this column
    phys_Phisurf = real (grav_accel * topography%data(d)%elts(id_i), kind=sp)

    ! Inputs as passed, for the increments
    U0 = phys_U ; V0 = phys_V ; W0 = phys_W ; Theta0 = phys_Theta

    ! Mask for adaptive grid
    mask = grid(d)%mask_n%elts(id_i)

    ! Backwards Euler step on current column
    call physics_call_single_col (1, zlevels, mask, &
         physics_firstcall_flag, lastcall_flag, nth_day, day_fraction, phys_dt, &
         phys_Play, phys_Pint, phys_Phi, phys_Phisurf, phys_Umag, phys_dU2, &
         phys_U, phys_V, phys_W, phys_Theta, Tsoil) ! updated values

    ! Solution at t+h: the physics increments (output minus input, both single precision, differenced in double) are
    ! added to the double-precision state, which is otherwise left as it was (not rounded to single precision)
    do k = 1, zlevels
       if (is_pole /= 1) velo_new(k)%data(d)%elts(id_edge(id)) = sol(S_VELO,k)%data(d)%elts(id_edge(id)) &
            + (real ((/ phys_U(k), phys_V(k), phys_W(k) /), kind=dp) - real ((/ U0(k), V0(k), W0(k) /), kind=dp))
       sol(S_TEMP,k)%data(d)%elts(id_i) = sol(S_TEMP,k)%data(d)%elts(id_i) &
            + rho_dz(k) * (real (phys_Theta(k), kind=dp) - real (Theta0(k), kind=dp)) / theta_fac
    end do

    ! Assign soil column solution at t+phys_dt to WAVETRISK data structure (full values: the soil state is the package's,
    ! and at the first call the package replaces the values passed by its cold start)
    do k = zmin, 0
       sol(S_TEMP,k)%data(d)%elts(id_i) = real (Tsoil(abs(k)+1), kind=dp)
    end do
  contains
    subroutine pack_physics_vars
      ! Gathers all required variables from wavetrisk data structure for all layers of column into physics data structure 
      integer  :: k
      real(dp) :: rho_dz_theta

      phys_Pint(0)  = real (dom%surf_press%elts(id_i), kind=4)

      ! WaveTRISK's potential temperature is referenced to p_0 (theta = T (p_0/p)**kappa); the package's is referenced to
      ! the surface pressure (theta = T (p_s/p)**kappa: phyparam's Exner function (p/p_s)**Rcp, and Vdif couples layer 1
      ! to the surface temperature directly). Multiply by theta_fac on the way in, divide on the way out
      theta_fac = (dom%surf_press%elts(id_i) / p_0)**kappa

      do k = 1, zlevels
         mass   =>      sol(S_MASS,k)%data(d)%elts
         temp   =>      sol(S_TEMP,k)%data(d)%elts
         mean_m => sol_mean(S_MASS,k)%data(d)%elts
         mean_t => sol_mean(S_TEMP,k)%data(d)%elts
         exner  =>       exner_fun(k)%data(d)%elts

         rho_dz(k)    = mass(id_i) + mean_m(id_i)
         rho_dz_theta = temp(id_i) + mean_t(id_i)

         ! Pressure at layers and interface and geopotential at next interface (set in dom%geopot)
         call integrate_pressure_up (dom, i, j, k, offs, dims)

         ! Input variables for simple physics module
         phys_Pint(k)  = real (dom%press_lower%elts(id_i),                                  kind=sp)
         phys_Play(k)  = real (dom%press%elts(id_i),                                        kind=sp)
         phys_Phi(k)   = real (interp (dom%geopot_lower%elts(id_i), dom%geopot%elts(id_i)), kind=sp)
         phys_Umag(k)  = real (sqrt (2 * kinetic_energy (dom, i, j, k, offs, dims)),        kind=sp)
         phys_U(k)     = real (sol(S_VELO,k)%data(d)%elts(EDGE*id+RT+1),                    kind=sp)
         phys_V(k)     = real (sol(S_VELO,k)%data(d)%elts(EDGE*id+DG+1),                    kind=sp)
         phys_W(k)     = real (sol(S_VELO,k)%data(d)%elts(EDGE*id+UP+1),                    kind=sp)
         phys_Theta(k) = real (rho_dz_theta / rho_dz(k) * theta_fac,                        kind=sp) 

         nullify (mass, temp, mean_m, mean_t, exner)
      end do

      ! Squared vector wind difference across the interface below each layer, for the turbulent diffusivities
      phys_dU2(1) = 0.0_sp
      do k = 2, zlevels
         phys_dU2(k) = real (shear2 (dom, i, j, k, offs, dims), kind=sp)
      end do

      ! Retrieve surface temperature and soil column temperatures from dynamics
      ! (Tsoil(1) is surface temperature)
      do k = zmin, 0
         Tsoil(abs(k)+1) = real (sol(S_TEMP,k)%data(d)%elts(id_i), kind=sp)
      end do
    end subroutine pack_physics_vars
  end subroutine physics_call

  real(dp) function shear2 (dom, i, j, k, offs, dims)
    ! |u_k - u_(k-1)|^2 at the node: twice the kinetic energy (diagnostics_mod's kinetic_energy, TRiSK form) of the
    ! difference of the edge velocities of layers k and k-1, over the same six edges: the node's RT, DG and UP
    ! and the RT of its W neighbour, the DG of its SW neighbour and the UP of its S neighbour
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: i, j, k
    integer,      intent(in) :: offs(N_BDRY+1)
    integer,      intent(in) :: dims(2,N_BDRY+1)

    integer               :: d, e, id
    integer, dimension(6) :: ide
    real(dp)              :: du

    d  = dom%id + 1
    id = idx (i, j, offs, dims)

    ide = [EDGE*id+RT+1, EDGE*id+DG+1, EDGE*id+UP+1, EDGE*idx (i-1, j, offs, dims)+RT+1, &
         EDGE*idx (i-1, j-1, offs, dims)+DG+1, EDGE*idx (i, j-1, offs, dims)+UP+1]

    shear2 = 0.0_dp
    do e = 1, 6
       du = sol(S_VELO,k)%data(d)%elts(ide(e)) - sol(S_VELO,k-1)%data(d)%elts(ide(e))
       shear2 = shear2 + du**2 * dom%len%elts(ide(e)) * dom%pedlen%elts(ide(e))
    end do
    shear2 = shear2 * dom%areas%elts(id+1)%hex_inv / 2.0_dp
  end function shear2
end module physics_simple_mod

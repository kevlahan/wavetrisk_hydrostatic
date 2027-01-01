module spherical_harmonics_procs_mod
  ! Procedures passed to apply_onescale and apply_to_pole: module procedures, not internal ones of the program, since
  ! gfortran passes an internal procedure through a trampoline on the stack at -O0, which faults on a
  ! non-executable stack (-z noexecstack)
  use shared_mod,      only : EDGE, LORT, N_BDRY, TRIAG, UPLT, z_null
  use domain_mod,      only : Domain, dvelo, id_edge, idx, ke
  use diagnostics_mod, only : gradi_e
  use geom_mod,        only : cart2sph
  use ops_mod,         only : Qperp
  use test_case_mod,   only : data_loc, idata_loc, lat_loc, lon_loc
  implicit none
contains
  subroutine cal_nl (dom, i, j, zlev, offs, dims)
    ! Nonlinear terms of the velocity equation for the energy flux: - q (h u)^perp - grad K. Qperp is integrated over the
    ! edge, as in du_grad (ops_mod), and gradi_e is the gradient
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer  :: id
    integer  :: id_e(1:EDGE)

    id   = idx (i, j, offs, dims)
    id_e = id_edge (id)

    dvelo(id_e) = - Qperp (dom, i, j, z_null, offs, dims) / dom%len%elts(id_e) - gradi_e (ke, dom, i, j, offs, dims)
  end subroutine cal_nl


  subroutine define_data_tri (dom, i, j, zlev, offs, dims)
    ! Stores vorticity and associated latitude-longitude coordinates for spherical harmonic calculation
    ! (data on triangles)
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, id_t

    id = idx (i, j, offs, dims)

    idata_loc = idata_loc + 1
    id_t = TRIAG*id + LORT + 1
    data_loc(idata_loc) = dom%vort%elts(id_t)
    call cart2sph (dom%ccentre%elts(id_t), lon_loc(idata_loc), lat_loc(idata_loc))
    
    idata_loc = idata_loc + 1
    id_t = TRIAG*id + UPLT + 1
    data_loc(idata_loc) = dom%vort%elts(id_t)
    call cart2sph (dom%ccentre%elts(id_t), lon_loc(idata_loc), lat_loc(idata_loc))
  end subroutine define_data_tri


  subroutine define_data_hex_pole (dom, p, i, j, zlev, offs, dims, ival)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: ival
    integer,      intent(in)    :: i, j, p, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id

    id = idx (i, j, offs, dims) + 1

    idata_loc = idata_loc + 1
    data_loc(idata_loc) = dom%press_lower%elts(id)
    call cart2sph (dom%node%elts(id), lon_loc(idata_loc), lat_loc(idata_loc))
  end subroutine define_data_hex_pole


  subroutine define_data_hex (dom, i, j, zlev, offs, dims)
    ! Stores vorticity and associated latitude-longitude coordinates for spherical harmonic calculation
    ! (data on triangles)
    
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer :: id

    id = idx (i, j, offs, dims) + 1

    idata_loc = idata_loc + 1
    data_loc(idata_loc) = dom%press_lower%elts(id)
    call cart2sph (dom%node%elts(id), lon_loc(idata_loc), lat_loc(idata_loc))
  end subroutine define_data_hex
end module spherical_harmonics_procs_mod

program spherical_harmonics
  ! Use SHTOOLS to compute global and local spherical harmonics power spectra from wavetrisk data interpolated to a uniform grid
  ! and projected to a uniform latitude longitude grid
  ! (see https://shtools.github.io/SHTOOLS/index.html for information about SHTOOLS)
  ! Wieczorek, M. A. and F. J. Simons 2007 Minimum-variance multitaper spectral estimation on the sphere.
  ! J. Fourier Anal. Appl., 13, doi:10.1007/s00041-006-6904-1, 665-692.
  !
  ! Only need velocity field for spectra (not scalars)
  
  use mpi_f08
  use SHTOOLS

  use kind_mod
  use shared_mod
  use adapt_mod
  use arch_mod
  use checkpoint_mod, only : read_checkpoint_directory
  use comm_mpi_mod, only : init_comm_mpi_mod
  use diagnostics_mod
  use domain_ops_mod
  use horiz_diffusion_mod
  use main_mod
  use multi_level_mod
  use ops_mod
  use projection_mod
  use time_integr_mod
  use test_case_mod
  use utils_mod
  use wavelet_mod
  use spherical_harmonics_procs_mod
   
  implicit none

  integer                             :: nmax
  real(dp), dimension(:), allocatable :: data

  ! LAYERS IN PARALLEL (latlon spectra and fluxes). The projection of a field onto the longitude-latitude grid is shared by all
  ! tasks, but SHExpandDH is serial. Task layer_task(k) therefore keeps the projected fields of layer k (keep_field), and after
  ! every n_process layers, or the last one, all tasks expand the fields that they hold at the same time (expand_kept). Rank 0
  ! receives the results and writes every file, in the order of the layers
  real(dp), allocatable :: kept(:,:,:)     ! fields of the layer of this task, latitudes from north to south by longitudes
  real(dp), allocatable :: coeff(:,:,:,:)  ! their coefficients: coeff(1,l+1,m+1,:) cosine, coeff(2,l+1,m+1,:) sine

  call init_arch_mod
  call init_comm_mpi_mod
  call read_test_case_parameters

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !     Parameters (need radius for spectra)
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  omega = 0.0_dp ! do not include Earth's rotation in spectral flux
  
  if (trim (data_case) == "climate") then
     compressible            = .true.                    
     split_mean_perturbation = .false.           
     physics_model           = .true.
     topo_file               = "lp_J09J09_015.0km"
     topo_min_level          = 9
     topo_max_level          = 9
  elseif (trim (data_case) == "drake") then
     vert_diffuse            = .true.
     mode_split              = .true.                    
     penalize                = .true.                    
     compressible            = .false.                   
     split_mean_perturbation = .true.

     ref_density             =  1030 * KG/METRE**3
     sigma_z                 = .true.                ! sigma-z Schepetkin/CROCO type vertical coordinates
     stratification          = "tanh"                ! tanh or linear (determines vertical coordinates)
     z_mixed                 =  -200 * METRE         ! bottom of constant density surface mixed
     z_linear                =  -500 * METRE         ! bottom of linear stratification layer below mixed layer
     max_depth               = -4000 * METRE         ! total depth
     radius                  = radius/6                     
  elseif (trim (data_case) == "jet") then
     mode_split              = .true.                    
     compressible            = .false.                   
     penalize                = .true.                    
     tke_closure             = .true.
     
     radius                  = 10000 * KM               
  end if
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Initialization
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call assign_functions
  call initialize (run_id)
  call print_test_case_parameters

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !      Compute spectra for each checkpoint
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  do cp_idx = cp_beg, cp_end
     if (cp_idx /= cp_beg) then
        resume = NONE
        call read_checkpoint_directory (cp_idx)
        call restart
     end if
     
     if (trim (spec_type) == 'sphere') then
        call spec_sphere
     elseif (trim (spec_type) == 'latlon') then
        call spec_latlon_1layer
        if (.not. compressible) call flux_latlon_1layer
     end if
  end do
  
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !      Compute and save averages
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  if (cp_end /= cp_beg .and. rank == 0) then
     if (trim(spec_type) == 'sphere') then
        call avg_spec ('vort_lsq')
        if (local_spec) call avg_spec ('vort_lsq_local')
     else
        call avg_spec ('curlu')
        call avg_spec ('divu')
        call avg_spec ('u')
     end if
     if (.not. compressible .and. trim(spec_type) == 'latlon') then
        call avg_spec ('transfer')
        call avg_spec ('flux')
     end if
     if (local_spec .and. trim(spec_type) == 'latlon') then
        call avg_spec ('curlu_local')
        call avg_spec ('divu_local')
        call avg_spec ('u_local')
     end if
  end if
  
  if (rank == 0) call cleanup
  
  call finalize
  
contains
  
  subroutine spec_latlon_1layer
    ! Compute energy spectra of div-free and curl-free parts of the velocity field from 2d latitude-longitude projections
    ! of vorticity and div(u) respectively.
  
    implicit none

    character(5), parameter :: names(3) = ["curlu", "divu ", "u    "]

    integer :: d, f, j, k, kk, l

    call initialize_projection (N)
    allocate (kept(N/2,N,3), coeff(2,N/4,N/4,3))

    ! Fill up grid to level l and inverse wavelet transform onto the uniform grid at level l
    l = level_fill
    call fill_up_grid_and_IWT (l)
    call compute_all_nodes

    ! Spectrum of topography
    field2d = 0d0
    call project_array_onto_plane ("topo", l, 0d0)
    if (rank == 0) then
       call project_to_kept (1)
       call expand (1)
       call spectrum_lon_lat ("topo", 0, coeff(:,:,:,1))
    end if
    
    do k = 1, zlevels
       if (rank == 0) write (6,'(a,i3,a,i6,a,f10.2,a)') "Energy spectrum of vertical layer ", k, &
            " at checkpoint ", cp_idx, " at ", time/DAY, " days"
      
       ! Set mean on filled grid
       call apply_onescale (init_mean, l, k, -BDRY_THICKNESS, BDRY_THICKNESS)

       ! Vorticity at hexagon points
       do d = 1, size(grid)
          velo => sol(S_VELO,k)%data(d)%elts
          vort => grid(d)%vort%elts
          do j = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (cal_vort, grid(d), grid(d)%lev(l)%elts(j), z_null, -1, 1)
          end do
          call apply_to_penta_d (post_vort, grid(d), l, z_null)
          nullify (velo, vort)
       end do
       do d = 1, size(grid)
          vort => grid(d)%press_lower%elts
          do j = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (vort_triag_to_hex, grid(d), grid(d)%lev(l)%elts(j), z_null, -1, 1)
          end do
          nullify (vort)
       end do
       field2d = 0d0
       call project_array_onto_plane ("press_lower", l, 1d0)
       call keep_field (k, 1)

       ! Divergence at hexagon points
       call cal_divu_ml (sol(S_VELO,k))
       field2d = 0d0
       call project_array_onto_plane ("divu", l, 1d0)
       call keep_field (k, 2)

       ! Velocity magnitude at hexagon points
       call umag (sol(S_VELO,k))
       field2d = 0d0
       call project_array_onto_plane ("ke", l, 1d0)
       call keep_field (k, 3)

       if (.not. batch_end (k)) cycle
       call expand_kept (k)
       do kk = k - layer_task (k), k
          call to_root (coeff, size (coeff), layer_task (kk))
          if (rank /= 0) cycle
          do f = 1, 3
             call spectrum_lon_lat (trim (names(f)), kk, coeff(:,:,:,f))
          end do
       end do
    end do
    deallocate (field2d, kept, coeff)
  end subroutine spec_latlon_1layer


  integer function layer_task (k)
    ! The task that expands the fields of layer k (LAYERS IN PARALLEL)
    implicit none
    integer, intent(in) :: k

    layer_task = mod (k-1, n_process)
  end function layer_task


  logical function batch_end (k)
    ! Every task holds a layer, or k is the last layer
    implicit none
    integer, intent(in) :: k

    batch_end = layer_task (k) == n_process-1 .or. k == zlevels
  end function batch_end


  subroutine keep_field (k, f)
    ! Keep the projected field field2d as field f of layer k, on the task of this layer
    implicit none
    integer, intent(in) :: f, k

    if (rank == layer_task (k)) call project_to_kept (f)
  end subroutine keep_field


  subroutine project_to_kept (f)
    ! The grid that SHExpandDH expects: latitudes from north to south, without the south pole and the second date line
    implicit none
    integer, intent(in) :: f

    kept(:,:,f) = transpose (field2d(Nx(1):Nx(2)-1,Ny(2):Ny(1)+1:-1))
  end subroutine project_to_kept


  subroutine expand_kept (k)
    ! Expand the kept fields; k is the last layer of the batch: the tasks after layer_task(k) hold none
    implicit none
    integer, intent(in) :: k

    integer :: f

    if (rank > layer_task (k)) return
    do f = 1, size (kept,3)
       call expand (f)
    end do
  end subroutine expand_kept


  subroutine to_root (val, n_val, task)
    ! Send the values of a task to rank 0, which receives them in the same array
    implicit none
    integer,  intent(in)    :: n_val, task
    real(dp), intent(inout) :: val(n_val)

    if (task == 0) return
    if (rank == task) call MPI_Send (val, n_val, MPI_DP, 0,    task, comm)
    if (rank == 0)    call MPI_Recv (val, n_val, MPI_DP, task, task, comm, MPI_STATUS_IGNORE)
  end subroutine to_root


  subroutine compute_all_nodes
    ! The nodes and edges that the filling adds have mask ZERO, and the model's kernels (cal_divu_ml, step1) compute at mask
    ! >= TRSK only (domain_ops_mod, COMPUTED NODES): mark every node and edge as computed
    implicit none

    integer :: d

    do d = 1, size(grid)
       grid(d)%mask_n%elts(1:grid(d)%mask_n%length) = max (grid(d)%mask_n%elts(1:grid(d)%mask_n%length), TRSK)
       grid(d)%mask_e%elts(1:grid(d)%mask_e%length) = max (grid(d)%mask_e%elts(1:grid(d)%mask_e%length), TRSK)
    end do
  end subroutine compute_all_nodes


  subroutine flux_latlon_1layer
    ! Computes spectral transfer function and spectral flux for each layer
    !! Must call spec_latlon_1layer first to fill up grid !!

    implicit none

    integer      :: d, j, k, kk, lmax, ll, mm
    character(4) :: var_file1, var_file2

    ! Spectral transfer function T
    real(dp), allocatable :: transfer_l(:)

    ! Spectral flux Pi
    real(dp), allocatable :: flux_l(:)

    write (var_file1, '(i4.4)') cp_idx

    lmax = N/4 - 1
    allocate (kept(N/2,N,4), coeff(2,lmax+1,lmax+1,4)) ! zonal and meridional velocity, then those of the nonlinear term
    allocate (flux_l(0:lmax), transfer_l(0:lmax))
    
    call initialize_projection (N)
    
    do k = 1, zlevels
       if (rank == 0) write (6,'(a,i3,a,i6,a,f10.2,a)') "Spectral flux of vertical layer ", k, &
            " at checkpoint ", cp_idx, " at ", time/DAY, " days"

       ! Compute spherical harmonics coefficients of zonal and meridional velocity
       do d = 1, size(grid)
          velo  => sol(S_VELO,k)%data(d)%elts
          velo1 => grid(d)%u_zonal%elts
          velo2 => grid(d)%v_merid%elts
          call apply_d (interp_UVW_latlon, grid(d), z_null, 0, 1)
          nullify (velo, velo1, velo2)
       end do
       field2d = 0d0
       call project_array_onto_plane ("u_zonal", level_fill, 0.0_dp)
       call keep_field (k, 1)

       field2d = 0d0
       call project_array_onto_plane ("v_merid", level_fill, 0.0_dp)
       call keep_field (k, 2)

       ! Compute spherical harmonics coefficients of zonal and meridional components of nonlinear term
       do d = 1, size(grid)
          mass      => sol(S_MASS,k)%data(d)%elts
          temp      => sol(S_TEMP,k)%data(d)%elts
          velo      => sol(S_VELO,k)%data(d)%elts
          mean_m    => sol_mean(S_MASS,k)%data(d)%elts
          mean_t    => sol_mean(S_TEMP,k)%data(d)%elts
          exner     => exner_fun(k)%data(d)%elts
          bernoulli => grid(d)%bernoulli%elts
          ke        => grid(d)%ke%elts
          vort      => grid(d)%vort%elts
          qe        => grid(d)%qe%elts
          
          do j = 1, grid(d)%lev(level_fill)%length
             call step1 (trend, sol, grid(d), grid(d)%lev(level_fill)%elts(j), k, 0)
          end do
          call apply_to_penta_d (post_step1, grid(d), level_fill, z_null)
          nullify (mass, temp, velo, mean_m, mean_t, exner, bernoulli, ke, qe, vort)
       end do
       horiz_flux(S_MASS)%bdry_uptodate = .false.
       call update_bdry (horiz_flux(S_MASS), level_fill)
       
       do d = 1, size(grid)
          dvelo   => trend(S_VELO,1)%data(d)%elts
          h_mflux => horiz_flux(S_MASS)%data(d)%elts
          ke      => grid(d)%ke%elts
          qe      => grid(d)%qe%elts
          
          do j = 1, grid(d)%lev(level_fill)%length
             call apply_onescale_to_patch (cal_nl, grid(d), grid(d)%lev(level_fill)%elts(j), k, 0, 1)
          end do
          nullify (dvelo, h_mflux, ke, qe)
       end do
       trend(S_VELO,1)%bdry_uptodate = .false.
       call update_bdry (trend(S_VELO,1), level_fill)

       do d = 1, size(grid)
          velo  => trend(S_VELO,1)%data(d)%elts
          velo1 => grid(d)%u_zonal%elts
          velo2 => grid(d)%v_merid%elts
          call apply_d (interp_UVW_latlon, grid(d), z_null, 0, 1)
          nullify (velo, velo1, velo2)
       end do
       field2d = 0d0
       call project_array_onto_plane ("u_zonal", level_fill, 0.0_dp)
       call keep_field (k, 3)

       field2d = 0d0
       call project_array_onto_plane ("v_merid", level_fill, 0.0_dp)
       call keep_field (k, 4)

       if (.not. batch_end (k)) cycle
       call expand_kept (k)

       ! Spectral transfer at each total spherical wavenumber ll for the layer of this task
       ! T_ll = sum_m Re[ u_lm^* N_u,lm + v_lm^* N_v,lm ]
       transfer_l = 0.0_dp
       if (rank <= layer_task (k)) then
          associate (u_lm => coeff(:,:,:,1), v_lm => coeff(:,:,:,2), nl_u_lm => coeff(:,:,:,3), nl_v_lm => coeff(:,:,:,4))
            do ll = 0, lmax
               do mm = 0, ll
                  transfer_l(ll) = transfer_l(ll) &
                       + u_lm(1,ll+1,mm+1) * nl_u_lm(1,ll+1,mm+1) &
                       + v_lm(1,ll+1,mm+1) * nl_v_lm(1,ll+1,mm+1)

                  if (mm > 0) then
                     transfer_l(ll) = transfer_l(ll) &
                          + u_lm(2,ll+1,mm+1) * nl_u_lm(2,ll+1,mm+1) &
                          + v_lm(2,ll+1,mm+1) * nl_v_lm(2,ll+1,mm+1)
                  end if
               end do
            end do
          end associate
       end if

       do kk = k - layer_task (k), k
          call to_root (transfer_l, lmax+1, layer_task (kk))
          if (rank /= 0) cycle

          ! Cumulative spectral flux:
          !
          ! flux_l(ll) = - sum_{j=0}^{ll} transfer_l(j)
          !
          ! Positive flux_l means net transfer from degrees <= ll to degrees > ll,
          flux_l = 0.0_dp

          flux_l(0) = -transfer_l(0)
          do ll = 1, lmax
             flux_l(ll) = flux_l(ll-1) - transfer_l(ll)
          end do

          ! Save data
          write (var_file2, '(i4.4)') kk
          open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_transfer_spec', form="FORMATTED", status="REPLACE")
          open (unit=11, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_flux_spec',     form="FORMATTED", status="REPLACE")
          do ll = 0, lmax
             write (10,'(i6,1x,es16.8)') ll, transfer_l(ll)
             write (11,'(i6,1x,es16.8)') ll, flux_l(ll)
          end do
          close (10); close (11)
       end do
    end do
    deallocate (kept, coeff)
  end subroutine flux_latlon_1layer


  subroutine expand (f)
    ! Spherical harmonic coefficients of the kept field f, degrees 0 to N/4-1
    implicit none
    integer, intent(in) :: f

    integer :: ierr, lmax

    call SHExpandDH (kept(:,:,f), N/2, coeff(:,:,:,f), lmax, norm=1, sampling=2, exitstatus=ierr)
    if (ierr /= 0) write (6,'(a,i0,a)') "Error status = ", ierr, " for routine SHExpandDH"
  end subroutine expand


  subroutine avg_spec (data_type)
    ! Computes mean and variance of saved spectra. Saves mean and standard deviation.
    implicit none
    character(*), intent(in) :: data_type

    integer                             :: cp, ierr, k, l, ll, lmax, ntime
    real(dp), dimension(:), allocatable :: delta, delta2, M2, mean, pspec, variance
    character(4)                        :: var_file1, var_file2

    ! Number of degrees in the files: a local spectrum has fewer than a global one (lwin), and the sphere spectrum its own number
    write (var_file1, '(i4.4)') cp_beg
    write (var_file2, '(i4.4)') k_min
    open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_spec', form="FORMATTED", status="OLD")
    lmax = -1
    do
       read (10,*,iostat=ierr) ll
       if (ierr /= 0) exit
       lmax = lmax + 1
    end do
    close (10)

    allocate (delta(0:lmax), delta2(0:lmax), mean(0:lmax), M2(0:lmax), pspec(0:lmax), variance(0:lmax))
    
    do k = k_min, k_max
       write (var_file2, '(i4.4)') k

       mean     = 0.0_dp
       M2       = 0.0_dp
       pspec    = 0.0_dp
       variance = 0.0_dp

       ntime = 0
       do cp = cp_beg, cp_end

          ! Read spectrum data
          write (var_file1, '(i4.4)') cp
          open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_spec', &
               form="FORMATTED", status="OLD")
          do l = 0, lmax
             read (10,*) ll, pspec(l)
          end do
          close (10)

          ! Welford algorithm
          ntime  = ntime + 1
          delta  = pspec - mean
          mean   = mean + delta / ntime
          delta2 = pspec - mean
          M2     = M2 + delta * delta2
          
       end do
       variance = M2 / (ntime - 1)

       open (unit=10, file=trim(run_id)//'_'//var_file2//'_'//trim(data_type)//'_spec', form="FORMATTED", status="REPLACE")
       do l = 0, lmax
          write (10,'(i4, 1x, 2(es16.8, 1x))') l, mean(l), sqrt (variance(l))
       end do
       close (10)
       
    end do
  end subroutine avg_spec


  ! subroutine avg_local_spec (data_type)
  !   implicit none
  !   character(*) :: data_type

  !   integer                            :: cp, j, jj, k, lmax
  !   real(dp), dimension(:), allocatable :: mtse, mtse_av, sd, sd_av
  !   character(4)                       :: var_file1, var_file2

  !   lmax = N/4 - 1
    
  !   allocate (mtse(lmax-lwin+1),    sd(lmax-lwin+1))
  !   allocate (mtse_av(lmax-lwin+1), sd_av(lmax-lwin+1))
    
  !   do k = k_min, k_max
  !      write (var_file2, '(i4.4)') k
  !      mtse = 0d0; mtse_av = 0d0; sd = 0d0; sd_av = 0d0
  !      do cp = cp_beg, cp_end
  !         write (var_file1, '(i4.4)') cp
  !         open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_spec', &
  !              form="FORMATTED", status="OLD")
  !         do j = 1, lmax - lwin + 1
  !            read (10,*) jj, mtse(j), sd(j)
  !         end do
  !         close (10)
  !         mtse_av = mtse_av + mtse
  !         sd_av = sd_av + sd
  !      end do
  !      mtse_av = mtse_av / (cp_end - cp_beg + 1)
  !      sd_av   = sd_av   / (cp_end - cp_beg + 1)

  !      open (unit=10, file=trim(run_id)//'_'//var_file2//'_'//trim(data_type)//'_spec', form="FORMATTED", status="REPLACE")
  !      do j = 1, lmax - lwin + 1
  !         write (10,'(i4,1x,2(es16.8,1x))') j, mtse_av(j), sd_av(j)
  !      end do
  !      close (10)
  !   end do

  !   deallocate (mtse, mtse_av, sd, sd_av)
  ! end subroutine avg_local_spec

  subroutine spectrum_lon_lat (data_type, k, cilm)
    ! Power spectrum, global and if requested local, of a field of layer k (0: no layer) from its spherical harmonic coefficients
    ! (expand):
    !   cilm(1,l+1,m+1) are cosine coefficients C_lm, l = 0, ... , lmax, m = 0, ..., l
    !   cilm(2,l+1,m+1) are sine   coefficients S_lm, l = 0, ... , lmax, m = 0, ..., l
    ! They are exact if the function is bandlimited to degree lmax = N/4-1 (sampling theorem of Driscoll and Healy 1994)

    implicit none

    integer,      intent(in) :: k
    character(*), intent(in) :: data_type
    real(dp),     intent(in) :: cilm(2,N/4,N/4)

    integer               :: ierr, l, lmax
    real(dp)              :: area, power_l, rms_l
    real(dp), allocatable :: pspectrum(:) ! global power spectrum of the function
    character(4)          :: var_file1, var_file2
    
    write (var_file1, '(i4.4)') cp_idx
    write (var_file2, '(i4.4)') k
   
    lmax = N/4 - 1

    ! Calculate power spectrum
    allocate (pspectrum(0:lmax))
    call SHPowerSpectrum (cilm, lmax, pspectrum, exitstatus=ierr)
    if (ierr /= 0) write(6,'(a,i1,a)') "Error status = ", ierr, " for routine SHPowerSpectrum"

    if (k /= 0) then
       open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_spec', &
            form="FORMATTED", status="REPLACE")
    else
       open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//trim(data_type)//'_spec', &
            form="FORMATTED", status="REPLACE")
    end if

    ! power_l = usual power spectrum (as for turbulence)
    ! rms_l   = RMS spectrum used for topography:
    ! Ermakov et al (2018) Power laws of topography and gravity spectra of the solar system bodies.
    ! J Geophys Res: Planets, 123, 2038–2064. Equations (4, 6, 8)
    area = 4d0*MATH_PI*radius**2
    do l = 0, lmax
       power_l = pspectrum(l) * area
       rms_l   = sqrt(power_l / real(2*l + 1, kind=dp))

       write(10,'(i6,1x,es16.8,1x,es16.8)') l, power_l, rms_l
    end do
    close (10)

    if (local_spec) then
       if (k /= 0) then
          open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_local_spec', &
               form="FORMATTED", status="REPLACE")
       else
          open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//trim(data_type)//'_local_spec', &
               form="FORMATTED", status="REPLACE")
       end if

       ! Determine the spherical-harmonic bandwidth needed to achieve specified concentration factor
       lwin = SHFindLWin (theta0*DEG, angular_order, concentration)

       ! Compute local spectrum and associated error
       call local_spectrum (cilm, lmax)
    end if
    deallocate (pspectrum)
  end subroutine spectrum_lon_lat


  subroutine local_spectrum (cilm, lmax)
    ! Computes a localized multitaper spectral analysis of an input function expressed in spherical harmonics. The maximum degree of the
    ! localized multitaper cross-power spectrum estimate is lmax-lmaxt. lat0 (deg), lon0 (deg), theta0 (radians) define local region

    implicit none

    integer,                                 intent(in)  :: lmax
    real(dp), dimension (2, lmax+1, lmax+1), intent(in)  :: cilm
   
    integer                               :: ierr, j, l

    real(dp)                               :: area
    real(dp), dimension (:), allocatable   :: eigenvalues ! concentration factors of the concentration windows
    real(dp), dimension (:), allocatable   :: mtse        ! local multitaper power spectrum estimate
    real(dp), dimension (:), allocatable   :: sd          ! errors of the localized multitaper power spectral estimates
    integer, dimension (:), allocatable   :: taper_order ! array containing the angular orders of the spherical harmonic coefficients in each column of the array tapers
                                                         ! (each window has non-zero coefficients for a single angular order that is specified in the array taper_order)
    real(dp), dimension (:,:), allocatable :: tapers      ! array of the windowing functions, arranged in columns (obtained from SHReturnTapers)
    ! (each window has non-zero coefficients for a single angular order that is specified in the array taper_order)

    allocate(eigenvalues((lwin+1)**2), &
         mtse(0:lmax-lwin), &
         sd(0:lmax-lwin), &
         taper_order((lwin+1)**2), &
         tapers(lwin+1,(lwin+1)**2))

    ! Compute the eigenfunctions of the spherical-cap concentration problem
    call SHReturnTapers(theta0*DEG, lwin, tapers, eigenvalues, taper_order, exitstatus=ierr)
    if (ierr /= 0) write(6,'(a,i1,a)') "Error status = ", ierr, " for routine SHReturnTapers"

    ! Compute localized multitaper power spectrum
    call SHMultiTaperSE(mtse, sd, cilm, lmax, tapers, taper_order, lwin, ntaper, &
         lat=lat0, lon=lon0+180, norm=1, exitstatus=ierr)
    if (ierr /= 0) write(6,'(a,i1,a)') "Error status = ", ierr, " for routine SHMultiTaperSE"

    ! Save data
    area = 2d0*MATH_PI*radius**2 * (1d0 - cos(theta0*DEG))

    do l = 0, lmax - lwin
       write(10,'(i4,1x,2(es10.4,1x))') l, mtse(l) * area, sd(l) * area
    end do

    close(10)

    ! Write out characteristics of local analysis
    write (6,'(a,i4)') "Spherical harmonic bandwidth of window = ", lwin
    do j = 1, ntaper
       write (6,'(a,i3,a,f6.4)') "Concentration factor of taper ", j, " = ", eigenvalues(j)
    end do
    do j = 1, ntaper
       write (6,'(2(a,i3))') "Angular order of taper ", j," = ", taper_order(j)
    end do
    deallocate (eigenvalues, mtse, sd, taper_order, tapers)
  end subroutine local_spectrum


  subroutine spec_sphere 
    ! Combine vorticity and coordinate data on triangles into single vectors on rank 0 and compute spectrum
    
    implicit none
    
    integer                       :: d, j, k, l, n_loc
    integer, dimension(n_process) :: displs, n_glo
    logical, parameter            :: hex = .false.

    ! Fill up grid to level l and inverse wavelet transform onto the uniform grid at level l
    l = level_fill
    call fill_up_grid_and_IWT (l)
    call compute_all_nodes

    do k = k_min, k_max
       if (rank == 0) write (6,'(a,i3,a,i6,a,f10.2,a)') "Energy spectrum of vertical layer ", k, &
            " at checkpoint ", cp_idx, " at ", time/DAY, " days"
       ! Vorticity on triangles
       do d = 1, size(grid)
          velo  => sol(S_VELO,k)%data(d)%elts
          vort  => grid(d)%vort%elts
          do j = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (cal_vort, grid(d), grid(d)%lev(l)%elts(j), z_null, -1, 1)
          end do
          call apply_to_penta_d (post_vort, grid(d), l, z_null)
          nullify (velo, vort)
       end do

       if (.not. hex) then
          nmax  = 20 * 4**l                               ! total number of triangles
          n_loc = 2 * 4**(l - DOMAIN_LEVEL) * size(grid)  ! number of triangles on each rank
       end if

       ! Vorticity on hexagons
       if (hex) then
          do d = 1, size(grid)
             vort => grid(d)%press_lower%elts
             do j = 1, grid(d)%lev(l)%length
                call apply_onescale_to_patch (vort_triag_to_hex, grid(d), grid(d)%lev(l)%elts(j), z_null, -1, 1)
             end do
             nullify (vort)
          end do
          nmax  = 4**l*10 + 2                             ! total number of nodes
          n_loc = 4**(l - DOMAIN_LEVEL) * size(grid) + 2  ! room for the nodes on each rank and the poles
       end if
       allocate (data_loc(n_loc), lat_loc(n_loc), lon_loc(n_loc)); data_loc = 0d0; lat_loc = 0d0; lon_loc = 0d0
       allocate (data(nmax), lat(nmax), lon(nmax));  data = 0d0; lat = 0d0; lon = 0d0

       ! Store data for spherical harmonics transform
       idata_loc = 0

       if (hex) then
          call apply_to_pole (define_data_hex_pole, l, z_null, 1, .false.) ! on the rank that owns the pole
          call apply_onescale (define_data_hex, l, z_null, 0, 0)
       else
          call apply_onescale (define_data_tri, l, z_null, 0, 0)
       end if
       n_loc = idata_loc

       ! Collect data lengths and compute displacements on rank 0
       call MPI_Gather (n_loc, 1, MPI_INTEGER, n_glo, 1, MPI_INTEGER, 0, MPI_COMM_WORLD)
       if (rank==0) then
          displs(1) = 0
          do j = 2, n_process
             displs(j) = displs(j-1) + n_glo(j-1)
          end do
       end if

       ! Gather data of different lengths onto rank 0
       call mpi_gatherv (data_loc, n_loc, MPI_DOUBLE_PRECISION, data, n_glo, displs, MPI_DP, 0, MPI_COMM_WORLD)
       call mpi_gatherv (lat_loc,  n_loc, MPI_DOUBLE_PRECISION, lat,  n_glo, displs, MPI_DP, 0, MPI_COMM_WORLD)
       call mpi_gatherv (lon_loc,  n_loc, MPI_DOUBLE_PRECISION, lon,  n_glo, displs, MPI_DP, 0, MPI_COMM_WORLD)

       ! Calculate spherical harmonics power spectrum on rank 0
       if (rank == 0) call spectrum_sphere ("vort_lsq", k)
       deallocate (data, lat, lon, data_loc, lat_loc, lon_loc)
    end do
  end subroutine spec_sphere


  subroutine spectrum_sphere (data_type, k)
    !  Uses shtools routine SHExpandDH to expand data at irregularly spaced grid points on the sphere using a least squares inversion and then
    !  the power spectrum is calculated using SHPowerSpectrum or SHPowerSpectrumDensity. For a given spherical harmonic degree l,
    !
    !  cilm : output, real(dp), dimension (2, lmax+1, lmax+1)
    !  The real spherical harmonic coefficients of the function. The coefficients C1lm and C2lm refer to the cosine (Clm) and sine (Slm) coefficients,
    !  respectively, with Clm=cilm(1,l+1,m+1) and Slm=cilm(2,l+1,m+1).
    !
    !  lmax : input, integer
    !  The maximum spherical harmonic bandwidth of the input grid, which is n/2-1.
    !  If the optional parameter lmax_calc is not specified, this corresponds to the maximum spherical harmonic degree of the output coefficients cilm.
    ! 
    !  exitstatus: output, optional, integer
    !  If present, instead of executing a STOP when an error is encountered, the variable exitstatus will be returned describing the error.
    !  0 = No errors; 1 = Improper dimensions of input array; 2 = Improper bounds for input variable; 3 = Error allocating memory; 4 = File IO error.
    !
    !    pspectrum : output, real(dp), dimension (lmax+1)
    !    pspectrum(l) = Sum_{i=1}^2 Sum_{m=0}^l cilm(i, l+1, m+1)**2

    implicit none
    
    integer,      intent(in) :: k
    character(*), intent(in) :: data_type

    integer                                  :: ierr, j, lmax
    real(dp), dimension(:),      allocatable :: pspectrum
    real(dp), dimension (:,:,:), allocatable :: cilm
    character(4)                             :: var_file1, var_file2

    ! Find spherical harmonics for irregularly spaced data
    lmax = floor (sqrt(dble(nmax)) - 1)
    write (6,'(a,i4)') "Maximum spherical harmonic degree for overdetermined least-squares inversion = ", lmax
    allocate (cilm(2,lmax+1,lmax+1), pspectrum(lmax+1))
    
    ! SHTOOLS takes latitude and longitude in degrees; lat and lon are in radians (cart2sph)
    call SHExpandLSQ (cilm, data, lat/DEG, lon/DEG, nmax, lmax, norm=1, exitstatus=ierr)
    if (ierr /= 0) write(6,'(a,i1,a)') "Error status = ", ierr, " for routine SHExpandLSQ"

    ! Calculate power spectrum
    call SHPowerSpectrum (cilm, lmax, pspectrum, exitstatus=ierr)
    if (ierr /= 0) write(6,'(a,i1,a)') "Error status = ", ierr, " for routine SHPowerSpectrum"

    write (var_file1, '(i4.4)') cp_idx
    write (var_file2, '(i4.4)') k
    open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_spec', &
         form="FORMATTED", status="REPLACE")
    do j = 1, lmax+1 ! degree j-1
       write (10,'(i4,1x,es10.4)') j-1, pspectrum(j) / (4*MATH_PI*radius**2)
       write (6,'(i4,1x,es10.4)')  j-1, pspectrum(j) / (4*MATH_PI*radius**2)
    end do
    close (10)

    if (local_spec) then
       open (unit=10, file=trim(run_id)//'_'//var_file1//'_'//var_file2//'_'//trim(data_type)//'_local_spec', &
            form="FORMATTED", status="REPLACE")

       ! Determine the spherical-harmonic bandwidth needed to achieve specified concentration factor
       lwin = SHFindLWin (theta0*DEG, angular_order, concentration)

       ! Compute local spectrum and associated error
       call local_spectrum (cilm, lmax)
    end if
    deallocate (cilm, pspectrum)
  end subroutine spectrum_sphere


  subroutine cleanup
    
    implicit none
    
    character(:), allocatable :: cmd

    ! Delete intermediate files
    if (cp_beg /= cp_end) then
       cmd = 'rm -f ' // trim(run_id) // '_[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9][0-9]*spec'
       call execute_command_line (cmd)
    end if

    ! Compress output
    cmd = 'ls -1 ' // trim(run_id) // '*_spec | gtar caf ' // trim(run_id) // '_spec.tgz -T - --remove-files'
    call execute_command_line (cmd)
  end subroutine cleanup
end program






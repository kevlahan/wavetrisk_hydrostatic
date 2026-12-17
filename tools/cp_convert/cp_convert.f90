program cp_convert
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Checkpoint converter (M3.2): converts a 160-Domain checkpoint of the legacy grid (param_J5: ROOT_LEVEL 4,
  !   MIN_LEVEL 5) to a 640-Domain checkpoint of the computational-root grid (param_J5_640: ROOT_LEVEL = MIN_LEVEL = 5),
  !   which the 640 build reads with its normal read_checkpoint_directory and restart.
  !
  !   Built in place of test/climate/climate.f90 (TEST_CASE=climate, PARAM=param_J5), as tools/j5_root.
  !   Run it in a directory holding the legacy checkpoint <run_id>_checkpoint_<resume>.bin[.zst] and grids/, with the
  !   legacy run's parameter file (run_id, resume = the checkpoint to convert; time_end, dt_write and CP_EVERY are not
  !   used), on 1 to 160 tasks:
  !      mpirun -n 160 cp_convert simple.in
  !   Output, in directory $CP_CONVERT_OUT (default "converted", created beforehand):
  !      <run_id>_checkpoint_<resume>.bin.zst  the 640-Domain checkpoint (give the 640 run the same run_id and resume)
  !      <run_id>_checkpoint_<resume>.dir.txt  its directory: new id, legacy id and child, load, offset, bytes
  !   CP_CONVERT_DUMP=1 also writes the restart state of every node (cpstate-<rank>, cpstate-pole-<rank> and
  !   cpstate-meta.txt in the working directory) for comparison with a run restarted from either checkpoint.
  !
  !   1. Restart exactly as legacy does (main_mod restart; its steps are called here in the same order so that the
  !      checkpoint's tree can be recorded between them): init_basic, init_structures, load_adapt_mpi,
  !      adapt (set_thresholds, .false.), then the inverse transform from max (level_start-1, ROOT_LEVEL).
  !   2. Right after load_adapt_mpi, serialize the subtree of each J5 patch as the 640 build's dump_domain does from
  !      MIN_LEVEL on: per patch, level by level, the wavelets as loaded, then its children's required flags as loaded.
  !      The J5 patch's wavelets (relative to the J4 scaffold) fill the 640 root patch's wavelets, as the 640 build
  !      computes them from its virtual J4. Patches that adapt adds at the restart are left out: the 640 restart adds
  !      them again from the same masks, as legacy's restart did.
  !   3. After the inverse transform, write the record of each new Domain: header (clocks, remap phase and thresholds
  !      as loaded), pole values and root patch values (legacy's restarted J5 values), then the records of step 2.
  !   4. Write the directory: global ids from the j5_root mapping, loads (domain_load restricted to the nodes and
  !      edges of the J5 patch and its descendants, after the restart), offsets and sizes; CP_VERSION 3 for a
  !      version 3 checkpoint, else 2 (the version the legacy restart reads it as).
  !   A version 3 checkpoint holds the state before its step's vertical remap; the restart takes the remap decision
  !   after the inverse transform. The converter stops before that decision (step 1), so the new checkpoint keeps the
  !   remap flag and the size of the step taken as loaded, and the 640 restart takes the same decision.
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use mpi_f08
  use iso_fortran_env, only : int8, int64

  use kind_mod,   only : dp
  use shared_mod, only : ADJZONE, EDGE, MULT, N_BDRY, N_CHDRN, N_GLO_DOMAIN, N_SUB_DOM, N_SUB_DOM_PER_DIM, N_VARIABLE, &
       NORTHWEST, POLE, ROOT_LEVEL, SOUTHEAST, cp_idx, iremap, istep_cumul, itime, iwrite, level_start, min_level, &
       NCAR_topo, resume, scalars, threshold, vert_diffuse, zlevels, zmax, zmin
  use shared_mod, only : DAY, JOULE, KELVIN, KG, KM, METRE, RAD, SECOND, &
       Hdim, Ldim, Mudim, Pdim, Tdim, Tempdim, Thetadim, Udim, &
       adapt_dt, c_g, c_p, c_s, c_v, compressible, default_thresholds, gamma, grav_accel, &
       kappa, log_min_mass, max_depth, omega, p_0, physics_model, physics_type, R_d, radius, &
       ref_density, ref_density_air, run_id, time, uniform, wave_speed

  use adapt_mod,           only : adapt
  use arch_mod,            only : comm, cp_load, finalize, glo_id, init_arch_mod, n_process, rank
  use checkpoint_mod,      only : load_adapt_mpi, loaded_version, read_checkpoint_directory, remap_pending
  use comm_mpi_mod,        only : init_comm_mpi_mod
  use domain_mod,          only : chd_offs, get_offs_Domain, grid, idx, sol, tke, wav_coeff, wav_tke
  use init_mod,            only : dump, set_thresholds
  use main_mod,            only : init_basic, init_structures
  use NCAR_topo_mod,       only : load_topo
  use patch_mod,           only : PATCH_SIZE
  use std_atm_profile_mod, only : std_surf_pres
  use wavelet_mod,         only : inverse_scalar_transform, inverse_wavelet_transform
#ifdef PHYSICS
  use init_physics_mod,    only : convecAdj_model, diurnal, init_soil_grid, obliquity, radiation_model, soil_model, &
       turbulence_model
#endif
  use test_case_mod,       only : assign_functions, dz, initialize_seed, read_test_case_parameters, T_0, topo_test, u_0

  implicit none

  ! The 640-Domain checkpoint layout (checkpoint_mod with N_GLO_DOMAIN = 640)
  integer,        parameter :: NEW_DOMAINS = 640
  integer(int64), parameter :: CP_MAGIC    = int (z'5741564554524953', int64)
  integer(int64), parameter :: LOAD_POS    = 24_int64
  integer(int64), parameter :: OFFSET_POS  = LOAD_POS   + 4_int64 * NEW_DOMAINS
  integer(int64), parameter :: NBYTES_POS  = OFFSET_POS + 8_int64 * NEW_DOMAINS
  integer(int64), parameter :: DATA_POS    = NBYTES_POS + 8_int64 * NEW_DOMAINS

  integer                     :: d, c, n_new
  integer                     :: istep0, iwrite0, iremap0
  integer(int64)              :: out_version                     ! 3 for a version 3 checkpoint, else 2
  logical                     :: pending0                        ! remap flag as loaded (version 3)
  real(dp)                    :: dt_taken0 = 0.0_dp              ! size of the step taken before the save (version 3)
  integer(int64)              :: itime0
  real(dp)                    :: time0
  real(dp),       allocatable :: threshold0(:,:)
  integer,        allocatable :: pnew(:,:), dnew(:,:)            ! (child, local Domain): J5 patch and its new global id
  integer(int64), allocatable :: tree_pos(:,:), tree_len(:,:)   ! records of step 2 in the tree scratch stream
  integer                     :: u_tree
  character(:),   allocatable :: out_dir
  logical                     :: state_dump

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    Parameters as test/climate/climate.f90
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call init_arch_mod
  call init_comm_mpi_mod
  call read_test_case_parameters

  adapt_dt                 = .true.
  if (physics_type == "Held_Suarez") adapt_dt = .false.
  compressible             = .true.
  default_thresholds       = .false.
  log_min_mass             = .true.
  topo_test                = .false.
  uniform                  = .false.
  if (.not. topo_test) physics_model = .true.
#ifdef PHYSICS
  obliquity                = 23.5_dp
  convecAdj_model          = .true.
  diurnal                  = .true.
  soil_model               = .true.
  radiation_model          = .true.
  turbulence_model         = .true.
#endif
  c_p                      = 1004     * JOULE/(KG*KELVIN)
  grav_accel               = 9.8      * METRE/SECOND**2
  omega                    = 7.292e-5 * RAD/SECOND
  R_d                      = 287      * JOULE/(KG*KELVIN)
  radius                   = 6371     * KM
  ref_density              = ref_density_air
  T_0                      = 285      * KELVIN
  u_0                      =  30      * METRE/SECOND
  c_v                      = c_p - R_d
  gamma                    = c_p / c_v
  kappa                    = R_d / c_p
  max_depth                = R_d * T_0 / grav_accel
  dz                       = max_depth / dble (zlevels)
  c_s                      = sqrt (gamma * (R_d * T_0) )
  c_g                      = sqrt (grav_accel * max_depth)
  wave_speed               = max (c_g, c_s)
  call std_surf_pres (0.0_dp, p_0)
  Tdim                     = 1  * DAY
  Ldim                     = u_0 * Tdim
  Hdim                     = max_depth
  Pdim                     = p_0
  Tempdim                  = T_0
  Mudim                    = ref_density * dz
  Thetadim                 = ref_density * dz * Tempdim
  Udim                     = u_0

  call assign_functions
  call initialize_seed

  if (N_GLO_DOMAIN /= 160 .or. ROOT_LEVEL /= 4 .or. min_level /= 5 .or. PATCH_SIZE /= 4) &
       error stop 'cp_convert: build with PARAM=param_J5 (160 Domains, ROOT_LEVEL 4, MIN_LEVEL 5, PATCH_SIZE 4)'
  if (resume < 0) error stop 'cp_convert: resume (the checkpoint to convert) must be >= 0'

  call get_setting ('CP_CONVERT_OUT', 'converted', out_dir)
  block
    character(:), allocatable :: s
    call get_setting ('CP_CONVERT_DUMP', '0', s)
    state_dump = s == '1'
  end block

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    1. Legacy restart (main_mod initialize with resume >= 0, then restart; deallocate_structures has nothing to free)
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#ifdef PHYSICS
  if (physics_model .and. physics_type == "Simple") call init_soil_grid ! sets zmin (soil layers are in the checkpoint)
#endif
  cp_idx = resume
  call read_checkpoint_directory (cp_idx)

  call init_basic
  call init_structures
  call load_adapt_mpi (cp_idx, dt_taken0)

  ! Clocks, remap phase and thresholds as loaded (restart later recomputes itime from time)
  istep0  = istep_cumul
  time0   = time
  itime0  = itime
  iwrite0 = iwrite
  iremap0 = iremap
  threshold0 = threshold
  pending0 = remap_pending
  out_version = merge (3_int64, 2_int64, loaded_version >= 3_int64)

  ! 2. The checkpoint's tree below each J5 patch, as loaded
  n_new = 4 * size(grid)
  allocate (pnew(4,size(grid)), dnew(4,size(grid)), tree_pos(4,size(grid)), tree_len(4,size(grid)))
  open (newunit = u_tree, status = 'scratch', form = 'unformatted', access = 'stream', action = 'readwrite')
  do d = 1, size(grid)
     call j5_children (d, pnew(:,d), dnew(:,d))
     do c = 1, 4
        call write_tree (u_tree, d, pnew(c,d), tree_pos(c,d), tree_len(c,d))
     end do
  end do

  if (NCAR_topo) call load_topo
  call adapt (set_thresholds, .false.)
  call inverse_wavelet_transform (wav_coeff, sol, jmin_in=max (level_start-1, ROOT_LEVEL))
  if (vert_diffuse) call inverse_scalar_transform (wav_tke, tke, jmin_in=max (level_start-1, ROOT_LEVEL))

  if (state_dump) call dump_state ('cpstate')

  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !    3.-4. 640-Domain records and checkpoint file
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call write_converted
  close (u_tree)

  if (rank == 0) write (6,'(a)') 'cp_convert: done'
  call finalize

contains

  subroutine get_setting (name, default, value)
    character(*),              intent(in)  :: name, default
    character(:), allocatable, intent(out) :: value
    character(4096) :: buf
    integer         :: n, rc

    call get_environment_variable (name, buf, length=n, status=rc)
    if (rc == 0 .and. n > 0) then
       value = trim (buf(1:n))
    else if (rc == 1 .or. (rc == 0 .and. n == 0)) then
       value = default
    else
       error stop 'cp_convert: cannot read an environment setting'
    end if
  end subroutine get_setting


  subroutine j5_children (d, p, dn)
    ! The J5 patches of local Domain d and the ids of the 640-Domain grid Domains they become (tools/j5_root): sub-Domain
    ! (i0,j0) of a lozenge's 4x4 becomes (2 i0 + ci, 2 j0 + cj) of its 8x8, child c sitting at chd_offs(:,c)
    integer, intent(in)  :: d
    integer, intent(out) :: p(4), dn(4)
    integer :: c, d_glo, i0, j0, loz, split

    d_glo = glo_id(rank+1, d)
    loz   = d_glo / N_SUB_DOM
    split = modulo (d_glo, N_SUB_DOM)
    i0    = modulo (split, N_SUB_DOM_PER_DIM)
    j0    = split / N_SUB_DOM_PER_DIM
    do c = 1, 4
       p(c)  = grid(d)%patch%elts(1+1)%children(c)
       if (p(c) <= 0) error stop 'cp_convert: legacy root patch without a J5 child'
       if (grid(d)%patch%elts(p(c)+1)%level /= min_level) error stop 'cp_convert: root child is not at MIN_LEVEL'
       dn(c) = 4*N_SUB_DOM*loz + 2*N_SUB_DOM_PER_DIM * (2*j0 + chd_offs(2,c)/(PATCH_SIZE/2)) &
            + 2*i0 + chd_offs(1,c)/(PATCH_SIZE/2)
    end do
  end subroutine j5_children


  subroutine write_tree (u, d, p5, pos, nbytes)
    ! Levels MIN_LEVEL and finer of the subtree of J5 patch p5 as the 640 build's dump_domain writes a Domain whose
    ! root patch is p5: level by level, each patch's wavelets and then its children's required flags, children in
    ! the order of their parents (the order in which load_domains_stream creates them)
    integer,        intent(in)  :: u, d, p5
    integer(int64), intent(out) :: pos, nbytes

    integer              :: c, ibeg, iend, j, k, n_cur, n_next, p, p_chd, v
    integer, allocatable :: cur(:), next(:)
    integer(int64)       :: p1
    logical              :: required(N_CHDRN)

    inquire (unit=u, pos=pos)
    allocate (cur(grid(d)%patch%length), next(grid(d)%patch%length))
    n_cur = 1 ; cur(1) = p5
    do while (n_cur > 0)
       n_next = 0
       do j = 1, n_cur
          p = cur(j)
          do k = zmin, zmax
             do v = 1, N_VARIABLE
                ibeg = MULT(v)*grid(d)%patch%elts(p+1)%elts_start + 1
                iend = ibeg + MULT(v)*PATCH_SIZE**2 - 1
                write (u) wav_coeff(v,k)%data(d)%elts(ibeg:iend)
             end do
          end do
          if (vert_diffuse) then
             do k = 1, zlevels
                ibeg = grid(d)%patch%elts(p+1)%elts_start + 1
                iend = ibeg + PATCH_SIZE**2 - 1
                write (u) wav_tke(k)%data(d)%elts(ibeg:iend)
             end do
          end if
          do c = 1, N_CHDRN
             p_chd = grid(d)%patch%elts(p+1)%children(c)
             required(c) = p_chd > 0 ! load_domains_stream creates a child exactly when its flag is set
             if (required(c)) then
                n_next = n_next + 1
                next(n_next) = p_chd
             end if
          end do
          write (u) required
       end do
       cur(1:n_next) = next(1:n_next)
       n_cur = n_next
    end do
    inquire (unit=u, pos=p1)
    nbytes = p1 - pos
  end subroutine write_tree


  subroutine write_header (u)
    ! dump_domain's header (CP_VERSION 2 or 3) with the clocks, remap phase, remap flag, size of the step taken and
    ! thresholds as loaded
    integer, intent(in) :: u
    integer(int64) :: p0, p1

    write (u) istep0
    write (u) time0
    write (u) itime0
    write (u) iwrite0
    write (u) iremap0
    if (out_version >= 3_int64) then
       write (u) merge (1, 0, pending0)
       write (u) dt_taken0
    end if
    write (u) threshold0
    inquire (unit=u, pos=p0)
    call dump (u)
    inquire (unit=u, pos=p1)
    if (p1 /= p0) error stop 'cp_convert: test-case checkpoint data is not supported (climate writes none)'
  end subroutine write_header


  subroutine write_root (u, d, p5)
    ! Pole values and root patch values of the new Domain whose root patch is J5 patch p5 of Domain d, as the 640
    ! build's dump_domain writes them at ROOT_LEVEL = 5: the restarted legacy J5 values
    integer, intent(in) :: u, d, p5

    integer :: cc, ibeg, iend, id, k, v
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    ! Poles (apply_to_pole_d order: SOUTHEAST, then NORTHWEST); a corner child of a pole Domain holds the pole
    do cc = SOUTHEAST, NORTHWEST, 2
       if (.not. grid(d)%penta(cc)) cycle
       if (grid(d)%neigh(cc) /= POLE) cycle
       if (grid(d)%patch%elts(1+1)%children(cc-4) /= p5) cycle
       call get_offs_Domain (grid(d), p5, offs, dims)
       if (cc == NORTHWEST) then
          id = idx (0, PATCH_SIZE, offs, dims) + 1
       else
          id = idx (PATCH_SIZE, 0, offs, dims) + 1
       end if
       do k = zmin, zmax
          do v = scalars(1), scalars(2)
             write (u) sol(v,k)%data(d)%elts(id)
          end do
       end do
       if (vert_diffuse) then
          do k = 1, zlevels
             write (u) tke(k)%data(d)%elts(id)
          end do
       end if
    end do

    ! Root patch
    do k = zmin, zmax
       do v = 1, N_VARIABLE
          ibeg = MULT(v)*grid(d)%patch%elts(p5+1)%elts_start + 1
          iend = ibeg + MULT(v)*PATCH_SIZE**2 - 1
          write (u) sol(v,k)%data(d)%elts(ibeg:iend)
       end do
    end do
    if (vert_diffuse) then
       do k = 1, zlevels
          ibeg = grid(d)%patch%elts(p5+1)%elts_start + 1
          iend = ibeg + PATCH_SIZE**2 - 1
          write (u) tke(k)%data(d)%elts(ibeg:iend)
       end do
    end if
  end subroutine write_root


  integer function subtree_load (d, p5) result(load)
    ! domain_load (comm_mod) restricted to the nodes and edges of J5 patch p5 and its descendants after the restart
    ! (domain_load also counts the halo copies a Domain holds)
    integer, intent(in) :: d, p5

    integer              :: c, e, i, id, j, n_cur, n_next, p, q
    integer              :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    integer, allocatable :: cur(:), next(:)

    load = 0
    allocate (cur(grid(d)%patch%length), next(grid(d)%patch%length))
    n_cur = 1 ; cur(1) = p5
    do while (n_cur > 0)
       n_next = 0
       do q = 1, n_cur
          p = cur(q)
          call get_offs_Domain (grid(d), p, offs, dims)
          do j = 0, PATCH_SIZE-1
             do i = 0, PATCH_SIZE-1
                id = idx (i, j, offs, dims)
                if (abs (grid(d)%mask_n%elts(id+1)) > ADJZONE) load = load + 1
                do e = 1, EDGE
                   if (abs (grid(d)%mask_e%elts(EDGE*id+e)) > ADJZONE) load = load + 1
                end do
             end do
          end do
          do c = 1, N_CHDRN
             if (grid(d)%patch%elts(p+1)%children(c) > 0) then
                n_next = n_next + 1
                next(n_next) = grid(d)%patch%elts(p+1)%children(c)
             end if
          end do
       end do
       cur(1:n_next) = next(1:n_next)
       n_cur = n_next
    end do
  end function subtree_load


  subroutine write_converted
    ! Serialize the new Domains of this rank, gather the directory and write the file from rank 0 (as dump_adapt_mpi
    ! and publish_checkpoint), verify it, then compress it as the model does
    integer, parameter :: CHUNK = 1048576

    integer                     :: i, ierr, n, r, u, unit, rc, launch
    integer                     :: gid_loc(n_new), load_loc(n_new), from_loc(n_new)
    integer(int64)              :: off_loc(n_new), len_loc(n_new)
    integer(int64)              :: p0, p1, bytes, rank_bytes, rank_disp, pos, fsize
    integer(int64)              :: header(3)
    integer                     :: counts(n_process), displs(n_process)
    integer,        allocatable :: gid_all(:), load_all(:), from_all(:)
    integer(int64), allocatable :: off_all(:), len_all(:)
    integer                     :: dir_load(NEW_DOMAINS), dir_from(NEW_DOMAINS), rd_load(NEW_DOMAINS)
    integer(int64)              :: dir_off(NEW_DOMAINS), dir_len(NEW_DOMAINS), rd_off(NEW_DOMAINS), rd_len(NEW_DOMAINS)
    integer(int8),  allocatable :: buf(:), scratch(:)
    logical                     :: seen(NEW_DOMAINS), valid, all_valid
    character(4)                :: cp4
    character(:),   allocatable :: base, filename
    type(MPI_Status)            :: status

    flush (u_tree)
    open (newunit = u, status = 'scratch', form = 'unformatted', access = 'stream', action = 'readwrite')
    i = 0
    do d = 1, size(grid)
       do c = 1, 4
          i = i + 1
          inquire (unit=u, pos=p0)
          call write_header (u)
          call write_root (u, d, pnew(c,d))
          allocate (buf(tree_len(c,d)))
          read (u_tree, pos=tree_pos(c,d)) buf
          write (u) buf
          deallocate (buf)
          inquire (unit=u, pos=p1)
          gid_loc(i)  = dnew(c,d)
          load_loc(i) = subtree_load (d, pnew(c,d))
          from_loc(i) = 4*glo_id(rank+1,d) + c - 1
          off_loc(i)  = p0 - 1_int64
          len_loc(i)  = p1 - p0
       end do
    end do
    inquire (unit=u, pos=p1)
    rank_bytes = p1 - 1_int64

    rank_disp = 0_int64
    call MPI_Exscan (rank_bytes, rank_disp, 1, MPI_INTEGER8, MPI_SUM, comm, ierr)
    if (rank == 0) rank_disp = 0_int64
    off_loc = DATA_POS + rank_disp + off_loc

    ! Directory on rank 0
    call MPI_Gather (n_new, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, comm, ierr)
    if (rank == 0) then
       displs(1) = 0
       do r = 2, n_process
          displs(r) = displs(r-1) + counts(r-1)
       end do
       if (sum (counts) /= NEW_DOMAINS) error stop 'cp_convert: new Domain count is not 640'
       allocate (gid_all(NEW_DOMAINS), load_all(NEW_DOMAINS), from_all(NEW_DOMAINS), off_all(NEW_DOMAINS), &
            len_all(NEW_DOMAINS))
    else
       allocate (gid_all(0), load_all(0), from_all(0), off_all(0), len_all(0))
    end if
    call MPI_Gatherv (gid_loc,  n_new, MPI_INTEGER,  gid_all,  counts, displs, MPI_INTEGER,  0, comm, ierr)
    call MPI_Gatherv (load_loc, n_new, MPI_INTEGER,  load_all, counts, displs, MPI_INTEGER,  0, comm, ierr)
    call MPI_Gatherv (from_loc, n_new, MPI_INTEGER,  from_all, counts, displs, MPI_INTEGER,  0, comm, ierr)
    call MPI_Gatherv (off_loc,  n_new, MPI_INTEGER8, off_all,  counts, displs, MPI_INTEGER8, 0, comm, ierr)
    call MPI_Gatherv (len_loc,  n_new, MPI_INTEGER8, len_all,  counts, displs, MPI_INTEGER8, 0, comm, ierr)
    if (rank == 0) then
       seen = .false.
       do i = 1, NEW_DOMAINS
          if (gid_all(i) < 0 .or. gid_all(i) >= NEW_DOMAINS) error stop 'cp_convert: new id out of range'
          if (seen(gid_all(i)+1)) error stop 'cp_convert: duplicate new id'
          if (len_all(i) < 24_int64) error stop 'cp_convert: record too short'
          seen(gid_all(i)+1) = .true.
          dir_load(gid_all(i)+1) = load_all(i)
          dir_off(gid_all(i)+1)  = off_all(i)
          dir_len(gid_all(i)+1)  = len_all(i)
          dir_from(gid_all(i)+1) = from_all(i)
       end do
       if (.not. all (seen)) error stop 'cp_convert: new ids missing'
    end if

    ! Rank-local payload
    allocate (buf(rank_bytes), scratch(CHUNK))
    if (rank_bytes > 0) then
       flush (u)
       read (u, pos=1) buf
    end if
    close (u)

    write (cp4,'(i4.4)') cp_idx
    base     = trim (run_id) // '_checkpoint_' // cp4
    filename = out_dir // '/' // base // '.bin'

    ! One writer, as publish_checkpoint
    if (rank == 0) then
       open (newunit = unit, file = filename, status = 'replace', access = 'stream', form = 'unformatted', &
            action = 'write')
       write (unit) CP_MAGIC, out_version, int (NEW_DOMAINS, int64), dir_load, dir_off, dir_len
       write (unit) buf
       do r = 1, n_process-1
          call MPI_Recv (bytes, 1, MPI_INTEGER8, r, 0, comm, status)
          do pos = 1, bytes, CHUNK
             n = int (min (int (CHUNK, int64), bytes-pos+1))
             call MPI_Recv (scratch, n, MPI_BYTE, r, 0, comm, status)
             write (unit) scratch(:n)
          end do
       end do
       close (unit)
    else
       bytes = size (buf, kind=int64)
       call MPI_Send (bytes, 1, MPI_INTEGER8, 0, 0, comm)
       do pos = 1, bytes, CHUNK
          n = int (min (int (CHUNK, int64), bytes-pos+1))
          call MPI_Send (buf(pos:pos+n-1), n, MPI_BYTE, 0, 0, comm)
       end do
    end if
    call MPI_Barrier (comm)

    ! Verify: header and directory, file size, and every rank's bytes
    open (newunit = unit, file = filename, status = 'old', access = 'stream', form = 'unformatted', action = 'read')
    valid = .true.
    if (rank == 0) then
       inquire (unit=unit, size=fsize)
       read (unit, iostat=rc) header, rd_load, rd_off, rd_len
       valid = rc == 0
       if (valid) valid = all (header == [CP_MAGIC, out_version, int (NEW_DOMAINS, int64)]) .and. &
            all (rd_load == dir_load) .and. all (rd_off == dir_off) .and. all (rd_len == dir_len) .and. &
            fsize == DATA_POS + sum (dir_len)
    end if
    do pos = 1, size (buf, kind=int64), CHUNK
       n = int (min (int (CHUNK, int64), size (buf, kind=int64)-pos+1))
       read (unit, pos=DATA_POS+rank_disp+pos, iostat=rc) scratch(:n)
       if (rc /= 0) valid = .false.
       if (valid) valid = all (scratch(:n) == buf(pos:pos+n-1))
    end do
    close (unit)
    call MPI_Allreduce (valid, all_valid, 1, MPI_LOGICAL, MPI_LAND, comm)
    if (.not. all_valid) error stop 'cp_convert: written checkpoint failed byte verification'

    if (rank == 0) then
       ! Compress as publish_checkpoint (zstd -1), check the round trip, keep only the .zst (the 640 reader takes it)
       call execute_command_line ('zstd -q -1 -f -o '//filename//'.zst -- '//filename//' && zstd -q -d -c -- '// &
            filename//'.zst | cmp -s - '//filename, cmdstat=launch, exitstat=rc)
       if (launch /= 0 .or. rc /= 0) error stop 'cp_convert: zstd compression or its check failed'
       open (newunit = unit, file = filename, status = 'old')
       close (unit, status = 'delete')

       open (newunit = unit, file = out_dir // '/' // base // '.dir.txt', status = 'replace', action = 'write')
       write (unit,'(a,i0,a)') '# new_id legacy_id child load offset nbytes (CP_VERSION ', out_version, &
            ', 640 Domains; from ' // base // ', 160 Domains)'
       do i = 1, NEW_DOMAINS
          write (unit,'(i4,1x,i4,1x,i2,1x,i10,1x,i14,1x,i12)') i-1, dir_from(i)/4, modulo (dir_from(i), 4) + 1, &
               dir_load(i), dir_off(i), dir_len(i)
       end do
       close (unit)

       write (6,'(a,i0,a,i0,a)') 'cp_convert: wrote ' // filename // '.zst (', DATA_POS + sum (dir_len), &
            ' bytes uncompressed, ', NEW_DOMAINS, ' Domains)'
       write (6,'(a,i0,a,i0,a,i0,a,l1,a,es23.16)') 'cp_convert: CP_VERSION ', out_version, ', step ', istep0, &
            ', remap phase ', iremap0, ', remap flag ', pending0, ', step taken ', dt_taken0
       write (6,'(a,i0,a,i0)') 'cp_convert: new loads sum ', sum (int (dir_load, int64)), &
            ', legacy loads sum ', sum (int (cp_load, int64))
       write (6,'(a,i0,1x,i0,a,f8.3)') 'cp_convert: new loads min max ', minval (dir_load), maxval (dir_load), &
            ', max/mean ', maxval (dir_load) / (sum (real (dir_load, dp)) / NEW_DOMAINS)
    end if
    call MPI_Barrier (comm)
  end subroutine write_converted


  subroutine dump_state (prefix)
    ! Restart state for gate C0 (identical to the gate driver's dump_state): every node in the interior of every
    ! patch at levels level_start..level_end, keyed by level and coordinates, with sol and wav_coeff at every layer
    ! zmin..zmax (mass, temp and the three edge velocities each), the node and edge masks, and tke and wav_tke if
    ! vert_diffuse (prefix-<rank>); the pole values at every level from level_start (prefix-pole-<rank>)
    use shared_mod, only : level_end, S_MASS, S_TEMP, S_VELO
    character(*), intent(in) :: prefix

    integer               :: cc, e, i, id, j, jj, k, l, m, n_pole, n_rec, p, p_par, uf, up
    integer               :: offs(N_BDRY+1), dims(2,N_BDRY+1)
    real(dp), allocatable :: rec(:), prec(:)
    character(128)        :: fname

    n_rec  = 4 + 10*(zmax-zmin+1) + 4
    n_pole = 4 + 2*(zmax-zmin+1)
    if (vert_diffuse) then
       n_rec  = n_rec + 2*zlevels
       n_pole = n_pole + zlevels
    end if
    allocate (rec(n_rec), prec(n_pole))
    if (rank == 0) then
       open (newunit = uf, file = prefix//'-meta.txt', status = 'replace', action = 'write')
       write (uf,'(a,6(1x,i0))') 'nrec npole zmin zmax zlevels vert_diffuse', n_rec, n_pole, zmin, zmax, zlevels, &
            merge (1, 0, vert_diffuse)
       close (uf)
    end if
    write (fname,'(a,a,i4.4)') prefix, '-', rank
    open (newunit = uf, file = trim (fname), access = 'stream', form = 'unformatted', status = 'replace')
    write (fname,'(a,a,i4.4)') prefix, '-pole-', rank
    open (newunit = up, file = trim (fname), access = 'stream', form = 'unformatted', status = 'replace')
    do d = 1, size(grid)
       do l = level_start, level_end
          do j = 1, grid(d)%lev(l)%length
             p = grid(d)%lev(l)%elts(j)
             call get_offs_Domain (grid(d), p, offs, dims)
             do jj = 0, PATCH_SIZE-1
                do i = 0, PATCH_SIZE-1
                   id = idx (i, jj, offs, dims)
                   rec(1)   = l
                   rec(2:4) = [grid(d)%node%elts(id+1)%x, grid(d)%node%elts(id+1)%y, grid(d)%node%elts(id+1)%z]
                   m = 4
                   do k = zmin, zmax
                      rec(m+1) = sol(S_MASS,k)%data(d)%elts(id+1)
                      rec(m+2) = sol(S_TEMP,k)%data(d)%elts(id+1)
                      rec(m+3:m+5) = [(sol(S_VELO,k)%data(d)%elts(EDGE*id+e), e = 1, EDGE)]
                      rec(m+6) = wav_coeff(S_MASS,k)%data(d)%elts(id+1)
                      rec(m+7) = wav_coeff(S_TEMP,k)%data(d)%elts(id+1)
                      rec(m+8:m+10) = [(wav_coeff(S_VELO,k)%data(d)%elts(EDGE*id+e), e = 1, EDGE)]
                      m = m + 10
                   end do
                   rec(m+1) = grid(d)%mask_n%elts(id+1)
                   rec(m+2:m+4) = [(real (grid(d)%mask_e%elts(EDGE*id+e), dp), e = 1, EDGE)]
                   m = m + 4
                   if (vert_diffuse) then
                      do k = 1, zlevels
                         rec(m+1) = tke(k)%data(d)%elts(id+1)
                         rec(m+2) = wav_tke(k)%data(d)%elts(id+1)
                         m = m + 2
                      end do
                   end if
                   write (uf) rec
                end do
             end do
          end do
       end do
       ! Poles: the corner chain from the root patch, as apply_to_pole_d
       do cc = SOUTHEAST, NORTHWEST, 2
          if (.not. grid(d)%penta(cc)) cycle
          if (grid(d)%neigh(cc) /= POLE) cycle
          p = 1
          do while (p > 0)
             p_par = p
             p = grid(d)%patch%elts(p_par+1)%children(cc-4)
             l = grid(d)%patch%elts(p_par+1)%level
             if (l < level_start) cycle
             call get_offs_Domain (grid(d), p_par, offs, dims)
             if (cc == NORTHWEST) then
                id = idx (0, PATCH_SIZE, offs, dims)
             else
                id = idx (PATCH_SIZE, 0, offs, dims)
             end if
             prec(1)   = l
             prec(2:4) = [grid(d)%node%elts(id+1)%x, grid(d)%node%elts(id+1)%y, grid(d)%node%elts(id+1)%z]
             m = 4
             do k = zmin, zmax
                prec(m+1) = sol(S_MASS,k)%data(d)%elts(id+1)
                prec(m+2) = sol(S_TEMP,k)%data(d)%elts(id+1)
                m = m + 2
             end do
             if (vert_diffuse) then
                do k = 1, zlevels
                   prec(m+1) = tke(k)%data(d)%elts(id+1)
                   m = m + 1
                end do
             end if
             write (up) prec
          end do
       end do
    end do
    close (uf)
    close (up)
  end subroutine dump_state
end program cp_convert

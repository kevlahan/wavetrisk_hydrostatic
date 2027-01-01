module checkpoint_mod

  ! Provides checkpointing routines

  use iso_c_binding, only: c_char, c_f_pointer, c_int, c_loc, c_null_char
  use mpi_f08
  use iso_fortran_env, only: error_unit, int8, int64

  use kind_mod,   only : dp
  use shared_mod, only : ROOT_LEVEL
  use shared_mod, only : MIN_LEVEL_PATCH ! first patch at MIN_LEVEL (1: computational root)
  use shared_mod, only : ADJZONE, EDGE, ZERO
  use shared_mod, only : N_BDRY,  N_CHDRN, N_VARIABLE, MULT, cp_idx, iremap, istep_cumul, itime, iwrite, level_end, &
     min_level, max_level, NORTHWEST, POLE, SOUTHEAST, n_glo_domain, run_id, scalars, threshold, time, vert_diffuse, &
     zmin, zmax, zlevels, NONE, z_null
  
  use arch_mod,         only : abort_run, barrier, comm, glo_id, n_process, owner, rank, cp_load, cp_nbytes
  use comm_mod,         only : domain_load
  use comm_mpi_mod,     only : Halo_Rows, update_bdry
  use domain_mod,       only : Domain, Float_Field, get_offs_Domain, grid, idx, is_penta, sol, tke, wav_coeff, wav_tke
  use domain_ops_mod,   only : apply_interscale_d, apply_to_pole_d 
  use init_mod,         only : dump, load
  use mask_mod,         only : stored
  use patch_mod,        only : PATCH_SIZE
  use refine_patch_mod, only : check_child_required, check_pole_rings, pole_ring_exists, pole_ring_required, pole_rings_on, &
       supp_refresh, post_refine, refine_patch1, refine_patch2
  use save_index_mod,   only : index_checkpoint
  use wavelet_mod,      only : MAX_BLOCK, Restrict_scalar, set_block

  implicit none 

  private
  public :: CP_KEPT, CP_PHASE, CP_VERSION, dump_adapt_mpi, load_adapt_mpi, loaded_version, read_checkpoint_directory, mem_regrid


  ! Magic number identifying a WAVETRISK checkpoint file.
  ! (ASCII encoding of the first eight characters of WAVETRISK)
  integer(int64), parameter :: CP_MAGIC = &
       int(z'5741564554524953', int64)

  ! Number of the checkpoint file layout, stored in the file header (not a WAVETRISK version). This build writes
  ! checkpoints (layout 7) and reads them and those of layouts 6 and 1; any other number is refused.
  ! Legacy checkpoint, layout 1 (WAVETRISK 2.6 and earlier): the domain record holds the clock (step, time, ticks,
  ! output counter), no vertical remap phase (WAVETRISK_LEGACY_IREMAP gives it, see validate_clocks) and no MIN_LEVEL
  ! values: the restart rebuilds MIN_LEVEL from the root, exact only to round-off.
  ! Checkpoint, layout 6: the domain record adds, after the clock, the remap phase, and, in a layout whose root is
  ! below MIN_LEVEL (MIN_LEVEL_PATCH > 1), after the coarsest-scale solution the live MIN_LEVEL values (the Domain's
  ! MIN_LEVEL patches and its pole nodes at MIN_LEVEL), so a save and its restart change no value (a computational
  ! root, MIN_LEVEL_PATCH = 1, holds them already). A checkpoint is the state at the end of a step (time_step): nothing
  ! is pending.
  ! Checkpoint, layout 7: each patch's record adds, after its wavelets, the masks of the active and the adjacent zone. The
  ! adapt sets them from the wavelets before it drops the others, and the drop changes the kept velocity wavelets
  ! (velo_projection_mod), so the saved wavelets do not give them back. A restart from layouts 6 and 1 sets them from the wavelets.
  integer(int64), parameter :: CP_VERSION = 7_int64
  integer(int64), parameter :: CP_PHASE   = 6_int64 ! the first layout with the remap phase and the MIN_LEVEL values
  integer(int64), parameter :: CP_KEPT    = 7_int64 ! the first layout with the masks
  integer(int64), protected :: loaded_version = CP_VERSION

  ! Absolute byte offset of each global domain within the checkpoint file.
  integer(int64), allocatable :: cp_offset(:)


  ! True if the restart .bin file was temporarily decompressed
  ! from the persistent .bin.zst checkpoint.
  logical :: cp_temporary_bin = .false.
  character(:), allocatable :: prepared_file
  integer :: prepared_id = -1

  ! The rank's serialized Domains, built in memory by dump_adapt_mpi (formerly in a scratch stream, then read back):
  ! payload(1:payload_len) holds what unformatted stream writes of the same items give, their internal representation
  ! in order
  integer(int8), allocatable :: payload(:)
  integer(int64)             :: payload_len = 0_int64

  ! The regrid (main.f90, regrid): dump_adapt_mpi (in_memory) keeps the rank's payload, every rank's payload displacement
  ! and the Domain owners at the dump; load_adapt_mpi then takes each of its Domains' records from the owner at the dump
  ! by MPI_Alltoallv (load_from_memory), not from a shared file. No checkpoint is written, compressed or exported (only a
  ! task-local scratch file holds the test case's data)
  logical                     :: mem_regrid = .false.
  integer(int8),  allocatable :: mem_payload(:)
  integer(int64), allocatable :: mem_disp(:)
  integer,        allocatable :: mem_owner(:)

  interface put
     module procedure put_int, put_int64, put_real, put_reals, put_reals2, put_logicals
  end interface put

  ! Size of the fixed checkpoint header (magic number, version,
  ! number of global domains).
  integer(int64), parameter :: CP_HEADER_BYTES = 24_int64

  ! Byte offset of the domain load array in the checkpoint file.
  integer(int64), parameter :: CP_LOAD_POS = &
       CP_HEADER_BYTES

  ! Byte offset of the domain offset array in the checkpoint file.
  integer(int64), parameter :: CP_OFFSET_POS = &
       CP_LOAD_POS + &
       int(storage_size(0)/8, int64) * int(N_GLO_DOMAIN, int64)

  ! Byte offset of the domain size array in the checkpoint file.
  integer(int64), parameter :: CP_NBYTES_POS = &
       CP_OFFSET_POS + &
       8_int64 * int(N_GLO_DOMAIN, int64)

  ! Byte offset of the serialized domain data.
  integer(int64), parameter :: CP_DATA_POS = &
       CP_NBYTES_POS + &
       8_int64 * int(N_GLO_DOMAIN, int64)

  logical, allocatable :: pole_keep(:,:) ! corner patches at the poles that the save keeps (pole, level)
  
contains


  subroutine dump_adapt_mpi (id, prepare_load, in_memory)
    ! Serialize local domains and stream their buffers to one filesystem writer.
    ! Verify the compressed archive against the directory and the original
    ! rank-local buffers before atomically publishing it on the same filesystem.
    ! With prepare_load, for a caller that loads this checkpoint next (write_checkpoint's restart), the verified
    ! uncompressed file (the archive decompressed, checked byte by byte) is kept as the file load_adapt_mpi reads and
    ! deletes, instead of being deleted here and decompressed again by the load.
    !
    ! NOTE: Checkpoint generation modifies the adaptive grid structure
    ! by deleting patches that are not required in the adjacent zone.

    implicit none

    integer,  intent(in) :: id
    logical,  intent(in), optional :: prepare_load
    logical,  intent(in), optional :: in_memory ! the regrid: keep the records in memory for load_adapt_mpi, no file

    integer :: d, k, n
    integer :: fid
    integer :: ierr
    character(:), allocatable :: stage
    logical                   :: keep_stage

    integer(int64) :: patch_bytes, room
    integer(int64) :: rank_bytes
    integer(int64) :: rank_disp

    integer,        allocatable :: gid_loc(:)
    integer,        allocatable :: load_loc(:)
    integer(int64), allocatable :: off_loc(:)
    integer(int64), allocatable :: len_loc(:)

    character(4)              :: cp4
    character(:), allocatable :: filename


    ! ---------------------------------------------------------------
    ! Prepare checkpoint data
    ! ---------------------------------------------------------------

    call update_bdry ( &
         wav_coeff(scalars(1):scalars(2),zmin:zmax), &
         NONE, 964, rows=[Halo_Rows (2, 2)])

    if (vert_diffuse) then
       call update_bdry (wav_tke, NONE, 965, rows=Halo_Rows (2, 2))
    end if


    ! The pole rule (HALO RULES, rule 7): decide once, from all five Domains, which corner patches at the poles are saved
    ! The kept set and its flux-restriction support flags on the current masks, for check_child_required below
    call supp_refresh

    if (allocated (pole_keep)) deallocate (pole_keep)
    allocate (pole_keep(2,min_level-1:max_level))
    pole_keep = pole_ring_required ()

    ! Restrict physical solution to coarsest scale.
    !
    ! Only when the root is the non-computational scaffold below MIN_LEVEL (legacy): the restart
    ! rebuilds MIN_LEVEL from it. A computational root (MIN_LEVEL_PATCH = 1) is written as it is:
    ! restricting the level above onto it would overwrite live MIN_LEVEL values, so a save would
    ! change the solution (M3.0, 15 Dec 2026).

    if (MIN_LEVEL_PATCH > 1) then
       n = MAX_BLOCK/(scalars(2)-scalars(1)+1) ! layers in a block of scalars
       do d = 1, size(grid)

          do k = 1, zmax-zmin+1, n
             call set_block (sol(scalars(1):scalars(2),:), wav_coeff(scalars(1):scalars(2),:), k, d)
             call apply_interscale_d (Restrict_scalar, grid(d), ROOT_LEVEL, z_null, 0, 1)
          end do

          if (vert_diffuse) then
             do k = 1, zlevels, MAX_BLOCK
                call set_block (tke, wav_tke, k, d)
                call apply_interscale_d (Restrict_scalar, grid(d), ROOT_LEVEL, z_null, 0, 1)
             end do
          end if

       end do
    end if


    ! ---------------------------------------------------------------
    ! Serialize all locally owned domains into memory (payload)
    ! ---------------------------------------------------------------

    allocate(gid_loc(size(grid)))
    allocate(load_loc(size(grid)))
    allocate(off_loc(size(grid)))
    allocate(len_loc(size(grid)))

    ! Room for every patch's data (with a root below MIN_LEVEL, the MIN_LEVEL patches twice: values and wavelets) and 64 KiB more
    ! per Domain, a bound that is rarely exceeded: no reallocation. Pages not written are not touched
    patch_bytes = patch_record_bytes (CP_VERSION)
    room = 1048576_int64
    do d = 1, size(grid)
       room = room + 65536_int64 + grid(d)%patch%length * patch_bytes
       if (MIN_LEVEL_PATCH > 1) room = room + grid(d)%lev(min_level)%length * patch_bytes
    end do
    allocate (payload(room))
    payload_len = 0_int64

    ! Only the test case's data (dump) passes through this scratch stream
    open( &
         newunit=fid, &
         status='scratch', &
         form='unformatted', &
         access='stream', &
         action='readwrite')


    do d = 1, size(grid)

       gid_loc(d)  = glo_id(rank+1,d)
       load_loc(d) = domain_load(grid(d))

       ! Offset of this domain in the rank's payload
       off_loc(d) = payload_len

       ! Complete stage-2 domain serialization.
       call dump_domain(fid, d)

       len_loc(d) = payload_len - off_loc(d)

    end do

    close(fid)


    ! Total rank-local serialized payload size.

    rank_bytes = payload_len


    ! ---------------------------------------------------------------
    ! Determine global payload offsets
    ! ---------------------------------------------------------------

    rank_disp = 0_int64

    call MPI_Exscan( &
         rank_bytes, rank_disp, &
         1, MPI_INTEGER8, MPI_SUM, &
         comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("dump_adapt_mpi: MPI_Exscan failed")
    end if

    ! MPI_Exscan receive value is undefined on rank zero.
    if (rank == 0) rank_disp = 0_int64


    ! Convert domain offsets from rank-local stream offsets to
    ! absolute byte offsets in the shared checkpoint file.

    off_loc = CP_DATA_POS + rank_disp + off_loc


    ! ---------------------------------------------------------------
    ! Construct global checkpoint directory
    ! ---------------------------------------------------------------

    call build_checkpoint_directory( &
         gid_loc, load_loc, off_loc, len_loc)


    ! build_checkpoint_directory allocates cp_* on every rank but
    ! fills them only on rank zero.  Broadcast the completed
    ! directory so distribute_grid/load_adapt_mpi can use it
    ! immediately without rereading the checkpoint.

    call MPI_Bcast( &
         cp_load, N_GLO_DOMAIN, MPI_INTEGER, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("dump_adapt_mpi: cp_load broadcast failed")
    end if

    call MPI_Bcast( &
         cp_offset, N_GLO_DOMAIN, MPI_INTEGER8, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("dump_adapt_mpi: cp_offset broadcast failed")
    end if

    call MPI_Bcast( &
         cp_nbytes, N_GLO_DOMAIN, MPI_INTEGER8, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("dump_adapt_mpi: cp_nbytes broadcast failed")
    end if


    ! Payloads over 2 GiB per rank are not supported, as before
    if (rank_bytes > int(huge(0),int64)) then
       call stop_all ("dump_adapt_mpi: rank checkpoint buffer too large")
    end if


    if (present(in_memory)) then
       if (in_memory) then ! the regrid: the load takes the records from memory
          if (allocated(mem_disp)) deallocate(mem_disp)
          allocate(mem_disp(0:n_process-1))
          call MPI_Allgather(rank_disp, 1, MPI_INTEGER8, mem_disp, 1, MPI_INTEGER8, comm, ierr)
          if (ierr /= MPI_SUCCESS) call stop_all ("dump_adapt_mpi: rank_disp allgather failed")
          mem_owner = owner
          if (allocated(mem_payload)) deallocate(mem_payload)
          call move_alloc(payload, mem_payload)
          loaded_version = CP_VERSION
          mem_regrid = .true.
          deallocate(gid_loc, load_loc, off_loc, len_loc)
          return
       end if
    end if

    ! ---------------------------------------------------------------
    ! Create shared checkpoint file
    ! ---------------------------------------------------------------

    write(cp4,'(i4.4)') id

    filename = &
         trim(run_id) // "_checkpoint_" // cp4 // ".bin"


    call temporary_file(filename, stage)
    keep_stage = .false.
    if (present(prepare_load)) keep_stage = prepare_load
    call publish_checkpoint(filename, stage, payload(1:payload_len), rank_disp, keep_stage)
    call index_checkpoint(id)
    loaded_version = CP_VERSION
    if (keep_stage) then
       if (allocated(prepared_file)) then ! a file prepared for another load: not read now
          if (cp_temporary_bin .and. rank == 0) call delete_file(prepared_file)
          deallocate(prepared_file)
       end if
       prepared_file    = stage
       prepared_id      = id
       cp_temporary_bin = .true.
    end if

    deallocate(payload)

    deallocate(gid_loc)
    deallocate(load_loc)
    deallocate(off_loc)
    deallocate(len_loc)

  end subroutine dump_adapt_mpi


  subroutine build_checkpoint_directory (gid_loc, load_loc, off_loc, len_loc)

    ! Gather global-domain IDs, loads, offsets and serialized sizes
    ! onto rank zero and construct checkpoint directory arrays in
    ! global-domain order.
    !
    ! cp_load, cp_offset and cp_nbytes are allocated on ALL ranks
    ! here so that dump_adapt_mpi can broadcast them immediately
    ! after this routine returns.

    implicit none

    integer,        intent(in) :: gid_loc(:)
    integer,        intent(in) :: load_loc(:)
    integer(int64), intent(in) :: off_loc(:)
    integer(int64), intent(in) :: len_loc(:)

    integer :: sz
    integer :: n_tot
    integer :: ierr
    integer :: i, r, gid

    integer :: rcounts(n_process)
    integer :: displs(n_process)

    integer, allocatable :: gid_glo(:)
    integer, allocatable :: load_recv(:)

    integer(int64), allocatable :: off_recv(:)
    integer(int64), allocatable :: len_recv(:)

    logical, allocatable :: seen(:)


    ! ---------------------------------------------------------------
    ! Allocate checkpoint directory arrays on every rank
    ! ---------------------------------------------------------------

    if (allocated(cp_load))   deallocate(cp_load)
    if (allocated(cp_offset)) deallocate(cp_offset)
    if (allocated(cp_nbytes)) deallocate(cp_nbytes)

    allocate(cp_load(N_GLO_DOMAIN))
    allocate(cp_offset(N_GLO_DOMAIN))
    allocate(cp_nbytes(N_GLO_DOMAIN))

    ! Initialize for easier debugging.  Only rank zero fills them
    ! before the subsequent broadcasts.

    cp_load   = 0
    cp_offset = 0_int64
    cp_nbytes = 0_int64


    ! ---------------------------------------------------------------
    ! Gather number of domains contributed by each rank
    ! ---------------------------------------------------------------

    sz = size(gid_loc)

    call MPI_Gather( &
         sz, 1, MPI_INTEGER, &
         rcounts, 1, MPI_INTEGER, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("build_checkpoint_directory: MPI_Gather failed")
    end if


    ! ---------------------------------------------------------------
    ! Construct Gatherv receive layout
    ! ---------------------------------------------------------------

    if (rank == 0) then

       displs(1) = 0

       do r = 2, n_process
          displs(r) = displs(r-1) + rcounts(r-1)
       end do

       n_tot = sum(rcounts)

       if (n_tot /= N_GLO_DOMAIN) then
          write(*,'(A,I0,A,I0)') &
               "build_checkpoint_directory: expected ", &
               N_GLO_DOMAIN, &
               " domains, received ", &
               n_tot

          call stop_all ("build_checkpoint_directory: invalid checkpoint directory")
       end if

       allocate(gid_glo(n_tot))
       allocate(load_recv(n_tot))
       allocate(off_recv(n_tot))
       allocate(len_recv(n_tot))

    else

       ! Receive arguments are ignored on non-root ranks.
       rcounts = 0
       displs  = 0

       allocate(gid_glo(0))
       allocate(load_recv(0))
       allocate(off_recv(0))
       allocate(len_recv(0))

    end if


    ! ---------------------------------------------------------------
    ! Gather global-domain IDs
    ! ---------------------------------------------------------------

    call MPI_Gatherv( &
         gid_loc, sz, MPI_INTEGER, &
         gid_glo, rcounts, displs, MPI_INTEGER, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("build_checkpoint_directory: gid MPI_Gatherv failed")
    end if


    ! ---------------------------------------------------------------
    ! Gather domain loads
    ! ---------------------------------------------------------------

    call MPI_Gatherv( &
         load_loc, sz, MPI_INTEGER, &
         load_recv, rcounts, displs, MPI_INTEGER, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("build_checkpoint_directory: load MPI_Gatherv failed")
    end if


    ! ---------------------------------------------------------------
    ! Gather absolute checkpoint offsets
    ! ---------------------------------------------------------------

    call MPI_Gatherv( &
         off_loc, sz, MPI_INTEGER8, &
         off_recv, rcounts, displs, MPI_INTEGER8, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("build_checkpoint_directory: offset MPI_Gatherv failed")
    end if


    ! ---------------------------------------------------------------
    ! Gather serialized byte lengths
    ! ---------------------------------------------------------------

    call MPI_Gatherv( &
         len_loc, sz, MPI_INTEGER8, &
         len_recv, rcounts, displs, MPI_INTEGER8, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("build_checkpoint_directory: length MPI_Gatherv failed")
    end if


    ! ---------------------------------------------------------------
    ! Construct global-domain ordered directory on rank zero
    ! ---------------------------------------------------------------

    if (rank == 0) then

       allocate(seen(N_GLO_DOMAIN))

       seen = .false.

       do i = 1, n_tot

          gid = gid_glo(i)

          if (gid < 0 .or. gid >= N_GLO_DOMAIN) then

             write(*,'(A,I0)') &
                  "build_checkpoint_directory: invalid gid ", gid

             call stop_all ("build_checkpoint_directory: invalid checkpoint directory")

          end if


          if (seen(gid+1)) then

             write(*,'(A,I0)') &
                  "build_checkpoint_directory: duplicate gid ", gid

             call stop_all ("build_checkpoint_directory: invalid checkpoint directory")

          end if


          if (len_recv(i) <= 0_int64) then

             write(*,'(A,I0,A,I0)') &
                  "build_checkpoint_directory: domain ", gid, &
                  " has invalid byte count ", len_recv(i)

             call stop_all ("build_checkpoint_directory: invalid checkpoint directory")

          end if


          cp_load(gid+1)   = load_recv(i)
          cp_offset(gid+1) = off_recv(i)
          cp_nbytes(gid+1) = len_recv(i)

          seen(gid+1) = .true.

       end do


       if (.not. all(seen)) then
          call stop_all ("build_checkpoint_directory: one or more domains missing")
       end if

       deallocate(seen)

    end if


    ! ---------------------------------------------------------------
    ! Cleanup temporary gather arrays
    ! ---------------------------------------------------------------

    deallocate(gid_glo)
    deallocate(load_recv)
    deallocate(off_recv)
    deallocate(len_recv)

  end subroutine build_checkpoint_directory


  subroutine temporary_file(filename, path)
    character(*), intent(in) :: filename
    character(:), allocatable, intent(out) :: path
    character(kind=c_char,len=len(filename)+8) :: template
    integer(c_int) :: fd, mask, rc
    interface
       function mkstemp(name) bind(C) result(descriptor)
         import c_char, c_int
         character(c_char) :: name(*)
         integer(c_int) :: descriptor
       end function
       function c_close(descriptor) bind(C,name='close') result(rc)
         import c_int
         integer(c_int), value :: descriptor
         integer(c_int) :: rc
       end function
       function c_umask(mask) bind(C,name='umask') result(old)
         import c_int
         integer(c_int), value :: mask
         integer(c_int) :: old
       end function
       function c_chmod(name,mode) bind(C,name='chmod') result(rc)
         import c_char, c_int
         character(c_char), intent(in) :: name(*)
         integer(c_int), value :: mode
         integer(c_int) :: rc
       end function
    end interface

    if (rank == 0) then
       template = filename//'.XXXXXX'//c_null_char
       fd = mkstemp(template)
       if (fd < 0) call stop_all ('cannot create checkpoint staging file')
       if (c_close(fd) /= 0) call stop_all ('cannot close checkpoint staging file')

       ! mkstemp gives the file to its owner only. A checkpoint gets the permissions of any new file (rw-rw-rw- less the
       ! umask); its compressed copy takes them over. umask can only be read by setting it
       mask = iand (c_umask (0_c_int), 511_c_int)
       rc   = c_umask (mask)
       rc   = c_chmod (template, iand (438_c_int, not (mask)))
       if (rc /= 0) call stop_all ('cannot set the permissions of the checkpoint staging file')
    end if
    call MPI_Bcast(template,len(template),MPI_CHARACTER,0,comm)
    path = template(:len(template)-1)
  end subroutine temporary_file


  function shell_path(path) result(quoted)
    character(*), intent(in) :: path
    character(:), allocatable :: quoted
    integer :: i
    quoted = "'"
    do i = 1,len(path)
       if (path(i:i) == "'") then
          quoted = quoted // "'" // achar(92) // "''"
       else
          quoted = quoted // path(i:i)
       end if
    end do
    quoted = quoted // "'"
  end function shell_path


  subroutine run_zstd(command)
    character(*), intent(in) :: command
    integer :: launch, rc
    ! cmdstat and exitstat are intent(inout): libgfortran reads their values on entry and writes back only a changed
    ! status, so they must be defined before the call (Valgrind Memcheck: uninitialised value at the rc test below)
    launch = 0
    rc     = 0
    call execute_command_line('zstd -q '//command,cmdstat=launch,exitstat=rc)
    if (launch /= 0) call stop_all ('cannot start zstd')
    if (rc /= 0) call stop_all ('checkpoint zstd operation failed')
  end subroutine run_zstd


  subroutine delete_file(path)
    character(*), intent(in) :: path
    integer :: unit
    open(newunit=unit,file=path,status='old',access='stream',form='unformatted')
    close(unit,status='delete')
  end subroutine delete_file


  subroutine publish_checkpoint(filename,stage,buf,disp,keep_stage)
    ! keep_stage: leave the verified uncompressed file (stage) in place for the load that follows
    character(*), intent(in) :: filename, stage
    integer(int8), intent(in) :: buf(:)
    integer(int64), intent(in) :: disp
    logical, intent(in) :: keep_stage
    integer, parameter :: chunk = 1048576
    integer(int8), allocatable :: scratch(:)
    integer(int64) :: header(3), offsets(N_GLO_DOMAIN), sizes(N_GLO_DOMAIN), bytes
    integer :: loads(N_GLO_DOMAIN), r, unit, rc, n
    integer(int64) :: pos
    type(MPI_Status) :: status
    logical :: valid, all_valid

    allocate(scratch(chunk))
    ! One filesystem client owns every write, including shared partial NFS pages.
    if (rank == 0) then
       open(newunit=unit,file=stage,status='old',access='stream',form='unformatted',action='write',iostat=rc)
       call check_write(rc)
       write(unit,iostat=rc) CP_MAGIC, CP_VERSION, int(N_GLO_DOMAIN,int64), cp_load, cp_offset, cp_nbytes
       call check_write(rc)
       write(unit,iostat=rc) buf
       call check_write(rc)
       do r=1,n_process-1
          call MPI_Recv(bytes,1,MPI_INTEGER8,r,0,comm,status)
          do pos=1,bytes,chunk
             n=int(min(int(chunk,int64),bytes-pos+1))
             call MPI_Recv(scratch,n,MPI_BYTE,r,0,comm,status)
             write(unit,iostat=rc) scratch(:n)
             call check_write(rc)
          end do
       end do
       close(unit,iostat=rc) ! the last buffered bytes are written here
       call check_write(rc)
       ! -T4: zstd's output does not depend on its thread count (checked for v1.5.5 on bb and v1.5.7: same archive bytes
       ! for -T0, -T1, -T4 and the default), so threads only shorten the time all other ranks wait here
       call run_zstd('-1 -T4 -o '//shell_path(stage//'.zst')//' -- '//shell_path(stage))
       call run_zstd('-df -o '//shell_path(stage)//' -- '//shell_path(stage//'.zst'))
    else
       bytes=size(buf,kind=int64)
       call MPI_Send(bytes,1,MPI_INTEGER8,0,0,comm)
       do pos=1,bytes,chunk
          n=int(min(int(chunk,int64),bytes-pos+1))
          call MPI_Send(buf(pos:pos+n-1),n,MPI_BYTE,0,0,comm)
       end do
    end if

    call MPI_Barrier(comm)
    open(newunit=unit,file=stage,status='old',access='stream',form='unformatted',action='read',iostat=rc)
    if (rc /= 0) call stop_all('cannot read back the checkpoint: '//stage)
    valid=.true.
    if (rank == 0) then
       inquire(unit=unit,size=bytes)
       read(unit,iostat=rc) header, loads, offsets, sizes
       valid=rc==0
       if (valid) valid=all(header==[CP_MAGIC,CP_VERSION,int(N_GLO_DOMAIN,int64)]) .and. &
            all(loads==cp_load) .and. all(offsets==cp_offset) .and. all(sizes==cp_nbytes) .and. &
            bytes==CP_DATA_POS+sum(cp_nbytes)
    end if
    do pos=1,size(buf,kind=int64),chunk
       n=int(min(int(chunk,int64),size(buf,kind=int64)-pos+1))
       read(unit,pos=CP_DATA_POS+disp+pos,iostat=rc) scratch(:n)
       if (rc/=0) valid=.false.
       if (valid) valid=all(scratch(:n)==buf(pos:pos+n-1))
    end do
    close(unit)
    call MPI_Allreduce(valid,all_valid,1,MPI_LOGICAL,MPI_LAND,comm)
    if (.not. all_valid) then
       if (rank == 0) then
          call delete_file(stage//'.zst')
          call delete_file(stage)
       end if
       call MPI_Barrier(comm)
       call stop_all ('checkpoint archive failed byte verification before publication')
    end if
    if (rank==0) then
       call rename(stage//'.zst',filename//'.zst',rc)
       if (rc/=0) call stop_all ('cannot publish verified checkpoint')
       if (.not. keep_stage) call delete_file(stage)
    end if
    call MPI_Barrier(comm)
  contains
    subroutine check_write(status)
      integer, intent(in) :: status

      if (status /= 0) call stop_all('cannot write the checkpoint (disk full or over quota?): '//stage)
    end subroutine check_write
  end subroutine publish_checkpoint


  subroutine prepare_checkpoint_file(id,filename)
    integer,intent(in) :: id
    character(:),allocatable,intent(out) :: filename
    character(:),allocatable :: base
    character(4) :: cp4
    write(cp4,'(i4.4)') id
    base=trim(run_id)//'_checkpoint_'//cp4//'.bin'
    if (rank==0) inquire(file=base//'.zst',exist=cp_temporary_bin)
    call MPI_Bcast(cp_temporary_bin,1,MPI_LOGICAL,0,comm)
    if (cp_temporary_bin) then
       call temporary_file(base,filename)
       if (rank==0) call run_zstd('-df -o '//shell_path(filename)//' -- '//shell_path(base//'.zst'))
       call MPI_Barrier(comm)
    else
       filename=base
    end if
  end subroutine prepare_checkpoint_file


  subroutine read_checkpoint_directory (id)
    implicit none

    integer, intent(in) :: id

    integer :: ierr
    integer :: error_len

    character(len=MPI_MAX_ERROR_STRING) :: error_string

    type(MPI_File)   :: fh
    type(MPI_Status) :: status

    integer(int64) :: header(3)

    character(:), allocatable :: filename


    ! Ensure that the uncompressed checkpoint exists.  If only the
    ! .bin.zst file exists, rank zero creates a temporary .bin file.

    if (allocated(prepared_file)) then
       if (cp_temporary_bin .and. rank == 0) call delete_file(prepared_file)
       deallocate(prepared_file)
    end if
    call prepare_checkpoint_file(id, filename)


    ! ---------------------------------------------------------------
    ! Open checkpoint
    ! ---------------------------------------------------------------

    call MPI_File_open( &
         comm, filename, MPI_MODE_RDONLY, &
         MPI_INFO_NULL, fh, ierr)

    if (ierr /= MPI_SUCCESS) then
       call MPI_Error_string(ierr, error_string, error_len)
       write(*,'(A,I0,A,A)') &
            'rank ', rank, ': read_checkpoint_directory MPI_File_open: ', &
            error_string(1:error_len)
       write(*,'(A,I0,A,A,A)') &
            'rank ', rank, ': filename = "', trim(filename), '"'
       call stop_all ("read_checkpoint_directory: MPI_File_open failed")
    end if


    ! ---------------------------------------------------------------
    ! Allocate checkpoint directory
    ! ---------------------------------------------------------------

    if (allocated(cp_load))   deallocate(cp_load)
    if (allocated(cp_offset)) deallocate(cp_offset)
    if (allocated(cp_nbytes)) deallocate(cp_nbytes)

    allocate(cp_load(N_GLO_DOMAIN))
    allocate(cp_offset(N_GLO_DOMAIN))
    allocate(cp_nbytes(N_GLO_DOMAIN))


    ! ---------------------------------------------------------------
    ! Rank zero reads checkpoint header and directory
    ! ---------------------------------------------------------------

    if (rank == 0) then

       call MPI_File_read_at( &
            fh, &
            int(0, MPI_OFFSET_KIND), &
            header, 3, MPI_INTEGER8, &
            status, ierr)

       if (ierr /= MPI_SUCCESS) then
          call stop_all ("read_checkpoint_directory: header read failed")
       end if

       if (header(1) /= CP_MAGIC) then
          call stop_all ("read_checkpoint_directory: bad checkpoint magic")
       end if

       if (all (header(2) /= [1_int64, CP_PHASE, CP_VERSION])) then
          write (0,'(a,i0,a)') 'read_checkpoint_directory: checkpoint version ', header(2), &
               ' is not supported: this build reads checkpoints (versions 7 and 6) and legacy checkpoints (version 1)'
          call stop_all ("read_checkpoint_directory: unsupported version")
       end if

       if (header(3) /= int(N_GLO_DOMAIN, int64)) then
          call stop_all ("read_checkpoint_directory: wrong domain count")
       end if

       call MPI_File_read_at( &
            fh, &
            int(CP_LOAD_POS, MPI_OFFSET_KIND), &
            cp_load, N_GLO_DOMAIN, MPI_INTEGER, &
            status, ierr)

       if (ierr /= MPI_SUCCESS) then
          call stop_all ("read_checkpoint_directory: load read failed")
       end if

       call MPI_File_read_at( &
            fh, &
            int(CP_OFFSET_POS, MPI_OFFSET_KIND), &
            cp_offset, N_GLO_DOMAIN, MPI_INTEGER8, &
            status, ierr)

       if (ierr /= MPI_SUCCESS) then
          call stop_all ("read_checkpoint_directory: offset read failed")
       end if

       call MPI_File_read_at( &
            fh, &
            int(CP_NBYTES_POS, MPI_OFFSET_KIND), &
            cp_nbytes, N_GLO_DOMAIN, MPI_INTEGER8, &
            status, ierr)

       if (ierr /= MPI_SUCCESS) then
          call stop_all ("read_checkpoint_directory: nbytes read failed")
       end if

    end if


    ! ---------------------------------------------------------------
    ! Close checkpoint
    ! ---------------------------------------------------------------

    call MPI_File_close(fh, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("read_checkpoint_directory: MPI_File_close failed")
    end if


    ! ---------------------------------------------------------------
    ! Broadcast checkpoint directory
    ! ---------------------------------------------------------------

    if (rank == 0) loaded_version = header(2)
    call MPI_Bcast(loaded_version, 1, MPI_INTEGER8, 0, comm)
    prepared_file = filename
    prepared_id = id

    call MPI_Bcast( &
         cp_load, N_GLO_DOMAIN, MPI_INTEGER, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("read_checkpoint_directory: cp_load broadcast failed")
    end if

    call MPI_Bcast( &
         cp_offset, N_GLO_DOMAIN, MPI_INTEGER8, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("read_checkpoint_directory: cp_offset broadcast failed")
    end if

    call MPI_Bcast( &
         cp_nbytes, N_GLO_DOMAIN, MPI_INTEGER8, &
         0, comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("read_checkpoint_directory: cp_nbytes broadcast failed")
    end if

  end subroutine read_checkpoint_directory


  pure integer(int64) function patch_record_bytes (version)
    ! Bytes of one patch in a Domain's record, in layout version: its wavelets, its masks (layout 7) and which children it has
    integer(int64), intent(in) :: version

    patch_record_bytes = &
         8_int64 * PATCH_SIZE**2 * (sum (MULT(1:N_VARIABLE)) * (zmax-zmin+1) + merge (zlevels, 0, vert_diffuse)) + 4_int64 * N_CHDRN
    if (version >= CP_KEPT) patch_record_bytes = patch_record_bytes + 4_int64 * ((1 + EDGE) * PATCH_SIZE**2 + 2)
  end function patch_record_bytes


  subroutine stop_all (message)
    ! Ends the run on every rank. An error met by one rank alone must not leave the others waiting in MPI: a plain error stop
    ! ends only its own process, and the launcher need not end the rest. MPI_Abort may return: this rank stops in any case
    character(*), intent(in) :: message

    write (error_unit,'(a,i0,2a)') 'rank ', rank, ': ', message
    flush (error_unit)
    call abort_run
    error stop
  end subroutine stop_all


  subroutine dump_domain (fid, d)
    ! Append Domain d's record to the payload
    implicit none

    integer,  intent(in) :: fid      ! scratch stream for the test case's data
    integer,  intent(in) :: d

    integer :: c, ibeg, iend, j, k
    integer :: l, p_chd, p_lev, p_par, v

    logical, dimension(1:N_CHDRN) :: required
    integer                       :: cp

    integer(int64)             :: p0, p1
    integer(int8), allocatable :: bytes(:)

    ! Checkpoint-global/model state.

    call put (istep_cumul)
    call put (time)
    call put (itime)
    call put (iwrite)
    call put (iremap)
    call put (threshold)

    ! Test-case data: dump writes it to a unit; its bytes are copied from there
    inquire(unit=fid, pos=p0)
    call dump(fid)
    inquire(unit=fid, pos=p1)
    if (p1 > p0) then
       allocate (bytes(p1-p0))
       flush(fid)
       read(fid, pos=p0) bytes
       call put_bytes (bytes)
       deallocate (bytes)
    end if

    ! Coarsest-scale solution.
    call apply_to_pole_d ( &
         write_scalar, grid(d), ROOT_LEVEL, z_null, fid, .true.)

    p_par = 1

    do k = zmin, zmax
       do v = 1, N_VARIABLE

          ibeg = MULT(v)*grid(d)%patch%elts(p_par+1)%elts_start + 1
          iend = ibeg + MULT(v)*PATCH_SIZE**2 - 1

          call put (sol(v,k)%data(d)%elts(ibeg:iend))

       end do
    end do

    if (vert_diffuse) then

       do k = 1, zlevels

          ibeg = grid(d)%patch%elts(p_par+1)%elts_start + 1
          iend = ibeg + PATCH_SIZE**2 - 1

          call put (tke(k)%data(d)%elts(ibeg:iend))

       end do

    end if

    ! The live MIN_LEVEL values (a root below MIN_LEVEL): the Domain's MIN_LEVEL patches and its pole nodes at
    ! MIN_LEVEL. The root holds only their restriction, from which P(R(x)) + w rebuilds x only to round-off; the restart
    ! starts the inverse transform at MIN_LEVEL instead
    if (MIN_LEVEL_PATCH > 1) then
       call apply_to_pole_d (write_scalar, grid(d), min_level, z_null, fid, .true.)
       do j = 1, grid(d)%lev(min_level)%length
          p_par = grid(d)%lev(min_level)%elts(j)
          do k = zmin, zmax
             do v = 1, N_VARIABLE
                ibeg = MULT(v)*grid(d)%patch%elts(p_par+1)%elts_start + 1
                iend = ibeg + MULT(v)*PATCH_SIZE**2 - 1
                call put (sol(v,k)%data(d)%elts(ibeg:iend))
             end do
          end do
          if (vert_diffuse) then
             do k = 1, zlevels
                ibeg = grid(d)%patch%elts(p_par+1)%elts_start + 1
                iend = ibeg + PATCH_SIZE**2 - 1
                call put (tke(k)%data(d)%elts(ibeg:iend))
             end do
          end if
       end do
    end if

    ! Finer scales.
    do l = min_level, level_end

       p_lev = 0

       do j = 1, grid(d)%lev(l)%length

          p_par = grid(d)%lev(l)%elts(j)

          ! Do not save children of a deleted parent.
          if (grid(d)%patch%elts(p_par+1)%deleted) then

             do c = 1, N_CHDRN

                p_chd = grid(d)%patch%elts(p_par+1)%children(c)

                if (p_chd > 0) then
                   grid(d)%patch%elts(p_chd+1)%deleted = .true.
                end if

             end do

             cycle

          end if

          ! Wavelet coefficients.
          do k = zmin, zmax
             do v = 1, N_VARIABLE

                ibeg = &
                     MULT(v)*grid(d)%patch%elts(p_par+1)%elts_start + 1

                iend = ibeg + MULT(v)*PATCH_SIZE**2 - 1

                call put (wav_coeff(v,k)%data(d)%elts(ibeg:iend))

             end do
          end do

          if (vert_diffuse) then

             do k = 1, zlevels

                ibeg = &
                     grid(d)%patch%elts(p_par+1)%elts_start + 1

                iend = ibeg + PATCH_SIZE**2 - 1

                call put (wav_tke(k)%data(d)%elts(ibeg:iend))

             end do

          end if

          call put_masks (grid(d), p_par)

          ! Record which children are required.
          do c = 1, N_CHDRN

             p_chd = grid(d)%patch%elts(p_par+1)%children(c)

             if (p_chd > 0) then

                required(c) = &
                     check_child_required(grid(d), p_par, c-1)

                ! A corner patch at a pole is kept if any of the five Domains requires its own (HALO RULES, rule 7)
                do cp = SOUTHEAST, NORTHWEST, 2
                   if (c /= cp-4 .or. grid(d)%neigh(cp) /= POLE) cycle
                   if (is_penta (grid(d), p_par, cp-1)) required(c) = pole_keep(cp/2-2,l+1)
                end do

                grid(d)%patch%elts(p_chd+1)%deleted = &
                     .not. required(c)

                if (required(c) .and. &
                     p_lev+1 <= size(grid(d)%lev(l+1)%elts)) then

                   p_lev = p_lev + 1
                   grid(d)%lev(l+1)%elts(p_lev) = p_chd

                end if

             else

                required(c) = .false.

                do cp = SOUTHEAST, NORTHWEST, 2
                   if (c /= cp-4 .or. grid(d)%neigh(cp) /= POLE .or. l >= max_level) cycle
                   if (is_penta (grid(d), p_par, cp-1) .and. pole_keep(cp/2-2,l+1)) &
                        call stop_all ("dump_domain: a corner patch at a pole is kept by another Domain but does not exist here")
                end do

             end if

          end do

          ! This used to be written to fid_gr.
          ! It now immediately follows this patch's field data.
          call put (required)

       end do

       if (l+1 <= max_level) then
          grid(d)%lev(l+1)%length = p_lev
       end if

    end do

  end subroutine dump_domain


  subroutine write_scalar (dom, p, i, j, zlev, offs, dims, fid)
    ! For poles: appends to the payload (fid is not used)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: fid, i, j, p, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, k, v

    d = dom%id+1
    id = idx(i, j, offs, dims) + 1

    do k = zmin, zmax
       do v = scalars(1), scalars(2)
          call put (sol(v,k)%data(d)%elts(id))
       end do
    end do

    if (vert_diffuse) then
       do k = 1, zlevels
          call put (tke(k)%data(d)%elts(id))
       end do
    end if
  end subroutine write_scalar


  subroutine put_bytes (bytes)
    ! Append bytes to the payload, which grows as needed
    integer(int8), dimension(:), intent(in) :: bytes

    integer(int64)                           :: n
    integer(int8), dimension(:), allocatable :: grown

    n = size (bytes, kind=int64)
    if (payload_len + n > size (payload, kind=int64)) then
       allocate (grown(max (2_int64 * size (payload, kind=int64), payload_len + n)))
       grown(1:payload_len) = payload(1:payload_len)
       call move_alloc (grown, payload)
    end if
    payload(payload_len+1:payload_len+n) = bytes
    payload_len = payload_len + n
  end subroutine put_bytes


  ! put appends an item's internal representation, as an unformatted stream write of it does

  subroutine put_int (x)
    integer, intent(in) :: x
    call put_bytes (transfer (x, [0_int8]))
  end subroutine put_int


  subroutine put_int64 (x)
    integer(int64), intent(in) :: x
    call put_bytes (transfer (x, [0_int8]))
  end subroutine put_int64


  subroutine put_real (x)
    real(dp), intent(in) :: x
    call put_bytes (transfer (x, [0_int8]))
  end subroutine put_real


  subroutine put_reals (x)
    ! Patch data: the bytes are copied once, through a byte view of x
    real(dp), dimension(:), contiguous, target, intent(in) :: x

    integer(int8), dimension(:), pointer :: bytes

    if (size (x) == 0) return
    call c_f_pointer (c_loc (x), bytes, [storage_size (x, kind=int64) / 8 * size (x, kind=int64)])
    call put_bytes (bytes)
  end subroutine put_reals


  subroutine put_reals2 (x)
    real(dp), dimension(:,:), intent(in) :: x
    call put_bytes (transfer (x, [0_int8]))
  end subroutine put_reals2


  subroutine put_logicals (x)
    logical, dimension(:), intent(in) :: x
    call put_bytes (transfer (x, [0_int8]))
  end subroutine put_logicals


  subroutine load_adapt_mpi (id)
    ! Read adaptive checkpoint data from one shared file. Each rank parses its Domains' records where they are in the
    ! file (formerly read with MPI-IO and copied through a rank-local scratch stream).

    implicit none

    integer,  intent(in)    :: id

    integer :: d, gid
    integer :: fid
    integer :: ierr
    integer :: ios

    integer(int64) :: file_size

    character(len=256) :: msg

    integer(int64), allocatable :: domain_pos(:)

    character(:), allocatable :: filename


    ! ---------------------------------------------------------------
    ! Validate checkpoint directory
    ! ---------------------------------------------------------------

    if (.not. allocated(cp_offset)) then
       call stop_all ("load_adapt_mpi: cp_offset is not allocated")
    end if

    if (.not. allocated(cp_nbytes)) then
       call stop_all ("load_adapt_mpi: cp_nbytes is not allocated")
    end if

    if (size(cp_offset) /= N_GLO_DOMAIN .or. &
         size(cp_nbytes) /= N_GLO_DOMAIN) then

       call stop_all ("load_adapt_mpi: invalid checkpoint directory")

    end if


    if (mem_regrid) then ! the regrid: the records are in memory
       call load_from_memory
       return
    end if

    ! ---------------------------------------------------------------
    ! Ensure the uncompressed checkpoint exists
    ! ---------------------------------------------------------------
    !
    ! This is required even when read_checkpoint_directory was not
    ! called.  In particular, dump_adapt_mpi leaves the checkpoint
    ! directory in memory but compresses the shared .bin to .bin.zst
    ! before load_adapt_mpi may be called.

    if (allocated(prepared_file)) then
       if (prepared_id /= id) call stop_all ('checkpoint directory belongs to a different checkpoint')
       call move_alloc(prepared_file, filename)
    else
       call prepare_checkpoint_file(id, filename)
    end if


    ! ---------------------------------------------------------------
    ! Open shared checkpoint file
    ! ---------------------------------------------------------------

    open( &
         newunit=fid, &
         file=filename, &
         status="old", &
         form="unformatted", &
         access="stream", &
         action="read", &
         iostat=ios, &
         iomsg=msg)

    if (ios /= 0) then
       write(*,'(A,I0,A,A)') &
            'rank ', rank, ': load_adapt_mpi open: ', trim(msg)
       write(*,'(A,I0,A,A,A)') &
            'rank ', rank, ': filename = "', trim(filename), '"'
       call stop_all ("load_adapt_mpi: cannot open checkpoint file")
    end if


    inquire(unit=fid, size=file_size)
    if (file_size < 0_int64) call stop_all ('cannot determine checkpoint file size')
    if (file_size < CP_DATA_POS .or. any(cp_nbytes < 24) .or. any(cp_offset < CP_DATA_POS)) &
         call stop_all ('invalid checkpoint domain directory')
    if (any(cp_offset > file_size - cp_nbytes)) call stop_all ('checkpoint domain extends beyond end of file')

    allocate(domain_pos(size(grid)))


    ! ---------------------------------------------------------------
    ! Locate locally owned domains in shared checkpoint
    ! ---------------------------------------------------------------

    do d = 1, size(grid)

       gid = glo_id(rank+1,d)


       if (gid < 0 .or. gid >= N_GLO_DOMAIN) then
          call stop_all ("load_adapt_mpi: invalid global domain ID")
       end if


       ! Fortran stream positions are one based.
       domain_pos(d) = cp_offset(gid+1) + 1_int64

    end do


    ! ---------------------------------------------------------------
    ! Reconstruct local domains
    ! ---------------------------------------------------------------

    call validate_clocks(fid, domain_pos)
    call load_domains_stream(fid, domain_pos)

    close(fid)

    deallocate(domain_pos)


    ! ---------------------------------------------------------------
    ! Remove temporary uncompressed checkpoint
    ! ---------------------------------------------------------------
    !
    ! All ranks must have completely finished reading and reconstructing
    ! their domains before rank zero removes the shared .bin file.

    call MPI_Barrier(comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("load_adapt_mpi: pre-delete barrier failed")
    end if


    if (rank == 0 .and. cp_temporary_bin) call delete_file(filename)

    ! Ensure deletion is complete before returning.

    call MPI_Barrier(comm, ierr)

    if (ierr /= MPI_SUCCESS) then
       call stop_all ("load_adapt_mpi: post-delete barrier failed")
    end if

    ! Keep the module state consistent on all ranks.
    cp_temporary_bin = .false.


  end subroutine load_adapt_mpi


  subroutine load_from_memory
    ! The regrid: each rank receives the records of its Domains (new owner map) from their owners
    ! at the dump, in global Domain order per sender, writes them to a rank-local scratch stream and parses them there,
    ! as load_adapt_mpi parses the shared file
    implicit none
    integer :: gid, q, r, d, fid, ierr
    integer, allocatable :: scount(:), rcount(:), sdispl(:), rdispl(:)
    integer(int64) :: off, n
    integer(int64), allocatable :: domain_pos(:), gpos(:)
    integer(int8),  allocatable :: sendbuf(:), recvbuf(:)

    allocate (scount(0:n_process-1), rcount(0:n_process-1), sdispl(0:n_process-1), rdispl(0:n_process-1))
    ! MPI counts are default integers: a rank's records sent and received must each stay below 2 GiB
    n = 0_int64; off = 0_int64
    do gid = 0, N_GLO_DOMAIN-1
       if (mem_owner(gid+1) == rank) n   = n   + cp_nbytes(gid+1)
       if (owner(gid+1)     == rank) off = off + cp_nbytes(gid+1)
    end do
    if (max (n, off) > int (huge (scount), int64)) call stop_all ("load_from_memory: a rank's records exceed 2 GiB")
    scount = 0; rcount = 0
    do gid = 0, N_GLO_DOMAIN-1
       q = mem_owner(gid+1); r = owner(gid+1)
       if (q == rank) scount(r) = scount(r) + int(cp_nbytes(gid+1))
       if (r == rank) rcount(q) = rcount(q) + int(cp_nbytes(gid+1))
    end do
    sdispl(0) = 0; rdispl(0) = 0
    do r = 1, n_process-1
       sdispl(r) = sdispl(r-1) + scount(r-1)
       rdispl(r) = rdispl(r-1) + rcount(r-1)
    end do
    allocate (sendbuf(max(1, sum(scount))), recvbuf(max(1, sum(rcount))), gpos(N_GLO_DOMAIN))
    ! Sender: per destination, its Domains in global order; receiver: the same order per source
    scount = 0; rcount = 0
    do gid = 0, N_GLO_DOMAIN-1
       q = mem_owner(gid+1); r = owner(gid+1); n = cp_nbytes(gid+1)
       if (q == rank) then
          off = cp_offset(gid+1) - CP_DATA_POS - mem_disp(q) ! the record's place in this rank's payload
          sendbuf(sdispl(r)+scount(r)+1:sdispl(r)+scount(r)+n) = mem_payload(off+1:off+n)
          scount(r) = scount(r) + int(n)
       end if
       if (r == rank) then
          gpos(gid+1) = int(rdispl(q) + rcount(q), int64) + 1_int64 ! one-based stream position
          rcount(q) = rcount(q) + int(n)
       end if
    end do
    call MPI_Alltoallv (sendbuf, scount, sdispl, MPI_BYTE, recvbuf, rcount, rdispl, MPI_BYTE, comm, ierr)
    if (ierr /= MPI_SUCCESS) call stop_all ("load_from_memory: MPI_Alltoallv failed")
    deallocate (sendbuf, mem_payload, mem_disp, mem_owner)

    open (newunit=fid, status='scratch', form='unformatted', access='stream', action='readwrite')
    write (fid) recvbuf
    flush (fid)
    deallocate (recvbuf)
    allocate (domain_pos(size(grid)))
    do d = 1, size(grid)
       domain_pos(d) = gpos(glo_id(rank+1,d)+1)
    end do
    call validate_clocks (fid, domain_pos)
    call load_domains_stream (fid, domain_pos)
    close (fid)
    deallocate (domain_pos, gpos, scount, rcount, sdispl, rdispl)
    mem_regrid = .false.
  end subroutine load_from_memory


  subroutine validate_clocks(unit,positions)
    integer,intent(in) :: unit
    integer(int64),intent(in) :: positions(:)
    integer(int64) :: ticks, state(5), lo(5), hi(5), global_lo(5), global_hi(5)
    real(dp) :: seconds
    integer :: d, step, output, phase, rc
    character(32) :: setting

    lo=huge(lo)
    hi=-huge(hi)
    do d=1,size(positions)
       phase=0
       read(unit,pos=positions(d)) step,seconds,ticks,output
       if (loaded_version >= CP_PHASE) then
          read(unit) phase
          if (phase < 1) call stop_all ('invalid saved remap phase')
       end if
       state=[int(step,int64),transfer(seconds,0_int64),ticks,int(output,int64),int(phase,int64)]
       lo=min(lo,state)
       hi=max(hi,state)
    end do
    call MPI_Allreduce(lo,global_lo,5,MPI_INTEGER8,MPI_MIN,comm)
    call MPI_Allreduce(hi,global_hi,5,MPI_INTEGER8,MPI_MAX,comm)
    if (any(global_lo/=global_hi)) call stop_all ('checkpoint domain clocks or remap phases disagree')
    if (loaded_version >= CP_PHASE) then
       iremap=int(global_lo(5))
    else
       if (rank==0) then
          call get_environment_variable('WAVETRISK_LEGACY_IREMAP',setting,status=rc)
          if (rc==0) then
             read(setting,*,iostat=rc) iremap
             if (rc/=0) call stop_all ('invalid WAVETRISK_LEGACY_IREMAP')
             if (iremap<1) call stop_all ('invalid WAVETRISK_LEGACY_IREMAP')
          else if (rc/=1) then
             call stop_all ('cannot read WAVETRISK_LEGACY_IREMAP')
          else
             write(*,'(a,i0)') 'Legacy checkpoint omits vertical remap phase; using ',iremap
          end if
       end if
       call MPI_Bcast(iremap,1,MPI_INTEGER,0,comm)
    end if
  end subroutine validate_clocks


  subroutine load_domains_stream (fid, domain_pos)
    ! Reconstruct all locally owned domains from a single
    ! rank-local unformatted stream.
    !
    ! domain_pos(d) is the current position in the serialized
    ! record for local domain d.

    implicit none

    integer,        intent(in)    :: fid
    integer(int64), intent(inout) :: domain_pos(:)

    integer :: c, d
    integer :: ibeg, iend
    integer :: j, k, l
    integer :: old_n_patch
    integer :: p_chd, p_par
    integer :: v

    logical :: first_read

    logical, dimension(N_CHDRN) :: required
    integer                     :: pole_n(2,min_level-1:max_level)
    integer(int64)              :: record_end(size(grid)) ! stream position after each Domain's record

    if (size(domain_pos) /= size(grid)) then
       call stop_all ("load_domains_stream: domain_pos has wrong size")
    end if
    do d = 1, size(grid)
       record_end(d) = domain_pos(d) + cp_nbytes(glo_id(rank+1,d)+1)
    end do

    !
    ! ------------------------------------------------------------
    ! Coarsest-scale solution
    ! ------------------------------------------------------------
    !
    do d = 1, size(grid)

       !
       ! The first read explicitly seeks to this domain's record.
       ! All subsequent reads for this domain are sequential.
       !
       read(fid, pos=domain_pos(d)) istep_cumul

       read(fid) time
       read(fid) itime
       read(fid) iwrite
       if (loaded_version >= CP_PHASE) then
          read(fid) iremap
       end if
       read(fid) threshold

       !
       ! Test-case-specific data. This may be empty.
       !
       call load(fid)

       !
       ! Pole scalar values.
       !
       call apply_to_pole_d ( &
            read_scalar, &
            grid(d), &
            ROOT_LEVEL, &
            z_null, &
            fid, &
            .true.)

       !
       ! Coarse parent patch.
       !
       p_par = 1

       do k = zmin, zmax
          do v = 1, N_VARIABLE

             ibeg = &
                  MULT(v) * &
                  grid(d)%patch%elts(p_par+1)%elts_start + 1

             iend = &
                  ibeg + MULT(v)*PATCH_SIZE**2 - 1

             read(fid) &
                  sol(v,k)%data(d)%elts(ibeg:iend)

          end do
       end do

       if (vert_diffuse) then

          do k = 1, zlevels

             ibeg = &
                  grid(d)%patch%elts(p_par+1)%elts_start + 1

             iend = ibeg + PATCH_SIZE**2 - 1

             read(fid) &
                  tke(k)%data(d)%elts(ibeg:iend)

          end do

       end if

       ! The live MIN_LEVEL values (a root below MIN_LEVEL), as dump_domain wrote them
       if (loaded_version >= CP_PHASE .and. MIN_LEVEL_PATCH > 1) then
          call apply_to_pole_d (read_scalar, grid(d), min_level, z_null, fid, .true.)
          do j = 1, grid(d)%lev(min_level)%length
             p_par = grid(d)%lev(min_level)%elts(j)
             do k = zmin, zmax
                do v = 1, N_VARIABLE
                   ibeg = MULT(v)*grid(d)%patch%elts(p_par+1)%elts_start + 1
                   iend = ibeg + MULT(v)*PATCH_SIZE**2 - 1
                   read(fid) sol(v,k)%data(d)%elts(ibeg:iend)
                end do
             end do
             if (vert_diffuse) then
                do k = 1, zlevels
                   ibeg = grid(d)%patch%elts(p_par+1)%elts_start + 1
                   iend = ibeg + PATCH_SIZE**2 - 1
                   read(fid) tke(k)%data(d)%elts(ibeg:iend)
                end do
             end if
          end do
       end if

       !
       ! Save the position of this domain's first finer-scale
       ! wavelet record.
       !
       inquire(unit=fid, pos=domain_pos(d))

       ! What is left of the record must be whole patches. It is not if the run that saved it had other settings: nothing is
       ! read from such a record, whose numbers would all be taken for others
       if (domain_pos(d) > record_end(d) .or. &
            modulo (record_end(d) - domain_pos(d), patch_record_bytes (loaded_version)) /= 0_int64) call wrong_record (d)

    end do

    !
    ! ------------------------------------------------------------
    ! Finer-scale wavelets
    ! ------------------------------------------------------------
    !
    ! Preserve the original level-by-level reconstruction:
    !
    !     process all domains at level l
    !     call post_refine
    !     proceed to newly created level
    !
    l = 1

    ! The saved grid is rebuilt exactly as it was written, level by level: the pole rule is not applied meanwhile
    ! (a patch added here would have no record in the file)
    pole_rings_on = .false.

    do while (level_end > l)

       l = level_end

       if (rank == 0) then
          write(6,'(a,i2)') 'Loading level ', l
       end if

       do d = 1, size(grid)

          old_n_patch = grid(d)%patch%length

          !
          ! The first actual read for this domain at this level
          ! must seek back to domain_pos(d). Thereafter all reads
          ! are sequential.
          !
          first_read = .true.

          do j = 1, grid(d)%lev(l)%length

             p_par = grid(d)%lev(l)%elts(j)

             !
             ! Wavelet coefficients.
             !
             do k = zmin, zmax
                do v = 1, N_VARIABLE

                   ibeg = &
                        MULT(v) * &
                        grid(d)%patch%elts(p_par+1)%elts_start + 1

                   iend = &
                        ibeg + MULT(v)*PATCH_SIZE**2 - 1

                   if (first_read) then

                      read(fid, pos=domain_pos(d)) &
                           wav_coeff(v,k)%data(d)%elts(ibeg:iend)

                      first_read = .false.

                   else

                      read(fid) &
                           wav_coeff(v,k)%data(d)%elts(ibeg:iend)

                   end if

                end do
             end do

             !
             ! Turbulent kinetic energy wavelets.
             !
             if (vert_diffuse) then

                do k = 1, zlevels

                   ibeg = &
                        grid(d)%patch%elts(p_par+1)%elts_start + 1

                   iend = ibeg + PATCH_SIZE**2 - 1

                   !
                   ! Normally first_read is already false because
                   ! N_VARIABLE > 0. This branch keeps the stream
                   ! handling correct even if that ever changes.
                   !
                   if (first_read) then

                      read(fid, pos=domain_pos(d)) &
                           wav_tke(k)%data(d)%elts(ibeg:iend)

                      first_read = .false.

                   else

                      read(fid) &
                           wav_tke(k)%data(d)%elts(ibeg:iend)

                   end if

                end do

             end if

             if (loaded_version >= CP_KEPT) call read_masks (grid(d), p_par, fid)

             !
             ! Child-presence information follows this patch's
             ! coefficient data in the stage-2/3 stream.
             !
             if (first_read) then

                read(fid, pos=domain_pos(d)) required
                first_read = .false.

             else

                read(fid) required

             end if

             do c = 1, N_CHDRN

                if (required(c)) then
                   call refine_patch1(grid(d), p_par, c-1)
                end if

             end do

          end do

          !
          ! Only update the domain position if something was
          ! actually read at this level.
          !
          ! This is important for a domain with zero patches at
          ! the current level: its saved stream position must not
          ! accidentally become the position of another domain.
          !
          if (.not. first_read) then
             inquire(unit=fid, pos=domain_pos(d))
             if (domain_pos(d) > record_end(d)) call wrong_record (d)
          end if

          !
          ! Complete child patch construction exactly as in the
          ! original loader.
          !
          do p_par = 2, old_n_patch

             do c = 1, N_CHDRN

                p_chd = &
                     grid(d)%patch%elts(p_par)%children(c)

                if (p_chd+1 > old_n_patch) then

                   call refine_patch2( &
                        grid(d), &
                        p_par-1, &
                        c-1)

                end if

             end do

          end do

       end do

       !
       ! Must remain outside the domain loop.
       !
       call post_refine

    end do

    ! Every record is read to its end, except the levels above a max_level lower than that of the run that saved it
    if (level_end < max_level) then
       do d = 1, size(grid)
          if (domain_pos(d) /= record_end(d)) call wrong_record (d)
       end do
    end if

    ! The pole rule (HALO RULES, rule 7). A checkpoint written with the rule has complete rings and nothing is added.
    ! One written before it may not: the missing corner patches are added here, empty (zero wavelets).
    pole_rings_on = .true.
    pole_n = pole_ring_exists ()
    if (any (pole_n /= 0 .and. pole_n /= 5)) then
       if (rank == 0) write (6,'(a)') "Checkpoint written without the pole rule: adding the missing corner patches at the poles"
       call post_refine
    else
       call check_pole_rings
    end if

    !
    ! ------------------------------------------------------------
    ! Boundary state
    ! ------------------------------------------------------------
    !
    sol%bdry_uptodate       = .false.
    wav_coeff%bdry_uptodate = .false.

    if (vert_diffuse) then
       tke%bdry_uptodate     = .false.
       wav_tke%bdry_uptodate = .false.
    end if

  end subroutine load_domains_stream


  subroutine wrong_record (d)
    ! Domain d's record does not have the length that this run's settings give
    integer, intent(in) :: d

    character(8) :: gid

    write (gid,'(i0)') glo_id(rank+1,d)
    call stop_all ("the checkpoint does not fit this run (record of Domain "//trim (gid)//"): it was saved with another number"// &
         " of layers (zlevels, soil levels), another vert_diffuse, or another coarse grid (PARAM), or it is damaged")
  end subroutine wrong_record


  subroutine put_masks (dom, p)
    ! The masks of the kept nodes and edges of patch p (0: not kept, whatever the label), and of its two slots that may hold a pole
    implicit none
    type(Domain), intent(in) :: dom
    integer,      intent(in) :: p

    integer :: i, id, n
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    id = dom%patch%elts(p+1)%elts_start
    do i = id+1, id+PATCH_SIZE**2
       call put (kept (dom%mask_n%elts(i)))
    end do
    do i = EDGE*id+1, EDGE*(id+PATCH_SIZE**2)
       call put (kept (dom%mask_e%elts(i)))
    end do
    call get_offs_Domain (dom, p, offs, dims)
    do i = 0, PATCH_SIZE, PATCH_SIZE
       n = ZERO
       if (stored (i, PATCH_SIZE-i, dims)) n = kept (dom%mask_n%elts(idx (i, PATCH_SIZE-i, offs, dims)+1))
       call put (n)
    end do
  contains
    pure integer function kept (mask)
      integer, intent(in) :: mask

      kept = merge (mask, ZERO, mask >= ADJZONE)
    end function kept
  end subroutine put_masks


  subroutine read_masks (dom, p, fid)
    ! The masks that put_masks wrote (the halo's follow by exchange, in the adapt)
    implicit none
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: fid, p

    integer :: i, id, n
    integer :: offs(N_BDRY+1), dims(2,N_BDRY+1)

    id = dom%patch%elts(p+1)%elts_start
    read (fid) dom%mask_n%elts(id+1:id+PATCH_SIZE**2)
    read (fid) dom%mask_e%elts(EDGE*id+1:EDGE*(id+PATCH_SIZE**2))
    call get_offs_Domain (dom, p, offs, dims)
    do i = 0, PATCH_SIZE, PATCH_SIZE
       read (fid) n
       if (stored (i, PATCH_SIZE-i, dims)) dom%mask_n%elts(idx (i, PATCH_SIZE-i, offs, dims)+1) = n
    end do
  end subroutine read_masks


  subroutine read_scalar (dom, p, i, j, zlev, offs, dims, fid)
    ! For poles

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: fid, i, j, p, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: d, id, k, v

    d  = dom%id+1
    id = idx (i, j, offs, dims) + 1

    do k = zmin, zmax
       do v = scalars(1), scalars(2)
          read (fid) sol(v,k)%data(d)%elts(id)
       end do
    end do

    if (vert_diffuse) then
       do k = 1, zlevels
          read (fid) tke(k)%data(d)%elts(id)
       end do
    end if
  end subroutine read_scalar


end module checkpoint_mod

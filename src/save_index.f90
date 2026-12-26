module save_index_mod
  ! Index of a run's saves, for the user: nothing in the model reads it. Checkpoints and exports are numbered separately,
  ! and the model time of a number depends on the save intervals used so far. Rank 0 keeps, beside the saves,
  !   <run_id>_saves.txt   one line per checkpoint and export: type, number, time [day], cumulative step, file
  !   <run_id>.pvd         ParaView collection of the exports against time [day]
  ! Each save reads the text file again, replaces the entry of the same type and number, and writes both files to a
  ! temporary name that is then renamed, so a run killed at any time leaves complete files. An index that cannot be read
  ! or written gives a warning and the run goes on.
  !
  ! A restart from an earlier checkpoint, or a new run in the same directory, leaves the previous run's later files until
  ! it overwrites them. Entries past the present state, by number or by time (with a longer save interval a higher number
  ! may hold an earlier time), are therefore written last in the text file, under LATER_LINE, while their files exist, and
  ! not in the collection. post/paraview/save_index.py builds the same two files from the saves of an existing run.
  use kind_mod,   only : dp
  use shared_mod, only : cp_idx, DAY, istep_cumul, iwrite, lf, run_id, time
  use arch_mod,   only : rank

  implicit none

  private
  public :: index_checkpoint, index_export

  type Save_Entry
     character(10)  :: type   ! checkpoint or export
     integer        :: number
     character(18)  :: day    ! time [day] as written, the same digits in both files
     character(12)  :: step   ! cumulative step, or - if unknown (save_index.py: an export does not hold its step)
     character(400) :: file   ! without the directory
     logical        :: later  ! past the present state: left by an earlier run
  end type Save_Entry

  character(*), parameter :: LATER_LINE = '# Files left by an earlier run, not yet overwritten (not in the .pvd file):'

contains

  subroutine index_checkpoint (id)
    ! Records checkpoint id, just written or resumed from (as an archive or uncompressed)
    implicit none
    integer, intent(in) :: id

    character(4) :: cp4
    logical      :: archive

    if (rank /= 0) return
    write (cp4, '(i4.4)') id
    inquire (file=trim(run_id)//'_checkpoint_'//cp4//'.bin.zst', exist=archive)
    if (archive) then
       call update_index ('checkpoint', id, trim(run_id)//'_checkpoint_'//cp4//'.bin.zst')
    else
       call update_index ('checkpoint', id, trim(run_id)//'_checkpoint_'//cp4//'.bin')
    end if
  end subroutine index_checkpoint


  subroutine index_export (file)
    ! Records export iwrite, just written to file
    implicit none
    character(*), intent(in) :: file

    if (rank == 0) call update_index ('export', iwrite, file)
  end subroutine index_export


  subroutine update_index (type, number, file)
    implicit none
    character(*), intent(in) :: type, file
    integer,      intent(in) :: number

    type(Save_Entry), allocatable :: saves(:)
    type(Save_Entry)              :: new
    character(:), allocatable     :: dir, text, grid
    integer                       :: i
    logical                       :: ok, exists

    dir = file(:index (file, '/', back=.true.)) ! empty unless run_id holds a path

    call read_index (saves, ok)
    if (.not. ok) return

    new%type   = type
    new%number = number
    new%file   = file(len(dir)+1:)
    new%later  = .false.
    write (new%day,  '(f18.9)') time / DAY
    write (new%step, '(i12)')   istep_cumul

    saves = [pack (saves, .not. (saves%type == new%type .and. saves%number == number)), new]
    do i = 1, size (saves)
       saves(i)%later = is_later (saves(i))
       if (saves(i)%later) then
          inquire (file=dir//trim(saves(i)%file), exist=exists)
          if (.not. exists) saves(i)%number = -1
       end if
    end do
    saves = pack (saves, saves%number >= 0)

    ! Text file
    text = '# Saves of run '//trim(run_id(len(dir)+1:))//'. To rebuild this file and the .pvd file: python save_index.py '// &
         trim(run_id(len(dir)+1:))//lf//'# type      number           time [d]         step  file'//lf
    do i = 1, size (saves)
       if (.not. saves(i)%later) text = text//entry_line (saves(i))
    end do
    if (any (saves%later)) text = text//LATER_LINE//lf
    do i = 1, size (saves)
       if (saves(i)%later) text = text//entry_line (saves(i))
    end do
    call replace_file (trim(run_id)//'_saves.txt', text)

    ! Collection, at each export: the present sequence's exports on the present type of grid (_tri.vtp or _hex.vtu) whose
    ! files are here (ParaView stops at a missing file; the text file keeps the entries of files moved elsewhere)
    if (type /= 'export') return
    grid = file(len(file)-7:)
    text = '<?xml version="1.0"?>'//lf//'<VTKFile type="Collection" version="0.1">'//lf//'  <Collection>'//lf
    do i = 1, size (saves)
       if (saves(i)%type /= 'export' .or. saves(i)%later .or. index (saves(i)%file, grid) == 0) cycle
       inquire (file=dir//trim(saves(i)%file), exist=exists)
       if (exists) text = text//'    <DataSet timestep="'//trim(adjustl(saves(i)%day))//'" part="0" file="'// &
            trim(saves(i)%file)//'"/>'//lf
    end do
    call replace_file (trim(run_id)//'.pvd', text//'  </Collection>'//lf//'</VTKFile>'//lf)
  end subroutine update_index


  logical function is_later (s)
    ! Whether an entry is past the run's present state, by number or by time (to the digits written)
    implicit none
    type(Save_Entry), intent(in) :: s

    real(dp) :: day_s
    integer  :: present_number, rc

    present_number = iwrite
    if (s%type == 'checkpoint') present_number = cp_idx
    read (s%day, *, iostat=rc) day_s
    is_later = s%number > present_number .or. day_s > time / DAY + 1e-8_dp
  end function is_later


  function entry_line (s) result(line)
    implicit none
    type(Save_Entry), intent(in) :: s
    character(:), allocatable    :: line

    character(8) :: num

    write (num, '(i8)') s%number
    line = s%type//num//' '//adjustr(s%day)//' '//adjustr(s%step)//'  '//trim(s%file)//lf
  end function entry_line


  subroutine read_index (saves, ok)
    ! The entries of the text file (none if there is no file). ok is false if the file is there but cannot be read: it is
    ! then left as it is
    implicit none
    type(Save_Entry), allocatable, intent(out) :: saves(:)
    logical,                       intent(out) :: ok

    type(Save_Entry) :: s
    character(600)   :: line
    character(32)    :: word(4)
    real(dp)         :: day_s
    integer          :: i, n, rc, unit

    allocate (saves(0))
    inquire (file=trim(run_id)//'_saves.txt', exist=ok)
    if (.not. ok) then
       ok = .true.
       return
    end if
    open (newunit=unit, file=trim(run_id)//'_saves.txt', status='old', action='read', iostat=rc)
    ok = rc == 0
    if (.not. ok) then
       write (6,'(3a)') 'WARNING: cannot read ', trim(run_id), '_saves.txt: this save is not in the index'
       return
    end if
    do
       read (unit, '(a)', iostat=rc) line
       if (rc /= 0) exit
       if (line == '' .or. line(1:1) == '#') cycle
       do i = 1, 4
          line    = adjustl (line)
          n       = index (line, ' ')
          word(i) = line(:n)
          line    = line(n:)
       end do
       s%type = word(1)(:10); s%day = word(3)(:18); s%step = word(4)(:12); s%file = trim (adjustl (line)); s%later = .false.
       read (word(2), *, iostat=rc) s%number
       if (rc == 0) read (word(3), *, iostat=rc) day_s
       if (rc /= 0 .or. (s%type /= 'checkpoint' .and. s%type /= 'export')) then
          write (6,'(3a)') 'WARNING: a line of ', trim(run_id), '_saves.txt is not a save and is left out'
          cycle
       end if
       saves = [saves, s]
    end do
    close (unit)
    ok = is_iostat_end (rc)
    if (.not. ok) write (6,'(3a)') 'WARNING: cannot read ', trim(run_id), '_saves.txt: this save is not in the index'
  end subroutine read_index


  subroutine replace_file (file, text)
    ! Writes text to a temporary file and renames it to file
    implicit none
    character(*), intent(in) :: file, text

    integer :: rc, rc_close, unit

    open (newunit=unit, file=file//'.tmp', access='stream', form='unformatted', status='replace', action='write', iostat=rc)
    if (rc == 0) then
       write (unit, iostat=rc) text
       if (rc == 0) flush (unit, iostat=rc) ! a full disk may show only here
       close (unit, iostat=rc_close)
       if (rc == 0) rc = rc_close
       if (rc == 0) call rename (file//'.tmp', file, rc)
    end if
    if (rc /= 0) write (6,'(3a)') 'WARNING: cannot write ', file, ' (index of the saves): the run goes on without it'
  end subroutine replace_file
end module save_index_mod

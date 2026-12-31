!> The files ARES writes row by row during a run (residual-history.dat, the probes): a row that cannot be
!> written (disk full, quota) is lost with a warning and the run goes on.
!>
!> Neither run-time library leaves the file fit for the next row. ifx gives the error, and stops the run without iostat;
!> the part of the row that reached the disk stays, and the next row goes on its line. gfortran gives no error at all: it
!> keeps the row in the buffer of the unit and tries again, which after a long time without space leaves NUL characters
!> in place of rows. After each row the size of the file on disk is therefore compared with that of the unit; on a
!> failure the unit is closed, the file cut after its last whole row and opened again at its end.
module ARES_IO_Rows
  use iso_fortran_env, only: int64, real64, output_unit
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_int64_t, c_null_char

  implicit none
  private
  public :: ARES_rows_type, Rows_Start, Row_Done, Rows_Close
  public :: residual_rows, residual_file, Write_Residual_Row

  !> What is known of one file of rows
  type :: ARES_rows_type
    integer(int64) :: size = 0_int64   !< bytes of the file up to its last whole row
    integer        :: lost = 0         !< rows lost since the last one written
  end type ARES_rows_type

  !> The rows of residual-history.dat, on the root (unit obj_io%unitRES)
  type(ARES_rows_type) :: residual_rows

  !> The status of a row that is not whole on the disk although its write gave no error
  integer, parameter :: ROW_CUT = 5100

  interface
    function c_rows_size ( path ) bind(C, name='ares_rows_size') result( bytes )
      import :: c_char, c_int64_t
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int64_t) :: bytes
    end function c_rows_size
    function c_rows_cut ( path, bytes ) bind(C, name='ares_rows_cut') result( status )
      import :: c_char, c_int, c_int64_t
      character(kind=c_char), intent(in)    :: path(*)
      integer(c_int64_t), value, intent(in) :: bytes
      integer(c_int) :: status
    end function c_rows_cut
    subroutine c_rows_release ( path, fd ) bind(C, name='ares_rows_release')
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int), value,  intent(in) :: fd
    end subroutine c_rows_release
  end interface

contains

  !> The file of the residual history
  function residual_file () result( path )
    use ARES_Global_m, only: ARES_phase_prefix
    implicit none
    character(len=:), allocatable :: path

    path = 'OUTPUT/'//trim(ARES_phase_prefix)//'residual-history.dat'

  end function residual_file


  !> One row of the residual history, by the root: the global iteration, the time and the residuals.
  subroutine Write_Residual_Row ( iter, time )
    use ARES_Config_Types_m, only: obj_io, obj_sim_param
    implicit none
    integer,      intent(in) :: iter
    real(real64), intent(in) :: time
    ! Local
    integer :: ios

    write(obj_io%unitRES, trim(obj_io%unitRES_format), iostat=ios) iter, time, obj_sim_param%residuotot
    call Row_Done ( residual_rows, obj_io%unitRES, residual_file(), ios )

  end subroutine Write_Residual_Row


  !> The file path has just been opened for rows: fresh, from its start; otherwise after what it holds.
  subroutine Rows_Start ( rows, path, fresh )
    implicit none
    type(ARES_rows_type), intent(out) :: rows
    character(len=*),     intent(in)  :: path
    logical,              intent(in)  :: fresh

    if (.not. fresh) rows%size = max(0_int64, int(c_rows_size(trim(path)//c_null_char), int64))

  end subroutine Rows_Start


  !> After the write of a row on unit, whose status is ios: passes the row to the file system and checks it is there. A
  !> row that is not is dropped from the file, and unit is opened again after the last whole one. A warning at the first
  !> row lost, and one with their number when a row is written again.
  subroutine Row_Done ( rows, unit, path, ios )
    implicit none
    type(ARES_rows_type), intent(inout) :: rows
    integer,              intent(inout) :: unit
    character(len=*),     intent(in)    :: path
    integer,              intent(in)    :: ios
    ! Local
    integer        :: status, err, fd
    integer(int64) :: disk, held
#ifdef __GFORTRAN__
    logical        :: is_open
#endif

    status = ios
    flush(unit, iostat=err)
    if (status == 0) status = err
    disk = c_rows_size(trim(path)//c_null_char)
    held = -1_int64
    if (status == 0) inquire(unit=unit, size=held, iostat=err)
    if (status == 0 .and. (disk /= held .or. disk <= rows%size)) status = ROW_CUT

    if (status == 0) then
      if (rows%lost > 0) call Report_Lost ( rows, path )
      rows%lost = 0
      rows%size = disk
      return
    endif

    if (rows%lost == 0) write(output_unit,'(A,I0,A)',iostat=err) ' [WARNING] a row of '//trim(path)// &
      ' was not written (status ', status, '): disk full, quota or permission? The run goes on without its rows'
    rows%lost = rows%lost + 1
    ! gfortran leaves the file open when what its unit holds cannot be written at the close: one more open file at each
    ! row lost, up to the most a process may have
    fd = -1
#ifdef __GFORTRAN__
    inquire(unit=unit, opened=is_open)
    if (is_open) fd = fnum(unit)
#endif
    close(unit, iostat=err)
    if (fd >= 0) call c_rows_release(trim(path)//c_null_char, int(fd, c_int))
    ! A file moved away or removed during the run starts again
    if (disk < rows%size) rows%size = max(0_int64, disk)
    if (disk > rows%size) err = c_rows_cut(trim(path)//c_null_char, int(rows%size, c_int64_t))
    open(newunit=unit, file=trim(path), status='unknown', position='append', form='formatted', action='write', iostat=err)

  end subroutine Row_Done


  !> The end of the file of rows: closes unit, and says how many of its last rows are lost.
  subroutine Rows_Close ( rows, unit, path )
    implicit none
    type(ARES_rows_type), intent(inout) :: rows
    integer,              intent(in)    :: unit
    character(len=*),     intent(in)    :: path
    ! Local
    integer :: err

    close(unit, iostat=err)
    if (rows%lost > 0) call Report_Lost ( rows, path )
    rows%lost = 0

  end subroutine Rows_Close


  subroutine Report_Lost ( rows, path )
    implicit none
    type(ARES_rows_type), intent(in) :: rows
    character(len=*),     intent(in) :: path
    ! Local
    integer :: err

    write(output_unit,'(A,I0,A)',iostat=err) ' [WARNING] ', rows%lost, ' row(s) of '//trim(path)//' lost'

  end subroutine Report_Lost

end module ARES_IO_Rows

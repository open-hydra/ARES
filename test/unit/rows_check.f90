!> The driver of FullDisk: rows written through ARES_IO_Rows while the size of the files is limited, which
!> fails a write as a full disk does, then with the limit lifted. Each check writes OUTPUT/rows.dat and compares it, byte
!> for byte, with the rows that must be there; the exit status is the number of checks that failed.
program rows_check
  use iso_fortran_env, only: int64, real64
  use, intrinsic :: iso_c_binding, only: c_int, c_long_long
  use ARES_IO_Rows
  implicit none

  interface
    function file_limit ( bytes ) bind(C, name='file_limit') result( err )
      import :: c_int, c_long_long
      integer(c_long_long), value, intent(in) :: bytes
      integer(c_int) :: err
    end function file_limit
    function open_limit ( files ) bind(C, name='open_limit') result( err )
      import :: c_int
      integer(c_int), value, intent(in) :: files
      integer(c_int) :: err
    end function open_limit
  end interface

  character(len=*), parameter :: path = 'OUTPUT/rows.dat', ref = 'OUTPUT/expected.dat'
  integer, parameter :: long = 2000
  type(ARES_rows_type) :: rows
  integer        :: unit, i, fails, len_row
  logical        :: list

  fails = 0
  ! Few open files: a row lost must not keep one
  if (open_limit(64_c_int) /= 0) error stop 'setrlimit'

  ! The bytes of a row, formatted and list-directed (more than one line)
  do i = 0, 1
    list = i == 1
    call fresh ( )
    call put ( 1, 1 )
    call Rows_Close ( rows, unit, path )
    len_row = int(bytes(path))
    call check ( trim(kind_of())//': one row', [1, 1] )

    call fresh ( )
    call put ( 1, 9 )
    call Rows_Close ( rows, unit, path )
    call check ( trim(kind_of())//': no failure', [1, 9] )

    ! The limit in the middle of row 5, at its first byte, after its first line, and one byte before its end
    call outage ( 'in the middle of a row', 4*len_row + len_row/2 )
    call outage ( 'between two rows',       4*len_row )
    call outage ( 'after 80 characters',    4*len_row + 80 )
    call outage ( 'one byte short',         5*len_row - 1 )

    ! Rows for longer than any buffer holds, then two more
    call fresh ( )
    call put ( 1, 4 )
    call limit ( 4*len_row + len_row/2 )
    call put ( 5, long )
    call limit ( -1 )
    call put ( long + 1, long + 2 )
    call Rows_Close ( rows, unit, path )
    call check ( trim(kind_of())//': a long time without space', [1, 4, long + 1, long + 2] )

    ! No space until the end of the run
    call fresh ( )
    call put ( 1, 4 )
    call limit ( 4*len_row + len_row/2 )
    call put ( 5, 7 )
    call Rows_Close ( rows, unit, path )
    call limit ( -1 )
    call check ( trim(kind_of())//': no space until the end', [1, 4] )
  end do
  list = .false.

  ! A restart: the rows of the first run stay
  call fresh ( )
  call put ( 1, 4 )
  call Rows_Close ( rows, unit, path )
  open(newunit=unit, file=path, status='old', position='append', form='formatted')
  call Rows_Start ( rows, path, fresh=.false. )
  call limit ( 4*len_first() + 10 )
  call put ( 5, 5 )
  call limit ( -1 )
  call put ( 6, 7 )
  call Rows_Close ( rows, unit, path )
  call check ( 'restart: its first row lost', [1, 4, 6, 7] )

  ! A file longer than the new rows, of an earlier run
  open(newunit=unit, file=path, status='replace', form='formatted')
  do i = 1, 200
    write(unit,'(A)') 'a row of an earlier run, which the new run replaces'
  end do
  close(unit)
  open(newunit=unit, file=path, status='unknown', form='formatted')
  call Rows_Start ( rows, path, fresh=.true. )
  call put ( 1, 2 )
  call limit ( 2*len_first() + 10 )
  call put ( 3, 3 )
  call limit ( -1 )
  call put ( 4, 5 )
  call Rows_Close ( rows, unit, path )
  call check ( 'new run over a longer file', [1, 2, 4, 5] )

  ! The file is removed during the run
  call fresh ( )
  call put ( 1, 3 )
  open(newunit=i, file='OUTPUT/moved.dat', status='replace')
  close(i)
  call execute_command_line ( 'mv '//path//' OUTPUT/moved.dat' )
  call put ( 4, 6 )
  call Rows_Close ( rows, unit, path )
  call check ( 'file moved away: its rows go on in a new one', [5, 6] )

  write(*,'(A,I0)') 'checks failed: ', fails
  if (fails > 0) error stop 1

contains

  character(len=14) function kind_of ()
    kind_of = merge('list-directed ', 'formatted     ', list)
  end function kind_of

  integer(int64) function bytes ( file )
    character(len=*), intent(in) :: file
    inquire(file=file, size=bytes)
  end function bytes

  !> The bytes of a formatted row
  integer function len_first ()
    len_first = 8 + 7*20 + 1
  end function len_first

  subroutine limit ( n )
    integer, intent(in) :: n
    if (file_limit(int(n, c_long_long)) /= 0) error stop 'setrlimit'
  end subroutine limit

  subroutine fresh ()
    open(newunit=unit, file=path, status='replace', form='formatted')
    call Rows_Start ( rows, path, fresh=.true. )
  end subroutine fresh

  subroutine row ( u, n, ios )
    integer, intent(in)  :: u, n
    integer, intent(out) :: ios
    integer :: k
    if (list) then
      write(u, *, iostat=ios) n + 100000, (real(n + k, real64)/3, k=1, 7)
    else
      write(u, '(I8,7E20.10)', iostat=ios) n, (real(n + k, real64)/3, k=1, 7)
    end if
  end subroutine row

  !> The rows from first to last
  subroutine put ( first, last )
    integer, intent(in) :: first, last
    integer :: n, ios
    do n = first, last
      call row ( unit, n, ios )
      call Row_Done ( rows, unit, path, ios )
    end do
  end subroutine put

  !> Rows 5 to 7 with the files limited to n bytes, then rows 8 and 9
  subroutine outage ( what, n )
    character(len=*), intent(in) :: what
    integer,          intent(in) :: n
    call fresh ( )
    call put ( 1, 4 )
    call limit ( n )
    call put ( 5, 7 )
    call limit ( -1 )
    call put ( 8, 9 )
    call Rows_Close ( rows, unit, path )
    call check ( trim(kind_of())//': no space '//what, [1, 4, 8, 9] )
  end subroutine outage

  !> The file holds the rows of the ranges (first, last, first, last ...), byte for byte
  subroutine check ( what, ranges )
    character(len=*), intent(in) :: what
    integer,          intent(in) :: ranges(:)
    character(len=:), allocatable :: a, b
    integer :: u, k, n, ios
    open(newunit=u, file=ref, status='replace', form='formatted')
    do k = 1, size(ranges), 2
      do n = ranges(k), ranges(k+1)
        call row ( u, n, ios )
      end do
    end do
    close(u)
    a = content(path)
    b = content(ref)
    if (a == b .and. len(a) == len(b)) then
      write(*,'(A)') 'PASS '//what
    else
      fails = fails + 1
      write(*,'(A,I0,A,I0)') 'FAIL '//what//': bytes ', len(a), ', expected ', len(b)
    end if
  end subroutine check

  function content ( file ) result( text )
    character(len=*), intent(in) :: file
    character(len=:), allocatable :: text
    integer :: u, ios
    allocate(character(len=max(0_int64, bytes(file))) :: text)
    open(newunit=u, file=file, status='old', access='stream', form='unformatted', action='read', iostat=ios)
    if (ios /= 0) return
    if (len(text) > 0) read(u, iostat=ios) text
    close(u)
  end function content

end program rows_check

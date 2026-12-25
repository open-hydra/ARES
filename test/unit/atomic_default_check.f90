!> @brief The value of atomic-output that a run takes, from input.ini or from ARES_atomic_default: the driver of the
!>        AtomicOutput test (test/atomic-output).
!>
!> Sets ARES_atomic_default to its first argument, as a program that runs ARES (hydra) does before the set-up, reads
!> the input.ini of the working directory as the set-up does (Read_Inifile) and writes the value that the run takes:
!>     atomic-output <value>
!> With a second argument, a file that then takes the place of input.ini, it reads input.ini again as a reading during
!> the run does (Read_Inifile_Runtime) and writes the value then in force:
!>     atomic-output-reread <value>
program ARES_atomic_default_check
  use ARES_Config_Types_m, only: obj_io, ARES_atomic_default
  use ARES_Read_Ini,       only: Read_Inifile, Read_Inifile_Runtime
  use ARES_Mod_MPI,        only: mpi_init_env, mpi_finalize_env
  implicit none
  character(len=64)  :: value
  character(len=512) :: second

  call mpi_init_env()
  call get_command_argument(1, value)
  ARES_atomic_default = trim(value)
  call Read_Inifile()
  write(*,'(A)') ' atomic-output '//trim(obj_io%atomic_output)
  if (command_argument_count() > 1) then
    call get_command_argument(2, second)
    call execute_command_line('cp '//trim(second)//' input.ini')
    call Read_Inifile_Runtime(1)
    write(*,'(A)') ' atomic-output-reread '//trim(obj_io%atomic_output)
  end if
  call mpi_finalize_env()

end program ARES_atomic_default_check

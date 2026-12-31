module ARES_IO_Solution

  implicit none

  !> Names of the counters stored with every solution, next to its time and to CYCLE (the iteration
  !> count over all grid levels): field data of the vtk files, data set auxiliary data of the
  !> Tecplot files; see restart_counters_t in Config_Types_m
  character(len=21), parameter, public :: restart_counter_names(5) = [character(len=21) :: &
    'ARES_ITERATION', 'ARES_OUTPUT_NUMBER', 'ARES_GRID_LEVEL', 'ARES_LAST_OUTPUT_TIME', 'ARES_RES_REFERENCE']

  !> Solution outputs that fail one after the other before the run stops (Stop_On_Failed_Outputs)
  integer, parameter, public :: max_failed_outputs = 3
  !> Outputs failed since the last one written; a solution was written, or tried, since the last count; one of its files
  !> was not written (known to the root)
  integer, private :: failed_outputs = 0
  logical, private :: output_tried = .false., output_failed = .false.

  !> Concrete procedure pointing to one of the subroutine realizations
  procedure(r_solution_if), pointer, public :: Read_IC
  procedure(w_solution_if), pointer, public :: Write_solution
  
  !> Abstract interface relative to the finite-rate reactions source procedure
  abstract interface
    subroutine r_solution_if ( IOfield )
      use Lib_ORION_data
      implicit none
      type(ORION_data), intent(inout) :: IOfield
    end subroutine r_solution_if

    subroutine w_solution_if ( domain, IOfield, file )
      use ARES_Advanced_Types_m
      use ARES_Config_Types_m, only: obj_io
      use ARES_Global_m
      use ARES_Parameters_m
      use ARES_Lib_RANS
      use IR_Precision
      use Lib_ORION_data
      use Lib_VTK
      use Lib_Tecplot
      use FLINT_Lib_Thermodynamic
      implicit none
      type(ARES_domain_type), intent(inout) :: domain
      type(ORION_data), intent(inout)    :: IOfield
      character(llen), intent(in)        :: file
    end subroutine w_solution_if
  end interface

contains

  subroutine Setup_Input_Solution()
    use ARES_Config_Types_m, only: obj_sim_param, obj_io 
    use ARES_Global_m
    use ARES_Parameters_m
    use IR_Precision
    implicit none
    logical         :: present
    integer         :: i
    character(llen) :: try
    character(6)    :: extension

    if (obj_sim_param%newrun) then
      if (index(obj_io%ini_format,'vtk')>0) then
        extension = '.vtm'
        Read_IC  => Read_vtk_tec
      else
        if (index(obj_io%ini_format,'ascii')>0) then
          extension = '.tec'
        else
          extension = '.szplt'
        endif
        Read_IC  => Read_vtk_tec
      endif
      obj_io%nameinit = 'INPUT/'//trim(ARES_phase_prefix)//'ic'//extension
      inquire(file=obj_io%nameinit, exist=present)

    else

      if (index(obj_io%sol_format,'vtk')>0) then
        extension = '.vtm'
        Read_IC => Read_vtk_tec
      else
        if (index(obj_io%sol_format,'ascii')>0) then
          extension = '.tec'
        else
          extension = '.szplt'
        endif
        Read_IC => Read_vtk_tec
      end if
      obj_io%nameinit = 'OUTPUT/'//trim(ARES_phase_prefix)//'field'//extension
      inquire(file=obj_io%nameinit, exist=present)

      if (.not.present) then
        i = 0
        do
          i = i+1
          try = 'OUTPUT/'//trim(ARES_phase_prefix)//'field'//trim(str(.true.,i))//extension
          inquire(file=try,exist=present)
          if (present) then
            obj_io%nameinit = try
          else
            exit
          endif
        enddo
      endif

    endif

  end subroutine Setup_Input_Solution

  !> Read the initial or the restart field into IOfield. A restart also reads the time of its solution and the counters
  !> stored with it (obj_io%restart), in every format.
  subroutine Read_vtk_tec ( IOfield )
    use ARES_Config_Types_m, only: obj_sim_param, obj_io
    use ARES_Parameters_m
    use Lib_ORION_data
    use Lib_VTK
    use Lib_Tecplot
    use IR_Precision, only: I4P, R8P
    use strings, only: parse
    implicit none
    type(ORION_data), intent(inout) :: IOfield
    ! Local
    integer         :: error
    character(clen) :: format(2)
    character(llen) :: vtspath
    integer(I4P)    :: cycle
    integer         :: nc
    ! The counters stored with a vtk solution, and TIME, asked for by name to know whether the files hold it
    character(len=len(restart_counter_names)) :: fldnames(size(restart_counter_names)+1)
    real(R8P)       :: counters(size(restart_counter_names)+1)
    logical         :: found(size(restart_counter_names)+1)

    error = 0
    cycle = 0
    counters = 0._R8P
    found = .false.
    nc = size(restart_counter_names)

    if ( obj_sim_param%newrun ) then
      call parse(obj_io%ini_format,' ', format)
    else
      call parse(obj_io%sol_format,' ', format)
    endif

    obj_io%IOtime = 0.d0

    select case(trim(format(1)))
    case('tecplot')
      IOfield%tec%format = trim(format(2))
      if ( obj_sim_param%newrun ) then
        error = tec_read_structured_multiblock(orion=IOfield,filename=trim(obj_io%nameinit))
      else
        ! Restart: also the counters stored with the solution, as data set auxiliary data
        error = tec_read_structured_multiblock(orion=IOfield,filename=trim(obj_io%nameinit), &
                                               cycle=cycle,fldnames=restart_counter_names, &
                                               fldvalues=counters(1:nc),fldfound=found(1:nc))
      endif
      ! Restart: a time or a counter of the solution that is not finite stops the run (Check_IC), before the tests
      ! below, which compare
      if ( .not. obj_sim_param%newrun .and. error == 0 ) then
        if ( Restart_Not_Finite ( IOfield%solutiontime ) ) return
      endif
      ! Restart: does the solution hold a time? The ORION reader gives -huge(1._R8P) when no zone of a Tecplot
      ! ASCII file holds SOLUTIONTIME, and every valid time lies far above half of it; a zone of a binary file
      ! always holds its solution time. A steady run writes its solutions at minus the global iteration count, a
      ! time-accurate one at t >= 0, so a negative solution time marks a steady solution, as a negative TIME does
      ! in vtk. Its global iteration count, |time|, goes where the vtk branch stores it
      if ( .not. obj_sim_param%newrun ) then
        obj_io%restart%time_found = ( IOfield%solutiontime > -0.5_R8P*huge(1._R8P) )
        obj_io%restart%steady = obj_io%restart%time_found .and. ( IOfield%solutiontime < 0._R8P )
        if ( obj_io%restart%steady ) IOfield%solutiontime = abs(IOfield%solutiontime)
      endif
    case('vtk')
      IOfield%tec%format = trim(format(2))
      ! The .vtm lists its block files relative to its own folder, as ORION writes it: the solutions of ARES in
      ! OUTPUT/, and a solution copied into INPUT/ as ic.vtm with its vtk/ folder. An initial condition whose first
      ! block file is not there but at INPUT/vtk/field<entry>.vts is read there
      vtspath = obj_io%nameinit(1:index(obj_io%nameinit,'/',back=.true.))
      if ( obj_sim_param%newrun ) then
        if ( .not. Vtm_First_Block_Exists(obj_io%nameinit, vtspath) .and. &
             Vtm_First_Block_Exists(obj_io%nameinit, 'INPUT/vtk/field') ) vtspath = 'INPUT/vtk/field'
      endif
      ! The ORION reader needs the vtk format of the block files, and it is the one they declare: ARES writes
      ! vtk raw solutions as raw appended data, and an initial condition may come in any format. When the files
      ! cannot tell, the reader keeps its format (base64).
      IOfield%vtk%format = Vtk_Block_Format(obj_io%nameinit, vtspath, IOfield%vtk%format)
      if ( obj_sim_param%newrun ) then
        error = vtk_read_structured_multiblock(orion=IOfield,vtmpath=obj_io%nameinit(1:len(trim(obj_io%nameinit))-4), &
                                               vtspath=trim(vtspath),time=obj_io%IOtime)
        ! The solution time of the file, where the Tecplot reader stores it
        IOfield%solutiontime = obj_io%IOtime
      else
        ! Restart: also the counters stored with the solution, as field data, and whether it holds a time (the
        ! reader gives TIME = 0 when the files hold none)
        fldnames(1:nc) = restart_counter_names
        fldnames(nc+1) = 'TIME'
        error = vtk_read_structured_multiblock(orion=IOfield,vtmpath=obj_io%nameinit(1:len(trim(obj_io%nameinit))-4), &
                                               vtspath=trim(vtspath),time=obj_io%IOtime,cycle=cycle, &
                                               fldnames=fldnames,fldvalues=counters,fldfound=found)
        ! A time or a counter that is not finite stops the run (Check_IC), before the tests below, which compare
        if ( error == 0 ) then
          if ( Restart_Not_Finite ( obj_io%IOtime ) ) return
        endif
        obj_io%restart%time_found = found(nc+1)
        ! A steady run writes its solutions at time minus the global iteration count, a time-accurate one at t >= 0
        obj_io%restart%steady = ( obj_io%IOtime < 0.d0 )
        ! The solution time where the Tecplot reader stores it, with its convention for a steady
        ! solution: the global iteration count, CYCLE when the file holds it (the reader gives 0
        ! otherwise), else |TIME|
        if ( obj_io%restart%steady ) then
          if ( cycle > 0 ) then
            IOfield%solutiontime = real(cycle, R8P)
          else
            IOfield%solutiontime = abs(obj_io%IOtime)
          endif
        else
          IOfield%solutiontime = obj_io%IOtime
        endif
      endif
    end select

    ! Restart: the counters stored with the solution, the same in every format, when it holds them all (found(5),
    ! the residual reference, is recorded on its own)
    if ( .not. obj_sim_param%newrun ) then
      obj_io%restart%found = all(found(1:4))
      if ( obj_io%restart%found ) then
        obj_io%restart%cycle            = cycle
        obj_io%restart%iteration        = nint(counters(1))
        obj_io%restart%output_number    = nint(counters(2))
        obj_io%restart%grid_level       = nint(counters(3))
        obj_io%restart%last_output_time = counters(4)
        obj_io%restart%res_found        = found(5)
        obj_io%restart%res_reference    = counters(5)
      endif
    endif

    if (error/=0) obj_io%error_message = "[ERROR] reading input file "//trim(obj_io%nameinit)

  contains

    !> The time that a restart reads, and the counters that the solution holds (found(1:nc), values counters(1:nc)): the
    !> first one that is not finite (NaN or infinity) is an error of the read, which stops the run (Check_IC), and the
    !> result is .true.. The test reads the bits (Not_Finite): the tests of the time compare, and every comparison with
    !> a NaN is false; a counter goes to an integer with nint, which an infinity or a NaN does not fit.
    logical function Restart_Not_Finite ( time )
      use ARES_Finite_m, only: Not_Finite
      implicit none
      real(R8P), intent(in) :: time
      ! Local
      integer :: k

      Restart_Not_Finite = .true.
      if ( Not_Finite(time) ) then
        obj_io%error_message = '[ERROR] '//trim(obj_io%nameinit)//': the solution time is not finite (NaN or infinity)'
        return
      endif
      do k = 1, nc
        if ( found(k) .and. Not_Finite(counters(k)) ) then
          obj_io%error_message = '[ERROR] '//trim(obj_io%nameinit)//': '//trim(restart_counter_names(k))// &
                                 ' is not finite (NaN or infinity)'
          return
        endif
      enddo
      Restart_Not_Finite = .false.

    end function Restart_Not_Finite

  end subroutine Read_vtk_tec


  !> \brief Entry of the first block file listed by a .vtm (its file attribute without '.vts'), '' when
  !>        the .vtm cannot be read or lists none.
  function Vtm_First_Entry ( vtmfile ) result(block)
    use ARES_Parameters_m, only: llen
    implicit none
    character(*), intent(in) :: vtmfile
    character(llen)          :: block
    ! Local
    integer         :: u, ios, i1, i2
    character(llen) :: line

    block = ''
    open(newunit=u, file=trim(vtmfile), action='read', status='old', iostat=ios)
    if (ios /= 0) return
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      i1 = index(line, 'file="')
      if (i1 == 0) cycle
      i2 = index(line, '.vts"')
      if (i2 > i1+6) block = line(i1+6:i2-1)
      exit
    enddo
    close(u)

  end function Vtm_First_Entry


  !> \brief Is the first block file of a .vtm at vtspath//<entry>//'.vts', the path the ORION reader opens?
  logical function Vtm_First_Block_Exists ( vtmfile, vtspath )
    use ARES_Parameters_m, only: llen
    implicit none
    character(*), intent(in) :: vtmfile, vtspath
    ! Local
    character(llen) :: block

    block = Vtm_First_Entry(vtmfile)
    Vtm_First_Block_Exists = .false.
    if (len_trim(block) > 0) inquire(file=trim(vtspath)//trim(block)//'.vts', exist=Vtm_First_Block_Exists)

  end function Vtm_First_Block_Exists


  !> \brief vtk format of the block files of a .vtm: 'ascii', 'binary' (base64) or 'raw'
  !>        (appended), as the first block file declares it, or fallback when it cannot tell.
  !> \details The blocks of a .vtm are written in one call, so they share the format. The
  !>          block file is vtspath//<entry of the .vtm>//'.vts', the path the ORION reader
  !>          opens; its XML header names the format of every DataArray before any data.
  function Vtk_Block_Format ( vtmfile, vtspath, fallback ) result(fmt)
    use ARES_Parameters_m, only: llen
    implicit none
    character(*), intent(in) :: vtmfile, vtspath, fallback
    character(6)             :: fmt
    ! Local
    integer         :: u, ios
    character(llen) :: line, block

    fmt = fallback
    block = Vtm_First_Entry(vtmfile)
    if (len_trim(block) == 0) return

    open(newunit=u, file=trim(vtspath)//trim(block)//'.vts', action='read', status='old', iostat=ios)
    if (ios /= 0) return
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (index(line, '<DataArray') == 0) cycle
      if (index(line, 'format="appended"') > 0) then
        fmt = 'raw'
      elseif (index(line, 'format="binary"') > 0) then
        fmt = 'binary'
      elseif (index(line, 'format="ascii"') > 0) then
        fmt = 'ascii'
      endif
      exit
    enddo
    close(u)

  end function Vtk_Block_Format


  !> Output setup
  subroutine Setup_Output_Solution ( IOfield )
    use IR_Precision
    use ARES_Config_Types_m, only: obj_multigrid, obj_io, obj_prec
    use ARES_Global_m
    use ARES_Parameters_m
    use Lib_ORION_data
    use strings, only: parse
    implicit none
    type(ORION_data), intent(inout) :: IOfield(obj_multigrid%MGL)
    ! Local
    integer :: b, i, m

    ! IO Variables specification
    obj_io%Ovarnames=' '
    obj_io%ORANSname=' '
    ! The turbulence variables are the density-weighted ones ARES solves for, under the names of
    ! the density-weighted keys of ATLAS (those of the NASA Turbulence Modeling Resource), as in
    ! the initial condition written by ICB: rhoNuTilde = rho*nu_tilde (the Spalart-Allmaras
    ! variable, not the eddy viscosity, which is the auxiliary variable mut below),
    ! rhoK = rho*k, rhoOmega = rho*omega
    if ( nrans == 1 ) then
      obj_io%ORANSname=' "rhoNuTilde"'
    elseif ( nrans == 2 ) then
      obj_io%ORANSname=' "rhoK" "rhoOmega"'
    elseif ( nrans == 7 ) then
      obj_io%ORANSname=" ru'u' rv'v' rw'w' ru'v' ru'w' rv'w' rhoOmega"
    end if
    obj_io%Ovarnames = trim(obj_io%Ovarnames)//' "p" "u" "v" "w" "h"'
    obj_io%Ovarnames = trim(obj_io%Ovarnames)//obj_io%ORANSname

    ! Auxiliary variables
    ! T, rho, sound are printed by default
    obj_io%Ovarnames = trim(obj_io%Ovarnames)//' "T" "rho" "sound"'
    obj_io%Onvar = nprim + 3 ! T, rho, sound
    ! Thermodynamic properties
    obj_io%write_thermo = .false.
    if (index(obj_io%sol_variables,'thermo')>0) then
      obj_io%write_thermo = .true.
      obj_io%Ovarnames = trim(obj_io%Ovarnames)//' "cp"'
      obj_io%Onvar = obj_io%Onvar + 1
      if (obj_prec%enabled) then
        obj_io%Ovarnames = trim(obj_io%Ovarnames)//' "Ur"'
        obj_io%Onvar = obj_io%Onvar + 1
      endif
    endif

    ! Transport properties
    obj_io%write_transport = .false.
    if (index(obj_io%sol_variables,'transport')>0) then
      obj_io%write_transport = .true.
      obj_io%Ovarnames = trim(obj_io%Ovarnames)//' "mil" "kl"'
      obj_io%Onvar = obj_io%Onvar + 2
    endif
    if (obj_io%write_transport .and. (nrans>0)) then
      obj_io%Ovarnames = trim(obj_io%Ovarnames)//' "mut"'   ! eddy viscosity
      obj_io%Onvar = obj_io%Onvar + 1
    endif

    do m = 1, obj_multigrid%MGL
      IOfield(m)%vtk%node = .false.
      IOfield(m)%tec%node = .false.
      IOfield(m)%tec%bc = .false.
      if (index(obj_io%sol_format,'ascii')>0) then
        IOfield(m)%tec%extension = '.tec'
        IOfield(m)%tec%format = 'ascii'
        IOfield(m)%vtk%format = 'ascii'
      else
        IOfield(m)%tec%extension = '.szplt'
        IOfield(m)%tec%format = 'binary'
        ! vtk raw: raw binary data appended to each .vts file, as the wall and diagnostic outputs.
        ! The diagnostic output writes with these IOfields and sets the same format.
        IOfield(m)%vtk%format = 'raw'
      endif
    end do

    ! Concretize the sol subroutine
    Write_solution => Write_vtk_tec

    do m = 1, obj_multigrid%MGL
      do b = 1, Size(IOfield(m)%block)
        IOfield(m)%block(b)%name = 'Block'//trim(str(.true.,b))
      enddo
    enddo

    ! Reallocate IOfield vars if the number of variables read into the backup file is different from the solution one
    ! The reallocation is performed after reading the ICs and before the first solution is written!
    do m = 1, obj_multigrid%MGL
      if ( obj_io%Onvar /= Size(IOfield(m)%block(1)%vars,1) ) then
        do b = 1, Size ( IOfield(m)%block )
          IOfield(m)%block(b)%name = 'Block'//trim(str(.true.,b))
          deallocate ( IOfield(m)%block(b)%vars )
          allocate( IOfield(m)%block(b)%vars(1:obj_io%Onvar, &
                                             1:IOfield(m)%block(b)%Ni, &
                                             1:IOfield(m)%block(b)%Nj, &
                                             1:IOfield(m)%block(b)%Nk) )
        enddo
      endif
    enddo

  end subroutine Setup_Output_Solution

  subroutine Write_vtk_tec ( domain, IOfield, file )
    use ARES_Advanced_Types_m
    use ARES_Config_Types_m, only: obj_io, obj_sim_param, obj_multigrid
    use ARES_Global_m
    use ARES_Parameters_m
    use IR_Precision
    use Lib_ORION_data
    use Lib_VTK
    use Lib_Tecplot
    use ARES_Mod_MPI, only: mpi_is_root, mpi_size_, is_local_block, block_owner, check_mpi_error
    use ARES_Mod_GhostExchange, only: gather_P_to_root, mpi_io_barrier
    implicit none
    type(ARES_domain_type), intent(inout) :: domain
    type(ORION_data), intent(inout)       :: IOfield
    character(llen), intent(in)           :: file
    ! Local
    character(len=llen) :: path
    character(len=llen) :: localpath_vtk
    character(len=llen) :: written   ! The file the output writes, named by its warning
    character(len=llen) :: name
    character(len=len(obj_io%Ovarnames)) :: vtknames
    integer             :: E_IO, b, c
    real(R8P)           :: counters(size(restart_counter_names))

    ! Gather P from all ranks to root (collective — all ranks must call)
    call gather_P_to_root(domain)

    ! Output variables are computed by the rank that owns the block: the auxiliary
    ! ones need the metrics, the wall distance and the ghost cells, which root
    ! does not hold for remote blocks (geometry-only, interior P from the gather).
    if (mpi_is_root) then
      do b = 1, domain%nb
        if (is_local_block(b)) call Fill_Output_Vars ( domain%blk(b), domain%blk(b)%dim, IOfield%block(b)%vars )
      enddo
    endif

#ifdef USE_MPI
    if (mpi_size_ > 1) then
      block
        use mpi
        use ARES_Mod_GhostExchange, only: TAG_IO
        integer :: ierr, nreq, n, offset
        integer, allocatable :: reqs(:), stats(:,:)
        real(R8P), allocatable :: buf(:)

        allocate(reqs(domain%nb), stats(MPI_STATUS_SIZE, domain%nb))
        nreq = 0
        if (mpi_is_root) then
          ! Root: receive the remote blocks straight into IOfield
          do b = 1, domain%nb
            if (is_local_block(b)) cycle
            n = obj_io%Onvar * product(domain%blk(b)%dim)
            nreq = nreq + 1
            call MPI_IRECV(IOfield%block(b)%vars, n, MPI_DOUBLE_PRECISION, &
                           block_owner(b), TAG_IO, MPI_COMM_WORLD, reqs(nreq), ierr)
            call check_mpi_error(ierr)
          enddo
        else
          ! Non-root: fill the local blocks in one contiguous buffer and send them
          n = 0
          do b = 1, domain%nb
            if (is_local_block(b)) n = n + obj_io%Onvar * product(domain%blk(b)%dim)
          enddo
          allocate(buf(max(n, 1)))
          offset = 0
          do b = 1, domain%nb
            if (.not. is_local_block(b)) cycle
            n = obj_io%Onvar * product(domain%blk(b)%dim)
            call Fill_Output_Vars ( domain%blk(b), domain%blk(b)%dim, buf(offset+1:offset+n) )
            nreq = nreq + 1
            call MPI_ISEND(buf(offset+1), n, MPI_DOUBLE_PRECISION, &
                           0, TAG_IO, MPI_COMM_WORLD, reqs(nreq), ierr)
            call check_mpi_error(ierr)
            offset = offset + n
          enddo
        endif
        if (nreq > 0) then
          call MPI_WAITALL(nreq, reqs(1:nreq), stats(:,1:nreq), ierr)
          call check_mpi_error(ierr)
        endif
      end block
    endif
#endif

    if (mpi_is_root) then
      path = 'OUTPUT/'
      ! The counters a restart needs to go on as the uninterrupted run, the same in every format (Read_vtk_tec
      ! reads them)
      counters = [real(domain%iter,R8P), real(obj_io%output_number,R8P), real(obj_multigrid%MG_level,R8P), &
                  obj_sim_param%time_from_call, obj_sim_param%res_reference]

      ! The file of the output, for its write and its warning: OUTPUT/, file without its leading '/' and .vtm,
      ! .tec or .szplt (OUTPUT/field.tec)
      name = file
      if ( name(1:1) == '/' ) name = name(2:)
      ! Write the IOfield accordingly to the solution format
      if (index(obj_io%sol_format,'vtk')>0) then
        ! The names become XML attributes (Name="..."): the double quotes of the Tecplot list must go
        vtknames = obj_io%Ovarnames
        do c = 1, len_trim(vtknames)
          if ( vtknames(c:c) == '"' ) vtknames(c:c) = ' '
        enddo
        ! The block files go to OUTPUT/vtk/ and the .vtm lists them relative to its own
        ! folder (vtk/fieldBlockN.vts), as VTK readers and the restart resolve them: the
        ! leading '/' of file is dropped so that both paths share the prefix OUTPUT/.
        localpath_vtk = trim(path)//'vtk/'
        call execute_command_line('mkdir -p '//trim(localpath_vtk))
        ! The counters as field data, next to TIME and CYCLE. The time is the solution time of the Tecplot
        ! outputs: minus the global iteration count in a steady run
        written = trim(path)//trim(name)//'.vtm'
        E_IO = vtk_write_structured_multiblock(orion=IOfield,vtspath=trim(localpath_vtk)//trim(name), &
                                               vtmpath=trim(path)//trim(name),varnames=vtknames,time=IOfield%solutiontime, &
                                               cycle=int(obj_sim_param%iter_general,I4P), &
                                               fldnames=restart_counter_names,fldvalues=counters, &
                                               mode=trim(obj_io%atomic_output))
      else
        ! The counters as data set auxiliary data, next to CYCLE
        written = trim(path)//trim(name)//trim(IOfield%tec%extension)
        E_IO = tec_write_structured_multiblock(orion=IOfield,varnames=obj_io%Ovarnames, &
                                               filename=trim(written), &
                                               cycle=int(obj_sim_param%iter_general,I4P), &
                                               fldnames=restart_counter_names,fldvalues=counters, &
                                               mode=trim(obj_io%atomic_output))
      end if
      ! A write that fails (disk full, quota, permission) leaves the previous file, or with atomic-output = false a cut
      ! one: say so, and go on (the next output may succeed)
      if ( E_IO /= 0 ) write(*,'(A,I0,A)') ' [WARNING] '//trim(written)//' was not written (status ', E_IO, &
                                           '): disk full, quota or permission?'
      if ( E_IO /= 0 ) output_failed = .true.
    end if
    output_tried = .true.

    ! Synchronize all ranks after I/O
    call mpi_io_barrier()

  end subroutine Write_vtk_tec


  !> Output variables of one block: primitives, then T, rho, the speed of sound and the optional thermo,
  !> transport and eddy-viscosity ones, in the order of obj_io%Ovarnames.
  !> Needs the full block (P with ghosts, metrics, wall distance): call it on the owner.
  subroutine Fill_Output_Vars ( blk, nijk, out )
    use ARES_Advanced_Types_m
    use ARES_Config_Types_m, only: obj_io, obj_prec
    use ARES_Global_m
    use ARES_Parameters_m
    use ARES_Lib_RANS
    use IR_Precision
    use FLINT_Lib_Thermodynamic
    use ARES_Lib_Preconditioning
    use ARES_Base_Types_m, only: ARES_tensor_3D_type
    use ARES_Lib_Stencil_Metrics, only: Source_Metrics
    implicit none
    type(ARES_block_type), intent(in), target :: blk
    integer, intent(in)               :: nijk(3)
    real(R8P), intent(out)            :: out(obj_io%Onvar, nijk(1), nijk(2), nijk(3))
    ! Local
    integer :: i, j, k, pv
    real(8) :: p, rho, T, mu, kl, mut, entalpy, sound
    real(8) :: vel_gradient(3,3)
    type(ARES_tensor_3D_type), pointer :: Mi(:,:,:)   ! cell metric of the sources (Source_Metrics)

    out(1:nprim,:,:,:) = blk%P(:,1:nijk(1),1:nijk(2),1:nijk(3))
    call Source_Metrics ( blk, Mi )
    ! Auxiliary variables
    do k = 1, nijk(3) ; do j = 1, nijk(2) ; do i = 1, nijk(1)
      entalpy = blk%P(nh,i,j,k)
      p    = blk%P(np,i,j,k)
      T = ph2vars( p, entalpy, T_tab )
      rho = ph2vars( p, entalpy, rho_tab )
      sound = ph2vars( p, entalpy, sound_tab )
      pv = 3; out(nprim+1,i,j,k) = T; out(nprim+2,i,j,k) = rho
      out(nprim+3,i,j,k) = sound   ! the speed of sound of the state (the reference velocity is "Ur", with thermo)
      if (obj_io%write_thermo) then
        pv = pv + 1; out(nprim+pv,i,j,k) = ph2vars( p, entalpy, hT_tab ) ! cp = dh/dT
        if (obj_prec%enabled) then
          pv = pv + 1; out(nprim+pv,i,j,k) = Comp_Ur(Norm2(blk%P(nu:nw,i,j,k)), sound )
        endif
      endif
      if (obj_io%write_transport) then
        mu = ph2vars( p, entalpy, mi_tab2D )
        kl = ph2vars( p, entalpy, k_tab2D )
        pv = pv +1; out(nprim+pv,i,j,k) = mu
        pv = pv +1; out(nprim+pv,i,j,k) = kl
        if (nrans>0) then
          vel_gradient(:,1) = ( blk%P(nu:nw,i+1,j,k) - blk%P(nu:nw,i-1,j,k) )/2d0
          vel_gradient(:,2) = ( blk%P(nu:nw,i,j+1,k) - blk%P(nu:nw,i,j-1,k) )/2d0
          vel_gradient(:,3) = ( blk%P(nu:nw,i,j,k+1) - blk%P(nu:nw,i,j,k-1) )/2d0
          vel_gradient = matmul ( vel_gradient + 1d-40, Mi(i,j,k)%c )
          call Eddy_Viscosity ( mut=mut, rans_variables=blk%p(nt:,i,j,k), &
                                mul=mu, rho=rho, vel_gradient=vel_gradient, &
                                walldist=blk%yn(i,j,k), ks=blk%ks(i,j,k))
          pv = pv +1; out(nprim+pv,i,j,k) = mut
        end if
      endif
    enddo; enddo; enddo

  end subroutine Fill_Output_Vars


  !> Counts the solution outputs that fail one after the other (the field files written since the last call are one output)
  !> and stops the run, every rank together, at max_failed_outputs: the solution is then in memory only, and a run that
  !> goes on may compute to its end and save nothing. Fewer are a warning: the disk may be freed before the next output.
  subroutine Stop_On_Failed_Outputs ()
    use ARES_Mod_MPI, only: mpi_is_root, mpi_bcast_logical, mpi_stop_all
    implicit none
    character(len=100) :: message

    if (.not. output_tried) return
    call mpi_bcast_logical ( output_failed )
    failed_outputs = merge(failed_outputs + 1, 0, output_failed)
    output_tried  = .false.
    output_failed = .false.
    if ( failed_outputs == 0 ) return
    if ( failed_outputs >= max_failed_outputs ) then
      write(message,'(I0,A)') failed_outputs, ' solution outputs in a row were not written: disk full, quota or permission?'
      call mpi_stop_all ( trim(message) )
    endif
    if (mpi_is_root) write(*,'(A,I0,A,I0,A)') ' [WARNING] solution outputs not written in a row: ', failed_outputs, &
      ' (the run stops at ', max_failed_outputs, ')'

  end subroutine Stop_On_Failed_Outputs


  !> Removes the temporary files that a run stopped during a write of the field, wall or diagnostic outputs left in OUTPUT/
  !> (every grid level, numbered or not; Lib_AtomicFile of ORION), which no reader takes for an output. Rank 0, at the start
  !> and at the normal end of a run, when no output is being written. The block files of the VTK outputs, in OUTPUT/vtk/,
  !> are written under their own names, never under temporary ones.
  subroutine Clean_Output_Parts()
    use ARES_Global_m,  only: ARES_phase_prefix
    use ARES_Mod_MPI,   only: mpi_is_root
    use Lib_AtomicFile, only: atomic_clean
    implicit none

    if (.not. mpi_is_root) return
    call atomic_clean('OUTPUT/'//trim(ARES_phase_prefix)//'field')
    call atomic_clean('OUTPUT/'//trim(ARES_phase_prefix)//'wall')
    call atomic_clean('OUTPUT/'//trim(ARES_phase_prefix)//'diagnostic')

  end subroutine Clean_Output_Parts

end module ARES_IO_Solution
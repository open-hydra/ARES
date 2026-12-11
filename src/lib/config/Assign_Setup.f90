module ARES_Assign_Setup
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ir_precision
  
  implicit none
  private
  public :: Assign_Setup, Cycle_Error

contains

  subroutine Assign_Setup()
    use ARES_Config_Types_m
    use ARES_Global_m,            only: model, nRANS, Uref, emin
    use ARES_Parameters_m,        only: codename
    use ARES_Input_Registry,      only: Key_Is_Set
    use ARES_IO_Solution,         only: Setup_Input_Solution
    use ARES_Mod_Space,           only: Setup_Space_Scheme
    use ARES_Mod_Riemann,         only: Assign_Riemann_Solver
    use ARES_Mod_Newstate,        only: Assign_Integration_Variables
    use ARES_Mod_RANS,            only: Setup_RANS_Model
    !use ARES_Lib_RotatingFrame,   only: Setup_RotatingFrame
    use ARES_Lib_Preconditioning
    implicit none
    ! Local
    character(len=:), allocatable :: check, key

    ! Setting simulation type: navier-stokes is laminar without a turbulence model
    if (obj_sim_param%simulation_type=='euler') then
      model = 0
      if (obj_rans%model /= 'none' .and. obj_rans%model /= '') &
        obj_rans%error_message = '[ERROR] turbulence = '//trim(obj_rans%model)// &
          ' needs equations = navier-stokes in [ARES-Physics]: the euler equations are inviscid.'
      obj_rans%model = 'none'
    elseif (obj_sim_param%simulation_type=='navier-stokes') then
      if (obj_rans%model == 'none' .or. obj_rans%model == '') then
        model = 1
        obj_rans%model = 'none'
      else
        model = 2
      end if
    endif

    ! Auto-enable preconditioning when integration variables are preconditioned
    if ( trim(obj_time_scheme%integration_variables) == 'prec' ) then
      obj_prec%enabled = .true.
    else
      obj_prec%enabled = .false.
    end if

    ! Copy preconditioning parameters to global module
    Uref = obj_prec%Uref
    emin = obj_prec%emin

    ! Validate preconditioning parameters: must be < 0 (auto) or > 0 (explicit value)
    if ( obj_prec%enabled ) then
      if ( Uref == 0.0d0 ) then
        obj_prec%error_message = '[ERROR] preconditioning-Uref must be < 0 (auto=sound speed) or > 0 (explicit value). Zero is not allowed.'
      end if
      if ( emin == 0.0d0 ) then
        obj_prec%error_message = '[ERROR] preconditioning-eps-min must be < 0 (auto=default) or > 0 (explicit value). Zero is not allowed.'
      end if
    end if

    ! Setting input solution
    call Setup_Input_Solution()

    ! Space
    call Setup_Space_Scheme()
    call Assign_Riemann_Solver()

    ! Validate Riemann solver for preconditioned integration
    if ( obj_prec%enabled ) then
      if ( trim(obj_riemann%name) /= 'Preconditioned HLLC' ) then
        obj_riemann%error_message = '[ERROR] Preconditioning requires Riemann solver "HLLC Prec". ' // &
          'Current selection: "' // trim(obj_riemann%description) // '" is not compatible.'
      end if
    else
      if ( trim(obj_riemann%name) == 'Preconditioned HLLC' ) then
        obj_riemann%error_message = '[ERROR] Riemann solver "HLLC Prec" requires preconditioned integration variables (integration-variables = prec).'
      end if
    end if

    ! Time
    if (obj_time_scheme%solver_type /= 'euler') then
      read(obj_time_scheme%solver_type(3:3), *) obj_time_scheme%n_rk
    else
      obj_time_scheme%n_rk = 1
    end if
    ! time-accurate is taken here only, for the whole run: the stepping and the checks of the set-up (IRS, the turbulence
    ! sources) follow it (ARES_postprocess keeps it at a reading of input.ini during the run)
    obj_time_scheme%time_accurate_setup = obj_time_scheme%time_accurate
    ! IRS is on when irs-beta > 0; irs-beta is taken here only, for the whole run
    obj_irs%beta_setup = obj_irs%beta
    obj_irs%enabled = obj_irs%beta > 0d0
    obj_irs%at_setup = obj_irs%enabled
    call Assign_Integration_Variables()

    ! Assign RANS model
    call Setup_RANS_Model()

    ! Turbulence sources in time-accurate runs (time-accurate, or a time-accurate HYDRA coupling): explicit, whatever
    ! point-implicit says. A warning recalls it when input.ini sets point-implicit to true; a run that leaves the key out
    ! takes its default, which the warning does not concern. The warning of the rotation-curvature correction (-RC) in
    ! time-accurate runs is written by Print_Warnings (Wrap_Setup)
    if (model == 2 .and. ( obj_time_scheme%time_accurate .or. obj_sim_param%HYDRA_time_accurate ) .and. &
        obj_rans%point_implicit .and. Key_Is_Set(trim(codename)//'-Turbulence', 'point-implicit')) &
      obj_time_scheme%warning_message = '[WARNING] point-implicit is not applied in '// &
        'time-accurate runs: the turbulence sources are explicit, and the time step includes their stiffness.'
    ! SAcomp: Compressibility_Correction (Lib_Spalart) takes c from c^2 f(c) = 25 Omega nu~ fv1 / a, a number against a
    ! speed, so the factor it gives the production depends on the units; until the correction is checked against its
    ! source, the model is refused
    if (model == 2 .and. obj_rans%SAcomp) obj_rans%error_message = '[ERROR] turbulence = SAcomp: its '// &
      'compressibility correction solves c^2 f(c) = 25 Omega nu_t / a, a number against a speed, so the result '// &
      'depends on the units. Use SA or another turbulence model.'

    ! Assign Rotating frame
    !call Setup_RotatingFrame()

    ! Set preconditioning description
    if ( obj_prec%enabled ) then
      obj_prec%description = 'Weiss-Smith preconditioning enabled'
    else
      obj_prec%description = 'none'
    end if

    !! Descriptions, warnings and errors

    ! Simulation type
    if (obj_sim_param%simulation_type == 'euler') then
      obj_sim_param%description = 'Euler'
    else if (obj_sim_param%simulation_type == 'navier-stokes') then
      obj_sim_param%description = 'Navier-Stokes'
    end if
    ! Time scheme
    if (obj_time_scheme%solver_type == 'euler') then
      obj_time_scheme%description = 'Explicit Euler'
    else if (obj_time_scheme%solver_type == 'RK2') then
      obj_time_scheme%description = 'Second-order Runge-Kutta'
    else if (obj_time_scheme%solver_type == 'RK3') then
      obj_time_scheme%description = 'Third-order Runge-Kutta'
    end if
    if (obj_time_scheme%time_accurate) then
      obj_time_scheme%description = trim(obj_time_scheme%description)//' with time-accurate switch enabled'
    end if
    if (obj_irs%enabled) then
      obj_irs%description = 'Beta set to '//trim(str(.true.,real(obj_irs%beta)))// &
                            ', variables: '//trim(obj_irs%variables)
    end if
    ! IRS accelerates steady runs: the smoothed residual changes the transient of a time-accurate run, also of a
    ! time-accurate coupling (hydra sets HYDRA_time_accurate before the set-up)
    if (obj_irs%enabled .and. (obj_time_scheme%time_accurate .or. obj_sim_param%HYDRA_time_accurate)) then
      obj_irs%error_message = '[ERROR] Implicit residual smoothing (irs, irs-beta > 0) is supported only for '// &
                              'steady/pseudo-time runs.'
    end if
    ! The low-Mach preconditioning changes the acoustic waves of a time-accurate transient (Theory Guide)
    if (obj_prec%enabled .and. (obj_time_scheme%time_accurate .or. obj_sim_param%HYDRA_time_accurate)) then
      obj_prec%error_message = '[ERROR] Preconditioning (integration-variables = prec, riemann-solver = HLLC Prec) '// &
                               'is supported only for steady/pseudo-time runs.'
    end if
    ! Multigrid FAS cycle: its arrays are allocated at setup only (Setup_Multigrid), on the coarser levels
    if (trim(obj_multigrid%cycle) /= 'none' .and. obj_multigrid%MGL > 1) then
      obj_multigrid%cycle_at_setup = .true.
      obj_multigrid%description = trim(obj_multigrid%cycle)//'-cycle'
    ! hydra's coupled cycle (HYDRA_FAS): the arrays of a cycle, ARES's own cycle off
    else if (obj_sim_param%HYDRA_FAS .and. obj_multigrid%MGL > 1) then
      obj_multigrid%cycle_at_setup = .true.
      obj_multigrid%description = 'coupled cycle of hydra-AF ([HYDRA-Multigrid])'
    end if
    ! The FAS cycle accelerates steady runs: the forcing term changes the transient of a time-accurate run. The checks
    ! that a reading of input.ini during the run can break too are those of Cycle_Error
    if (obj_multigrid%cycle_at_setup .and. &
        (obj_time_scheme%time_accurate .or. obj_sim_param%HYDRA_time_accurate)) then
      obj_multigrid%error_message = '[ERROR] The multigrid cycle (cycle = v, w) is supported only for '// &
                                    'steady/pseudo-time runs.'
    else
      call Cycle_Error(check, key)
      if (len(check) > 0) obj_multigrid%error_message = check
    end if
    ! Space scheme
    ! ... written in Mod_Space ...
    ! Transport
    ! (an error message, on which the set-up stops: Stop_Simulation)
    if (model>0 .and. obj_transport%description=='Unavailable') &
      obj_transport%error_message = '[ERROR] Transport properties are unavailable for the selected phase: '// &
                                    'cannot run Navier-Stokes simulation'

  end subroutine Assign_Setup


  !> The checks of the set-up on the multigrid cycle (cycle = v, w) that a reading of input.ini during the run can break:
  !> the cycle needs the coarser grid levels and, its arrays being allocated at set-up only (Setup_Multigrid), cannot be
  !> switched on in a run started without it; the running level iterates only in its pre- and post-smoothing; the RANS
  !> equations on the coarse levels (cycle-turbulence) are those of a one- or two-equation model only (Cycle_Turbulence of
  !> ARES_Lib_Multigrid). Its error and the key the error names, or empty strings. At set-up (Assign_Setup, once
  !> cycle_at_setup is set) and at every reading of input.ini during the run, on the values read (Read_Inifile_Runtime):
  !> the run never goes on with values that its set-up refuses
  subroutine Cycle_Error(out, key)
    use ARES_Config_Types_m, only: obj_multigrid, obj_sim_param
    use ARES_Global_m,       only: model, nrans
    implicit none
    character(len=:), allocatable, intent(out) :: out, key

    out = ''
    key = ''
    if (trim(obj_multigrid%cycle) == 'none' .and. .not. obj_sim_param%HYDRA_FAS) return
    if (obj_multigrid%MGL < 2) then
      key = 'cycle'
      out = '[ERROR] The multigrid cycle (cycle = v, w) needs the coarser grid levels: levels > 1 in the Multigrid '// &
            'section, or cycle = none.'
    else if (.not. obj_multigrid%cycle_at_setup) then
      key = 'cycle'
      out = '[ERROR] The run started without the multigrid cycle, which cannot be switched on during the run (its '// &
            'arrays exist only when it is on at set-up).'
    else if (obj_multigrid%pre_iter + obj_multigrid%post_iter < 1) then
      key = 'pre-iter'
      out = '[ERROR] The multigrid cycle needs pre-iter + post-iter of at least 1.'
    else if (obj_multigrid%cycle_turbulence .and. model == 2 .and. nrans > 2) then
      key = 'cycle-turbulence'
      out = '[ERROR] cycle-turbulence = true needs a RANS model of one or two equations: the multigrid cycle does '// &
            'not solve the equations of a Reynolds-stress model (SSG/LRR) on its coarse levels; set it to false.'
    end if

  end subroutine Cycle_Error

end module ARES_Assign_Setup
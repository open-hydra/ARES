module ARES_Read_Numerics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ARES_Config_Types_m
  use ARES_Input_Registry
  
  implicit none
  private
  public :: Register_Numerics

contains

  subroutine Register_Numerics (nmgl)
    use ARES_Parameters_m
    use IR_precision
    implicit none
    ! Local
    integer, intent(in) :: nmgl
    character(len=llen) :: section

    section = trim(codename)//'-Numerics'

    !! ------------------------------------------------------
    !! Time Scheme ------------------------------------------
    !! ------------------------------------------------------
    obj_time_scheme%warning_message = 'none'
    obj_time_scheme%error_message   = 'none'
    obj_time_scheme%description     = 'none'

    ! Solver-type
    call reg%add( trim(section), 'time-scheme', obj_time_scheme%solver_type, 'euler', 'Time integration solver', 'euler, RK2, RK3', .true. )

    ! Stability coefficients and related options
    call reg%add( trim(section), 'cfl', obj_time_scheme%cfl, '0.5', &
                  'CFL number of the convective spectral radii summed over the directions (RK2 <= 1, RK3 <= 1.17)', '> 0', .true. )
    call reg%add( trim(section), 'vnn', obj_time_scheme%vnn, '0.3', &
                  'Diffusion number of the largest diffusivity summed over the directions (RK2 <= 0.5, RK3 <= 0.62)', &
                  '> 0', .false. )
    call reg%add( trim(section), 'cfl-rise-threshold', obj_time_scheme%rampa_cfl_iter, '0', 'Iterations over which the time step is ramped up from 1/N of its value (0 = off)', '>= 0', .false. )

    ! Time-accurate switch
    call reg%add( trim(section), 'time-accurate', obj_time_scheme%time_accurate, '.false.', 'Time-accurate switch (false = march to steady state; read at setup only)', 'logical', .true. )

    ! New state
    call reg%add( trim(section), 'integration-variables', obj_time_scheme%integration_variables, 'prim', 'Update variables: primitive (prim) or preconditioned (prec, with riemann-solver = HLLC Prec)', 'prim, prec', .false. )

    ! Implicit residual smoothing --------------------------
    obj_irs%description     = 'none'
    obj_irs%warning_message = 'none'
    obj_irs%error_message   = 'none'
    call reg%add( trim(section), 'irs-beta', obj_irs%beta, '0.0', &
          'Implicit Residual Smoothing coefficient (> 0 switches IRS on; read at setup only; steady runs only; '// &
          '0.5 damps the shortest wave the most)', &
          '>= 0', .false. )
    call reg%add( trim(section), 'irs-variables', obj_irs%variables, 'all', &
          'Residuals smoothed by IRS: all (also the RANS equations; for Spalart-Allmaras: the k-omega models can '// &
          'diverge with all) or flow (mass, momentum, energy)', 'flow, all', .false. )


    ! Preconditioning (enabled automatically when integration-variables = prec)
    obj_prec%description     = 'none'
    obj_prec%warning_message = 'none'
    obj_prec%error_message   = 'none'
    obj_prec%enabled         = .false.
    call reg%add( trim(section), 'preconditioning-Uref', obj_prec%Uref, '-1.0', 'Reference velocity for preconditioning (< 0 = local sound speed; it sets U_r only: alpha takes the speed of sound)', '', .false. )
    call reg%add( trim(section), 'preconditioning-eps-min', obj_prec%emin, '-1.0', 'Minimum cut-off epsilon of the preconditioning parameter (< 0 = default 0.10)', '', .false. )

    !! ------------------------------------------------------
    !! Space Scheme ------------------------------------------
    !! ------------------------------------------------------

    ! Space Discretization ---------------------------------
    obj_space_scheme%description     = 'none'
    obj_space_scheme%warning_message = 'none'
    obj_space_scheme%error_message   = 'none'
    call reg%add( trim(section), 'space-reconstruction', obj_space_scheme%space_reconstruction, 'none', 'Space reconstruction method', 'MUSCL, first-order, none', .true. )
    call reg%add( trim(section), 'flux-limiter', obj_space_scheme%flux_limiter, 'none', &
          'Flux limiter for MUSCL reconstruction (van Leer if omitted or none; ignored with first-order; mc and MC are the '// &
          'same limiter)', &
          'vanalbada, minmod, superbee, vanleer, mc, MC, LIMO3, none', .false. )
    call reg%add( trim(section), 'diffusive-metric', obj_space_scheme%diffusive_metric, 'stencil', &
                  'Face metric of the viscous fluxes: stencil takes the face Jacobian from the same differences of '// &
                  'the cell centres as the face gradient, exact for a linear field on any mesh (at the symmetry faces and the '// &
                  'k faces of type 200 for the linear fields that they allow) except at the chimera faces (102), which take '// &
                  'the inverse of the mean of the inverse metrics of the two cells with every value, and at the symmetry '// &
                  'faces with one cell across them, which take the metric of the cell; mean takes the mean of the two '// &
                  'metrics (the faces between blocks and of type 200 the inverse of the mean of the inverse metrics), '// &
                  'overstates the gradient by (1+r)^2/(4r) at a cell-size ratio r and does not converge next to a symmetry '// &
                  'plane (300) that bounds a sector of a polar mesh', &
                  'stencil, mean', .false. )


    ! Riemann solver ---------------------------------------
    obj_riemann%description     = 'none'
    obj_riemann%warning_message = 'none'
    obj_riemann%error_message   = 'none'
    call reg%add( trim(section), 'riemann-solver', obj_riemann%description, 'HLLC', 'Riemann (numerical flux) solver (HLLC Prec with prec only, and prec with HLLC Prec only; HLLC Rotated on 2-D meshes only)', 'Rusanov, PLLF, HLLE, HLLC, HLLC Prec, HLLC Rotated', .false. )


    ! Multigrid levels --------------------------------------
    call Register_Multigrid_Levels(nmgl)

    !! ------------------------------------------------------
    !! ------------------------------------------------------

  end subroutine Register_Numerics


  subroutine Register_Multigrid_Levels(nmgl)
    use ARES_Config_Types_m
    use ARES_Parameters_m
    use IR_precision
    implicit none
    integer, intent(in) :: nmgl
    integer :: m
    character(len=llen) :: option, section

    ! Allocate iteration threshold array for each level
    obj_multigrid%MGL = max(nmgl, 1)
    allocate( obj_multigrid%iter_threshold(obj_multigrid%MGL) )
    obj_multigrid%iter_threshold = 0

    ! Register per-level iteration parameters (level1-iter, level2-iter, ...): 0, the default, runs the finest level to
    ! iter-threshold (Setup_Multigrid) and a coarse level for one iteration
    ! HYDRA coupling registers them under a dedicated section.
    if (.not. obj_sim_param%HYDRA_MG) then
      do m = 1, obj_multigrid%MGL
        write(option,'(A5,I0,A5)') 'level', m, '-iter'
        call reg%add( trim(codename)//'-Multigrid', trim(option), obj_multigrid%iter_threshold(m), '0', 'Iterations for multigrid level '//trim(str(.true.,m))//' (re-read at runtime; 0 = iter-threshold on level 1, one iteration on a coarse level)', '>= 0', .false. )
      enddo
      call reg%add( trim(codename)//'-Multigrid', 'prolongated-diter', obj_multigrid%prolongated_diter, '0', &
        'Coarse levels: least level iterations between two writes of field/wall-prolongated, which are always written at the end of a level (0 = with every field write; re-read at runtime)', '>= 0', .false. )
    else
      do m = 1, obj_multigrid%MGL
        write(option,'(A5,I0,A5)') 'level', m, '-iter'
        call reg%add( 'HYDRA-Multigrid', trim(option), obj_multigrid%iter_threshold(m), '0', 'Iterations for multigrid level '//trim(str(.true.,m))//' (re-read at runtime; 0 = iter-threshold on level 1, one iteration on a coarse level)', '>= 0', .false. )
      enddo
      call reg%add( 'HYDRA-Multigrid', 'prolongated-diter', obj_multigrid%prolongated_diter, '0', &
        'Coarse levels: least level iterations between two writes of field/wall-prolongated, which are always written at the end of a level (0 = with every field write; re-read at runtime)', '>= 0', .false. )
    endif

    ! Multigrid FAS cycle -------
    obj_multigrid%description     = 'none'
    obj_multigrid%error_message   = 'none'
    obj_multigrid%cycle             = 'none'
    ! Defaults of the cycle: two smoothing iterations before the coarse-grid visit, none after, the restricted residual
    ! in full and half the prolongated correction
    obj_multigrid%pre_iter          = 2
    obj_multigrid%post_iter         = 0
    obj_multigrid%coarse_iter       = 1
    obj_multigrid%damp_restriction  = 1d0
    obj_multigrid%damp_prolongation = 0.5d0
    obj_multigrid%cycle_start       = 0
    obj_multigrid%cycle_turbulence  = .false.
    obj_multigrid%cycle_turbulence_start = 0
    section = trim(codename)//'-Multigrid'
    ! Under hydra the schedule is [HYDRA-Multigrid]'s; with its coupled cycle (HYDRA_FAS) only the keys below
    if (obj_sim_param%HYDRA_MG) then
      if (obj_sim_param%HYDRA_FAS) call Register_Cycle_Own_Keys ()
      return
    endif
    call reg%add( trim(section), 'cycle', obj_multigrid%cycle, 'none', &
      'FAS cycle on the levels below the running one: none = grid sequencing only, v, w (steady runs; a run started '// &
      'without it cannot switch it on)', 'none, v, w', .false. )
    call reg%add( trim(section), 'pre-iter', obj_multigrid%pre_iter, '2', &
      'FAS: smoothing iterations on a level before its coarse-grid visit', '>= 0', .false. )
    call reg%add( trim(section), 'post-iter', obj_multigrid%post_iter, '0', &
      'FAS: smoothing iterations on a level after the coarse-grid correction', '>= 0', .false. )
    call reg%add( trim(section), 'coarse-iter', obj_multigrid%coarse_iter, '1', &
      'FAS: smoothing iterations on the coarsest level of a cycle', '> 0', .false. )
    call reg%add( trim(section), 'cycle-start', obj_multigrid%cycle_start, '0', &
      'FAS: iteration of the running level from which the cycle acts; before it the level iterates as in grid '// &
      'sequencing (0: from the first iteration)', '>= 0', .false. )
    call Register_Cycle_Own_Keys ()

  contains

    !> The keys of a cycle that stay ARES's under hydra's coupled cycle
    subroutine Register_Cycle_Own_Keys ()
      call reg%add( trim(section), 'damp-restriction', obj_multigrid%damp_restriction, '1.0', &
        'FAS: factor of the restricted residual in the forcing term of a cycle', 'in (0, 1]', .false. )
      call reg%add( trim(section), 'damp-prolongation', obj_multigrid%damp_prolongation, '0.5', &
        'FAS: factor of the prolongated coarse-grid correction of a cycle', 'in (0, 1]', .false. )
      call reg%add( trim(section), 'cycle-turbulence', obj_multigrid%cycle_turbulence, '.false.', &
        'FAS: the equations of a one- or two-equation RANS model also on the coarse levels of a cycle, with forcing term '// &
        'and correction (.false.: frozen at the restricted state)', 'logical', .false. )
      call reg%add( trim(section), 'cycle-turbulence-start', obj_multigrid%cycle_turbulence_start, '0', &
        'FAS: iterations of the running level after cycle-start from which cycle-turbulence acts; before it the RANS '// &
        'equations stay frozen on the coarse levels (0: from the start of the cycle)', '>= 0', .false. )
    end subroutine Register_Cycle_Own_Keys

  end subroutine Register_Multigrid_Levels  

end module ARES_Read_Numerics
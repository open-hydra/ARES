module ARES_Config_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ARES_Parameters_m

  implicit none
  private

  !! ------------------------------------------------------
  !! Simulation Parameters --------------------------------
  !! ------------------------------------------------------
  type :: simulation_parameters_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    logical   :: newrun           ! Flag di restart
    real(R8)  :: res_threshold    ! Residuo min. per arresto esecuzione
    real(R8)  :: time_threshold   ! Tempo max per arresto esecuzione 
    integer   :: iter_threshold            ! Numero max iterate per arresto esecuzione
    character(len=clen) :: simulation_type ! Gas dynamics equations (euler, navier-stokes)
    real(R8)  :: Sc               ! Laminar (molecular) Schmidt number (unused: ARES solves a single species)
    ! Useful variables
    integer         :: iter_general     ! Number of iteration - including all MG levels
    integer         :: iter_from_call
    real(R8)        :: time_from_call
    real(R8), allocatable :: residuotot(:)
    real(R8)        :: res_reference = 0._R8   ! Pressure residual of the first iteration (grid level), the unit of res-threshold
    logical         :: res_restored = .false.  ! res_reference read with the restart solution: its first iteration keeps it
    integer         :: nthreads         ! Number of threads for simulation
    real(R8)        :: cputime(2)       ! Simulation time duration
    integer         :: TODO             ! Decide solve and/or postprocess
    logical         :: HYDRA_time_accurate = .false.
    logical         :: HYDRA_postprocess   = .false.
    logical         :: HYDRA_MG = .false.
    logical         :: HYDRA_FAS = .false.  ! hydra's coupled FAS cycle ([HYDRA-Multigrid] cycle)
  end type simulation_parameters_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Input-Output -----------------------------------------
  !! ------------------------------------------------------
  !> Counters stored with every solution (field data of the vtk files, data set auxiliary data of
  !> the Tecplot files) and read back by a restart, so that the restarted run goes on as the uninterrupted one would: CFL ramp and
  !> output cadence, output numbering, residual history and probe rows, multigrid level,
  !> convergence test; and what a restart reads of the time of its solution, in every format.
  type :: restart_counters_t
    logical   :: found = .false.            ! The restart solution holds the counters
    logical   :: time_found = .false.       ! The restart solution holds a time (vtk TIME, Tecplot SOLUTIONTIME)
    logical   :: steady = .false.           ! The restart solution is a steady one: negative time (vtk TIME, Tecplot SOLUTIONTIME)
    integer   :: cycle = 0                  ! Iteration count over all grid levels (CYCLE)
    integer   :: iteration = 0              ! Iteration count of the grid level of the solution
    integer   :: output_number = 0          ! Number of the last numbered solution
    integer   :: grid_level = 1             ! Grid level being solved
    real(R8)  :: last_output_time = 0._R8   ! Time of the last time-based solution
    real(R8)  :: res_reference = 0._R8      ! Pressure residual of the first iteration of the grid level
    logical   :: res_found = .false.        ! The solution holds it
  end type restart_counters_t

  type :: io_t
    character(len=llen)  :: warning_message
    character(len=llen)  :: error_message
    character(len=llen)  :: description
    ! USER-DEFINED INPUTS
    integer              :: sol_diter, res_diter   ! iteration interval to save the solution
    real(R8)             :: sol_dtime              ! time interval to save the solution
    logical              :: sol_overwrite      ! switch to overwrite the solution
    character(len=llen)  :: sol_format, ini_format   ! solution format (native,tecplot,vtk) and formatting (ascii,raw)
    character(len=llen)  :: sol_variables, wall_variables   ! Variables to be printed in solution and wall files
    integer              :: shell_diter  ! Shell update
    integer              :: ini_diter    ! input.ini update
    character(len=llen)  :: ini_error    ! input.ini read again with an error: warn (the reading not taken) or stop
    integer              :: timer_diter  ! Wall-clock timing report (0 = off)
    character(len=llen)  :: decomposition_map   ! Block-to-rank map in INPUT/ (none: ARES assigns the blocks)
    character(len=llen)  :: atomic_output  ! How the output files are written: true, nosync or false (Lib_AtomicFile of ORION)
    ! Useful variables
    character(len=llen)  :: nameinit  ! Initial file name
    logical              :: write_thermo, write_transport
    character(len=hlen)  :: Ovarnames, ORANSname
    integer              :: Onvar
    real(R8)             :: IOtime
    logical              :: write_wall, write_wall_mechanical, write_wall_thermal, write_wall_mass
    character(len=hlen)  :: Owallnames
    integer              :: Onwall
    integer              :: unitRES             ! Residuals file unit
    character(len=llen)  :: unitRES_format      ! Format for residual_history_file
    integer              :: output_number = 0   ! Number of the last numbered solution (sol-overwrite = false)
    type(restart_counters_t) :: restart         ! Counters read with the restart solution
  end type io_t

  type :: io_probes_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8)            :: dtime
    integer             :: diter
    character(len=clen) :: file
    character(len=hlen) :: varnames
    integer             :: iloc(4)
    real(R8)            :: loc(3)
    ! Useful variables
    ! ...
  end type io_probes_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!! NUMERICAL SCHEME !!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Time Scheme ------------------------------------------
  !! ------------------------------------------------------
  type :: time_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: solver_type      ! Solver type (explicit/implicit)
    real(R8)            :: cfl              ! Parametro di stabilita' convettiva
    real(R8)            :: vnn              ! Parametro di stabilita' diffusiva
    integer             :: rampa_cfl_iter   ! Numero di iterazioni per rampa di cfl
    logical             :: time_accurate    ! Flag per integrazione time-accurate
    integer             :: n_RK
    character(len=llen) :: integration_variables ! Integration variables (prim/prec), as input.ini gives them
    character(len=llen) :: integration_name = '' ! Their name in the set-up summary
    ! Useful variables
    logical             :: time_accurate_setup = .false. ! time-accurate of the set-up: the value of the whole run (not read again)
  end type time_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Implicit residual smoothing --------------------------
  !! ------------------------------------------------------
  type irs_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8)  :: beta
    character(len=llen) :: variables           ! all (also the RANS equations) or flow (mass, momentum, energy)
    ! Useful variables
    logical   :: enabled = .false.             ! IRS on: irs-beta > 0 at set-up, for the whole run
    real(R8)  :: beta_setup = 0.0_R8           ! irs-beta of the set-up: the value of the whole run (not read again)
    logical   :: at_setup = .false.            ! IRS on at setup: only then are its arrays allocated
  end type irs_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Weiss-Smith Preconditioning --------------------------
  !! ------------------------------------------------------
  type prec_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8)  :: Uref, emin
    ! Useful variables
    logical   :: enabled
  end type prec_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Space Discretization ---------------------------------
  !! ------------------------------------------------------
  type :: space_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: space_reconstruction ! Space reconstruction method
    character(len=llen) :: flux_limiter         ! Flux limiter for space reconstruction, as input.ini gives it
    character(len=llen) :: limiter_name = ''    ! Name of the limiter in use in the set-up summary (blank: first order)
    character(len=llen) :: diffusive_metric     ! Face metric of the viscous fluxes (stencil/mean)
    ! Useful variables
    logical :: SD
    logical :: stencil_metric = .true.          ! diffusive_metric == stencil
    integer :: metric_mode = 2                  ! 0 mean, 2 stencil (ARES_Lib_Stencil_Metrics)
  end type space_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Riemann solver ---------------------------------------
  !! ------------------------------------------------------
  type :: riemann_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description          ! The solver as input.ini gives it (riemann-solver)
    character(len=llen) :: name = ''            ! Its name in the set-up summary
    ! USER-DEFINED INPUTS
    ! Useful variables
    logical  :: SD
  end type riemann_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Shock Detector ---------------------------------
  !! ------------------------------------------------------
  type :: shock_detector_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    logical :: SD
  end type shock_detector_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Multigrid --------------------------------------------
  !! ------------------------------------------------------
  type :: multigrid_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    integer              :: MGL                ! Number of multigrid levels
    integer, allocatable :: iter_threshold(:)  ! Number of iterations for each level
    integer              :: prolongated_diter = 0  ! Level iterations between two prolongated writes (0: with every field write)
    character(len=llen)  :: cycle              ! FAS cycle: none (grid sequencing only), v, w
    integer              :: pre_iter           ! Smoothing iterations on a level before its coarse-grid visit
    integer              :: post_iter          ! Smoothing iterations on a level after the coarse-grid correction
    integer              :: coarse_iter        ! Smoothing iterations on the coarsest level of a cycle
    real(R8)             :: damp_restriction   ! Factor of the restricted residual in the forcing term
    real(R8)             :: damp_prolongation  ! Factor of the prolongated correction
    integer              :: cycle_start        ! Iteration of the running level from which the cycle acts
    logical              :: cycle_turbulence   ! RANS equations also on the coarse levels of a cycle
    integer              :: cycle_turbulence_start  ! ... from this many iterations after cycle_start
    ! Useful variables
    integer, public :: MG_level    ! Current MG-level being solved
    logical, public :: change_MG   ! Logical variable to change MG-level
    integer, public :: prolongated_last = 0  ! Level iteration of the last prolongated write on the current level
    logical, public :: cycle_at_setup = .false.  ! FAS cycle on at setup: only then are its arrays allocated
  end type multigrid_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! BC ---------------------------------------------------
  !! ------------------------------------------------------
  type :: io_bc_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    logical, allocatable :: viscous_flag(:,:)
    logical, allocatable :: coupling_flag(:,:)
  end type io_bc_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!! PHYSICS !!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Turbulence closure -----------------------------------
  !! ------------------------------------------------------
  type :: rans_t
    character(len=llen)   :: warning_message
    character(len=llen)   :: error_message
    character(len=llen)   :: description
    ! USER-DEFINED INPUTS
    real(R8) :: Sct    ! Schmidt turbolento
    real(R8) :: Prt    ! Prandtl turbolento
    character(len=llen) :: model
    logical :: SAcomp, SpalartShur, SAR, rough
    logical :: QCR2000, blowing_corr
    logical :: k_energy_coupling = .false. ! k in the total energy (k-energy-coupling: SST, Wilcox2006, SSGLRR)
    logical :: point_implicit  ! Point-implicit factor on the increment of the turbulence equations (steady runs)
    logical :: SA_noGrad = .false. ! SA without the term -(nu + nu~) grad rho . grad nu~ / sigma (SA-noGrad)
    character(len=llen) :: omega_wall_bc  ! omega wall condition: 'practical' or 'asymptotic'
    character(len=llen) :: wall_distance = 'exact' ! wall distance of the turbulence models: 'exact' or 'face-centre'
    character(len=llen) :: sst_production ! SST production: 'incompressible' or 'compressible'
    logical :: Prt_correction   ! Turbulent Prandtl correction for wall roughness
    logical :: sst_asymptotic       ! Impose the SST asymptotic omega solution on the near-wall cells
    integer :: sst_asymptotic_cells ! Number of cells off the wall where the asymptotic omega is imposed
    ! Useful variables
    logical :: RSM, SD
    logical :: LSC               ! SSG/LRR-w2019 length-scale correction of the omega equation
    real(R8) :: omega_wall_coef  ! coefficient C in omega_wall = C*mi_l/dist**2 (set by Setup_RANS_Model)
    logical :: sst_compressible  ! SST production with the dilatation terms (set by Setup_RANS_Model)
    logical :: SST = .false.     ! an SST model (SST, SST-RC), set by Setup_RANS_Model: the model of the run, which the
                                 ! reading of input.ini during the run does not change (sst-asymptotic acts with it only)
    logical :: k_energy_coupling_setup = .false. ! k-energy-coupling of the set-up: the value of the whole run (not read again)
  end type rans_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  
  !! Rotating-frame -----------------------------------
  !! ------------------------------------------------------
  type :: rot_t
    character(len=llen)   :: warning_message
    character(len=llen)   :: error_message
    character(len=llen)   :: description
    ! USER-DEFINED INPUTS
    logical               :: enabled
    real(R8)              :: omega                   !> Angular speed [rad/s]
    real(R8)              :: axis(3)                 !> Unit rotation axis
    real(R8)              :: origin(3)               !> A point on the axis [m]
    real(R8)              :: Omega_vec(3) = 0.0_R8   !> omega * axis  [rad/s]
    character(len=128)    :: axis_str      !> String read from registry, parsed in setup
    character(len=128)    :: origin_str    !> String read from registry, parsed in setup
    !> Number and string descriptors for stationary wall patches (registry-populated).
    !> Each stationary_face_str(k) = 'block_index face_direction', parsed in setup.
    integer :: n_stationary = 0
    character(len=32), allocatable :: stationary_face_str(:)
    !> Stationary wall patches in the lab frame, stored as (2, N) pairs:
    !>   stationary_face(1, k) = block index
    !>   stationary_face(2, k) = face direction (1-6)
    !> When ROTATING_FRAME is active, patches in this list receive
    !>   w_wall = -(Omega x r)  (casing/hub); all other type-5/6 walls use
    !>   w_wall = 0             (blades, default).
    !> If unallocated, all type-5/6 walls are treated as rotating (default).
    integer, allocatable :: stationary_face(:,:)
  end type rot_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!! OTHER TYPES !!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Basic  -----------------------------------------------
  !! ------------------------------------------------------
  type :: basic_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    ! ...
  end type basic_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! TARGET: the registry of input.ini keeps pointers to their components (ARES_Input_Registry, reg%add)
  type(simulation_parameters_t), public, target :: obj_sim_param
  type(io_t), public, target :: obj_io
  ! The value of atomic-output when input.ini does not give it: a program that runs ARES (hydra) sets it before the set-up
  character(len=8), public :: ARES_atomic_default = 'true'
  type(io_probes_t), allocatable, public, target :: obj_io_probes(:)
  type(io_bc_t), public, target :: obj_io_bc
  type(time_scheme_t), public, target :: obj_time_scheme
  type(irs_t), public, target :: obj_irs
  type(space_scheme_t), public, target :: obj_space_scheme
  type(riemann_t), public, target :: obj_riemann
  type(prec_t), public, target :: obj_prec
  type(multigrid_t), public, target :: obj_multigrid
  type(rans_t), public, target :: obj_rans
  type(rot_t), public, target :: obj_rot
  type(basic_t), public, target :: obj_thermo
  type(basic_t), public, target :: obj_transport
  type(basic_t), public, target :: obj_thermoinversion
  !! ------------------------------------------------------
  !! ------------------------------------------------------

end module ARES_Config_Types_m
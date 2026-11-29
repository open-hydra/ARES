module ARES_Read_Physics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ARES_Parameters_m
  use ARES_Config_Types_m, only: obj_rans, obj_rot, obj_sim_param
  use ARES_Input_Registry

  implicit none
  private
  public :: Register_Physics

contains

  subroutine Register_Physics()
    use ARES_Global_m
    use IR_Precision, only: str
    implicit none
    integer :: k
    character(len=:), allocatable :: section

    obj_rans%warning_message = 'none'
    obj_rans%error_message   = 'none'

    !! ------------------------------------------------------
    !! Physical models ------------------------
    !! ------------------------------------------------------
    ! The equations and the turbulence model
    section = trim(codename)//'-Physics'
    call reg%add(section, 'equations', obj_sim_param%simulation_type, '', 'Gas dynamics equations', 'euler , navier-stokes', .true.)
    call reg%add(section, 'turbulence', obj_rans%model, 'none', 'RANS turbulence model', 'SA, SA-R, SA-RC, SA-QCR2000, SA-rough, SA-rough-QCR2000, SAcomp, SST, SST-RC, Wilcox2006, SSGLRR, SSGLRR-SD, SSGLRR-w2019, SSGLRR-w2019-SD, none', .false.)
    ! Laminar (molecular) transport closure
    call reg%add(section, 'schmidt', obj_sim_param%Sc, '0.0', 'Laminar Schmidt number (unused: ARES solves a single species)', '>= 0', .false.)


    !! ------------------------------------------------------
    !! Turbulence -------------------------------------------
    !! ------------------------------------------------------
    ! The constants of the turbulence closure, then the options of the models
    section = trim(codename)//'-Turbulence'
    call reg%add(section, 'Prt', obj_rans%Prt, '0.90', 'Turbulent Prandtl number', '> 0', .false.)
    call reg%add(section, 'Sct', obj_rans%Sct, '0.90', 'Turbulent Schmidt number', '> 0', .false.)
    call reg%add(section, 'point-implicit', obj_rans%point_implicit, '.false.', 'Point-implicit factor 1/(1 + dt d) on the increment of the turbulence equations, steady runs only (time-accurate runs: explicit sources, stiffness in the time step)', 'logical', .false.)
    call reg%add(section, 'SA-noGrad', obj_rans%SA_noGrad, '.false.', 'SA models: drop the diffusion term -(nu + nu~)*grad(rho).grad(nu~)/sigma of variable density (.true. = SA source of the previous ARES versions, cb2 term only)', 'logical', .false.)
    call reg%add(section, 'omega-wall-bc', obj_rans%omega_wall_bc, 'practical', 'Omega wall condition for k-omega models and SSGLRR: Menter practical (60*nu/(beta1*y^2), beta1 of SST, for every model) or asymptotic (6*nu/(beta*y^2), the value of the y->0 limit set at the wall face, with the beta of the model, beta1 for SST and SSGLRR and beta0 for Wilcox2006; kept for comparison: practical is the wall condition of the references)', 'practical, asymptotic', .false.)
    call reg%add(section, 'wall-distance', obj_rans%wall_distance, 'exact', 'Wall distance of the turbulence models (yn, and the roughness of the nearest wall face): exact (minimum distance from the cell centre to the wall surface, NASA TMR) or face-centre (distance to the nearest centre of a wall face, as ARES did before the exact distance; kept to compare with the runs of that version: larger than the exact distance where the cell centre is not above a face centre, on skewed cells near the wall)', 'exact, face-centre', .false.)
    call reg%add(section, 'sst-production', obj_rans%sst_production, 'incompressible', 'SST production (NASA TMR naming): incompressible (P = mu_t*S^2, SST-2003m) or compressible (P = tau_ij*du_i/dx_j, SST-2003e, as OpenFOAM kOmegaSST: adds -2/3*mu_t*divU^2 - 2/3*rho*k*divU, and -2/3*gamma*rho*omega*divU to the omega equation)', 'incompressible, compressible', .false.)
    call reg%add(section, 'k-energy-coupling', obj_rans%k_energy_coupling, '.false.', 'SST, Wilcox2006, SSGLRR: k in the total energy, the full compressible RANS form of NASA TMR: -2/3*rho*k*delta_ij in the stress tensor of the momentum and energy equations (SSGLRR: the whole -rho*R_ij is there anyway), and the k-equation source (production - dissipation; SSGLRR: half the trace of the stress sources) taken from the mean-flow energy. .false. = TMR m/e variants. Read at setup only', 'logical', .false.)
    call reg%add(section, 'Prt-correction', obj_rans%Prt_correction, '.false.', 'Turbulent-Prandtl correction for wall roughness (SA with -rough only)', 'logical', .false.)
    call reg%add(section, 'sst-asymptotic', obj_rans%sst_asymptotic, '.false.', 'Impose the asymptotic solution omega = 6*nu/(beta_1*d^2) on the near-wall cells (SST only)', 'logical', .false.)
    call reg%add(section, 'sst-asymptotic-cells', obj_rans%sst_asymptotic_cells, '1', 'Number of cells off viscous walls where the asymptotic omega is imposed', '>= 1', .false.)

    
    !! ------------------------------------------------------
    !! Rotating Frame ---------------------------------------
    !! ------------------------------------------------------
    !section = trim(codename)//'-Rotating-Frame'
    !call reg%add(section, 'omega',  obj_rot%omega,      '0.0',    'Angular speed [rad/s]', '>= 0', .false.)
    !call reg%add(section, 'axis',   obj_rot%axis_str,   '0.0 0.0 1.0', 'Rotation axis direction (3 components)', '', .false.)
    !call reg%add(section, 'origin', obj_rot%origin_str, '0.0 0.0 0.0', 'Point on the rotation axis [m]', '', .false.)
    ! Stationary face entries (count scanned in Scan_Ini, strings allocated there)
    !do k = 1, obj_rot%n_stationary
    !  call reg%add(section, 'stationary-face-'//trim(str(.true.,k)), obj_rot%stationary_face_str(k), &
    !               '', 'Stationary face: block_index face_direction', '', .false.)
    !end do

    !! ------------------------------------------------------
    !! GSI --------------------------------------------------
    !! ------------------------------------------------------
    !! TODO: Refactor GSI material properties to registry
    !! For now: HDPE, PP, Paraffin, HTPB properties
    !! These require dedicated sections in config types
    !! ======================================================

  end subroutine Register_Physics

end module ARES_Read_Physics
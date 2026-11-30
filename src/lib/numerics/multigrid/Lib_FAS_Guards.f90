module ARES_Lib_FAS_Guards
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use ARES_Finite_m,   only: Not_Finite

  implicit none
  private
  public :: Admissible_State, Halve_Coarse_Update, Report_FAS_Update_Fallbacks

  !> Coarse-level stage updates halved by this process (Halve_Coarse_Update)
  integer(I8) :: fas_update_fallbacks = 0

  !> Halvings of a coarse update or of a correction whose state is not physical, before it is dropped
  integer, parameter, public :: FAS_HALVINGS = 10

contains

  !> Coarse level of a multigrid cycle: a stage update whose state is not physical is halved, down to
  !> 2**-FAS_HALVINGS, then dropped, instead of stopping the run (the forcing term makes the coarse problem other than a
  !> physical evolution). On input prim holds the state of the full update; prim_stage the state before it, primold that
  !> of the start of the step, update the primitive update of the stage
  subroutine Halve_Coarse_Update ( prim, prim_stage, primold, update, irk, n_rk )
    use ARES_Global_m
    use ARES_Lib_RK
    implicit none
    real(R8), intent(inout) :: prim(nprim)
    real(R8), intent(in)    :: prim_stage(nprim), primold(nprim), update(nprim)
    integer,  intent(in)    :: irk, n_rk
    ! Local
    integer  :: n
    real(R8) :: theta

    if ( Admissible_State( prim ) ) return

    !$omp atomic
    fas_update_fallbacks = fas_update_fallbacks + 1

    theta = 1d0
    do n = 1, FAS_HALVINGS + 1
      theta = 0.5d0 * theta
      if ( n == FAS_HALVINGS + 1 ) theta = 0d0
      prim = RK_Stage ( irk, n_rk, prim_stage, primold, theta * update )
      if ( Admissible_State( prim ) ) exit
    enddo

  end subroutine Halve_Coarse_Update


  !> Physical state for the multigrid cycle: finite flow variables, positive pressure, pressure and enthalpy within the
  !> fluid tables (Outside_Tables)
  logical function Admissible_State ( prim )
    use ARES_Global_m,             only: nprim, np, nh
    use ARES_Load_ThermoTransport, only: Outside_Tables
    implicit none
    real(R8), intent(in) :: prim(nprim)

    Admissible_State = .false.
    if ( any( Not_Finite(prim(np:nh)) ) .or. prim(np) <= 0d0 ) return
    Admissible_State = .not. Outside_Tables ( prim(np), prim(nh) )

  end function Admissible_State


  !> End of run: number of halved coarse updates over the ranks, if any. Collective
  subroutine Report_FAS_Update_Fallbacks ()
    use ARES_Mod_MPI, only: mpi_is_root, mpi_allreduce_sum_r8
    implicit none
    real(R8) :: total

    call mpi_allreduce_sum_r8 ( real(fas_update_fallbacks, R8), total )
    if ( mpi_is_root .and. total > 0d0 ) &
      write(*,'(A,I0)') ' Multigrid coarse smoothing updates halved (updated state not physical): ', nint(total, I8)

  end subroutine Report_FAS_Update_Fallbacks

end module ARES_Lib_FAS_Guards

module ARES_Lib_Newstate
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64

  implicit none
  private
  public :: Newstate_Preconditioned, Newstate_Primitive, Count_Negative_Turbulence, Report_Negative_Turbulence
  public :: check_and_fix_state

  !> Cell updates of this process in which a stage made nu~, k or omega negative, before the realizability floor
  integer(I8) :: n_negative_turbulence = 0

contains


  subroutine Newstate_Primitive ( domain, irk )
    use ARES_Advanced_Types_m
    use ARES_Config_Types_m, only: obj_time_scheme, obj_irs
    use ARES_Global_m
    use FLINT_Lib_Thermodynamic
    use ARES_Lib_RK
    use ARES_Lib_RANS
    use ARES_Lib_IRS
    use ARES_Mod_MPI, only: is_local_block
    use ARES_Lib_FAS_Guards, only: Halve_Coarse_Update

    implicit none
    type(ARES_domain_type), intent(inout) :: domain 
    integer, intent(in)                   :: irk
    ! Local
    integer :: i, j, k, s, b
    integer :: n_rk
    logical :: irs_enabled
    real(R8) :: irs_beta
    integer  :: irs_nsm
    real(R8) :: prim_stage(nprim)   ! state before the stage (coarse level of a multigrid cycle)

    n_rk        = obj_time_scheme%n_RK
    irs_enabled = obj_irs%enabled
    irs_beta    = obj_irs%beta
    irs_nsm     = nh
    if ( trim(obj_irs%variables) == 'all' ) irs_nsm = nprim

    do b = 1, domain % nb ! Loop over blocks
      if (.not. is_local_block(b)) cycle

      !$omp do collapse(3)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)

        ! Primitive variables residuals computation from conservation form residuals. 
        ! ResCons => ResPrim => ResPrim * dt/V. If no IRS, primitive variables
        ! are also updated. 
        if ( domain % fas_forcing ) prim_stage = domain % blk(b) % P(:,i,j,k)
        call compute ( domain % blk(b) % P(:,i,j,k), domain % blk(b) % PO(:,i,j,k),    &
                       domain % blk(b) % r(:,i,j,k), domain % blk(b) % dtlocal(i,j,k), &
                       domain % blk(b) % vol(i,j,k), irk, irs_enabled )

        if ( .not.irs_enabled ) then
          if ( domain % fas_forcing ) &
            call Halve_Coarse_Update ( domain%blk(b)%P(:,i,j,k), prim_stage, domain%blk(b)%PO(:,i,j,k), &
                                       domain%blk(b)%r(:,i,j,k), irk, n_rk )
          call check_and_fix_state(domain%blk(b)%P(:,i,j,k), b, i, j, k)
        endif

      enddo; enddo; enddo

    enddo

    if (irs_enabled) then

      call Residual_Smoothing ( domain, irs_beta, irs_nsm )
      
      do b = 1, domain % nb ! Loop over blocks
        if (.not. is_local_block(b)) cycle

        !$omp do collapse(3)
        do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
        do i = 1, domain % blk(b) % dim(1)  

          !% Apply irk-RK stage to get newstate in primitive variables form.
          if ( domain % fas_forcing ) prim_stage = domain % blk(b) % P(:,i,j,k)
          domain % blk(b) % P(:,i,j,k) = RK_Stage ( irk, n_rk, &
                                                        domain % blk(b) % P (:,i,j,k), &
                                                        domain % blk(b) % PO(:,i,j,k), &
                                                        domain % blk(b) % r (:,i,j,k)  )
          if ( domain % fas_forcing ) &
            call Halve_Coarse_Update ( domain%blk(b)%P(:,i,j,k), prim_stage, domain%blk(b)%PO(:,i,j,k), &
                                       domain%blk(b)%r(:,i,j,k), irk, n_rk )
          
          call check_and_fix_state(domain%blk(b)%P(:,i,j,k), b, i, j, k)

        enddo; enddo; enddo

      enddo ! end of loop over blocks

    endif

    contains

      subroutine compute ( prim, primold, residual, dt, volume, irk, irs_enabled )

        implicit none
        integer, intent(in) :: irk
        logical, intent(in) :: irs_enabled
        real(kind=8), intent(in) :: primold(nprim), dt, volume
        real(kind=8), intent(inout) :: prim(nprim), residual(nprim)
        ! Local
        real(kind=8) :: Tdiff, inv_volume, inv_rho, rho, velocity(3)
        real(kind=8) :: drdp, p, h, drh, Denom, Res(nprim)

        rho = ph2vars( prim(np), prim(nh), rho_tab ) 
        inv_volume  = 1d0 / volume
        inv_rho     = 1d0 / rho
        velocity = prim (nu:nw)

        !% Primitive residuals computation.
        p = prim(np)
        h = prim(nh)
        drdp = ph2vars( p, h, rp_tab ) ! Non preconditioned drho/dp
        drh  = ph2vars( p, h, rh_tab ) !  drho/dh
        Denom = 1.0_R8 / ( rho*drdp + drh )

        Res(np)  = Denom * ( ( (h - 0.5_R8*Norm2(velocity)**2)*drh + rho )*residual(np) + sum(velocity*drh*residual(nu:nw)) - drh*residual(nh) )
        Res(nu)   = -velocity(1)*inv_rho*residual(np) + inv_rho*residual(nu)
        Res(nv)   = -velocity(2)*inv_rho*residual(np) + inv_rho*residual(nv)
        Res(nw)   = -velocity(3)*inv_rho*residual(np) + inv_rho*residual(nw)
        Res(nh)   = Denom * ( ( (-h + 0.5_R8*Norm2(velocity)**2)*drdp + 1.0_R8 ) *residual(np) - sum(velocity*drdp*residual(nu:nw)) + drdp*residual(nh) )

        ! Turbulence (to do: include prod*vol into residual in spalart ...done)
        if (nprim > nh) Res (nt:nprim) = residual(nt:nprim)

        !% Time residual computation 
        residual = - Res * dt * inv_volume
        if ( .not.irs_enabled ) prim = RK_Stage ( irk, n_rk, prim, primold, residual )

      end subroutine compute 

  end subroutine Newstate_Primitive

  subroutine Newstate_Preconditioned ( domain, irk )
    use ARES_Advanced_Types_m
    use ARES_Config_Types_m, only: obj_time_scheme, obj_irs
    use ARES_Global_m
    use FLINT_Lib_Thermodynamic
    use ARES_Lib_RK
    use ARES_Lib_RANS
    use ARES_Lib_IRS
    use ARES_Lib_Preconditioning, only : Comp_Ur
    use ARES_Mod_MPI, only: is_local_block
    use ARES_Lib_FAS_Guards, only: Halve_Coarse_Update

    implicit none
    type(ARES_domain_type), intent(inout) :: domain 
    integer, intent(in)                   :: irk
    ! Local
    integer :: i, j, k, s, b
    integer :: n_rk
    logical :: irs_enabled
    real(R8) :: irs_beta
    integer  :: irs_nsm
    real(R8) :: prim_stage(nprim)   ! state before the stage (coarse level of a multigrid cycle)

    n_rk        = obj_time_scheme%n_RK
    irs_enabled = obj_irs%enabled
    irs_beta    = obj_irs%beta
    irs_nsm     = nh
    if ( trim(obj_irs%variables) == 'all' ) irs_nsm = nprim

    do b = 1, domain % nb ! Loop over blocks
      if (.not. is_local_block(b)) cycle

      !$omp do collapse(3)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)

        if ( domain % fas_forcing ) prim_stage = domain % blk(b) % P(:,i,j,k)
        call compute ( domain % blk(b) % P(:,i,j,k), domain % blk(b) % PO(:,i,j,k),    &
                       domain % blk(b) % r(:,i,j,k), domain % blk(b) % dtlocal(i,j,k), &
                       domain % blk(b) % vol(i,j,k), irk, irs_enabled )

        if ( .not.irs_enabled ) then
          if ( domain % fas_forcing ) &
            call Halve_Coarse_Update ( domain%blk(b)%P(:,i,j,k), prim_stage, domain%blk(b)%PO(:,i,j,k), &
                                       domain%blk(b)%r(:,i,j,k), irk, n_rk )
          call check_and_fix_state(domain%blk(b)%P(:,i,j,k), b, i, j, k)
        endif

      enddo; enddo; enddo

    enddo

    if (irs_enabled) then

      call Residual_Smoothing ( domain, irs_beta, irs_nsm )
      
      do b = 1, domain % nb ! Loop over blocks
        if (.not. is_local_block(b)) cycle

        !$omp do collapse(3)
        do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
        do i = 1, domain % blk(b) % dim(1)  

          !% Apply irk-RK stage to get newstate in primitive variables form.
          if ( domain % fas_forcing ) prim_stage = domain % blk(b) % P(:,i,j,k)
          domain % blk(b) % P(:,i,j,k) = RK_Stage ( irk, n_rk, &
                                                        domain % blk(b) % P (:,i,j,k), &
                                                        domain % blk(b) % PO(:,i,j,k), &
                                                        domain % blk(b) % r (:,i,j,k)  )
          if ( domain % fas_forcing ) &
            call Halve_Coarse_Update ( domain%blk(b)%P(:,i,j,k), prim_stage, domain%blk(b)%PO(:,i,j,k), &
                                       domain%blk(b)%r(:,i,j,k), irk, n_rk )
          
          call check_and_fix_state(domain%blk(b)%P(:,i,j,k), b, i, j, k)

        enddo; enddo; enddo

      enddo ! end of loop over blocks

    endif

    contains

      subroutine compute ( prim, primold, residual, dt, volume, irk, irs_enabled )

        implicit none
        integer, intent(in) :: irk
        logical, intent(in) :: irs_enabled
        real(kind=8), intent(in) :: primold(nprim), dt, volume
        real(kind=8), intent(inout) :: prim(nprim), residual(nprim)
        ! Local
        real(kind=8) :: Tdiff, inv_volume, inv_rho, rho, velocity(3)
        real(kind=8) :: p, h, drh, Denom, Res(nprim), sound, Ur, Theta

        p = prim(np)
        h = prim(nh)
        rho   = ph2vars( p, h, rho_tab    ) ! density
        sound = ph2vars( p, h, sound_tab  ) ! speed of sound
        drh   = ph2vars( p, h, rh_tab     ) ! drho/dh
        
        inv_volume  = 1d0 / volume
        inv_rho     = 1d0 / rho
        velocity = prim (nu:nw)
        
        Ur = Comp_Ur( Norm2(prim(nu:nw)), sound ) ! reference velocity
        ! Preconditioned drho/dp: 1/Ur^2 - rho_T/(rho cp), with rho_T/cp = drho/dh at constant p, the drh of Denom (one
        ! lookup instead of two, and the same derivative in Theta and in Denom)
        Theta = 1.0_R8 / Ur**2 - drh / rho
        Denom = 1.0_R8 / ( rho*Theta + drh )
        
        Res(np)  = Denom * ( ( (h - 0.5_R8*Norm2(velocity)**2)*drh + rho )*residual(np) + sum(velocity*drh*residual(nu:nw)) - drh*residual(nh) )
        Res(nu)   = -velocity(1)*inv_rho*residual(np) + inv_rho*residual(nu)
        Res(nv)   = -velocity(2)*inv_rho*residual(np) + inv_rho*residual(nv)
        Res(nw)   = -velocity(3)*inv_rho*residual(np) + inv_rho*residual(nw)
        Res(nh)   = Denom * ( ( (-h + 0.5_R8*Norm2(velocity)**2)*Theta + 1.0_R8 ) *residual(np) - sum(velocity*Theta*residual(nu:nw)) + Theta*residual(nh) )

        ! Turbulence (to do: include prod*vol into residual in spalart ...done)
        if (nprim > nh) Res (nt:nprim) = residual(nt:nprim)

        !% Time residual computation 
        residual = - Res * dt * inv_volume
        if ( .not.irs_enabled ) prim = RK_Stage ( irk, n_rk, prim, primold, residual )

      end subroutine compute 
  end subroutine Newstate_Preconditioned

  subroutine check_and_fix_state ( prim, b, i, j, k )
    use ARES_Global_m
    use ARES_Lib_RANS
    use ARES_Finite_m, only: Not_Finite
    use ARES_Load_ThermoTransport, only: Outside_Tables

    implicit none
    real(kind=8), dimension(:), intent(inout) :: prim
    integer, intent(in) :: b, i, j, k
    ! local


    ! Bail out on a value that is not finite (NaN or infinity) or on a negative pressure. STOP 1, not
    ! mpi_abort_all: this runs inside OpenMP threads and MPI is initialised FUNNELED; the non-zero exit code makes
    ! the launcher end the other ranks.
    if ( any( Not_Finite(prim(1:nprim)) ) .or. prim(np) < 0d0 ) then
      write(*,'(A,4I4)') "Integration failed at b, i, j, k:", b, i, j, k
      write(*,*) prim(1:nprim)
      write(*,'(A)') "NaN, infinity or p<0 detected"
      stop 1
    endif

    ! A state whose pressure or enthalpy lies outside the fluid tables: their reads would leave the arrays (garbage or a
    ! segmentation fault). Not strict: within one cell below their first node ph2vars extrapolates, and the run goes on
    if ( Outside_Tables ( prim(np), prim(nh) ) ) then
      write(*,'(A,4I4)') "Integration failed at b, i, j, k:", b, i, j, k
      write(*,*) prim(1:nprim)
      write(*,'(A)') "State outside the fluid tables (pressure or enthalpy beyond their range)"
      stop 1
    endif

    ! Realizability for turbulence, after counting a stage that made nu~, k or omega negative
    if (model==2) then
      call Count_Negative_Turbulence ( prim )
      call RANS_Enforce_Realizability ( prim(nt:) )
    endif

  end subroutine check_and_fix_state


  !> Counts one cell update whose stage made nu~, k, omega, a normal Reynolds stress or omega of SSG/LRR negative,
  !> before the realizability floor (the shear stresses of SSG/LRR have a sign and are not counted; thread-safe: atomic
  !> only when it happens). check_and_fix_state calls it; an integrator with its own update of the cells calls it in the
  !> same way, on the updated primitive vector and before RANS_Enforce_Realizability, so that Report_Negative_Turbulence
  !> counts its stages too.
  subroutine Count_Negative_Turbulence ( prim )
    use ARES_Global_m, only: model, nt, nprim, nrans
    implicit none
    real(R8), intent(in) :: prim(:)
    logical :: negative

    if ( model /= 2 ) return
    if ( nrans > 2 ) then
      negative = any( prim(nt:nt+2) < 0d0 ) .or. prim(nprim) < 0d0   ! normal stresses and omega: the shear stresses have a sign
    else
      negative = any( prim(nt:nprim) < 0d0 )
    end if
    if ( negative ) then
      !$omp atomic
      n_negative_turbulence = n_negative_turbulence + 1
    end if

  end subroutine Count_Negative_Turbulence


  !> One line at the end of a RANS run in which a stage made a turbulence variable negative (as counted by
  !> Count_Negative_Turbulence), so that the realizability floor changed the solution: how many cell updates had such a
  !> stage, over the ranks. A run in which none did prints no line. Collective: every rank of a RANS run calls it and the
  !> reduction (model is the same on every rank), so that no rank takes another MPI path; rank 0 writes the line when
  !> the total is not zero.
  subroutine Report_Negative_Turbulence ()
    use ARES_Global_m, only: model
    use ARES_Mod_MPI,  only: mpi_is_root, mpi_allreduce_sum_r8
    implicit none
    real(R8) :: total

    if ( model /= 2 ) return
    call mpi_allreduce_sum_r8 ( real(n_negative_turbulence, R8), total )
    if ( mpi_is_root .and. total > 0d0 ) &
      write(*,'(A,I0)') ' Turbulence variables below zero after a stage (set to the floor): ', nint(total, I8)

  end subroutine Report_Negative_Turbulence

end module ARES_Lib_Newstate

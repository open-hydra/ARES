module ARES_Lib_Multigrid
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64

  implicit none
  private
  public :: Check_Multigrid, Coarse_Grid, Coarse_IOfield
  public :: fine2coarse_prim, coarse2fine_prim, fas_corr_ghosts
  public :: fas_store_q0, fas_build_forcing, Add_FAS_Forcing, fas_coarse_corr, coarse2fine_corr, Cycle_Turbulence
  public :: Report_FAS_Fallbacks

  !> Cell corrections halved or dropped by this process (coarse2fine_corr)
  integer(I8) :: fas_fallbacks = 0

  !> Iteration of the running level at the current cycle (FAS_Solve), for cycle-turbulence-start (Cycle_Turbulence)
  integer, public :: fas_level_iter = 0

contains

  !> Every block halves on every level: in each direction a multiple of 2^(levels-1) cells, with at least two cells on
  !> the coarsest level, which the ghost cells of the neighbours read (gc = 2), and which keep the mesh type (ndir,
  !> delthe of Check_Mesh_Type) the same on every level; one cell in k is a 2-D mesh. Every rank holds the dimensions
  !> of every block and reaches the same decision (collective stop).
  subroutine Check_Multigrid ( domain )
    use ARES_Advanced_Types_m
    use ARES_Config_Types_m, only: obj_multigrid
    use ARES_Mod_MPI, only: mpi_is_root, mpi_stop_all
    implicit none
    type(ARES_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, d, rap, n
    character(len=256) :: msg

    rap = 2**(obj_multigrid%MGL-1)
    do b = 1, domain % nb
      do d = 1, 3
        n = domain % Blk(b) % Dim(d)
        if ( d == 3 .and. n == 1 ) cycle          ! a 2-D mesh
        if ( mod ( n, rap ) /= 0 .or. n / rap < 2 ) then
          write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] Multigrid: block ', b, ' has ', n, ' cells in direction ', d, &
            ': levels = ', obj_multigrid%MGL, ' needs a multiple of ', rap, ' with at least two cells on the coarsest level'
          if (mpi_is_root) write(*,'(1X,A)') trim(msg)
          call mpi_stop_all ( 'multigrid levels and mesh (see above)' )
        end if
      enddo
    enddo

  end subroutine Check_Multigrid


  subroutine fine2coarse_prim ( fPrim, cPrim, fVol, cVol, fDim, cDim )
    use ARES_Global_m
    implicit none
    integer,  intent(in),  dimension(3) :: fDim, cDim
    real(R8), intent(in),  dimension(nprim,1-gc:fDim(1)+gc,1-gc:fDim(2)+gc,1-gc:fDim(3)+gc) :: fPrim
    real(R8), intent(out), dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cPrim
    real(R8), intent(in),  dimension(1-gc:fDim(1)+gc,1-gc:fDim(2)+gc,1-gc:fDim(3)+gc) :: fVol
    real(R8), intent(in),  dimension(1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cVol
    ! Local
    integer  :: i, j, k, i2, j2, k2, i2d, j2d, k2d
    real(R8) :: vsum

    !$omp do collapse (2)
    do k = 1, cDim(3)
    do j = 1, cDim(2)
    do i = 1, cDim(1)

      i2 = 2*i
      j2 = 2*j
      k2 = 2*k
      i2d = i2-1
      j2d = j2-1
      k2d = k2-1

      ! Mean weighted with the fine volumes, divided by their sum (the coarse volume differs from it on curved lines)
      if ( fDim(3) == 1 ) then ! 2D
        cPrim(:,i,j,k) = fPrim(:,i2d,j2d,1) * fVol(i2d,j2d,1)  &
                        + fPrim(:,i2, j2d,1) * fVol(i2, j2d,1)  &
                        + fPrim(:,i2d,j2, 1) * fVol(i2d,j2, 1)  &
                        + fPrim(:,i2, j2, 1) * fVol(i2, j2, 1)
        vsum = fVol(i2d,j2d,1) + fVol(i2,j2d,1) + fVol(i2d,j2,1) + fVol(i2,j2,1)
      else ! 3D
        cPrim(:,i,j,k) = fPrim(:,i2d,j2d,k2d) * fVol(i2d,j2d,k2d)  &
                        + fPrim(:,i2, j2d,k2d) * fVol(i2, j2d,k2d)  &
                        + fPrim(:,i2d,j2, k2d) * fVol(i2d,j2, k2d)  &
                        + fPrim(:,i2, j2, k2d) * fVol(i2, j2, k2d)  &
                        + fPrim(:,i2d,j2d,k2 ) * fVol(i2d,j2d,k2 )  &
                        + fPrim(:,i2, j2d,k2 ) * fVol(i2, j2d,k2 )  &
                        + fPrim(:,i2d,j2, k2 ) * fVol(i2d,j2, k2 )  &
                        + fPrim(:,i2, j2, k2 ) * fVol(i2, j2, k2 )
        vsum = fVol(i2d,j2d,k2d) + fVol(i2,j2d,k2d) + fVol(i2d,j2,k2d) + fVol(i2,j2,k2d) &
             + fVol(i2d,j2d,k2 ) + fVol(i2,j2d,k2 ) + fVol(i2d,j2,k2 ) + fVol(i2,j2,k2 )
      end if ! 2D

      cPrim(:,i,j,k) = cPrim(:,i,j,k) / vsum

    enddo; enddo; enddo

  end subroutine fine2coarse_prim


  subroutine coarse2fine_prim ( fPrim, cPrim, fDim, cDim, ghosts )
    use ARES_Global_m
    implicit none
    integer, intent(in), dimension(3) :: fDim, cDim
    !> The ghost cells of cPrim are filled (fas_corr_ghosts): the cells next to the faces of the block take the cells
    !> beyond them as neighbours, instead of themselves
    logical, intent(in), optional     :: ghosts
    real(R8), intent(out), dimension(nprim,1-gc:fDim(1)+gc,1-gc:fDim(2)+gc,1-gc:fDim(3)+gc) :: fPrim
    real(R8), intent(in),  dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cPrim
    ! Local
    integer :: i, j, k, rap, i2, j2, k2, i2d, j2d, k2d, im, jm, km, ip, jp, kp
    integer :: ii, jj, kk, counter, mask(3), id(6), lo
    real(R8) :: a1, a2, a3, a4, coeffs(8), interp(nprim)

    lo = 1
    if (present(ghosts)) then
      if (ghosts) lo = 0
    endif

    a1 = 27d0/64d0
    a2 = 9d0/64d0
    a3 = 3d0/64d0
    a4 = 1d0/64d0
    coeffs(1:8) = [ a1, a2, a2, a2, a3, a3, a3, a4 ]
    rap = 2
    
    if ( fDim(3) == 1 ) then ! 2D
      a1 = 9.d0/16.d0
      a2 = 3.d0/16.d0
      a3 = 1.d0/16.d0
      a4 = 0d0
      coeffs(1:8) = [ a1, a2, a2, a4, a3, a4, a4, a4 ]
    end if

    !$omp do collapse (2)
    do k = 1, cDim(3)
    do j = 1, cDim(2)            
    do i = 1, cDim(1)
            
      i2 = rap*i
      j2 = rap*j
      k2 = rap*k
      i2d = i2-(rap-1)
      j2d = j2-(rap-1)
      k2d = k2-(rap-1)
          
      im = Max (lo,i-1)
      jm = Max (lo,j-1)
      km = Max (1,k-1)

      ip = Min (cDim(1)+1-lo, i+1)
      jp = Min (cDim(2)+1-lo, j+1)
      kp = Min (cDim(3), k+1)
      if ( lo == 0 .and. fDim(3) > 1 ) then
        km = k-1
        kp = k+1
      endif

      if ( fDim(3) == 1 ) then
        k2 = 1
        k2d = 1 
      end if ! 2D

      id(1:6) = [ im, jm, km, ip, jp, kp ]
          
      counter = 1
          
      do kk = k2d, k2          
      do jj = j2d, j2            
      do ii = i2d, i2

        if ( fDim(3) == 1 ) then ! 2D
          if (counter==1) mask(1:3) = [1,2,3]
          if (counter==2) mask(1:3) = [4,2,3]
          if (counter==3) mask(1:3) = [1,5,3]
          if (counter==4) mask(1:3) = [4,5,3]
        else
          if (counter==1) mask(1:3) = [1,2,3]
          if (counter==2) mask(1:3) = [4,2,3]
          if (counter==3) mask(1:3) = [1,5,3]
          if (counter==4) mask(1:3) = [4,5,3]
          if (counter==5) mask(1:3) = [1,2,6]
          if (counter==6) mask(1:3) = [4,2,6]
          if (counter==7) mask(1:3) = [1,5,6]
          if (counter==8) mask(1:3) = [4,5,6]
        endif  

        interp = coeffs(1) * cPrim(:,i,j,k) &
               + coeffs(2) * cPrim(:,id(mask(1)),j,k) &
               + coeffs(3) * cPrim(:,i,id(mask(2)),k)    &
               + coeffs(4) * cPrim(:,i,j,id(mask(3)))    &
               + coeffs(5) * cPrim(:,id(mask(1)),id(mask(2)),k)   &
               + coeffs(6) * cPrim(:,id(mask(1)),j,id(mask(3)))   &
               + coeffs(7) * cPrim(:,i,id(mask(2)),id(mask(3)))   &
               + coeffs(8) * cPrim(:,id(mask(1)),id(mask(2)),id(mask(3)))

        fPrim(:,ii,jj,kk) = interp

        counter = counter + 1          
        
      enddo; enddo; enddo
    
    enddo; enddo; enddo
      
  end subroutine coarse2fine_prim


  !> Ghost cells of the coarse correction (fas_q0) for its prolongation (coarse2fine_prim with ghosts): each ghost cell
  !> takes the value of the nearest cell of its block, then the ghost cells of a face between blocks take the cells of
  !> the block across it (as Ghost_Connection does for the state): copied when that block is on the same rank, received
  !> (exchange_ghost_fas_q0) when it is on another rank. Call it inside a parallel region
  subroutine fas_corr_ghosts ( domain )
    use ARES_Advanced_Types_m
    use ARES_Global_m,          only: gc
    use ARES_Parameters_m,      only: guide
    use ARES_Mod_MPI,           only: is_local_block, mpi_size_
    use ARES_Mod_GhostExchange, only: exchange_ghost_fas_q0
    implicit none
    type(ARES_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, i, j, k, n(3), ii, r, g, Bm, Bs

    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      n = domain % blk(b) % dim
      !$omp do collapse(2)
      do k = 1-gc, n(3)+gc
      do j = 1-gc, n(2)+gc
      do i = 1-gc, n(1)+gc
        if ( i >= 1 .and. i <= n(1) .and. j >= 1 .and. j <= n(2) .and. k >= 1 .and. k <= n(3) ) cycle
        domain % blk(b) % fas_q0(:,i,j,k) = domain % blk(b) % fas_q0(:, min(max(i,1),n(1)), min(max(j,1),n(2)), &
                                                                         min(max(k,1),n(3)))
      enddo; enddo; enddo
      !$omp end do
    enddo

    !$omp do
    do ii = 1, domain % n_local_bc
      r = domain % local_bc_idx(ii)
      if ( domain % bc(r) % type /= 101 .and. domain % bc(r) % type /= 201 ) cycle
      Bm = domain % bc(r) % b
      Bs = domain % bc(r) % bs
      if (.not. is_local_block(Bs)) cycle
      do g = 1, gc
        domain % blk(Bm) % fas_q0(:, domain%bc(r)%i - guide(domain%bc(r)%f,1)*g, &
                                     domain%bc(r)%j - guide(domain%bc(r)%f,2)*g, &
                                     domain%bc(r)%k - guide(domain%bc(r)%f,3)*g) = &
          domain % blk(Bs) % fas_q0(:, domain%bc(r)%is + guide(domain%bc(r)%fs,1)*(g-1), &
                                       domain%bc(r)%js + guide(domain%bc(r)%fs,2)*(g-1), &
                                       domain%bc(r)%ks + guide(domain%bc(r)%fs,3)*(g-1))
      enddo
    enddo
    !$omp end do

    ! Faces whose other block is on another rank. Under MPI_THREAD_FUNNELED only the primary thread may call MPI
    ! (master); the barrier publishes the received cells to the other threads (as Ghost_Residual_Extrapolation)
    if (mpi_size_ > 1) then
      !$omp master
      call exchange_ghost_fas_q0 ( domain )
      !$omp end master
      !$omp barrier
    end if

  end subroutine fas_corr_ghosts


  subroutine Coarse_Grid ( Fine, Coarse )
    use ARES_Advanced_Types_m
    implicit none
    type(ARES_domain_type), intent(inout) :: Fine, Coarse
    ! Local
    integer :: b

    do b = 1, Coarse % nb ! Loop over blocks
      call Coarse_Grid_Blk ( Fine % Blk(b) % node, Coarse % Blk(b) % node, &
                             Fine % Blk(b) % dim,  Coarse % Blk(b) % dim )
    enddo

  contains

    subroutine Coarse_Grid_Blk ( fNode, cNode, fDim, cDim )
      use ARES_Base_Types_m
      implicit none
      integer, intent(in), dimension(3) :: fDim, cDim
      type(ARES_vector_3D_type), intent(in),  dimension(0:fDim(1),0:fDim(2),0:fDim(3)) :: fNode
      type(ARES_vector_3D_type), intent(out), dimension(0:cDim(1),0:cDim(2),0:cDim(3)) :: cNode
      ! Local
      integer :: i, j, k, i2, j2, k2

      !$omp do collapse (2)
      do k = 0, fDim(3), 2-mod(fDim(3),2)
      do j = 0, fDim(2), 2
      do i = 0, fDim(1), 2
        
        i2 = i / 2
        j2 = j / 2
        k2 = k / 2

        if ( fDim(3) == 1 ) then ! 2D
          k2 = k
        end if

        cNode(i2,j2,k2) % c = fNode(i,j,k) % c
      
      enddo; enddo; enddo
    
    end subroutine Coarse_Grid_Blk

  end subroutine Coarse_Grid


  subroutine Coarse_IOfield ( fIOfield, cIOfield )
    use Lib_ORION_data
    use ARES_Global_m
    implicit none
    type(ORION_data), intent(in)    :: fIOfield
    type(ORION_data), intent(inout) :: cIOfield
    ! Local
    integer :: b, nb, Ni, Nj, Nk, Onvar

    Onvar = nprim + 3  ! T, gamma, R

    nb = size( fIOfield % block )
    allocate ( cIOfield % block( nb ) )
    
    do b = 1, nb
      Ni = fIOfield % block(b)%Ni /2
      Nj = fIOfield % block(b)%Nj /2
      Nk = fIOfield % block(b)%Nk /2
      Nk = Max ( 1, Nk ) ! 2D case
      cIOfield % block(b) % Ni = Ni
      cIOfield % block(b) % Nj = Nj
      cIOfield % block(b) % Nk = Nk
      allocate( cIOfield%block(b)%mesh(1:3,0:Ni,0:Nj,0:Nk) )
      allocate( cIOfield%block(b)%vars(1:Onvar,Ni,Nj,Nk) )
    enddo

  end subroutine Coarse_IOfield

  !> RANS equations on the coarse levels of the cycle: cycle-turbulence, one- and two-equation models, from
  !> cycle-turbulence-start iterations after cycle-start. Otherwise they keep the restricted state
  logical function Cycle_Turbulence ()
    use ARES_Global_m,       only: model, nrans
    use ARES_Config_Types_m, only: obj_multigrid
    implicit none

    Cycle_Turbulence = obj_multigrid%cycle_turbulence .and. model == 2 .and. nrans <= 2 .and. &
                       fas_level_iter >= obj_multigrid%cycle_start + obj_multigrid%cycle_turbulence_start

  end function Cycle_Turbulence


  !> Restricted state P_2h^(0) of the coarse cells (fine2coarse_prim), for the correction P_2h - P_2h^(0): flow
  !> variables, RANS ones with turb
  subroutine fas_store_q0 ( cPrim, Q0, cDim, turb )
    use ARES_Global_m
    implicit none
    integer,  intent(in),    dimension(3) :: cDim
    real(R8), intent(in),    dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cPrim
    real(R8), intent(inout), dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: Q0
    logical,  intent(in) :: turb
    ! Local
    integer :: i, j, k

    !$omp do collapse (2)
    do k = 1, cDim(3)
    do j = 1, cDim(2)
    do i = 1, cDim(1)
      Q0(1:nh,i,j,k) = cPrim(1:nh,i,j,k)
      Q0(nh+1:nprim,i,j,k) = 0d0
      if ( turb ) Q0(nh+1:nprim,i,j,k) = cPrim(nh+1:nprim,i,j,k)
    enddo; enddo; enddo

  end subroutine fas_store_q0


  !> Forcing term of the coarse cells, P_2h = a * sum(R_h) - R_2h(U_2h^(0)), a = damp-restriction (a = 1 in Jameson
  !> 1983). The residuals are cell integrals of the conservation equations, so those of the fine cells are summed. Flow
  !> equations, RANS ones with turb
  subroutine fas_build_forcing ( fRes, cRes, cF, fDim, cDim, damp, turb )
    use ARES_Global_m
    implicit none
    integer,  intent(in),    dimension(3) :: fDim, cDim
    real(R8), intent(in),    dimension(nprim,1-gc:fDim(1)+gc,1-gc:fDim(2)+gc,1-gc:fDim(3)+gc) :: fRes
    real(R8), intent(in),    dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cRes
    real(R8), intent(inout), dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cF
    real(R8), intent(in) :: damp
    logical,  intent(in) :: turb
    ! Local
    integer  :: i, j, k, i2, j2, k2, i2d, j2d, k2d
    real(R8) :: rsum(nprim)

    !$omp do collapse (2)
    do k = 1, cDim(3)
    do j = 1, cDim(2)
    do i = 1, cDim(1)

      i2 = 2*i
      j2 = 2*j
      k2 = 2*k
      i2d = i2-1
      j2d = j2-1
      k2d = k2-1

      if ( fDim(3) == 1 ) then ! 2D
        rsum(:) = fRes(:,i2d,j2d,1) + fRes(:,i2,j2d,1)  &
                + fRes(:,i2d,j2, 1) + fRes(:,i2,j2, 1)
      else ! 3D
        rsum(:) = fRes(:,i2d,j2d,k2d) + fRes(:,i2,j2d,k2d)  &
                + fRes(:,i2d,j2, k2d) + fRes(:,i2,j2, k2d)  &
                + fRes(:,i2d,j2d,k2 ) + fRes(:,i2,j2d,k2 )  &
                + fRes(:,i2d,j2, k2 ) + fRes(:,i2,j2, k2 )
      end if

      cF(1:nh,i,j,k) = damp * rsum(1:nh) - cRes(1:nh,i,j,k)
      cF(nh+1:nprim,i,j,k) = 0d0
      if ( turb ) cF(nh+1:nprim,i,j,k) = damp * rsum(nh+1:nprim) - cRes(nh+1:nprim,i,j,k)

    enddo; enddo; enddo

  end subroutine fas_build_forcing


  !> Coarse level of the cycle: forcing term added to the residual of a stage; the residual of the RANS equations, when
  !> they are not in the cycle, is zeroed
  subroutine Add_FAS_Forcing ( domain )
    use ARES_Advanced_Types_m
    use ARES_Global_m, only: nh, nprim
    use ARES_Mod_MPI,  only: is_local_block
    implicit none
    type(ARES_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, i, j, k, n(3)
    logical :: turb

    turb = Cycle_Turbulence()

    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle

      n = domain % blk(b) % dim

      !$omp do collapse (2)
      do k = 1, n(3)
      do j = 1, n(2)
      do i = 1, n(1)
        domain % blk(b) % R(1:nh,i,j,k) = domain % blk(b) % R(1:nh,i,j,k) + domain % blk(b) % fas_f(1:nh,i,j,k)
        if ( turb ) then
          domain % blk(b) % R(nh+1:nprim,i,j,k) = domain % blk(b) % R(nh+1:nprim,i,j,k) &
                                                + domain % blk(b) % fas_f(nh+1:nprim,i,j,k)
        else
          domain % blk(b) % R(nh+1:nprim,i,j,k) = 0.0_R8
        end if
      enddo; enddo; enddo

    enddo

  end subroutine Add_FAS_Forcing


  !> Coarse-grid correction P_2h - P_2h^(0) in the primitive variables, written over P_2h^(0) in Q0 and then
  !> prolongated by coarse2fine_prim: flow variables, RANS ones with turb
  subroutine fas_coarse_corr ( cPrim, Q0, cDim, turb )
    use ARES_Global_m
    implicit none
    integer,  intent(in),    dimension(3) :: cDim
    real(R8), intent(in),    dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: cPrim
    real(R8), intent(inout), dimension(nprim,1-gc:cDim(1)+gc,1-gc:cDim(2)+gc,1-gc:cDim(3)+gc) :: Q0
    logical,  intent(in) :: turb
    ! Local
    integer :: i, j, k

    !$omp do collapse (2)
    do k = 1, cDim(3)
    do j = 1, cDim(2)
    do i = 1, cDim(1)
      Q0(1:nh,i,j,k) = cPrim(1:nh,i,j,k) - Q0(1:nh,i,j,k)
      if ( turb ) then
        Q0(nh+1:nprim,i,j,k) = cPrim(nh+1:nprim,i,j,k) - Q0(nh+1:nprim,i,j,k)
      else
        Q0(nh+1:nprim,i,j,k) = 0d0
      end if
    enddo; enddo; enddo

  end subroutine fas_coarse_corr


  !> Prolongated correction dP, times damp-prolongation (1 in Jameson 1983), added to the primitive variables of the
  !> fine cells. A cell whose corrected state is not physical (Admissible_State: pressure and enthalpy within the fluid
  !> tables) takes half the correction, down to 2**-FAS_HALVINGS, then none. With turb the RANS variables are corrected
  !> first, in the same way, keeping them positive
  subroutine coarse2fine_corr ( fPrim, dP, fDim, damp, b, turb )
    use ARES_Global_m
    use ARES_Lib_Newstate,   only: check_and_fix_state
    use ARES_Lib_FAS_Guards, only: Admissible_State, FAS_HALVINGS
    implicit none
    integer,  intent(in),    dimension(3) :: fDim
    real(R8), intent(inout), dimension(nprim,1-gc:fDim(1)+gc,1-gc:fDim(2)+gc,1-gc:fDim(3)+gc) :: fPrim
    real(R8), intent(in),    dimension(nprim,1-gc:fDim(1)+gc,1-gc:fDim(2)+gc,1-gc:fDim(3)+gc) :: dP
    real(R8), intent(in) :: damp
    integer,  intent(in) :: b
    logical,  intent(in) :: turb
    ! Local
    integer  :: i, j, k, n
    logical  :: physical, halved
    real(R8) :: theta, prim(nprim)

    !$omp do collapse (2)
    do k = 1, fDim(3)
    do j = 1, fDim(2)
    do i = 1, fDim(1)
      halved = .false.
      if ( turb ) then
        theta = damp
        do n = 0, FAS_HALVINGS
          prim(nh+1:nprim) = fPrim(nh+1:nprim,i,j,k) + theta * dP(nh+1:nprim,i,j,k)
          physical = all( prim(nh+1:nprim) > 0d0 )
          if ( physical ) exit
          theta = 0.5d0 * theta
        enddo
        halved = theta < damp
        if ( physical ) fPrim(nh+1:nprim,i,j,k) = prim(nh+1:nprim)
      end if
      theta = damp
      do n = 0, FAS_HALVINGS
        prim = fPrim(:,i,j,k)
        prim(1:nh) = fPrim(1:nh,i,j,k) + theta * dP(1:nh,i,j,k)
        physical = Admissible_State ( prim )
        if ( physical ) exit
        theta = 0.5d0 * theta
      enddo
      if ( theta < damp .or. halved ) call Count_FAS_Fallback ()   ! once per cell
      if ( .not. physical ) cycle
      fPrim(1:nh,i,j,k) = prim(1:nh)
      call check_and_fix_state ( fPrim(:,i,j,k), b, i, j, k )
    enddo; enddo; enddo

  end subroutine coarse2fine_corr


  !> Counts one halved or dropped cell correction (thread-safe)
  subroutine Count_FAS_Fallback ()
    implicit none

    !$omp atomic
    fas_fallbacks = fas_fallbacks + 1

  end subroutine Count_FAS_Fallback


  !> End of run: number of halved or dropped corrections over the ranks, if any. Collective
  subroutine Report_FAS_Fallbacks ()
    use ARES_Mod_MPI, only: mpi_is_root, mpi_allreduce_sum_r8
    implicit none
    real(R8) :: total

    call mpi_allreduce_sum_r8 ( real(fas_fallbacks, R8), total )
    if ( mpi_is_root .and. total > 0d0 ) &
      write(*,'(A,I0)') ' Multigrid corrections halved or not applied (corrected state not physical): ', nint(total, I8)

  end subroutine Report_FAS_Fallbacks

end module ARES_Lib_Multigrid
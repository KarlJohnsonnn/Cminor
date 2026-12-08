!
! Copyright (C) 2025 Levin Rug, Willi Schimmel (E-Mail: l.rug@lmu.de)
! See ./SRC/Cminor.f90 for the copyright notice
! See ./LICENSE for license information
! SPDX-License-Identifier: GPL-3.0
!
!=========================================================================!
!                                                                         !         
!                                                                         !
!          Rosenbrock Modul for integrating one time step                 ! 
!                                                                         ! 
!                                                                         !
!=========================================================================!

MODULE Rosenbrock_Mod
  !
  USE Kind_Mod,         ONLY: dp
  USE Sparse_Mod,       ONLY: SolveSparse, Miter, LU_Miter, Jac_CC, BAT, MATMUL_nD, OPERATOR(*), Miter_Classic, &
                            & Jacobian_CC_ValPtr, Jacobian_CT, Jacobian_TC, Jacobian_TT, Miter_Classic_ValPtr,  &
                            & SetLUvaluesCL, SetLUvaluesEX, SolveSparse_ValPtr, SparseLU_Uniform, CSR_Matrix_T, Copy_CSR, &
                            & A, MULT_BAT_Rate_ValPtr, SparseLU, Jacobian_CC, Jacobian_parcel, SparseAdd, SparseID
  !
  USE Chemsys_Mod,      ONLY: nsr
  !
  USE Meteo_Mod,        ONLY: pressure_from_height, qsatw
  !
  USE Rates_Mod,        ONLY: ReactionRates, UpdateTempArray, InternalEnergy, DiffInternalEnergy,               &
                            & Diff2InternalEnergy, UpdateEmission, rhs_T_cond_and_parcel, rhs_rho, rhs_z,       &
                            & rhs_condensation, rhs_q_parcel
  !
  USE Control_Mod,      ONLY: Out, iNorm, ONE, aTolAll, ConcDataPrint, eps, Start_Timer, End_Timer, Tspan,  &
                            & FluxDataPrint, iStpConc, iStpFlux, mONE, Tspan_tot, TimeSetValues, m_parcel,      &
                            & RTolRow, StpConc, StpFlux, combustion, TimeConcWrite, TimeErrCalc, TimeFac,       &
                            & TimeJac, TimeFluxWrite, TimerJacobian, TimeRhsCalc, TimeSolve, ZERO, rho_parcel0, &
                            & AtolAqua, AtolGas, AtolTemp, maxStp, minStp, rTWO, maxErrorCounter, pressure, RH, &
                            & nDropletClasses, adiabatic_parcel, TimerNumeric, TimeNumeric,   &
                            & Error_Species, nNcdfGas2, iNcdfGas2, nNcdfAqua2, iNcdfAqua2, EXTENDED
  !
  USE Reac_Mod,         ONLY: y_name, nspc, SCperm, nDIM, nDIM2, iGs, iGs2, iAs2, hasGasSpc, hasAquaSpc, iqEq,  &
                            & nspc2, rRho, rho, nreac2, nDIM, nreac, rNspc, iAqMassEq2, iTeq2, iqEq2, iRhoEq2,  &
                            & iZeq2, DropletClasses, MolMass, iAqMassEq
  !
  USE ChemKinInput_Mod, ONLY: MassAveMixSpecHeat

  IMPLICIT NONE
  !
  !
  ! Rosenbrock-Parameter
  TYPE RosenbrockMethod_T
    INTEGER :: Order                                ! Classical approximation order of the method
    INTEGER :: nStage                               ! Number of stages
    INTEGER :: pinterp                              ! Interpolation order
    REAL(dp) :: ga                            ! Diagonalentry gamma
    REAL(dp) :: pow                           ! needed for sitepsize control pow=1/nstage
    REAL(dp), ALLOCATABLE :: Asum(:)          ! Row sum of A
    REAL(dp), ALLOCATABLE :: Alpha(:,:)       ! Propagation table, strictly lower triangular
    REAL(dp), ALLOCATABLE :: a(:,:)           ! Propagation table, strictly lower triangular (converted Alpha)
    REAL(dp), ALLOCATABLE :: Gamma(:,:)       ! Stage table, lower triangular with nonzero diagonal
    REAL(dp), ALLOCATABLE :: iGamma(:,:)      ! inverse Stage table
    REAL(dp), ALLOCATABLE :: C(:,:)           ! Stage table, lower triangular with nonzero diagonal (converted Gamma)
    REAL(dp), ALLOCATABLE :: B(:)             ! Step completion table
    REAL(dp), ALLOCATABLE :: m(:)             ! Step completion table(converted B)
    REAL(dp), ALLOCATABLE :: Be(:)            ! Step completion table for embedded method of order one less
    REAL(dp), ALLOCATABLE :: me(:)            ! Step completion table for embedded method of order one less (converted Be)
    LOGICAL , ALLOCATABLE :: useOldRate(:)    ! if oldRate(iStg) TRUE, don't re-compute Rate at iStg
  END TYPE RosenbrockMethod_T


  TYPE(RosenbrockMethod_T) :: ROS

  INTEGER(8), PRIVATE :: timerStart
  REAL(dp), ALLOCATABLE :: rRate0(:), saveRate(:), LUvalsFix(:), yEx(:)
  ! Set by Integrate. Stage 1 then skips the Jacobian and the numeric LU.
  LOGICAL :: reuse_lu_now = .FALSE.

  INTEGER, ALLOCATABLE :: LU_Perm(:), LU_Perm_ValPtr(:), w_InvColInd(:,:,:), &
                        & bPermu(:), bInvPermu(:), bPtr(:)

  ! Backward error of the stage-1 solve, classic (one droplet class) path.
  REAL(dp) :: max_lu_relres = 0.0_dp
  INTEGER  :: n_lu_relres = 0
  REAL(dp), ALLOCATABLE :: lu_rhs_stage1(:)

  CONTAINS
  !

  SUBROUTINE Rosenbrock(YNew, err, ierr, Y0, t, h)
    !--------------------------------------------------------
    ! Input:
    !   - Y0............. concentrations at Time = t
    !   - t.............. time
    !   - h.............. step size
    !
    REAL(dp),          INTENT(IN) :: Y0(nDIM2)
    REAL(dp),          INTENT(IN) :: t, h
    !--------------------------------------------------------
    ! Output:
    !   - Ynew........... new concentratinos 
    !   - err............ error calc with embedded formula.
    !
    REAL(dp), INTENT(OUT) :: YNew(nDIM2)
    REAL(dp), INTENT(OUT) :: err
    INTEGER , INTENT(OUT) :: ierr(1,1)
    !-------------------------------------------------------
    ! TemporarY variables:
    !
    REAL(dp), DIMENSION(nDIM2)   :: Yhat
    REAL(dp) :: k( nDIM2 , ROS%nStage )
    REAL(dp), ALLOCATABLE :: rhs(:)

    !
    INTEGER :: iStg
    REAL(dp) :: relres

    IF ( EXTENDED ) THEN
      ALLOCATE(rhs(nreac + nspc))
    ELSE
      ALLOCATE(rhs(nDIM2))
    END IF
    IF (.NOT. ALLOCATED(saveRate)) ALLOCATE(saveRate(nreac2))

    ! Initial settings
    rhs = ZERO
    k   = ZERO

    LOOP_n_STAGES:  DO iStg = 1 , ROS%nStage

      IF ( iStg==1 ) THEN ! calculate Miter matrix, rhs and LU decomposition

        IF ( EXTENDED ) THEN
          CALL Assemble_Extended(rhs, Y0, t, h, k, iStg)
        ELSE
          CALL Assemble_Miter_and_First_Rhs_Classic(rhs, Y0, t, h)
        END IF
        ! --- LU - Decomposition ---
        IF ( .NOT. reuse_lu_now ) THEN
          CALL Start_Timer(timerStart)
          IF (nDropletClasses>1) THEN
            CALL SparseLU_Uniform( LU_Miter )
          ELSE
            CALL SparseLU( LU_Miter )
          END IF
          CALL End_Timer(timerStart, TimeFac)
        END IF

      ELSE ! IF (iStg>1): no Miter re-calculation, only rhs update

        IF ( EXTENDED ) THEN
          CALL Assemble_Extended(rhs, Y0, t, h, k, iStg)
        ELSE
          CALL Assemble_Interstitial_Rhs(rhs, Y0, t, h, k, iStg)
        END IF

      END IF

      IF ( iStg == 1 .AND. nDropletClasses == 1 .AND. Miter%m == nDIM2 .AND. .NOT. reuse_lu_now ) THEN
        IF ( .NOT. ALLOCATED(lu_rhs_stage1) ) ALLOCATE(lu_rhs_stage1(nDIM2))
        lu_rhs_stage1 = rhs
      END IF

      CALL Start_Timer(timerStart)
      IF (nDropletClasses>1) THEN
        CALL SolveSparse_ValPtr( LU_Miter, rhs, bPermu, bInvPermu, bPtr)
      ELSE
        CALL SolveSparse( LU_Miter , rhs )
      END IF
      CALL End_Timer(timerStart, TimeSolve)

      ! write to k(:,iStg)
      ! Species block of the extended solve is w; the stage increment is y*w.
      ! yEx is the floored step state, the same y that sits on the species diagonal.
      IF ( EXTENDED ) THEN
        k(1:nspc, iStg) = yEx * rhs(nreac+1:nreac+nspc)
      ELSE
        CALL Assign_Interstitial_State(k, rhs, iStg)
      END IF

      ! Miter is still I - h*gamma*J; the solve overwrites rhs, so the copy is the true right-hand side.
      IF ( iStg == 1 .AND. ALLOCATED(lu_rhs_stage1) ) THEN
        relres = NORM2( Miter * k(:,1) - lu_rhs_stage1 ) / MAX( NORM2(lu_rhs_stage1) , TINY(1.0_dp) )
        n_lu_relres = n_lu_relres + 1
        IF ( relres > max_lu_relres ) max_lu_relres = relres
      END IF

    END DO  LOOP_n_STAGES

    !--- Update Concentrations (+Temperatur)
    YNew = Y0
    DO iStg=1,ROS%nStage; YNew = YNew + ROS%m(iStg)*k(:,iStg); END DO

    CALL Start_Timer(timerStart)
    ! embedded formula for err calc ord-1
    YHat = Y0
    DO iStg=1,ROS%nStage; YHat = YHat + ROS%me(iStg)*k(:,iStg); END DO

    CALL ERROR( err , ierr , YNew , YHat , ATolAll , RTolROW )
    CALL End_Timer(timerStart, TimeErrCalc)

    maxErrorCounter(ierr(1,1)) = maxErrorCounter(ierr(1,1)) + 1

  END SUBROUTINE Rosenbrock

  SUBROUTINE Assemble_Interstitial_Rhs(rhs, Y0, t, h, k, iStg)
    ! IN:
    REAL(dp) :: t, h
    REAL(dp) :: Y0(ndim2)
    REAL(dp) :: k( nDIM2 , ROS%nStage )
    INTEGER :: iStg
    ! OUT:
    REAL(dp) :: rhs(ndim2)

    REAL(dp) :: tt, Y(ndim2), Rate(nreac2), Emiss(nspc2)
    INTEGER :: jStg

    tt  = t + ROS%Asum(iStg) * h
    Y   = Y0

    DO jStg = 1 , iStg-1
      Y = Y + ROS%a(iStg,jStg) * k(:,jStg)
    END DO

    ! Update Rates at  (t + SumA*h) , and  (Y + A*)k
    IF (ROS%useOldRate(iStg)) THEN
      Rate = saveRate
    ELSE
      IF (combustion) THEN
        CALL ReactionRates( Y , Rate )
      ELSE
        CALL ReactionRates( tt , Y , Rate )
      END IF
    END IF
    saveRate = Rate ! save rate for later use if wanted

    CALL UpdateEmission(Emiss, Y)

    CALL Assemble_Rhs_Classic(rhs, Rate, Emiss, Y, h, t, k=k, iStg=iStg)

  END SUBROUTINE Assemble_Interstitial_Rhs

  SUBROUTINE Assemble_Miter_and_First_Rhs_Classic(rhs, Y0, t, h)
    ! IN:
    REAL(dp), INTENT(IN) :: Y0(nDIM2)
    REAL(dp) :: t, h
    ! OUT:
    REAL(dp) :: rhs(ndim2)

    REAL(dp), DIMENSION(nspc2)   :: U, dUdT, dCdt, Emiss, Jac_CT, Jac_TC
    REAL(dp), DIMENSION(nDropletClasses+4) :: Jac_parcel
    REAL(dp), DIMENSION(nDropletClasses) :: dSeqdmw
    REAL(dp) :: dTdt, cv, dcvdT, Y(ndim2), Jac_TT
    REAL(dp) :: Rate(nreac2), dkdT_over_k(nreac2)


    Rate    = ZERO
    Y       = Y0
    Emiss   = ZERO

    IF ( combustion ) THEN
      CALL ReactionRates( Y0, Rate, dkdT_over_k )
      dkdT_over_k = ROS%ga*dkdT_over_k
    ELSE
      Y   = MAX( ABS(Y0)  , eps ) * SIGN( ONE , Y0 )  ! concentrations =/= 0
      CALL ReactionRates( t, Y, Rate )
    END IF
    saveRate = Rate ! save rate for later use if wanted

    CALL UpdateEmission(Emiss,Y)

    ! calculate right hand side
    IF ( combustion ) THEN
      CALL Assemble_Rhs_Classic(rhs, Rate, Emiss, Y, h, t, dCdt_out=dCdt, dTdt_out=dTdt)
    ELSE IF ( adiabatic_parcel ) THEN
      CALL Assemble_Rhs_Classic(rhs, Rate, Emiss, Y, h, t, dSeqdmw_out=dSeqdmw)
    ELSE 
      CALL Assemble_Rhs_Classic(rhs, Rate, Emiss, Y, h, t)
    END IF

    IF ( combustion ) THEN
      CALL Calculate_Heat_Sources(U, dUdT, cv, Y0(nDIM2), Y0(1:nspc2), dcvdT=dcvdT)
    END IF

    ! Held factor: the right-hand side is new, I - h*gamma*J is not.
    IF ( reuse_lu_now ) THEN
      CALL StreamWriteData(t, h, Rate, Y0)
      RETURN
    END IF

    ! --- Update matrix procedure
    CALL Start_Timer(TimerJacobian)

    ! d(dcdt)/dc
    IF (nDropletClasses>1) THEN
      CALL Jacobian_CC_ValPtr( Jac_CC , BAT  , A , Rate , Y )
    ELSE
      CALL Jacobian_CC( Jac_CC , BAT  , A , Rate , Y )
    END IF

    IF ( combustion ) THEN
    !
      CALL Jacobian_CT( Jac_CT , BAT , Rate , dkdT_over_k )
      CALL Jacobian_TC( Jac_TC , Jac_CC , cv , dUdT , dTdt , U , rRho)
      CALL Jacobian_TT( Jac_TT , Jac_CT , cv , dcvdT , dTdt , dUdT , dCdt , U , rRho)
      !
      CALL Miter_Classic( Miter , h , ROS%ga , Jac_CC , Jac_TC , Jac_CT , Jac_TT )
    !
    ELSE IF ( adiabatic_parcel ) THEN
    !
      CALL Jacobian_parcel(Jac_parcel, dSeqdmw)
      IF (nDropletClasses>1) THEN
        CALL Miter_Classic_ValPtr( Miter , h , ROS%ga , Jac_CC, J2=Jac_parcel )
      ELSE
        CALL Miter_Classic( Miter , h , ROS%ga , Jac_CC, J2=Jac_parcel )
      END IF
    !
    ELSE ! only chemistry box-model
    !
      IF (nDropletClasses>1) THEN
        CALL Miter_Classic_ValPtr( Miter , h , ROS%ga , Jac_CC )
      ELSE
        CALL Miter_Classic( Miter , h , ROS%ga , Jac_CC )
      END IF
    !
    END IF
    Out%npds = Out%npds + 1

    CALL End_Timer(TimerJacobian, TimeJac)

    ! finish by permuting for better LU decomposition
    CALL Start_Timer(timerStart)
    CALL SetLUvaluesCL( LU_Miter , Miter , LU_Perm_ValPtr )
    CALL End_Timer(timerStart, TimeSetValues)

    ! write data to files if needed
    CALL StreamWriteData(t, h, Rate, Y0)

  END SUBROUTINE Assemble_Miter_and_First_Rhs_Classic

  SUBROUTINE Assemble_Rhs_Classic(rhs, Rate, Emiss, Y, h, t, k, iStg, dCdt_out, dTdt_out, dSeqdmw_out)
    ! IN:
    REAL(dp) :: Rate(nreac2), Emiss(nspc2), Y(ndim2), h, t
    REAL(dp), OPTIONAL :: k( nDIM2 , ROS%nStage )
    INTEGER, OPTIONAL :: iStg
    ! OUT:
    REAL(dp) :: rhs(ndim2)
    REAL(dp), OPTIONAL :: dCdt_out(nspc2), dTdt_out, dSeqdmw_out(nDropletClasses)

    REAL(dp) :: cv, dCdt(nspc2), dTdt, dmdt(nDropletClasses), drhodt, dqdt, dzdt
    REAL(dp), DIMENSION(nspc2) :: U, dUdT
    INTEGER :: jStg

    CALL Start_Timer(timerStart)
    CALL Start_Timer(timerNumeric)
    IF (nDropletClasses>1) THEN
      dCdt = MULT_BAT_Rate_ValPtr(BAT , Rate) + Emiss
    ELSE
      dCdt = BAT * Rate + Emiss
    END IF
    CALL End_Timer(timerNumeric, TimeNumeric)

    rhs(1:nspc2) = dCdt
    IF (combustion) THEN
      CALL Calculate_Heat_Sources(U, dUdT, cv, Y(nDIM2), Y(1:nspc2))
      dTdt = - SUM(U*dCdt) * rRho / cv
      rhs( nDIM2 ) = dTdt
    END IF

    IF (adiabatic_parcel) THEN

      pressure = pressure_from_height(Y(izEq2)) ! pressure of parcel instantaneously adjusts to ambient conditions
      RH       = Y(iqEq2) / qsatw(Y(iTeq2), pressure)
      dzdt     = rhs_z(t)
      IF ( PRESENT(dSeqdmw_out) ) THEN ! calculate and output dSeqdm (for Jacobian in first step of every time step)
        CALL rhs_condensation(dmdt, DropletClasses, Y, RH, dSeqdmw_out=dSeqdmw_out)
      ELSE
        CALL rhs_condensation(dmdt, DropletClasses, Y, RH)
      END IF
      dTdt     = rhs_T_cond_and_parcel(dmdt, dzdt)
      dqdt     = rhs_q_parcel(dmdt)
      drhodt   = rhs_rho(Y(iTeq2), dzdt, pressure, dTdt, Y(izEq2))

      rhs(1:nspc2)    = rhs(1:nspc2) + Y(1:nspc2)*drhodt/Y(iRhoEq2)
      rhs(iAqMassEq2) = dmdt
      rhs(iTeq2)      = dTdt
      rhs(iRhoEq2)    = drhodt
      rhs(iqEq2)      = dqdt
      rhs(iZeq2)      = dzdt

    END IF

    rhs = h * rhs
    IF ( PRESENT(iStg) ) THEN
      DO jStg=1,iStg-1
        rhs = rhs + ROS%C(iStg,jStg)*k(:,jStg)
      END DO
    END IF
    IF (PRESENT(dCdt_out)) dCdt_out = dCdt
    IF (PRESENT(dTdt_out)) dTdt_out = dTdt

    CALL End_Timer(timerStart, TimeRhsCalc)
  END SUBROUTINE Assemble_Rhs_Classic

  SUBROUTINE Calculate_Heat_Sources(U, dUdT, cv, T, MoleConc, dcvdT)
    ! IN:
    REAL(dp) :: T, cv, MoleConc(nspc2)
    REAL(dp), OPTIONAL :: dcvdT
    ! OUT:
    REAL(dp), DIMENSION(nspc2) :: U, dUdT

    REAL(dp) :: Tarr(10), d2UdT2(nspc2)

    Tarr = UpdateTempArray ( T )       
    CALL InternalEnergy    ( U       , Tarr)  
    CALL DiffInternalEnergy( dUdT    , Tarr)              
    CALL MassAveMixSpecHeat( cv      , dUdT    , MoleConc=MoleConc)
    IF ( PRESENT(dcvdT) ) THEN
      CALL Diff2InternalEnergy ( d2UdT2  , Tarr)
      CALL MassAveMixSpecHeat  ( dcvdT   , d2UdT2  , MoleConc=MoleConc)
    END IF
  END SUBROUTINE Calculate_Heat_Sources


  SUBROUTINE ERROR(err,ierr,ynew,yhat,ATol,RTol)
    !
    REAL(dp) :: err
    REAL(dp), DIMENSION(nDIM2) :: ynew, yhat, ATol
    REAL(dp) :: RTol
    !
    INTEGER :: ierr(1,1)
    INTEGER :: i, nerr, iworst
    REAL(dp) :: scalTol(nDIM2), e_n(nDIM2), ymax(nDIM2), acc, eworst
    !
    ymax      = MAX(ABS(yhat),ABS(ynew))
    scalTol   = ONE / ( ATol + ymax*RTol )  ! scaling strategy
    e_n       = ABS( ynew - yhat ) * scalTol      ! local error est.
    !
    ! iNorm = 1 is the maximum. 4 is the mean of squares (same acceptance as the RMS,
    ! because E^2 <= 1 exactly when E <= 1). Anything else is the RMS.
    ! 'diag' is the KPP target set: BEGIN_DIAG species, one slot per droplet class.
    IF ( Error_Species == 'diag' ) THEN
      nerr = nNcdfGas2 + nNcdfAqua2
      IF ( nerr < 1 ) STOP 'error_species=diag but BEGIN_DIAG has no species'
      eworst = 0.0_dp
      iworst = 1
      acc    = 0.0_dp
      DO i = 1, nNcdfGas2
        acc = acc + e_n(iNcdfGas2(i))**2
        IF ( e_n(iNcdfGas2(i)) > eworst ) THEN
          eworst = e_n(iNcdfGas2(i))
          iworst = iNcdfGas2(i)
        END IF
      END DO
      DO i = 1, nNcdfAqua2
        acc = acc + e_n(iNcdfAqua2(i))**2
        IF ( e_n(iNcdfAqua2(i)) > eworst ) THEN
          eworst = e_n(iNcdfAqua2(i))
          iworst = iNcdfAqua2(i)
        END IF
      END DO
      ierr(1,1) = iworst
      IF ( iNorm == 1 ) THEN
        err = eworst
      ELSE IF ( iNorm == 4 ) THEN
        err = acc / REAL(nerr, dp)
      ELSE
        err = SQRT( acc / REAL(nerr, dp) )
      END IF
    ELSE
      ierr(1,1) = MAXLOC( e_n , 1 )
      IF ( iNorm == 1 ) THEN
        err = MAXVAL( e_n )
      ELSE IF ( iNorm == 4 ) THEN
        err = SUM( e_n*e_n ) * rNspc
      ELSE
        err = SQRT( SUM( e_n*e_n ) * rNspc )
      END IF
    END IF

    !err = MAX(err,1.0e-10_dp)
    !
  END SUBROUTINE ERROR


  SUBROUTINE Assemble_Extended(rhs, Y0, t, h, k, iStg)
    REAL(dp) :: rhs(:)
    REAL(dp), INTENT(IN) :: Y0(nDIM2), t, h
    REAL(dp) :: k( nDIM2 , ROS%nStage )
    INTEGER :: iStg

    REAL(dp) :: tt, Y(nDIM2), Rate(nreac2), Emiss(nspc2), fRhs(nspc)
    INTEGER :: jStg

    IF ( iStg == 1 ) THEN
      Y = MAX( ABS(Y0) , eps ) * SIGN( ONE , Y0 )
      CALL ReactionRates( t , Y , Rate )
      saveRate = Rate
      ! TODO: zero-rate rows. Floor keeps 1/r finite; classic stores r=0 in J.
      Rate(1:nreac) = MAX( ABS(Rate(1:nreac)) , eps ) * SIGN( ONE , Rate(1:nreac) )
      IF ( .NOT. ALLOCATED(rRate0) ) ALLOCATE(rRate0(nreac))
      IF ( .NOT. ALLOCATED(yEx) ) ALLOCATE(yEx(nspc))
      rRate0 = ONE / Rate(1:nreac)
      yEx    = Y(1:nspc)
      CALL UpdateEmission(Emiss, Y)

      CALL Start_Timer(timerStart)
      CALL SetLUvaluesEX( LU_Miter , rRate0 , yEx/h , LUvalsFix )
      CALL End_Timer(timerStart, TimeSetValues)

      rhs(1:nreac) = mONE
      rhs(nreac+1:nreac+nspc) = Emiss(1:nspc)
      CALL StreamWriteData(t, h, saveRate, Y0)
    ELSE
      tt = t + ROS%Asum(iStg) * h
      Y  = Y0
      DO jStg = 1 , iStg-1
        Y = Y + ROS%a(iStg,jStg) * k(:,jStg)
      END DO
      IF ( ROS%useOldRate(iStg) ) THEN
        Rate = saveRate
      ELSE
        CALL ReactionRates( tt , Y , Rate )
      END IF
      saveRate = Rate
      CALL UpdateEmission(Emiss, Y)

      CALL Start_Timer(timerStart)
      fRhs = ZERO
      DO jStg = 1 , iStg-1
        fRhs = fRhs + ROS%C(iStg,jStg) * k(1:nspc,jStg)
      END DO
      rhs(1:nreac) = -rRate0 * Rate(1:nreac)
      rhs(nreac+1:nreac+nspc) = Emiss(1:nspc) + fRhs / h
      CALL End_Timer(timerStart, TimeRhsCalc)
    END IF
  END SUBROUTINE Assemble_Extended

  SUBROUTINE Assign_Interstitial_State(k, rhs, iStg)
    REAL(dp) :: k( nDIM2 , ROS%nStage ), rhs(:)

    INTEGER :: iStg

    k( 1:nDIM2 , iStg ) = rhs

  END SUBROUTINE Assign_Interstitial_State

  SUBROUTINE StreamWriteData(t, h, Rate, Conc)
    USE IO_Mod,   ONLY: StreamWriteFluxes, StreamWriteConcentrations

    REAL(dp) :: t, h, Rate(nreac2), Conc(ndim2)

    IF ( FluxDataPrint .AND. t - Tspan_tot(1) + (Tspan_tot(2)-Tspan_tot(1)) >= StpFlux*REAL(iStpFlux,dp) ) THEN
      CALL Start_Timer(timerStart)
      CALL StreamWriteFluxes(Rate,t,h)
      !WRITE(*,*) 'Captured fluxes at time ',t,'. StpFlux = ',StpFlux,' iStpFlux = ',iStpFlux
      CALL End_Timer(timerStart, TimeFluxWrite)
    END IF

    IF ( ConcDataPrint .AND. t - Tspan_tot(1) + (Tspan_tot(2)-Tspan_tot(1)) >= StpConc*REAL(iStpConc,dp) ) THEN
      CALL Start_Timer(timerStart)
      CALL StreamWriteConcentrations(Conc)
      !WRITE(*,*) 'Captured concentrations at time ',t,'. StpConc = ',StpConc,' iStpConc = ',iStpConc
      CALL End_Timer(timerStart, TimeConcWrite)
    END IF

  END SUBROUTINE StreamWriteData

  !
  !=======================================================
  !       chose one of the methods in ~/METHODS/
  !=======================================================
  SUBROUTINE SetRosenbrockMethod(RCo,method)
    !-------------------------------------------------------------
    ! Input: method ... string with Rosenbrock method path
    TYPE(RosenbrockMethod_T), INTENT(OUT) :: RCo
    CHARACTER(*) :: method
    !-------------------------------------------------------------
    ! Output:
    !   - RosenbrockMethod_T ... coefficients of the chosen one 
    !-------------------------------------------------------------
    ! Temporary variables: 
    REAL(dp), ALLOCATABLE :: ID(:,:)
    INTEGER, ALLOCATABLE :: IPIV(:)
    INTEGER :: INFO

    CHARACTER(20) :: tmethod
    !
    INTEGER :: i
    !
    tmethod = ADJUSTL(method(INDEX(method,'/')+1:INDEX(method,'.')-1))
    SELECT CASE (tmethod)
      CASE ('Ros2AMF')       
        INCLUDE 'METHODS/Ros2AMF.ros'
      CASE ('Ros3w')         
        INCLUDE 'METHODS/Ros3w.ros'
      CASE ('Ros3Dw')        
        INCLUDE 'METHODS/Ros3Dw.ros'
      CASE ('Ros3Pw')        
        INCLUDE 'METHODS/Ros3Pw.ros'
      CASE ('Ros34PW1a')     
        INCLUDE 'METHODS/Ros34PW1a.ros'
      CASE ('Ros34PW2')      
        INCLUDE 'METHODS/Ros34PW2.ros'
      CASE ('Ros34PW3')      
        INCLUDE 'METHODS/Ros34PW3.ros'
      CASE ('ROS3PL')
        INCLUDE 'METHODS/ROS3PL.ros'
      CASE ('RODASP')
        INCLUDE 'METHODS/RODASP.ros'
      CASE ('Rodas3')  
        INCLUDE 'METHODS/Rodas3.ros'
      CASE ('TSRosW2P')      
        INCLUDE 'METHODS/TSRosW2P.ros'
      CASE ('TSRosW2M')      
        INCLUDE 'METHODS/TSRosW2M.ros'
      CASE ('TSRosWRA34PW2') 
        INCLUDE 'METHODS/TSRosWRA34PW2.ros'
      CASE ('TSRosWSandu3')  
        INCLUDE 'METHODS/TSRosWSandu3.ros'
      CASE DEFAULT
        WRITE(*,*) '    Unknown Method:  ',method
        WRITE(*,*) '    Use Rodas3 instead.'
        INCLUDE 'METHODS/Rodas3.ros'
    END SELECT
    !INCLUDE RosenbrockMethod
    !
    ! converting the butcher tableau 
    ! automatic transformation to avoid mat*vec in ROW methode
    ALLOCATE(ID(ROS%nStage,ROS%nStage) , ROS%iGamma(ROS%nStage,ROS%nStage))
    ROS%pow    = ONE / (ROS%Order+ONE)
    ROS%iGamma = ZERO
    ID         = ZERO
    DO i=1,ROS%nStage
      ROS%iGamma(i,i) = ONE
      ID(i,i) = ONE
    END DO

    ALLOCATE(RCo%Asum(RCo%nStage))
    DO i=1,RCo%nStage
      RCo%Asum(i) = SUM(RCo%Alpha(i,:))
    END DO
    
    ! calculate the inverse matrix of gamma
    !
    ! CAUTION ROS%Gamma (IN) =/= ROS%Gamma (OUT) !!!
    !
    ALLOCATE(IPIV(ROS%nStage))
    CALL dgesv(  ROS%nStage,     &        ! # linear eqations
    &            ROS%nStage,     &        ! # RHS (coloums)
    &            ROS%Gamma,      &        ! Matrix A of A*A^(-1)=ID
    &            ROS%nStage,     &        ! leading dimension of A (nStage)
    &            IPIV,           &        ! pivot indices of dimension nStage
    &            ROS%iGamma,     &        ! Matrix ID of A*A^(-1)=ID
    &            ROS%nStage,     &        ! leading dimension of RHS
    &            INFO)                    ! INFO (integer) if INFO=0 succsessfull	
    !
    IF ( INFO/= 0 ) WRITE(*,*) 'Error while calc row-method parameter'
    !       
    ALLOCATE(ROS%a(ROS%nStage,ROS%nStage))
    ROS%a = ZERO
    ROS%a = ROS%ga*MATMUL(ROS%Alpha, ROS%iGamma)
    !  
    ALLOCATE(ROS%C(ROS%nStage,ROS%nStage))
    ROS%C = ZERO
    ROS%C = ID - ROS%ga * ROS%iGamma
    FORALL (i=1:ROS%nStage) ROS%C(i,i)=ZERO
    !  
    ALLOCATE(ROS%m(ROS%nStage))
    ROS%B = MATMUL(ROS%B, ROS%iGamma)
    ROS%m = ROS%ga * ROS%B
    !
    IF (.NOT.ROS%nStage==1) THEN
      ALLOCATE(ROS%me(ROS%nStage))
      ROS%Be = MATMUL(ROS%Be,ROS%iGamma)
      ROS%me = ROS%ga * ROS%Be(:)
    END IF
    !
    DEALLOCATE(ID)
    DEALLOCATE(IPIV)

    IF (.NOT. ALLOCATED(ROS%useOldRate)) THEN
      ALLOCATE(ROS%useOldRate(ROS%nStage))
      ROS%useOldRate = .FALSE.
    END IF
  END SUBROUTINE SetRosenbrockMethod
  !
  !
  !==========================================================
  ! Calculates an initial stepsize based on 2. deriv.
  ! This function originates from Curtis 1980, 
  ! "The FACSIMILE numerical integrator for stiff initial value problems"
  !==========================================================
  FUNCTION InitialStepSize(Jac,Rate,t,Y_in,pow) RESULT(h)
    !------------------------------------------------- 
    ! Input:
    !        - public variables
    !        - Tspan 
    !        - Y0  ( initial vector )
    !        - Jacobian matrix
    TYPE(CSR_Matrix_T), INTENT(IN) :: Jac
    REAL(dp), INTENT(IN) :: t, pow
    REAL(dp), INTENT(IN) :: Y_in(:)
    REAL(dP), INTENT(INOUT) :: Rate(:)
    !-------------------------------------------------
    ! Output:
    !        - initial step size
    REAL(dp) :: h 
    !-------------------------------------------------
    !
    ! Temp vars:
    REAL(dp) :: delta, rh, absh
    REAL(dp), DIMENSION(nDIM2) :: Y
    REAL(dp), DIMENSION(nspc2) :: wt, DfDt, Tmp, f0, f1, zeros, Emiss
    REAL(dp), DIMENSION(nreac2)   :: dkdT_over_k
    REAL(dp), ALLOCATABLE     :: thresh(:)

    zeros = ZERO
    Y = Y_in 

    !---- Compute an initial step size h using Yp=Y'(t) 
    CALL UpdateEmission(Emiss,Y)
    !f0 = BAT * Rate + Emiss
    f0 = MULT_BAT_Rate_ValPtr(BAT , Rate) + Emiss

    ALLOCATE( thresh(nDIM2) )
    IF ( combustion ) THEN
      thresh(iGs)  = AtolGas / RTolROW
      thresh(nDIM) = AtolTemp / RTolROW
    ELSE
      IF ( hasGasSpc  ) thresh(iGs2) = AtolGas / RTolROW
      IF ( hasAquaSpc ) thresh(iAs2) = AtolAqua / RTolROW
    END IF

    wt   = MAX( ABS(Y(1:nspc2)) , thresh(1:nspc2) )
    rh   = ( 1.25_dp * MAXVAL(ABS(f0/wt)) )/(RTolRow**pow)
    absh = MIN( maxStp , Tspan(2)-Tspan(1) )
    IF ( absh * rh > ONE )  absh = ONE / rh

    !---- Compute Y''(t) and a better initial step size
    h = absh
    ! Increment of the df/dt difference. At t /= 0 this used to be t+increment,
    ! so both the sample time and the divisor were wrong. At t = 0 the two agree.
    delta = MIN( SQRT(eps) * MAX( ABS(t) , ABS(t+h) ) , absh )

    IF (combustion) THEN
      CALL ReactionRates( Y , Rate , dkdT_over_k )
    ELSE
      CALL ReactionRates( t+delta , Y , Rate)
    END IF

    CALL UpdateEmission(Emiss,Y)

    !f1   = BAT * Rate + Emiss
    f1   = MULT_BAT_Rate_ValPtr(BAT , Rate) + Emiss

    ! DfDt : total derivative of f w.r.t. t
    ! = df/dt (following line) + df/dc * dc/dt 
    !                            = Jac * dc/dt = Jac * f
    DfDt = ( f1 - f0 ) / delta

    !tmp  = Jac * f0 
    tmp  = MATMUL_nD(Jac, f0) 
    DfDt = DfDt + Tmp

    rh   = 1.25_dp * SQRT( rTWO * MAXVAL( ABS(DfDt/wt) ) ) / RTolRow**pow

    ! cut initial time step to be maximum 1% of the whole time span (1% is arbitrary, hoped to work)
    absh = MIN( maxStp , 0.01*(Tspan(2)-Tspan(1)) )
    IF ( absh*rh > ONE )  absh = ONE/rh
    h = MAX( absh , minStp )

  END FUNCTION InitialStepSize

END MODULE Rosenbrock_Mod

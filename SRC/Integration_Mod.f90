!
! Copyright (C) 2025 Levin Rug, Willi Schimmel (E-Mail: l.rug@lmu.de)
! See ./SRC/Cminor.f90 for the copyright notice
! See ./LICENSE for license information
! SPDX-License-Identifier: GPL-3.0
!
!=========================================================================!
!                                                                         !         
!                   Module for time integration with diagonal             !
!                      implicite Rosenbrock-Wanner-Methods                !         
!                                                                         !         
!=========================================================================!
!
MODULE Integration_Mod
  !
  USE Kind_Mod,         ONLY: dp
  USE Control_Mod,      ONLY: ZERO, Out, combustion, eps, minStp, maxStp, NetcdfPrint,     &
                            & ONE, rTEN, StpNetCdf, tBegin, tEnd, combustion, TimeNetCdf,  &
                            & iCtrl, Error_PI_Safe, Error_PI_Alpha, Error_PI_Beta,   &
                            & Error_PI_FMin, Error_PI_FMax, Error_KPP_Rej, LUReuse, LUReuseFac, PiHalf, &
                            & TimeIntegration, TimeNetCDF, TWO, SIX, WaitBar, pressure,    &
                            & q_parcel, T_parcel, rho_parcel, updraft_velocity, z_parcel,  &
                            & adiabatic_parcel, nDropletClasses, RH, Pi43, m_parcel,       &
                            & milli, rTHREE, Pi34, kilo, Start_Timer, End_Timer,           &
                            & TimerNetCDF, rho_parcel0, LenName, nD_Ptr_spc
  !
  USE Reac_Mod,         ONLY: nDIM, nDIM2, Diag_Index, nspc, nspc2, ns_gas, iAqMassEq2,    &
                            & iRhoEq2, iZeq2, ns_AQUA, DropletClasses, iTeq2, iqEq2,       &
                            & y_name
  !
  USE ChemKinInput_Mod, ONLY: Density
  USE Sparse_Mod,       ONLY: Jac_CC, BAT, A
  USE Rosenbrock_Mod,   ONLY: Rosenbrock, Ros, max_lu_relres, n_lu_relres, reuse_lu_now
  USE NetCDF_Mod,       ONLY: NetCDF, SetOutputNcdf, StepNetCDF
  USE Meteo_Mod,        ONLY: cv, pressure_from_height, qsatw, rho_H2O, get_wet_radii,     &
                            & LWC_array, peak_S, Zenith
  !
  USE Rates_Mod,        ONLY: rhs_condensation, rhs_T_cond_and_parcel, rhs_q_parcel,       &
                            & rhs_rho, UpdateTempArray


  IMPLICIT NONE
  !
  INTEGER :: iBar=-1              ! waitbar increment

  INTERFACE linpolate
     MODULE PROCEDURE linpolate_vector
     MODULE PROCEDURE linpolate_scalar
  END INTERFACE linpolate
  !
  CONTAINS
  !
  !======================================================================= 
  !===================    Time Integration Routine  ======================
  !======================================================================= 
  SUBROUTINE Integrate(y_iconc, Temperature, h0, Tspan)
    !--------------------------------------------------------------------
    ! Input:
    !   - y0 ............. Initial vector
    !   - R0 ............. reaction rates at time=Tspan(1)
    !   - Tspan .......... (/ SimulationTimeStart , SimulationTimeEnd /)
    !   - RtolRow ........ rel. tolerance for Rosenbrock-Wanner-Method
    !   - method.......... Rosenbrock-Wanner-Method
    !   - PrintSpc ....... print spc PrintSpc(1:3)
    REAL(dp), INTENT(INOUT) :: y_iconc(nspc2)
    REAL(dp), INTENT(INOUT) :: h0, Temperature
    REAL(dp) :: Tspan(2)

    ! Temporary variables:
    !
    REAL(dp) :: Y0(nDIM2), Y(nDIM2), YNCDF(nDIM2) ! old, current, netcdf y vector
    !
    REAL(dp) :: t             ! current time
    INTEGER(8) :: timer_int

    REAL(dp) :: h, tnew, tmp, fac, err_prev, h_lu, err_fac, h_try
    LOGICAL  :: pi_deadbeat, have_lu, force_factor, kpp_rej_last, kpp_rej_more

    ! temporary ncdf values
    REAL(dp) :: tNCDF, TempNCDF, qNCDF, pNCDF, rhoNCDF, zNCDF, RHNCDF, linfac
    REAL(dp), DIMENSION(nDropletClasses) :: nDropletsNCDF, waterMassNCDF, LWCsNCDF

    REAL(dp) :: error
    REAL(dp) :: bar_step 
    INTEGER  :: ierr(1,1), NCDF_iTime_before, NCDF_iTime, NCDF_iTime_after
    ! 

    LOGICAL :: done=.FALSE.
    LOGICAL :: failed
    !

    done = .FALSE.

    Y0(1:nspc2) = y_iconc(:)
    Y(1:nspc2)  = y_iconc(:)

    IF ( adiabatic_parcel ) THEN
      Y0(iAqMassEq2) = DropletClasses%waterMass
      Y0(iTeq2)      = T_parcel
      Y0(iqEq2)      = q_parcel
      Y0(iRhoEq2)    = rho_parcel
      Y0(iZeq2)      = z_parcel
    END IF

    IF ( combustion ) THEN
      !--- initial temperature
      Y0(nDIM) = Temperature
      Y(nDIM)  = Temperature

      Y0 = MAX( ABS(Y0), 1.0e-100_dp ) * SIGN( ONE , Y0 )    ! |y| >= eps
      Y  = MAX( ABS(Y) , 1.0e-100_dp ) * SIGN( ONE , Y  )    ! |y| >= eps
    END IF

    t = Tspan(1)
    tnew = Tspan(1)
    h = h0
    ! First accepted step, and the step after a rejection, use the pure
    ! integral update. The PI term needs a previous accepted error.
    pi_deadbeat = .TRUE.
    err_prev = ONE
    kpp_rej_last = .FALSE.
    kpp_rej_more = .FALSE.
    have_lu = .FALSE.
    force_factor = .TRUE.
    h_lu = h
    reuse_lu_now = .FALSE.

    ! this is for the waitbar
    bar_step = (tEnd-tBegin) * 0.01_dp

    CALL Start_Timer(timer_int)
            
    MAIN_LOOP_ROSENBROCK_METHOD: DO 
          
      h = MIN( maxStp, MAX( minStp , h ) )

      reuse_lu_now = .FALSE.
      IF ( LUReuse == 1 .AND. have_lu .AND. .NOT. force_factor ) THEN
        IF ( h/h_lu <= LUReuseFac .AND. h_lu/h <= LUReuseFac ) THEN
          IF ( .NOT. RegimeEdge(t, h_lu) ) THEN
            h = h_lu
            reuse_lu_now = .TRUE.
          END IF
        END IF
      END IF

      !-- Stretch the step if within 5% of tfinal-t.
      IF ( 1.05_dp * h >= Tspan(2) - t ) THEN
        h = ABS(Tspan(2) - t)
        done = .TRUE.
        IF ( have_lu .AND. ABS(h - h_lu) > 1.0e-10_dp * MAX(h_lu, ONE) ) reuse_lu_now = .FALSE.
      END IF

      failed = .FALSE.      ! no failed attempts

      ! Rosenbrock Timestep 
      CALL Rosenbrock(  Y             & ! new concentration
      &               , error         & ! error value
      &               , ierr          & ! max error component
      &               , Y0            & ! current concentration 
      &               , t             & ! current time
      &               , h             ) ! stepsize

      CALL check_Y(Y)

      tnew  = t + h
      IF (done) THEN
        tnew  = Tspan(2)    ! Hit end point exactly.
        h     = tnew-t      ! Purify h.
      END IF
      IF ( .NOT. reuse_lu_now ) THEN
        Out%ndecomps = Out%ndecomps + 1
        h_lu = h
        have_lu = .TRUE.
      END IF
      Out%nSolves    = Out%nSolves    + ROS%nStage

      failed = (error > ONE)

      IF (failed) THEN      ! failed step
        ! Accept the solution only if the weighted error is no more than the
        ! tolerance one.  Estimate an h that will yield an error of rtol on
        ! the next step or the next try at taking this step, as the case may be,
        ! and use 0.8 of this value to avoid failures.
        Out%nfailed  = Out%nfailed+1
        IF ( h <= minStp ) THEN
          STOP '....Integration_Mod '
        END IF

        IF ( iCtrl == 2 ) THEN
          ! Rejected step: drop the proportional term (Gustafsson).
          fac = Error_PI_Safe * error**(-ROS%pow)
          fac = MIN( Error_PI_FMax , MAX( Error_PI_FMin , fac ) )
          h   = MAX( minstp , h * fac )
          pi_deadbeat = .TRUE.
        ELSE IF ( iCtrl == 3 ) THEN
          ! KPP: clip(Safe/err^(1/order)). After two rejections, replace by FacRej.
          err_fac = MAX( error , 1.0e-10_dp )
          fac = Error_PI_Safe * err_fac**(-ONE/REAL(ROS%Order,dp))
          fac = MIN( Error_PI_FMax , MAX( Error_PI_FMin , fac ) )
          h_try = h * fac
          IF ( kpp_rej_more ) h_try = h * Error_KPP_Rej
          kpp_rej_more = kpp_rej_last
          kpp_rej_last = .TRUE.
          h = MAX( minstp , h_try )
        ELSE
          h    = MAX( minstp , h * MAX( rTEN, 0.8_dp * error**(-ROS%pow) ) )
        END IF
        done = .FALSE.
        force_factor = .TRUE.
      ELSE ! successful step
        force_factor = .FALSE.
!        WRITE(*,*) h, ","
        Out%nsteps = Out%nsteps + 1

        ! peak S has to be calculated here to be accessible in SetOutputNCDF at the correct time step
        IF (adiabatic_parcel) THEN
          IF (Y(iqEq2)/qsatw(Y(iTeq2), pressure_from_height(Y(izEq2)))-1>peak_S) THEN
            peak_S = Y(iqEq2)/qsatw(Y(iTeq2), pressure_from_height(Y(izEq2)))-1
          END IF
        END IF

        ! --- save to NetCDF file
        IF ( NetCdfPrint ) THEN
          NCDF_iTime_before = NetCDF%iTime

          IF ( StpNetCDF < ZERO ) THEN
            NCDF_iTime_after = NCDF_iTime_before + 1
          ELSE
            NCDF_iTime_after = INT((tnew-Tspan(1))/StpNetCdf) + 1
            IF ( done .AND. Tspan(1) + (NCDF_iTime_after-1)*StpNetCdf < Tspan(2) ) &
              NCDF_iTime_after = NCDF_iTime_after + 1
          END IF

          IF ( NCDF_iTime_after > NCDF_iTime_before ) THEN
            CALL Start_Timer(TimerNetCDF)

            DO NCDF_iTime = NCDF_iTime_before+1, NCDF_iTime_after
              IF ( StpNetCDF < ZERO ) THEN
                tNCDF  = tnew
                linfac = ONE
              ELSE
                tNCDF  = MIN(Tspan(1) + (NCDF_iTime-1)*StpNetCdf, Tspan(2))
                linfac = (tNCDF-t)/(eps+tnew-t)
              END IF

              YNCDF = linpolate(Y0, Y, linfac)

              IF (combustion) THEN
                TempNCDF = YNCDF(nDIM)
              ELSE IF (adiabatic_parcel) THEN
                TempNCDF        = linpolate(T_parcel, Y(iTeq2), linfac)
                rhoNCDF         = linpolate(rho_parcel, Y(iRhoeq2), linfac)
                qNCDF           = linpolate(q_parcel, Y(iqEq2), linfac)
                zNCDF           = linpolate(z_parcel, Y(izEq2), linfac)
                waterMassNCDF   = linpolate(DropletClasses%waterMass, Y(iAqMassEq2), linfac)

                LWCsNCDF = LWC_array(tNCDF, waterMassNCDF, rhoNCDF)
                pNCDF    = pressure_from_height(zNCDF)
                RHNCDF   = qNCDF / qsatw(TempNCDF, pNCDF)
                nDropletsNCDF = DropletClasses%Number ! currently conserved, no interpolation
              ELSE
                IF (ns_AQUA>0) THEN
                  rhoNCDF       = rho_parcel0
                  LWCsNCDF      = LWC_array(tNCDF)
                  nDropletsNCDF = DropletClasses%Number
                END IF
                TempNCDF = Temperature
              END IF

              CALL SetOutputNCDF( NetCDF,        &
                                & tNCDF,         &
                                & h,             &
                                & YNCDF,         &
                                & TempNCDF,      &
                                & rhoNCDF,       &
                                & qNCDF,         &
                                & pNCDF,         &
                                & zNCDF,         &
                                & RHNCDF,        &
                                & nDropletsNCDF, &
                                & LWCsNCDF       )

              CALL StepNetCDF( NetCDF )
            END DO
            CALL End_Timer(TimerNetCDF, TimeNetCDF)
          END IF
        END IF

        IF (combustion) Temperature = Y(nDIM)

        IF ( adiabatic_parcel ) THEN
          rho_parcel               = Y(iRhoEq2)
          T_parcel                 = Y(iTeq2)
          DropletClasses%waterMass = Y(iAqMassEq2)
          DropletClasses%wetRadius = get_wet_radii()
          q_parcel                 = Y(iqEq2)
          z_parcel                 = Y(izEq2)
          pressure                 = pressure_from_height(z_parcel) ! pressure of parcel instantaneously adjusts to ambient conditions
          RH                       = q_parcel / qsatw(T_parcel, pressure)
        ELSE IF ( ns_AQUA>0 ) THEN
          DropletClasses%waterMass = kilo * LWC_array(t) / rho_parcel
          DropletClasses%wetRadius = get_wet_radii()
        END IF

        !-- Call progress bar.
        IF ( WaitBar .AND. tnew-tBegin > iBar*bar_step ) CALL Progress(CEILING((tnew-tBegin)/bar_step))

        !-- If there were no failures compute a new h.
        IF ( iCtrl == 2 ) THEN
          ! Gustafsson PI: h * safe * err^(-0.7/(p+1)) * err_old^(0.4/(p+1)).
          ! alpha and beta are the 0.7 and 0.4; ROS%pow is 1/(order+1).
          IF ( pi_deadbeat ) THEN
            fac = Error_PI_Safe * error**(-ROS%pow)
          ELSE
            fac = Error_PI_Safe * error**(-Error_PI_Alpha*ROS%pow) &
                * err_prev**( Error_PI_Beta*ROS%pow )
          END IF
          fac = MIN( Error_PI_FMax , MAX( Error_PI_FMin , fac ) )
          h = h * fac
          err_prev = MAX( error , 1.0e-2_dp )
          pi_deadbeat = .FALSE.
        ELSE IF ( iCtrl == 3 ) THEN
          ! KPP Rosenbrock update. Exponent is 1/order (embedded order + 1 for
          ! these tableaux), not ROS%pow. No growth on the step after a rejection.
          err_fac = MAX( error , 1.0e-10_dp )
          fac = Error_PI_Safe * err_fac**(-ONE/REAL(ROS%Order,dp))
          fac = MIN( Error_PI_FMax , MAX( Error_PI_FMin , fac ) )
          h_try = MAX( minStp , MIN( maxStp , h * fac ) )
          IF ( kpp_rej_last ) h_try = MIN( h_try , h )
          kpp_rej_last = .FALSE.
          kpp_rej_more = .FALSE.
          h = h_try
        ELSE
          tmp = 1.25_dp * error**ROS%pow
          IF ( TWO * tmp > ONE ) THEN
            h = h / tmp
          ELSE
            h = h * TWO
          END IF
        END IF

        !-- Advance the integration one step.
        t  = tnew
        Y0 = Y

        !-- Termination condition for the main loop.
        IF ( done ) EXIT  MAIN_LOOP_ROSENBROCK_METHOD
      END IF
    END DO MAIN_LOOP_ROSENBROCK_METHOD  ! MAIN LOOP

    ! save values for next initial vector
    IF ( combustion ) Temperature = Y(nDIM)
    y_iconc = Y(1:nspc2)
    h0 = h

    IF ( n_lu_relres > 0 ) THEN
      WRITE(*,'(A,ES9.2,A,I0,A)') '          max ||M k - rhs|| / ||rhs||  = ', max_lu_relres, &
        & '   (', n_lu_relres, ' stage-1 solves)'
    END IF

    CALL End_Timer(timer_int, TimeIntegration)

  END SUBROUTINE Integrate

  ! Sunrise, sunset, or a change in prescribed liquid water over the step.
  FUNCTION RegimeEdge(t, h) RESULT(edge)
    REAL(dp), INTENT(IN) :: t, h
    LOGICAL :: edge
    REAL(dp) :: chi0, chi1, scale
    REAL(dp) :: lw0(nDropletClasses), lw1(nDropletClasses)

    chi0 = Zenith(t)
    chi1 = Zenith(t + h)
    edge = (chi0 - PiHalf) * (chi1 - PiHalf) <= ZERO
    IF ( ns_AQUA > 0 ) THEN
      lw0 = LWC_array(t)
      lw1 = LWC_array(t + h)
      scale = MAX(MAXVAL(ABS(lw0)), MAXVAL(ABS(lw1)), 1.0e-12_dp)
      IF ( ANY(ABS(lw1 - lw0) > 1.0e-8_dp * scale) ) edge = .TRUE.
    END IF
  END FUNCTION RegimeEdge

  ! The Progressbar
  SUBROUTINE Progress(j)
    !
    INTEGER(4)    :: j,k
    CHARACTER(69) :: bar="          Start Integration...........    ???% |                    |"

    iBar = j ! iBar runs from 0 to 100
    !
    WRITE(bar(43:45),'(I3)') j
    !
    DO k=1,j/5
      bar(48+k:48+k)="*"
    END DO
    ! print the progress bar.
    WRITE(*,'(A1,A69,$)') char(13), bar
  END SUBROUTINE Progress
  !

  ! function to linearly interpolate between to values
  FUNCTION linpolate_scalar(old, new, fac) RESULT (inbetween)
    REAL(dp) :: old, new, fac, inbetween

    inbetween = old + (new-old)*fac
  END FUNCTION linpolate_scalar
  FUNCTION linpolate_vector(old, new, fac) RESULT (inbetween)
    REAL(dp), DIMENSION(:) :: old, new

    REAL(dp) :: inbetween(SIZE(old))

    REAL(dp) :: fac

    inbetween = old + (new-old)*fac
  END FUNCTION linpolate_vector

  SUBROUTINE check_Y(Y)
    REAL(dp) :: Y(:)

    INTEGER :: i, j
    CHARACTER(LenName) :: nan_name

    DO j=1,SIZE(Y)
      IF ( ISNAN(Y(j)) ) THEN
        DO i = 1, nspc-1
          IF (nD_Ptr_spc(i+1)>j) THEN
            nan_name = y_name(i)
          END IF
        END DO
        IF (adiabatic_parcel) THEN
          IF (j==iTeq2) nan_name="Temperature"
          IF (j==iqEq2) nan_name="q"
          IF (j==iZeq2) nan_name="z"
          IF (j==iRhoEq2) nan_name="rho_parcel"
          IF (j>=iAqMassEq2(1) .AND. j<=iAqMassEq2(nDropletClasses)-1) nan_name="liquid water mass"
        END IF

        WRITE(*,*); WRITE(*,*); WRITE(*,*)
        WRITE(*,'(10X,A)')        '  ERROR:  Species concentration is NaN ! '
        WRITE(*,'(10X,A)')        '  -------------------------------------- '
        WRITE(*,'(10X,A,A)')      '  Species name  =  ', nan_name
        WRITE(*,'(10X,A,Es12.4)') '  Species val   =  ', Y(j)
        WRITE(*,*); WRITE(*,*); WRITE(*,*)
        STOP
      END IF
    END DO

  END SUBROUTINE

END MODULE Integration_Mod

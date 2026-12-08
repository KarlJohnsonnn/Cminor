!
! Copyright (C) 2025 Levin Rug, Willi Schimmel (E-Mail: l.rug@lmu.de)
! See ./SRC/Cminor.f90 for the copyright notice
! See ./LICENSE for license information
! SPDX-License-Identifier: GPL-3.0
!
MODULE InitRoutines_Mod   
   
   USE Kind_Mod, ONLY: dp

   IMPLICIT NONE

   CONTAINS

   SUBROUTINE InitRun()
!==================================================
!===  Reading and Setting of Run Control Parameters
!==================================================
      USE Control_Mod, ONLY: RunFile, RunUnit, SysFile, ATolGas, ATolAqua, ATolTemp,    &
                           & LABEL, ChemFile, ConcDataPrint, ConstLWC, T_parcel, milli, &
                           & DataFile, DatPolicy, RO2Pool, Dust, Atolq, AtolRho, Atolz, AtolWaterMass,      &
                           & error_est, Error_Ctrl, iNorm, iCtrl, Error_KPP_Rej,        &
                           & FluxDataPrint, iDate, rho_parcel, rho_parcel0,  &
                           & InitFile, LWCConst, updraft_velocity, q_parcel, V_parcel0, &
                           & LWCLevelMin, LWCLevelMax, MatrixPrint, MaxStp, WaitBar,    &
                           & minStp, MWFile, nDropletClasses, NetCdfFile, NetCdfPrint,  &
                           & ODEsolver, Ordering, RH0, RH, m_parcel, epsL, Pressure,    &
                           & phSet, pressure0, rlat, rlon, adiabatic_parcel, ZERO,      &
                           & rTolROW, Simulation, StpConc, StpFlux, StpNetCdf, Tspan,   &
                           & tBegin, tEnd, Temperature0, combustion, Tspan_tot,         &
                           & activation_radius, DropletClassPrint, switch_updraft_velocity,&
                           & Reduction, RedCtrlFile, ReduceOnly, FluxLabel,             &
                           & IssaEps_Red, IssaRed_TStart, IssaRed_TEnd, IssaNScreenWindows, &
                           & IssaPairMean, IssaSlideLen, IssaSinkClosure, IssaNetReversible, IssaPoolValuation, &
                           & IssaImplicitHp, IssaCycleOwnSpecies, &
                           & IssaDrgep, IssaDrgepLimit, IssaDrgepStride, IssaDrgepNReac, &
                           & Error_Species, Error_PI_Safe, Error_PI_Alpha,      &
                           & Error_PI_Beta, Error_PI_FMin, Error_PI_FMax,       &
                           & LinAlg, CLASSIC, EXTENDED, LUReuse, LUReuseFac

      USE Meteo_Mod,   ONLY: R, molw_air, qsatw, H2O, RefRH, N2, O2, RefM_dry, RefO2,   &
                           & H2, RefH2, RefH2O, RefM, RefTemp, RefPressure, esatw,      &
                           & mol2part, RefN2, SI_Gas, alpha_H2O, beta_H2O, peak_S

      INTEGER        :: io_stat, i
      CHARACTER(400) :: io_msg = ''

!-----------------------------------------------------------------
!--- NAMELISTS
      NAMELIST /SCENARIO/  LABEL ,     &
      &                    WaitBar , &
      &                    combustion , &
      &                    Simulation , &
      &                    Reduction , &
      &                    ReduceOnly

      NAMELIST /FILES/  SysFile ,    &
      &                 DataFile ,   &
      &                 InitFile ,   &
      &                 MWFile ,     &
      &                 DatPolicy ,  &
      &                 RO2Pool ,    &
      &                 RedCtrlFile ,&
      &                 FluxLabel

      NAMELIST /TIMES/  tBegin, tEnd

      NAMELIST /METEO/  LWCLevelmin ,      &
      &                 LWCLevelmax ,      &
      &                 nDropletClasses ,  &
      &                 activation_radius ,&
      &                 adiabatic_parcel , &
      &                 RH0 ,              &
      &                 updraft_velocity , &
      &                 switch_updraft_velocity , &
      &                 pHSet ,            &
      &                 iDate ,            &
      &                 rlat ,             &
      &                 rlon ,             &
      &                 dust ,             &
      &                 Temperature0 ,     &
      &                 alpha_H2O,         &
      &                 beta_H2O,          &
      &                 Pressure0

      NAMELIST /NUMERICS/  RtolROW ,      &
      &                    AtolGas ,      &
      &                    AtolAqua ,     &
      &                    AtolTemp,      &
      &                    AtolWaterMass, &
      &                    Atolq,         &
      &                    Atolz,         &
      &                    AtolRho,       &
      &                    minStp ,       &
      &                    maxStp ,       &
      &                    ODEsolver ,    &
      &                    Error_Est ,    &
      &                    Error_Ctrl ,   &
      &                    Error_KPP_Rej, &
      &                    Error_Species, &
      &                    Error_PI_Safe, &
      &                    Error_PI_Alpha,&
      &                    Error_PI_Beta, &
      &                    Error_PI_FMin, &
      &                    Error_PI_FMax, &
      &                    Ordering,      &
      &                    LinAlg,        &
      &                    LUReuse,       &
      &                    LUReuseFac

      NAMELIST /OUTPUT/  NetCdfFile ,       &
      &                  StpNetcdf ,        &
      &                  StpFlux ,          &
      &                  StpConc ,          &
      &                  MatrixPrint,       &
      &                  DropletClassPrint, &
      &                  FluxDataPrint,     &
      &                  ConcDataPrint

      NAMELIST /ISSA_RED/  IssaEps_Red,  &
      &                    IssaRed_TStart,&
      &                    IssaRed_TEnd, &
      &                    IssaNScreenWindows, &
      &                    IssaPairMean, &
      &                    IssaSlideLen, &
      &                    IssaSinkClosure, &
      &                    IssaNetReversible, &
      &                    IssaPoolValuation, &
      &                    IssaImplicitHp, &
      &                    IssaCycleOwnSpecies, &
      &                    IssaDrgep, &
      &                    IssaDrgepLimit, &
      &                    IssaDrgepStride, &
      &                    IssaDrgepNReac

!
!===================================================================
!===  Set and Read Simulation Values
!===================================================================
!
!--- Open run control file
      OPEN(UNIT=RunUnit,FILE=RunFile,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'opening run-file')

!-----------------------------------------------------------------
!---  Scenario
!-----------------------------------------------------------------
!
!--- Set Default Values for SCENARIO Namelist

      LABEL = ''
      WaitBar  = .TRUE.
      combustion = .FALSE.
      Simulation = .TRUE.
      Reduction  = .FALSE.
      ReduceOnly = .FALSE.

!--- Read SCENARIO namelist
      READ(RunUnit,SCENARIO,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'reading SCENARIO list')

!-----------------------------------------------------------------
!---  Files
!-----------------------------------------------------------------
      READ(RunUnit,FILES,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'reading FILES list')
      
!--- Adjust Filenames
      CALL FileNameCheck(SysFile,'SysFile')
      CALL FileNameCheck(DataFile,'DataFile')
      CALL FileNameCheck(InitFile,'InitFile')
      IF ( Reduction ) CALL FileNameCheck(RedCtrlFile,'RedCtrlFile')
      ChemFile   = ADJUSTL(SysFile(:INDEX(SysFile,'.sys')-1)//'.chem')
      MWFile     = ADJUSTL(MWFile)
      DatPolicy  = ADJUSTL(DatPolicy)
      DO i = 1 , LEN_TRIM(DatPolicy)
        ! Fold to lowercase so DatPolicy comparisons are case-insensitive (e.g. STOP -> stop).
        IF ( DatPolicy(i:i)>='A' .AND. DatPolicy(i:i)<='Z' ) THEN
          DatPolicy(i:i) = CHAR( ICHAR(DatPolicy(i:i)) + 32 )
        END IF
      END DO
      IF ( DatPolicy/='stop' .AND. DatPolicy/='warn' ) THEN
        WRITE(*,*) "  DatPolicy must be 'stop' or 'warn'. Got: ", TRIM(DatPolicy)
        STOP
      END IF
      RO2Pool = ADJUSTL(RO2Pool)
      IF ( RO2Pool/='all' .AND. RO2Pool/='educts' ) THEN
        WRITE(*,*) "  RO2Pool must be 'all' or 'educts'. Got: ", TRIM(RO2Pool)
        STOP
      END IF

      IF ( TRIM(LABEL) == '' ) THEN
        LABEL = ADJUSTL(SysFile(INDEX(SysFile,'/')+1:INDEX(SysFile,'.sys')-1))
      ELSE
        LABEL = ADJUSTL(LABEL)
      END IF

!-----------------------------------------------------------------
!---  Times
!-----------------------------------------------------------------
!
!--- Set Default Values for TIMES Namelist

      tBegin = 0.0_dp
      tEnd   = 0.0_dp

!--- Read TIMES namelist
      READ(RunUnit,TIMES,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'reading TIMES list')

      IF ( tBegin >= tEnd ) THEN
        WRITE(*,*) '  tBegin >= tEnd  '
        STOP 
      ELSE
        Tspan = [tBegin , tEnd]
        Tspan_tot = [tBegin , tEnd]
      END IF
!
!-----------------------------------------------------------------
!---  Meteorology
!-----------------------------------------------------------------
!
!--- Set Default Values for METEO Namelist
      pHSet             = .TRUE.
      adiabatic_parcel  = .FALSE.
      RH0               = RefRH
      nDropletClasses   = 1
      activation_radius = 1.0e-12_dp
      updraft_velocity  = 1.0e99_dp
      updraft_velocity(1) = 0.0_dp
      switch_updraft_velocity = 1.0e99_dp
      LwcLevelmin       = 2.0e-08_dp 
      LwcLevelmax       = 3.0e-04_dp 
      constLWC          = .FALSE. 
      beta_H2O          = 1.0
      alpha_H2O         = 0.0415

      idate  = 011027
      rlat   = 50.65_dp
      rlon   = 10.77_dp
      Dust   = 1.0_dp

      Temperature0 = 280.0_dp
      IF (combustion) THEN
        Pressure0 = 200000.0_dp
      ELSE
        Pressure0 = 85000.0_dp
      END IF

      REWIND(RunUnit)
      READ(RunUnit,METEO,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'reading METEO list')

      IF (LWCLevelmin<ZERO .OR. LWCLevelmax<ZERO) STOP 'LWC is given negative in the *.run-file, this is not allowed!'

      ! real comparison: LWCLevelmin == LWCLevelmax ?
      IF ( ABS(LWCLevelmin-LWCLevelmax)<epsL*MAX(LWCLevelmin, LWCLevelmax) ) THEN
        constLWC = .TRUE.
        LWCconst = LWCLevelmin
      END IF

      ! -- Set parcel/box-model conditions
      !
      ! set variant T and p variables to initial value
      T_parcel = Temperature0
      Pressure = Pressure0
      !
      ! initial mixing ratio of parcel
      RH = RH0
      peak_S = RH - 1
      q_parcel = RH * qsatw(T_parcel, Pressure0)
      !
      ! calculate density of air in parcel according to ideal gas law
      rho_parcel  = milli * Pressure0 * molw_air / R / Temperature0 ! kg/m3
      ! moist air
      !rho_parcel  = milli * Pressure0 * molw_air / R / (Temperature0*(1+0.61*q_parcel)) ! kg/m3
      rho_parcel0 = rho_parcel
      ! calculate mass of parcel in kg
      m_parcel    = rho_parcel * V_parcel0

      H2O      = mol2part * RH*esatw(Temperature0)  / SI_Gas / Temperature0   ! passive species H2O [molec/cm3]

      ! assign reference values
      RefH2O   = H2O * Temperature0 / RefTemp * RefPressure / Pressure0 ! H2O conc if parcel had reference temperature and pressure
      RefM     = mol2part * RefPressure / SI_Gas / RefTemp
      RefM_dry = RefM - RefH2O
      RefN2    = 0.7808     * RefM_dry    ! passive species N2 [molec/cm3]
      RefO2    = 0.2095     * RefM_dry    ! passive species O2 [molec/cm3]
      RefH2    = 0.00000055 * RefM_dry    ! passive species H2 [molec/cm3]

      ! assign running values
      N2 = RefN2 * ( RefTemp / Temperature0 * Pressure0 / RefPressure )
      O2 = RefO2 * ( RefTemp / Temperature0 * Pressure0 / RefPressure )
      H2 = RefH2 * ( RefTemp / Temperature0 * Pressure0 / RefPressure )

!
!-----------------------------------------------------------------
!---  Numerics
!-----------------------------------------------------------------
!
!--- Set Default Values for NUMERICS Namelist
      RtolROW     = 1.0e-5_dp   ! Relative tolerance For ROW
      AtolGas     = 1.0e-7_dp   ! Absolute tolerance for gas phase
      AtolAqua    = 1.0e-7_dp   ! Absolute tolerance for liquid phase
      AtolTemp    = 1.0e-3_dp   ! Absolute tolerance for temperature
      AtolWaterMass=1.0e-8_dp   ! Absolute tolerance for water masses
      Atolq       = 1.0e-6_dp   ! Absolute tolerance for mixing ratio
      Atolz       = 1.0e-1_dp   ! Absolute tolerance for height z
      AtolRho     = 1.0e-4_dp   ! Absolute tolerance for parcel density
      Error_Est      = 2         ! 1 max, 2 RMS, 3 legacy RMS+PI, 4 mean of squares
      Error_Ctrl     = 0         ! 0 legacy, 1 Cminor, 2 PI, 3 KPP
      Error_KPP_Rej  = 0.1_dp
      Error_Species  = 'all'     ! 'all' or 'diag' (BEGIN_DIAG)
      Error_PI_Safe  = 0.9_dp
      Error_PI_Alpha = 0.7_dp
      Error_PI_Beta  = 0.4_dp
      Error_PI_FMin  = 0.2_dp
      Error_PI_FMax  = 6.0_dp
      minStp      = 1.0e-20_dp  ! minimum timestep of ROW method in [sec]
      maxStp      = 250.0_dp    ! maximum timestep of ROW method in [sec]
      ODEsolver   = 'Rodas3'    ! ROW scheme
      Ordering    = .TRUE.      ! sparse LU, no numerical pivoting
      LinAlg      = 'cl'        ! 'cl' classic Jacobian, 'ex' extended matrix
      CLASSIC     = .TRUE.
      EXTENDED    = .FALSE.
      LUReuse     = 0
      LUReuseFac  = 1.3_dp

!--- Read NUMERICS namelist
      READ(RunUnit,NUMERICS,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'reading NUMERICS list')

      CALL Lower_Case(Error_Species)
      IF ( Error_Species /= 'all' .AND. Error_Species /= 'diag' ) THEN
        WRITE(*,*) '  Error_Species must be "all" or "diag", got: ', TRIM(Error_Species)
        STOP
      END IF
      IF ( Error_Est < 1 .OR. Error_Est > 4 ) THEN
        WRITE(*,*) '  Error_Est must be 1 (max), 2 (RMS), 3 (legacy RMS+PI) or 4 (mean of squares).'
        STOP
      END IF
      IF ( Error_Ctrl < 0 .OR. Error_Ctrl > 3 ) THEN
        WRITE(*,*) '  Error_Ctrl must be 0 (legacy), 1 (Cminor), 2 (PI) or 3 (KPP).'
        STOP
      END IF
      IF ( Error_Ctrl == 0 ) THEN
        IF ( Error_Est == 1 ) THEN
          iNorm = 1
          iCtrl = 1
        ELSE IF ( Error_Est == 3 ) THEN
          iNorm = 2
          iCtrl = 2
        ELSE IF ( Error_Est == 4 ) THEN
          iNorm = 4
          iCtrl = 1
        ELSE
          iNorm = 2
          iCtrl = 1
        END IF
      ELSE
        IF ( Error_Est == 3 ) THEN
          WRITE(*,*) '  Error_Est=3 is the legacy PI switch. Use Error_Est=2 and Error_Ctrl=2.'
          STOP
        END IF
        iNorm = Error_Est
        iCtrl = Error_Ctrl
      END IF
      IF ( Error_KPP_Rej <= ZERO .OR. Error_KPP_Rej > 1.0_dp ) THEN
        WRITE(*,*) '  Error_KPP_Rej must lie in (0, 1].'
        STOP
      END IF
      CALL Lower_Case(LinAlg)
      IF ( LinAlg == 'cl' ) THEN
        CLASSIC  = .TRUE.
        EXTENDED = .FALSE.
      ELSE IF ( LinAlg == 'ex' ) THEN
        CLASSIC  = .FALSE.
        EXTENDED = .TRUE.
      ELSE
        WRITE(*,*) '  LinAlg must be "cl" or "ex", got: ', TRIM(LinAlg)
        STOP
      END IF
      IF ( LUReuse /= 0 .AND. LUReuse /= 1 ) THEN
        WRITE(*,*) '  LUReuse must be 0 or 1.'
        STOP
      END IF
      IF ( LUReuse == 1 ) THEN
        IF ( EXTENDED ) THEN
          WRITE(*,*) '  LUReuse=1 keeps the classic factor. LinAlg must be "cl".'
          STOP
        END IF
        IF ( INDEX(ODEsolver, 'Ros34PW2') == 0 ) THEN
          WRITE(*,*) '  LUReuse=1 is for Ros34PW2 (a W-method).'
          STOP
        END IF
        IF ( LUReuseFac <= 1.0_dp ) THEN
          WRITE(*,*) '  LUReuseFac must be greater than 1.'
          STOP
        END IF
      END IF
      IF ( Error_PI_Safe <= ZERO .OR. Error_PI_FMin <= ZERO .OR. Error_PI_FMax <= Error_PI_FMin ) THEN
        WRITE(*,*) '  PI controller factors must satisfy 0 < FMin < FMax and Safe > 0.'
        STOP
      END IF

      ! Test that Rosenbrock tolerance > 0
      IF ( RtolROW <= ZERO ) THEN
        WRITE(*,*) '  RtolROW must be a positive scalar!'
        STOP
      END IF

      ! Test that absolute tolerance for gas and aqua species is > 0
      IF ( AtolGas <= ZERO .OR. AtolAqua<=ZERO .OR. AtoLTemp<=ZERO ) THEN
        WRITE(*,*) '  ATols must be positive!'
        STOP
      END IF

      ! Test if maximum stepsize is not to small/big
      IF ( maxStp <= ZERO ) THEN
        maxStp = tEnd - tBegin
      ELSE IF ( maxStp > tEnd-tBegin ) THEN
        WRITE(*,*) '  Maximum stepsize = ',maxStp, ' to high!'
        STOP
      END IF
      IF ( minStp <= 1.e-50_dp ) THEN
        WRITE(*,*) '  Minimums stepsize = ',minStp, ' to low!'
        STOP
      ELSE IF ( minStp > maxStp ) THEN
        WRITE(*,*) '  Minimums stepsize = ', minStp, ' > ', maxStp
        STOP
      END IF


!-----------------------------------------------------------------
!---  Output of Data
!-----------------------------------------------------------------
!
!--- Set Default Values for OUTPUT Namelist
      StpNetcdf     = -1.0_dp      ! Time step for Netcdf output      [in sec]
      StpFlux       = -1.0_dp
      StpConc       = -1.0_dp
      MatrixPrint   = .FALSE.
      DropletClassPrint = .FALSE.
      NetCdfPrint   = .TRUE.
      FluxDataPrint = .FALSE.
      ConcDataPrint = .FALSE.
!
!--- Read OUTPUT namelist
      READ(RunUnit,OUTPUT,IOSTAT=io_stat,IOMSG=io_msg)
      CALL ErrorCheck(io_stat,io_msg,'reading OUTPUT list')

      NetCDFFile = ADJUSTL(NetCDFFile)
      IF ( TRIM(NetCdfFile) == '' ) NetCdfPrint = .FALSE.   ! no output if no filename is declared

!-----------------------------------------------------------------
!---  ISSA reduction overrides (optional, sentinel -1 = ISSA defaults)
!-----------------------------------------------------------------
      IssaEps_Red    = -1.0_dp
      IssaRed_TStart = -1.0_dp
      IssaRed_TEnd   = -1.0_dp
      IssaNScreenWindows = 0
      IssaPairMean = 0
      IssaSlideLen = 0
      IssaSinkClosure = 0
      IssaNetReversible = 0
      IssaPoolValuation = 0
      IssaImplicitHp = 0
      IssaCycleOwnSpecies = 0
      IssaDrgep = 0
      IssaDrgepLimit = 1.0e-3_dp
      IssaDrgepStride = 12
      IssaDrgepNReac = 0
      READ(RunUnit,ISSA_RED,IOSTAT=io_stat,IOMSG=io_msg)
      ! io_stat < 0 = end-of-file or namelist not present: optional, ignore.
      ! io_stat > 0 = real parse error.
      IF ( io_stat > 0 ) THEN
        WRITE(*,*) '   ERROR while reading ISSA_RED list  ::  ',io_stat,'  '//TRIM(io_msg)
        STOP
      END IF

      ! When ReduceOnly, redirect LABEL so InitReduction reads the prior full run's flux files.
      IF ( ReduceOnly ) THEN
        IF ( TRIM(FluxLabel) == '' ) THEN
          WRITE(*,*) '  ReduceOnly=.T. but FluxLabel is empty (need LABEL of prior full run)'
          STOP
        END IF
        LABEL = ADJUSTL(FluxLabel)
      END IF
   END SUBROUTINE InitRun

  SUBROUTINE ErrorCheck(io_stat,io_msg,cause)
    INTEGER      :: io_stat
    CHARACTER(*) :: io_msg, cause
    IF ( io_stat>0 ) THEN
      WRITE(*,*) '   ERROR while '//cause//'  ::  ',io_stat,'  '//TRIM(io_msg)
      STOP
    END IF
  END SUBROUTINE ErrorCheck

  SUBROUTINE FileNameCheck(Name,miss)
    CHARACTER(*) :: Name
    CHARACTER(*) :: miss
    LOGICAL      :: ex

    INQUIRE(FILE=TRIM(Name), EXIST=ex)
    
    IF ( TRIM(Name) == '' .OR. .NOT.ex ) THEN
      WRITE(*,*); WRITE(*,*)
      WRITE(*,'(10X,A)') 'ERROR    Missing:  '//TRIM(miss)
      WRITE(*,'(10X,A)') '         FileName: '//TRIM(Name)
      WRITE(*,*); WRITE(*,*)
      STOP
    ELSE
      Name = ADJUSTL(Name)
    END IF
  END SUBROUTINE FileNameCheck

  SUBROUTINE Lower_Case(word)
    CHARACTER(*) :: word
    INTEGER :: i, j
    DO i = 1, LEN_TRIM(word)
      j = IACHAR(word(i:i))
      IF ( j >= IACHAR('A') .AND. j <= IACHAR('Z') ) word(i:i) = ACHAR(j + 32)
    END DO
  END SUBROUTINE Lower_Case

END MODULE InitRoutines_Mod

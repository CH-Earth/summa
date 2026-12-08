! SUMMA - Structure for Unifying Multiple Modeling Alternatives
! Copyright (C) 2014-2020 NCAR/RAL; University of Saskatchewan; University of Washington
!
! This file is part of SUMMA
!
! For more information see: http://www.ral.ucar.edu/projects/summa
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

module summa_restart
! read restart data and reset the model state

! access missing values
USE globalData,only:integerMissing   ! missing integer
USE globalData,only:realMissing      ! missing real number

! named variables
USE var_lookup,only:iLookPROG                               ! look-up values for local column model prognostic (state) variables
USE var_lookup,only:iLookDIAG                               ! look-up values for local column model diagnostic variables
USE var_lookup,only:iLookFLUX                               ! look-up values for local column model fluxes
USE var_lookup,only:iLookINDEX                              ! look-up values for model indices
USE var_lookup,only:iLookBVAR                               ! look-up values for basin-average model variables
USE var_lookup,only:iLookDECISIONS                          ! look-up values for model decisions

! safety: set private unless specified otherwise
implicit none
private
public::summa_readRestart
contains

 ! read restart data and reset the model state
 subroutine summa_readRestart(summa1_struc, err, message)
 ! ---------------------------------------------------------------------------------------
 ! * desired modules
 ! ---------------------------------------------------------------------------------------
 ! data types
 USE nr_type                                                ! variable types, etc.
 USE summa_type, only:summa1_type_dec                        ! master summa data type
 ! functions and subroutines
 USE time_utils_module,only:elapsedSec                       ! calculate the elapsed time
 USE read_icond_module,only:read_icond                       ! module to read initial conditions
 USE check_icond_module,only:check_icond                     ! module to check initial conditions
 USE var_derive_module,only:calcHeight                       ! module to calculate height at layer interfaces and layer mid-point
 USE var_derive_module,only:v_shortcut                       ! module to calculate "short-cut" variables
 USE var_derive_module,only:rootDensty                       ! module to calculate the vertical distribution of roots
 USE var_derive_module,only:satHydCond                       ! module to calculate the saturated hydraulic conductivity in each soil layer
 ! global data structures
 USE globalData,only:gru_struc                               ! gru-hru mapping structures
 USE globalData,only:data_step                               ! length of the data step (s)
 USE globalData,only:model_decisions                         ! model decision structure
 USE globalData,only:iulog                                   ! i/o unit for logging messages
 USE globalData,only:isPrint                                 ! flag to enable informational screen/log output
 ! file paths
 USE summaFileManager,only:initcond_file                     ! path to the initial conditions file
 ! timing variables
 USE globalData,only:startRestart,endRestart                 ! date/time for the start and end of reading model restart files
 USE globalData,only:elapsedRestart                          ! elapsed time to read model restart files
 ! model decisions
 USE mDecisions_module,only:&                                ! look-up values for the choice of method for the spatial representation of groundwater
   localColumn,    & ! separate groundwater representation in each local soil column
   singleBasin       ! single groundwater store over the entire basin
 ! look-up values for the choice of variable in energy equations (BE residual or IDA state variable)
 USE mDecisions_module,only:&
   closedForm,     & ! use temperature with closed form heat capacity
   enthalpyForm,   & ! use enthalpy with soil temperature-enthalpy lookup tables
   enthalpyFormAN    ! use enthalpy with soil temperature-enthalpy analytical solution
 ! look-up values for the choice of full or empty aquifer at start
 USE mDecisions_module,only:&
   fullStart,      & ! start with full aquifer
   emptyStart        ! start with empty aquifer
 ! ---------------------------------------------------------------------------------------
 ! * variables
 ! ---------------------------------------------------------------------------------------
 implicit none
 ! dummy variables
 type(summa1_type_dec),intent(inout)   :: summa1_struc       ! master summa data structure
 integer(i4b),intent(out)              :: err                ! error code
 character(*),intent(out)              :: message            ! error message
 ! local variables
 character(LEN=256)                    :: cmessage           ! error message of downwind routine
 character(LEN=256)                    :: restartFile        ! restart file name
 integer(i4b)                          :: iGRU,iHRU,iDOM     ! looping variables
 real(rkind),parameter                 :: enthTol=1.e-4_rkind ! round-off allowed in a restored enthalpy component (J m-3)
 logical(lgt)                          :: checkEnthalpy      ! flag if checking enthalpy for consistency
 logical(lgt)                          :: no_dom_vars        ! flag that domain variables are not in initial conditions
 logical(lgt)                          :: no_ice_vars        ! flag that glacier ice variables are not in initial conditions
 logical(lgt)                          :: no_ablfrac         ! flag that glacier ablation fraction variable is not in initial conditions
 logical(lgt)                          :: no_icond_enth      ! flag that enthalpy not in initial conditions
 logical(lgt)                          :: use_lookup         ! flag to use the lookup table for soil enthalpy, otherwise use analytical solution
 logical(lgt)                          :: aq_started         ! flag that the aquifer in the initial conditions has already been started
 logical(lgt)                          :: emptyAquifer       ! flag to empty the aquifer at the start of the run
 real(rkind)                           :: aquifer_start      ! initial aquifer storage
 ! ---------------------------------------------------------------------------------------
 ! associate to elements in the data structure
 summaVars: associate(& 
  ! model decisions
  ixNrgConserv         => model_decisions(iLookDECISIONS%nrgConserv)%iDecision   ,& !choice of variable in either energy backward Euler residual or IDA state variable
  spatial_gw           => model_decisions(iLookDECISIONS%spatial_gw)%iDecision   ,& !choice of method for the spatial representation of groundwater
  aquiferIni           => model_decisions(iLookDECISIONS%aquiferIni)%iDecision   ,& !choice of full or empty aquifer at start
  ! lookup table data structure
  lookupStruct         => summa1_struc%lookupStruct        , & ! x%gru(:)%hru(:)%dom(:)%z(:)%var(:)%lookup(:) -- lookup tables
  ! primary data structures (variable length vectors)
  indxStruct           => summa1_struc%indxStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model indices
  mparStruct           => summa1_struc%mparStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model parameters
  progStruct           => summa1_struc%progStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model prognostic (state) variables
  diagStruct           => summa1_struc%diagStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model diagnostic variables
  fluxStruct           => summa1_struc%fluxStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model fluxes
  attrStruct           => summa1_struc%attrStruct          , & ! x%gru(:)%hru(:)%var(:)%dat        -- model attributes
  ! basin-average structures
  bparStruct           => summa1_struc%bparStruct          , & ! x%gru(:)%var(:)                   -- basin-average parameters
  bvarStruct           => summa1_struc%bvarStruct          , & ! x%gru(:)%var(:)%dat               -- basin-average variables
  gridStruct           => summa1_struc%gridStruct          , & ! x%gru(:)%grid(:)%var(:)%dat2(:,:) -- basin grid parameters and variables
  ! miscellaneous variables
  dt_init              => summa1_struc%dt_init             , & ! used to initialize the length of the sub-step for each HRU
  nGRU_local           => summa1_struc%nGRU_local                  & ! number of grouped response units
 ) ! assignment to variables in the data structures
 
 ! ---------------------------------------------------------------------------------------
 ! initialize error control
 err=0; message='summa_readRestart/'

 ! identify the start of the writing
 call date_and_time(values=startRestart)

 ! *****************************************************************************
 ! *** read/check initial conditions
 ! *****************************************************************************

 ! define restart file path/name
 restartFile = initcond_file()

 ! read initial conditions
 call read_icond(restartFile,                   & ! intent(in):    name of initial conditions file
                 nGRU_local,                          & ! intent(in):    number of response units
                 mparStruct,                    & ! intent(in):    model parameters
                 progStruct,                    & ! intent(inout): model prognostic variables
                 bvarStruct,                    & ! intent(inout): model basin (GRU) variables
                 indxStruct,                    & ! intent(inout): model indices
                 gridStruct,                    & ! intent(inout): basin grid parameters and variables
                 no_dom_vars,                   & ! intent(out):   flag that domain variables are not in initial conditions
                 no_ice_vars,                   & ! intent(out):   flag that glacier ice variables are not in initial conditions
                 no_ablfrac,                    & ! intent(out):   flag that glacier ablation fraction variable is not in initial conditions
                 no_icond_enth,                 & ! intent(out):   flag that enthalpy not in initial conditions
                 aq_started,                    & ! intent(out):   flag that the aquifer in the initial conditions has already been started
                 err,cmessage)                    ! intent(out):   error control
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

! check initial conditions
 checkEnthalpy = .false.
 use_lookup    = .false.
 if(ixNrgConserv/=closedForm) checkEnthalpy = .true. ! check enthalpy either for mixed form energy equation or enthalpy state variable
 if(ixNrgConserv==enthalpyForm) use_lookup  = .true. ! use lookup tables for soil temperature-enthalpy instead of analytical solution
 call check_icond(nGRU_local,                         & ! intent(in):    number of response units
                  bvarStruct,                   & ! intent(inout): model basin (GRU) variables
                  progStruct,                   & ! intent(inout): model prognostic variables
                  diagStruct,                   & ! intent(inout): model diagnostic variables
                  mparStruct,                   & ! intent(in):    model parameters
                  indxStruct,                   & ! intent(in):    layer indexes
                  lookupStruct,                 & ! intent(in):    lookup tables
                  attrStruct,                   & ! intent(in):    model attributes
                  checkEnthalpy,                & ! intent(in):    flag if need to start with consistent enthalpy
                  no_dom_vars,                  & ! intent(in):    flag that domain variables are not in initial conditions
                  no_ice_vars,                  & ! intent(in):    flag that glacier ice variables are not in initial conditions
                  no_ablfrac,                   & ! intent(out):   flag that glacier ablation fraction variable is not in initial conditions
                  no_icond_enth,                & ! intent(in):    flag that enthalpy not in initial conditions
                  use_lookup,                   & ! intent(in):    flag to use the lookup table for soil enthalpy
                  aq_started,                   & ! intent(in):    flag that the initial conditions were written by SUMMA
                  err,cmessage)                   ! intent(out):   error control
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! *****************************************************************************
 ! *** select the initial aquifer fill level
 ! *****************************************************************************

 ! emptyStart empties the aquifer on a cold start only: a restart file written by SUMMA carries its own aquifer state
 select case(aquiferIni)
  case(fullStart)
   emptyAquifer = .false.
  case(emptyStart)
   emptyAquifer = .not.aq_started
   if(aq_started .and. isPrint) write(iulog,*) 'WARNING: aquiferIni=emptyStart on a restart written by SUMMA ... keeping the aquifer in the initial conditions file'
  case default
   message=trim(message)//'unable to identify decision for initial aquifer storage'
   err=20; return
 end select  ! aquifer option

 ! fill level used where the aquifer is not read from the initial conditions file
 if(emptyAquifer)then
  aquifer_start = 0._rkind ! empty aquifer, leading to a quicker equilibrium when comparing model method outputs
 else
  aquifer_start = 1._rkind ! full aquifer, since easier to spin up by draining than by filling
 endif

 ! loop through GRUs
 do iGRU=1,nGRU_local

  ! *****************************************************************************
  ! *** compute ancillary variables
  ! *****************************************************************************

  ! loop through HRUs
  do iHRU=1,gru_struc(iGRU)%hruCount
   ! loop through domains
   do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount

    ! re-calculate height of each layer
    call calcHeight(indxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! layer type
                    progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! model prognostic (state) variables for a local HRU
                    err,cmessage)                                 ! error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

    if (indxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookINDEX%nSoil)%dat(1)>0)then
      ! calculate vertical distribution of root density
      call rootDensty(mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! vector of model parameters
                      indxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model indices
                      progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model prognostic (state) variables
                      diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model diagnostic variables
                      err,cmessage)                                 ! error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

      ! calculate saturated hydraulic conductivity in each soil layer
      call satHydCond(mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! vector of model parameters
                      indxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model indices
                      progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model prognostic (state) variables
                      fluxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model fluxes
                      err,cmessage)                                 ! error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

      ! calculate "short-cut" variable of van Genuchten parameter
      call v_shortcut(mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! vector of model parameters
                      diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   & ! data structure of model diagnostic variables
                      err,cmessage)                                 ! error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
    endif

    ! restore end-of-step values to the last bit; an enthalpy that disagrees with the rebuilt one is stale, from an edited file
    associate(enthLast => progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%mLayerEnthTempLast)%dat, &
              enthTemp => diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookDIAG%mLayerEnthTemp)%dat)
      where(enthLast /= realMissing .and. (enthTemp == realMissing .or. abs(enthLast - enthTemp) < enthTol)) enthTemp = enthLast
    end associate
    if(progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarCanopyAirVPlast)%dat(1) > 0._rkind) &
      diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookDIAG%scalarVP_CanopyAir)%dat(1) = progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarCanopyAirVPlast)%dat(1)

    ! the melt pond and sub-step length are computed before use, so are not restart variables
    progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%dt_init)%dat(1) = data_step
    progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarSfcMeltPond)%dat(1) = 0._rkind

    ! initialize canopy drip
    ! NOTE: canopy drip from the previous time step is used to compute throughfall for the current time step
    fluxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookFLUX%scalarCanopyLiqDrainage)%dat(1) = 0._rkind  ! not used

   end do  ! end looping through domains
  end do  ! end looping through HRUs

  ! *****************************************************************************
  ! *** initialize aquifer storage
  ! *****************************************************************************

  ! There are two options for groundwater:
  !  (1) where groundwater is included in the local column (i.e., the HRUs); and
  !  (2) where groundwater is included for the single basin (i.e., the GRUS, where multiple HRUS drain into a GRU).
  ! For water balance calculations it is important to ensure that the local aquifer storage is zero if groundwater is treated as a basin-average state variable (singleBasin);
  !  and ensure that basin-average aquifer storage is zero when groundwater is included in the local columns (localColumn).
  ! NOTE: basin-average aquifer storage is not read from the initial conditions file, so singleBasin always starts at the aquiferIni fill level

  ! select groundwater option
  select case(spatial_gw)

   ! the basin-average aquifer storage is not used if the groundwater is included in the local column
   case(localColumn)
    bvarStruct%gru(iGRU)%var(iLookBVAR%basin__AquiferStorage)%dat(1) = 0._rkind ! set to zero to be clear that there is no basin-average aquifer storage in this configuration
    do iHRU=1,gru_struc(iGRU)%hruCount
     do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount
      if(emptyAquifer) progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarAquiferStorage)%dat(1) = 0._rkind ! otherwise keep the initial conditions value
     end do
    end do

   ! the local column aquifer storage is not used if the groundwater is basin-average
   ! (i.e., where multiple HRUs drain to a basin-average aquifer)
   case(singleBasin)
    bvarStruct%gru(iGRU)%var(iLookBVAR%basin__AquiferStorage)%dat(1) = aquifer_start
    do iHRU=1,gru_struc(iGRU)%hruCount
     do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount
      progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarAquiferStorage)%dat(1) = 0._rkind  ! set to zero to be clear that there is no local aquifer storage in this configuration
     enddo
    end do

   ! error check
   case default
    message=trim(message)//'unable to identify decision for regional representation of groundwater'
    err=20; return

  end select  ! groundwater option

  ! *****************************************************************************
  ! *** initialize time step
  ! *****************************************************************************

  ! initialize time step length for each HRU
  do iHRU=1,gru_struc(iGRU)%hruCount
   do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount
    dt_init%gru(iGRU)%hru(iHRU)%dom(iDOM) = progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%dt_init)%dat(1) ! seconds
   end do
  end do

 end do  ! end looping through GRUs

 ! *****************************************************************************
 ! *** finalize
 ! *****************************************************************************

 ! identify the end of the writing
 call date_and_time(values=endRestart)

 ! aggregate the elapsed time for model writing
 elapsedRestart = elapsedSec(startRestart, endRestart)

 ! end associate statements
 end associate summaVars

 end subroutine summa_readRestart
end module summa_restart





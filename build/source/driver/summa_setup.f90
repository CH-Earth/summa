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
module summa_setup
! initializes parameter data structures (e.g. vegetation and soil parameters).

! access missing values
USE globalData,only:integerMissing      ! missing integer
USE globalData,only:realMissing         ! missing real number

! global data to print data to screen (runtime, can be switched on/off based on context)
USE globalData, only: isPrint           ! flag to enable informational screen/log output
USE globalData, only: iulog             ! I/O unit for logging messages
USE build_options,only:ngen_forcing_active ! flag for forcing supplied by the NextGen framework

! access constants
USE globalData,only:data_step           ! length of the data step (s) in forcing data

! named variables
USE var_lookup,only:iLookATTR           ! look-up values for local attributes
USE var_lookup,only:iLookTYPE           ! look-up values for classification of veg, soils etc.
USE var_lookup,only:iLookPARAM          ! look-up values for local column model parameters
USE var_lookup,only:iLookINDEX          ! look-up values for local column model indices
USE var_lookup,only:iLookLOOKUP         ! look-up values for local column lookup tables
USE var_lookup,only:iLookID             ! look-up values for local column model ids
USE var_lookup,only:iLookBVAR           ! look-up values for basin-average model variables
USE var_lookup,only:iLookDECISIONS      ! look-up values for model decisions
USE globalData,only:urbanVegCategory    ! vegetation category for urban areas

! access domain types
USE globalData,only:upland             ! horizontal domain type for upland areas
USE globalData,only:glacCln1           ! first horizontal domain type for glacier clean areas
USE globalData,only:glacCln2           ! second horizontal domain type for glacier clean areas
USE globalData,only:glacDbr            ! horizontal domain type for glacier debris areas
USE globalData,only:wetland            ! horizontal domain type for wetland areas

! metadata structures
USE globalData,only:mpar_meta,bpar_meta ! parameter metadata structures

! look-up values for the choice of variable in energy equations (BE residual or IDA state variable)
USE mDecisions_module,only:&
  closedForm,    &                      ! use temperature with closed form heat capacity
  enthalpyForm,  &                      ! use enthalpy with soil temperature-enthalpy lookup tables
  enthalpyFormAN                        ! use enthalpy with soil temperature-enthalpy analytical solution

! named variables to define LAI decisions
USE mDecisions_module,only:&
 monthlyTable,&                         ! LAI/SAI taken directly from a monthly table for different vegetation classes
 specified                              ! LAI/SAI computed from green vegetation fraction and winterSAI and summerLAI parameters

! safety: set private unless specified otherwise
implicit none
private
public::summa_paramSetup
contains

! ------------------------------------------------------------------------------------------------
! summa_paramSetup: set up model parameters
!
! Runs the three parameter stages in order: initialize the parameter structures, read the trial
! parameter file and apply any user-supplied overrides, then update everything that depends on the
! resulting parameter values.
! ------------------------------------------------------------------------------------------------
subroutine summa_paramSetup(summa1_struc,param_name,param_value,calibration,err,message)
 USE nr_type                                                        ! variable types, etc.
 USE summa_type, only:summa1_type_dec                               ! master summa data type
 USE time_utils_module,only:elapsedSec                              ! calculate the elapsed time
 USE read_trial_parameters_module, only: read_trial_parameters      ! read trial model parameter sets
 USE parameter_overrides_module, only: apply_parameter_overrides    ! apply user-specified trial parameters
 USE parameter_overrides_module, only: apply_remainder_override     ! set a remainder parameter from its overridden sources
 USE summa_parameter_fields,only:summa_calibration_adapter          ! SUMMA-specific calibration adapter type
 USE summa_parameter_fields,only:apply_summa_calibration_adapter    ! apply calibrated physical parameter fields
 USE globalData,only:startSetup,endSetup                            ! date/time for the start and end of the parameter setup
 USE globalData,only:elapsedSetup                                   ! elapsed time for the parameter setup
 implicit none
 ! dummy variables
 type(summa1_type_dec)                    , intent(inout) :: summa1_struc       ! master summa data structure
 character(*)                             , intent(in)    :: param_name(:)      ! parameter names supplied by the caller
 real(rkind)                              , intent(in)    :: param_value(:)     ! parameter values supplied by the caller
 type(summa_calibration_adapter), optional, intent(inout) :: calibration        ! field-based calibration adapter
 integer(i4b)                             , intent(out)   :: err                ! error code
 character(*)                             , intent(out)   :: message            ! error message
 ! local variables
 character(len=256)                                       :: cmessage           ! error message of downwind routine
 integer(i4b)                                             :: iRem,iPar          ! remainder dependency and override indices
 ! ---------------------------------------------------------------------------------------
 summaVars: associate(&
  idStruct           => summa1_struc%idStruct            , & ! x%gru(:)%hru(:)%var(:)            -- GRU/HRU identifiers for the local domain
  mparStruct         => summa1_struc%mparStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model parameters
  bparStruct         => summa1_struc%bparStruct          , & ! x%gru(:)%var(:)                   -- basin-average parameters
  nGRU_local         => summa1_struc%nGRU_local          , & ! number of GRUs assigned to this rank
  nHRU_local         => summa1_struc%nHRU_local          , & ! number of HRUs assigned to this rank
  nDOM               => summa1_struc%nDOM                  & ! number of domains from the initial conditions file
 ) ! assignment to variables in the data structures
 ! ---------------------------------------------------------------------------------------
 err = 0
 message = 'summa_paramSetup/'

 ! initialize the start of the initialization
 call date_and_time(values=startSetup)

 ! check parameter dimensions
 if(size(param_name)/=size(param_value))then
  message=trim(message)//'parameter name and value vectors have different sizes'
  err=1; return
 endif

 ! caller-supplied parameters take precedence over CLI supplied parameters
 if(size(param_name)>0)then
   summa1_struc%config%param_name  = param_name
   summa1_struc%config%param_value = param_value
 endif

 ! initialize model parameters and static HRU attributes
 call summa_paramInit(summa1_struc, err, cmessage)
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! read trial model parameter values for each HRU, and populate initial data structures
 call read_trial_parameters(nGRU_local,nHRU_local,nDOM,idStruct,   &
                            mparStruct,bparStruct,                 &
                            summa1_struc%config%trial_param_names, &
                            err,cmessage)
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! overwrite parameters with user-specified parameter values
 if(allocated(summa1_struc%config%param_name))then
   call apply_parameter_overrides(nGRU_local,                         &
                                  summa1_struc%config%param_name,     &
                                  summa1_struc%config%param_value,    &
                                  mparStruct, bparStruct,             &
                                  err, cmessage)
   if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
   ! a remainder in the configuration follows its overridden sources, as a calibration trial sets it
   if(.not.present(calibration) .and. allocated(summa1_struc%config%calib%remainder))then
     do iRem=1,size(summa1_struc%config%calib%remainder)
       associate(rem=>summa1_struc%config%calib%remainder(iRem))
         if(.not.any([(any(rem%sources==summa1_struc%config%param_name(iPar)), iPar=1,size(summa1_struc%config%param_name))])) cycle
         call apply_remainder_override(nGRU_local,rem%parameter,rem%sources,rem%total,mparStruct,err,cmessage)
       end associate
       if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
     enddo
   endif
 endif

 ! Apply calibrated physical parameter fields after reading the trial parameter file
 ! and applying any user-specified overrides, but before updating dependent quantities.
 if(present(calibration))then
   call apply_summa_calibration_adapter(calibration,mparStruct,bparStruct,err,cmessage)
   if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
 endif

 ! Validate the final parameter fields and update parameter-dependent model quantities.
 call summa_paramUpdate(summa1_struc, err, cmessage)
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! aggregate the elapsed time for the initialization
 call date_and_time(values=endSetup)
 elapsedSetup = elapsedSec(startSetup, endSetup)

 end associate summaVars

 end subroutine summa_paramSetup

! ------------------------------------------------------------------------------------------------
! summa_paramInit: initialize parameter data structures (vegetation and soil parameters, attributes)
! ------------------------------------------------------------------------------------------------
subroutine summa_paramInit(summa1_struc, err, message)
 USE nr_type                                                 ! variable types, etc.
 USE summa_type, only:summa1_type_dec                        ! master summa data type
 USE read_attrb_module,only:read_attrb                       ! read local attributes
 USE module_sf_noahmplsm,only:read_mp_veg_parameters         ! read NOAH vegetation tables
 USE read_parameter_defaults_module, only: read_parameter_defaults       ! read initial model parameter values
 USE parameter_table_defaults_module, only: set_parameter_table_defaults ! overwrite default parameter values with info from the Noah tables
 USE globalData,only:gru_struc                               ! gru-hru mapping structures
 USE globalData,only:localParFallback                        ! local column default parameters
 USE globalData,only:basinParFallback                        ! basin-average default parameters
 USE globalData,only:model_decisions                         ! model decision structure
 USE globalData,only:greenVegFrac_monthly                    ! fraction of green vegetation in each month (0-1)
 USE summaFileManager,only:SETTINGS_PATH                     ! define path to settings files
 USE summaFileManager,only:LOCAL_ATTRIBUTES                  ! name of model attributes files
 USE summaFileManager,only:LOCALPARAM_INFO,BASINPARAM_INFO   ! files defining the default values and constraints for model parameters
 USE summaFileManager,only:GENPARM,VEGPARM,SOILPARM,MPTABLE  ! files defining the noah tables
 USE globalData, only: soilLateralFlow
 USE NOAHMP_ROUTINES, only: REDPRM
 implicit none
 ! dummy variables
 type(summa1_type_dec),intent(inout)   :: summa1_struc       ! master summa data structure
 integer(i4b),intent(out)              :: err                ! error code
 character(*),intent(out)              :: message            ! error message
 ! local variables
 character(len=256)                    :: cmessage           ! error message of downwind routine
 character(len=256)                    :: attrFile           ! attributes file name
 integer(i4b)                          :: iGRU,iHRU,iDOM     ! looping variables
 integer(i4b)                          :: iVar               ! looping variables
 real(rkind)                           :: absEnergyFac       ! multiplier for absolute value of energy state variable
 ! ---------------------------------------------------------------------------------------
 summaVars: associate(&
  attrStruct           => summa1_struc%attrStruct          , & ! x%gru(:)%hru(:)%var(:)     -- local attributes for each HRU
  typeStruct           => summa1_struc%typeStruct          , & ! x%gru(:)%hru(:)%var(:)     -- local classification of soil veg etc. for each HRU
  idStruct             => summa1_struc%idStruct            , & ! x%gru(:)%hru(:)%var(:)     -- model ids
  mparStruct           => summa1_struc%mparStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model parameters
  dparStruct           => summa1_struc%dparStruct          , & ! x%gru(:)%hru(:)%var(:)            -- default model parameters
  bparStruct           => summa1_struc%bparStruct          , & ! x%gru(:)%var(:)                   -- basin-average parameters
  gridStruct           => summa1_struc%gridStruct          , & ! x%gru(:)%grid(:)%var(:)%dat2(:,:) -- basin grid parameters and variables
  nGRU_local           => summa1_struc%nGRU_local            & ! number of GRUs assigned to this rank
 ) ! assignment to variables in the data structures
 ! ---------------------------------------------------------------------------------------
 err=0; message='summa_paramInit/'

 ! *****************************************************************************
 ! *** read local attributes for each HRU
 ! *****************************************************************************

 ! define the local attributes file
 attrFile = trim(SETTINGS_PATH)//trim(LOCAL_ATTRIBUTES)

 ! read local attributes for each HRU
 call read_attrb(trim(attrFile),nGRU_local,attrStruct,typeStruct,idStruct,gridStruct,err,cmessage)
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! *****************************************************************************
 ! *** read default model parameters
 ! *****************************************************************************

 ! read default values and constraints for model parameters (local column)
 select case(model_decisions(iLookDECISIONS%nrgConserv)%iDecision)
   case (closedForm) ! ida temperature state variable
     absEnergyFac = 1.e2_rkind ! energy state variable is 2 orders of magnitude larger than mass state variable
   case (enthalpyForm, enthalpyFormAN) ! ida enthalpy state variable
     absEnergyFac = 1.e7_rkind ! energy state variable is 7 orders of magnitude larger than mass state variable
   case default; err=20; message=trim(message)//'unable to identify option for energy conservation'; return
 end select ! (option for energy conservation)
 call read_parameter_defaults(LOCALPARAM_INFO,.TRUE., absEnergyFac,mpar_meta,localParFallback,err,cmessage)
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! read default values and constraints for model parameters (basin-average)
 call read_parameter_defaults(BASINPARAM_INFO,.FALSE.,absEnergyFac, bpar_meta,basinParFallback,err,cmessage)
 if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

 ! *****************************************************************************
 ! *** read Noah vegetation and soil tables
 ! *****************************************************************************

 ! define monthly fraction of green vegetation
 greenVegFrac_monthly = (/0.01_rkind, 0.02_rkind, 0.03_rkind, 0.07_rkind, 0.50_rkind, 0.90_rkind, 0.95_rkind, 0.96_rkind, 0.65_rkind, 0.24_rkind, 0.11_rkind, 0.02_rkind/)

 ! read Noah soil and vegetation tables
 call soil_veg_gen_parm(trim(SETTINGS_PATH)//trim(VEGPARM),                            & ! filename for vegetation table
                        trim(SETTINGS_PATH)//trim(SOILPARM),                           & ! filename for soils table
                        trim(SETTINGS_PATH)//trim(GENPARM),                            & ! filename for general table
                        trim(model_decisions(iLookDECISIONS%vegeParTbl)%cDecision),    & ! classification system used for vegetation
                        trim(model_decisions(iLookDECISIONS%soilCatTbl)%cDecision))      ! classification system used for soils

 ! read Noah-MP vegetation tables
 call read_mp_veg_parameters(trim(SETTINGS_PATH)//trim(MPTABLE),                       & ! filename for Noah-MP table
                             trim(model_decisions(iLookDECISIONS%vegeParTbl)%cDecision)) ! classification system used for vegetation

 ! define urban vegetation category
 select case(trim(model_decisions(iLookDECISIONS%vegeParTbl)%cDecision))
  case('USGS');                     urbanVegCategory =    1
  case('MODIFIED_IGBP_MODIS_NOAH'); urbanVegCategory =   13
  case('plumberCABLE');             urbanVegCategory = -999
  case('plumberCHTESSEL');          urbanVegCategory = -999
  case('plumberSUMMA');             urbanVegCategory = -999
  case default
   message=trim(message)//'unable to identify vegetation category'
   return
 end select

 ! set default model parameters
 do iGRU=1,nGRU_local
  do iHRU=1,gru_struc(iGRU)%hruCount
   ! set parameters to their default value
   dparStruct%gru(iGRU)%hru(iHRU)%var(:) = localParFallback(:)%default_val         ! x%hru(:)%var(:)

   ! overwrite default model parameters with information from the Noah-MP tables
   call set_parameter_table_defaults(typeStruct%gru(iGRU)%hru(iHRU)%var(iLookTYPE%vegTypeIndex),  &  ! vegetation category
                                     typeStruct%gru(iGRU)%hru(iHRU)%var(iLookTYPE%soilTypeIndex), &  ! soil category
                                     trim(model_decisions(iLookDECISIONS%soilCatTbl)%cDecision),  &  ! classification system used for soils
                                     dparStruct%gru(iGRU)%hru(iHRU)%var,                          &  ! default model parameters
                                     err,cmessage)                                                   ! error control
   if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

   ! Keep the table row used by this HRU after the next case reads its tables.
   associate(hru => typeStruct%gru(iGRU)%hru(iHRU))
     hru%soilLateralFlow = soilLateralFlow
     hru%data_step = summa1_struc%data_step
     ! SUMMA does not use NROOT from the Noah table. Allow any table rooting depth.
     call REDPRM(hru%var(iLookTYPE%vegTypeIndex), hru%var(iLookTYPE%soilTypeIndex), &
                 hru%var(iLookTYPE%slopeTypeIndex), 10000_i4b, urbanVegCategory, hru%noahmp)
   end associate

   ! copy over to the parameter structure
   do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount

    ! NOTE: constant for the dat(:) dimension (normally depth)
    do iVar=1,size(localParFallback)
     mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iVar)%dat(:) = dparStruct%gru(iGRU)%hru(iHRU)%var(iVar)
    end do  ! looping through variables
 
   end do  ! looping through domains
  end do  ! looping through HRUs

  ! set default for basin-average parameters
  bparStruct%gru(iGRU)%var(:) = basinParFallback(:)%default_val

 end do  ! looping through GRUs

 end associate summaVars

 end subroutine summa_paramInit

! ------------------------------------------------------------------------------------------------
! summa_paramUpdate: update quantities that depend on the current parameter values
!
! Call this whenever model parameters change, before the dependent quantities are used.
! ------------------------------------------------------------------------------------------------
subroutine summa_paramUpdate(summa1_struc, err, message)
 USE nr_type                                                 ! variable types, etc.
 USE summa_type, only:summa1_type_dec                        ! master summa data type
 USE paramCheck_module,only:paramCheck                       ! module to check consistency of model parameters
 USE convertEnthalpyTemp_module,only:T2H_lookup_snWat        ! look-up table for the snow temperature-enthalpy conversion
 USE convertEnthalpyTemp_module,only:T2H_lookup_reset        ! free the snow/ice look-up tables built from previous parameter values
 USE convertEnthalpyTemp_module,only:T2L_lookup_soil         ! look-up table for the soil temperature-enthalpy conversion
 USE var_derive_module,only:fracFuture                       ! fraction of runoff in future time steps (time delay histogram)
 USE globalData,only:gru_struc                               ! gru-hru mapping structures
 USE globalData,only:model_decisions                         ! model decision structure
 implicit none
 ! dummy variables
 type(summa1_type_dec),intent(inout)   :: summa1_struc       ! master summa data structure
 integer(i4b),intent(out)              :: err                ! error code
 character(*),intent(out)              :: message            ! error message
 ! local variables
 character(len=256)                    :: cmessage           ! error message of downwind routine
 integer(i4b)                          :: jHRU,kHRU          ! HRU indices
 integer(i4b)                          :: iGRU,iHRU,iDOM     ! looping variables
 logical                               :: needLookup_soil    ! logical to decide if computing soil enthalpy lookup tables
 ! ---------------------------------------------------------------------------------------
 summaVars: associate(&
  attrStruct           => summa1_struc%attrStruct          , & ! x%gru(:)%hru(:)%var(:)     -- local attributes for each HRU
  typeStruct           => summa1_struc%typeStruct          , & ! x%gru(:)%hru(:)%var(:)     -- local classification of soil veg etc. for each HRU
  idStruct             => summa1_struc%idStruct            , & ! x%gru(:)%hru(:)%var(:)     -- model ids
  mparStruct           => summa1_struc%mparStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model parameters
  bparStruct           => summa1_struc%bparStruct          , & ! x%gru(:)%var(:)                   -- basin-average parameters
  bvarStruct           => summa1_struc%bvarStruct          , & ! x%gru(:)%var(:)%dat               -- basin-average variables
  lookupStruct         => summa1_struc%lookupStruct        , & ! x%gru(:)%hru(:)%dom(:)%z(:)%var(:)%lookup -- lookup-tables
  upArea               => summa1_struc%upArea              , & ! area upslope of each HRU
  nGRU_local           => summa1_struc%nGRU_local            & ! number of GRUs assigned to this rank
 ) ! assignment to variables in the data structures
 ! ---------------------------------------------------------------------------------------
 err=0; message='summa_paramUpdate/'

 ! free the snow/ice look-up tables built from previous parameter values (every HRU is re-pointed below)
#if !defined(NGEN_FORCING_ACTIVE) || !defined(NGEN_OUTPUT_ACTIVE)
 call T2H_lookup_reset()
#endif

 ! *****************************************************************************
 ! *** compute derived model variables for the basin as a whole
 ! *****************************************************************************
 ! loop through GRUs
 do iGRU=1,nGRU_local

  ! calculate the fraction of runoff in future time steps
  call fracFuture(bparStruct%gru(iGRU),        &  ! vector of basin-average model parameters
                  bvarStruct%gru(iGRU),        &  ! data structure of basin-average variables
                  err,cmessage)                   ! error control
  if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

  ! initialize glacier runoff in future time steps (will be overwritten by initial conditions file values if present)
  bvarStruct%gru(iGRU)%var(iLookBVAR%glacIceRunoffFuture)%dat  = 0._rkind
  bvarStruct%gru(iGRU)%var(iLookBVAR%glacSnowRunoffFuture)%dat = 0._rkind
  bvarStruct%gru(iGRU)%var(iLookBVAR%glacFirnRunoffFuture)%dat = 0._rkind

  ! initialize glacier geometry update day
  bvarStruct%gru(iGRU)%var(iLookBVAR%updateJulDay)%dat = realMissing ! will be overwritten by initial conditions file values if present
  bvarStruct%gru(iGRU)%var(iLookBVAR%updateJulDayNext)%dat = realMissing

  ! loop through local HRUs
  do iHRU=1,gru_struc(iGRU)%hruCount
   kHRU=0
   ! check the network topology (only expect there to be one downslope HRU)
   do jHRU=1,gru_struc(iGRU)%hruCount
    if(typeStruct%gru(iGRU)%hru(iHRU)%var(iLookTYPE%downHRUindex) == idStruct%gru(iGRU)%hru(jHRU)%var(iLookID%hruId))then
     if(kHRU==0)then  ! check there is a unique match
      kHRU=jHRU
     else
      message=trim(message)//'only expect there to be one downslope HRU'; return
     end if  ! (check there is a unique match)
    end if  ! (if identified a downslope HRU)
   end do
   do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount
    ! check that the parameters are consistent
    call paramCheck(mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),err,cmessage)
    if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! calculate a look-up table for the temperature-enthalpy conversion of snow (and glacier/lake ice) for future layer merging
    ! NOTE: H is the mixture enthalpy of snow liquid and ice
    !       the tables are shared by every HRU with the same snowfrz_scale
    call T2H_lookup_snWat(mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),     &   ! intent(in):    model parameters
                          lookupStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),   &   ! intent(inout): lookup table data structure
                          err,cmessage)                                     ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

    ! calculate a lookup table for the temperature-enthalpy conversion of soil 
    !   if need enthalpy for either energy backward Euler residual or IDA state variable and not using soil enthalpy hypergeometric function
    ! NOTE: L is the integral of soil Clapeyron equation liquid water matric potential from temperature
    !       multiply by Cp_liq*iden_water to get temperature component of enthalpy
    needLookup_soil = .false.
    if(model_decisions(iLookDECISIONS%nrgConserv)%iDecision == enthalpyForm .and. gru_struc(iGRU)%hruInfo(iHRU)%domInfo(iDOM)%nSoil > 0) needLookup_soil = .true. 
    if(needLookup_soil)then
      call T2L_lookup_soil(gru_struc(iGRU)%hruInfo(iHRU)%domInfo(iDOM)%nSoil, &   ! intent(in):    number of soil layers
                           mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),          &   ! intent(in):    parameter data structure
                           lookupStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),        &   ! intent(inout): lookup table data structure
                           err,cmessage)                                          ! intent(out):   error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif  
    endif
   enddo ! looping through domains

  end do ! HRU

  ! compute total area of the upstream HRUS that flow into each HRU
  do iHRU=1,gru_struc(iGRU)%hruCount
   upArea%gru(iGRU)%hru(iHRU) = 0._rkind
   do jHRU=1,gru_struc(iGRU)%hruCount
    ! check if jHRU flows into iHRU; assume no exchange between GRUs
    if(typeStruct%gru(iGRU)%hru(jHRU)%var(iLookTYPE%downHRUindex)==idStruct%gru(iGRU)%hru(iHRU)%var(iLookID%hruId))then
     upArea%gru(iGRU)%hru(iHRU) = upArea%gru(iGRU)%hru(iHRU) + attrStruct%gru(iGRU)%hru(jHRU)%var(iLookATTR%HRUarea)
    endif   ! (if jHRU is an upstream HRU)
   end do  ! jHRU
  end do  ! iHRU

  ! identify the total basin area for a GRU (m2)
  associate(totalArea => bvarStruct%gru(iGRU)%var(iLookBVAR%basin__totalArea)%dat(1) )
   totalArea = 0._rkind
   do iHRU=1,gru_struc(iGRU)%hruCount
    totalArea = totalArea + attrStruct%gru(iGRU)%hru(iHRU)%var(iLookATTR%HRUarea)
   end do
  end associate

 end do ! GRU

 end associate summaVars

 end subroutine summa_paramUpdate

 ! **************************************************************************************************
 ! private subroutine SOIL_VEG_GEN_PARM: Read soil, vegetation and other model parameters (from NOAH)
 ! **************************************************************************************************
 !-----------------------------------------------------------------
 SUBROUTINE SOIL_VEG_GEN_PARM(FILENAME_VEGTABLE, FILENAME_SOILTABLE, FILENAME_GENERAL, MMINLU, MMINSL)
 !-----------------------------------------------------------------
  use module_sf_noahlsm, only : shdtbl, nrotbl, rstbl, rgltbl, &
       &                        hstbl, snuptbl, maxalb, laimintbl, &
       &                        bb, drysmc, f11, maxsmc, laimaxtbl, &
       &                        emissmintbl, emissmaxtbl, albedomintbl, &
       &                        albedomaxtbl, wltsmc, qtz, refsmc, &
       &                        z0mintbl, z0maxtbl, &
       &                        satpsi, satdk, satdw, &
       &                        theta_res, theta_sat, vGn_alpha, vGn_n, k_soil, &  ! MPC add van Genutchen parameters
       &                        fxexp_data, lvcoef_data, &
       &                        lutype, maxalb, &
       &                        slope_data, frzk_data, bare, cmcmax_data, &
       &                        cfactr_data, csoil_data, czil_data, &
       &                        refkdt_data, natural, refdk_data, &
       &                        rsmax_data, salp_data, sbeta_data, &
       &                        zbot_data, smhigh_data, smlow_data, &
       &                        lucats, topt_data, slcats, slpcats, sltype
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: FILENAME_VEGTABLE, FILENAME_SOILTABLE, FILENAME_GENERAL
  CHARACTER(LEN=*), INTENT(IN) :: MMINLU, MMINSL
  integer :: LUMATCH, IINDEX, LC, NUM_SLOPE
  integer :: ierr
  INTEGER , PARAMETER :: OPEN_OK = 0
  character*128 :: mess , message

  !-----SPECIFY VEGETATION RELATED CHARACTERISTICS :
  !             ALBBCK: SFC albedo (in percentage)
  !                 Z0: Roughness length (m)
  !             SHDFAC: Green vegetation fraction (in percentage)
  !  Note: The ALBEDO, Z0, and SHDFAC values read from the following table
  !          ALBEDO, amd Z0 are specified in LAND-USE TABLE; and SHDFAC is
  !          the monthly green vegetation data
  !             CMXTBL: MAX CNPY Capacity (m)
  !             NROTBL: Rooting depth (layer)
  !              RSMIN: Mimimum stomatal resistance (s m-1)
  !              RSMAX: Max. stomatal resistance (s m-1)
  !                RGL: Parameters used in radiation stress function
  !                 HS: Parameter used in vapor pressure deficit functio
  !               TOPT: Optimum transpiration air temperature. (K)
  !             CMCMAX: Maximum canopy water capacity
  !             CFACTR: Parameter used in the canopy inteception calculati
  !               SNUP: Threshold snow depth (in water equivalent m) that
  !                     implies 100% snow cover
  !                LAI: Leaf area index (dimensionless)
  !             MAXALB: Upper bound on maximum albedo over deep snow
  !
  !-----READ IN VEGETATION PROPERTIES FROM VEGPARM.TBL
  !
  OPEN(19, FILE=trim(FILENAME_VEGTABLE),FORM='FORMATTED',STATUS='OLD',IOSTAT=ierr)
  IF(ierr .NE. OPEN_OK ) THEN
     WRITE(message,FMT='(A)') 'module_sf_noahlsm.F: soil_veg_gen_parm: failure opening VEGPARM.TBL'
     CALL wrf_error_fatal ( message )
  END IF
  LUMATCH=0
  FIND_LUTYPE : DO WHILE (LUMATCH == 0)
     READ (19,*,END=2002)
     READ (19,*,END=2002)LUTYPE
     READ (19,*)LUCATS,IINDEX
     IF(LUTYPE.EQ.MMINLU)THEN
        WRITE( mess , * ) 'LANDUSE TYPE = ' // TRIM ( LUTYPE ) // ' FOUND', LUCATS,' CATEGORIES'
        ! CALL wrf_message( mess )
        LUMATCH=1
     ELSE
        if (isPrint) call wrf_message ( "Skipping over LUTYPE = " // TRIM ( LUTYPE ) )
        DO LC = 1, LUCATS+12
           read(19,*)
        ENDDO
     ENDIF
  ENDDO FIND_LUTYPE
  ! prevent possible array overwrite, Bill Bovermann, IBM, May 6, 2008
  IF ( SIZE(SHDTBL)       < LUCATS .OR. &
       SIZE(NROTBL)       < LUCATS .OR. &
       SIZE(RSTBL)        < LUCATS .OR. &
       SIZE(RGLTBL)       < LUCATS .OR. &
       SIZE(HSTBL)        < LUCATS .OR. &
       SIZE(SNUPTBL)      < LUCATS .OR. &
       SIZE(MAXALB)       < LUCATS .OR. &
       SIZE(LAIMINTBL)    < LUCATS .OR. &
       SIZE(LAIMAXTBL)    < LUCATS .OR. &
       SIZE(Z0MINTBL)     < LUCATS .OR. &
       SIZE(Z0MAXTBL)     < LUCATS .OR. &
       SIZE(ALBEDOMINTBL) < LUCATS .OR. &
       SIZE(ALBEDOMAXTBL) < LUCATS .OR. &
       SIZE(EMISSMINTBL ) < LUCATS .OR. &
       SIZE(EMISSMAXTBL ) < LUCATS ) THEN
     CALL wrf_error_fatal('Table sizes too small for value of LUCATS in module_sf_noahdrv.F, expand NLUS and MVT parameters to size of vegetation table and recompile')
  ENDIF
  IF(LUTYPE.EQ.MMINLU)THEN
     DO LC=1,LUCATS
        READ (19,*)IINDEX,SHDTBL(LC),                        &
             NROTBL(LC),RSTBL(LC),RGLTBL(LC),HSTBL(LC), &
             SNUPTBL(LC),MAXALB(LC), LAIMINTBL(LC),     &
             LAIMAXTBL(LC),EMISSMINTBL(LC),             &
             EMISSMAXTBL(LC), ALBEDOMINTBL(LC),         &
             ALBEDOMAXTBL(LC), Z0MINTBL(LC), Z0MAXTBL(LC)
     ENDDO
     READ (19,*)
     READ (19,*)TOPT_DATA
     READ (19,*)
     READ (19,*)CMCMAX_DATA
     READ (19,*)
     READ (19,*)CFACTR_DATA
     READ (19,*)
     READ (19,*)RSMAX_DATA
     READ (19,*)
     READ (19,*)BARE
     READ (19,*)
     READ (19,*)NATURAL
  ENDIF
2002 CONTINUE
  CLOSE (19)
  IF (LUMATCH == 0) then
     CALL wrf_error_fatal ("Land Use Dataset '"//MMINLU//"' not found in VEGPARM.TBL.")
  ENDIF

!
!-----READ IN SOIL PROPERTIES FROM SOILPARM.TBL
!
  OPEN(19, FILE=trim(FILENAME_SOILTABLE),FORM='FORMATTED',STATUS='OLD',IOSTAT=ierr)
  IF(ierr .NE. OPEN_OK ) THEN
     WRITE(message,FMT='(A)') 'module_sf_noahlsm.F: soil_veg_gen_parm: failure opening SOILPARM.TBL'
     CALL wrf_error_fatal ( message )
  END IF
  WRITE(mess,*) 'INPUT SOIL TEXTURE CLASSIFICATION = ', TRIM ( MMINSL )
  ! CALL wrf_message( mess )
  LUMATCH=0

  ! MPC add a new soil table
  FIND_soilTYPE : DO WHILE (LUMATCH == 0)
   READ (19,*)
   READ (19,*,END=2003)SLTYPE
   READ (19,*)SLCATS,IINDEX
   IF(SLTYPE.EQ.MMINSL)THEN
     WRITE(mess, *) 'SOIL TEXTURE CLASSIFICATION = ', TRIM (SLTYPE), ' FOUND', SLCATS,' CATEGORIES'
     ! CALL wrf_message ( mess )
     LUMATCH=1
   ELSE
    if (isPrint) call wrf_message ( "Skipping over SLTYPE = " // TRIM ( SLTYPE ) )
    DO LC = 1, SLCATS
     read(19,*)
    ENDDO
   ENDIF
  ENDDO FIND_soilTYPE
  ! prevent possible array overwrite, Bill Bovermann, IBM, May 6, 2008
  IF ( SIZE(BB    ) < SLCATS .OR. &
       SIZE(DRYSMC) < SLCATS .OR. &
       SIZE(F11   ) < SLCATS .OR. &
       SIZE(MAXSMC) < SLCATS .OR. &
       SIZE(REFSMC) < SLCATS .OR. &
       SIZE(SATPSI) < SLCATS .OR. &
       SIZE(SATDK ) < SLCATS .OR. &
       SIZE(SATDW ) < SLCATS .OR. &
       SIZE(WLTSMC) < SLCATS .OR. &
       SIZE(QTZ   ) < SLCATS  ) THEN
     CALL wrf_error_fatal('Table sizes too small for value of SLCATS in module_sf_noahdrv.F')
  ENDIF

  ! MPC add new soil table
  select case(trim(SLTYPE))
   case('STAS','STAS-RUC')  ! original soil tables
     DO LC=1,SLCATS
        READ (19,*) IINDEX,BB(LC),DRYSMC(LC),F11(LC),MAXSMC(LC),&
             REFSMC(LC),SATPSI(LC),SATDK(LC), SATDW(LC),   &
             WLTSMC(LC), QTZ(LC)
     ENDDO
   case('ROSETTA')          ! new soil table
     DO LC=1,SLCATS
        READ (19,*) IINDEX,&
             ! new soil parameters (from Rosetta only)
             theta_res(LC), theta_sat(LC),        &
             vGn_alpha(LC), vGn_n(LC), k_soil(LC), &
             ! original soil parameters
             BB(LC),DRYSMC(LC),F11(LC),MAXSMC(LC),&
             REFSMC(LC),SATPSI(LC),SATDK(LC), SATDW(LC),   &
             WLTSMC(LC), QTZ(LC)
     ENDDO
   case default
     CALL wrf_message( 'SOIL TEXTURE IN INPUT FILE DOES NOT ' )
     CALL wrf_message( 'MATCH SOILPARM TABLE'                 )
     CALL wrf_error_fatal ( 'INCONSISTENT OR MISSING SOILPARM FILE' )
  end select
2003 CONTINUE
  CLOSE (19)
  IF(LUMATCH.EQ.0)THEN
     CALL wrf_message( 'SOIL TEXTURE IN INPUT FILE DOES NOT ' )
     CALL wrf_message( 'MATCH SOILPARM TABLE'                 )
     CALL wrf_error_fatal ( 'INCONSISTENT OR MISSING SOILPARM FILE' )
  ENDIF

!
!-----READ IN GENERAL PARAMETERS FROM GENPARM.TBL
!
  OPEN(19, FILE=trim(FILENAME_GENERAL),FORM='FORMATTED',STATUS='OLD',IOSTAT=ierr)
  IF(ierr .NE. OPEN_OK ) THEN
     WRITE(message,FMT='(A)') 'module_sf_noahlsm.F: soil_veg_gen_parm: failure opening GENPARM.TBL'
     CALL wrf_error_fatal ( message )
  END IF
  READ (19,*)
  READ (19,*)
  READ (19,*) NUM_SLOPE
  SLPCATS=NUM_SLOPE
! prevent possible array overwrite, Bill Bovermann, IBM, May 6, 2008
  IF ( SIZE(slope_data) < NUM_SLOPE ) THEN
     CALL wrf_error_fatal('NUM_SLOPE too large for slope_data array in module_sf_noahdrv')
  ENDIF
  DO LC=1,SLPCATS
     READ (19,*)SLOPE_DATA(LC)
  ENDDO
  READ (19,*)
  READ (19,*)SBETA_DATA
  READ (19,*)
  READ (19,*)FXEXP_DATA
  READ (19,*)
  READ (19,*)CSOIL_DATA
  READ (19,*)
  READ (19,*)SALP_DATA
  READ (19,*)
  READ (19,*)REFDK_DATA
  READ (19,*)
  READ (19,*)REFKDT_DATA
  READ (19,*)
  READ (19,*)FRZK_DATA
  READ (19,*)
  READ (19,*)ZBOT_DATA
  READ (19,*)
  READ (19,*)CZIL_DATA
  READ (19,*)
  READ (19,*)SMLOW_DATA
  READ (19,*)
  READ (19,*)SMHIGH_DATA
  READ (19,*)
  READ (19,*)LVCOEF_DATA
  CLOSE (19)

!-----------------------------------------------------------------
END SUBROUTINE SOIL_VEG_GEN_PARM
!-----------------------------------------------------------------

end module summa_setup

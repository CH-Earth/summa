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

module eval8summa_module

! data types
USE nr_type
USE scratch_module,only:sizeScratch  ! size the per-thread scratch arrays

! access missing values
USE globalData,only:integerMissing  ! missing integer
USE globalData,only:realMissing     ! missing real number
USE globalData,only:quadMissing     ! missing quadruple precision number

! named variables to describe the state variable type
USE globalData,only:iname_watLayer  ! named variable defining the total water state variable for layers
USE globalData,only:iname_watCanopy ! named variable defining the total water state variable for the canopy
USE globalData,only:iname_liqLayer  ! named variable defining the liquid  water state variable for layers
USE globalData,only:iname_matLayer  ! named variable defining the total water matric potential state variable for soil layers
USE globalData,only:iname_lmpLayer  ! named variable defining the liquid water matric potential state variable for soil layers

USE globalData,only:icefrz_mult     ! freezing curve scaling factor multipier of snow to ice, closer to a step function since ice does not hold water

! constants
USE multiconst,only:&
                    Cp_ice,     & ! specific heat of ice                 (J kg-1 K-1)
                    Cp_water,   & ! specific heat of liquid water        (J kg-1 K-1)
                    LH_fus,     & ! latent heat of fusion                (J kg-1)
                    iden_water, & ! intrinsic density of liquid water    (kg m-3)
                    gravity,    & ! gravitational acceleration           (m s-2)
                    Tfreeze       ! freezing point of pure water         (K)


! provide access to the derived types to define the data structures
USE data_types,only:&
                    var_i,        & ! data vector (i4b)
                    var_d,        & ! data vector (rkind)
                    var_ilength,  & ! data vector with variable length dimension (i4b)
                    var_dlength,  & ! data vector with variable length dimension (rkind)
                    zLookup,      & ! data vector with variable length dimension (rkind)
                    model_options   ! defines the model decisions

! indices that define elements of the data structures
USE var_lookup,only:iLookDECISIONS               ! named variables for elements of the decision structure
USE var_lookup,only:iLookPARAM                   ! named variables for structure elements
USE var_lookup,only:iLookPROG                    ! named variables for structure elements
USE var_lookup,only:iLookINDEX                   ! named variables for structure elements
USE var_lookup,only:iLookDIAG                    ! named variables for structure elements
USE var_lookup,only:iLookFLUX                    ! named variables for structure elements
USE var_lookup,only:iLookDERIV                   ! named variables for structure elements

! look-up values for the choice of variable in energy equations (BE residual or IDA state variable)
USE mDecisions_module,only:  &
 closedForm,                 & ! use temperature with closed form heat capacity
 enthalpyForm,               & ! use enthalpy with soil temperature-enthalpy lookup tables
 enthalpyFormAN                ! use enthalpy with soil temperature-enthalpy analytical solution

! look-up values for the numerical method
USE mDecisions_module,only:  &
 homegrown,                  & ! homegrown backward Euler solution based on concepts from numerical recipes
 kinsol,                     & ! SUNDIALS backward Euler solution using Kinsol
 ida                           ! SUNDIALS solution using IDA

implicit none
private
public::eval8summa
#ifdef SUNDIALS_ACTIVE
public::eval8summa4kinsol
#endif
public::imposeConstraints

contains


! **********************************************************************************************************
! public subroutine eval8summa: compute the residual vector and the Jacobian matrix
! **********************************************************************************************************
subroutine eval8summa(&
                      ! input: model control
                      dt_cur,                  & ! intent(in):    current stepsize
                      dt,                      & ! intent(in):    entire time step for drainage pond rate
                      nSnow,                   & ! intent(in):    number of snow layers
                      nLake,                   & ! intent(in):    number of lake layers
                      nSoil,                   & ! intent(in):    number of soil layers
                      nGlce,                   & ! intent(in):    number of glacier ice layers
                      nLayers,                 & ! intent(in):    total number of layers
                      nState,                  & ! intent(in):    total number of state variables
                      insideSUN,               & ! intent(in):    flag to indicate if we are inside Sundials solver
                      firstSubStep,            & ! intent(in):    flag to indicate if we are processing the first sub-step
                      firstFluxCall,           & ! intent(inout): flag to indicate if we are processing the first flux call
                      firstSplitOper,          & ! intent(in):    flag to indicate if we are processing the first flux call in a splitting operation
                      computeVegFlux,          & ! intent(in):    flag to indicate if we need to compute fluxes over vegetation
                      scalarSolution,          & ! intent(in):    flag to indicate the scalar solution
                      ! input: state vectors
                      stateVec,                & ! intent(in):    model state vector
                      fScale,                  & ! intent(in):    characteristic scale of the function evaluations
                      sMul,                    & ! intent(inout): state vector multiplier (used in the residual calculations)
                      ! input: data structures
                      model_decisions,         & ! intent(in):    model decisions
                      lookup_data,             & ! intent(in):    lookup tables
                      type_data,               & ! intent(in):    type of vegetation and soil
                      mpar_data,               & ! intent(in):    model parameters
                      forc_data,               & ! intent(in):    model forcing data
                      bvar_data,               & ! intent(in):    average model variables for the entire basin
                      prog_data,               & ! intent(in):    model prognostic variables for a local HRU
                      ! input-output: data structures
                      indx_data,               & ! intent(inout): index data
                      diag_data,               & ! intent(inout): model diagnostic variables for a local HRU
                      flux_data,               & ! intent(inout): model fluxes for a local HRU
                      deriv_data,              & ! intent(inout): derivatives in model fluxes w.r.t. relevant state variables
                      ! input-output: baseflow
                      ixSaturation,            & ! intent(inout): index of the lowest saturated layer (NOTE: only computed on the first iteration)
                      dBaseflow_dWat,          & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                      dBaseflow_dTk,           & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                      ! output: flux and residual vectors
                      feasible,                & ! intent(out):   flag to denote the feasibility of the solution
                      fluxVec,                 & ! intent(out):   flux vector
                      resSink,                 & ! intent(out):   additional (sink) terms on the RHS of the state equation
                      resVec,                  & ! intent(out):   residual vector
                      fEval,                   & ! intent(out):   function evaluation
                      err,message)               ! intent(out):   error control
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! provide access to subroutines
  USE getVectorz_module, only:varExtract                ! extract variables from the state vector
  USE getVectorz_module, only:checkFeas                 ! check feasibility of state vector
  USE updatDiagn_module, only:updatDiagn                ! update diagnostic variables
  USE computFlux_module, only:soilCmpres                ! compute soil compression
  USE computFlux_module, only:computFlux                ! compute fluxes given a state vector
  USE heat_Cp_Cm_module,only:heatCapacity               ! update heat capacity (Cp) and derivatives
  USE heat_Cp_Cm_module,only:heatAdvectWat              ! compute heat advected with water (Cm) and derivatives
  USE heat_Cp_Cm_module,only:stateMultiplier            ! update state multiplier
  USE computResid_module,only:computResid               ! compute residuals given a state vector
  USE thermConductivity_module,only:thermConductivity   ! recompute thermal conductivity and derivatives
  implicit none
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! input: model control
  real(rkind),intent(in)          :: dt_cur                      ! current stepsize
  real(rkind),intent(in)          :: dt                          ! entire time step for drainage pond rate
  integer(i4b),intent(in)         :: nSnow                       ! number of snow layers
  integer(i4b),intent(in)         :: nLake                       ! number of lake layers
  integer(i4b),intent(in)         :: nSoil                       ! number of soil layers
  integer(i4b),intent(in)         :: nGlce                       ! number of glacier ice layers
  integer(i4b),intent(in)         :: nLayers                     ! total number of layers
  integer(i4b),intent(in)         :: nState                      ! total number of state variables
  logical(lgt),intent(in)         :: insideSUN                   ! flag to indicate if we are inside Sundials solver
  logical(lgt),intent(in)         :: firstSubStep                ! flag to indicate if we are processing the first sub-step
  logical(lgt),intent(inout)      :: firstFluxCall               ! flag to indicate if we are processing the first flux call
  logical(lgt),intent(in)         :: firstSplitOper              ! flag to indicate if we are processing the first flux call in a splitting operation
  logical(lgt),intent(in)         :: computeVegFlux              ! flag to indicate if computing fluxes over vegetation
  logical(lgt),intent(in)         :: scalarSolution              ! flag to denote if implementing the scalar solution
  ! input: state vectors
  real(rkind),intent(in)          :: stateVec(:)                 ! model state vector
  real(rkind),intent(in)          :: fScale(:)                   ! characteristic scale of the function evaluations
  real(qp),intent(inout)          :: sMul(:)   ! NOTE: qp        ! state vector multiplier (used in the residual calculations)
  ! input: data structures
  type(model_options),intent(in)  :: model_decisions(:)          ! model decisions
  type(zLookup),      intent(in)  :: lookup_data                 ! lookup tables
  type(var_i),        intent(in)  :: type_data                   ! type of vegetation and soil
  type(var_dlength),  intent(in)  :: mpar_data                   ! model parameters
  type(var_d),        intent(in)  :: forc_data                   ! model forcing data
  type(var_dlength),  intent(in)  :: bvar_data                   ! model variables for the local basin
  type(var_dlength),  intent(in)  :: prog_data                   ! prognostic variables for a local HRU
  ! output: data structures
  type(var_ilength),intent(inout) :: indx_data                   ! indices defining model states and layers
  type(var_dlength),intent(inout) :: diag_data                   ! diagnostic variables for a local HRU
  type(var_dlength),intent(inout) :: flux_data                   ! model fluxes for a local HRU
  type(var_dlength),intent(inout) :: deriv_data                  ! derivatives in model fluxes w.r.t. relevant state variables
  ! input-output: baseflow
  integer(i4b),intent(inout)      :: ixSaturation                ! index of the lowest saturated layer (NOTE: only computed on the first iteration)
  real(rkind),intent(out)         :: dBaseflow_dWat(:,:)         ! derivative in baseflow w.r.t. soil water characteristic
  real(rkind),intent(out)         :: dBaseflow_dTk(:,:)          ! derivative in baseflow w.r.t. temperature (m s-1 K-1)
  ! output: flux and residual vectors
  logical(lgt),intent(out)        :: feasible                    ! flag to denote the feasibility of the solution
  real(rkind),intent(out)         :: fluxVec(:)                  ! flux vector
  real(rkind),intent(out)         :: resSink(:)                  ! sink terms on the RHS of the flux equation
  real(qp),intent(out)            :: resVec(:) ! NOTE: qp        ! residual vector
  real(rkind),intent(out)         :: fEval                       ! function evaluation
  ! output: error control
  integer(i4b),intent(out)        :: err                         ! error code
  character(*),intent(out)        :: message                     ! error message
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! local variables
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! state variables
  real(rkind)                     :: scalarCanairTempTrial       ! trial value for temperature of the canopy air space (K)
  real(rkind)                     :: scalarCanopyTempTrial       ! trial value for temperature of the vegetation canopy (K)
  real(rkind)                     :: scalarCanopyWatTrial        ! trial value for liquid water storage in the canopy (kg m-2)
  real(rkind),allocatable,save    :: mLayerTempTrial(:)          ! trial value for temperature of layers in the layer domains (K)
  real(rkind),allocatable,save    :: mLayerVolFracWatTrial(:)    ! trial value for volumetric fraction of total water (-)
  real(rkind),allocatable,save    :: mLayerMatricHeadTrial(:)    ! trial value for total water matric potential (m)
  real(rkind),allocatable,save    :: mLayerMatricHeadLiqTrial(:) ! trial value for liquid water matric potential (m)
  real(rkind)                     :: scalarAquiferStorageTrial   ! trial value of storage of water in the aquifer (m)
  ! diagnostic variables
  real(rkind)                     :: scalarCanopyLiqTrial        ! trial value for mass of liquid water on the vegetation canopy (kg m-2)
  real(rkind)                     :: scalarCanopyIceTrial        ! trial value for mass of ice on the vegetation canopy (kg m-2)
  real(rkind),allocatable,save    :: mLayerVolFracLiqTrial(:)    ! trial value for volumetric fraction of liquid water (-)
  real(rkind),allocatable,save    :: mLayerVolFracIceTrial(:)    ! trial value for volumetric fraction of ice (-)
  ! enthalpy
  real(rkind)                     :: scalarCanairEnthalpyTrial   ! trial value for enthalpy of the canopy air space (J m-3
  real(rkind)                     :: scalarCanopyEnthTempTrial   ! trial value for temperature component of enthalpy of the vegetation canopy (J m-3)
  real(rkind),allocatable,save    :: mLayerEnthTempTrial(:)      ! trial vector of temperature component of enthalpy for layers (J m-3)
  ! other local variables
  logical(lgt)                    :: checkLWBalance              ! flag to check longwave balance
  integer(i4b)                    :: ixTop,ixBot                 ! top and bottom defining desired layers
  real(rkind),allocatable,save    :: rVecScaled(:)               ! scaled residual vector
  character(LEN=256)              :: cmessage                    ! error message of downwind routine
  logical(lgt)                    :: updateStateCp               ! flag to indicate if we update Cp at each step for LHS, set with nrgConserv choice and updateCp_closedForm flag
  logical(lgt)                    :: updateFluxCp                ! flag to indicate if we update Cp at each step for RHS, set with nrgConserv choice and updateCp_closedForm flag
  logical(lgt)                    :: needStateCm                 ! flag to indicate if the energy equation contains LHS Cm = dH_T/dTheta_m,, set with nrgConserv choice and needStateCm_closedForm flag
  logical(lgt),parameter          :: updateCp_closedForm=.true. ! nrgConserv = closedForm flag to indicate if we update Cp at each step
  logical(lgt),parameter          :: needCm_closedForm=.true.   ! nrgConserv = closedForm flag to indicate if the energy equation contains Cm = dH_T/dTheta_m
  ! one copy of the scratch arrays per thread
  !$omp threadprivate(mLayerTempTrial, mLayerVolFracWatTrial, mLayerVolFracLiqTrial, mLayerVolFracIceTrial, &
  !$omp& mLayerEnthTempTrial, mLayerMatricHeadTrial, mLayerMatricHeadLiqTrial, rVecScaled)

  call sizeScratch(1,nLayers,mLayerTempTrial, mLayerVolFracWatTrial, mLayerVolFracLiqTrial, mLayerVolFracIceTrial, &
                  &mLayerEnthTempTrial)
  call sizeScratch(1,nSoil,mLayerMatricHeadTrial, mLayerMatricHeadLiqTrial)
  call sizeScratch(1,nState,rVecScaled)

  ! --------------------------------------------------------------------------------------------------------------------------------
  ! association to variables in the data structures
  ! --------------------------------------------------------------------------------------------------------------------------------
  associate(&
    ! model decisions
    ixNumericalMethod         => model_decisions(iLookDECISIONS%num_method)%iDecision       ,& ! intent(in):  [i4b]   choice of numerical solver
    ixNrgConserv              => model_decisions(iLookDECISIONS%nrgConserv)%iDecision       ,& ! intent(in):  [i4b]   choice of variable in either energy backward Euler residual or IDA state variable
    ! soil parameters
    theta_sat                 => mpar_data%var(iLookPARAM%theta_sat)%dat                    ,& ! intent(in):  [dp(:)] soil porosity (-)
    specificStorage           => mpar_data%var(iLookPARAM%specificStorage)%dat(1)           ,& ! intent(in):  [dp]    specific storage coefficient (m-1)
    ! canopy and layer depth  
    canopyDepth               => diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1)         ,& ! intent(in):  [dp   ] canopy depth (m)
    mLayerDepth               => prog_data%var(iLookPROG%mLayerDepth)%dat                  ,& ! intent(in):  [dp(:)] depth of each layer in the layer domains (m)
    ! model state variables from the previous solution
    scalarCanairTemp          => prog_data%var(iLookPROG%scalarCanairTemp)%dat(1)          ,& ! intent(in):  [dp]    temperature of the canopy air space (K)
    scalarCanopyTemp          => prog_data%var(iLookPROG%scalarCanopyTemp)%dat(1)          ,& ! intent(in):  [dp]    temperature of the vegetation canopy (K)
    scalarCanopyWat           => prog_data%var(iLookPROG%scalarCanopyWat)%dat(1)           ,& ! intent(in):  [dp]    mass of total water on the vegetation canopy (kg m-2)
    mLayerTemp                => prog_data%var(iLookPROG%mLayerTemp)%dat                   ,& ! intent(in):  [dp(:)] temperature of each snow/soil layer (K)
    mLayerVolFracWat          => prog_data%var(iLookPROG%mLayerVolFracWat)%dat             ,& ! intent(in):  [dp(:)] volumetric fraction of total water (-)
    mLayerMatricHead          => prog_data%var(iLookPROG%mLayerMatricHead)%dat             ,& ! intent(in):  [dp(:)] total water matric potential (m)
    mLayerMatricHeadLiq       => diag_data%var(iLookDIAG%mLayerMatricHeadLiq)%dat          ,& ! intent(in):  [dp(:)] liquid water matric potential (m)
    scalarAquiferStorage      => prog_data%var(iLookPROG%scalarAquiferStorage)%dat(1)      ,& ! intent(in):  [dp]    storage of water in the aquifer (m)
    ! model diagnostic variables, will be updated before used
    scalarCanopyLiq           => prog_data%var(iLookPROG%scalarCanopyLiq)%dat(1)           ,& ! intent(in):  [dp(:)] mass of liquid water on the vegetation canopy (kg m-2)
    scalarCanopyIce           => prog_data%var(iLookPROG%scalarCanopyIce)%dat(1)           ,& ! intent(in):  [dp(:)] mass of ice on the vegetation canopy (kg m-2)
    scalarFracLiqVeg          => diag_data%var(iLookDIAG%scalarFracLiqVeg)%dat(1)          ,& ! intent(in):  [dp]    fraction of liquid water on vegetation (-)
    scalarSfcMeltPond         => diag_data%var(iLookDIAG%scalarSfcMeltPond)%dat(1)         ,& ! intent(in):  [dp]    ponded water caused by melt of the "snow without a layer" (kg m-2)
    mLayerVolFracLiq          => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat             ,& ! intent(in):  [dp(:)] volumetric fraction of liquid water (-)
    mLayerVolFracIce          => prog_data%var(iLookPROG%mLayerVolFracIce)%dat             ,& ! intent(in):  [dp(:)] volumetric fraction of ice (-)
    mLayerFracLiq             => diag_data%var(iLookDIAG%mLayerFracLiq)%dat                ,& ! intent(in):  [dp(:)] fraction of liquid water in each snow, lake, or glce layer (-)
    ! enthalpy from the previous solution
    scalarCanairEnthalpy      => prog_data%var(iLookPROG%scalarCanairEnthalpy)%dat(1)      ,& ! intent(in):  [dp]    enthalpy of the canopy air space (J m-3)
    scalarCanopyEnthTemp      => diag_data%var(iLookDIAG%scalarCanopyEnthTemp)%dat(1)      ,& ! intent(in):  [dp]    temperature component of enthalpy of the vegetation canopy (J m-3)
    mLayerEnthTemp            => diag_data%var(iLookDIAG%mLayerEnthTemp)%dat               ,& ! intent(in):  [dp(:)] temperature component of enthalpy of the layers (J m-3)
    ! soil compression
    scalarSoilCompress        => diag_data%var(iLookDIAG%scalarSoilCompress)%dat(1)        ,& ! intent(in):  [dp]    total change in storage associated with compression of the soil matrix (kg m-2 s-1)
    mLayerCompress            => diag_data%var(iLookDIAG%mLayerCompress)%dat               ,& ! intent(in):  [dp(:)] change in volumetric water content due to compression of soil (s-1)
    ! derivatives
    dTheta_dTkCanopy          => deriv_data%var(iLookDERIV%dTheta_dTkCanopy)%dat(1)        ,& ! intent(in):  [dp]    derivative of volumetric liquid water content w.r.t. temperature
    dVolTot_dPsi0             => deriv_data%var(iLookDERIV%dVolTot_dPsi0)%dat              ,& ! intent(in):  [dp(:)] derivative in total water content w.r.t. total water matric potential
    dCompress_dPsi            => deriv_data%var(iLookDERIV%dCompress_dPsi)%dat             ,& ! intent(in):  [dp(:)] derivative in compressibility w.r.t. matric head (m-1)
    mLayerdTheta_dTk          => deriv_data%var(iLookDERIV%mLayerdTheta_dTk)%dat           ,& ! intent(in):  [dp(:)] derivative of volumetric liquid water content w.r.t. temperature
    mLayerdTheta_dPsi         => deriv_data%var(iLookDERIV%mLayerdTheta_dPsi)%dat          ,& ! intent(in):  [dp(:)] derivative of volumetric liquid water content w.r.t. matric potential
    dVolHtCapBulk_dPsi0       => deriv_data%var(iLookDERIV%dVolHtCapBulk_dPsi0)%dat        ,& ! intent(out): [dp(:)] derivative in bulk heat capacity w.r.t. matric potential
    dVolHtCapBulk_dTheta      => deriv_data%var(iLookDERIV%dVolHtCapBulk_dTheta)%dat       ,& ! intent(out): [dp(:)] derivative in bulk heat capacity w.r.t. volumetric water content
    dVolHtCapBulk_dCanWat     => deriv_data%var(iLookDERIV%dVolHtCapBulk_dCanWat)%dat(1)   ,& ! intent(out): [dp]    derivative in bulk heat capacity w.r.t. volumetric water content
    dVolHtCapBulk_dTk         => deriv_data%var(iLookDERIV%dVolHtCapBulk_dTk)%dat          ,& ! intent(out): [dp(:)] derivative in bulk heat capacity w.r.t. temperature
    dVolHtCapBulk_dTkCanopy   => deriv_data%var(iLookDERIV%dVolHtCapBulk_dTkCanopy)%dat(1) ,& ! intent(out): [dp]    derivative in bulk heat capacity w.r.t. temperature
    dThermalC_dWatAbove       => deriv_data%var(iLookDERIV%dThermalC_dWatAbove)%dat        ,& ! intent(out): [dp(:)] derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dWatBelow       => deriv_data%var(iLookDERIV%dThermalC_dWatBelow)%dat        ,& ! intent(out): [dp(:)] derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dTempAbove      => deriv_data%var(iLookDERIV%dThermalC_dTempAbove)%dat       ,& ! intent(out): [dp(:)] derivative in the thermal conductivity w.r.t. energy state in the layer above
    dThermalC_dTempBelow      => deriv_data%var(iLookDERIV%dThermalC_dTempBelow)%dat       ,& ! intent(out): [dp(:)] derivative in the thermal conductivity w.r.t. energy state in the layer above
    dCm_dPsi0                 => deriv_data%var(iLookDERIV%dCm_dPsi0)%dat                  ,& ! intent(out): [dp(:)] derivative in heat capacity w.r.t. matric potential (J kg-1)
    dCm_dTk                   => deriv_data%var(iLookDERIV%dCm_dTk)%dat                    ,& ! intent(out): [dp(:)] derivative in heat capacity w.r.t. temperature (J kg-1 K-2)
    dCm_dTkCanopy             => deriv_data%var(iLookDERIV%dCm_dTkCanopy)%dat(1)           ,& ! intent(out): [dp   ] derivative in heat capacity w.r.t. canopy temperature (J kg-1 K-2)
    ! mapping
    ixMapFull2Subset          => indx_data%var(iLookINDEX%ixMapFull2Subset)%dat            ,& ! intent(in):  [i4b(:)]mapping of full state vector to the state subset
    ixControlVolume           => indx_data%var(iLookINDEX%ixControlVolume)%dat             ,& ! intent(in):  [i4b(:)]index of control volume for different domains (veg, snow, soil)
    ! heat capacity
    heatCapVegTrial           => diag_data%var(iLookDIAG%scalarBulkVolHeatCapVeg)%dat(1)   ,& ! intent(out): [dp]    volumetric heat capacity of vegetation canopy
    mLayerHeatCapTrial        => diag_data%var(iLookDIAG%mLayerVolHtCapBulk)%dat           ,& ! intent(out): [dp(:)] heat capacity for snow and soil
    ! Cm
    scalarCanopyCmTrial       => diag_data%var(iLookDIAG%scalarCanopyCm)%dat(1)            ,& ! intent(out): [dp]    Cm for vegetation canopy (J kg-1)
    mLayerCmTrial             => diag_data%var(iLookDIAG%mLayerCm)%dat                      & ! intent(out): [dp(:)] Cm for each layer (J m-3)
    ) ! association to variables in the data structures
    ! --------------------------------------------------------------------------------------------------------------------------------
    ! initialize error control
    err=0; message="eval8summa/"

    ! check the feasibility of the solution always with BE homegrown but not inside Sundials solver
    feasible=.true.
    if (.not.insideSUN) then
      call checkFeas(&
                    ! input
                    stateVec,                   & ! intent(in):    model state vector (mixed units)
                    mpar_data,                  & ! intent(in):    model parameters
                    prog_data,                  & ! intent(in):    model prognostic variables for a local HRU
                    indx_data,                  & ! intent(in):    indices defining model states and layers
                    .false.,                    & ! intent(in):    currently never using enthalpy as state vector in BE
                    ! output: feasibility
                    feasible,                   & ! intent(inout): flag to denote the feasibility of the solution
                  ! output: error control
                    err,cmessage)                 ! intent(out):   error control

      ! early return for non-feasible solutions
      if(.not.feasible)then
        fluxVec(:) = realMissing
        resVec(:)  = quadMissing
        fEval      = realMissing
        message=trim(message)//trim(cmessage)//'non-feasible'
        return
      end if
    end if ! ( feasibility check )

    if(ixNrgConserv == enthalpyFormAN .or. ixNrgConserv == enthalpyForm)then
      ! use mixed form of energy equation, need these true to use for Jacobian
      updateStateCp = .true.
      updateFluxCp  = .true.
      needStateCm   = .true.
    else if(ixNrgConserv == closedForm)then ! have a choice, temperature the state variable
      updateStateCp = updateCp_closedForm
      updateFluxCp  = updateCp_closedForm
      needStateCm   = needCm_closedForm
    else
      message=trim(message)//'unknown choice of variable in energy conservation backward Euler residual'
      err=1; return
    end if

    ! initialize to state variable from the last update incase splitting is used
    scalarCanairTempTrial     = scalarCanairTemp
    scalarCanopyTempTrial     = scalarCanopyTemp
    scalarCanopyWatTrial      = scalarCanopyWat
    scalarCanopyLiqTrial      = scalarCanopyLiq
    scalarCanopyIceTrial      = scalarCanopyIce
    mLayerTempTrial           = mLayerTemp
    mLayerVolFracWatTrial     = mLayerVolFracWat
    mLayerVolFracLiqTrial     = mLayerVolFracLiq
    mLayerVolFracIceTrial     = mLayerVolFracIce
    mLayerMatricHeadTrial     = mLayerMatricHead
    mLayerMatricHeadLiqTrial  = mLayerMatricHeadLiq
    scalarAquiferStorageTrial = scalarAquiferStorage
    scalarCanairEnthalpyTrial = scalarCanairEnthalpy
    scalarCanopyEnthTempTrial = scalarCanopyEnthTemp
    mLayerEnthTempTrial       = mLayerEnthTemp

    ! extract variables from the model state vector
    call varExtract(&
                    ! input
                    stateVec,                  & ! intent(in):    model state vector (mixed units)
                    indx_data,                 & ! intent(in):    indices defining model states and layers
                    ! output: variables for the vegetation canopy
                    scalarCanairTempTrial,     & ! intent(inout): trial value of canopy air temperature (K)
                    scalarCanopyTempTrial,     & ! intent(inout): trial value of canopy temperature (K)
                    scalarCanopyWatTrial,      & ! intent(inout): trial value of canopy total water (kg m-2)
                    scalarCanopyLiqTrial,      & ! intent(inout): trial value of canopy liquid water (kg m-2)
                    ! output: variables for the layer domains
                    mLayerTempTrial,           & ! intent(inout): trial vector of layer temperature (K)
                    mLayerVolFracWatTrial,     & ! intent(inout): trial vector of volumetric total water content (-)
                    mLayerVolFracLiqTrial,     & ! intent(inout): trial vector of volumetric liquid water content (-)
                    mLayerMatricHeadTrial,     & ! intent(inout): trial vector of total water matric potential (m)
                    mLayerMatricHeadLiqTrial,  & ! intent(inout): trial vector of liquid water matric potential (m)
                    ! output: variables for the aquifer
                    scalarAquiferStorageTrial, & ! intent(inout): trial value of storage of water in the aquifer (m)
                    ! output: error control
                    err,cmessage)               ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)

    ! update diagnostic variables and derivatives
    call updatDiagn(&
                    ! input
                    ixNrgConserv.ne.closedForm,   & ! intent(in):    flag if computing temperature compoment of enthalpy
                    ixNrgConserv==enthalpyForm,   & ! intent(in):    flag to use the lookup table for soil temperature-enthalpy
                    .false.,                      & ! intent(in):    logical flag to adjust temperature to account for the energy used in melt+freeze
                    mpar_data,                    & ! intent(in):    model parameters for a local HRU
                    indx_data,                    & ! intent(in):    indices defining model states and layers
                    prog_data,                    & ! intent(in):    model prognostic variables for a local HRU
                    diag_data,                    & ! intent(inout): model diagnostic variables for a local HRU
                    deriv_data,                   & ! intent(inout): derivatives in model fluxes w.r.t. relevant state variables
                    lookup_data,                  & ! intent(in):    lookup table data structure
                    scalarCanairTempTrial,        & ! intent(in):    trial value of canopy air space temperature (K)
                    ! output: variables for the vegetation canopy
                    scalarCanopyTempTrial,        & ! intent(inout): trial value for canopy temperature (K)
                    scalarCanopyWatTrial,         & ! intent(inout): trial value for canopy total water (kg m-2)
                    scalarCanopyLiqTrial,         & ! intent(inout): trial value for canopy liquid water (kg m-2)
                    scalarCanopyIceTrial,         & ! intent(inout): trial value for canopy ice content (kg m-2)
                    ! output: variables for the layer domains
                    mLayerTempTrial,              & ! intent(inout): trial vector of layer temperature (K)
                    mLayerVolFracWatTrial,        & ! intent(inout): trial vector of volumetric total water content (-)
                    mLayerVolFracLiqTrial,        & ! intent(inout): trial vector of volumetric liquid water content (-)
                    mLayerVolFracIceTrial,        & ! intent(inout): trial vector of volumetric ice water content (-)
                    mLayerMatricHeadTrial,        & ! intent(inout): trial vector of total water matric potential (m)
                    mLayerMatricHeadLiqTrial,     & ! intent(inout): trial vector of liquid water matric potential (m)
                    ! output: enthalpy state variables  
                    scalarCanairEnthalpyTrial,    & ! intent(inout): trial value for enthalpy of the canopy air space (J m-3)
                    scalarCanopyEnthTempTrial,    & ! intent(inout): trial value for temperature component of enthalpy of the vegetation canopy (J m-3)
                    mLayerEnthTempTrial,          & ! intent(inout): trial vector of temperature component of enthalpy of each layer (J m-3)
                    ! output: error control
                    err,cmessage)                   ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)
    ! the enthalpy residual has no product-rule terms in the step changes, which belong to the closed-form residual
    if(ixNrgConserv/=closedForm)then
      deriv_data%var(iLookDERIV%mLayerdTemp_dt)%dat       = 0._rkind
      deriv_data%var(iLookDERIV%mLayerdWat_dt)%dat        = 0._rkind
      deriv_data%var(iLookDERIV%scalarCanopydTemp_dt)%dat = 0._rkind
      deriv_data%var(iLookDERIV%scalarCanopydWat_dt)%dat  = 0._rkind
    endif

    if(updateStateCp)then
      ! update heat capacity Cp and its derivatives
      call heatCapacity(&
                  ! input: state variables
                  canopyDepth,             & ! intent(in):    canopy depth (m)
                  scalarCanopyIceTrial,    & ! intent(in):    trial value for mass of ice on the vegetation canopy (kg m-2)
                  scalarCanopyLiqTrial,    & ! intent(in):    trial value for the liquid water on the vegetation canopy (kg m-2)
                  scalarCanopyTempTrial,   & ! intent(in):    trial value of canopy temperature (K)
                  mLayerVolFracIceTrial,   & ! intent(in):    volumetric fraction of ice at the start of the sub-step (-)
                  mLayerVolFracLiqTrial,   & ! intent(in):    fraction of liquid water at the start of the sub-step (-)
                  mLayerTempTrial,         & ! intent(in):    trial value of layer temperature (K)
                  mLayerMatricHeadTrial,   & ! intent(in):    trial total water matric potential (m)
                  ! input: pre-computed derivatives 
                  dTheta_dTkCanopy,        & ! intent(in):    derivative in canopy volumetric liquid water content w.r.t. temperature (K-1)
                  scalarFracLiqVeg,        & ! intent(in):    fraction of canopy liquid water (-)
                  mLayerdTheta_dTk,        & ! intent(in):    derivative of volumetric liquid water content w.r.t. temperature (K-1)
                  mLayerFracLiq,           & ! intent(in):    fraction of liquid water (-)
                  dVolTot_dPsi0,           & ! intent(in):    derivative in total water content w.r.t. total water matric potential (m-1)
                  ! input output data structures
                  mpar_data,               & ! intent(in):    model parameters
                  indx_data,               & ! intent(in):    model layer indices
                   ! output
                  heatCapVegTrial,         & ! intent(inout): volumetric heat capacity of vegetation canopy
                  mLayerHeatCapTrial,      & ! intent(inout): volumetric heat capacity of layers
                  dVolHtCapBulk_dPsi0,     & ! intent(inout): derivative in bulk heat capacity w.r.t. matric potential
                  dVolHtCapBulk_dTheta,    & ! intent(inout): derivative in bulk heat capacity w.r.t. volumetric water content
                  dVolHtCapBulk_dCanWat,   & ! intent(inout): derivative in bulk heat capacity w.r.t. volumetric water content
                  dVolHtCapBulk_dTk,       & ! intent(inout): derivative in bulk heat capacity w.r.t. temperature
                  dVolHtCapBulk_dTkCanopy, & ! intent(inout): derivative in bulk heat capacity w.r.t. temperature                  
                  ! output: error control
                  err,cmessage)                  ! intent(out):   error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
 
      ! recompute multiplier of state vector
      call stateMultiplier(&
                    ! input
                    heatCapVegTrial,    & ! intent(in):  volumetric heat capacity of vegetation canopy
                    mLayerHeatCapTrial, & ! intent(in):  volumetric heat capacity of layers
                    indx_data,          & ! intent(in):  indices defining model states and layers
                    ! output
                    sMul,               & ! intent(out): multiplier for state vector (used in the residual calculations)
                    err,cmessage)         ! intent(out): error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif  ! (check for errors)
    else
      ! set state heat capacity derivatives to 0 for constant through step
      dVolHtCapBulk_dPsi0     = 0._rkind
      dVolHtCapBulk_dTheta    = 0._rkind
      dVolHtCapBulk_dCanWat   = 0._rkind
      dVolHtCapBulk_dTk       = 0._rkind
      dVolHtCapBulk_dTkCanopy = 0._rkind
    endif ! updateStateCp

    if(updateFluxCp)then
      ! update thermal conductivity and its derivatives
      call thermConductivity(&
                          ! input: state variables
                          nLayers,               & ! intent(in):    total number of layers
                          scalarSolution,        & ! intent(in):    flag to indicate the scalar solution
                          mLayerVolFracIceTrial, & ! intent(in):    volumetric fraction of ice at the start of the sub-step (-)
                          mLayerVolFracLiqTrial, & ! intent(in):    volumetric fraction of liquid water at the start of the sub-step (-)
                          ! input/output: data structures
                          mpar_data,             & ! intent(in):    model parameters
                          indx_data,             & ! intent(in):    model layer indices
                          prog_data,             & ! intent(in):    model prognostic variables for a local HRU
                          diag_data,             & ! intent(inout): model diagnostic variables for a local HRU
                          ! input: pre-computed derivatives
                          mLayerTempTrial,       & ! intent(in):    trial temperature of layer temperature (K)
                          mLayerMatricHeadTrial, & ! intent(in):    trial value for total water matric potential (m)                         
                          mLayerdTheta_dTk,      & ! intent(in):    derivative in volumetric liquid water content w.r.t. temperature (K-1)
                          dVolTot_dPsi0,         & ! intent(in):    derivative in total water content w.r.t. the soil water state at this iterate (m-1)
                          mLayerFracLiq,         & ! intent(in):    fraction of liquid water (-)
                          ! input/output: derivatives
                          dThermalC_dWatAbove,   & ! intent(inout): derivative in the thermal conductivity w.r.t. water state in the layer above
                          dThermalC_dWatBelow,   & ! intent(inout): derivative in the thermal conductivity w.r.t. water state in the layer above
                          dThermalC_dTempAbove,  & ! intent(inout): derivative in the thermal conductivity w.r.t. energy state in the layer above
                          dThermalC_dTempBelow,  & ! intent(inout): derivative in the thermal conductivity w.r.t. energy state in the layer above
                          ! output: error control
                          err,cmessage)            ! intent(out): error control
      if(err/=0)then; err=55; message=trim(message)//trim(cmessage); return; end if
    else
      ! set flux heat capacity derivatives to 0 for constant through step
      dThermalC_dWatAbove  = 0._rkind
      dThermalC_dWatBelow  = 0._rkind
      dThermalC_dTempAbove = 0._rkind
      dThermalC_dTempBelow = 0._rkind  
    endif ! updateFluxCp

    if(needStateCm)then
      ! compute heat advected with water Cm and its derivatives
      call heatAdvectWat(&
                 ! input: state variables
                 scalarCanopyTempTrial,     & ! intent(in):    trial value of canopy temperature (K)
                 mLayerTempTrial,           & ! intent(in):    trial value of layer temperature (K)
                 mLayerMatricHeadTrial,     & ! intent(in):    trial value for total water matric potential (-)
                 ! input data structures    
                 mpar_data,                 & ! intent(in):    model parameters
                 indx_data,                 & ! intent(in):    model layer indices
                 ! output
                 scalarCanopyCmTrial,       & ! intent(inout): Cm for vegetation canopy (J kg-1)
                 mLayerCmTrial,             & ! intent(inout): Cm for each layer (J m-3)
                 dCm_dPsi0,                 & ! intent(inout): derivative in Cm w.r.t. matric potential (J kg)
                 dCm_dTk,                   & ! intent(inout): derivative in Cm w.r.t. temperature (J kg K-2)
                 dCm_dTkCanopy,             & ! intent(inout): derivative in Cm w.r.t. temperature (J kg K-2)
                 err,cmessage)                ! intent(inout): error control
    else
      scalarCanopyCmTrial = 0._rkind
      mLayerCmTrial       = 0._rkind
      dCm_dPsi0           = 0._rkind
      dCm_dTk             = 0._rkind
      dCm_dTkCanopy       = 0._rkind
    endif ! needStateCm

    ! save the number of flux calls per time step
    indx_data%var(iLookINDEX%numberFluxCalc)%dat(1) = indx_data%var(iLookINDEX%numberFluxCalc)%dat(1) + 1

    ! only need to check longwave balance with numerical recipes solver 
    checkLWBalance = .false.
    if(ixNumericalMethod==homegrown) checkLWBalance = .true.

    ! compute the fluxes for a given state vector
    call computFlux(&
                    ! input-output: model control
                    nSnow,                     & ! intent(in):    number of snow layers
                    nLake,                     & ! intent(in):    number of lake layers
                    nSoil,                     & ! intent(in):    number of soil layers
                    nGlce,                     & ! intent(in):    number of glacier ice layers
                    nLayers,                   & ! intent(in):    total number of layers
                    firstSubStep,              & ! intent(in):    flag to indicate if we are processing the first sub-step
                    firstFluxCall,             & ! intent(inout): flag to denote the first flux call
                    firstSplitOper,            & ! intent(in):    flag to indicate if we are processing the first flux call in a splitting operation
                    computeVegFlux,            & ! intent(in):    flag to indicate if we need to compute fluxes over vegetation
                    scalarSolution,            & ! intent(in):    flag to indicate the scalar solution
                    checkLWBalance,            & ! intent(in):    flag to check longwave balance
                    scalarSfcMeltPond/dt,      & ! intent(in):    drainage from the surface melt pond (kg m-2 s-1)
                    dt,                        & ! intent(in):    length of the whole step the melt pond and glacier excess water drain over (s)
                    ! input: state variables
                    scalarCanairTempTrial,     & ! intent(in):    trial value for the temperature of the canopy air space (K)
                    scalarCanopyTempTrial,     & ! intent(in):    trial value for the temperature of the vegetation canopy (K)
                    mLayerTempTrial,           & ! intent(in):    trial value for the temperature of each layer (K)
                    mLayerMatricHeadLiqTrial,  & ! intent(in):    trial value for the liquid water matric potential in each soil layer (m)
                    mLayerMatricHeadTrial,     & ! intent(in):    trial vector of total water matric potential (m)
                    scalarAquiferStorageTrial, & ! intent(in):    trial value of storage of water in the aquifer (m)
                    ! input: diagnostic variables defining the liquid water and ice content
                    scalarCanopyLiqTrial,      & ! intent(in):    trial value for the liquid water on the vegetation canopy (kg m-2)
                    scalarCanopyIceTrial,      & ! intent(in):    trial value for the ice on the vegetation canopy (kg m-2)
                    mLayerVolFracLiqTrial,     & ! intent(in):    trial value for the volumetric liquid water content in each layer (-)
                    mLayerVolFracIceTrial,     & ! intent(in):    trial value for the volumetric ice in each layer (-)
                    ! input: data structures
                    model_decisions,           & ! intent(in):    model decisions
                    type_data,                 & ! intent(in):    type of vegetation and soil
                    mpar_data,                 & ! intent(in):    model parameters
                    forc_data,                 & ! intent(in):    model forcing data
                    bvar_data,                 & ! intent(in):    average model variables for the entire basin
                    prog_data,                 & ! intent(in):    model prognostic variables for a local HRU
                    indx_data,                 & ! intent(in):    index data
                    ! input-output: data structures
                    diag_data,                 & ! intent(inout): model diagnostic variables for a local HRU
                    flux_data,                 & ! intent(inout): model fluxes for a local HRU
                    deriv_data,                & ! intent(out):   derivatives in model fluxes w.r.t. relevant state variables
                    ! input-output: flux vector and baseflow derivatives
                    ixSaturation,              & ! intent(inout): index of the lowest saturated layer (NOTE: only computed on the first iteration)
                    dBaseflow_dWat,            & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                    dBaseflow_dTk,             & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                    fluxVec,                   & ! intent(out):   flux vector (mixed units)
                    ! output: error control
                    err,cmessage)                ! intent(out):   error code and error message
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)

    ! compute soil compressibility (-) and its derivative w.r.t. matric head (m)
    ! NOTE: we already extracted trial matrix head and volumetric liquid water as part of the flux calculations
    if(nSoil>0)then
      if(scalarSolution)then
        ixTop  = ixControlVolume(findloc(ixMapFull2Subset/=integerMissing, .true., 1)) ! layer of the first state in the subset
        ixBot  = ixTop
      else
        ixTop  = 1
        ixBot  = nSoil
      endif
      call soilCmpres(&
                      ! input:
                      dt_cur,                                 & ! intent(in):    length of the time step (seconds)
                      ixTop,ixBot,                            & ! intent(in):    top and bottom defining desired layers
                      mLayerMatricHead(1:nSoil),              & ! intent(in):    matric head at the start of the time step (m)
                      mLayerMatricHeadTrial(1:nSoil),         & ! intent(in):    trial value of matric head (m)
                      mLayerVolFracLiqTrial(nSnow+nLake+1:nSnow+nLake+nSoil), & ! intent(in):    trial value for the volumetric liquid water content in each soil layer (-)
                      mLayerVolFracIceTrial(nSnow+nLake+1:nSnow+nLake+nSoil), & ! intent(in):    trial value for the volumetric ice content in each soil layer (-)
                      specificStorage,                        & ! intent(in):    specific storage coefficient (m-1)
                      theta_sat,                              & ! intent(in):    soil porosity (-)
                      ! output:
                      mLayerCompress,                         & ! intent(inout): compressibility of the soil matrix (-)
                      dCompress_dPsi,                         & ! intent(inout): derivative in compressibility w.r.t. matric head (m-1)
                      err,cmessage)                             ! intent(out):   error code and error message
      if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)
      ! compute the total change in storage associated with compression of the soil matrix (kg m-2 s-1)
      scalarSoilCompress = sum(mLayerCompress(1:nSoil)*mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))*iden_water
    else
      scalarSoilCompress = 0._qp
    endif

    ! compute the residual vector
    call computResid(&
                      ! input: model control
                      dt_cur,                     & ! intent(in):  length of the time step (seconds)
                      nSnow,                      & ! intent(in):  number of snow layers
                      nLake,                      & ! intent(in):  number of lake layers
                      nSoil,                      & ! intent(in):  number of soil layers
                      nLayers,                    & ! intent(in):  total number of layers
                      ixNrgConserv.ne.closedForm, & ! intent(in):  flag to use enthalpy form of residual
                      ! input: flux vectors
                      sMul,                       & ! intent(in):  state vector multiplier (used in the residual calculations)
                      fluxVec,                    & ! intent(in):  flux vector
                      ! input: state variables (already disaggregated into scalars and vectors)
                      scalarCanairTempTrial,      & ! intent(in):  trial value for the temperature of the canopy air space (K)
                      scalarCanopyTempTrial,      & ! intent(in):  trial value for the temperature of the vegetation canopy (K)
                      scalarCanopyWatTrial,       & ! intent(in):  trial value for the water on the vegetation canopy (kg m-2)
                      mLayerTempTrial,            & ! intent(in):  trial value for the temperature of each layer (K)
                      scalarAquiferStorageTrial,  & ! intent(in):  trial value of storage of water in the aquifer (m)
                      ! input: diagnostic variables defining the liquid water and ice content (function of state variables)
                      scalarCanopyIceTrial,       & ! intent(in):  trial value for the ice on the vegetation canopy (kg m-2)
                      scalarCanopyLiqTrial,       & ! intent(in):  trial value for the liq on the vegetation canopy (kg m-2)
                      mLayerVolFracIceTrial,      & ! intent(in):  trial value for the volumetric ice in each layer (-)
                      mLayerVolFracWatTrial,      & ! intent(in):  trial value for the volumetric water in each layer (-)
                      mLayerVolFracLiqTrial,      & ! intent(in):  trial value for the volumetric liq in each layer (-)
                      ! input: enthalpy terms
                      scalarCanopyCmTrial,        & ! intent(in):  Cm for vegetation canopy (J kg-1)
                      mLayerCmTrial,              & ! intent(in):  Cm for each layer (J m-3)
                      scalarCanairEnthalpyTrial,  & ! intent(in):  trial value for enthalpy of the canopy air space (J m-3)
                      scalarCanopyEnthTempTrial,  & ! intent(in):  trial value for temperature component of enthalpy of the vegetation canopy (J m-3)
                      mLayerEnthTempTrial,        & ! intent(in):  trial vector of temperature component of enthalpy of each layer (J m-3)  
                      ! input: data structures
                      prog_data,                  & ! intent(in):  model prognostic variables for a local HRU
                      diag_data,                  & ! intent(in):  model diagnostic variables for a local HRU
                      flux_data,                  & ! intent(in):  model fluxes for a local HRU
                      indx_data,                  & ! intent(in):  index data
                      ! output
                      resSink,                    & ! intent(out): additional (sink) terms on the RHS of the state equation
                      resVec,                     & ! intent(out): residual vector
                      err,cmessage)                 ! intent(out): error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)

    ! compute the function evaluation
    rVecScaled = fScale(:)*real(resVec(:), rkind)   ! scale the residual vector (NOTE: residual vector is in quadruple precision)
    fEval      = 0.5_rkind*dot_product(rVecScaled,rVecScaled)

  ! end association with the information in the data structures
  end associate

end subroutine eval8summa

#ifdef SUNDIALS_ACTIVE
! **********************************************************************************************************
! public function eval8summa4kinsol: compute the residual vector F(t,y) required for KINSOL solver
! **********************************************************************************************************
! Return values:
!    0 = success,
!    1 = recoverable error,
!   -1 = non-recoverable error
! ----------------------------------------------------------------
integer(c_int) function eval8summa4kinsol(sunvec_y, sunvec_r, user_data) &
      result(ierr) bind(C,name='eval8summa4kinsol')

  !======= Inclusions ===========
  use, intrinsic :: iso_c_binding
  use fsundials_core_mod
  use fnvector_serial_mod
  use type4kinsol

  !======= Declarations =========
  implicit none

  ! calling variables
  type(N_Vector)              :: sunvec_y    ! solution N_Vector    y
  type(N_Vector)              :: sunvec_r    ! residual N_Vector    F(t,y)
  type(c_ptr), value          :: user_data   ! user-defined data

  ! pointers to data in SUNDIALS vectors
  type(data4kinsol), pointer  :: eqns_data   ! equations data
  real(rkind), pointer        :: stateVec(:) ! solution vector
  real(rkind), pointer        :: rVec(:)     ! residual vector
  logical(lgt)                :: feasible    ! feasibility of state vector
  real(rkind)                 :: fNew        ! function values, not needed here
  integer(i4b)                :: err         ! error in imposeConstraints
  character(len=256)          :: message     ! error message of downwind routine
  integer(i4b)                :: iState      ! index of state
  !======= Internals ============

  ! get equations data from user-defined data
  call c_f_pointer(user_data, eqns_data)

  ! get data arrays from SUNDIALS vectors
  stateVec(1:eqns_data%nState)  => FN_VGetArrayPointer(sunvec_y)
  rVec(1:eqns_data%nState)  => FN_VGetArrayPointer(sunvec_r)

  ! increment the proposed iteration for simple error control if needed
  if (eqns_data%firstStateiteration) then
    eqns_data%firstStateIteration = .false.
  else
    call imposeConstraints(eqns_data%model_decisions,eqns_data%indx_data,eqns_data%prog_data,eqns_data%mpar_data,stateVec(:), &
      eqns_data%stateVecPrev, eqns_data%nState, eqns_data%nSnow, eqns_data%nLake, eqns_data%nSoil, eqns_data%nGlce,message, err)
     if(err/=0)then; ierr=1; message="eval8summa4kinsol/"//trim(message); print*, message; return; end if  ! (check for errors)
  endif

  ! save the state vector for the next iteration
  do iState=1,eqns_data%nState 
    eqns_data%stateVecPrev(iState) = stateVec(iState)
  end do
  
  ! compute the flux and the residual vector for a given state vector
  call eval8summa(&
                ! input: model control
                eqns_data%dt_cur,                  & ! intent(in):    current stepsize
                eqns_data%dt,                      & ! intent(in):    data step
                eqns_data%nSnow,                   & ! intent(in):    number of snow layers
                eqns_data%nLake,                   & ! intent(in):    number of lake layers
                eqns_data%nSoil,                   & ! intent(in):    number of soil layers
                eqns_data%nGlce,                   & ! intent(in):    number of glacier ice layers
                eqns_data%nLayers,                 & ! intent(in):    number of layers
                eqns_data%nState,                  & ! intent(in):    number of state variables in the current subset
                .true.,                            & ! intent(in):    inside SUNDIALS solver
                eqns_data%firstSubStep,            & ! intent(in):    flag to indicate if we are processing the first sub-step
                eqns_data%firstFluxCall,           & ! intent(inout): flag to indicate if we are processing the first flux call
                eqns_data%firstSplitOper,          & ! intent(in):    flag to indicate if we are processing the first flux call in a splitting operation
                eqns_data%computeVegFlux,          & ! intent(in):    flag to indicate if we need to compute fluxes over vegetation
                eqns_data%scalarSolution,          & ! intent(in):    flag to indicate the scalar solution
                ! input: state vectors
                stateVec,                          & ! intent(in):    model state vector
                eqns_data%fScale,                  & ! intent(in):    characteristic scale of the function evaluations
                eqns_data%sMul,                    & ! intent(inout): state vector multiplier (used in the residual calculations)
                ! input: data structures
                eqns_data%model_decisions,         & ! intent(in):    model decisions
                eqns_data%lookup_data,             & ! intent(in):    lookup data
                eqns_data%type_data,               & ! intent(in):    type of vegetation and soil
                eqns_data%mpar_data,               & ! intent(in):    model parameters
                eqns_data%forc_data,               & ! intent(in):    model forcing data
                eqns_data%bvar_data,               & ! intent(in):    average model variables for the entire basin
                eqns_data%prog_data,               & ! intent(in):    model prognostic variables for a local HRU
                ! input-output: data structures
                eqns_data%indx_data,               & ! intent(inout): index data
                eqns_data%diag_data,               & ! intent(inout): model diagnostic variables for a local HRU
                eqns_data%flux_data,               & ! intent(inout): model fluxes for a local HRU (initial flux structure)
                eqns_data%deriv_data,              & ! intent(inout): derivatives in model fluxes w.r.t. relevant state variables
                 ! input-output: baseflow
                eqns_data%ixSaturation,            & ! intent(inout): index of the lowest saturated layer
                eqns_data%dBaseflow_dWat,          & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                eqns_data%dBaseflow_dTk,           & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                 ! output: flux and residual vectors
                feasible,                          & ! intent(out):   flag to denote the feasibility of the solution always true inside SUNDIALS
                eqns_data%fluxVec,                 & ! intent(out):   flux vector
                eqns_data%resSink,                 & ! intent(out):   additional (sink) terms on the RHS of the state equation
                rVec,                              & ! intent(out):   residual vector
                fNew,                              & ! intent(out):   new function evaluation
                eqns_data%err,eqns_data%message)     ! intent(out):   error control
  if(eqns_data%err > 0)then; eqns_data%message=trim(eqns_data%message); ierr=-1; return; endif
  if(eqns_data%err < 0)then; eqns_data%message=trim(eqns_data%message); ierr=1; return; endif
  
  ! save residual and return success
  do iState=1,eqns_data%nState
    eqns_data%resVec(iState) = rVec(iState)
  end do
  ierr = 0
  return

end function eval8summa4kinsol
#endif

! ***************************************************************************************************************************************
! public subroutine imposeConstraints: impose solution constraints 
!   This is simple error control to reduce possible temperature increments, cross over freezing point events, and keep the state feasible
!   Imposed after the internal call of KINSOL incrementing the linesearch
! ***************************************************************************************************************************************
subroutine imposeConstraints(model_decisions,indx_data, prog_data, mpar_data, stateVec, stateVecPrev,&
    nState, nSnow, nLake, nSoil, nGlce,message, err)
  ! external functions
  USE snow_utils_module,only:fracliquid     ! compute the fraction of liquid water at a given temperature (snow)
  USE soil_utils_module,only:crit_soilT     ! compute the critical temperature below which ice exists
  USE soil_utils_module,only:matricHead     ! compute the matric head based on volumetric water content
  USE soil_utils_module,only:volFracLiq     ! compute volumetric fraction of liquid water
  USE soil_utils_module,only:volFracTot     ! compute volumetric fraction of total water based on total matric head
  USE soil_utils_module,only:matricHeadTot  ! compute the total matric head based on total water content
  USE soil_utils_module,only:psiSmooth      ! width of the smooth min(psi,0) (m)

  implicit none
  
  type(model_options),intent(in)           :: model_decisions(:)  ! model decisions
  type(var_ilength),intent(in)             :: indx_data           ! indices defining model states and layers
  type(var_dlength),intent(in)             :: prog_data           ! prognostic variables for a local HRU
  type(var_dlength),intent(in)             :: mpar_data           ! model parameters
  real(rkind), intent(inout)               :: stateVec(:)         ! state vector
  real(rkind), intent(in)                  :: stateVecPrev(:)     ! previous state vector
  integer(i4b),intent(in)                  :: nState              ! total number of state variables
  integer(i4b),intent(in)                  :: nSnow               ! number of snow layers
  integer(i4b),intent(in)                  :: nLake               ! number of lake layers
  integer(i4b),intent(in)                  :: nSoil               ! number of soil layers
  integer(i4b),intent(in)                  :: nGlce               ! number of glacier ice layers
  integer(i4b),intent(out)                 :: err                 ! error code
  character(len=256),intent(out)           :: message             ! error message
  ! -----------------------------------------------------------------------------------------------------
  ! temporary variables for model constraints
  real(qp),dimension(nState)               :: xInc                       ! iteration increment
  real(rkind)                              :: scalarTemp                 ! temperature of an individual layer (K)
  real(rkind)                              :: scalarIce                  ! volumetric ice content of an individual layer (-)
  real(rkind)                              :: scalarLiq                  ! volumetric liquid water content of an individual layer (-)
  real(rkind)                              :: xPsi00                     ! matric head after applying the iteration increment (m)
  real(rkind)                              :: TcSoil                     ! critical point when soil begins to freeze (K)
  real(rkind)                              :: critDiff                   ! temperature difference from critical (K)
  real(rkind)                              :: epsT                       ! small interval above/below critical (K)
  real(rkind)                              :: zMaxTempIncrement          ! maximum temperature increment (K)
  real(rkind)                              :: zMaxMatricIncrement        ! maximum matric head increment (m)
  real(rkind)                              :: xConst                     ! constant in the freezing curve function (m K-1)
  real(rkind)                              :: mLayerPsiLiq               ! liquid water matric potential (m)
  real(rkind)                              :: vGn_m(nSoil)               ! van Genutchen "m" parameter (-)
  real(rkind)                              :: effSat                     ! effective saturation (-)
  real(rkind)                              :: avPore                     ! available pore space (-)
  real(rkind)                              :: hydExcess                  ! hydrology state above its start-of-step value (-)
  ! indices of model state variables
  integer(i4b)                             :: iState                     ! index of state within a specific variable type
  integer(i4b)                             :: ixNrg,ixLiq                ! index of energy and mass state variables in full state vector
  ! indices of model layers
  integer(i4b)                             :: iLayer,jLayer              ! index of model layer
  integer(i4b)                             :: nLayers                    ! total number of layers
  ! choice of constraints to impose
  logical(lgt)                             :: small_delTemp              ! flag to constain temperature change to be less than zMaxTempIncrement
  logical(lgt)                             :: small_delMatric            ! flag to constain matric head change to be less than zMaxMatricIncrement
  logical(lgt)                             :: detect_events              ! flag to do freezing point event detection and cross-over with epsT
  logical(lgt)                             :: water_bounds               ! flag to force water to not go above or below physical bounds  
  real(rkind)                              :: watTrial                   ! total water at the start of the iteration, snow (-) or canopy (kg m-2)
  real(qp)                                 :: watInc                     ! iteration increment in total water, snow (-) or canopy (kg m-2)
  real(rkind)                              :: frz_scale_use              ! scaling parameter for the snow or glce freezing curve (K-1)
  ! -----------------------------------------------------------------------------------------------------
  ! association to variables in the data structures
  associate(&
    ! model decisions
    ixNumericalMethod  => model_decisions(iLookDECISIONS%num_method)%iDecision ,& ! intent(in):  [i4b]   choice of numerical solver
    ! indices of model state variables
    ixNrgOnly          => indx_data%var(iLookINDEX%ixNrgOnly)%dat              ,& ! intent(in): [i4b(:)] list of indices in the state subset for energy states
    ixMatOnly          => indx_data%var(iLookINDEX%ixMatOnly)%dat              ,& ! intent(in): [i4b(:)] list of indices in the state subset for matric head states
    ixHydType          => indx_data%var(iLookINDEX%ixHydType)%dat              ,& ! intent(in): [i4b(:)] index of the type of hydrology states in layer domains
    ixStateType_subset => indx_data%var(iLookINDEX%ixStateType_subset)%dat     ,& ! intent(in): [i4b(:)] named variables defining the states in the subset
    noThetaChange      => indx_data%var(iLookINDEX%noThetaChange)%dat(1)       ,& ! intent(in): [i4b]    number of layers with no water state
    ! indices for specific state variables
    ixVegNrg           => indx_data%var(iLookINDEX%ixVegNrg)%dat(1)            ,& ! intent(in): [i4b]    index of canopy energy state variable
    ixVegHyd           => indx_data%var(iLookINDEX%ixVegHyd)%dat(1)            ,& ! intent(in): [i4b]    index of canopy hydrology state variable (mass)
    ! vector of energy indices for the layer domains
    ! NOTE: states not in the subset are equal to integerMissing
    ixSnLaSoGlNrg      => indx_data%var(iLookINDEX%ixSnLaSoGlNrg)%dat          ,& ! intent(in): [i4b(:)] index in the state subset for energy state variables in the layer domains
    ixLakeOnlyNrg      => indx_data%var(iLookINDEX%ixLakeOnlyNrg)%dat          ,& ! intent(in): [i4b(:)] index in the state subset for energy state variables in the lake domain
    ixSoilOnlyNrg      => indx_data%var(iLookINDEX%ixSoilOnlyNrg)%dat          ,& ! intent(in): [i4b(:)] index in the state subset for energy state variables in the soil domain
    ! vector of hydrology indices for the layer domains
    ! NOTE: states not in the subset are equal to integerMissing
    ixSnLaSoGlHyd      => indx_data%var(iLookINDEX%ixSnLaSoGlHyd)%dat          ,& ! intent(in): [i4b(:)] index in the state subset for hydrology state variables in the layer domains
    ixSoilOnlyHyd      => indx_data%var(iLookINDEX%ixSoilOnlyHyd)%dat          ,& ! intent(in): [i4b(:)] index in the state subset for hydrology state variables in the soil domain
    ! number of state variables of a specific type
    nSnLaSoGlNrg       => indx_data%var(iLookINDEX%nSnLaSoGlNrg )%dat(1)       ,& ! intent(in): [i4b]    number of energy state variables in the layer domains
    nSnowOnlyNrg       => indx_data%var(iLookINDEX%nSnowOnlyNrg )%dat(1)       ,& ! intent(in): [i4b]    number of energy state variables in the snow domain
    nLakeOnlyNrg       => indx_data%var(iLookINDEX%nLakeOnlyNrg )%dat(1)       ,& ! intent(in): [i4b]    number of energy state variables in the lake domain
    nSoilOnlyNrg       => indx_data%var(iLookINDEX%nSoilOnlyNrg )%dat(1)       ,& ! intent(in): [i4b]    number of energy state variables in the soil domain
    nGlceOnlyNrg       => indx_data%var(iLookINDEX%nGlceOnlyNrg  )%dat(1)      ,& ! intent(in): [i4b]    number of energy state variables in the glacier ice domain
    nSnLaSoGlHyd       => indx_data%var(iLookINDEX%nSnLaSoGlHyd )%dat(1)       ,& ! intent(in): [i4b]    number of hydrology variables in the layer domains
    nSnowOnlyHyd       => indx_data%var(iLookINDEX%nSnowOnlyHyd )%dat(1)       ,& ! intent(in): [i4b]    number of hydrology variables in the snow domain
    nLakeOnlyHyd       => indx_data%var(iLookINDEX%nLakeOnlyHyd )%dat(1)       ,& ! intent(in): [i4b]    number of hydrology variables in the lake domain
    nSoilOnlyHyd       => indx_data%var(iLookINDEX%nSoilOnlyHyd )%dat(1)       ,& ! intent(in): [i4b]    number of hydrology variables in the soil domain
    nGlceOnlyHyd       => indx_data%var(iLookINDEX%nGlceOnlyHyd  )%dat(1)      ,& ! intent(in): [i4b]    number of hydrology variables in the glacier ice domain
    ! snow parameters
    snowfrz_scale      => mpar_data%var(iLookPARAM%snowfrz_scale)%dat(1)       ,& ! intent(in):  [dp]    scaling parameter for the snow freezing curve (K-1)
    specificHeatVeg    => mpar_data%var(iLookPARAM%specificHeatVeg)%dat(1)     ,& ! intent(in):  [dp]    specific heat of vegetation (J kg-1 K-1)
    maxMassVegetation  => mpar_data%var(iLookPARAM%maxMassVegetation)%dat(1)   ,& ! intent(in):  [dp]    maximum mass of vegetation (kg m-2)
    scalarCanopyWat    => prog_data%var(iLookPROG%scalarCanopyWat)%dat(1)      ,& ! intent(in):  [dp]    canopy total water at the start of the step (kg m-2)
    ! soil parameters
    theta_sat          => mpar_data%var(iLookPARAM%theta_sat)%dat              ,& ! intent(in): [dp(:)]  soil porosity (-)
    theta_res          => mpar_data%var(iLookPARAM%theta_res)%dat              ,& ! intent(in): [dp(:)]  residual volumetric water content (-)
    vGn_n              => mpar_data%var(iLookPARAM%vGn_n)%dat                  ,& ! intent(in):  [dp(:)]  van Genutchen "n" parameter (-)
    vGn_alpha          => mpar_data%var(iLookPARAM%vGn_alpha)%dat              ,& ! intent(in):  [dp(:)]  van Genutchen "alpha" parameter (m-1)
    ! state variables at the start of the time step
    mLayerMatricHead   => prog_data%var(iLookPROG%mLayerMatricHead)%dat        ,& ! intent(in): [dp(:)] matric head (m)
    mLayerVolFracWat   => prog_data%var(iLookPROG%mLayerVolFracWat)%dat        ,& ! intent(in): [dp(:)] volumetric fraction of total water (-)
    mLayerVolFracLiq   => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat        ,& ! intent(in): [dp(:)] volumetric fraction of liquid water (-)
    mLayerVolFracIce   => prog_data%var(iLookPROG%mLayerVolFracIce)%dat         & ! intent(in): [dp(:)] volumetric fraction of ice (-)
    ) ! associating variables with indices of model state variables
    ! -----------------------------------------------------------------------------------------------------

    ! initialize error control
    err=0; message='imposeConstraints/'

    ! calculate proposed increment in state vector
    xInc(1:nState) = stateVec(1:nState)*1._qp - stateVecPrev(1:nState)*1._qp
  
    ! identify which constraints to impose
    select case(ixNumericalMethod)
      case(ida); err=20; message=trim(message)//'should not be imposing constraints for IDA solver'; return
      case(kinsol)
        small_delTemp       = .true.      ! flag to constain temperature change to be less than zMaxTempIncrement
        zMaxTempIncrement   = 10._rkind   ! maximum temperature increment (K)
        small_delMatric     = .true.      ! flag to constain matric head change to be less than zMaxMatricIncrement
        if(nGlce>0 .or. nLake>0) small_delMatric = .false. ! no matric head constraint for saturated glacier debris or lake soil 
        zMaxMatricIncrement = 10._rkind   ! maximum matric head increment (m)
        detect_events       = .true.      ! flag to do freezing point event detection and cross-over with epsT, works best if on
        epsT                = 1.e-7_rkind ! small interval above/below critical (K), works better if larger
        water_bounds        = .true.      ! flag to force water bounds, works best if on
      case(homegrown)
        small_delTemp       = .true.      ! flag to constain temperature change to be less than zMaxTempIncrement
        zMaxTempIncrement   = 10._rkind   ! maximum temperature increment (K)
        small_delMatric     = .true.      ! flag to constain matric head change to be less than zMaxMatricIncrement
        if(nGlce>0 .or. nLake>0) small_delMatric = .false. ! no matric head constraint for saturated glacier debris or lake soil 
        zMaxMatricIncrement = 10._rkind   ! maximum matric head increment (m)
        detect_events       = .true.      ! flag to do freezing point event detection and cross-over with epsT
        epsT                = 1.e-7_rkind ! small interval above/below critical (K)
        water_bounds        = .true.      ! flag to force water bounds
      case default; err=20; message=trim(message)//'expect num_method to be ida, kinsol, or homegrown (or itertive, which is homegrown)'; return
    end select
    
    ! shortcut variables
    vGn_m = 1._rkind - 1._rkind/vGn_n
    nLayers = nSnow + nLake + nSoil + nGlce  ! total number of layers

    ! ** limit temperature increment to zMaxTempIncrement
    ! NOTE: this can cause problems especially from a cold start when far from the solution
    if(small_delTemp)then
      if(size(ixNrgOnly)>0)then
        ! loop through layers
        do iState=1,size(ixNrgOnly)
          ! define index of the energy state variable within the state subset
          ixNrg = ixNrgOnly(iState)
          ! place constraint for temperature
          if(abs(xInc(ixNrg)) > zMaxTempIncrement) xInc(ixNrg) = sign(zMaxTempIncrement, xInc(ixNrg))
        end do ! (loop through layers)
      endif
    endif ! (small temperature change)

    ! ** limit soil water (matric head) increment to zMaxMatricIncrement if starting positive
    if(small_delMatric)then
      if(size(ixMatOnly)>0)then
        ! loop through soil layers
        do iState=1,size(ixMatOnly)
          ! define index of the hydrology state variable within the state subset
          ixLiq = ixMatOnly(iState)
          ! place constraint for matric head
          if(xInc(ixLiq) > zMaxMatricIncrement .and. stateVecPrev(ixLiq) > 0._rkind) xInc(ixLiq) = zMaxMatricIncrement
        end do ! (loop through soil layers)
      endif
    endif ! (small matric head change)

    ! ** snow, glacier ice and canopy: treat the Newton temperature increment as an enthalpy increment and invert the freezing curve exactly
    if(nSnowOnlyNrg+nGlceOnlyNrg>0)then
      do jLayer=1,(nSnow+nGlce)
        if (jLayer <= nSnow) then
          iLayer = jLayer
          frz_scale_use = snowfrz_scale
        else
          iLayer = jLayer + nLake + nSoil
          frz_scale_use = snowfrz_scale*icefrz_mult
          if (iLayer > nLayers-noThetaChange) cycle ! no liquid water, so no freezing curve
        endif
        if(ixSnLaSoGlNrg(iLayer)==integerMissing) cycle
        ixNrg = ixSnLaSoGlNrg(iLayer)
        ixLiq = ixSnLaSoGlHyd(iLayer)
        watTrial = mLayerVolFracWat(iLayer); watInc = 0._qp
        if(ixLiq/=integerMissing)then
          if(ixStateType_subset(ixLiq)==iname_watLayer)then; watTrial = stateVecPrev(ixLiq); watInc = xInc(ixLiq); endif
        endif
        xInc(ixNrg) = enthStep(stateVecPrev(ixNrg), xInc(ixNrg), frz_scale_use, 0._rkind, watTrial, watTrial + watInc, .false.) - stateVecPrev(ixNrg)
      end do
    endif
    if(ixVegNrg/=integerMissing)then
      watTrial = scalarCanopyWat; watInc = 0._qp
      if(ixVegHyd/=integerMissing)then
        if(ixStateType_subset(ixVegHyd)==iname_watCanopy)then; watTrial = stateVecPrev(ixVegHyd); watInc = xInc(ixVegHyd); endif
      endif
      xInc(ixVegNrg) = enthStep(stateVecPrev(ixVegNrg), xInc(ixVegNrg), snowfrz_scale, specificHeatVeg*maxMassVegetation, watTrial, watTrial + watInc, .true.) - stateVecPrev(ixVegNrg)
    endif

    ! ** stop just above or just below the freezing point if crossing
    if(detect_events)then

      ! crossing freezing point event for vegetation and lake
      if(ixVegNrg/=integerMissing .or. nLakeOnlyNrg>0)then
        do iLayer=1,nLake+1
          ! check if energy state is included
          if(iLayer<=nLake) then
            if(ixLakeOnlyNrg(iLayer)==integerMissing) cycle
            iState = ixLakeOnlyNrg(iLayer)
          else
            if(ixVegNrg==integerMissing) cycle
            iState = ixVegNrg
          endif
          ! initialize
          critDiff = Tfreeze - stateVecPrev(iState)
          ! initially frozen (T < Tfreeze)
          if(critDiff > 0._rkind)then ! (check crossing above zero)
            if(xInc(iState) > critDiff) xInc(iState) = critDiff + epsT  ! constrained temperature increment (K)
          ! initially unfrozen (T > Tfreeze)
          else ! (check crossing below zero)
            if(xInc(iState) < critDiff) xInc(iState) = critDiff - epsT  ! constrained temperature increment (K)
          end if  ! (switch between initially frozen and initially unfrozen)
        end do ! (loop through lake layers)
      endif ! (if there are state variables for energy in the veg lake domains)

      ! crossing freezing point event for snow and ice, keep it below freezing
      if(nSnowOnlyNrg+nGlceOnlyNrg>0)then
        do jLayer=1,(nSnow+nGlce)
          if (jLayer <= nSnow) then
            iLayer = jLayer
          else
            iLayer = jLayer + nLake + nSoil
          endif
          ! check if energy state is included
          if(ixSnLaSoGlNrg(iLayer)==integerMissing) cycle
          ! check temperatures, and, if necessary, scale iteration increment
          iState = ixSnLaSoGlNrg(iLayer)
          ! constrained temperature increment (K) -- simplified bi-section
          if(stateVecPrev(iState) + xInc(iState) > Tfreeze) xInc(iState) = 0.5_rkind*(Tfreeze - stateVecPrev(iState) )
        end do ! (loop through snow and glce layers)
      endif  ! (if there are state variables for energy in the snow glce domains)

      ! crossing freezing point event for soil
      if(nSoilOnlyNrg>0)then
        do iLayer=1,nSoil
          ! check if energy state is included
          if(ixSoilOnlyNrg(iLayer)==integerMissing) cycle
          ! define index of the state variables within the state subset
          ixNrg = ixSoilOnlyNrg(iLayer)
          ixLiq = ixSoilOnlyHyd(iLayer)
          ! get the matric potential of total water
          if(ixLiq/=integerMissing)then
            select case( ixStateType_subset(ixLiq) )     
              case(iname_lmpLayer)
                effSat = volFracTot(stateVecPrev(ixLiq) + xInc(ixLiq),vGn_alpha(iLayer),0._rkind,1._rkind,vGn_n(iLayer),vGn_m(iLayer))  ! effective saturation
                avPore = theta_sat(iLayer) - mLayerVolFracIce(iLayer+nSnow+nLake) - theta_res(iLayer)  ! available pore space
                scalarLiq = effSat*avPore + theta_res(iLayer)
                xPsi00 = matricHeadTot(scalarLiq + mLayerVolFracIce(iLayer+nSnow+nLake),vGn_alpha(iLayer),theta_res(iLayer),theta_sat(iLayer),vGn_n(iLayer),vGn_m(iLayer))
                if(mLayerVolFracIce(iLayer+nSnow+nLake) <= epsilon(1._rkind) .or. stateVecPrev(ixLiq) + xInc(ixLiq) >= psiSmooth) &
                  xPsi00 = stateVecPrev(ixLiq) + xInc(ixLiq) ! no ice or saturated: total and liquid heads are the same
              case(iname_matLayer); xPsi00 = stateVecPrev(ixLiq) + xInc(ixLiq) ! only true if using iname_matLayer, otherwise may want to fix this
              case(iname_watLayer); xPsi00 = matricHead(stateVecPrev(ixLiq) + xInc(ixLiq),vGn_alpha(iLayer),theta_res(iLayer),theta_sat(iLayer),vGn_n(iLayer),vGn_m(iLayer))
              case(iname_liqLayer) 
                xPsi00 = matricHead(mLayerVolFracIce(iLayer+nSnow+nLake) + stateVecPrev(ixLiq) + xInc(ixLiq),vGn_alpha(iLayer),theta_res(iLayer),theta_sat(iLayer),vGn_n(iLayer),vGn_m(iLayer))
              case default; err=20; message=trim(message)//'expect ixStateType_subset to be iname_matLayer, iname_lmpLayer, iname_watLayer, or iname_liqLayer for soil hydrology'; return
            end select
          else
            xPsi00 = mLayerMatricHead(iLayer)
          endif
          ! identify the critical point when soil begins to freeze (TcSoil)
          TcSoil = crit_soilT(xPsi00)
          ! get the difference from the current state and the crossing point (K)
          critDiff = TcSoil - stateVecPrev(ixNrg)
          ! initially frozen (T < TcSoil)
          if(critDiff > 0._rkind)then ! (check crossing above zero)
            if(xInc(ixNrg) > critDiff) xInc(ixNrg) = critDiff + epsT  ! set iteration increment to slightly above critical temperature
          ! initially unfrozen (T > TcSoil)
          else ! (check crossing below zero)
            if(xInc(ixNrg) < critDiff) xInc(ixNrg) = critDiff - epsT  ! set iteration increment to slightly below critical temperature
          endif ! (switch between initially frozen and initially unfrozen)
        end do ! (loop through soil layers)
      endif ! (if there are both energy and liquid water state variables)

    endif ! (detect events)

    ! ** ensure water is within bounds
    if(water_bounds)then

      ! impose positivity for canopy liquid water
      if(ixVegHyd/=integerMissing)then
        ! constrained iteration increment (K) -- simplified bi-section
        if(stateVecPrev(ixVegHyd) + xInc(ixVegHyd) < 0._rkind) xInc(ixVegHyd) = -0.5_rkind*stateVecPrev(ixVegHyd)
      endif ! (if the state variable for canopy water is included within the state subset)
          
      ! impose bounds for snow or lake or glacier ice water, change in total water in snow is only due to liquid flux
      !   but change in total water in lake or glacier is due to ice flux (melt) and liquid flux (smoothed freezing curve makes water in ice, plus spill from overfilled lake)
      if(nSnowOnlyHyd+nLakeOnlyHyd+nGlceOnlyHyd>0)then
        ! loop through layers
        do jLayer=1,(nSnow+nLake+nGlce)
          if (jLayer <= nSnow+nLake) then
            iLayer = jLayer
            frz_scale_use = snowfrz_scale
            if (jLayer>nSnow) frz_scale_use = snowfrz_scale*icefrz_mult
          else
            iLayer = jLayer + nSoil
            frz_scale_use = snowfrz_scale*icefrz_mult
          end if
           ! check if the layer is included
          if(ixSnLaSoGlHyd(iLayer)==integerMissing) cycle
          if(ixSnLaSoGlNrg(iLayer)/=integerMissing)then
            ! get the layer temperature (from stateVecPrev if ixSnLaSoGlNrg(iLayer) is within the state vector
            scalarTemp = stateVecPrev( ixSnLaSoGlNrg(iLayer) )
          else ! get the layer temperature from the last update
            scalarTemp = prog_data%var(iLookPROG%mLayerTemp)%dat(iLayer)
          endif
          ! get the volumetric fraction of liquid water and ice
          select case( ixStateType_subset( ixSnLaSoGlHyd(iLayer) ) )
            case(iname_watLayer); scalarLiq = fracliquid(scalarTemp,frz_scale_use,iLayer>nLayers-noThetaChange)*stateVecPrev(ixSnLaSoGlHyd(iLayer))
            case(iname_liqLayer); scalarLiq = stateVecPrev(ixSnLaSoGlHyd(iLayer))
            case default; err=20; message=trim(message)//'expect ixStateType_subset to be iname_watLayer or iname_liqLayer for snow, lake, glce hydrology'; return
          end select
          scalarIce = merge(stateVecPrev(ixSnLaSoGlHyd(iLayer)) - scalarLiq,mLayerVolFracIce(iLayer), ixHydType(iLayer)==iname_watLayer)
          ! checking if drain more than what is available or add more than possible, constrained iteration increment -- simplified bi-section
          ! an iterate above its start-of-step water may always fall back to it; only the drain beyond is limited by the liquid
          hydExcess = max(0._rkind, stateVecPrev(ixSnLaSoGlHyd(iLayer)) - merge(mLayerVolFracWat(iLayer), mLayerVolFracLiq(iLayer), ixHydType(iLayer)==iname_watLayer))
          if(-xInc(ixSnLaSoGlHyd(iLayer)) > scalarLiq + hydExcess) then
            xInc(ixSnLaSoGlHyd(iLayer)) = -(hydExcess + 0.5_rkind*scalarLiq)
          elseif(xInc(ixSnLaSoGlHyd(iLayer)) > 1._rkind - scalarIce - scalarLiq)then
            xInc(ixSnLaSoGlHyd(iLayer)) = 0.5_rkind*(1._rkind - scalarIce - scalarLiq)
          endif
        end do ! (looping through snow, lake, glce layers)
      endif ! (if there are state variables for liquid water in the snow, lake,  domain)
       
      ! impose bounds for soil water, change in total water is only due to liquid flux
      if(nSoilOnlyHyd>0)then
        ! loop through soil layers
        do iLayer=1,nSoil
          ! check if the layer is included
          if(ixSoilOnlyHyd(iLayer)==integerMissing) cycle
          if(ixHydType(iLayer+nSnow+nLake)==iname_watLayer .or. ixHydType(iLayer+nSnow+nLake)==iname_liqLayer)then
            ! get the volumetric fraction of liquid water and ice
            select case( ixStateType_subset( ixSoilOnlyHyd(iLayer) ) )
              case(iname_watLayer)
                xPsi00 = matricHead(stateVecPrev(ixSoilOnlyHyd(iLayer)),vGn_alpha(iLayer),theta_res(iLayer),theta_sat(iLayer),vGn_n(iLayer),vGn_m(iLayer))
                ! get the layer temperature
                if(ixSoilOnlyNrg(iLayer)/=integerMissing)then
                  scalarTemp = stateVecPrev( ixSoilOnlyNrg(iLayer) )
                else
                  scalarTemp = prog_data%var(iLookPROG%mLayerTemp)%dat(iLayer+nSnow+nLake)
                endif
                ! identify the critical point when soil begins to freeze (TcSoil)
                TcSoil = crit_soilT(xPsi00)
                ! get the volumetric fraction of liquid water and ice
                if(scalarTemp < TcSoil)then 
                  xConst       = LH_fus/(gravity*Tfreeze)
                  mLayerPsiLiq = xConst*(scalarTemp - Tfreeze)
                  scalarLiq = volFracLiq(mLayerPsiLiq,vGn_alpha(iLayer),theta_res(iLayer),theta_sat(iLayer),vGn_n(iLayer),vGn_m(iLayer))
                else
                  scalarLiq = stateVecPrev(ixSoilOnlyHyd(iLayer))
                end if  ! (check if soil is partially frozen)
              case(iname_liqLayer); scalarLiq = stateVecPrev(ixSoilOnlyHyd(iLayer))
            end select
            scalarIce = merge(stateVecPrev(ixSoilOnlyHyd(iLayer)) - scalarLiq,mLayerVolFracIce(iLayer+nSnow+nLake), ixHydType(iLayer)==iname_watLayer)
            ! checking if drain more than what is available or add more than possible, constrained iteration increment -- simplified bi-section
            if(-xInc(ixSoilOnlyHyd(iLayer)) > scalarLiq - theta_res(iLayer))then 
              xInc(ixSoilOnlyHyd(iLayer)) = -0.5_rkind*(scalarLiq - theta_res(iLayer))
            elseif(xInc(ixSoilOnlyHyd(iLayer)) > theta_sat(iLayer) - scalarIce - scalarLiq)then
              xInc(ixSoilOnlyHyd(iLayer)) = 0.5_rkind*(theta_sat(iLayer) - scalarIce - scalarLiq)
            endif
          endif ! (if the state variable is not matric head)
        end do ! (looping through soil layers)
      endif ! (if there are state variables for liquid water in the soil domain)

    endif ! (water bounds)  

    ! Update the state vector with the modified iteration increment
    stateVec(:) = stateVecPrev(:) + xInc(:)

  ! end association with variables with indices of model state variables
  end associate

end subroutine imposeConstraints


! ***************************************************************************************************************************************
! private function enthStep: temperature after the enthalpy increment (cDry + W0*h'(T0))*dT of dry mass and total water W on the
!   closed-form freezing curve, solving cDry*(T1-T0) + W1*(h(T1)-h(T0)) = (cDry + W0*h'(T0))*dT (K)
!   cDry and W in the same units (J K-1 and kg, per m2 or m3); without aboveFreeze, a target reaching 0 C returns T0+dT
! ***************************************************************************************************************************************
function enthStep(T0,dT,fc_param,cDry,W0,W1,aboveFreeze) result(T1)
  USE convertEnthalpyTemp_module,only:T2enthalpy_snLaGlWat ! specific enthalpy of a liquid and ice mixture (J kg-1 with unit density)
  implicit none
  real(rkind),intent(in)  :: T0          ! temperature at the start of the iteration (K)
  real(qp),intent(in)     :: dT          ! Newton temperature increment (K)
  real(rkind),intent(in)  :: fc_param    ! freezing curve parameter (K-1)
  real(rkind),intent(in)  :: cDry        ! heat capacity of the dry mass
  real(rkind),intent(in)  :: W0          ! total water at the start of the iteration
  real(qp),intent(in)     :: W1          ! total water at the trial iterate
  logical(lgt),intent(in) :: aboveFreeze ! flag if the temperature may rise above freezing
  real(rkind)             :: T1          ! temperature on the enthalpy curve (K)
  real(rkind)             :: h0,rhs,Wn,g,Tn,Tlo,Thi,cMin
  integer(i4b)            :: iter
  T1 = T0 + dT
  Wn = real(W1,rkind)
  if(dT == 0._qp .or. W0 <= 0._rkind .or. Wn <= 0._rkind) return
  if(.not.aboveFreeze .and. T0 >= Tfreeze) return
  h0  = T2enthalpy_snLaGlWat(T0,1._rkind,fc_param)
  rhs = (cDry + W0*dhdT(T0))*dT
  if(.not.aboveFreeze .and. Wn*h0 + rhs >= 0._rkind) return ! enthalpy is zero at Tfreeze with all water liquid
  cMin = cDry + Wn*min(Cp_ice,Cp_water)                       ! lower bound of the slope of the left side
  if(dT > 0._qp)then
    Tlo = T0; Thi = T0 + rhs/cMin
  else
    Thi = T0; Tlo = T0 + rhs/cMin
  endif
  if(.not.aboveFreeze) Thi = min(Thi,Tfreeze)
  T1 = min(max(T0 + real(dT,rkind), Tlo), Thi)
  Tn = T1
  do iter=1,50
    g = cDry*(T1 - T0) + Wn*(T2enthalpy_snLaGlWat(T1,1._rkind,fc_param) - h0) - rhs
    if(g > 0._rkind)then; Thi = T1; else; Tlo = T1; endif
    Tn = T1 - g/(cDry + Wn*dhdT(T1))
    if(Tn <= Tlo .or. Tn >= Thi) Tn = 0.5_rkind*(Tlo + Thi)
    if(abs(Tn - T1) < 1.e-12_rkind) exit
    T1 = Tn
  end do
  T1 = Tn
contains
  function dhdT(Tk) ! derivative of the specific enthalpy w.r.t. temperature (J kg-1 K-1)
    real(rkind),intent(in) :: Tk
    real(rkind)            :: dhdT,fLiq
    if(Tk >= Tfreeze)then
      dhdT = Cp_water
    else
      fLiq = 1._rkind/(1._rkind + (fc_param*(Tfreeze - Tk))**2_i4b)
      dhdT = Cp_ice + (Cp_water - Cp_ice)*fLiq + LH_fus*2._rkind*fc_param**2_i4b*(Tfreeze - Tk)*fLiq**2_i4b
    endif
  end function dhdT
end function enthStep

end module eval8summa_module

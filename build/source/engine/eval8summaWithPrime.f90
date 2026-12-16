
module eval8summaWithPrime_module

! data types
USE nr_type
USE scratch_module,only:sizeScratch  ! size the per-thread scratch arrays

! access missing values
USE globalData,only:integerMissing  ! missing integer
USE globalData,only:realMissing     ! missing real number
USE globalData,only:quadMissing     ! missing quadruple precision number

! constants
USE multiconst,only:&
                    Tfreeze,      & ! temperature at freezing              (K)
                    iden_ice,     & ! intrinsic density of ice             (kg m-3)
                    iden_water      ! intrinsic density of liquid water    (kg m-3)

! provide access to the derived types to define the data structures
USE data_types,only:&
                    var_i,        & ! data vector (i4b)
                    var_d,        & ! data vector (rkind)
                    var_ilength,  & ! data vector with variable length dimension (i4b)
                    var_dlength,  & ! data vector with variable length dimension (rkind)
                    zLookup,      & ! lookup tables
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

implicit none
private
public::eval8summaWithPrime
public::eval8summa4ida


contains

! **********************************************************************************************************
! public subroutine eval8summaWithPrime: compute the residual vector
! **********************************************************************************************************
subroutine eval8summaWithPrime(&
                      ! input: model control
                      dt,                            & ! intent(in):    entire time step for drainage pond rate
                      nSnow,                         & ! intent(in):    number of snow layers
                      nLake,                         & ! intent(in):    number of lake layers
                      nSoil,                         & ! intent(in):    number of soil layers
                      nGlce,                         & ! intent(in):    number of glacier ice layers
                      nLayers,                       & ! intent(in):    total number of layers
                      insideSUN,                     & ! intent(in):    flag to indicate if we are inside Sundials solver
                      firstSubStep,                  & ! intent(in):    flag to indicate if we are processing the first sub-step
                      firstFluxCall,                 & ! intent(inout): flag to indicate if we are processing the first flux call
                      firstSplitOper,                & ! intent(inout): flag to indicate if we are processing the first flux call in a splitting operation
                      computeVegFlux,                & ! intent(in):    flag to indicate if we need to compute fluxes over vegetation
                      scalarSolution,                & ! intent(in):    flag to indicate the scalar solution
                      ! input: state vectors        
                      stateVec,                      & ! intent(in):    model state vector
                      stateVecPrime,                 & ! intent(in):    derivative of model state vector
                      sMul,                          & ! intent(inout): state vector multiplier (used in the residual calculations)
                      ! input: data structures
                      model_decisions,               & ! intent(in):    model decisions
                      lookup_data,                   & ! intent(in):    lookup table data structure
                      type_data,                     & ! intent(in):    type of vegetation and soil
                      mpar_data,                     & ! intent(in):    model parameters
                      forc_data,                     & ! intent(in):    model forcing data
                      bvar_data,                     & ! intent(in):    average model variables for the entire basin
                      prog_data,                     & ! intent(in):    model prognostic variables for a local HRU
                      ! input-output: data stuctures
                      indx_data,                     & ! intent(inout): index data
                      diag_data,                     & ! intent(inout): model diagnostic variables for a local HRU
                      flux_data,                     & ! intent(inout): model fluxes for a local HRU
                      deriv_data,                    & ! intent(inout): derivatives in model fluxes w.r.t. relevant state variables
                      ! input-output: values needed in case canopy gets buried
                      scalarCanopyEnthalpyTrial,     & ! intent(inout): trial value for enthalpy of the vegetation canopy (J m-3)
                      scalarCanopyTempTrial,         & ! intent(inout): trial value for temperature of the vegetation canopy (K), also used to start enthalpy calculations
                      scalarCanopyWatTrial,          & ! intent(inout): trial value for total water content of the vegetation canopy (kg m-2)
                      ! output: new values of variables needed in data window outside of internal IDA for rootfinding and to start enthalpy calculations
                      mLayerTempTrial,               & ! intent(inout): trial vector of layer temperature (K)
                      mLayerMatricHeadTrial,         & ! intent(out):   trial value for total water matric potential (m)
                      ! output: new prime values of variables needed in data window outside of internal IDA for Jacobian
                      scalarCanopyTempPrime,         & ! intent(out):   prime value for temperature of the vegetation canopy (K s-1)
                      scalarCanopyWatPrime,          & ! intent(out):   prime value for total water content of the vegetation canopy (kg m-2 s-1)
                      mLayerTempPrime,               & ! intent(out):   prime vector of temperature of each layer (K s-1)
                      mLayerMatricHeadPrime,         & ! intent(out):   prime vector of matric head of each layer (m s-1)
                      mLayerVolFracWatPrime,         & ! intent(out):   prime vector of volumetric total water content of each layer (s-1)
                      ! input-output: baseflow    
                      ixSaturation,                  & ! intent(inout): index of the lowest saturated layer
                      dBaseflow_dWat,                & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                      dBaseflow_dTk,                 & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                      ! output: flux and residual vectors
                      feasible,                      & ! intent(out):   flag to denote the feasibility of the solution
                      fluxVec,                       & ! intent(out):   flux vector
                      resSink,                       & ! intent(out):   sink terms on the RHS of the flux equation
                      resVec,                        & ! intent(out):   residual vector
                      err,message)                     ! intent(out):   error control
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! provide access to subroutines
  USE getVectorz_module,only:varExtract                     ! extract variables from the state vector
  USE getVectorz_module,only:checkFeas                      ! check feasibility of state vector
  USE updatDiagnWithPrime_module,only:updatDiagnWithPrime   ! update variables
  USE computFlux_module,only:soilCmpresPrime                ! compute soil compression
  USE computFlux_module,only:computFlux                     ! compute fluxes given a state vector
  USE heat_Cp_Cm_module,only:heatCapacity                   ! update heat capacity (Cp) and derivatives
  USE heat_Cp_Cm_module,only:heatAdvectWat                  ! compute heat advected with water (Cm) and derivatives
  USE heat_Cp_Cm_module,only:stateMultiplier                ! update state multiplier
  USE computResidWithPrime_module,only:computResidWithPrime ! compute residuals given a state vector
  USE thermConductivity_module,only:thermConductivity       ! update thermal conductivity and derivatives
  implicit none
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! input: model control
  real(rkind),intent(in)          :: dt                          ! entire time step for drainage pond rate
  integer(i4b),intent(in)         :: nSnow                       ! number of snow layers
  integer(i4b),intent(in)         :: nLake                       ! number of lake layers
  integer(i4b),intent(in)         :: nSoil                       ! number of soil layers
  integer(i4b),intent(in)         :: nGlce                       ! number of glacier ice layers
  integer(i4b),intent(in)         :: nLayers                     ! total number of layers
  logical(lgt),intent(in)         :: insideSUN                   ! flag to indicate if we are inside Sundials solver
  logical(lgt),intent(in)         :: firstSubStep                ! flag to indicate if we are processing the first sub-step
  logical(lgt),intent(inout)      :: firstFluxCall               ! flag to indicate if we are processing the first flux call
  logical(lgt),intent(inout)      :: firstSplitOper              ! flag to indicate if we are processing the first flux call in a splitting operation
  logical(lgt),intent(in)         :: computeVegFlux              ! flag to indicate if computing fluxes over vegetation
  logical(lgt),intent(in)         :: scalarSolution              ! flag to denote if implementing the scalar solution
  ! input: state vectors    
  real(rkind),intent(in)          :: stateVec(:)                 ! model state vector
  real(rkind),intent(in)          :: stateVecPrime(:)            ! model state vector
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
  ! input-output: values needed in case canopy gets buried
  real(rkind),intent(inout)       :: scalarCanopyEnthalpyTrial   ! trial value for enthalpy of the vegetation canopy (J m-3)
  real(rkind),intent(inout)       :: scalarCanopyTempTrial       ! trial value for temperature of the vegetation canopy (K)
  real(rkind),intent(inout)       :: scalarCanopyWatTrial        ! trial value for total water content of the vegetation canopy (kg m-2), also used to start enthalpy calculations
  ! output: new values of variables needed in data window outside of internal IDA for rootfinding and to start enthalpy calculations
  real(rkind),intent(inout)       :: mLayerTempTrial(:)          ! trial vector of layer temperature (K)
  real(rkind),intent(out)         :: mLayerMatricHeadTrial(:)    ! trial vector for total water matric potential (m)
  ! output: new prime values of variables needed in data window outside of internal IDA for Jacobian
  real(rkind),intent(out)         :: scalarCanopyTempPrime       ! prime value for temperature of the vegetation canopy (K s-1)
  real(rkind),intent(out)         :: scalarCanopyWatPrime        ! prime value for total water content of the vegetation canopy (kg m-2 s-1)
  real(rkind),intent(out)         :: mLayerTempPrime(:)          ! prime vector of temperature of each layer (K s-1)
  real(rkind),intent(out)         :: mLayerMatricHeadPrime(:)    ! prime vector of matric head of each layer (m s-1)
  real(rkind),intent(out)         :: mLayerVolFracWatPrime(:)    ! prime vector of volumetric total water content of each layer (s-1)
  ! input-output: baseflow    
  integer(i4b),intent(inout)      :: ixSaturation                ! index of the lowest saturated layer
  real(rkind),intent(out)         :: dBaseflow_dWat(:,:)         ! derivative in baseflow w.r.t. soil water characteristic
  real(rkind),intent(out)         :: dBaseflow_dTk(:,:)          ! derivative in baseflow w.r.t. temperature (m s-1 K-1)
  ! output: flux and residual vectors
  logical(lgt),intent(out)        :: feasible                    ! flag to denote the feasibility of the solution
  real(rkind),intent(out)         :: fluxVec(:)                  ! flux vector
  real(rkind),intent(out)         :: resSink(:)                  ! sink terms on the RHS of the flux equation
  real(qp),intent(out)            :: resVec(:) ! NOTE: qp        ! residual vector
  ! output: error control
  integer(i4b),intent(out)        :: err                         ! error code
  character(*),intent(out)        :: message                     ! error message
  ! --------------------------------------------------------------------------------------------------------------------------------
  ! local variables
  ! --------------------------------------------------------------------------------------------------------------------------------
  real(rkind)                     :: dt1                         ! residual step size
  ! state variables
  real(rkind)                     :: scalarCanairEnthalpyTrial   ! trial value for enthalpy of the canopy air space (J m-3)
  real(rkind)                     :: scalarCanairTempTrial       ! trial value for temperature of the canopy air space (K)
  real(rkind)                     :: scalarCanopyLiqTrial        ! trial value for liquid water storage in the canopy (kg m-2)
  real(rkind)                     :: scalarCanopyIceTrial        ! trial value for ice storage in the canopy (kg m-2)
  real(rkind),allocatable,save    :: mLayerMatricHeadLiqTrial(:) ! trial value for liquid water matric potential (m)
  real(rkind),allocatable,save    :: mLayerEnthalpyTrial(:)      ! trial vector of enthalpy of each layer (J m-3)
  real(rkind),allocatable,save    :: mLayerVolFracWatTrial(:)    ! trial vector of volumetric total water content (-)
  real(rkind),allocatable,save    :: mLayerVolFracLiqTrial(:)    ! trial vector of volumetric liquid water content (-)
  real(rkind),allocatable,save    :: mLayerVolFracIceTrial(:)    ! trial vector of volumetric fraction of ice (-)
  real(rkind)                     :: scalarAquiferStorageTrial   ! trial value for storage of water in the aquifer (m)
  ! prime state variables
  real(rkind)                     :: scalarCanairEnthalpyPrime   ! prime value for enthalpy of the canopy air space (W m-3)
  real(rkind)                     :: scalarCanairTempPrime       ! prime value for temperature of the canopy air space (K s-1)
  real(rkind)                     :: scalarCanopyEnthalpyPrime   ! prime value for enthalpy of the vegetation canopy (W m-3)
  real(rkind)                     :: scalarCanopyLiqPrime        ! prime value for liquid water storage in the canopy (kg m-2 s-1)
  real(rkind)                     :: scalarCanopyIcePrime        ! prime value for mass of ice on the vegetation canopy (kg m-2 s-1)
  real(rkind),allocatable,save    :: mLayerEnthalpyPrime(:)      ! prime vector of enthalpy of each layer (W m-3)
  real(rkind),allocatable,save    :: mLayerVolFracLiqPrime(:)    ! prime vector of volumetric liquid water content (s-1)
  real(rkind),allocatable,save    :: mLayerVolFracIcePrime(:)    ! prime vector of volumetric fraction of ice (s-1)
  real(rkind),allocatable,save    :: mLayerMatricHeadLiqPrime(:) ! prime vector of liquid water matric potential (m s-1)
  real(rkind)                     :: scalarAquiferStoragePrime   ! prime value of storage of water in the aquifer (m s-1)
  ! dummy state variables
  real(rkind)                     :: scalarCanairNrgTrial        ! trial value for energy of the canopy air space
  real(rkind)                     :: scalarCanopyNrgTrial        ! trial value for energy of the vegetation canopy
  real(rkind),allocatable,save    :: mLayerNrgTrial(:)           ! trial vector of energy of each layer
  real(rkind)                     :: scalarCanairNrgPrime        ! prime value for energy of the canopy air space
  real(rkind)                     :: scalarCanopyNrgPrime        ! prime value for energy of the vegetation canopy
  real(rkind),allocatable,save    :: mLayerNrgPrime(:)           ! prime vector of energy of each layer
  ! other local variables
  integer(i4b)                    :: ixTop,ixBot                 ! top and bottom defining desired layers
  character(LEN=256)              :: cmessage                    ! error message of downwind routine
  logical(lgt)                    :: updateStateCp               ! flag to indicate if we update Cp at each step for LHS, set with nrgConserv choice and updateCp_closedForm flag
  logical(lgt)                    :: updateFluxCp                ! flag to indicate if we update Cp at each step for RHS, set with nrgConserv choice and updateCp_closedForm flag
  logical(lgt)                    :: needStateCm                 ! flag to indicate if the energy equation contains LHS Cm = dH_T/dTheta_m,, set with nrgConserv choice and needStateCm_closedForm flag
  logical(lgt),parameter          :: updateCp_closedForm=.true. ! nrgConserv = closedForm flag to indicate if we update Cp at each step
  logical(lgt),parameter          :: needCm_closedForm=.true.   ! nrgConserv = closedForm flag to indicate if the energy equation contains Cm = dH_T/dTheta_m
  ! one copy of the scratch arrays per thread
  !$omp threadprivate(mLayerEnthalpyTrial, mLayerVolFracWatTrial, mLayerVolFracLiqTrial, mLayerVolFracIceTrial, &
  !$omp& mLayerEnthalpyPrime, mLayerVolFracLiqPrime, mLayerVolFracIcePrime, mLayerNrgTrial, mLayerNrgPrime, &
  !$omp& mLayerMatricHeadLiqTrial, mLayerMatricHeadLiqPrime)

  call sizeScratch(1,nLayers,mLayerEnthalpyTrial, mLayerVolFracWatTrial, mLayerVolFracLiqTrial, &
                  &mLayerVolFracIceTrial, mLayerEnthalpyPrime, mLayerVolFracLiqPrime, mLayerVolFracIcePrime, &
                  &mLayerNrgTrial, mLayerNrgPrime)
  call sizeScratch(1,nSoil,mLayerMatricHeadLiqTrial, mLayerMatricHeadLiqPrime)

  ! --------------------------------------------------------------------------------------------------------------------------------
  ! association to variables in the data structures
  ! --------------------------------------------------------------------------------------------------------------------------------
  associate(&
    ! model decisions
    ixNrgConserv              => model_decisions(iLookDECISIONS%nrgConserv)%iDecision      ,& ! intent(in):  [i4b]    choice of variable in either energy backward Euler residual or IDA state variable
    ! soil parameters
    theta_sat                 => mpar_data%var(iLookPARAM%theta_sat)%dat                   ,& ! intent(in):  [dp(:)]  soil porosity (-)
    specificStorage           => mpar_data%var(iLookPARAM%specificStorage)%dat(1)          ,& ! intent(in):  [dp]     specific storage coefficient (m-1)
    ! canopy and layer depth
    canopyDepth               => diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1)         ,& ! intent(in):  [dp   ]  canopy depth (m)
    mLayerDepth               => prog_data%var(iLookPROG%mLayerDepth)%dat                  ,& ! intent(in):  [dp(:)]  depth of each layer in the layer domains (m)
    ! model state variables from the start of the data window in case of no water state in glacier ice layers
    mLayerVolFracWat          => prog_data%var(iLookPROG%mLayerVolFracWat)%dat             ,& ! intent(in):  [dp(:)] volumetric fraction of total water (-)
    mLayerVolFracLiq          => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat             ,& ! intent(in):  [dp(:)] volumetric fraction of liquid water (-)
    mLayerVolFracIce          => prog_data%var(iLookPROG%mLayerVolFracIce)%dat             ,& ! intent(in):  [dp(:)] volumetric fraction of ice (-)
    mLayerMatricHead          => prog_data%var(iLookPROG%mLayerMatricHead)%dat             ,& ! intent(in):  [dp(:)] total water matric potential (m)
    ! model diagnostic variables, will be updated before used
    scalarFracLiqVeg          => diag_data%var(iLookDIAG%scalarFracLiqVeg)%dat(1)          ,& ! intent(in):  [dp]     fraction of liquid water on vegetation (-)
    scalarSfcMeltPond         => diag_data%var(iLookDIAG%scalarSfcMeltPond)%dat(1)         ,& ! intent(in):  [dp]     ponded water caused by melt of the "snow without a layer" (kg m-2)
    mLayerFracLiq             => diag_data%var(iLookDIAG%mLayerFracLiq)%dat                ,& ! intent(in):  [dp(:)]  fraction of liquid water in each snow, lake, or glce layer (-)
    ! soil compression
    scalarSoilCompress        => diag_data%var(iLookDIAG%scalarSoilCompress)%dat(1)        ,& ! intent(in):  [dp]     total change in storage associated with compression of the soil matrix (kg m-2 s-1)
    mLayerCompress            => diag_data%var(iLookDIAG%mLayerCompress)%dat               ,& ! intent(in):  [dp(:)]  change in volumetric water content due to compression of soil (s-1)
    ! derivatives
    dTheta_dTkCanopy          => deriv_data%var(iLookDERIV%dTheta_dTkCanopy)%dat(1)        ,& ! intent(in):  [dp]     derivative of volumetric liquid water content w.r.t. temperature
    dVolTot_dPsi0             => deriv_data%var(iLookDERIV%dVolTot_dPsi0)%dat              ,& ! intent(in):  [dp(:)]  derivative in total water content w.r.t. total water matric potential
    dCompress_dPsi            => deriv_data%var(iLookDERIV%dCompress_dPsi)%dat             ,& ! intent(in):  [dp(:)]  derivative in compressibility w.r.t. matric head (m-1)
    mLayerdTheta_dTk          => deriv_data%var(iLookDERIV%mLayerdTheta_dTk)%dat           ,& ! intent(in):  [dp(:)]  derivative of volumetric liquid water content w.r.t. temperature
    mLayerdTheta_dPsi         => deriv_data%var(iLookDERIV%mLayerdTheta_dPsi)%dat          ,& ! intent(in):  [dp(:)] derivative of volumetric liquid water content w.r.t. matric potential
    dVolHtCapBulk_dPsi0       => deriv_data%var(iLookDERIV%dVolHtCapBulk_dPsi0)%dat        ,& ! intent(out): [dp(:)]  derivative in bulk heat capacity w.r.t. matric potential
    dVolHtCapBulk_dTheta      => deriv_data%var(iLookDERIV%dVolHtCapBulk_dTheta)%dat       ,& ! intent(out): [dp(:)]  derivative in bulk heat capacity w.r.t. volumetric water content
    dVolHtCapBulk_dCanWat     => deriv_data%var(iLookDERIV%dVolHtCapBulk_dCanWat)%dat(1)   ,& ! intent(out): [dp]     derivative in bulk heat capacity w.r.t. volumetric water content
    dVolHtCapBulk_dTk         => deriv_data%var(iLookDERIV%dVolHtCapBulk_dTk)%dat          ,& ! intent(out): [dp(:)]  derivative in bulk heat capacity w.r.t. temperature
    dVolHtCapBulk_dTkCanopy   => deriv_data%var(iLookDERIV%dVolHtCapBulk_dTkCanopy)%dat(1) ,& ! intent(out): [dp]     derivative in bulk heat capacity w.r.t. temperature
    dThermalC_dWatAbove       => deriv_data%var(iLookDERIV%dThermalC_dWatAbove)%dat        ,& ! intent(out): [dp(:)]  derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dWatBelow       => deriv_data%var(iLookDERIV%dThermalC_dWatBelow)%dat        ,& ! intent(out): [dp(:)]  derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dTempAbove      => deriv_data%var(iLookDERIV%dThermalC_dTempAbove)%dat       ,& ! intent(out): [dp(:)]  derivative in the thermal conductivity w.r.t. energy state in the layer above
    dThermalC_dTempBelow      => deriv_data%var(iLookDERIV%dThermalC_dTempBelow)%dat       ,& ! intent(out): [dp(:)]  derivative in the thermal conductivity w.r.t. energy state in the layer above
    dCm_dPsi0                 => deriv_data%var(iLookDERIV%dCm_dPsi0)%dat                  ,& ! intent(out): [dp(:)]  derivative in heat capacity w.r.t. matric potential (J kg-1 K-1)
    dCm_dTk                   => deriv_data%var(iLookDERIV%dCm_dTk)%dat                    ,& ! intent(out): [dp(:)]  derivative in heat capacity w.r.t. temperature (J kg-1 K-2)
    dCm_dTkCanopy             => deriv_data%var(iLookDERIV%dCm_dTkCanopy)%dat(1)           ,& ! intent(out): [dp   ]  derivative in heat capacity w.r.t. canopy temperature (J kg-1 K-2)
    ! mapping
    ixMapFull2Subset          => indx_data%var(iLookINDEX%ixMapFull2Subset)%dat            ,& ! intent(in):  [i4b(:)] mapping of full state vector to the state subset
    ixControlVolume           => indx_data%var(iLookINDEX%ixControlVolume)%dat             ,& ! intent(in):  [i4b(:)] index of control volume for different domains (veg, snow, soil)
    ! heat capacity
    heatCapVegTrial           => diag_data%var(iLookDIAG%scalarBulkVolHeatCapVeg)%dat(1)   ,& ! intent(out): [dp]     volumetric heat capacity of vegetation canopy
    mLayerHeatCapTrial        => diag_data%var(iLookDIAG%mLayerVolHtCapBulk)%dat           ,& ! intent(out): [dp(:)]  heat capacity for snow and soil
    ! Cm
    scalarCanopyCmTrial       => diag_data%var(iLookDIAG%scalarCanopyCm)%dat(1)            ,& ! intent(out): [dp]    Cm for vegetation canopy (J kg-1)
    mLayerCmTrial             => diag_data%var(iLookDIAG%mLayerCm)%dat                      & ! intent(out): [dp(:)] Cm for each layer (J m-3)
  ) ! association to variables in the data structures
    ! --------------------------------------------------------------------------------------------------------------------------------
    ! initialize error control
    err=0; message="eval8summaWithPrime/"

    ! check the feasibility of the solution only if not inside Sundials solver
    feasible=.true.
    if (.not.insideSUN) then
      call checkFeas(&
                    ! input
                    stateVec,                   & ! intent(in):    model state vector (mixed units)
                    mpar_data,                  & ! intent(in):    model parameters
                    prog_data,                  & ! intent(in):    model prognostic variables for a local HRU
                    indx_data,                  & ! intent(in):    indices defining model states and layers
                    ixNrgConserv.ne.closedForm, & ! intent(in):    flag to indicate if we are using enthalpy as state variable
                    ! output: feasibility
                    feasible,                   & ! intent(inout): flag to denote the feasibility of the solution
                  ! output: error control
                    err,cmessage)                 ! intent(out):   error control

      ! early return for non-feasible solutions
      if(.not.feasible)then
        fluxVec(:) = realMissing
        resVec(:)  = quadMissing
        message=trim(message)//trim(cmessage)//'non-feasible'
        return
      end if
    end if ! ( feasibility check )

    if(ixNrgConserv == enthalpyFormAN .or. ixNrgConserv == enthalpyForm)then ! use enthalpy as state variable, do not need state terms but do need flux term
      updateStateCp = .false.
      updateFluxCp  = .true.
      needStateCm   = .false.
    else if(ixNrgConserv == closedForm)then ! have a choice, temperature the state variable
      updateStateCp = updateCp_closedForm
      updateFluxCp  = updateCp_closedForm
      needStateCm   = needCm_closedForm
    else
      message=trim(message)//'unknown choice of variable in energy conservation backward Euler residual'
      err=1; return
    end if

    ! Canopy layer can disappear even without splitting (snow burial), so need to take last values
    if(ixNrgConserv== enthalpyFormAN .or. ixNrgConserv == enthalpyForm)then ! use state variable as enthalpy, need to compute temperature
      scalarCanopyNrgTrial = scalarCanopyEnthalpyTrial
    else ! use state variable as temperature
      scalarCanopyNrgTrial = scalarCanopyTempTrial
    endif !(choice of how conservation of energy is implemented)
    ! glacier ice layers may have water state that does not change, so need to take values from the start of the data window
    mLayerVolFracWatTrial     = mLayerVolFracWat
    mLayerVolFracLiqTrial     = mLayerVolFracLiq
    mLayerVolFracIceTrial     = mLayerVolFracIce

   ! Placeholder: if we decide to use splitting, we need to pass all values of the state variables from the end of the previous time step (not from start of data window)
    scalarCanairNrgTrial      = realMissing
    scalarCanopyLiqTrial      = realMissing
    scalarCanopyIceTrial      = realMissing
    mLayerNrgTrial            = realMissing
    mLayerMatricHeadTrial     = mLayerMatricHead ! a soil layer with no water state keeps its head
    mLayerMatricHeadLiqTrial  = realMissing
    scalarAquiferStorageTrial = realMissing

    ! extract states from the state vector
    call varExtract(&
                    ! input
                    stateVec,                  & ! intent(in):    model state vector (mixed units)
                    indx_data,                 & ! intent(in):    indices defining model states and layers
                    ! output: variables for the vegetation canopy
                    scalarCanairNrgTrial,      & ! intent(inout): trial value of energy of the canopy air space, temperature (K) or enthalpy (J m-3)
                    scalarCanopyNrgTrial,      & ! intent(inout): trial value of energy of the vegetation canopy, temperature (K) or enthalpy (J m-3)
                    scalarCanopyWatTrial,      & ! intent(inout): trial value of canopy total water (kg m-2)
                    scalarCanopyLiqTrial,      & ! intent(inout): trial value of canopy liquid water (kg m-2)
                    ! output: variables for the layer domains
                    mLayerNrgTrial,            & ! intent(inout): trial vector of energy, temperature (K) or enthalpy (J m-3)
                    mLayerVolFracWatTrial,     & ! intent(inout): trial vector of volumetric total water content (-)
                    mLayerVolFracLiqTrial,     & ! intent(inout): trial vector of volumetric liquid water content (-)
                    mLayerMatricHeadTrial,     & ! intent(inout): trial vector of total water matric potential (m)
                    mLayerMatricHeadLiqTrial,  & ! intent(inout): trial vector of liquid water matric potential (m)
                    ! output: variables for the aquifer
                    scalarAquiferStorageTrial, & ! intent(inout):   trial value of storage of water in the aquifer (m)
                    ! output: error control
                    err,cmessage)               ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)

    ! Placeholder: if we decide to use splitting, we need to pass all the previous values of the state variables
    scalarCanairNrgPrime      = 0._rkind
    scalarCanopyNrgPrime      = 0._rkind
    scalarCanopyWatPrime      = 0._rkind
    scalarCanopyLiqPrime      = 0._rkind
    scalarCanopyIcePrime      = 0._rkind
    mLayerNrgPrime            = 0._rkind
    mLayerVolFracWatPrime     = 0._rkind
    mLayerVolFracLiqPrime     = 0._rkind
    mLayerVolFracIcePrime     = 0._rkind
    mLayerMatricHeadPrime     = 0._rkind
    mLayerMatricHeadLiqPrime  = 0._rkind
    scalarAquiferStoragePrime = 0._rkind

    call varExtract(&
                  ! input
                  stateVecPrime,             & ! intent(in):    derivative of model state vector (mixed units)
                  indx_data,                 & ! intent(in):    indices defining model states and layers
                  ! output: variables for the vegetation canopy
                  scalarCanairNrgPrime,      & ! intent(inout): derivative of energy of the canopy air space, temperature (K s-1) or enthalpy (W m-3)
                  scalarCanopyNrgPrime,      & ! intent(inout): derivative of energy of the vegetation canopy, temperature (K s-1) or enthalpy (W m-3)
                  scalarCanopyWatPrime,      & ! intent(inout): derivative of canopy total water (kg m-2 s-1)
                  scalarCanopyLiqPrime,      & ! intent(inout): derivative of canopy liquid water (kg m-2 s-1)
                  ! output: variables for the layer domains
                  mLayerNrgPrime,            & ! intent(inout): derivative of energy of each layer, temperature (K s-1) or enthalpy (W m-3)
                  mLayerVolFracWatPrime,     & ! intent(inout): derivative of volumetric total water content (s-1)
                  mLayerVolFracLiqPrime,     & ! intent(inout): derivative of volumetric liquid water content (s-1)
                  mLayerMatricHeadPrime,     & ! intent(inout): derivative of total water matric potential (m s-1)
                  mLayerMatricHeadLiqPrime,  & ! intent(inout): derivative of liquid water matric potential (m s-1)
                  ! output: variables for the aquifer
                  scalarAquiferStoragePrime, & ! intent(inout): derivative of storage of water in the aquifer (m s-1)
                  ! output: error control
                  err,cmessage)                ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)

    if(ixNrgConserv== enthalpyFormAN .or. ixNrgConserv == enthalpyForm)then ! use state variable as enthalpy, need to compute temperature
      scalarCanairEnthalpyTrial = scalarCanairNrgTrial
      scalarCanopyEnthalpyTrial = scalarCanopyNrgTrial
      mLayerEnthalpyTrial       = mLayerNrgTrial
      scalarCanairEnthalpyPrime = scalarCanairNrgPrime
      scalarCanopyEnthalpyPrime = scalarCanopyNrgPrime
      mLayerEnthalpyPrime       = mLayerNrgPrime
      ! do not use these variables
      scalarCanairTempPrime = realMissing
      scalarCanopyTempPrime = realMissing
      mLayerTempPrime       = realMissing
    else ! use state variable as temperature
      scalarCanairTempTrial = scalarCanairNrgTrial
      scalarCanopyTempTrial = scalarCanopyNrgTrial
      mLayerTempTrial       = mLayerNrgTrial
      scalarCanairTempPrime = scalarCanairNrgPrime
      scalarCanopyTempPrime = scalarCanopyNrgPrime
      mLayerTempPrime       = mLayerNrgPrime
      ! do not use these variables
      scalarCanairEnthalpyTrial = realMissing
      scalarCanopyEnthalpyTrial = realMissing
      mLayerEnthalpyTrial       = realMissing
      scalarCanairEnthalpyPrime = realMissing
      scalarCanopyEnthalpyPrime = realMissing
      mLayerEnthalpyPrime       = realMissing     
    endif !(choice of how conservation of energy is implemented)

    ! update diagnostic variables and derivatives
    ! NOTE: if we are using enthalpy as a state variable, currently all *TempPrime, *IcePrime, and *LiqPrime are set to realMissing
    !       This possibly could cause problems (?) if we use splitting, but we are not using splitting at the moment
    call updatDiagnWithPrime(&
                    ! input
                    ixNrgConserv.ne.closedForm,   & ! intent(in):    flag if need to update temperature from enthalpy
                    ixNrgConserv==enthalpyForm,   & ! intent(in):    flag to use the lookup table for soil temperature-enthalpy
                    .true.,                       & ! intent(in):    flag if computing for Jacobian update
                    .false.,                      & ! intent(in):    flag to adjust temperature to account for the energy
                    mpar_data,                    & ! intent(in):    model parameters for a local HRU
                    indx_data,                    & ! intent(in):    indices defining model states and layers
                    prog_data,                    & ! intent(in):    model prognostic variables for a local HRU
                    diag_data,                    & ! intent(inout): model diagnostic variables for a local HRU
                    deriv_data,                   & ! intent(inout): derivatives in model fluxes w.r.t. relevant state variables
                    lookup_data,                  & ! intent(in):    lookup table data structure
                    ! input: enthalpy state variables  
                    scalarCanairEnthalpyTrial,    & ! intent(in):    trial value for enthalpy of the canopy air space (J m-3)
                    scalarCanopyEnthalpyTrial,    & ! intent(in):    trial value for enthalpy of the vegetation canopy (J m-3)
                    mLayerEnthalpyTrial,          & ! intent(in):    trial vector of enthalpy of each layer (J m-3)                      
                    ! output: variables for the vegetation canopy
                    scalarCanairTempTrial,        & ! intent(inout): trial value of canopy air space temperature (K)
                    scalarCanopyTempTrial,        & ! intent(inout): trial value of canopy temperature (K)
                    scalarCanopyWatTrial,         & ! intent(inout): trial value of canopy total water (kg m-2)
                    scalarCanopyLiqTrial,         & ! intent(inout): trial value of canopy liquid water (kg m-2)
                    scalarCanopyIceTrial,         & ! intent(inout): trial value of canopy ice content (kg m-2)
                    scalarCanopyTempPrime,        & ! intent(inout): trial value of time derivative canopy temperature (K s-1)
                    scalarCanopyWatPrime,         & ! intent(inout): trial value of time derivative canopy total water (kg m-2 s-1)
                    scalarCanopyLiqPrime,         & ! intent(inout): trial value of time derivative canopy liquid water (kg m-2 s-1)
                    scalarCanopyIcePrime,         & ! intent(inout): trial value of time derivative canopy ice content (kg m-2 s-1)
                    ! output: variables for the layer domains
                    mLayerTempTrial,              & ! intent(inout): trial vector of layer temperature (K)
                    mLayerVolFracWatTrial,        & ! intent(inout): trial vector of volumetric total water content (-)
                    mLayerVolFracLiqTrial,        & ! intent(inout): trial vector of volumetric liquid water content (-)
                    mLayerVolFracIceTrial,        & ! intent(inout): trial vector of volumetric ice water content (-)
                    mLayerMatricHeadTrial,        & ! intent(inout): trial vector of total water matric potential (m)
                    mLayerMatricHeadLiqTrial,     & ! intent(inout): trial vector of liquid water matric potential (m)
                    mLayerTempPrime,              & ! intent(inout): trial vector of time derivative layer temperature (K s-1)
                    mLayerVolFracWatPrime,        & ! intent(inout): trial vector of time derivative volumetric total water content (s-1)
                    mLayerVolFracLiqPrime,        & ! intent(inout): trial vector of time derivative volumetric liquid water content (s-1)
                    mLayerVolFracIcePrime,        & ! intent(inout): trial vector of time derivative volumetric ice water content (s-1)
                    mLayerMatricHeadPrime,        & ! intent(inout): trial vector of time derivative total water matric potential (m s-1)
                    mLayerMatricHeadLiqPrime,     & ! intent(inout): trial vector of time derivative liquid water matric potential (m s-1)
                    ! output: error control
                    err,cmessage)                   ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if  ! (check for errors)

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
                  err,cmessage)                  ! intent(out):  error control
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

      ! recompute multiplier of state vector
      call stateMultiplier(&
                    ! inpu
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
                    .false.,                   & ! intent(in):    do not check longwave balance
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

    firstSplitOper = .false. ! after call computFlux once in dt, no longer firstSplitOper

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
      call soilCmpresPrime(&
                      ! input:
                      ixTop,ixBot,                            & ! intent(in):    top and bottom defining desired layers
                      mLayerMatricHeadPrime(1:nSoil),         & ! intent(in):    matric head at the start of the time step (m s-1)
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
    if (insideSUN)then
      dt1 = 1._qp ! always 1 for IDA since using Prime derivatives

      call computResidWithPrime(&
                       ! input: model control
                      dt1,                        & ! intent(in):  length of the residual time step (seconds)
                      nSnow,                      & ! intent(in):  number of snow layers
                      nLake,                      & ! intent(in):  number of lake layers
                      nSoil,                      & ! intent(in):  number of soil layers
                      nLayers,                    & ! intent(in):  total number of layers
                      ixNrgConserv.ne.closedForm, & ! intent(in):  flag if enthalpy is state variable
                      ! input: flux vectors
                      sMul,                       & ! intent(in):  state vector multiplier (used in the residual calculations)
                      fluxVec,                    & ! intent(in):  flux vector
                      ! input: state variables (already disaggregated into scalars and vectors)
                      scalarCanairTempPrime,      & ! intent(in):  prime value for the temperature of the canopy air space (K s-1)
                      scalarCanopyTempPrime,      & ! intent(in):  prime value for the temperature of the vegetation canopy (K s-1)
                      scalarCanopyWatPrime,       & ! intent(in):  prime value for the water on the vegetation canopy (kg m-2 s-1)
                      mLayerTempPrime,            & ! intent(in):  prime vector of the temperature of each layer (K s-1)
                      scalarAquiferStoragePrime,  & ! intent(in):  prime value for storage of water in the aquifer (m s-1)
                      ! input: diagnostic variables defining the liquid water and ice content (function of state variables)
                      scalarCanopyIcePrime,       & ! intent(in):  prime value for the ice on the vegetation canopy (kg m-2 s-1)
                      scalarCanopyLiqPrime,       & ! intent(in):  prime value for the liq on the vegetation canopy (kg m-2 s-1)
                      mLayerVolFracIcePrime,      & ! intent(in):  prime vector of the volumetric ice in each layer (s-1)
                      mLayerVolFracWatPrime,      & ! intent(in):  prime vector of the volumetric water in each layer (s-1)
                      mLayerVolFracLiqPrime,      & ! intent(in):  prime vector of the volumetric liq in each layer (s-1)
                      ! input: enthalpy terms
                      scalarCanopyCmTrial,        & ! intent(in):  Cm for vegetation canopy (J kg-1)
                      mLayerCmTrial,              & ! intent(in):  Cm for each layer (J m-3)
                      scalarCanairEnthalpyPrime,  & ! intent(in):  prime value for the enthalpy of the canopy air space (W m-3)
                      scalarCanopyEnthalpyPrime,  & ! intent(in):  prime value for the of enthalpy of the vegetation canopy (W m-3)
                      mLayerEnthalpyPrime,        & ! intent(in):  prime vector of the of enthalpy of each layer (W m-3)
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

    else ! currently not using residuals outside Sundials!
      dt1 = 1._qp
    endif

  ! end association with the information in the data structures
  end associate

end subroutine eval8summaWithPrime


! **********************************************************************************************************
! public function eval8summa4ida: compute the residual vector F(t,y,y') required for IDA solver
! **********************************************************************************************************
! Return values:
!    0 = success,
!    1 = recoverable error,
!   -1 = non-recoverable error
! ----------------------------------------------------------------
integer(c_int) function eval8summa4ida(tres, sunvec_y, sunvec_yp, sunvec_r, user_data) &
      result(ierr) bind(C,name='eval8summa4ida')

  !======= Inclusions ===========
  use, intrinsic :: iso_c_binding
  use fsundials_core_mod
  use fnvector_serial_mod
  use type4ida

  !======= Declarations =========
  implicit none

  ! calling variables
  real(rkind), value          :: tres             ! current time         t
  type(N_Vector)              :: sunvec_y         ! solution N_Vector    y
  type(N_Vector)              :: sunvec_yp        ! derivative N_Vector  y'
  type(N_Vector)              :: sunvec_r         ! residual N_Vector    F(t,y,y')
  type(c_ptr), value          :: user_data        ! user-defined data

  ! pointers to data in SUNDIALS vectors
  type(data4ida), pointer     :: eqns_data        ! equations data
  real(rkind), pointer        :: stateVec(:)      ! solution vector
  real(rkind), pointer        :: stateVecPrime(:) ! derivative vector
  real(rkind), pointer        :: rVec(:)          ! residual vector
  logical(lgt)                :: feasible         ! feasibility of state vector
  integer(i4b)                :: iState           ! index of state
  !======= Internals ============

  ! get equations data from user-defined data
  call c_f_pointer(user_data, eqns_data)

  ! get data arrays from SUNDIALS vectors
  stateVec(1:eqns_data%nState)  => FN_VGetArrayPointer(sunvec_y)
  stateVecPrime(1:eqns_data%nState) => FN_VGetArrayPointer(sunvec_yp)
  rVec(1:eqns_data%nState)  => FN_VGetArrayPointer(sunvec_r)

  ! compute the flux and the residual vector for a given state vector
  call eval8summaWithPrime(&
                ! input: model control
                eqns_data%dt,                            & ! intent(in):    data step
                eqns_data%nSnow,                         & ! intent(in):    number of snow layers
                eqns_data%nLake,                         & ! intent(in):    number of lake layers
                eqns_data%nSoil,                         & ! intent(in):    number of soil layers
                eqns_data%nGlce,                         & ! intent(in):    number of glacier ice layers
                eqns_data%nLayers,                       & ! intent(in):    number of layers
                .true.,                                  & ! intent(in):    inside SUNDIALS solver
                eqns_data%firstSubStep,                  & ! intent(in):    flag to indicate if we are processing the first sub-step
                eqns_data%firstFluxCall,                 & ! intent(inout): flag to indicate if we are processing the first flux call
                eqns_data%firstSplitOper,                & ! intent(inout): flag to indicate if we are processing the first flux call in a splitting operation
                eqns_data%computeVegFlux,                & ! intent(in):    flag to indicate if we need to compute fluxes over vegetation
                eqns_data%scalarSolution,                & ! intent(in):    flag to indicate the scalar solution
                ! input: state vectors
                stateVec,                                & ! intent(in):    model state vector
                stateVecPrime,                           & ! intent(in):    model state vector
                eqns_data%sMul,                          & ! intent(inout): state vector multiplier (used in the residual calculations)
                ! input: data structures
                eqns_data%model_decisions,               & ! intent(in):    model decisions
                eqns_data%lookup_data,                   & ! intent(in):    lookup data
                eqns_data%type_data,                     & ! intent(in):    type of vegetation and soil
                eqns_data%mpar_data,                     & ! intent(in):    model parameters
                eqns_data%forc_data,                     & ! intent(in):    model forcing data
                eqns_data%bvar_data,                     & ! intent(in):    average model variables for the entire basin
                eqns_data%prog_data,                     & ! intent(in):    model prognostic variables for a local HRU
                ! input-output: data structures
                eqns_data%indx_data,                     & ! intent(inout): index data
                eqns_data%diag_data,                     & ! intent(inout): model diagnostic variables for a local HRU
                eqns_data%flux_data,                     & ! intent(inout): model fluxes for a local HRU (initial flux structure)
                eqns_data%deriv_data,                    & ! intent(inout): derivatives in model fluxes w.r.t. relevant state variables
                ! input-output: values needed in case canopy gets buried
                eqns_data%scalarCanopyEnthalpyTrial,     & ! intent(inout): trial value for enthalpy of the vegetation canopy (J m-3)
                eqns_data%scalarCanopyTempTrial,         & ! intent(inout): trial value for temperature of the vegetation canopy (K), also used to start enthalpy calculations
                eqns_data%scalarCanopyWatTrial,          & ! intent(inout): trial value for total water content of the vegetation canopy (kg m-2)
                ! output: new values of variables needed in data window outside of internal IDA for rootfinding and to start enthalpy calculations
                eqns_data%mLayerTempTrial,               & ! intent(inout): trial vector of layer temperature (K)
                eqns_data%mLayerMatricHeadTrial,         & ! intent(out):   trial value for total water matric potential (m)
                ! output: new prime values of variables needed in data window outside of internal IDA
                eqns_data%scalarCanopyTempPrime,         & ! intent(out):   prime value for temperature of the vegetation canopy (K s-1)
                eqns_data%scalarCanopyWatPrime,          & ! intent(out):   prime value for total water content of the vegetation canopy (kg m-2 s-1)
                eqns_data%mLayerTempPrime,               & ! intent(out):   prime vector of temperature of each layer (K s-1)
                eqns_data%mLayerMatricHeadPrime,         & ! intent(out):   prime vector of matric head of each layer (m s-1)
                eqns_data%mLayerVolFracWatPrime,         & ! intent(out):   prime vector of volumetric total water content of each layer (s-1)
                ! input-output: baseflow
                eqns_data%ixSaturation,                  & ! intent(inout): index of the lowest saturated layer
                eqns_data%dBaseflow_dWat,                & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                eqns_data%dBaseflow_dTk,                 & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                 ! output: flux and residual vectors
                feasible,                                & ! intent(out):   flag to denote the feasibility of the solution always true inside SUNDIALS
                eqns_data%fluxVec,                       & ! intent(out):   flux vector
                eqns_data%resSink,                       & ! intent(out):   additional (sink) terms on the RHS of the state equation
                rVec,                                    & ! intent(out):   residual vector
                eqns_data%err,eqns_data%message)           ! intent(out):   error control
  if(eqns_data%err > 0)then; eqns_data%message=trim(eqns_data%message); ierr=-1; return; endif
  if(eqns_data%err < 0)then; eqns_data%message=trim(eqns_data%message); ierr=1; return; endif

  ! save residual and return success
  do iState=1,eqns_data%nState
    eqns_data%resVec(iState) = rVec(iState)
  end do
  ierr = 0
  return

end function eval8summa4ida


end module eval8summaWithPrime_module

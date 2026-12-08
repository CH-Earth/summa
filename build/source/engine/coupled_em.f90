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

module coupled_em_module

! data types
USE nr_type
USE data_types,only:&
                    var_i,               & ! x%var(:)                (i4b)
                    var_d,               & ! x%var(:)                (rkind)
                    var_ilength,         & ! x%var(:)%dat            (i4b)
                    var_dlength,         & ! x%var(:)%dat            (rkind)
                    zLookup                ! x%z(:)%var(:)%lookup(:) (rkind)

! constants
USE multiconst,only:&
                    Tfreeze,      & ! temperature at freezing              (K)
                    LH_fus,       & ! latent heat of fusion                (J kg-1)
                    LH_sub,       & ! latent heat of sublimation           (J kg-1)
                    iden_ice,     & ! intrinsic density of ice             (kg m-3)
                    iden_water      ! intrinsic density of liquid water    (kg m-3)
USE globalData,only: verySmall      ! a small number

! named variables for parent structures
USE var_lookup,only:iLookDECISIONS         ! named variables for elements of the decision structure
USE var_lookup,only:iLookPROG              ! named variables for structure elements
USE var_lookup,only:iLookDIAG              ! named variables for structure elements
USE var_lookup,only:iLookFLUX              ! named variables for structure elements
USE var_lookup,only:iLookPARAM             ! named variables for structure elements
USE var_lookup,only:iLookINDEX             ! named variables for structure elements
USE var_lookup,only:iLookFORCE             ! named variables for structure elements
USE globalData,only:iname_snow             ! named variables for snow
USE globalData,only:iname_soil             ! named variables for soil
USE globalData,only:iname_glce             ! named variables for glacier ice
USE globalData,only:iname_lake             ! named variables for lake

! named variables for child structures
USE var_lookup,only:childFLUX_MEAN

! metadata
USE globalData,only:flux_meta              ! metadata on the model fluxes
USE globalData,only:indx_meta              ! metadata on the model index variables
USE globalData,only:diag_meta              ! metadata on the model diagnostic variables
USE globalData,only:prog_meta              ! metadata on the model prognostic variables
USE globalData,only:averageFlux_meta       ! metadata on the timestep-average model flux structure

! global data
USE globalData,only:data_step              ! length of time steps for the outermost timeloop
USE globalData,only:model_decisions        ! model decision structure
USE globalData,only:globalPrintFlag        ! the global print flag
USE globalData,only:realMissing            ! missing real number
USE globalData,only:maxSnowLayers          ! maximum number of snow layers
USE globalData,only:maxLakeLayers          ! maximum number of lake layers
USE globalData,only:maxGlceLayers          ! maximum number of glacier ice layers
USE globalData,only:icefrz_mult            ! freezing curve scaling factor multipier of snow to ice, closer to a step function since ice does not hold water

! look-up values for the maximum interception capacity
USE mDecisions_module,only:       &
 stickySnow,                      & ! maximum interception capacity an increasing function of temerature
 lightSnow                          ! maximum interception capacity an inverse function of new snow density

! look-up values for the groundwater parameterization
USE mDecisions_module,only:       &
 qbaseTopmodel,                   & ! TOPMODEL-ish baseflow parameterization
 bigBucket,                       & ! a big bucket (lumped aquifer model)
 noExplicit                         ! no explicit groundwater parameterization

! look-up values for the spatial representation of groundwater
USE mDecisions_module,only:       &
 localColumn                     ,& ! separate groundwater representation in each local soil column
 singleBasin                        ! single groundwater store over the entire basin

! look-up values for the numerical method
USE mDecisions_module,only:       &
 homegrown                       ,& ! homegrown backward Euler solution based on concepts from numerical recipes
 kinsol                          ,& ! SUNDIALS backward Euler solution using Kinsol
 ida                                ! SUNDIALS solution using IDA

! look-up values for the choice of variable in energy equations (BE residual or IDA state variable)
USE mDecisions_module,only:       &
 closedForm,                      & ! use temperature with closed form heat capacity
 enthalpyForm,                    & ! use enthalpy with soil temperature-enthalpy lookup tables
 enthalpyFormAN                     ! use enthalpy with soil temperature-enthalpy analytical solution


! privacy
implicit none
private
public::coupled_em

! temporary structures of coupled_em, kept per thread for reuse: one set per combination of snow, lake, soil and glacier ice layers at the start of the step
integer(i4b),parameter  :: nWork=32                   ! number of sets kept per thread
type :: coupled_em_work
  integer(i4b)      :: nLayers(4)=-1                   ! snow, lake, soil and glacier ice layers the set was allocated for
  integer(i8b)      :: lastUse=0                       ! call count at the last use of the set
  type(var_ilength) :: indx_temp
  type(var_dlength) :: prog_temp,diag_temp,flux_mean,flux_inner
end type coupled_em_work
type(coupled_em_work),target :: work(nWork)           ! cached sets
integer(i8b)                 :: nWorkCall=0           ! calls to coupled_em on this thread
!$omp threadprivate(work, nWorkCall)
contains


! ************************************************************************************************
! public subroutine coupled_em: run the coupled energy-mass model for one timestep
! ************************************************************************************************
subroutine coupled_em(&
                      ! model control
                      hruId,             & ! intent(in):    hruId
                      dt_init,           & ! intent(inout): used to initialize the size of the sub-step
                      dt_init_factor,    & ! intent(in):    Used to adjust the length of the timestep in the event of a failure
                      computeVegFlux,    & ! intent(inout): flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
                      fracJulDay,        & ! intent(in):    fractional julian days since the start of year
                      yearLength,        & ! intent(in):    number of days in the current year
                      ! data structures (input)
                      type_data,         & ! intent(in):    local classification of soil veg etc. for each HRU
                      attr_data,         & ! intent(in):    local attributes for each HRU
                      forc_data,         & ! intent(in):    model forcing data
                      mpar_data,         & ! intent(in):    model parameters
                      bvar_data,         & ! intent(in):    basin-average variables
                      lookup_data,       & ! intent(in):    lookup tables
                      ! data structures (input-output)
                      indx_data,         & ! intent(inout): model indices
                      prog_data,         & ! intent(inout): prognostic variables for a local HRU
                      diag_data,         & ! intent(inout): diagnostic variables for a local HRU
                      flux_data,         & ! intent(inout): model fluxes for a local HRU
                      ! error control
                      err,message)         ! intent(out):   error control
  ! structure allocations
  USE allocspace_module,only:allocLocal                         ! allocate local data structures
  USE allocspace_module,only:resizeData                         ! clone a data structure
  ! simulation of fluxes and residuals given a trial state vector
  USE soil_utils_module,only:liquidHead                         ! compute the liquid water matric potential
  ! preliminary subroutines
  USE vegPhenlgy_module,only:vegPhenlgy                         ! compute vegetation phenology
  USE vegNrgFlux_module,only:wettedFrac                         ! compute wetted fraction of the canopy (used in sw radiation fluxes)
  USE snowLakeGlceAlbedo_module,only:snowLakeGlceAlbedo         ! compute snow albedo
  USE vegSWavRad_module,only:vegSWavRad                         ! compute canopy sw radiation fluxes
  USE canopySnow_module,only:canopySnow                         ! compute interception and unloading of snow from the vegetation canopy
  USE volicePack_module,only:newsnwfall                         ! compute change in the top snow layer due to throughfall and unloading
  USE volicePack_module,only:volicePack                         ! merge and sub-divide snow layers, if necessary
  USE layerMerge_module,only:firnToIce                          ! turn firn at the bottom of the snow on glacier ice into glacier ice
  USE layerDivide_module,only:layerDivide                       ! sub-divide layers if they are too thick
  USE thermConductivity_module,only:init_thermConductivity      ! compute initialthermal conductivity of soil and snow layers  
  USE heat_Cp_Cm_module,only:init_heatCapacity                  ! compute initial heat capacity (Cp)
  ! the model solver
  USE indexState_module,only:indexState                         ! define indices for all model state variables and layers
  USE opSplittin_module,only:opSplittin                         ! solve the system of thermodynamic and hydrology equations for a given substep
  USE time_utils_module,only:elapsedSec                         ! calculate the elapsed time
  ! additional subroutines
  USE tempAdjust_module,only:tempAdjust                         ! adjust snow temperature associated with new snowfall
  USE var_derive_module,only:calcHeight                         ! module to calculate height at layer interfaces and layer mid-point
  USE snowGlceDepth_module,only:snowGlceDepth                   ! compute snow/glce depth
  USE convertEnthalpyTemp_module,only:T2enthTemp_veg            ! convert temperature to enthalpy for vegetation
  USE convertEnthalpyTemp_module,only:T2enthTemp_cas            ! convert temperature to enthalpy for the canopy air space
  USE convertEnthalpyTemp_module,only:T2enthTemp_snLaGl         ! convert temperature to enthalpy for snow, lake, and ice
  USE convertEnthalpyTemp_module,only:T2enthTemp_soil           ! convert temperature to enthalpy for soil
  USE convertEnthalpyTemp_module,only:enthTemp_or_enthalpy      ! add phase change terms to delta temperature component of enthalpy or vice versa
  implicit none
  ! -------------------------------------------------------------------------------------------------------------------------
  ! * dummy variables
  ! -------------------------------------------------------------------------------------------------------------------------
  ! input-output: control
  integer(i8b),intent(in)              :: hruId                    ! hruId
  real(rkind),intent(inout)            :: dt_init                  ! used to initialize the size of the sub-step
  integer(i4b),intent(in)              :: dt_init_factor           ! Used to adjust the length of the timestep in the event of a failure
  logical(lgt),intent(inout)           :: computeVegFlux           ! flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
  real(rkind),intent(in)               :: fracJulDay               ! fractional julian days since the start of year
  integer(i4b),intent(in)              :: yearLength               ! number of days in the current year
  ! data structures (input)
  type(var_i),intent(in)               :: type_data                ! type of vegetation and soil
  type(var_d),intent(in)               :: attr_data                ! spatial attributes
  type(var_d),intent(in)               :: forc_data                ! model forcing data
  type(var_dlength),intent(in)         :: mpar_data                ! model parameters
  type(var_dlength),intent(in)         :: bvar_data                ! basin-average model variables
  type(zLookup),intent(in)             :: lookup_data              ! lookup tables
  ! data structures (input-output)
  type(var_ilength),intent(inout)      :: indx_data                ! state vector geometry
  type(var_dlength),intent(inout)      :: prog_data                ! prognostic variables for a local HRU
  type(var_dlength),intent(inout)      :: diag_data                ! diagnostic variables for a local HRU
  type(var_dlength),intent(inout)      :: flux_data                ! model fluxes for a local HRU
  ! error control
  integer(i4b),intent(out)             :: err                      ! error code
  character(*),intent(out)             :: message                  ! error message
  ! =========================================================================================================================
  ! local variables
  character(len=256)                   :: cmessage                 ! error message
  integer(i4b)                         :: nSnow                    ! number of snow layers
  integer(i4b)                         :: nLake                    ! number of lake layers
  integer(i4b)                         :: nSoil                    ! number of soil layers
  integer(i4b)                         :: nGlce                    ! number of glacier ice layers
  integer(i4b)                         :: nLayers                  ! total number of layers
  integer(i4b)                         :: nState                   ! total number of state variables
  real(rkind)                          :: dtSave                   ! length of last input model whole sub-step (seconds)
  real(rkind)                          :: numStepsSave             ! solver steps counted before the coupled step (-)
  real(rkind)                          :: dt_sub                   ! length of model sub-step (seconds)
  real(rkind)                          :: dt_wght                  ! weight applied to model sub-step (dt_sub/data_step)
  real(rkind)                          :: dt_solv                  ! seconds in the data step that have been completed
  real(rkind)                          :: dtMultiplier             ! time step multiplier (-) based on what happenned in "opSplittin"
  real(rkind)                          :: minstep,maxstep          ! minimum and maximum time step length (seconds)
  real(rkind)                          :: maxstep_op               ! maximum time step length (seconds) to run opSplittin over
  real(rkind)                          :: whole_step               ! step the surface pond drainage and sublimation calculated over
  integer(i4b)                         :: nsub                     ! number of substeps
  integer(i4b)                         :: nsub_success             ! number of successful substeps
  logical(lgt)                         :: computeVegFluxOld        ! flag to indicate if we are computing fluxes over vegetation on the previous sub step
  logical(lgt)                         :: includeAquifer           ! flag to denote that an aquifer is included
  logical(lgt)                         :: modifiedLayers           ! flag to denote that snow layers were modified
  logical(lgt)                         :: modifiedVegState         ! flag to denote that vegetation states were modified
  integer(i4b)                         :: maxSnowIceLayers         ! maximum number of snow/firn/ice layers
  integer(i4b)                         :: nRoots                   ! number of soil layers that contain roots
  real(rkind),allocatable              :: rootDepthLayer(:)        ! root-zone thickness of each root layer (m)
  real(rkind)                          :: exposedVAI               ! exposed vegetation area index
  real(rkind)                          :: dCanopyWetFraction_dWat  ! derivative in wetted fraction w.r.t. canopy total water (kg-1 m2)
  real(rkind)                          :: dCanopyWetFraction_dT    ! derivative in wetted fraction w.r.t. canopy temperature (K-1)
  real(rkind),parameter                :: varNotUsed1=-9999._rkind ! variables used to calculate derivatives (not needed here)
  real(rkind),parameter                :: varNotUsed2=-9999._rkind ! variables used to calculate derivatives (not needed here)
  integer(i4b)                         :: iLayer,jLayer            ! index of model layers
  real(rkind)                          :: superflousSub            ! superflous sublimation (kg m-2 s-1)
  real(rkind)                          :: superflousNrg            ! superflous energy that cannot be used for sublimation (W m-2 [J m-2 s-1])
  integer(i4b)                         :: ixSolution               ! solution method used by opSplittin
  logical(lgt)                         :: firstSubStep             ! flag to denote if the first time step
  logical(lgt)                         :: stepFailure              ! flag to denote the need to reduce length of the coupled step and try again
  logical(lgt)                         :: tooMuchMelt              ! flag to denote that there was too much melt in a given time step
  logical(lgt)                         :: tooMuchSublim            ! flag to denote that there was too much sublimation in a given time step
  logical(lgt)                         :: doLayerMerge             ! flag to denote the need to merge snow layers
  logical(lgt),parameter               :: backwardsCompatibility=.false.  ! flag to denote a desire to ensure backwards compatibility with previous branches
  logical(lgt)                         :: checkMassBalance_ds      ! flag to check the mass balance over the data step
  type(var_ilength),pointer            :: indx_temp                ! temporary model index variables saved only on outer loop
  type(var_dlength),pointer            :: prog_temp                ! temporary model prognostic variables
  type(var_dlength),pointer            :: diag_temp                ! temporary model diagnostic variables
  real(rkind),allocatable              :: mLayerVolFracIceInit(:)  ! initial vector for volumetric fraction of ice (-)
  logical(lgt)                         :: noVeg                    ! flag to denote that there is no vegetation (lake or glacier)
  real(rkind)                          :: frz_scale_use            ! scaling parameter for the snow or glce freezing curve (K-1)
  real(rkind)                          :: glceReduceLiq            ! liquid water squeezed out of glacier ice layers (m s-1)
  ! check SWE
  real(rkind)                          :: oldSWE                   ! SWE at the start of the substep
  real(rkind)                          :: delSWE                   ! change in SWE over the subtep
  real(rkind)                          :: innerEffRainfall         ! inner step average effective rainfall into snow (kg m-2 s-1)
  real(rkind)                          :: effRainfall              ! timestep-average effective rainfall into snow (kg m-2 s-1)
  real(rkind)                          :: effSnowfall              ! effective snowfall (kg m-2 s-1)
  real(rkind)                          :: sfcMeltPond              ! surface melt pond (kg m-2)
  real(rkind)                          :: massBalance              ! mass balance error (kg m-2)
  ! energy fluxes
  integer(i4b)                         :: iSoil                    ! index of soil layers
  type(var_dlength),pointer            :: flux_mean                ! timestep-average model fluxes for a local HRU
  type(var_dlength),pointer            :: flux_inner               ! inner step average model fluxes for a local HRU
  integer(i4b)                         :: iWork,jWork              ! index of the set of temporary structures
  real(rkind),allocatable              :: meanSoilCompress(:)      ! timestep-average soil compression by layer
  real(rkind),allocatable              :: innerSoilCompress(:)     ! inner step average soil compression by layer
  ! sublimation sums over substep and means over data_step
  real(rkind)                          :: sumCanopySublimation     ! sum of sublimation from the vegetation canopy (kg m-2 s-1) over substep
  real(rkind)                          :: sumSnowSublimation       ! sum of sublimation from the snow surface (kg m-2 s-1) over substep
  real(rkind)                          :: sumLakeSublimation       ! sum of sublimation from the lake surface (kg m-2 s-1) over substep
  real(rkind)                          :: sumGlceSublimation       ! sum of sublimation from the ice (lake or glacier) surface (kg m-2 s-1) over substep
  real(rkind)                          :: groundSublimation        ! sublimation from the ground (kg m-2 s-1)
  real(rkind)                          :: averageSnowSublimation   ! timestep-average sublimation from the snow surface (kg m-2 s-1)
  real(rkind)                          :: averageLakeSublimation   ! timestep-average sublimation from the lake ice surface (kg m-2 s-1)
  real(rkind)                          :: averageGlceSublimation   ! timestep-average sublimation from the glacier ice surface (kg m-2 s-1)
  real(rkind)                          :: sumLatHeatCanopyEvap     ! sum of latent heat flux for evaporation from the canopy to the canopy air space (W m-2) over substep
  real(rkind)                          :: sumSenHeatCanopy         ! sum of sensible heat flux from the canopy to the canopy air space (W m-2) over substep
  real(rkind)                          :: meanCanopySublimation    ! timestep-average sublimation from the vegetation canopy (kg m-2 s-1)
  real(rkind)                          :: meanLatHeatCanopyEvap    ! timestep-average latent heat flux for evaporation from the canopy to the canopy air space (W m-2)
  real(rkind)                          :: meanSenHeatCanopy        ! timestep-average sensible heat flux from the canopy to the canopy air space (W m-2)
  ! balance checks
  logical(lgt)                         :: bal_veg                  ! flag to denote if computed a vegetation balance
  logical(lgt)                         :: balNrg(4),balMass(4)     ! flags to denote if computed an energy or water balance (snow, lake, soil, glacier)
  logical(lgt)                         :: bal_aq                   ! flag to denote if computed an aquifer balance
  integer(i4b)                         :: iDom                     ! layer domain (1 snow, 2 lake, 3 soil, 4 glacier)
  real(rkind)                          :: domSum(2,4),domDepth(2,4) ! depth-weighted energy (1) and water (2) balance sums and their depths (m) per layer domain
  integer(i4b)                         :: iVar                     ! loop through model variables
  real(rkind)                          :: delCanWat                ! change in canopy water (kg m-2)
  real(rkind)                          :: delLakeWat               ! change in lake water (kg m-2)
  real(rkind)                          :: balanceSoilCompress      ! total soil compression (kg m-2)
  real(rkind)                          :: scalarCanopyWatBalError  ! water balance error for the vegetation canopy (kg m-2)
  real(rkind)                          :: scalarSoilWatBalError    ! water balance error (kg m-2)
  real(rkind)                          :: scalarInitCanopyLiq      ! initial liquid water on the vegetation canopy (kg m-2)
  real(rkind)                          :: scalarInitCanopyIce      ! initial ice          on the vegetation canopy (kg m-2)
  real(rkind)                          :: balanceCanopyWater0      ! total water stored in the vegetation canopy at the start of the step (kg m-2)
  real(rkind)                          :: balanceSoilWater0        ! total soil storage at the start of the step (kg m-2)
  real(rkind)                          :: balanceGlceWE0           ! total glacier ice storage at the start of the step (kg m-2)
  real(rkind)                          :: balanceGlceWE            ! total glacier ice storage at the end of the step (kg m-2)
  real(rkind)                          :: balanceSoilInflux        ! input to the soil zone
  real(rkind)                          :: balanceSoilBaseflow      ! output from the soil zone
  real(rkind)                          :: balanceSoilDrainage      ! output from the soil zone
  real(rkind)                          :: balanceSoilET            ! output from the soil zone
  real(rkind)                          :: balanceAquifer0          ! total aquifer storage at the start of the step (kg m-2)
  real(rkind)                          :: balanceAquifer1          ! total aquifer storage at the end of the step (kg m-2)
  real(rkind)                          :: innerBalance(4)          ! inner step balances for domain with one layer
  real(rkind)                          :: meanBalance(12)          ! timestep-average balances for domains
  real(rkind),allocatable              :: innerBalanceLayerMass(:) ! inner step balances for domain with multiple layers
  real(rkind),allocatable              :: innerBalanceLayerNrg(:)  ! inner step balances for domain with multiple layers
  ! test balance checks
  logical(lgt),parameter               :: printBalance=.false.     ! flag to print the balance checks
  real(rkind),allocatable              :: liqSnowInit(:)           ! volumetric liquid water content of snow at the start of the time step
  real(rkind),allocatable              :: liqLakeInit(:)           ! volumetric liquid water content of lakes at the start of the time step
  real(rkind),allocatable              :: liqSoilInit(:)           ! soil moisture at the start of the time step
  real(rkind),allocatable              :: liqGlceInit(:)           ! volumetric liquid water content of glacier ice at the start of the time step
  ! timing information
  integer(kind=8)                      :: count_rate               ! clock rate
  integer(kind=8)                      :: i_start, i_end           ! start and end time
  real                                 :: elapsed_time             ! elapsed time
  real(rkind)                          :: mean_step_dt_sub         ! mean solution step for the sub-step
  real(rkind)                          :: sumStepSize              ! sum solution step for the data step
  ! outer loop control
  integer(i4b)                         :: be_steps                 ! number of substeps for a BE solver
  logical(lgt)                         :: firstInnerStep           ! flag to denote if the first time step in maxstep subStep
  logical(lgt)                         :: lastInnerStep            ! flag to denote if the last time step in maxstep subStep
  logical(lgt)                         :: do_outer                 ! flag to denote if doing the outer steps surrounding the call to opSplittin
  real(rkind)                          :: dt_solvInner             ! seconds in the maxstep subStep that have been completed
  logical(lgt),parameter               :: computNrgBalance_var=.true. ! flag to compute enthalpy, must have computNrgBalance true in varSubstep (will compute enthalpy for BE even if not using enthalpy formulation)
  logical(lgt)                         :: computeEnthalpy          ! flag to compute enthalpy regardless of the model decision
  logical(lgt)                         :: enthalpyStateVec         ! flag if enthalpy is a state variable (IDA)
  logical(lgt)                         :: use_lookup               ! flag to use the lookup table for soil enthalpy, otherwise use analytical solution
  real(rkind), allocatable             :: depthGlceTopLayer(:)     ! depth of the top glacier ice layers at the start of the time step (m)
  integer(i4b)                         :: noThetaChange            ! number of layers with no change in total water content (bottom layers)
  integer(i4b)                         :: nFirnToIce               ! number of firn layers turned into glacier ice
  ! ----------------------------------------------------------------------------------------------------------------------------------------------
  ! initialize error control
  err=0; message="coupled_em/"

  ! This is the start of a data step for a local HRU
  ! get the start time
  CALL system_clock(count_rate=count_rate)
  CALL system_clock(i_start)

  ! check that the decision is supported
  if(model_decisions(iLookDECISIONS%groundwatr)%iDecision==bigBucket .and. &
      model_decisions(iLookDECISIONS%spatial_gw)%iDecision/=localColumn)then
    message=trim(message)//'expect "spatial_gw" decision to equal localColumn when "groundwatr" decision is bigBucket'
    err=20; return
  endif

  ! check if the aquifer is included
  includeAquifer = (model_decisions(iLookDECISIONS%groundwatr)%iDecision==bigBucket)
  if (indx_data%var(iLookINDEX%nGlce)%dat(1) > 0) includeAquifer = .false. ! no aquifer in glacier domain

  ! firn at pore close-off becomes glacier ice before the step's storage is counted, so no balance sees the move
  call firnToIce(prog_data,diag_data,flux_data,indx_data,nFirnToIce,err,cmessage)
  if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

  ! initialize variables
  call initialize_coupled_em

  ! link canopy depth to the information in the data structure
  canopy: associate(&
    snowfrz_scale     => mpar_data%var(iLookPARAM%snowfrz_scale)%dat(1)    ,& ! scaling parameter for the snow freezing curve (K-1)
    canopyDepth       => diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1) ,& ! depth of the vegetation canopy (m) 
    specificHeatVeg   => mpar_data%var(iLookPARAM%specificHeatVeg)%dat(1)  ,& ! specific heat of vegetation (J kg-1 K-1)
    maxMassVegetation => mpar_data%var(iLookPARAM%maxMassVegetation)%dat(1) & ! maximum mass of vegetation (kg m-2)
    )

    ! define the first step and first and last inner steps
    firstSubStep = .true.
    firstInnerStep = .true.
    lastInnerStep = .false.

    ! use the set of temporary structures for these layer counts, else rebuild the least recently used set
    nWorkCall = nWorkCall + 1
    iWork = 0
    do jWork=1,nWork
      if(work(jWork)%nLayers(1)==nSnow .and. work(jWork)%nLayers(2)==nLake .and. work(jWork)%nLayers(3)==nSoil .and. work(jWork)%nLayers(4)==nGlce)then
        iWork = jWork; exit
      end if
    end do
    if(iWork==0)then
      iWork = 1
      do jWork=2,nWork
        if(work(jWork)%lastUse < work(iWork)%lastUse) iWork = jWork
      end do
      if(allocated(work(iWork)%flux_mean%var))  deallocate(work(iWork)%flux_mean%var)
      if(allocated(work(iWork)%flux_inner%var)) deallocate(work(iWork)%flux_inner%var)
      work(iWork)%nLayers = -1
    end if
    work(iWork)%lastUse = nWorkCall
    indx_temp => work(iWork)%indx_temp; prog_temp => work(iWork)%prog_temp
    diag_temp => work(iWork)%diag_temp; flux_mean => work(iWork)%flux_mean; flux_inner => work(iWork)%flux_inner

    ! create temporary data structures for prognostic variables
    call resizeData(prog_meta(:),prog_data,prog_temp,err=err,message=cmessage)
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

    ! create temporary data structures for diagnostic variables
    call resizeData(diag_meta(:),diag_data,diag_temp,err=err,message=cmessage)
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

    ! create temporary data structures for index variables
    call resizeData(indx_meta(:),indx_data,indx_temp,err=err,message=cmessage)
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

    ! allocate space for the local fluxes unless the set already holds them
    if(work(iWork)%nLayers(1)==-1)then
      call allocLocal(averageFlux_meta(:)%var_info,flux_mean,nSnow,nLake,nSoil,nGlce,0_i4b,err,cmessage)
      if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if
      call allocLocal(averageFlux_meta(:)%var_info,flux_inner,nSnow,nLake,nSoil,nGlce,0_i4b,err,cmessage)
      if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if
      work(iWork)%nLayers = [nSnow,nLake,nSoil,nGlce]
    end if

    ! initialize fluxes to average over data_step (averaged over substep in varSubstep)
    do iVar=1,size(averageFlux_meta)
      flux_mean%var(iVar)%dat(:) = 0._rkind
    end do

    ! associate local variables with information in the data structures
    associate(&
    ! model decisions
    ixNumericalMethod    => model_decisions(iLookDECISIONS%num_method)%iDecision     ,& ! choice of numerical solver
    ixNrgConserv         => model_decisions(iLookDECISIONS%nrgConserv)%iDecision     ,& ! choice of variable in either energy backward Euler residual or IDA state variable
    ! state variables in the vegetation canopy
    scalarCanopyLiq      => prog_data%var(iLookPROG%scalarCanopyLiq)%dat(1)          ,& ! canopy liquid water (kg m-2)
    scalarCanopyIce      => prog_data%var(iLookPROG%scalarCanopyIce)%dat(1)          ,& ! canopy ice content (kg m-2)
    ! state variables in the soil domain
    mLayerDepth          => prog_data%var(iLookPROG%mLayerDepth)%dat                 ,& ! depth of each soil layer (m)
    mLayerVolFracIce     => prog_data%var(iLookPROG%mLayerVolFracIce)%dat            ,& ! volumetric ice content in each soil layer (-)
    mLayerVolFracLiq     => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat            ,& ! volumetric liquid water content in each soil layer (-)
    scalarAquiferStorage => prog_data%var(iLookPROG%scalarAquiferStorage)%dat(1)     ,& ! aquifer storage (m)
    scalarTotalSoilIce   => diag_data%var(iLookDIAG%scalarTotalSoilIce)%dat(1)       ,& ! total ice in the soil column (kg m-2)
    scalarTotalSoilLiq   => diag_data%var(iLookDIAG%scalarTotalSoilLiq)%dat(1)       ,& ! total liquid water in the soil column (kg m-2)
    scalarTotalSoilWat   => diag_data%var(iLookDIAG%scalarTotalSoilWat)%dat(1)       ,& ! total water in the soil column (kg m-2)
    ! state variables in the glacier ice domain
    scalarGlceWE         => prog_data%var(iLookPROG%scalarGlceWE)%dat(1)              & ! glacier ice (not snow) water equivalent change over simulation (kg m-2)

    ) ! (association of local variables with information in the data structures

      ! identify the need to check the mass balance, both methods should work if tolerance coarse enough
      select case(ixNumericalMethod)
        case(ida);               checkMassBalance_ds = .false. ! IDA balance agreement levels are controlled by set tolerances
        case(kinsol, homegrown); checkMassBalance_ds = .true.  ! KINSOL or homegrown give finite difference dt_sub fluxes and were summed for an average flux
        case default; err=20;    message=trim(message)//'expect num_method to be ida, kinsol, or homegrown (or itertive, which is homegrown)'; return
      end select

      ! set the number of substeps for a BE solver
      be_steps = NINT(mpar_data%var(iLookPARAM%be_steps)%dat(1)) ! number of substeps for a BE solver
      if (be_steps < 1) then
        message=trim(message)//'expect be_steps to be greater than 0'
        err=20; return
      end if
      if (ixNumericalMethod == ida) be_steps = 1_i4b ! IDA does not use substeps

      ! set the flag to compute enthalpy, may want to have this true always if want to output enthalpy
      computeEnthalpy  = .false.
      enthalpyStateVec = .false.
      use_lookup       = .false.
      if(ixNumericalMethod.ne.ida)then
       if(ixNrgConserv.ne.closedForm .or. computNrgBalance_var) computeEnthalpy = .true. ! compute energy balance or need enthalpy in residual
      else ! enthalpy state variable only implemented for IDA, energy conserved in IDA without using enthTemp
       if(ixNrgConserv/=closedForm) enthalpyStateVec = .true. ! enthalpy as state variable
      endif
      if(ixNrgConserv==enthalpyForm) use_lookup = .true. ! use lookup tables for soil temperature-enthalpy instead of analytical solution

      ! save the liquid water and ice on the vegetation canopy
      scalarInitCanopyLiq = scalarCanopyLiq    ! initial liquid water on the vegetation canopy (kg m-2)
      scalarInitCanopyIce = scalarCanopyIce    ! initial ice          on the vegetation canopy (kg m-2)

      ! compute total soil moisture and ice at the *START* of the step (kg m-2)
      if(nSoil>0)then
        scalarTotalSoilLiq = sum(iden_water*mLayerVolFracLiq(nSnow+nLake+1:nSnow+nLake+nSoil)*mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))
        scalarTotalSoilIce = sum(iden_water*mLayerVolFracIce(nSnow+nLake+1:nSnow+nLake+nSoil)*mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))  ! NOTE: no expansion and hence use iden_water
      else
        scalarTotalSoilLiq = 0._rkind
        scalarTotalSoilIce = 0._rkind
      endif

      ! compute storage of water in the canopy, the soil layers, aquifer and the glce layers
      balanceCanopyWater0 = scalarCanopyLiq + scalarCanopyIce
      balanceSoilWater0 = scalarTotalSoilLiq + scalarTotalSoilIce
      balanceAquifer0 = scalarAquiferStorage*iden_water ! convert to kg m-2
      if(nGlce>0)then 
        balanceGlceWE0 = sum((iden_water*mLayerVolFracLiq(nSnow+nLake+nSoil+1:nLayers-noThetaChange)&
                            + iden_ice  *mLayerVolFracIce(nSnow+nLake+nSoil+1:nLayers-noThetaChange))&
                        * mLayerDepth(nSnow+nLake+nSoil+1:nLayers-noThetaChange))
      else
        balanceGlceWE0 = 0._rkind
      endif
      ! save liquid water content
      if(printBalance)then
        allocate(liqSnowInit(nSnow), liqLakeInit(nLake), liqSoilInit(nSoil), liqGlceInit(nGlce), stat=err)
        if(err/=0)then
          message=trim(message)//'unable to allocate space for the initial vectors'
          err=20; return
        endif
        if(nSnow>0) liqSnowInit = mLayerVolFracLiq(1:nSnow)
        if(nLake>0) liqLakeInit = mLayerVolFracLiq(nSnow+1:nSnow+nLake)
        if(nSoil>0) liqSoilInit = mLayerVolFracLiq(nSnow+nLake+1:nSnow+nLake+nSoil)
        if(nGlce>0) liqGlceInit = mLayerVolFracLiq(nSnow+nLake+nSoil+1:nLayers-noThetaChange)
      endif

    ! end association of local variables with information in the data structures
    end associate

    ! short-cut to the algorithmic control parameters
    ! NOTE - temporary assignment of minstep to foce something reasonable
    ! changing the maxstep parameter will make the outer and inner loop computations here in coupled_em happen more frequently
    ! changing the be_steps parameter will make the inner loop computations in opSplittin happen more frequently (e.g. be_steps = 32.0 give BE32)
    minstep = mpar_data%var(iLookPARAM%minstep)%dat(1)  ! minimum time step (s)
    maxstep = mpar_data%var(iLookPARAM%maxstep)%dat(1)  ! maximum time step (s)
    maxstep_op = mpar_data%var(iLookPARAM%maxstep)%dat(1)/be_steps  ! maximum time step (s) to run opSplittin over

    ! compute the number of layers with roots or layers that take infiltration
    if(nSoil>0)then
      nRoots = count(prog_data%var(iLookPROG%iLayerHeight)%dat(nSnow+nLake:(nSnow+nLake+nSoil-1)) < mpar_data%var(iLookPARAM%rootingDepth)%dat(1)-verySmall)
      if(nGlce>0) nRoots = nSoil ! if glacier ice exists, then all soil layers are considered to have roots
      if(nRoots==0)then
        message=trim(message)//'no roots within the soil profile'
        err=20; return
      end if
    endif

    ! define the foliage nitrogen factor
    diag_data%var(iLookDIAG%scalarFoliageNitrogenFactor)%dat(1) = 1._rkind  ! foliage nitrogen concentration (1.0 = saturated)

    ! save SWE
    oldSWE = prog_data%var(iLookPROG%scalarSWE)%dat(1)

    ! *** compute phenology...
    ! ------------------------

    ! compute the temperature of the root zone, only used as a diagnostic variable, not used in the model calculations
    if(nSoil>0)then
      ! root-zone layer thickness, the deepest root layer truncated at the rooting depth
      rootDepthLayer = prog_data%var(iLookPROG%mLayerDepth)%dat(nSnow+nLake+1:nSnow+nLake+nRoots)
      rootDepthLayer(nRoots) = min(rootDepthLayer(nRoots), mpar_data%var(iLookPARAM%rootingDepth)%dat(1) - sum(rootDepthLayer(1:nRoots-1)))
      diag_data%var(iLookDIAG%scalarRootZoneTemp)%dat(1) = sum(prog_data%var(iLookPROG%mLayerTemp)%dat(nSnow+nLake+1:nSnow+nLake+nRoots)*rootDepthLayer) / sum(rootDepthLayer)
    else
      diag_data%var(iLookDIAG%scalarRootZoneTemp)%dat(1) = realMissing
    endif

    ! remember if we compute the vegetation flux on the previous sub-step
    computeVegFluxOld = computeVegFlux

    noVeg = .false.  ! assume that vegetation exists
    if(nLake>0 .or. nGlce>0) noVeg = .true.  ! no vegetation if lake or glacier

    ! compute the exposed LAI and SAI and whether veg is buried by snow
    call vegPhenlgy(&
                    ! model control
                    nSnow,                       & ! intent(in):    number of snow layers
                    model_decisions,             & ! intent(in):    model decisions
                    fracJulDay,                  & ! intent(in):    fractional julian days since the start of year
                    yearLength,                  & ! intent(in):    number of days in the current year
                    noVeg,                       & ! intent(out):   flag to denote that no vegetation exists (lake or glacier)
                    ! input/output: data structures
                    type_data,                   & ! intent(in):    type of vegetation and soil
                    attr_data,                   & ! intent(in):    spatial attributes
                    mpar_data,                   & ! intent(in):    model parameters
                    prog_data,                   & ! intent(inout): model prognostic variables for a local HRU
                    diag_data,                   & ! intent(inout): model diagnostic variables for a local HRU
                    ! output
                    computeVegFlux,              & ! intent(out): flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
                    canopyDepth,                 & ! intent(out): canopy depth (m)
                    exposedVAI,                  & ! intent(out): exposed vegetation area index (m2 m-2)
                    err,cmessage)                  ! intent(out): error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

    ! check
    if(computeVegFlux)then
      if(canopyDepth < epsilon(canopyDepth))then
        message=trim(message)//'canopy depth is zero when computeVegFlux flag is .true.'
        err=20; return
      endif
    endif

    ! flag the case where number of vegetation states has changed
    modifiedVegState = (computeVegFlux.neqv.computeVegFluxOld)

    ! a buried canopy, and one just emerging from the snow, takes the air temperature rather than keeping the one it was buried with
    if(.not.noVeg .and. .not.(computeVegFlux .and. computeVegFluxOld))then
      prog_data%var(iLookPROG%scalarCanairTemp)%dat(1) = forc_data%var(iLookFORCE%airtemp)
      prog_data%var(iLookPROG%scalarCanopyTemp)%dat(1) = forc_data%var(iLookFORCE%airtemp)
      if(enthalpyStateVec .or. computeEnthalpy) &
        call T2enthTemp_cas(forc_data%var(iLookFORCE%airtemp), prog_data%var(iLookPROG%scalarCanairEnthalpy)%dat(1))
    end if

    ! *** compute wetted canopy area...
    ! ---------------------------------

    ! compute maximum canopy liquid water (kg m-2)
    diag_data%var(iLookDIAG%scalarCanopyLiqMax)%dat(1) = mpar_data%var(iLookPARAM%refInterceptCapRain)%dat(1)*exposedVAI

    ! compute maximum canopy ice content (kg m-2)
    ! NOTE 1: this is used to compute the snow fraction on the canopy, as used in *BOTH* the radiation AND canopy sublimation routines
    ! NOTE 2: this is a different variable than the max ice used in the throughfall (snow interception) calculations
    ! NOTE 3: use maximum per unit leaf area storage capacity for snow (kg m-2)
    select case(model_decisions(iLookDECISIONS%snowIncept)%iDecision)
      case(lightSnow);  diag_data%var(iLookDIAG%scalarCanopyIceMax)%dat(1) = exposedVAI*mpar_data%var(iLookPARAM%refInterceptCapSnow)%dat(1)
      case(stickySnow); diag_data%var(iLookDIAG%scalarCanopyIceMax)%dat(1) = exposedVAI*mpar_data%var(iLookPARAM%refInterceptCapSnow)%dat(1)*4._rkind
      case default; message=trim(message)//'unable to identify option for maximum branch interception capacity'; err=20; return
    end select ! identifying option for maximum branch interception capacity

    ! compute wetted fraction of the canopy
    ! NOTE: assume that the wetted fraction is constant over the substep for the radiation calculations
    if(computeVegFlux)then

      ! compute wetted fraction of the canopy
      call wettedFrac(&
                      ! input
                      .false.,                                                      & ! flag to denote if derivatives are required
                      (prog_data%var(iLookPROG%scalarCanopyTemp)%dat(1) < Tfreeze), & ! flag to denote if the canopy is frozen
                      varNotUsed1,                                                  & ! derivative in canopy liquid w.r.t. canopy temperature (kg m-2 K-1)
                      varNotUsed2,                                                  & ! fraction of liquid water on the canopy
                      prog_data%var(iLookPROG%scalarCanopyLiq)%dat(1),              & ! canopy liquid water (kg m-2)
                      prog_data%var(iLookPROG%scalarCanopyIce)%dat(1),              & ! canopy ice (kg m-2)
                      diag_data%var(iLookDIAG%scalarCanopyLiqMax)%dat(1),           & ! maximum canopy liquid water (kg m-2)
                      diag_data%var(iLookDIAG%scalarCanopyIceMax)%dat(1),           & ! maximum canopy ice content (kg m-2)
                      mpar_data%var(iLookPARAM%canopyWettingFactor)%dat(1),         & ! maximum wetted fraction of the canopy (-)
                      mpar_data%var(iLookPARAM%canopyWettingExp)%dat(1),            & ! exponent in canopy wetting function (-)
                      ! output
                      diag_data%var(iLookDIAG%scalarCanopyWetFraction)%dat(1),      & ! canopy wetted fraction (-)
                      dCanopyWetFraction_dWat,                                      & ! derivative in wetted fraction w.r.t. canopy liquid water content (kg-1 m2)
                      dCanopyWetFraction_dT,                                        & ! derivative in wetted fraction w.r.t. canopy liquid water content (kg-1 m2)
                      err,cmessage)
      if(err/=0)then; message=trim(message)//trim(cmessage); return; end if

    ! vegetation is completely buried by snow (or no veg exists at all)
    else
      diag_data%var(iLookDIAG%scalarCanopyWetFraction)%dat(1) = 0._rkind
      dCanopyWetFraction_dWat                                 = 0._rkind
      dCanopyWetFraction_dT                                   = 0._rkind
    end if

    ! *** compute snow, lake, ice albedo...
    ! --------------------------
    ! NOTE: this should be done before the radiation calculations
    ! NOTE: uses snowfall; should really use canopy throughfall + canopy unloading
    call snowLakeGlceAlbedo(&
                    ! input: model control
                    data_step,                   & ! intent(in): model time step (s)
                    (nSnow>0),                   & ! intent(in): logical flag to denote if snow is present
                    ! input/output: data structures
                    model_decisions,             & ! intent(in):    model decisions
                    mpar_data,                   & ! intent(in):    model parameters
                    flux_data,                   & ! intent(in):    model flux variables
                    diag_data,                   & ! intent(inout): model diagnostic variables for a local HRU
                    prog_data,                   & ! intent(inout): model prognostic variables for a local HRU
                    ! output: error control
                    err,cmessage)                  ! intent(out): error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

    ! *** compute canopy sw radiation fluxes...
    ! -----------------------------------------
    call vegSWavRad(&
                    data_step,                    & ! intent(in):    time step (s) -- only used in Noah-MP radiation, to compute albedo
                    nSnow,                        & ! intent(in):    number of snow layers
                    nLake,                        & ! intent(in):    number of lake layers
                    nSoil,                        & ! intent(in):    number of soil layers
                    nGlce,                        & ! intent(in):    number of glacier ice layers
                    nLayers,                      & ! intent(in):    total number of layers
                    computeVegFlux,               & ! intent(in):    logical flag to compute vegetation fluxes (.false. if veg buried by snow)
                    type_data,                    & ! intent(in):    type of vegetation and soil
                    mpar_data,                    & ! intent(in):    model parameters
                    prog_data,                    & ! intent(inout): model prognostic variables for a local HRU
                    diag_data,                    & ! intent(inout): model diagnostic variables for a local HRU
                    flux_data,                    & ! intent(inout): model flux variables
                    err,cmessage)                   ! intent(out):   error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

    ! *** compute canopy throughfall and unloading...
    ! -----------------------------------------------
    ! NOTE 1: this needs to be done before solving the energy and liquid water equations, to account for the heat advected with precipitation (and throughfall/unloading)
    ! NOTE 2: the unloading flux is computed using canopy drip (scalarCanopyLiqDrainage) from the previous time step
    ! this changes canopy ice
    call canopySnow(&
                    ! input: model control
                    data_step,                   & ! intent(in): time step (seconds)
                    exposedVAI,                  & ! intent(in): exposed vegetation area index (m2 m-2)
                    computeVegFlux,              & ! intent(in): flag to denote if computing energy flux over vegetation
                    ! input/output: data structures
                    model_decisions,             & ! intent(in):    model decisions
                    forc_data,                   & ! intent(in):    model forcing data
                    mpar_data,                   & ! intent(in):    model parameters
                    diag_data,                   & ! intent(in):    model diagnostic variables for a local HRU
                    prog_data,                   & ! intent(inout): model prognostic variables for a local HRU
                    flux_data,                   & ! intent(inout): model flux variables
                    ! output: error control
                    err,cmessage)                  ! intent(out): error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

    ! adjust canopy temperature to account for new snow
    if(computeVegFlux)then ! logical flag to compute vegetation fluxes (.false. if veg buried by snow)
      call tempAdjust(&
                      ! input: derived parameters
                      canopyDepth,                 & ! intent(in):    canopy depth (m)
                      ! input/output: data structures
                      mpar_data,                   & ! intent(in):    model parameters
                      prog_data,                   & ! intent(inout): model prognostic variables for a local HRU
                      diag_data,                   & ! intent(inout): model diagnostic variables for a local HRU
                      ! output: error control
                      err,cmessage)                  ! intent(out): error control
      if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

      ! change enthalpy based on new canopy temperature and water content, only if will need enthalpy for energy balance
      if(enthalpyStateVec .or. computeEnthalpy)then
        ! associate local variables with variables in the data structures
        enthalpyVeg: associate(&
          ! state variables in the vegetation canopy
          scalarCanopyTemp     => prog_data%var(iLookPROG%scalarCanopyTemp)%dat(1)     ,& ! canopy temperature (K)
          scalarCanopyEnthTemp => diag_data%var(iLookDIAG%scalarCanopyEnthTemp)%dat(1) ,& ! canopy temperature component of enthalpy (J m-3)
          scalarCanopyEnthalpy => prog_data%var(iLookPROG%scalarCanopyEnthalpy)%dat(1) ,& ! enthalpy of the vegetation canopy (J m-3)
          scalarCanopyLiq      => prog_data%var(iLookPROG%scalarCanopyLiq)%dat(1)      ,& ! mass of liquid water on the vegetation canopy (kg m-2)
          scalarCanopyIce      => prog_data%var(iLookPROG%scalarCanopyIce)%dat(1)       & ! mass of ice on the vegetation canopy (kg m-2)
          )  ! (associate local variables with model parameters)       
          call T2enthTemp_veg(&
                          canopyDepth,            & ! intent(in): canopy depth (m)
                          specificHeatVeg,        & ! intent(in): specific heat of vegetation (J kg-1 K-1)
                          maxMassVegetation,      & ! intent(in): maximum mass of vegetation (kg m-2)
                          snowfrz_scale,          & ! intent(in): scaling parameter for the snow freezing curve  (K-1)
                          scalarCanopyTemp,       & ! intent(in): canopy temperature (K)
                          (scalarCanopyLiq+scalarCanopyIce), & ! intent(in): canopy water content (kg m-2)
                          scalarCanopyEnthTemp)     ! intent(out): temperature component of enthalpy of the vegetation canopy (J m-3)
          scalarCanopyEnthalpy = scalarCanopyEnthTemp  - LH_fus * scalarCanopyIce/ canopyDepth ! new ice and/or temperature
        end associate enthalpyVeg
      end if ! (need to recalculate enthalpy state variable)
    end if ! if computing fluxes over vegetation

    ! initialize drainage and throughfall
    ! NOTE 1: this needs to be done before solving the energy and liquid water equations, to account for the heat advected with precipitation
    ! NOTE 2: this initialization needs to be done AFTER the call to canopySnow, since canopySnow uses canopy drip drom the previous time step
    if(.not.computeVegFlux)then
      flux_data%var(iLookFLUX%scalarThroughfallRain)%dat(1) = flux_data%var(iLookFLUX%scalarRainfall)%dat(1)
    else
      flux_data%var(iLookFLUX%scalarThroughfallRain)%dat(1) = 0._rkind
    end if
    flux_data%var(iLookFLUX%scalarCanopyLiqDrainage)%dat(1) = 0._rkind

    ! ****************************************************************************************************
    ! *** MAIN SOLVER ************************************************************************************
    ! ****************************************************************************************************

    ! initialize the length of the sub-step and counters
    whole_step = maxstep
    dt_solv       = 0._rkind   ! length of time step that has been completed (s)
    dt_solvInner  = 0._rkind   ! length of time step that has been completed (s) in whole_step subStep
    dt_init = min(data_step,whole_step,maxstep_op) / dt_init_factor  ! initial substep length (s)
    dt_sub = dt_init
    dtSave  = whole_step       ! length of whole substep

    ! initialize the number of sub-steps
    nsub = 0
    nsub_success = 0

    ! initialize if used a balance
    bal_veg = .false.
    balNrg  = .false.
    balMass = .false.
    bal_aq  = .false.

    ! loop through sub-steps
    substeps: do  ! continuous do statement with exit clause (alternative to "while")

      dt_sub = min(data_step,whole_step,maxstep_op,dt_sub) ! adjust for possible whole_step changes

      ! print progress
      if(globalPrintFlag)then
        write(*,'(a,1x,4(f13.5,1x))') ' start of step: dt_init, dt_sub, dt_solv, data_step: ', dt_init, dt_sub, dt_solv, data_step
        print*, 'stepFailure = ', stepFailure
        print*, 'before resizeData: nSnow, nLake, nSoil, nGlce = ', nSnow, nLake, nSoil, nGlce
      endif

      ! increment the number of sub-steps
      nsub = nsub+1

      ! resize the "indx_data" structure
      ! NOTE: this is necessary because the length of index variables depends on a given split
      !        --> the resize here is overwritten later (in indexSplit)
      !        --> admittedly ugly, and retained for now
      if(stepFailure)then ! resize temp to current data, later in code current data is set to lastInnerStep data
        call resizeData(indx_meta(:),indx_temp,indx_data,err=err,message=cmessage)
        if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
      endif

      ! check if on outer loop, always do outer if after failed step and on then on reduced whole_step
      do_outer = .false.
      if(stepFailure) firstInnerStep = .true.
      if(firstInnerStep) do_outer = .true.

      if(do_outer)then

        if(.not.stepFailure)then
          call resizeData(indx_meta(:),indx_data,indx_temp,err=err,message=cmessage)
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
        endif

        ! save/recover copies of index variables, temp saved on lastInnerStep, failed starts at lastInnerStep
        do iVar=1,size(indx_data%var)
          select case(stepFailure)
            case(.false.); indx_temp%var(iVar)%dat(:) = indx_data%var(iVar)%dat(:)
            case(.true.);  indx_data%var(iVar)%dat(:) = indx_temp%var(iVar)%dat(:)
          end select
        end do  ! looping through variables

        ! save/recover copies of prognostic variables
        do iVar=1,size(prog_data%var)
          select case(stepFailure)
            case(.false.); prog_temp%var(iVar)%dat(:) = prog_data%var(iVar)%dat(:)
            case(.true.);  prog_data%var(iVar)%dat(:) = prog_temp%var(iVar)%dat(:)
          end select
        end do  ! looping through variables

        ! save/recover copies of diagnostic variables
        do iVar=1,size(diag_data%var)
          select case(stepFailure)
            case(.false.); diag_temp%var(iVar)%dat(:) = diag_data%var(iVar)%dat(:)
            case(.true.);  diag_data%var(iVar)%dat(:) = diag_temp%var(iVar)%dat(:)
          end select
        end do  ! looping through variables

        ! *** merge/sub-divide snow/firn/ice layers...
        ! -----------------------------------
        maxSnowIceLayers = maxSnowLayers
        if (nSnow==0)then
          if (nLake>0)then
            maxSnowIceLayers = maxLakeLayers ! merging lake ice layers
          else 
            if (nGlce>0) maxSnowIceLayers = maxGlceLayers ! merging glacier ice layers
          end if
        end if
        call volicePack(&
                        ! input/output: model data structures
                        maxSnowIceLayers,           & ! intent(in):    maximum number of snow/firn/ice layers
                        doLayerMerge,               & ! intent(in):    flag to force merge of snow layers
                        model_decisions,            & ! intent(in):    model decisions
                        mpar_data,                  & ! intent(in):    model parameters
                        lookup_data,                & ! intent(in):    lookup tables
                        indx_data,                  & ! intent(inout): type of each layer
                        prog_data,                  & ! intent(inout): model prognostic variables for a local HRU
                        diag_data,                  & ! intent(inout): model diagnostic variables for a local HRU
                        flux_data,                  & ! intent(inout): model fluxes for a local HRU
                        ! output
                        modifiedLayers,             & ! intent(out): flag to denote that layers were modified
                        err,cmessage)                 ! intent(out): error control
        if(err/=0)then; err=55; message=trim(message)//trim(cmessage); return; end if

        ! save the number of layers
        nSnow   = indx_data%var(iLookINDEX%nSnow)%dat(1)
        nLake   = indx_data%var(iLookINDEX%nLake)%dat(1)
        nSoil   = indx_data%var(iLookINDEX%nSoil)%dat(1)
        nGlce   = indx_data%var(iLookINDEX%nGlce)%dat(1)
        nLayers = indx_data%var(iLookINDEX%nLayers)%dat(1)

        ! compute the indices for the model state variables
        if(firstSubStep .or. modifiedVegState .or. modifiedLayers)then
          call indexState(computeVegFlux,                    & ! intent(in):    flag to denote if computing the vegetation flux
                          includeAquifer,                    & ! intent(in):    flag to denote if included the aquifer
                          nSnow,nLake,nSoil,nGlce,nLayers,   & ! intent(in):    number of layers, and total number of layers
                          indx_data,                         & ! intent(inout): indices defining model states and layers
                          err,cmessage)                        ! intent(out):   error control
          if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        end if

        ! get enthalpy from temperature if new layering
        if( (enthalpyStateVec .or. computeEnthalpy) .and. modifiedLayers )then
          ! associate local variables with variables in the data structures
          enthalpySnow: associate(&
            ! variables in the layer domains
            mLayerTemp           => prog_data%var(iLookPROG%mLayerTemp)%dat              ,& ! temperature (K)
            mLayerEnthTemp       => diag_data%var(iLookDIAG%mLayerEnthTemp)%dat          ,& ! temperature component of enthalpy (J m-3)
            mLayerEnthalpy       => prog_data%var(iLookPROG%mLayerEnthalpy)%dat          ,& ! enthalpy (J m-3)
            mLayerVolFracWat     => prog_data%var(iLookPROG%mLayerVolFracWat)%dat        ,& ! volumetric fraction of total water in each snow layer (-)
            mLayerVolFracLiq     => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat        ,& ! volumetric fraction of liquid water (-)
            mLayerVolFracIce     => prog_data%var(iLookPROG%mLayerVolFracIce)%dat        ,& ! volumetric fraction of ice in each snow layer (-)
            mLayerMatricHead     => prog_data%var(iLookPROG%mLayerMatricHead)%dat        ,& ! matric head (m)
            ! depth-varying soil parameters
            soil_dens_intr       => mpar_data%var(iLookPARAM%soil_dens_intr)%dat         ,& ! surface layer  intrinsic soil density (kg m-3)
            vGn_m                => diag_data%var(iLookDIAG%scalarVGn_m)%dat             ,& ! van Genutchen "m" parameter (-)
            vGn_n                => mpar_data%var(iLookPARAM%vGn_n)%dat                  ,& ! van Genutchen "n" parameter (-)
            vGn_alpha            => mpar_data%var(iLookPARAM%vGn_alpha)%dat              ,& ! van Genutchen "alpha" parameter (m-1)
            theta_sat            => mpar_data%var(iLookPARAM%theta_sat)%dat              ,& ! soil porosity (-)
            theta_res            => mpar_data%var(iLookPARAM%theta_res)%dat               & ! soil residual volumetric water content (-)
            )  ! (associate local variables with model parameters)    
            
            do jLayer=1,(nSnow+nLake+nGlce)
              if (jLayer<=nSnow+nLake)then
                iLayer = jLayer
                frz_scale_use = snowfrz_scale
                if (jLayer>nSnow) frz_scale_use = snowfrz_scale*icefrz_mult
              else
                iLayer = jLayer + nSoil
                frz_scale_use = snowfrz_scale*icefrz_mult
              end if
              mLayerVolFracWat(iLayer) = mLayerVolFracLiq(iLayer) + mLayerVolFracIce(iLayer)*(iden_ice/iden_water)
              ! compute enthalpy for snow and glacier ice layers
              call T2enthTemp_snLaGl(&
                           iLayer>nLayers-noThetaChange, & ! intent(in):  flag that no liquid water in layer
                           frz_scale_use,                & ! intent(in):  scaling parameter for the snow freezing curve  (K-1)
                           mLayerTemp(iLayer),           & ! intent(in):  layer temperature (K)
                           mLayerVolFracWat(iLayer),     & ! intent(in):  volumetric total water content (-)
                           mLayerEnthTemp(iLayer))         ! intent(out): temperature component of enthalpy of each snow layer (J m-3)
              mLayerEnthalpy(iLayer) = mLayerEnthTemp(iLayer) - iden_ice * LH_fus * mLayerVolFracIce(iLayer)
            end do  ! looping through snow, lake, glacier ice layers           
            do iLayer=(nSnow+nLake+1),(nSnow+nLake+nSoil)
              mLayerVolFracWat(iLayer) = mLayerVolFracLiq(iLayer) + mLayerVolFracIce(iLayer)
              ! compute enthalpy for soil layers
              iSoil = iLayer - nSnow - nLake
              call T2enthTemp_soil(&
                             use_lookup,                   & ! intent(in):  flag to use the lookup table for soil enthalpy
                             soil_dens_intr(iSoil),        & ! intent(in):  intrinsic soil density (kg m-3)
                             vGn_alpha(iSoil),vGn_n(iSoil),theta_sat(iSoil),theta_res(iSoil),vGn_m(iSoil), & ! intent(in): soil parameters
                             iSoil,                        & ! intent(in):  index of the control volume within the domain
                             lookup_data,                  & ! intent(in):  lookup table data structure
                             realMissing,                  & ! intent(in):  lower value of integral (not computed)
                             mLayerTemp(iLayer),           & ! intent(in):  layer temperature (K)
                             mLayerMatricHead(iSoil),      & ! intent(in):  matric head (m)
                             mLayerEnthTemp(iLayer),       & ! intent(out): temperature component of enthalpy soil layer (J m-3)
                             err,cmessage)                   ! intent(out): error control
              if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
              mLayerEnthalpy(iLayer) = mLayerEnthTemp(iLayer) - iden_water * LH_fus * mLayerVolFracIce(iLayer)
            end do  ! looping through soil layers
          end associate enthalpySnow
        end if ! (need to recalculate enthalpy state variable)

        ! recreate the temporary data structures
        ! NOTE: resizeData(meta, old, new, ..)
        if(modifiedVegState .or. modifiedLayers)then

          ! create temporary data structures for prognostic variables
          call resizeData(prog_meta(:),prog_data,prog_temp,copy=.true.,err=err,message=cmessage)
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

          ! create temporary data structures for diagnostic variables
          call resizeData(diag_meta(:),diag_data,diag_temp,copy=.true.,err=err,message=cmessage)
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

          ! create temporary data structures for index variables
          call resizeData(indx_meta(:),indx_data,indx_temp,copy=.true.,err=err,message=cmessage)
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

          do iVar=1,size(indx_data%var)
            select case(stepFailure)
              case(.false.); indx_temp%var(iVar)%dat(:) = indx_data%var(iVar)%dat(:)
              case(.true.);  indx_data%var(iVar)%dat(:) = indx_temp%var(iVar)%dat(:)
            end select
          end do  ! looping through variables

        endif  ! if modified the states

        ! define the number of state variables
        nState = indx_data%var(iLookINDEX%nState)%dat(1)

        ! *** compute diagnostic variables for each layer...
        ! --------------------------------------------------
        ! NOTE: this needs to be done AFTER volicePack, since layers may have been sub-divided and/or merged
        call init_heatCapacity(&
                        ! input: control variables
                        computeVegFlux,         & ! intent(in): flag to denote if computing the vegetation flux
                        diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1), & ! intent(in): canopy depth (m), send in specific value since diag_data may have changed
                        ! input/output: data structures
                        mpar_data,              & ! intent(in):    model parameters
                        indx_data,              & ! intent(in):    model layer indices
                        prog_data,              & ! intent(in):    model prognostic variables for a local HRU
                        diag_data,              & ! intent(inout): model diagnostic variables for a local HRU
                        ! output: error control
                        err,cmessage)             ! intent(out): error control
        if(err/=0)then; err=55; message=trim(message)//trim(cmessage); return; end if
        call init_thermConductivity(&
                          ! input/output: data structures
                          mpar_data,              & ! intent(in):    model parameters
                          indx_data,              & ! intent(in):    model layer indices
                          prog_data,              & ! intent(in):    model prognostic variables for a local HRU
                          diag_data,              & ! intent(inout): model diagnostic variables for a local HRU
                          ! output: error control
                          err,cmessage)             ! intent(out): error control
        if(err/=0)then; err=55; message=trim(message)//trim(cmessage); return; end if

        ! *** compute melt of the "snow without a layer"...
        ! -------------------------------------------------
        ! NOTE: forms a surface melt pond, which drains into the upper-most soil/lake/ice layer through the time step
        ! (check for the special case of "snow without a layer")
        ! this pond melts evenly over entire time of maxstep until it gets recomputed because based on SWE when computed
        if(nSnow==0) then
          call implctMelt(&
                          ! input/output: integrated snowpack properties
                          prog_data%var(iLookPROG%scalarSWE)%dat(1),               & ! intent(inout): snow water equivalent (kg m-2)
                          prog_data%var(iLookPROG%scalarSnowDepth)%dat(1),         & ! intent(inout): snow depth (m)
                          prog_data%var(iLookPROG%scalarSfcMeltPond)%dat(1),       & ! intent(out):   surface melt pond (kg m-2)
                          ! input/output: properties of the upper-most soil layer
                          prog_data%var(iLookPROG%mLayerTemp)%dat(nSnow+1),        & ! intent(inout): surface layer temperature (K)
                          prog_data%var(iLookPROG%mLayerDepth)%dat(nSnow+1),       & ! intent(inout): surface layer depth (m)
                          diag_data%var(iLookDIAG%mLayerVolHtCapBulk)%dat(nSnow+1),& ! intent(in):    surface layer volumetric heat capacity (J m-3 K-1)
                          ! output: error control
                          err,cmessage                                        ) ! intent(out): error control
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if
        endif

        ! save volumetric ice content at the start of the step
        ! NOTE: used for volumetric loss due to melt-freeze
        if (allocated(mLayerVolFracIceInit)) deallocate(mLayerVolFracIceInit) ! prep for potential size change
        allocate(mLayerVolFracIceInit(nLayers)); mLayerVolFracIceInit = prog_data%var(iLookPROG%mLayerVolFracIce)%dat

        ! make sure have consistent state variables to start, later done in updatDiagn
        ! associate local variables with information in the data structures
        init: associate(&
          ! depth-varying soil parameters
          soil_dens_intr          => mpar_data%var(iLookPARAM%soil_dens_intr)%dat           ,& ! intent(in):    [dp(:)]  intrinsic soil density (kg m-3)
          vGn_m                   => diag_data%var(iLookDIAG%scalarVGn_m)%dat               ,& ! intent(in):    [dp(:)]  van Genutchen "m" parameter (-)
          vGn_n                   => mpar_data%var(iLookPARAM%vGn_n)%dat                    ,& ! intent(in):    [dp(:)]  van Genutchen "n" parameter (-)
          vGn_alpha               => mpar_data%var(iLookPARAM%vGn_alpha)%dat                ,& ! intent(in):    [dp(:)]  van Genutchen "alpha" parameter (m-1)
          theta_sat               => mpar_data%var(iLookPARAM%theta_sat)%dat                ,& ! intent(in):    [dp(:)]  soil porosity (-)
          theta_res               => mpar_data%var(iLookPARAM%theta_res)%dat                ,& ! intent(in):    [dp(:)]  soil residual volumetric water content (-)
          ! variables in the vegetation canopy
          scalarCanopyIce         => prog_data%var(iLookPROG%scalarCanopyIce)%dat(1)        ,& ! intent(in):    [dp]     mass of ice on the vegetation canopy (kg m-2)
          scalarCanopyLiq         => prog_data%var(iLookPROG%scalarCanopyLiq)%dat(1)        ,& ! intent(in):    [dp]     mass of liquid water on the vegetation canopy (kg m-2)
          scalarCanopyWat         => prog_data%var(iLookPROG%scalarCanopyWat)%dat(1)        ,& ! intent(out):   [dp]     mass of total water on the vegetation canopy (kg m-2)
          ! variables in the layer domains
          mLayerVolFracIce        => prog_data%var(iLookPROG%mLayerVolFracIce)%dat          ,& ! intent(in):    [dp(:)]  volumetric fraction of ice (-)
          mLayerVolFracLiq        => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat          ,& ! intent(in):    [dp(:)]  volumetric fraction of liquid water (-)
          mLayerVolFracWat        => prog_data%var(iLookPROG%mLayerVolFracWat)%dat          ,& ! intent(out):   [dp(:)]  volumetric fraction of total water (-)
          mLayerMatricHead        => prog_data%var(iLookPROG%mLayerMatricHead)%dat          ,& ! intent(in):    [dp(:)]  matric head (m)
          mLayerMatricHeadLiq     => diag_data%var(iLookDIAG%mLayerMatricHeadLiq)%dat        & ! intent(out):   [dp(:)]  matric potential of liquid water (m)
          ) ! associations to variables in data structures

          ! compute the total water content in the vegetation canopy
          scalarCanopyWat = scalarCanopyLiq + scalarCanopyIce  ! kg m-2

          ! compute the total water content in layers, no ice expansion allowed for soil
          mLayerVolFracWat(1:nSnow+nLake) = mLayerVolFracLiq(1:nSnow+nLake) + mLayerVolFracIce(1:nSnow+nLake)*(iden_ice/iden_water)
          mLayerVolFracWat(nSnow+nLake+1:nSnow+nLake+nSoil) = mLayerVolFracLiq(nSnow+nLake+1:nSnow+nLake+nSoil) + mLayerVolFracIce(nSnow+nLake+1:nSnow+nLake+nSoil)
          mLayerVolFracWat(nSnow+nLake+nSoil+1:nLayers) = mLayerVolFracLiq(nSnow+nLake+nSoil+1:nLayers) + mLayerVolFracIce(nSnow+nLake+nSoil+1:nLayers)*(iden_ice/iden_water)

          ! compute enthalpy of the top layer if changed with surface melt pond
          if( (enthalpyStateVec .or. computeEnthalpy) .and. nSnow==0 .and. prog_data%var(iLookPROG%scalarSWE)%dat(1)>0._rkind)then 
            if (nLake>0 .or. (nLake==0 .and. nSoil==0 .and. nGlce>0))then
              call T2enthTemp_snLaGl(&
                       .false.,                                            & ! intent(in):  flag that no liquid water in layer, never true for top layer
                       snowfrz_scale*icefrz_mult,                          & ! intent(in):  scaling parameter for the lfreezing curve  (K-1)
                       prog_data%var(iLookPROG%mLayerTemp)%dat(nSnow+1),   & ! intent(in):  layer temperature (K)
                       mLayerVolFracWat(nSnow+1),                          & ! intent(in):  volumetric total water content (-)
                       diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(nSnow+1)) ! intent(out): temperature component of enthalpy of each layer (J m-3)
              prog_data%var(iLookPROG%mLayerEnthalpy)%dat(nSnow+1) = diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(nSnow+1) - iden_ice * LH_fus * mLayerVolFracIce(nSnow+1)
            elseif(nSoil>0)then
              call T2enthTemp_soil(&
                        use_lookup,                                                 & ! intent(in):  flag to use the lookup table for soil enthalpy
                        soil_dens_intr(1),                                          & ! intent(in):  intrinsic soil density (kg m-3)
                        vGn_alpha(1),vGn_n(1),theta_sat(1),theta_res(1),vGn_m(1),   & ! intent(in):  van Genutchen soil parameters
                        1_i4b,                                                      & ! intent(in):  index of the control volume within the domain
                        lookup_data,                                                & ! intent(in):  lookup table data structure
                        realMissing,                                                & ! intent(in):  lower value of integral (not computed)
                        prog_data%var(iLookPROG%mLayerTemp)%dat(nSnow+nLake+1),     & ! intent(in):  surface layer temperature (K)
                        mLayerMatricHead(1),                                        & ! intent(in):  surface layer matric head (m)
                        diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(nSnow+nLake+1), & ! intent(out): temperature component of enthalpy soil layer (J m-3)
                        err,cmessage)                                                 ! intent(out): error control
              if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
              prog_data%var(iLookPROG%mLayerEnthalpy)%dat(nSnow+nLake+1) = diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(nSnow+nLake+1) - iden_water * LH_fus * mLayerVolFracIce(nSnow+nLake+1)
            endif
          end if

          ! compute the liquid water matric potential (m)
          ! NOTE: include ice content as part of the solid porosity - major effect of ice is to reduce the pore size; ensure that effSat=1 at saturation
          ! (from Zhao et al., J. Hydrol., 1997: Numerical analysis of simultaneous heat and mass transfer...)
          do iSoil=1,nSoil
            call liquidHead(mLayerMatricHead(iSoil),mLayerVolFracLiq(nSnow+nLake+iSoil),mLayerVolFracIce(nSnow+nLake+iSoil), & ! input:  state variables
                      vGn_alpha(iSoil),vGn_n(iSoil),theta_sat(iSoil),theta_res(iSoil),vGn_m(iSoil),                    & ! input:  parameters
                      matricHeadLiq=mLayerMatricHeadLiq(iSoil),                                                        & ! output: liquid water matric potential (m)
                      err=err,message=cmessage)                                                                          ! output: error control
            if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
          end do  ! looping through soil layers (computing liquid water matric potential)

        end associate init

        ! correct increments (if need to redo inner step) and reset increment
        dt_solv = dt_solv - dt_solvInner
        dt_solvInner = 0._rkind
        lastInnerStep = .false.

        ! initialize sublimation sums to average over whole_step
        sumCanopySublimation = 0._rkind
        sumSnowSublimation   = 0._rkind
        sumLakeSublimation   = 0._rkind
        sumGlceSublimation   = 0._rkind
        sumLatHeatCanopyEvap = 0._rkind
        sumSenHeatCanopy     = 0._rkind
        ! initialize fluxes to average over whole_step (averaged over substep in varSubstep)
        do iVar=1,size(averageFlux_meta)
          flux_inner%var(iVar)%dat(:) = 0._rkind
        end do
        innerEffRainfall  = 0._rkind ! mean total effective rainfall over snow
        innerSoilCompress = 0._rkind ! mean total soil compression
        innerBalance = 0._rkind ! mean total balance array
        if (allocated(innerBalanceLayerNrg))  deallocate(innerBalanceLayerNrg)
        allocate(innerBalanceLayerNrg(nLayers)); innerBalanceLayerNrg = realMissing ! mean total balance of energy in layers, missing until a solve computes it
        if (allocated(innerBalanceLayerMass)) deallocate(innerBalanceLayerMass)    ! deallocate if already allocated to permit size change
        allocate(innerBalanceLayerMass(nLayers)); innerBalanceLayerMass = realMissing ! mean total balance of mass in layers, missing until a solve computes it
        sumStepSize= 0._rkind ! initialize the sum of the step sizes

      endif ! (do_outer loop)

      ! *** solve model equations...
      ! ----------------------------
      ! save input step
      dtSave = whole_step
      numStepsSave = diag_data%var(iLookDIAG%numSteps)%dat(1)

      ! a balance stays missing unless this solve has the state
      diag_data%var(iLookDIAG%balanceCasNrg)%dat(1)    = realMissing
      diag_data%var(iLookDIAG%balanceVegNrg)%dat(1)    = realMissing
      diag_data%var(iLookDIAG%balanceVegMass)%dat(1)   = realMissing
      diag_data%var(iLookDIAG%balanceAqMass)%dat(1)    = realMissing
      diag_data%var(iLookDIAG%balanceLayerNrg)%dat(:)  = realMissing
      diag_data%var(iLookDIAG%balanceLayerMass)%dat(:) = realMissing

      ! get the new solution
      call opSplittin(&
                      ! input: model control
                      nSnow,                                  & ! intent(in):    number of snow layers
                      nLake,                                  & ! intent(in):    number of lake layers
                      nSoil,                                  & ! intent(in):    number of soil layers
                      nGlce,                                  & ! intent(in):    number of glacier ice layers
                      nLayers,                                & ! intent(in):    total number of layers
                      nState,                                 & ! intent(in):    total number of layers
                      dt_sub,                                 & ! intent(in):    length of the model sub-step
                      whole_step,                             & ! intent(in):    length of whole step for surface drainage and average flux
                      (dt_solv<whole_step),                   & ! intent(in):    logical flag to denote the first loop of the whole_step in a data_step
                      firstInnerStep,                         & ! intent(in):    flag to denote if the first time step in maxstep subStep
                      computeVegFlux,                         & ! intent(in):    logical flag to compute fluxes within the vegetation canopy
                      ! input/output: data structures
                      type_data,                              & ! intent(in):    type of vegetation and soil
                      forc_data,                              & ! intent(in):    model forcing data
                      mpar_data,                              & ! intent(in):    model parameters
                      indx_data,                              & ! intent(inout): index data
                      prog_data,                              & ! intent(inout): model prognostic variables for a local HRU
                      diag_data,                              & ! intent(inout): model diagnostic variables for a local HRU
                      flux_data,                              & ! intent(inout): model fluxes for a local HRU
                      bvar_data,                              & ! intent(in):    model variables for the local basin
                      lookup_data,                            & ! intent(in):    lookup tables
                      model_decisions,                        & ! intent(in):    model decisions
                      ! output: model control
                      dtMultiplier,                           & ! intent(out):   substep multiplier (-)
                      tooMuchMelt,                            & ! intent(out):   flag to denote that ice is insufficient to support melt
                      stepFailure,                            & ! intent(out):   flag to denote that the coupled step failed
                      ixSolution,                             & ! intent(out):   solution method used in this iteration
                      mean_step_dt_sub,                       & ! intent(out):   mean solution step for the sub-step
                      err,cmessage)                             ! intent(out):   error code and error message
      ! check for all errors (error recovery within opSplittin)
      if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

      ! process the flag for too much melt
      if(tooMuchMelt)then
        stepFailure  = .true.
        if (nSnow>0) doLayerMerge = .true. ! don't merge glacier ice layers
      else
        doLayerMerge = .false.
      endif

      ! handle special case of the step failure
      ! NOTE: need to revert back to the previous state vector that we were happy with and reduce the time step
      if(stepFailure)then
        ! halve whole_step, for more frequent outer loop updates
        whole_step = dtSave/2._rkind
        diag_data%var(iLookDIAG%numSteps)%dat(1) = numStepsSave ! failed attempt's steps are not counted
        ! check that the step is not tiny
        if(whole_step < minstep)then
          print*, 'ixSolution', ixSolution
          print*, 'dtSave, dt_sub', dtSave, whole_step
          message=trim(message)//'length of the coupled step is below the minimum step length'
          err=20; return
        endif
        ! try again, restart step
        deallocate(mLayerVolFracIceInit)
        deallocate(innerBalanceLayerNrg)
        deallocate(innerBalanceLayerMass)
        cycle substeps
      endif

      ! increment sublimation sums
      sumCanopySublimation = sumCanopySublimation + dt_sub*flux_data%var(iLookFLUX%scalarCanopySublimation)%dat(1)
      if (nSnow>0) then
        sumSnowSublimation   = sumSnowSublimation + dt_sub*flux_data%var(iLookFLUX%scalarGroundSublimation)%dat(1)
      else if (nLake>0) then
        sumLakeSublimation   = sumLakeSublimation + dt_sub*flux_data%var(iLookFLUX%scalarGroundSublimation)%dat(1)
      else if (nGlce>0) then
        sumGlceSublimation   = sumGlceSublimation + dt_sub*flux_data%var(iLookFLUX%scalarGroundSublimation)%dat(1)
      endif
      sumLatHeatCanopyEvap = sumLatHeatCanopyEvap + dt_sub*flux_data%var(iLookFLUX%scalarLatHeatCanopyEvap)%dat(1)
      sumSenHeatCanopy     = sumSenHeatCanopy     + dt_sub*flux_data%var(iLookFLUX%scalarSenHeatCanopy)%dat(1)

      ! update the step size sum
      sumStepSize = sumStepSize + mean_step_dt_sub

      ! update first step and first and last inner steps
      firstSubStep = .false.
      firstInnerStep = .false.
      if(dt_solvInner + dt_sub >= whole_step) lastInnerStep = .true.
      if(dt_solv + dt_sub >= data_step-verySmall) lastInnerStep = .true.

      ! check if on outer loop
      do_outer = .false.
      if(lastInnerStep) do_outer = .true.

      if(do_outer)then

        ! ***  remove ice due to sublimation and freeze calculations...
        ! NOTE: In the future this should be moved into the solver, makes a big difference
        ! --------------------------------------------------------------
        sublime: associate(&
          mLayerMeltFreeze        => diag_data%var(iLookDIAG%mLayerMeltFreeze)%dat,           & ! melt-freeze in each layer (kg m-3)
          scalarCanopyLiq         => prog_data%var(iLookPROG%scalarCanopyLiq)%dat(1),         & ! liquid water stored on the vegetation canopy (kg m-2)
          scalarCanopyIce         => prog_data%var(iLookPROG%scalarCanopyIce)%dat(1),         & ! ice          stored on the vegetation canopy (kg m-2)
          scalarCanopyWat         => prog_data%var(iLookPROG%scalarCanopyWat)%dat(1),         & ! canopy ice content (kg m-2)
          mLayerVolFracIce        => prog_data%var(iLookPROG%mLayerVolFracIce)%dat,           & ! volumetric fraction of ice in the layer domains (-)
          mLayerVolFracLiq        => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat,           & ! volumetric fraction of liquid water in the layer domains (-)
          mLayerVolFracWat        => prog_data%var(iLookPROG%mLayerVolFracWat)%dat,           & ! volumetric fraction of total water (-)
          mLayerDepth             => prog_data%var(iLookPROG%mLayerDepth)%dat                 & ! depth of each layer (m)
          ) ! associations to variables in data structures

          ! compute the melt in each layer, no ice expansion allowed for soil
          if(nSnow+nLake>0)&
            mLayerMeltFreeze(1:nSnow+nLake) = -( mLayerVolFracIce(1:nSnow+nLake) - mLayerVolFracIceInit(1:nSnow+nLake) )*iden_ice
          mLayerMeltFreeze(nSnow+nLake+1:nSnow+nLake+nSoil) = -( mLayerVolFracIce(nSnow+nLake+1:nSnow+nLake+nSoil) - mLayerVolFracIceInit(nSnow+nLake+1:nSnow+nLake+nSoil) )*iden_water
          if(nGlce>0)&
            mLayerMeltFreeze(nSnow+nLake+nSoil+1:nLayers) = -( mLayerVolFracIce(nSnow+nLake+nSoil+1:nLayers) - mLayerVolFracIceInit(nSnow+nLake+nSoil+1:nLayers) )*iden_ice
          deallocate(mLayerVolFracIceInit)

          ! * compute change in canopy ice content due to sublimation...
          ! ------------------------------------------------------------
          if(computeVegFlux)then

            ! remove mass of ice on the canopy
            scalarCanopyIce = scalarCanopyIce + sumCanopySublimation

            ! if removed all ice, take the remaining sublimation from water
            if(scalarCanopyIce < 0._rkind)then
              scalarCanopyLiq = scalarCanopyLiq + scalarCanopyIce
              scalarCanopyIce = 0._rkind
            endif

            ! modify fluxes and mean fluxes if there is insufficient canopy water to support the converged sublimation rate over the whole time step
            if(scalarCanopyLiq < 0._rkind)then
              ! --> superfluous sublimation flux
              superflousSub = -scalarCanopyLiq/whole_step  ! kg m-2 s-1
              superflousNrg = superflousSub*LH_sub     ! W m-2 (J m-2 s-1)
              ! --> update fluxes and states
              sumCanopySublimation = sumCanopySublimation + superflousSub*whole_step
              sumLatHeatCanopyEvap = sumLatHeatCanopyEvap + superflousNrg*whole_step
              sumSenHeatCanopy     = sumSenHeatCanopy     - superflousNrg*whole_step
              scalarCanopyLiq      = 0._rkind
            endif

            ! update water
            scalarCanopyWat = scalarCanopyLiq + scalarCanopyIce
            if(enthalpyStateVec .or. computeEnthalpy)then ! recompute enthalpy of the canopy if changed water and ice content
              call T2enthTemp_veg(&
                          diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1),    & ! intent(in): canopy depth (m), send in specific value since diag_data may have changed
                          specificHeatVeg,                                      & ! intent(in): specific heat of vegetation (J kg-1 K-1)
                          maxMassVegetation,                                    & ! intent(in): maximum mass of vegetation (kg m-2)
                          snowfrz_scale,                                        & ! intent(in): scaling parameter for the snow freezing curve  (K-1)
                          prog_data%var(iLookPROG%scalarCanopyTemp)%dat(1),     & ! intent(in): canopy temperature (K)
                          scalarCanopyWat,                                      & ! intent(in): canopy water content (kg m-2)
                          diag_data%var(iLookDIAG%scalarCanopyEnthTemp)%dat(1))   ! intent(out): temperature component of enthalpy of the vegetation canopy (J m-3)
              prog_data%var(iLookPROG%scalarCanopyEnthalpy)%dat(1) = diag_data%var(iLookDIAG%scalarCanopyEnthTemp)%dat(1) - LH_fus * scalarCanopyIce/ diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1)
            endif
          end if  ! (if computing the vegetation flux)

          ! * compute change in ice content of the top layer due to sublimation 
          !   and account for compaction and cavitation in the snowpack and ice thickness reduction...
          ! ------------------------------------------------------------------------------------------
          groundSublimation = (sumSnowSublimation + sumLakeSublimation + sumGlceSublimation)/whole_step  ! kg m-2 s-1
          call snowGlceDepth(&
                    whole_step,                               & ! intent(in):    length of whole step for surface drainage and average flux
                    nSnow,                                    & ! intent(in):    number of snow layers
                    nLake,                                    & ! intent(in):    number of lake layers
                    nSoil,                                    & ! intent(in):    number of soil layers
                    nGlce,                                    & ! intent(in):    number of glacier ice layers
                    noThetaChange,                            & ! intent(in):    number of layers with no change in total water content (bottom layers)
                    groundSublimation,                        & ! intent(in):    sublimation rate over the whole time step (kg m-2 s-1)
                    mLayerVolFracLiq,                         & ! intent(inout): volumetric fraction of liquid water in the layer domains (-)
                    mLayerVolFracIce,                         & ! intent(inout): volumetric fraction of ice in the layer domains (-)
                    prog_data%var(iLookPROG%mLayerTemp)%dat,  & ! intent(in):    temperature of each layer (K)
                    mLayerMeltFreeze,                         & ! intent(in):    melt-freeze in each layer (kg m-3)
                    mpar_data,                                & ! intent(in):    model parameters
                    ! output
                    glceReduceLiq,                            & ! intent(out):   liquid water squeezed out of glacier layers (m s-1)
                    tooMuchSublim,                            & ! intent(out):   flag to denote that there was too much sublimation in a given time step
                    mLayerDepth,                              & ! intent(inout): depth of each layer (m)
                    ! error control
                    err,cmessage)                               ! intent(out):   error control
          if(err/=0)then; message=trim(message)//trim(cmessage); return; end if ! err could be 20 or 55 here


          ! process the flag for too much sublimation
          if(tooMuchSublim)then
            stepFailure  = .true.
            if (nSnow>0) doLayerMerge = .true. ! don't merge glacier ice layers
          else
            doLayerMerge = .false.
          endif

          ! handle special case of the step failure
          ! NOTE: need to revert back to the previous state vector that we were happy with and reduce the time step
          if(stepFailure)then
            ! halve whole_step, for more frequent outer loop updates
            whole_step = dtSave/2._rkind
            ! check that the step is not tiny
            if(whole_step < minstep)then
              print*, 'ixSolution', ixSolution
              print*, 'dtSave, dt_sub', dtSave, whole_step
              message=trim(message)//'length of the coupled step is below the minimum step length'
              err=20; return
            endif
            ! try again, restart step (at end inner step)
            deallocate(innerBalanceLayerNrg)
            deallocate(innerBalanceLayerMass)
            cycle substeps
          endif

          ! update coordinate variables
          call calcHeight(&
                     ! input/output: data structures
                     indx_data,   & ! intent(in): layer type
                     prog_data,   & ! intent(inout): model variables for a local HRU
                     ! output: error control
                     err,cmessage)
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

          ! recompute snow depth, SWE, and layer water
          if(nSnow>0)then
            prog_data%var(iLookPROG%scalarSnowDepth)%dat(1) = sum( mLayerDepth(1:nSnow) )
            prog_data%var(iLookPROG%scalarSWE)%dat(1)       = sum( (mLayerVolFracLiq(1:nSnow)*iden_water &
                                                              + mLayerVolFracIce(1:nSnow)*iden_ice) * mLayerDepth(1:nSnow) )
          endif
          if(nSnow+nLake+nGlce>0)then 
            do jLayer=1,(nSnow+nLake+nGlce)
              if (jLayer<=nSnow+nLake)then
                iLayer = jLayer
                frz_scale_use = snowfrz_scale
                if (jLayer>nSnow) frz_scale_use = snowfrz_scale*icefrz_mult
              else
                iLayer = jLayer + nSoil
                frz_scale_use = snowfrz_scale*icefrz_mult
              end if
              mLayerVolFracWat(iLayer) = mLayerVolFracLiq(iLayer) + mLayerVolFracIce(iLayer)*(iden_ice/iden_water)
              ! recompute enthalpy of layers if changed water and ice content
              if(enthalpyStateVec .or. computeEnthalpy)then
                 call T2enthTemp_snLaGl(&
                             iLayer>nLayers-noThetaChange,                        & ! intent(in):  flag that no liquid water in layer
                             frz_scale_use,                                       & ! intent(in):  scaling parameter for the snow freezing curve  (K-1)
                             prog_data%var(iLookPROG%mLayerTemp)%dat(iLayer),     & ! intent(in):  layer temperature (K)
                             mLayerVolFracWat(iLayer),                            & ! intent(in):  volumetric total water content (-)
                             diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(iLayer))   ! intent(out): temperature component of enthalpy of each snow layer (J m-3)
                prog_data%var(iLookPROG%mLayerEnthalpy)%dat(iLayer) = diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(iLayer) - iden_ice * LH_fus * mLayerVolFracIce(iLayer)
              endif
            end do ! looping through layers
          endif ! if snow or glacier ice present

        end associate sublime

        ! increment change in storage associated with the surface melt pond (kg m-2)
        if(nSnow==0) sfcMeltPond = sfcMeltPond + prog_data%var(iLookPROG%scalarSfcMeltPond)%dat(1)

      endif ! (do_outer loop)

      ! ****************************************************************************************************
      ! *** END MAIN SOLVER ********************************************************************************
      ! ****************************************************************************************************

      ! increment mean fluxes, soil compression, and effective rainfall, reset on whole_step
      dt_wght = dt_sub/whole_step ! define weight applied to each sub-step
      do iVar=1,size(averageFlux_meta)
        flux_inner%var(iVar)%dat(:)    = flux_inner%var(iVar)%dat(:) + flux_data%var(averageFlux_meta(iVar)%ixParent)%dat(:)*dt_wght
      end do
      if(do_outer .and. nGlce>0)then ! liquid water squeezed out of glacier ice is a rate over whole_step, negative melt is upwards
        flux_inner%var(childFLUX_MEAN(iLookFLUX%scalarGlceMelt))%dat(1)    = flux_inner%var(childFLUX_MEAN(iLookFLUX%scalarGlceMelt))%dat(1)    - glceReduceLiq
        flux_inner%var(childFLUX_MEAN(iLookFLUX%scalarGlacierMelt))%dat(1) = flux_inner%var(childFLUX_MEAN(iLookFLUX%scalarGlacierMelt))%dat(1) + glceReduceLiq
      endif
      innerSoilCompress(:) = innerSoilCompress(:) + diag_data%var(iLookDIAG%mLayerCompress)%dat(:)*dt_wght
      if (nSnow>0) innerEffRainfall = innerEffRainfall + ( flux_data%var(iLookFLUX%scalarThroughfallRain)%dat(1) + flux_data%var(iLookFLUX%scalarCanopyLiqDrainage)%dat(1) )*dt_wght

      ! sum the balance of energy and water per state this solve had
      if(computeVegFlux)then
        if(diag_data%var(iLookDIAG%balanceCasNrg)%dat(1)/=realMissing)then
          innerBalance(1) = innerBalance(1) + diag_data%var(iLookDIAG%balanceCasNrg)%dat(1)*dt_wght ! W m-3
          bal_veg = .true.
        endif
        if(diag_data%var(iLookDIAG%balanceVegNrg)%dat(1)/=realMissing)then
          innerBalance(2) = innerBalance(2) + diag_data%var(iLookDIAG%balanceVegNrg)%dat(1)*dt_wght ! W m-3
          bal_veg = .true.
        endif
        if(diag_data%var(iLookDIAG%balanceVegMass)%dat(1)/=realMissing)then
          innerBalance(3) = innerBalance(3) + diag_data%var(iLookDIAG%balanceVegMass)%dat(1)*dt_wght/diag_data%var(iLookDIAG%scalarCanopyDepth)%dat(1)  ! kg m-3 s-1
          bal_veg = .true.
        endif
      endif
      if(diag_data%var(iLookDIAG%balanceAqMass)%dat(1)/=realMissing)then
        innerBalance(4) = innerBalance(4) + diag_data%var(iLookDIAG%balanceAqMass)%dat(1)*dt_wght * iden_water  ! kg m-2 s-1 (no depth to aquifer)
        bal_aq = .true.
      endif
      associate(lyrNrg => diag_data%var(iLookDIAG%balanceLayerNrg)%dat, lyrMass => diag_data%var(iLookDIAG%balanceLayerMass)%dat)
        where(lyrNrg/=realMissing)  innerBalanceLayerNrg  = merge(0._rkind, innerBalanceLayerNrg,  innerBalanceLayerNrg==realMissing)  + lyrNrg*dt_wght ! W m-3
        where(lyrMass/=realMissing) innerBalanceLayerMass = merge(0._rkind, innerBalanceLayerMass, innerBalanceLayerMass==realMissing) + lyrMass*dt_wght * iden_water ! kg m-3 s-1
      end associate

      ! save balance of energy and water per layer after inner step, since can change nLayers with outer steps
      diag_data%var(iLookDIAG%balanceLayerNrg)%dat(:) = innerBalanceLayerNrg(:)
      diag_data%var(iLookDIAG%balanceLayerMass)%dat(:) = innerBalanceLayerMass(:)

      ! balance of energy and water per layer domain, depth-weighted over the layers that have the state, in W m-3 and kg m-3 s-1
      domSum = 0._rkind; domDepth = 0._rkind
      do iLayer=1,nLayers
        select case (indx_data%var(iLookINDEX%layerType)%dat(iLayer))
          case (iname_snow); iDom = 1
          case (iname_lake); iDom = 2
          case (iname_soil); iDom = 3
          case (iname_glce); iDom = 4
          case default; cycle
        end select
        if(innerBalanceLayerNrg(iLayer)/=realMissing)then
          domSum(1,iDom)   = domSum(1,iDom) + innerBalanceLayerNrg(iLayer)*prog_data%var(iLookPROG%mLayerDepth)%dat(iLayer)
          domDepth(1,iDom) = domDepth(1,iDom) + prog_data%var(iLookPROG%mLayerDepth)%dat(iLayer)
        endif
        if(innerBalanceLayerMass(iLayer)/=realMissing)then
          domSum(2,iDom)   = domSum(2,iDom) + innerBalanceLayerMass(iLayer)*prog_data%var(iLookPROG%mLayerDepth)%dat(iLayer)
          domDepth(2,iDom) = domDepth(2,iDom) + prog_data%var(iLookPROG%mLayerDepth)%dat(iLayer)
        endif
      end do
      where(domDepth>0._rkind) domSum = domSum/domDepth ! a domain without the state adds 0 here, and is missing at the end of the data step
      balNrg  = balNrg  .or. domDepth(1,:)>0._rkind
      balMass = balMass .or. domDepth(2,:)>0._rkind
      diag_data%var(iLookDIAG%balanceSnowNrg)%dat(1)  = domSum(1,1)
      diag_data%var(iLookDIAG%balanceLakeNrg)%dat(1)  = domSum(1,2)
      diag_data%var(iLookDIAG%balanceSoilNrg)%dat(1)  = domSum(1,3)
      diag_data%var(iLookDIAG%balanceGlceNrg)%dat(1)  = domSum(1,4)
      diag_data%var(iLookDIAG%balanceSnowMass)%dat(1) = domSum(2,1)
      diag_data%var(iLookDIAG%balanceLakeMass)%dat(1) = domSum(2,2)
      diag_data%var(iLookDIAG%balanceSoilMass)%dat(1) = domSum(2,3)
      diag_data%var(iLookDIAG%balanceGlceMass)%dat(1) = domSum(2,4)

      if(do_outer)then
        deallocate(innerBalanceLayerNrg)
        deallocate(innerBalanceLayerMass)
      endif

      ! increment sub-step accepted step
      dt_solvInner = dt_solvInner + dt_sub
      dt_solv = dt_solv + dt_sub

      ! update first and last inner steps if did successful lastInnerStep, increment fluxes and flux variables over data_step
      if (lastInnerStep)then
        firstInnerStep = .true.
        lastInnerStep = .false.
        dt_solvInner = 0._rkind

        dt_wght = whole_step/data_step ! define weight applied to each sub-step
        do iVar=1,size(averageFlux_meta)
          call add_weighted(flux_mean%var(iVar)%dat, flux_inner%var(iVar)%dat, dt_wght)
        end do
        meanCanopySublimation = meanCanopySublimation + sumCanopySublimation/data_step
        meanLatHeatCanopyEvap = meanLatHeatCanopyEvap + sumLatHeatCanopyEvap/data_step
        meanSenHeatCanopy     = meanSenHeatCanopy     + sumSenHeatCanopy/data_step
        meanSoilCompress(:)   = meanSoilCompress(:)   + innerSoilCompress(:)*dt_wght
        meanBalance(1) = meanBalance(1) + innerBalance(1)*dt_wght
        meanBalance(2) = meanBalance(2) + innerBalance(2)*dt_wght
        meanBalance(3) = meanBalance(3) + innerBalance(3)*dt_wght
        meanBalance(4) = meanBalance(4) + innerBalance(4)*dt_wght
        meanBalance(5) = meanBalance(5) + diag_data%var(iLookDIAG%balanceSnowNrg)%dat(1)*dt_wght
        meanBalance(6) = meanBalance(6) + diag_data%var(iLookDIAG%balanceLakeNrg)%dat(1)*dt_wght        
        meanBalance(7) = meanBalance(7) + diag_data%var(iLookDIAG%balanceSoilNrg)%dat(1)*dt_wght
        meanBalance(8) = meanBalance(8) + diag_data%var(iLookDIAG%balanceGlceNrg)%dat(1)*dt_wght
        meanBalance(9) = meanBalance(9) + diag_data%var(iLookDIAG%balanceSnowMass)%dat(1)*dt_wght
        meanBalance(10)= meanBalance(10)+ diag_data%var(iLookDIAG%balanceLakeMass)%dat(1)*dt_wght
        meanBalance(11)= meanBalance(11)+ diag_data%var(iLookDIAG%balanceSoilMass)%dat(1)*dt_wght
        meanBalance(12)= meanBalance(12)+ diag_data%var(iLookDIAG%balanceGlceMass)%dat(1)*dt_wght

        effRainfall = effRainfall + innerEffRainfall*dt_wght
        averageSnowSublimation = averageSnowSublimation + sumSnowSublimation/data_step
        averageLakeSublimation = averageLakeSublimation + sumLakeSublimation/data_step
        averageGlceSublimation = averageGlceSublimation + sumGlceSublimation/data_step
        flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarCanopySublimation))%dat(1) = meanCanopySublimation
        flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarLatHeatCanopyEvap))%dat(1) = meanLatHeatCanopyEvap
        flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarSenHeatCanopy))%dat(1)     = meanSenHeatCanopy

        ! add mean step size for the data_step to the total step size sum
        diag_data%var(iLookDIAG%meanStepSize)%dat(1) =  diag_data%var(iLookDIAG%meanStepSize)%dat(1) + sumStepSize
      endif

      ! save the time step to initialize the subsequent step
      if(dt_solv<data_step .or. nsub==1) dt_init = dt_sub

      ! check
      if(globalPrintFlag)&
      write(*,'(a,1x,3(f18.5,1x))') 'dt_sub, dt_solv, data_step: ', dt_sub, dt_solv, data_step

      nsub_success = nsub_success + 1
      ! check that we have completed the sub-step
      if(dt_solv >= data_step-verySmall) then
        exit substeps
      endif

      ! adjust length of the sub-step (make sure that we don't exceed the step)
      dt_sub = min(data_step - dt_solv, dt_sub)

    end do  substeps ! (sub-step loop)
    diag_data%var(iLookDIAG%meanStepSize)%dat(1) = diag_data%var(iLookDIAG%meanStepSize)%dat(1)/nsub_success

    ! *** add snowfall to the snowpack...
    ! -----------------------------------
    ! add new snowfall to the snowpack
    ! NOTE: This needs to be done AFTER the call to canopySnow, since throughfall and unloading are computed in canopySnow
    call newsnwfall(&
                  ! input: model control
                  data_step,                                                 & ! intent(in):    time step (seconds)
                  (nSnow>0),                                                 & ! intent(in):    logical flag if snow layers exist
                  snowfrz_scale,                                             & ! intent(in):    freeezing curve parameter for snow (K-1)
                  lookup_data,                                               & ! intent(in):    lookup tables
                  ! input: diagnostic scalar variables
                  diag_data%var(iLookDIAG%scalarSnowfallTemp)%dat(1),        & ! intent(in):    computed temperature of fresh snow (K)
                  diag_data%var(iLookDIAG%scalarNewSnowDensity)%dat(1),      & ! intent(in):    computed density of new snow (kg m-3)
                  flux_data%var(iLookFLUX%scalarThroughfallSnow)%dat(1),     & ! intent(in):    throughfall of snow through the canopy (kg m-2 s-1)
                  flux_data%var(iLookFLUX%scalarCanopySnowUnloading)%dat(1), & ! intent(in):    unloading of snow from the canopy (kg m-2 s-1)
                  ! input/output: state variables
                  prog_data%var(iLookPROG%scalarSWE)%dat(1),                 & ! intent(inout): SWE (kg m-2)
                  prog_data%var(iLookPROG%scalarSnowDepth)%dat(1),           & ! intent(inout): total snow depth (m)
                  prog_data%var(iLookPROG%mLayerTemp)%dat(1),                & ! intent(inout): temperature of the top layer (K)
                  prog_data%var(iLookPROG%mLayerDepth)%dat(1),               & ! intent(inout): depth of the top layer (m)
                  prog_data%var(iLookPROG%mLayerVolFracIce)%dat(1),          & ! intent(inout): volumetric fraction of ice of the top layer (-)
                  prog_data%var(iLookPROG%mLayerVolFracLiq)%dat(1),          & ! intent(inout): volumetric fraction of liquid water of the top layer (-)
                  ! output: error control
                  err,cmessage)                                                ! intent(out):   error control
    if(err/=0)then; err=30; message=trim(message)//trim(cmessage); return; end if

    ! recompute snow depth, SWE, and top layer water
    if(nSnow>0)then
      prog_data%var(iLookPROG%scalarSnowDepth)%dat(1) = sum(  prog_data%var(iLookPROG%mLayerDepth)%dat(1:nSnow))
      prog_data%var(iLookPROG%scalarSWE)%dat(1)       = sum( (prog_data%var(iLookPROG%mLayerVolFracLiq)%dat(1:nSnow)*iden_water + &
                                                              prog_data%var(iLookPROG%mLayerVolFracIce)%dat(1:nSnow)*iden_ice) &
                                                            * prog_data%var(iLookPROG%mLayerDepth)%dat(1:nSnow) )
      prog_data%var(iLookPROG%mLayerVolFracWat)%dat(1) = prog_data%var(iLookPROG%mLayerVolFracLiq)%dat(1) &
                                                        + prog_data%var(iLookPROG%mLayerVolFracIce)%dat(1)*(iden_ice/iden_water)
      if(enthalpyStateVec .or. computeEnthalpy)then ! compute enthalpy of the top snow layer
        call T2enthTemp_snLaGl(&
                       .false.,                                           & ! intent(in):  flag that no liquid water in layer
                       snowfrz_scale,                                     & ! intent(in):  scaling parameter for the snow freezing curve  (K-1)
                       prog_data%var(iLookPROG%mLayerTemp)%dat(1),        & ! intent(in):  temperature of the top layer (K)
                       prog_data%var(iLookPROG%mLayerVolFracWat)%dat(1),  & ! intent(in):  volumetric total water content (-)
                       diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(1))      ! intent(out): temperature component of enthalpy of each snow layer (J m-3)
        prog_data%var(iLookPROG%mLayerEnthalpy)%dat(1) = diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(1) - iden_ice * LH_fus * prog_data%var(iLookPROG%mLayerVolFracIce)%dat(1)
      end if
    end if

    ! re-assign dimension lengths
    nSnow = count(indx_data%var(iLookINDEX%layerType)%dat==iname_snow)
    nLake = count(indx_data%var(iLookINDEX%layerType)%dat==iname_lake)
    nSoil = count(indx_data%var(iLookINDEX%layerType)%dat==iname_soil)
    nGlce = count(indx_data%var(iLookINDEX%layerType)%dat==iname_glce)
    nLayers = nSnow + nLake + nSoil + nGlce

    ! update coordinate variables
    call calcHeight(&
                    ! input/output: data structures
                    indx_data,   & ! intent(in): layer type
                    prog_data,   & ! intent(inout): model variables for a local HRU
                    ! output: error control
                    err,cmessage)
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; end if

    ! overwrite flux_data and soil compression with the timestep-average value (returns timestep-average fluxes for scalar variables)
    do iVar=1,size(averageFlux_meta)
      flux_data%var(averageFlux_meta(iVar)%ixParent)%dat(:) = flux_mean%var(iVar)%dat(:)
    end do
    ! keep soil compression as an average like the fluxes, will not want to do this if nSoil can change
    diag_data%var(iLookDIAG%mLayerCompress)%dat(:) = meanSoilCompress
    diag_data%var(iLookDIAG%scalarSoilCompress)%dat(1) = sum(  meanSoilCompress(1:nSoil)*iden_water &
                                                             * prog_data%var(iLookPROG%mLayerDepth)%dat(nSnow+nLake+1:nSnow+nLake+nSoil) )
    deallocate(innerSoilCompress)
    deallocate(meanSoilCompress)

    ! ***********************************************************************************************************************************
    ! ---
    ! *** balance checks and summary variable saving...
    ! ---------------------

    ! save the average melt pond storage in the data structures
    prog_data%var(iLookPROG%scalarSfcMeltPond)%dat(1) = sfcMeltPond

    ! associate local variables with information in the data structures
    associate(&
      ! model forcing
      scalarSnowfall             => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarSnowfall))%dat(1)            ,& ! computed snowfall rate (kg m-2 s-1)
      scalarRainfall             => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarRainfall))%dat(1)            ,& ! computed rainfall rate (kg m-2 s-1)
      ! canopy fluxes
      averageThroughfallSnow     => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarThroughfallSnow))%dat(1)     ,& ! snow that reaches the ground without ever touching the canopy (kg m-2 s-1)
      averageThroughfallRain     => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarThroughfallRain))%dat(1)     ,& ! rain that reaches the ground without ever touching the canopy (kg m-2 s-1)
      averageCanopySnowUnloading => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarCanopySnowUnloading))%dat(1) ,& ! unloading of snow from the vegetion canopy (kg m-2 s-1)
      averageCanopyLiqDrainage   => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarCanopyLiqDrainage))%dat(1)   ,& ! drainage of liquid water from the vegetation canopy (kg m-2 s-1)
      averageCanopySublimation   => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarCanopySublimation))%dat(1)   ,& ! canopy sublimation/frost (kg m-2 s-1)
      averageCanopyEvaporation   => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarCanopyEvaporation))%dat(1)   ,& ! canopy evaporation/condensation (kg m-2 s-1)
      ! snow fluxes
      averageSnowDrainage        => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarSnowDrainage))%dat(1)        ,& ! drainage from the bottom of the snowpack (m s-1)
      ! lake fluxes
      ! placeholder for lake fluxes
      ! soil fluxes
      averageSoilInflux          => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarInfiltration))%dat(1)        ,& ! influx of water at the top of the soil profile (m s-1)
      averageSoilDrainage        => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarSoilDrainage))%dat(1)        ,& ! drainage from the bottom of the soil profile (m s-1)
      averageSoilBaseflow        => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarSoilBaseflow))%dat(1)        ,& ! total baseflow from throughout the soil profile (m s-1)
      averageSoilCompress        => diag_data%var(               iLookDIAG%scalarSoilCompress)%dat(1)         ,& ! soil compression (kg m-2 s-1)
      averageGroundEvaporation   => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarGroundEvaporation))%dat(1)   ,& ! soil evaporation (kg m-2 s-1)
      averageCanopyTranspiration => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarCanopyTranspiration))%dat(1) ,& ! canopy transpiration (kg m-2 s-1)
      ! glacier fluxes
      averageGlceMelt            => flux_mean%var(childFLUX_MEAN(iLookFLUX%scalarGlceMelt))%dat(1)            ,& ! glacier ice melt (m s-1)
      ! state variables in the vegetation canopy
      scalarCanopyWat            => prog_data%var(iLookPROG%scalarCanopyWat)%dat(1)                           ,& ! canopy water content (kg m-2)
      scalarCanopyIce            => prog_data%var(iLookPROG%scalarCanopyIce)%dat(1)                           ,& ! ice content of the vegetation canopy (kg m-2)
      scalarCanopyEnthTemp       => diag_data%var(iLookDIAG%scalarCanopyEnthTemp)%dat(1)                      ,& ! temperature component of enthalpy of the vegetation canopy (K)
      scalarCanopyEnthalpy       => prog_data%var(iLookPROG%scalarCanopyEnthalpy)%dat(1)                      ,& ! enthalpy of the vegetation canopy (J m-3)
      ! state variables in the layer domains
      scalarSWE                  => prog_data%var(iLookPROG%scalarSWE)%dat(1)                                 ,& ! snow water equivalent (kg m-2)
      mLayerDepth                => prog_data%var(iLookPROG%mLayerDepth)%dat                                  ,& ! depth of each layer (m)
      iLayerHeight               => prog_data%var(iLookPROG%iLayerHeight)%dat                                 ,& ! height of each layer (m)
      mLayerHeight               => prog_data%var(iLookPROG%mLayerHeight)%dat                                 ,& ! height of each layer (m)
      mLayerVolFracIce           => prog_data%var(iLookPROG%mLayerVolFracIce)%dat                             ,& ! volumetric ice content in each layer (-)
      mLayerVolFracLiq           => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat                             ,& ! volumetric liquid water content in each layer (-)
      scalarTotalSoilWat         => diag_data%var(iLookDIAG%scalarTotalSoilWat)%dat(1)                        ,& ! total water in the soil column (kg m-2)
      scalarTotalSoilIce         => diag_data%var(iLookDIAG%scalarTotalSoilIce)%dat(1)                        ,& ! total ice in the soil column (kg m-2)
      scalarTotalSoilLiq         => diag_data%var(iLookDIAG%scalarTotalSoilLiq)%dat(1)                        ,& ! total liquid water in the soil column (kg m-2)
      scalarGlceWE               => prog_data%var(iLookPROG%scalarGlceWE)%dat(1)                              ,& ! glacier ice (not snow) water equivalent change over simulation (kg m-2)
      glacMass4AreaChange        => prog_data%var(iLookPROG%glacMass4AreaChange)%dat(1)                       ,& ! since updateJulDay glacier layers together mass change (kg m-2) 
      mLayerEnthTemp             => diag_data%var(iLookDIAG%mLayerEnthTemp)%dat                               ,& ! temperature component of enthalpy of each layer (K)
      mLayerEnthalpy             => prog_data%var(iLookPROG%mLayerEnthalpy)%dat                               ,& ! enthalpy of each layer (J m-3)
      scalarTotalSnowEnthalpy    => diag_data%var(iLookDIAG%scalarTotalSnowEnthalpy)%dat(1)                   ,& ! total enthalpy of the snow column (J m-3)
      scalarTotalLakeEnthalpy    => diag_data%var(iLookDIAG%scalarTotalLakeEnthalpy)%dat(1)                   ,& ! total enthalpy of the lake column (J m-3)
      scalarTotalSoilEnthalpy    => diag_data%var(iLookDIAG%scalarTotalSoilEnthalpy)%dat(1)                   ,& ! total enthalpy of the soil column (J m-3)
      scalarTotalGlceEnthalpy    => diag_data%var(iLookDIAG%scalarTotalGlceEnthalpy)%dat(1)                   ,& ! total enthalpy of the glacier ice column (J m-3)
      ! state variables in the aquifer
      scalarAquiferStorage       => prog_data%var(iLookPROG%scalarAquiferStorage)%dat(1)                      ,& ! aquifer storage (m)
      ! mass change of system  
      scalarTotalMassChange      => diag_data%var(iLookDIAG%scalarTotalMassChange)%dat(1)                     ,& ! mass change of system  (kg m-2 s-1)
      ! error tolerance
      absConvTol_liquid          => mpar_data%var(iLookPARAM%absConvTol_liquid)%dat(1)                         & ! absolute convergence tolerance for vol frac liq water (-)
      ) ! (association of local variables with information in the data structures

      ! save balance of energy and water per single layer domain
      diag_data%var(iLookDIAG%balanceCasNrg)%dat(1)   = meanBalance(1) ! W m-3
      diag_data%var(iLookDIAG%balanceVegNrg)%dat(1)   = meanBalance(2) ! W m-3      (realMissing if computeVegFlux is false)
      diag_data%var(iLookDIAG%balanceVegMass)%dat(1)  = meanBalance(3) ! kg m-3 s-1 (realMissing if computeVegFlux is false)
      diag_data%var(iLookDIAG%balanceAqMass)%dat(1)   = meanBalance(4) ! kg m-2 s-1 (realMissing if no aquifer)
      diag_data%var(iLookDIAG%balanceSnowNrg)%dat(1)  = meanBalance(5) ! W m-3      (realMissing if no snow during data step)
      diag_data%var(iLookDIAG%balanceLakeNrg)%dat(1)  = meanBalance(6) ! W m-3      (realMissing if no lake)
      diag_data%var(iLookDIAG%balanceSoilNrg)%dat(1)  = meanBalance(7) ! W m-3      (realMissing if no soil)
      diag_data%var(iLookDIAG%balanceGlceNrg)%dat(1)  = meanBalance(8) ! W m-3      (realMissing if no glacier ice)
      diag_data%var(iLookDIAG%balanceSnowMass)%dat(1) = meanBalance(9) ! kg m-3 s-1 (realMissing if no snow during data step)
      diag_data%var(iLookDIAG%balanceLakeMass)%dat(1) = meanBalance(10)! kg m-3 s-1 (realMissing if no lake)
      diag_data%var(iLookDIAG%balanceSoilMass)%dat(1) = meanBalance(11)! kg m-3 s-1 (realMissing if no soil)
      diag_data%var(iLookDIAG%balanceGlceMass)%dat(1) = meanBalance(12)! kg m-3 s-1 (realMissing if no glacier ice)
      if(.not.bal_veg)then ! will be 0, make realMissing
        diag_data%var(iLookDIAG%balanceCasNrg)%dat(1)   = realMissing
        diag_data%var(iLookDIAG%balanceVegNrg)%dat(1)   = realMissing
        diag_data%var(iLookDIAG%balanceVegMass)%dat(1)  = realMissing
      endif
      ! a domain that never had the state is missing, not 0
      if (.not.balNrg(1))  diag_data%var(iLookDIAG%balanceSnowNrg)%dat(1)  = realMissing
      if (.not.balNrg(2))  diag_data%var(iLookDIAG%balanceLakeNrg)%dat(1)  = realMissing
      if (.not.balNrg(3))  diag_data%var(iLookDIAG%balanceSoilNrg)%dat(1)  = realMissing
      if (.not.balNrg(4))  diag_data%var(iLookDIAG%balanceGlceNrg)%dat(1)  = realMissing
      if (.not.balMass(1)) diag_data%var(iLookDIAG%balanceSnowMass)%dat(1) = realMissing
      if (.not.balMass(2)) diag_data%var(iLookDIAG%balanceLakeMass)%dat(1) = realMissing
      if (.not.balMass(3)) diag_data%var(iLookDIAG%balanceSoilMass)%dat(1) = realMissing
      if (.not.balMass(4)) diag_data%var(iLookDIAG%balanceGlceMass)%dat(1) = realMissing
      if (.not.bal_aq)then ! will be 0, make realMissing
        diag_data%var(iLookDIAG%balanceAqMass)%dat(1)   = realMissing
      endif

      ! -----
      ! * balance checks for the canopy...
      ! ----------------------------------
      if(computeVegFlux)then
        ! NOTE: need to put the balance checks in the sub-step loop so that we can recompute if necessary
        delCanWat = scalarCanopyWat - balanceCanopyWater0 
        scalarCanopyWatBalError = delCanWat - ( (scalarSnowfall - averageThroughfallSnow)*data_step + (scalarRainfall - averageThroughfallRain)*data_step &
                                  - averageCanopySnowUnloading*data_step - averageCanopyLiqDrainage*data_step + averageCanopySublimation*data_step + averageCanopyEvaporation*data_step)
        if(abs(scalarCanopyWatBalError) > absConvTol_liquid*iden_water*10._rkind .and. checkMassBalance_ds)then
          write(*,'(a,1x,f20.10)') 'data_step                    = ', data_step
          write(*,'(a,1x,f20.10)') 'balanceCanopyWater0          = ', balanceCanopyWater0
          write(*,'(a,1x,f20.10)') 'balanceCanopyWater1          = ', scalarCanopyWat
          write(*,'(a,1x,f20.10)') 'snowfall                     = ', scalarSnowfall*data_step
          write(*,'(a,1x,f20.10)') 'rainfall                     = ', scalarRainfall*data_step
          write(*,'(a,1x,f20.10)') '(snowfall - throughfallSnow) = ', (scalarSnowfall - averageThroughfallSnow)*data_step
          write(*,'(a,1x,f20.10)') '(rainfall - throughfallRain) = ', (scalarRainfall - averageThroughfallRain)*data_step
          write(*,'(a,1x,f20.10)') 'canopySnowUnloading          = ', averageCanopySnowUnloading*data_step
          write(*,'(a,1x,f20.10)') 'canopyLiqDrainage            = ', averageCanopyLiqDrainage*data_step
          write(*,'(a,1x,f20.10)') 'canopySublimation            = ', averageCanopySublimation*data_step
          write(*,'(a,1x,f20.10)') 'canopyEvaporation            = ', averageCanopyEvaporation*data_step
          write(*,'(a,1x,f20.10)') 'canopyWatBalError            = ', scalarCanopyWatBalError
          message=trim(message)//'canopy hydrology does not balance'
          err=20; return
        end if
      else
        delCanWat = 0._rkind
      endif  ! if computing the vegetation flux

      ! -----
      ! * balance checks for SWE...
      ! ---------------------------
      ! check the individual layers
      if(printBalance)then
        if(nSnow>0)then
          write(*,'(a,1x,10(f12.8,1x))') 'liqSnowInit         = ', liqSnowInit
          write(*,'(a,1x,10(f12.8,1x))') 'volFracLiq          = ', mLayerVolFracLiq(1:nSnow)
          write(*,'(a,1x,10(f12.8,1x))') 'iLayerLiqFluxSnLaGl = ', flux_data%var(iLookFLUX%iLayerLiqFluxSnLaGl)%dat(1:nSnow)*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'mLayerLiqFluxSnLaGl = ', flux_data%var(iLookFLUX%mLayerLiqFluxSnLaGl)%dat(1:nSnow)*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'change volFracLiq   = ', mLayerVolFracLiq(1:nSnow) - liqSnowInit
        endif
        deallocate(liqSnowInit, stat=err)
        if(err/=0)then
          message=trim(message)//'unable to deallocate space for the initial volumetric liquid water content of snow'
          err=20; return
        endif
      endif

      ! check SWE
      if(nSnow>0)then
        effSnowfall = averageThroughfallSnow + averageCanopySnowUnloading 
        ! effRainfall is averageThroughfallRain + averageCanopyLiqDrainage only over snow             
        delSWE      = scalarSWE - (oldSWE - sfcMeltPond)
        massBalance = delSWE - (effSnowfall + effRainfall + averageSnowSublimation - averageSnowDrainage*iden_water)*data_step
        if(abs(massBalance) > absConvTol_liquid*iden_water*10._rkind .and. checkMassBalance_ds)then
          print*,                  'nSnow       = ', nSnow
          print*,                  'nSub        = ', nSub
          write(*,'(a,1x,f20.10)') 'data_step   = ', data_step
          write(*,'(a,1x,f20.10)') 'oldSWE      = ', oldSWE
          write(*,'(a,1x,f20.10)') 'newSWE      = ', scalarSWE
          write(*,'(a,1x,f20.10)') 'delSWE      = ', delSWE
          write(*,'(a,1x,f20.10)') 'effRainfall = ', effRainfall*data_step
          write(*,'(a,1x,f20.10)') 'effSnowfall = ', effSnowfall*data_step
          write(*,'(a,1x,f20.10)') 'sublimation = ', averageSnowSublimation*data_step
          write(*,'(a,1x,f20.10)') 'snwDrainage = ', averageSnowDrainage*iden_water*data_step
          write(*,'(a,1x,f20.10)') 'sfcMeltPond = ', sfcMeltPond
          write(*,'(a,1x,f20.10)') 'SWE_BalErr  = ', massBalance
          message=trim(message)//'SWE does not balance'
          err=20; return
        endif  ! if failed mass balance check
      else
        delSWE = scalarSWE - (oldSWE - sfcMeltPond)
      endif  ! if snow layers exist

      ! -----
      ! * balance checks for the lake...
      ! ------------------------------------
      ! check the individual layers
      if(printBalance)then
        if(nLake>0)then
          write(*,'(a,1x,10(f12.8,1x))') 'liqLakeInit         = ', liqLakeInit
          write(*,'(a,1x,10(f12.8,1x))') 'volFracLiq          = ', mLayerVolFracLiq(nSnow+1:nSnow+nLake)
          write(*,'(a,1x,10(f12.8,1x))') 'iLayerLiqFluxSnLaGl = ', flux_data%var(iLookFLUX%iLayerLiqFluxSnLaGl)%dat(nSnow+1:nSnow+nLake)*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'mLayerLiqFluxSnLaGl = ', flux_data%var(iLookFLUX%mLayerLiqFluxSnLaGl)%dat(nSnow+1:nSnow+nLake)*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'change volFracLiq   = ', mLayerVolFracLiq(nSnow+1:nSnow+nLake) - liqLakeInit
        endif
        deallocate(liqLakeInit, stat=err)
        if(err/=0)then
          message=trim(message)//'unable to deallocate space for the initial volumetric liquid water content of lake'
          err=20; return
        endif
      endif

      ! check lake water balance
      if(nLake>0)then
        delLakeWat = 0._rkind ! STUB for lake water balance
        ! Note, will want a variable that sums all lake water/ice layers water content, scalarLakeWE
      else
        delLakeWat = 0._rkind
      endif  ! if lake layers exist

      ! -----
      ! * balance checks for soil...
      ! ----------------------------
      ! check the individual layers
      if(printBalance)then
        if(nSoil>0)then
          write(*,'(a,1x,10(f12.8,1x))') 'liqSoilInit       = ', liqSoilInit
          write(*,'(a,1x,10(f12.8,1x))') 'volFracLiq        = ', mLayerVolFracLiq(nSnow+nLake+1:nSnow+nLake+nSoil)
          write(*,'(a,1x,10(f12.8,1x))') 'iLayerLiqFluxSoil = ', flux_data%var(iLookFLUX%iLayerLiqFluxSoil)%dat*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'mLayerLiqFluxSoil = ', flux_data%var(iLookFLUX%mLayerLiqFluxSoil)%dat*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'change volFracLiq = ', mLayerVolFracLiq(nSnow+nLake+1:nSnow+nLake+nSoil) - liqSoilInit
        endif
        deallocate(liqSoilInit, stat=err)
        if(err/=0)then
        message=trim(message)//'unable to deallocate space for the initial soil moisture'
        err=20; return
        endif
      endif

      ! check soil water balance 
      if(nSoil>0)then
        ! compute the liquid water and ice content at the end of the time step
        scalarTotalSoilLiq = sum(iden_water*mLayerVolFracLiq(nSnow+nLake+1:nSnow+nLake+nSoil)*mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))
        scalarTotalSoilIce = sum(iden_water*mLayerVolFracIce(nSnow+nLake+1:nSnow+nLake+nSoil)*mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))   ! NOTE: no expansion of soil, hence use iden_water

        ! get the total water in the soil (liquid plus ice) at the end of the time step (kg m-2)
        scalarTotalSoilWat = scalarTotalSoilLiq + scalarTotalSoilIce

        ! get the input and output to/from the soil zone (kg m-2)
        balanceSoilInflux        = (averageSoilInflux)*iden_water*data_step
        balanceSoilBaseflow      = averageSoilBaseflow*iden_water*data_step
        balanceSoilDrainage      = averageSoilDrainage*iden_water*data_step ! note, may contain glacier melt infiltration and be negative
        balanceSoilET            = (averageCanopyTranspiration + averageGroundEvaporation)*data_step
        balanceSoilCompress      = averageSoilCompress*data_step

        ! check the soil water balance
        scalarSoilWatBalError  = scalarTotalSoilWat - (balanceSoilWater0 + (balanceSoilInflux + balanceSoilET - balanceSoilBaseflow - balanceSoilDrainage - balanceSoilCompress) )
        if(abs(scalarSoilWatBalError) > absConvTol_liquid*iden_water*10._rkind .and. checkMassBalance_ds)then  ! NOTE: kg m-2, so need coarse tolerance to account for precision issues
          write(*,*)               'solution method       = ', ixSolution
          write(*,'(a,1x,f20.10)') 'data_step             = ', data_step
          write(*,'(a,1x,f20.10)') 'balanceSoilCompress   = ', balanceSoilCompress
          write(*,'(a,1x,f20.10)') 'scalarTotalSoilLiq    = ', scalarTotalSoilLiq
          write(*,'(a,1x,f20.10)') 'scalarTotalSoilIce    = ', scalarTotalSoilIce
          write(*,'(a,1x,f20.10)') 'balanceSoilWater0     = ', balanceSoilWater0
          write(*,'(a,1x,f20.10)') 'balanceSoilWater1     = ', scalarTotalSoilWat
          write(*,'(a,1x,f20.10)') 'balanceSoilInflux     = ', balanceSoilInflux
          write(*,'(a,1x,f20.10)') 'balanceSoilBaseflow   = ', balanceSoilBaseflow
          write(*,'(a,1x,f20.10)') 'balanceSoilDrainage   = ', balanceSoilDrainage
          write(*,'(a,1x,f20.10)') 'balanceSoilET         = ', balanceSoilET
          write(*,'(a,1x,f20.10)') 'scalarSoilWatBalError = ', scalarSoilWatBalError
          write(cmessage,'(8(a,es10.3))') 'soil hydrology does not balance (kg m-2): error ', scalarSoilWatBalError, &
                ', start ', balanceSoilWater0, ', end ', scalarTotalSoilWat, ', influx ', balanceSoilInflux, ', ET ', balanceSoilET, &
                ', baseflow ', balanceSoilBaseflow, ', drainage ', balanceSoilDrainage, ', compress ', balanceSoilCompress
          message=trim(message)//trim(cmessage)
          err=20; return
        end if
      else
        scalarTotalSoilLiq = 0._rkind
        scalarTotalSoilIce = 0._rkind
        scalarTotalSoilWat = 0._rkind
        scalarSoilWatBalError = 0._rkind
      endif ! if soil layers exist

      ! -----
      ! * balance checks for the glacier ice...
      ! ------------------------------------
      ! check the individual layers
      if(printBalance)then
        if(nGlce>0)then
          write(*,'(a,1x,10(f12.8,1x))') 'liqGlceInit         = ', liqGlceInit
          write(*,'(a,1x,10(f12.8,1x))') 'volFracLiq          = ', mLayerVolFracLiq(nSnow+nLake+nSoil+1:nLayers-noThetaChange)
          write(*,'(a,1x,10(f12.8,1x))') 'iLayerLiqFluxSnLaGl = ', flux_data%var(iLookFLUX%iLayerLiqFluxSnLaGl)%dat(nSnow+nLake+nSoil+1:nLayers-noThetaChange)*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'mLayerLiqFluxSnLaGl = ', flux_data%var(iLookFLUX%mLayerLiqFluxSnLaGl)%dat(nSnow+nLake+nSoil+1:nLayers-noThetaChange)*iden_water*data_step
          write(*,'(a,1x,10(f12.8,1x))') 'change volFracLiq   = ', mLayerVolFracLiq(nSnow+nLake+nSoil+1:nLayers-noThetaChange) - liqGlceInit
        endif
        deallocate(liqGlceInit, stat=err)
        if(err/=0)then
          message=trim(message)//'unable to deallocate space for the initial volumetric liquid water content of glacier ice'
          err=20; return
        endif
      endif
      ! check glacier ice balance
      if(nGlce>0)then
        ! compute the liquid water and ice content at the end of the time step
        balanceGlceWE = sum((iden_water*mLayerVolFracLiq(nSnow+nLake+nSoil+1:nLayers-noThetaChange)&
                           + iden_ice  *mLayerVolFracIce(nSnow+nLake+nSoil+1:nLayers-noThetaChange))&
                           * mLayerDepth(nSnow+nLake+nSoil+1:nLayers-noThetaChange))

        ! check the glacier ice water balance, remembering that averageGlceMelt will be negative since upwards flux
        massBalance = -averageGlceMelt*iden_water*data_step - (balanceGlceWE0-balanceGlceWE) - averageGlceSublimation*data_step
        if(abs(massBalance) > absConvTol_liquid*iden_water*10._rkind .and. checkMassBalance_ds)then
          write(*,'(a,1x,f20.10)') 'data_step             = ', data_step
          write(*,'(a,1x,f20.10)') 'balanceGlceWE0        = ', balanceGlceWE0
          write(*,'(a,1x,f20.10)') 'balanceGlceWE         = ', balanceGlceWE
          write(*,'(a,1x,f20.10)') 'sublimation           = ', averageGlceSublimation*data_step
          write(*,'(a,1x,f20.10)') 'averageGlceMelt       = ', averageGlceMelt*iden_water*data_step
          write(*,'(a,1x,f20.10)') 'massBalance           = ', massBalance
          message=trim(message)//'glacier ice does not balance'
          err=20; return
        end if
        ! save the glacier ice water equivalent change
        scalarGlceWE = scalarGlceWE + balanceGlceWE - balanceGlceWE0

        ! the top glacier layers keep their prescribed depth, refilled from below at their own ice and liquid fractions
        if(size(depthGlceTopLayer) == nGlce-noThetaChange)then
          mLayerDepth(nSnow+nLake+nSoil+1:nLayers-noThetaChange) = depthGlceTopLayer
          do jLayer=nSnow+nLake+nSoil+1,nLayers
            iLayerHeight(jLayer) = iLayerHeight(jLayer-1) + mLayerDepth(jLayer)
            mLayerHeight(jLayer) = (iLayerHeight(jLayer-1) + iLayerHeight(jLayer))/2._rkind
          end do
        end if

      else ! no glacier layers
        scalarGlceWE = 0._rkind
        balanceGlceWE = 0._rkind
      end if ! if glce layers exist
      
      ! -----
      ! * balance checks for the aquifer...
      ! ------------------------------------
      ! Currently no balance checks for the aquifer
      ! get the total aquifer storage at the end of the time step (kg m-2)
      balanceAquifer1 = scalarAquiferStorage*iden_water

      ! -----
      ! sum of water changes in all of the domains to get the total water change rate
      ! -------------------------------------------------------
      scalarTotalMassChange = ((scalarTotalSoilWat - balanceSoilWater0) + delLakeWat + delSWE + (balanceGlceWE-balanceGlceWE0) + delCanWat + (balanceAquifer1-balanceAquifer0))/data_step
      
      ! save the average mass change rate for the layers if glacier
      if (nGlce>0) then
        glacMass4AreaChange = glacMass4AreaChange + scalarTotalMassChange * data_step
      else
        glacMass4AreaChange = 0._rkind
      end if

      ! -----
      ! save the enthalpy or temperature component of enthalpy, and total enthalpy
      ! ----------------------------
      if(computeEnthalpy)then ! use enthTemp to conserve energy or compute energy balance  
        ! initialize the enthalpy
        scalarCanopyEnthalpy = scalarCanopyEnthTemp
        mLayerEnthalpy       = mLayerEnthTemp
        ! compute enthalpy for current values
        call enthTemp_or_enthalpy(&
                        ! input: data structures
                        .true.,                & ! intent(in):    flag to convert enthTemp to enthalpy
                        diag_data,             & ! intent(in):    model diagnostic variables for a local HRU
                        indx_data,             & ! intent(in):    model indices
                        ! input: ice content change
                        scalarCanopyIce,       & ! intent(in):    value for canopy ice content (kg m-2)
                        mLayerVolFracIce,      & ! intent(in):    vector of volumetric ice water content (-)
                        ! input/output: enthalpy
                        scalarCanopyEnthalpy,  & ! intent(inout): enthTemp to enthalpy of the vegetation canopy (J m-3)
                        mLayerEnthalpy,        & ! intent(inout): enthTemp to enthalpy of each layer (J m-3)
                        ! output: error control    
                        err,cmessage)            ! intent(out): error control
        if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
      end if

      if(enthalpyStateVec)then ! enthalpy as state variable
        ! initialize the temperature component of enthalpy
        scalarCanopyEnthTemp = scalarCanopyEnthalpy
        mLayerEnthTemp       = mLayerEnthalpy          
        ! compute temperature component of enthalpy for current values       
        call enthTemp_or_enthalpy(&
                        ! input: data structures
                        .false.,               & ! intent(in):    flag to convert enthalpy to enthTemp
                        diag_data,             & ! intent(in):    model diagnostic variables for a local HRU
                        indx_data,             & ! intent(in):    model indices
                        ! input: ice content change
                        scalarCanopyIce,       & ! intent(in):    value for canopy ice content (kg m-2)
                        mLayerVolFracIce,      & ! intent(in):    vector of volumetric ice water content (-)
                        ! input/output: enthalpy
                        scalarCanopyEnthTemp,  & ! intent(inout): enthalpy to enthTemp of the vegetation canopy (J m-3)
                        mLayerEnthTemp,        & ! intent(inout): enthalpy to enthTemp of each layer (J m-3)
                        ! output: error control    
                        err,cmessage)            ! intent(out): error control
        if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
      endif
      scalarTotalSnowEnthalpy = realMissing
      scalarTotalLakeEnthalpy = realMissing
      scalarTotalSoilEnthalpy = realMissing
      scalarTotalGlceEnthalpy = realMissing
      ! save the total enthalpies
      if(nSnow>0) scalarTotalSnowEnthalpy = sum(mLayerEnthalpy(1:nSnow) * mLayerDepth(1:nSnow))/sum(mLayerDepth(1:nSnow))
      if(nLake>0) scalarTotalLakeEnthalpy = sum(mLayerEnthalpy(nSnow+1:nSnow+nLake) * mLayerDepth(nSnow+1:nSnow+nLake))&
                                            /sum(mLayerDepth(nSnow+1:nSnow+nLake))
      if(nSoil>0) scalarTotalSoilEnthalpy = sum(mLayerEnthalpy(nSnow+nLake+1:nSnow+nLake+nSoil) * mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))&
                                            /sum(mLayerDepth(nSnow+nLake+1:nSnow+nLake+nSoil))
      if(nGlce>0) scalarTotalGlceEnthalpy = sum(mLayerEnthalpy(nSnow+nLake+nSoil+1:nLayers) * mLayerDepth(nSnow+nLake+nSoil+1:nLayers))&
                                            /sum(mLayerDepth(nSnow+nLake+nSoil+1:nLayers))
      
      ! -----
      ! * frozen ground: the frost table and the active layer...
      ! --------------------------------------------------------
      ! the frost table is the top of the shallowest frozen layer, the active layer the ground above the frozen base
      if(nSoil>0)then
        associate(&
          scalarFrostTableDepth  => diag_data%var(iLookDIAG%scalarFrostTableDepth)%dat(1) ,& ! depth to the top of the shallowest frozen soil layer (m)
          scalarActiveLayerDepth => diag_data%var(iLookDIAG%scalarActiveLayerDepth)%dat(1) ) ! thickness of the soil above the perennially frozen ground (m)
          scalarFrostTableDepth  = realMissing
          scalarActiveLayerDepth = realMissing
          do iLayer=nSnow+nLake+1,nSnow+nLake+nSoil ! down from the surface to the first frozen layer
            if(mLayerVolFracIce(iLayer) > verySmall)then
              scalarFrostTableDepth = iLayerHeight(iLayer-1)
              exit
            end if
          end do
          do iLayer=nSnow+nLake+nSoil,nSnow+nLake+1,-1 ! up from the base through the frozen run
            if(mLayerVolFracIce(iLayer) <= verySmall) exit
            scalarActiveLayerDepth = iLayerHeight(iLayer-1)
          end do
        end associate
      end if

      ! save what the next step starts from, for a restart
      prog_data%var(iLookPROG%mLayerEnthTempLast)%dat(:) = diag_data%var(iLookDIAG%mLayerEnthTemp)%dat(:)
      prog_data%var(iLookPROG%scalarCanopyAirVPlast)%dat(1) = diag_data%var(iLookDIAG%scalarVP_CanopyAir)%dat(1)

      ! save the surface temperature (just to make things easier to visualize)
      prog_data%var(iLookPROG%scalarSurfaceTemp)%dat(1) = prog_data%var(iLookPROG%mLayerTemp)%dat(1)

    end associate ! end association of local variables with information in the data structures

  end associate canopy  ! end association to canopy parameters

  ! restore the number and the prescribed depths of the top glacier ice layers if any were merged within the step
  call restoreGlceLayers(err,cmessage)
  if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
  if(allocated(depthGlceTopLayer)) deallocate(depthGlceTopLayer)

  ! overwrite flux data with timestep-average value for all flux_mean vars, hard-coded to happen
  if(.not.backwardsCompatibility)then
    do iVar=1,size(flux_mean%var)
      flux_data%var(averageFlux_meta(iVar)%ixParent)%dat = flux_mean%var(iVar)%dat
    end do
  end if

  if(nsub>50000)then
    write(message,'(a,i0)') trim(cmessage)//'number of sub-steps > 50000 for HRU ', hruId
    err=20; return
  end if

  ! get the end time
  CALL system_clock(i_end)
  elapsed_time = REAL(i_end - i_start) / REAL(count_rate)

  ! get the elapsed time
  diag_data%var(iLookDIAG%wallClockTime)%dat(1) = elapsed_time

contains

 subroutine restoreGlceLayers(err,message)
  ! *** Restore the top glacier ice layers to the depths they had at the start of the step ***
  ! The top glacier layers keep a prescribed depth: the ice they lose to melt is replaced from the glacier beneath (the
  ! mass change is in scalarGlceWE). A top layer thinned below zminLayer is merged into the one beneath by layerMerge
  ! within the step; here the count is restored by dividing the top layer back (layerDivide duplicates its state and
  ! every other vector of the layer, so the step's diagnostics stay defined), and the depths and heights are reset.
  integer(i4b),intent(out)   :: err       ! error code
  character(*),intent(out)   :: message   ! error message
  integer(i4b)               :: iLayer    ! layer index
  logical(lgt)               :: divideLayer ! flag to denote that a layer was divided
  err=0; message='restoreGlceLayers/'
  if(nGlce==0 .or. .not.allocated(depthGlceTopLayer)) return
  if(size(depthGlceTopLayer) == nGlce-noThetaChange) return ! no layers merged: the depths were reset in place
  if(size(depthGlceTopLayer) < nGlce-noThetaChange)then ! this should not happen
    err=20; message=trim(message)//'more top glacier ice layers than at the start of the step'; return
  end if

  ! divide the top layer back until the count is restored
  do iLayer = 1, size(depthGlceTopLayer)-(nGlce-noThetaChange)
    call layerDivide(&
                  ! input/output: model data structures
                  .true.,                      & ! intent(in):    flag to denote that we are dividing glacier ice layers
                  maxGlceLayers,               & ! intent(in):    maximum number of ice layers
                  model_decisions,             & ! intent(in):    model decisions
                  mpar_data,                   & ! intent(in):    model parameters
                  indx_data,                   & ! intent(inout): type of each layer
                  prog_data,                   & ! intent(inout): model prognostic variables for a local HRU
                  diag_data,                   & ! intent(inout): model diagnostic variables for a local HRU
                  flux_data,                   & ! intent(inout): model fluxes for a local HRU
                  ! output
                  divideLayer,                 & ! intent(out): flag to denote that layers were modified
                  err,cmessage)                  ! intent(out): error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
    if(.not.divideLayer)then; err=20; message=trim(message)//'expected to divide the top glacier ice layer'; return; end if
  end do
  ! save the number of layers, and recompute the indices for the model state variables
  nGlce   = indx_data%var(iLookINDEX%nGlce)%dat(1)
  nLayers = indx_data%var(iLookINDEX%nLayers)%dat(1)
  call indexState(computeVegFlux,                    & ! intent(in):    flag to denote if computing the vegetation flux
                  includeAquifer,                    & ! intent(in):    flag to denote if included the aquifer
                  nSnow,nLake,nSoil,nGlce,nLayers,   & ! intent(in):    number of layers, and total number of layers
                  indx_data,                         & ! intent(inout): indices defining model states and layers
                  err,cmessage)                        ! intent(out):   error control
  if(err/=0)then; message=trim(message)//trim(cmessage); return; end if

  ! reset the glacier depths, and recalculate the layer heights
  ! NOTE: through the data structure, since the vectors were just reallocated
  associate(&
   mLayerDepth  => prog_data%var(iLookPROG%mLayerDepth)%dat  ,& ! depth of each layer (m)
   iLayerHeight => prog_data%var(iLookPROG%iLayerHeight)%dat ,& ! height of the layer interfaces (m)
   mLayerHeight => prog_data%var(iLookPROG%mLayerHeight)%dat  & ! height of the layer mid-points (m)
   )
   mLayerDepth(nSnow+nLake+nSoil+1:nLayers-noThetaChange) = depthGlceTopLayer
   do iLayer=nSnow+nLake+nSoil+1,nLayers
     iLayerHeight(iLayer) = iLayerHeight(iLayer-1) + mLayerDepth(iLayer)
     mLayerHeight(iLayer) = (iLayerHeight(iLayer-1) + iLayerHeight(iLayer))/2._rkind
   end do
  end associate
 end subroutine restoreGlceLayers

 subroutine initialize_coupled_em
  ! *** Initialize steps for coupled_em subroutine ***
  ! Notes: - created to ensure certain variables are initialized prior to use in calculations
  !        - based on warnings from the SUMMA debug build (e.g., -Wall flag)
  !        - additional initial operations may be added here in the future

  ! initialize variables
  innerEffRainfall     = 0._rkind   ! inner step average effective rainfall into snow (kg m-2 s-1) 
  sumCanopySublimation = 0._rkind   ! sum of sublimation from the vegetation canopy (kg m-2 s-1) over substep
  sumLatHeatCanopyEvap = 0._rkind   ! sum of latent heat flux for evaporation from the canopy to the canopy air space (W m-2) over substep
  sumSenHeatCanopy     = 0._rkind   ! sum of sensible heat flux from the canopy to the canopy air space (W m-2) over substep
  sumSnowSublimation   = 0._rkind   ! sum of sublimation from the snow surface (kg m-2 s-1) over substep
  sumLakeSublimation   = 0._rkind   ! sum of sublimation from the lake ice surface (kg m-2 s-1) over substep
  sumGlceSublimation   = 0._rkind   ! sum of sublimation from the glacier ice surface (kg m-2 s-1) over substep
  sumStepSize          = 0._rkind   ! sum solution step for the data step
  innerBalance         = 0._rkind   ! mean total balance array

  ! get initial value of nLayers
  nSnow = count(indx_data%var(iLookINDEX%layerType)%dat==iname_snow)
  nLake = count(indx_data%var(iLookINDEX%layerType)%dat==iname_lake)
  nSoil = count(indx_data%var(iLookINDEX%layerType)%dat==iname_soil)
  nGlce = count(indx_data%var(iLookINDEX%layerType)%dat==iname_glce)
  nLayers = nSnow + nLake + nSoil + nGlce

  noThetaChange = indx_data%var(iLookINDEX%noThetaChange)%dat(1) ! number of layers with no change in total water content (bottom layers)

  ! allocate and initialize using the initial value of nLayers
  allocate(innerBalanceLayerMass(nLayers)); innerBalanceLayerMass = realMissing ! mean total balance of mass in layers, missing until a solve computes it
  allocate(innerBalanceLayerNrg(nLayers));  innerBalanceLayerNrg = realMissing ! mean total balance of energy in layers, missing until a solve computes it
  allocate(mLayerVolFracIceInit(nLayers));  mLayerVolFracIceInit = prog_data%var(iLookPROG%mLayerVolFracIce)%dat ! volume fraction of water ice
  if(nGlce>0)then ! depth of the top glacier layer at the beginning of the data step (deallocated after the glacier balance check)
    allocate(depthGlceTopLayer(nGlce-noThetaChange))
    depthGlceTopLayer = prog_data%var(iLookPROG%mLayerDepth)%dat(nSnow+nLake+nSoil+1:nLayers-noThetaChange)
  end if

  ! initialize the numerix tracking variables
  indx_data%var(iLookINDEX%numberFluxCalc       )%dat(1) = 0  ! number of flux calculations                     (-)
  indx_data%var(iLookINDEX%numberStateSplit     )%dat(1) = 0  ! number of state splitting solutions             (-)
  indx_data%var(iLookINDEX%numberDomainSplitNrg )%dat(1) = 0  ! number of domain splitting solutions for energy (-)
  indx_data%var(iLookINDEX%numberDomainSplitMass)%dat(1) = 0  ! number of domain splitting solutions for mass   (-)
  indx_data%var(iLookINDEX%numberScalarSolutions)%dat(1) = 0  ! number of scalar solutions                      (-)

  ! initialize surface melt pond
  sfcMeltPond       = 0._rkind  ! change in storage associated with the surface melt pond (kg m-2)

  ! initialize average over data_step (averaged over substep in varSubstep)
  meanCanopySublimation = 0._rkind ! mean canopy sublimation
  meanLatHeatCanopyEvap = 0._rkind ! mean latent heat flux for evaporation from the canopy
  meanSenHeatCanopy     = 0._rkind ! mean sensible heat flux from the canopy
  effRainfall           = 0._rkind ! mean total effective rainfall over snow
  averageSnowSublimation= 0._rkind ! mean sublimation from the snow surface
  averageLakeSublimation= 0._rkind ! mean sublimation from the lake ice surface
  averageGlceSublimation= 0._rkind ! mean sublimation from the glacier ice surface

  diag_data%var(iLookDIAG%meanStepSize)%dat(1) = 0._rkind ! mean step size over data_step
  diag_data%var(iLookDIAG%numSteps)%dat(1)     = 0._rkind ! accepted solver steps over data_step

  ! Need mean soil compression for balance checks but it is not in flux structure so handle differently 
  !  This will be a problem if nSoil changes (currently not possible)-- then might need to not keep the average
  allocate(meanSoilCompress(nSoil))
  allocate(innerSoilCompress(nSoil))
  meanSoilCompress = 0._rkind ! mean total soil compression

  ! initialize the balance checks
  meanBalance = 0._rkind

  ! start by assuming that the step is successful
  stepFailure  = .false.
  doLayerMerge = .false.

  ! initialize flags to modify the veg layers or modify snow layers
  modifiedLayers    = .false.    ! flag to denote that snow layers were modified
  modifiedVegState  = .false.    ! flag to denote that vegetation states were modified

 end subroutine initialize_coupled_em

end subroutine coupled_em

! **************************************************************************************************************
! private subroutine add_weighted: dst = dst + src*wght, without the temporary added for possibly aliased pointers
! **************************************************************************************************************
subroutine add_weighted(dst,src,wght)
  real(rkind),intent(inout) :: dst(:)  ! accumulated values
  real(rkind),intent(in)    :: src(:)  ! values added
  real(rkind),intent(in)    :: wght    ! weight applied to src
  dst = dst + src*wght
end subroutine add_weighted


! *********************************************************************************************************
! private subroutine implctMelt: compute melt of the "snow without a layer"
! *********************************************************************************************************
subroutine implctMelt(&
                      ! input/output: integrated snowpack properties
                      scalarSWE,         & ! intent(inout): snow water equivalent (kg m-2)
                      scalarSnowDepth,   & ! intent(inout): snow depth (m)
                      scalarSfcMeltPond, & ! intent(out):   surface melt pond (kg m-2)
                      ! input/output: properties of the upper-most soil layer
                      soilTemp,          & ! intent(inout): surface layer temperature (K)
                      soilDepth,         & ! intent(inout): surface layer depth (m)
                      soilHeatcap,       & ! intent(in):    surface layer volumetric heat capacity (J m-3 K-1)
                      ! output: error control
                      err,message        ) ! intent(out): error control
  ! -----------------------------------------------------------------------------------------------------------
  implicit none
  ! input/output: integrated snowpack properties
  real(rkind),intent(inout)    :: scalarSWE          ! snow water equivalent (kg m-2)
  real(rkind),intent(inout)    :: scalarSnowDepth    ! snow depth (m)
  real(rkind),intent(out)      :: scalarSfcMeltPond  ! surface melt pond (kg m-2)
  ! input/output: properties of the upper-most soil layer
  real(rkind),intent(inout)    :: soilTemp           ! surface layer temperature (K)
  real(rkind),intent(inout)    :: soilDepth          ! surface layer depth (m)
  real(rkind),intent(in)       :: soilHeatcap        ! surface layer volumetric heat capacity (J m-3 K-1)
  ! output: error control
  integer(i4b),intent(out)     :: err                ! error code
  character(*),intent(out)     :: message            ! error message
  ! local variables
  real(rkind)                  :: nrgRequired        ! energy required to melt all the snow (J m-2)
  real(rkind)                  :: nrgAvailable       ! energy available to melt the snow (J m-2)
  real(rkind)                  :: snwDensity         ! snow density (kg m-3)
  ! initialize error control
  err=0; message='implctMelt/'

  if(scalarSWE > 0._rkind)then
    ! only melt if temperature of the top soil layer is greater than Tfreeze
    if(soilTemp > Tfreeze)then
      ! compute the energy required to melt all the snow (J m-2)
      nrgRequired     = scalarSWE*LH_fus
      ! compute the energy available to melt the snow (J m-2)
      nrgAvailable    = soilHeatcap*(soilTemp - Tfreeze)*soilDepth
      ! compute the snow density (not saved)
      snwDensity      = scalarSWE/scalarSnowDepth
      ! compute the amount of melt, and update SWE (kg m-2)
      if(nrgAvailable > nrgRequired)then
        scalarSfcMeltPond  = scalarSWE
        scalarSWE          = 0._rkind
      else
        scalarSfcMeltPond  = nrgAvailable/LH_fus
        scalarSWE          = scalarSWE - scalarSfcMeltPond
      end if
      ! update depth
      scalarSnowDepth = scalarSWE/snwDensity
      ! update temperature of the top soil layer (K)
      soilTemp =  soilTemp - (LH_fus*scalarSfcMeltPond/soilDepth)/soilHeatcap
    else  ! melt is zero if the temperature of the top soil layer is less than Tfreeze
      scalarSfcMeltPond = 0._rkind  ! kg m-2
    end if ! (if the temperature of the top soil layer is greater than Tfreeze)
  else  ! melt is zero if the "snow without a layer" does not exist
    scalarSfcMeltPond = 0._rkind  ! kg m-2
  end if ! (if the "snow without a layer" exists)

end subroutine implctMelt

end module coupled_em_module

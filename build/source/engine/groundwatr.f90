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

module groundwatr_module

! data types
USE nr_type
USE scratch_module,only:sizeScratch  ! size the per-thread scratch arrays

! model constants
USE multiconst,only:iden_water   ! density of water (kg m-3)

! length of the data step, the longest a layer drains before the outflow is recomputed
USE globalData,only:data_step    ! length of the data step (s)
USE globalData,only:verySmall    ! a small number

! derived types to define the data structures
USE data_types,only:&
                    var_dlength,        & ! data vector with variable length dimension (rkind)
                    in_type_groundwatr, & ! intent(in) arguments for groundwatr call
                    io_type_groundwatr, & ! intent(inout) arguments for groundwatr call
                    out_type_groundwatr   ! intent(out) arguments for groundwatr call

! named variables defining elements in the data structures
USE var_lookup,only:iLookPROG    ! named variables for structure elements
USE var_lookup,only:iLookDIAG    ! named variables for structure elements
USE var_lookup,only:iLookFLUX    ! named variables for structure elements
USE var_lookup,only:iLookPARAM   ! named variables for structure elements

! model decision structures
USE globalData,only:model_decisions        ! model decision structure
USE var_lookup,only:iLookDECISIONS         ! named variables for elements of the decision structure

! look-up values for the choice of hydraulic conductivity profile
USE mDecisions_module,only: &
 constant,                  & ! constant hydraulic conductivity with depth
 powerLaw_profile,          & ! power-law profile
 expLaw_profile               ! exponential profile

! privacy
implicit none
private
public :: groundwatr
contains

! ************************************************************************************************
! public subroutine groundwatr: compute the groundwater sink term in Richards' equation
! ************************************************************************************************
! We assume that water available for shallow groundwater flow includes is all water above
! "field capacity" below the depth zCrit, where zCrit is defined as the lowest point in the soil
! profile where the volumetric liquid water content is less than field capacity.
!
! We further assume that transmssivity (m2 s-1) for each layer is defined assuming that the water
! available for saturated flow is located at the bottom of the soil profile. Specifically:
!  trTotal(iLayer) = tran0*xTrans(zActive(iLayer))
!  trSoil(iLayer)  = trTotal(iLayer) - trTotal(iLayer+1)
! where zActive(iLayer) is the effective water table thickness for all layers up to and including
! the current layer (working from the bottom to the top).
!
! Transmissivity is the vertical integral of the hydraulic conductivity profile, so xTrans follows
! whichever profile satHydCond used, for saturated thickness s and total soil depth D:
!  powerLaw_profile: tran0 = kAnisotropic*K_0*D/zScale_TOPMODEL, xTrans = (s/D)**zScale_TOPMODEL
!  expLaw_profile:   tran0 = kAnisotropic*K_0/f_hydCond,         xTrans = exp(-f*(D-s)) - exp(-f*D)
! Both give xTrans=0 at s=0. The exponential form keeps conductivity finite at the base of the soil,
! which matters for glacier debris where melt enters through the bottom boundary.
!
! The outflow from each layer is then (m3 s-1)
!  mLayerOutflow(iLayer) = trSoil(iLayer)*tan_slope*contourLength
! where contourLength is the width of a hillslope (m) parallel to a stream
! ************************************************************************************************
subroutine groundwatr(&
                      ! input: model control, state variables, and diagnostic variables
                      in_groundwatr,                          & ! intent(in): model control, state variables, and diagnostic variables
                      ! input/output: data structures
                      mpar_data,                              & ! intent(in):    model parameters
                      prog_data,                              & ! intent(in):    model prognostic variables for a local HRU
                      flux_data,                              & ! intent(inout): model fluxes for a local HRU
                      ! input-output: baseflow
                      io_groundwatr,                          & ! intent(inout): index of lowest saturated layer (NOTE: only computed on the first iteration)
                      ! output: baseflow and error control
                      out_groundwatr)                           ! intent(out):   baseflow and error control
  ! ---------------------------------------------------------------------------------------
  implicit none
  ! input: model control, state variables, and diagnostic variables
  type(in_type_groundwatr),intent(in)    :: in_groundwatr     ! model control, state variables, and diagnostic variables
  ! input-output: data structures
  type(var_dlength),intent(in)           :: mpar_data         ! model parameters
  type(var_dlength),intent(in)           :: prog_data         ! prognostic variables for a local HRU
  type(var_dlength),intent(inout)        :: flux_data         ! model fluxes for a local HRU
  ! input-output: baseflow
  type(io_type_groundwatr),intent(inout) :: io_groundwatr     ! index of lowest saturated layer (NOTE: only computed on the first iteration)
  ! output: baseflow and error control
  type(out_type_groundwatr),intent(inout):: out_groundwatr    ! baseflow and error control
  ! general local variables
  integer(i4b)                           :: iLayer            ! index of soil layer
  real(rkind)                            :: fieldCapacity_use(in_groundwatr%nSoil) ! water content below which a layer does not drain laterally (-)
  character(len=256)                     :: cmessage          ! error message
  ! ***************************************************************************************
  ! associate variables in data structures
  if(allocated(out_groundwatr % mLayerBaseflow))then ! reuse the components unless the number of soil layers changed
    if(size(out_groundwatr % mLayerBaseflow)/=in_groundwatr%nSoil) deallocate(out_groundwatr % mLayerBaseflow,out_groundwatr % dBaseflow_dWat,out_groundwatr % dBaseflow_dTk)
  end if
  if(.not.allocated(out_groundwatr % mLayerBaseflow)) allocate(out_groundwatr % mLayerBaseflow(in_groundwatr%nSoil),&
           out_groundwatr % dBaseflow_dWat(in_groundwatr%nSoil,in_groundwatr%nSoil),out_groundwatr % dBaseflow_dTk(in_groundwatr%nSoil,in_groundwatr%nSoil))
  associate(&
    ! input: model control
    nSnow               => in_groundwatr % nSnow,                              & ! intent(in):    [i4b] number of snow layers
    nLake               => in_groundwatr % nLake,                              & ! intent(in):    [i4b] number of lake layers
    nSoil               => in_groundwatr % nSoil,                              & ! intent(in):    [i4b] number of soil layers
    nGlce               => in_groundwatr % nGlce,                              & ! intent(in):    [i4b] number of glacier ice layers
    getSatDepth         => in_groundwatr % firstFluxCall,                      & ! intent(in):    [lgt] logical flag to compute index of the lowest saturated layer
    ! input: diagnostic variables
    mLayerVolFracLiq    => in_groundwatr % mLayerVolFracLiqTrial,              & ! intent(in):    [dp] volumetric fraction of liquid water (-)
    mLayerVolFracIce    => in_groundwatr % mLayerVolFracIceTrial,              & ! intent(in):    [dp] volumetric fraction of ice (-)
    ! input: derivatives
    dVolTot_dPsi0       => in_groundwatr % dVolTot_dPsi0,                      & ! intent(in):    [dp] derivative in total volumetric water content w.r.t. matric head (m-1)
    mLayerdTheta_dPsi   => in_groundwatr % mLayerdTheta_dPsi,                  & ! intent(in):    [dp] derivative in liquid water content w.r.t. matric potential (m-1)
    mLayerdTheta_dTk    => in_groundwatr % mLayerdTheta_dTk,                   & ! intent(in):    [dp] derivative in volumetric liquid water content w.r.t. temperature (K-1)
    ! input: baseflow parameters
    fieldCapacity       => mpar_data%var(iLookPARAM%fieldCapacity)%dat(1),     & ! intent(in):    [dp] field capacity (-)
    theta_sat           => mpar_data%var(iLookPARAM%theta_sat)%dat,            & ! intent(in):    [dp] soil porosity (-)
    theta_res           => mpar_data%var(iLookPARAM%theta_res)%dat,            & ! intent(in):    [dp] soil residual volumetric water content (-)
    ! input-output: baseflow
    ixSaturation        => io_groundwatr % ixSaturation,                       & ! intent(inout): [i4b] index of lowest saturated layer (NOTE: only computed on the first iteration)
    ! output: diagnostic variables
    scalarExfiltration  => flux_data%var(iLookFLUX%scalarExfiltration)%dat(1), & ! intent(out):   [dp]    exfiltration from the soil profile (m s-1)
    mLayerColumnOutflow => flux_data%var(iLookFLUX%mLayerColumnOutflow)%dat,   & ! intent(out):   [dp(:)] column outflow from each soil layer (m3 s-1)
    mLayerColumnInflow  => flux_data%var(iLookFLUX%mLayerColumnInflow)%dat,    & ! intent(in):    [dp(:)] lateral inflow into each soil layer (m3 s-1)
    area                => prog_data%var(iLookPROG%DOMarea)%dat(1),            & ! intent(in):    [dp]    domain area (m2)
    ! output: baseflow
    mLayerBaseflow      => out_groundwatr % mLayerBaseflow,                    & ! intent(out):   [dp(:)]   baseflow from each soil layer (m s-1)
    dBaseflow_dWat      => out_groundwatr % dBaseflow_dWat,                    & ! intent(out):   [dp(:,:)] derivative in baseflow w.r.t. soil water characteristic
    dBaseflow_dTk       => out_groundwatr % dBaseflow_dTk,                     & ! intent(out):   [dp(:,:)] derivative in baseflow w.r.t. temperature (m s-1 K-1)
    ! output: error control
    err                 => out_groundwatr % err,                               & ! intent(out):   [i4b]       error code
    message             => out_groundwatr % cmessage                           & ! intent(out):   [character] error message
    )  ! end association to variables in data structures

    ! initialize error control
    err=0; message='groundwatr/'

    ! ************************************************************************************************
    ! (1) compute the "active" portion of the soil profile
    ! ************************************************************************************************
    fieldCapacity_use = fieldCapacity
    if(nGlce>0) fieldCapacity_use = theta_res(1:nSoil) ! over glacier ice all water above the residual is "active" for flow

    ! get index of the layer closest to surface that is more than field capacity (NOTE: only compute on the first flux call)
    if (getSatDepth) then
      ixSaturation = nSoil+1  ! unsaturated profile when ixSaturation>nSoil
      do iLayer=nSoil,1,-1  ! start at the lowest soil layer and work upwards to the top layer
        if (mLayerVolFracLiq(iLayer) > fieldCapacity_use(iLayer)) then; ixSaturation = iLayer  ! index of saturated layer -- keeps getting over-written as move upwards
        else if (ixSaturation > nSoil .and. nGlce==0 .and. &
                 mLayerVolFracLiq(iLayer) + mLayerVolFracIce(iLayer) > fieldCapacity_use(iLayer)) then; cycle ! ice-held layer below: water perches on it
        else; exit; end if                                                         ! only consider saturated layer at the bottom of the soil profile
      end do  ! end looping through soil layers
    end if

    ! check for an early return (no layers are "active")
    if (ixSaturation > nSoil) then
      scalarExfiltration     = 0._rkind   ! exfiltration from the soil profile (m s-1)
      out_groundwatr%dExfil_dDrive = 0._rkind ! derivative of exfiltration w.r.t. the column surplus it returns (-)
      mLayerColumnOutflow(:) = 0._rkind   ! column outflow from each soil layer (m3 s-1)
      mLayerBaseflow(1:nSoil) = -mLayerColumnInflow(1:nSoil)/area ! nothing drains out, but lateral inflow still arrives (m s-1)
      dBaseflow_dWat(:,:)    = 0._rkind   ! derivative in baseflow w.r.t. soil water characteristic
      dBaseflow_dTk(:,:)     = 0._rkind   ! derivative in baseflow w.r.t. temperature (m s-1 K-1)
      return
    end if  ! if some layers are saturated

    ! ************************************************************************************************
    ! (2) compute the baseflow flux and its derivative w.r.t matric head and temperature
    ! ************************************************************************************************

    ! use private subroutine to compute baseflow (for multiple calls for numerical Jacobian)
    call computBaseflow(&
                          ! input: control and state variables
                          nSnow,                   & ! intent(in):    number of snow layers
                          nLake,                   & ! intent(in):    number of lake layers
                          nSoil,                   & ! intent(in):    number of soil layers
                          nGlce,                   & ! intent(in):    number of glacier ice layers
                          ixSaturation,            & ! intent(in):    index of upper-most "saturated" layer
                          mLayerVolFracLiq,        & ! intent(in):    volumetric fraction of liquid water in each soil layer (-)
                          mLayerVolFracIce,        & ! intent(in):    volumetric fraction of ice in each soil layer (-)
                          ! input/output: data structures
                          mpar_data,               & ! intent(in):    model parameters
                          prog_data,               & ! intent(in):    model prognostic variables for a local HRU
                          flux_data,               & ! intent(inout): model fluxes for a local HRU
                          ! derivatives
                          dVolTot_dPsi0,           & ! intent(in):    derivative in total volumetric water content w.r.t. matric head (m-1)
                          mLayerdTheta_dPsi,       & ! intent(in):    derivative in liquid water content w.r.t. matric potential (m-1)
                          mLayerdTheta_dTk,        & ! intent(in):    derivative in volumetric liquid water content w.r.t. temperature (K-1)
                          in_groundwatr%dqTop_dHydStateVec, & ! intent(in): derivative in the soil surface flux w.r.t. hydrology state in each soil layer
                          in_groundwatr%dqTop_dNrgStateVec, & ! intent(in): derivative in the soil surface flux w.r.t. temperature in each soil layer (m s-1 K-1)
                          in_groundwatr%dqBot_dHydState,    & ! intent(in): derivative in the soil bottom flux w.r.t. hydrology state in the bottom soil layer
                          in_groundwatr%dqBot_dNrgState,    & ! intent(in): derivative in the soil bottom flux w.r.t. temperature in the bottom soil layer (m s-1 K-1)
                          ! output: fluxes and derivatives
                          mLayerBaseflow,          & ! intent(out):   baseflow flux in each soil layer (m s-1)
                          dBaseflow_dWat,          & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                          dBaseflow_dTk,           & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                          out_groundwatr%dExfil_dDrive, & ! intent(out): derivative of exfiltration w.r.t. the column surplus it returns (-)
                          err, cmessage)             ! intent(out):   error control
   if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
   ! end association to variables in data structures
  end associate

end subroutine groundwatr


! ***********************************************************************************************************************
! * private subroutine computBaseflow: compute the baseflow flux and its derivative w.r.t. volumetric liquid water content
! ***********************************************************************************************************************
subroutine computBaseflow(&
                          ! input: control and state variables
                          nSnow,                         & ! intent(in):    number of snow layers
                          nLake,                         & ! intent(in):    number of lake layers
                          nSoil,                         & ! intent(in):    number of soil layers
                          nGlce,                         & ! intent(in):    number of glacier ice layers
                          ixSaturation,                  & ! intent(in):    index of upper-most "saturated" layer
                          mLayerVolFracLiq,              & ! intent(in):    volumetric fraction of liquid water in each soil layer (-)
                          mLayerVolFracIce,              & ! intent(in):    volumetric fraction of ice in each soil layer (-)
                          ! input/output: data structures
                          mpar_data,                     & ! intent(in):    model parameters
                          prog_data,                     & ! intent(in):    model prognostic variables for a local HRU
                          flux_data,                     & ! intent(inout): model fluxes for a local HRU
                          ! derivatives
                          dVolTot_dPsi0,                 & ! intent(in):    derivative in total volumetric water content w.r.t. matric head (m-1)
                          mLayerdTheta_dPsi,             & ! intent(in):    derivative in liquid water content w.r.t. matric potential (m-1)
                          mLayerdTheta_dTk,              & ! intent(in):    derivative in volumetric liquid water content w.r.t. temperature (K-1)
                          dqTop_dHydStateVec,            & ! intent(in):    derivative in the soil surface flux w.r.t. hydrology state in each soil layer
                          dqTop_dNrgStateVec,            & ! intent(in):    derivative in the soil surface flux w.r.t. temperature in each soil layer (m s-1 K-1)
                          dqBot_dHydState,               & ! intent(in):    derivative in the soil bottom flux w.r.t. hydrology state in the bottom soil layer
                          dqBot_dNrgState,               & ! intent(in):    derivative in the soil bottom flux w.r.t. temperature in the bottom soil layer (m s-1 K-1)
                          ! output: fluxes and derivatives
                          mLayerBaseflow,                & ! intent(out):   baseflow flux in each soil layer (m s-1)
                          dBaseflow_dWat,                & ! intent(out):   derivative in baseflow w.r.t. soil water characteristic
                          dBaseflow_dTk,                 & ! intent(out):   derivative in baseflow w.r.t. temperature (m s-1 K-1)
                          dExfil_dDrive,                 & ! intent(out):   derivative of exfiltration w.r.t. the column surplus it returns (-)
                          ! error handling
                          err, message)                    ! intent(out):   error control
  USE soil_utils_module,only:iceImpede        ! compute the ice impedance factor
  USE soil_utils_module,only:dIceImpede_dTemp ! compute the derivative in the ice impedance factor w.r.t. temperature (K-1)
  implicit none
  ! ---------------------------------------------------------------------------------------
  ! * dummy variables
  ! ---------------------------------------------------------------------------------------
  ! input: control and state variables
  integer(i4b),intent(in)          :: nSnow                   ! number of snow layers
  integer(i4b),intent(in)          :: nLake                   ! number of lake layers
  integer(i4b),intent(in)          :: nSoil                   ! number of soil layers
  integer(i4b),intent(in)          :: nGlce                   ! number of glacier ice layers
  integer(i4b),intent(in)          :: ixSaturation            ! index of upper-most "saturated" layer
  real(rkind),intent(in)           :: mLayerVolFracLiq(:)     ! volumetric fraction of liquid water (-)
  real(rkind),intent(in)           :: mLayerVolFracIce(:)     ! volumetric fraction of ice (-)
  ! input/output: data structures
  type(var_dlength),intent(in)     :: mpar_data               ! model parameters
  type(var_dlength),intent(in)     :: prog_data               ! prognostic variables for a local HRU
  type(var_dlength),intent(inout)  :: flux_data               ! model fluxes for a local HRU
  ! derivatives
  real(rkind),intent(in)           :: dVolTot_dPsi0(:)        ! derivative in total volumetric water content w.r.t. matric head (m-1)
  real(rkind),intent(in)           :: mLayerdTheta_dPsi(:)    ! derivative in liquid water content w.r.t. matric potential (m-1)
  real(rkind),intent(in)           :: mLayerdTheta_dTk(:)     ! derivative in volumetric liquid water content w.r.t. temperature (K-1)
  real(rkind),intent(in)           :: dqTop_dHydStateVec(:)   ! derivative in the soil surface flux w.r.t. hydrology state in each soil layer
  real(rkind),intent(in)           :: dqTop_dNrgStateVec(:)   ! derivative in the soil surface flux w.r.t. temperature in each soil layer (m s-1 K-1)
  real(rkind),intent(in)           :: dqBot_dHydState         ! derivative in the soil bottom flux w.r.t. hydrology state in the bottom soil layer
  real(rkind),intent(in)           :: dqBot_dNrgState         ! derivative in the soil bottom flux w.r.t. temperature in the bottom soil layer (m s-1 K-1)
  ! output: baseflow
  real(rkind),intent(out)          :: mLayerBaseflow(:)       ! baseflow from each soil layer (m s-1)
  real(rkind),intent(out)          :: dBaseflow_dWat(:,:)     ! derivative in baseflow w.r.t. soil water characteristic
  real(rkind),intent(out)          :: dBaseflow_dTk(:,:)      ! derivative in baseflow w.r.t. temperature (m s-1 K-1)
  real(rkind),intent(out)          :: dExfil_dDrive           ! derivative of exfiltration w.r.t. the column surplus it returns (-)
  ! error handling
  integer(i4b), intent(out)        :: err                     ! error code
  character(*), intent(out)        :: message                 ! error message
  ! ---------------------------------------------------------------------------------------
  ! * local variables
  ! ---------------------------------------------------------------------------------------
  ! general local variables
  integer(i4b)                       :: iLayer,jLayer         ! index of model layer
  ! local variables for the ice impedance of the lateral flow
  real(rkind),allocatable,save       :: iceImpedeFac(:)       ! ice impedance factor of each soil layer (-)
  real(rkind),allocatable,save       :: dIceImpede_dT(:)      ! derivative in the ice impedance factor w.r.t. temperature (K-1)
  real(rkind)                        :: dImpede_dLiq          ! derivative in the ice impedance factor w.r.t. liquid water, zero in SUMMA (-)
  real(rkind),allocatable,save       :: trSoilNoIce(:)        ! transmissivity of each layer before the ice impedance (m2 s-1)
  ! local variables for the exfiltration
  real(rkind)                        :: totalColumnInflow     ! total column inflow (m s-1)
  real(rkind)                        :: totalColumnOutflow    ! total column outflow (m s-1)
  real(rkind)                        :: availStorage          ! available storage (m)
  real(rkind),parameter              :: xMinEval=0.002_rkind  ! minimum value to evaluate the exfiltration function (m)
  real(rkind),parameter              :: xCenter=0.001_rkind   ! center of the exfiltration function (m)
  real(rkind),parameter              :: xWidth=0.0001_rkind   ! width of the exfiltration function (m)
  real(rkind)                        :: expF,logF             ! logistic smoothing function (-)
  real(rkind),allocatable,save       :: fieldCapacity_use(:)     ! water content below which a layer does not drain laterally (-)
  real(rkind)                        :: kAnisotropic_use     ! anisotropy factor used to compute transmissivity
  ! local variables for the lateral flux among soil columns
  real(rkind)                        :: activePorosity        ! "active" porosity associated with storage above a threshold (-)
  real(rkind)                        :: drainableWater        ! drainable water in each layer (m)
  real(rkind)                        :: tran0                 ! maximum transmissivity (m2 s-1)
  real(rkind)                        :: surfaceHydCond_use    ! macropore conductivity at the soil surface (m s-1)
  integer(i4b)                       :: ix_hc_profile         ! index for the choice of the hydraulic conductivity profile
  real(rkind),allocatable,save       :: xTrans(:)             ! dimensionless transmissivity profile, trTotal = tran0*xTrans (-)
  real(rkind),allocatable,save       :: zActive(:)            ! water table thickness associated with storage below and including the given layer (m)
  real(rkind),allocatable,save       :: trTotal(:)            ! total transmissivity associated with total water table depth zActive (m2 s-1)
  real(rkind),allocatable,save       :: trSoil(:)             ! transmissivity of water in a given layer (m2 s-1)
  real(rkind),allocatable,save       :: kRatio(:)             ! a layer's macropore conductivity over the first layer's, scaling its constant-profile transmissivity (-)
  ! local variables for the derivatives
  real(rkind),allocatable,save       :: dBaseflow_dVolLiq(:,:) ! derivative in baseflow w.r.t. volumetric liquid water content (s-1)
  real(rkind)                        :: qbTotal               ! total baseflow (m s-1)
  real(rkind)                        :: wExfil(nSoil)         ! share of the exfiltration drawn from each layer (-)
  real(rkind)                        :: exfilDrive            ! surplus the column cannot store, which it must return (m s-1)
  real(rkind)                        :: length2area           ! ratio of hillslope width to hillslope area (m m-2)
  real(rkind),allocatable,save       :: depth2capacity(:)     ! ratio of layer depth to total subsurface storage capacity (-)
  real(rkind),allocatable,save       :: dXdS(:)               ! change in dimensionless flux w.r.t. change in dimensionless storage (-)
  real(rkind),allocatable,save       :: dLogFunc_dWat(:)      ! derivative in the logistic function w.r.t. soil water characteristic
  real(rkind),allocatable,save       :: dExfiltrate_dWat(:)   ! derivative in exfiltration w.r.t. soil water characteristic
  real(rkind),allocatable,save       :: dExfiltrate_dTk(:)    ! derivative in exfiltration w.r.t. temperature (K-1)
  ! local variables for the cap on the lateral outflow
  real(rkind)                        :: qOutflow              ! uncapped lateral outflow of a layer (m s-1)
  real(rkind)                        :: qOutflowMax           ! the same layer's drainable water spread over the data step (m s-1)
  real(rkind)                        :: xCap                  ! ratio of the outflow to the cap (-)
  real(rkind)                        :: tCap,sqCap            ! tanh of that ratio, and its derivative (-)
  real(rkind),allocatable,save       :: dCap_dOutflow(:)      ! derivative of the capped outflow w.r.t. the uncapped outflow (-)
  real(rkind),allocatable,save       :: dCap_dLiq(:)          ! derivative of the capped outflow w.r.t. this layer's liquid water (m s-1)
  ! one copy of the scratch arrays per thread
  !$omp threadprivate(iceImpedeFac, dIceImpede_dT, trSoilNoIce, fieldCapacity_use, xTrans, zActive, trTotal, trSoil, &
  !$omp& depth2capacity, dXdS, dLogFunc_dWat, dExfiltrate_dWat, dExfiltrate_dTk, dCap_dOutflow, dCap_dLiq, &
  !$omp& dBaseflow_dVolLiq, kRatio)

  call sizeScratch(1,nSoil,iceImpedeFac, dIceImpede_dT, trSoilNoIce, fieldCapacity_use, xTrans, zActive, trTotal, &
                  &trSoil, depth2capacity, dXdS, dLogFunc_dWat, dExfiltrate_dWat, dExfiltrate_dTk, dCap_dOutflow, &
                  &dCap_dLiq, kRatio)
  call sizeScratch(nSoil,nSoil,dBaseflow_dVolLiq)

  ! ---------------------------------------------------------------------------------------
  ! * association to data in structures
  ! ---------------------------------------------------------------------------------------
  associate(&
    ! input: coordinate variables
    soilDepth               => prog_data%var(iLookPROG%iLayerHeight)%dat(nSnow+nLake+nSoil),             & ! intent(in):  [dp]    total soil depth (m)
    mLayerDepth             => prog_data%var(iLookPROG%mLayerDepth)%dat(nSnow+nLake+1:nSnow+nLake+nSoil),& ! intent(in):  [dp(:)] depth of each soil layer (m)
    ! input: diagnostic variables
    surfaceHydCond          => flux_data%var(iLookFLUX%mLayerSatHydCondMP)%dat(1),       & ! intent(in):  [dp]    macropore conductivity at the first soil layer midpoint (m s-1)
    mLayerSatHydCondMP      => flux_data%var(iLookFLUX%mLayerSatHydCondMP)%dat,          & ! intent(in):  [dp(:)] macropore conductivity at the mid-point of each layer (m s-1)
    mLayerSatHydCond        => flux_data%var(iLookFLUX%mLayerSatHydCond)%dat,            & ! intent(in):  [dp(:)] micropore conductivity at the mid-point of each layer (m s-1)
    iLayerSatHydCond        => flux_data%var(iLookFLUX%iLayerSatHydCond)%dat,            & ! intent(in):  [dp(:)] micropore conductivity at layer interfaces, index 0 is the soil surface (m s-1)
    mLayerColumnInflow      => flux_data%var(iLookFLUX%mLayerColumnInflow)%dat,          & ! intent(in):  [dp(:)] inflow into each soil layer (m3/s)
    iLayerLiqFluxSoil       => flux_data%var(iLookFLUX%iLayerLiqFluxSoil)%dat,           & ! intent(in):  [dp(0:)] liquid flux at soil layer interfaces, index 0 is the soil surface (m s-1)
    ! input: local attributes
    area                    => prog_data%var(iLookPROG%DOMarea)%dat(1),                  & ! intent(in):  [dp]    Domain area in HRU (m2)
    tan_slope               => prog_data%var(iLookPROG%DOMtan_slope)%dat(1),             & ! intent(in):  [dp]    tan water table slope, taken as tan local ground surface slope (-)
    contourLength           => prog_data%var(iLookPROG%DOMcontourLength)%dat(1),         & ! intent(in):  [dp]    length of contour at downslope edge of HRU (m)
    ! input: baseflow parameters
    zScale_TOPMODEL         => mpar_data%var(iLookPARAM%zScale_TOPMODEL)%dat(1),         & ! intent(in):  [dp]    TOPMODEL exponent (-)
    f_hydCond               => mpar_data%var(iLookPARAM%f_hydCond)%dat(1),               & ! intent(in):  [dp]    decay rate of hydraulic conductivity with depth (m-1)
    kAnisotropic            => mpar_data%var(iLookPARAM%kAnisotropic)%dat(1),            & ! intent(in):  [dp]    anisotropy factor for lateral hydraulic conductivity (-)
    fieldCapacity           => mpar_data%var(iLookPARAM%fieldCapacity)%dat(1),           & ! intent(in):  [dp]    field capacity (-)
    f_impede                => mpar_data%var(iLookPARAM%f_impede)%dat(1),                & ! intent(in):  [dp]    ice impedance parameter (-)
    theta_sat               => mpar_data%var(iLookPARAM%theta_sat)%dat,                  & ! intent(in):  [dp(:)] soil porosity (-)
    theta_res               => mpar_data%var(iLookPARAM%theta_res)%dat,                  & ! intent(in):  [dp(:)] soil residual volumetric water content (-)
    ! output: diagnostic variables
    scalarExfiltration      => flux_data%var(iLookFLUX%scalarExfiltration)%dat(1),       & ! intent(out): [dp]    exfiltration from the soil profile (m s-1)
    mLayerColumnOutflow     => flux_data%var(iLookFLUX%mLayerColumnOutflow)%dat          & ! intent(out): [dp(:)] column outflow from each soil layer (m3 s-1)
    )  ! end association to variables in data structures
    ! -----------------------------------------------------------------------------------------------------------------------------------------
    ! initialize error control
    err=0; message="computBaseflow/"
    ! ***********************************************************************************************************************
    ! (1) compute the baseflow flux in each soil layer
    ! ***********************************************************************************************************************
    fieldCapacity_use = fieldCapacity
    kAnisotropic_use = kAnisotropic
    if(nGlce>0)then
      fieldCapacity_use = theta_res(1:nSoil) ! over glacier ice all water above the residual is "active" for flow
      kAnisotropic_use = kAnisotropic*10._rkind ! if glacier ice layers are present, increase anisotropy factor to reflect higher hydraulic conductivity in glacier debris
    end if

    ! the transmissivity profile is the vertical integral of the hydraulic conductivity profile, must match the profile satHydCond
    ix_hc_profile = model_decisions(iLookDECISIONS%hc_profile)%iDecision
    if(nGlce>0) ix_hc_profile = expLaw_profile ! must match the override in satHydCond

    ! the transmissivity integrals want the conductivity at the soil surface, which this ratio recovers for any profile
    surfaceHydCond_use = surfaceHydCond*iLayerSatHydCond(0)/mLayerSatHydCond(1)

    ! compute the water table thickness (m) in each layer, working from the bottom of the profile up
    do iLayer=nSoil,ixSaturation,-1  ! loop through "active" soil layers, from lowest to highest
      ! define drainable water in each layer (m)
      activePorosity = theta_sat(iLayer) - fieldCapacity_use(iLayer) ! "active" porosity (-)
      drainableWater = mLayerDepth(iLayer)*(max(0._rkind,mLayerVolFracLiq(iLayer) - fieldCapacity_use(iLayer)))/activePorosity
      if (iLayer==nSoil) then
        zActive(iLayer) = drainableWater                        ! water table thickness associated with storage in a given layer (m)
      else
        zActive(iLayer) = zActive(iLayer+1) + drainableWater
      end if
    end do  ! end looping through soil layers

    ! set un-used portions of the water table thickness to zero, both profiles give xTrans=0 there
    if (ixSaturation>1) zActive(1:ixSaturation-1) = 0._rkind

    ! compute the maximum transmissivity (m2 s-1) and the dimensionless transmissivity profile xTrans(zActive), and derivatives
    select case(ix_hc_profile)

      ! K(z) = K_0*exp(-f*z) integrated from the water table up to the base of the soil
      case(expLaw_profile)
        tran0 = kAnisotropic_use*surfaceHydCond_use/f_hydCond
        xTrans(1:nSoil) = exp(-f_hydCond*(soilDepth - zActive(1:nSoil))) - exp(-f_hydCond*soilDepth)
        dXdS(1:nSoil)   = soilDepth*f_hydCond*exp(-f_hydCond*(soilDepth - zActive(1:nSoil)))

      ! power-law transmissivity (Ambroise et al. 1996), the integral of K_0*(1-z/D)**(zScale_TOPMODEL-1), zero at the base
      case(powerLaw_profile)
        tran0 = kAnisotropic_use*surfaceHydCond_use*soilDepth/zScale_TOPMODEL
        xTrans(1:nSoil) = (zActive(1:nSoil)/soilDepth)**zScale_TOPMODEL
        dXdS(1:nSoil)   = zScale_TOPMODEL*(zActive(1:nSoil)/soilDepth)**(zScale_TOPMODEL - 1._rkind)

      ! uniform conductivity with depth, so transmissivity is simply linear in the saturated thickness
      ! NOTE: unreachable, do not allow constant with qbaseTopmodel, but kept correct rather than lumped in with the power law
      case(constant)
        tran0 = kAnisotropic_use*surfaceHydCond_use*soilDepth
        xTrans(1:nSoil) = zActive(1:nSoil)/soilDepth
        dXdS(1:nSoil)   = 1._rkind

      case default
        message=trim(message)//"unknown hydraulic conductivity profile for the baseflow transmissivity"
        err=20; return

    end select

    ! compute the transmissivity of each layer (m2 s-1)
    trTotal(1:nSoil) = tran0*xTrans(1:nSoil)                    ! total transmissivity for total depth zActive (m2 s-1)
    trSoil(nSoil)    = trTotal(nSoil)                           ! transmissivity of water in a given layer (m2 s-1)
    do iLayer=nSoil-1,1,-1
      trSoil(iLayer) = trTotal(iLayer) - trTotal(iLayer+1)
    end do

    ! set un-used portions of the vectors to zero
    if (ixSaturation>1) trSoil(1:ixSaturation-1) = 0._rkind

    ! with a constant profile each layer drains at its own conductivity, so an organic mat over mineral soil drains faster
    kRatio(1:nSoil) = 1._rkind
    if (ix_hc_profile==constant) kRatio(1:nSoil) = mLayerSatHydCondMP(1:nSoil)/surfaceHydCond
    trSoil(1:nSoil) = trSoil(1:nSoil)*kRatio(1:nSoil)

    ! ice impedes the lateral flow as it does the vertical, through the same 10**(-f_impede*volFracIce)
    do iLayer=1,nSoil
      call iceImpede(mLayerVolFracIce(iLayer),f_impede,iceImpedeFac(iLayer),dImpede_dLiq)
      call dIceImpede_dTemp(mLayerVolFracIce(iLayer),mLayerdTheta_dTk(iLayer),f_impede,dIceImpede_dT(iLayer))
    end do
    trSoilNoIce(1:nSoil) = trSoil(1:nSoil)
    trSoil(1:nSoil)      = trSoil(1:nSoil)*iceImpedeFac(1:nSoil)

    ! compute the outflow from each layer (m3 s-1)
    mLayerColumnOutflow(1:nSoil) = trSoil(1:nSoil)*tan_slope*contourLength

    ! cap each layer's outflow at the drainable water it holds over the data step, smoothly
    do iLayer=1,nSoil
      dCap_dOutflow(iLayer) = 1._rkind
      dCap_dLiq(iLayer)     = 0._rkind
      qOutflow    = mLayerColumnOutflow(iLayer)/area                                                          ! m s-1
      qOutflowMax = mLayerDepth(iLayer)*max(0._rkind, mLayerVolFracLiq(iLayer) - fieldCapacity_use(iLayer))/data_step ! m s-1
      if(qOutflow > 0._rkind .and. qOutflowMax > tiny(qOutflowMax))then
        xCap  = qOutflow/qOutflowMax
        tCap  = tanh(xCap)
        sqCap = 1._rkind - tCap*tCap ! sech^2
        mLayerColumnOutflow(iLayer) = qOutflowMax*tCap*area
        dCap_dOutflow(iLayer) = sqCap                                             ! d(q_capped)/dq
        dCap_dLiq(iLayer)     = (tCap - xCap*sqCap)*mLayerDepth(iLayer)/data_step ! d(q_capped)/d(volFracLiq)
      end if
    end do

    ! compute total column inflow and total column outflow (m s-1)
    totalColumnInflow  = sum(mLayerColumnInflow(1:nSoil))/area
    totalColumnOutflow = sum(mLayerColumnOutflow(1:nSoil))/area

    ! compute the available storage (m)
    availStorage = sum(mLayerDepth(1:nSoil)*(theta_sat(1:nSoil) - (mLayerVolFracLiq(1:nSoil)+mLayerVolFracIce(1:nSoil))))

    ! compute the smoothing function (-)
    if (availStorage < xMinEval) then
      ! compute the logistic function
      expF = exp((availStorage - xCenter)/xWidth)
      logF = 1._rkind / (1._rkind + expF)
      ! compute the derivative in the logistic function w.r.t. volumetric water content in each soil layer, NOTE dLogFunc_dTemp = 0
      dLogFunc_dWat(1:nSoil) = mLayerDepth(1:nSoil)*(expF/xWidth)/(1._rkind + expF)**2_i4b * dVolTot_dPsi0(1:nSoil)
    else
      logF             = 0._rkind
      dLogFunc_dWat(:) = 0._rkind
    end if

    ! the surplus a nearly full column returns: everything arriving, less what leaves sideways (m s-1)
    exfilDrive = totalColumnInflow + (iLayerLiqFluxSoil(0) - iLayerLiqFluxSoil(nSoil)) - totalColumnOutflow
    if (exfilDrive > 0._rkind .and. logF > tiny(1._rkind)) then
      scalarExfiltration = logF*exfilDrive  ! m s-1
      dExfil_dDrive      = logF
    else
      scalarExfiltration = 0._rkind
      dExfil_dDrive      = 0._rkind
    end if

    ! compute the baseflow in each layer (m s-1)
    mLayerBaseflow(1:nSoil) = (mLayerColumnOutflow(1:nSoil) - mLayerColumnInflow(1:nSoil))/area

    ! compute the total baseflow
    qbTotal = sum(mLayerBaseflow)

    ! exfiltration is the inflow a full column rejects, so it is drawn from each layer in proportion to what arrives there
    wExfil(1:nSoil) = mLayerColumnInflow(1:nSoil)/area
    wExfil(1)       = wExfil(1) + max(0._rkind, iLayerLiqFluxSoil(0))
    wExfil(nSoil)   = wExfil(nSoil) + max(0._rkind, -iLayerLiqFluxSoil(nSoil))
    if (sum(wExfil(1:nSoil)) > tiny(1._rkind)) then
      wExfil(1:nSoil) = wExfil(1:nSoil)/sum(wExfil(1:nSoil))
    else
      wExfil(1:nSoil) = 0._rkind; wExfil(1) = 1._rkind
    end if
    mLayerBaseflow(1:nSoil) = mLayerBaseflow(1:nSoil) + wExfil(1:nSoil)*scalarExfiltration
    mLayerColumnOutflow(1)  = mLayerColumnOutflow(1) + scalarExfiltration*area

    ! ***********************************************************************************************************************
    ! (2) compute the derivative in the baseflow flux w.r.t. volumetric liquid water content (m s-1)
    ! ***********************************************************************************************************************

    ! initialize the derivative matrix
    dBaseflow_dVolLiq(:,:) = 0._rkind
    dBaseflow_dWat(:,:) = 0._rkind
    dBaseflow_dTk(:,:) = 0._rkind

    ! compute ratio of hillslope width to hillslope area (m m-2)
    length2area = tan_slope*contourLength/area

    ! compute the ratio of layer depth to maximum water holding capacity (-)
    depth2capacity(1:nSoil) = mLayerDepth(1:nSoil)/(theta_sat(1:nSoil) - fieldCapacity_use(1:nSoil))/soilDepth
    do iLayer=1,nSoil
      if (mLayerVolFracLiq(iLayer) <= fieldCapacity_use(iLayer)) depth2capacity(iLayer) = 0._rkind
    end do

    ! loop through soil layers
    do jLayer=1,nSoil
      ! compute diagonal terms (s-1)
      dBaseflow_dVolLiq(jLayer,jLayer) = tran0*dXdS(jLayer)*depth2capacity(jLayer)*length2area
      dBaseflow_dWat(jLayer,jLayer) = dBaseflow_dVolLiq(jLayer,jLayer)*mLayerdTheta_dPsi(jLayer)
      dBaseflow_dTk(jLayer,jLayer) = dBaseflow_dVolLiq(jLayer,jLayer)*mLayerdTheta_dTk(jLayer)
      ! compute off-diagonal terms
      do iLayer=1,jLayer-1  ! only dependent on layers below
        dBaseflow_dVolLiq(iLayer,jLayer) = tran0*(dXdS(iLayer) - dXdS(iLayer+1))*depth2capacity(jLayer)*length2area
        dBaseflow_dWat(iLayer,jLayer) = dBaseflow_dVolLiq(iLayer,jLayer)*mLayerdTheta_dPsi(jLayer)
        dBaseflow_dTk(iLayer,jLayer) = dBaseflow_dVolLiq(iLayer,jLayer)*mLayerdTheta_dTk(jLayer)
      end do  ! end looping through soil layers
    end do  ! end looping through soil layers

    ! the row scales with the layer's conductivity ratio, impedance factor and d(q_capped)/dq, and their own dependences add to the diagonal
    do iLayer=1,nSoil
      dBaseflow_dVolLiq(iLayer,:) = dBaseflow_dVolLiq(iLayer,:)*kRatio(iLayer)*iceImpedeFac(iLayer)*dCap_dOutflow(iLayer)
      dBaseflow_dWat(iLayer,:)    = dBaseflow_dWat(iLayer,:)   *kRatio(iLayer)*iceImpedeFac(iLayer)*dCap_dOutflow(iLayer)
      dBaseflow_dTk(iLayer,:)     = dBaseflow_dTk(iLayer,:)    *kRatio(iLayer)*iceImpedeFac(iLayer)*dCap_dOutflow(iLayer)
      dBaseflow_dTk(iLayer,iLayer) = dBaseflow_dTk(iLayer,iLayer) &
                                     + trSoilNoIce(iLayer)*dIceImpede_dT(iLayer)*length2area*dCap_dOutflow(iLayer)
      dBaseflow_dVolLiq(iLayer,iLayer) = dBaseflow_dVolLiq(iLayer,iLayer) + dCap_dLiq(iLayer)
      dBaseflow_dWat(iLayer,iLayer)    = dBaseflow_dWat(iLayer,iLayer)    + dCap_dLiq(iLayer)*mLayerdTheta_dPsi(iLayer)
      dBaseflow_dTk(iLayer,iLayer)     = dBaseflow_dTk(iLayer,iLayer)     + dCap_dLiq(iLayer)*mLayerdTheta_dTk(iLayer)
    end do

    ! trSoil is clamped to zero above the saturated zone
    if (ixSaturation>1) then
      dBaseflow_dVolLiq(1:ixSaturation-1,:) = 0._rkind
      dBaseflow_dWat(1:ixSaturation-1,:)    = 0._rkind
      dBaseflow_dTk(1:ixSaturation-1,:)     = 0._rkind
    end if

    ! compute the derivative in the exfiltration flux and add to the baseflow derivative matrix
    if (exfilDrive > 0._rkind .and. logF > tiny(1._rkind)) then
      do iLayer=1,nSoil
        dExfiltrate_dWat(iLayer) = -sum(dBaseflow_dWat(1:nSoil,iLayer))*logF + dLogFunc_dWat(iLayer)*exfilDrive + logF*dqTop_dHydStateVec(iLayer)
        dExfiltrate_dTk(iLayer) = -sum(dBaseflow_dTk(1:nSoil,iLayer))*logF + logF*dqTop_dNrgStateVec(iLayer)
      end do  ! end looping through soil layers
      dExfiltrate_dWat(nSoil) = dExfiltrate_dWat(nSoil) - logF*dqBot_dHydState ! water leaving the base is not surplus
      dExfiltrate_dTk(nSoil)  = dExfiltrate_dTk(nSoil)  - logF*dqBot_dNrgState
      do iLayer=1,nSoil
        dBaseflow_dWat(iLayer,1:nSoil) = dBaseflow_dWat(iLayer,1:nSoil) + wExfil(iLayer)*dExfiltrate_dWat(1:nSoil)
        dBaseflow_dTk(iLayer,1:nSoil)  = dBaseflow_dTk(iLayer,1:nSoil)  + wExfil(iLayer)*dExfiltrate_dTk(1:nSoil)
      end do
    end if

  end associate ! end association to data in structures

end subroutine computBaseflow

end module groundwatr_module

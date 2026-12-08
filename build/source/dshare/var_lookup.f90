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

MODULE var_lookup
 ! defines named variables used to index array elements
#ifdef ACTORS_ACTIVE
 USE, intrinsic :: iso_c_binding
#endif
 USE nr_type, integerMissing=>nr_integerMissing
 implicit none
 private
 ! local variables
 integer(i4b),parameter            :: ixVal =1                      ! an example 4 byte integer
 integer(i8b),parameter            :: ix8Val=2                      ! an example 8 byte integer
 integer(i4b),parameter            :: iLength =storage_size(ixVal)   ! size of the example 4 byte integer
 integer(i4b),parameter            :: i8Length=storage_size(ix8Val)  ! size of the example 8 byte integer

 ! ***************************************************************************************
 ! (0) define model decisions
 ! ***************************************************************************************
 type, public  ::  iLook_decision
  integer(i4b)    :: soilCatTbl = integerMissing     ! soil-category dataset
  integer(i4b)    :: vegeParTbl = integerMissing     ! vegetation category dataset
  integer(i4b)    :: soilStress = integerMissing     ! choice of function for the soil moisture control on stomatal resistance
  integer(i4b)    :: stomResist = integerMissing     ! choice of function for stomatal resistance
  integer(i4b)    :: bbTempFunc = integerMissing     ! Ball-Berry: leaf temperature controls on photosynthesis + stomatal resistance
  integer(i4b)    :: bbHumdFunc = integerMissing     ! Ball-Berry: humidity controls on stomatal resistance
  integer(i4b)    :: bbElecFunc = integerMissing     ! Ball-Berry: dependence of photosynthesis on PAR
  integer(i4b)    :: bbCO2point = integerMissing     ! Ball-Berry: use of CO2 compensation point to calculate stomatal resistance
  integer(i4b)    :: bbNumerics = integerMissing     ! Ball-Berry: iterative numerical solution method
  integer(i4b)    :: bbAssimFnc = integerMissing     ! Ball-Berry: controls on carbon assimilation
  integer(i4b)    :: bbCanIntg8 = integerMissing     ! Ball-Berry: scaling of photosynthesis from the leaf to the canopy
  integer(i4b)    :: num_method = integerMissing     ! choice of numerical method
  integer(i4b)    :: fDerivMeth = integerMissing     ! method used to calculate flux derivatives
  integer(i4b)    :: LAI_method = integerMissing     ! method used to determine LAI and SAI
  integer(i4b)    :: cIntercept = integerMissing     ! choice of parameterization for canopy interception
  integer(i4b)    :: f_Richards = integerMissing     ! form of richards' equation
  integer(i4b)    :: groundwatr = integerMissing     ! choice of groundwater parameterization
  integer(i4b)    :: hc_profile = integerMissing     ! choice of hydraulic conductivity profile
  integer(i4b)    :: bcUpprTdyn = integerMissing     ! type of upper boundary condition for thermodynamics
  integer(i4b)    :: bcLowrTdyn = integerMissing     ! type of lower boundary condition for thermodynamics
  integer(i4b)    :: bcUpprSoiH = integerMissing     ! type of upper boundary condition for soil hydrology
  integer(i4b)    :: bcLowrSoiH = integerMissing     ! type of lower boundary condition for soil hydrology
  integer(i4b)    :: veg_traits = integerMissing     ! choice of parameterization for vegetation roughness length and displacement height
  integer(i4b)    :: rootProfil = integerMissing     ! choice of parameterization for the rooting profile
  integer(i4b)    :: canopyEmis = integerMissing     ! choice of parameterization for canopy emissivity
  integer(i4b)    :: snowIncept = integerMissing     ! choice of parameterization for snow interception
  integer(i4b)    :: snowUnload = integerMissing     ! choice of parameterization for snow unloading
  integer(i4b)    :: windPrfile = integerMissing     ! choice of canopy wind profile
  integer(i4b)    :: astability = integerMissing     ! choice of stability function
  integer(i4b)    :: canopySrad = integerMissing     ! choice of method for canopy shortwave radiation
  integer(i4b)    :: alb_method = integerMissing     ! choice of albedo representation
  integer(i4b)    :: snowLayers = integerMissing     ! choice of method to combine and sub-divide snow layers
  integer(i4b)    :: compaction = integerMissing     ! choice of compaction routine
  integer(i4b)    :: thCondSnow = integerMissing     ! choice of thermal conductivity representation for snow
  integer(i4b)    :: thCondSoil = integerMissing     ! choice of thermal conductivity representation for soil
  integer(i4b)    :: spatial_gw = integerMissing     ! choice of method for spatial representation of groundwater
  integer(i4b)    :: subRouting = integerMissing     ! choice of method for sub-grid routing
  integer(i4b)    :: snowDenNew = integerMissing     ! choice of method for new snow density
  integer(i4b)    :: nrgConserv = integerMissing     ! choice of variable in either energy backward Euler residual or IDA state variable
  integer(i4b)    :: aquiferIni = integerMissing     ! choice of full or empty aquifer at start
  integer(i4b)    :: infRateMax = integerMissing     ! choice of method to determine maximum infiltration rate
  integer(i4b)    :: surfRun_SE = integerMissing     ! choice of parameterization for saturation excess surface runoff
  integer(i4b)    :: read_force = integerMissing     ! method used to read forcing data (per step or full read)
  integer(i4b)    :: write_buff = integerMissing     ! method used to buffer model write (none, per file)

 endtype iLook_decision

 ! ***********************************************************************************************************
 ! (1) define model time
 ! ***********************************************************************************************************
 type, public  ::  iLook_time
  integer(i4b)    :: iyyy       = integerMissing     ! year
  integer(i4b)    :: im         = integerMissing     ! month
  integer(i4b)    :: id         = integerMissing     ! day
  integer(i4b)    :: ih         = integerMissing     ! hour
  integer(i4b)    :: imin       = integerMissing     ! minute
  integer(i4b)    :: ih_tz      = integerMissing     ! hour for time zone offset
  integer(i4b)    :: imin_tz    = integerMissing     ! minute for time zone offset
 endtype iLook_time

 ! ***********************************************************************************************************
 ! (2) define model forcing data
 ! ***********************************************************************************************************
 type, public  ::  iLook_force
  integer(i4b)    :: time       = integerMissing     ! time since time reference       (s)
  integer(i4b)    :: pptrate    = integerMissing     ! precipitation rate              (kg m-2 s-1)
  integer(i4b)    :: airtemp    = integerMissing     ! air temperature                 (K)
  integer(i4b)    :: spechum    = integerMissing     ! specific humidity               (g/g)
  integer(i4b)    :: windspd    = integerMissing     ! windspeed                       (m/s)
  integer(i4b)    :: SWRadAtm   = integerMissing     ! downwelling shortwave radiaiton (W m-2)
  integer(i4b)    :: LWRadAtm   = integerMissing     ! downwelling longwave radiation  (W m-2)
  integer(i4b)    :: airpres    = integerMissing     ! pressure                        (Pa)
 endtype iLook_force

 ! ***********************************************************************************************************
 ! (3) define local attributes
 ! ***********************************************************************************************************
 type, public  ::  iLook_attr
  integer(i4b)    :: latitude      = integerMissing  ! latitude (degrees north)
  integer(i4b)    :: longitude     = integerMissing  ! longitude (degrees east)
  integer(i4b)    :: elevation     = integerMissing  ! elevation (m)
  integer(i4b)    :: tan_slope     = integerMissing  ! tan water table slope, taken as tan local ground surface slope (-)
  integer(i4b)    :: contourLength = integerMissing  ! length of contour at downslope edge of HRU (m)
  integer(i4b)    :: HRUarea       = integerMissing  ! area of each HRU  (m2)
  integer(i4b)    :: mHeight       = integerMissing  ! measurement height above bare ground (m)
  integer(i4b)    :: aspect        = integerMissing  ! mean azimuth of HRU (degrees E of N, range 0-360)
 end type iLook_attr

 ! ***********************************************************************************************************
 ! (4) define local classification of veg, soil, etc.; and gru and hru IDs and associated information
 ! ***********************************************************************************************************
 type, public  ::  iLook_type
  integer(i4b)    :: vegTypeIndex  = integerMissing  ! index defining vegetation type (-)
  integer(i4b)    :: soilTypeIndex = integerMissing  ! index defining soil type (-)
  integer(i4b)    :: slopeTypeIndex= integerMissing  ! index defining slope (-)
  integer(i4b)    :: downHRUindex  = integerMissing  ! index of downslope HRU (0 = basin outlet)
 end type iLook_type

 type, public  ::  iLook_id
  integer(i8b)    :: hruId         = integerMissing  ! ID label defining hydrologic response unit (-)
  integer(i8b)    :: gruId         = integerMissing  ! ID label defining grouped response unit (-)
  integer(i8b)    :: hru2gruId     = integerMissing  ! ID label defining GRU to which HRU belongs (-)
 end type iLook_id

 ! ***********************************************************************************************************
 ! (5) define model parameters
 ! ***********************************************************************************************************
 type, public  ::  iLook_param
  ! boundary conditions
  integer(i4b)    :: upperBoundHead        = integerMissing    ! matric head of the upper boundary (m)
  integer(i4b)    :: lowerBoundHead        = integerMissing    ! matric head of the lower boundary (m)
  integer(i4b)    :: upperBoundTemp        = integerMissing    ! temperature of the upper boundary (K)
  integer(i4b)    :: lowerBoundTemp        = integerMissing    ! temperature of the lower boundary (K)
  ! precipitation partitioning
  integer(i4b)    :: tempCritRain          = integerMissing    ! critical temperature where precipitation is rain (K)
  integer(i4b)    :: tempRangeTimestep     = integerMissing    ! temperature range over the time step (K)
  integer(i4b)    :: frozenPrecipMultip    = integerMissing    ! frozen precipitation multiplier (-)
  integer(i4b)    :: precipElevGrad        = integerMissing    ! fractional change in precipitation per metre above the HRU elevation (m-1)
  ! snow properties
  integer(i4b)    :: snowfrz_scale         = integerMissing    ! scaling parameter for the freezing curve for snow (K-1)
  integer(i4b)    :: fixedThermalCond_snow = integerMissing    ! fixed thermal conductivity for snow (W m-1 K-1)
  ! snow, lake, ice albedo
  integer(i4b)    :: albedoMax             = integerMissing    ! maximum snow albedo for a single spectral band (-)
  integer(i4b)    :: albedoMinWinter       = integerMissing    ! minimum snow albedo during winter for a single spectral band (-)
  integer(i4b)    :: albedoMinSpring       = integerMissing    ! minimum snow albedo during spring for a single spectral band (-)
  integer(i4b)    :: albedoMaxVisible      = integerMissing    ! maximum snow albedo in the visible part of the spectrum (-)
  integer(i4b)    :: albedoMinVisible      = integerMissing    ! minimum snow albedo in the visible part of the spectrum (-)
  integer(i4b)    :: albedoMaxNearIR       = integerMissing    ! maximum snow albedo in the near infra-red part of the spectrum (-)
  integer(i4b)    :: albedoMinNearIR       = integerMissing    ! minimum snow albedo in the near infra-red part of the spectrum (-)
  integer(i4b)    :: albedoDecayRate       = integerMissing    ! albedo decay rate (s)
  integer(i4b)    :: albedoSootLoad        = integerMissing    ! soot load factor (-)
  integer(i4b)    :: albedoRefresh         = integerMissing    ! critical mass necessary for albedo refreshment (kg m-2)
  integer(i4b)    :: albedoFrznWatVisible  = integerMissing    ! albedo of frozen water in the visible part of the spectrum (-)
  integer(i4b)    :: albedoFrznWatNearIR   = integerMissing    ! albedo of frozen water in the near infra-red part of the spectrum (-)
  integer(i4b)    :: albedoOpenWatVisible  = integerMissing    ! albedo of open water in the visible part of the spectrum (-)
  integer(i4b)    :: albedoOpenWatNearIR   = integerMissing    ! albedo of open water in the near infra-red part of the spectrum (-)
  ! radiation transfer within snow
  integer(i4b)    :: radExt_snow           = integerMissing    ! extinction coefficient for radiation penetration into the snowpack (m-1)
  integer(i4b)    :: directScale           = integerMissing    ! scaling factor for fractional driect radiaion parameterization (-)
  integer(i4b)    :: Frad_direct           = integerMissing    ! maximum fraction of direct solar radiation (-)
  integer(i4b)    :: Frad_vis              = integerMissing    ! fraction of radiation in the visible part of the spectrum (-)
  ! new snow density
  integer(i4b)    :: newSnowDenMin         = integerMissing    ! minimum new snow density (kg m-3)
  integer(i4b)    :: newSnowDenMult        = integerMissing    ! multiplier for new snow density (kg m-3)
  integer(i4b)    :: newSnowDenScal        = integerMissing    ! scaling factor for new snow density (K)
  integer(i4b)    :: constSnowDen          = integerMissing    ! constDens, Constant new snow density (kg m-3)
  integer(i4b)    :: newSnowDenAdd         = integerMissing    ! Pahaut 1976, additive factor for new snow density (kg m-3)
  integer(i4b)    :: newSnowDenMultTemp    = integerMissing    ! Pahaut 1976, multiplier for new snow density applied to air temperature (kg m-3 K-1)
  integer(i4b)    :: newSnowDenMultWind    = integerMissing    ! Pahaut 1976, multiplier for new snow density applied to wind speed (kg m-7/2 s-1/2)
  integer(i4b)    :: newSnowDenMultAnd     = integerMissing    ! Anderson 1976, multiplier for new snow density for Anderson function (K-1)
  integer(i4b)    :: newSnowDenBase        = integerMissing    ! Anderson 1976, base value that is rasied to the (3/2) power (K)
  ! snow compaction
  integer(i4b)    :: densScalGrowth        = integerMissing    ! density scaling factor for grain growth (kg-1 m3)
  integer(i4b)    :: tempScalGrowth        = integerMissing    ! temperature scaling factor for grain growth (K-1)
  integer(i4b)    :: grainGrowthRate       = integerMissing    ! rate of grain growth (s-1)
  integer(i4b)    :: densScalOvrbdn        = integerMissing    ! density scaling factor for overburden pressure (kg-1 m3)
  integer(i4b)    :: tempScalOvrbdn        = integerMissing    ! temperature scaling factor for overburden pressure (K-1)
  integer(i4b)    :: baseViscosity         = integerMissing    ! viscosity coefficient at T=T_frz and snow density=0  (kg s m-2)
  ! water flow within snow
  integer(i4b)    :: Fcapil                = integerMissing    ! capillary retention as a fraction of the total pore volume (-)
  integer(i4b)    :: k_snow                = integerMissing    ! hydraulic conductivity of snow (m s-1), 0.0055 = approx. 20 m/hr, from UEB
  integer(i4b)    :: mw_exp                = integerMissing    ! exponent on relative saturation in meltwater drainage (-)
  ! turbulent heat fluxes
  integer(i4b)    :: z0Water               = integerMissing    ! roughness length of water (m)
  integer(i4b)    :: z0Ice                 = integerMissing    ! roughness length of ice (m)
  integer(i4b)    :: z0Snow                = integerMissing    ! roughness length of snow (m)
  integer(i4b)    :: z0Soil                = integerMissing    ! roughness length of bare soil below the canopy (m)
  integer(i4b)    :: z0Canopy              = integerMissing    ! roughness length of the canopy (m), only used if decision veg_traits==vegTypeTable
  integer(i4b)    :: zpdFraction           = integerMissing    ! zero plane displacement / canopy height (-)
  integer(i4b)    :: critRichNumber        = integerMissing    ! critical value for the bulk Richardson number (-)
  integer(i4b)    :: Louis79_bparam        = integerMissing    ! parameter in Louis (1979) stability function (-)
  integer(i4b)    :: Louis79_cStar         = integerMissing    ! parameter in Louis (1979) stability function (-)
  integer(i4b)    :: Mahrt87_eScale        = integerMissing    ! exponential scaling factor in the Mahrt (1987) stability function (-)
  integer(i4b)    :: leafExchangeCoeff     = integerMissing    ! turbulent exchange coeff between canopy surface and canopy air ( m s-(1/2) )
  integer(i4b)    :: windReductionParam    = integerMissing    ! canopy wind reduction parameter (-)
  integer(i4b)    :: glacierWindFactor     = integerMissing    ! wind speed factor to account for glacier sheltering and katabatic wind profile (-)
  integer(i4b)    :: glacierTempReduction  = integerMissing    ! air temperature factor decrease to account for down-glacier katabatic wind (-)
  ! stomatal conductance
  integer(i4b)    :: Kc25                  = integerMissing    ! Michaelis-Menten constant for CO2 at 25 degrees C (umol mol-1)
  integer(i4b)    :: Ko25                  = integerMissing    ! Michaelis-Menten constant for O2 at 25 degrees C (mol mol-1)
  integer(i4b)    :: Kc_qFac               = integerMissing    ! factor in the q10 function defining temperature controls on Kc (-)
  integer(i4b)    :: Ko_qFac               = integerMissing    ! factor in the q10 function defining temperature controls on Ko (-)
  integer(i4b)    :: kc_Ha                 = integerMissing    ! activation energy for the Michaelis-Menten constant for CO2 (J mol-1)
  integer(i4b)    :: ko_Ha                 = integerMissing    ! activation energy for the Michaelis-Menten constant for O2 (J mol-1)
  integer(i4b)    :: vcmax25_canopyTop     = integerMissing    ! potential carboxylation rate at 25 degrees C at the canopy top (umol co2 m-2 s-1)
  integer(i4b)    :: vcmax_qFac            = integerMissing    ! factor in the q10 function defining temperature controls on vcmax (-)
  integer(i4b)    :: vcmax_Ha              = integerMissing    ! activation energy in the vcmax function (J mol-1)
  integer(i4b)    :: vcmax_Hd              = integerMissing    ! deactivation energy in the vcmax function (J mol-1)
  integer(i4b)    :: vcmax_Sv              = integerMissing    ! entropy term in the vcmax function (J mol-1 K-1)
  integer(i4b)    :: vcmax_Kn              = integerMissing    ! foliage nitrogen decay coefficient (-)
  integer(i4b)    :: jmax25_scale          = integerMissing    ! scaling factor to relate jmax25 to vcmax25 (-)
  integer(i4b)    :: jmax_Ha               = integerMissing    ! activation energy in the jmax function (J mol-1)
  integer(i4b)    :: jmax_Hd               = integerMissing    ! deactivation energy in the jmax function (J mol-1)
  integer(i4b)    :: jmax_Sv               = integerMissing    ! entropy term in the jmax function (J mol-1 K-1)
  integer(i4b)    :: fractionJ             = integerMissing    ! fraction of light lost by other than the chloroplast lamellae (-)
  integer(i4b)    :: quantamYield          = integerMissing    ! quantam yield (mol e mol-1 q)
  integer(i4b)    :: vpScaleFactor         = integerMissing    ! vapor pressure scaling factor in stomatal conductance function (Pa)
  integer(i4b)    :: cond2photo_slope      = integerMissing    ! slope of conductance-photosynthesis relationship (-)
  integer(i4b)    :: minStomatalConductance= integerMissing    ! minimum stomatal conductance (umol H2O m-2 s-1)
  ! vegetation properties
  integer(i4b)    :: winterSAI             = integerMissing    ! stem area index prior to the start of the growing season (m2 m-2)
  integer(i4b)    :: summerLAI             = integerMissing    ! maximum leaf area index at the peak of the growing season (m2 m-2)
  integer(i4b)    :: rootScaleFactor1      = integerMissing    ! 1st scaling factor (a) in Y = 1 - 0.5*( exp(-aZ) + exp(-bZ) )  (m-1)
  integer(i4b)    :: rootScaleFactor2      = integerMissing    ! 2nd scaling factor (b) in Y = 1 - 0.5*( exp(-aZ) + exp(-bZ) )  (m-1)
  integer(i4b)    :: rootingDepth          = integerMissing    ! rooting depth (m)
  integer(i4b)    :: rootDistExp           = integerMissing    ! exponent controlling the vertical distribution of root density (-)
  integer(i4b)    :: plantWiltPsi          = integerMissing    ! matric head at wilting point (m)
  integer(i4b)    :: soilStressParam       = integerMissing    ! parameter in the exponential soil stress function
  integer(i4b)    :: critSoilWilting       = integerMissing    ! critical vol. liq. water content when plants are wilting (-)
  integer(i4b)    :: critSoilTranspire     = integerMissing    ! critical vol. liq. water content when transpiration is limited (-)
  integer(i4b)    :: critAquiferTranspire  = integerMissing    ! critical aquifer storage value when transpiration is limited (m)
  integer(i4b)    :: minStomatalResistance = integerMissing    ! minimum canopy resistance (s m-1)
  integer(i4b)    :: leafDimension         = integerMissing    ! characteristic leaf dimension (m)
  integer(i4b)    :: heightCanopyTop       = integerMissing    ! height of top of the vegetation canopy above ground surface (m)
  integer(i4b)    :: heightCanopyBottom    = integerMissing    ! height of bottom of the vegetation canopy above ground surface (m)
  integer(i4b)    :: specificHeatVeg       = integerMissing    ! specific heat of vegetation (J kg-1 K-1)
  integer(i4b)    :: maxMassVegetation     = integerMissing    ! maximum mass of vegetation (full foliage) (kg m-2)
  integer(i4b)    :: throughfallScaleSnow  = integerMissing    ! scaling factor for throughfall (snow) (-)
  integer(i4b)    :: throughfallScaleRain  = integerMissing    ! scaling factor for throughfall (rain) (-)
  integer(i4b)    :: refInterceptCapSnow   = integerMissing    ! reference canopy interception capacity per unit leaf area (snow) (kg m-2)
  integer(i4b)    :: refInterceptCapRain   = integerMissing    ! canopy interception capacity per unit leaf area (rain) (kg m-2)
  integer(i4b)    :: snowUnloadingCoeff    = integerMissing    ! time constant for unloading of snow from the forest canopy (s-1)
  integer(i4b)    :: canopyDrainageCoeff   = integerMissing    ! time constant for drainage of liquid water from the forest canopy (s-1)
  integer(i4b)    :: ratioDrip2Unloading   = integerMissing    ! ratio of canopy drip to unloading of snow from the forest canopy (-)
  integer(i4b)    :: canopyWettingFactor   = integerMissing    ! maximum wetted fraction of the canopy (-)
  integer(i4b)    :: canopyWettingExp      = integerMissing    ! exponent in canopy wetting function (-)
  integer(i4b)    :: minTempUnloading      = integerMissing    ! constant describing the minimum temperature for snow unloading in windySnow parameterization (K)
  integer(i4b)    :: rateTempUnloading     = integerMissing    ! constant describing how quickly snow will unload due to temperature in windySnow parameterization (K s)
  integer(i4b)    :: minWindUnloading      = integerMissing    ! constant describing the minimum windspeed for snow unloading in windySnow parameterization (m  s-1)
  integer(i4b)    :: rateWindUnloading     = integerMissing    ! constant describing how quickly snow will unload due to wind in windySnow parameterization (m)
  ! soil properties
  integer(i4b)    :: soil_dens_intr        = integerMissing    ! intrinsic soil density (kg m-3)
  integer(i4b)    :: thCond_soil           = integerMissing    ! thermal conductivity of soil (W m-1 K-1)
  integer(i4b)    :: frac_sand             = integerMissing    ! fraction of sand (-)
  integer(i4b)    :: frac_silt             = integerMissing    ! fraction of silt (-)
  integer(i4b)    :: frac_clay             = integerMissing    ! fraction of clay (-)
  integer(i4b)    :: fieldCapacity         = integerMissing    ! field capacity (-)
  integer(i4b)    :: wettingFrontSuction   = integerMissing    ! Green-Ampt wetting front suction (m)
  integer(i4b)    :: theta_mp              = integerMissing    ! volumetric liquid water content when macropore flow begins (-)
  integer(i4b)    :: theta_sat             = integerMissing    ! porosity (-)
  integer(i4b)    :: theta_res             = integerMissing    ! volumetric residual water content (-)
  integer(i4b)    :: vGn_alpha             = integerMissing    ! van Genuchten "alpha" parameter (m-1)
  integer(i4b)    :: vGn_n                 = integerMissing    ! van Genuchten "n" parameter (-)
  integer(i4b)    :: mpExp                 = integerMissing    ! empirical exponent in macropore flow equation (-)
  integer(i4b)    :: k_soil                = integerMissing    ! hydraulic conductivity of soil (m s-1)
  integer(i4b)    :: k_macropore           = integerMissing    ! saturated hydraulic conductivity for macropores (m s-1)
  integer(i4b)    :: kAnisotropic          = integerMissing    ! anisotropy factor for lateral hydraulic conductivity (-)
  integer(i4b)    :: zScale_TOPMODEL       = integerMissing    ! TOPMODEL scaling factor used in lower boundary condition for soil (m)
  integer(i4b)    :: compactedDepth        = integerMissing    ! depth where k_soil reaches the compacted value given by Clapp and Hornberger (1978) (m)
  integer(i4b)    :: f_hydCond             = integerMissing    ! decay rate of hydraulic conductivity with depth, exponential profile (m-1)
  integer(i4b)    :: aquiferBaseflowRate   = integerMissing    ! baseflow rate when aquifer storage = aquiferScaleFactor (m s-1)
  integer(i4b)    :: aquiferScaleFactor    = integerMissing    ! scaling factor for aquifer storage in the big bucket (m)
  integer(i4b)    :: aquiferBaseflowExp    = integerMissing    ! baseflow exponent (-)
  integer(i4b)    :: qSurfScale            = integerMissing    ! shape of the infiltration area (-)
  integer(i4b)    :: specificYield         = integerMissing    ! specific yield (-)
  integer(i4b)    :: specificStorage       = integerMissing    ! specific storage coefficient (m-1)
  integer(i4b)    :: f_impede              = integerMissing    ! ice impedence factor (-)
  integer(i4b)    :: soilIceScale          = integerMissing    ! scaling factor for depth of soil ice, used to get frozen fraction (m)
  integer(i4b)    :: soilIceCV             = integerMissing    ! CV of depth of soil ice, used to get frozen fraction (-)
  ! conceptual parameters for surface runoff
  integer(i4b)    :: FUSE_Ac_max           = integerMissing    ! FUSE PRMS max saturated area
  integer(i4b)    :: FUSE_phi_tens         = integerMissing    ! FUSE PRMS tension storage fraction
  integer(i4b)    :: FUSE_b                = integerMissing    ! FUSE ARNO/VIC exponent
  integer(i4b)    :: FUSE_lambda           = integerMissing    ! FUSE TOPMODEL gamma distribution lambda parameter
  integer(i4b)    :: FUSE_chi              = integerMissing    ! FUSE TOPMODEL gamma distribution chi    parameter
  integer(i4b)    :: FUSE_mu               = integerMissing    ! FUSE TOPMODEL gamma distribution mu     parameter
  integer(i4b)    :: FUSE_n                = integerMissing    ! FUSE TOPMODEL exponent
  ! algorithmic control parameters
  integer(i4b)    :: minwind               = integerMissing    ! minimum wind speed (m s-1)
  integer(i4b)    :: minstep               = integerMissing    ! minimum length of the time step
  integer(i4b)    :: maxstep               = integerMissing    ! maximum length of the time step (data window)
  integer(i4b)    :: be_steps              = integerMissing    ! number of equal substeps to dividing the data window for BE
  integer(i4b)    :: wimplicit             = integerMissing    ! weight assigned to the start-of-step fluxes
  integer(i4b)    :: maxiter               = integerMissing    ! maximum number of iterations homegrown and kinsol
  integer(i4b)    :: relConvTol_liquid     = integerMissing    ! BE relative convergence tolerance for vol frac liq water homegrown (-)
  integer(i4b)    :: absConvTol_liquid     = integerMissing    ! BE absolute convergence tolerance for vol frac liq water homegrown (-)
  integer(i4b)    :: relConvTol_matric     = integerMissing    ! BE relative convergence tolerance for matric head homegrown (-)
  integer(i4b)    :: absConvTol_matric     = integerMissing    ! BE absolute convergence tolerance for matric head homegrown (m)
  integer(i4b)    :: relConvTol_energy     = integerMissing    ! BE relative convergence tolerance for energy homegrown (-)
  integer(i4b)    :: absConvTol_energy     = integerMissing    ! BE absolute convergence tolerance for energy homegrown (J m-3)
  integer(i4b)    :: relConvTol_aquifr     = integerMissing    ! BE relative convergence tolerance for aquifer storage homegrown (-)
  integer(i4b)    :: absConvTol_aquifr     = integerMissing    ! BE absolute convergence tolerance for aquifer storage homegrown (J m-3)
  integer(i4b)    :: relTolTempCas         = integerMissing    ! IDA relative error tolerance for canopy temperature state variable
  integer(i4b)    :: absTolTempCas         = integerMissing    ! IDA absolute error tolerance for canopy temperature state variable
  integer(i4b)    :: relTolTempVeg         = integerMissing    ! IDA relative error tolerance for vegitation temp state var
  integer(i4b)    :: absTolTempVeg         = integerMissing    ! IDA absolute error tolerance for vegitation temp state var
  integer(i4b)    :: relTolWatVeg          = integerMissing    ! IDA relative error tolerance for vegitation hydrology
  integer(i4b)    :: absTolWatVeg          = integerMissing    ! IDA absolute error tolerance for vegitation hydrology
  integer(i4b)    :: relTolTempSoilSnow    = integerMissing    ! IDA relative error tolerance for layer energy
  integer(i4b)    :: absTolTempSoilSnow    = integerMissing    ! IDA absolute error tolerance for layer energy
  integer(i4b)    :: relTolWatSnow         = integerMissing    ! IDA relative error tolerance for snow hydrology
  integer(i4b)    :: absTolWatSnow         = integerMissing    ! IDA absolute error tolerance for snow hydrology
  integer(i4b)    :: relTolMatric          = integerMissing    ! IDA relative error tolerance for matric head
  integer(i4b)    :: absTolMatric          = integerMissing    ! IDA absolute error tolerance for matric head
  integer(i4b)    :: relTolAquifr          = integerMissing    ! IDA relative error tolerance for aquifer hydrology
  integer(i4b)    :: absTolAquifr          = integerMissing    ! IDA absolute error tolerance for aquifer hydrology
  integer(i4b)    :: idaMaxOrder           = integerMissing    ! maximum order for IDA
  integer(i4b)    :: idaMaxInternalSteps   = integerMissing    ! maximum number of internal steps for IDA before tout
  integer(i4b)    :: idaInitStepSize       = integerMissing    ! initial step size for IDA
  integer(i4b)    :: idaMinStepSize        = integerMissing    ! minimum step size for IDA
  integer(i4b)    :: idaMaxStepSize        = integerMissing    ! maximum step size for IDA
  integer(i4b)    :: idaMaxErrTestFail     = integerMissing    ! maximum number of error test failures for IDA
  integer(i4b)    :: idaMaxDataWindowSteps = integerMissing    ! maximum number of steps with event detection for IDA per data window
  integer(i4b)    :: idaDetectEvents       = integerMissing    ! flag to turn on event detection in IDA, 0=off, 1=on
  integer(i4b)    :: zmin                  = integerMissing    ! minimum layer depth (m)
  integer(i4b)    :: zmax                  = integerMissing    ! maximum layer depth (m)
  integer(i4b)    :: zminLayer1            = integerMissing    ! minimum layer depth for the 1st (top) layer (m)
  integer(i4b)    :: zminLayer2            = integerMissing    ! minimum layer depth for the 2nd layer (m)
  integer(i4b)    :: zminLayer3            = integerMissing    ! minimum layer depth for the 3rd layer (m)
  integer(i4b)    :: zminLayer4            = integerMissing    ! minimum layer depth for the 4th layer (m)
  integer(i4b)    :: zminLayer5            = integerMissing    ! minimum layer depth for the 5th (bottom) layer (m)
  integer(i4b)    :: zmaxLayer1_lower      = integerMissing    ! maximum layer depth for the 1st (top) layer when only 1 layer (m)
  integer(i4b)    :: zmaxLayer2_lower      = integerMissing    ! maximum layer depth for the 2nd layer when only 2 layers (m)
  integer(i4b)    :: zmaxLayer3_lower      = integerMissing    ! maximum layer depth for the 3rd layer when only 3 layers (m)
  integer(i4b)    :: zmaxLayer4_lower      = integerMissing    ! maximum layer depth for the 4th layer when only 4 layers (m)
  integer(i4b)    :: zmaxLayer1_upper      = integerMissing    ! maximum layer depth for the 1st (top) layer when > 1 layer (m)
  integer(i4b)    :: zmaxLayer2_upper      = integerMissing    ! maximum layer depth for the 2nd layer when > 2 layers (m)
  integer(i4b)    :: zmaxLayer3_upper      = integerMissing    ! maximum layer depth for the 3rd layer when > 3 layers (m)
  integer(i4b)    :: zmaxLayer4_upper      = integerMissing    ! maximum layer depth for the 4th layer when > 4 layers (m)
  ! lower boundary condition for thermodynamics
  integer(i4b)    :: lowerBoundNrgFlux     = integerMissing    ! energy flux into the base of the soil column, the geothermal heat flux (W m-2)
  ! Oudin et al. (2005) potential evaporation parameters
  integer(i4b)    :: oudinPETScaleK1       = integerMissing    ! Oudin PET formula scaling factor (deg C)
  integer(i4b)    :: oudinPETTempThrK2     = integerMissing    ! Oudin PET formula temperature threshold (deg C)
  ! air temperature lapse from the HRU to its domains
  integer(i4b)    :: tempLapseRate         = integerMissing    ! air temperature decrease per metre above the HRU elevation (K m-1)
  ! glacier firn compaction
  integer(i4b)    :: firnViscosity         = integerMissing    ! viscosity of glacier firn under its overburden, scaled by the remaining pore space (Pa s)
  integer(i4b)    :: liquidPrecipMultip    = integerMissing    ! rainfall multiplier (-)
 endtype iLook_param

 ! ***********************************************************************************************************
 ! (6) define model prognostic (state) variables
 ! ***********************************************************************************************************
 type, public :: iLook_prog
  ! variables for time stepping
  integer(i4b)    :: dt_init                     = integerMissing    ! length of initial time step at start of next data interval (s)
  ! state variables for vegetation
  integer(i4b)    :: scalarCanopyIce             = integerMissing    ! mass of ice on the vegetation canopy (kg m-2)
  integer(i4b)    :: scalarCanopyLiq             = integerMissing    ! mass of liquid water on the vegetation canopy (kg m-2)
  integer(i4b)    :: scalarCanopyWat             = integerMissing    ! mass of total water on the vegetation canopy (kg m-2)
  integer(i4b)    :: scalarCanairTemp            = integerMissing    ! temperature of the canopy air space (Pa)
  integer(i4b)    :: scalarCanopyTemp            = integerMissing    ! temperature of the vegetation canopy (K)
  ! state variables for snow
  integer(i4b)    :: spectralSnowAlbedoDiffuse   = integerMissing    ! diffuse snow albedo for individual spectral bands (-)
  integer(i4b)    :: scalarSnowAlbedo            = integerMissing    ! snow albedo for the entire spectral band (-)
  integer(i4b)    :: scalarSnowDepth             = integerMissing    ! total snow depth (m)
  integer(i4b)    :: scalarSWE                   = integerMissing    ! snow water equivalent (kg m-2)
  integer(i4b)    :: scalarSfcMeltPond           = integerMissing    ! ponded water caused by melt of the "snow without a layer" (kg m-2)
  ! state variables for glacier
  integer(i4b)    :: glacMass4AreaChange         = integerMissing    ! since updateJulDay glacier layers together mass change (kg m-2) 
  integer(i4b)    :: scalarGlceWE                = integerMissing    ! glacier ice (not snow) water equivalent change over simulation (kg m-2)
  ! state variables for the layer domains
  integer(i4b)    :: mLayerTemp                  = integerMissing    ! temperature of each layer (K)
  integer(i4b)    :: mLayerVolFracIce            = integerMissing    ! volumetric fraction of ice in each layer (-)
  integer(i4b)    :: mLayerVolFracLiq            = integerMissing    ! volumetric fraction of liquid water in each layer (-)
  integer(i4b)    :: mLayerVolFracWat            = integerMissing    ! volumetric fraction of total water in each layer (-)
  integer(i4b)    :: mLayerMatricHead            = integerMissing    ! matric head of water in the soil (m)
  ! enthalpy
  integer(i4b)    :: scalarCanairEnthalpy        = integerMissing    ! enthalpy of the canopy air space (J m-3)
  integer(i4b)    :: scalarCanopyEnthalpy        = integerMissing    ! enthalpy of the vegetation canopy (J m-3)
  integer(i4b)    :: mLayerEnthalpy              = integerMissing    ! enthalpy of the layers (J m-3)
  ! other state variables
  integer(i4b)    :: scalarAquiferStorage        = integerMissing    ! relative aquifer storage -- above bottom of the soil profile (m)
  integer(i4b)    :: scalarSurfaceTemp           = integerMissing    ! surface temperature (K)
  ! coordinate variables
  integer(i4b)    :: mLayerDepth                 = integerMissing    ! depth of each layer (m)
  integer(i4b)    :: mLayerHeight                = integerMissing    ! height at the mid-point of each layer (m)
  integer(i4b)    :: iLayerHeight                = integerMissing    ! height of the layer interface; top of soil = 0 (m)
  integer(i4b)    :: DOMarea                     = integerMissing    ! area of the domain (m2)
  integer(i4b)    :: DOMelev                     = integerMissing    ! elevation of the domain (m)
  integer(i4b)    :: DOMtan_slope                = integerMissing    ! tan local ground surface slope of the domain (-)
  integer(i4b)    :: DOMaspect                   = integerMissing    ! azimuth in degrees East of North of the domain (degrees)
  integer(i4b)    :: DOMcontourLength            = integerMissing    ! length of contour at downslope edge of the domain (m)
  integer(i4b)    :: scalarAblFrac               = integerMissing    ! fraction of the domain that is in a glacier ablation zone (-)
  integer(i4b)    :: scalarCanopyAirVPlast       = integerMissing    ! canopy air vapor pressure at the end of the data step (Pa)
  integer(i4b)    :: mLayerEnthTempLast          = integerMissing    ! temperature component of enthalpy at the end of the data step (J m-3)
 endtype iLook_prog

 ! ***********************************************************************************************************
 ! (7) define diagnostic variables
 ! ***********************************************************************************************************
 type, public :: iLook_diag
  ! local properties
  integer(i4b)    :: scalarCanopyDepth               = integerMissing ! canopy depth (m)
  integer(i4b)    :: scalarBulkVolHeatCapVeg         = integerMissing ! bulk volumetric heat capacity of vegetation (J m-3 K-1)
  integer(i4b)    :: scalarCanopyCm                  = integerMissing ! Cm for vegetation canopy (J kg-1)
  integer(i4b)    :: scalarCanopyEmissivity          = integerMissing ! effective canopy emissivity (-)
  integer(i4b)    :: scalarRootZoneTemp              = integerMissing ! average temperature of the root zone (K)
  integer(i4b)    :: scalarLAI                       = integerMissing ! one-sided leaf area index (m2 m-2)
  integer(i4b)    :: scalarSAI                       = integerMissing ! one-sided stem area index (m2 m-2)
  integer(i4b)    :: scalarExposedLAI                = integerMissing ! exposed leaf area index after burial by snow (m2 m-2)
  integer(i4b)    :: scalarExposedSAI                = integerMissing ! exposed stem area index after burial by snow (m2 m-2)
  integer(i4b)    :: scalarAdjMeasHeight             = integerMissing ! adjusted measurement height for cases snowDepth>mHeight (m)
  integer(i4b)    :: scalarCanopyIceMax              = integerMissing ! maximum interception storage capacity for ice (kg m-2)
  integer(i4b)    :: scalarCanopyLiqMax              = integerMissing ! maximum interception storage capacity for liquid water (kg m-2)
  integer(i4b)    :: scalarGrowingSeasonIndex        = integerMissing ! growing season index (0=off, 1=on)
  integer(i4b)    :: mLayerVolHtCapBulk              = integerMissing ! volumetric heat capacity in each layer (J m-3 K-1)
  integer(i4b)    :: mLayerCm                        = integerMissing ! Cm for each layer (J m-3)
  integer(i4b)    :: mLayerThermalC                  = integerMissing ! thermal conductivity at the mid-point of each layer (W m-1 K-1)
  integer(i4b)    :: iLayerThermalC                  = integerMissing ! thermal conductivity at the interface of each layer (W m-1 K-1)
  ! enthalpy
  integer(i4b)    :: scalarCanopyEnthTemp            = integerMissing ! temperature component of enthalpy of the vegetation canopy (J m-3)
  integer(i4b)    :: mLayerEnthTemp                  = integerMissing ! temperature component of enthalpy of the layers (J m-3)
  integer(i4b)    :: scalarTotalSnowEnthalpy         = integerMissing ! total enthalpy of the snow column (J m-3)
  integer(i4b)    :: scalarTotalLakeEnthalpy         = integerMissing ! total enthalpy of the lake column (J m-3)
  integer(i4b)    :: scalarTotalSoilEnthalpy         = integerMissing ! total enthalpy of the soil column (J m-3)
  integer(i4b)    :: scalarTotalGlceEnthalpy         = integerMissing ! total enthalpy of the glacier ice column (J m-3)
  ! forcing
  integer(i4b)    :: scalarVPair                     = integerMissing ! vapor pressure of the air above the vegetation canopy (Pa)
  integer(i4b)    :: scalarVP_CanopyAir              = integerMissing ! vapor pressure of the canopy air space (Pa)
  integer(i4b)    :: scalarTwetbulb                  = integerMissing ! wet bulb temperature (K)
  integer(i4b)    :: scalarSnowfallTemp              = integerMissing ! temperature of fresh snow (K)
  integer(i4b)    :: scalarNewSnowDensity            = integerMissing ! density of fresh snow (kg m-3)
  integer(i4b)    :: scalarO2air                     = integerMissing ! atmospheric o2 concentration (Pa)
  integer(i4b)    :: scalarCO2air                    = integerMissing ! atmospheric co2 concentration (Pa)
  integer(i4b)    :: windspd_x                       = integerMissing ! wind speed at 10 meter height in x-direction (m s-1)
  integer(i4b)    :: windspd_y                       = integerMissing ! wind speed at 10 meter height in y-direction (m s-1)
  ! shortwave radiation
  integer(i4b)    :: scalarCosZenith                 = integerMissing ! cosine of the solar zenith angle (0-1)
  integer(i4b)    :: scalarFractionDirect            = integerMissing ! fraction of direct radiation (0-1)
  integer(i4b)    :: scalarCanopySunlitFraction      = integerMissing ! sunlit fraction of canopy (-)
  integer(i4b)    :: scalarCanopySunlitLAI           = integerMissing ! sunlit leaf area (-)
  integer(i4b)    :: scalarCanopyShadedLAI           = integerMissing ! shaded leaf area (-)
  integer(i4b)    :: spectralAlbGndDirect            = integerMissing ! direct  albedo of underlying surface for each spectral band (-)
  integer(i4b)    :: spectralAlbGndDiffuse           = integerMissing ! diffuse albedo of underlying surface for each spectral band (-)
  integer(i4b)    :: scalarGroundAlbedo              = integerMissing ! albedo of the ground surface (-)
  ! turbulent heat transfer
  integer(i4b)    :: scalarLatHeatSubVapCanopy       = integerMissing ! latent heat of sublimation/vaporization used for veg canopy (J kg-1)
  integer(i4b)    :: scalarLatHeatSubVapGround       = integerMissing ! latent heat of sublimation/vaporization used for ground surface (J kg-1)
  integer(i4b)    :: scalarSatVP_CanopyTemp          = integerMissing ! saturation vapor pressure at the temperature of vegetation canopy (Pa)
  integer(i4b)    :: scalarSatVP_GroundTemp          = integerMissing ! saturation vapor pressure at the temperature of the ground (Pa)
  integer(i4b)    :: scalarZ0Canopy                  = integerMissing ! roughness length of the canopy (m)
  integer(i4b)    :: scalarWindReductionFactor       = integerMissing ! canopy wind reduction factor (-)
  integer(i4b)    :: scalarZeroPlaneDisplacement     = integerMissing ! zero plane displacement (m)
  integer(i4b)    :: scalarRiBulkCanopy              = integerMissing ! bulk Richardson number for the canopy (-)
  integer(i4b)    :: scalarRiBulkGround              = integerMissing ! bulk Richardson number for the ground surface (-)
  integer(i4b)    :: scalarCanopyStabilityCorrection = integerMissing ! stability correction for the canopy (-)
  integer(i4b)    :: scalarGroundStabilityCorrection = integerMissing ! stability correction for the ground surface (-)
  ! evapotranspiration
  integer(i4b)    :: scalarIntercellularCO2Sunlit    = integerMissing ! carbon dioxide partial pressure of leaf interior (sunlit leaves) (Pa)
  integer(i4b)    :: scalarIntercellularCO2Shaded    = integerMissing ! carbon dioxide partial pressure of leaf interior (shaded leaves) (Pa)
  integer(i4b)    :: scalarTranspireLim              = integerMissing ! aggregate soil moisture + aquifer storage limit on transpiration (-)
  integer(i4b)    :: scalarTranspireLimAqfr          = integerMissing ! aquifer storage limit on transpiration (-)
  integer(i4b)    :: scalarFoliageNitrogenFactor     = integerMissing ! foliage nitrogen concentration, 1=saturated (-)
  integer(i4b)    :: scalarSoilRelHumidity           = integerMissing ! relative humidity in the soil pores in the upper-most soil layer (-)
  integer(i4b)    :: mLayerTranspireLim              = integerMissing ! soil moist & veg limit on transpiration for each layer (-)
  integer(i4b)    :: mLayerRootDensity               = integerMissing ! fraction of roots in each soil layer (-)
  integer(i4b)    :: scalarAquiferRootFrac           = integerMissing ! fraction of roots below the soil profile (-)
  ! canopy hydrology
  integer(i4b)    :: scalarFracLiqVeg                = integerMissing ! fraction of liquid water on vegetation (-)
  integer(i4b)    :: scalarCanopyWetFraction         = integerMissing ! fraction of canopy that is wet
  ! snow hydrology
  integer(i4b)    :: scalarSnowAge                   = integerMissing ! non-dimensional snow age (-)
  integer(i4b)    :: scalarGroundSnowFraction        = integerMissing ! fraction of ground that is covered with snow (-)
  integer(i4b)    :: spectralSnowAlbedoDirect        = integerMissing ! direct snow albedo for individual spectral bands (-)
  integer(i4b)    :: mLayerFracLiq                   = integerMissing ! fraction of liquid water in each snow, lake, or glce layer (-)
  integer(i4b)    :: mLayerThetaResid                = integerMissing ! residual volumetric water content in each snow, lake, or glce layer (-)
  integer(i4b)    :: mLayerPoreSpace                 = integerMissing ! total pore space in each snow, lake, or glce layer (-)
  integer(i4b)    :: mLayerMeltFreeze                = integerMissing ! change in ice content due to melt/freeze in each layer (kg m-3)
  ! lake, glacier ice mass/hydrology
  integer(i4b)    :: spectralFrznWatAlbedo           = integerMissing ! albedo of frozen water in each spectral band (-)
  integer(i4b)    :: spectralOpenWatAlbedo           = integerMissing ! albedo of open water in each spectral band (-)
  ! total mass changes 
  integer(i4b)    :: scalarTotalMassChange          = integerMissing ! mass change of all system together (kg m-2 s-1)
  ! soil hydrology
  integer(i4b)    :: scalarInfilArea                 = integerMissing ! fraction of area where water can infiltrate, may be frozen (-)
  integer(i4b)    :: scalarSaturatedArea             = integerMissing ! fraction of area that is considered saturated (-)
  integer(i4b)    :: scalarFrozenArea                = integerMissing ! fraction of area that is considered impermeable due to soil ice (-)
  integer(i4b)    :: scalarSoilControl               = integerMissing ! soil control on infiltration for derivative
  integer(i4b)    :: scalarSoilControlBot            = integerMissing ! soil control on bottom capillary fluxes for derivative
  integer(i4b)    :: mLayerVolFracAir                = integerMissing ! volumetric fraction of air in each layer (-)
  integer(i4b)    :: mLayerTcrit                     = integerMissing ! critical soil temperature above which all water is unfrozen (K)
  integer(i4b)    :: mLayerCompress                  = integerMissing ! change in volumetric water content due to compression of soil (s-1)
  integer(i4b)    :: scalarSoilCompress              = integerMissing ! change in total soil storage due to compression of the soil matrix (kg m-2 s-1)
  integer(i4b)    :: mLayerMatricHeadLiq             = integerMissing ! matric potential of liquid water (m)
  ! mass balance check
  integer(i4b)    :: scalarTotalSoilLiq              = integerMissing ! total mass of liquid water in the soil (kg m-2)
  integer(i4b)    :: scalarTotalSoilIce              = integerMissing ! total mass of ice in the soil (kg m-2)
  integer(i4b)    :: scalarTotalSoilWat              = integerMissing ! total mass of water in the soil (kg m-2)
  ! variable shortcuts
  integer(i4b)    :: scalarVGn_m                     = integerMissing ! van Genuchten "m" parameter (-)
  ! number of function evaluations
  integer(i4b)    :: numFluxCalls                    = integerMissing ! number of flux calls (-)
  integer(i4b)    :: wallClockTime                   = integerMissing ! wall clock time for physics routines(s)
  integer(i4b)    :: meanStepSize                    = integerMissing ! mean time step size over data window (s)
  ! balances
  integer(i4b)    :: balanceCasNrg                   = integerMissing ! balance of energy in the canopy air space (W m-3)
  integer(i4b)    :: balanceVegNrg                   = integerMissing ! balance of energy in the vegetation (W m-3)
  integer(i4b)    :: balanceLayerNrg                 = integerMissing ! balance of energy in each layer (W m-3)
  integer(i4b)    :: balanceSnowNrg                  = integerMissing ! balance of energy in the snow (W m-3)
  integer(i4b)    :: balanceLakeNrg                  = integerMissing ! balance of energy in the lake (W m-2)
  integer(i4b)    :: balanceSoilNrg                  = integerMissing ! balance of energy in the soil (W m-3)
  integer(i4b)    :: balanceGlceNrg                  = integerMissing ! balance of energy in the glacier ice (W m-3)
  integer(i4b)    :: balanceVegMass                  = integerMissing ! balance of water in the vegetation (kg m-3 s-1)
  integer(i4b)    :: balanceLayerMass                = integerMissing ! balance of water in each layer (kg m-3 s-1)
  integer(i4b)    :: balanceSnowMass                 = integerMissing ! balance of water in the snow (kg m-3 s-1)
  integer(i4b)    :: balanceLakeMass                 = integerMissing ! balance of water in the lake (kg m-2 s-1)
  integer(i4b)    :: balanceSoilMass                 = integerMissing ! balance of water in the soil (kg m-3 s-1)
  integer(i4b)    :: balanceGlceMass                 = integerMissing ! balance of water in the glacier ice (kg m-3 s-1)
  integer(i4b)    :: balanceAqMass                   = integerMissing ! balance of water in the aquifer (kg m-2 s-1) (no depth to aquifer)
  ! sundials integrator stats
  integer(i4b)    :: numSteps                        = integerMissing ! number of steps taken by the integrator 
  integer(i4b)    :: numResEvals                     = integerMissing ! number of residual evaluations 
  integer(i4b)    :: numLinSolvSetups                = integerMissing ! number of linear solver setups 
  integer(i4b)    :: numErrTestFails                 = integerMissing ! number of error test failures 
  integer(i4b)    :: kLast                           = integerMissing ! method order used on the last internal step 
  integer(i4b)    :: kCur                            = integerMissing ! method order to be used on the next internal step 
  integer(i4b)    :: hInitUsed                       = integerMissing ! step size used on the first internal step 
  integer(i4b)    :: hLast                           = integerMissing ! step size used on the last internal step 
  integer(i4b)    :: hCur                            = integerMissing ! step size to be used on the next internal step 
  integer(i4b)    :: tCur                            = integerMissing ! current time reached by the integrator
  ! frozen ground
  integer(i4b)    :: scalarFrostTableDepth           = integerMissing ! depth below the soil surface of the top of the shallowest frozen soil layer (m)
  integer(i4b)    :: scalarActiveLayerDepth          = integerMissing ! thickness of the soil above the perennially frozen ground below it (m)
 endtype iLook_diag

 ! ***********************************************************************************************************
 ! (8) define model fluxes
 ! ***********************************************************************************************************
 type, public :: iLook_flux
  ! net energy and mass fluxes for the vegetation domain
  integer(i4b)    :: scalarCanairNetNrgFlux          = integerMissing ! net energy flux for the canopy air space (W m-2)
  integer(i4b)    :: scalarCanopyNetNrgFlux          = integerMissing ! net energy flux for the vegetation canopy (W m-2)
  integer(i4b)    :: scalarGroundNetNrgFlux          = integerMissing ! net energy flux for the ground surface (W m-2)
  integer(i4b)    :: scalarCanopyNetLiqFlux          = integerMissing ! net liquid water flux for the vegetation canopy (kg m-2 s-1)
  ! forcing
  integer(i4b)    :: scalarRainfall                  = integerMissing ! computed rainfall rate (kg m-2 s-1)
  integer(i4b)    :: scalarSnowfall                  = integerMissing ! computed snowfall rate (kg m-2 s-1)
  ! shortwave radiation
  integer(i4b)    :: spectralIncomingDirect          = integerMissing ! incoming direct solar radiation in each wave band (W m-2)
  integer(i4b)    :: spectralIncomingDiffuse         = integerMissing ! incoming diffuse solar radiation in each wave band (W m-2)
  integer(i4b)    :: scalarCanopySunlitPAR           = integerMissing ! average absorbed par for sunlit leaves (W m-2)
  integer(i4b)    :: scalarCanopyShadedPAR           = integerMissing ! average absorbed par for shaded leaves (W m-2)
  integer(i4b)    :: spectralBelowCanopyDirect       = integerMissing ! downward direct flux below veg layer for each spectral band  (W m-2)
  integer(i4b)    :: spectralBelowCanopyDiffuse      = integerMissing ! downward diffuse flux below veg layer for each spectral band (W m-2)
  integer(i4b)    :: scalarBelowCanopySolar          = integerMissing ! solar radiation transmitted below the canopy (W m-2)
  integer(i4b)    :: scalarCanopyAbsorbedSolar       = integerMissing ! solar radiation absorbed by canopy (W m-2)
  integer(i4b)    :: scalarGroundAbsorbedSolar       = integerMissing ! solar radiation absorbed by ground (W m-2)
  ! longwave radiation
  integer(i4b)    :: scalarLWRadCanopy               = integerMissing ! longwave radiation emitted from the canopy (W m-2)
  integer(i4b)    :: scalarLWRadGround               = integerMissing ! longwave radiation emitted at the ground surface  (W m-2)
  integer(i4b)    :: scalarLWRadUbound2Canopy        = integerMissing ! downward atmospheric longwave radiation absorbed by the canopy (W m-2)
  integer(i4b)    :: scalarLWRadUbound2Ground        = integerMissing ! downward atmospheric longwave radiation absorbed by the ground (W m-2)
  integer(i4b)    :: scalarLWRadUbound2Ubound        = integerMissing ! atmospheric radiation refl by ground + lost thru upper boundary (W m-2)
  integer(i4b)    :: scalarLWRadCanopy2Ubound        = integerMissing ! longwave radiation emitted from canopy lost thru upper boundary (W m-2)
  integer(i4b)    :: scalarLWRadCanopy2Ground        = integerMissing ! longwave radiation emitted from canopy absorbed by the ground (W m-2)
  integer(i4b)    :: scalarLWRadCanopy2Canopy        = integerMissing ! canopy longwave reflected from ground and absorbed by the canopy (W m-2)
  integer(i4b)    :: scalarLWRadGround2Ubound        = integerMissing ! longwave radiation emitted from ground lost thru upper boundary (W m-2)
  integer(i4b)    :: scalarLWRadGround2Canopy        = integerMissing ! longwave radiation emitted from ground and absorbed by the canopy (W m-2)
  integer(i4b)    :: scalarLWNetCanopy               = integerMissing ! net longwave radiation at the canopy (W m-2)
  integer(i4b)    :: scalarLWNetGround               = integerMissing ! net longwave radiation at the ground surface (W m-2)
  integer(i4b)    :: scalarLWNetUbound               = integerMissing ! net longwave radiation at the upper atmospheric boundary (W m-2)
  ! turbulent heat transfer
  integer(i4b)    :: scalarEddyDiffusCanopyTop       = integerMissing ! eddy diffusivity for heat at the top of the canopy (m2 s-1)
  integer(i4b)    :: scalarFrictionVelocity          = integerMissing ! friction velocity - canopy momentum sink (m s-1)
  integer(i4b)    :: scalarWindspdCanopyTop          = integerMissing ! windspeed at the top of the canopy (m s-1)
  integer(i4b)    :: scalarWindspdCanopyBottom       = integerMissing ! windspeed at the height of the bottom of the canopy (m s-1)
  integer(i4b)    :: scalarGroundResistance          = integerMissing ! below canopy aerodynamic resistance (s m-1)
  integer(i4b)    :: scalarCanopyResistance          = integerMissing ! above canopy aerodynamic resistance (s m-1)
  integer(i4b)    :: scalarLeafResistance            = integerMissing ! mean leaf boundary layer resistance per unit leaf area (s m-1)
  integer(i4b)    :: scalarSoilResistance            = integerMissing ! soil surface resistance (s m-1)
  integer(i4b)    :: scalarSenHeatTotal              = integerMissing ! sensible heat from the canopy air space to the atmosphere (W m-2)
  integer(i4b)    :: scalarSenHeatCanopy             = integerMissing ! sensible heat from the canopy to the canopy air space (W m-2)
  integer(i4b)    :: scalarSenHeatGround             = integerMissing ! sensible heat from the ground (below canopy or non-vegetated) (W m-2)
  integer(i4b)    :: scalarLatHeatTotal              = integerMissing ! latent heat from the canopy air space to the atmosphere (W m-2)
  integer(i4b)    :: scalarLatHeatCanopyEvap         = integerMissing ! evaporation latent heat from the canopy to the canopy air space (W m-2)
  integer(i4b)    :: scalarLatHeatCanopyTrans        = integerMissing ! transpiration latent heat from the canopy to the canopy air space (W m-2)
  integer(i4b)    :: scalarLatHeatGround             = integerMissing ! latent heat from the ground (below canopy or non-vegetated) (W m-2)
  integer(i4b)    :: scalarCanopyAdvectiveHeatFlux   = integerMissing ! heat advected to the canopy surface with rain + snow (W m-2)
  integer(i4b)    :: scalarGroundAdvectiveHeatFlux   = integerMissing ! heat advected to the ground surface with throughfall and unloading/drainage (W m-2)
  integer(i4b)    :: scalarCanopySublimation         = integerMissing ! canopy sublimation/frost (kg m-2 s-1)
  integer(i4b)    :: scalarGroundSublimation         = integerMissing ! ground (or lake or glacier) sublimation/frost (below canopy or non-vegetated) (kg m-2 s-1)
  ! liquid water fluxes associated with evapotranspiration
  integer(i4b)    :: scalarStomResistSunlit          = integerMissing ! stomatal resistance for sunlit leaves (s m-1)
  integer(i4b)    :: scalarStomResistShaded          = integerMissing ! stomatal resistance for shaded leaves (s m-1)
  integer(i4b)    :: scalarPhotosynthesisSunlit      = integerMissing ! sunlit photosynthesis (umolco2 m-2 s-1)
  integer(i4b)    :: scalarPhotosynthesisShaded      = integerMissing ! shaded photosynthesis (umolco2 m-2 s-1)
  integer(i4b)    :: scalarCanopyTranspiration       = integerMissing ! canopy transpiration (kg m-2 s-1)
  integer(i4b)    :: scalarCanopyEvaporation         = integerMissing ! canopy evaporation/condensation (kg m-2 s-1)
  integer(i4b)    :: scalarGroundEvaporation         = integerMissing ! ground evaporation/condensation -- below canopy or non-vegetated (kg m-2 s-1)
  integer(i4b)    :: mLayerTranspire                 = integerMissing ! transpiration loss from each soil layer (m s-1)
  ! liquid and solid water fluxes through the canopy
  integer(i4b)    :: scalarThroughfallSnow           = integerMissing ! snow that reaches the ground without ever touching the canopy (kg m-2 s-1)
  integer(i4b)    :: scalarThroughfallRain           = integerMissing ! rain that reaches the ground without ever touching the canopy (kg m-2 s-1)
  integer(i4b)    :: scalarCanopySnowUnloading       = integerMissing ! unloading of snow from the vegetion canopy (kg m-2 s-1)
  integer(i4b)    :: scalarCanopyLiqDrainage         = integerMissing ! drainage of liquid water from the vegetation canopy (kg m-2 s-1)
  ! energy fluxes and for the layers
  integer(i4b)    :: iLayerConductiveFlux            = integerMissing ! conductive energy flux at layer interfaces (W m-2)
  integer(i4b)    :: iLayerAdvectiveFlux             = integerMissing ! advective energy flux at layer interfaces (W m-2)
  integer(i4b)    :: iLayerNrgFlux                   = integerMissing ! energy flux at layer interfaces (W m-2)
  integer(i4b)    :: mLayerNrgFlux                   = integerMissing ! net energy flux for each layer in the layer domains (J m-3 s-1)
  ! liquid water fluxes for the snow lake glce
  integer(i4b)    :: scalarSnowDrainage              = integerMissing ! drainage from the bottom of the snow profile (m s-1)
  integer(i4b)    :: scalarLakeDrainage              = integerMissing ! drainage from the bottom of the lake profile (m s-1)
  integer(i4b)    :: scalarGlceMelt                  = integerMissing ! glacier ice melt (m s-1)
  integer(i4b)    :: iLayerLiqFluxSnLaGl             = integerMissing ! liquid flux at snow lake glce interfaces (m s-1)
  integer(i4b)    :: scalarSurfaceIceMelt            = integerMissing ! surface ice melt flux (m s-1)
  integer(i4b)    :: mLayerLiqFluxSnLaGl             = integerMissing ! net liquid water flux for each snow lake glce (s-1)
  ! liquid water fluxes for the soil
  integer(i4b)    :: scalarRainPlusMelt              = integerMissing ! rain plus melt, as input to soil before calculating surface runoff (m s-1)
  integer(i4b)    :: scalarMaxInfilRate              = integerMissing ! maximum infiltration rate (m s-1)
  integer(i4b)    :: scalarInfiltration              = integerMissing ! infiltration of water into the soil profile (m s-1)
  integer(i4b)    :: scalarExfiltration              = integerMissing ! exfiltration of water from the top of the soil profile (m s-1)
  integer(i4b)    :: scalarSurfaceRunoff             = integerMissing ! surface runoff (m s-1)
  integer(i4b)    :: scalarSurfaceRunoff_IE          = integerMissing ! infiltration excess surface runoff (m s-1)
  integer(i4b)    :: scalarSurfaceRunoff_SE          = integerMissing ! saturation excess surface runoff (m s-1)
  integer(i4b)    :: mLayerSatHydCondMP              = integerMissing ! saturated hydraulic conductivity of macropores in each layer (m s-1)
  integer(i4b)    :: mLayerSatHydCond                = integerMissing ! saturated hydraulic conductivity in each layer (m s-1)
  integer(i4b)    :: iLayerSatHydCond                = integerMissing ! saturated hydraulic conductivity at each layer interface (m s-1)
  integer(i4b)    :: mLayerHydCond                   = integerMissing ! hydraulic conductivity in each soil layer (m s-1)
  integer(i4b)    :: iLayerLiqFluxSoil               = integerMissing ! liquid flux at soil layer interfaces (m s-1)
  integer(i4b)    :: mLayerLiqFluxSoil               = integerMissing ! net liquid water flux for each soil layer (s-1)
  integer(i4b)    :: mLayerBaseflow                  = integerMissing ! baseflow from each soil layer (m s-1)
  integer(i4b)    :: mLayerColumnInflow              = integerMissing ! total inflow to each layer in a given soil column (m3 s-1)
  integer(i4b)    :: mLayerColumnOutflow             = integerMissing ! total outflow from each layer in a given soil column (m3 s-1)
  integer(i4b)    :: scalarSoilBaseflow              = integerMissing ! total baseflow from throughout the soil profile (m s-1)
  integer(i4b)    :: scalarSoilDrainage              = integerMissing ! drainage from the bottom of the soil profile (m s-1)
  integer(i4b)    :: scalarAquiferRecharge           = integerMissing ! recharge to the aquifer (m s-1)
  integer(i4b)    :: scalarAquiferTranspire          = integerMissing ! transpiration from the aquifer (m s-1)
  integer(i4b)    :: scalarAquiferBaseflow           = integerMissing ! baseflow from the aquifer (m s-1)
  ! derived variables
  integer(i4b)    :: scalarTotalET                   = integerMissing ! total ET (kg m-2 s-1)
  integer(i4b)    :: scalarTotalRunoff               = integerMissing ! total runoff (m s-1)
  integer(i4b)    :: scalarGlacierMelt               = integerMissing ! glacier melt (goes into glacier internal reservoir) (m s-1)
  integer(i4b)    :: scalarNetRadiation              = integerMissing ! net radiation (W m-2)
  integer(i4b)    :: scalarLowerBoundNrgFlux         = integerMissing ! conductive energy flux across the lower boundary of the column, positive down (W m-2)
  integer(i4b)    :: mLayerColumnInflowNrg           = integerMissing ! heat the lateral inflow carries into each soil layer, above freezing (W)
  integer(i4b)    :: mLayerLatInflowNrgFlux          = integerMissing ! energy source in each soil layer from the lateral inflow, at its own temperature (J m-3 s-1)
  integer(i4b)    :: mLayerSoilAdvNrgFlux            = integerMissing ! energy source in each soil layer from the water entering it from the layers above and below (J m-3 s-1)
  integer(i4b)    :: scalarRunoffMatHeat             = integerMissing ! heat the surface runoff takes up running through thawed soil over frozen ground (W m-2)
 endtype iLook_flux

 ! ***********************************************************************************************************
 ! (9) define derivatives
 ! ***********************************************************************************************************
 type, public :: iLook_deriv
  ! derivatives in net vegetation energy fluxes w.r.t. relevant state variables
  integer(i4b)    :: dCanairNetFlux_dCanairTemp      = integerMissing ! derivative in net canopy air space flux w.r.t. canopy air temperature (W m-2 K-1)
  integer(i4b)    :: dCanairNetFlux_dCanopyTemp      = integerMissing ! derivative in net canopy air space flux w.r.t. canopy temperature (W m-2 K-1)
  integer(i4b)    :: dCanairNetFlux_dGroundTemp      = integerMissing ! derivative in net canopy air space flux w.r.t. ground temperature (W m-2 K-1)
  integer(i4b)    :: dCanopyNetFlux_dCanairTemp      = integerMissing ! derivative in net canopy flux w.r.t. canopy air temperature (W m-2 K-1)
  integer(i4b)    :: dCanopyNetFlux_dCanopyTemp      = integerMissing ! derivative in net canopy flux w.r.t. canopy temperature (W m-2 K-1)
  integer(i4b)    :: dCanopyNetFlux_dGroundTemp      = integerMissing ! derivative in net canopy flux w.r.t. ground temperature (W m-2 K-1)
  integer(i4b)    :: dCanopyNetFlux_dCanWat          = integerMissing ! derivative in net canopy fluxes w.r.t. canopy total water content (J kg-1 s-1)
  integer(i4b)    :: dGroundNetFlux_dCanairTemp      = integerMissing ! derivative in net ground flux w.r.t. canopy air temperature (W m-2 K-1)
  integer(i4b)    :: dGroundNetFlux_dCanopyTemp      = integerMissing ! derivative in net ground flux w.r.t. canopy temperature (W m-2 K-1)
  integer(i4b)    :: dGroundNetFlux_dGroundTemp      = integerMissing ! derivative in net ground flux w.r.t. ground temperature (W m-2 K-1)
  integer(i4b)    :: dGroundNetFlux_dCanWat          = integerMissing ! derivative in net ground fluxes w.r.t. canopy total water content (J kg-1 s-1)
  ! derivatives in evaporative fluxes w.r.t. relevant state variables
  integer(i4b)    :: dCanopyEvaporation_dTCanair     = integerMissing ! derivative in canopy evaporation w.r.t. canopy air temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dCanopyEvaporation_dTCanopy     = integerMissing ! derivative in canopy evaporation w.r.t. canopy temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dCanopyEvaporation_dTGround     = integerMissing ! derivative in canopy evaporation w.r.t. ground temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dCanopyEvaporation_dCanWat      = integerMissing ! derivative in canopy evaporation w.r.t. canopy total water content (s-1)
  integer(i4b)    :: dGroundEvaporation_dTCanair     = integerMissing ! derivative in ground evaporation w.r.t. canopy air temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dGroundEvaporation_dTCanopy     = integerMissing ! derivative in ground evaporation w.r.t. canopy temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dGroundEvaporation_dTGround     = integerMissing ! derivative in ground evaporation w.r.t. ground temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dGroundEvaporation_dCanWat      = integerMissing ! derivative in ground evaporation w.r.t. canopy total water content (s-1)
  ! derivatives in transpiration
  integer(i4b)    :: dCanopyTrans_dTCanair           = integerMissing !  derivative in canopy transpiration w.r.t. canopy air temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dCanopyTrans_dTCanopy           = integerMissing ! derivative in canopy transpiration w.r.t. canopy temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dCanopyTrans_dTGround           = integerMissing ! derivative in canopy transpiration w.r.t. ground temperature (kg m-2 s-1 K-1)
  integer(i4b)    :: dCanopyTrans_dCanWat            = integerMissing ! derivative in canopy transpiration w.r.t. canopy total water content (s-1)
 ! derivatives in canopy water w.r.t canopy temperature
  integer(i4b)    :: dTheta_dTkCanopy                = integerMissing ! derivative of volumetric liquid water content w.r.t. temperature (K-1)
  integer(i4b)    :: d2Theta_dTkCanopy2              = integerMissing ! second derivative of volumetric liquid water content w.r.t. temperature
  integer(i4b)    :: dCanLiq_dTcanopy                = integerMissing ! derivative of canopy liquid storage w.r.t. temperature (kg m-2 K-1)
  integer(i4b)    :: dFracLiqVeg_dTkCanopy           = integerMissing !  derivative in fraction of (throughfall + drainage)  w.r.t. temperature
  ! derivatives in canopy liquid fluxes w.r.t. canopy water
  integer(i4b)    :: scalarCanopyLiqDeriv            = integerMissing ! derivative in (throughfall + canopy drainage) w.r.t. canopy liquid water (s-1)
  integer(i4b)    :: scalarThroughfallRainDeriv      = integerMissing ! derivative in throughfall w.r.t. canopy liquid water (s-1)
  integer(i4b)    :: scalarCanopyLiqDrainageDeriv    = integerMissing ! derivative in canopy drainage w.r.t. canopy liquid water (s-1)
  ! energy derivatives that might be treated as constant if heat capacity and thermal conductivity not updated
  integer(i4b)    :: dVolHtCapBulk_dPsi0             = integerMissing ! derivative in bulk heat capacity w.r.t. matric potential
  integer(i4b)    :: dVolHtCapBulk_dTheta            = integerMissing ! derivative in bulk heat capacity w.r.t. volumetric water content
  integer(i4b)    :: dVolHtCapBulk_dCanWat           = integerMissing ! derivative in bulk heat capacity w.r.t. canopy volumetric water content
  integer(i4b)    :: dVolHtCapBulk_dTk               = integerMissing ! derivative in bulk heat capacity w.r.t. temperature
  integer(i4b)    :: dVolHtCapBulk_dTkCanopy         = integerMissing ! derivative in bulk heat capacity w.r.t. canopy temperature
  integer(i4b)    :: dThermalC_dTempAbove            = integerMissing ! derivative in the thermal conductivity w.r.t. energy state in the layer above
  integer(i4b)    :: dThermalC_dTempBelow            = integerMissing ! derivative in the thermal conductivity w.r.t. energy state in the layer above
  integer(i4b)    :: dThermalC_dWatAbove             = integerMissing ! derivative in the thermal conductivity w.r.t. water state in the layer above
  integer(i4b)    :: dThermalC_dWatBelow             = integerMissing ! derivative in the thermal conductivity w.r.t. water state in the layer above
  ! energy derivatives that might be treated as constant if Cm not updated
  integer(i4b)    :: dCm_dPsi0                       = integerMissing ! derivative in heat capacity w.r.t. matric potential (J kg-1)
  integer(i4b)    :: dCm_dTk                         = integerMissing ! derivative in heat capacity w.r.t. temperature (J kg-1 K-2)
  integer(i4b)    :: dCm_dTkCanopy                   = integerMissing ! derivative in heat capacity w.r.t. canopy temperature (J kg-1 K-2)
  ! derivatives in energy fluxes at the interface of layers w.r.t. temperature in layers above and below
  integer(i4b)    :: dNrgFlux_dTempAbove             = integerMissing ! derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
  integer(i4b)    :: dNrgFlux_dTempBelow             = integerMissing ! derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
  ! derivatives in energy fluxes at the interface of layers w.r.t. water state in layers above and below
  integer(i4b)    :: dNrgFlux_dWatAbove              = integerMissing ! derivatives in the flux w.r.t. water state in the layer above
  integer(i4b)    :: dNrgFlux_dWatBelow              = integerMissing ! derivatives in the flux w.r.t. water state in the layer below
  ! derivative in liquid water fluxes at the interface of snow lake glce layers w.r.t. volumetric liquid water content in the layer above
  integer(i4b)    :: iLayerLiqFluxSnLaGlDeriv        = integerMissing ! derivative in vertical liquid water flux at layer interfaces (m s-1)
  integer(i4b)    :: scalarSurfaceIceMeltDeriv       = integerMissing ! derivative in ice melt flux at top interface of lake or glacier (m s-1)
  ! derivative in liquid water fluxes for the soil domain w.r.t hydrology state variables
  integer(i4b)    :: dVolTot_dPsi0                   = integerMissing ! derivative in total water content w.r.t. total water matric potential (m-1)
  integer(i4b)    :: d2VolTot_dPsi02                 = integerMissing ! second derivative in total water content w.r.t. total water matric potential
  integer(i4b)    :: dq_dHydStateAbove               = integerMissing ! change in the flux in layer interfaces w.r.t. state variables in the layer above
  integer(i4b)    :: dq_dHydStateBelow               = integerMissing ! change in the flux in layer interfaces w.r.t. state variables in the layer below
  integer(i4b)    :: dq_dHydStateLayerSurfVec        = integerMissing ! change in the flux in soil surface interface w.r.t. state variables in layers
  integer(i4b)    :: mLayerdTheta_dPsi               = integerMissing ! derivative in liquid water content w.r.t. matric potential (m-1)
  integer(i4b)    :: dCompress_dPsi                  = integerMissing ! derivative in compressibility w.r.t matric head (m-1)
  ! derivative in baseflow flux w.r.t. aquifer storage
  integer(i4b)    :: dBaseflow_dAquifer              = integerMissing ! derivative in baseflow flux w.r.t. aquifer storage (s-1)
  ! derivative in liquid water fluxes for the soil domain w.r.t energy state variables
  integer(i4b)    :: dq_dNrgStateAbove               = integerMissing ! change in the flux in layer interfaces w.r.t. state variables in the layer above
  integer(i4b)    :: dq_dNrgStateBelow               = integerMissing ! change in the flux in layer interfaces w.r.t. state variables in the layer below
  integer(i4b)    :: dq_dNrgStateLayerSurfVec        = integerMissing ! change in the flux in soil surface interface w.r.t. state variables in layers
  integer(i4b)    :: dPsiLiq_dTemp                   = integerMissing ! derivative in the liquid water matric potential w.r.t. temperature (m K-1)
  integer(i4b)    :: dPsiLiq_dPsi0                   = integerMissing ! derivative in liquid water matric potential w.r.t. the total water matric potential (-)
  ! derivatives in soil transpiration w.r.t. canopy state variables
  integer(i4b)    :: mLayerdTrans_dTCanair           = integerMissing ! derivatives in the soil layer transpiration flux w.r.t. canopy air temperature
  integer(i4b)    :: mLayerdTrans_dTCanopy           = integerMissing ! derivatives in the soil layer transpiration flux w.r.t. canopy temperature
  integer(i4b)    :: mLayerdTrans_dTGround           = integerMissing ! derivatives in the soil layer transpiration flux w.r.t. ground temperature
  integer(i4b)    :: mLayerdTrans_dCanWat            = integerMissing ! derivatives in the soil layer transpiration flux w.r.t. canopy total water
  ! derivatives in aquifer transpiration w.r.t. canopy state variables
  integer(i4b)    :: dAquiferTrans_dTCanair          = integerMissing ! derivative in the aquifer transpiration flux w.r.t. canopy air temperature
  integer(i4b)    :: dAquiferTrans_dTCanopy          = integerMissing ! derivative in the aquifer transpiration flux w.r.t. canopy temperature
  integer(i4b)    :: dAquiferTrans_dTGround          = integerMissing ! derivative in the aquifer transpiration flux w.r.t. ground temperature
  integer(i4b)    :: dAquiferTrans_dCanWat           = integerMissing ! derivative in the aquifer transpiration flux w.r.t. canopy total water
 ! derivative in liquid water fluxes for the layer domains w.r.t temperature
  integer(i4b)    :: dFracLiqWat_dTk                 = integerMissing ! derivative in fraction of liquid w.r.t. temperature (not computed for soil)
  integer(i4b)    :: mLayerdTheta_dTk                = integerMissing ! derivative of volumetric liquid water content w.r.t. temperature (K-1)
  integer(i4b)    :: mLayerd2Theta_dTk2              = integerMissing ! second derivative of volumetric liquid water content w.r.t. temperature
 ! derivatives in time
  integer(i4b)    :: mLayerdTemp_dt                  = integerMissing ! timestep change in layer temperature
  integer(i4b)    :: scalarCanopydTemp_dt            = integerMissing ! timestep change in canopy temperature
  integer(i4b)    :: mLayerdWat_dt                   = integerMissing ! timestep change in layer volumetric fraction of total water
  integer(i4b)    :: scalarCanopydWat_dt             = integerMissing ! timestep change in canopy water content
  ! derivatives of temperature if enthalpy is the state variable
  integer(i4b)    :: dCanairTemp_dEnthalpy           = integerMissing ! derivative of canopy air temperature w.r.t. enthalpy
  integer(i4b)    :: dCanopyTemp_dEnthalpy           = integerMissing ! derivative of canopy temperature w.r.t. enthalpy 
  integer(i4b)    :: dTemp_dEnthalpy                 = integerMissing ! derivative of temperature w.r.t. enthalpy      
  integer(i4b)    :: dCanopyTemp_dCanWat             = integerMissing ! derivative of canopy temperature w.r.t. volumetric water content  
  integer(i4b)    :: dTemp_dTheta                    = integerMissing ! derivative of temperature w.r.t. volumetric water content         
  integer(i4b)    :: dTemp_dPsi0                     = integerMissing ! derivative of temperature w.r.t. total water matric potential
  ! derivative of the exfiltration
  integer(i4b)    :: dExfil_dDrive                   = integerMissing ! derivative of exfiltration w.r.t. the column surplus it returns (-)
  ! derivative of the lateral inflow energy source
  integer(i4b)    :: dLatInflowNrg_dTemp             = integerMissing ! derivative of the lateral inflow energy source w.r.t. the layer temperature (J m-3 s-1 K-1)
  ! derivatives of the vertical advective energy source in the soil
  integer(i4b)    :: dSoilAdv_dTemp                  = integerMissing ! derivative of the soil advective energy source w.r.t. the layer temperature (J m-3 s-1 K-1)
  integer(i4b)    :: dSoilAdv_dTempAbove             = integerMissing ! derivative of the soil advective energy source w.r.t. the temperature of the layer above (J m-3 s-1 K-1)
  integer(i4b)    :: dSoilAdv_dTempBelow             = integerMissing ! derivative of the soil advective energy source w.r.t. the temperature of the layer below (J m-3 s-1 K-1)
  integer(i4b)    :: dSoilAdv_dNet                   = integerMissing ! derivative of the soil advective energy source w.r.t. the net water source of the layer (J m-3)
  integer(i4b)    :: dSoilAdv_dqAbove                = integerMissing ! derivative of the soil advective energy source w.r.t. the water flux through the top of the layer (J m-4)
  integer(i4b)    :: dSoilAdv_dqBelow                = integerMissing ! derivative of the soil advective energy source w.r.t. the water flux through the base of the layer (J m-4)
  integer(i4b)    :: dCanopyAdv_dNet                 = integerMissing ! derivative of the canopy advective energy source w.r.t. the net canopy liquid flux (J kg-1)
  integer(i4b)    :: dSoilAdv_dCanLiq                = integerMissing ! derivative of the top soil layer advective energy source w.r.t. canopy liquid water, through the canopy drip (J kg-1 m-1 s-1)
  integer(i4b)    :: dSoilAdv_dqMat                  = integerMissing ! derivative of the soil advective energy source w.r.t. the surface runoff running through the layer (J m-4)
 endtype iLook_deriv

 ! ***********************************************************************************************************
 ! (10) define model indices
 ! ***********************************************************************************************************
 type, public :: iLook_index
 ! number of model layers, and layer indices
  integer(i4b)     :: nSnow                 = integerMissing  ! number of snow layers                                                    (-)
  integer(i4b)     :: nLake                 = integerMissing  ! number of lake layers                                                    (-)
  integer(i4b)     :: nSoil                 = integerMissing  ! number of soil layers                                                    (-)
  integer(i4b)     :: nGlce                 = integerMissing  ! number of glacier ice layers                                                     (-)
  integer(i4b)     :: nLayers               = integerMissing  ! total number of layers                                                   (-)
  integer(i4b)     :: layerType             = integerMissing  ! index defining type of layer (snow or soil)                              (-)
  ! number of state variables of different type
  integer(i4b)     :: nCasNrg               = integerMissing  ! number of energy state variables for the canopy air space                (-)
  integer(i4b)     :: nVegNrg               = integerMissing  ! number of energy state variables for the vegetation canopy               (-)
  integer(i4b)     :: nVegMass              = integerMissing  ! number of hydrology states for vegetation (mass of water)                (-)
  integer(i4b)     :: nVegState             = integerMissing  ! number of vegetation state variables                                     (-)
  integer(i4b)     :: nNrgState             = integerMissing  ! number of energy state variables                                         (-)
  integer(i4b)     :: nWatState             = integerMissing  ! number of "total water" states (vol. total water content)                (-)
  integer(i4b)     :: noThetaChange         = integerMissing  ! number of layers with no change in total water content (bottom layers)   (-)
  integer(i4b)     :: nMatState             = integerMissing  ! number of matric head state variables                                    (-)
  integer(i4b)     :: nMassState            = integerMissing  ! number of hydrology state variables (mass of water)                      (-)
  integer(i4b)     :: nState                = integerMissing  ! total number of model state variables                                    (-)
  ! number of state variables within different domains in the layer system
  integer(i4b)     :: nSnLaSoGlNrg          = integerMissing  ! number of energy states in the layer domains                             (-)
  integer(i4b)     :: nSnowOnlyNrg          = integerMissing  ! number of energy states in the snow domain                               (-)
  integer(i4b)     :: nLakeOnlyNrg          = integerMissing  ! number of energy states in the lake domain                               (-)
  integer(i4b)     :: nSoilOnlyNrg          = integerMissing  ! number of energy states in the soil domain                               (-)
  integer(i4b)     :: nGlceOnlyNrg          = integerMissing  ! number of energy states in the glacer ice domain                         (-)
  integer(i4b)     :: nSnLaSoGlHyd          = integerMissing  ! number of hydrology states in the layer domains                          (-)
  integer(i4b)     :: nSnowOnlyHyd          = integerMissing  ! number of hydrology states in the snow domain                            (-)
  integer(i4b)     :: nLakeOnlyHyd          = integerMissing  ! number of hydrology states in the lake domain                            (-)
  integer(i4b)     :: nSoilOnlyHyd          = integerMissing  ! number of hydrology states in the soil domain                            (-)
  integer(i4b)     :: nGlceOnlyHyd          = integerMissing  ! number of hydrology states in the glacier ice domain                     (-)
  ! type of model state variables
  integer(i4b)     :: ixControlVolume       = integerMissing  ! index of the control volume for different domains (veg, snow, soil)      (-)
  integer(i4b)     :: ixDomainType          = integerMissing  ! index of the type of domain (iname_veg, iname_snow, iname_soil)          (-)
  integer(i4b)     :: ixStateType           = integerMissing  ! index of the type of every state variable (iname_nrgCanair, ...)         (-)
  integer(i4b)     :: ixHydType             = integerMissing  ! index of the type of hydrology states in layer domains                   (-)
  ! type of model state variables (state subset)
  integer(i4b)     :: ixDomainType_subset   = integerMissing  ! [state subset] id of domain for desired model state variables            (-)
  integer(i4b)     :: ixStateType_subset    = integerMissing  ! [state subset] type of desired model state variables                     (-)
  ! mapping between state subset and the full state vector
  integer(i4b)     :: ixMapFull2Subset      = integerMissing  ! list of indices of the state subset in the full state vector             (-)
  integer(i4b)     :: ixMapSubset2Full      = integerMissing  ! list of indices of the full state vector in the state subset             (-)
  ! indices of model specific state variables
  integer(i4b)     :: ixCasNrg              = integerMissing  ! index IN THE STATE SUBSET of canopy air space energy state variable      (-)
  integer(i4b)     :: ixVegNrg              = integerMissing  ! index IN THE STATE SUBSET of canopy energy state variable                (-)
  integer(i4b)     :: ixVegHyd              = integerMissing  ! index IN THE STATE SUBSET of canopy hydrology state variable (mass)      (-)
  integer(i4b)     :: ixTopNrg              = integerMissing  ! index IN THE STATE SUBSET of upper-most energy state in layer domains    (-)
  integer(i4b)     :: ixTopHyd              = integerMissing  ! index IN THE STATE SUBSET of upper-most hydrol state in layer domains    (-)
  integer(i4b)     :: ixAqWat               = integerMissing  ! index IN THE STATE SUBSET of water storage in the aquifer                (-)
  ! vectors of indices for specific state types
  integer(i4b)     :: ixNrgOnly             = integerMissing  ! indices IN THE STATE SUBSET for all energy states                        (-)
  integer(i4b)     :: ixHydOnly             = integerMissing  ! indices IN THE STATE SUBSET for hydrology states in the layer domains    (-)
  integer(i4b)     :: ixMatOnly             = integerMissing  ! indices IN THE STATE SUBSET for matric head state variables              (-)
  integer(i4b)     :: ixMassOnly            = integerMissing  ! indices IN THE STATE SUBSET for hydrology states (mass of water)         (-)
  ! vectors of indices for specific state types within specific sub-domains
  integer(i4b)     :: ixSnLaSoGlNrg         = integerMissing  ! indices of model layers for energy states in the layer domains           (-)
  integer(i4b)     :: ixSnowOnlyNrg         = integerMissing  ! indices of model layers for energy states in the snow domain             (-)
  integer(i4b)     :: ixLakeOnlyNrg         = integerMissing  ! indices of model layers for energy states in the lake domain             (-)
  integer(i4b)     :: ixGlceOnlyNrg         = integerMissing  ! indices of model layers for energy states in the glacier ice domain      (-)
  integer(i4b)     :: ixSoilOnlyNrg         = integerMissing  ! indices of model layers for energy states in the soil domain             (-)
  integer(i4b)     :: ixSnLaSoGlHyd         = integerMissing  ! indices of model layers for hydrology states in the layer domains        (-)
  integer(i4b)     :: ixSnowOnlyHyd         = integerMissing  ! indices of model layers for hydrology states in the snow domain          (-)
  integer(i4b)     :: ixLakeOnlyHyd         = integerMissing  ! indices of model layers for hydrology states in the lake domain          (-)
  integer(i4b)     :: ixSoilOnlyHyd         = integerMissing  ! indices of model layers for hydrology states in the soil domain          (-)
  integer(i4b)     :: ixGlceOnlyHyd         = integerMissing  ! indices of model layers for hydrology states in the glacier ice domain   (-)
  ! vectors of indices for specfic state types within specific sub-domains
  integer(i4b)     :: ixNrgCanair           = integerMissing  ! indices IN THE FULL VECTOR for energy states in canopy air space domain  (-)
  integer(i4b)     :: ixNrgCanopy           = integerMissing  ! indices IN THE FULL VECTOR for energy states in the canopy domain        (-)
  integer(i4b)     :: ixHydCanopy           = integerMissing  ! indices IN THE FULL VECTOR for hydrology states in the canopy domain     (-)
  integer(i4b)     :: ixNrgLayer            = integerMissing  ! indices IN THE FULL VECTOR for energy states in the layer domains        (-)
  integer(i4b)     :: ixHydLayer            = integerMissing  ! indices IN THE FULL VECTOR for hydrology states in the layer domains     (-)
  integer(i4b)     :: ixWatAquifer          = integerMissing  ! indices IN THE FULL VECTOR for the storage of water in the aquifer       (-)
  ! vectors of indices for specific state types IN SPECIFIC SUB-DOMAINS
  integer(i4b)     :: ixVolFracWat          = integerMissing  ! indices IN THE SNOW+SOIL VECTOR for hyd states                           (-)
  integer(i4b)     :: ixMatricHead          = integerMissing  ! indices IN THE SOIL VECTOR for hyd states                                (-)
  ! indices within state vectors
  integer(i4b)     :: ixAllState            = integerMissing  ! list of indices for all model state variables                            (-)
  integer(i4b)     :: ixSoilState           = integerMissing  ! list of indices for all soil layers                                      (-)
  integer(i4b)     :: ixLayerState          = integerMissing  ! list of indices for all model layers                                     (-)
  integer(i4b)     :: ixLayerActive         = integerMissing  ! list of indices for active model layers (inactive=integerMissing)        (-)
  ! number of trials
  integer(i4b)     :: numberFluxCalc        = integerMissing  ! number of flux calculations                                              (-)
  integer(i4b)     :: numberStateSplit      = integerMissing  ! number of state splitting solutions                                      (-)
  integer(i4b)     :: numberDomainSplitNrg  = integerMissing  ! number of domain splitting solutions for energy                          (-)
  integer(i4b)     :: numberDomainSplitMass = integerMissing  ! number of domain splitting solutions for mass                            (-)
  integer(i4b)     :: numberScalarSolutions = integerMissing  ! number of scalar solutions                                               (-)
  ! domain type
  integer(i4b)     :: domType               = integerMissing  ! horizontal domain type (upland, glacier, wetland, stream)                 (-)
 endtype iLook_index

 ! ***********************************************************************************************************
 ! (11) define basin-average model parameters
 ! ***********************************************************************************************************
 type, public :: iLook_bpar
  ! baseflow
  integer(i4b)    :: basin__aquiferHydCond      = integerMissing ! hydraulic conductivity for the aquifer (m s-1)
  integer(i4b)    :: basin__aquiferScaleFactor  = integerMissing ! scaling factor for aquifer storage in the big bucket (m)
  integer(i4b)    :: basin__aquiferBaseflowExp  = integerMissing ! baseflow exponent for the big bucket (-)
  ! sub-grid routing
  integer(i4b)    :: routingGammaShape          = integerMissing ! shape parameter in Gamma distribution used for sub-grid routing (-)
  integer(i4b)    :: routingGammaScale          = integerMissing ! scale parameter in Gamma distribution used for sub-grid routing (s)
  ! glacier melt
  integer(i4b)    :: glacStor_kIce              = integerMissing ! storage coefficient glacier ice reservoir (s)
  integer(i4b)    :: glacStor_kSnow             = integerMissing ! storage coefficient glacier snow reservoir (s)
  integer(i4b)    :: glacStor_kFirn             = integerMissing ! storage coefficient glacier firn reservoir (s)
  ! debris advection
  integer(i4b)    :: debrisConc                 = integerMissing ! englacial debris concentration (kg m-3)
  integer(i4b)    :: wallErosionRate            = integerMissing ! glacier wall erosion rate input for debris advection (mm yr-1)
  integer(i4b)    :: debrisCritStress           = integerMissing ! critical driving stress where debris slides on terminal wedge (Pa)
  integer(i4b)    :: latMoraineWidth            = integerMissing ! lateral moraine width or rockfall length (m)
  ! glacier flow and the mass balance it is given
  integer(i4b)    :: glenAFactor                = integerMissing ! multiplier on Glen's rate factor A (-)
  integer(i4b)    :: mbGradAbove                = integerMissing ! mass balance gradient above the highest glacier domain, 0 to extend the fit (mm w.e. m-1 yr-1)
  integer(i4b)    :: mbGradBelow                = integerMissing ! mass balance gradient below the lowest glacier domain, 0 to extend the fit (mm w.e. m-1 yr-1)
 endtype iLook_bpar

 ! ***********************************************************************************************************
 ! (12) define basin-average model variables
 ! ***********************************************************************************************************
 type, public :: iLook_bvar
  ! define derived variables
  integer(i4b)    :: basin__totalArea           = integerMissing ! total basin area (m2)
  ! define fluxes
  integer(i4b)    :: basin__SurfaceRunoff       = integerMissing ! surface runoff (m s-1)
  integer(i4b)    :: basin__ColumnOutflow       = integerMissing ! outflow from all "outlet" HRUs (those with no downstream HRU)
  integer(i4b)    :: basin__AquiferStorage      = integerMissing ! aquifer storage (m s-1)
  integer(i4b)    :: basin__AquiferRecharge     = integerMissing ! recharge to the aquifer (m s-1)
  integer(i4b)    :: basin__AquiferBaseflow     = integerMissing ! baseflow from the aquifer (m s-1)
  integer(i4b)    :: basin__AquiferTranspire    = integerMissing ! transpiration from the aquifer (m s-1)
  integer(i4b)    :: basin__TotalRunoff         = integerMissing ! total runoff to channel from all active components (m s-1)
  integer(i4b)    :: basin__SoilDrainage        = integerMissing ! soil drainage (m s-1)
  integer(i4b)    :: basin__GlacierStorage      = integerMissing ! glacier storage (Gt)
  integer(i4b)    :: basin__StorageChange       = integerMissing ! change in total basin storage (kg m-2 s-1)
  integer(i4b)    :: basin__GlacierArea         = integerMissing ! glacier area (m2)
  integer(i4b)    :: updateJulDay               = integerMissing ! julian day at which glacier geometry was last updated
  integer(i4b)    :: updateJulDayNext           = integerMissing ! julian day at which glacier geometry will be updated next
  ! define variables for runoff
  integer(i4b)    :: routingRunoffFuture        = integerMissing ! runoff in future time steps (m s-1)
  integer(i4b)    :: routingFractionFuture      = integerMissing ! fraction of runoff in future time steps (-)
  integer(i4b)    :: averageInstantRunoff       = integerMissing ! instantaneous runoff (m s-1)
  integer(i4b)    :: averageRoutedRunoff        = integerMissing ! routed runoff (m s-1)
  ! define variables to compute glacier runoff
  integer(i4b)    :: glacierAblArea             = integerMissing ! per glacier ablation area (m2)
  integer(i4b)    :: glacierAccArea             = integerMissing ! per glacier accumulation area (m2)
  integer(i4b)    :: glacIceRunoffFuture        = integerMissing ! per glacier ice reservoir runoff in future time steps (m s-1)
  integer(i4b)    :: glacSnowRunoffFuture       = integerMissing ! per glacier snow reservoir runoff in future time steps (m s-1)
  integer(i4b)    :: glacFirnRunoffFuture       = integerMissing ! per glacier firn reservoir runoff in future time steps (m s-1)
  integer(i4b)    :: glacierRoutedRunoff        = integerMissing ! lapsed glacier runoff (m s-1)
  integer(i4b)    :: basin__GlacierMassChange   = integerMissing ! glacier mass change per unit glacier area (kg m-2 s-1)
  integer(i4b)    :: basin__AreaWaterDebt       = integerMissing ! water the runoff owes to area changes, negative when owed to the runoff (m)
 endtype iLook_bvar

 ! ***********************************************************************************************************
 ! (13) define basin-grid model variables
 ! ***********************************************************************************************************
 type, public :: iLook_grid
 ! define variables for glacier
  integer(i4b)    :: bed_elev                = integerMissing ! bed elevation (m)
  integer(i4b)    :: cell2hru                = integerMissing ! index mapping from grid cells to HRUs
  integer(i4b)    :: glacierMask             = integerMissing ! glacier mask (-)
  integer(i4b)    :: surface_elev            = integerMissing ! surface elevation (m)
  integer(i4b)    :: debris_thick            = integerMissing ! debris thickness (m)
 endtype iLook_grid

 ! ***********************************************************************************************************
 ! (14) structure for looking up the type of a model variable
 ! ***********************************************************************************************************
#ifdef ACTORS_ACTIVE
 type, public, bind(C) :: iLook_varType
#else
 type, public :: iLook_varType
#endif
  integer(i4b)    :: scalarv   = integerMissing ! scalar variables
  integer(i4b)    :: wLength   = integerMissing ! # spectral bands
  integer(i4b)    :: midSnow   = integerMissing ! mid-layer snow variables
  integer(i4b)    :: midSoil   = integerMissing ! mid-layer soil variables
  integer(i4b)    :: midGlce   = integerMissing ! mid-layer ice variables
  integer(i4b)    :: midLake   = integerMissing ! mid-layer lake variables
  integer(i4b)    :: midToto   = integerMissing ! mid-layer, both snow and soil
  integer(i4b)    :: ifcSnow   = integerMissing ! interface snow variables
  integer(i4b)    :: ifcSoil   = integerMissing ! interface soil variables
  integer(i4b)    :: ifcGlce   = integerMissing ! interface ice variables
  integer(i4b)    :: ifcLake   = integerMissing ! interface lake variables
  integer(i4b)    :: ifcToto   = integerMissing ! interface, snow and soil
  integer(i4b)    :: parSoil   = integerMissing ! soil depth
  integer(i4b)    :: routing   = integerMissing ! routing variables
  integer(i4b)    :: glacier   = integerMissing ! basin per glacier variables
  integer(i4b)    :: gridvar   = integerMissing ! grid variables
  integer(i4b)    :: outstat   = integerMissing ! output statistic
  integer(i4b)    :: unknown   = integerMissing ! cath-cal alternative type
 endtype iLook_varType

 ! ***********************************************************************************************************
 ! (15) structure for looking up statistics
 ! ***********************************************************************************************************
 type, public :: iLook_stat
  integer(i4b)    :: totl = integerMissing ! summation
  integer(i4b)    :: inst = integerMissing ! instantaneous
  integer(i4b)    :: mean = integerMissing ! mean over period
  integer(i4b)    :: vari = integerMissing ! variance over period
  integer(i4b)    :: mini = integerMissing ! minimum over period
  integer(i4b)    :: maxi = integerMissing ! maximum over period
 endtype iLook_stat

 ! ***********************************************************************************************************
 ! (16) structure for looking up output frequencies
 ! ***********************************************************************************************************
 type, public :: iLook_freq
  integer(i4b)    :: day      = integerMissing ! daily aggregation
  integer(i4b)    :: month    = integerMissing ! monthly aggregation
  integer(i4b)    :: annual   = integerMissing ! yearly (annual) aggregation
  integer(i4b)    :: timestep = integerMissing ! timestep-level output (no temporal aggregation)
 endtype iLook_freq

 ! ***********************************************************************************************************
 ! (17) structure for looking up lookup tables
 ! ***********************************************************************************************************
 type, public :: iLook_vLookup
  integer(i4b)    :: temperature = integerMissing ! temperature (K)
  integer(i4b)    :: psiLiq_int  = integerMissing ! integral of mLayerPsiLiq from Tfreeze to Tk (K)
  integer(i4b)    :: deriv2      = integerMissing ! second derivatives of the interpolating function
 endtype iLook_vLookup

 ! ***********************************************************************************************************
 ! (X) define data structures and maximum number of variables of each type
 ! ***********************************************************************************************************

 ! named variables: model decisions
 type(iLook_decision),public,parameter :: iLookDECISIONS=iLook_decision(  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34, 35, 36, 37, 38, 39, 40,&
                                                                         41, 42, 43, 44)
 ! named variables: model time
 type(iLook_time),    public,parameter :: iLookTIME     =iLook_time    (  1,  2,  3,  4,  5,  6,  7)
 ! named variables: model forcing data
 type(iLook_force),   public,parameter :: iLookFORCE    =iLook_force   (  1,  2,  3,  4,  5,  6,  7,  8)
 ! named variables: model attributes
 type(iLook_attr),    public,parameter :: iLookATTR     =iLook_attr    (  1,  2,  3,  4,  5,  6,  7,  8)
 ! named variables: soil and vegetation types
 type(iLook_type),    public,parameter :: iLookTYPE     =iLook_type    (  1,  2,  3,  4)
 ! named variables: hru and gru IDs and associated information
 type(iLook_id),      public,parameter :: iLookID       =iLook_id      (  1,  2,  3)
 ! named variables: model parameters
 type(iLook_param),   public,parameter :: iLookPARAM    =iLook_param   (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34, 35, 36, 37, 38, 39, 40,&
                                                                         41, 42, 43, 44, 45, 46, 47, 48, 49, 50,&
                                                                         51, 52, 53, 54, 55, 56, 57, 58, 59, 60,&
                                                                         61, 62, 63, 64, 65, 66, 67, 68, 69, 70,&
                                                                         71, 72, 73, 74, 75, 76, 77, 78, 79, 80,&
                                                                         81, 82, 83, 84, 85, 86, 87, 88, 89, 90,&
                                                                         91, 92, 93, 94, 95, 96, 97, 98, 99,100,&
                                                                        101,102,103,104,105,106,107,108,109,110,&
                                                                        111,112,113,114,115,116,117,118,119,120,&
                                                                        121,122,123,124,125,126,127,128,129,130,&
                                                                        131,132,133,134,135,136,137,138,139,140,&
                                                                        141,142,143,144,145,146,147,148,149,150,&
                                                                        151,152,153,154,155,156,157,158,159,160,&
                                                                        161,162,163,164,165,166,167,168,169,170,&
                                                                        171,172,173,174,175,176,177,178,179,180,&
                                                                        181,182,183,184,185,186,187,188,189,190,&
                                                                        191,192,193,194,195,196,197,198,199,200,&
                                                                        201,202,203)
 ! named variables: model prognostic (state) variables
 type(iLook_prog),   public,parameter  :: iLookPROG     =iLook_prog    (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34)
 ! named variables: model diagnostic variables
 type(iLook_diag),    public,parameter :: iLookDIAG     =iLook_diag    (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34, 35, 36, 37, 38, 39, 40,&
                                                                         41, 42, 43, 44, 45, 46, 47, 48, 49, 50,&
                                                                         51, 52, 53, 54, 55, 56, 57, 58, 59, 60,&
                                                                         61, 62, 63, 64, 65, 66, 67, 68, 69, 70,&
                                                                         71, 72, 73, 74, 75, 76, 77, 78, 79, 80,&
                                                                         81, 82, 83, 84, 85, 86, 87, 88, 89, 90,&
                                                                         91, 92, 93, 94, 95, 96, 97, 98, 99,100,&
                                                                        101,102,103,104,105,106,107,108,109,110,&
                                                                        111,112,113,114,115)
 ! named variables: model fluxes
 type(iLook_flux),    public,parameter :: iLookFLUX     =iLook_flux    (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34, 35, 36, 37, 38, 39, 40,&
                                                                         41, 42, 43, 44, 45, 46, 47, 48, 49, 50,&
                                                                         51, 52, 53, 54, 55, 56, 57, 58, 59, 60,&
                                                                         61, 62, 63, 64, 65, 66, 67, 68, 69, 70,&
                                                                         71, 72, 73, 74, 75, 76, 77, 78, 79, 80,&
                                                                         81, 82, 83, 84, 85, 86, 87, 88, 89, 90,&
                                                                         91, 92, 93, 94, 95, 96, 97, 98, 99)
 ! named variables: derivatives in model fluxes w.r.t. relevant state variables
 type(iLook_deriv),   public,parameter :: iLookDERIV    =iLook_deriv   (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34, 35, 36, 37, 38, 39, 40,&
                                                                         41, 42, 43, 44, 45, 46, 47, 48, 49, 50,&
                                                                         51, 52, 53, 54, 55, 56, 57, 58, 59, 60,&
                                                                         61, 62, 63, 64, 65, 66, 67, 68, 69, 70,&
                                                                         71, 72, 73, 74, 75, 76, 77, 78, 79, 80,&
                                                                         81, 82, 83, 84, 85, 86, 87, 88, 89, 90,&
                                                                         91, 92, 93)
 ! named variables: model indices
 type(iLook_index),   public,parameter :: iLookINDEX    =iLook_index   (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26, 27, 28, 29, 30,&
                                                                         31, 32, 33, 34, 35, 36, 37, 38, 39, 40,&
                                                                         41, 42, 43, 44, 45, 46, 47, 48, 49, 50,&
                                                                         51, 52, 53, 54, 55, 56, 57, 58, 59, 60,&
                                                                         61, 62, 63, 64, 65, 66, 67, 68, 69, 70,&
                                                                         71, 72)
 ! named variables: basin-average parameters
 type(iLook_bpar),    public,parameter :: iLookBPAR     =iLook_bpar    (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15)
 ! named variables: basin-average variables
 type(iLook_bvar),    public,parameter :: iLookBVAR     =iLook_bvar    (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18, 19, 20,&
                                                                         21, 22, 23, 24, 25, 26)
 ! named variables: basin-grid variables
 type(iLook_grid),    public,parameter :: iLookGRID     =iLook_grid    (  1,  2,  3,  4,  5)
 ! named variables in variable type structure
 type(iLook_varType), public,parameter :: iLookVarType  =iLook_varType (  1,  2,  3,  4,  5,  6,  7,  8,  9, 10,&
                                                                         11, 12, 13, 14, 15, 16, 17, 18)
 ! number of possible output statistics
 type(iLook_stat),    public,parameter :: iLookSTAT     =iLook_stat    (  1,  2,  3,  4,  5,  6)
 ! number of possible output frequencies
 type(iLook_freq),    public,parameter :: iLookFREQ     =iLook_freq    (  1,  2,  3,  4)
 ! named variables in the lookup table structure
 type(iLook_vLookup), public,parameter :: iLookLOOKUP   =iLook_vLookup (  1,  2,  3)
 ! define maximum number of variables of each type
 integer(i4b),parameter,public :: maxvarDecisions = storage_size(iLookDECISIONS)/iLength
 integer(i4b),parameter,public :: maxvarTime      = storage_size(iLookTIME)/iLength
 integer(i4b),parameter,public :: maxvarForc      = storage_size(iLookFORCE)/iLength
 integer(i4b),parameter,public :: maxvarAttr      = storage_size(iLookATTR)/iLength
 integer(i4b),parameter,public :: maxvarType      = storage_size(iLookTYPE)/iLength
 integer(i4b),parameter,public :: maxvarId        = storage_size(iLookID)/i8Length
 integer(i4b),parameter,public :: maxvarMpar      = storage_size(iLookPARAM)/iLength
 integer(i4b),parameter,public :: maxvarProg      = storage_size(iLookPROG)/iLength
 integer(i4b),parameter,public :: maxvarDiag      = storage_size(iLookDIAG)/iLength
 integer(i4b),parameter,public :: maxvarFlux      = storage_size(iLookFLUX)/iLength
 integer(i4b),parameter,public :: maxvarDeriv     = storage_size(iLookDERIV)/iLength
 integer(i4b),parameter,public :: maxvarIndx      = storage_size(iLookINDEX)/iLength
 integer(i4b),parameter,public :: maxvarBpar      = storage_size(iLookBPAR)/iLength
 integer(i4b),parameter,public :: maxvarBvar      = storage_size(iLookBVAR)/iLength
 integer(i4b),parameter,public :: maxvarGrid      = storage_size(iLookGRID)/iLength
 integer(i4b),parameter,public :: maxvarVarType   = storage_size(iLookVarType)/iLength
 integer(i4b),parameter,public :: maxvarStat      = storage_size(iLookSTAT)/iLength
 integer(i4b),parameter,public :: maxvarFreq      = storage_size(iLookFREQ)/iLength
 integer(i4b),parameter,public :: maxvarLookup    = storage_size(iLookLOOKUP)/iLength

 ! ***********************************************************************************************************
 ! (Y) define ancillary look-up structures
 ! ***********************************************************************************************************

 integer(i4b),allocatable,save,public   :: childFLUX_MEAN(:)  ! index of the child data structure: mean flux

END MODULE var_lookup

module type4ida

! data types
USE nr_type
USE, intrinsic :: iso_c_binding

! provide access to the derived types to define the data structures
USE data_types,only:&
                    hru_properties, & ! HRU classification and parameters
                    var_d,        & ! data vector (rkind)
                    var_ilength,  & ! data vector with variable length dimension (i4b)
                    var_dlength,  & ! data vector with variable length dimension (rkind)
                    zLookup,      & ! data vector with variable length dimension (rkind)
                    model_options   ! defines the model decisions

implicit none

type data4ida
  type(c_ptr)                     :: ida_mem                         ! IDA memory
  real(rkind)                     :: dt                              ! data step
  integer(i4b)                    :: nSnow                           ! number of snow layers
  integer(i4b)                    :: nLake                           ! number of lake layers
  integer(i4b)                    :: nSoil                           ! number of soil layers
  integer(i4b)                    :: nGlce                           ! number of glacier ice layers
  integer(i4b)                    :: nLayers                         ! total number of layers
  integer(i4b)                    :: nState                          ! total number of state variables
  integer(i4b)                    :: ixMatrix                        ! form of matrix (dense or banded)
  logical(lgt)                    :: firstSubStep                    ! flag to indicate if we are processing the first sub-step
  logical(lgt)                    :: firstFluxCall                   ! flag to indicate if we are processing the first flux call
  logical(lgt)                    :: firstSplitOper                  ! flag to indicate if we are processing the first flux call in a splitting operation
  logical(lgt)                    :: computeVegFlux                  ! flag to indicate if computing fluxes over vegetation
  logical(lgt)                    :: scalarSolution                  ! flag to denote if implementing the scalar solution
  type(model_options),allocatable :: model_decisions(:)              ! model decisions
  type(zLookup),pointer           :: lookup_data => null()           ! lookup tables, the caller's
  type(hru_properties),pointer    :: type_data => null()             ! type of vegetation and soil, the caller's
  type(var_dlength),pointer       :: mpar_data => null()             ! model parameters, the caller's
  type(var_d),pointer             :: forc_data => null()             ! model forcing data, the caller's
  type(var_dlength),pointer       :: bvar_data => null()             ! model variables for the local basin, the caller's
  type(var_dlength),pointer       :: prog_data => null()             ! prognostic variables for a local HRU, the caller's
  type(var_ilength),pointer       :: indx_data                       ! indices defining model states and layers
  type(var_dlength),pointer       :: diag_data                       ! diagnostic variables for a local HRU
  type(var_dlength),pointer       :: flux_data                       ! model fluxes for a local HRU
  type(var_dlength),pointer       :: deriv_data                      ! derivatives in model fluxes w.r.t. relevant state variables
  real(qp), allocatable           :: sMul(:)                         ! state vector multiplier (used in the residual calculations)
  real(rkind), allocatable        :: dMat(:)                         ! diagonal of the Jacobian matrix
  real(rkind), allocatable        :: fluxVec(:)                      ! flux vector
  real(qp), allocatable           :: resVec(:)                       ! residual vector
  real(qp), allocatable           :: resSink(:)                      ! additional (sink) terms on the RHS of the state equation
  real(rkind), allocatable        :: atol(:)                         ! vector of absolute tolerances
  real(rkind), allocatable        :: rtol(:)                         ! vector of relative tolerances
  integer(i4b)                    :: ixSaturation                    ! index of the lowest saturated layer
  real(rkind), allocatable        :: dBaseflow_dWat(:,:)             ! derivative in baseflow w.r.t. soil water characteristic
  real(rkind), allocatable        :: dBaseflow_dTk(:,:)              ! derivative in baseflow w.r.t. temperature (m s-1 K-1)
  integer(i4b)                    :: err                             ! error code
  character(len=256)              :: message                         ! error message
  real(rkind)                     :: scalarCanopyTempPrev            ! previous value for temperature of the vegetation canopy (K)
  real(rkind), allocatable        :: mLayerTempPrev(:)               ! previous vector of layer temperature (K)
  real(rkind), allocatable        :: mLayerMatricHeadPrev(:)         ! previous value for total water matric potential (m)
  real(rkind)                     :: scalarCanopyEnthalpyTrial       ! trial value for enthalpy of the vegetation canopy (J m-2)
  real(rkind)                     :: scalarCanopyTempTrial           ! trial value for temperature of the vegetation canopy (K)
  real(rkind)                     :: scalarCanopyWatTrial            ! trial value for mass of total water on the vegetation canopy (kg m-2)
  real(rkind), allocatable        :: mLayerTempTrial(:)              ! trial vector of layer temperature (K)
  real(rkind), allocatable        :: mLayerMatricHeadTrial(:)        ! trial value for total water matric potential (m)
  real(rkind)                     :: scalarCanopyTempPrime           ! prime value for temperature of the vegetation canopy (K s-1)
  real(rkind)                     :: scalarCanopyWatPrime            ! prime value for mass of total water on the vegetation canopy (kg m-2 s-1)
  real(rkind), allocatable        :: mLayerTempPrime(:)              ! prime vector of temperature of each layer (K s-1)
  real(rkind), allocatable        :: mLayerMatricHeadPrime(:)        ! prime vector of matric head of each layer (m s-1)
  real(rkind), allocatable        :: mLayerVolFracWatPrime(:)        ! prime vector of volumetric total water content of each layer (s-1)
 end type data4ida


end module type4ida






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
module summa_modelRun
! calls the model physics
USE,intrinsic :: ieee_arithmetic

! access missing values
USE globalData,only:integerMissing   ! missing integer
USE globalData,only:realMissing      ! missing real number

! named variables
USE globalData,only:yes,no           ! .true. and .false.
USE var_lookup,only:iLookTIME        ! named variables for time data structure
USE var_lookup,only:iLookDIAG        ! look-up values for local column model diagnostic variables
USE var_lookup,only:iLookINDEX       ! look-up values for local column index variables
USE var_lookup,only:iLookBVAR        ! look-up values for basin variables

! access domain types
USE globalData,only:upland           ! horizontal domain type for upland areas
! check if mizuroute is active
USE build_options, only: mizuroute_active
USE summa_lakeCoupling, only: set_lake_coupling
#ifdef MIZUROUTE_ACTIVE
USE mizuroute_coupling, only: route_mizuroute_from_summa
#endif

! safety: set private unless specified otherwise
implicit none
private
public::summa_runPhysics
contains

 ! calls the model physics
 subroutine summa_runPhysics(modelTimeStep, summa1_struc, gru_struc, fracJulDay, yearLength, &
                             elapsedPhysics, elapsedUpdateArea, err, message)
 ! ---------------------------------------------------------------------------------------
 ! * desired modules
 ! ---------------------------------------------------------------------------------------
 ! data types
 USE nr_type                                                   ! variable types, etc.
 USE data_types, only: gru2hru_map                              ! GRU-to-HRU mapping and layer counts
 USE summa_type, only:summa1_type_dec                           ! master summa data type
 ! subroutines and functions
 USE nr_utils_module,only:indexx                                ! sort vectors in ascending order
 USE vegPhenlgy_module,only:vegPhenlgy                          ! module to compute vegetation phenology
 USE run_oneGRU_module,only:run_oneGRU                          ! module to run for one GRU
 USE time_utils_module,only:elapsedSec                          ! calculate the elapsed time
 ! global data
 USE globalData,only:model_decisions                           ! shared case model decisions
 ! ---------------------------------------------------------------------------------------
 ! * variables
 ! ---------------------------------------------------------------------------------------
 implicit none
 ! dummy variables
 type(gru2hru_map),intent(inout)       :: gru_struc(:)          ! GRU-to-HRU mapping and layer counts
 real(rkind),intent(in)                :: fracJulDay            ! fractional days since the start of the year
 integer(i4b),intent(in)               :: yearLength            ! number of days in the current year
 real(rkind),intent(inout)             :: elapsedPhysics        ! elapsed time for model physics (s)
 real(rkind),intent(inout)             :: elapsedUpdateArea     ! time for glacier and wetland area updates (s)
 integer(i4b),intent(in)               :: modelTimeStep         ! time step index
 type(summa1_type_dec),intent(inout)   :: summa1_struc          ! master summa data structure
 integer(i4b),intent(out)              :: err                   ! error code
 character(*),intent(out)              :: message               ! error message
 ! ---------------------------------------------------------------------------------------
 ! local variables: general
 character(LEN=512)                    :: cmessage              ! error message of downwind routine
 integer(i4b)                          :: iHRU                  ! HRU index
 integer(i4b)                          :: iDOM                  ! domain index
 integer(i4b)                          :: iGRU,jGRU,kGRU        ! GRU indices
 ! local variables: veg phenology
 logical(lgt)                          :: noVeg                 ! flag to indicate if there is no vegetation (glacier or lake)
 logical(lgt)                          :: computeVegFluxFlag    ! flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
 real(rkind)                           :: notUsed_canopyDepth   ! NOT USED: canopy depth (m)
 real(rkind)                           :: notUsed_exposedVAI    ! NOT USED: exposed vegetation area index (m2 m-2)
 ! local variables: parallelize the model run
 integer(i4b), allocatable             :: ixExpense(:)          ! ranked index GRU w.r.t. computational expense
 real(rkind),  allocatable             :: totalFluxCalls(:)     ! total number of flux calls for each GRU
 ! local variables: timing information
 integer(i4b)                          :: startPhysics(8)       ! calendar at the start of the physics
 integer(i4b)                          :: endPhysics(8)         ! calendar at the end of the physics
 integer*8                             :: openMPstart,openMPend ! time for the start of the parallelization section
 integer*8, allocatable                :: timeGRUstart(:)       ! time GRUs start
 real(rkind),  allocatable             :: timeGRUcompleted(:)   ! time required to complete each GRU
 real(rkind),  allocatable             :: timeGRU(:)            ! time spent on each GRU
 ! local variables: errors raised inside the parallel loop
 integer(i4b), allocatable             :: errGRU(:)             ! error code of each GRU
 character(len=512), allocatable       :: msgGRU(:)             ! error message of each GRU
 character(len=64)                     :: stepStamp             ! time step and date, to prefix a physics error
 ! ---------------------------------------------------------------------------------------
 ! associate to elements in the data structure
 summaVars: associate(&
  ! primary data structures (scalars)
  timeStruct           => summa1_struc%timeStruct          , & ! x%var(:)               -- model time data
  forcStruct           => summa1_struc%forcStruct          , & ! x%gru(:)%hru(:)%var(:) -- model forcing data
  attrStruct           => summa1_struc%attrStruct          , & ! x%gru(:)%hru(:)%var(:) -- local attributes for each HRU
  typeStruct           => summa1_struc%typeStruct          , & ! x%gru(:)%hru(:)%var(:) -- local classification of soil veg etc. for each HRU
  idStruct             => summa1_struc%idStruct            , & ! x%gru(:)%hru(:)%var(:) -- local classification of soil veg etc. for each HRU
  ! primary data structures (variable length vectors)
  indxStruct           => summa1_struc%indxStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model indices
  mparStruct           => summa1_struc%mparStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model parameters
  progStruct           => summa1_struc%progStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model prognostic (state) variables
  diagStruct           => summa1_struc%diagStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model diagnostic variables
  fluxStruct           => summa1_struc%fluxStruct          , & ! x%gru(:)%hru(:)%dom(:)%var(:)%dat -- model fluxes
  ! basin-average structures
  bparStruct           => summa1_struc%bparStruct          , & ! x%gru(:)%var(:)                   -- basin-average parameters
  bvarStruct           => summa1_struc%bvarStruct          , & ! x%gru(:)%var(:)%dat               -- basin-average variables
  gridStruct           => summa1_struc%gridStruct          , & ! x%gru(:)%grid(:)%var(:)%dat2(:,:) -- basin grid parameters and variables
  ! run time variables
  computeVegFlux       => summa1_struc%computeVegFlux      , & ! flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
  dt_init              => summa1_struc%dt_init             , & ! used to initialize the length of the sub-step for each HRU
  nGRU_local           => summa1_struc%nGRU_local                  & ! number of grouped response units
 ) ! assignment to variables in the data structures
 ! ---------------------------------------------------------------------------------------
 ! initialize error control
 err=0; message='summa_runPhysics/'

 ! *****************************************************************************************************
 ! *** initialize computeVegFlux (flag to indicate if we are computing fluxes over vegetation) over land
 ! *****************************************************************************************************

 ! if computeVegFlux changes, then the number of state variables changes, and we need to reorganize the data structures
 if(modelTimeStep==1)then
  do iGRU=1,nGRU_local
   do iHRU=1,gru_struc(iGRU)%hruCount
    ! initialize the flag to compute the vegetation fluxes and the green vegetation fraction
    computeVegFlux%gru(iGRU)%hru(iHRU) = no
    do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount
     noVeg = .true.
     if (gru_struc(iGRU)%hruInfo(iHRU)%domInfo(iDOM)%dom_type==upland) noVeg = .false.

     ! get vegetation phenology or set things to missing
     ! (compute the exposed LAI and SAI and whether veg is buried by snow)
     call vegPhenlgy(&
                     ! model control
                     gru_struc(iGRU)%hruInfo(iHRU)%domInfo(iDOM)%nSnow, & ! intent(in):    number of snow layers in the HRU
                     model_decisions,                                   & ! intent(in):    model decisions
                     fracJulDay,                                        & ! intent(in):    fractional julian days since the start of year
                     yearLength,                                        & ! intent(in):    number of days in the current year
                     noVeg,                                             & ! intent(in):    flag to indicate if there is no vegetation
                     ! input/output: data structures        
                     typeStruct%gru(iGRU)%hru(iHRU),                    & ! intent(in):    type of vegetation and soil
                     attrStruct%gru(iGRU)%hru(iHRU),                    & ! intent(in):    spatial attributes
                     mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),          & ! intent(in):    model parameters
                     progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),          & ! intent(inout): model prognostic variables for a local HRU
                     diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM),          & ! intent(inout): model diagnostic variables for a local HRU
                     ! output
                     computeVegFluxFlag,                                & ! intent(out): flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
                     notUsed_canopyDepth,                               & ! intent(out): NOT USED: canopy depth (m)
                     notUsed_exposedVAI,                                & ! intent(out): NOT USED: exposed vegetation area index (m2 m-2)
                     err,cmessage)                                        ! intent(out): error control
     if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
     if (gru_struc(iGRU)%hruInfo(iHRU)%domInfo(iDOM)%dom_type==upland) then
      ! save the flag for computing the vegetation fluxes
      if(computeVegFluxFlag)      computeVegFlux%gru(iGRU)%hru(iHRU) = yes
      if(.not.computeVegFluxFlag) computeVegFlux%gru(iGRU)%hru(iHRU) = no 
     endif

    end do ! looping through domains
   end do ! looping through HRUs
  end do ! looping through GRUs
 end if ! if the first time step

 ! ****************************************************************************
 ! *** model simulation
 ! ****************************************************************************

 ! initialize the start of the physics
 call date_and_time(values=startPhysics)

 ! ----- rank the GRUs in terms of their anticipated computational expense -----

 ! estimate computational expense based on persistence
 !  -- assume that that expensive GRUs from a previous time step are also expensive in the current time step

 ! allocate space for GRU timing
 allocate(totalFluxCalls(nGRU_local), timeGRU(nGRU_local), timeGRUstart(nGRU_local), timeGRUcompleted(nGRU_local), ixExpense(nGRU_local), stat=err)
 if(err/=0)then; message=trim(message)//'unable to allocate space for GRU timing'; return; endif
 timeGRU(:) = realMissing

 ! allocate space for GRU errors
 allocate(errGRU(nGRU_local), msgGRU(nGRU_local), stat=err)
 if(err/=0)then; message=trim(message)//'unable to allocate space for GRU errors'; return; endif
 errGRU(:) = 0

 ! compute the total number of flux calls from the previous time step
 do jGRU=1,nGRU_local
  totalFluxCalls(jGRU) = 0._rkind
  do iHRU=1,gru_struc(jGRU)%hruCount
    do iDOM=1,gru_struc(jGRU)%hruInfo(iHRU)%domCount
      totalFluxCalls(jGRU) = totalFluxCalls(jGRU) + indxStruct%gru(jGRU)%hru(iHRU)%dom(iDOM)%var(iLookINDEX%numberFluxCalc)%dat(1)
    end do
  end do
 end do

 ! get the indices that can rank the computational expense
 call indexx(totalFluxCalls, ixExpense) ! ranking of each GRU w.r.t. computational expense
 ixExpense=ixExpense(nGRU_local:1:-1)  ! reverse ranking: now largest to smallest

 ! initialize the GRU count
 ! NOTE: this needs to be outside the parallel section so it is not reinitialized by different threads
 kGRU=0
 end associate summaVars

 ! initialize the time that the openMP section starts
 call system_clock(openMPstart)

 ! ----- use openMP directives to run GRUs in parallel -------------------------
 ! start of parallel section: define shared and private structure elements
 ! Run a single GRU on the calling thread without additional OpenMP threads.
  !$omp parallel if(summa1_struc%nGRU_local > 1) default(none) &
  !$omp          private(iGRU, jGRU) &  ! GRU indices are private for a given thread
  !$omp          shared(openMPstart, openMPend)   & ! access constant variables
  !$omp          shared(timeGRUstart, timeGRUcompleted, timeGRU, ixExpense, kGRU)  & ! time variables shared
  !$omp          shared(summa1_struc, gru_struc, fracJulDay, yearLength, elapsedUpdateArea) &
  !$omp          shared(errGRU, msgGRU) &
  !$omp          private(err, cmessage)
 ! associate to elements in the data structure, gru_struc
 ! need to associate again for the parallelism to work
 summaVars2: associate(&
  ! primary data structures (scalars)
  timeStruct           => summa1_struc%timeStruct          , & ! x%var(:)               -- model time data
  forcStruct           => summa1_struc%forcStruct          , & ! x%gru(:)%hru(:)%var(:) -- model forcing data
  attrStruct           => summa1_struc%attrStruct          , & ! x%gru(:)%hru(:)%var(:) -- local attributes for each HRU
  typeStruct           => summa1_struc%typeStruct          , & ! x%gru(:)%hru(:)%var(:) -- local classification of soil veg etc. for each HRU
  idStruct             => summa1_struc%idStruct            , & ! x%gru(:)%hru(:)%var(:) -- local classification of soil veg etc. for each HRU
  ! primary data structures (variable length vectors)
  indxStruct           => summa1_struc%indxStruct          , & ! x%gru(:)%hru(:)%dom{:}%var(:)%dat -- model indices
  mparStruct           => summa1_struc%mparStruct          , & ! x%gru(:)%hru(:)%dom{:}%var(:)%dat -- model parameters
  progStruct           => summa1_struc%progStruct          , & ! x%gru(:)%hru(:)%dom{:}%var(:)%dat -- model prognostic (state) variables
  diagStruct           => summa1_struc%diagStruct          , & ! x%gru(:)%hru(:)%dom{:}%var(:)%dat -- model diagnostic variables
  fluxStruct           => summa1_struc%fluxStruct          , & ! x%gru(:)%hru(:)%dom{:}%var(:)%dat -- model fluxes
  ! basin-average structures
  bparStruct           => summa1_struc%bparStruct          , & ! x%gru(:)%var(:)                   -- basin-average parameters
  bvarStruct           => summa1_struc%bvarStruct          , & ! x%gru(:)%var(:)%dat               -- basin-average variables
  gridStruct           => summa1_struc%gridStruct          , & ! x%gru(:)%grid(:)%var(:)%dat2(:,:) -- basin grid parameters and variables
  ! lookup table structure
  lookupStruct         => summa1_struc%lookupStruct        , & ! x%gru(:)%hru(:)%z(:)%var(:)%lookup    -- lookup-tables
  ! run time variables
  computeVegFlux       => summa1_struc%computeVegFlux      , & ! flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
  dt_init              => summa1_struc%dt_init             , & ! used to initialize the length of the sub-step for each HRU and DOM
  nGRU_local           => summa1_struc%nGRU_local                  & ! number of grouped response units
 ) ! assignment to variables in the data structures

 !$omp do schedule(dynamic, 1)
 do jGRU=1,nGRU_local  ! loop through GRUs

  !----- process GRUs in order of computational expense -------------------------
  !$omp critical(setGRU)
  ! assign expensive GRUs to threads that enter first
  kGRU = kGRU+1
  iGRU = ixExpense(kGRU)
  ! get the time that the GRU started
  call system_clock( timeGRUstart(iGRU) )
  !$omp end critical(setGRU)

  !----- run simulation for a single GRU ----------------------------------------
  call run_oneGRU(&
                  ! model control
                  gru_struc(iGRU),              & ! intent(inout): HRU information for given GRU (# HRUs, #layers)
                  dt_init%gru(iGRU),            & ! intent(inout): used to initialize the length of the sub-step for each HRU
                  computeVegFlux%gru(iGRU),     & ! intent(inout): flag to indicate if we are computing fluxes over vegetation (false=no, true=yes)
                  ! data structures (input)
                  timeStruct,                   & ! intent(in):    model time data
                  fracJulDay,                   & ! intent(in):    fractional days since the start of the year
                  yearLength,                   & ! intent(in):    number of days in the current year
                  typeStruct%gru(iGRU),         & ! intent(in):    local classification of soil veg etc. for each HRU
                  idStruct%gru(iGRU),           & ! intent(in):    local classification of soil veg etc. for each HRU
                  attrStruct%gru(iGRU),         & ! intent(in):    local attributes for each HRU
                  lookupStruct%gru(iGRU),       & ! intent(in):    local lookup tables for each HRU
                  ! data structures (input-output)
                  mparStruct%gru(iGRU),         & ! intent(in):    local model parameters
                  bparStruct%gru(iGRU),         & ! intent(in):    basin-average parameters
                  indxStruct%gru(iGRU),         & ! intent(inout): model indices
                  forcStruct%gru(iGRU),         & ! intent(inout): model forcing data
                  progStruct%gru(iGRU),         & ! intent(inout): prognostic variables for a local HRU
                  diagStruct%gru(iGRU),         & ! intent(inout): diagnostic variables for a local HRU
                  fluxStruct%gru(iGRU),         & ! intent(inout): model fluxes for a local HRU
                  bvarStruct%gru(iGRU),         & ! intent(inout): basin-average variables
                  gridStruct%gru(iGRU),         & ! intent(inout): basin grid parameters and variables
                  ! error control
                  elapsedUpdateArea,            & ! intent(inout): elapsed time for updating glacier and wetland area for all GRUs (s)
                  err,cmessage)                   ! intent(out):   error control

  ! keep the error: a thread cannot return from inside the parallel loop
  if(err/=0)then; errGRU(iGRU)=err; msgGRU(iGRU)=cmessage; endif

  !----- save timing information ------------------------------------------------
  !$omp critical(saveTiming)
  ! save timing information
  call system_clock(openMPend)
  timeGRU(iGRU)          = real(openMPend - timeGRUstart(iGRU), kind(rkind))
  timeGRUcompleted(iGRU) = real(openMPend - openMPstart       , kind(rkind))
  !$omp end critical(saveTiming)

 end do  ! (looping through GRUs)
 !$omp end do
 end associate summaVars2
 !$omp end parallel

 ! report the first GRU that failed, with the time step it failed on
 if(any(errGRU/=0))then
  associate(t => summa1_struc%timeStruct%var)
   write(stepStamp,'(a,i0,a,i4.4,2("-",i2.2),1x,i2.2,":",i2.2,a)') 'step ', modelTimeStep, &
         ' (', t(iLookTIME%iyyy), t(iLookTIME%im), t(iLookTIME%id), t(iLookTIME%ih), t(iLookTIME%imin), '): '
  end associate
  iGRU = findloc(errGRU/=0, .true., dim=1)
  write(cmessage,'(a,i0,a)') 'gruId ', gru_struc(iGRU)%gru_id, ','
  message=trim(message)//trim(cmessage)//' '//stepStamp(1:len_trim(stepStamp)+1)//trim(msgGRU(iGRU))
  err=errGRU(iGRU); return
 endif

 ! ----- network routing ----------------------------------------------------
 if(mizuroute_active)then ! build-time capability
  if (summa1_struc%config%use_mizuroute) then

   ! transfer routed runoff from summa into the coupling structure to pass to mizuRoute
   do iGRU = 1,summa1_struc%nGRU_local
     summa1_struc%coupling(iGRU)%qsim = summa1_struc%bvarStruct%gru(iGRU)%var(iLookBVAR%averageRoutedRunoff)%dat(1)
   enddo
   call set_lake_coupling(summa1_struc)
   associate(time => summa1_struc%timeStruct%var)
   call route_mizuroute_from_summa(modelTimeStep,                                                                    &
                                   [time(iLookTIME%iyyy), time(iLookTIME%im), time(iLookTIME%id), time(iLookTIME%ih), time(iLookTIME%imin)], &
                                   summa1_struc, err, cmessage)
   end associate
   if(err/=0)then; message=trim(message)//trim(cmessage); return; endif

  endif  ! (if mizuRoute is selected)
 endif  ! (if mizuroute was built)

 ! identify the end of the physics
 call date_and_time(values=endPhysics)

 ! aggregate the elapsed time for the physics (includes the update area time here)
 elapsedPhysics = elapsedPhysics + elapsedSec(startPhysics, endPhysics)

 ! deallocate space used to determine the GRU computational expense
 deallocate(totalFluxCalls, ixExpense, timeGRU, errGRU, msgGRU, stat=err)
 if(err/=0)then; message=trim(message)//'unable to deallocate space for GRU timing'; return; endif

 ! end associate statements

 end subroutine summa_runPhysics

end module summa_modelRun

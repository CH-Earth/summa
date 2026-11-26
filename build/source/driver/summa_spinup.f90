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
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program. If not, see <http://www.gnu.org/licenses/>.
module summa_spinup

  ! data types
  USE nr_type,    only: i4b,rkind
  USE data_types, only: gru_double
  USE data_types, only: gru_hru_dom_doublevec
  USE summa_type, only: config_info,parallel_context_type

  implicit none
  private

  public :: spinup_from_cold

contains

  ! **************************************************************************************************
  ! Spin up SUMMA from a cold state.
  !
  ! Performs a cold-start spinup of one year, or of calibration.spinup_days days, before the start.
  ! Additional parameter-specific warmup will be required after this point.
  !
  ! This initial warmup initializes parameter data structures that can be accessed by other routines.
  ! **************************************************************************************************
  subroutine spinup_from_cold(config,             & ! SUMMA configuration structure
                              domain_parallel,    & ! MPI context for domain parallelism
                              instance_parallel,  & ! MPI context for model-instance parallelism
                              mpar_out, bpar_out, & ! initialized HRU/basin parameters
                              err,message)          ! error code and error message
    ! SUMMA global configuration
    USE globalData, only: ixRestart
    USE globalData, only: ixRestart_end,ixRestart_never
    USE globalData, only: output_fileSuffix
    ! filenames
    USE summaFileManager, only: SIM_START_TM,SIM_END_TM
    ! SUMMA simulation
    USE summa_simulation, only: run_simulation
    USE time_utils_module, only: compjulday,compcalday
    implicit none
    ! dummy variables
    type(config_info),           intent(inout) :: config             ! SUMMA configuration structure
    type(parallel_context_type), intent(in)    :: domain_parallel    ! MPI context for domain parallelism
    type(parallel_context_type), intent(in)    :: instance_parallel  ! MPI context for model-instance parallelism
    type(gru_hru_dom_doublevec), intent(out)   :: mpar_out           ! initialized HRU parameters
    type(gru_double),            intent(out)   :: bpar_out           ! initialized basin parameters
    integer(i4b),                intent(out)   :: err                ! error code
    character(*),                intent(out)   :: message            ! error message
    ! strings
    character(len=4)   :: run_string
    character(len=4)   :: rankString
    character(len=512) :: cmessage
    character(len=:), allocatable :: outputFileSuffix_orig
    character(len=:), allocatable :: simStartOriginal,simEndOriginal,spinStart
    ! baseline parameter vectors
    character(len=64), allocatable :: param_name(:)
    real(rkind),       allocatable :: param_value(:)
    ! local variables
    integer(i4b) :: iyear,imonth,iday,ihour,imin
    real(rkind)  :: dsec,julday

    err=0
    message='spinup_from_cold/'

    ! zero-length parameter vectors for baseline initialization
    allocate(param_name(0),param_value(0),stat=err)
    if(err/=0)then
      message=trim(message)//'unable to allocate baseline parameter vectors'
      return
    endif

    ! Modify dates to define the cold-start spinup prior to the start of the simulation period
    simStartOriginal=trim(SIM_START_TM)
    simEndOriginal=trim(SIM_END_TM)
    spinStart=simStartOriginal
    if(config%calib%spinup_days>0)then
      read(spinStart,'(i4,1x,i2,1x,i2,1x,i2,1x,i2)',iostat=err) iyear,imonth,iday,ihour,imin
      if(err/=0)then; message=trim(message)//'unable to read the start time '//trim(spinStart); return; endif
      call compjulday(iyear,imonth,iday,ihour,imin,0._rkind,julday,err,cmessage)
      if(err==0) call compcalday(julday-real(config%calib%spinup_days,rkind),iyear,imonth,iday,ihour,imin,dsec,err,cmessage)
      if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
      write(spinStart(1:16),'(i4.4,"-",i2.2,"-",i2.2," ",i2.2,":",i2.2)') iyear,imonth,iday,ihour,imin
    else
      read(spinStart(1:4),*) iyear
      write(spinStart(1:4),'(I4.4)') iyear-1
    endif
    SIM_START_TM=spinStart
    SIM_END_TM=simStartOriginal

    ! use rank-specific output filenames during the common spinup
    write(rankString,'(I4.4)') instance_parallel%rank
    outputFileSuffix_orig=trim(output_fileSuffix)

    if(config%n_runs > 1)then
      write(run_string,'(I4.4)') config%run_index
      output_fileSuffix=trim(outputFileSuffix_orig)//'_spinup_run'//run_string//'_rank'//rankString
    else
      output_fileSuffix=trim(outputFileSuffix_orig)//'_spinup_rank'//rankString
    endif

    ! write the common restart state on rank 0 only
    ixRestart=merge(ixRestart_end, ixRestart_never, instance_parallel%rank == 0)

    ! run SUMMA for one year following the cold start
    call run_simulation(config,                 & ! SUMMA configuration structure
                        domain_parallel,        & ! MPI context for domain parallelism
                        instance_parallel,      & ! MPI context for model-instance parallelism
                        param_name,param_value, & ! parameter names and values
                        mpar_out=mpar_out,      & ! initialized HRU parameters
                        bpar_out=bpar_out,      & ! initialized basin parameters
                        err=err,message=cmessage) ! error code and message

    ! restore original global simulation settings
    ! NOTE: Do this before processing the error code
    SIM_START_TM=simStartOriginal
    SIM_END_TM=simEndOriginal
    output_fileSuffix=outputFileSuffix_orig
    ixRestart=ixRestart_never

    ! report failures from the cold-start spinup
    if(err/=0)then
      if(index(cmessage,'getFirstTimestep/')>0 .and. &
         index(cmessage,'first requested simulation timestep not found')>0)then
        message=trim(message)// &
                'cold-start spinup failed because forcing data are not available for the '// &
                'required spinup period. The configured simulation starts at '//trim(simStartOriginal)// &
                ', so SUMMA requires forcing data beginning at '//trim(spinStart)//'; '//trim(cmessage)
        return

      else
        message=trim(message)//trim(cmessage)
        return
      endif
    endif

  end subroutine spinup_from_cold

end module summa_spinup

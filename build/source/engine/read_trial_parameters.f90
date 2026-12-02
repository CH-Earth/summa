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

module read_trial_parameters_module

! missing values
USE globalData,only:integerMissing  ! missing integer
USE globalData,only:realMissing     ! missing real number

! input sizes
USE globalData,only:maxSoilLayers          ! maximum number of soil layers

! logging
USE globalData, only: iulog                ! I/O unit for logging information

! common modules
USE nr_type
USE netcdf
USE netcdf_util_module,only:nc_file_close  ! close netcdf file
USE netcdf_util_module,only:nc_file_open   ! open netcdf file
USE netcdf_util_module,only:netcdf_err     ! netcdf error handling function

! data types
USE data_types,only:gru_double             ! spatial double data type:  x%gru(:)%var(:)
USE data_types,only:gru_hru_int8           ! spatial integer data type: x%gru(:)%hru(:)%var(:)
USE data_types,only:gru_hru_dom_doubleVec  ! spatial double data type:  x%gru(:)%hru(:)%dom(:)%var(:)%dat(:)

implicit none
private
public::read_trial_parameters
contains

 ! ************************************************************************************************
 ! public subroutine read_trial_parameters: read trial model parameter values
 ! ************************************************************************************************
 subroutine read_trial_parameters(nGRU_local,nHRU_local,maxDOM,  &
                                  idStruct,mparStruct,bparStruct,&
                                  trial_param_names,err,message)
 ! used to read trial model parameter values
 USE summaFileManager,only:settings_file             ! path to a settings file named in the file manager
 USE summaFileManager,only:PARAMETER_TRIAL           ! file with parameter trial values
 USE get_ixname_module,only:get_ixParam,get_ixBpar   ! access function to find index of elements in structure
 USE globalData,only:index_map,gru_struc             ! mapping from global HRUs to the elements in the data structures
 USE var_lookup,only:iLookPARAM,iLookTYPE,iLookID    ! named variables to index elements of the data vectors
 implicit none
 ! define input
 integer(i4b)                  , intent(in)    :: nGRU_local           ! number of GRUs assigned to this rank
 integer(i4b)                  , intent(in)    :: nHRU_local           ! number of HRUs assigned to this rank
 integer(i4b)                  , intent(in)    :: maxDOM               ! maximum number of domains in any HRU
 type(gru_hru_int8)            , intent(in)    :: idStruct             ! local labels for hru and gru IDs
 ! define output
 type(gru_hru_dom_doubleVec)   , intent(inout) :: mparStruct           ! model parameters
 type(gru_double)              , intent(inout) :: bparStruct           ! basin parameters
 character(len=64), allocatable, intent(out)   :: trial_param_names(:) ! list of trial parameter names
 integer(i4b)                  , intent(out)   :: err                  ! error code
 character(*)                  , intent(out)   :: message              ! error message
 ! define local variables
 character(len=1024)                           :: cmessage             ! error message for downwind routine
 character(LEN=1024)                           :: infile               ! input filename
 integer(i4b)                                  :: iHRU                 ! index of HRU within data vector
 integer(i4b)                                  :: iDOM                 ! index of domain within data vector
 integer(i4b)                                  :: localHRU_ix,iGRU     ! index of HRU and GRU within data structure
 integer(i4b)                                  :: ixParam              ! index of the model parameter in the data structure
 integer(i4b)                                  :: nSoil                ! number of soil layers in the domain
 ! indices/metadata in the NetCDF file
 integer(i4b)                                  :: ncid                 ! netcdf id
 integer(i4b)                                  :: nDims                ! number of dimensions
 integer(i4b)                                  :: nVars                ! number of variables
 integer(i4b)                                  :: iDimId               ! dimension index
 integer(i4b)                                  :: iVarId               ! variable index
 character(LEN=64)                             :: dimName              ! dimension name
 character(LEN=64)                             :: parName              ! parameter name
 integer(i4b)                                  :: dimLength            ! dimension length
 integer(i4b)                                  :: nDOM_file            ! number of domains in the param file
 integer(i4b)                                  :: nDOM                 ! number of domains in the model for the HRU
 integer(i4b)                                  :: nHRU_file            ! number of HRUs in the param file
 integer(i4b)                                  :: nGRU_file            ! number of GRUs in the param file
 integer(i4b)                                  :: nSoil_file           ! number of soil layers in the file (maximum in all domains)
 integer(i4b)                                  :: idim_list(3)         ! list of dimension ids
 ! data in the netcdf file
 integer(i4b)                                  :: parLength            ! length of the parameter data
 integer(i8b),allocatable                      :: hruId(:)             ! HRU identifier in the file
 real(rkind),allocatable                       :: parVector(:)         ! model parameter vector
 logical                                       :: fexist               ! inquire whether the paramTrial file exists
 integer(i4b)                                  :: fHRU                 ! index of HRU in input file
 ! mapping from the local domain to the parameter file
 integer(i4b),allocatable                      :: index_to_hrunc(:)    ! local HRU -> parameter-file HRU index
 integer(i4b),allocatable                      :: index_to_grunc(:)    ! local GRU -> parameter-file GRU index
 integer(i8b),allocatable                      :: gruId(:)             ! GRU identifiers in the parameter file
 logical(lgt)                                  :: has_gru_id           ! .true. if gruId exists in the parameter file
 logical(lgt)                                  :: found_hru_id         ! .true. if hruId/hruIndex exists in the parameter file

 ! Start procedure here
 err=0; message="read_trial_parameters/"
 allocate(trial_param_names(0))

 ! **********************************************************************************************
 ! * open files, etc.
 ! **********************************************************************************************

 ! build filename
 infile = settings_file(PARAMETER_TRIAL)

 ! check whether the user-specified file exists and warn if it does not
 inquire(file=trim(infile),exist=fexist)
 if (.not.fexist) then
   write(iulog,'(/,A,/)') 'WARNING: trial parameter file not found; using default parameters. '// &
                          'Check the file manager path if this is not the intended behavior.'
   return
 endif

 ! open trial parameters file if it exists
 call nc_file_open(trim(infile),nf90_nowrite,ncid,err,cmessage)
 if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if

 ! get the number of variables in the parameter file
 err=nf90_inquire(ncid, nDimensions=nDims, nVariables=nVars)
 call netcdf_err(err,message); if (err/=nf90_noerr) then; err=20; return; end if

 ! initialize the number of GRUs, HRUs, and domains in the file
 nDOM_file=integerMissing
 nHRU_file=integerMissing
 nGRU_file=integerMissing

 ! get the length of the dimensions
 do iDimId=1,nDims
  ! get the dimension name and length
  err=nf90_inquire_dimension(ncid, iDimId, name=dimName, len=dimLength)
  if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if
  ! get the number
  if(dimName=='dom') nDOM_file=dimLength
  if(dimName=='hru') nHRU_file=dimLength
  if(dimName=='gru') nGRU_file=dimLength
 end do

 ! allocate hruID vector
 allocate(hruId(nHRU_file))

 ! check HRU dimension exists
 if(nHRU_file==integerMissing)then
  message=trim(message)//'unable to identify HRU dimension in file '//trim(infile)
  err=20; return
 endif

 ! check DOM dimension exists, repeat params for each domain if not
 if(nDOM_file==integerMissing .and. maxDOM>nHRU_local)then
   write(*,*) 'WARNING: will replicate domain parameters since unable to identify DOM dimension in file '//trim(infile)
 endif

 ! **********************************************************************************************
 ! * read the GRU index and build local-to-file mapping
 ! **********************************************************************************************
 has_gru_id=.false.
 if(nGRU_file/=integerMissing)then
   allocate(gruId(nGRU_file))
   err=nf90_inq_varid(ncid,'gruId',iVarId)
   if(err==nf90_noerr)then
     has_gru_id=.true.
     err=nf90_get_var(ncid,iVarId,gruId)
     if(err/=nf90_noerr)then
       message=trim(message)//'problem reading gruId'
       return
     endif
     allocate(index_to_grunc(nGRU_local))
     index_to_grunc=-1
     do iGRU=1,nGRU_local
       index_to_grunc(iGRU)=findloc(gruId,gru_struc(iGRU)%gru_id,dim=1)
       if(index_to_grunc(iGRU)<1)then
         message=trim(message)//'problem finding GRU in parameter file'
         err=20; return
       endif
     enddo
   else
     err=nf90_noerr
   endif
 endif

 ! **********************************************************************************************
 ! * read the HRU index and build local-to-file mapping
 ! **********************************************************************************************
 found_hru_id = .false.

 ! loop through the parameters in the NetCDF file
 do iVarId=1,nVars

   ! get the parameter name
   err=nf90_inquire_variable(ncid,iVarId,name=parName)
   call netcdf_err(err,message); if(err/=nf90_noerr)then; err=20; return; endif

   ! special case of the HRU id
   if(trim(parName)=='hruIndex' .or. trim(parName)=='hruId')then
     found_hru_id = .true.

     ! read HRU IDs from the parameter file
     err=nf90_get_var(ncid,iVarId,hruId)
     if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; endif

     ! build mapping from local HRUs to parameter-file HRU indices
     allocate(index_to_hrunc(nHRU_local))
     index_to_hrunc=-1
     do iHRU=1,nHRU_local
       iGRU        = index_map(iHRU)%gru_ix
       localHRU_ix = index_map(iHRU)%localHRU_ix
       index_to_hrunc(iHRU)=findloc(hruId,idStruct%gru(iGRU)%hru(localHRU_ix)%var(iLookID%hruId),dim=1)
       if(index_to_hrunc(iHRU)<1)then
         err=20; message=trim(message)//'problem finding HRU in parameter file'; return
       endif
     enddo
     exit  ! read the hruID successfully
   endif
 enddo
 if(.not.found_hru_id)then
   message=trim(message)//'parameter file does not contain hruId or hruIndex'
   err=20; return
 endif

 ! **********************************************************************************************
 ! * read the local parameters and the basin parameters
 ! **********************************************************************************************

 ! loop through the parameters in the NetCDF file
 do iVarId=1,nVars

  ! get the parameter name
  err=nf90_inquire_variable(ncid, iVarId, name=parName)
  call netcdf_err(err,message); if (err/=nf90_noerr) then; err=20; return; end if

  ! retain the names of parameters read from the trial parameter file.
  if(get_ixParam(trim(parName))/=integerMissing .or. &
     get_ixBpar(trim(parName))/=integerMissing) &
   trial_param_names=[trial_param_names,parName]

  ! get the local parameters
  ixParam = get_ixParam( trim(parName) )
  if(ixParam/=integerMissing)then

   ! **********************************************************************************************
   ! * read the local parameters, may or may not have a domain and depth dimension, depth parameters at maximum size possible
   ! **********************************************************************************************

   ! get the variable shape
   err=nf90_inquire_variable(ncid, iVarId, nDims=nDims, dimids=idim_list)
   if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if

   ! get the length of the depth dimension (if it exists)
   if(nDOM_file==integerMissing .and. nDims==2)then
    ! get the information on the 2nd dimension for 2-d variables
    err=nf90_inquire_dimension(ncid, idim_list(2), dimName, nSoil_file)
    if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if

    ! check that it is the depth dimension
    if(trim(dimName)/='depth')then
     message=trim(message)//'expect 2nd dimension of 2-d variable to be depth with no domain (dimension name = '//trim(dimName)//')'
     err=20; return
    endif

    ! check that the dimension length is correct (maxSoilLayers is the maximum number of soil layers in the model)
    if(maxSoilLayers /= nSoil_file)then
     message=trim(message)//'unexpected number of soil layers in parameter file'
     err=20; return
    endif

    ! define parameter length
    parLength = nSoil_file

   else if(nDOM_file.ne.integerMissing .and. nDims==3)then
    ! depth is the 2nd dimension of (hru, depth, dom), as the read below takes it
    err=nf90_inquire_dimension(ncid, idim_list(2), dimName, nSoil_file)
    if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if

    ! check that it is the depth dimension
    if(trim(dimName)/='depth')then
     message=trim(message)//'expect 2nd dimension of 3-d variable to be depth with domain (dimension name = '//trim(dimName)//')'
     err=20; return
    endif

    ! check that the dimension length is correct
    if(maxSoilLayers /= nSoil_file)then
     message=trim(message)//'unexpected number of soil layers in parameter file'
     err=20; return
    endif
    
    ! define parameter length
    parLength = nSoil_file

   else
    parLength = 1
   endif  ! if depth dimension

   ! allocate space for model parameters
   allocate(parVector(parLength),stat=err)
   if(err/=0)then
    message=trim(message)//'problem allocating space for parameter vector'
    err=20; return
   endif

   ! loop through HRUs and domains
   do iHRU=1,nHRU_local
    do iDOM=1,maxDOM

     ! map to the GRUs and HRUs
     iGRU=index_map(iHRU)%gru_ix
     localHRU_ix=index_map(iHRU)%localHRU_ix
     fHRU = index_to_hrunc(iHRU)
     nDOM = gru_struc(iGRU)%hruInfo(localHRU_ix)%domCount
     if (iDOM>nDOM) cycle ! skip if domain does not exist

     ! read parameter data
     select case(nDims)
      case(1); err=nf90_get_var(ncid, iVarId, parVector, start=(/fHRU/), count=(/1/) )
      case(2)
       if(nDOM_file==integerMissing)then
        err=nf90_get_var(ncid, iVarId, parVector, start=(/fHRU,1/), count=(/1,nSoil_file/) )
       else
        err=nf90_get_var(ncid, iVarId, parVector, start=(/fHRU,iDOM/), count=(/1,1/) )
       endif
      case(3); err=nf90_get_var(ncid, iVarId, parVector, start=(/fHRU,1,iDOM/), count=(/1,nSoil_file,1/) )
      case default; err=20; message=trim(message)//'unexpected number of dimensions for parameter '//trim(parName)
     end select

     ! error check for the parameter read
     if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if

     ! populate parameter structures with the data using the appropriate size of nSoil, and repeating if necessary
     ! NOTE: parVector is sized for the maximum soil layers in the file, but depth parameters are
     !       allocated for the layers actually present in this domain, so only the first nSoil are used
     nSoil = gru_struc(iGRU)%hruInfo(localHRU_ix)%domInfo(iDOM)%nSoil
     select case(nDims)
      case(1); mparStruct%gru(iGRU)%hru(localHRU_ix)%dom(iDOM)%var(ixParam)%dat(:) = parVector(1)  ! also distributes scalar across depth dimension
      case(2)
       if(nDOM_file==integerMissing)then
        mparStruct%gru(iGRU)%hru(localHRU_ix)%dom(iDOM)%var(ixParam)%dat(:) = parVector(1:nSoil)
       else
        mparStruct%gru(iGRU)%hru(localHRU_ix)%dom(iDOM)%var(ixParam)%dat(:) = parVector(1)
       endif
      case(3); mparStruct%gru(iGRU)%hru(localHRU_ix)%dom(iDOM)%var(ixParam)%dat(:) = parVector(1:nSoil)
      case default; err=20; message=trim(message)//'unexpected number of dimensions for parameter '//trim(parName)
     end select

    end do ! looping through domains
   end do  ! looping through HRUs

   ! deallocate space for model parameters
   deallocate(parVector,stat=err)
   if(err/=0)then
    message=trim(message)//'problem deallocating space for parameter vector'
    err=20; return
   endif

  ! **********************************************************************************************
  ! * read the basin parameters
  ! **********************************************************************************************

  ! get the basin parameters
  else

   ! get the parameter index
   ixParam = get_ixBpar( trim(parName) )

   ! allow extra variables in the file that are not used
   if(ixParam==integerMissing) cycle

   ! check that basin parameters can be indexed by GRU
   if(nGRU_file==integerMissing)then
    message=trim(message)//'basin parameter requires GRU dimension in parameter file'
    err=20; return
   endif

   ! allocate space for model parameters
   allocate(parVector(nGRU_file),stat=err)
   if(err/=0)then
    message=trim(message)//'problem allocating space for parameter vector'
    err=20; return
   endif

   ! read parameter data
   err=nf90_get_var(ncid, iVarId, parVector )
   if(err/=nf90_noerr)then; message=trim(message)//trim(cmessage); return; end if

   ! populate parameter structures, mapping each local GRU to its record in the file
   do iGRU=1,nGRU_local
    if(has_gru_id)then
     bparStruct%gru(iGRU)%var(ixParam) = parVector(index_to_grunc(iGRU))
    else
     if(gru_struc(iGRU)%gru_nc<1 .or. gru_struc(iGRU)%gru_nc>nGRU_file)then
      message=trim(message)//'GRU index is inconsistent with parameter file'
      err=20; return
     endif
     bparStruct%gru(iGRU)%var(ixParam) = parVector(gru_struc(iGRU)%gru_nc)
    endif
   end do  ! looping through GRUs

   ! deallocate space for model parameters
   deallocate(parVector,stat=err)
   if(err/=0)then
    message=trim(message)//'problem deallocating space for parameter vector'
    err=20; return
   endif
  endif  ! reading the basin parameters

 end do ! (looping through the parameters in the NetCDF file)

 ! deallocate temporary arrays
 if(allocated(hruId))           deallocate(hruId)
 if(allocated(gruId))           deallocate(gruId)
 if(allocated(index_to_hrunc))  deallocate(index_to_hrunc)
 if(allocated(index_to_grunc))  deallocate(index_to_grunc)

 ! close the NetCDF file
 call nc_file_close(ncid,err,cmessage)
 if(err/=nf90_noerr)then
  message=trim(message)//'problem closing parameter file '//trim(infile)//': '//trim(cmessage)
  err=20; return
 endif

 end subroutine read_trial_parameters

end module read_trial_parameters_module

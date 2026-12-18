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

module netcdf_util_module
USE nr_type
USE netcdf
implicit none
private
public::nc_file_open
public::nc_file_close
public::netcdf_err
public::close_bmi_inputs

! Serial BMI initialization can reuse the attributes, initial conditions, and trial parameter files.
logical(lgt),public    :: reuseBmiInputs = .false.  ! enabled only during host-managed initialization
integer(i4b),parameter :: maxInputs = 3              ! maximum number of retained input files
integer(i4b)           :: nInputs = 0                ! number of open input files
integer(i4b)           :: inputIds(maxInputs)        ! NetCDF file IDs
character(len=1024)    :: inputPaths(maxInputs)      ! paths corresponding to the file IDs
contains


 ! *********************************************************************************************************
 ! public subroutine file_open: open file
 ! *********************************************************************************************************
 subroutine nc_file_open(infile,mode,ncid,err,message)
 USE globalData,only:chunksize                       ! chunk size for netcdf read/write
 implicit none
 ! declare dummy variables
 character(*),intent(in)              :: infile      ! filename
 integer(i4b),intent(in)              :: mode        ! file open mode
 integer(i4b),intent(out)             :: ncid        ! file unit
 integer(i4b),intent(out)             :: err         ! error code
 character(*),intent(out)             :: message     ! error message
 ! declare local variables
 logical(lgt)                         :: xist        ! .TRUE. if the file exists
 logical(lgt)                         :: retainInput ! keep this file open for other GRUs
 integer(i4b)                         :: iInput      ! index of a retained BMI input

 ! initialize errors
 err=0; message="netcdf-file_open/"

 retainInput = reuseBmiInputs.and.mode==nf90_nowrite.and.len_trim(infile)<=len(inputPaths)
 if(retainInput)then
  do iInput=1,nInputs
   if(inputPaths(iInput)==infile)then
    ncid = inputIds(iInput)
    return
   endif
  enddo
 endif

 ! check if the file exists
 inquire(file=trim(infile),exist=xist) ! Check for existence of file
 if(.not.xist)then
   message=trim(message)//"FileNotFound[file='"//trim(infile)//"']"
   err=10; return
 end if

 ! open file
 err=nf90_open(infile, mode, ncid, chunksize=chunksize)
 if(err/=nf90_noerr) then
   message=trim(message)//"OpenError['"//trim(infile)//"']"//trim(nf90_strerror(err))
   err=20; return
 end if

 if(retainInput.and.nInputs<maxInputs)then
  nInputs = nInputs + 1
  inputPaths(nInputs) = infile
  inputIds(nInputs) = ncid
 endif

 end subroutine nc_file_open

 ! **********************************************************************************************************
 ! private subroutine nc_file_close: close netcdf file
 ! **********************************************************************************************************
 subroutine nc_file_close(ncid,err,message)
 implicit none

 ! declare dummy variables
 integer(i4b),intent(in)    :: ncid         ! file id of netcdf file to close
 integer(i4b),intent(out)   :: err          ! error code
 character(*),intent(out)   :: message      ! error message
 ! initialize error control
 err=0; message = 'nc_file_close/'

 ! The last BMI instance closes the shared inputs.
 if(reuseBmiInputs.and.any(inputIds(1:nInputs)==ncid)) return

 err = nf90_close(ncid);
 call netcdf_err(err,message)

 end subroutine nc_file_close

 ! **********************************************************************************************************
 ! public subroutine close_bmi_inputs: release all retained files, even if one close fails
 ! **********************************************************************************************************
 subroutine close_bmi_inputs(err)
 integer(i4b),intent(out) :: err                     ! error code
 integer(i4b)             :: iInput                  ! index of a retained BMI input
 integer(i4b)             :: closeErr                ! error closing one file
 character(len=1024)      :: message                 ! error message

 err = 0
 do iInput=1,nInputs
  call nc_file_close(inputIds(iInput),closeErr,message)
  if(closeErr/=0) err = closeErr
 enddo
 nInputs = 0
 end subroutine close_bmi_inputs

! ***********************************************************************************************
! check the status of netCDF file operation and return error message
! ***********************************************************************************************
 subroutine netcdf_err(err,message)
  ! used to handle errors for NetCDF calls
  use netcdf
  implicit none
  ! declare dummies
  integer(i4b), intent(inout)   :: err
  character(*), intent(inout)   :: message
  ! start procedure here
  if (err/=nf90_noerr) then
   message=trim(message)//"["//trim(nf90_strerror(err))//"]"
   print*, trim(message)
   err=200
  end if
 end subroutine netcdf_err

end module netcdf_util_module

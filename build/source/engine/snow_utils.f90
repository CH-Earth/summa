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

module snow_utils_module

! data types
USE nr_type

! constants
USE multiconst,only:&
                    Tfreeze,      & ! temperature at freezing              (K)
                    lambda_air,   & ! thermal conductivity of air          (J s-1 m-1)
                    lambda_ice,   & ! thermal conductivity of ice          (J s-1 m-1)
                    iden_ice        ! intrinsic density of ice             (kg m-3)

! model decisions
USE globalData,only:model_decisions        ! model decision structure
USE var_lookup,only:iLookDECISIONS         ! named variables for elements of the decision structure
USE mDecisions_module,only:Yen1965,Mellor1977,Jordan1991,Sturm1997 ! named variables defining thermal conductivity options

! privacy
implicit none
private
public::fracliquid
public::templiquid
public::dFracLiq_dTk
public::tcond_snow
contains


! ***********************************************************************************************************
! public function fracliquid: compute fraction of liquid water
! ***********************************************************************************************************
function fracliquid(Tk,fc_param,noLiq)
  implicit none
  real(rkind),intent(in) :: Tk         ! temperature (K)
  real(rkind),intent(in) :: fc_param   ! freezing curve parameter (K-1)
  real(rkind)            :: fracliquid ! fraction of liquid water (-)
  logical,optional       :: noLiq      ! flag to indicate if the input has no liquid water (default: .false.)
  ! compute fraction of liquid water (-)
  fracliquid = 1._rkind / ( 1._rkind + (fc_param*( Tfreeze - min(Tk,Tfreeze) ))**2_i4b )
  ! if the input is noLiq, then return 0
  if (present(noLiq)) then
    if (noLiq) fracliquid = 0._rkind
  end if
end function fracliquid

! ***********************************************************************************************************
! public function templiquid: invert the fraction of liquid water function
! ***********************************************************************************************************
function templiquid(fracliquid,fc_param,noLiq)
  implicit none
  real(rkind),intent(in) :: fracliquid ! fraction of liquid water (-)
  real(rkind),intent(in) :: fc_param   ! freezing curve parameter (K-1)
  real(rkind)            :: templiquid ! temperature (K)
  logical,optional       :: noLiq      ! flag to indicate if the input has no liquid water (default: .false.)
  ! compute temperature based on the fraction of liquid water (K)
  templiquid = Tfreeze - ((1._rkind/fracliquid - 1._rkind)/fc_param**2_i4b)**(0.5_rkind)
  ! if the input is noLiq, then return Tfreeze
  if (present(noLiq)) then
    if (noLiq) templiquid = Tfreeze
  end if
end function templiquid

! ***********************************************************************************************************
! public function dFracLiq_dTk: differentiate the freezing curve
! ***********************************************************************************************************
function dFracLiq_dTk(Tk,fc_param,noLiq)
  implicit none
  ! dummies
  real(rkind),intent(in) :: Tk           ! temperature (K)
  real(rkind),intent(in) :: fc_param     ! freezing curve parameter (K-1)
  real(rkind)            :: dFracLiq_dTk ! differentiate the freezing curve (K-1)
  ! locals
  real(rkind)            :: Tdep         ! temperature depression (K)
  real(rkind)            :: Tdim         ! dimensionless temperature (-)
  logical,optional       :: noLiq        ! flag to indicate if the input has no liquid water (default: .false.)
  ! compute local variables (just to make things more efficient)
  Tdep = Tfreeze - min(Tk,Tfreeze)
  Tdim = fc_param*Tdep
  ! differentiate the freezing curve w.r.t temperature
  dFracLiq_dTk = (fc_param*2._rkind*Tdim) / ( ( 1._rkind + Tdim**2_i4b)**2_i4b )
  ! if the input is noLiq, then return 0
  if (present(noLiq)) then
    if (noLiq) dFracLiq_dTk = 0._rkind
  end if
end function dFracLiq_dTk

! ***********************************************************************************************************
! public subroutine tcond_snow: compute thermal conductivity of snow
! ***********************************************************************************************************
subroutine tcond_snow(BulkDenIce,thermlcond,err,message,dThermlcond_dDen)
  implicit none
  real(rkind),intent(in)      :: BulkDenIce     ! bulk density of ice (kg m-3)
  real(rkind),intent(out)     :: thermlcond     ! thermal conductivity of snow (W m-1 K-1)
  integer(i4b),intent(out) :: err            ! error code
  character(*),intent(out) :: message        ! error message
  real(rkind),intent(out),optional :: dThermlcond_dDen ! derivative of conductivity with ice density (W m2 K-1 kg-1), Sturm1997 only
  real(rkind),parameter    :: denLow=156._rkind, denHigh=600._rkind ! limits of the Sturm et al. (1997) quadratic (kg m-3)
  real(rkind)              :: kHigh,dk_dDen    ! Sturm conductivity at denHigh, and its derivative with density
  ! initialize error control
  err=0; message="tcond_snow/"
  ! compute thermal conductivity of snow
  select case(model_decisions(iLookDECISIONS%thCondSnow)%iDecision)
  case(Yen1965);      thermlcond = 3.217d-6 * BulkDenIce**2_i4b               ! Yen (1965)
  case(Mellor1977);   thermlcond = 2.576d-6 * BulkDenIce**2_i4b + 7.4d-2      ! Mellor (1977)
  case(Jordan1991);   thermlcond = lambda_air + (7.75d-5*BulkDenIce + 1.105d-6*(BulkDenIce**2_i4b)) &
                                    * (lambda_ice-lambda_air)                ! Jordan (1991)
  case(Sturm1997)  ! Sturm et al. (1997) eq. 5 in g cm-3, linear below 156 kg m-3, linear to ice above 600 kg m-3
    if(BulkDenIce < denLow)then
      thermlcond = 0.023_rkind + 0.234d-3*BulkDenIce
      dk_dDen    = 0.234d-3
    elseif(BulkDenIce <= denHigh)then
      thermlcond = 0.138_rkind - 1.01d-3*BulkDenIce + 3.233d-6*BulkDenIce**2_i4b
      dk_dDen    = -1.01d-3 + 6.466d-6*BulkDenIce
    else
      kHigh      = 0.138_rkind - 1.01d-3*denHigh + 3.233d-6*denHigh**2_i4b
      dk_dDen    = (lambda_ice - kHigh)/(iden_ice - denHigh)
      thermlcond = kHigh + dk_dDen*(BulkDenIce - denHigh)
    end if
    if(present(dThermlcond_dDen)) dThermlcond_dDen = dk_dDen
  case default
    err=10; message=trim(message)//"unknownOption"; return
  end select
end subroutine tcond_snow


end module snow_utils_module

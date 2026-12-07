! *****************************COPYRIGHT*******************************
!
! (c) [University of Cambridge] [2008]. All rights reserved.
! This routine has been licensed to the Met Office for use and
! distribution under the UKCA collaboration agreement, subject
! to the terms and conditions set out therein.
! [Met Office Ref SC138]
!
! *****************************COPYRIGHT*******************************
!
! Purpose: Subroutine to to assign wet deposition rates in s-1 to
!          array dpw in module asad_mod. This is passed for use in
!          ASAD chemistry
!          Based on routine from Cambridge TOMCAT model
!
!  Part of the UKCA model, a community model supported by the
!  Met Office and NCAS, with components provided initially
!  by The University of Cambridge, University of Leeds and
!  The Met. Office.  See www.ukca.ac.uk
!
!          Called from ASAD routine CDRIVE.
!
! Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: UKCA
!
!
! Code description:
!   Language: FORTRAN 90
!   This code is written to UMDP3 v6 programming standards.
!
! ---------------------------------------------------------------------
!
MODULE ukca_wetdep_mod

IMPLICIT NONE

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_WETDEP_MOD'

CONTAINS

SUBROUTINE ukca_wetdep(wetrt,n_points)

USE asad_mod,         ONLY: ndepw, nldepw, dpw, jpdw
USE vernier_mod, ONLY: vernier_start, vernier_stop, vik
USE vernier_timing_mod, ONLY: lprof_ukca


IMPLICIT NONE


INTEGER, INTENT(IN) :: n_points                  ! No of spatial

REAL, INTENT(IN) :: wetrt(n_points,jpdw) ! Wet dep rates

!       Local variables

INTEGER :: i                         ! Loop variable
INTEGER :: js                        ! Loop variable
INTEGER :: nspec                     ! Pointer for species

INTEGER(KIND=vik) :: vnr_handle_1

CHARACTER(LEN=*), PARAMETER :: RoutineName='UKCA_WETDEP'

IF (lprof_ukca) CALL vernier_start(vnr_handle_1, ModuleName//':'//RoutineName)

DO js = 1,ndepw
  nspec = nldepw(js)
  DO i = 1,n_points
    dpw(i,nspec)= wetrt(i,js)
  END DO
END DO

IF (lprof_ukca) CALL vernier_stop(vnr_handle_1)
RETURN
END SUBROUTINE ukca_wetdep

END MODULE ukca_wetdep_mod

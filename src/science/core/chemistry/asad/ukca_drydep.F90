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
!  Purpose: To assign dry deposition rates in s-1 to array dpd in
!           ASAD module asad_mod. This is passed for use in UKCA chemistry
!
!           Original version from Cambridge TOMCAT model
!
!  Part of the UKCA model, a community model supported by
!  The Met Office and NCAS, with components provided initially
!  by The University of Cambridge, University of Leeds and
!  The Met. Office.  See www.ukca.ac.uk
!
!           Called from ASAD_CDRIVE.
!
! Code Owner: Please refer to the UM file CodeOwners.txt
! This file belongs in section: UKCA
!
! Code description:
!   Language: FORTRAN 90
!   This code is written to UMDP3 v6 programming standards.
!
! ---------------------------------------------------------------------
!
MODULE ukca_drydep_mod

IMPLICIT NONE

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName = 'UKCA_DRYDEP_MOD'

CONTAINS

SUBROUTINE ukca_drydep(nlev, dryrt, n_points)

USE asad_mod,       ONLY: ndepd, nldepd, dpd, jpdd
USE ukca_config_specification_mod,ONLY: ukca_config
USE vernier_mod, ONLY: vernier_start, vernier_stop, vik
USE vernier_timing_mod, ONLY: lprof_ukca
IMPLICIT NONE

INTEGER, INTENT(IN) :: nlev                 ! Level number
INTEGER, INTENT(IN) :: n_points             ! No of spatial poin

REAL, INTENT(IN) :: dryrt(n_points,jpdd)    ! Dry deposition rat

!       Local variables

INTEGER :: i                                ! Loop variable
INTEGER :: js                               ! Loop variable
INTEGER :: nspec                            ! Pointer for specie

INTEGER(KIND=vik) :: vnr_handle_1

CHARACTER(LEN=*), PARAMETER :: RoutineName='UKCA_DRYDEP'

IF (lprof_ukca) CALL vernier_start(vnr_handle_1, ModuleName//':'//RoutineName)

IF (nlev == 1 .OR. ukca_config%l_ukca_intdd) THEN
  ! Bottom level or interactive dry deposition

  DO js = 1,ndepd
    nspec = nldepd(js)
    DO i = 1,n_points
      dpd(i,nspec) = dryrt(i,js)
    END DO
  END DO

ELSE
  ! All other levels when not interactive

  DO js = 1,ndepd
    nspec = nldepd(js)
    DO i = 1,n_points
      dpd(i,nspec) = 0.0
    END DO
  END DO

END IF

IF (lprof_ukca) CALL vernier_stop(vnr_handle_1)
RETURN
END SUBROUTINE ukca_drydep
END MODULE ukca_drydep_mod

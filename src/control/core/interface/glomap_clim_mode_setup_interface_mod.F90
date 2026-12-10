! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************
!
! Purpose: Interface between ukca_mode_setup.F90 and external repository
!
! Code Owner: Please refer to the UM file CodeOwners.txt
!
! This file belongs in section: INTERFACE
!
! Code description:
!   Language: Fortran 2003
!   This code is written to UMDP3 programming standards.
!
! Procedure:
!   1) CALL common_mode_setup_interface
!
! ---------------------------------------------------------------------


MODULE glomap_clim_mode_setup_interface_mod

IMPLICIT NONE

CHARACTER(LEN=*),PARAMETER,PRIVATE ::                                          &
ModuleName='GLOMAP_CLIM_MODE_SETUP_INTERFACE_MOD'

CONTAINS

SUBROUTINE glomap_clim_mode_setup_interface ( i_mode_setup_in,                 &
                                              l_radaer_in,                     &
                                              i_tune_bc_in,                    &
                                              l_fix_nacl_density_in,           &
                                              l_fix_ukca_hygroscopicities_in,  &
                                              l_dust_mp_ageing )

USE common_mode_setup_interface_mod, ONLY:                                     &
    common_mode_setup_interface


USE ukca_config_specification_mod,   ONLY:                                     &
    glomap_variables_climatology

USE ukca_config_constants_mod,        ONLY:                                    &
    l_ukca_constants_available

USE ereport_mod,                     ONLY:                                     &
    ereport

USE errormessagelength_mod,          ONLY:                                     &
    errormessagelength

USE vernier_mod, ONLY: vernier_start, vernier_stop, vik
USE vernier_timing_mod, ONLY: lprof_ukca

IMPLICIT NONE

! Arguments

INTEGER, INTENT(IN) :: i_mode_setup_in
LOGICAL, INTENT(IN) :: l_radaer_in
INTEGER, INTENT(IN) :: i_tune_bc_in
LOGICAL, INTENT(IN) :: l_fix_nacl_density_in
LOGICAL, INTENT(IN) :: l_fix_ukca_hygroscopicities_in
LOGICAL, INTENT(IN) :: l_dust_mp_ageing

! Local variables

CHARACTER(LEN=errormessagelength) :: cmessage
INTEGER                           :: errcode

INTEGER(KIND=vik) :: vnr_handle_1
CHARACTER(LEN=*), PARAMETER   :: RoutineName='GLOMAP_CLIM_MODE_SETUP_INTERFACE'

IF (lprof_ukca) CALL vernier_start(vnr_handle_1, ModuleName//':'//RoutineName)

! This routine is called from outside UKCA, by-passing the UKCA API.
! This is only allowed if UKCA constants are properly set up.
IF (.NOT. l_ukca_constants_available) THEN
  cmessage = 'Configurable UKCA constants have not been set up'
  errcode = 1
  CALL ereport(RoutineName, errcode, cmessage)
END IF

CALL common_mode_setup_interface ( glomap_variables_climatology,               &
                                   i_mode_setup_in,                            &
                                   l_radaer_in,                                &
                                   i_tune_bc_in,                               &
                                   l_fix_nacl_density_in,                      &
                                   l_fix_ukca_hygroscopicities_in,             &
                                   l_dust_mp_ageing )

IF (lprof_ukca) CALL vernier_stop(vnr_handle_1)
END SUBROUTINE glomap_clim_mode_setup_interface

END MODULE glomap_clim_mode_setup_interface_mod

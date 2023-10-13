MODULE  SECS_IO_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SOURCES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE SECS_MODULE
    USE MPI_UTILITIES_MODULE

    IMPLICIT NONE
    PRIVATE
    CHARACTER(len=*), PARAMETER :: Theta_nm='Theta'
    CHARACTER(len=*), PARAMETER :: Phi_nm='Phi'
    CHARACTER(len=*), PARAMETER :: S_factors_nm='S_factors'
    CHARACTER(len=*), PARAMETER :: SECS_alt_nm='SECS_altitude'
    CHARACTER(len=*), PARAMETER :: Earth_R_nm='Earth_Radius'

    REAL(DP) :: H_SECS_DEFAULT=90e3_DP

    PUBLIC :: READ_SECS_DATA 
CONTAINS

    SUBROUTINE READ_SECS_DATA(fname, SECS_src, mpi)
        CHARACTER(LEN=*), INTENT(IN) :: fname
        TYPE (SECS_SOURCE_TYPE), INTENT(INOUT) :: SECS_src
        TYPE (MPI_STATE_TYPE) :: mpi
        INTEGER :: Np
        IF (mpi%master) THEN
            CALL READ_SECS_DATA_FROM_HDF5_FILE(fname, &
                SECS_src%theta_p, SECS_src%phi_p, SECS_src%Sf,&
                SECS_src%h_p, SECS_src%r_s)
            Np=SIZE(SECS_src%theta_p)
            CALL BROADCAST(Np, mpi)
        ELSE
            IF (ALLOCATED(SECS_src%Sf)) DEALLOCATE(SECS_src%Sf)
            IF (ALLOCATED(SECS_src%theta_p)) DEALLOCATE(SECS_src%theta_p)
            IF (ALLOCATED(SECS_src%phi_p)) DEALLOCATE(SECS_src%phi_p)
            CALL BROADCAST(Np, mpi)
            ALLOCATE(SECS_src%Sf(Np))
            ALLOCATE(SECS_src%theta_p(Np))
            ALLOCATE(SECS_src%phi_p(Np))
        ENDIF

        CALL BROADCAST(SECS_src%Sf, mpi)
        CALL BROADCAST(SECS_src%theta_p, mpi)
        CALL BROADCAST(SECS_src%phi_p, mpi)
        CALL BROADCAST(SECS_src%h_p, mpi)
        CALL BROADCAST(SECS_src%r_s, mpi)
    ENDSUBROUTINE


    SUBROUTINE READ_SECS_DATA_FROM_HDF5_FILE(fname, theta, phi, Sf, h_p, R_E)
        CHARACTER(LEN=*), INTENT(IN) :: fname
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: theta(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) ::  phi(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  Sf(:)
        REAL(DP), INTENT(OUT) :: h_p, R_E
        REAL(DP), ALLOCATABLE :: TMP(:)
        INTEGER(HID_T) :: file_id       
        INTEGER, ALLOCATABLE :: Ndims(:)
        IF (ALLOCATED(theta)) DEALLOCATE(theta)
        IF (ALLOCATED(phi)) DEALLOCATE(phi)
        CALL OPEN_FILE_RD(fname, file_id)
        CALL GET_DIMENSIONS(file_id, Theta_nm, Ndims)
        ALLOCATE(Theta(Ndims(1)))
        ALLOCATE(Phi(Ndims(1)))
        ALLOCATE(Sf(Ndims(1)))
        CALL READ_ARRAY(file_id, Theta_nm, theta)
        CALL READ_ARRAY(file_id, Phi_nm, phi)

        IF (OBJECT_EXISTS(file_id, S_factors_nm)) THEN
            ALLOCATE(TMP(SIZE(Sf)))
            CALL READ_ARRAY(file_id, S_factors_nm, TMP)
            Sf=CMPLX(TMP, KIND=DP)
        ELSE
            CALL READ_ARRAY(file_id, S_factors_nm, Sf)
        ENDIF
        theta=DEG2RAD(theta)
        phi=DEG2RAD(phi)
        h_p=H_SECS_DEFAULT
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, SECS_alt_nm, h_p) 
        R_E=EARTH_MEAN_RADIUS
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Earth_R_nm, R_E) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
    
    ELEMENTAL FUNCTION DEG2RAD(X) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        REAL(DP)::RES
        RES=X/180.0_DP*PI
    ENDFUNCTION
ENDMODULE  

PROGRAM SIMPLE_EARTH
    USE ISO_C_BINDING
    USE ISO_FORTRAN_ENV
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE LOGGER_MODULE
    USE BATHYMETRY_TO_CONDUCTIVITY

    IMPLICIT NONE


    REAL(DP), ALLOCATABLE :: Sig_out(:,:,:)
    CHARACTER (len=1024) :: arg, fin, file_out
    LOGICAL :: rotate
    CALL INITTIMER
    CALL INITILIZE_LOGGER("Simple Earth ", .FALSE.)
    CALL INIT_WORK_WITH_HDF5()
    CALL GET_COMMAND_ARGUMENT(1, fin)

    CALL GET_COMMAND_ARGUMENT(2, arg)
    rotate=arg=='--rotate-output'
    CALL GET_CONDUCTIVITY (fin, rotate, Sig_out, file_out)
    CALL STORE_CONDUCTIVITY(file_out, Sig_out)
    CALL FINALIZE_WORK_WITH_HDF5()

    CONTAINS

    SUBROUTINE STORE_CONDUCTIVITY(fname, siga)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        REAL(DP),  INTENT(IN) :: siga(:,:,:)
        CHARACTER (LEN = *), PARAMETER :: SIG_NAME =  "Conductivity"
        INTEGER(HID_T) :: file_id

        CALL CREATE_EMPTY_FILE(TRIM(fname))
        CALL OPEN_FILE_RW(TRIM(fname), file_id)
        CALL WRITE_ARRAY(siga, SIG_NAME, file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
ENDPROGRAM 


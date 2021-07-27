PROGRAM TEST_SMTH
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE MODEL_DATA_MODULE

    IMPLICIT NONE



    CHARACTER(len = 4096):: siga_nm, mask_nm
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER(HID_T) :: file_id
    REAL(DP), ALLOCATABLE :: siga(:,:,:)
    REAL(DP), ALLOCATABLE :: m_val(:)
    INTEGER, ALLOCATABLE :: mask(:,:,:)
    REAL(DP) :: sig0
    INTEGER::N , Nx, Ny, Nz, I, L
    INTEGER :: Lsig, Lmask
    CHARACTER(len=128) ::arg
    TYPE (MODEL_DOMAIN_TYPE) :: m_data

    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, mpi%me, fname="TESTER_for_"//PROG_NAME)
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="TESTER_for_"//PROG_NAME)
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    N=COMMAND_ARGUMENT_COUNT()
    IF (N<6) THEN
        CALL LOGGER("Some arguments are missing")
        CALL LOGGER("You should at least input: Nx, Ny, Nz, sigma0, conductivty file name, and output file name")
        CALL FINALIZE_GEMMIE()
        STOP
    ENDIF

    CALL GET_COMMAND_ARGUMENT(1, arg)
    READ(arg, *) Nx
        
    CALL GET_COMMAND_ARGUMENT(2, arg)
    READ(arg, *) Ny

    CALL GET_COMMAND_ARGUMENT(3, arg)
    READ(arg, *) Nz

    ALLOCATE(siga(Nz, Nx, Ny))
    ALLOCATE(mask(Nz, Nx, Ny))

    CALL GET_COMMAND_ARGUMENT(4, arg)
    READ(arg, *) sig0

    CALL GET_COMMAND_ARGUMENT(5, siga_nm)
    Lsig=LEN_TRIM(siga_nm)

    CALL GET_COMMAND_ARGUMENT(6, fout_name)

    IF (N>=7) THEN
        CALL GET_COMMAND_ARGUMENT(7, mask_nm)
        Lmask=LEN_TRIM(mask_nm)
    ENDIF

    CALL INIT_WORK_WITH_HDF5()
    IF (mpi%master) THEN
            CALL LOAD_SIGA(TRIM(siga_nm), siga)
            PRINT*, MAXVAL(siga), MINVAL(siga)
        IF (N>=7) THEN
            CALL LOAD_MASK(TRIM(mask_nm), mask)
        ELSE
            mask=RESHAPE([(I, I=1,SIZE(siga))],[Nz, Nx, Ny])
        ENDIF

        CALL CALCULATE_M_VALS(siga, mask, sig0, m_val)

        PRINT*, MAXVAL(m_val), MINVAL(m_val)
        CALL CREATE_EMPTY_FILE(TRIM(fout_name))
        CALL OPEN_FILE_RW(TRIM(fout_name), file_id)
        CALL ADD_ATTRIBUTE(file_id, "Sigma 0", sig0)
        CALL WRITE_ARRAY(mask, "Mask", file_id) 
        CALL WRITE_ARRAY(m_val, "M values", file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDIF

    ALLOCATE(m_data%mask(Nz, Nx, Ny))
    CALL LOAD_MODEL_DATA(TRIM(fout_name), mpi, m_data)
    PRINT*, MAXVAL(m_data%m), MINVAL(m_data%m), m_data%L
    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")
    CALL FINALIZE_GEMMIE()

    CONTAINS 

        SUBROUTINE LOAD_SIGA(siga_nm, siga)
            CHARACTER(len=*), INTENT(IN) :: siga_nm
            REAL(DP), INTENT(INOUT) :: siga(:,:,:)
            INTEGER (HID_T) :: file_id
            INTEGER :: FT
            INTEGER :: U
            INTEGER :: IERROR
            CHARACTER(len=1024)::ERR_MSG

            FT=GET_FILE_TYPE(TRIM(siga_nm))
            SELECTCASE( FT)
                CASE(1)
                    CALL LOGGER("According to the suffix conductivity is in the HDF5 format")
                    CALL OPEN_FILE_RD(TRIM(siga_nm), file_id)
                    CALL READ_ARRAY(file_id, "Conductivity", siga)
                    CALL FINALIZE_WORK_WITH_FILE(file_id)
                CASE(2)
                    CALL LOGGER("According to the suffix conductivity is in the GEMMIE binary format")
                    CALL LOAD_ARRAY(TRIM(siga_nm), siga, IERROR, ERR_MSG)
                CASE(3)
                    CALL LOGGER("According to the suffix conductivity is in the plain text format")
                    U=OPEN_FOR_READ(TRIM(siga_nm))
                    READ(U, *) siga
                    CLOSE(U)
                CASE DEFAULT
                    CALL LOGGER_ERROR("Unknown type for the file with conductivity")
                    CALL LOGGER_ERROR("Have to stop")
                    CALL FINALIZE_WORK_WITH_HDF5()
                    CALL FINALIZE_GEMMIE()
                    STOP 2
            ENDSELECT
        ENDSUBROUTINE

        SUBROUTINE LOAD_MASK(mask_nm, mask)
            CHARACTER(len=*), INTENT(IN) :: mask_nm
            INTEGER, INTENT(INOUT) :: mask(:,:,:)
            INTEGER (HID_T) :: file_id
            INTEGER :: FT
            INTEGER :: U
            INTEGER :: IERROR
            CHARACTER(len=1024)::ERR_MSG

            FT=GET_FILE_TYPE(TRIM(mask_nm))
            SELECTCASE( FT)
                CASE(1)
                    CALL LOGGER("According to the suffix mask is in the HDF5 format")
                    CALL OPEN_FILE_RD(TRIM(mask_nm), file_id, mpi)
                    CALL READ_ARRAY(file_id, "Mask", mask)
                    CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
                CASE(2)
                    CALL LOGGER("According to the suffix mask is in the GEMMIE binary format")
                    CALL LOAD_ARRAY(TRIM(mask_nm), mask, IERROR, ERR_MSG)
                CASE(3)
                    CALL LOGGER("According to suffix mask is in the plain text format")
                    U=OPEN_FOR_READ(TRIM(mask_nm))
                    READ(U, *) mask
                    CLOSE(U)
                CASE DEFAULT
                    CALL LOGGER_ERROR("Unknown type for the file with mask")
                    CALL LOGGER_ERROR("Have to stop")
                    CALL FINALIZE_WORK_WITH_HDF5()
                    CALL FINALIZE_GEMMIE()
                    STOP 2
            ENDSELECT
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_M_VALS(siga, mask, sig0, m_val)
            REAL(DP), INTENT(IN) :: siga(:,:,:)
            INTEGER, INTENT(IN) :: mask(:,:,:)
            REAL(DP), INTENT(IN) :: sig0
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: m_val(:)
            IF (ALLOCATED(m_val)) DEALLOCATE(m_val) 
            L=MAXVAL(mask)
            ALLOCATE(m_val(1:L))
            CALL Init_M_by_Sigma(siga, mask, sig0, m_val)
        ENDSUBROUTINE

        FUNCTION GET_FILE_TYPE (fname) RESULT(RES)
            CHARACTER(len=*), INTENT(IN) :: fname
            INTEGER :: RES
            INTEGER :: L
            RES=-1
            L=LEN_TRIM(fname)
            
            IF (fname(L-2:L)==".h5") THEN
                RES=1
            ELSEIF (fname(L-3:L)==".bin") THEN
                RES=2
            ELSEIF (fname(L-3:L)==".dat") THEN
                RES=3
            ELSE
                CALL LOGGER_ERROR("Unsupported suffix of file: "//TRIM(fname))
                CALL LOGGER_ERROR("Supported suffixes are: .h5, .bin, .dat")
            ENDIF
        ENDFUNCTION

ENDPROGRAM

PROGRAM PREPARE_INITIAL_MODEL
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE MODEL_DATA_MODULE
    USE MASK_MODULE

    IMPLICIT NONE

    INTEGER, PARAMETER :: MASK_FROM_FILE=-1
    INTEGER, PARAMETER :: TRIVIAL_MASK=0
    INTEGER, PARAMETER :: VORONOI_MASK=1

    CHARACTER(len=*), PARAMETER :: flag_triv_mask="--trivial-mask"
    CHARACTER(len=*), PARAMETER :: flag_voronoi_mask="--voronoi-mask"
    CHARACTER(len=*), PARAMETER :: flag_fix_val="--fix-val-above"
    

    CHARACTER(len = 4096):: siga_nm, mask_nm
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER(HID_T) :: file_id
    REAL(DP), ALLOCATABLE :: siga(:,:,:)
    REAL(DP), ALLOCATABLE :: m_val(:)
    INTEGER, ALLOCATABLE :: mask(:,:,:)
    REAL(DP) :: sig0
    INTEGER::N , Nx, Ny, Nz,  L
    INTEGER :: Lsig, Lmask
    INTEGER :: mask_type
    CHARACTER(len=128) ::arg

    INTEGER :: Nvr, Narg
    REAL(DP) :: dx, dy
    REAL(DP), ALLOCATABLE :: X(:), Y(:)

    REAL(DP) :: sig_th =-R_ONE
    LOGICAL :: fix_val

    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Initial model generator ", .FALSE., mpi%me)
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

    CALL INIT_WORK_WITH_HDF5()
    IF (N>=7) THEN
        CALL GET_COMMAND_ARGUMENT(7, mask_nm)
        Lmask=LEN_TRIM(mask_nm)
        IF (TRIM(mask_nm)==flag_triv_mask) THEN
            mask_type=TRIVIAL_MASK
        ELSEIF (TRIM(mask_nm)==flag_voronoi_mask) THEN 
            mask_type=VORONOI_MASK
            Narg=7
            CALL GET_INPUT_FOR_VORONOI_MASK(Narg, X, Y, dx, dy, Nvr)
        ELSE
            mask_type=MASK_FROM_FILE
        ENDIF
    ELSE
        mask_type=TRIVIAL_MASK
    ENDIF

    fix_val=.FALSE.
    IF (Narg < N) THEN
        CALL GET_COMMAND_ARGUMENT(Narg, arg)
        IF (arg==flag_fix_val) THEN
            CALL GET_COMMAND_ARGUMENT(Narg+1, arg)
            READ(arg, *) sig_th
            fix_val=.TRUE.
        ENDIF
    ENDIF


    CALL LOAD_SIGA(TRIM(siga_nm), siga)
    IF (mask_type==MASK_FROM_FILE) THEN
        CALL LOAD_MASK(TRIM(mask_nm), mask)
    ELSEIF (mask_type==TRIVIAL_MASK) THEN
        CALL GENERATE_TRIIVAL_MASK(mask)
    ELSEIF (mask_type==VORONOI_MASK) THEN
        CALL GENERATE_VORONOI_MASK(X, Y, dx, dy, mask, Nvr)
    ENDIF
    
    PRINT*, MINVAL(mask), MAXVAL(mask)
    IF (fix_val) THEN
        CALL FREEZE_VALUES_ABOVE_TH(siga, mask, sig_th)
        PRINT*, MINVAL(mask), MAXVAL(mask)
    ENDIF

    CALL CALCULATE_M_VALS(siga, mask, sig0, m_val)


    CALL CREATE_EMPTY_FILE(TRIM(fout_name))
    CALL OPEN_FILE_RW(TRIM(fout_name), file_id)
    CALL ADD_ATTRIBUTE(file_id, Sig0_NAME, sig0)
    CALL WRITE_ARRAY(mask, MASK_NAME, file_id) 
    CALL WRITE_ARRAY(m_val, M_NAME, file_id) 
    CALL WRITE_ARRAY(siga, Siga_NAME, file_id) 
    CALL FINALIZE_WORK_WITH_FILE(file_id)

    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")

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
                CALL READ_ARRAY(file_id, MASK_NAME, mask)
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
        CALL Calc_M_by_Sigma(siga, mask, sig0, m_val)
    ENDSUBROUTINE

    SUBROUTINE FREEZE_VALUES_ABOVE_TH(siga, mask, sig_th)
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        INTEGER, INTENT(INOUT) :: mask(:,:,:)
        REAL(DP), INTENT(IN) :: sig_th
        INTEGER :: Iz, Ix, Iy
        DO Iy=1, SIZE(siga,3)
            DO Ix= 1, SIZE(siga, 2)
                DO Iz=1, SIZE(siga,1)
                    IF (siga(Iz, Ix, Iy)>sig_th) THEN
                        mask(Iz, Ix, Iy)=-1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        CALL FINALIZE_MASK_FIX(mask)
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

    SUBROUTINE GET_INPUT_FOR_VORONOI_MASK(Nshift, X, Y, dx, dy, Nvr)
        USE RESPONSES_IO
        INTEGER, INTENT(INOUT) :: Nshift
        REAL(DP), ALLOCATABLE,  INTENT(OUT) ::X(:), Y(:)
        REAL(DP), INTENT(OUT) :: dx, dy
        INTEGER, INTENT(OUT) :: Nvr
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP) :: x0, y0
        CHARACTER(len=1024) ::str
        INTEGER :: Narg
        CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
        READ(str, *) dx
        CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
        READ(str, *) dy
        CALL GET_COMMAND_ARGUMENT(Nshift +3, str)
        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(str), coords)
        ALLOCATE(X(SIZE(coords,2)), Y(SIZE(coords,2)))
        X=coords(1,:)
        Y=coords(2,:)
        Narg=COMMAND_ARGUMENT_COUNT()
        Nvr=1
        IF (Narg>Nshift+3) THEN
            CALL GET_COMMAND_ARGUMENT(Nshift +4, str)
            READ(str, *) x0
            CALL GET_COMMAND_ARGUMENT(Nshift +5, str)
            READ(str, *) y0
            X=X+x0
            Y=Y+y0
            IF (Narg>Nshift+5) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +6, str)
                READ(str, *) Nvr
                Nshift=Nshift+7
            ENDIF
        ENDIF
    ENDSUBROUTINE

ENDPROGRAM

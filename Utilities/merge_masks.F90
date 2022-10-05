PROGRAM MERGE_MASKS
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
    USE RADIAL_DATA_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RESPONSES_IO
    IMPLICIT NONE

    INTEGER, PARAMETER :: MASK_FROM_FILE=-1
    INTEGER, PARAMETER :: TRIVIAL_MASK=0
    INTEGER, PARAMETER :: VORONOI_MASK=1

    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_obs="--observations"
    CHARACTER(len=*), PARAMETER :: flag_file_masks="--masks"
    CHARACTER(len=*), PARAMETER :: flag_dist="--R"
    CHARACTER(len=*), PARAMETER :: flag_cond="--merge-sigma"

    TYPE INPUT_INIT_MODEL
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: mask1, mask2
        REAL(DP):: R2=-R_ONE
        REAL(DP), ALLOCATABLE :: coords(:,:)
        LOGICAL :: merge_sigma=.FALSE.
    ENDTYPE



    CHARACTER(len = 4096):: siga_nm, mask_nm
    TYPE(FSON_VALUE), POINTER  :: input_data
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER(HID_T) :: file_id
    INTEGER::N , Ix, Iy, Iz , M1
    INTEGER, ALLOCATABLE :: mask1(:,:,:)
    INTEGER, ALLOCATABLE :: mask2(:,:,:)
    INTEGER, ALLOCATABLE :: mask_out(:,:,:)
    REAL(DP) :: x, y, R2
    REAL(DP), ALLOCATABLE :: siga1(:,:,:)
    REAL(DP), ALLOCATABLE :: siga2(:,:,:)


    TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: anomaly
    TYPE(INPUT_INIT_MODEL) :: input
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Merge masks ", .FALSE., mpi%me)
    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL INIT_WORK_WITH_HDF5()
    CALL PARSE_ARGS(input )

    IF (ALLOCATED(input%model_file)) THEN
        CALL PARSE_JSON(input%model_file, mpi, input_data)
        ALLOCATE(anomaly)
        CALL GET_ANOMALY(input_data,  anomaly)
    ELSE
        CALL LOGGER_ERROR("The model parameters are absent in input")
        STOP
    ENDIF

    IF ( .NOT. input%merge_sigma) THEN
        ALLOCATE(mask1(anomaly%Nz, anomaly%Nx, anomaly%Ny))
        CALL LOAD_MASK(TRIM(input%mask1), mask1)
        M1=MAXVAL(mask1)+1
        ALLOCATE(mask2(anomaly%Nz, anomaly%Nx, anomaly%Ny))
        CALL LOAD_MASK(TRIM(input%mask2), mask2)
        ALLOCATE(mask_out(anomaly%Nz, anomaly%Nx, anomaly%Ny))
        DO Iy=1, anomaly%Ny
            y=(Iy-0.5_DP)*anomaly%dy-anomaly%Y_origin
            DO Ix=1, anomaly%Nx
                x=(Ix-0.5_DP)*anomaly%dx-anomaly%X_origin
                R2=MINVAL(&
                    (x-input%coords(1,:))**2 &
                    + (y-input%coords(2,:))**2 &
                    )
                IF (R2<=input%R2) THEN
                    mask_out(:,Ix,Iy)=mask1(:, Ix, Iy)
                ELSE
                    mask_out(:, Ix, Iy)=mask2(:, Ix,Iy)+M1*((SIGN(1, mask2(:,Ix, Iy))+1)/2)
                ENDIF
            ENDDO
        ENDDO
        CALL FINALIZE_MASK_FIX(mask_out)
        CALL SAVE_MASK(TRIM(input%f_out), mask_out, mpi)
    ELSE
        ALLOCATE(siga1(anomaly%Nz, anomaly%Nx, anomaly%Ny))
        CALL LOAD_SIGA(TRIM(input%mask1), siga1)
        ALLOCATE(siga2(anomaly%Nz, anomaly%Nx, anomaly%Ny))
        CALL LOAD_SIGA(TRIM(input%mask2), siga2)
        DO Iy=1, anomaly%Ny
            y=(Iy-0.5_DP)*anomaly%dy-anomaly%Y_origin
            DO Ix=1, anomaly%Nx
                x=(Ix-0.5_DP)*anomaly%dx-anomaly%X_origin
                R2=MINVAL(&
                    (x-input%coords(1,:))**2 &
                    + (y-input%coords(2,:))**2 &
                    )
                IF (R2>input%R2) THEN
                    siga1(:, Ix, Iy)=siga2(:, Ix,Iy)
                ENDIF
            ENDDO
        ENDDO
        CALL SAVE_CONDUCTIVITY_DATA(TRIM(input%f_out), siga1, mpi)
    ENDIF

    CALL FINALIZE_WORK_WITH_HDF5()
   
   CALL LOGGER("DONE") 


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

    SUBROUTINE GET_ANOMALY(input_data,  anomaly)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: anomaly
        TYPE (BACKGROUND_TYPE ) :: bkg

        CALL LOAD_CART_BKG_AND_ANOMALY(input_data, mpi, bkg,  anomaly)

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

    SUBROUTINE GET_INPUT_FOR_VORONOI_MASK(Nshift, anomaly, X, Y, dx, dy, Nvr)
        INTEGER, INTENT(INOUT) :: Nshift
        TYPE(CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE, INTENT(IN) :: anomaly
        REAL(DP), ALLOCATABLE,  INTENT(OUT) ::X(:), Y(:)
        REAL(DP), INTENT(OUT) :: dx, dy
        INTEGER, INTENT(OUT) :: Nvr
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP) :: x0, y0
        CHARACTER(len=1024) ::str
        INTEGER :: Narg
        IF (ALLOCATED(anomaly)) THEN
            dx=anomaly%dx
            dy=anomaly%dy
            Nshift=Nshift+1
        ELSE
            CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
            READ(str, *) dx
            CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
            READ(str, *) dy
            Nshift=Nshift+3
        ENDIF
        CALL GET_COMMAND_ARGUMENT(Nshift , str)
        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(str), coords)
        ALLOCATE(X(SIZE(coords,2)), Y(SIZE(coords,2)))
        X=coords(1,:)
        Y=coords(2,:)
        Narg=COMMAND_ARGUMENT_COUNT()
        Nvr=1
        IF (ALLOCATED(anomaly)) THEN
            X=X+anomaly%X_origin
            Y=Y+anomaly%Y_origin
            IF (Narg>Nshift) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
                READ(str, *) Nvr
                Nshift=Nshift+2
            ENDIF
        ELSEIF (Narg>Nshift+1) THEN
            CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
            READ(str, *) x0
            CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
            READ(str, *) y0
            X=X+x0
            Y=Y+y0
            IF (Narg>Nshift+2) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +3, str)
                READ(str, *) Nvr
                Nshift=Nshift+4
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_INIT_MODEL), INTENT(OUT) :: input
        REAL(DP), ALLOCATABLE :: coords(:,:)
        INTEGER :: I, J, N, Ns
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        I=1
            DO WHILE( I<=N)
                CALL GET_COMMAND_ARGUMENT(I, arg)
                SELECTCASE (TRIM(arg))
                CASE(flag_model)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%model_file)
                    input%model_file=TRIM(arg)
                CASE(flag_output)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
                    input%f_out=TRIM(arg)
                CASE(flag_file_masks)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%mask1)
                    input%mask1=TRIM(arg)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%mask2)
                    input%mask2=TRIM(arg)
                CASE(flag_obs)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(arg), input%coords)
                CASE(flag_dist)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%R2
                    input%R2=input%R2**2
                CASE(flag_cond)
                    input%merge_sigma=.TRUE.
                CASE DEFAULT
                    PRINT*, "The unknown flag: "//TRIM(arg)//" will be ignored"
                ENDSELECT
                I=I+1
        ENDDO

        IF (.NOT. ALLOCATED(input%f_out)) THEN
            CALL LOGGER_ERROR("There output file is unknown")
            STOP 2
        ENDIF
    ENDSUBROUTINE





   
ENDPROGRAM

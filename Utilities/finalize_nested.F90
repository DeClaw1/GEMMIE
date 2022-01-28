PROGRAM FINALIZE_NESTED
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE HDF5_IO
    USE CTL_TYPES_MODULE
    USE PROJECTIONS_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE RECIEVERS_UTILS_MODULE
    USE LOAD_INPUT_MODULE
    USE PROCESS_JSON
    IMPLICIT NONE

    TYPE FIELDS_AT_OBS_TYPE_TREE
        COMPLEX(DP), ALLOCATABLE :: E(:,:), H(:,:)
        REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
        TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER :: nested=>NULL()
    ENDTYPE

    TYPE (RUN_INPUT) :: run_data
    TYPE (FIELDS_AT_OBS_TYPE_TREE), POINTER :: fields=>NULL()
    CHARACTER(len=1024) :: input_json
    COMPLEX(DP), ALLOCATABLE :: E(:,:), H(:,:)
    REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
    REAL(DP) :: x_tmp, y_tmp
    COMPLEX(DP) :: E0(3), H0(3)
    TYPE(MPI_STATE_TYPE):: mpi
    CHARACTER(len=128) ::arg, arg2
    INTEGER :: N, I, I_n
    LOGICAL :: success
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Final step for nested approach ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        CALL LOGGER("Arguments are missing")
        CALL FINALIZE_GEMMIE()
        STOP
    ENDIF

    CALL GET_COMMAND_ARGUMENT(1, arg)
    CALL INIT_WORK_WITH_HDF5()

    ALLOCATE(CHARACTER (len=LEN_TRIM(arg))::run_data%input_file)
    run_data%input_file=TRIM(arg)
    CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
    CALL LOAD_RUN_INPUT(run_data, mpi, success)

    CALL GET_COMMAND_ARGUMENT(2, arg)
    READ(arg, *) x_tmp
    CALL GET_COMMAND_ARGUMENT(3, arg)
    READ(arg, *) y_tmp

    CALL GET_COMMAND_ARGUMENT(4, arg)

    READ(arg, *) I_n
    !CALL PRINT_FNAMES(run_data, mpi)
    DO I=1, SIZE(run_data%Sources)
        CALL LOAD_FIELDS_REC(run_data, I, I_n,  mpi, fields)
        CALL CALCULATE_FIELDS_REC_CART(x_tmp, y_tmp, R_ZERO,  fields, E0, H0)
        PRINT*, "E=", E0(1:2)
    ENDDO


  !  CALL LOAD_FIELDS(TRIM(arg), .FALSE., 'an', '',  mpi,&
  !      E, H, X, Y, Z)


 !   PRINT*, MINVAL(X), MINVAL(Y), MAXVAL(X), MAXVAL(Y)
 !   CALL GET_FIELD_AT_SITE_CART_ARRAY(x_tmp, y_tmp, R_ZERO, X, Y, Z, E, H, E0, H0)
 !   PRINT*, E0
 !   CALL GET_FIELD_AT_SITE_CART_ARRAY(R_ZERO, R_ZERO, R_ZERO, X, Y, Z, E, H, E0, H0)
 !   PRINT*, E0    
!    PRINT*, H0<
    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("MAALI")

    CONTAINS
   
        RECURSIVE SUBROUTINE PRINT_FNAMES(run_data_prev, mpi)
            TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE(RUN_INPUT)  :: run_data
            INTEGER :: I_n, Ns

            Ns=SIZE(run_data_prev%Sources)
            DO I=1, Ns 
                PRINT*, I,GET_OUTPUT_NAME_HDF5(run_data_prev, I)
            ENDDO
            IF ( ALLOCATED(run_data_prev%NIE_DATA)) THEN
                DO I_n=1, SIZE(run_data_prev%NIE_DATA)
                    CALL READ_RUN_DATA_FROM_JSON(&
                        run_data_prev%NIE_DATA(I_n)%NIE_input_file,&
                        run_data, mpi, .TRUE., run_data_prev%solver%OUTPUT_DIR)
                    PRINT*, "Nested:", I_n
                    CALL PRINT_FNAMES(run_data, mpi)
                ENDDO
            ENDIF
        ENDSUBROUTINE 

        RECURSIVE SUBROUTINE LOAD_FIELDS_REC(run_data_prev, I, I_n,  mpi, fields)
            TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
            INTEGER, INTENT(IN) :: I, I_n
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER, INTENT(INOUT)::fields
            TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER ::p_next
            TYPE(RUN_INPUT)  :: run_data
            CHARACTER(len=20):: nm
            ALLOCATE(fields)
            IF ( ALLOCATED(run_data_prev%NIE_DATA) .AND. I_n>0 ) THEN
                WRITE(nm, "(A, I4.4)") "_nested_", I_n
                nm=ADJUSTL(nm)
                CALL READ_RUN_DATA_FROM_JSON(&
                    run_data_prev%NIE_DATA(I_n)%NIE_input_file,&
                    run_data, mpi, .TRUE., run_data_prev%solver%OUTPUT_DIR)

                    CALL LOAD_FIELDS_REC(run_data, I, I_n, mpi, fields%nested)
                    
                    CALL LOAD_FIELDS(GET_OUTPUT_NAME_HDF5(run_data_prev, I), &
                        run_data_prev%solver%SPHERICAL, &
                        'a', TRIM(nm), mpi, &
                        fields%E, fields%H,&
                        fields%X, fields%Y, fields%Z)
        
            ELSE
                CALL LOAD_FIELDS(GET_OUTPUT_NAME_HDF5(run_data_prev, I), &
                    run_data_prev%solver%SPHERICAL, &
                    'an', '', mpi, &
                    fields%E, fields%H,&
                    fields%X, fields%Y, fields%Z)
                fields%nested=>NULL()
            ENDIF
        ENDSUBROUTINE


        RECURSIVE SUBROUTINE CALCULATE_FIELDS_REC_CART(x, y, z,  fields, E, H)
            REAL(DP), INTENT(IN) :: x, y, z
            TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER, INTENT(IN)::fields
            COMPLEX(DP), INTENT(OUT) :: E(:), H(:)
            COMPLEX(DP) :: E_tmp(3), H_tmp(3)
            IF (.NOT. ASSOCIATED (fields)) THEN
                E=C_ZERO
                H=C_ZERO
                RETURN
            ENDIF

            CALL GET_FIELD_AT_SITE_CART_ARRAY(&
                x, y, z, fields%X, fields%Y, fields%Z, fields%E, fields%H, E_tmp, H_tmp)
            CALL CALCULATE_FIELDS_REC_CART(x, y, z,  fields%nested, E, H)
            E=E+E_tmp 
            H=H+H_tmp 
        ENDSUBROUTINE 
ENDPROGRAM

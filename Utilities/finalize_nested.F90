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

    TYPE F_TREE_PTR
        TYPE(FIELDS_AT_OBS_TYPE_TREE2), POINTER :: p=>NULL()
    ENDTYPE

    TYPE FIELDS_AT_OBS_TYPE_TREE2
        COMPLEX(DP), ALLOCATABLE :: E(:,:), H(:,:)
        REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
        TYPE(F_TREE_PTR), ALLOCATABLE :: nested(:)
        !TYPE(F_TREE_PTR), POINTER :: nested(:)=>NULL()
    ENDTYPE

    TYPE FIELDS_AT_OBS_DATA
        COMPLEX(DP), ALLOCATABLE :: E(:,:), H(:,:)
        REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
    ENDTYPE

    TYPE FIELDS_AT_OBS_TYPE_LIST
        TYPE(FIELDS_AT_OBS_DATA) :: F
        TYPE(FIELDS_AT_OBS_TYPE_LIST), POINTER :: prev=>NULL()
    ENDTYPE

    TYPE (RUN_INPUT) :: run_data
    TYPE (FIELDS_AT_OBS_TYPE_TREE), POINTER :: fields=>NULL()
    TYPE (FIELDS_AT_OBS_TYPE_LIST), POINTER :: fields_lst=>NULL()
    CHARACTER(len=1024) :: input_json
    COMPLEX(DP), ALLOCATABLE :: E(:,:), H(:,:)
    REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
    REAL(DP) :: x_tmp, y_tmp
    COMPLEX(DP) :: E0(3), H0(3)
    TYPE(MPI_STATE_TYPE):: mpi
    CHARACTER(len=128) ::arg, arg2
    INTEGER :: N, I, I_n, J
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





!    CALL GET_COMMAND_ARGUMENT(2, arg)
!    READ(arg, *) x_tmp
!    CALL GET_COMMAND_ARGUMENT(3, arg)
!    READ(arg, *) y_tmp

 !   CALL GET_COMMAND_ARGUMENT(4, arg)

 !   READ(arg, *) I_n
    !CALL PRINT_FNAMES(run_data, mpi)
    DO I=1, SIZE(run_data%Sources)
        CALL LOAD_FIELDS_REC2(run_data, I,  mpi,  fields_lst)

 !       CALL LOAD_FIELDS_REC(run_data, I, I_n,  mpi, fields)
 !       CALL GET_NESTED_OBS_COORDS(fields, X, Y, Z)
 !       ALLOCATE(E(3, SIZE(X)), H(3, SIZE(X)))
 !       DO J=1, SIZE(X)
  !          CALL CALCULATE_FIELDS_REC_CART(X(J), Y(J), Z(J),  fields, E(:,J), H(:,J))
  !      ENDDO
!        CALL STORE_PROCESSED_EM_FIELDS_HDF5(run_data, I, I_n, E, H, suff )
    ENDDO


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

         SUBROUTINE GET_NESTED_OBS_COORDS(fields, X, Y, Z)
            TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER, INTENT(IN)::fields
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: X(:), Y(:), Z(:)
            TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER:: pf
            IF (ALLOCATED(X)) DEALLOCATE(X)
            IF (ALLOCATED(Y)) DEALLOCATE(Y)
            IF (ALLOCATED(Z)) DEALLOCATE(Z)
            pf=>fields
            DO WHILE (ASSOCIATED(pf%nested)) 
                pf=>pf%nested
            ENDDO
            ALLOCATE(X(SIZE(pf%X)))
            X=pf%X
            ALLOCATE(Y(SIZE(pf%Y)))
            Y=pf%Y
            ALLOCATE(Z(SIZE(pf%Z)))
            Z=pf%Z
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

        
        RECURSIVE SUBROUTINE DEALLOCATE_FIELDS(fields)
            TYPE(FIELDS_AT_OBS_TYPE_TREE), POINTER, INTENT(INOUT)::fields
            IF (.NOT. ASSOCIATED (fields)) RETURN
            CALL DEALLOCATE_FIELDS(fields%nested)
            DEALLOCATE(fields%E)
            DEALLOCATE(fields%H)
            DEALLOCATE(fields%X)
            DEALLOCATE(fields%Y)
            DEALLOCATE(fields%Z)
            fields=>NULL()
        ENDSUBROUTINE



        RECURSIVE SUBROUTINE LOAD_FIELDS_REC2(run_data_prev, I,  mpi, prev_fields)
            TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
            INTEGER, INTENT(IN) :: I
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE(FIELDS_AT_OBS_TYPE_LIST), POINTER, INTENT(INOUT)::prev_fields
            TYPE(RUN_INPUT)  :: run_data
            TYPE(FIELDS_AT_OBS_DATA) :: fields
            TYPE(FIELDS_AT_OBS_TYPE_LIST), POINTER :: cur_fields
            CHARACTER(len=20):: nm
            INTEGER :: I_n
            IF ( ALLOCATED(run_data_prev%NIE_DATA)  ) THEN
                ALLOCATE(cur_fields)
                cur_fields%prev=>prev_fields

                DO I_n=1, SIZE(run_data_prev%NIE_DATA)

                    CALL CLEAN_RUN_DATA(run_data)
                    CALL READ_RUN_DATA_FROM_JSON(&
                        run_data_prev%NIE_DATA(I_n)%NIE_input_file,&
                        run_data, mpi, .TRUE., run_data_prev%solver%OUTPUT_DIR)

                    WRITE(nm, "(A, I4.4)") "_nested_", I_n
                    nm=ADJUSTL(nm)

                    CALL LOAD_FIELDS(GET_OUTPUT_NAME_HDF5(run_data_prev, I), &
                        run_data_prev%solver%SPHERICAL, &
                        'a', TRIM(nm), mpi, &
                        cur_fields%F%E, cur_fields%F%H,&
                        cur_fields%F%X, cur_fields%F%Y, cur_fields%F%Z)


                    CALL LOAD_FIELDS_REC2(run_data, I, mpi, cur_fields )

                ENDDO
                DEALLOCATE(cur_fields)
            ELSE
                CALL LOAD_FIELDS(GET_OUTPUT_NAME_HDF5(run_data_prev, I), &
                    run_data_prev%solver%SPHERICAL, &
                    'an', '', mpi, &
                    fields%E, fields%H,&
                    fields%X, fields%Y, fields%Z)
                CALL CALCULATE_ALL_FIELDS_REC(prev_fields, fields)
                CALL STORE_PROCESSED_EM_FIELDS_HDF5(run_data_prev, I, mpi, fields%E, fields%H ,'')
            ENDIF
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE CALCULATE_ALL_FIELDS_REC(coarse_fields, fields_out)
            TYPE(FIELDS_AT_OBS_TYPE_LIST), POINTER, INTENT(IN)::coarse_fields
            TYPE(FIELDS_AT_OBS_DATA), INTENT(INOUT) :: fields_out
            INTEGER :: I
            COMPLEX(DP) :: E0(3), H0(3)
            IF (.NOT. ASSOCIATED(coarse_fields)) RETURN
            DO I=1, SIZE(fields_out%X)
                CALL GET_FIELD_AT_SITE_CART_ARRAY(&
                    fields_out%X(I),&
                    fields_out%Y(I),&
                    fields_out%Z(I),&
                    coarse_fields%F%X, &
                    coarse_fields%F%Y, &
                    coarse_fields%F%Z, &
                    coarse_fields%F%E, coarse_fields%F%H, E0, H0)
                fields_out%E(:,I)=fields_out%E(:,I)+E0 
                fields_out%H(:,I)=fields_out%H(:,I)+H0 
            ENDDO
            CALL CALCULATE_ALL_FIELDS_REC(coarse_fields%prev, fields_out)
        ENDSUBROUTINE

ENDPROGRAM

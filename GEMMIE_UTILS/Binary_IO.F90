MODULE BINARY_IO_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MPI_UTILITIES_MODULE
    USE DISTRIBUTED_IO_MODULE

    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    USE CONTAINERS_MODULE
    IMPLICIT NONE
    PRIVATE


    INTERFACE GET_FULL_OUTPUT_NAME
        MODULE PROCEDURE GET_FULL_OUTPUT_NAME_NUM
        MODULE PROCEDURE GET_FULL_OUTPUT_NAME_AS_IS
    ENDINTERFACE


    PUBLIC :: STORE_NORMAL_FIELDS_FROM_CONTAINER
    PUBLIC :: STORE_CONTAINER
    PUBLIC :: STORE_E_SOL_DUMP_BIN
    PUBLIC :: STORE_E_BKG_DUMP_BIN
    PUBLIC :: STORE_NESTED_EM_FIELDS

    PUBLIC :: STORE_AN_EM_FIELDS
    PUBLIC :: STORE_NORMAL_EM_FIELDS
    PUBLIC :: STORE_ANOMALOUS_EM_FIELDS
    PUBLIC :: STORE_NESTED_E_RHS_FROM_CONTAINER
    PUBLIC :: ADD_NUMBER_TO_PREFIX
    PUBLIC :: GET_FULL_OUTPUT_NAME

CONTAINS


    SUBROUTINE STORE_NORMAL_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_n, H_n, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP),  INTENT(IN) :: E_n(:,:,:), H_n(:,:,:)

        IF ( .NOT. run_data%STORE_TO_DISK) RETURN
        CALL STORE_AN_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_n, H_n, STORE_NORMAL_FIELD, fields)
    ENDSUBROUTINE

    SUBROUTINE STORE_ANOMALOUS_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_n, H_n, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP),  INTENT(IN) :: E_n(:,:,:), H_n(:,:,:)
        IF ( .NOT. run_data%STORE_TO_DISK) RETURN
        CALL STORE_AN_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_n, H_n, STORE_ANOMALOUS_FIELD, fields)
    ENDSUBROUTINE

    SUBROUTINE STORE_AN_EM_FIELDS(run_data, I, I_obs_r, mpi,  E, H, N_or_A, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) :: E(:,:,:), H(:,:,:)
        LOGICAL, INTENT(IN) :: N_or_A
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE :: E_tmp(:,:,:), H_tmp(:,:,:)

        CHARACTER(len=LEN(prefix_E_a)+5) :: str

        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        LOGICAL :: at_grid

        IF ( .NOT. run_data%STORE_TO_DISK) RETURN

        at_grid=.TRUE.

        IF (run_data%solver%SPHERICAL) THEN
            at_grid=.NOT. run_data%sph_recvs%site_wise
        ENDIF
        IF (at_grid) THEN
            ALLOCATE(E_tmp(SIZE(E,2), SIZE(E,1), SIZE(E,3)))
            ALLOCATE(H_tmp(SIZE(H,2), SIZE(H,1), SIZE(H,3)))
            E_tmp=RESHAPE(E, SHAPE(E_tmp), ORDER=[2,1,3])
            H_tmp=RESHAPE(H, SHAPE(H_tmp), ORDER=[2,1,3])
        ELSE
            ALLOCATE(E_tmp(SIZE(E, 1), SIZE(E, 2), SIZE(E, 3)))
            ALLOCATE(H_tmp(SIZE(H, 1), SIZE(H, 2), SIZE(H, 3)))
            E_tmp=E
            H_tmp=H
        ENDIF


        IF (  run_data%solver%IO_format==GEMMIE_BIN_FORMAT) THEN
            IF (run_data%solver%out_prms%SAVE_EM_FIELDS ) THEN
                
                IF ( N_or_A .EQV. STORE_ANOMALOUS_FIELD) THEN
                    str=ADD_NUMBER_TO_PREFIX(prefix_E_a, I_obs_r)
                ELSE
                    str=ADD_NUMBER_TO_PREFIX(prefix_E_n, I_obs_r)
                ENDIF
                CALL DUMP_ARRAY(E_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                IF (IERROR/=0) THEN
                    CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
                IF ( N_or_A .EQV. STORE_ANOMALOUS_FIELD) THEN
                    str=ADD_NUMBER_TO_PREFIX(prefix_H_a, I_obs_r)
                ELSE
                    str=ADD_NUMBER_TO_PREFIX(prefix_H_n, I_obs_r)
                ENDIF

                CALL DUMP_ARRAY(H_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                IF (IERROR/=0) THEN
                    CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF

            ENDIF
        ENDIF

        IF ( N_or_A .EQV. STORE_ANOMALOUS_FIELD) THEN
            IF (ALLOCATED(fields)) THEN
                CALL ADD_TO(fields(I)%E_a(:, :, I_obs_r, :), E_tmp)
                CALL ADD_TO(fields(I)%H_a(:, :, I_obs_r, :), H_tmp)
            ENDIF
        ELSE
            IF (ALLOCATED(fields)) THEN
                CALL ADD_TO(fields(I)%E_n(:, :, I_obs_r, :), E_tmp)
                CALL ADD_TO(fields(I)%H_n(:, :, I_obs_r, :), H_tmp)
            ENDIF
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE STORE_NESTED_EM_FIELDS(run_data, I, I_obs_r, mpi,  E, H,  fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(COMPLEX_ARRAY_3), INTENT(IN) :: E(:), H(:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), DIMENSION(SIZE(E(1)%A,2), SIZE(E(1)%A,1), SIZE(E(1)%A,3)) :: E_tmp, H_tmp

        CHARACTER(len=LEN(prefix_E_a)+17) :: str

        INTEGER :: I_nested
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF ( .NOT. run_data%STORE_TO_DISK) RETURN

        DO I_nested=1, SIZE(run_data%NIE_DATA)

            E_tmp=RESHAPE(E(I_nested)%A, SHAPE(E_tmp), ORDER=[2,1,3])
            H_tmp=RESHAPE(H(I_nested)%A, SHAPE(H_tmp), ORDER=[2,1,3])

            IF (  run_data%solver%IO_format==GEMMIE_BIN_FORMAT) THEN
                IF (run_data%solver%out_prms%SAVE_EM_FIELDS ) THEN

                    str=ADD_NUMBER_TO_PREFIX2(prefix_E_a, I_obs_r, I_nested)
                    CALL DUMP_ARRAY(E_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                    IF (IERROR/=0) THEN
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                    str=ADD_NUMBER_TO_PREFIX2(prefix_H_a, I_obs_r, I_nested)

                    CALL DUMP_ARRAY(H_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                    IF (IERROR/=0) THEN
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF

                ENDIF
            ENDIF

            fields(I)%nested(I_nested)%E_a_out(:, :, I_obs_r, :)=E_tmp
            fields(I)%nested(I_nested)%H_a_out(:, :, I_obs_r, :)=H_tmp
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE STORE_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CALL STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_E_BKG_DUMP_BIN(run_data, I, mpi, fields)
        CALL STORE_E_SOL_DUMP_BIN(run_data, I, mpi, fields)
        CALL STORE_ANOMALOUS_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
    ENDSUBROUTINE

    SUBROUTINE STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        INTEGER :: N_obs_r, J_obs
        CHARACTER(len=LEN(prefix_E_n)+5) :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%out_prms%SAVE_EM_FIELDS) THEN
            IF (ALLOCATED(fields%E_n) .AND. run_data%solver%out_prms%SAVE_E_FIELDS) THEN
                N_obs_r=SIZE(fields%E_n,3)
                DO J_obs=1, N_obs_r

                    str=ADD_NUMBER_TO_PREFIX(prefix_E_n, J_obs)
                    CALL DUMP_ARRAY(fields%E_n(:,:,J_obs,:), mpi, &
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving E_n")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF

            IF (ALLOCATED(fields%H_n).AND. run_data%solver%out_prms%SAVE_H_FIELDS) THEN
                N_obs_r=SIZE(fields%H_n,3)
                DO J_obs=1, N_obs_r
                    str=ADD_NUMBER_TO_PREFIX(prefix_H_n, J_obs)
                    CALL DUMP_ARRAY(fields%H_n(:,:, J_obs,:), mpi,&
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving H_n")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_ANOMALOUS_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        INTEGER :: N_obs_r, J_obs
        CHARACTER(len=LEN(prefix_E_a)+5) :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (run_data%solver%out_prms%SAVE_EM_FIELDS) THEN
            IF (ALLOCATED(fields%E_a).AND. run_data%solver%out_prms%SAVE_E_FIELDS) THEN
                N_obs_r=SIZE(fields%E_a,3)
                DO J_obs=1, N_obs_r
                    str=ADD_NUMBER_TO_PREFIX(prefix_E_a, J_obs)
                    CALL DUMP_ARRAY(fields%E_n(:,:,J_obs,:), mpi,&
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 

                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving E_a")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF

            IF (ALLOCATED(fields%H_a).AND. run_data%solver%out_prms%SAVE_H_FIELDS) THEN
                N_obs_r=SIZE(fields%H_a,3)
                DO J_obs=1, N_obs_r
                    str=ADD_NUMBER_TO_PREFIX(prefix_H_a, J_obs)
                    CALL DUMP_ARRAY(fields%H_n(:,:, J_obs,:), mpi,&
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 

                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving H_a")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_E_BKG_DUMP_BIN(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (.NOT. run_data%STORE_TO_DISK) RETURN
        IF (run_data%solver%out_prms%SAVE_SOLUTION) THEN
            IF (ALLOCATED(fields%E_bkg_sph) .OR. &
                ALLOCATED(fields%E_bkg_cart)  ) THEN
                str=GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_bkg)
                IF (run_data%solver%SPHERICAL) THEN
                    CALL DUMP_ARRAY(fields%E_bkg_sph, mpi, str, IERROR, &
                        ERR_MSG)
                ELSE
                    CALL DUMP_ARRAY(fields%E_bkg_cart, mpi, str, IERROR,&
                        ERR_MSG)
                ENDIF
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_bkg_sph field to  "&
                        //str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_E_SOL_DUMP_BIN(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (.NOT. run_data%STORE_TO_DISK) RETURN
        IF (run_data%solver%out_prms%SAVE_SOLUTION) THEN
            IF (ALLOCATED(fields%E_sol_sph) .OR.&
                ALLOCATED(fields%E_sol_cart)) THEN
                str=GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_sol)

                IF (run_data%solver%SPHERICAL) THEN
                    CALL DUMP_ARRAY(fields%E_sol_sph, mpi, str, IERROR,&
                        ERR_MSG)
                ELSE
                    CALL DUMP_ARRAY(fields%E_sol_cart, mpi, str, IERROR,&
                        ERR_MSG)
                ENDIF

                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_sol_sph field to  "&
                        //str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_NESTED_E_RHS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        INTEGER :: I_nested
        CHARACTER(len=LEN(prefix_J_loc_NIE)+5) :: str_J_loc
        CHARACTER(len=LEN(prefix_E_rhs_NIE)+5) :: str_rhs_NIE
        IF (.NOT. ALLOCATED(run_data%NIE_DATA)) RETURN
        IF ( .NOT. run_data%solver%out_prms%SAVE_SOLUTION) RETURN
        IF (ALLOCATED(fields%E_sol_sph)) THEN
            DO I_nested=1, SIZE(fields%nested)
                str_J_loc=ADD_NUMBER_TO_PREFIX(prefix_J_loc_NIE,  I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_J_loc)
                CALL DUMP_ARRAY(fields%nested(I_nested)%J_loc_sph,&
                    mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested J_loc_sph &
                        &currents to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF

                str_rhs_NIE=ADD_NUMBER_TO_PREFIX(prefix_E_rhs_NIE, &
                    &  I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_rhs_NIE)
                CALL DUMP_ARRAY(fields%nested(I_nested)%E_rhs_sph, mpi,&
                    & str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested E_rhs_sph &
                        & field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDDO
        ELSEIF(ALLOCATED(fields%E_sol_cart)) THEN
            DO I_nested=1, SIZE(fields%nested)
                str_J_loc=ADD_NUMBER_TO_PREFIX(prefix_J_loc_NIE, &
                    & I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_J_loc)
                CALL DUMP_ARRAY(fields%nested(I_nested)%J_loc_cart, mpi,&
                    & str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested J_loc_sph&
                        & currents to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF

                str_rhs_NIE=ADD_NUMBER_TO_PREFIX(prefix_E_rhs_NIE,&
                    I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_rhs_NIE)
                CALL DUMP_ARRAY(fields%nested(I_nested)%E_rhs_cart, mpi,&
                    & str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested E_rhs_sph&
                        & field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDDO

        ENDIF
    ENDSUBROUTINE


    FUNCTION ADD_NUMBER_TO_PREFIX(prefix, I) RESULT(RES)
        CHARACTER(len=*), INTENT(IN) :: prefix
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=LEN(prefix)+5) :: RES
        INTEGER :: J       

        WRITE(RES, "(A, I4.4, A)") prefix, I, "_"
    ENDFUNCTION

    FUNCTION ADD_NUMBER_TO_PREFIX2(prefix, I, K) RESULT(RES)
        CHARACTER(len=*), INTENT(IN) :: prefix
        INTEGER, INTENT(IN) :: I, K
        CHARACTER(len=LEN(prefix)+17) :: RES
        INTEGER :: J       

        WRITE(RES, "(A, I4.4, A, I4.4, A)") prefix, I, "_nested_", K, "_"
    ENDFUNCTION

    FUNCTION GET_FULL_OUTPUT_NAME_NUM(run_data, I, fn) RESULT(RES)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=*), INTENT(IN)::fn
        CHARACTER( len=LEN_TRIM(fn)+&
            LEN(run_data%solver%OUTPUT_DIR)+&
            LEN(run_data%Sources(I)%output_suffix)+5) :: RES
        IF (run_data%solver%OUTPUT_DIR=="") THEN
            RES=trim(fn)//run_data%Sources(I)%output_suffix//".bin"
        ELSE
            RES=run_data%solver%OUTPUT_DIR//"/"//trim(fn)//&
                run_data%Sources(I)%output_suffix//".bin"
        ENDIF
    ENDFUNCTION

    FUNCTION GET_FULL_OUTPUT_NAME_AS_IS(run_data, I) RESULT(RES)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        CHARACTER( len=&
            LEN(run_data%solver%OUTPUT_DIR)+&
            LEN(run_data%Sources(I)%output_suffix)+5) :: RES
        IF (run_data%solver%OUTPUT_DIR=="") THEN
            RES=run_data%Sources(I)%output_suffix//".bin"
        ELSE
            RES=run_data%solver%OUTPUT_DIR//"/"//&
                run_data%Sources(I)%output_suffix//".bin"
        ENDIF
    ENDFUNCTION

ENDMODULE

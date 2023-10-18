MODULE CONTAINERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MPI_UTILITIES_MODULE
    USE DISTRIBUTED_IO_MODULE

    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE


    TYPE :: NESTED_FIELDS_DATA
        COMPLEX(DP), ALLOCATABLE :: J_loc_sph( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_rhs_sph( :, :, :, :)
!-----------------------------------------------
        COMPLEX(DP), ALLOCATABLE :: J_loc_cart( :, :, :, :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_rhs_cart( :, :, :, :, :, :, :)
!----------------------------------------------
        COMPLEX(DP), ALLOCATABLE :: E_a_out(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: H_a_out(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: sig_b(:)
    ENDTYPE

    TYPE :: FIELDS_CONTAINER
        LOGICAL :: SPHERICAL=.TRUE.
        COMPLEX(DP), ALLOCATABLE :: E_sol_sph( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_guess_sph( :, :, :, :)
        TYPE(COMPLEX_ARRAY_4), ALLOCATABLE :: E_guess_sph_arr(:)

        COMPLEX(DP), ALLOCATABLE :: E_bkg_sph( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_bkg_add_sph( :, :, :, :)
!-----------------------------------------------
        COMPLEX(DP), ALLOCATABLE :: E_sol_cart( :, :, :, :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_guess_cart( :, :, :, :, :, :, :)
        TYPE(COMPLEX_ARRAY_7), ALLOCATABLE :: E_guess_cart_arr(:)
        COMPLEX(DP), ALLOCATABLE :: E_bkg_cart( :, :, :, :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_bkg_add_cart( :, :, :, :,: ,:, :)
!----------------------------------------------
        COMPLEX(DP), ALLOCATABLE :: E_n(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_a(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: H_n(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: H_a(:, :, :, :)
        TYPE(NESTED_FIELDS_DATA), ALLOCATABLE :: nested(:)
    ENDTYPE


    TYPE :: TMP_EM_FIELDS_SPH
        TYPE(COMPLEX_ARRAY_3), ALLOCATABLE :: E_a(:), H_a(:)
        TYPE(COMPLEX_ARRAY_3), ALLOCATABLE :: E_a_nested(:,:), H_a_nested(:,:)
    ENDTYPE


    TYPE :: FIELDS_TREE
        TYPE (FIELDS_CONTAINER), ALLOCATABLE :: fields(:)
        TYPE (FIELDS_TREE), POINTER :: Nested_Fields(:)=>NULL() !For the sake of some compilers
    ENDTYPE

    TYPE :: CURRENTS_CONTAINER
        COMPLEX(DP), ALLOCATABLE :: J_ext_sph(:, :, :, :)
!-----------------------------------------------
        COMPLEX(DP), ALLOCATABLE :: J_ext_cart(:, :, :, :, :, :, :)
!----------------------------------------------
        CLASS(*), ALLOCATABLE :: J_by_eq
    ENDTYPE

    TYPE POINTER_TO_OPERATOR
        CLASS(*), POINTER :: p=>NULL()
    ENDTYPE

    TYPE :: OPERATORS_CONTAINER
        LOGICAL :: store_single=.FALSE.
        TYPE (POINTER_TO_OPERATOR), ALLOCATABLE :: A2A_OP(:)
        TYPE (POINTER_TO_OPERATOR), ALLOCATABLE :: A2O_OP(:,:)
        TYPE (POINTER_TO_OPERATOR), ALLOCATABLE :: S2O_OP(:,:)
        TYPE (POINTER_TO_OPERATOR), ALLOCATABLE :: S2A_OP(:)
    ENDTYPE

    TYPE :: OPERATORS_TREE
        TYPE (OPERATORS_CONTAINER) :: Cached_OP
        TYPE (OPERATORS_TREE), POINTER :: Nested_OPs(:)=>NULL() !For the sake of some compilers
    ENDTYPE

    INTERFACE GET_FULL_OUTPUT_NAME
        MODULE PROCEDURE GET_FULL_OUTPUT_NAME_NUM
        MODULE PROCEDURE GET_FULL_OUTPUT_NAME_AS_IS
    ENDINTERFACE


    LOGICAL, PUBLIC, PARAMETER :: STORE_ANOMALOUS_FIELD=APPLY_TO_FIELD
    LOGICAL, PUBLIC, PARAMETER :: STORE_NORMAL_FIELD=APPLY_TO_CURRENT

    PUBLIC :: FIELDS_CONTAINER, FIELDS_TREE
    PUBLIC :: OPERATORS_CONTAINER, OPERATORS_TREE
    PUBLIC :: CURRENTS_CONTAINER

    PUBLIC :: TMP_EM_FIELDS_SPH

    PUBLIC :: STORE_NORMAL_FIELDS_FROM_CONTAINER
    PUBLIC :: STORE_CONTAINER
    PUBLIC :: STORE_E_BKG_FROM_CONTAINER
    PUBLIC :: STORE_E_SOL_FROM_CONTAINER
    PUBLIC :: ALLOCATE_AN_FIELDS_IN_CONTAINER
    PUBLIC :: ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER, STORE_NESTED_EM_FIELDS

    PUBLIC :: STORE_AN_EM_FIELDS
    PUBLIC :: STORE_NORMAL_EM_FIELDS
    PUBLIC :: STORE_ANOMALOUS_EM_FIELDS
    PUBLIC :: STORE_NESTED_E_RHS_FROM_CONTAINER
    PUBLIC :: ADD_NUMBER_TO_PREFIX
    PUBLIC :: GET_FULL_OUTPUT_NAME
    PUBLIC :: GET_FIELDS_LOCAL_DIMENSIONS
    PUBLIC :: DEALLOCATE_FIELDS_BY_OP_HASH
    PUBLIC :: DEALLOCATE_CURRENTS_BY_OP_HASH

CONTAINS

    SUBROUTINE ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I, N_or_A, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        LOGICAL, INTENT(IN) :: N_or_A
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: F_E_BNDS(4,2), F_H_BNDS(4,2)

        IF (ALLOCATED(fields)) THEN
            CALL GET_BNDS_FOR_AN_FIELDS(run_data, I, F_E_BNDS, F_H_BNDS)

            IF (N_or_A .EQV. STORE_NORMAL_FIELD) THEN
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%E_n, F_E_BNDS)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%H_n, F_H_BNDS)
            ELSE
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%E_a, F_E_BNDS)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%H_a, F_H_BNDS)
            ENDIF

        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER(run_data, I, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: N_theta_obs, Nphi_loc(2)
        INTEGER :: F_E_BNDS(4,2), F_H_BNDS(4,2)
        INTEGER :: N_nested, I_nested

        IF (.NOT. (ALLOCATED(run_data%NIE_DATA))) RETURN

        N_nested=SIZE(run_data%NIE_DATA)

        IF (ALLOCATED(fields)) THEN
            
            CALL GET_BNDS_FOR_AN_FIELDS(run_data, I, F_E_BNDS, F_H_BNDS)

            DO I_nested=1, N_nested
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%nested(I_nested)%E_a_out, F_E_BNDS)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%nested(I_nested)%H_a_out, F_H_BNDS)
            ENDDO

        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_BNDS_FOR_AN_FIELDS(run_data, I, F_E_BNDS, F_H_BNDS)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        INTEGER, INTENT(OUT) :: F_E_BNDS(4,2), F_H_BNDS(4,2)
        INTEGER :: N_theta_obs, Nphi_loc(2)
        INTEGER :: Nd, Nx, Ny(2)

        IF (run_data%solver%SPHERICAL) THEN
            CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)
            F_E_BNDS(:,1)=[E_THETA, 1, 1, Nphi_loc(1)]
            F_E_BNDS(:,2)=[E_R, N_theta_obs, SIZE(run_data%sph_recvs%r), Nphi_loc(2)]

            F_H_BNDS(:,1)=[H_THETA, 1, 1, Nphi_loc(1)]
            F_H_BNDS(:,2)=[H_R, N_theta_obs, SIZE(run_data%sph_recvs%r), Nphi_loc(2)]
        ELSE
            CALL GET_FIELDS_LOCAL_DIMENSIONS_CART(run_data, I, Nd, Nx, Ny)

            F_E_BNDS(:,1)=[1, E_X, 1, Ny(1)]
            F_E_BNDS(:,2)=[Nd, E_Z, Nx, Ny(2)]

            F_H_BNDS(:,1)=[1, H_X, 1, Ny(1)]
            F_H_BNDS(:,2)=[Nd, H_Z, Nx, Ny(2)]
        ENDIF
    ENDSUBROUTINE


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
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CALL STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_E_BKG_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_E_SOL_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_ANOMALOUS_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
    ENDSUBROUTINE

    SUBROUTINE STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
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
        TYPE(MPI_STATE_TYPE) :: mpi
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

    SUBROUTINE STORE_E_BKG_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (.NOT. run_data%STORE_TO_DISK) RETURN
        IF (run_data%solver%out_prms%SAVE_SOLUTION) THEN
            IF (ALLOCATED(fields%E_bkg_sph) .OR. ALLOCATED(fields%E_bkg_cart)  ) THEN
                str=GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_bkg)
                IF (run_data%solver%SPHERICAL) THEN
                    CALL DUMP_ARRAY(fields%E_bkg_sph, mpi, str, IERROR, ERR_MSG)
                ELSE
                    CALL DUMP_ARRAY(fields%E_bkg_cart, mpi, str, IERROR, ERR_MSG)
                ENDIF
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_bkg_sph field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_E_SOL_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (.NOT. run_data%STORE_TO_DISK) RETURN
        IF (run_data%solver%out_prms%SAVE_SOLUTION) THEN
            IF (ALLOCATED(fields%E_sol_sph) .OR. ALLOCATED(fields%E_sol_cart)) THEN
                str=GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_sol)

                IF (run_data%solver%SPHERICAL) THEN
                    CALL DUMP_ARRAY(fields%E_sol_sph, mpi, str, IERROR, ERR_MSG)
                ELSE
                    CALL DUMP_ARRAY(fields%E_sol_cart, mpi, str, IERROR, ERR_MSG)
                ENDIF

                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_sol_sph field to  "//str//" :")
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
                CALL DUMP_ARRAY(fields%nested(I_nested)%J_loc_sph, mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested J_loc_sph currents to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF

                str_rhs_NIE=ADD_NUMBER_TO_PREFIX(prefix_E_rhs_NIE,  I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_rhs_NIE)
                CALL DUMP_ARRAY(fields%nested(I_nested)%E_rhs_sph, mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested E_rhs_sph field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDDO
        ELSEIF(ALLOCATED(fields%E_sol_cart)) THEN
            DO I_nested=1, SIZE(fields%nested)
                str_J_loc=ADD_NUMBER_TO_PREFIX(prefix_J_loc_NIE,  I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_J_loc)
                CALL DUMP_ARRAY(fields%nested(I_nested)%J_loc_cart, mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested J_loc_sph currents to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF

                str_rhs_NIE=ADD_NUMBER_TO_PREFIX(prefix_E_rhs_NIE,  I_nested)
                str=GET_FULL_OUTPUT_NAME(run_data, I, str_rhs_NIE)
                CALL DUMP_ARRAY(fields%nested(I_nested)%E_rhs_cart, mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving nested E_rhs_sph field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDDO

        ENDIF
    ENDSUBROUTINE


    SUBROUTINE DEALLOCATE_FIELDS_BY_OP_HASH(run_data, SRC_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: fields(:)
        INTEGER :: I
        IF (SRC_HASH<=0) RETURN
        DO I=1, SIZE(run_data%Sources)
            IF (SRC_HASH/=GET_OP_HASH(run_data,I)) CYCLE
            IF (ALLOCATED(fields(I)%E_bkg_sph)) DEALLOCATE(fields(I)%E_bkg_sph)
            IF (ALLOCATED(fields(I)%E_bkg_add_sph)) DEALLOCATE(fields(I)%E_bkg_add_sph)
            IF (ALLOCATED(fields(I)%E_bkg_cart)) DEALLOCATE(fields(I)%E_bkg_cart)
            IF (ALLOCATED(fields(I)%E_bkg_add_cart)) DEALLOCATE(fields(I)%E_bkg_add_cart)

            IF (.NOT. run_data%solver%USE_PREVIOUS_SOL_AS_GUESS) THEN
                IF (ALLOCATED(fields(I)%E_sol_sph)) DEALLOCATE(fields(I)%E_sol_sph)
                IF (ALLOCATED(fields(I)%E_sol_cart)) DEALLOCATE(fields(I)%E_sol_cart)
            ENDIF

            IF (ALLOCATED(fields(I)%E_guess_sph)) DEALLOCATE(fields(I)%E_guess_sph)
            IF (ALLOCATED(fields(I)%E_guess_sph_arr)) DEALLOCATE(fields(I)%E_guess_sph_arr)

            IF (ALLOCATED(fields(I)%E_guess_cart)) DEALLOCATE(fields(I)%E_guess_cart)
            IF (ALLOCATED(fields(I)%E_guess_cart_arr)) DEALLOCATE(fields(I)%E_guess_cart_arr)

            IF (ALLOCATED(fields(I)%E_n)) DEALLOCATE(fields(I)%E_n)
            IF (ALLOCATED(fields(I)%E_a)) DEALLOCATE(fields(I)%E_a)
            IF (ALLOCATED(fields(I)%H_n)) DEALLOCATE(fields(I)%H_n)
            IF (ALLOCATED(fields(I)%H_a)) DEALLOCATE(fields(I)%H_a)
            IF (ALLOCATED(fields(I)%nested)) DEALLOCATE(fields(I)%nested)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_CURRENTS_BY_OP_HASH(run_data, SRC_HASH, Currents)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(Currents_CONTAINER), INTENT(INOUT) :: Currents(:)
        INTEGER :: I
        IF (SRC_HASH<=0) RETURN
        DO I=1, SIZE(run_data%Sources)
            IF (SRC_HASH/=GET_OP_HASH(run_data,I)) CYCLE
            IF (ALLOCATED(Currents(I)%J_ext_sph)) DEALLOCATE(Currents(I)%J_ext_sph)
            IF (ALLOCATED(Currents(I)%J_ext_cart)) DEALLOCATE(Currents(I)%J_ext_cart)
            IF (ALLOCATED(Currents(I)%J_by_eq)) DEALLOCATE(Currents(I)%J_by_eq)
        ENDDO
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

    SUBROUTINE GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta, N_phi, site_wise)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        INTEGER, INTENT(OUT) :: N_theta, N_phi(2)
        LOGICAL, INTENT(OUT), OPTIONAL :: site_wise
        LOGICAL :: sw
        sw=.FALSE.
        IF (run_data%sph_recvs%thetas_by_source) THEN
            N_theta=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%Ntheta
            N_phi=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%Nphi_loc
        ELSE
            N_theta=SIZE(run_data%sph_recvs%thetas)
            IF (run_data%solver%PROBLEM/=PROBLEM_SPHERICAL_1D) THEN
                N_phi=run_data%SPH_Anomaly%Nphi_loc
            ELSEIF (run_data%sph_recvs%site_wise) THEN
               N_phi=1 
               sw=.TRUE.
            ELSEIF (ALLOCATED(run_data%Sources(I)%Currents_Data)) THEN
                N_phi=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%Nphi_loc
            ELSEIF (ALLOCATED(run_data%sph_recvs%phis)) THEN
                N_phi=run_data%sph_recvs%Nphi_loc
            ELSE
                CALL LOGGER_ERROR("There are no way to determine phi coordinate of recievers")
                CALL FINALIZE_GEMMIE()
                STOP 39
            ENDIF
        ENDIF
        IF (PRESENT(site_wise)) site_wise=sw
    ENDSUBROUTINE

    SUBROUTINE GET_FIELDS_LOCAL_DIMENSIONS_CART(run_data, I, Nd, Nx, Ny)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        INTEGER, INTENT(OUT) :: Nd, Nx, Ny(2)

        IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_1D) THEN
            Ny=run_data%CART_Anomaly%Ny_loc
            Nx=run_data%CART_Anomaly%Nx
        ELSEIF (ALLOCATED(run_data%Sources(I)%Currents_Data)) THEN
            Ny=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%Ny_loc
            Nx=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%Nx
        ELSE
            CALL LOGGER_ERROR("UNSUPPORTED IN"//__FILE__)
            CALL FINALIZE_GEMMIE()
            STOP 43
        ENDIF
        Nd=SIZE(run_data%Cart_recvs%depths)*SIZE(run_data%Cart_recvs%xshifts)
    ENDSUBROUTINE
ENDMODULE

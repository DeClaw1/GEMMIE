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
        TYPE (FIELDS_TREE), POINTER :: Nested_Fields(:)=>NULL()
        !For the sake of some compilers
    ENDTYPE

    TYPE :: CURRENTS_CONTAINER
        COMPLEX(DP), ALLOCATABLE :: J_ext_sph(:, :, :, :)
        !-----------------------------------------------
        COMPLEX(DP), ALLOCATABLE :: J_ext_cart(:, :, :, :, :, :, :)
        !----------------------------------------------
        LOGICAL :: is_J=.TRUE.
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


    LOGICAL, PUBLIC, PARAMETER :: STORE_ANOMALOUS_FIELD=APPLY_TO_FIELD
    LOGICAL, PUBLIC, PARAMETER :: STORE_NORMAL_FIELD=APPLY_TO_CURRENT

    PUBLIC :: FIELDS_CONTAINER, FIELDS_TREE
    PUBLIC :: OPERATORS_CONTAINER, OPERATORS_TREE
    PUBLIC :: CURRENTS_CONTAINER

    PUBLIC :: TMP_EM_FIELDS_SPH

    PUBLIC :: ALLOCATE_AN_FIELDS_IN_CONTAINER
    PUBLIC :: ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER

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

        IF ( ALLOCATED(run_data%CART_Anomaly)) THEN
            Ny=run_data%CART_Anomaly%Ny_loc
            Nx=run_data%CART_Anomaly%Nx
        ELSEIF (ALLOCATED(run_data%Sources(I)%Currents_Data)) THEN
            Ny=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%Ny_loc
            Nx=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%Nx
        ELSE
            CALL LOGGER_ERROR("UNSUPPORTED IN "//__FILE__)
            CALL FINALIZE_GEMMIE()
            STOP 43
        ENDIF
        Nd=SIZE(run_data%Cart_recvs%depths)*SIZE(run_data%Cart_recvs%xshifts)
    ENDSUBROUTINE
ENDMODULE

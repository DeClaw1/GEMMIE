MODULE GRADIENT_CALCULATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE LOGGER_MODULE

    USE CARTESIAN_OPERATORS_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE Distributed_IO_Module
    USE HDF5_IO
    USE RECIEVES_UTILS_MODULE
    USE MODIFIED_FUNCTIONS_MODULE, ONLY: DEG2RAD, RAD2DEG
    USE CONTAINERS_MODULE
    USE ARRAYS_UTILITIES

    USE SOLVERS
    USE GRADIENT_CALCULATION_MODULE
    PRIVATE

    TYPE FORWARD_PROBLEM
        TYPE (RUN_INPUT) :: run_data
        TYPE (FIELDS_TREE)  :: res_fields
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(OPERATORS_TREE), POINTER :: OP_tree=>NULL()
    ENDTYPE

    TYPE RESPONSES
    ENDTYPE

    TYPE INVERSE_PROBLEM
!        TYPE (RESPONSES) :: resp
        TYPE (FORWARD_PROBLEM) :: fwd_problem
        TYPE (FIELDS_TREE), ALLOCATABLE  :: adjoint_fields(:)
        REAL(DP) :: lambda
        REAL(DP), ALLOCATABLE :: m_data(:)
        REAL(DP), ALLOCATABLE :: grad(:)
        REAL(DP) :: misfit
    ENDTYPE

    PUBLIC :: INVERSE_PROBLEM, FORWARD_PROBLEM 

    PUBLIC :: CALCULATE_TAGRET_FUNCION, CALCULATE_GRADIENT
CONTAINS

        SUBROUTINE CALCULATE_TAGRET_FUNCION(inv_problem)
            TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem

            !Update run_data%siga by m_data  ??
            IF (.NOT. ASSOCIATED(inv_problem%fwd_problem%OP_tree)) &
                ALLOCATE(inv_problem%fwd_problem%OP_tree)
            ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                    mpi=>inv_problem%fwd_problem%mpi, &
                    res_fields=>inv_problem%fwd_problem%res_fields)

                CALL SOLVE_PROBLEM_FOR_ALL_SOURCES(run_data, mpi, &
                    res_fields,inv_problem%fwd_problem%OP_tree)

            ENDASSOCIATE
            ! CALL CALCULATE_MISFIT(inv_problem)
            ! CALL CALCULATE_STABILIZER(inv_problem)
            ! ....
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_GRADIENT(inv_problem)
            TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
            CALL PREPARE_ADJOINT_SOURCES(inv_problem)
            CALL CALCULATE_MISFIT_GRADIENT_BY_ADJOINT( inv_problem%fwd_problem, &
                inv_problem%adjoint_fields, inv_problem%grad)
            !CALL CALCUALTE_STABILIZER_GRADIENT(inv_problem)
        ENDSUBROUTINE


        SUBROUTINE PREPARE_ADJOINT_SOURCES(inv_problem)
            TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
            INTEGER :: I_src, Ns
            Ns=SIZE(inv_problem%fwd_problem%run_data%Sources)
            IF (.NOT. ALLOCATED(inv_problem%adjoint_fields)) ALLOCATE(inv_problem%adjoint_fields(Ns))
            DO I_src=1, Ns
                ! inv_problem%adjoint_fields(I_src)%E_a=....
                ! inv_problem%adjoint_fields(I_src)%H_a=....
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_MISFIT_GRADIENT_BY_ADJOINT( fwd_problem, grad_fields, gradient)
            TYPE(FORWARD_PROBLEM), INTENT(INOUT) :: fwd_problem
            TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: grad_fields(:)
            REAL(DP), INTENT(INOUT) :: gradient(:)

            TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents_src(:)
            TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents_add(:)
            INTEGER :: Ns, Isrc
            INTEGER :: SRC_HASH, SRC_HASH_PREV

            Ns=SIZE(fwd_problem%run_data%Sources)
            IF (.NOT. ALLOCATED(grad_fields)) ALLOCATE(grad_fields(Ns))

            fwd_problem%run_data%Adjoint_problem=.TRUE.
            SRC_HASH_PREV=0
            ASSOCIATE(run_data=>fwd_problem%run_data, mpi=>fwd_problem%mpi, &
                    fields=>fwd_problem%res_fields, OP_cache=>fwd_problem%OP_tree%Cached_OP)
                ALL_SOURCES: DO Isrc=1, Ns
                    SRC_HASH=GET_OP_HASH(run_data, Isrc)
                    IF (SRC_HASH==SRC_HASH_PREV) CYCLE ALL_SOURCES
                    SRC_HASH_PREV=SRC_HASH
                    CALL CALCULATE_ADJOINT_RHS(run_data, mpi, SRC_HASH, OP_cache, grad_fields)

                    CALL SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents_src, Currents_add,&
                        SRC_HASH, OP_cache, grad_fields)

                ENDDO  ALL_SOURCES

                DO Isrc=1, Ns

                    ! gradient=gradient+fields(Isrc)%E_sol*grad_fields(Isrc)%E_sol
                ENDDO
            ENDASSOCIATE


            fwd_problem%run_data%Adjoint_problem=.FALSE.
        ENDSUBROUTINE 

        SUBROUTINE CALCULATE_ADJOINT_RHS(run_data, mpi, SRC_HASH, OP_cache, fields)
            TYPE(RUN_INPUT), INTENT(IN) :: run_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            INTEGER, INTENT(IN) :: SRC_HASH
            TYPE(OPERATORS_CONTAINER),  INTENT(INOUT) :: OP_cache
            TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

            TYPE (CURRENTS_CONTAINER), ALLOCATABLE :: E_or_J(:)

            CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
                run_data, SOURCE_IS_ANOMALY, E_or_J,  mpi, APPLY_TO_FIELD,&
                SRC_HASH, OP_cache, fields)

        ENDSUBROUTINE 
ENDMODULE

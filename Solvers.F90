
MODULE SOLVERS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE ANGULAR_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE NIE_UTILITIES
    USE LOAD_INPUT_MODULE
    USE SAVE_LOAD_DATA_ARRAYS_MODULE

    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE

    USE S2O_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2O_MODULE

    USE S2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_S2A_MODULE

    USE CARTESIAN_DATA_TYPES
    USE CARTESIAN_OPERATORS_MODULE

    USE MPI_UTILITIES_MODULE
    USE ALIGNED_MEMORY_MANAGER
    USE GLOBE_SOURCES
    USE SLAE_SOLVER 
    USE INTEGRAL_OPERATORS_MODULE
    USE LAYERED_MEDIA_MODULE
    USE CHECK_MEMORY
    USE INFORMATION_MODULE
    USE Distributed_IO_Module
    USE HDF5_IO
    USE BINARY_IO_MODULE
    USE RECEIVERS_UTILS_MODULE
    USE CONTAINERS_MODULE
    USE TABLE_FUNCTIONS
    USE ARRAYS_UTILITIES
    USE SECS_MODULE
    USE SPH_MT_MODULE
    USE SHS_SOURCE_MODULE
    USE SECS_IO_MODULE
    USE PROBLEMS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    IMPLICIT NONE
    PRIVATE

    INTERFACE SOLVE_PROBLEM_FOR_ALL_SOURCES
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS
        MODULE PROCEDURE SOLVE_FWD_ROBLEM
    ENDINTERFACE

    INTERFACE CREATE_A2A_OPERATOR
        MODULE PROCEDURE CREATE_A2A_OPERATOR_SPHERICAL
        MODULE PROCEDURE CREATE_A2A_OPERATOR_CARTESIAN
        MODULE PROCEDURE CREATE_A2A_OPERATOR_GENERAL
    ENDINTERFACE

    INTERFACE REWIND_IE_OP
        MODULE PROCEDURE REWIND_OPERATOR
    ENDINTERFACE

    INTERFACE ZERIFY_FIELD_IN_LOCAL_DOMAIN
        MODULE PROCEDURE ZERIFY_FIELD_IN_LOCAL_DOMAIN_SPH
        MODULE PROCEDURE ZERIFY_FIELD_IN_LOCAL_DOMAIN_CART
    ENDINTERFACE

    INTERFACE CUT_FIELD_WRT_LOCAL_DOMAIN
        MODULE PROCEDURE CUT_FIELD_WRT_LOCAL_DOMAIN_SPH
        MODULE PROCEDURE CUT_FIELD_WRT_LOCAL_DOMAIN_CART
    ENDINTERFACE

    INTERFACE GET_RIM_CURRENTS_FULL_DOMAIN
        MODULE PROCEDURE GET_RIM_CURRENTS_FULL_DOMAIN_SPH
        MODULE PROCEDURE GET_RIM_CURRENTS_FULL_DOMAIN_CART
    ENDINTERFACE

    INTERFACE CALCULATE_EM_FIELDS
        MODULE PROCEDURE CALCULATE_EM_FIELDS_SPH
        MODULE PROCEDURE APPLY_OPERATOR_A2O_CART
    ENDINTERFACE

    INTERFACE CALCULATE_EM_NESTED_FIELDS
        MODULE PROCEDURE CALCULATE_EM_NESTED_FIELDS_SPH
        MODULE PROCEDURE CALCULATE_EM_NESTED_FIELDS_CART
    ENDINTERFACE
    
    INTERFACE ADD_FIELDS_FROM_RIM_DOMAIN
        MODULE PROCEDURE ADD_FIELDS_FROM_RIM_DOMAIN_SPH
        MODULE PROCEDURE ADD_FIELDS_FROM_RIM_DOMAIN_CART
    ENDINTERFACE

#define new_sph_mt
#define new_shs


    PUBLIC :: FORWARD_PROBLEM
    PUBLIC :: FIELDS_TREE, OPERATORS_TREE
    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES
    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS

    PUBLIC :: ALLOCATE_E_BKG, ALLOCATE_E_SOL, ALLOCATE_E_GUESS
    PUBLIC :: CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES
    PUBLIC :: SOLVE_IE_FOR_ALL_SOURCES
CONTAINS


    SUBROUTINE SOLVE_FWD_ROBLEM(fwd_problem, use_op_cache)
        TYPE(FORWARD_PROBLEM), INTENT(INOUT) :: fwd_problem
        LOGICAL, OPTIONAL, INTENT(IN) :: use_op_cache


        IF (PRESENT(use_op_cache)) THEN
            IF (use_op_cache) THEN
                CALL PREPARE_OP_CACHE(fwd_problem%run_data, &
                   fwd_problem%Op_tree%Cached_OP)
            ENDIF
        ENDIF
       
         
        CALL SOLVE_PROBLEM_FOR_ALL_SOURCES(fwd_problem%run_data, &
            fwd_problem%mpi, &
            fwd_problem%res_fields, fwd_problem%OP_tree, &
            fwd_problem%NIE_runs)

    ENDSUBROUTINE

    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS(run_data, mpi,&
            results_cache, Ext_cache, NIE_runs)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_TREE), OPTIONAL, TARGET,  INTENT(INOUT) :: results_cache 
        TYPE(OPERATORS_TREE), OPTIONAL, TARGET,  INTENT(INOUT) :: Ext_cache
        TYPE(NIE_RUN_DATA_TREE), OPTIONAL, POINTER, INTENT(INOUT) :: NIE_runs(:)
        LOGICAL :: ONE_BY_ONE
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents_src(:)
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents_add(:)
        TYPE(OPERATORS_TREE), POINTER :: OP_tree
        TYPE(FIELDS_TREE),  POINTER :: all_results
        INTEGER :: I, SRC_HASH, Ns, I_prev
        INTEGER, ALLOCATABLE :: SRC_HASH_PREV(:)
        LOGICAL :: success


        ONE_BY_ONE=ALL(run_data%ANOMALY_OP_HASH==run_data%SRC_OP_HASH)
        
        IF (.NOT. ONE_BY_ONE) &
            CALL LOGGER("Step by step")

        CALL SHOW_GENERAL_INFO(run_data)

        CALL CHECK_MEM("START", mpi)
        Ns=SIZE(run_data%Sources)

        IF (PRESENT(results_cache)) THEN
            all_results=>results_cache
        ELSE
            ALLOCATE(all_results)
        ENDIF
        IF ( .NOT. ALLOCATED(all_results%fields)) THEN
            ALLOCATE(all_results%fields(Ns))
            all_results%fields(:)%SPHERICAL=run_data%solver%SPHERICAL
        ENDIF

        IF (PRESENT(Ext_cache)) THEN
            OP_tree=>Ext_cache
        ELSE
            ALLOCATE(OP_tree)
        ENDIF
        ALLOCATE(SRC_HASH_PREV(Ns))
        SRC_HASH_PREV=-2
        ALL_SOURCES: DO I=1, Ns
            IF (ONE_BY_ONE) THEN
                SRC_HASH=GET_OP_HASH(run_data, I)
                DO I_prev=I-1, 1, -1
                    IF (SRC_HASH==SRC_HASH_PREV(I_prev)) CYCLE ALL_SOURCES
                ENDDO
                SRC_HASH_PREV(I)=SRC_HASH
            ELSE
                SRC_HASH=-1
            ENDIF
            IF (run_data%STORE_TO_DISK .AND. run_data%solver%COMPUTE_EM_FIELD) &
                CALL CREATE_FILES_FOR_SRCS(run_data, SRC_HASH, mpi)

            IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_3D) THEN
                CALL CALCULATE_ALL_NORMAL_FIELDS(run_data, mpi, &
                    SRC_HASH, OP_tree%Cached_OP, &
                    All_results%fields, Currents_src)
                IF (run_data%STORE_TO_DISK)  THEN
                    CALL WRITE_NORMAL_FIELDS_FOR_SRCS(run_data, &
                        SRC_HASH, All_results%fields, mpi)
                ENDIF
                CALL DEALLOCATE_FIELDS_BY_OP_HASH(run_data, SRC_HASH,&
                    All_results%fields)
                IF (ALLOCATED(Currents_src)) THEN
                    CALL DEALLOCATE_CURRENTS_BY_OP_HASH(run_data, SRC_HASH,&
                        Currents_src)
                ENDIF
                IF (SRC_HASH <0) THEN
                    EXIT ALL_SOURCES
                ELSE
                    CYCLE ALL_SOURCES
                ENDIF
            ENDIF
            CALL CALCULATE_ALL_NORMAL_FIELDS(run_data, mpi, SRC_HASH, &
                OP_tree%Cached_OP, &
                all_results%fields, Currents_src)

            IF (run_data%STORE_TO_DISK .AND. run_data%solver%COMPUTE_EM_FIELD ) &
                CALL WRITE_NORMAL_FIELDS_FOR_SRCS(run_data, SRC_HASH,&
                All_results%fields, mpi)

            CALL CHECK_MEM("AFTER NORMAL FIELDS", mpi)
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES(run_data,  mpi,&
                SRC_HASH, OP_tree%Cached_OP,&
                Currents_src, all_results%fields)
            
            CALL CHECK_MEM("AFTER BACKGROUND FIELDS", mpi)
            CALL SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents_src,&
                Currents_add, SRC_HASH, OP_tree%Cached_OP, all_results%fields)
            
            
            CALL CHECK_MEM("AFTER SOLVING", mpi)
            IF (.NOT. run_data%solver%SOLVE_EQUATION) THEN
                CALL PREPARE_E_SOL(run_data, I, &
                    all_results%fields(I)%E_sol_sph, mpi, success)
                IF (.NOT. success)  THEN
                    CALL LOGGER_ERROR("Can't work without these data")
                    CALL FINALIZE_GEMMIE()
                    STOP 33
                ENDIF
            ENDIF

            CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES_FULL(&
                run_data,  SOURCE_IS_ANOMALY, Currents_add, Currents_src, &
                mpi, APPLY_TO_FIELD, SRC_HASH, OP_tree%Cached_OP,&
                all_results%fields)

            IF (run_data%STORE_TO_DISK) &
                CALL WRITE_ANOMALOUS_FIELD_FOR_SRCS(&
                run_data, SRC_HASH, all_results%fields, mpi)
            CALL CHECK_MEM("AFTER CONTINUATION", mpi)

            IF ( ALLOCATED(run_data%NIE_DATA)) THEN
                CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS_NIE(&
                    run_data, mpi, SRC_HASH, OP_tree, &
                    All_results, .NOT. PRESENT(results_cache))
            ELSEIF ( PRESENT(NIE_runs)) THEN
                IF (ASSOCIATED(NIE_runs)) THEN
                    CALL SOLVE_PROBLEMS_FOR_NIE_TREE(run_data, NIE_runs, mpi,&
                        SRC_HASH, OP_tree, &
                        All_results, .NOT. PRESENT(results_cache))
                ENDIF
            ENDIF

            IF ( .NOT. PRESENT(results_cache)) THEN
                CALL DEALLOCATE_FIELDS_BY_OP_HASH(run_data, SRC_HASH,&
                    all_results%fields)
            ENDIF

            IF (ALLOCATED(Currents_src) ) THEN
                CALL DEALLOCATE_CURRENTS_BY_OP_HASH(run_data, SRC_HASH,&
                    Currents_src)
            ENDIF

            IF (SRC_HASH <0) EXIT ALL_SOURCES
        ENDDO ALL_SOURCES

        IF ( .NOT. PRESENT(Ext_cache)) THEN
            DEALLOCATE(OP_tree)
        ENDIF

    ENDSUBROUTINE

    RECURSIVE SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS_NIE(&
            run_data_prev, mpi,&
            SRC_HASH, OP_tree_prev, results_prev, clean_res)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(OPERATORS_TREE),  INTENT(INOUT) :: OP_tree_prev
        TYPE(FIELDS_TREE),  INTENT(INOUT) :: results_prev
        LOGICAL, INTENT(IN) :: clean_res
        INTEGER, INTENT(IN) :: SRC_HASH
        REAL(DP), ALLOCATABLE :: dsig_orig(:, :, :)
        TYPE(RUN_INPUT)  :: run_data
        INTEGER :: I_n, Ns, N_n

        IF (.NOT. ALLOCATED(run_data_prev%NIE_DATA)) RETURN
        Ns=SIZE(run_data_prev%Sources)
        N_n= SIZE(run_data_prev%NIE_DATA)

        IF (.NOT. ASSOCIATED(OP_tree_prev%Nested_OPs))&
            ALLOCATE(OP_tree_prev%Nested_OPs(N_n))
        IF (.NOT. ASSOCIATED(results_prev%Nested_Fields))&
            ALLOCATE(results_prev%Nested_Fields(N_n))

        DO I_n=1, SIZE(run_data_prev%NIE_DATA)

            CALL LOAD_RUN_INPUT_FOR_NESTED(run_data_prev, I_n, mpi,&
                run_data)

            IF ( .NOT. run_data%solver%SPHERICAL) THEN
                CALL INIT_PGIEM2G(.TRUE.)
            ENDIF
            CALL ALLOCATE_SAME_SHAPE(run_data%siga, dsig_orig)
            CALL SET_BKG_COND_TO_SIGA_IN_RIM(run_data_prev%NIE_DATA(I_n),&
                run_data, dsig_orig)
            CALL CHECK_MEM("START", mpi)

            CALL SOLVE_SINGLE_NIE_PROBLEM(run_data_prev, I_n, run_data, &
                dsig_orig, mpi, SRC_HASH, OP_tree_prev, results_prev)

            IF ( ALLOCATED(run_data%NIE_DATA)) THEN
                CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS_NIE(&
                    run_data, mpi, SRC_HASH,&
                    OP_tree_prev%Nested_OPs(I_n),&
                    results_prev%Nested_Fields(I_n), clean_res)
            ENDIF
            IF (clean_res) THEN
                CALL DEALLOCATE_FIELDS_BY_OP_HASH(run_data, SRC_HASH,&
                    results_prev%Nested_Fields(I_n)%fields)
            ENDIF
        ENDDO


    ENDSUBROUTINE

    RECURSIVE SUBROUTINE SOLVE_PROBLEMS_FOR_NIE_TREE(run_data_prev, &
            NIE_runs, mpi,&
            SRC_HASH, OP_tree_prev, results_prev, clean_res)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
        TYPE(NIE_RUN_DATA_TREE), INTENT(INOUT) :: NIE_runs(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(OPERATORS_TREE),  INTENT(INOUT) :: OP_tree_prev
        TYPE(FIELDS_TREE),  INTENT(INOUT) :: results_prev
        LOGICAL, INTENT(IN) :: clean_res
        INTEGER, INTENT(IN) :: SRC_HASH
        INTEGER :: I_n, Ns, N_n
        REAL(DP), ALLOCATABLE :: dsig_orig(:, :, :)

        Ns=SIZE(run_data_prev%Sources)
        N_n= SIZE(NIE_runs)

        IF (.NOT. ASSOCIATED(OP_tree_prev%Nested_OPs)) ALLOCATE(OP_tree_prev%Nested_OPs(N_n))
        IF (.NOT. ASSOCIATED(results_prev%Nested_Fields)) ALLOCATE(results_prev%Nested_Fields(N_n))

        DO I_n=1, N_n

            CALL CHECK_MEM("START", mpi)
            CALL ALLOCATE_SAME_SHAPE(NIE_runs(I_n)%run_data%siga, dsig_orig)
            CALL SET_BKG_COND_TO_SIGA_IN_RIM(run_data_prev%NIE_DATA(I_n),&
               NIE_runs(I_n)%run_data, dsig_orig)

            CALL SOLVE_SINGLE_NIE_PROBLEM(run_data_prev, I_n, &
                NIE_runs(I_n)%run_data, dsig_orig, mpi,&
                SRC_HASH, OP_tree_prev, results_prev)

            IF ( ASSOCIATED( NIE_runs(I_n)%NIE_runs)) THEN
                CALL SOLVE_PROBLEMS_FOR_NIE_TREE(&
                    NIE_runs(I_n)%run_data, &
                    NIE_runs(I_n)%NIE_runs, &
                    mpi, SRC_HASH,&
                    OP_tree_prev%Nested_OPs(I_n),  results_prev%Nested_Fields(I_n), clean_res)
            ENDIF
            IF (clean_res) THEN
                CALL DEALLOCATE_FIELDS_BY_OP_HASH(&
                    NIE_runs(I_n)%run_data,  SRC_HASH,&
                    results_prev%Nested_Fields(I_n)%fields)
            ENDIF
        ENDDO


    ENDSUBROUTINE

    SUBROUTINE SOLVE_SINGLE_NIE_PROBLEM(run_data_prev, I_n, run_data, &
           dsig_orig, mpi, SRC_HASH, OP_tree_prev, results_prev)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
        INTEGER, INTENT(IN) :: I_n
        TYPE(RUN_INPUT), INTENT(IN)  :: run_data
        REAL(DP), INTENT(IN) :: dsig_orig(:, :, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(OPERATORS_TREE),  INTENT(INOUT) :: OP_tree_prev
        TYPE(FIELDS_TREE),  INTENT(INOUT) :: results_prev
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents(:)
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: NIE_Currents(:)
        INTEGER ::  I_src, Ns, N_n
        LOGICAL :: success

        Ns=SIZE(run_data_prev%Sources)
        N_n= SIZE(run_data_prev%NIE_DATA)


        ALLOCATE(NIE_Currents(Ns))

        IF (ALLOCATED(OP_tree_prev%Cached_OP%A2A_OP)) THEN
            CALL PREPARE_OP_CACHE(run_data, &
                OP_tree_prev%Nested_OPs(I_n)%Cached_OP)
        ENDIF

        IF (run_data%STORE_TO_DISK) &
            CALL CREATE_FILES_FOR_SRCS(run_data, SRC_HASH, mpi)

        IF ( .NOT. ALLOCATED(results_prev%Nested_Fields(I_n)%fields)) THEN
            ALLOCATE(results_prev%Nested_Fields(I_n)%fields(Ns))
            results_prev%Nested_Fields(I_n)%fields(:)%SPHERICAL= &
                run_data%solver%SPHERICAL
        ENDIF

        CALL CALCULATE_ALL_NORMAL_FIELDS(run_data, mpi, &
            SRC_HASH, OP_tree_prev%Nested_OPs(I_n)%Cached_OP, &
            results_prev%Nested_Fields(I_n)%fields, Currents)

        IF (run_data%STORE_TO_DISK) &
            CALL WRITE_NORMAL_FIELDS_FOR_SRCS(run_data, SRC_HASH,&
            results_prev%Nested_Fields(I_n)%fields, mpi)
        CALL CHECK_MEM("AFTER NORMAL FIELDS", mpi)

        CALL CALCULATE_E_BKG_FOR_ALL_SOURCES(run_data,  mpi, SRC_HASH,&
            OP_tree_prev%Nested_OPs(I_n)%Cached_OP, &
            Currents, results_prev%Nested_Fields(I_n)%fields)

        IF (run_data%solver%SPHERICAL) THEN
            CALL PREPARE_E_BKG_ADD_SPH(run_data_prev, run_data, &
                dsig_orig,  I_n, mpi,&
                SRC_HASH,  results_prev, NIE_currents)
        ELSEIF (run_data_prev%solver%SPHERICAL) THEN
            CALL PREPARE_E_BKG_ADD_SPH_TO_CART(run_data_prev, run_data, &
                dsig_orig, I_n, mpi,  SRC_HASH,  results_prev, NIE_currents)
        ELSE
            CALL PREPARE_E_BKG_ADD_CART(run_data_prev, run_data, &
               dsig_orig, I_n, mpi,  SRC_HASH,  results_prev, NIE_currents)
        ENDIF


        CALL CHECK_MEM("AFTER BACKGROUND FIELDS", mpi)
        CALL SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents, NIE_Currents,&
            SRC_HASH, OP_tree_prev%Nested_OPs(I_n)%Cached_OP, &
            results_prev%Nested_Fields(I_n)%fields)

        CALL CHECK_MEM("AFTER SOLVING", mpi)

        IF (.NOT. run_data%solver%SOLVE_EQUATION) THEN
            DO I_src=1, SIZE(run_data%Sources)
                IF (SRC_HASH>0 .AND. GET_OP_HASH(run_data, I_src)/=SRC_HASH) CYCLE
                CALL PREPARE_E_SOL(run_data, I_src, &
                    results_prev%Nested_Fields(I_n)%fields(I_src)%E_sol_sph,&
                    mpi, success)
                IF (.NOT. success)  THEN
                    CALL LOGGER_ERROR("Can't work without these data")
                    CALL FINALIZE_GEMMIE()
                    STOP 33
                ENDIF
            ENDDO
        ENDIF

        CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES_FULL(&
            run_data,  SOURCE_IS_ANOMALY, NIE_Currents, Currents, &
            mpi, APPLY_TO_FIELD, SRC_HASH, &
            OP_tree_prev%Nested_OPs(I_n)%Cached_OP, &
            results_prev%Nested_Fields(I_n)%fields)
        IF (run_data%STORE_TO_DISK) THEN
            CALL WRITE_ANOMALOUS_FIELD_FOR_SRCS(run_data, SRC_HASH, &
                results_prev%Nested_Fields(I_n)%fields, mpi)
        ENDIF
        CALL CHECK_MEM("AFTER CONTINUATION", mpi)

    ENDSUBROUTINE


    SUBROUTINE PREPARE_E_BKG_ADD_SPH(run_data_prev, run_data, dsig_orig, &
            I_n, mpi,  SRC_HASH,  results_prev, NIE_currents)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev, run_data
        REAL(DP), INTENT(IN) :: dsig_orig(:, :, :)
        INTEGER, INTENT(IN) :: I_n
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_TREE),  INTENT(INOUT) :: results_prev
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(CURRENTS_CONTAINER),  INTENT(INOUT) :: NIE_Currents(:)

        INTEGER ::  I_src, Ns

        Ns=SIZE(run_data_prev%Sources)
        DO I_src=1, Ns
            IF (SRC_HASH >0 .AND. GET_OP_HASH(run_data, I_src)/=SRC_HASH) CYCLE
            CALL ALLOCATE_SAME_SHAPE(&
                results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_sph,&
                NIE_Currents(I_src)%J_ext_sph)


            CALL PWC_PROJECT_AND_REDISTRIBUTE(run_data_prev%NIE_DATA(I_n),&
                run_data%SPH_Anomaly,&
                results_prev%fields(I_src)%Nested(I_n)%J_loc_sph,&
                mpi, NIE_Currents(I_src)%J_ext_sph)
            IF (run_data_prev%NIE_DATA(I_n)%project_as_E) THEN
                NIE_Currents(I_src)%is_J=.TRUE.
                CALL E_FIELD_TO_ANOM_CURRENT_SPH(&
                    NIE_Currents(I_src)%J_ext_sph, dsig_orig)
            ENDIF


            CALL ALLOCATE_SAME_SHAPE(&
                results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_sph,&
                results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_add_sph)

            IF ( run_data_prev%NIE_DATA(I_n)%P_INTERP==-1) THEN
                CALL QD_BILINEAR_PROJECT_AND_REDISTRIBUTE(&
                    run_data_prev%NIE_DATA(I_n),  run_data%SPH_Anomaly,&
                    results_prev%fields(I_src)%Nested(I_n)%E_rhs_sph, mpi, &
                    results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_add_sph)

            ELSEIF ( run_data_prev%NIE_DATA(I_n)%P_INTERP==0) THEN
                CALL PWC_PROJECT_AND_REDISTRIBUTE(&
                    run_data_prev%NIE_DATA(I_n),  run_data%SPH_Anomaly,&
                    results_prev%fields(I_src)%Nested(I_n)%E_rhs_sph, mpi,&
                    results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_add_sph)

            ELSE
                CALL PROJECT_BY_APPROX_SPLINES_AND_REDISTRIBUTE(&
                    run_data_prev%NIE_DATA(I_n),  run_data%SPH_Anomaly,&
                    results_prev%fields(I_src)%Nested(I_n)%sig_b,&
                    results_prev%fields(I_src)%Nested(I_n)%E_rhs_sph, mpi, &
                    results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_add_sph)
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_BKG_ADD_CART(run_data_prev, run_data, dsig_orig, &
            I_n, mpi,  SRC_HASH,  results_prev, NIE_currents)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev, run_data
        REAL(DP), INTENT(IN) :: dsig_orig(:, :, :)
        INTEGER, INTENT(IN) :: I_n
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_TREE),  INTENT(INOUT) :: results_prev
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: NIE_Currents(:)

        COMPLEX(DP), ALLOCATABLE :: field_sm(:,:,:,:,:,:,:)
        INTEGER ::  P_sm(3)
        INTEGER ::  I_src, Ns

        Ns=SIZE(run_data_prev%Sources)
        DO I_src=1, Ns
            IF (SRC_HASH >0 .AND. GET_OP_HASH(run_data, I_src)/=SRC_HASH) CYCLE
            CALL ALLOCATE_SAME_SHAPE(&
                results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_cart,&
                NIE_Currents(I_src)%J_ext_cart)

            CALL REDISTRIBUTE_FOR_NESTED_CART(run_data_prev%NIE_DATA(I_n),&
                results_prev%fields(I_src)%Nested(I_n)%J_loc_cart, mpi, &
                field_sm)

            CALL HOP_PROJECT_AND_REDISTRIBUTE(run_data_prev%NIE_DATA(I_n),&
                run_data%CART_Anomaly, &
                field_sm,&
                mpi, NIE_Currents(I_src)%J_ext_cart)
            IF (run_data_prev%NIE_DATA(I_n)%project_as_E) THEN
                NIE_Currents(I_src)%is_J=.TRUE.
                CALL E_FIELD_TO_ANOM_CURRENT_CART(&
                    NIE_Currents(I_src)%J_ext_cart, dsig_orig)
            ENDIF

            CALL ALLOCATE_SAME_SHAPE(results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_cart,&
                results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_add_cart)

            P_sm(1)=MAX(3, run_data_prev%CART_Anomaly%Pz+1, &
                run_data%CART_Anomaly%Pz+1)

            P_sm(2)=MAX(3, run_data_prev%CART_Anomaly%Px+1, &
                run_data%CART_Anomaly%Px+1)
            P_sm(3)=MAX(3, run_data_prev%CART_Anomaly%Py+1, &
                run_data%CART_Anomaly%Py+1)
            

            CALL REDISTRIBUTE_FOR_NESTED_CART(run_data_prev%NIE_DATA(I_n),&
                results_prev%fields(I_src)%Nested(I_n)%E_rhs_cart, mpi, &
                field_sm, P_sm)


            CALL SMOOTH_ALONG_X(run_data_prev%NIE_data(I_n), field_sm)
            CALL SMOOTH_ALONG_Y(run_data_prev%NIE_data(I_n), mpi, field_sm)
            CALL SMOOTH_ALONG_Z(run_data_prev%NIE_data(I_n), &
                results_prev%fields(I_src)%Nested(I_n)%sig_b,  field_sm)

            CALL HOP_PROJECT_AND_REDISTRIBUTE(run_data_prev%NIE_DATA(I_n),&
                run_data%CART_Anomaly,  field_sm , &
                mpi, results_prev%Nested_Fields(I_n)%fields(I_src)%E_bkg_add_cart)



        ENDDO
    ENDSUBROUTINE
    SUBROUTINE PREPARE_E_BKG_ADD_SPH_TO_CART(run_data_prev, run_data, &
           dsig_orig,  I_n,  mpi,  SRC_HASH,  results_prev, NIE_currents)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev, run_data
        REAL(DP), INTENT(IN) :: dsig_orig(:, :, :)
        INTEGER, INTENT(IN) :: I_n
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_TREE),  INTENT(INOUT) :: results_prev
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: NIE_Currents(:)

        INTEGER ::  I_src, Ns
        TYPE(PROJ_SUB ) :: PROJ
        TYPE(PROJ_DATA_TYPE) :: pr_data

        Ns=SIZE(run_data_prev%Sources)
        DO I_src=1, Ns
            IF (SRC_HASH >0 .AND. GET_OP_HASH(run_data, I_src)/=SRC_HASH) CYCLE
            

            CALL LOAD_PROJ_DATA(run_data%input_data, pr_data)
            IF (.NOT. ALLOCATED(pr_data%name)) THEN
                CALL LOAD_PROJ_DATA(run_data_prev%input_data, pr_data)
            ENDIF
            CALL READ_PROJECTION_DATA(pr_data, PROJ)
            IF (ABS(PROJ%add_data(1)) <TINY(R_ZERO)) THEN
                PROJ%add_data(1)=run_data_prev%bkg_sph%MainSphereRadius
            ENDIF
            
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, &
                NIE_Currents(I_src)%J_ext_cart)
            
            CALL PROJECT_J_EXT_IN_RIM_SPH_TO_CART(&
                run_data_prev%NIE_DATA(I_n), &
                run_data%CART_Anomaly, PROJ, &
                results_prev%fields(I_src)%Nested(I_n)%J_loc_sph, &
                mpi, &
                NIE_Currents(I_src)%J_ext_cart)

            NIE_Currents(I_src)%is_J=.TRUE.
            CALL E_FIELD_TO_ANOM_CURRENT_CART(&
                NIE_Currents(I_src)%J_ext_cart, dsig_orig)

            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, &
                results_prev%Nested_Fields(I_n)%fields(I_src)%&
                E_bkg_add_cart)

            CALL CALCULATE_RHS_ADD_FOR_NIE_SPH_TO_CART(&
                run_data_prev%NIE_DATA(I_n), &
                run_data%CART_Anomaly, PROJ, &
                results_prev%fields(I_src)%Nested(I_n)%sig_b,&
                results_prev%fields(I_src)%Nested(I_n)%E_rhs_sph, &
                mpi, &
                results_prev%Nested_Fields(I_n)%fields(I_src)%&
                E_bkg_add_cart)

        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_RHS_ADD_FOR_NIE_SPH_TO_CART(&
            NIE_domain, Anomaly, PROJ, sig_b,  F_in,&
            mpi, E_out)
        TYPE(S2S_NIE_DATA_TYPE), TARGET, INTENT(IN) :: NIE_domain
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        COMPLEX(DP), INTENT(IN) :: F_in(NIE_domain%Nr_loc_plus_dom(1):,&
            NIE_domain%Ntheta_loc_plus_dom(1):, E_THETA:, :)
        COMPLEX(DP), INTENT(IN) :: sig_b(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: E_out(:,:,:,:,:,:,:)

        TYPE (INTERPOLATE_SPH_TYPE), TARGET :: interp_data
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_interp
        INTEGER :: Ng(3)
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        INTEGER :: Nphi, Nphi2(2)

        Nphi=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1

        ALLOCATE(TMP(NIE_domain%Nr_loc_dom(1):NIE_domain%Nr_loc_dom(2),&
            NIE_domain%Ntheta_loc_dom(1):NIE_domain%Ntheta_loc_dom(2),&
            E_THETA:E_R, &
            NIE_domain%Nphi_loc(1):NIE_domain%Nphi_loc(2)))

        Nphi2(1)=NIE_domain%Nphi_rim(1)+1
        Nphi2(2)=NIE_domain%Nphi_loc_plus_dom(2)-&
            NIE_domain%Nphi_loc_plus_dom(1)&
            -NIE_domain%Nphi_rim(2)+1

        CALL REBALANCE_ARRAY_SUBSECTION(F_in(&
            NIE_domain%Nr_loc_dom(1):NIE_domain%Nr_loc_dom(2), &
            NIE_domain%Ntheta_loc_dom(1):NIE_domain%Ntheta_loc_dom(2), &
            :,:), Nphi2,  mpi, TMP)
        
        CALL PREPARE_INTERPOLANT_FOR_SPH_TO_CART(NIE_domain, TMP,&
            sig_b, mpi, interp_data)

        Ng(1)=MAX(Anomaly%Pz+2, 2)
        Ng(2)=MAX(Anomaly%Px+2, 2)
        Ng(3)=MAX(Anomaly%Py+2, 2)
        
        interp_data%NIE_domain=>NIE_domain
        p=>interp_data
        
        p_calc_interp=>CALCULATE_FIELD_BY_INTERP_SHS_POL_WRP
        CALL CALCULATE_EM_FIELD_POL_EXPANSION(Anomaly, PROJ, &
            p_calc_interp, p, Ng, E_out)

        CALL STORE_CART_FIELD('E_add_interp', mpi, E_out)
    ENDSUBROUTINE
    
    SUBROUTINE PROJECT_J_EXT_IN_RIM_SPH_TO_CART(&
            NIE_domain, Anomaly, PROJ,  F_in,&
            mpi, E_out)
        TYPE(S2S_NIE_DATA_TYPE), TARGET, INTENT(IN) :: NIE_domain
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        COMPLEX(DP), INTENT(IN) :: F_in(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: E_out(:,:,:,:,:,:,:)

        TYPE (INTERPOLATE_SPH_TYPE), TARGET :: interp_data
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_interp
        INTEGER :: Ng(3), S(4), Nphi1, Nphi2
        S=SHAPE(F_in)
        S(4)=NIE_domain%Nphi_loc_plus_dom(2)&
            -NIE_domain%Nphi_loc_plus_dom(1)+1

        ALLOCATE(interp_data%F_interp(S(1), S(2), S(3), S(4), 1, 1, 1))

        Nphi1=MAX(NIE_domain%SPH_Main_Domain%Nphi_loc(1),&
            NIE_domain%Nphi_loc_plus_dom(1))
        
        Nphi2=MIN(NIE_domain%SPH_Main_Domain%Nphi_loc(2),&
            NIE_domain%Nphi_loc_plus_dom(2))
        Nphi1=Nphi1-NIE_domain%Nphi_loc_plus_dom(1)+1
        Nphi2=Nphi2-NIE_domain%Nphi_loc_plus_dom(1)+1
        
        interp_data%F_interp=C_ZERO
        IF (Nphi2>=Nphi1) THEN
            interp_data%F_interp(:, :, :, Nphi1 : Nphi2, 1, 1, 1)= F_in
        ENDIF
        
        CALL GET_ARRAY_SUM(interp_data%F_interp(:, :, :, :, 1, 1, 1), &
            mpi)

        Ng(1)=MAX(Anomaly%Pz+2, 2)
        Ng(2)=MAX(Anomaly%Px+2, 2)
        Ng(3)=MAX(Anomaly%Py+2, 2)
        
        interp_data%NIE_domain=>NIE_domain
        p=>interp_data
        
        
        p_calc_interp=>CALCULATE_FIELD_BY_INTERP_SHS_PWC_WRP
        CALL CALCULATE_EM_FIELD_POL_EXPANSION(Anomaly, PROJ, &
            p_calc_interp, p, Ng, E_out)
        
    ENDSUBROUTINE
    
    SUBROUTINE E_FIELD_TO_ANOM_CURRENT_SPH(EJ_field, dsig)
        COMPLEX(DP), INTENT(INOUT) :: EJ_field(:,:,:,:)
        REAL(DP), INTENT(IN) :: dsig(:, :, :)
        INTEGER :: Iy, Ix, Iz, Ic
        DO Iy=1, SIZE(EJ_field, 4)
            DO Ic=1, SIZE(EJ_field, 3)
                DO Ix=1, SIZE(EJ_field, 2)
                    DO Iz=1, SIZE(EJ_field, 1)
                        EJ_field(Iz, Ix, Ic ,Iy)=&
                            EJ_field(Iz, Ix, Ic, Iy)*dsig(Iz, Ix, Iy)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE E_FIELD_TO_ANOM_CURRENT_CART(EJ_field, dsig)
        COMPLEX(DP), INTENT(INOUT) :: EJ_field(:,:,:,:,:,:,:)
        REAL(DP), INTENT(IN) :: dsig(:, :, :)
        INTEGER :: Iy, Ix, Iz
        DO Iy=1, SIZE(EJ_field, 7)
            DO Ix=1, SIZE(EJ_field, 6)
                DO Iz=1, SIZE(EJ_field, 1)
                    EJ_field(Iz, :, :, :, :, Ix, Iy)=&
                        EJ_field(Iz, :, :, :, :, Ix, Iy)*dsig(Iz, Ix, Iy)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_FOR_NESTED_CART(NIE_domain,  field_in, mpi,&
            field_out, P_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: field_in(NIE_domain%Nr_loc_plus_dom(1):,&
            :, 0:, 0:, 0:,  NIE_domain%Ntheta_loc_plus_dom(1):, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: field_out(:,:,:,:,:,:,:)
        INTEGER, INTENT(IN), OPTIONAL :: P_out(3)
        INTEGER :: OUT_BNDS(7,2), P_in(3)
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:,:,:,:)
        INTEGER :: Ny, Ky, Ny2(2), Ny_loc(2)

        Ny=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        CALL CHECK_NESTED(NIE_domain%Cart_Main_Domain%Ny, Ny, "Y")
        Ky= NIE_domain%Cart_Main_Domain%Ny/ Ny
        OUT_BNDS(:,1)=LBOUND(field_in)
        OUT_BNDS(:,2)=UBOUND(field_in)
        Ny_loc=GET_SUB_ARRAY_INDEXES(Ny, mpi)
        OUT_BNDS(7,:)=Ny_loc


        Ny2=-1
        IF (ALLOCATED(field_out)) DEALLOCATE(field_out)
        IF (PRESENT(P_out)) THEN
            CALL REALLOCATE_IF_SHAPE_DIFFERENT(TMP, OUT_BNDS)
            CALL REBALANCE_ARRAY_SUBSECTION(field_in, Ny2, mpi, TMP)
            P_in=OUT_BNDS(3:5,2)
            OUT_BNDS(3:5,2)=P_out
            CALL REALLOCATE_IF_SHAPE_DIFFERENT(field_out, OUT_BNDS)
            field_out=C_ZERO
            field_out(:,:,0:P_in(1), 0:P_in(2), 0:P_in(3), :,:)=TMP
        ELSE
            CALL REALLOCATE_IF_SHAPE_DIFFERENT(field_out, OUT_BNDS)
            CALL REBALANCE_ARRAY_SUBSECTION(field_in, Ny2, mpi, field_out)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE SET_BKG_COND_TO_SIGA_IN_RIM(NIE_domain, run_data, dsig_orig)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(RUN_INPUT) , INTENT(INOUT) :: run_data
        REAL(DP), INTENT(INOUT) :: dsig_orig(:, :, :)
        
        dsig_orig=R_ZERO
        IF (run_data%solver%SPHERICAL) THEN
            CALL SET_BKG_COND_TO_SIGA_IN_RIM_SPH(NIE_domain, run_data, &
                dsig_orig)
        ELSEIF ( ALLOCATED(NIE_domain%Cart_Main_Domain)) THEN
            CALL SET_BKG_COND_TO_SIGA_IN_RIM_CART(NIE_domain, run_data, &
                dsig_orig)
        ELSE
            CALL SET_BKG_COND_TO_SIGA_IN_RIM_SPH_TO_CART(NIE_domain, &
                run_data,  dsig_orig)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_BKG_COND_TO_SIGA_IN_RIM_SPH(NIE_domain, run_data, &
        dsig_orig)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(RUN_INPUT) , INTENT(INOUT) :: run_data
        REAL(DP), INTENT(INOUT) :: dsig_orig(:, :, &
            run_data%SPH_Anomaly%Nphi_loc(1):)
        INTEGER :: Iphi, Itheta, Ir, I_bkg
        REAL(DP) :: r, theta, phi

        DO Iphi=run_data%SPH_Anomaly%Nphi_loc(1),  run_data%SPH_Anomaly%Nphi_loc(2)
            phi=SUM(run_data%SPH_Anomaly%phis(Iphi-1:Iphi))/R_TWO
            DO Itheta=1, run_data%SPH_Anomaly%Ntheta
                theta=SUM(run_data%SPH_Anomaly%thetas(Itheta-1:Itheta))/R_TWO
                DO Ir=1, run_data%SPH_Anomaly%Nr
                    r=SUM(run_data%SPH_Anomaly%r(Ir-1:Ir))/R_TWO
                    IF (.NOT. INSIDE_LOCAL_DOMAIN(NIE_domain,r, theta, phi)) THEN
                        I_bkg=run_data%SPH_Anomaly%Mr1+Ir-1
                        dsig_orig(Ir, Itheta, Iphi) = &
                            run_data%siga(Ir, Itheta, Iphi) - &
                            run_data%work_bkg%sigma(I_bkg)
                        run_data%siga(Ir, Itheta, Iphi)=&
                            run_data%work_bkg%sigma(I_bkg)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE SET_BKG_COND_TO_SIGA_IN_RIM_CART(NIE_domain, run_data, &
            dsig_orig)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(RUN_INPUT) , INTENT(INOUT) :: run_data
        REAL(DP), INTENT(INOUT) :: dsig_orig(:, :, &
            run_data%Cart_Anomaly%Ny_loc(1):)
        INTEGER :: Iz, Ix, Iy
        REAL(DP) :: x, y, z
        REAL(DP), ALLOCATABLE :: sigb(:)
        ASSOCIATE(Anomaly=>run_data%CART_Anomaly)
            CALL GET_SIGB_FOR_ANOMALY(run_data%work_bkg, Anomaly, sigb)
            DO Iy=Anomaly%Ny_loc(1),  Anomaly%Ny_loc(2)
                y=(Iy-1)*Anomaly%dy+Anomaly%dy*R_HALF-Anomaly%Y_origin
                DO Ix=1, Anomaly%Nx
                    x=(Ix-1)*Anomaly%dx+Anomaly%dx*R_HALF-Anomaly%X_origin
                    DO Iz=1, Anomaly%Nz
                        z=SUM(Anomaly%z(Iz-1:Iz))/R_TWO
                        IF ( .NOT. INSIDE_LOCAL_DOMAIN(NIE_domain, z, x, y)) THEN
                            dsig_orig(Iz, Ix, Iy) = &
                                run_data%siga(Iz, Ix, Iy) - sigb(Iz)
                            run_data%siga(Iz, Ix, Iy)=sigb(Iz)
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE SET_BKG_COND_TO_SIGA_IN_RIM_SPH_TO_CART(NIE_domain, &
            run_data,  dsig_orig)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(RUN_INPUT) , INTENT(INOUT) :: run_data
        REAL(DP), INTENT(INOUT) :: dsig_orig(:, :, &
            run_data%Cart_Anomaly%Ny_loc(1):)
        INTEGER :: Iz, Ix, Iy
        REAL(DP), ALLOCATABLE :: sigb(:)
        ASSOCIATE(Anomaly=>run_data%CART_Anomaly)
            CALL GET_SIGB_FOR_ANOMALY(run_data%work_bkg, Anomaly, sigb)
            DO Iy=Anomaly%Ny_loc(1),  Anomaly%Ny_loc(2)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        IF ( .NOT. INSIDE_LOCAL_DOMAIN(NIE_domain, &
                            run_data%CART_Anomaly, Iz, Ix, Iy)) THEN
                            dsig_orig(Iz, Ix, Iy) = &
                                run_data%siga(Iz, Ix, Iy) - sigb(Iz)
                            run_data%siga(Iz, Ix, Iy)=sigb(Iz)
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE




    SUBROUTINE PWC_PROJECT_AND_REDISTRIBUTE(NIE_domain, Anomaly, field_in,&
            mpi, field_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE (SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: field_in(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: field_out(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        INTEGER :: Nphi, Kphi, Nphi2(2)
        INTEGER :: Ir, Itheta, Iphi
        INTEGER :: Jr, Jtheta, Jphi
        REAL(DP) ::  theta, r

        IF (mpi%comm_size==1) THEN
            IF (ALL(SHAPE(field_in)==SHAPE(field_out))) THEN
                field_out=field_in
                RETURN
            ENDIF
        ENDIF

        Nphi=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        CALL CHECK_NESTED(Anomaly%Nphi, Nphi, "Phi")
        Kphi= Anomaly%Nphi/ Nphi

        ALLOCATE(TMP(SIZE(field_out, 1), SIZE(field_out,2), &
            & E_THETA:E_R, SIZE(field_in,4)*Kphi))

        IF (SIZE(field_in,4)>0) THEN
            DO Iphi=1, SIZE(TMP,4)
                Jphi=(Iphi-1)/Kphi+1
                DO Itheta=1, SIZE(field_out,2)
                    theta=SUM(Anomaly%thetas(Itheta-1:Itheta))/R_TWO
                    Jtheta=THETA_COORD_IN_LOC_PLUS_DOMAIN(NIE_domain, theta)
                    DO Ir=1, SIZE(field_out,1)
                        r=SUM(Anomaly%r(Ir-1:Ir))/R_TWO
                        Jr=R_COORD_IN_LOC_PLUS_DOMAIN(NIE_domain, r)

                        TMP(Ir, Itheta,:, Iphi)=field_in(Jr, Jtheta, :, Jphi)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

        Nphi2(1)=1
        Nphi2(2)=(NIE_domain%Nphi_loc_plus_dom(2)&
            -NIE_domain%Nphi_loc_plus_dom(1)+1)*Kphi
        CALL REBALANCE_ARRAY_SUBSECTION(TMP, Nphi2, mpi, field_out)
    ENDSUBROUTINE

    SUBROUTINE HOP_PROJECT_AND_REDISTRIBUTE(NIE_domain, Anomaly, field_in, mpi, field_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: field_in(1:,1:,0:,0:,0:,1:,1:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: field_out(1:,1:,0:,0:,0:,1:,1:)
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:,:,:,:)
        INTEGER :: Ny,  Ky, Ny2(2), Kx
        INTEGER :: TMP_BNDS(7,2)
        REAL(DP), ALLOCATABLE :: Cx(:,:,:), Cy(:,:,:), Cz(:,:,:)
        INTEGER :: Ix, Iy, Iz, Jx, Jy, Jz, Ic, Lx, Ly
        INTEGER :: P_in(3), P_out(3)
        REAL(DP):: z, xy(2)
        INTEGER :: JJz(SIZE(field_out,1))

        IF (mpi%comm_size==1) THEN
            IF (ALL(SHAPE(field_in)==SHAPE(field_out))) THEN
                field_out=field_in
                RETURN
            ENDIF
        ENDIF

        Ny=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        CALL CHECK_NESTED(Anomaly%Ny, Ny, "Y")
        Ky= Anomaly%Ny/ Ny
        Kx= SIZE(field_out,6)/SIZE(field_in,6)
        TMP_BNDS(:,1)=LBOUND(field_out)
        TMP_BNDS(:,2)=UBOUND(field_out)
        TMP_BNDS(7,2)=SIZE(field_in,7)*Ky
        CALL REALLOCATE_IF_SHAPE_DIFFERENT(TMP, TMP_BNDS)
        IF (SIZE(field_in,7)>0) THEN

            DO Ic=1,3
                P_in(Ic)=UBOUND(field_in,Ic+2)
                P_out(Ic)=UBOUND(field_out, Ic+2)
            ENDDO


            ALLOCATE(Cz(0:P_in(1), 0:P_out(1), SIZE(field_out,1)))
            ALLOCATE(Cx(0:P_in(2), 0:P_out(2), Kx))
            ALLOCATE(Cy(0:P_in(3), 0:P_out(3), Ky))

            DO Iz=1, SIZE(field_out,1)
                z=SUM(Anomaly%z(Iz-1:Iz))/R_TWO
                Jz=Z_COORD_IN_LOC_PLUS_DOMAIN(NIE_domain, z)
                Cz(:,:,Iz)=GET_PROJECTION_COEFFS(Anomaly%z(Iz-1:Iz), &
                    NIE_domain%Cart_Main_Domain%z(Jz-1:Jz),P_in(1), P_out(1))
                JJz(Iz)=Jz
            ENDDO    

            DO Ix=1, Kx
                xy=[Ix-1,Ix]*Anomaly%dx
                Cx(:,:,Ix)=GET_PROJECTION_COEFFS(xy(1), xy(2), R_ZERO,& 
                    NIE_domain%Cart_Main_Domain%dx,P_in(2), P_out(2))
            ENDDO    

            DO Iy=1, Ky
                xy=[Iy-1,Iy]*Anomaly%dy
                Cy(:,:,Iy)=GET_PROJECTION_COEFFS(xy(1), xy(2), R_ZERO,& 
                    NIE_domain%Cart_Main_Domain%dy, P_in(3), P_out(3))
            ENDDO   


            DO Iy=TMP_BNDS(7,1), TMP_BNDS(7,2)
                Jy=(Iy-1)/Ky+1
                Ly=Iy-(Jy-1)*Ky
                DO Ix=TMP_BNDS(6,1), TMP_BNDS(6,2)
                    Jx=(Ix-1)/Kx+1
                    Lx=Ix-(Jx-1)*Kx
                    DO Iz=TMP_BNDS(1,1), TMP_BNDS(1,2)
                        CALL PROJECT_LOCAL_FIELD(Iz, JJz(Iz), Cz(:,:,Iz), &
                            Cx(:,:,Lx), Cy(:,:,Ly), &
                            field_in(:,:,:,:,:,Jx,Jy), &
                            TMP(:,:,:,:,:,Ix,Iy))
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
        Ny2=-1
        CALL REBALANCE_ARRAY_SUBSECTION(TMP, Ny2, mpi, field_out)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_LOCAL_FIELD(Kz, Lz, Cz, Cx, Cy, field_in, field_out)
        INTEGER, INTENT(IN) :: Kz, Lz
        REAL(DP), INTENT(IN) :: Cz(0:,0:), Cx(0:, 0:), Cy(0:,0:)
        COMPLEX(DP), INTENT(IN) :: field_in(1:,1:,0:,0:,0:)
        COMPLEX(DP), INTENT(OUT) :: field_out(1:,1:,0:,0:,0:)
        INTEGER :: Ix, Iy, Iz, Ic
        INTEGER :: Jx, Jy, Jz
        INTEGER :: P_in(-1:3), P_out(-1:3)
        COMPLEX(DP) :: a
        P_in=UBOUND(field_in)
        P_out=UBOUND(field_out)
        DO Iy=0, P_out(3)
            DO Ix=0, P_out(2)
                DO Iz=0, P_out(1)
                    DO Ic=1,3
                        a=C_ZERO
                        DO Jy=0, P_in(3)
                            DO Jx=0, P_in(2)
                                DO Jz=0, P_in(1)
                                    a=a+field_in(Lz,Ic,Jz,Jx,Jy)&
                                        *Cz(Jz,Iz)*Cx(Jx,Ix)*Cy(Jy,Iy)
                                ENDDO
                            ENDDO
                        ENDDO
                        field_out(Kz,Ic, Iz, Ix, Iy)=a
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE QD_BILINEAR_PROJECT_AND_REDISTRIBUTE(NIE_domain, Anomaly, field_in, mpi, field_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE (SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: field_in(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: field_out(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        INTEGER :: Nphi, Kphi, Nphi2(2)
        INTEGER :: Ir, Itheta, Iphi
        INTEGER :: Jr, Jtheta, Jphi
        REAL(DP) ::  theta, r, phi

        IF (mpi%comm_size/=1) THEN
            PRINT*, "NOT IMPLEMENTED"
            STOP 56
        ENDIF 
        Nphi=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        CALL CHECK_NESTED(Anomaly%Nphi, Nphi, "Phi")
        Kphi= Anomaly%Nphi/ Nphi

        ALLOCATE(TMP(SIZE(field_out, 1), SIZE(field_out,2), &
            & E_THETA:E_R, SIZE(field_in,4)*Kphi))

        IF (SIZE(field_in,4)>0) THEN
            DO Iphi=1, SIZE(TMP,4)
                Jphi=(Iphi-1)/Kphi+1
                DO Itheta=1, SIZE(field_out,2)
                    theta=SUM(Anomaly%thetas(Itheta-1:Itheta))/R_TWO
                    Jtheta=THETA_COORD_IN_LOC_PLUS_DOMAIN(NIE_domain, theta)
                    DO Ir=1, SIZE(field_out,1)
                        r=SUM(Anomaly%r(Ir-1:Ir))/R_TWO
                        Jr=R_COORD_IN_LOC_PLUS_DOMAIN(NIE_domain, r)

                        phi=SUM(Anomaly%phis(Iphi-1:Iphi))/R_TWO
                        TMP(Ir, Itheta,:, Iphi)=QD_BILINEAR(r, phi, theta, Jr,  NIE_domain, field_in)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

        Nphi2(1)=1
        Nphi2(2)=(NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1)*Kphi
        CALL REBALANCE_ARRAY_SUBSECTION(TMP, Nphi2, mpi, field_out)
    ENDSUBROUTINE

    FUNCTION QD_BILINEAR(r, phi, theta, Jr,  NIE_domain, field_in) RESULT(RES)
        REAL(DP), INTENT(IN) ::r, phi, theta
        INTEGER, INTENT(IN) :: Jr
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: field_in(:,:,:,:)
        COMPLEX(DP) :: RES(3)
        INTEGER :: Jphi, Jtheta, Ic, Jphi1
        REAL(DP) :: theta_c, phi_c
        REAL(DP) :: theta_in(2), phi_in(2)
        COMPLEX(DP) :: U(2,2)

        IF (INSIDE_RIM_DOMAIN(NIE_domain,r, theta, phi)) THEN
            RES=C_ZERO
            RETURN
        ENDIF

        Jtheta=THETA_COORD_IN_MAIN_DOMAIN(NIE_domain, theta)
        IF (Jtheta < NIE_domain%Ntheta_loc_dom(1)) THEN
            PRINT*, Jtheta, NIE_domain%Ntheta_loc_dom(1), NIE_domain%Ntheta_loc_plus_dom(1)
            PRINT*, INSIDE_RIM_DOMAIN(NIE_domain,r, theta, phi)
            STOP
        ENDIF
        Jphi=PHI_COORD_IN_MAIN_DOMAIN(NIE_domain, phi)
        theta_c=SUM(NIE_domain%SPH_Main_domain%thetas(Jtheta-1:Jtheta))/R_TWO
        phi_c=SUM(NIE_domain%SPH_Main_domain%phis(Jphi-1:Jphi))/R_TWO

        IF (theta <  theta_c) Jtheta=Jtheta-1
        IF (phi <  phi_c) Jphi=Jphi-1
        theta_in(1)=SUM(NIE_domain%SPH_Main_domain%thetas(Jtheta-1:Jtheta))/R_TWO
        theta_in(2)=SUM(NIE_domain%SPH_Main_domain%thetas(Jtheta:Jtheta+1))/R_TWO

        phi_in(1)=SUM(NIE_domain%SPH_Main_domain%phis(Jphi-1:Jphi))/R_TWO
        phi_in(2)=SUM(NIE_domain%SPH_Main_domain%phis(Jphi:Jphi+1))/R_TWO


        Jphi=Jphi-NIE_domain%Nphi_loc_plus_dom(1)+1
        Jtheta=Jtheta-NIE_domain%Ntheta_loc_plus_dom(1)+1


        Jphi1=Jphi-NIE_domain%SPH_Main_domain%Nphi_loc(1)+1

        IF (theta<theta_in(1) .OR. theta>theta_in(2)) THEN
            PRINT*, theta_in, theta
            STOP 27
        ENDIF

        IF (phi<phi_in(1) .OR. phi>phi_in(2)) THEN
            PRINT*, phi_in, phi
            STOP 27
        ENDIF
        DO Ic=1,3
            U(1 , 1)=field_in(Jr,Jtheta ,Ic, Jphi1)
            U(1 , 2)=field_in(Jr,Jtheta ,Ic, Jphi1+1)
            U(2 , 1)=field_in(Jr,Jtheta+1 ,Ic, Jphi1)
            U(2 , 2)=field_in(Jr,Jtheta+1 ,Ic, Jphi1+1)

            RES(Ic)=(U(2,2)*phi*theta-U(2,1)*phi*theta-U(1,2)*phi*theta&
                +U(1,1)*phi*theta-phi_in(1)*U(2,2)*theta+phi_in(2)*U(2,1)*theta&
                -U(1,1)*phi_in(2)*theta+phi_in(1)*U(1,2)*theta&
                -theta_in(1)*U(2,2)*phi+theta_in(1)*U(2,1)*phi+U(1,2)*theta_in(2)*phi&
                -U(1,1)*theta_in(2)*phi+phi_in(1)*theta_in(1)*U(2,2)&
                -theta_in(1)*phi_in(2)*U(2,1)+U(1,1)*phi_in(2)*theta_in(2)&
                -phi_in(1)*U(1,2)*theta_in(2))&
                /((phi_in(2)-phi_in(1))*(theta_in(2)-theta_in(1)))
        ENDDO
    ENDFUNCTION

    SUBROUTINE PROJECT_BY_APPROX_SPLINES_AND_REDISTRIBUTE(NIE_domain, &
            Anomaly, sig_b, field_in, mpi, field_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE (SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: sig_b(NIE_domain%Nr_loc_dom(1):)
        COMPLEX(DP), INTENT(IN) :: field_in(NIE_domain%Nr_loc_plus_dom(1):,&
            NIE_domain%Ntheta_loc_plus_dom(1):, E_THETA:, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: field_out(:,:,:,:)

        COMPLEX(DP), ALLOCATABLE :: F_interp(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        INTEGER :: Nphi, Kphi, Nphi2(2)
        INTEGER :: Ir, Itheta, Iphi, Jphi, Lphi2(2)

        Nphi=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        CALL CHECK_NESTED(Anomaly%Nphi, Nphi, "Phi")
        Kphi= Anomaly%Nphi/ Nphi

        ALLOCATE(TMP(NIE_domain%Nr_loc_dom(1):NIE_domain%Nr_loc_dom(2),&
            NIE_domain%Ntheta_loc_dom(1):NIE_domain%Ntheta_loc_dom(2),&
            E_THETA:E_R, &
            NIE_domain%Nphi_loc(1):NIE_domain%Nphi_loc(2)))

        Nphi2(1)=NIE_domain%Nphi_rim(1)+1
        Nphi2(2)=NIE_domain%Nphi_loc_plus_dom(2)-&
            NIE_domain%Nphi_loc_plus_dom(1)&
            -NIE_domain%Nphi_rim(2)+1
        CALL REBALANCE_ARRAY_SUBSECTION(field_in(&
            NIE_domain%Nr_loc_dom(1):NIE_domain%Nr_loc_dom(2), &
            NIE_domain%Ntheta_loc_dom(1):NIE_domain%Ntheta_loc_dom(2), &
            :,:), Nphi2,  mpi, TMP)

        ALLOCATE(F_interp(0:NIE_domain%P_INTERP, &
            NIE_domain%Nr_loc_dom(1): NIE_domain%Nr_loc_dom(2), &
            0:NIE_domain%P_INTERP,&
            NIE_domain%Ntheta_loc_dom(1): NIE_domain%Ntheta_loc_dom(2), &
            0:NIE_domain%P_INTERP,&
            NIE_domain%Nphi_loc(1): NIE_domain%Nphi_loc(2), E_THETA:E_R))

        CALL PREPARE_INTERPOLANT(NIE_domain, TMP, sig_b, mpi, F_interp)

        DEALLOCATE(TMP)

        Nphi=(NIE_domain%Nphi_loc(2)-NIE_domain%Nphi_loc(1)+1)*Kphi
        Nphi=MAX(Nphi, 0)

        IF (mpi%me==0) THEN
            IF (mpi%comm_size/=1) THEN
                ALLOCATE(TMP(SIZE(field_out, 1), SIZE(field_out,2), &
                    & E_THETA:E_R, Nphi+ Kphi*NIE_domain%Nphi_rim(1) ))
            ELSE
                ALLOCATE(TMP(SIZE(field_out, 1), SIZE(field_out,2), &
                    & E_THETA:E_R, Anomaly%Nphi ))
            ENDIF

            Lphi2(1)=Kphi*Nie_domain%Nphi_rim(1)+1 
            Lphi2(2)=Nphi+ Kphi*Nie_domain%Nphi_rim(1)
            TMP(:,:,:, :Lphi2(1)-1)=C_ZERO 
            TMP(:,:,:, Lphi2(2)+1:)=C_ZERO 
        ELSEIF (mpi%me==mpi%comm_size-1) THEN
            ALLOCATE(TMP(SIZE(field_out, 1), SIZE(field_out,2), &
                & E_THETA:E_R, Nphi+Kphi*Nie_domain%Nphi_rim(2) ))
            Lphi2(1)=1 
            Lphi2(2)=Nphi
            TMP(:,:,:, Lphi2(2)+1:)=C_ZERO 
        ELSE
            ALLOCATE(TMP(SIZE(field_out, 1), SIZE(field_out,2), &
                & E_THETA:E_R, Nphi  ))
            Lphi2(1)=1 
            Lphi2(2)=Nphi
        ENDIF

        DO Iphi=Lphi2(1), Lphi2(2)
            Jphi=Iphi-Lphi2(1)+1+Kphi*(NIE_domain%Nphi_loc(1)-1)
            Jphi=Jphi+Kphi*Nie_domain%Nphi_rim(1)
            DO Itheta=1, SIZE(field_out,2)
                DO Ir=1, SIZE(field_out,1)
                    TMP(Ir, Itheta,:, Iphi)=&
                        CALCULATE_BY_INTERPOLANT(&
                        Anomaly%r(Ir-1:Ir),&
                        Anomaly%thetas(Itheta-1:Itheta),&
                        Anomaly%phis(Jphi-1:Jphi), NIE_domain, F_interp)
                ENDDO
            ENDDO
        ENDDO

        Nphi2(1)=1
        Nphi2(2)=Anomaly%Nphi
        CALL REBALANCE_ARRAY_SUBSECTION(TMP, Nphi2, mpi, field_out)
        CALL STORE_SPH_FIELD('E_add_interp_sph', mpi, field_out)
    ENDSUBROUTINE


    SUBROUTINE CHECK_NESTED(L1, L2, dir) 
        INTEGER, INTENT(IN) :: L1, L2
        CHARACTER(len=*), INTENT(IN) :: dir
        IF (MODULO(L1, L2)/=0) THEN
            PRINT*, "Inconsitent grids in nested domains along "//dir, L1, L2
            STOP 223
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_ALL_SOURCES_SHS(run_data, mpi, SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns,  I_obs
        COMPLEX(DP), ALLOCATABLE :: E_n(:,:,:), H_n(:,:,:)

        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns

            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF

            IF (run_data%Sources(I)%src_type==SHS_SOURCE) THEN
                CALL ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)
                DO I_obs=1, SIZE(run_data%sph_recvs%r)
                    CALL CALCULATE_NORMAL_FIELD_BY_SHS(run_data, I, I_obs, E_n, H_n)
                    CALL STORE_NORMAL_EM_FIELDS(run_data, I, I_obs, mpi,  E_n, H_n, fields)
                ENDDO 
            ENDIF
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_ALL_TIPPERS_SOURCES(run_data, mpi, SRC_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        INTEGER :: I_src, K_op, I_obs
        INTEGER :: Ns
        INTEGER :: OP_HASH, PREV_HASH, OP_HASH_FREQ
        TYPE (GREEN_SCALARS_TABLE_TYPE) :: SCALARS
        COMPLEX(DP), ALLOCATABLE :: E_n(:,:,:), H_n(:,:,:)
        REAL(DP), ALLOCATABLE :: phi_recv(:)
        Ns=SIZE(run_data%Sources)

        PREV_HASH=-1
        ALL_SOURCES: DO I_src=1, Ns

            IF (run_data%Sources(I_src)%src_type/=TIPPERS_SOURCE) CYCLE ALL_SOURCES

            IF (.NOT. ALLOCATED(phi_recv)) CALL OBTAIN_PHI_RECV(run_data, phi_recv)

            OP_HASH=GET_OP_HASH(run_data, I_src, SOURCE_IS_NOT_ANOMALY)
            OP_HASH_FREQ=GET_OP_HASH(run_data, I_src)
            IF (SRC_HASH>0 .AND. OP_HASH_FREQ/=SRC_HASH) CYCLE ALL_SOURCES

            IF (OP_HASH==PREV_HASH) CYCLE ALL_SOURCES
            PREV_HASH=OP_HASH

            CALL PRINTF_LOG("Start calculations  for tippers source:", I_src)
            DO I_obs=1, SIZE(run_data%sph_recvs%r)
                CALL SCALARS_FOR_TIPPERS_S2O(run_data, I_src, I_obs,  mpi, SCALARS)

                DO K_op=1, Ns
                    IF (GET_OP_HASH(run_data, K_op, SOURCE_IS_NOT_ANOMALY)/=OP_HASH) CYCLE
                    IF (run_data%Sources(K_op)%src_type/=TIPPERS_SOURCE) CYCLE 

                    CALL ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, K_op, fields, E_n, H_n)
                    CALL CALCULATE_EM_FIELDS_FOR_SPH_TIPPERS_SRC(run_data, K_op, &
                        SCALARS, run_data%sph_recvs%thetas, phi_recv, E_n, H_n)
                    CALL STORE_NORMAL_EM_FIELDS(run_data, K_op, I_obs, mpi,  E_n, H_n, fields)

                ENDDO
            ENDDO

        ENDDO ALL_SOURCES

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_ALL_DISTRIBUTED_SOURCES(run_data,&
            mpi, cache_currents, SRC_HASH, & 
            OP_cache, fields,    Currents)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(IN) :: cache_currents
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        INTEGER :: I, Ns, K
        LOGICAL, PARAMETER :: S_A(2)=[SOURCE_IS_ANOMALY, SOURCE_IS_NOT_ANOMALY]
        INTEGER , PARAMETER :: S_T(2)=[INSIDE_ANOMALY_SOURCE, &
            OUTSIDE_ANOMALY_SOURCE]
        LOGICAL :: load_currents, calc_field

        Ns=SIZE(run_data%Sources)
        load_currents=.FALSE.
        IF (cache_currents) THEN
            IF ( ALLOCATED(Currents)) THEN
                load_currents=.FALSE.
            ELSE
                ALLOCATE(Currents(Ns))
                load_currents=.TRUE.
            ENDIF

        ELSEIF ( ALLOCATED(Currents)) THEN
            DEALLOCATE(Currents)
            load_currents=.FALSE.
        ENDIF


        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        IF (SRC_HASH>0 ) load_currents=.TRUE.

        calc_field=.FALSE.
        DO K=1, 2
            IF (load_currents) THEN
                DO I=1, Ns
                    IF (SRC_HASH>0 .AND. &
                        GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
                    IF (run_data%Sources(I)%src_type/=S_T(K)) CYCLE
                    CALL LOAD_VECTOR_FIELD(run_data, I,&
                        mpi, S_A(K), Currents(I))
                    calc_field=.TRUE.
                ENDDO
            ENDIF

            IF (calc_field) THEN
                CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
                    run_data, S_A(K), Currents,  mpi, &
                    APPLY_TO_CURRENT, SRC_HASH, Op_cache, fields)
            ENDIF
            
        ENDDO

        IF (.NOT. calc_field) DEALLOCATE(Currents)

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_SECS_SOURCES(run_data, mpi, SRC_HASH, & 
            fields,    Currents)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        INTEGER :: I, Ns

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns
            IF (SRC_HASH>0 .AND. GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            IF (run_data%Sources(I)%src_type/=SECS_SOURCE) CYCLE
            IF (.NOT. ALLOCATED(Currents)) ALLOCATE(Currents(Ns))
            IF ( ALLOCATED(Currents(I)%J_by_eq)) DEALLOCATE( Currents(I)%J_by_eq) 
            ALLOCATE( SECS_SOURCE_TYPE :: Currents(I)%J_by_eq)
            SELECTTYPE (SECS_src=>Currents(I)%J_by_eq)
                TYPE IS (SECS_SOURCE_TYPE)
                    CALL READ_SECS_DATA(run_data%Sources(I)%Source_Data_fn, &
                        SECS_src, mpi)
                    CALL CALCULATE_NORMAL_FIELD_BY_SECS(run_data, I, &
                        SECS_src, mpi, fields)
            ENDSELECT
        ENDDO

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_SPH_MT_SOURCES(run_data, mpi, SRC_HASH, & 
            fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns
            IF (SRC_HASH>0 .AND. GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            IF (run_data%Sources(I)%src_type/=SPHERICAL_MT_SOURCE) CYCLE
            CALL CALCULATE_NORMAL_FIELD_FOR_SPH_MT(run_data, I, mpi, fields)
        ENDDO

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_ALL_SOURCES_SHS_CART(run_data, mpi, SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns

        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns
            IF (SRC_HASH>0 .AND. GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            IF (run_data%Sources(I)%src_type/=SHS_SOURCE) CYCLE
            CALL CALCULATE_NORMAL_FIELD_BY_SHS_CART(run_data, I, mpi, fields)
        ENDDO

    ENDSUBROUTINE


    SUBROUTINE CREATE_A2A_OPERATOR_SPHERICAL(run_data, I, mpi, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP

        IF ( .NOT. A2A_OP%IE_OP%IS_COMPUTED) THEN
            CALL LOGGER("Calculate  A2A")

            CALL PREPARE_OPERATOR(run_data, mpi, A2A_OP)

            CALL CALCULATE_A2A(run_data, I, A2A_OP)
        ELSE
            CALL SET_ANOMALOUS_CONDUCTIVITY(run_data%siga, run_data%eps, A2A_OP)
        ENDIF

        IF (run_data%Sources(I)%dump_tensors .AND. .NOT. run_data%Sources(I)%load_a2a_tensors ) &        
            CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP, "N", run_data%solver%OUTPUT_DIR)

        IF ( .NOT. A2A_OP%IE_OP%FFT_IS_DONE) THEN
            IF ( run_data%Sources(I)%tensors_before_fft) THEN
                CALL CALC_FFT_OF_TENSOR(A2A_OP)
                CALL CHECK_MEM("FFT FOR A2A HAS BEEN DONE", A2A_OP%IE_OP%MPI)
            ELSE
                A2A_OP%IE_OP%FFT_IS_DONE=.TRUE.
            ENDIF

            CALL  CHECK_MEM("A2A TENSOR HAS BEEN DONE", A2A_OP%IE_OP%MPI)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE REWIND_OPERATOR(IE_OP, REWIND_OP)
        CLASS(*), POINTER, INTENT(INOUT) :: IE_OP
        LOGICAL, INTENT(IN) :: REWIND_OP
        IF (REWIND_OP) THEN
            SELECTTYPE (IE_OP)
                TYPE IS (OPERATOR_D2O)
                    CALL REWIND_IE_OP(IE_OP)
                TYPE IS (OPERATOR_D2D)
                    CALL REWIND_IE_OP(IE_OP)
                TYPE IS (OPERATOR_D2D_MATCH)
                    CALL REWIND_IE_OP(IE_OP)
                TYPE IS (OPERATOR_D2D_MATCH_CART)
                    CALL REWIND_IE_OP(IE_OP)
                TYPE IS (OPERATOR_D2D_CART)
                    CALL REWIND_IE_OP(IE_OP)
                TYPE IS (OPERATOR_D2O_CART)
                    CALL REWIND_IE_OP(IE_OP)
                CLASS DEFAULT
                    CALL LOGGER_ERROR("WRONG OPERATOR TYPE FOR REWIND")
                    STOP 222
            ENDSELECT
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CREATE_A2A_OPERATOR_CARTESIAN(run_data, I, mpi, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP

        CALL CREATE_A2A_OPERATOR_PGIEM2G(run_data, I, mpi, A2A_OP)

        CALL LOGGER("CALCULATE CARTESIAN A2A")
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
            run_data,  A_or_S, E_or_J,   mpi, Apply_to_EJ, SRC_HASH,&
            OP_cache, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE :: Currents_src(:)
        
        CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES_FULL(&
            run_data,  A_or_S, E_or_J, Currents_src,  mpi, &
            Apply_to_EJ, SRC_HASH,&
            OP_cache, fields)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES_FULL(&
            run_data,  A_or_S, E_or_J, Currents_src, &
            mpi, Apply_to_EJ, SRC_HASH,&
            OP_cache, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents_src(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        CLASS(*), POINTER :: D2O_OP
        TYPE (OPERATOR_D2O), POINTER :: D2O_OP_SPH
        TYPE (OPERATOR_D2O_CART), POINTER :: D2O_OP_CART
        TYPE (TMP_EM_FIELDS_SPH) :: EM_TMP
        INTEGER :: I_obs_r, I_src,  K_op
        INTEGER :: J_theta(2), N_loc_max, Ns
        INTEGER :: N_theta_obs, Nr
        INTEGER :: OP_HASH, PREV_HASH, OP_HASH_FREQ
        LOGICAL :: USE_CACHED_OP, REWIND_OP

        IF (.NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN

        Ns=SIZE(run_data%Sources)

        IF (run_data%solver%SPHERICAL) THEN
            Nr=SIZE(run_data%sph_recvs%r)
        ELSE
            Nr=1
            J_theta=1
            N_theta_obs=1
        ENDIF

        D2O_OP_SPH=>NULL()
        D2O_OP_CART=>NULL()

        R_OBS: DO I_obs_r=1, Nr 
            PREV_HASH=-1
            ALL_SOURCES: DO I_src=1, Ns
                IF (IS_NOT_DIST_SOURCE(run_data, I_src,&
                    A_or_S, Apply_to_EJ)) CYCLE ALL_SOURCES

                OP_HASH=GET_OP_HASH(run_data, I_src, A_or_S)
                OP_HASH_FREQ=GET_OP_HASH(run_data, I_src)

                IF (SRC_HASH>0 .AND. OP_HASH_FREQ/=SRC_HASH) CYCLE ALL_SOURCES

                IF (OP_HASH==PREV_HASH) CYCLE ALL_SOURCES
                PREV_HASH=OP_HASH

                IF (I_src==1 .OR. SRC_HASH>0 ) THEN
                    IF (run_data%solver%SPHERICAL) THEN
                        CALL PRINTF_LOG("Start tensor calculations &
                            &for observations at  depth: ",&
                            run_data%sph_recvs%depths(I_obs_r))
                    ELSE
                        CALL PRINTF_LOG("Start tensor calculations &
                            &for observations at  depths:",&
                            run_data%cart_recvs%depths)
                    ENDIF
                ENDIF

                CALL SHOW_SOURCE_INFO(run_data%Sources, OP_HASH )
                
                CALL PREPARE_D2O_OP (run_data%solver%SPHERICAL, A_or_S,&
                    OP_cache, I_obs_r, &
                    OP_HASH, OP_HASH_FREQ, USE_CACHED_OP,&
                    D2O_OP_SPH, D2O_OP_CART)
                REWIND_OP=OP_cache%store_single .OR. .NOT. USE_CACHED_OP
                IF (run_data%solver%SPHERICAL) THEN
                    CALL  CALCULATE_S2O_SCALARS(run_data,  A_or_S,  mpi,&
                        I_obs_r, OP_HASH, &
                        USE_CACHED_OP, D2O_OP_SPH, N_loc_max, N_theta_obs)
                    J_theta(1)=1
                    J_theta(2)=N_loc_max
                    IF ( Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN
                        CALL SET_ANOMALOUS_CONDUCTIVITY(run_data%siga,&
                            run_data%eps, D2O_OP_SPH)
                    ENDIF
                    D2O_OP=>D2O_OP_SPH
                ELSE
                    CALL CREATE_A2O_OPERATOR_PGIEM2G(run_data, A_or_S,&
                        Apply_to_EJ, mpi, OP_HASH, &
                        USE_CACHED_OP, D2O_OP_CART)
                    D2O_OP=>D2O_OP_CART
                ENDIF
                THETAS: DO WHILE(J_theta(1)<=N_theta_obs)

                    IF (run_data%solver%SPHERICAL) THEN
                        CALL FINALIZE_S2O_PART(run_data,OP_HASH, J_theta,&
                            USE_CACHED_OP,  D2O_OP_SPH)
                    ENDIF
                    DO K_op=1, Ns
                        IF (IS_NOT_DIST_SOURCE(run_data, K_op,  A_or_S,&
                            Apply_to_EJ)) CYCLE

                        IF ( GET_OP_HASH(run_data, K_op, A_or_S)/=OP_HASH ) CYCLE
                        IF (.NOT. run_data%Adjoint_problem) THEN
                            IF (run_data%solver%SPHERICAL) THEN
                                CALL  CALCULATE_EM_ANOMALOUS_AND_NESTED_FIELDS_SPH(&
                                    run_data, D2O_OP_SPH, K_op, I_obs_r, &
                                    E_or_J, Currents_src, &
                                    Apply_to_EJ, fields, EM_TMP)
                            ELSE
                                CALL  CALCULATE_EM_ANOMALOUS_AND_NESTED_FIELDS_CART(&
                                    run_data, D2O_OP_CART, K_op,  E_or_J,&
                                    Currents_src, Apply_to_EJ, fields)
                            ENDIF 
                        ELSE
                            IF (run_data%solver%SPHERICAL) THEN
                                CALL CALCULATE_E_BKG_BY_ADJOINT_SPH(&
                                    D2O_OP_SPH, K_op,  I_obs_r,  fields)
                            ELSE
                                CALL CALCULATE_E_BKG_BY_ADJOINT_CART(&
                                    D2O_OP_CART, fields(K_op)%E_a,&
                                    fields(K_op)%H_a, &
                                    fields(K_op)%E_bkg_cart)
                            ENDIF 
                        ENDIF
                    ENDDO
                    IF ( .NOT. run_data%solver%SPHERICAL) EXIT THETAS
                    J_theta(1)=J_theta(2)+1
                    J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
                ENDDO THETAS

                IF (.NOT. run_data%Adjoint_problem) THEN
                    IF ( run_data%solver%SPHERICAL) THEN
                        CALL STORE_CALCULATED_EM_FIELDS(run_data,  A_or_S,&
                            I_obs_r, OP_HASH, &
                            mpi, Apply_to_EJ, EM_TMP, fields)
                    ENDIF
                ENDIF
                CALL REWIND_OPERATOR(D2O_OP, REWIND_OP )

            ENDDO ALL_SOURCES
            IF ( .NOT.  run_data%solver%SPHERICAL) EXIT R_OBS
        ENDDO R_OBS

        IF ( run_data%solver%SPHERICAL) THEN
            IF (ASSOCIATED (D2O_OP_SPH)) THEN
                CALL DEALLOCATE_SCALARS(D2O_OP_SPH)
                IF (.NOT. USE_CACHED_OP) THEN
                    CALL DEALLOCATE_FFT_BUFFERS(D2O_OP_SPH)
                    DEALLOCATE(D2O_OP_SPH)
                ENDIF
            ENDIF
        ELSEIF (ASSOCIATED (D2O_OP_CART)) THEN
            IF (.NOT. USE_CACHED_OP) THEN
                CALL DEALLOCATE_A2O_CART(D2O_OP_CART)
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE PREPARE_D2O_OP (SPH, A_or_S,  OP_cache, I_obs_r, OP_HASH, &
            OP_HASH_FREQ, USE_CACHED_OP ,&
            D2O_OP_SPH, D2O_OP_CART)
        LOGICAL, INTENT(IN) :: SPH
        LOGICAL, INTENT(IN) :: A_or_S
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        INTEGER, INTENT(IN) :: I_obs_r, OP_HASH, OP_HASH_FREQ
        TYPE(OPERATOR_D2O), POINTER, INTENT(INOUT)   :: D2O_OP_SPH
        TYPE(OPERATOR_D2O_CART), POINTER, INTENT(INOUT)   :: D2O_OP_CART
        LOGICAL, INTENT(INOUT) :: USE_CACHED_OP
        INTEGER :: I_op
        
        USE_CACHED_OP=.FALSE.
        I_op=OP_HASH_FREQ
        IF (OP_cache%store_single) I_op=1
        IF ( A_or_S .EQV. SOURCE_IS_ANOMALY) THEN
            IF (ALLOCATED(OP_cache%A2O_OP)) THEN
                USE_CACHED_OP=.TRUE.
                IF (.NOT. ASSOCIATED(OP_cache%A2O_OP(I_op, I_obs_r)%p)) THEN
                    IF (SPH) THEN
                        ALLOCATE( D2O_OP_SPH)
                        OP_cache%A2O_OP(I_op, I_obs_r)%p=>D2O_OP_SPH
                    ELSE
                        ALLOCATE( D2O_OP_CART)
                        OP_cache%A2O_OP(I_op, I_obs_r)%p=>D2O_OP_CART
                    ENDIF
                    RETURN
                ENDIF

                SELECT TYPE (p_tmp=> OP_cache%A2O_OP&
                    (I_op, I_obs_r)%p )
                TYPE IS (OPERATOR_D2O)
                    D2O_OP_SPH=>p_tmp
                TYPE IS (OPERATOR_D2O_CART)
                    D2O_OP_CART=>p_tmp
                CLASS DEFAULT
                    STOP 222
                ENDSELECT
            ENDIF
        ELSEIF (ALLOCATED(OP_cache%S2O_OP)) THEN
            USE_CACHED_OP=.TRUE.
            IF (.NOT. ASSOCIATED(OP_cache%S2O_OP(OP_HASH_FREQ, I_obs_r)%p)) THEN
                IF (SPH) THEN
                    ALLOCATE( D2O_OP_SPH)
                    OP_cache%S2O_OP(OP_HASH_FREQ, I_obs_r)%p=>D2O_OP_SPH
                ELSE
                    ALLOCATE( D2O_OP_CART)
                    OP_cache%S2O_OP(OP_HASH_FREQ, I_obs_r)%p=>D2O_OP_CART
                ENDIF
                RETURN
            ENDIF

            IF (.NOT. OP_cache%store_single) I_op=OP_HASH
            SELECT TYPE (p_tmp=> OP_cache%S2O_OP(I_op, I_obs_r)%p )
                TYPE IS (OPERATOR_D2O)
                    D2O_OP_SPH=>p_tmp
                TYPE IS (OPERATOR_D2O_CART)
                    D2O_OP_CART=>p_tmp
                CLASS DEFAULT
                    STOP 222
            ENDSELECT
        ENDIF 

        IF (.NOT. USE_CACHED_OP) THEN
            IF (SPH) THEN
                IF (.NOT. ASSOCIATED(D2O_OP_SPH))  ALLOCATE(D2O_OP_SPH)
            ELSE
                IF (.NOT. ASSOCIATED(D2O_OP_CART))  ALLOCATE(D2O_OP_CART)
            ENDIF
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_S2O_SCALARS(run_data,  A_or_S,  mpi, I_obs_r, OP_HASH, &
            USE_CACHED_OP, D2O_OP, N_loc_max, N_theta_obs)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(IN) :: USE_CACHED_OP
        INTEGER, INTENT(IN) :: I_obs_r, OP_HASH
        TYPE(OPERATOR_D2O), INTENT(INOUT)    :: D2O_OP
        INTEGER, INTENT(INOUT) :: N_loc_max, N_theta_obs


        IF (.NOT. D2O_OP%IE_OP%FFT_IS_DONE .OR. .NOT. USE_CACHED_OP ) THEN 
            CALL PREPARE_OPERATOR(run_data, OP_HASH, A_or_S, I_obs_r,  mpi, USE_CACHED_OP, D2O_OP)
            N_loc_max=D2O_OP%Ntheta_obs_max
            N_theta_obs=SIZE(D2O_OP%theta_obs)
            CALL LOGGER("CALCULATE SCALARS FOR S2O")
            CALL CALCULATE_SCALARS_S2O(run_data, OP_HASH, D2O_OP)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE FINALIZE_S2O_PART(run_data,OP_HASH, J_theta, USE_CACHED_OP,  D2O_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: J_theta(2)
        INTEGER, INTENT(IN) :: OP_HASH 
        LOGICAL, INTENT(IN) :: USE_CACHED_OP

        TYPE (OPERATOR_D2O), INTENT(INOUT)    :: D2O_OP

        IF (.NOT. D2O_OP%IE_OP%FFT_IS_DONE .OR. .NOT. USE_CACHED_OP ) THEN 
            CALL PRINTF_LOG("CALCULATE A2O FOR THETAS BETWEEN: ", &
                RAD2DEG(D2O_OP%theta_obs(J_theta)))
            CALL CALCULATE_S2O_PART(run_data, OP_HASH, D2O_OP, J_theta)

            IF (run_data%Sources(OP_HASH)%dump_tensors) &        
                CALL DUMP_WHOLE_S2O_TENSOR(D2O_OP, "", run_data%solver%OUTPUT_DIR)

            CALL CALC_FFT_OF_TENSOR(D2O_OP)
            CALL CHECK_MEM("D2O TENSOR PART HAS BEEN DONE", D2O_OP%IE_OP%MPI)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_ANOMALOUS_AND_NESTED_FIELDS_SPH(&
            run_data, D2O_OP, K_op, I_obs_r,  E_or_J,&
            Currents_src, Apply_to_EJ, fields, EM_TMP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (OPERATOR_D2O), INTENT(INOUT)    :: D2O_OP
        INTEGER, INTENT(IN) :: K_op, I_obs_r
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) ::&
            Currents_src(:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        TYPE (TMP_EM_FIELDS_SPH), INTENT(INOUT) :: EM_TMP

        IF (I_obs_r==1) THEN
            CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS2(run_data, K_op,&
                fields, EM_TMP, Apply_to_EJ)
        ENDIF

        IF (Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN

            CALL CALCULATE_EM_FIELDS(D2O_OP, fields(K_op)%E_sol_sph,&
                EM_TMP%E_a(K_op)%A, &
                EM_TMP%H_a(K_op)%A, APPLY_TO_FIELD)

            CALL CALCULATE_EM_NESTED_FIELDS(run_data, K_op,  D2O_OP, fields, &
                Currents_src, EM_TMP)

            CALL ADD_FIELDS_FROM_RIM_DOMAIN( run_data,  D2O_OP,  E_or_J,  &
                K_op, EM_TMP)

        ELSEIF (ALLOCATED(E_or_J)) THEN
            CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J(K_op)%J_ext_sph,&
                EM_TMP%E_a(K_op)%A, &
                EM_TMP%H_a(K_op)%A, APPLY_TO_CURRENT)

        ELSE
            STOP "SOMETHING WRONG AT "//__FILE__
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_ANOMALOUS_AND_NESTED_FIELDS_CART(&
            run_data, D2O_OP, K_op,  E_or_J, Currents_src,  Apply_to_EJ, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (OPERATOR_D2O_CART), INTENT(INOUT)    :: D2O_OP
        INTEGER, INTENT(IN) :: K_op
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) ::&
            Currents_src(:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        
        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, K_op, Apply_to_EJ, fields)

        IF (Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN
            CALL CALCULATE_EM_FIELDS( D2O_OP, fields(K_op)%E_sol_cart, &
                fields(K_op)%E_a, fields(K_op)%H_a, Apply_to_EJ)
            CALL CALCULATE_EM_NESTED_FIELDS(run_data, K_op,  D2O_OP, &
               Currents_src, fields)
            CALL ADD_FIELDS_FROM_RIM_DOMAIN( run_data,  D2O_OP,  E_or_J,  K_op, fields)

        ELSEIF (ALLOCATED(E_or_J)) THEN
            CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J(K_op)%J_ext_cart, &
                fields(K_op)%E_n, fields(K_op)%H_n, Apply_to_EJ)

        ELSE
            STOP "SOMETHING WRONG AT "//__FILE__
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_BY_ADJOINT_SPH(D2O_OP, K_op,  I_obs_r,  fields)
        TYPE (OPERATOR_D2O), INTENT(INOUT)    :: D2O_OP
        INTEGER, INTENT(IN) :: K_op, I_obs_r
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE :: E_a_loc(:,:,:), H_a_loc(:,:,:)

        ALLOCATE( E_a_loc(D2O_OP%Ntheta_obs, 1:3,&
            D2O_OP%IE_OP%Domain%Nphi_loc(1):D2O_OP%IE_OP%Domain%Nphi_loc(2) ))

        ALLOCATE( H_a_loc(D2O_OP%Ntheta_obs, 1:3, &
            D2O_OP%IE_OP%Domain%Nphi_loc(1):D2O_OP%IE_OP%Domain%Nphi_loc(2) ))
    
        E_a_loc=RESHAPE(fields(K_op)%E_a(:,:,I_obs_r,:), SHAPE(E_a_loc), ORDER=[2, 1, 3])        
        H_a_loc=RESHAPE(fields(K_op)%H_a(:,:,I_obs_r,:), SHAPE(H_a_loc), ORDER=[2, 1, 3])      

        IF (I_obs_r==1) fields(K_op)%E_bkg_sph=C_ZERO
        CALL APPLY_OPERATOR_S2O_ADJOINT(D2O_OP, E_BASED_SRC,  E_a_loc, fields(K_op)%E_bkg_sph) 
        CALL APPLY_OPERATOR_S2O_ADJOINT(D2O_OP, H_BASED_SRC,  H_a_loc, fields(K_op)%E_bkg_sph) 
    ENDSUBROUTINE

    SUBROUTINE ADD_FIELDS_FROM_RIM_DOMAIN_SPH( run_data,  D2O_OP,  E_or_J,       &
            K_op, EM_TMP)

        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)

        TYPE (OPERATOR_D2O),  INTENT(INOUT)     :: D2O_OP
        INTEGER, INTENT(IN) :: K_op
        TYPE (TMP_EM_FIELDS_SPH), INTENT(INOUT) :: EM_TMP

        COMPLEX(DP), ALLOCATABLE :: E_a_rim(:,:,:), H_a_rim(:,:,:)

        INTEGER ::    I_nested

        IF (ALLOCATED(E_or_J)) THEN
            IF (ALLOCATED(E_or_J(K_op)%J_ext_sph)) THEN

                CALL ALLOCATE_BUFFERS_FOR_TMP_EM_FIELDS(run_data,&
                    K_op, E_a_rim, H_a_rim)

                CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J(K_op)%J_ext_sph, &
                     E_a_rim, H_a_rim, E_or_J(K_op)%is_J)

                CALL ADD_TO(EM_TMP%E_a(K_op)%A(D2O_OP%Ntheta_obs_loc(1):&
                    D2O_OP%Ntheta_obs_loc(2),:,:), &
                    E_a_rim(D2O_OP%Ntheta_obs_loc(1):D2O_OP%Ntheta_obs_loc(2),:,:))

                CALL ADD_TO(EM_TMP%H_a(K_op)%A(D2O_OP%Ntheta_obs_loc(1):&
                    D2O_OP%Ntheta_obs_loc(2),:,:), &
                    H_a_rim(D2O_OP%Ntheta_obs_loc(1):D2O_OP%Ntheta_obs_loc(2),:,:))

                IF ( ALLOCATED(run_data%NIE_DATA)) THEN
                    DO I_nested=1, SIZE(run_data%NIE_DATA)

                        CALL ADD_TO(&
                            EM_TMP%E_a_nested(I_nested, K_op)%A&
                            (D2O_OP%Ntheta_obs_loc(1):&
                            D2O_OP%Ntheta_obs_loc(2),:,:), &
                            E_a_rim(D2O_OP%Ntheta_obs_loc(1):&
                            D2O_OP%Ntheta_obs_loc(2),:,:))

                        CALL ADD_TO(&
                            EM_TMP%H_a_nested(I_nested, K_op)%A&
                            (D2O_OP%Ntheta_obs_loc(1):&
                            D2O_OP%Ntheta_obs_loc(2),:,:), &
                            H_a_rim(D2O_OP%Ntheta_obs_loc(1):&
                            D2O_OP%Ntheta_obs_loc(2),:,:))

                    ENDDO
                ENDIF
            ENDIF
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE ADD_FIELDS_FROM_RIM_DOMAIN_CART( run_data,  D2O_OP,  E_or_J,&
            K_op, fields)

        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (OPERATOR_D2O_CART),  INTENT(INOUT)     :: D2O_OP
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)
        INTEGER, INTENT(IN) :: K_op
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER ::    I_n
        COMPLEX(DP), ALLOCATABLE :: E_a_rim(:,:,:,:), H_a_rim(:,:,:,:)
        IF (ALLOCATED(E_or_J)) THEN
            IF (ALLOCATED(E_or_J(K_op)%J_ext_cart)) THEN

                CALL ALLOCATE_SAME_SHAPE(fields(K_op)%E_a, E_a_rim)
                CALL ALLOCATE_SAME_SHAPE(fields(K_op)%H_a, H_a_rim)

                CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J(K_op)%J_ext_cart, &
                     E_a_rim, H_a_rim, APPLY_TO_CURRENT)

                CALL ADD_TO(fields(K_op)%E_a, E_a_rim)
                CALL ADD_TO(fields(K_op)%H_a, H_a_rim)

                IF ( ALLOCATED(run_data%NIE_DATA)) THEN
                    DO I_n=1, SIZE(run_data%NIE_DATA)
                        CALL ADD_TO(fields(K_op)%nested(I_n)%E_a_out,&
                            E_a_rim)
                        CALL ADD_TO(fields(K_op)%nested(I_n)%H_a_out,&
                            H_a_rim)
                    ENDDO
                ENDIF
            ENDIF
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE STORE_CALCULATED_EM_FIELDS(run_data,  A_or_S, I_obs_r, OP_HASH, &
            mpi, Apply_to_EJ, EM_TMP, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S
        INTEGER, INTENT(IN) :: I_obs_r, OP_HASH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        TYPE (TMP_EM_FIELDS_SPH), INTENT(IN) :: EM_TMP
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        INTEGER ::  K_op
        INTEGER ::  Ns
        Ns=SIZE(run_data%Sources)

        DO K_op=1, Ns

            IF (IS_NOT_DIST_SOURCE(run_data, K_op,  A_or_S, Apply_to_EJ)) CYCLE
            IF (GET_OP_HASH(run_data, K_op, A_or_S)/=OP_HASH) CYCLE

            CALL STORE_AN_EM_FIELDS(run_data, K_op, I_obs_r, mpi, &
                EM_TMP%E_a(K_op)%A, EM_TMP%H_a(K_op)%A, Apply_to_EJ, fields)

            IF (ALLOCATED(run_data%NIE_DATA) .AND. (Apply_to_EJ .EQV. APPLY_TO_FIELD)  ) THEN
                CALL STORE_NESTED_EM_FIELDS(run_data, K_op,&
                    I_obs_r, mpi,  EM_TMP%E_a_nested(:,K_op),&
                    EM_TMP%H_a_nested(:,K_op),  fields)
            ENDIF
        ENDDO

    ENDSUBROUTINE



    FUNCTION IS_NOT_DIST_SOURCE(run_data, I_src,  A_or_S, Apply_to_EJ) RESULT(RES)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER , INTENT(IN) :: I_src
        LOGICAL, INTENT(IN) :: A_or_S
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        LOGICAL :: RES

        RES=.FALSE.

        IF (run_data%Adjoint_problem) RETURN

        IF (A_or_S  .EQV. SOURCE_IS_NOT_ANOMALY) THEN 
            IF (run_data%Sources(I_src)%src_type/=OUTSIDE_ANOMALY_SOURCE) THEN
                RES=.TRUE.
            ENDIF
        ELSEIF (Apply_to_EJ .EQV. APPLY_TO_CURRENT) THEN
            IF (run_data%Sources(I_src)%src_type/=INSIDE_ANOMALY_SOURCE) THEN
                RES=.TRUE.
            ENDIF
        ENDIF
    ENDFUNCTION


    SUBROUTINE CALCULATE_EM_NESTED_FIELDS_SPH(run_data, K_op,  D2O_OP,&
            fields, Currents_src, EM_TMP, SINGLE)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: K_op
        TYPE (OPERATOR_D2O), INTENT(INOUT)  :: D2O_OP
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) ::&
            Currents_src(:)
        TYPE (TMP_EM_FIELDS_SPH), INTENT(INOUT) :: EM_TMP
        LOGICAL, OPTIONAL, INTENT(IN):: SINGLE
        INTEGER :: I_nested, KK
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: Ea2(:,:,:), Ha2(:, :, :)
        LOGICAL :: inside_src
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN
        inside_src=run_data%Sources(K_op)%src_type==INSIDE_ANOMALY_SOURCE
        IF (PRESENT(SINGLE)) THEN
            IF (SINGLE) THEN
                KK=1
                CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(&
                    run_data, K_op, &
                    fields, EM_TMP, SINGLE)
            ELSE
                CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(&
                    run_data, K_op, &
                    fields, EM_TMP)
                KK=K_op
            ENDIF 
        ELSE
            CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(&
                run_data, K_op, &
                fields, EM_TMP)
            KK=K_op
        ENDIF


        IF (.NOT. ALLOCATED(fields(K_op)%nested)) THEN
            ALLOCATE(fields(K_op)%nested(SIZE(run_data%NIE_DATA)))
        ENDIF
        IF (inside_src) THEN
            CALL ALLOCATE_SAME_SHAPE(EM_TMP%E_a_nested(1, KK)%A, Ea2)
            CALL ALLOCATE_SAME_SHAPE(EM_TMP%H_a_nested(1, KK)%A, Ha2)
        ENDIF

        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%SPH_Anomaly, TMP)

        DO I_nested=1, SIZE(run_data%NIE_DATA)
            CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested,&
                fields(K_op), TMP)
            CALL CALCULATE_EM_FIELDS(D2O_OP, TMP,&
                EM_TMP%E_a_nested(I_nested, KK)%A, &
                EM_TMP%H_a_nested(I_nested, KK)%A,  APPLY_TO_FIELD )
            IF (inside_src) THEN
                CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested,&
                    fields(K_op), TMP, Currents_src(K_op)%J_ext_sph)
                CALL CALCULATE_EM_FIELDS(D2O_OP, TMP,&
                    Ea2, Ha2,  APPLY_TO_CURRENT )
                CALL ADD_TO(EM_TMP%E_a_nested(I_nested, KK)%A, Ea2)
                CALL ADD_TO(EM_TMP%H_a_nested(I_nested, KK)%A, Ha2)
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_NESTED_FIELDS_CART(run_data, K_op,  D2O_OP, &
           Currents_src, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: K_op
        TYPE (OPERATOR_D2O_CART), INTENT(INOUT)  :: D2O_OP
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) ::&
            Currents_src(:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I_n
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:,:,:,:)
        LOGICAL :: inside_src
        COMPLEX(DP), ALLOCATABLE :: Ea2(:,:,:,:), Ha2(:, :, :,:)
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (.NOT. ALLOCATED(fields(K_op)%nested)) THEN
            ALLOCATE(fields(K_op)%nested(SIZE(run_data%NIE_DATA)))
        ENDIF

        CALL ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER(run_data, K_op, fields)


        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, TMP)

        inside_src=run_data%Sources(K_op)%src_type==INSIDE_ANOMALY_SOURCE
        IF (inside_src) THEN
            CALL ALLOCATE_SAME_SHAPE(fields(K_op)%nested(1)%E_a_out, &
                Ea2)
            CALL ALLOCATE_SAME_SHAPE(fields(K_op)%nested(1)%H_a_out, &
                Ha2)
        ENDIF

        DO I_n=1, SIZE(run_data%NIE_DATA)

            CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_n,&
                fields(K_op), TMP)
            CALL CALCULATE_EM_FIELDS( D2O_OP, TMP, &
                fields(K_op)%nested(I_n)%E_a_out, &
                fields(K_op)%nested(I_n)%H_a_out, &
                APPLY_TO_FIELD)
            IF (inside_src) THEN
                CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_n,&
                    fields(K_op), TMP, Currents_src(K_op)%J_ext_cart)
                CALL CALCULATE_EM_FIELDS(D2O_OP, TMP,&
                    Ea2, Ha2,  APPLY_TO_CURRENT )
                CALL ADD_TO(fields(K_op)%nested(I_n)%E_a_out, Ea2)
                CALL ADD_TO(fields(K_op)%nested(I_n)%H_a_out, Ha2)
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ZERIFY_FIELD_IN_LOCAL_DOMAIN_SPH(run_data, I_nested,&
            fields, E0, J_ext)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: fields
        COMPLEX(DP),  INTENT(INOUT) :: E0(:,:,:, &
            run_data%SPH_Anomaly%Nphi_loc(1):)
        COMPLEX(DP), INTENT(IN), OPTIONAL :: J_ext(:, :, :, :)
        INTEGER ::  Nphi1, Nphi2
        INTEGER :: Iphi, Ic, Itheta, Ir
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (PRESENT(J_ext)) THEN
            E0=J_ext
        ELSE
            E0=fields%E_sol_sph
        ENDIF
        ASSOCIATE(Nr=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Ntheta=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Nphi1=MAX(run_data%SPH_Anomaly%Nphi_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Nphi2=MIN(run_data%SPH_Anomaly%Nphi_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))
            
            DO Iphi=Nphi1, Nphi2
                DO  Ic=E_THETA, E_R
                    DO Itheta=Ntheta(1), Ntheta(2) 
                        DO Ir=Nr(1), Nr(2)
                            E0(Ir, Itheta, Ic, Iphi)=C_ZERO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ZERIFY_FIELD_IN_LOCAL_DOMAIN_CART(run_data, I_nested, &
            fields, E0, J_ext)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: fields
        COMPLEX(DP),  INTENT(INOUT) :: E0(1:, 1:, 0:, 0:, 0:, 1:, &
            run_data%CART_Anomaly%Ny_loc(1):)
        COMPLEX(DP), INTENT(IN), OPTIONAL :: J_ext(:, :, :, :, :, :, :)
        INTEGER ::  Ny1, Ny2
        INTEGER :: Iy, Ic, Ix, Iz, Jz, Jx, Jy
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (PRESENT(J_ext)) THEN
            E0=J_ext
        ELSE
            E0=fields%E_sol_cart
        ENDIF
        ASSOCIATE(Nz=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Nx=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Ny1=MAX(run_data%CART_Anomaly%Ny_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Ny2=MIN(run_data%CART_Anomaly%Ny_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))

            DO Iy=Ny1, Ny2
                DO Ix=Nx(1), Nx(2) 
                    DO Jy=0, UBOUND(E0,5)
                        DO Jx=0, UBOUND(E0,4)
                            DO Jz=0, UBOUND(E0,3)
                                DO  Ic=E_THETA, E_R
                                    DO Iz=Nz(1), Nz(2)
                                        E0(Iz, Ic, Jz, Jx, Jy,  Ix, Iy)=C_ZERO
                                    ENDDO
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CUT_FIELD_WRT_LOCAL_DOMAIN_SPH(run_data, I_nested, E_in, E_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        COMPLEX(DP),  INTENT(IN) :: E_in(1:,1:,1:, &
            run_data%SPH_Anomaly%Nphi_loc(1):)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_out(:,:,:,:)
        INTEGER ::  Nphi1, Nphi2
        INTEGER :: Iphi, Ic, Itheta, Ir
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (ALLOCATED(E_out)) DEALLOCATE(E_out)

        ASSOCIATE(Nr=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Ntheta=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Nphi1=MAX(run_data%SPH_Anomaly%Nphi_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Nphi2=MIN(run_data%SPH_Anomaly%Nphi_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))

            CALL ALLOCATE_E_LOC_PLUS_DOM_SPH(run_data, I_nested,  E_out)


            DO Iphi=Nphi1, Nphi2
                DO  Ic=E_THETA, E_R
                    DO Itheta=Ntheta(1), Ntheta(2) 
                        DO Ir=Nr(1), Nr(2)
                            E_out(Ir, Itheta, Ic, Iphi)=&
                                E_in(Ir, Itheta, Ic, Iphi)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CUT_FIELD_WRT_LOCAL_DOMAIN_CART(run_data, I_nested, E_in, E_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        COMPLEX(DP),  INTENT(IN) :: E_in(1:,1:,0:,0:,0:,1:,run_data%CART_Anomaly%Ny_loc(1):)
        COMPLEX(DP),  ALLOCATABLE, INTENT(INOUT) :: E_out(:,:,:,:,:,:,:)
        INTEGER ::  Ny(2)
        INTEGER :: Iy, Ic, Ix, Iz, Jz, Jx, Jy
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (ALLOCATED(E_out)) DEALLOCATE(E_out)
        ASSOCIATE(Nz=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Nx=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Ny(1)=MAX(run_data%CART_Anomaly%Ny_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Ny(2)=MIN(run_data%CART_Anomaly%Ny_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))

            CALL ALLOCATE_E_LOC_PLUS_DOM_CART(run_data, I_nested, E_in, E_out)

            DO Iy=Ny(1), Ny(2)
                DO Ix=Nx(1), Nx(2) 
                    DO Jy=0, UBOUND(E_out,5)
                        DO Jx=0, UBOUND(E_out,4)
                            DO Jz=0, UBOUND(E_out,3)
                                DO  Ic=E_THETA, E_R
                                    DO Iz=Nz(1), Nz(2)
                                        E_out(Iz, Ic, Jz, Jx, Jy,  Ix, Iy)=&
                                            E_in(Iz, Ic, Jz, Jx, Jy,  Ix, Iy)
                                    ENDDO
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GET_RIM_CURRENTS_FULL_DOMAIN_SPH(run_data, I_nested, E_in,&
            A2A_OP, J_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        COMPLEX(DP),  INTENT(IN) :: E_in(1:,1:,1:, &
            run_data%SPH_Anomaly%Nphi_loc(1):)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: J_out(:,:,:,:)
        INTEGER ::  Nphi1, Nphi2
        INTEGER :: Iphi, Ic, Itheta, Ir
        LOGICAL :: proj_as_E

        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (ALLOCATED(J_out)) DEALLOCATE(J_out)

        proj_as_E=run_data%NIE_DATA(I_nested)%project_as_E
        ASSOCIATE(Nr=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Ntheta=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom, &
                Nr_loc=>run_data%NIE_DATA(I_nested)%Nr_loc_dom,&
                Ntheta_loc=>run_data%NIE_DATA(I_nested)%Ntheta_loc_dom,&
                Nphi_loc=>run_data%NIE_DATA(I_nested)%Nphi_loc_dom&
                )

            Nphi1=MAX(run_data%SPH_Anomaly%Nphi_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Nphi2=MIN(run_data%SPH_Anomaly%Nphi_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))


            CALL ALLOCATE_E_LOC_PLUS_DOM_SPH(run_data, I_nested,  J_out)

            IF ( .NOT. proj_as_E) THEN
                DO Iphi=Nphi1, Nphi2
                    DO  Ic=E_THETA, E_R
                        DO Itheta=Ntheta(1), Ntheta(2) 
                            DO Ir=Nr(1), Nr(2)
                                IF (INSIDE_LOCAL_DOMAIN(&
                                    run_data%NIE_DATA(I_nested), Ir,&
                                    Itheta, Iphi)) THEN
                                    J_out(Ir, Itheta, Ic, Iphi)=C_ZERO
                                ELSE 
                                    J_out(Ir, Itheta, Ic, Iphi)=&
                                        E_in(Ir, Itheta, Ic, Iphi)&
                                        *GET_DSIG(A2A_OP, Ir, Itheta, Iphi)
                                ENDIF
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO

            ELSE
                DO Iphi=Nphi1, Nphi2
                    DO  Ic=E_THETA, E_R
                        DO Itheta=Ntheta(1), Ntheta(2) 
                            DO Ir=Nr(1), Nr(2)
                                J_out(Ir, Itheta, Ic, Iphi)=&
                                    E_in(Ir, Itheta, Ic, Iphi)
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GET_RIM_CURRENTS_FULL_DOMAIN_CART(run_data, I_nested,&
            E_in, A2A_OP, J_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        COMPLEX(DP),  INTENT(IN) :: E_in(1:,1:,0:,0:,0:,1:, &
            run_data%CART_Anomaly%Ny_loc(1):)
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP),  ALLOCATABLE, INTENT(INOUT) :: J_out(:,:,:,:,:,:,:)
        INTEGER ::  Ny(2)
        INTEGER :: Iy, Ic, Ix, Iz, Jz, Jx, Jy
        REAL(DP) :: sigb, dsig
        LOGICAL :: project_as_E
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (ALLOCATED(J_out)) DEALLOCATE(J_out)
        project_as_E=run_data%NIE_DATA(I_nested)%project_as_E
        ASSOCIATE(Nz=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Nx=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Ny(1)=MAX(run_data%CART_Anomaly%Ny_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Ny(2)=MIN(run_data%CART_Anomaly%Ny_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))

            CALL ALLOCATE_E_LOC_PLUS_DOM_CART(run_data, I_nested, E_in,&
                J_out)
            J_out=C_ZERO
            IF ( .NOT. project_as_E) THEN
                DO Iy=Ny(1), Ny(2);  DO Ix=Nx(1), Nx(2);  DO Iz=Nz(1), Nz(2)
                    IF ( .NOT. INSIDE_LOCAL_DOMAIN(run_data%NIE_DATA(I_nested),&
                        Iz, Ix, Iy)) THEN
                        sigb=REAL(GET_SIGB(A2A_OP, Iz), DP)
                        dsig=run_data%siga(Iz, Ix, Iy)-sigb
                        DO Jy=0, UBOUND(E_in,5); DO Jx=0, UBOUND(E_in,4)
                            DO Jz=0, UBOUND(E_in,3)
                                DO  Ic=E_THETA, E_R
                                    J_out(Iz, Ic, Jz, Jx, Jy,&
                                        Ix, Iy)=&
                                        E_in(Iz, Ic, Jz, Jx, Jy, &
                                        Ix, Iy)*dsig
                                ENDDO
                            ENDDO
                        ENDDO; ENDDO
                    ENDIF
                ENDDO; ENDDO; ENDDO
            ELSE
                J_out=E_in
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_E_LOC_PLUS_DOM_SPH(run_data, I_nested,  E_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_out(:,:,:,:)
        INTEGER ::  Nphi1, Nphi2, E_out_BNDS(4,2)
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (ALLOCATED(E_out)) DEALLOCATE(E_out)

        ASSOCIATE(Nr=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Ntheta=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Nphi1=MAX(run_data%SPH_Anomaly%Nphi_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Nphi2=MIN(run_data%SPH_Anomaly%Nphi_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))

            E_out_BNDS(:,1)=[Nr(1), Ntheta(1), E_THETA, Nphi1]
            E_out_BNDS(:,2)=[Nr(2), Ntheta(2), E_R, Nphi2]

            CALL REALLOCATE_IF_SHAPE_DIFFERENT(E_out, E_out_BNDS)
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE ALLOCATE_E_LOC_PLUS_DOM_CART(run_data, I_nested, E_in, E_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        COMPLEX(DP),  INTENT(IN) :: E_in(1:,1:,0:,0:,0:,1:,run_data%CART_Anomaly%Ny_loc(1):)
        COMPLEX(DP),  ALLOCATABLE, INTENT(INOUT) :: E_out(:,:,:,:,:,:,:)
        INTEGER ::  Ny(2), E_out_BNDS(7,2)
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (ALLOCATED(E_out)) DEALLOCATE(E_out)

        ASSOCIATE(Nz=>run_data%NIE_DATA(I_nested)%Nr_loc_plus_dom, &
                Nx=>run_data%NIE_DATA(I_nested)%Ntheta_loc_plus_dom)

            Ny(1)=MAX(run_data%CART_Anomaly%Ny_loc(1),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(1))
            Ny(2)=MIN(run_data%CART_Anomaly%Ny_loc(2),&
                run_data%NIE_DATA(I_nested)%Nphi_loc_plus_dom(2))
            E_out_BNDS(:,1)=LBOUND(E_in)
            E_out_BNDS(:,2)=UBOUND(E_in)

            E_out_BNDS(1,:)=Nz
            E_out_BNDS(6,:)=Nx
            E_out_BNDS(7,:)=Ny

            CALL REALLOCATE_IF_SHAPE_DIFFERENT(E_out, E_out_BNDS)
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_SIGMA_BKG(run_data, I_nested, A2A_OP, sig_b )
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        CLASS(*), INTENT(IN) :: A2A_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: sig_b(:)
        INTEGER ::   SIG_BNDS(1,2)
        INTEGER ::  Ir

        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN


        ASSOCIATE( &
                Nr_loc=>run_data%NIE_DATA(I_nested)%Nr_loc_dom&
                )

            SIG_BNDS(:,1)=[Nr_loc(1)]
            SIG_BNDS(:,2)=[Nr_loc(2)]

            CALL REALLOCATE_IF_SHAPE_DIFFERENT(sig_b, SIG_BNDS)

            SELECTTYPE (A2A_OP)
                TYPE IS (OPERATOR_D2D_MATCH)
                    DO Ir=Nr_loc(1), Nr_loc(2)
                        sig_b(Ir)=GET_SIGB(A2A_OP, Ir)
                    ENDDO
                TYPE IS (OPERATOR_D2D_MATCH_CART)
                    DO Ir=Nr_loc(1), Nr_loc(2)
                        sig_b(Ir)=GET_SIGB(A2A_OP, Ir)
                    ENDDO
                CLASS DEFAULT
                    STOP 222
            ENDSELECT

        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES(run_data,  mpi, SRC_HASH, &
            OP_cache,   Currents, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns
        IF ( .NOT. run_data%solver%SOLVE_EQUATION ) RETURN

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED(fields)) THEN
            ALLOCATE(fields(SIZE(run_data%Sources)))
        ELSEIF (run_data%USE_PRESTORED_NORMAL_FIELDS) THEN
            RETURN
        ENDIF

        IF (run_data%solver%SPHERICAL) THEN
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SHS(run_data, SRC_HASH, &
                fields)
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SECS_SPH(run_data, mpi,&
                SRC_HASH, Currents, fields)
#ifndef new_sph_mt 
            CALL CALCULATE_E_BKG_FOR_ALL_TIPPERS_SOURCES(run_data, mpi,&
                SRC_HASH, fields)
#else
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SPH_MT_SPH(run_data, mpi,&
                SRC_HASH, fields)
#endif
        ELSE
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_MT(run_data, SRC_HASH,&
                fields)
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SHS_CART(run_data,&
                SRC_HASH, fields)
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SECS_CART(run_data, mpi,&
                SRC_HASH, Currents, fields)
#ifdef new_sph_mt 
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SPH_MT_CART(run_data, mpi,&
                SRC_HASH,  fields)
#endif
        ENDIF

        CALL CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES(run_data, mpi,&
            SRC_HASH,  Currents,  OP_cache, fields)
        CALL CHECK_MEM(" BEFORE STORAGE", mpi)


        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type==RHS_SOURCE) THEN
                !CALL LOAD_AND_CHECK_E_bkg_RHS(run_data, I, mpi, fields(I))
                CALL LOGGER("RHS IS UNSUPPORTED")
                CALL FINALIZE_GEMMIE()
                STOP 44
            ELSEIF(run_data%Sources(I)%src_type==INSIDE_ANOMALY_SOURCE) THEN
                IF (.NOT. ALLOCATED(Currents)) ALLOCATE(Currents(Ns))
                CALL LOAD_VECTOR_FIELD(run_data, I, mpi, SOURCE_IS_ANOMALY, Currents(I))
                CALL ALLOCATE_E_BKG(run_data, I, fields)
            ENDIF
        ENDDO

        DO I=1, Ns

            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            CALL SAVE_IE_BKG_TO_DISK(run_data, I, mpi, fields(I))
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SHS(run_data, SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        TYPE (BACKGROUND_TYPE) :: bkg
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%work_bkg

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=SHS_SOURCE) CYCLE
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            CALL  CALCULATE_RHS_FOR_IE_BY_SH_COEFFS(bkg, run_data%SPH_Anomaly,&
                run_data%Sources(I)%shs_coeffs,  fields(I)%E_bkg_sph)
        ENDDO

    ENDSUBROUTINE
    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SECS_SPH(run_data, mpi, SRC_HASH, Currents, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE(SECS_SOURCE_TYPE) :: SECS_src
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%work_bkg

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=SECS_SOURCE) CYCLE
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)

            IF (ALLOCATED(Currents)) THEN
                SELECTTYPE(SECS=>Currents(I)%J_by_eq)
                    TYPE IS (SECS_SOURCE_TYPE)
                        CALL CALCULATE_RHS_FOR_IE_SECS_SRC(bkg, run_data%SPH_Anomaly,&
                            SECS,  fields(I)%E_bkg_sph)
                ENDSELECT
            ELSE
                CALL READ_SECS_DATA(run_data%Sources(I)%Source_Data_fn, &
                    SECS_src, mpi)
                CALL CALCULATE_RHS_FOR_IE_SECS_SRC(bkg, run_data%SPH_Anomaly,&
                    SECS_src,  fields(I)%E_bkg_sph)
            ENDIF

        ENDDO

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SPH_MT_SPH(run_data, mpi,  SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE(SPH_MT_1D_DATA_SCALARS) :: SPH_MT
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%work_bkg

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=SPHERICAL_MT_SOURCE) CYCLE
            SPH_MT%theta_p=DEG2RAD(run_data%Sources(I)%Currents_Data%pole_theta)
            SPH_MT%phi_p=DEG2RAD(run_data%Sources(I)%Currents_Data%pole_phi)
            SPH_MT%mpi=mpi
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            CALL CALCULATE_RHS_FOR_IE_SPH_MT_SRC(bkg, run_data%Sph_Anomaly,&
                SPH_MT,  fields(I)%E_bkg_sph)

        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SECS_CART(run_data, mpi, SRC_HASH, Currents, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE(SECS_SOURCE_TYPE) :: SECS_src
        TYPE(PROJ_SUB ) :: PROJ
        TYPE(PROJ_DATA_TYPE) :: pr_data
        LOGICAL :: data_loaded
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%bkg_sph

        data_loaded=.FALSE.
        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=SECS_SOURCE) CYCLE
            IF (.NOT. data_loaded) THEN
                CALL LOAD_PROJ_DATA(run_data%input_data, pr_data)
                CALL READ_PROJECTION_DATA(pr_data, PROJ)
                IF (ABS(PROJ%add_data(1)) <TINY(R_ZERO)) THEN
                    PROJ%add_data(1)=run_data%bkg_sph%MainSphereRadius
                ENDIF
            ENDIF 
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            IF (ALLOCATED(Currents)) THEN
                SELECTTYPE(SECS=>Currents(I)%J_by_eq)
                    TYPE IS (SECS_SOURCE_TYPE)
                        CALL CALCULATE_RHS_FOR_IE_SECS_SRC(bkg, run_data%Cart_Anomaly,&
                            PROJ,  SECS,  fields(I)%E_bkg_cart)
                ENDSELECT
            ELSE
                CALL READ_SECS_DATA(run_data%Sources(I)%Source_Data_fn, &
                    SECS_src, mpi)
                CALL CALCULATE_RHS_FOR_IE_SECS_SRC(bkg, run_data%Cart_Anomaly,&
                   PROJ,  SECS_src,  fields(I)%E_bkg_cart)
            ENDIF

        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SPH_MT_CART(run_data, mpi,  SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE(PROJ_SUB ) :: PROJ
        TYPE(PROJ_DATA_TYPE) :: pr_data
        LOGICAL :: data_loaded
        TYPE(SPH_MT_1D_DATA_SCALARS) :: SPH_MT
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%bkg_sph

        data_loaded=.FALSE.
        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=SPHERICAL_MT_SOURCE) CYCLE
            IF (.NOT. data_loaded) THEN
                CALL LOAD_PROJ_DATA(run_data%input_data, pr_data)
                CALL READ_PROJECTION_DATA(pr_data, PROJ)
                IF (ABS(PROJ%add_data(1)) <TINY(R_ZERO)) THEN
                    PROJ%add_data(1)=run_data%bkg_sph%MainSphereRadius
                ENDIF
            ENDIF 
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            SPH_MT%theta_p=DEG2RAD(run_data%Sources(I)%Currents_Data%pole_theta)
            SPH_MT%phi_p=DEG2RAD(run_data%Sources(I)%Currents_Data%pole_phi)
            SPH_MT%mpi=mpi
            CALL CALCULATE_RHS_FOR_IE_SPH_MT_SRC(bkg, run_data%Cart_Anomaly,&
                PROJ,  SPH_MT,  fields(I)%E_bkg_cart)
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SHS_CART(run_data,  SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE(PROJ_SUB ) :: PROJ
        TYPE(PROJ_DATA_TYPE) :: pr_data
        LOGICAL :: data_loaded
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%bkg_sph

        data_loaded=.FALSE.
        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=SHS_SOURCE) CYCLE
            IF (.NOT. data_loaded) THEN
                CALL LOAD_PROJ_DATA(run_data%input_data, pr_data)
                CALL READ_PROJECTION_DATA(pr_data, PROJ)
                IF (ABS(PROJ%add_data(1)) <TINY(R_ZERO)) THEN
                    PROJ%add_data(1)=run_data%bkg_sph%MainSphereRadius
                ENDIF
            ENDIF 
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            CALL CALCULATE_RHS_FOR_IE_SHS_SRC(bkg, run_data%Cart_Anomaly,&
                PROJ, run_data%Sources(I)%shs_coeffs, fields(I)%E_bkg_cart)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_MT(run_data, SRC_HASH, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns 
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            IF (run_data%Sources(I)%src_type/=MT_PX_SOURCE .AND. run_data%Sources(I)%src_type/=MT_PY_SOURCE) CYCLE
            CALL ALLOCATE_E_BKG(run_data, I, fields)
            CALL CALCULATE_MT_RHS(run_data, I,  fields(I)%E_bkg_cart)

        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES(run_data,  mpi, SRC_HASH, Currents, OP_cache, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        TYPE (OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        TYPE (FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        TYPE (OPERATOR_D2D), POINTER       :: D2D_OP_SPH
        TYPE (OPERATOR_D2D_CART), POINTER       :: D2D_OP_CART
        
        INTEGER :: I_src
        INTEGER ::   Ns
        INTEGER :: OP_HASH, PREV_HASH, OP_HASH_FREQ
        LOGICAL :: USE_CACHED_OP
        Ns=SIZE(run_data%Sources)
        PREV_HASH=-1
        D2D_OP_SPH=>NULL()
        D2D_OP_CART=>NULL()
        USE_CACHED_OP=.FALSE.
        ALL_SOURCES: DO I_src=1, Ns

            IF (run_data%Sources(I_src)%src_type/=OUTSIDE_ANOMALY_SOURCE) CYCLE ALL_SOURCES
            OP_HASH=GET_OP_HASH(run_data, I_src, SOURCE_IS_NOT_ANOMALY)
            OP_HASH_FREQ=GET_OP_HASH(run_data, I_src)
            IF (SRC_HASH>0 .AND. OP_HASH_FREQ/=SRC_HASH) CYCLE ALL_SOURCES
            IF (OP_HASH==PREV_HASH) CYCLE ALL_SOURCES
            PREV_HASH=OP_HASH

            IF (ALLOCATED(OP_cache%S2A_OP)) THEN
                USE_CACHED_OP=.TRUE.
                IF ( .NOT. ASSOCIATED(OP_cache%S2A_OP(OP_HASH)%p)) THEN
                    IF (run_data%solver%SPHERICAL) THEN
                        ALLOCATE(D2D_OP_SPH)
                        OP_cache%S2A_OP(OP_HASH)%p=>D2D_OP_SPH
                    ELSE
                        ALLOCATE(D2D_OP_CART)
                        OP_cache%S2A_OP(OP_HASH)%p=>D2D_OP_CART
                    ENDIF
                ELSE
                    SELECTTYPE (p_tmp=>OP_cache%S2A_OP(OP_HASH)%p)
                        TYPE IS (OPERATOR_D2D)
                            D2D_OP_SPH=>p_tmp
                        TYPE IS (OPERATOR_D2D_CART)
                            D2D_OP_CART=>p_tmp
                        CLASS DEFAULT
                            STOP 222
                    ENDSELECT
                ENDIF
            ELSEIF (run_data%solver%SPHERICAL) THEN
                ALLOCATE(D2D_OP_SPH)
            ELSE
                ALLOCATE(D2D_OP_CART)
            ENDIF

            IF (run_data%solver%SPHERICAL) THEN
                CALL CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES_SPH(run_data, USE_CACHED_OP, &
                    D2D_OP_SPH,  mpi,    Currents, OP_HASH, fields)
                IF (.NOT. USE_CACHED_OP)  CALL REWIND_IE_OP(D2D_OP_SPH)
            ELSE
                CALL CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES_CART(run_data, D2D_OP_CART,  mpi, &
                    Currents, OP_HASH, fields)
                IF (.NOT. USE_CACHED_OP)  CALL REWIND_IE_OP(D2D_OP_CART)
            ENDIF

        ENDDO ALL_SOURCES

        IF (ASSOCIATED(D2D_OP_SPH)) THEN 
            IF (.NOT. USE_CACHED_OP)   CALL DEALLOCATE_FFT_BUFFERS(D2D_OP_SPH)
            CALL DEALLOCATE_SCALARS(D2D_OP_SPH)
            IF (.NOT. USE_CACHED_OP)   DEALLOCATE(D2D_OP_SPH)
        ELSEIF (.NOT. USE_CACHED_OP .AND. ASSOCIATED(D2D_OP_CART))   THEN
            CALL DEALLOCATE_S2A_CART(D2D_OP_CART)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES_SPH(run_data, USE_CACHED_OP, D2D_OP,  mpi, &
            Currents, OP_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: USE_CACHED_OP
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: D2D_OP
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        INTEGER, INTENT(IN) :: OP_HASH
        TYPE (FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE ::  E_loc(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE :: J_ext_sph(:,:,:,:)

        INTEGER :: K_op
        INTEGER :: J_theta(2), N_loc_max, Ns
        INTEGER :: N_theta_obs, N
        Ns=SIZE(run_data%Sources)

        IF ( .NOT. D2D_OP%IE_OP%FFT_IS_DONE) THEN
            CALL PRINTF_LOG("Start S2A calculation for source:", OP_HASH)

            CALL PREPARE_OPERATOR(run_data, OP_HASH, mpi, USE_CACHED_OP, D2D_OP)

            CALL LOGGER("CALCULATE SCALARS FOR S2A")
            CALL CALCULATE_SCALARS_S2A(run_data, OP_HASH, D2D_OP)
        ENDIF

        N_loc_max=D2D_OP%N_theta_recv_max
        N_theta_obs=D2D_OP%Recv%Ntheta

        J_theta(1)=1
        J_theta(2)=N_loc_max

        ALLOCATE (E_loc(run_data%SPH_Anomaly%Nr, N_loc_max, E_THETA:E_R, &
            D2D_OP%Src%Nphi_loc(1): D2D_OP%Src%Nphi_loc(2)))


        THETAS: DO WHILE(J_theta(1)<=N_theta_obs)
            N=J_theta(2)-J_theta(1)+1

            IF ( .NOT. D2D_OP%IE_OP%FFT_IS_DONE) THEN
                CALL PRINTF_LOG("CALCULATE S2A FOR THETAS BETWEEN: ", &
                    RAD2DEG(D2D_OP%IE_OP%GRID_LAT%thetas_obs(J_theta)))

                CALL CALCULATE_S2A_PART(run_data, OP_HASH, D2D_OP, J_theta)

                IF (run_data%Sources(OP_HASH)%dump_tensors) &        
                    CALL DUMP_WHOLE_S2A_TENSOR(D2D_OP, "", run_data%solver%OUTPUT_DIR)

                CALL CALC_FFT_OF_TENSOR(D2D_OP)

                CALL CHECK_MEM("D2D TENSOR PART HAS BEEN DONE", D2D_OP%IE_OP%MPI)
            ENDIF

            IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

            DO K_op=1, Ns
                IF (run_data%Sources(K_op)%src_type/=OUTSIDE_ANOMALY_SOURCE) CYCLE 
                IF (GET_OP_HASH(run_data, K_op, SOURCE_IS_NOT_ANOMALY)/=OP_HASH) CYCLE

                IF (ALLOCATED( Currents)) THEN
                    CALL APPLY_OPERATOR_S2A(D2D_OP, Currents(K_op)%J_ext_sph, E_loc(:,1:N,:,:))
                ELSE
                    CALL LOAD_VECTOR_FIELD(run_data, K_op, mpi,&
                        SOURCE_IS_NOT_ANOMALY, J_ext_sph)
                    CALL APPLY_OPERATOR_S2A(D2D_OP, J_ext_sph, E_loc(:,1:N,:,:))
                ENDIF
                
                IF (J_theta(1)==1) THEN
                    CALL ALLOCATE_E_BKG(run_data, K_op, fields)
                ENDIF

                IF (run_data%SPH_Anomaly%Nphi==D2D_OP%Src%Nphi) THEN
                    fields(K_op)%E_bkg_sph(:, J_theta(1):J_theta(2),:,:)=E_loc(:,1:N,:,:)
                ELSE
                    CALL REBALANCE_ARRAY_SUBSECTION(E_loc(:,1:N,:,:), &
                        D2D_OP%Nphi_recv_ind, mpi,&
                        fields(K_op)%E_bkg_sph(:, J_theta(1):J_theta(2),:,:))
                ENDIF

            ENDDO

            J_theta(1)=J_theta(2)+1
            J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
            D2D_OP%IE_OP%FFT_IS_DONE=J_theta(1)>N_theta_obs
        ENDDO THETAS

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES_CART(run_data, D2D_OP,  mpi, &
            Currents, OP_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (OPERATOR_D2D_CART), INTENT(INOUT) :: D2D_OP
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        INTEGER, INTENT(IN) :: OP_HASH
        TYPE (FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        INTEGER :: K_op
        INTEGER ::  Ns

        Ns=SIZE(run_data%Sources)
        IF ( .NOT. D2D_OP%IS_COMPUTED) THEN
            CALL PRINTF_LOG("Start S2A calculation for source:", OP_HASH)

            CALL CREATE_S2A_OPERATOR_PGIEM2G(run_data, OP_HASH, mpi, D2D_OP)
            CALL CHECK_MEM("S2A TENSOR  HAS BEEN DONE", D2D_OP%mpi)
        ENDIF


        DO K_op=1, Ns
            IF (run_data%Sources(K_op)%src_type/=OUTSIDE_ANOMALY_SOURCE) CYCLE 
            IF (GET_OP_HASH(run_data, K_op, SOURCE_IS_NOT_ANOMALY)/=OP_HASH) CYCLE

            CALL ALLOCATE_E_BKG(run_data, K_op, fields)
            IF (ALLOCATED( Currents)) THEN
                CALL APPLY_OPERATOR_S2A_CART(D2D_OP, Currents(K_op)%J_ext_cart, fields(K_op)%E_bkg_cart)
            ELSE
                CALL LOGGER_ERROR("Currents were not loaded")
                CALL FINALIZE_GEMMIE()
                STOP 43
            ENDIF
        ENDDO


    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_TIPPERS_SOURCES(run_data, mpi, SRC_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        INTEGER :: I_src, K_op
        INTEGER :: Ns
        INTEGER :: OP_HASH, PREV_HASH, OP_HASH_FREQ
        TYPE (GREEN_SCALARS_TABLE_TYPE) :: SCALARS
        Ns=SIZE(run_data%Sources)

        PREV_HASH=-1
        ALL_SOURCES: DO I_src=1, Ns

            IF (run_data%Sources(I_src)%src_type/=TIPPERS_SOURCE) CYCLE ALL_SOURCES
            OP_HASH=GET_OP_HASH(run_data, I_src, SOURCE_IS_NOT_ANOMALY)
            OP_HASH_FREQ=GET_OP_HASH(run_data, I_src)
            IF (SRC_HASH>0 .AND. OP_HASH_FREQ/=SRC_HASH) CYCLE ALL_SOURCES

            IF (OP_HASH==PREV_HASH) CYCLE ALL_SOURCES
            PREV_HASH=OP_HASH

            CALL PRINTF_LOG("Start calculations  for tippers source:", OP_HASH)

            CALL SCALARS_FOR_TIPPERS_S2A(run_data, I_src,  mpi, SCALARS)

            DO K_op=1, Ns
                IF (GET_OP_HASH(run_data, K_op, SOURCE_IS_NOT_ANOMALY)/=OP_HASH) CYCLE
                IF (run_data%Sources(K_op)%src_type/=TIPPERS_SOURCE) CYCLE 

                CALL ALLOCATE_E_BKG(run_data, K_op, fields)

                CALL CALCULATE_RHS_FOR_IE_TIPPERS_SRC(run_data, K_op, SCALARS,&
                    fields(K_op)%E_bkg_sph)

            ENDDO

        ENDDO ALL_SOURCES

    ENDSUBROUTINE

    SUBROUTINE SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents_src,&
            Currents_add, SRC_HASH, OP_cache, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents_src(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents_add(:)
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I_src, OP_HASH, K_op, Ns, Nguess

        TYPE (OPERATOR_D2D_MATCH), POINTER :: A2A_SPH
        TYPE (OPERATOR_D2D_MATCH_CART), POINTER :: A2A_CART
        CLASS (*), POINTER :: A2A_OP
        LOGICAL :: DEALLOC_AT_EXIT, REWIND_OP

        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        Ns=SIZE(run_data%Sources)

        A2A_OP=>NULL()
        A2A_SPH=>NULL()
        A2A_CART=>NULL()

        DEALLOC_AT_EXIT=.TRUE.
        ALL_SOURCES: DO I_src=1, Ns
            OP_HASH=run_data%ANOMALY_OP_HASH(I_src)
            IF (OP_HASH/=I_src) CYCLE ALL_SOURCES
            IF (SRC_HASH>0 .AND. OP_HASH/=SRC_HASH) CYCLE ALL_SOURCES

            CALL CREATE_A2A_OPERATOR(run_data, mpi, OP_HASH, OP_cache, &
                A2A_SPH, A2A_CART, A2A_OP, DEALLOC_AT_EXIT )
            REWIND_OP=OP_cache%store_single .OR. DEALLOC_AT_EXIT
            IF (run_data%solver%ONLY_CALC_TENSORS) CYCLE ALL_SOURCES

            DO K_op=1, Ns
                IF (GET_OP_HASH(run_data, K_op)/=OP_HASH) CYCLE

                IF (run_data%Sources(K_op)%src_type==INSIDE_ANOMALY_SOURCE) THEN
                    CALL CALCULATE_E_BKG_BY_INTERNAL_CURRENTS(A2A_OP, K_op, &
                        Currents_src, fields)
                    CALL SAVE_IE_BKG_TO_DISK(run_data, K_op, mpi,&
                        fields(K_op))
                ENDIF
                IF (ALLOCATED(Currents_add)) THEN
                    CALL UPDATE_E_BKG(A2A_OP, K_op, Currents_add, fields)
                    CALL SAVE_IE_BKG_TO_DISK(run_data, K_op, mpi,&
                        fields(K_op))
                ENDIF
                CALL SET_PREVIOUS_SOLUTIONS_AS_GUESS2(run_data, K_op, &
                    fields, Nguess)
                CALL CALCULATE_FIELD_IN_ANOMALY(run_data, A2A_OP, K_op,&
                    Nguess,  fields)

                CALL SAVE_IE_SOLUTION_TO_DISK(run_data, K_op, mpi,&
                    fields(K_op))

                CALL COMPUTE_RHS_FOR_NESTED_DOMAINS(run_data, K_op, &
                    A2A_OP, Currents_src,  fields)

                CALL STORE_NESTED_E_RHS_FROM_CONTAINER(run_data, K_op, mpi,&
                    fields(K_op))
            ENDDO
            CALL REWIND_OPERATOR(A2A_OP, REWIND_OP)
        ENDDO ALL_SOURCES

        IF (DEALLOC_AT_EXIT) THEN
            IF (run_data%solver%SPHERICAL) THEN
                DEALLOCATE(A2A_SPH)
            ELSE 
                CALL DEALLOCATE_A2A_CART(A2A_CART)
            ENDIF
        ENDIF 
    ENDSUBROUTINE
    
    SUBROUTINE SAVE_IE_BKG_TO_DISK(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        IF ( .NOT. run_data%solver%out_prms%SAVE_SOLUTION ) RETURN
        IF ( .NOT. run_data%STORE_TO_DISK ) RETURN

        IF (  run_data%solver%IO_format==GEMMIE_BIN_FORMAT) THEN
            CALL STORE_E_BKG_DUMP_BIN(run_data, I, mpi, fields)
        ELSE
            CALL STORE_E_BKG_HDF5(run_data, I, mpi, fields)
        ENDIF
    ENDSUBROUTINE
    

    SUBROUTINE SAVE_IE_SOLUTION_TO_DISK(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        LOGICAL :: store
        IF ( .NOT. run_data%solver%out_prms%SAVE_SOLUTION ) RETURN
        store= ALLOCATED(run_data%inv_input) .OR. run_data%STORE_TO_DISK

        IF ( .NOT. store) RETURN

        IF (  run_data%solver%IO_format==GEMMIE_BIN_FORMAT) THEN
            CALL STORE_E_SOL_DUMP_BIN(run_data, I, mpi, fields)
        ELSE
            CALL STORE_E_SOL_HDF5(run_data, I, mpi, fields)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CREATE_A2A_OPERATOR_GENERAL(run_data, mpi, OP_HASH, &
            OP_cache, A2A_SPH, A2A_CART, A2A_OP, DEALLOC_AT_EXIT )
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: OP_HASH
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache

        TYPE (OPERATOR_D2D_MATCH), POINTER, INTENT(INOUT) :: A2A_SPH
        TYPE (OPERATOR_D2D_MATCH_CART), POINTER , INTENT(INOUT):: A2A_CART
        CLASS (*), POINTER , INTENT(INOUT):: A2A_OP
        LOGICAL, INTENT(OUT) :: DEALLOC_AT_EXIT
        INTEGER :: I_op

        DEALLOC_AT_EXIT=.TRUE.
        IF (ALLOCATED(OP_cache%A2A_OP)) THEN
            DEALLOC_AT_EXIT=.FALSE.
            IF (OP_cache%store_single) THEN
                I_op=1
            ELSE
                I_op=OP_HASH
            ENDIF
            IF (.NOT. ASSOCIATED(OP_cache%A2A_OP(I_op)%p)) THEN
                IF (run_data%solver%SPHERICAL) THEN
                     ALLOCATE(A2A_SPH)
                     OP_cache%A2A_OP(I_op)%p=>A2A_SPH
                ELSE 
                     ALLOCATE(A2A_CART)
                     OP_cache%A2A_OP(I_op)%p=>A2A_CART
                ENDIF
            ELSE
                SELECTTYPE (p_tmp=> OP_cache%A2A_OP(I_op)%p)
                    TYPE IS (OPERATOR_D2D_MATCH)
                        A2A_SPH=>p_tmp
                    TYPE IS (OPERATOR_D2D_MATCH_CART)
                        A2A_CART=>p_tmp
                    CLASS DEFAULT
                        STOP 222
                ENDSELECT
            ENDIF
        ENDIF

        IF (run_data%solver%SPHERICAL) THEN
            IF ( .NOT. ASSOCIATED(A2A_SPH)) ALLOCATE(A2A_SPH)
            A2A_OP=>A2A_SPH
            CALL CREATE_A2A_OPERATOR(run_data, OP_HASH, mpi, A2A_SPH)
        ELSE 
            IF ( .NOT. ASSOCIATED(A2A_CART)) ALLOCATE(A2A_CART)
            A2A_OP=>A2A_CART
            CALL CREATE_A2A_OPERATOR(run_data, OP_HASH, mpi, A2A_CART)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE UPDATE_E_BKG(A2A_OP, I_op, Currents, fields)
        CLASS (*), POINTER, INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_op
        TYPE (CURRENTS_CONTAINER),  INTENT(IN) :: Currents(:)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        INTEGER :: A2A_TP
        A2A_TP=APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO
        SELECTTYPE (A2A_OP)
            TYPE IS (OPERATOR_D2D_MATCH)
                CALL STORE_SPH_FIELD('BKG_0_SPH', A2A_OP%IE_OP%mpi, &
                    fields(I_op)%E_bkg_sph)
                CALL STORE_SPH_FIELD('BKG_1_SPH', A2A_OP%IE_OP%mpi, &
                    fields(I_op)%E_bkg_add_sph)
                    IF (ALLOCATED(Currents(I_op)%J_ext_sph)) THEN
                    CALL STORE_SPH_FIELD('J_ADD_1_SPH', A2A_OP%IE_OP%mpi, &
                        Currents(I_op)%J_ext_sph)
                        CALL APPLY_OPERATOR_A2A_SPH(A2A_OP, &
                            Currents(I_op)%J_ext_sph,&
                            fields(I_op)%E_bkg_add_sph,&
                            A2A_TP)
                        CALL ADD_TO(fields(I_op)%E_bkg_sph,&
                            fields(I_op)%E_bkg_add_sph)
                    ENDIF
                CALL STORE_SPH_FIELD('BKG_2_SPH', A2A_OP%IE_OP%mpi, &
                    fields(I_op)%E_bkg_add_sph)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                CALL STORE_CART_FIELD('BKG_0_CART', A2A_OP%mpi, &
                    fields(I_op)%E_bkg_cart)
                CALL STORE_CART_FIELD('BKG_1_CART', A2A_OP%mpi, &
                    fields(I_op)%E_bkg_add_cart)
                IF (ALLOCATED(Currents(I_op)%J_ext_cart)) THEN
                    CALL STORE_CART_FIELD('J_ADD_1_CART', A2A_OP%mpi, &
                        Currents(I_op)%J_ext_cart)
                    CALL APPLY_OPERATOR_A2A(A2A_OP,&
                        Currents(I_op)%J_ext_cart,&
                        fields(I_op)%E_bkg_add_cart,&
                        A2A_TP)
                    CALL ADD_TO(fields(I_op)%E_bkg_cart,&
                        fields(I_op)%E_bkg_add_cart)
                ENDIF
                CALL STORE_CART_FIELD('BKG_2_CART', A2A_OP%mpi, &
                    fields(I_op)%E_bkg_add_cart)
            CLASS DEFAULT
            STOP 222
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_BY_INTERNAL_CURRENTS(A2A_OP, I_op, Currents, fields)
        CLASS (*), POINTER, INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_op
        TYPE (CURRENTS_CONTAINER),  INTENT(IN) :: Currents(:)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        SELECTTYPE (A2A_OP)
            TYPE IS (OPERATOR_D2D_MATCH)
                IF (ALLOCATED(Currents(I_op)%J_ext_sph)) THEN
                    CALL APPLY_OPERATOR_A2A_SPH(A2A_OP, Currents(I_op)%J_ext_sph,&
                        fields(I_op)%E_bkg_sph, APPLY_GREENS_TENSOR_TO_CURRENT)
                ENDIF
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                IF (ALLOCATED(Currents(I_op)%J_ext_cart)) THEN
                    CALL APPLY_OPERATOR_A2A(A2A_OP, Currents(I_op)%J_ext_cart,&
                        fields(I_op)%E_bkg_cart, APPLY_GREENS_TENSOR_TO_CURRENT)
                ENDIF
            CLASS DEFAULT
                STOP 222
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE COMPUTE_RHS_FOR_NESTED_DOMAINS(run_data, I_op, A2A_OP,&
           Currents_src, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_op
        CLASS (*), POINTER, INTENT(IN) :: A2A_OP
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents_src(:)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)

        SELECTTYPE (A2A_OP)
            TYPE IS (OPERATOR_D2D_MATCH)
                CALL COMPUTE_RHS_FOR_NESTED_DOMAINS_SPH(&
                    run_data, I_op,  A2A_OP, Currents_src, &
                    fields(I_op))
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                CALL COMPUTE_RHS_FOR_NESTED_DOMAINS_CART(&
                    run_data, I_op,  A2A_OP, Currents_src,&
                    fields(I_op))
            CLASS DEFAULT
                STOP 222
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE COMPUTE_RHS_FOR_NESTED_DOMAINS_SPH(&
            run_data, K_op,  A2A_OP, Currents_src,   fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: K_op
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents_src(:)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields
        INTEGER :: I_nested 
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP2(:,:,:,:)
        LOGICAL :: inside_src

        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (.NOT. ALLOCATED(fields%nested)) THEN
            ALLOCATE(fields%nested(SIZE(run_data%NIE_DATA)))
        ENDIF

        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%SPH_Anomaly, TMP)
        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%SPH_Anomaly, TMP2)

        inside_src=run_data%Sources(K_op)%src_type==INSIDE_ANOMALY_SOURCE
        DO I_nested=1, SIZE(run_data%NIE_DATA)

            CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested, fields, &
                TMP)

            CALL APPLY_OPERATOR_A2A_SPH(A2A_OP, TMP,&
                TMP2, APPLY_GREENS_TENSOR_TO_FIELD)
            
            IF (inside_src) THEN
                CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, &
                    I_nested, fields, &
                    TMP, Currents_src(K_op)%J_ext_sph)
                CALL APPLY_OPERATOR_A2A_SPH(A2A_OP, TMP,&
                    TMP2, APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO)
            ENDIF

            IF (ALLOCATED(fields%E_bkg_add_sph)) THEN
                TMP2=TMP2+fields%E_bkg_add_sph
            ENDIF
            CALL CUT_FIELD_WRT_LOCAL_DOMAIN(run_data, I_nested, TMP2,&
                fields%nested(I_nested)%E_rhs_sph)

            CALL GET_RIM_CURRENTS_FULL_DOMAIN(run_data, I_nested, &
                fields%E_sol_sph, &
                A2A_OP, fields%nested(I_nested)%J_loc_sph)
            CALL SET_SIGMA_BKG(run_data, I_nested, A2A_OP,&
                fields%nested(I_nested)%sig_b )

        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE COMPUTE_RHS_FOR_NESTED_DOMAINS_CART(run_data, I_op,  A2A_OP,&
          Currents_src,  fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_op
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents_src(:)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields
        INTEGER :: I_nested 
        COMPLEX(DP), ALLOCATABLE :: TMP (:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP2(:,:,:,:,:,:,:)
        LOGICAL :: inside_src

        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN

        IF (.NOT. ALLOCATED(fields%nested)) THEN
            ALLOCATE(fields%nested(SIZE(run_data%NIE_DATA)))
        ENDIF

        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, TMP)
        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, TMP2)
        inside_src=run_data%Sources(I_op)%src_type==INSIDE_ANOMALY_SOURCE
        DO I_nested=1, SIZE(run_data%NIE_DATA)

            CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested, fields,&
                TMP)

            CALL APPLY_OPERATOR_A2A(A2A_OP, TMP,&
                TMP2, APPLY_GREENS_TENSOR_TO_FIELD)
            
            IF (inside_src) THEN
                CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, &
                    I_nested, fields, &
                    TMP, Currents_src(I_op)%J_ext_cart)
                CALL APPLY_OPERATOR_A2A(A2A_OP, TMP,&
                    TMP2, APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO)
            ENDIF

            IF (ALLOCATED(fields%E_bkg_add_cart)) THEN
                TMP2=TMP2+fields%E_bkg_add_cart
            ENDIF

            CALL CUT_FIELD_WRT_LOCAL_DOMAIN(run_data, I_nested, TMP2,&
                fields%nested(I_nested)%E_rhs_cart)

            CALL GET_RIM_CURRENTS_FULL_DOMAIN(run_data, I_nested,&
                fields%E_sol_cart, &
                A2A_OP, fields%nested(I_nested)%J_loc_cart)
            CALL SET_SIGMA_BKG(run_data, I_nested, A2A_OP,&
                fields%nested(I_nested)%sig_b )

        ENDDO
    ENDSUBROUTINE


    SUBROUTINE PREPARE_E_SOL(run_data, I,  E_sol_sph, mpi, success)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol_sph(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(OUT) :: success
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        success=.TRUE.
        IF (.NOT. run_data%solver%SOLVE_EQUATION) THEN
            IF (ALLOCATED(run_data%Sources(I)%guess_path)) THEN
                IF (ALLOCATED(E_sol_sph)) DEALLOCATE(E_sol_sph)
                ALLOCATE( E_sol_sph(run_data%SPH_Anomaly%Nr, run_data%SPH_Anomaly%Ntheta, 3, &
                    run_data%SPH_Anomaly%Nphi_loc(1): run_data%SPH_Anomaly%Nphi_loc(2) ))
                CALL LOAD_ARRAY(run_data%Sources(I)%guess_path, mpi, E_sol_sph, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During loading E_sol_sph")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ELSE
                CALL PRINTF_ERR("There are no data about IE solution for the source: ", I )
                success=.FALSE.
                RETURN
            ENDIF

        ENDIF
        success= ALLOCATED(E_sol_sph)
    ENDSUBROUTINE


    SUBROUTINE ALLOCATE_BUFFERS_FOR_TMP_EM_FIELDS(run_data, I, E_a, H_a)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I

        COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: E_a(:,:,:), H_a(:,:,:)
        INTEGER :: N_theta_obs, Nphi_loc(2)
        INTEGER :: BNDS(3,2)

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        BNDS(:, 1)=[ 1, 1 , Nphi_loc(1)]
        BNDS(:, 2)=[ N_theta_obs, 3, Nphi_loc(2)]
        CALL REALLOCATE_IF_SHAPE_DIFFERENT(E_a, BNDS)
        CALL REALLOCATE_IF_SHAPE_DIFFERENT(H_a, BNDS)
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS2(run_data, I,  fields, EM_TMP, &
            Apply_to_EJ)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE (TMP_EM_FIELDS_SPH), INTENT(INOUT) :: EM_TMP
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        INTEGER :: N_theta_obs, Nphi_loc(2), Ns

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED (EM_TMP%E_a)) THEN
            ALLOCATE(EM_TMP%E_a(Ns), EM_TMP%H_a(Ns)) 
        ENDIF
            
        IF (.NOT. ALLOCATED (EM_TMP%E_a(I)%A)) THEN
            ALLOCATE( EM_TMP%E_a(I)%A(1:N_theta_obs, 1:3,   Nphi_loc(1): Nphi_loc(2)))
            ALLOCATE( EM_TMP%H_a(I)%A(1:N_theta_obs,  1:3,  Nphi_loc(1): Nphi_loc(2)))
        ELSE
            IF (SIZE(EM_TMP%E_a(I)%A, 1)/=N_theta_obs) THEN
                CALL LOGGER_ERROR("Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
            IF (LBOUND(EM_TMP%E_a(I)%A, 3)/=Nphi_loc(1)) THEN
                CALL LOGGER_ERROR("Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
            IF (UBOUND(EM_TMP%E_a(I)%A, 3)/=Nphi_loc(2)) THEN
                CALL LOGGER_ERROR("Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
        ENDIF
        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I, Apply_to_EJ, fields)

    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(run_data,&
            I,  fields, EM_TMP, SINGLE)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        TYPE (TMP_EM_FIELDS_SPH), INTENT(INOUT) :: EM_TMP
        LOGICAL, OPTIONAL, INTENT(IN) :: SINGLE
        INTEGER :: N_theta_obs, Nphi_loc(2), Ns, N_nested, K, I_nested

        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN
        N_nested=SIZE(run_data%NIE_DATA)
        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)
        K=I
        IF (PRESENT(SINGLE)) THEN
            IF (SINGLE) THEN
                Ns=1
                K=1 
            ELSE
                Ns=SIZE(run_data%Sources)
            ENDIF
        ELSE
            Ns=SIZE(run_data%Sources)
        ENDIF

        IF (.NOT. ALLOCATED (EM_TMP%E_a_nested)) THEN
            ALLOCATE( EM_TMP%E_a_nested(N_nested, Ns))
            ALLOCATE( EM_TMP%H_a_nested(N_nested, Ns))
        ENDIF

        DO I_nested=1, N_nested
            IF (.NOT. ALLOCATED (EM_TMP%E_a_nested(I_nested, K)%A)) THEN
                ALLOCATE( EM_TMP%E_a_nested(I_nested, K)%A(1:N_theta_obs, &
                    1:3,   Nphi_loc(1): Nphi_loc(2)))
                ALLOCATE( EM_TMP%H_a_nested(I_nested, K)%A(1:N_theta_obs,&
                    1:3,   Nphi_loc(1): Nphi_loc(2)))
            ELSE
                IF (SIZE(EM_TMP%E_a_nested(I_nested, K)%A, 1)/=N_theta_obs) THEN
                    CALL LOGGER_ERROR(" Inconsistent tensor size")
                    CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                    STOP 34
                ENDIF
                IF (LBOUND(EM_TMP%E_a_nested(I_nested, K)%A, 3)/=Nphi_loc(1)) THEN
                    CALL LOGGER_ERROR(" Inconsistent tensor size")
                    CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                    STOP 34
                ENDIF
                IF (UBOUND(EM_TMP%E_a_nested(I_nested, K)%A, 3)/=Nphi_loc(2)) THEN
                    CALL LOGGER_ERROR(" Inconsistent tensor size")
                    CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                    STOP 34
                ENDIF
            ENDIF
        ENDDO

        CALL ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER(run_data, I, fields)

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_ALL_NORMAL_FIELDS(run_data, mpi, SRC_HASH,&
            OP_cache, fields, Currents)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(OPERATORS_CONTAINER),  INTENT(INOUT) :: OP_cache
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        INTEGER, INTENT(IN) :: SRC_HASH
        LOGICAL :: store_currents

        IF ( .NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN
        IF (.NOT. ALLOCATED(fields)) THEN
            ALLOCATE(fields(SIZE(run_data%Sources)))
        ELSEIF (run_data%USE_PRESTORED_NORMAL_FIELDS) THEN
            RETURN
        ENDIF
        store_currents= .TRUE.
       
        IF (run_data%solver%SPHERICAL) THEN 
            CALL CALCULATE_NORMAL_FIELD_FOR_ALL_SOURCES_SHS(run_data, mpi,&
                SRC_HASH, fields)
#ifndef new_sph_mt 
            CALL CALCULATE_NORMAL_FIELD_FOR_ALL_TIPPERS_SOURCES(run_data,&
                mpi, SRC_HASH, fields)
#endif
        ELSE
            CALL CALCULATE_ALL_NORMAL_FIELDS_MT(run_data, SRC_HASH, fields)
            CALL CALCULATE_NORMAL_FIELD_FOR_ALL_SOURCES_SHS_CART(run_data,&
                mpi, SRC_HASH, fields)
        ENDIF

        CALL CALCULATE_NORMAL_FIELD_FOR_ALL_DISTRIBUTED_SOURCES(run_data, &
            mpi, store_currents, SRC_HASH, &
            OP_cache, fields,   Currents)

        CALL CALCULATE_NORMAL_FIELD_FOR_SECS_SOURCES(run_data, mpi,&
            SRC_HASH,  fields,   Currents)
#ifdef new_sph_mt 
         CALL CALCULATE_NORMAL_FIELD_FOR_SPH_MT_SOURCES(run_data, mpi,&
             SRC_HASH,  fields)
#endif
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ALL_NORMAL_FIELDS_MT(run_data, SRC_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER, INTENT(IN) :: SRC_HASH
        INTEGER :: I, Ns
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns

            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF

            IF (run_data%Sources(I)%src_type==MT_PX_SOURCE) THEN
                CALL LOGGER("CALCULATE NORMAL FIELD FOR MT X polarization")
            ENDIF

            IF (run_data%Sources(I)%src_type==MT_PY_SOURCE) THEN
                CALL LOGGER("CALCULATE NORMAL FIELD FOR MT Y polarization")
            ENDIF
            CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I, STORE_NORMAL_FIELD, fields)
            CALL CALCULATE_MT_NORMAL_FIELD(run_data, I,  fields(I)%E_n, fields(I)%H_n)

        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: E_n(:,:,:), H_n(:,:,:)
        INTEGER :: N_theta_obs, Nphi_loc(2)
        LOGICAL :: site_wise

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc, site_wise)
        IF (.NOT. site_wise) THEN
            IF (PRESENT(E_n)) THEN
                IF (.NOT. ALLOCATED(E_n)) &
                    ALLOCATE (E_n(N_theta_obs, E_THETA: E_R,  Nphi_loc(1): Nphi_loc(2)))
            ENDIF

            IF (PRESENT(H_n)) THEN
                IF (.NOT. ALLOCATED(H_n)) &
                    ALLOCATE (H_n(N_theta_obs, H_THETA: H_R,  Nphi_loc(1): Nphi_loc(2)))
            ENDIF
        ELSE
            IF (PRESENT(E_n)) THEN
                IF (.NOT. ALLOCATED(E_n)) &
                    ALLOCATE (E_n(E_THETA: E_R,  N_theta_obs, 1)) 
            ENDIF

            IF (PRESENT(H_n)) THEN
                IF (.NOT. ALLOCATED(H_n)) &
                    ALLOCATE (H_n(H_THETA: H_R,  N_theta_obs, 1)) 
            ENDIF
        ENDIF

        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I, STORE_NORMAL_FIELD, fields)


    ENDSUBROUTINE


    SUBROUTINE CALCULATE_NORMAL_FIELD_BY_SHS(run_data, I, I_obs, E_n, H_n)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs

        COMPLEX(DP),  INTENT(OUT) :: E_n(:,:,:), H_n(:,:,:)


        REAL(DP), ALLOCATABLE :: phi_s(:)
        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: domain

        INTEGER  :: L_obs
        REAL(DP) :: r_obs

        r_obs=run_data%sph_recvs%r(I_obs)
        CALL OBTAIN_PHI_RECV(run_data, phi_s)

        IF (run_data%solver%PROBLEM==PROBLEM_SPHERICAL_3D) THEN 
            CALL ADD_LAYER_TO_DOMAIN(r_obs, run_data%SPH_Anomaly, run_data%work_bkg, domain, bkg)
        ELSE
            bkg=run_data%work_bkg
        ENDIF

        L_obs=GET_OBS_LAYER_INDEX(r_obs, bkg%r)+1
        CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
        IF ( run_data%sph_recvs%site_wise) THEN
#ifndef new_shs
            CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D_SITE_WISE(bkg,  L_obs, run_data%Sources(I)%shs_coeffs,&
                run_data%sph_recvs%thetas, phi_s, E_n(:,:,1), H_n(:,:,1))
#else
            CALL CALCULATE_EM_FIELDS_FOR_SHS_1D(r_obs, bkg, run_data%Sources(I)%shs_coeffs,&
                run_data%sph_recvs%thetas, phi_s, E_n(:,:,1), H_n(:,:,1)) 
#endif

        ELSE
            CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  L_obs, run_data%Sources(I)%shs_coeffs,&
                run_data%sph_recvs%thetas, phi_s, E_n, H_n)
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_NORMAL_FIELD_BY_SHS_CART(run_data, I,  mpi, fields)
        TYPE(RUN_INPUT), TARGET, INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        
        TYPE(EXT_COEFFS_P), TARGET :: p_ext
        CLASS(*), POINTER :: p

        p_ext%p=>run_data%Sources(I)%shs_coeffs
        p=>p_ext
        CALL CALCULATE_NORMAL_FIELD_FOR_SRC_BY_EQ(run_data, I, p, mpi, fields)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_NORMAL_FIELD_BY_SECS(run_data, I, SECS_src, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(INOUT) :: SECS_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        CLASS(*), POINTER :: p
        p=>SECS_src 
        CALL CALCULATE_NORMAL_FIELD_FOR_SRC_BY_EQ(run_data, I, p, mpi, fields)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_SPH_MT(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        TYPE(SPH_MT_1D_DATA_SCALARS), TARGET :: SPH_MT
        CLASS(*), POINTER :: p
            
        SPH_MT%theta_p=DEG2RAD(run_data%Sources(I)%Currents_Data%pole_theta)
        SPH_MT%phi_p=DEG2RAD(run_data%Sources(I)%Currents_Data%pole_phi)
        SPH_MT%mpi=mpi
        p=>SPH_MT
        CALL CALCULATE_NORMAL_FIELD_FOR_SRC_BY_EQ(run_data, I, p, mpi, fields)

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_SRC_BY_EQ(run_data, I, src_data, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        CLASS(*), POINTER, INTENT(INOUT) :: src_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP),  ALLOCATABLE :: E_n(:,:,:), H_n(:,:,:)


        REAL(DP), ALLOCATABLE :: phi_s(:)
        REAL(DP), ALLOCATABLE :: x(:,:,:,:), y(:,:,:,:)
        COMPLEX(DP),  ALLOCATABLE :: E_n_c(:,:,:,:,:), H_n_c(:,:,:,:,:)
        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(PROJ_DATA_TYPE) :: pr_data

        INTEGER  ::  I_obs, I_d, I_m, J
        REAL(DP) :: r_obs
        TYPE(PROJ_SUB ) :: PROJ
        bkg=run_data%bkg_sph
        CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            
        IF (run_data%solver%SPHERICAL) THEN 
            CALL ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)
            CALL OBTAIN_PHI_RECV(run_data, phi_s)
            DO I_obs=1, SIZE(run_data%sph_recvs%r)
                r_obs=run_data%sph_recvs%r(I_obs)
                IF ( run_data%sph_recvs%site_wise) THEN
                    SELECT TYPE (src_data)
                        TYPE IS (EXT_COEFFS_P)
                            CALL CALCULATE_EM_FIELDS_FOR_SHS_1D(r_obs, bkg, src_data%p, &
                                run_data%sph_recvs%thetas, phi_s, E_n(:,:,1), H_n(:,:,1)) 
                        TYPE IS (SECS_SOURCE_TYPE)
                            CALL CALCULATE_EM_FIELDS_FOR_SECS_1D(r_obs, bkg, src_data, &
                                run_data%sph_recvs%thetas, phi_s, E_n(:,:,1), H_n(:,:,1)) 
                        TYPE IS (SPH_MT_1D_DATA_SCALARS)
                            CALL CALCULATE_EM_FIELDS_FOR_SPH_MT_1D(r_obs, bkg, src_data, &
                                run_data%sph_recvs%thetas, phi_s, E_n(:,:,1), H_n(:,:,1)) 
                    ENDSELECT
                ELSE
                    SELECT TYPE (src_data)
                        TYPE IS (EXT_COEFFS_P)
                            CALL CALCULATE_EM_FIELDS_FOR_SHS_1D(bkg,  r_obs, src_data%p, &
                                run_data%sph_recvs%thetas, phi_s, E_n, H_n)
                        TYPE IS (SECS_SOURCE_TYPE)
                            CALL CALCULATE_EM_FIELDS_FOR_SECS_1D(bkg,  r_obs, src_data, & 
                                run_data%sph_recvs%thetas, phi_s, E_n, H_n)
                        TYPE IS (SPH_MT_1D_DATA_SCALARS)
                            CALL CALCULATE_EM_FIELDS_FOR_SPH_MT_1D(bkg,  r_obs, src_data, & 
                                run_data%sph_recvs%thetas, phi_s, E_n, H_n)
                    ENDSELECT
                ENDIF
                CALL STORE_NORMAL_EM_FIELDS(run_data, I, I_obs, mpi,  E_n, H_n, fields)
            ENDDO
        ELSE
            CALL LOAD_PROJ_DATA(run_data%input_data, pr_data)
            CALL READ_PROJECTION_DATA(pr_data, PROJ)
            IF (ABS(PROJ%add_data(1)) <TINY(R_ZERO)) THEN
                PROJ%add_data(1)=run_data%bkg_sph%MainSphereRadius
            ENDIF
            
            CALL GET_OBS_COORDS_CART_LAT_ONLY(run_data, x, y)

            ALLOCATE(E_n_c(3,SIZE(x,1), SIZE(x,2), SIZE(x,3), SIZE(x, 4))) 
            ALLOCATE(H_n_c(3,SIZE(x,1), SIZE(x,2), SIZE(x,3), SIZE(x, 4))) 

            SELECT TYPE (src_data)
                TYPE IS (EXT_COEFFS_P)
                    CALL CALCULATE_EM_FIELDS_FOR_SHS_1D(PROJ, bkg, src_data%p, &
                        x, y, run_data%Cart_recvs%depths, E_n_c, H_n_c)
                TYPE IS (SECS_SOURCE_TYPE)
                    CALL CALCULATE_EM_FIELDS_FOR_SECS_1D(PROJ, bkg, src_data, &
                        x, y, run_data%Cart_recvs%depths, E_n_c, H_n_c)
                TYPE IS (SPH_MT_1D_DATA_SCALARS)
                    CALL CALCULATE_EM_FIELDS_FOR_SPH_MT_1D(PROJ, bkg, src_data, &
                        x, y, run_data%Cart_recvs%depths, E_n_c, H_n_c)
            ENDSELECT
            J=1
            DO I_d=1, SIZE(x, 4)
                DO I_m=1, SIZE(x,1)
                    fields(I)%E_n(J,:,:,:)=E_n_c(:, I_m, :,:, I_d)
                    fields(I)%H_n(J,:,:,:)=H_n_c(:, I_m, :,:, I_d)
                    J=J+1
                ENDDO
            ENDDO 
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_IN_ANOMALY(run_data, A2A_OP, I_op, Nguess, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        CLASS (*), POINTER, INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_op, Nguess
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        TYPE(FGMRES_CTL_TYPE), POINTER :: fgmres_ctl
        REAL(DP) :: M(2)

        CALL GET_FGMRES_FOR_SOURCE(run_data, I_op, fgmres_ctl)
        SELECTTYPE (A2A_OP)
            TYPE IS (OPERATOR_D2D_MATCH)
                CALL CALCULATE_FIELD_IN_ANOMALY_SPH(run_data, I_op,  fields(I_op)%E_bkg_sph,&
                    A2A_OP, fields(I_op)%E_sol_sph, fields(I_op)%E_guess_sph)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                M=-R_ONE
                IF (Nguess>0) THEN

                    CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, fields(I_op)%E_guess_cart)
                    CALL GET_E_GUESS_OPT_IN_SPAN_CART(Nguess, A2A_OP, &
                        fields(I_op)%E_bkg_cart, fields(I_op)%E_guess_cart_arr, &
                        fields(I_op)%E_guess_cart, M)
                    CALL DEALLOCATE_ARRAYS_FOR_PREV_SOLUTIONS_CART(fields, I_op)
                    IF (M(2) <= fgmres_ctl%misfit) THEN
                        fields(I_op)%E_sol_cart=fields(I_op)%E_guess_cart
                        CALL LOGGER("Misfit for the guess is small enough!")
                        RETURN
                    ENDIF
                ENDIF
                IF (fgmres_ctl%PRECOND_TYPE==PRECOND_LOW_CONTRAST) THEN
                    CALL UPDATE_GUESS_BY_SOL_FOR_LOW_CONTRAST_CART(A2A_OP, fgmres_ctl, &
                        fields(I_op)%E_bkg_cart, fields(I_op)%E_guess_cart)
                ELSEIF (ALLOCATED(fgmres_ctl%Nz)) THEN
                    CALL UPDATE_GUESS_BY_U_PART(A2A_OP, A2A_OP%PREC_A2A, fgmres_ctl, &
                        fields(I_op)%E_bkg_cart, fields(I_op)%E_guess_cart)
                ENDIF
                CALL CALCULATE_FIELD_IN_ANOMALY_CART(run_data, I_op,  fields(I_op)%E_bkg_cart,&
                    A2A_OP, fields(I_op)%E_sol_cart, fields(I_op)%E_guess_cart)
            CLASS DEFAULT
                STOP 222
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_IN_ANOMALY_SPH(run_data,I, E_bkg_sph, A2A_OP, E_sol_sph, E_guess_sph)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_bkg_sph(:, :, :,:)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol_sph(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_guess_sph(:, :, :,:)

        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (ALLOCATED(E_sol_sph)) DEALLOCATE(E_sol_sph)


        ASSOCIATE(IE_OP=>A2A_OP%IE_OP)
            IF (A2A_OP%IE_OP%IS_COMPUTED) THEN 

                ALLOCATE (E_sol_sph(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                    A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))

                E_sol_sph=C_ZERO
                IF (ALLOCATED (E_guess_sph)) THEN
                    CALL Solve_IE(A2A_OP, run_data%fgmres_data, E_bkg_sph, E_sol_sph, E_guess_sph)
                ELSE
                    IF (ALLOCATED(run_data%Sources(I)%guess_path))  THEN
                        ALLOCATE (E0(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))
                        CALL LOAD_ARRAY(run_data%Sources(I)%guess_path, A2A_OP%IE_OP%mpi, E0, IERROR, ERR_MSG)
                        IF (IERROR/=0) THEN
                            CALL LOGGER_ERROR("During loading field from  "//run_data%Sources(I)%guess_path//":")
                            CALL LOGGER_ERROR(TRIM(ERR_MSG))
                            CALL FINALIZE_GEMMIE()
                            STOP 1
                        ENDIF

                    ENDIF
                    CALL SOLVE_IE(A2A_OP, run_data%fgmres_data, E_bkg_sph, E_sol_sph, E0)
                ENDIF
            ENDIF
        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_IN_ANOMALY_CART(run_data, I_src, E_bkg_cart, A2A_OP, E_sol_cart, E_guess_cart)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_bkg_cart(:, :, :,:, :,:,:)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol_cart(:, :, :,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_guess_cart(:, :, :,:,:,:,:)
        TYPE(FGMRES_CTL_TYPE), POINTER :: fgmres_ctl
        REAL(DP) :: M(3)
        
        CALL GET_FGMRES_FOR_SOURCE(run_data, I_src, fgmres_ctl)

        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, E_sol_cart)
!#define use_old
#ifdef use_old
        CALL Solve_IE_PGIEM2G(A2A_OP, run_data%fgmres_data, E_bkg_cart, E_sol_cart, E_guess_cart)
#else
        CALL SOLVE_IE(A2A_OP, fgmres_ctl, E_bkg_cart, E_sol_cart, E_guess_cart)
#endif
        IF (ALLOCATED(E_guess_cart)) THEN
            CALL CALC_REL_DIFFERENCE_E_FIELD_CART_L2(A2A_OP, E_guess_cart, E_sol_cart, M)
            CALL PRINTF_LOG('Norms and differences for E: ', M)
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE CALCULATE_EM_FIELDS_SPH( S2O_OP, E_or_J, E_a, H_a, Apply_to_EJ)
        TYPE(OPERATOR_D2O),INTENT(INOUT) :: S2O_OP
        COMPLEX(DP),  INTENT(IN) ::  E_or_J(:, :, :,:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        COMPLEX(DP), INTENT(INOUT) :: E_a(:,:,:)

        COMPLEX(DP), INTENT(INOUT) :: H_a(:,:,:)

        COMPLEX(DP), ALLOCATABLE :: E_a_loc(:,:,:), H_a_loc(:,:,:)

        ALLOCATE( E_a_loc(S2O_OP%Ntheta_obs, 1:3,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) ))

        ALLOCATE( H_a_loc(S2O_OP%Ntheta_obs, 1:3, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) ))

        IF( S2O_OP%IE_OP%IS_COMPUTED) THEN
            CALL APPLY_OPERATOR_S2O(S2O_OP, E_or_J, E_a_loc, H_a_loc, Apply_to_EJ)
            IF (S2O_OP%Nphi_recv_ind(1)==1 .AND. &
                S2O_OP%Nphi_recv_ind(2)==S2O_OP%IE_OP%Domain%Nphi) THEN
                E_a(S2O_OP%Ntheta_obs_loc(1):&
                    S2O_OP%Ntheta_obs_loc(2),:,:)=E_a_loc
                H_a(S2O_OP%Ntheta_obs_loc(1):&
                    S2O_OP%Ntheta_obs_loc(2), :,:)=H_a_loc
            ELSE
                CALL REBALANCE_ARRAY_SUBSECTION(E_a_loc, &
                    S2O_OP%Nphi_recv_ind, S2O_OP%IE_OP%mpi,&
                    E_a(S2O_OP%Ntheta_obs_loc(1):&
                    S2O_OP%Ntheta_obs_loc(2),:,:))

                CALL REBALANCE_ARRAY_SUBSECTION(H_a_loc, &
                    S2O_OP%Nphi_recv_ind, S2O_OP%IE_OP%mpi,&
                    H_a(S2O_OP%Ntheta_obs_loc(1):&
                    S2O_OP%Ntheta_obs_loc(2),:,:))
            ENDIF

        ENDIF

        DEALLOCATE(E_a_loc, H_a_loc)
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_E_BKG(run_data,  I, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        IF (run_data%solver%SPHERICAL) THEN
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%SPH_Anomaly,fields(I)%E_bkg_sph)
        ELSE
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly,fields(I)%E_bkg_cart)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_E_SOL(run_data,  I, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        IF (run_data%solver%SPHERICAL) THEN
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%SPH_Anomaly,fields(I)%E_bkg_sph)
        ELSE
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly,fields(I)%E_bkg_cart)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_E_GUESS(run_data,  I, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        IF (run_data%solver%SPHERICAL) THEN
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%SPH_Anomaly,fields(I)%E_guess_sph)
        ELSE
            CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly,fields(I)%E_guess_cart)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PREPARE_OP_CACHE(run_data, Op_cache, use_single)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache
        LOGICAL, INTENT(IN), OPTIONAL :: use_single
        INTEGER :: Ns, Nr, Ir, Is

        Ns=SIZE(run_data%Sources)
        IF (PRESENT(use_single)) THEN
            IF (use_single) THEN
                OP_cache%store_single=.TRUE.
                Ns=1
            ENDIF
        ENDIF

        IF (run_data%solver%SPHERICAL) THEN
            Nr=SIZE(run_data%sph_recvs%r)
        ELSE
            Nr=1
        ENDIF
        IF (.NOT. ALLOCATED(Op_cache%A2A_OP)) THEN
            ALLOCATE(OP_cache%A2A_OP(Ns))
            DO Is=1, Ns
                OP_cache%A2A_OP(Is)%p=>NULL()
            ENDDO
        ENDIF
        IF (.NOT. ALLOCATED(Op_cache%A2O_OP)) THEN
            ALLOCATE(OP_cache%A2O_OP(Ns, Nr))
            DO Ir=1, Nr
                DO Is=1, Ns
                    OP_cache%A2O_OP(Is, Ir)%p=>NULL()
                ENDDO
            ENDDO
        ENDIF
        IF (.NOT. ALLOCATED(Op_cache%S2O_OP)) THEN
            ALLOCATE(OP_cache%S2O_OP(Ns, Nr))
            DO Ir=1, Nr
                DO Is=1, Ns
                    OP_cache%S2O_OP(Is, Ir)%p=>NULL()
                ENDDO
            ENDDO
        ENDIF
        IF (.NOT. ALLOCATED(Op_cache%S2A_OP)) THEN
            ALLOCATE(OP_cache%S2A_OP(Ns))
            DO Is=1, Ns
                OP_cache%S2A_OP(Is)%p=>NULL()
            ENDDO
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE SET_PREVIOUS_SOLUTIONS_AS_GUESS2(run_data, I_src, fields, Nguess)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        INTEGER, INTENT(OUT) :: Nguess
        INTEGER :: SRC_HASH
        INTEGER :: J, K,   N_sol, N_pol,   Nmax
        Nguess=-1
        IF (.NOT. run_data%solver%USE_PREVIOUS_SOL_AS_GUESS) RETURN
        CALL ALLOCATE_ARRAYS_FOR_PREV_SOLUTIONS_CART(fields, I_src)
        Nmax=SIZE(fields(I_src)%E_guess_cart_arr)
        SRC_HASH=GET_OP_HASH(run_data, I_src)
        
        N_sol=0
        IF (ALLOCATED(fields(I_src)%E_guess_cart)) THEN
            N_sol=N_sol+1
            fields(I_src)%E_guess_cart_arr(N_sol)%A=fields(I_src)%E_guess_cart
        ENDIF

        DO K=1, SIZE(fields)
            IF (ALLOCATED(fields(K)%E_sol_cart)) THEN
                IF (K/=I_src .OR. .NOT. ALLOCATED(fields(I_src)%E_guess_cart) ) THEN
                    N_sol=N_sol+1
                    fields(I_src)%E_guess_cart_arr(N_sol)%A=fields(K)%E_sol_cart
                ENDIF
            ENDIF
        ENDDO

        N_pol=0
        DO K=SRC_HASH, SIZE(fields)
            J=GET_OP_HASH(run_data, K)
            IF (J==SRC_HASH) THEN
                N_pol=N_pol+1
                IF (N_pol+N_sol>Nmax) EXIT
                fields(I_src)%E_guess_cart_arr(N_sol+N_pol)%A=fields(K)%E_bkg_cart
            ENDIF
        ENDDO

        Nguess=N_sol+N_pol
        
        CALL PRINTF_LOG('Nguess: ', [Nguess, N_sol, N_pol])
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_ARRAYS_FOR_PREV_SOLUTIONS_CART(fields, I_op)
        INTEGER, INTENT(IN) :: I_op
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        COMPLEX(DP), POINTER  ::p2(:,:)
        INTEGER ::N1
        INTEGER :: I, ES(7), Ns
        N1=SIZE(fields(I_op)%E_bkg_cart)
        Ns=SIZE(fields)+2
        CALL ALLOCATE_GEMMIE_BUFFER(N1, Ns, p2)
        ES=SHAPE(fields(I_op)%E_bkg_cart)
        ALLOCATE(fields(I_op)%E_guess_cart_arr(Ns))
        DO I=1, Ns
            fields(I_op)%E_guess_cart_arr(I)%&
                &A(1:ES(1), 1:ES(2), 1:ES(3), 1:ES(4), 1:ES(5), 1:ES(6), 1:ES(7))=>p2(:, I)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_ARRAYS_FOR_PREV_SOLUTIONS_CART(fields, I_op)
        INTEGER, INTENT(IN) :: I_op
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        IF ( .NOT. ALLOCATED(fields(I_op)%E_guess_cart_arr)) RETURN
        CALL FREE_GEMMIE_BUFFER(fields(I_op)%E_guess_cart_arr(1)%A)
        DEALLOCATE(fields(I_op)%E_guess_cart_arr)
    ENDSUBROUTINE

END MODULE  

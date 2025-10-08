MODULE  CARTESIAN_OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE APPLY_OPERATOR_A2A_Module

    USE CARTESIAN_DATA_TYPES
    USE FFT_Module
    USE CHECK_MEMORY
    USE TIMER_MODULE
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE ARRAYS_UTILITIES
    USE ALIGNED_MEMORY_MANAGER
    USE SOURCES_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE LEGENDRE_POLYNOMIALS
    USE GAUSS_INTEGRATION_MODULE
    USE POLYNOMIAL_UTILITIES_MODULE
    USE PRECONDITIONERS
#ifndef MERGE_PGIEM2G
#define MERGE_PGIEM2G .TRUE.
#endif

    
#ifndef USE_PGIEM2G
#define USE_PGIEM2G .TRUE.
#endif

#ifdef NO_PGIEM2G
#undef USE_PGIEM2G
#undef MERGE_PGIEM2G
#endif

#ifdef USE_PGIEM2G
    USE PGIEM2G_API_MODULE, ONLY:&
#ifndef intel_compiler
        PREPARE_PGIEM2G_RUN, &
#else
        INIT_PGIEM2G_INTEL, &
#endif
        PGIEM2G_PREPARE_OPERATOR_A2A=>PREPARE_OPERATOR_A2A, &
        PGIEM2G_PREPARE_OPERATOR_S2A=>PREPARE_OPERATOR_S2A, &
        PGIEM2G_Set_Freq=>Set_Freq,&
        PGIEM2G_CALC_A2A_TENSOR=>CalcIntegralGreenTensor, &
        PGIEM2G_CALC_S2A_TENSOR=> CALC_SRC_TO_ANOMALY_TENSOR,&
        PGIEM2G_CALC_FFT_OF_A2A_KERNEL=>CALC_FFT_OF_A2A_KERNEL, &
        PGIEM2G_BKG_DATA_TYPE=> BKG_DATA_TYPE, &
        PGIEM2G_DOMAIN_TYPE=>  ANOMALY_TYPE,&
        PGIEM2G_SET_BKG_LAYERS=>SET_BKG_LAYERS,&
        PGIEM2G_RECEIVER_TYPE=> RECEIVER_TYPE,&
        PGIEM2G_POL_ORDER_TYPE=>POL_ORDER_TYPE, &
        PGIEM2G_CREATE_POL_DATA=>CREATE_POL_DATA,&
        PGIEM2G_OPERATOR_A2A=>OPERATOR_A2A,&
        PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY=>SET_ANOMALOUS_CONDUCTIVITY,  &
        PGIEM2G_DELETE_OPERATOR_A2A=>DELETE_OPERATOR_A2A,&
        PGIEM2G_DELETE_OPERATOR_A2O=>DELETE_OPERATOR_A2O,&
        PGIEM2G_SOLVE_EQUATION=>SOLVEEQUATION,&
        PGIEM2G_FGMRES_CTL_TYPE=>FGMRES_CTL_TYPE, &
        PGIEM2G_APPLY_GREENS_OPERATOR=>APPLY_GREENS_OPERATOR,&
        PGIEM2G_APPLY_TO_CURRENT=>APPLY_TO_CURRENT, &
        PGIEM2G_APPLY_PRECOND=>APPLY_PRECOND, &
        PGIEM2G_APPLY_ZEROS=>APPLY_IE_ZEROS, &
        PGIEM2G_APPLY_TO_FIELD=>APPLY_TO_FIELD, &
        PGIEM2G_APPLY_S2A=>APPLY_SRC_TO_ANOMALY_OPERATOR, &
        PGIEM2G_ALLOCATE_E=>ALLOCATE_E, &
        PGIEM2G_OPERATOR_A2O=>OPERATOR_A2O,&
        PGIEM2G_ALLOCATE_EH=>ALLOCATE_EH, &
        PGIEM2G_ALLOCATE_OPERATOR_A2O=>ALLOCATE_OPERATOR_A2O, &
        PGIEM2G_CalcRecalculationGreenTensor=>CalcRecalculationGreenTensor,&
        PGIEM2G_CALC_FFT_OF_A2O_KERNEL=>CALC_FFT_OF_A2O_KERNEL,&
        PGIEM2G_APPLY_S2O_OP=>ReCalculation,&
        PGIEM2G_SET_FAKE_CONDUCTIVITY_A2O=>SET_FAKE_CONDUCTIVITY, &
        PGIME2G_MT_NORMAL_FILED=>PLANE_WAVE,&
        PGIEM2G_MT_RHS=>PlaneWaveIntegralP2, &
        PGIME2G_ADJOINT_RHS=>Calculate_Adjoint_RHS, &
        PGIEM2G_EX=>EX, PGIEM2G_EY=>EY, PGIEM2G_EZ=>EZ,&
        PGIEM2G_HX=>HX, PGIEM2G_HY=>HY, PGIEM2G_HZ=>HZ, &
        PGIEM2G_ALLOC=> COMPLEX_ALLOCATOR, &
        PGIEM2G_FREE=>  COMPLEX_DEALLOCATOR, &
        PGEIM2G_SIGA_TO_LOW_CONTRAST=>SHRINK_ANOMALOUS_CONDUCTIVITY_TO_LOW_CONTRAST, &
        PGIEM2G_UPDATE_RE_SIGA=>UPDATE_REAL_PART_OF_ANOMALOUS_CONDUCTIVITY

#endif

    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER ::PERM_G_TO_P(7)=[7,1,2,3,4,5,6]
    INTEGER, PARAMETER ::PERM_P_TO_G(7)=[2,3,4,5,6,7,1]

    LOGICAL :: PGIEM2G_INITIATED=.FALSE.

    TYPE :: OPERATOR_D2D_CART
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_OPERATOR_A2A) ::IE_OP 
#endif
        TYPE(MPI_STATE_TYPE):: mpi
        LOGICAL :: IS_ALLOCATED=.FALSE.
        LOGICAL :: IS_COMPUTED=.FALSE.
        INTEGER  :: Lx(2)=-1, Ly(2)=-1
        INTEGER :: P(3)=0
    ENDTYPE 

    TYPE :: OPERATOR_D2D_MATCH_CART
#ifndef NO_PGIEM2G
        TYPE (PGIEM2G_OPERATOR_A2A) ::IE_OP 
#endif
        TYPE(MPI_STATE_TYPE):: mpi
        LOGICAL :: IS_ALLOCATED=.FALSE.
        LOGICAL :: IS_COMPUTED=.FALSE.
        INTEGER :: Nu
        REAL(DP), POINTER :: siga(:,:,:)=>NULL()
        TYPE (OPERATOR_D2D_MATCH_CART), POINTER :: PREC_A2A=>NULL()
        CLASS(*), POINTER :: PREC_OP=>NULL() 
    ENDTYPE 

    TYPE :: OPERATOR_D2O_CART
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_OPERATOR_A2O) ::IE_OP 
#endif
        TYPE(MPI_STATE_TYPE):: mpi
        LOGICAL :: IS_ALLOCATED=.FALSE.
        LOGICAL :: IS_COMPUTED=.FALSE.
        LOGICAL :: OP_TYPE=APPLY_TO_FIELD
        INTEGER  :: Lx(2)=-1, Ly(2)=-1
        REAL(DP) :: freq=-1
        REAL(DP), POINTER :: siga(:,:,:)=>NULL()
    ENDTYPE

    INTERFACE REWIND_IE_OP
        MODULE PROCEDURE REWIND_A2A_CART
        MODULE PROCEDURE REWIND_A2O_CART
        MODULE PROCEDURE REWIND_D2D_CART
    ENDINTERFACE

    INTERFACE CONVERT_FIELD_PGIEM2G_TO_GEMMIE
        MODULE PROCEDURE CONVERT_FIELD_PGIEM2G_TO_GEMMIE_7
        MODULE PROCEDURE CONVERT_FIELD_PGIEM2G_TO_GEMMIE_4
    ENDINTERFACE

    INTERFACE CONVERT_FIELD_GEMMIE_TO_PGIEM2G
        MODULE PROCEDURE CONVERT_FIELD_GEMMIE_TO_PGIEM2G_7
        MODULE PROCEDURE CONVERT_FIELD_GEMMIE_TO_PGIEM2G_4
    ENDINTERFACE

    INTERFACE MOVE_TO_PGIEM2G_REAL_SPACE
        MODULE PROCEDURE MOVE_TO_FIRST_HALF_PGIEM2G_MULT_V
        MODULE PROCEDURE MOVE_TO_FIRST_HALF_PGIEM2G_MULT_7
    ENDINTERFACE
    
    INTERFACE MOVE_FROM_PGIEM2G_REAL_SPACE
        MODULE PROCEDURE MOVE_FROM_FIRST_HALF_PGIEM2G_MULT_V
        MODULE PROCEDURE MOVE_FROM_FIRST_HALF_PGIEM2G_MULT_7
    ENDINTERFACE

    INTERFACE GET_SIGB
        MODULE PROCEDURE GET_SIGB_A2A_CART
    ENDINTERFACE

    INTERFACE APPLY_OPERATOR_A2A
        MODULE PROCEDURE APPLY_OPERATOR_A2A_CART
        MODULE PROCEDURE APPLY_OPERATOR_A2A_TO_CURRENT
    ENDINTERFACE
    INTERFACE UPDATE_E_GUESS_BY_SCALING_CART
        MODULE PROCEDURE UPDATE_E_GUESS_BY_SCALING_CART_1
        MODULE PROCEDURE UPDATE_E_GUESS_BY_SCALING_CART_2
    ENDINTERFACE

    PUBLIC :: OPERATOR_D2D_MATCH_CART, OPERATOR_D2D_CART, OPERATOR_D2O_CART

    PUBLIC :: APPLY_OPERATOR_A2A
!    PUBLIC :: APPLY_OPERATOR_A2A_CART
    PUBLIC :: APPLY_OPERATOR_A2O_CART
    PUBLIC :: APPLY_OPERATOR_S2A_CART
    PUBLIC :: APPLY_A2A_CART_CIE


    PUBLIC  :: CREATE_A2A_OPERATOR_PGIEM2G, DEALLOCATE_A2A_CART
    PUBLIC  :: CREATE_S2A_OPERATOR_PGIEM2G, DEALLOCATE_S2A_CART
    PUBLIC  :: CREATE_A2O_OPERATOR_PGIEM2G, DEALLOCATE_A2O_CART
    PUBLIC  :: REWIND_IE_OP
    PUBLIC  :: SOLVE_IE_PGIEM2G

    PUBLIC  :: CALCULATE_MT_NORMAL_FIELD, CALCULATE_MT_RHS
    PUBLIC  :: CALCULATE_E_BKG_BY_ADJOINT_CART

    PUBLIC  :: INIT_PGIEM2G
    PUBLIC  :: GET_SIGA_FOR_AS_NO_ANOMALY, GET_SIGB, GET_SIGB_FOR_ANOMALY
    PUBLIC :: GET_E_GUESS_OPT_IN_SPAN_CART
    PUBLIC  :: CALC_REL_DIFFERENCE_E_FIELD_CART_L2
    
    PUBLIC :: CALCULATE_EM_FIELD_POL_EXPANSION
    PUBLIC :: CALCULATE_EM_FIELD_SPH_SUB

    PUBLIC :: DROP_INTERNAL_COUNTERS
    PUBLIC :: PREPARE_RHS_CART
    PUBLIC :: PREPARE_E_GUESS_CART
    PUBLIC :: FINALIZE_SOLUTION_CART
    PUBLIC :: UPDATE_E_GUESS_BY_SCALING_CART

    PUBLIC :: SHRINK_SIGA_TO_LOW_CONTRAST
    PUBLIC :: RESTORE_IE_OP_SIGA
CONTAINS 

    SUBROUTINE INIT_PGIEM2G(NO_CACHE_OP)
        LOGICAL, INTENT(IN) :: NO_CACHE_OP
#ifdef MERGE_PGIEM2G
        PROCEDURE(PGIEM2G_ALLOC),POINTER :: alloc_ptr
        PROCEDURE(PGIEM2G_FREE), POINTER  :: free_ptr
        IF (.NOT. PGIEM2G_INITIATED) THEN
#ifndef intel_compiler
            IF (NO_CACHE_OP) THEN
                alloc_ptr=>GEMMIE_COMPLEX_ALLOCATOR
            ELSE
                alloc_ptr=>GEMMIE_COMPLEX_ALLOCATOR_ZERO_TOL
            ENDIF
            free_ptr=>GEMMIE_COMPLEX_DEALLOCATOR
            CALL PREPARE_PGIEM2G_RUN(alloc_ptr, free_ptr)
#else
            CALL INIT_PGIEM2G_INTEL(NO_CACHE_OP)
#endif

            PGIEM2G_INITIATED=.TRUE.
        ENDIF
#endif
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_A2A_CART(A2A_OP, E_in, E_out, OP_TYPE)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),  INTENT(IN)::E_in(:,:,:,:,:,:,: )
        COMPLEX(DP),  INTENT(INOUT)::E_out(:,:,:,:,:,:,:)
        INTEGER,  INTENT(IN) :: OP_TYPE
        COMPLEX(DP),  ALLOCATABLE :: E_tmp(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE_in(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE_out(:,:,:,:,:,:,:)
        INTEGER ::ES(7)
#ifdef MERGE_PGIEM2G
        pE_out=>PGIEM2G_ALLOCATE_E(A2A_OP%IE_OP)
        pE_in=>PGIEM2G_ALLOCATE_E(A2A_OP%IE_OP)
        CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(E_in, A2A_OP%mpi, pE_in)
#endif
        SELECT CASE(OP_TYPE)
            CASE (APPLY_FULL_OPERATOR_PRECOND)
                CALL PRINTF_ERR("NOT IMPLEMENTED YET: ", OP_TYPE)
                STOP 222
            CASE (APPLY_GREENS_TENSOR_TO_FIELD)
#ifdef MERGE_PGIEM2G

            CALL PGIEM2G_APPLY_GREENS_OPERATOR(A2A_OP%ie_op, pE_in, pE_out, &
                PGIEM2G_APPLY_TO_FIELD)
            CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_out, A2A_OP%mpi, E_out)
#endif
            CASE (APPLY_GREENS_TENSOR_TO_CURRENT)
#ifdef MERGE_PGIEM2G

            CALL PGIEM2G_APPLY_GREENS_OPERATOR(A2A_OP%ie_op, pE_in, pE_out, &
                PGIEM2G_APPLY_TO_CURRENT)
            CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_out, A2A_OP%mpi, E_out)
#endif
            CASE (APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO)
#ifdef MERGE_PGIEM2G
            CALL PGIEM2G_APPLY_GREENS_OPERATOR(A2A_OP%ie_op, pE_in, pE_out, &
                PGIEM2G_APPLY_TO_CURRENT)
            ES=SHAPE(E_out)
            ALLOCATE(E_tmp(ES(1),ES(2), ES(3), ES(4), ES(5), ES(6),ES(7)))
            CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_out, A2A_OP%mpi, E_tmp)
            E_out=E_out+E_tmp
            DEALLOCATE(E_tmp)
#endif
            CASE  DEFAULT
                CALL PRINTF_ERR("Wrong operator type for A2A: ", OP_TYPE)
                STOP 222
        ENDSELECT

#ifdef MERGE_PGIEM2G
        IF (ASSOCIATED(pE_in)) CALL FREE_GEMMIE_BUFFER(pE_in)
        IF (ASSOCIATED(pE_out)) CALL FREE_GEMMIE_BUFFER(pE_out)
#endif

    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_A2A_TO_CURRENT(A2A_OP, Current, E_field)
        CLASS (*), POINTER, INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) :: Current(:, :, :, :, :, :, :)
        COMPLEX(DP), INTENT(INOUT) :: E_field(:, :, :, :, :, :, :)
        SELECTTYPE (A2A_OP)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                CALL APPLY_OPERATOR_A2A_CART(A2A_OP, Current,&
                    E_field, APPLY_GREENS_TENSOR_TO_CURRENT)
            CLASS DEFAULT
                STOP 222
        ENDSELECT

    ENDSUBROUTINE


    SUBROUTINE APPLY_OPERATOR_S2A_CART(S2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_CART), INTENT(INOUT) :: S2A_OP 
        COMPLEX(DP), INTENT(IN)::E_in(:,:,:,:,:,:,: )
        COMPLEX(DP), INTENT(INOUT)::E_out(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: E_tmp(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE_in(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE_out(:,:,:,:,:,:,:)
        
#ifdef MERGE_PGIEM2G
        ASSOCIATE(Px=>S2A_OP%P(E_X), Py=>S2A_OP%P(E_Y), Pz=>S2A_OP%P(E_Z))
            ALLOCATE(E_tmp(SIZE(E_in,1), SIZE(E_in,2), Pz, Px, Py, SIZE(E_in,6), SIZE(E_in,7)))
            E_tmp=C_ZERO
            E_tmp(:,:,1:SIZE(E_in,3), 1:SIZE(E_in,4), 1:SIZE(E_in,5),:,:)= E_in
        END ASSOCIATE
            

        pE_in=>PGIEM2G_ALLOCATE_E(S2A_OP%IE_OP)
        CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(E_tmp, S2A_OP%mpi, pE_in)
        DEALLOCATE(E_tmp)

        pE_out=>PGIEM2G_ALLOCATE_E(S2A_OP%IE_OP)
        CALL PGIEM2G_APPLY_S2A(S2A_OP%ie_op, pE_in, pE_out)

        CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_out, S2A_OP%mpi, E_out, S2A_OP%Lx, S2A_OP%Ly)
        IF (ASSOCIATED(pE_in)) CALL FREE_GEMMIE_BUFFER(pE_in)
        IF (ASSOCIATED(pE_out)) CALL FREE_GEMMIE_BUFFER(pE_out)
#endif

    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_A2O_CART(A2O_OP, E_in, Ea, Ha, OP_TYPE)
        TYPE(OPERATOR_D2O_CART), INTENT(INOUT) :: A2O_OP 
        COMPLEX(DP),  INTENT(IN)::E_in(:,:,:,:,:,:,: )
        COMPLEX(DP),  INTENT(INOUT)::Ea(:,:,:,:)
        COMPLEX(DP),  INTENT(INOUT)::Ha(:,:,:,:)
        LOGICAL,  INTENT(IN) :: OP_TYPE
        COMPLEX(DP), POINTER :: pE_in(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE_a(:,:,:,:)
        COMPLEX(DP), POINTER :: pH_a(:,:,:,:)
#ifdef MERGE_PGIEM2G
        CALL PGIEM2G_ALLOCATE_EH(A2O_OP%IE_OP, pE_a, pH_a)
        pE_in=>PGIEM2G_ALLOCATE_E(A2O_OP%IE_OP)
        CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(E_in, A2O_OP%mpi, pE_in)
        IF ( OP_TYPE .NEQV. A2O_OP%OP_TYPE) THEN
            IF ( OP_TYPE .EQV. APPLY_TO_FIELD) THEN
                CALL PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY(A2O_OP%ie_op, A2O_OP%siga, A2O_OP%freq)
            ELSE
                CALL PGIEM2G_SET_FAKE_CONDUCTIVITY_A2O(A2O_OP%ie_op)
            ENDIF
            A2O_OP%OP_TYPE=OP_TYPE
        ENDIF
        CALL PGIEM2G_APPLY_S2O_OP(A2O_OP%ie_op,pE_in, pE_a, pH_a)
        IF (ASSOCIATED(pE_in)) CALL FREE_GEMMIE_BUFFER(pE_in)

        CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_a, A2O_OP%mpi, A2O_OP%Lx, A2O_OP%Ly, Ea)
        IF (ASSOCIATED(pE_a)) CALL FREE_GEMMIE_BUFFER(pE_a)
        CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pH_a, A2O_OP%mpi, A2O_OP%Lx, A2O_OP%Ly, Ha)
        IF (ASSOCIATED(pH_a)) CALL FREE_GEMMIE_BUFFER(pH_a)
#endif
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_BY_ADJOINT_CART(A2O_OP, E, H, E_int)
        TYPE(OPERATOR_D2O_CART), INTENT(INOUT) :: A2O_OP 
        COMPLEX(DP),  INTENT(INOUT)::E_int(:,:,:,:,:,:,: )
        COMPLEX(DP),  INTENT(IN)::E(:,:,:,:)
        COMPLEX(DP),  INTENT(IN)::H(:,:,:,:)
        
        COMPLEX(DP), POINTER :: pE_int(:,:,:,:,:,:,:)=>NULL()
        COMPLEX(DP), POINTER :: pE(:,:,:,:)=>NULL()
        COMPLEX(DP), POINTER :: pH(:,:,:,:)=>NULL()
#ifdef MERGE_PGIEM2G
        CALL PGIEM2G_ALLOCATE_EH(A2O_OP%IE_OP, pE, pH)
        pE_int=>PGIEM2G_ALLOCATE_E(A2O_OP%IE_OP)

        CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(E, A2O_OP%mpi, pE)
        CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(H, A2O_OP%mpi, pH)

        CALL PGIME2G_ADJOINT_RHS(A2O_OP%ie_op,pE, pH, pE_int)
        IF (ASSOCIATED(pE)) CALL FREE_GEMMIE_BUFFER(pE)
        IF (ASSOCIATED(pH)) CALL FREE_GEMMIE_BUFFER(pH)

        CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_int, A2O_OP%mpi,E_int)

        IF (ASSOCIATED(pE_int)) CALL FREE_GEMMIE_BUFFER(pE_int)
#endif
    ENDSUBROUTINE

   SUBROUTINE CREATE_A2A_OPERATOR_PGIEM2G(run_data, I_src, mpi, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        TYPE (PGIEM2G_POL_ORDER_TYPE) :: porder

        IF ( .NOT. A2A_OP%IS_ALLOCATED) THEN
            A2A_OP%mpi=mpi
            porder=PGIEM2G_CREATE_POL_DATA(run_data%CART_Anomaly%Px,&
                run_data%CART_Anomaly%Py, run_data%CART_Anomaly%Pz)

            bkg=GET_PGIEM2G_BKG(run_data)
            anomaly= GET_PGIEM2G_ANOMALY(run_data, bkg)
            CALL PGIEM2G_PREPARE_OPERATOR_A2A(A2A_OP%ie_op,anomaly,bkg,porder, mpi%comm , .TRUE.)
            IF (A2A_OP%ie_op%real_space) THEN
                ALLOCATE(A2A_OP%siga(A2A_OP%ie_op%col%Nz, A2A_OP%ie_op%Nx, A2A_OP%ie_op%Ny_loc))
            ELSE
                A2A_OP%siga=>NULL()
            ENDIF
            A2A_OP%Nu=3*A2A_OP%ie_op%col%Nu*A2A_OP%ie_op%Nx*A2A_OP%ie_op%Ny_loc
            A2A_OP%IS_ALLOCATED=.TRUE.
    
        ENDIF

        IF ( .NOT. A2A_OP%IS_COMPUTED) THEN
            CALL PGIEM2G_Set_Freq(A2A_OP%ie_op%col%bkg, run_data%Sources(I_src)%freq)
            CALL PGIEM2G_CALC_A2A_TENSOR(A2A_OP%ie_op)
            CALL PREPARE_PRECONDITIONERS_BEFORE_FFT(run_data, I_src, A2A_OP)

            CALL PGIEM2G_CALC_FFT_OF_A2A_KERNEL(A2A_OP%ie_op)
            A2A_OP%IS_COMPUTED=.TRUE.
        ENDIF

        CALL MOVE_ARRAY_TO_FIRST_HALF(run_data%siga, mpi, A2A_OP%siga)
        CALL PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY(A2A_OP%ie_op, A2A_OP%siga, run_data%Sources(I_src)%freq)
        CALL PREPARE_PRECONDITIONERS_AFTER_FFT(run_data, I_src, A2A_OP)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_UPPER_BLOCK_PRECONDITIONERS(run_data, I_src, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE (OPERATOR_D2D_MATCH_CART), TARGET, INTENT(INOUT) :: A2A_OP
        TYPE (OPERATOR_D2D_MATCH_CART), POINTER :: pA
        TYPE(FGMRES_CTL_TYPE), POINTER :: fgmres_ctl
        INTEGER :: I, Nprec
       
        CALL GET_FGMRES_FOR_SOURCE(run_data, I_src, fgmres_ctl)

        IF (.NOT. ALLOCATED(fgmres_ctl%Nz)) RETURN
        Nprec=SIZE(fgmres_ctl%Nz)
        pA=>A2A_OP
        DO I=1, Nprec
            CALL PRINTF_LOG('"Upper block" preconditioner with Nz:', fgmres_ctl%Nz(I))
            CALL CREATE_A2A_PRECOND_OP(run_data, I_src, A2A_OP%mpi, &
                fgmres_ctl%Nz(I), pA)
            pA=>pA%PREC_A2A
        ENDDO
    ENDSUBROUTINE
    

    SUBROUTINE CREATE_A2A_PRECOND_OP(run_data, I_src, mpi, Mz, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: Mz
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        TYPE (PGIEM2G_POL_ORDER_TYPE) :: porder
        IF (.NOT. ASSOCIATED(A2A_OP%PREC_A2A)) THEN
            ALLOCATE(A2A_OP%PREC_A2A)
            A2A_OP%PREC_A2A%IS_ALLOCATED=.FALSE.
        ENDIF
        IF ( .NOT. A2A_OP%PREC_A2A%IS_ALLOCATED) THEN
            A2A_OP%PREC_A2A%mpi=mpi
            porder=PGIEM2G_CREATE_POL_DATA(run_data%CART_Anomaly%Px,&
                run_data%CART_Anomaly%Py, run_data%CART_Anomaly%Pz)

            bkg=GET_PGIEM2G_BKG(run_data)
            anomaly= GET_PGIEM2G_ANOMALY(run_data, bkg, Mz)
            CALL PGIEM2G_PREPARE_OPERATOR_A2A(A2A_OP%PREC_A2A%ie_op, anomaly, bkg, porder, mpi%comm, &
                .TRUE., A2A_OP%ie_op%cptrs, .TRUE., .TRUE.)
            A2A_OP%PREC_A2A%Nu=3*A2A_OP%PREC_A2A%ie_op%col%Nu*A2A_OP%PREC_A2A%ie_op%Nx&
                *A2A_OP%PREC_A2A%ie_op%Ny_loc
            A2A_OP%PREC_A2A%IS_ALLOCATED=.TRUE.
            A2A_OP%PREC_A2A%ie_op%G_LDA=A2A_OP%ie_op%G_LDA
            CALL LOGGER('Preconditioner was allocated')
            A2A_OP%PREC_A2A%PREC_A2A=>NULL()
        ENDIF

        IF ( .NOT. A2A_OP%PREC_A2A%IS_COMPUTED) THEN
            CALL PGIEM2G_Set_Freq(A2A_OP%PREC_A2A%ie_op%col%bkg, run_data%Sources(I_src)%freq)
            A2A_OP%PREC_A2A%IS_COMPUTED=.TRUE.
        ENDIF

        A2A_OP%PREC_A2A%IE_OP%G_asymP=>A2A_OP%IE_OP%G_asymP
        A2A_OP%PREC_A2A%IE_OP%G_symmP=>A2A_OP%IE_OP%G_symmP
        A2A_OP%PREC_A2A%IE_OP%G_asymPT=>A2A_OP%IE_OP%G_asymPT
        A2A_OP%PREC_A2A%IE_OP%G_symmPT=>A2A_OP%IE_OP%G_symmPT
        A2A_OP%PREC_A2A%IE_OP%csigb=>A2A_OP%IE_OP%csigb
        A2A_OP%PREC_A2A%IE_OP%sqsigb=>A2A_OP%IE_OP%sqsigb
        A2A_OP%PREC_A2A%siga=>A2A_OP%siga
        CALL PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY(A2A_OP%PREC_A2A%ie_op, A2A_OP%siga, run_data%Sources(I_src)%freq)
#endif
    ENDSUBROUTINE
   
    SUBROUTINE SHRINK_SIGA_TO_LOW_CONTRAST(A2A_OP, th)
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        REAL(DP), INTENT(IN) :: th
#ifdef MERGE_PGIEM2G
        CALL PGEIM2G_SIGA_TO_LOW_CONTRAST(A2A_op%ie_op, th)
#endif
    ENDSUBROUTINE
    
    SUBROUTINE RESTORE_IE_OP_SIGA(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
#ifdef MERGE_PGIEM2G
        CALL PGIEM2G_UPDATE_RE_SIGA(A2A_OP%ie_op, A2A_op%siga)
#endif
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE DROP_INTERNAL_COUNTERS(A2A_OP)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        A2A_OP%ie_op%counter%apply=0
        A2A_OP%ie_op%counter%mult_fftw=0
        A2A_OP%ie_op%counter%mult_fftw_b=0
        A2A_OP%ie_op%counter%mult_zgemv=0
        A2A_OP%ie_op%counter%mult_num=0
        A2A_OP%ie_op%counter%dotprod_num=0
        A2A_OP%ie_op%counter%dotprod=0
        A2A_OP%ie_op%counter%tensor_fft=0
        A2A_OP%ie_op%counter%tensor_calc=0
        A2A_OP%ie_op%counter%plans=0
        A2A_OP%ie_op%counter%solving=0
        IF (ASSOCIATED(A2A_OP%PREC_A2A)) THEN
            CALL DROP_INTERNAL_COUNTERS(A2A_OP%PREC_A2A)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SOLVE_IE_PGIEM2G(A2A_OP, fgmres_ctl, E_bkg,  E_sol, E0)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        TYPE(FGMRES_CTL_TYPE) , INTENT(IN) :: fgmres_ctl
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_bkg(:, :, :,:, :,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E0(:, :, :,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:,:,:,:)

        COMPLEX(DP), POINTER :: pE_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE_sol(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: pE0(:,:,:,:,:,:,:)

#ifdef MERGE_PGIEM2G
        TYPE( PGIEM2G_FGMRES_CTL_TYPE)  :: fgmres
        pE_bkg=>PGIEM2G_ALLOCATE_E(A2A_OP%IE_OP)
        pE_sol=>PGIEM2G_ALLOCATE_E(A2A_OP%IE_OP)
        pE0=>PGIEM2G_ALLOCATE_E(A2A_OP%IE_OP)
        
        CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(E_bkg, A2A_op%mpi, pE_bkg)

        fgmres%misfit           = fgmres_ctl%misfit
        fgmres%fgmres_maxit     = fgmres_ctl%fgmres_maxit
        fgmres%gmres_buf        = fgmres_ctl%gmres_buf
        fgmres%fgmres_buf       = fgmres_ctl%fgmres_buf

        IF (ALLOCATED(E0)) THEN
            CALL CONVERT_FIELD_GEMMIE_TO_PGIEM2G(E0, A2A_op%mpi, pE0)
            CALL PGIEM2G_SOLVE_EQUATION(A2A_OP%ie_op, fgmres, pE_bkg, pE_sol, pE0)
        ELSE
            IF (ASSOCIATED(pE0)) pE0=C_ZERO !pE_bkg
            CALL SCALE_E_GUESS_OPT_CART(A2A_OP, pE_bkg, pE0)
            CALL PGIEM2G_SOLVE_EQUATION(A2A_OP%ie_op, fgmres, pE_bkg, pE_sol, pE0)
        ENDIF
        CALL CONVERT_FIELD_PGIEM2G_TO_GEMMIE(pE_sol, A2A_OP%mpi, E_sol)

        IF (ASSOCIATED(pE_bkg)) CALL FREE_GEMMIE_BUFFER(pE_bkg)
        IF (ASSOCIATED(pE_sol)) CALL FREE_GEMMIE_BUFFER(pE_sol)
        IF (ASSOCIATED(pE0))    CALL FREE_GEMMIE_BUFFER(pE0)

#endif
    ENDSUBROUTINE

   RECURSIVE SUBROUTINE DEALLOCATE_A2A_CART(A2A_OP)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
#ifdef MERGE_PGIEM2G
!       IF (ASSOCIATED(A2A_OP%PREC_OP)) CALL DEALLOCATE_A2A_CART(A2A_OP%PREC_OP)
        CALL PGIEM2G_DELETE_OPERATOR_A2A(A2A_OP%IE_OP)
#endif
        A2A_OP%IS_ALLOCATED=.FALSE.
        A2A_OP%IS_COMPUTED=.FALSE.
        IF (ASSOCIATED(A2A_OP%siga)) THEN
            DEALLOCATE(A2A_OP%siga)
            A2A_OP%siga=>NULL()
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_S2A_CART(S2A_OP)
        TYPE(OPERATOR_D2D_CART), INTENT(INOUT) :: S2A_OP
#ifdef MERGE_PGIEM2G
        CALL PGIEM2G_DELETE_OPERATOR_A2A(S2A_OP%IE_OP)
#endif
        S2A_OP%IS_ALLOCATED=.FALSE.
        S2A_OP%IS_COMPUTED=.FALSE.
    ENDSUBROUTINE

    SUBROUTINE REWIND_A2A_CART(A2A_OP)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        A2A_OP%IS_COMPUTED=.FALSE.
    ENDSUBROUTINE

    SUBROUTINE REWIND_A2O_CART(A2O_OP)
        TYPE(OPERATOR_D2O_CART), INTENT(INOUT) :: A2O_OP
        A2O_OP%IS_COMPUTED=.FALSE.
    ENDSUBROUTINE

    SUBROUTINE REWIND_D2D_CART(S2A_OP)
        TYPE(OPERATOR_D2D_CART), INTENT(INOUT) :: S2A_OP
        S2A_OP%IS_COMPUTED=.FALSE.
    ENDSUBROUTINE

    SUBROUTINE CREATE_A2O_OPERATOR_PGIEM2G(run_data, A_or_S, Apply_to_EJ, mpi, I_src, USE_CACHED_OP, A2O_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S, Apply_to_EJ
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: I_src
        LOGICAL, INTENT(IN) :: USE_CACHED_OP
        TYPE (OPERATOR_D2O_CART), INTENT(INOUT) :: A2O_OP
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_DOMAIN_TYPE) :: src_domain
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        TYPE (PGIEM2G_POL_ORDER_TYPE) :: porder

        IF (.NOT. A2O_OP%IS_COMPUTED .OR. .NOT. USE_CACHED_OP ) THEN 
            IF ( .NOT. A2O_OP%IS_ALLOCATED) THEN
                bkg=GET_PGIEM2G_BKG(run_data)

                IF ( A_or_S .EQV. SOURCE_IS_ANOMALY) THEN 
                    porder=PGIEM2G_CREATE_POL_DATA(run_data%CART_Anomaly%Px,&
                        run_data%CART_Anomaly%Py, run_data%CART_Anomaly%Pz)
                    src_domain= GET_PGIEM2G_ANOMALY(run_data, bkg)
                    A2O_OP%Lx=[1, src_domain%Nx]
                    A2O_OP%Ly=[1, src_domain%Ny]
                ELSE
                    porder=PGIEM2G_CREATE_POL_DATA(&
                        run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Px, &
                        run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Py, &
                        run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Pz)

                    src_domain=GET_PGIEM2G_DOMAIN_SRC(run_data, bkg, I_src)
                    IF (run_data%solver%PROBLEM_TYPE==PROBLEM_1D) THEN
                        A2O_OP%Lx=[1, src_domain%Nx]
                        A2O_OP%Ly=[1, src_domain%Ny]
                    ELSE
                        
                    ENDIF
                ENDIF

                CALL PGIEM2G_ALLOCATE_OPERATOR_A2O(run_data%Cart_recvs%depths, &
                    run_data%Cart_recvs%xshifts, run_data%Cart_recvs%yshifts, &
                    src_domain, bkg, porder, mpi%comm , .TRUE., A2O_OP%ie_op)

                IF ( Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN
                    IF (A2O_OP%ie_op%real_space) THEN
                        ALLOCATE(A2O_OP%siga(A2O_OP%ie_op%col%Nz, A2O_OP%ie_op%Nx, A2O_OP%ie_op%Ny_loc))
                    ELSE
                        A2O_OP%siga=>NULL()
                    ENDIF
                ENDIF

                A2O_OP%IS_ALLOCATED=.TRUE.
                CALL SET_LATERAL_LIMITS_FOR_OUTPUT(run_data, A_or_S,  I_src,  A2O_OP%Lx, A2O_OP%Ly)

            ENDIF

            CALL PGIEM2G_Set_Freq(A2O_OP%ie_op%col%bkg, run_data%Sources(I_src)%freq)
            CALL PGIEM2G_CalcRecalculationGreenTensor(A2O_OP%ie_op)
            CALL PGIEM2G_CALC_FFT_OF_A2O_KERNEL(A2O_OP%ie_op)

            A2O_OP%OP_TYPE=Apply_to_EJ
            A2O_OP%freq=run_data%Sources(I_src)%freq
            A2O_OP%IS_COMPUTED=.TRUE.
            A2O_OP%mpi=mpi
        ENDIF

        IF ( Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN
            CALL MOVE_ARRAY_TO_FIRST_HALF(run_data%siga, mpi, A2O_OP%siga)
            CALL PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY(A2O_OP%ie_op, A2O_OP%siga, run_data%Sources(I_src)%freq)
        ELSE
            CALL PGIEM2G_SET_FAKE_CONDUCTIVITY_A2O(A2O_OP%ie_op)
        ENDIF
#endif
    ENDSUBROUTINE

    SUBROUTINE CREATE_S2A_OPERATOR_PGIEM2G(run_data, I_src, mpi, S2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_CART), INTENT(INOUT) :: S2A_OP
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly
        TYPE (PGIEM2G_DOMAIN_TYPE) :: src_domain
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        TYPE (PGIEM2G_POL_ORDER_TYPE) :: porder
        
        bkg=GET_PGIEM2G_BKG(run_data)
        src_domain=GET_PGIEM2G_DOMAIN_SRC(run_data, bkg, I_src)

        IF ( .NOT. S2A_OP%IS_ALLOCATED) THEN
            porder=PGIEM2G_CREATE_POL_DATA(run_data%CART_Anomaly%Px,&
                run_data%CART_Anomaly%Py, run_data%CART_Anomaly%Pz)
          
            S2A_OP%P(E_X)=run_data%CART_Anomaly%Px
            S2A_OP%P(E_Y)=run_data%CART_Anomaly%Py
            S2A_OP%P(E_Z)=run_data%CART_Anomaly%Pz

            anomaly= GET_PGIEM2G_ANOMALY(run_data, bkg)
            CALL PGIEM2G_PREPARE_OPERATOR_S2A(S2A_OP%ie_op,src_domain, &
                anomaly, bkg, porder, mpi%comm, .TRUE.)
            S2A_OP%IS_ALLOCATED=.TRUE.
            CALL SET_LATERAL_LIMITS_FOR_OUTPUT(run_data, SOURCE_IS_NOT_ANOMALY,  I_src,  S2A_OP%Lx, S2A_OP%Ly)
        ENDIF

        CALL PGIEM2G_Set_Freq(S2A_OP%ie_op%col%bkg, run_data%Sources(I_src)%freq)
        CALL PGIEM2G_CALC_S2A_TENSOR(src_domain, S2A_OP%ie_op)

        CALL PGIEM2G_CALC_FFT_OF_A2A_KERNEL(S2A_OP%ie_op)

        S2A_OP%mpi=mpi
        S2A_OP%IS_COMPUTED=.TRUE.
    ENDSUBROUTINE

    SUBROUTINE SET_LATERAL_LIMITS_FOR_OUTPUT(run_data, A_or_S,  I_src,  Lx, Ly)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S
        INTEGER, INTENT(IN) :: I_src
        INTEGER, INTENT(OUT) :: Lx(2), Ly(2)

        IF ( A_or_S .EQV. SOURCE_IS_ANOMALY) THEN 
            Lx=[1, run_data%CART_Anomaly%Nx]
            Ly=[1, run_data%CART_Anomaly%Ny]
        ELSE
            IF (run_data%solver%PROBLEM_TYPE==PROBLEM_1D) THEN
                Lx=[1, run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Nx]
                Ly=[1, run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Ny]
            ELSE
                ASSOCIATE(src_domain=>run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain, &
                        anomaly=>run_data%CART_Anomaly)
                    Lx(1)=NINT((anomaly%X_origin-src_domain%X_origin)/anomaly%dx)+1
                    Ly(1)=NINT((anomaly%Y_origin-src_domain%Y_origin)/anomaly%dy)+1

                    Lx(2)=Lx(1)+anomaly%Nx-1
                    Ly(2)=Ly(1)+anomaly%Ny-1
                END ASSOCIATE
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_A2O_CART(A2O_OP)
        TYPE(OPERATOR_D2O_CART), INTENT(INOUT) :: A2O_OP
        CALL PGIEM2G_DELETE_OPERATOR_A2O(A2O_OP%IE_OP)
        A2O_OP%IS_ALLOCATED=.FALSE.
        A2O_OP%IS_COMPUTED=.FALSE.
        IF (ASSOCIATED(A2O_OP%siga)) THEN
            DEALLOCATE(A2O_OP%siga)
            A2O_OP%siga=>NULL()
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_MT_NORMAL_FIELD(run_data, I_src,  E_n, H_n)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        COMPLEX(DP),  INTENT(INOUT)::E_n(:,:,:,:)
        COMPLEX(DP),  INTENT(INOUT)::H_n(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: F0(:,:,:,:)
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        REAL(DP), ALLOCATABLE :: zrecv(:)
        
        bkg=GET_PGIEM2G_BKG(run_data)
        CALL PGIEM2G_Set_Freq(bkg, run_data%Sources(I_src)%freq)
        IF (run_data%Sources(I_src)%src_type==MT_PX_SOURCE) THEN
            ALLOCATE(F0(SIZE(E_n,1), PGIEM2G_EX:PGIEM2G_HZ, SIZE(E_n,3), SIZE(E_n,4)))
            ALLOCATE(zrecv(SIZE(E_n,1)))
            CALL SET_ZRECV(run_data%Cart_recvs, zrecv)
            F0=C_ZERO
            CALL PGIME2G_MT_NORMAL_FILED (PGIEM2G_EX,bkg, zrecv, F0)  
            E_n=F0(:, PGIEM2G_EX:PGIEM2G_EZ,:,:)
            H_n=F0(:, PGIEM2G_HX:PGIEM2G_HZ,:,:)
        ENDIF

        IF (run_data%Sources(I_src)%src_type==MT_PY_SOURCE) THEN
            ALLOCATE(F0(SIZE(E_n,1), PGIEM2G_EX:PGIEM2G_HZ, SIZE(E_n,3), SIZE(E_n,4)))
            ALLOCATE(zrecv(SIZE(E_n,1)))
            CALL SET_ZRECV(run_data%Cart_recvs, zrecv)
            F0=C_ZERO
            CALL PGIME2G_MT_NORMAL_FILED (PGIEM2G_EY,bkg, zrecv, F0)  
            E_n=F0(:, PGIEM2G_EX:PGIEM2G_EZ,:,:)
            H_n=F0(:, PGIEM2G_HX:PGIEM2G_HZ,:,:)
        ENDIF
    ENDSUBROUTINE 

    SUBROUTINE SET_ZRECV(recvs, zrecv)
        TYPE (CART_RECEIVERS_TYPE), INTENT(IN) :: recvs
        REAL(DP), INTENT(OUT) :: zrecv(:)
        INTEGER :: Iz, Nm, Ir
        Nm=SIZE(recvs%xshifts)
        Ir=0
        DO Iz=1, SIZE(recvs%depths)
            zrecv(Ir+1:Ir+Nm)=recvs%depths(Iz)
            Ir=Ir+Nm
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_MT_RHS(run_data, I_src,  E_bkg)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        COMPLEX(DP),INTENT(OUT)::E_bkg(:,:,:,:,:,:,:)
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly

        COMPLEX(DP), ALLOCATABLE::tmp(:,:,:,:,:,:,:)
        INTEGER :: ES(7)
        
        bkg=GET_PGIEM2G_BKG(run_data)
        CALL PGIEM2G_Set_Freq(bkg, run_data%Sources(I_src)%freq)
        anomaly= GET_PGIEM2G_ANOMALY(run_data, bkg)
        IF (run_data%Sources(I_src)%src_type==MT_PX_SOURCE) THEN
            ES=CSHIFT(SHAPE(E_bkg), 1)
            ALLOCATE(tmp(ES(1), ES(2), ES(3), ES(4), ES(5), ES(6), ES(7)))
            CALL PGIEM2G_MT_RHS (PGIEM2G_EX,bkg, anomaly, tmp )
            E_bkg=RESHAPE(tmp, SHAPE(E_bkg), ORDER=PERM_P_TO_G)

        ELSEIF (run_data%Sources(I_src)%src_type==MT_PY_SOURCE) THEN
            ES=CSHIFT(SHAPE(E_bkg), 1)
            ALLOCATE(tmp(ES(1), ES(2), ES(3), ES(4), ES(5), ES(6), ES(7)))
            CALL PGIEM2G_MT_RHS  (PGIEM2G_EY,bkg, anomaly, tmp )  
            E_bkg=RESHAPE(tmp, SHAPE(E_bkg), ORDER=PERM_P_TO_G)
        ENDIF
    ENDSUBROUTINE 


    FUNCTION GET_SIGB_A2A_CART(A2A_OP, Iz) RESULT(sigb)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: Iz
        COMPLEX(DP) :: sigb
        INTEGER :: I_bkg
        I_bkg=A2A_OP%IE_OP%col%Lnumber(Iz)
        sigb=A2A_OP%IE_OP%csigb(I_bkg)
    ENDFUNCTION

    SUBROUTINE GET_PGIEM2G_BKG_BY_GEMMIE_BKG(gemmie_bkg, bkg)
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: gemmie_bkg
        TYPE (PGIEM2G_BKG_DATA_TYPE), INTENT(OUT) :: bkg
        INTEGER :: N, I

        N=gemmie_bkg%Nl
        bkg%Nl=gemmie_bkg%Nl

        ALLOCATE (bkg%sigma(N), bkg%thick(1:N-1), bkg%depth(1:N-1),bkg%csigma(0:N))
        ALLOCATE (bkg%k(0:N),bkg%k2(0:N))
        bkg%sigma=gemmie_bkg%sigma
        bkg%depth=gemmie_bkg%r
        bkg%thick(1)=bkg%depth(1)
        DO I=2,N-1
            bkg%thick(I)=bkg%depth(I)-bkg%depth(I-1)
        END DO

        bkg%sigma_space=gemmie_bkg%OUTSIDE_CONDUCTITY
    ENDSUBROUTINE

    FUNCTION  GET_PGIEM2G_BKG(run_data) RESULT(bkg)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        CALL GET_PGIEM2G_BKG_BY_GEMMIE_BKG(run_data%work_bkg, bkg)
    ENDFUNCTION

    FUNCTION  GET_PGIEM2G_ANOMALY(run_data, bkg, Mz) RESULT(anomaly)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (PGIEM2G_BKG_DATA_TYPE), INTENT(IN) :: bkg
        INTEGER, OPTIONAL,  INTENT(IN)  :: Mz
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly
        IF (PRESENT(Mz)) THEN
            anomaly=GET_PGIEM2G_DOMAIN(run_data%Cart_Anomaly, Mz)
        ELSE
            anomaly=GET_PGIEM2G_DOMAIN(run_data%Cart_Anomaly)
        ENDIF
        CALL PGIEM2G_SET_BKG_LAYERS(bkg, anomaly)
    ENDFUNCTION

    FUNCTION  GET_PGIEM2G_DOMAIN_SRC(run_data, bkg, I_src) RESULT(domain)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (PGIEM2G_BKG_DATA_TYPE), INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: I_src
        TYPE (PGIEM2G_DOMAIN_TYPE) :: domain
        domain=GET_PGIEM2G_DOMAIN(run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain)
        CALL PGIEM2G_SET_BKG_LAYERS(bkg, domain)
    ENDFUNCTION

    FUNCTION  GET_PGIEM2G_DOMAIN(Cart_domain, Mz) RESULT(PGIEM2G_domain)
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Cart_domain
        INTEGER, OPTIONAL, INTENT(IN) :: Mz
        TYPE (PGIEM2G_DOMAIN_TYPE) :: PGIEM2G_domain
        INTEGER :: Nz
        Nz=CART_Domain%Nz
        IF (PRESENT(Mz)) Nz=MIN(Mz, Nz)

        PGIEM2G_domain%Nx=CART_Domain%Nx
        PGIEM2G_domain%Ny=CART_Domain%Ny
        PGIEM2G_domain%Nz=Nz
        PGIEM2G_domain%dx=CART_Domain%dx
        PGIEM2G_domain%dy=CART_Domain%dy
        ALLOCATE(PGIEM2G_domain%z(0: Nz), PGIEM2G_domain%Lnumber(0: Nz))
        ALLOCATE(PGIEM2G_domain%dz(1: Nz))
        PGIEM2G_domain%z=CART_Domain%z(0: Nz)
        PGIEM2G_domain%dz=PGIEM2G_domain%z(1:PGIEM2G_domain%Nz)-PGIEM2G_domain%z(0:PGIEM2G_domain%Nz-1)

    ENDFUNCTION

    SUBROUTINE PREPARE_PRECONDITIONERS_BEFORE_FFT(run_data, I_src, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        TYPE(FGMRES_CTL_TYPE), POINTER  :: fgmres_ctl
        TYPE (DIAG_PRECOND_DATA), POINTER :: PREC_D
        CALL GET_FGMRES_FOR_SOURCE(run_data, I_src, fgmres_ctl)
        IF (fgmres_ctl%PRECOND_TYPE==PRECOND_NO) RETURN
        SELECTCASE (fgmres_ctl%PRECOND_TYPE) 
            CASE (PRECOND_NO)
                RETURN
            CASE (PRECOND_DIAG)
                ALLOCATE(PREC_D)
                A2A_OP%PREC_OP=>PREC_D
                CALL EXTRACT_MAIN_DIAG_FROM_A2A(A2A_OP, PREC_D)
            CASE (PRECOND_BLOCK_DIAG)
            CASE (PRECOND_UBLOCK)
            CASE DEFAULT    
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE PREPARE_PRECONDITIONERS_AFTER_FFT(run_data, I_src, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        TYPE(FGMRES_CTL_TYPE), POINTER  :: fgmres_ctl
        CALL GET_FGMRES_FOR_SOURCE(run_data, I_src, fgmres_ctl)
        IF (fgmres_ctl%PRECOND_TYPE==PRECOND_NO) RETURN
        SELECTCASE (fgmres_ctl%PRECOND_TYPE) 
            CASE (PRECOND_NO)
                CALL PREPARE_UPPER_BLOCK_PRECONDITIONERS(run_data, &
                    I_src, A2A_OP)
                RETURN
            CASE (PRECOND_DIAG)
                CALL GET_CONDUCTIVITY_FACTOR(A2A_OP)
            CASE (PRECOND_BLOCK_DIAG)
            CASE (PRECOND_UBLOCK)
                CALL PREPARE_UPPER_BLOCK_PRECONDITIONERS(run_data, &
                    I_src, A2A_OP)
            CASE DEFAULT    
        ENDSELECT
    ENDSUBROUTINE


    SUBROUTINE EXTRACT_MAIN_DIAG_FROM_A2A(A2A_OP, PREC_D)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        TYPE (DIAG_PRECOND_DATA), INTENT(INOUT) :: PREC_D
        COMPLEX(DP), POINTER  :: D(:)
        COMPLEX(DP), POINTER :: p5(:, :, :,  :, :)
        INTEGER :: N, LB(6) 
        INTEGER :: Px, Py, Pz, Nz, N1
        INTEGER :: Ipx, Ipy, Ipz, Iz, Icmp
        INTEGER :: Jpx, Jpy,  Jcmp, Jd
        REAL(DP) :: S
        INTEGER, PARAMETER :: G_CMP(3)=[1, 3, 4]
        Px=A2A_OP%ie_op%col%Px
        Py=A2A_OP%ie_op%col%Py
        Pz=A2A_OP%ie_op%col%Pz
        Nz=A2A_OP%ie_op%col%Nz
        N=(Pz+1)*(Px+1)*(Py+1)*Nz*3
        N1=N/Nz
        CALL ALLOCATE_GEMMIE_BUFFER(N, D)
        IF (A2A_OP%mpi%master) THEN
            LB=LBOUND(A2A_OP%ie_op%G_symmPT)
            p5(1:3, 0:Pz, 0:Px, 0:Py, 1:Nz)=>D
            DO Iz=1, Nz
                DO Ipy=0, Py
                    Jpy=((Ipy+1)*(Ipy+2))/2-1
                    DO Ipx=0, Px
                        Jpx=((Ipx+1)*(Ipx+2))/2-1
                        Jpx=GET_REPACK_INDEX(Jpx)-1
                        DO Ipz=0, Pz
                            Jd=Ipz+(Pz+1)*(Iz-1)+1
                            Jd=(Jd*(Jd+1))/2
                            S=(R_TWO*Ipz+1)*(R_TWO*Ipy+1)*(R_TWO*Ipx+1)/A2A_OP%ie_op%col%dz(Iz)
                            DO Icmp=1,3
                                Jcmp=G_CMP(Icmp)
                                p5(Icmp, Ipz, Ipx, Ipy, Iz)=&
                                    A2A_OP%ie_op%G_symmPT(&
                                    Jd, Jpx, Jpy, Jcmp, LB(5), LB(6))&
                                    *S    
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
        CALL BROADCAST(D, A2A_OP%mpi)
        PREC_D%D(1:N1, 1:Nz)=>D
    ENDSUBROUTINE
    
    SUBROUTINE GET_CONDUCTIVITY_FACTOR(A2A_OP)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET, INTENT(IN) :: A2A_OP
        TYPE (DIAG_PRECOND_DATA), POINTER :: PREC_D
        INTEGER :: N,  N3(3), L
        INTEGER :: Ix, Iy, Iz
        COMPLEX(DP) :: asiga, dsig
        COMPLEX(DP), POINTER :: p4(:, :, :, :), p(:)
        SELECTTYPE (p_tmp=>A2A_OP%PREC_OP)
        TYPE IS (DIAG_PRECOND_DATA)
                PREC_D=>p_tmp
        ENDSELECT
        N=A2A_OP%Nu/2
        IF (.NOT. ASSOCIATED(PREC_D%inv_main_diag)) THEN
             CALL ALLOCATE_GEMMIE_BUFFER(N, PREC_D%inv_main_diag)
        ENDIF
        IF (A2A_OP%ie_op%real_space) THEN
            N3=SHAPE(A2A_OP%ie_op%csiga)
            L=SIZE(PREC_D%D,1)
            CALL ALLOCATE_GEMMIE_BUFFER(PRODUCT(N3)*L, p)
            p4(1:N3(3), 1:L,  1:N3(1), 1:N3(2))=>p
            DO Iy=1, N3(2)
                DO Ix=1, N3(1)
                    DO Iz=1, N3(3)
                        dsig=A2A_OP%ie_op%csiga(Ix, Iy, Iz)-A2A_OP%ie_op%csigb(Iz)
                        asiga=C_TWO*A2A_OP%ie_op%sqsigb(Iz)**2&
                            /(A2A_OP%ie_op%csiga(Ix, Iy, Iz)+CONJG(A2A_OP%ie_op%csigb(Iz)))
                        p4(Iz, :,  Ix, Iy)=C_ONE/(asiga*(C_ONE-dsig*PREC_D%D(:, Iz)))
                    ENDDO
                ENDDO
            ENDDO
        ELSE
            p=>NULL()
            p4=>NULL()
        ENDIF
        CALL REDISTRIBUTE_FROM_PGIEM2G_RS_AND_TRANSPOSE(A2A_OP, p, PREC_D%inv_main_diag)

        CALL FREE_GEMMIE_BUFFER(p)
        CALL FREE_GEMMIE_BUFFER(PREC_D%D)
        PREC_D%D=>NULL()
        PREC_D%Main_OP=>A2A_OP
    ENDSUBROUTINE

    SUBROUTINE SCALE_E_GUESS_OPT_CART(A2A_OP, pE_bkg, pE_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), POINTER, INTENT(IN) ::  pE_bkg(:, :, :,:,:,:,:)
        COMPLEX(DP), POINTER, INTENT(IN) ::  pE_guess(:, :, :,:,:,:,:)
        COMPLEX(DP), POINTER ::  pE_tmp(:, :, :,:,:,:,:)
        COMPLEX(DP) :: a(2)
        pE_tmp=>PGIEM2G_ALLOCATE_E(A2A_OP%IE_OP)
        CALL PGIEM2G_APPLY_GREENS_OPERATOR(A2A_OP%ie_op, pE_guess, pE_tmp, &
            PGIEM2G_APPLY_TO_FIELD)
        IF (ASSOCIATED(pE_tmp)) THEN
            pE_tmp=pE_guess-pE_tmp
            a(1)=DOT_PRODUCT_ARR(SIZE(pE_tmp), pE_tmp, pE_bkg)
            a(2)=DOT_PRODUCT_ARR(SIZE(pE_tmp), pE_tmp, pE_tmp)
            CALL FREE_GEMMIE_BUFFER(pE_tmp)
        ELSE 
            a=C_ZERO
        ENDIF
        CALL GET_ARRAY_SUM(a, A2A_OP%mpi)
        IF (ASSOCIATED(pE_guess)) THEN
            pE_guess=pE_guess*a(1)/a(2)
        ENDIF
    ENDSUBROUTINE
#define use_op 
    SUBROUTINE UPDATE_E_GUESS_BY_SCALING_CART_1(A2A_OP, pE_bkg, pE_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), TARGET, INTENT(IN) ::  pE_bkg(:)
        COMPLEX(DP), TARGET, INTENT(INOUT) ::  pE_guess(:)
        COMPLEX(DP), POINTER ::  pE_tmp(:)
        COMPLEX(DP) :: a(2)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(pE_bkg), pE_tmp)

        CALL APPLY_A2A_CART_CIE (A2A_OP, pE_guess, pE_tmp)
        IF (ASSOCIATED(pE_tmp)) THEN
            a(1)=DOT_PRODUCT_ARR(SIZE(pE_tmp), pE_tmp, pE_bkg)
            a(2)=DOT_PRODUCT_ARR(SIZE(pE_tmp), pE_tmp, pE_tmp)
        ELSE 
            a=C_ZERO
        ENDIF
        CALL GET_ARRAY_SUM(a, A2A_OP%mpi)
        IF (SIZE(pE_guess)>0) THEN
#ifndef use_op
            pE_guess=pE_guess*a(1)/a(2)
#else
            pE_guess=pE_bkg-(pE_tmp-pE_guess)*a(1)/a(2)
#endif
        ENDIF
        CALL FREE_GEMMIE_BUFFER(pE_tmp)
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_E_GUESS_BY_SCALING_CART_2(A2A_OP, pE_bkg, pE_guess0, pE_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), TARGET, INTENT(IN) ::  pE_bkg(:)
        COMPLEX(DP), TARGET, INTENT(IN) ::  pE_guess0(:)
        COMPLEX(DP), TARGET, INTENT(INOUT) ::  pE_guess(:)
        COMPLEX(DP), POINTER ::  pE_tmp(:,:)
        COMPLEX(DP) :: a(2, 3), b(2)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(pE_bkg), 2, pE_tmp)

        CALL APPLY_A2A_CART_CIE (A2A_OP, pE_guess0, pE_tmp(:, 1))
        CALL APPLY_A2A_CART_CIE (A2A_OP, pE_guess, pE_tmp(:, 2))


        IF (SIZE(pE_bkg)>0) THEN
            a(1, 1)=DOT_PRODUCT(pE_tmp(:, 1), pE_tmp(:, 1))
            a(1, 2)=DOT_PRODUCT(pE_tmp(:, 1), pE_tmp(:, 2))
            a(2, 2)=DOT_PRODUCT(pE_tmp(:, 2), pE_tmp(:, 2))

            a(2, 1)=CONJG(a(1,2))

            a(1, 3)=DOT_PRODUCT(pE_tmp(:, 1), pE_bkg)
            a(2, 3)=DOT_PRODUCT(pE_tmp(:, 2), pE_bkg)
        ELSE 
            a=C_ZERO
        ENDIF
        CALL GET_ARRAY_SUM(a, A2A_OP%mpi)

        b(1) = -(a(1,2)*a(2,3)-a(1,3)*a(2,2))/(a(1,1)*a(2,2)-a(1,2)*a(2,1))
        b(2) = (a(1,1)*a(2,3)-a(1,3)*a(2,1))/(a(1,1)*a(2,2)-a(1,2)*a(2,1))

        IF (SIZE(pE_guess)>0) THEN
#ifndef use_op
            pE_guess=pE_guess0*b(1)+pE_guess*b(2)
#else
            pE_guess=pE_bkg-((pE_tmp(:,1)-pE_guess0)*b(1)+(pE_tmp(:,2)-pE_guess)*b(2))
#endif
        ENDIF
        CALL FREE_GEMMIE_BUFFER(pE_tmp)
    ENDSUBROUTINE



!#define galerkin
    SUBROUTINE GET_E_GUESS_OPT_IN_SPAN_CART(N_approx, A2A_OP, E_bkg, E_guess, E_res, REL_M)
        INTEGER, INTENT(IN) :: N_approx
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),  INTENT(IN)::E_bkg(:,:,:,:,:,:,: )
        TYPE(COMPLEX_ARRAY_7), INTENT(IN) :: E_guess(:)
        COMPLEX(DP),  INTENT(INOUT)::E_res(:,:,:,:,:,:,:)
        REAL(DP), INTENT(OUT), OPTIONAL :: REL_M(2)
        TYPE(COMPLEX_ARRAY_7) :: F_guess(SIZE(E_guess))
        COMPLEX(DP) :: A(N_approx, N_approx)
        COMPLEX(DP) :: B(N_approx), M(2)
        REAL(DP) ::  RM(2)
        INTEGER :: I, J
        
        CALL ALLOCATE_TMP_ARRAYS(E_guess, F_guess)
        DO I=1, N_approx
            CALL APPLY_OPERATOR_A2A_CART(A2A_OP, E_guess(I)%A, F_guess(I)%A, &
               APPLY_GREENS_TENSOR_TO_FIELD)
           F_guess(I)%A=E_guess(I)%A-F_guess(I)%A
           CALL APPLY_A2A_LEFT_PRECONDITIONER(A2A_OP, F_guess(I)%A)

        ENDDO
        E_res=E_bkg
        CALL APPLY_A2A_LEFT_PRECONDITIONER(A2A_OP, E_res)


        DO I=1, N_approx
            DO J=I, N_approx
                A(I,J)=DOT_PRODUCT_ARR2(F_guess(I), F_guess(J))
                A(J,I)=CONJG(A(I,J))
            ENDDO
            B(I)=DOT_PRODUCT_ARR(SIZE(E_bkg), F_guess(I)%A, E_res)
        ENDDO

        CALL GET_ARRAY_SUM(A, A2A_OP%mpi)
        CALL GET_ARRAY_SUM(B, A2A_OP%mpi)

        CALL SOLVE_CMPLX_SLE(A, B)

        M(2)=DOT_PRODUCT_ARR(SIZE(E_res), E_res, E_res)

        E_res=-E_res
        DO I=1, N_approx
            E_res=E_res+B(I)*F_guess(I)%A
        ENDDO

        M(1)=DOT_PRODUCT_ARR(SIZE(E_res), E_res, E_res)

        CALL GET_ARRAY_SUM(M, A2A_op%mpi)
        RM=REAL(M, DP)
        RM=SQRT(RM)
        RM(2)=RM(1)/RM(2)

        CALL FREE_GEMMIE_BUFFER(F_guess(1)%A)
        IF (RM(2) >R_ONE) THEN
            E_res=E_bkg
            IF (PRESENT(REL_M)) THEN
                REL_M=RM
                CALL LOGGER('Looks like the linear for guess fit is ILL-posed')
                CALL LOGGER('The initial guess is changed to E_bkg')
            ENDIF
            RETURN
        ENDIF

        IF (PRESENT(REL_M)) THEN
            REL_M=RM
            CALL PRINTF_LOG("Misfit at guess:", REL_M) 
        ENDIF

        E_res=C_ZERO
        DO I=1, N_approx
            E_res=E_res+B(I)*E_guess(I)%A
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_TMP_ARRAYS(E_guess, F_guess)
        TYPE(COMPLEX_ARRAY_7), INTENT(IN) :: E_guess(:)
        TYPE(COMPLEX_ARRAY_7), INTENT(INOUT) :: F_guess(:)
        COMPLEX(DP), POINTER  ::p2(:,:)
        INTEGER(C_INTPTR_T) ::N1, N2
        INTEGER :: I, ES(7)
        N1=SIZE(E_guess(1)%A)
        N2=SIZE(E_guess)
        CALL ALLOCATE_GEMMIE_BUFFER(N1, N2, p2)
        ES=SHAPE(E_guess(1)%A)
        DO I=1, SIZE(E_guess)
            F_guess(I)%&
                &A(1:ES(1), 1:ES(2), 1:ES(3), 1:ES(4), 1:ES(5), 1:ES(6), 1:ES(7))=>p2(:, I)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE APPLY_A2A_LEFT_PRECONDITIONER(A2A_op, E)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),  INTENT(INOUT)::E(:,:,0:,0:,0:,:,: )
        INTEGER::Iz
        INTEGER::Ix, Iy, Icmp
        INTEGER::Ipx,Ipy,Ipz
        REAL(DP)::S
#ifndef NO_PGIEM2G

        DO Iy=1, SIZE(E,7)
            DO Ix=1, SIZE(E,6)
                DO Ipy=0, SIZE(E, 5)-1
                    DO Ipx=0, SIZE(E,4)-1
                        DO Ipz=0, SIZE(E,3)-1
                            DO Icmp=1, 3
                                DO Iz=1, SIZE(E, 1)
                                    S=A2A_OP%IE_OP%col%sqdz(Iz)/A2A_OP%ie_op%col%pnorm(Ipz,Ipx,Ipy)
                                    E(Iz,Icmp, Ipz,Ipx,Ipy,Ix,Iy)=A2A_OP%IE_OP%sqsigb(Iz)*&
                                        &E(Iz,Icmp, Ipz,Ipx,Ipy,Ix,Iy)*S
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
#endif
    ENDSUBROUTINE
    
    SUBROUTINE CALC_REL_DIFFERENCE_E_FIELD_CART_L2(A2A_OP, E0, E, M)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) ::  E0(:, :, 0:,0:,0:,:,:)
        COMPLEX(DP), INTENT(IN) ::  E(:, :, 0:,0:,0:,:,:)
        REAL(DP), INTENT(OUT) :: M(3)
        INTEGER::Iz
        INTEGER::Ix, Iy, Icmp
        INTEGER::Ipx,Ipy,Ipz
        COMPLEX(DP) :: M1, M2, S
        M=R_ZERO
#ifndef NO_PGIEM2G
        M1=C_ZERO
        M2=C_ZERO
        DO Iy=1, SIZE(E,7)
            DO Ix=1, SIZE(E,6)
                DO Ipy=0, SIZE(E, 5)-1
                    DO Ipx=0, SIZE(E,4)-1
                        DO Ipz=0, SIZE(E,3)-1
                            DO Icmp=1, 3
                                DO Iz=1, SIZE(E, 1)
                                    S=A2A_OP%IE_OP%col%sqdz(Iz)/A2A_OP%ie_op%col%pnorm(Ipz,Ipx,Ipy)
                                    M1=E(Iz,Icmp, Ipz,Ipx,Ipy,Ix,Iy)-E0(Iz,Icmp, Ipz,Ipx,Ipy,Ix,Iy)
                                    M1=M1*S
                                    M(1)=ABS(M1)**2+M(1)
                                    M2=E(Iz,Icmp, Ipz,Ipx,Ipy,Ix,Iy)
                                    M2=M2*S
                                    M(2)=ABS(M2)**2+M(2)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        M=M*A2A_OP%IE_OP%col%dx*A2A_OP%IE_OP%col%dy
        CALL GET_ARRAY_SUM(M, A2A_op%mpi)
        M=SQRT(M)
        M(3)=M(1)/M(2)
#endif
    ENDSUBROUTINE

    SUBROUTINE SOLVE_CMPLX_SLE(A,fx)
        COMPLEX(DP), INTENT(INOUT) :: A(:,:)
        COMPLEX(DP), INTENT(INOUT) :: fx(:)
        INTEGER :: IPIV(SIZE(fx)), N, info
        N=SIZE(fx)
        CALL ZGESV(N, 1, A, N, IPIV, fx, N, info)
        IF (info/=0) THEN
            CALL PSEUDO_SOLVE_CMPLX_SLE(A,  fx)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE PSEUDO_SOLVE_CMPLX_SLE(A,  B)
        COMPLEX(DP), INTENT(INOUT) :: A(:, :)
        COMPLEX(DP), INTENT(INOUT) :: B(:)
        REAL(DP) :: RCOND
        INTEGER  :: INFO
        INTEGER :: RANK, LWORK, I_TMP(2), LDB, LRWORK
        COMPLEX(DP), ALLOCATABLE :: WORK(:)
        REAL(DP), ALLOCATABLE :: RWORK(:), S(:)
        REAL(DP) ::D_TMP(2)
        COMPLEX(DP) :: C_TMP(2)
        INTEGER, ALLOCATABLE :: IWORK(:)
        INTEGER :: Neq, Nu, N_rhs

        Neq=SIZE(A, 1)
        Nu=SIZE(A, 2)
        N_rhs=1
        RCOND=1e-6_DP
        ALLOCATE(S(MIN(Neq, Nu)))

        D_TMP=R_ZERO
        I_TMP=-1
        LDB=MAX(Neq, Nu)
        CALL  ZGELSD   ( Neq, Nu, N_rhs, A, Neq, B, LDB, S, RCOND, &
            RANK, C_TMP, -1, D_TMP, I_TMP, INFO)
        LWORK=CEILING(ABS(C_TMP(1)))
        LRWORK=CEILING(D_TMP(1))
        ALLOCATE(IWORK(I_TMP(1)))
        ALLOCATE(WORK(LWORK))
        ALLOCATE(RWORK(LRWORK))
        S=R_ZERO
        WORK=R_ZERO
        IWORK=0
        CALL  ZGELSD (Neq, Nu, N_rhs, A, Neq, B, LDB, S, RCOND, &
            RANK, WORK, LWORK, RWORK, IWORK, INFO)
        IF (INFO/=0) THEN
            PRINT*, info
            PRINT*, "Something wrong in ", __FILE__, "at", __LINE__
            STOP 34
        ENDIF
    ENDSUBROUTINE


    FUNCTION DOT_PRODUCT_ARR2(A, B) RESULT(RES)
        TYPE(COMPLEX_ARRAY_7), INTENT(IN) :: A, B
        COMPLEX(DP) :: RES
        RES=DOT_PRODUCT_ARR(SIZE(A%A), A%A, B%A)
    ENDFUNCTION


    FUNCTION DOT_PRODUCT_ARR(N, F, G) RESULT(RES)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: F(N), G(N)
        COMPLEX(DP) :: RES
        RES=DOT_PRODUCT(F, G)
    ENDFUNCTION

    SUBROUTINE GET_SIGA_FOR_AS_NO_ANOMALY(gemmie_bkg, gemmie_anomaly, siga)
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: gemmie_bkg
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: gemmie_anomaly
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        INTEGER :: Iz
        IF (ALLOCATED(siga)) DEALLOCATE(siga)
        CALL GET_PGIEM2G_BKG_BY_GEMMIE_BKG(gemmie_bkg, bkg)
        anomaly=GET_PGIEM2G_DOMAIN(gemmie_anomaly)
        CALL PGIEM2G_SET_BKG_LAYERS(bkg, anomaly)
        ALLOCATE(siga(gemmie_anomaly%Nz, gemmie_anomaly%Nx, &
            gemmie_anomaly%Ny_loc(1):gemmie_anomaly%Ny_loc(2)))
        DO Iz=1, gemmie_anomaly%Nz
            siga(Iz,:,:)=bkg%sigma(anomaly%Lnumber(Iz))
        ENDDO
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SIGB_FOR_ANOMALY(gemmie_bkg, gemmie_anomaly, sigb)
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: gemmie_bkg
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: gemmie_anomaly
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: sigb(:)
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_DOMAIN_TYPE) :: anomaly
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        INTEGER :: Iz
        IF (ALLOCATED(sigb)) DEALLOCATE(sigb)
        CALL GET_PGIEM2G_BKG_BY_GEMMIE_BKG(gemmie_bkg, bkg)
        anomaly=GET_PGIEM2G_DOMAIN(gemmie_anomaly)
        CALL PGIEM2G_SET_BKG_LAYERS(bkg, anomaly)
        ALLOCATE(sigb(gemmie_anomaly%Nz))
        DO Iz=1, gemmie_anomaly%Nz
            sigb(Iz)=bkg%sigma(anomaly%Lnumber(Iz))
        ENDDO
#endif
    ENDSUBROUTINE
    

    SUBROUTINE CONVERT_FIELD_GEMMIE_TO_PGIEM2G_7(E_bkg, mpi, pE_bkg)
        COMPLEX(DP),  INTENT(IN) :: E_bkg(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), POINTER, INTENT(IN) :: pE_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: ptmp(:,:,:,:,:,:,:), p(:)
        INTEGER :: ES(7)
        INTEGER(C_INTPTR_T) :: N
        IF (ASSOCIATED(pE_bkg)) THEN
            ES=CSHIFT(SHAPE(pE_bkg),-1)
            N=SIZE(pE_bkg)
            CALL ALLOCATE_GEMMIE_BUFFER(N, p)
            ptmp(1:ES(1), 1:ES(2), 1:ES(3), 1:ES(4), 1:ES(5), 1:ES(6),1:ES(7))=>p
        ELSE
            ptmp=>NULL()
        ENDIF
        CALL MOVE_ARRAY_TO_FIRST_HALF(E_bkg, mpi, ptmp)
        IF (ASSOCIATED(ptmp)) THEN
            pE_bkg=RESHAPE(ptmp, SHAPE(pE_bkg), ORDER=PERM_G_TO_P)
            CALL FREE_GEMMIE_BUFFER(p)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CONVERT_FIELD_GEMMIE_TO_PGIEM2G_4(E, mpi, pE)
        COMPLEX(DP),  INTENT(IN) :: E(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), POINTER, INTENT(IN) :: pE(:,:,:,:)
        CALL MOVE_ARRAY_TO_FIRST_HALF(E, mpi, pE)
    ENDSUBROUTINE

    SUBROUTINE CONVERT_FIELD_PGIEM2G_TO_GEMMIE_7(pE_sol, mpi, E_sol, Lx, Ly)
        COMPLEX(DP), POINTER, INTENT(IN) :: pE_sol(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP),  INTENT(INOUT) :: E_sol(:,:,:,:,:,:,:)
        INTEGER, INTENT(IN), OPTIONAL  :: Lx(2), Ly(2)
        COMPLEX(DP), POINTER :: tmp(:,:,:,:,:,:,:), p(:)
        INTEGER :: ES(7)
        INTEGER(C_INTPTR_T) :: N
        IF (ASSOCIATED(pE_sol)) THEN
            ES=CSHIFT(SHAPE(pE_sol),-1)
            N=SIZE(pE_sol)
            CALL ALLOCATE_GEMMIE_BUFFER(N, p)
            tmp(1:ES(1), 1:ES(2), 1:ES(3), 1:ES(4), 1:ES(5), 1:ES(6), 1:ES(7))=>p
            tmp=RESHAPE(pE_sol, ES, ORDER=PERM_P_TO_G)
        ELSE
            ALLOCATE(tmp(0,0,0,0,0,0,0))
            p=>NULL()
        ENDIF
        IF (PRESENT(Lx) .AND. PRESENT(Ly)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION(tmp(:,:,:,:,:,Lx(1):Lx(2),:), Ly, mpi, E_sol)
        ELSE
            CALL REBALANCE_ARRAY_SUBSECTION(tmp, [-1,-1], mpi, E_sol)
        ENDIF
        IF (ASSOCIATED(p)) CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE

    SUBROUTINE CONVERT_FIELD_PGIEM2G_TO_GEMMIE_4(pEH, mpi, Lx, Ly, EH)
        COMPLEX(DP), POINTER, INTENT(IN) :: pEH(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: Lx(2), Ly(2)
        COMPLEX(DP),  INTENT(INOUT) :: EH(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: tmp(:,:,:,:)
        IF (ASSOCIATED(pEH)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION(pEH(:,:,Lx(1):Lx(2),:), Ly, mpi, EH)
        ELSE
            ALLOCATE(tmp(0,0,0,0))
            CALL REBALANCE_ARRAY_SUBSECTION(tmp, Ly, mpi, EH)
            DEALLOCATE(tmp)
        ENDIF

    ENDSUBROUTINE

    
    SUBROUTINE CALCULATE_EM_FIELD_POL_EXPANSION(Cart_domain, PROJ, calc_F,&
            F_data, Ng, E)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Cart_domain
        TYPE(PROJ_SUB ), INTENT(IN) :: PROJ
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: calc_F
        CLASS(*), POINTER :: F_data
        INTEGER, INTENT(IN) :: Ng(3) !z, x, y
        COMPLEX(DP), INTENT(INOUT) :: E( :, :, :, :, :, :, Cart_domain%Ny_loc(1):)
        REAL(DP) :: W_x(Ng(2)), x_g(Ng(2))
        REAL(DP) :: W_y(Ng(3)), y_g(Ng(3))
        COMPLEX(DP) :: E0(E_THETA:E_R)
        INTEGER ::  Iz
        INTEGER :: Ix, Iy, Jy, Jx, Jz
        REAL(DP) :: y0, x0, z0
        
        REAL(DP) :: pol_x(Ng(2), 0:Cart_domain%Px)
        REAL(DP) :: pol_y(Ng(3), 0:Cart_domain%Py)
        REAL(DP) :: pol_x2(0:Cart_domain%Px, Ng(2))
        REAL(DP) :: pol_y2(0:Cart_domain%Py, Ng(3))
        REAL(DP), ALLOCATABLE :: pol_z(:, :), z_g(:,:), W_z(:), pol_z2(:,:,:)

        E=C_ZERO

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_domain%dx,&
            x_g, W_x)
        W_x=W_x/Cart_domain%dx

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_domain%dy,&
            y_g, W_y)
        W_y=W_y/Cart_domain%dy

        pol_x=COMPUTE_LEGENDRE_POLYNOMIALS(x_g, R_ZERO, Cart_domain%dx,&
            Cart_domain%Px)
        DO Jx=1, Ng(2)
            pol_x2(:, Jx)=pol_x(Jx,:)*W_x(Jx)
        ENDDO
        pol_y=COMPUTE_LEGENDRE_POLYNOMIALS(y_g, R_ZERO, Cart_domain%dy,&
            Cart_domain%Py)
        
        DO Jy=1, Ng(3)
            pol_y2(:, Jy)=pol_y(Jy,:)*W_y(Jy)
        ENDDO

        ALLOCATE(pol_z(Ng(1),0:Cart_domain%Pz))
        ALLOCATE(pol_z2(0:Cart_domain%Pz, Ng(1), Cart_domain%Nz))
        ALLOCATE(z_g(Ng(1),Cart_domain%Nz), W_z(Ng(1)))
        DO Iz=1, Cart_domain%Nz
            CALL GET_GAUSS_WEIGHTS_NODES(Cart_domain%z(Iz-1:Iz),&
                z_g(:,Iz), W_z)
            W_z=W_z/Cart_domain%dz(Iz)
            pol_z=COMPUTE_LEGENDRE_POLYNOMIALS(z_g(:, Iz), &
                Cart_domain%z(Iz-1), Cart_domain%z(Iz), Cart_domain%Pz)
            DO Jz=1, Ng(1)
                pol_z2(:, Jz, Iz)=pol_z(Jz, :)*W_z(Jz)
            ENDDO
        ENDDO
        DEALLOCATE(pol_z)


        !$OMP PARALLEL  PRIVATE(Iy, Ix, Iz, Jy, Jx, Jz, x0, y0, z0, E0) 
        !$OMP DO SCHEDULE (DYNAMIC) COLLAPSE(3)
        DO Iy=Cart_domain%Ny_loc(1), Cart_domain%Ny_loc(2)
            DO Ix=1, Cart_domain%Nx
                DO Iz=1, Cart_domain%Nz
                    DO Jy=1, Ng(3)
                        DO Jx=1, Ng(2)
                            DO Jz=1, Ng(1)
                                z0=z_g(Jz, Iz)
                                y0=(Iy-1)*Cart_domain%dy&
                                +y_g(Jy)-Cart_domain%Y_origin
                                x0=(Ix-1)*Cart_domain%dx&
                                    +x_g(Jx)-Cart_domain%X_origin
                                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                                    x0, y0, z0, calc_F, F_data, E0)
                                CALL CALCULATE_EXPANSION_COEFFICIENTS(Iz, &
                                    Cart_domain%Pz, Cart_domain%Px,&
                                    Cart_domain%Py, &
                                    pol_z2(:, Jz, Iz), pol_x2(:, Jx),&
                                    pol_y2(:, Jy),&
                                    E0, E(:,:,:,:,:, Ix, Iy) )
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        !$OMP ENDDO
        !$OMP ENDPARALLEL
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EXPANSION_COEFFICIENTS(Iz, Pz, Px, Py, az, ax,&
            ay, E0, E )
        INTEGER, INTENT(IN) :: Iz, Pz, Px, Py
        REAL(DP), INTENT(IN) :: az(0:), ax(0:), ay(0:)
        COMPLEX(DP), INTENT(IN) :: E0(3)
        COMPLEX(DP), INTENT(INOUT) :: E(1:,:,0:,0:,0:)
        INTEGER :: Ipx, Ipy, Ipz
        REAL(DP) :: Sx, Sy, Sz, S
        DO Ipy=0, Py
            Sy=(R_TWO*Ipy+R_ONE)*ay(Ipy)
            DO Ipx=0, Px
                Sx=(R_TWO*Ipx+R_ONE)*ax(Ipx)
                DO Ipz=0, Pz 
                    Sz=(R_TWO*Ipz+R_ONE)*az(Ipz)
                    S=Sx*Sy*Sz
                    E(Iz,:,Ipz, Ipx, Ipy)=E(Iz,:, Ipz, Ipx, Ipy)+E0*S
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_RHS_CART(A2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) ::  E_in(:, :, :,:, :,:,:)
        COMPLEX(DP), TARGET, INTENT(OUT) :: E_out(:)
        COMPLEX(DP), POINTER :: p_in(:, :, :, :, :, :, :)
        COMPLEX(DP), POINTER :: p(:)
        INTEGER :: Ipz, Ipx, Ipy, Iz, Ix, Iy, Icmp
        REAL(DP) ::  S
        CALL ALLOCATE_E_CART_FIRST_HALF(A2A_OP, p_in, p)
        CALL MOVE_ARRAY_TO_FIRST_HALF(E_in, A2A_OP%mpi, p_in)
        
        IF (ASSOCIATED(p_in)) THEN
            DO Iy=1, A2A_OP%ie_op%Ny_loc 
                DO Ix=1, A2A_OP%ie_op%Nx
                    DO Ipy=0, A2A_OP%ie_op%col%Py
                        DO Ipx=0, A2A_OP%ie_op%col%Px
                            DO Ipz=0,  A2A_OP%ie_op%col%Pz
                                DO Icmp=1, 3
                                    DO Iz=1, A2A_OP%ie_op%col%Nz
                                        S=A2A_OP%ie_op%col%sqdz(Iz)&
                                            /A2A_OP%ie_op%col%pnorm(Ipz,Ipx,Ipy)
                                        p_in(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)= &
                                            p_in(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)&
                                            *S*A2A_OP%ie_op%sqsigb(Iz)
                                    ENDDO
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
        CALL REDISTRIBUTE_FROM_PGIEM2G_RS_AND_TRANSPOSE(A2A_OP, p, E_out)
        CALL FREE_GEMMIE_BUFFER(p_in)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_GUESS_CART(A2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) ::  E_in(:, :, :,:, :,:,:)
        COMPLEX(DP), TARGET, INTENT(OUT) :: E_out(:)
        COMPLEX(DP), POINTER :: p_in(:, :, :, :, :, :, :)
        COMPLEX(DP), POINTER :: p(:)
        COMPLEX(DP) :: asiga
        INTEGER :: Ipz, Ipx, Ipy, Iz, Ix, Iy, Icmp
        REAL(DP) :: S

        CALL ALLOCATE_E_CART_FIRST_HALF(A2A_OP, p_in, p)
        CALL MOVE_ARRAY_TO_FIRST_HALF(E_in, A2A_OP%mpi,p_in)
        
        IF (ASSOCIATED(p_in)) THEN
            DO Iy=1, A2A_OP%ie_op%Ny_loc 
                DO Ix=1, A2A_OP%ie_op%Nx
                    DO Ipy=0, A2A_OP%ie_op%col%Py
                        DO Ipx=0, A2A_OP%ie_op%col%Px
                            DO Ipz=0,  A2A_OP%ie_op%col%Pz
                                DO Icmp=1, 3
                                    DO Iz=1, A2A_OP%ie_op%col%Nz
                                        asiga=C_TWO*A2A_OP%ie_op%sqsigb(Iz)/&
                                            &(A2A_OP%ie_op%csiga(Ix,Iy,Iz)&
                                            +CONJG(A2A_OP%ie_op%csigb(Iz)))
                                        S=A2A_OP%ie_op%col%sqdz(Iz)/&
                                            &A2A_OP%ie_op%col%pnorm(Ipz, Ipx, Ipy)
                                        p_in(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)=&
                                            &p_in(Iz,  Icmp, Ipz, Ipx, Ipy, Ix, Iy)/asiga*S
                                    ENDDO
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
        CALL REDISTRIBUTE_FROM_PGIEM2G_RS_AND_TRANSPOSE(A2A_OP, p, E_out)
        CALL FREE_GEMMIE_BUFFER(p_in)
    ENDSUBROUTINE
    
    SUBROUTINE FINALIZE_SOLUTION_CART(A2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), TARGET, INTENT(IN) :: E_in(:)
        COMPLEX(DP), INTENT(OUT) ::  E_out(:, :, :,:, :,:,:)
        COMPLEX(DP), POINTER :: p_out(:, :, :, :, :, :, :)
        COMPLEX(DP), POINTER ::  p(:)
        COMPLEX(DP) :: asiga, tmp(0, 0, 0, 0, 0, 0, 0)
        INTEGER :: Ipz, Ipx, Ipy, Iz, Ix, Iy, Icmp
        REAL(DP) :: S
        
        CALL TRANSPOSE_AND_MOVE_TO_PGIEM2G_RS(A2A_OP, E_in, p_out, p)

        IF (ASSOCIATED(p_out))THEN
            DO Iy=1, A2A_OP%ie_op%Ny_loc 
                DO Ix=1, A2A_OP%ie_op%Nx
                    DO Ipy=0, A2A_OP%ie_op%col%Py
                        DO Ipx=0, A2A_OP%ie_op%col%Px
                            DO Ipz=0,  A2A_OP%ie_op%col%Pz
                                DO Icmp=1, 3
                                    DO Iz=1, A2A_OP%ie_op%col%Nz
                                        asiga=C_TWO*A2A_OP%ie_op%sqsigb(Iz)/&
                                            &(A2A_OP%ie_op%csiga(Ix,Iy,Iz)&
                                            +CONJG(A2A_OP%ie_op%csigb(Iz)))
                                        S=A2A_OP%ie_op%col%sqdz(Iz)/&
                                            &A2A_OP%ie_op%col%pnorm(Ipz, Ipx, Ipy)
                                        p_out(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)=&
                                            &p_out(Iz,  Icmp, Ipz, Ipx, Ipy, Ix, Iy)*asiga/S
                                    ENDDO
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            CALL REBALANCE_ARRAY_SUBSECTION(p_out, [-1,-1], A2A_OP%mpi, E_out)
        ELSE
            CALL REBALANCE_ARRAY_SUBSECTION(tmp, [-1,-1], A2A_OP%mpi, E_out)
        ENDIF
        CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE
    
    !J_BNDS(:,2)=[Domain%Nz, 3, Pz, Px, Py,  Domain%Nx,   Domain%Ny_loc(2)]
    SUBROUTINE ALLOCATE_E_CART_FIRST_HALF(A2A_OP, E, pE) 
        TYPE(OPERATOR_D2D_MATCH_CART),INTENT(IN):: A2A_OP
        COMPLEX(DP), POINTER, INTENT(OUT) :: E(:, :, :, :, :, :, :)
        COMPLEX(DP), POINTER, INTENT(OUT), OPTIONAL :: pE(:)
        INTEGER::Px, Py, Pz, Nx, Nz, Ny_loc, N
        COMPLEX(DP), POINTER :: p(:)
        Px=A2A_OP%ie_op%col%Px
        Py=A2A_OP%ie_op%col%Py
        Pz=A2A_OP%ie_op%col%Pz
        Nx=A2A_OP%ie_op%Nx
        Ny_loc=A2A_OP%ie_op%Ny_loc
        Nz=A2A_OP%ie_op%col%Nz
        IF (A2A_OP%ie_op%real_space) THEN
            N=3*Nz*Nx*Ny_loc*(Pz+1)*(Px+1)*(Py+1)
            CALL ALLOCATE_GEMMIE_BUFFER(N, p)
            E(1:Nz, 1:3, 0:Pz, 0:Px, 0:Py, 1:Nx, 1:Ny_loc)=>p
            IF (PRESENT(pE)) pE=>p
        ELSE
            E=>NULL()
            IF (PRESENT(pE)) pE=>NULL()
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_A2A_CART_CIE (A2A_OP, v_in, v_out)
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), TARGET, INTENT(IN)::v_in(:)
        COMPLEX(DP), TARGET, INTENT(INOUT)::v_out(:)
        COMPLEX(DP), POINTER ::  p_in7(:, :, :,:, :,:,:)
        COMPLEX(DP), POINTER ::  p_out7(:, :, :,:, :,:,:)
        COMPLEX(DP), POINTER :: p_in(:), p_out(:)
        
        COMPLEX(DP), POINTER :: p_in2(:, :), p_out2(:, :)
        INTEGER :: Nz, L

       
        CALL TRANSPOSE_AND_MOVE_TO_PGIEM2G_RS(A2A_OP, v_in, p_out7, p_out)


        
        CALL ALLOCATE_E_CART_FIRST_HALF(A2A_OP, p_in7, p_in)

        IF (ASSOCIATED(p_in)) THEN
            Nz=A2A_OP%ie_op%col%Nz
            L=SIZE(p_in)/Nz
            p_out2(1:Nz, 1:L)=>p_out
            p_in2(1:L, 1:Nz)=>p_in
            p_in2=TRANSPOSE(p_out2)
            
            CALL PGIEM2G_APPLY_PRECOND(A2A_OP%ie_op, p_in, p_out)
            
            p_out2(1:L, 1:Nz)=>p_out
            p_in2(1:Nz, 1:L)=>p_in
            p_in2=TRANSPOSE(p_out2)

        ELSE
            CALL PGIEM2G_APPLY_ZEROS(A2A_OP%ie_op)
        ENDIF
        
        CALL REDISTRIBUTE_FROM_PGIEM2G_RS_AND_TRANSPOSE(A2A_OP, p_in, v_out)
        A2A_OP%ie_op%counter%mult_num=A2A_OP%ie_op%counter%mult_num+1
        
        CALL FREE_GEMMIE_BUFFER(p_in)
        CALL FREE_GEMMIE_BUFFER(p_out)
    ENDSUBROUTINE

    SUBROUTINE TRANSPOSE_AND_MOVE_TO_PGIEM2G_RS(A2A_OP, v_in, v_out, p_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), TARGET, INTENT(IN) :: v_in(:)
        COMPLEX(DP), POINTER, INTENT(OUT) ::  v_out(:, :, :,:, :,:,:)
        COMPLEX(DP), POINTER, INTENT(OUT) :: p_out(:)
        COMPLEX(DP), POINTER :: p2(:, :), p2t(:,:), p(:)
        INTEGER :: Nz, L

        Nz=A2A_OP%ie_op%col%Nz
        L=SIZE(v_in)/Nz
        p2(1:L, 1:Nz)=>v_in

        CALL ALLOCATE_GEMMIE_BUFFER(Nz*L, p)
        p2t(1:Nz, 1:L)=>p
        p2t=TRANSPOSE(p2)

        CALL ALLOCATE_E_CART_FIRST_HALF(A2A_OP, v_out, p_out)
        CALL MOVE_TO_PGIEM2G_REAL_SPACE(A2A_OP, p,  p_out)

        CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE
    
    SUBROUTINE REDISTRIBUTE_FROM_PGIEM2G_RS_AND_TRANSPOSE(A2A_OP, v_in, v_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), POINTER, INTENT(IN) :: v_in(:)
        COMPLEX(DP), TARGET, INTENT(OUT) ::  v_out(:)
        COMPLEX(DP), POINTER :: p2(:, :), p2t(:,:), p_out(:)
        INTEGER :: Nz, L 

        Nz=A2A_OP%ie_op%col%Nz
        L=SIZE(v_out)/Nz

        CALL ALLOCATE_GEMMIE_BUFFER(Nz*L, p_out)
        CALL MOVE_FROM_PGIEM2G_REAL_SPACE(A2A_OP, v_in, p_out)
        p2t(1:Nz, 1:L)=>p_out
        p2(1:L, 1:Nz)=>v_out
        p2=TRANSPOSE(p2t)
        CALL FREE_GEMMIE_BUFFER(p_out)
    ENDSUBROUTINE
    
    SUBROUTINE MOVE_UDA_TO_FIRST_HALF(mpi, v_in,  v_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), TARGET, INTENT(IN) :: v_in(:)
        COMPLEX(DP), POINTER, INTENT(OUT) ::  v_out(:)
        COMPLEX(DP), POINTER :: p_in(:,:), p_out(:,:)
        INTEGER ::  L
        L=SIZE(v_in)
        p_in(1:L, 1:1)=>v_in
        IF (ASSOCIATED(v_out)) THEN
            L=SIZE(v_out)/2
            p_out(1:L, 1:2)=>v_out
        ELSE
            p_out=>NULL()
        ENDIF

        CALL MOVE_ARRAY_TO_FIRST_HALF(p_in, mpi, p_out)
    ENDSUBROUTINE
    SUBROUTINE MOVE_UDA_FROM_FIRST_HALF(mpi, v_in, v_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), POINTER, INTENT(IN) :: v_in(:)
        COMPLEX(DP), TARGET, INTENT(IN) ::  v_out(:)
        COMPLEX(DP), POINTER :: p_in(:, :), p_out(:,:)
        COMPLEX(DP) :: TMP(0, 0)
        INTEGER ::  L_in, L_out, LL

        L_out=SIZE(v_out)
        p_out(1:L_out, 1:1)=>v_out
        LL=mpi%comm_size
        IF (ASSOCIATED(v_in)) THEN
            L_in=SIZE(v_in)/2
            p_in(1:L_in, 1: 2)=>v_in
            CALL REBALANCE_ARRAY_SUBSECTION(p_in, [1, LL], mpi, p_out)
        ELSE
            CALL REBALANCE_ARRAY_SUBSECTION(TMP, [1,  LL], mpi, p_out)
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE MOVE_TO_FIRST_HALF_PGIEM2G_MULT_V(A2A_OP, v_in, v_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) :: v_in(:)
        COMPLEX(DP), POINTER, INTENT(INOUT) ::  v_out(:)
        INTEGER ::  L
        L=SIZE(v_in)
        IF (ASSOCIATED(v_out)) THEN
            v_out(1:L)=v_in
            CALL RECIEVE_ARRAY(A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%partner, v_out(L+1:))
        ELSE
            CALL SEND_ARRAY(v_in, A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%me)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE MOVE_TO_FIRST_HALF_PGIEM2G_MULT_7(A2A_OP, v_in, v_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) :: v_in(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER, INTENT(INOUT) ::  v_out(:)
        INTEGER ::  L
        L=SIZE(v_in)
        IF (ASSOCIATED(v_out)) THEN
            v_out(1:L)=RESHAPE(v_in,[L])
            CALL RECIEVE_ARRAY(A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%partner, v_out(L+1:))
        ELSE
            CALL SEND_ARRAY(v_in, A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%me)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE MOVE_FROM_FIRST_HALF_PGIEM2G_MULT_V(A2A_OP, v_in, v_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), POINTER, INTENT(IN) :: v_in(:)
        COMPLEX(DP), INTENT(INOUT) ::  v_out(:)
        INTEGER ::  L
        L=SIZE(v_out)
        IF (ASSOCIATED(v_in)) THEN
            CALL SEND_ARRAY(v_in(L+1:), A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%me)
            v_out=v_in(1:L)
        ELSE
            CALL RECIEVE_ARRAY(A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%partner, v_out)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE MOVE_FROM_FIRST_HALF_PGIEM2G_MULT_7(A2A_OP, v_in, v_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), POINTER, INTENT(IN) :: v_in(:)
        COMPLEX(DP), INTENT(INOUT) ::  v_out(:,:,:,:,:,:,:)
        INTEGER ::  L
        L=SIZE(v_out)
        IF (ASSOCIATED(v_in)) THEN
            CALL SEND_ARRAY(v_in(L+1:), A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%me)
            v_out=RESHAPE(v_in(1:L), SHAPE(v_out))
        ELSE
            CALL RECIEVE_ARRAY(A2A_OP%mpi, A2A_OP%ie_op%mpi%partner, &
                A2A_OP%ie_op%mpi%partner, v_out)
        ENDIF
    ENDSUBROUTINE

ENDMODULE

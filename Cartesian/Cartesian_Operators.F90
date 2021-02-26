MODULE  CARTESIAN_OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE APPLY_OPERATOR_A2A_Module

    USE CARTESIAN_DATA_TYPES
    USE FFT_Module
    USE CHECK_MEMORY
    USE TIMER_MODULE
#ifdef MERGE_PGIEM2G
    USE PGIEM2G_API_MODULE, &
        PGIEM2G_PREPARE_OPERATOR_A2A=>PREPARE_OPERATOR_A2A, &
        PGIEM2G_Set_Freq=>Set_Freq,&
        PGIEM2G_CalcIntegralGreenTensor=>CalcIntegralGreenTensor, &
        PGIEM2G_CALC_FFT_OF_A2A_KERNEL=>CALC_FFT_OF_A2A_KERNEL, &
        PGIEM2G_BKG_DATA_TYPE=> BKG_DATA_TYPE, &
        PGIEM2G_ANOMALY_TYPE=>  ANOMALY_TYPE,&
        PGIEM2G_SET_BKG_LAYERS=>SET_BKG_LAYERS,&
        PGIEM2G_RECEIVER_TYPE=> RECEIVER_TYPE,&
        PGIEM2G_POL_ORDER_TYPE=>POL_ORDER_TYPE, &
        PGIEM2G_CREATE_POL_DATA=>CREATE_POL_DATA,&
        PGIEM2G_OPERATOR_A2A=>OPERATOR_A2A,&
        PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY=>SET_ANOMALOUS_CONDUCTIVITY,  &
        PGIEM2G_DELETE_OPERATOR_A2A=>DELETE_OPERATOR_A2A,&
        PGIEM2G_SOLVE_EQUATION=>SOLVEEQUATION,&
        PGIEM2G_FGMRES_CTL_TYPE=>FGMRES_CTL_TYPE, &
        PGIEM2G_APPLY_GREENS_OPERATOR=>APPLY_GREENS_OPERATOR,&
        PGIEM2G_APPLY_SRC_TO_ANOMALY_OPERATOR=>APPLY_SRC_TO_ANOMALY_OPERATOR
#endif
    IMPLICIT NONE
    PRIVATE 

    LOGICAL :: PGIEM2G_INITIATED=.FALSE.

    TYPE :: OPERATOR_D2D_CART
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_OPERATOR_A2A) ::IE_OP 
#endif
        LOGICAL :: IS_ALLOCATED=.FALSE.
        LOGICAL :: IS_COMPUTED=.FALSE.
    ENDTYPE 

    TYPE :: OPERATOR_D2D_MATCH_CART
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_OPERATOR_A2A) ::IE_OP 
#endif
        LOGICAL :: IS_ALLOCATED=.FALSE.
        LOGICAL :: IS_COMPUTED=.FALSE.
        REAL(DP), POINTER :: siga(:,:,:)=>NULL()
        COMPLEX(DP), POINTER :: pEbkg(:,:,:,:,:,:,:)=>NULL()
        COMPLEX(DP), POINTER :: pEsol(:,:,:,:,:,:,:)=>NULL()
        COMPLEX(DP), POINTER :: pE0(:,:,:,:,:,:,:)=>NULL()
    ENDTYPE 

    TYPE :: OPERATOR_D2O_CART
#ifdef MERGE_PGIEM2G
!        TYPE (PGIEM2G_OPERATOR_A2A) ::IE_OP 
#endif
        LOGICAL :: IS_ALLOCATED=.FALSE.
        LOGICAL :: IS_COMPUTED=.FALSE.
    ENDTYPE

    PUBLIC :: OPERATOR_D2D_MATCH_CART, OPERATOR_D2D_CART, OPERATOR_D2O_CART

    PUBLIC :: APPLY_OPERATOR_A2A_CART
    PUBLIC :: APPLY_OPERATOR_S2A_CART


    PUBLIC  :: CREATE_A2A_OPERATOR_PGIEM2G
    PUBLIC  :: SOLVE_IE_PGIEM2G
    PUBLIC  :: INIT_PGIEM2G
CONTAINS 

    SUBROUTINE INIT_PGIEM2G(mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        IF (.NOT. PGIEM2G_INITIATED) THEN
#ifdef MERGE_PGIEM2G
            CALL PREPARE_PGIEM2G_RUN(mpi%comm)
#endif
            PGIEM2G_INITIATED=.TRUE.
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_A2A_CART(A2A_OP, E_in, E_out, OP_TYPE)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP), TARGET, INTENT(IN)::E_in(:,:,:,:,:,:,: )
        COMPLEX(DP), TARGET, INTENT(INOUT)::E_out(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: E_tmp(:,:,:,:,:,:,:)
        INTEGER,  INTENT(IN) :: OP_TYPE
        SELECT CASE(OP_TYPE)
            CASE (APPLY_FULL_OPERATOR_PRECOND)
            CASE (APPLY_GREENS_TENSOR_TO_FIELD)
            CASE (APPLY_GREENS_TENSOR_TO_CURRENT)
#ifdef MERGE_PGIEM2G
            CALL PGIEM2G_APPLY_GREENS_OPERATOR(A2A_OP%ie_op, E_in, E_out)
#endif
            CASE (APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO)
#ifdef MERGE_PGIEM2G
            CALL PGIEM2G_APPLY_GREENS_OPERATOR(A2A_OP%ie_op, E_in, E_tmp)
            E_out=E_out+E_tmp
#endif
            CASE  DEFAULT
                CALL PRINTF_ERR("Wrong operator type for A2A: ", OP_TYPE)
                STOP 222
        ENDSELECT

        STOP "NOT IMPLEMENTED"
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2A_CART(S2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_CART), INTENT(INOUT) :: S2A_OP 
        COMPLEX(DP), TARGET, INTENT(IN)::E_in(:,:,:,:,:,:,: )
        COMPLEX(DP), TARGET, INTENT(INOUT)::E_out(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: E_tmp(:,:,:,:,:,:,:)
        
        STOP "NOT IMPLEMENTED"
#ifdef MERGE_PGIEM2G
        CALL PGIEM2G_APPLY_SRC_TO_ANOMALY_OPERATOR(S2A_OP%ie_op, E_in, E_out)
#endif

    ENDSUBROUTINE

    SUBROUTINE CREATE_A2A_OPERATOR_PGIEM2G(run_data, I_src, mpi, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
#ifdef MERGE_PGIEM2G
        TYPE (PGIEM2G_ANOMALY_TYPE) :: anomaly
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        TYPE (PGIEM2G_POL_ORDER_TYPE) :: porder
        INTEGER :: N, I

        IF ( .NOT. A2A_OP%IS_ALLOCATED) THEN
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
            CALL MOVE_ARRAY_TO_FIRST_HALF(run_data%siga, mpi, A2A_OP%siga)
            A2A_OP%IS_ALLOCATED=.TRUE.
        ENDIF

        CALL PGIEM2G_Set_Freq(A2A_OP%ie_op%col%bkg, run_data%Sources(I_src)%freq)
        CALL PGIEM2G_CalcIntegralGreenTensor(A2A_OP%ie_op)

        CALL PGIEM2G_CALC_FFT_OF_A2A_KERNEL(A2A_OP%ie_op)

        CALL PGIEM2G_SET_ANOMALOUS_CONDUCTIVITY(A2A_OP%ie_op, A2A_OP%siga, run_data%Sources(I_src)%freq)
        A2A_OP%IS_COMPUTED=.TRUE.
#endif
    ENDSUBROUTINE

    SUBROUTINE SOLVE_IE_PGIEM2G(A2A_OP, fgmres_ctl, E_bkg,  E_sol, E0)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(INOUT) :: A2A_OP
        TYPE(FGMRES_CTL_TYPE) , INTENT(IN) :: fgmres_ctl
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_bkg(:, :, :,:, :,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E0(:, :, :,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:,:,:,:)

#ifdef MERGE_PGIEM2G
        TYPE( PGIEM2G_FGMRES_CTL_TYPE)  :: fgmres
        IF (ALLOCATED(E_sol)) DEALLOCATE(E_sol)
        IF (ASSOCIATED(A2A_OP%pEbkg)) DEALLOCATE(A2A_OP%pEbkg)
        IF (ASSOCIATED(A2A_OP%pEsol)) DEALLOCATE(A2A_OP%pEsol)
        IF (ASSOCIATED(A2A_OP%pE0)) DEALLOCATE(A2A_OP%pE0)

        fgmres%misfit           = fgmres_ctl%misfit
        fgmres%fgmres_maxit     = fgmres_ctl%fgmres_maxit
        fgmres%gmres_buf        = fgmres_ctl%gmres_buf
        fgmres%fgmres_buf       = fgmres_ctl%fgmres_buf

        IF (ALLOCATED(E_sol)) THEN
            IF (ALLOCATED(E0)) THEN
                CALL PGIEM2G_SOLVE_EQUATION(A2A_OP%ie_op, fgmres, A2A_OP%pEbkg, A2A_OP%pEsol, A2A_OP%pE0)
            ELSE
                CALL PGIEM2G_SOLVE_EQUATION(A2A_OP%ie_op, fgmres, A2A_OP%pEbkg, A2A_OP%pEsol)
            ENDIF
        ENDIF

        IF (ASSOCIATED(A2A_OP%pEbkg)) DEALLOCATE(A2A_OP%pEbkg)
        IF (ASSOCIATED(A2A_OP%pEsol)) DEALLOCATE(A2A_OP%pEsol)
        IF (ASSOCIATED(A2A_OP%pE0)) DEALLOCATE(A2A_OP%pE0)
        A2A_OP%pEbkg=>NULL()
        A2A_OP%pEsol=>NULL()
        A2A_OP%pE0=>NULL()
#endif
    ENDSUBROUTINE
#ifdef MERGE_PGIEM2G
    FUNCTION  GET_PGIEM2G_BKG(run_data) RESULT(bkg)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (PGIEM2G_BKG_DATA_TYPE) :: bkg
        INTEGER :: N, I

        N=run_data%bkg%Nl
        bkg%Nl=run_data%bkg%Nl

        ALLOCATE (bkg%sigma(N), bkg%thick(1:N-1), bkg%depth(1:N-1),bkg%csigma(0:N))
        ALLOCATE (bkg%k(0:N),bkg%k2(0:N))
        bkg%sigma=run_data%work_bkg%sigma
        bkg%depth=run_data%work_bkg%r
        bkg%thick(1)=bkg%depth(1)
        DO I=2,N-1
            bkg%thick(I)=bkg%depth(I)-bkg%depth(I-1)
        END DO

        bkg%sigma_space=run_data%work_bkg%OUTSIDE_CONDUCTITY

    ENDFUNCTION

    FUNCTION  GET_PGIEM2G_ANOMALY(run_data, bkg) RESULT(anomaly)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (PGIEM2G_BKG_DATA_TYPE), INTENT(IN) :: bkg
        TYPE (PGIEM2G_ANOMALY_TYPE) :: anomaly
        anomaly=GET_PGIEM2G_DOMAIN(run_data)
        CALL PGIEM2G_SET_BKG_LAYERS(bkg, anomaly)
    ENDFUNCTION

    FUNCTION  GET_PGIEM2G_DOMAIN(run_data) RESULT(domain)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (PGIEM2G_ANOMALY_TYPE) :: domain
        INTEGER :: N, I
        ASSOCIATE(Cart_Anomaly=>run_data%CART_Anomaly)

            domain%Nx=CART_Anomaly%Nx
            domain%Ny=CART_Anomaly%Ny
            domain%Nz=CART_Anomaly%Nz
            domain%dx=CART_Anomaly%dx
            domain%dy=CART_Anomaly%dy
            ALLOCATE(domain%z(0:CART_Anomaly%Nz), domain%Lnumber(0:CART_Anomaly%Nz))
            ALLOCATE(domain%dz(1:CART_Anomaly%Nz))
            domain%z=CART_Anomaly%z
            domain%dz=domain%z(2:domain%Nz)-domain%z(1:domain%Nz-1)

        ENDASSOCIATE
    ENDFUNCTION
#endif
ENDMODULE 

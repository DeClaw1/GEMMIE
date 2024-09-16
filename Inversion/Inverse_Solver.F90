MODULE INVERSE_SOLVER_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE LOAD_INPUT_MODULE
    USE Distributed_IO_Module
    USE HDF5_IO
    USE HDF5_IO_UTILITIES_MODULE

    USE RECEIVERS_UTILS_MODULE
    USE CONTAINERS_MODULE
    USE ARRAYS_UTILITIES
    
    USE SOLVERS
    USE CARTESIAN_OPERATORS_MODULE
    USE RESPONSES_MODULE
    USE STABILIZERS_MODULE
    USE RESPONSES_IO
    USE MODEL_DATA_MODULE
    USE IO_UTILITIES
    USE OPTIMIZATION_MODULE
    USE PROBLEMS_MODULE
    USE INVERSE_SOLVER_IO_MODULE
    USE DISTRIBUTED_LBFGS_MODULE
    USE LINEAR_ALGEBRA_MODULE
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE SMOOTHERS_MODULE
    USE ALIGNED_MEMORY_MANAGER

    USE HESSIAN_APPROX_M, &
        CALC_TARGET_FUNC_TYPE2          =>      CALC_TARGET_FUNC_TYPE, &
        CALC_GRADIENT_TYPE2             =>     CALC_GRADIENT_TYPE, &
        CHECK_SMALL_FUNC_TYPE2          =>      CHECK_SMALL_FUNC_TYPE, &
        UPDATE_FUNC_DATA_TYPE2          =>     UPDATE_FUNC_DATA_TYPE, &
        CALC_DOT_PRODUCT_TYPE2          =>    CALC_DOT_PRODUCT_TYPE, &
        GET_LINE_SEARCH_DIRECTION_TYPE2 =>   GET_LINE_SEARCH_DIRECTION_TYPE, &
        STORE_FUNC_DATA_TO_DISK_TYPE2   =>  STORE_FUNC_DATA_TO_DISK_TYPE, &
        CALLBACKS_FOR_OPT2              =>  CALLBACKS_FOR_OPT,&
        LS_PARAMS_TYPE2                 =>   LS_PARAMS_TYPE


    IMPLICIT NONE

    PRIVATE
    

    CHARACTER(len=*), PARAMETER :: LBFGS_LOG_FILE="LBFGS.log"
    CHARACTER(len=*), PARAMETER :: LBFGS2_LOG_FILE="LBFGS2.log"
    CHARACTER(len=*), PARAMETER :: DM_LBFGS_LOG_FILE="DM_LBFGS.log"
    CHARACTER(len=*), PARAMETER :: DESC_GRAD_LOG_FILE="DESC_GRAD.log"
    CHARACTER(len=*), PARAMETER :: BB_GRAD_LOG_FILE="BB_GRAD.log"
    CHARACTER(len=*), PARAMETER :: CG_GRAD_LOG_FILE="CG_GRAD.log"
    CHARACTER(len=*), PARAMETER :: STATIONS_IND_FILE="Stations_in_use.lst"


    INTEGER, PARAMETER :: LBFGS_FWD_RUN =1
    INTEGER, PARAMETER :: LBFGS_NEW_X =2
    INTEGER, PARAMETER :: LBFGS_ERROR =3
    INTEGER, PARAMETER :: LBFGS_CONVERGED =4
    INTEGER, PARAMETER :: LBFGS_STOP =5

    INTEGER, PARAMETER :: TEST_MISFIT_GRAD =1
    INTEGER, PARAMETER :: TEST_STAB_GRAD =2
    INTEGER, PARAMETER :: TEST_TG_GRAD =3

    INTEGER, PARAMETER :: COMPUTE_FG=1
    INTEGER, PARAMETER :: COMPUTE_TF=COMPUTE_FG+1
    INTEGER, PARAMETER :: COMPUTE_GRAD=COMPUTE_TF+1
    INTEGER, PARAMETER :: STOP_CALCULATION=COMPUTE_GRAD+1
    INTEGER, PARAMETER :: CALC_HESS=STOP_CALCULATION+1

    INTEGER, PARAMETER :: M_GRAD_DESCENT=1
    INTEGER, PARAMETER :: M_GRAD_BB=2
    INTEGER, PARAMETER :: M_GRAD_CG=3

    REAL(DP), PARAMETER :: IDENT2(2,2)=RESHAPE([&
        R_ONE, R_ZERO, R_ZERO, R_ONE], [2,2])

    LOGICAL, PARAMETER :: MULT_LEFT=.TRUE.
    LOGICAL, PARAMETER :: MULT_RIGHT=.NOT. MULT_LEFT

    LOGICAL, PARAMETER :: FOR_RESPONSES=MULT_LEFT
    LOGICAL, PARAMETER :: FOR_GRADIENT=MULT_RIGHT

    PUBLIC :: INVERSE_PROBLEM 
    PUBLIC :: LOAD_INVERSION_DATA
    PUBLIC :: CALCULATE_STABILIZER, SOLVE_INVERSE_PROBLEM
    PUBLIC :: CHECK_FOR_HOT_SPOTS
    PUBLIC ::DISTRIBUTED_DOT_PRODUCT_WRP, MULT_INV_HESSIAN_APPROX_WRP 
CONTAINS

!#define use_hess_1D
    SUBROUTINE SOLVE_INVERSE_PROBLEM(run_data_in, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_in
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INVERSE_PROBLEM) :: inv_problem
        TYPE(MPI_STATE_TYPE) :: mpi_fwd
        INTEGER :: Pps

        Pps=GET_PROC_PER_SRC(run_data_in%input_data)
        CALL SPLIT_PROCS(mpi, Pps, mpi_fwd)
        inv_problem%mpi=mpi

        CALL LOAD_INVERSION_DATA(run_data_in, mpi_fwd, inv_problem)
        SELECTCASE (run_data_in%inv_input%Test)
            CASE (TEST_MISFIT_GRAD)
                CALL TEST_MISFIT2_GRADIENT(inv_problem)
                RETURN
            CASE (TEST_STAB_GRAD)
                CALL TEST_STABILIZER_GRADIENT(inv_problem)
                RETURN
            CASE DEFAULT
        ENDSELECT
        CALL CALCULATE_STABILIZER(inv_problem)

        CALL PRINTF_LOG("Stabilizer value for initial model: ", inv_problem%stab_val)
        CALL SOLVE_INVERSE_PROBLEM_FOR_DM_ONLY(inv_problem)

        IF (.NOT.  run_data_in%inv_input%opt_DM_only) THEN

            IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
                inv_problem%m_data%m=inv_problem%m_data%m/inv_problem%m_data%m_weights
            ENDIF

            SELECTCASE(TRIM(run_data_in%inv_input%solver_type))
                CASE ("BB")
                    CALL SOLVE_OPTIMIZATION_PROBLEM_GRADIENT(inv_problem, M_GRAD_BB)
                CASE ("DG")
                    CALL SOLVE_OPTIMIZATION_PROBLEM_GRADIENT(inv_problem, M_GRAD_DESCENT)
                CASE ("CG")
                    CALL SOLVE_OPTIMIZATION_PROBLEM_GRADIENT(inv_problem, M_GRAD_CG)
                CASE ("LBFGS")
                    CALL SOLVE_OPTIMIZATION_PROBLEM_LBFGS(inv_problem)
                CASE ("LBFGS2")
                    CALL SOLVE_OPTIMIZATION_LBFGS2(inv_problem)
                CASE ("LBFGS3")
                    CALL SOLVE_OPTIMIZATION_LBFGS3(inv_problem)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED OPTIMIZATION SOLVER: "&
                        &//run_data_in%inv_input%solver_type)
                    CALL FINALIZE_GEMMIE()
                    STOP 27
            ENDSELECT
        ENDIF
            
       inv_problem%fwd_problem%run_data%USE_PRESTORED_NORMAL_FIELDS=.FALSE.

        CALL STORE_ALL_STATIONS(inv_problem%stations, mpi, &
            inv_problem%fwd_problem%run_data%inv_input%final_responses)

        IF ( mpi_fwd%pr_grp_index==1) THEN
            CALL SAVE_MODEL_DATA(&
                inv_problem%fwd_problem%run_data%inv_input%final_model_file,&
                inv_problem%m_data,&
                inv_problem%fwd_problem%run_data%siga,&
                mpi_fwd)
        ENDIF

    ENDSUBROUTINE
    
    FUNCTION SMALL_MISFIT_WRP(f, func_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: f
        CLASS(*), POINTER, INTENT(IN) :: func_data
        LOGICAL :: RES
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                RES=SMALL_MISFIT(func_data)
            TYPE IS (OPT_FUNC_DATA)
                RES=SMALL_MISFIT(func_data%inv_problem)
        ENDSELECT
    ENDFUNCTION

    FUNCTION SMALL_MISFIT(inv_problem) RESULT(RES)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        LOGICAL :: RES
        
        ASSOCIATE(inv_params=>inv_problem%fwd_problem%run_data%inv_input)
            RES=inv_problem%max_wdiff<inv_params%misfit_max_th
            RES=RES .OR. SQRT(inv_problem%resp_misfit2)<inv_params%misfit_tot_th
        END ASSOCIATE
    ENDFUNCTION

    SUBROUTINE SOLVE_OPTIMIZATION_PROBLEM_LBFGS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        INTEGER :: cmd
        REAL(DP), ALLOCATABLE :: x(:)
        TYPE( LBFGS_DATA) :: lbfgs_prms
        INTEGER :: L, Nm
        PROCEDURE(CALC_TARGET_FUNC_TYPE), POINTER  :: func_ptr
        PROCEDURE(CALC_GRADIENT_TYPE), POINTER :: grad_ptr
        PROCEDURE(CHECK_SMALL_FUNC_TYPE), POINTER :: chk_ptr
        PROCEDURE(UPDATE_FUNC_DATA_TYPE), POINTER :: upd_ptr
        CLASS(*), POINTER :: p_inv_problem
        INTEGER :: I
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                f=>inv_problem%t_func,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lms=>inv_problem%fwd_problem%run_data%inv_input%d_lims)

            IF (mpi%master) THEN   

                L=inv_problem%m_data%L
                Nm=inv_problem%m_data%L
                IF ( use_dm ) THEN
                    L=L+SIZE(inv_problem%D_E)
                ENDIF

                lbfgs_prms%L=L
                lbfgs_prms%L_mem=L_mem
                ALLOCATE(x(L)) 
                ALLOCATE ( lbfgs_prms%nbd(L), lbfgs_prms%l_bnd(L), lbfgs_prms%u_bnd(L))

                lbfgs_prms%nbd=0
                IF (m_data%sigma2m==M_AS_LOG_SIGMA .AND. inv_params%use_sigma_bnd ) THEN
                    lbfgs_prms%nbd(1:Nm)=2
                    lbfgs_prms%l_bnd(1:Nm)=m_data%l_bnd
                    lbfgs_prms%u_bnd(1:Nm)=m_data%u_bnd
                ENDIF

                lbfgs_prms%factr  = inv_params%stagnation_threshold/EPSILON(R_ONE)
                lbfgs_prms%pgtol  = inv_params%grad_threshold
                ALLOCATE(CHARACTER(len=LEN(LBFGS_LOG_FILE)):: lbfgs_prms%log_file)
                lbfgs_prms%log_file=LBFGS_LOG_FILE
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                    lbfgs_prms%log_file )

                IF (inv_params%lbfgs_state_in/='') THEN
                    ALLOCATE(lbfgs_prms%state)
                    CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%INPUT_DIR,&
                        inv_params%lbfgs_state_in)
                    CALL LOAD_LBFGS_STATE(inv_params%lbfgs_state_in, lbfgs_prms%state)
                ENDIF

                IF (inv_params%lbfgs_state_out/='') THEN
                    CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                        inv_params%lbfgs_state_out)
                    lbfgs_prms%STORE_STATE=>SAVE_LBFGS_STATE
                    ALLOCATE(CHARACTER(len=LEN_TRIM(inv_params%lbfgs_state_out)):: lbfgs_prms%store_name)
                    lbfgs_prms%store_name=inv_params%lbfgs_state_out
                ENDIF
                IF ( use_dm ) THEN
                    x(1:Nm)=m_data%m
                    DO I=1, SIZE(inv_problem%D_E,3)
                       CALL DISTORTION_MATRIX_TO_U_VEC(&
                           inv_problem%D_E(:,:,I), d_lms, x(Nm+4*I-3:Nm+4*I))
                    ENDDO
                    lbfgs_prms%nbd(Nm+1:)=0
                ELSE
                    x=m_data%m
                ENDIF

                p_inv_problem=>inv_problem
                func_ptr=>CALCULATE_TARGET_FUNCTION_WRP
                grad_ptr=>CALCULATE_GRADIENT_WRP
                chk_ptr=>SMALL_MISFIT_WRP
                upd_ptr=>UPDATE_X_WRP

                CALL LBFGS_METHOD(lbfgs_prms, func_ptr, grad_ptr, &
                    chk_ptr, upd_ptr, p_inv_problem,  x)

                cmd=STOP_CALCULATION
                CALL BROADCAST(cmd, mpi)
            ELSE
                CALL SOLVE_OPTIMIZATION_PROBLEM_WORKERS(inv_problem)
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE SOLVE_INVERSE_PROBLEM_FOR_DM_ONLY(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        INTEGER :: cmd
        REAL(DP), ALLOCATABLE :: x(:)
        TYPE( LBFGS_DATA) :: lbfgs_prms
        INTEGER :: L, I
        PROCEDURE(CALC_TARGET_FUNC_TYPE), POINTER  :: func_ptr
        PROCEDURE(CALC_GRADIENT_TYPE), POINTER :: grad_ptr
        PROCEDURE(CHECK_SMALL_FUNC_TYPE), POINTER :: chk_ptr
        PROCEDURE(UPDATE_FUNC_DATA_TYPE), POINTER :: upd_ptr
        CLASS(*), POINTER :: p_inv_problem
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                f=>inv_problem%t_func,&
                d_lms=>inv_problem%fwd_problem%run_data%inv_input%d_lims)

            IF (.NOT. inv_problem%fwd_problem%run_data%inv_input%opt_DM_at_start) RETURN

            CALL INTITIAL_FWD_RUN(inv_problem)

            IF (mpi%master) THEN   

                L=SIZE(inv_problem%D_E)

                lbfgs_prms%L=L
                lbfgs_prms%L_mem=L
                ALLOCATE(x(L)) 
                ALLOCATE ( lbfgs_prms%nbd(L), lbfgs_prms%l_bnd(L), lbfgs_prms%u_bnd(L))


                lbfgs_prms%factr  = 10.0_DP!inv_params%stagnation_threshold/EPSILON(R_ONE)
                lbfgs_prms%pgtol  = inv_params%grad_threshold
                ALLOCATE(CHARACTER(len=LEN(DM_LBFGS_LOG_FILE)):: lbfgs_prms%log_file)
                lbfgs_prms%log_file=DM_LBFGS_LOG_FILE
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                    lbfgs_prms%log_file )
                    
                DO I=1, SIZE(inv_problem%D_E,3)
                    CALL DISTORTION_MATRIX_TO_U_VEC(&
                        inv_problem%D_E(:,:,I), d_lms, x(4*I-3:4*I))
                ENDDO

                lbfgs_prms%nbd=0

                p_inv_problem=>inv_problem
                func_ptr=>CALCULATE_MISFIT_FOR_FIXED_SOLUTION_WRP
                grad_ptr=>CALCULATE_GRADIENT_FOR_FIXED_SOLUTION_WRP
                chk_ptr=>SMALL_MISFIT_WRP
                upd_ptr=>NULL()

                CALL LBFGS_METHOD(lbfgs_prms, func_ptr, grad_ptr, &
                    chk_ptr, upd_ptr,  p_inv_problem,  x)

                cmd=STOP_CALCULATION
                CALL BROADCAST(cmd, mpi)
            ELSE
                CALL SOLVE_OPTIMIZATION_PROBLEM_WORKERS_DM_ONLY(inv_problem)
            ENDIF

            CALL STORE_ALL_STATIONS(inv_problem%stations, mpi, &
                inv_problem%fwd_problem%run_data%inv_input%final_responses//"DM")
        END ASSOCIATE
    ENDSUBROUTINE

    
    SUBROUTINE CORRECT_DISTORTION_MATRIX_DERIVATIVE(D_E, d_lms, DD_E)
        REAL(DP), INTENT(IN) :: D_E(2,2)
        REAL(DP), INTENT(IN) :: d_lms
        REAL(DP), INTENT(OUT) :: DD_E(2,2)
        INTEGER :: I, J 
        REAL(DP) :: c1
        
        IF (d_lms>0) THEN
            DO I=1,2
                DO J=1,2
                    c1=D_E(J, I)-IDENT2(J, I)
                    DD_E(J, I)=DD_E(J, I) &
                        *LR_TRANSFORM_INV_DER_X(c1, d_lms, -d_lms)
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SOLVE_OPTIMIZATION_PROBLEM_GRADIENT(inv_problem, method)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        INTEGER, INTENT(IN) :: method
        INTEGER :: cmd
        REAL(DP), ALLOCATABLE :: x(:)
        TYPE( GRAD_METHOD_DATA) :: grad_prms
        INTEGER :: L, Nm, I
        PROCEDURE(CALC_TARGET_FUNC_TYPE), POINTER  :: func_ptr
        PROCEDURE(CALC_GRADIENT_TYPE), POINTER :: grad_ptr
        PROCEDURE(CHECK_SMALL_FUNC_TYPE), POINTER :: chk_ptr
        CLASS(*), POINTER :: p_inv_problem

        SELECTCASE (method)
            CASE( M_GRAD_DESCENT)
                CALL LOGGER("Optimization problem will be solved by descend gradient method")
            CASE( M_GRAD_BB)
                CALL LOGGER("Optimization problem will be solved by Barzilai–Borwein  method")
            CASE( M_GRAD_CG)
                CALL LOGGER("Optimization problem will be solved by conjugate gradients method")
        ENDSELECT

        CALL LOGGER("Be patient )) ")

        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                f=>inv_problem%t_func,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lms=>inv_problem%fwd_problem%run_data%inv_input%d_lims)

            IF (mpi%master) THEN   

                L=inv_problem%m_data%L
                Nm=inv_problem%m_data%L
                IF ( use_dm ) THEN
                    L=L+SIZE(inv_problem%D_E)
                ENDIF

                ALLOCATE(x(L))

                grad_prms%gtol=inv_params%grad_threshold

                grad_prms%tau=inv_problem%fwd_problem%run_data%inv_input%solver_prms(1)
                grad_prms%tau_curv=inv_problem%fwd_problem%run_data%inv_input%solver_prms(2)
                grad_prms%alpha_step=inv_problem%fwd_problem%run_data%inv_input%solver_prms(3)
                grad_prms%max_step=inv_problem%fwd_problem%run_data%inv_input%solver_prms(4)

                grad_prms%LN_TYPE=LN_WOLFE

                SELECTCASE (method)
                    CASE( M_GRAD_DESCENT)
                        ALLOCATE(CHARACTER(len=LEN(BB_GRAD_LOG_FILE)):: grad_prms%log_file)
                        grad_prms%log_file=BB_GRAD_LOG_FILE
                    CASE( M_GRAD_BB)
                        ALLOCATE(CHARACTER(len=LEN(BB_GRAD_LOG_FILE)):: grad_prms%log_file)
                        grad_prms%log_file=BB_GRAD_LOG_FILE
                    CASE( M_GRAD_CG)
                        ALLOCATE(CHARACTER(len=LEN(CG_GRAD_LOG_FILE)):: grad_prms%log_file)
                        grad_prms%log_file=CG_GRAD_LOG_FILE
                ENDSELECT

                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                    grad_prms%log_file )

                IF ( use_dm ) THEN
                    x(1:Nm)=m_data%m
                    DO I=1, SIZE(inv_problem%D_E,3) 
                       CALL DISTORTION_MATRIX_TO_U_VEC(&
                           inv_problem%D_E(:,:,I), d_lms, x(Nm+4*I-3:Nm+4*I))
                    ENDDO
                ELSE
                    x=m_data%m
                ENDIF

                p_inv_problem=>inv_problem
                func_ptr=>CALCULATE_TARGET_FUNCTION_WRP
                grad_ptr=>CALCULATE_GRADIENT_WRP
                chk_ptr=>SMALL_MISFIT_WRP

                SELECTCASE (method)
                    CASE( M_GRAD_DESCENT)
                    CALL GRADIENT_DESCENT_METHOD(grad_prms, func_ptr, grad_ptr, &
                        chk_ptr, p_inv_problem,  x)
                    CASE( M_GRAD_BB)
                        CALL GRADIENT_BB_METHOD(grad_prms, func_ptr, grad_ptr, &
                            chk_ptr, p_inv_problem,  x)
                    CASE( M_GRAD_CG)
                        CALL GRADIENT_CG_METHOD(grad_prms, func_ptr, grad_ptr, &
                            chk_ptr, p_inv_problem,  x)
                ENDSELECT
                cmd=STOP_CALCULATION
                CALL BROADCAST(cmd, mpi)
            ELSE
                CALL SOLVE_OPTIMIZATION_PROBLEM_WORKERS(inv_problem)
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE SOLVE_OPTIMIZATION_LBFGS2(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        REAL(DP), ALLOCATABLE :: x(:)
        TYPE( LS_PARAMS_TYPE) :: ls_prms
        INTEGER :: L, Nm, I
        PROCEDURE(CALC_TARGET_FUNC_TYPE), POINTER  :: func_ptr
        PROCEDURE(CALC_GRADIENT_TYPE), POINTER :: grad_ptr
        PROCEDURE(CHECK_SMALL_FUNC_TYPE), POINTER :: chk_ptr
        PROCEDURE(UPDATE_FUNC_DATA_TYPE), POINTER :: upd_ptr
        CLASS(*), POINTER :: p_inv_problem
        PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER :: pH
        PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER :: pDP
        PROCEDURE (STORE_LBFGS_TO_DISK_SUB), POINTER :: p_save=>NULL()
        TYPE(LBFGS_DATA_TYPE) :: dlbfgs
        TYPE(CALLBACKS_FOR_OPT) :: cb
        CHARACTER(len=:), ALLOCATABLE :: log_file
        LOGICAL :: conv
        REAL(DP) :: nrm2(3)

        REAL(DP), PARAMETER :: SG_THRESHOLD=1.0E-10_DP


        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                f=>inv_problem%t_func,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lms=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                Nm_loc=>inv_problem%Nm_loc)

            L=inv_problem%m_data%L
            Nm=inv_problem%m_data%L
            IF ( use_dm ) THEN
                L=L+SIZE(inv_problem%D_E)
            ENDIF
            Nm_loc=GET_SUB_ARRAY_INDEXES(L, mpi)


            ALLOCATE(inv_problem%x_work(L), x(Nm_loc(1):Nm_loc(2)))
            ALLOCATE(inv_problem%work_in(L), inv_problem%work_out(L))
            IF ( use_dm ) THEN
                inv_problem%x_work(1:Nm)=m_data%m
                DO I=1, SIZE(inv_problem%D_E,3) 
                    CALL DISTORTION_MATRIX_TO_U_VEC(&
                        inv_problem%D_E(:,:,I), d_lms, inv_problem%x_work(Nm+4*I-3:Nm+4*I))
                ENDDO
            ELSE
               inv_problem%x_work=m_data%m
            ENDIF
            x=inv_problem%x_work(Nm_loc(1):Nm_loc(2))

            IF (mpi%master) THEN   
                ALLOCATE(CHARACTER(len=LEN(LBFGS2_LOG_FILE)):: log_file)
                log_file=LBFGS2_LOG_FILE
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                   log_file )
            ENDIF
            IF (inv_params%lbfgs_state_out/='') THEN
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                    inv_params%lbfgs_state_out)
                p_save=>STORE_LBFGS_TO_DISK_INV
            ENDIF
            
            IF (inv_params%hess_type==0 ) THEN
                pH=>NULL()
            ELSE
                pH=>MULT_INV_HESSIAN_APPROX_WRP
                inv_problem%HESSIAN_APPROX_TP=inv_params%hess_type
            ENDIF
            pDP=>DISTRIBUTED_DOT_PRODUCT_WRP
            p_inv_problem=>inv_problem

            IF (inv_params%lbfgs_state_in/='') THEN
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%INPUT_DIR,&
                    inv_params%lbfgs_state_in)
                CALL LOAD_DLBFGS_STATE(dlbfgs, mpi,&
                    inv_params%lbfgs_state_in)
                dlbfgs%Mult_H=>pH
                dlbfgs%CALC_DP=>pDP
                dlbfgs%A=>p_inv_problem
                CALL CMP_M_VALS(Nm_loc,x, dlbfgs%xk, m_data, nrm2)
                CALL GET_ARRAY_SUM(nrm2, mpi)
                nrm2=SQRT(nrm2)
                IF (nrm2(3)/nrm2(1) < SG_THRESHOLD) THEN
                    x=dlbfgs%xk
                    inv_problem%f_prev=dlbfgs%f
                ENDIF
                IF (ALLOCATED(inv_params%solver_prms)) THEN
                    IF (inv_params%solver_prms(1) < R_ZERO) THEN
                        dlbfgs%alpha0=-inv_params%solver_prms(1)
                    ENDIF
                ENDIF

            ELSE
                CALL INITIATE_LBFGS(L_mem, L, SIZE(x), pH, pDP, p_inv_problem, dlbfgs) 
            ENDIF

            IF (inv_params%ie_sol_in/='') THEN
                CALL LOAD_IE_SOLUTIONS_FROM_DISK(inv_params%ie_sol_in, inv_problem)
                inv_problem%prev_sol_as_guess=.TRUE.
            ENDIF


            cb%func_ptr=>CALCULATE_TARGET_FUNCTION_DISTRIBUTED_WRP
            cb%grad_ptr=>CALCULATE_GRADIENT_DISTRIBUTED_WRP
            cb%chk_ptr=>SMALL_MISFIT_WRP
            cb%upd_ptr=>UPDATE_X_WRP
            cb%msg_ptr=>INV_STEP_MSG_WRP

            IF (ALLOCATED(inv_problem%filter)) THEN
                IF (inv_problem%filter%change_dir) THEN
                    cb%s_dir_corr_ptr=>CORRECT_SEARCH_DIRECTION_WRP
                ENDIF
            ENDIF

            ls_prms%wolfe_weak=.NOT. inv_params%wolfe_strong
            ls_prms%gtol=inv_params%grad_threshold

            IF (ALLOCATED(inv_params%solver_prms)) THEN
                ls_prms%alpha_sc=inv_params%solver_prms(1)
            ENDIF

            inv_problem%fwd_problem%run_data%solver%USE_PREVIOUS_SOL_AS_GUESS=.TRUE.
            IF (mpi%master) THEN   
                CALL LBFGS_2_METHOD(dlbfgs, p_save, ls_prms, cb, p_inv_problem,  x, conv, log_file)
            ELSE
                CALL LBFGS_2_METHOD(dlbfgs, p_save,  ls_prms, cb, p_inv_problem, x, conv)
            ENDIF
            IF (conv) THEN
                CALL LOGGER("Optimization problem solved")
            ELSE
                CALL LOGGER("LBFGS solver meet problems with convergence")
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE
    
    SUBROUTINE SOLVE_OPTIMIZATION_LBFGS3(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        REAL(DP), ALLOCATABLE :: x(:)
        TYPE( LS_PARAMS_TYPE2) :: ls_prms
        INTEGER :: L, Nm, I
        TYPE (OPT_FUNC_DATA), TARGET :: opt_inpt
        CLASS(*), POINTER :: pp
        TYPE(CALLBACKS_FOR_OPT2) :: cb
        CHARACTER(len=:), ALLOCATABLE :: log_file
        LOGICAL :: conv



        opt_inpt%inv_problem=>inv_problem
        opt_inpt%inv_inpt=>inv_problem%fwd_problem%run_data%inv_input
        pp=>opt_inpt
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                f=>inv_problem%t_func,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lms=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                Nm_loc=>inv_problem%Nm_loc)

            L=inv_problem%m_data%L
            Nm=inv_problem%m_data%L
            IF ( use_dm ) THEN
                L=L+SIZE(inv_problem%D_E)
            ENDIF
            Nm_loc=GET_SUB_ARRAY_INDEXES(L, mpi)


            ALLOCATE(inv_problem%x_work(L), x(Nm_loc(1):Nm_loc(2)))
            ALLOCATE(inv_problem%work_in(L), inv_problem%work_out(L))
            ALLOCATE(opt_inpt%x_loc(Nm_loc(1):Nm_loc(2)))
            ALLOCATE(opt_inpt%grad_loc(Nm_loc(1):Nm_loc(2)))
            ALLOCATE(opt_inpt%work_loc(Nm_loc(1):Nm_loc(2)))
            ALLOCATE(opt_inpt%work_loc2(Nm_loc(1):Nm_loc(2)))

            IF ( use_dm ) THEN
                inv_problem%x_work(1:Nm)=m_data%m
                DO I=1, SIZE(inv_problem%D_E,3) 
                    CALL DISTORTION_MATRIX_TO_U_VEC(&
                        inv_problem%D_E(:,:,I), d_lms, inv_problem%x_work(Nm+4*I-3:Nm+4*I))
                ENDDO
            ELSE
               inv_problem%x_work=m_data%m
            ENDIF
            x=inv_problem%x_work(Nm_loc(1):Nm_loc(2))

            IF (mpi%master) THEN   
                ALLOCATE(CHARACTER(len=LEN(LBFGS2_LOG_FILE)):: log_file)
                log_file=LBFGS2_LOG_FILE
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                   log_file )
            ENDIF
            IF (inv_params%lbfgs_state_out/='') THEN
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                    inv_params%lbfgs_state_out)
                cb%store=>STORE_LBFGS_TO_DISK_INV2
            ENDIF
            
            cb%calc_DP=>DISTRIBUTED_DOT_PRODUCT_WRP
            inv_problem%HESSIAN_APPROX_TP=inv_params%hess_type


            IF (inv_params%lbfgs_state_in/='') THEN
                CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%INPUT_DIR,&
                    inv_params%lbfgs_state_in)
                CALL LOAD_DLBFGS_STATE(opt_inpt%dlbfgs, mpi,&
                    inv_params%lbfgs_state_in)
            ELSE
                CALL ALLOCATE_LBFGS_ARRAYS(L_mem, L, SIZE(X), &
                    opt_inpt%dlbfgs) 
            ENDIF

            opt_inpt%dlbfgs%Mult_H=>MULT_INV_HESSIAN_APPROX_WRP

!            IF (inv_problem%HESSIAN_APPROX_TP==HESSIAN_FACTR) THEN
!                opt_inpt%dlbfgs%Mult_H=>NULL()
!            ENDIF
            opt_inpt%dlbfgs%CALC_DP=>DISTRIBUTED_DOT_PRODUCT_WRP
            opt_inpt%dlbfgs%A=>opt_inpt%inv_problem

            IF (inv_params%ie_sol_in/='') THEN
                CALL LOAD_IE_SOLUTIONS_FROM_DISK(inv_params%ie_sol_in, inv_problem)
                inv_problem%prev_sol_as_guess=.TRUE.
            ENDIF


            cb%func_ptr=>CALCULATE_TARGET_FUNCTION_DISTRIBUTED_WRP
            cb%grad_ptr=>CALCULATE_GRADIENT_DISTRIBUTED_WRP
            cb%chk_ptr=>SMALL_MISFIT_WRP
            cb%upd_ptr=>UPDATE_H_WRP
            cb%msg_ptr=>INV_STEP_MSG_WRP

            cb%get_ls_dir=>GET_LINE_SEARCH_DIRECTION_WRP

            ls_prms%wolfe_weak=.NOT. inv_params%wolfe_strong
            ls_prms%gtol=inv_params%grad_threshold

            IF (ALLOCATED(inv_params%solver_prms)) THEN
                ls_prms%alpha_sc=inv_params%solver_prms(1)
            ENDIF

            inv_problem%fwd_problem%run_data%solver%USE_PREVIOUS_SOL_AS_GUESS=.TRUE.
            opt_inpt%dlbfgs%xk=x
            IF (mpi%master) THEN   
                CALL RUN_OPTIMIZER(pp, ls_prms, cb,  x, conv, log_file)
            ELSE
                CALL RUN_OPTIMIZER(pp, ls_prms, cb,  x, conv)
            ENDIF
            IF (conv) THEN
                CALL LOGGER("Optimization problem solved")
            ELSE
                CALL LOGGER("LBFGS solver meet problems with convergence")
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE
    

    SUBROUTINE SOLVE_OPTIMIZATION_PROBLEM_WORKERS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: cmd
        cmd=0
        OPTIMIZATION_LOOP: DO
            CALL BROADCAST(cmd, inv_problem%mpi)
            IF (cmd==STOP_CALCULATION) EXIT OPTIMIZATION_LOOP
            
            TF_LOOP: DO WHILE (cmd==COMPUTE_TF)
                inv_problem%K_func=inv_problem%K_func+1
                CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
                CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
                CALL CALCULATE_TARGET_FUNCTION(inv_problem)
                CALL SAVE_RESPONSES(inv_problem%stations, inv_problem%K_func, &
                    inv_problem%mpi, inv_problem%fwd_problem%run_data%inv_input%final_responses)
                CALL BROADCAST(cmd, inv_problem%mpi)
            ENDDO TF_LOOP

            IF (cmd==STOP_CALCULATION) EXIT OPTIMIZATION_LOOP
            IF (cmd==COMPUTE_GRAD) THEN
                CALL CALCULATE_GRADIENT(inv_problem)
                CALL COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
            ENDIF
        ENDDO OPTIMIZATION_LOOP
    ENDSUBROUTINE
    
    SUBROUTINE SOLVE_OPTIMIZATION_PROBLEM_WORKERS_DM_ONLY(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: cmd
        cmd=0
        OPTIMIZATION_LOOP: DO
            CALL BROADCAST(cmd, inv_problem%mpi)
            IF (cmd==STOP_CALCULATION) EXIT OPTIMIZATION_LOOP
            
            TF_LOOP: DO WHILE (cmd==COMPUTE_TF)
                CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
                CALL CALCULATE_MISFIT(inv_problem)
                CALL BROADCAST(cmd, inv_problem%mpi)
            ENDDO TF_LOOP

            IF (cmd==STOP_CALCULATION) EXIT OPTIMIZATION_LOOP
            IF (cmd==COMPUTE_GRAD) THEN
                CALL PREPARE_ADJOINT_SOURCES(inv_problem)
                CALL COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
            ENDIF
        ENDDO OPTIMIZATION_LOOP
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TARGET_FUNCTION_WRP(x, func_data, res)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: func_data
        REAL(DP), INTENT(OUT) :: res
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                CALL CALCULATE_TARGET_FUNCTION_MASTER(x, func_data, res)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TARGET_FUNCTION_DISTRIBUTED_WRP(x, func_data, res)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: func_data
        REAL(DP), INTENT(OUT) :: res
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                CALL CALCULATE_TARGET_FUNCTION_DISTRIBUTED(x, func_data, res)
            TYPE IS (OPT_FUNC_DATA)
                CALL CALCULATE_TARGET_FUNCTION_DISTRIBUTED(x, func_data%inv_problem, res)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE UPDATE_X_WRP(func_data, new_data)
        CLASS(*), POINTER, INTENT(IN) :: func_data
        CLASS(*),  INTENT(IN) :: new_data
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                SELECTTYPE(new_data)
                    TYPE IS (LOGICAL)
                        IF (new_data) THEN
                            CALL UPDATE_INV_SOLVER_STATE(func_data)
                        ELSE
                            func_data%prev_sol_as_guess=.FALSE.
                        ENDIF
                ENDSELECT
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_H_WRP(func_data, x0, g0)
        CLASS(*), POINTER, INTENT(IN) :: func_data
        REAL(DP),  INTENT(IN) :: x0(:), g0(:)
        SELECTTYPE(func_data)
            TYPE IS (OPT_FUNC_DATA)
                CALL UPDATE_INV_SOLVER_STATE(func_data%inv_problem)
                CALL UPDATE_INV_HESS(x0, g0, func_data)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE UPDATE_INV_SOLVER_STATE(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        inv_problem%prev_sol_as_guess=.TRUE.
        inv_problem%f_prev=inv_problem%t_func
        IF (inv_problem%fwd_problem%run_data%inv_input%ie_sol_out/='') THEN
            CALL STORE_IE_SOLUTIONS_TO_DISK(inv_problem)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_MISFIT_FOR_FIXED_SOLUTION_WRP(x, inv_problem, res)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: inv_problem
        REAL(DP), INTENT(OUT) :: res
        INTEGER :: cmd, I
        SELECTTYPE(inv_problem)
            TYPE IS (INVERSE_PROBLEM)
                DO I=1, SIZE(inv_problem%D_E,3) 
                    CALL U_VEC_TO_DISTORTION_MATRIX(x(4*I-3:4*I), &
                        inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                        inv_problem%D_E(:,:,I))
                ENDDO
                cmd=COMPUTE_TF
                CALL BROADCAST(cmd, inv_problem%mpi)
                CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
                CALL CALCULATE_MISFIT(inv_problem)
                res=inv_problem%resp_misfit2
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_GRADIENT_FOR_FIXED_SOLUTION_WRP(x, inv_problem, res)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: inv_problem
        REAL(DP), INTENT(INOUT) :: res(:)
        INTEGER :: cmd
        SELECTTYPE(inv_problem)
            TYPE IS (INVERSE_PROBLEM)
                cmd=COMPUTE_GRAD
                CALL BROADCAST(cmd, inv_problem%mpi)
                CALL PREPARE_ADJOINT_SOURCES(inv_problem)
                CALL COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
                res=RESHAPE(inv_problem%DD_E,  [SIZE(inv_problem%DD_E)])
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_GRADIENT_WRP(x, func_data, grad)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: func_data
        REAL(DP), INTENT(INOUT) :: grad(:)
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                CALL CALCULATE_GRADIENT_MASTER(func_data, grad)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_GRADIENT_DISTRIBUTED_WRP(x, func_data, grad)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: func_data
        REAL(DP), INTENT(INOUT) :: grad(:)
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                CALL CALCULATE_GRADIENT_DISTRIBUTED(func_data, grad)
            TYPE IS (OPT_FUNC_DATA)
                CALL CALCULATE_GRADIENT_DISTRIBUTED(func_data%inv_problem, grad)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CORRECT_SEARCH_DIRECTION_WRP(x, func_data, p, same)
        REAL(DP), INTENT(IN) :: x(:)
        CLASS(*), POINTER :: func_data
        REAL(DP), INTENT(INOUT) :: p(:)
        LOGICAL, INTENT(OUT) :: same
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                CALL CORRECT_LS_DIR_FOR_HS(func_data, x, p, same)
        ENDSELECT
    ENDSUBROUTINE
        
    SUBROUTINE GET_LINE_SEARCH_DIRECTION_WRP(x, g, func_data, p_out, alpha, theta) 
        REAL(DP), INTENT(IN):: x(:),  g(:)
        CLASS(*), INTENT(IN), POINTER :: func_data
        REAL(DP), INTENT(INOUT) :: p_out(:), alpha, theta
        SELECTTYPE(p=>func_data)
            TYPE IS (OPT_FUNC_DATA)
                CALL GET_LINE_SEARCH_DIRECTION(x, g, &
                    p, p_out, alpha, theta) 
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TARGET_FUNCTION_MASTER(x, inv_problem, f)
        REAL(DP), INTENT(IN) :: x(:)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(OUT) :: f
        LOGICAL :: in_bnd
        INTEGER :: Nm, I
        INTEGER :: cmd
        REAL(DP) :: m_diff(3)
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lims=>inv_problem%fwd_problem%run_data%inv_input%d_lims)
            Nm=SIZE(m_data%m)

            m_diff=COMPUTE_M_DIFFERENCE_AT_STEP(x, m_data)

            IF ( use_dm ) THEN
                m_data%m=x(1:Nm)
                DO I=1, SIZE(inv_problem%D_E,3)
                    CALL U_VEC_TO_DISTORTION_MATRIX(&
                        x(Nm+4*I-3: Nm+4*I), d_lims, &
                        inv_problem%D_E(:,:,I))
                ENDDO
            ELSE
                m_data%m=x
            ENDIF
            in_bnd=.TRUE.
            IF (.NOT. inv_params%use_sigma_bnd) THEN
                CALL ENFORCE_TO_BOX(m_data, in_bnd)
                IF ( .NOT. in_bnd) THEN
                    CALL LOGGER("Conductivity is out of the box. &
                        &The penalty function will be applied")
                ENDIF
            ENDIF

            cmd=COMPUTE_TF
            CALL BROADCAST(cmd, mpi)
            inv_problem%K_func=inv_problem%K_func+1

            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
            CALL PRINT_MINMAX_SIGMA(inv_problem%K_func, inv_problem)
            CALL UPDATE_DISTORTION_MATRICIES(inv_problem)

            CALL CALCULATE_TARGET_FUNCTION(inv_problem)
            CALL SAVE_RESPONSES(inv_problem%stations, inv_problem%K_func, mpi,&
                inv_problem%fwd_problem%run_data%inv_input%final_responses)

            IF ( use_dm ) THEN
                CALL SAVE_INVERSION_DATA(inv_params%final_model_file, &
                    m_data, inv_problem%D_E , inv_problem%K_func, inv_problem%resp_misfit2) 
            ELSE
                CALL SAVE_M_DATA(inv_params%final_model_file, m_data, inv_problem%K_func, inv_problem%resp_misfit2)  
            ENDIF 

            inv_problem%use_computed_grad=.FALSE.

            f=inv_problem%t_func
            IF ( .NOT. in_bnd) THEN
                cmd=COMPUTE_GRAD
                CALL BROADCAST(cmd, mpi)
                CALL CALCULATE_GRADIENT(inv_problem)
                CALL COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
                CALL ADD_PENALTY_FUNCTION(x, m_data, f,  inv_problem%grad)
                inv_problem%use_computed_grad=.TRUE.
            ELSE
                CALL PRINTF_LOG("Difference with previous step: ", m_diff)
            ENDIF


            IF (SMALL_MISFIT(inv_problem)) THEN
                cmd=STOP_CALCULATION
                CALL PRINT_STEP_INFO(inv_problem%K_func, inv_problem)
                CALL BROADCAST(cmd, mpi)
                RETURN
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TARGET_FUNCTION_DISTRIBUTED(x_loc, inv_problem, f)
        REAL(DP), INTENT(IN) :: x_loc(:)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(OUT) :: f
        INTEGER :: Nm, I
        REAL(DP) :: m_diff(4)
        REAL(DP) :: prev_f 
        LOGICAL :: in_box
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lims=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                x=>inv_problem%x_work)
            Nm=SIZE(m_data%m)

            CALL GATHER_QUND_ARRAY_AT_MASTER(x_loc, mpi, x)

            IF (mpi%master) THEN
                IF (ALLOCATED(m_data%m_weights)) THEN
                    x(1:Nm)=x(1:Nm)*m_data%m_weights
                    CALL CMP_CONDUCTIVITIES(x, m_data%m, m_data, m_diff)
                    x(1:Nm)=x(1:Nm)/m_data%m_weights
                ELSE
                    CALL CMP_CONDUCTIVITIES(x, m_data%m, m_data, m_diff)
                ENDIF
                IF ( use_dm ) THEN
                    m_data%m=x(1:Nm)
                    DO I=1, SIZE(inv_problem%D_E,3)
                        CALL U_VEC_TO_DISTORTION_MATRIX(&
                            x(Nm+4*I-3: Nm+4*I), d_lims, &
                            inv_problem%D_E(:,:,I))
                    ENDDO
                ELSE
                    m_data%m=x
                ENDIF
            ENDIF


            
            inv_problem%K_func=inv_problem%K_func+1
            
            IF (m_data%sigma2m==M_AS_LOG_SIGMA) THEN
                IF (mpi%master) CALL BND_CHECK(m_data, in_box)
                CALL BROADCAST(in_box, mpi)
                IF (.NOT. in_box) THEN
                    f=HUGE(R_ONE)
                    inv_problem%t_func=f
                    CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
                    CALL PRINT_MINMAX_SIGMA(inv_problem%K_func, inv_problem)
                    CALL LOGGER('CONDUCTIVITY IS OUT OF THE BOX!')
                    RETURN
                ENDIF
            ENDIF

            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
            CALL PRINT_MINMAX_SIGMA(inv_problem%K_func, inv_problem)
            CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
            

            prev_f=inv_problem%f_prev
            CALL CALCULATE_TARGET_FUNCTION(inv_problem, prev_f)

            IF (inv_problem%t_func < prev_f) THEN

                CALL SAVE_RESPONSES(inv_problem%stations, inv_problem%K_func, mpi,&
                    inv_problem%fwd_problem%run_data%inv_input%final_responses)
                IF (mpi%master) THEN
                    IF ( use_dm ) THEN
                        CALL SAVE_INVERSION_DATA(inv_params%final_model_file, &
                            m_data, inv_problem%D_E , inv_problem%K_func, inv_problem%resp_misfit2) 
                    ELSE
                        CALL SAVE_M_DATA(inv_params%final_model_file, m_data, inv_problem%K_func, inv_problem%resp_misfit2)  
                    ENDIF 
                ENDIF
                IF (SMALL_MISFIT(inv_problem)) THEN
                    CALL PRINT_STEP_INFO(inv_problem%K_func, inv_problem)
                    RETURN
                ENDIF
            ENDIF

            inv_problem%use_computed_grad=.FALSE.

            f=inv_problem%t_func
            IF (inv_problem%t_func < prev_f) THEN
                CALL PRINTF_LOG("Difference with previous step: ", m_diff)
            ENDIF

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTITIAL_FWD_RUN(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem

        inv_problem%K_func=inv_problem%K_func+1
        IF (inv_problem%mpi%master) THEN
            CALL PRINT_MINMAX_SIGMA(inv_problem%K_func, inv_problem)
        ENDIF

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m/inv_problem%m_data%m_weights
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
        CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
        CALL CALCULATE_TARGET_FUNCTION(inv_problem)
    ENDSUBROUTINE


    FUNCTION COMPUTE_M_DIFFERENCE_AT_STEP(x, m_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP) :: RES(3)
        REAL(DP) :: d, mnrm, mv
        INTEGER :: I
        mv=R_ZERO
        d=R_ZERO
        mnrm=R_ZERO
        DO I=1, SIZE(m_data%m)
            d=d+(x(I)-m_data%m(I))**2
            mnrm=mnrm+m_data%m(I)**2
            mv=MAX(mv, ABS(x(I)-m_data%m(I)))
        ENDDO
        d=SQRT(d)
        mnrm=SQRT(mnrm)
        RES(1)=d
        RES(2)=d/mnrm
        RES(3)=mv
    ENDFUNCTION




    SUBROUTINE CALCULATE_GRADIENT_MASTER(inv_problem, grad)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(OUT) :: grad(:)
        INTEGER :: Nm
        INTEGER :: cmd
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM)
            Nm=SIZE(m_data%m)
            cmd=COMPUTE_GRAD
            IF (inv_problem%use_computed_grad) THEN
                inv_problem%use_computed_grad=.FALSE.
            ELSE
                CALL BROADCAST(cmd, mpi)
                CALL CALCULATE_GRADIENT(inv_problem)
                CALL COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
            ENDIF

            IF ( use_dm ) THEN
                grad(1:Nm)=inv_problem%grad
                grad(Nm+1:)=RESHAPE(inv_problem%DD_E, &
                    [SIZE(inv_problem%DD_E)])
            ELSE
                grad=inv_problem%grad
            ENDIF

            inv_problem%K_grad=inv_problem%K_grad+1
            CALL PRINT_STEP_INFO(inv_problem%K_grad, inv_problem)
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_GRADIENT_DISTRIBUTED(inv_problem, grad)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(OUT) :: grad(:)
        INTEGER :: Nm
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM)
            Nm=SIZE(m_data%m)
            CALL CHECK_MEM('Before gradient calculations', mpi)
            IF (inv_problem%use_computed_grad) THEN
                inv_problem%use_computed_grad=.FALSE.
            ELSE
                CALL CALCULATE_GRADIENT_D_STORAGE(inv_problem)
                CALL COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
            ENDIF
            grad=R_ZERO
            IF ( use_dm ) THEN
                inv_problem%x_work(1:Nm)=inv_problem%grad
                inv_problem%x_work(Nm+1:)=RESHAPE(inv_problem%DD_E, &
                    [SIZE(inv_problem%DD_E)])
                grad=inv_problem%x_work(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
            ELSE
                grad=inv_problem%grad(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
            ENDIF
            inv_problem%K_grad=inv_problem%K_grad+1
            CALL PRINT_STEP_INFO(inv_problem%K_grad, inv_problem)
            CALL CHECK_MEM('After gradient calculations', mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_TARGET_FUNCTION(inv_problem, prev_f)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(IN), OPTIONAL :: prev_f
        REAL(DP) :: tmp
        LOGICAL :: no_hs
        
        CALL CALCULATE_STABILIZER(inv_problem)
        tmp=inv_problem%lambda*inv_problem%stab_val
        IF (PRESENT(prev_f)) THEN
            IF (tmp > prev_f ) THEN
                CALL PRINTF_LOG('Stabilization term is larger than target function value at previous step:', &
                    [  tmp, prev_f])
                inv_problem%t_func=tmp
                inv_problem%resp_misfit2=HUGE(R_ONE)
                inv_problem%max_wdiff =HUGE(R_ONE)
                RETURN
            ENDIF
            CALL CHECK_FOR_HOT_SPOTS(inv_problem, no_hs)
            IF (.NOT. no_hs) THEN
                inv_problem%t_func=HUGE(R_ONE)
                inv_problem%resp_misfit2=HUGE(R_ONE)
                inv_problem%max_wdiff =HUGE(R_ONE)
                RETURN
            ENDIF
        ENDIF

        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                res_fields=>inv_problem%fwd_problem%res_fields)
            CALL UPDATE_INITIAL_GUESS_FOR_FWD_PROBLEMS(inv_problem)

            CALL SOLVE_PROBLEM_FOR_ALL_SOURCES(inv_problem%fwd_problem, &
                run_data%inv_input%store_kernels)
            
            run_data%USE_PRESTORED_NORMAL_FIELDS=.TRUE.
        END ASSOCIATE

        CALL CALCULATE_MISFIT(inv_problem)


        inv_problem%t_func=inv_problem%resp_misfit2+tmp
        CALL PRINTF_LOG("Parts of target func: ", [inv_problem%resp_misfit2, tmp])
    ENDSUBROUTINE

    SUBROUTINE INV_STEP_MSG_WRP(p, msg)
        CLASS(*), POINTER, INTENT(IN) :: p
        CHARACTER(len=*), INTENT(INOUT) :: msg
        SELECTTYPE(p)
            TYPE IS (INVERSE_PROBLEM)
                CALL INV_STEP_MSG(p, msg)
            TYPE IS (OPT_FUNC_DATA)
                CALL INV_STEP_MSG(p%inv_problem, msg)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE INV_STEP_MSG(inv_problem, msg)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        CHARACTER(len=*), INTENT(OUT) :: msg
        CHARACTER (len=*), PARAMETER :: FMT_MSG='(G15.8, G15.8 )'
        WRITE(msg, FMT_MSG) SQRT(inv_problem%resp_misfit2),  inv_problem%stab_val
    ENDSUBROUTINE

    SUBROUTINE UPDATE_INITIAL_GUESS_FOR_FWD_PROBLEMS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                res_fields=>inv_problem%fwd_problem%res_fields, &
                adjoint_fields=>inv_problem%adjoint_fields)

            CALL BROADCAST(inv_problem%prev_sol_as_guess, mpi)

            IF (inv_problem%prev_sol_as_guess) THEN
                run_data%solver%USE_PREVIOUS_SOL_AS_GUESS=.FALSE.
                CALL CP_SOLUTION_TO_GUESS(res_fields%fields, .TRUE.)
                CALL CP_SOLUTION_TO_GUESS(adjoint_fields%fields, .FALSE.)
            ELSE
                CALL LOGGER('LINE_SEARCH ?')
            ENDIF
            inv_problem%prev_sol_as_guess=.FALSE.
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE TEST_MISFIT2_GRADIENT(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP) ::  m1, m2, m3

        INTEGER, PARAMETER :: JM1=100
        REAL(DP), PARAMETER  :: step0=1e-6_DP
        REAL(DP), ALLOCATABLE :: grad(:)
        REAL(DP) :: step

        CALL LOGGER (" TEST GRADIENT !!!!")
        inv_problem%lambda=R_ZERO
        CALL CALCULATE_TARGET_FUNCTION(inv_problem)


        m1=inv_problem%resp_misfit2
        CALL CALCULATE_GRADIENT(inv_problem)
        CALL ALLOCATE_SAME_SHAPE(inv_problem%grad, grad)
        grad=inv_problem%grad
        
        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m/inv_problem%m_data%m_weights
        ENDIF

        IF (inv_problem%mpi%master) THEN
            step=step0*inv_problem%m_data%m(JM1)
            inv_problem%m_data%m(JM1)=inv_problem%m_data%m(JM1)+step
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)

        CALL CALCULATE_TARGET_FUNCTION(inv_problem)
        m2=inv_problem%resp_misfit2

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m/inv_problem%m_data%m_weights
        ENDIF
        IF (inv_problem%mpi%master) THEN
            inv_problem%m_data%m(JM1)=inv_problem%m_data%m(JM1)-2*step
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)

        CALL CALCULATE_TARGET_FUNCTION(inv_problem)
        m3=inv_problem%resp_misfit2

        IF (inv_problem%mpi%master) THEN

            PRINT*, "m1=", m1
            PRINT*, "m2=", m2
            PRINT*, "m3=", m3
            PRINT*, (m2-m3)/step/2
            PRINT*, grad(JM1)
            PRINT*, (m2-m3)/step/grad(JM1)/2-R_ONE
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE TEST_STABILIZER_GRADIENT(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP) ::  m1, m2, m3

        INTEGER, PARAMETER :: JM1=1
        REAL(DP), PARAMETER  :: step0=1e-4_DP
        REAL(DP), ALLOCATABLE :: grad(:)
        REAL(DP) :: step

        CALL LOGGER (" TEST STABILIZER GRADIENT !!!!")

        CALL CALCULATE_STABILIZER(inv_problem)

        m1=inv_problem%stab_val
        CALL ALLOCATE_SAME_SHAPE(inv_problem%stab_grad, grad)
        grad=inv_problem%stab_grad

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m/inv_problem%m_data%m_weights
        ENDIF
        
        IF (inv_problem%mpi%master) THEN
            step=step0*inv_problem%m_data%m(JM1)
            inv_problem%m_data%m(JM1)=inv_problem%m_data%m(JM1)+step
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
        CALL CALCULATE_STABILIZER(inv_problem)
        m2=inv_problem%stab_val

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m/inv_problem%m_data%m_weights
        ENDIF

        IF (inv_problem%mpi%master) THEN
            inv_problem%m_data%m(JM1)=inv_problem%m_data%m(JM1)-2*step
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
        CALL CALCULATE_STABILIZER(inv_problem)
        m3=inv_problem%stab_val
        
        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
           step=step*inv_problem%m_data%m_weights(JM1)
        ENDIF

        IF (inv_problem%mpi%master) THEN

            PRINT*, "m1=", m1
            PRINT*, "m2=", m2
            PRINT*, "m3=", m3
            PRINT*, (m2-m3)/step/2
            PRINT*, grad(JM1)
            PRINT*, (m2-m3)/step/grad(JM1)/2-R_ONE
        ENDIF


    ENDSUBROUTINE


    SUBROUTINE CP_SOLUTION_TO_GUESS(fields, free_arr)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        LOGICAL, INTENT(IN) :: free_arr
        INTEGER :: I, Ns
        INTEGER :: BND_SPH(4,2), BND_CART(7,2)
        Ns=SIZE(fields)
        DO I=1, Ns
            IF (fields(I)%SPHERICAL) THEN
                BND_SPH(:,1)=LBOUND(fields(I)%E_sol_sph)
                BND_SPH(:,2)=UBOUND(fields(I)%E_sol_sph)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%E_guess_sph, BND_SPH)
                fields(I)%E_guess_sph=fields(I)%E_sol_sph
            ELSE
                BND_CART(:,1)=LBOUND(fields(I)%E_sol_cart)
                BND_CART(:,2)=UBOUND(fields(I)%E_sol_cart)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(I)%E_guess_cart, BND_CART)
                fields(I)%E_guess_cart=fields(I)%E_sol_cart
                IF (free_arr .AND. ALLOCATED(fields(I)%E_guess_cart_arr)) THEN
                    CALL FREE_GEMMIE_BUFFER(fields(I)%E_guess_cart_arr(1)%A)
                    DEALLOCATE(fields(I)%E_guess_cart_arr)
                ENDIF
            ENDIF
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_GRADIENT(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I
        REAL(DP) :: old_stab, a, v, new_stab

        CALL PREPARE_ADJOINT_SOURCES(inv_problem)

        CALL CALCULATE_MISFIT_GRADIENT_BY_ADJOINT( inv_problem%fwd_problem, &
            inv_problem%m_data, inv_problem%adjoint_fields%fields, &
            inv_problem%grad, inv_problem%grad_per_cell)

        CALL GET_SUM_AT_MASTER(inv_problem%grad, inv_problem%mpi)

        IF (ALLOCATED(inv_problem%grad_per_cell) .AND. inv_problem%w_by_grad >0 ) THEN
            inv_problem%grad_per_cell=ABS(inv_problem%grad_per_cell)**inv_problem%w_by_grad
            a=SUM(inv_problem%grad_per_cell)
            v=SUM(inv_problem%m_data%cell_weights)
            CALL GET_SUM(a, inv_problem%mpi)
            CALL GET_SUM(v, inv_problem%mpi)

            inv_problem%grad_per_cell=inv_problem%grad_per_cell/a*v
            inv_problem%m_data%cell_weights=inv_problem%grad_per_cell

            IF (inv_problem%mpi%master) THEN
                old_stab=inv_problem%stab_val
            ENDIF
            
            CALL CALCULATE_STABILIZER(inv_problem)

            IF (inv_problem%mpi%master) THEN
                new_stab=inv_problem%stab_val
                a=old_stab/new_stab
            ENDIF

            CALL BROADCAST(a, inv_problem%mpi)
            inv_problem%m_data%cell_weights=inv_problem%m_data%cell_weights*a
            CALL CALCULATE_STABILIZER(inv_problem)
            DEALLOCATE(inv_problem%grad_per_cell)

        ENDIF

        IF (inv_problem%mpi%master) THEN
            IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
                DO I=1, SIZE(inv_problem%grad)
                    inv_problem%grad(I)=inv_problem%grad(I)*Diff_Sigma_By_M(inv_problem%m_data, I) &
                        *inv_problem%m_data%m_weights(I)
                ENDDO
            ELSE
                DO I=1, SIZE(inv_problem%grad)
                    inv_problem%grad(I)=inv_problem%grad(I)*Diff_Sigma_By_M(inv_problem%m_data, I) 
                ENDDO
            ENDIF

            IF (inv_problem%store_grad) THEN
               CALL SAVE_GRADIENT_DATA(inv_problem%fwd_problem%run_data%inv_input%final_model_file, &
                   inv_problem%grad, MGRAD_NAME, inv_problem%K_func)
            ENDIF

            IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
                DO I=1, SIZE(inv_problem%grad)
                    inv_problem%grad(I)=inv_problem%grad(I) &
                        +inv_problem%lambda*inv_problem%stab_grad(I)*inv_problem%m_data%m_weights(I)
                ENDDO
            ELSE
                DO I=1, SIZE(inv_problem%grad)
                    inv_problem%grad(I)=inv_problem%grad(I) +inv_problem%lambda*inv_problem%stab_grad(I)
                ENDDO
            ENDIF

            IF (inv_problem%store_grad) THEN
               CALL SAVE_GRADIENT_DATA(inv_problem%fwd_problem%run_data%inv_input%final_model_file, &
                   inv_problem%grad, TFGRAD_NAME, inv_problem%K_func)
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_GRADIENT_D_STORAGE(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I
        REAL(DP) :: tmp

        CALL PREPARE_ADJOINT_SOURCES(inv_problem)

        CALL CALCULATE_MISFIT_GRADIENT_BY_ADJOINT( inv_problem%fwd_problem, &
            inv_problem%m_data, inv_problem%adjoint_fields%fields, &
            inv_problem%grad, inv_problem%grad_per_cell)

        CALL GET_ARRAY_SUM(inv_problem%grad, inv_problem%mpi)
#ifdef use_hess_1D
        CALL ALLOCATE_SAME_SHAPE(inv_problem%grad, inv_problem%hess%add_diag)
        inv_problem%hess%add_diag=inv_problem%grad
#endif

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            DO I=1, SIZE(inv_problem%grad)
                tmp=inv_problem%grad(I)
                tmp=tmp*Diff_Sigma_By_M(inv_problem%m_data, I)*inv_problem%m_data%m_weights(I)
                inv_problem%grad(I)=tmp
            ENDDO
            IF ( ALLOCATED(inv_problem%mf_grad)) THEN
                inv_problem%mf_grad=inv_problem%grad
            ENDIF
            DO I=1, SIZE(inv_problem%grad)
                tmp=inv_problem%stab_grad(I)*inv_problem%lambda
                tmp=tmp*inv_problem%m_data%m_weights(I)
                inv_problem%grad(I)=tmp+inv_problem%grad(I)
            ENDDO
        ELSE
            DO I=1, SIZE(inv_problem%grad)
                tmp=inv_problem%grad(I)
                tmp=tmp*Diff_Sigma_By_M(inv_problem%m_data, I)
                inv_problem%grad(I)=tmp
            ENDDO
            IF ( ALLOCATED(inv_problem%mf_grad)) THEN
                inv_problem%mf_grad=inv_problem%grad
            ENDIF
            DO I=1, SIZE(inv_problem%grad)
                tmp=inv_problem%stab_grad(I)*inv_problem%lambda
                inv_problem%grad(I)=tmp+inv_problem%grad(I)
            ENDDO
        ENDIF

        IF (inv_problem%mpi%master) THEN
            IF (inv_problem%store_grad) THEN
                CALL SAVE_GRADIENT_DATA(inv_problem%fwd_problem%run_data%inv_input%final_model_file, &
                    inv_problem%mf_grad, MGRAD_NAME, inv_problem%K_func)
                CALL SAVE_GRADIENT_DATA(inv_problem%fwd_problem%run_data%inv_input%final_model_file, &
                    inv_problem%grad, TFGRAD_NAME, inv_problem%K_func)
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_MISFIT(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist,  Irp

        IF (ALLOCATED(inv_problem%Stations)) THEN 
            CALL EXTRACT_ALL_TOTAL_FIELDS_AT_STATIONS(inv_problem%fwd_problem%res_fields, &
                inv_problem%Stations)
            CALL CALCULATE_ALL_INSITE_RESPONSES(inv_problem)
            CALL CALCULATE_ALL_INTERSITE_RESPONSES(inv_problem)

        ENDIF
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Stations=>inv_problem%stations, &
                mfit=>inv_problem%resp_misfit2, &
                WD_max=>inv_problem%max_wdiff)
            mfit=R_ZERO
            WD_max=R_ZERO
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(Stations)
                    IF (Stations(Ist)%mpi%master) THEN
                        IF (ALLOCATED(Stations(Ist)%modelled_data)) THEN
                            DO Irp=1, SIZE(Stations(Ist)%modelled_data)
                                IF (Stations(Ist)%modelled_data(Irp)%resp_kind/=Impedance_Phase) THEN

                                    CALL WEIGHTED_DIFFERENCE(&
                                        Stations(Ist)%obs_data(Irp)%W, &
                                        Stations(Ist)%obs_data(Irp)%val, &
                                        Stations(Ist)%modelled_data(Irp)%val, &
                                        mfit, WD_max)
                                ELSE
                                    CALL WEIGHTED_DIFFERENCE_ANGLE(&
                                        Stations(Ist)%obs_data(Irp)%W, &
                                        REAL( Stations(Ist)%obs_data(Irp)%val, DP), &
                                        REAL( Stations(Ist)%modelled_data(Irp)%val, DP), &
                                        mfit, WD_max)
                                ENDIF
                            ENDDO
                        ENDIF
                    ENDIF
                ENDDO
            ENDIF
            
            CALL GET_SUM(mfit, mpi%comm)    
            CALL GET_MAX(WD_max, mpi%comm)
            
            WD_max=WD_max*inv_problem%Nrf
            WD_max=SQRT(WD_max)
        END ASSOCIATE

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_ALL_INSITE_RESPONSES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist,  Irp
        REAL(DP) :: add_prm
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                res_fields=>inv_problem%fwd_problem%res_fields, &
                Stations=>inv_problem%stations)
            DO Ist=1, SIZE(Stations)
                IF (ALLOCATED(Stations(Ist)%modelled_data)) THEN
                    DO Irp=1, SIZE(Stations(Ist)%modelled_data)
                        IF (.NOT. IS_INTERSITE(Stations(Ist)%modelled_data(Irp)%resp_kind)) THEN
                            add_prm=GET_ADD_PRM_FOR_STATION_AND_RESP(inv_problem, Ist, Irp)
                            CALL CALCULATE_INSITE_RESPONSE_AT_STATION( &
                                Irp, Stations(Ist), add_prm)
                        ENDIF
                    ENDDO
                ENDIF
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_ADD_PRM_FOR_STATION_AND_RESP(inv_problem, Ist, Irp) RESULT(RES)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        INTEGER :: Ist, Irp
        REAL(DP) :: RES
        RES=R_ZERO
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                Station=>inv_problem%stations(Ist),&
                Resp=>inv_problem%stations(Ist)%modelled_data(Irp))
            SELECTCASE (Resp%resp_kind)
                CASE (C_response)
                    !RES=GET_ANGLE_TO_BETWEEN_POLES(Station)
                CASE (Apparent_Resistivity)
                    RES=run_data%Sources(Resp%I_src(1))%freq*PI*R_TWO
                CASE DEFAULT
                    !YOU NEVER KNOW ...
            ENDSELECT
        END ASSOCIATE
    ENDFUNCTION

    SUBROUTINE CALCULATE_INTERSITE_RESPONSES_FIXED_BASE(F_b, Ibase, inv_problem)
        COMPLEX(DP), INTENT(IN) :: F_b(:,:)
        INTEGER, INTENT(IN) :: Ibase
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist,  Irp
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                res_fields=>inv_problem%fwd_problem%res_fields, &
                Stations=>inv_problem%stations,&
                Base_stations=>inv_problem%Base_stations)
            DO Ist=1, SIZE(Stations)
                IF (ALLOCATED(Stations(Ist)%modelled_data)) THEN
                    DO Irp=1, SIZE(Stations(Ist)%modelled_data)
                        IF (Stations(Ist)%modelled_data(Irp)%I_base==Base_stations(Ibase)) THEN
                            CALL CALCULATE_INTERSITE_RESPONSE_AT_STATION( &
                                res_fields, F_b, Irp, Stations(Ist))
                        ENDIF
                    ENDDO
                ENDIF
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ALL_INTERSITE_RESPONSES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ibase
        COMPLEX(DP) :: F_b(6, SIZE(inv_problem%fwd_problem%run_data%Sources))
        INTEGER :: I_st

        IF (.NOT. ALLOCATED(inv_problem%Base_stations)) RETURN
        ASSOCIATE(mpi=>inv_problem%fwd_problem%mpi, &
                res_fields=>inv_problem%fwd_problem%res_fields, &
                Base_stations=>inv_problem%Base_stations, &
                Base_stations_proc=>inv_problem%Base_stations_proc, &
                Stations=>inv_problem%stations )
            DO Ibase=1, SIZE(Base_stations)
                IF (Base_stations_proc(Ibase)==mpi%me) THEN
                    I_st=GET_STATION_LOC_INDEX(Stations, Base_stations(Ibase))
                    F_b=Stations(I_st)%EH_tot

                    CALL APPLY_DISTORTION_MATRIX_E(inv_problem%Stations(I_st),&
                        FOR_RESPONSES, F_b)
                ENDIF
                CALL BROADCAST(F_b, mpi, Base_stations_proc(Ibase))
                CALL CALCULATE_INTERSITE_RESPONSES_FIXED_BASE(F_b, Ibase, inv_problem)
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_STATION_LOC_INDEX(Stations, I) RESULT (I_loc)
        TYPE(STATION_TYPE), INTENT(IN) :: Stations(:)
        INTEGER, INTENT(IN) :: I
        INTEGER :: I_loc
        DO I_loc=1, SIZE(Stations)
            IF (Stations(I_loc)%N==I) RETURN
        ENDDO
        I_loc=-1
    ENDFUNCTION


    SUBROUTINE CALCULATE_INSITE_RESPONSE_AT_STATION( Irp, Station, add_prm)
        INTEGER, INTENT(IN) :: Irp
        TYPE (STATION_TYPE), INTENT(INOUT) :: Station
        REAL(DP), INTENT(IN) :: add_prm
        COMPLEX(DP) :: E_t(3, SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: H_t(3, SIZE(Station%modelled_data(Irp)%I_src))
        INTEGER :: Ns, I
        ASSOCIATE(RESP=>Station%modelled_data(Irp))
            Ns=SIZE(RESP%I_src)
            DO I=1, Ns
                E_t(:,I)=Station%EH_tot(E_X:E_Z, RESP%I_src(I))
                H_t(:,I)=Station%EH_tot(H_X:H_Z, RESP%I_src(I))
            ENDDO
            
            CALL ROTATE_FIELDS(RESP, ROT_FWD, E_t)
            CALL ROTATE_FIELDS(RESP, ROT_FWD, H_t)

            IF (ALLOCATED(RESP%E_mod)) THEN
                RESP%E_mod=E_t
            ENDIF

            IF (ALLOCATED(RESP%H_mod)) THEN
                RESP%H_mod=H_t
            ENDIF

            CALL APPLY_DISTORTION_MATRIX_E(Station, FOR_RESPONSES, E_t)

            CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E_t, H_t, RESP, add_prm)
        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE APPLY_DISTORTION_MATRIX_E(Station, dir,  E)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        LOGICAL, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(INOUT) :: E(:,:)
        COMPLEX(DP) :: D(2,2)
        INTEGER :: I
        IF (ALLOCATED(Station%D_E)) THEN
            D=CMPLX(Station%D_E, KIND=DP)

            IF (dir .EQV. MULT_LEFT) THEN
                DO I=1, SIZE(E,2)
                    E(1:2,I)=MATMUL(D, E(1:2,I))
                ENDDO
            ELSE
                DO I=1, SIZE(E,2)
                    E(1:2,I)=MATMUL(E(1:2,I), D)
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_INTERSITE_RESPONSE_AT_STATION(all_fields, F_b, Irp,  Station)
        TYPE(FIELDS_TREE), INTENT(IN) :: all_fields
        COMPLEX(DP), INTENT(IN) :: F_b(:,:)
        INTEGER, INTENT(IN) :: Irp
        TYPE (STATION_TYPE), INTENT(INOUT) :: Station
        COMPLEX(DP) :: E_t(3, SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: H_t(3, SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: E_b(3, SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: H_b(3, SIZE(Station%modelled_data(Irp)%I_src))
        INTEGER :: Ns, I
        ASSOCIATE(RESP=>Station%modelled_data(Irp))
            Ns=SIZE(RESP%I_src)
            DO I=1, Ns
                E_t(:,I)=Station%EH_tot(E_X:E_Z, RESP%I_src(I))
                H_t(:,I)=Station%EH_tot(H_X:H_Z, RESP%I_src(I))
                E_b(:,I)=F_b(1:3, RESP%I_src(I))
                H_b(:,I)=F_b(4:6, RESP%I_src(I))
            ENDDO
            CALL ROTATE_FIELDS(RESP, ROT_FWD, E_t)
            CALL ROTATE_FIELDS(RESP, ROT_FWD, H_t)

            CALL APPLY_DISTORTION_MATRIX_E(Station, FOR_RESPONSES, E_t)

            CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E_t, H_t, E_b, H_b, RESP)
        END ASSOCIATE

    ENDSUBROUTINE


    SUBROUTINE EXTRACT_ALL_TOTAL_FIELDS_AT_STATIONS(all_fields, Stations)
        TYPE(FIELDS_TREE), INTENT(IN), TARGET :: all_fields
        TYPE (STATION_TYPE), INTENT(INOUT) :: Stations(:)
        INTEGER(MPI_CTL_KIND) :: reqs(SIZE(Stations))        
        INTEGER :: Ns, I_src
        INTEGER :: Ix, Iy, Iz, Ist
        COMPLEX(DP), POINTER :: pEH(:, :)

        Ns=SIZE(all_fields%fields)
        DO Ist=1, SIZE(Stations)
            
            IF (ALLOCATED(Stations(Ist)%M_interp_freq)) THEN
                pEH=>Stations(Ist)%EH_tot
                Stations(Ist)%EH_tot=>Stations(Ist)%EH_mod

            ELSEIF (.NOT. ASSOCIATED(Stations(Ist)%EH_tot)) THEN 
                ALLOCATE(Stations(Ist)%EH_tot(E_X:H_Z, Ns))
            ENDIF
            Stations(Ist)%EH_tot=C_ZERO
            IF (ALLOCATED(Stations(Ist)%interp_coeffs)) THEN
                DO I_src=1, Ns
                    CALL EXTRACT_TOTAL_FIELDS_AT_STATION_INTERP_CART(all_fields, I_src, Stations(Ist))
                ENDDO
            ELSE
                Iz=Stations(Ist)%grid_coords(1,1)
                Ix=Stations(Ist)%grid_coords(2,1)
                Iy=Stations(Ist)%grid_coords(3,1)
                DO I_src=1, Ns
                    Stations(Ist)%EH_tot(E_X:E_Z, I_src)=all_fields%fields(I_src)%E_a(Iz, :, Ix, Iy)+&
                        all_fields%fields(I_src)%E_n(Iz,:, Ix, Iy)
                    Stations(Ist)%EH_tot(H_X:H_Z, I_src)=all_fields%fields(I_src)%H_a(Iz, :, Ix, Iy)+&
                        all_fields%fields(I_src)%H_n(Iz,:, Ix, Iy)
                ENDDO
            ENDIF
            IF (Stations(Ist)%N_NIE>1) THEN
                CALL GET_ARRAY_SUM_ASYNC(Stations(Ist)%EH_tot, Stations(Ist)%mpi,reqs(Ist))
            ENDIF
            IF (ALLOCATED(Stations(Ist)%M_interp_freq)) THEN
                Stations(Ist)%EH_tot=>pEH

                CALL INTERPOLATE_ALONG_FREQS(2, &
                    Stations(Ist)%EH_mod, &
                    Stations(Ist)%M_interp_freq, &
                    Stations(Ist)%EH_tot)

            ENDIF
        ENDDO
        IF (Stations(1)%N_NIE>1) THEN
            CALL WAIT_FOR_ASYNC(SIZE(reqs), reqs)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INTERPOLATE_ALONG_FREQS(Np, EH_in, M, EH_out)
        INTEGER, INTENT(IN) :: Np
        COMPLEX(DP), INTENT(IN) :: M(:, :)
        COMPLEX(DP), INTENT(IN) :: EH_in(6*Np, SIZE(M, 1))
        COMPLEX(DP), INTENT(INOUT) :: EH_out(6*Np, SIZE(M, 2))
        EH_out=MATMUL(EH_in, M)
    ENDSUBROUTINE

    SUBROUTINE EXTRACT_TOTAL_FIELDS_AT_STATION_INTERP_CART(all_fields, I_src, Station)
        INTEGER, INTENT(IN) :: I_src
        TYPE(FIELDS_TREE), INTENT(IN), TARGET :: all_fields
        TYPE (STATION_TYPE), INTENT(INOUT) :: Station
        COMPLEX(DP) :: TMP(SIZE(Station%interp_coeffs,1))
        TYPE(FIELDS_TREE), POINTER  :: ptree
        INTEGER :: K1, K2, Ic
        INTEGER :: Id, Ix, Iy
        INTEGER :: J_nie,  I_nie

        ptree=>all_fields

        Station%EH_tot(:, I_src)=C_ZERO

        LOOP_NIE: DO I_nie=1, Station%N_NIE
            IF (Station%at_proc(I_nie)) THEN
                J_nie=Station%ind_NIE(I_nie)
                Id=Station%grid_coords(1, I_nie)
                Ix=Station%grid_coords(2, I_nie)
                Iy=Station%grid_coords(3, I_nie)
                K1=(Id-1)*SIZE(Station%interp_coeffs,1)+1
                K2=(Id)*SIZE(Station%interp_coeffs,1)
                IF (J_nie>0) THEN
                    DO Ic=E_X, E_Z
                        TMP=ptree%fields(I_src)%nested(J_nie)%E_a_out(K1:K2, Ic, Ix, Iy)
                        Station%EH_tot(Ic, I_src)=Station%EH_tot(Ic, I_src)+SUM(Station%interp_coeffs(:, I_nie)*TMP)
                    ENDDO
                    DO Ic=H_X, H_Z
                        TMP=ptree%fields(I_src)%nested(J_nie)%H_a_out(K1:K2, Ic, Ix, Iy)
                        Station%EH_tot(Ic, I_src)=Station%EH_tot(Ic, I_src)+SUM(Station%interp_coeffs(:, I_nie)*TMP)
                    ENDDO
                    ptree=>ptree%Nested_Fields(J_nie)
                ELSE
                    DO Ic=E_X, E_Z
                        TMP=ptree%fields(I_src)%E_a(K1:K2, Ic, Ix, Iy)+&
                            ptree%fields(I_src)%E_n(K1:K2, Ic, Ix, Iy)
                        Station%EH_tot(Ic, I_src)=Station%EH_tot(Ic, I_src)+SUM(Station%interp_coeffs(:, I_nie)*TMP)
                    ENDDO
                    DO Ic=H_X, H_Z
                        TMP=ptree%fields(I_src)%H_a(K1:K2, Ic, Ix, Iy)+&
                            ptree%fields(I_src)%H_n(K1:K2, Ic, Ix, Iy)
                        Station%EH_tot(Ic, I_src)=Station%EH_tot(Ic, I_src)+SUM(Station%interp_coeffs(:, I_nie)*TMP)
                    ENDDO
                    EXIT LOOP_NIE
                ENDIF
            ELSEIF (ANY(Station%at_proc(I_nie+1:))) THEN
                J_nie=Station%ind_NIE(I_nie)
                ptree=>ptree%Nested_Fields(J_nie)
            ELSE
                EXIT LOOP_NIE
            ENDIF
        ENDDO LOOP_NIE

    ENDSUBROUTINE


    SUBROUTINE PREPARE_ADJOINT_SOURCES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I_src, Ns, Ist, Irp, Nb, Ib
        COMPLEX(DP), ALLOCATABLE  :: E(:,:), H(:,:)
        COMPLEX(DP), ALLOCATABLE :: E_b(:,:,:), H_b(:,:,:)
        Ns=SIZE(inv_problem%fwd_problem%run_data%Sources)

        IF (.NOT. ALLOCATED(inv_problem%adjoint_fields%fields)) THEN
            ALLOCATE(inv_problem%adjoint_fields%fields(Ns))
            inv_problem%adjoint_fields%fields(:)%SPHERICAL= &
                inv_problem%fwd_problem%run_data%solver%SPHERICAL
        ENDIF


        ASSOCIATE(fields=>inv_problem%adjoint_fields%fields, &
                run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi,&
                Stations=>inv_problem%stations, &
                Base_stations=>inv_problem%Base_stations, &
                Base_stations_proc=>inv_problem%Base_stations_proc)

            DO I_src=1, Ns
                CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I_src, STORE_ANOMALOUS_FIELD, &
                    inv_problem%adjoint_fields%fields)
                inv_problem%adjoint_fields%fields(I_src)%E_a=C_ZERO
                inv_problem%adjoint_fields%fields(I_src)%H_a=C_ZERO
            ENDDO

            IF (ALLOCATED(inv_problem%Base_stations)) THEN
                Nb=SIZE(inv_problem%Base_stations)
                ALLOCATE(E_b(E_X:E_Z, Ns, Nb), H_b(H_X:H_Z, Ns, Nb))
                E_b=C_ZERO
                H_b=C_ZERO
            ELSE
                Nb=0
                ALLOCATE(E_b(E_X:E_Z, Ns, Nb), H_b(H_X:H_Z, Ns, Nb))
            ENDIF

            IF (ALLOCATED(inv_problem%Stations)) THEN
                ALLOCATE(E(E_X:E_Z, Ns), H(H_X:H_Z, Ns))
                DO Ist=1, SIZE(Stations)
                    E=C_ZERO
                    H=C_ZERO
                    E_b=C_ZERO
                    H_b=C_ZERO
                    IF (ALLOCATED(Stations(Ist)%modelled_data)) THEN
                        IF (ALLOCATED(Stations(Ist)%DD_E)) THEN
                            Stations(Ist)%DD_E=R_ZERO
                        ENDIF
                        DO Irp=1, SIZE(Stations(Ist)%modelled_data)
                            CALL CALCULATE_ADJOINT_SOURCES_VALUES(&
                                Stations(Ist), Irp, &
                                E, H, E_b, H_b)
                        ENDDO
                        CALL ADD_SRC_TO_FIELDS(Stations(Ist), E, H,  fields)
                        IF (ALLOCATED(Stations(Ist)%DD_E)) THEN
                            CALL CORRECT_DISTORTION_MATRIX_DERIVATIVE(&
                                 Stations(Ist)%D_E, &
                                 inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                                 Stations(Ist)%DD_E) 
                        ENDIF
                    ENDIF

                ENDDO
            ENDIF


            IF (Nb>0) THEN
                CALL GET_ARRAY_SUM(E_b, mpi)
                CALL GET_ARRAY_SUM(H_b, mpi)
                IF (ALLOCATED(inv_problem%stations)) THEN
                    DO Ib=1, Nb
                        IF (Base_stations_proc(Ib)==mpi%me) THEN
                            Ist=GET_STATION_LOC_INDEX(Stations, Base_stations(Ib))
                            CALL ADD_SRC_TO_FIELDS(Stations(Ist),&
                                E_b(:,:,Ib), H_b(:,:,Ib),  fields)
                        ENDIF
                    ENDDO
                ENDIF
            ENDIF

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ADD_SRC_TO_FIELDS(Station, E, H,  adjoint_fields)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        COMPLEX(DP), INTENT(IN) :: E(E_X:,:), H(H_X:,:)
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: adjoint_fields(:)
        INTEGER :: I

        IF (ALLOCATED(Station%interp_coeffs)) THEN
            CALL ADD_SRC_TO_FIELDS_INTERP(Station, E, H,  adjoint_fields)
            RETURN
        ENDIF


        ASSOCIATE(Iz=>Station%grid_coords(1,1),&
                Ix=>Station%grid_coords(2,1), &
                Iy=>Station%grid_coords(3,1))
            DO I=1, SIZE(E,2)
                IF (adjoint_fields(I)%SPHERICAL) THEN
                    CALL ADD_TO(adjoint_fields(I)%E_a(:, Iz, Ix, Iy), E(:,I))
                    CALL ADD_TO(adjoint_fields(I)%H_a(:, Iz, Ix, Iy), H(:,I))
                ELSE
                    CALL ADD_TO(adjoint_fields(I)%E_a(Iz, :, Ix, Iy), E(:,I))
                    CALL ADD_TO(adjoint_fields(I)%H_a(Iz, :, Ix, Iy), H(:,I))
                ENDIF
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

#ifndef new_src2fields 

    SUBROUTINE ADD_SRC_TO_FIELDS_INTERP(Station, E, H,  adjoint_fields)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        COMPLEX(DP), INTENT(IN) :: E(E_X:,:), H(H_X:,:)
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: adjoint_fields(:)
        INTEGER :: I
        INTEGER :: K1, K2, Iz, Js
        ASSOCIATE(&
                Id=>Station%grid_coords(1,1), &
                Ix=>Station%grid_coords(2,1), &
                Iy=>Station%grid_coords(3,1), &
                C=>Station%interp_coeffs(:,1))
            K1=(Id-1)*SIZE(Station%interp_coeffs,1)+1
            K2=(Id)*SIZE(Station%interp_coeffs,1)

            DO I=1, SIZE(E,2)
                IF (adjoint_fields(I)%SPHERICAL) THEN
                    PRINT*, "NOT IMPLEMENTED", __FILE__, __LINE__
                    STOP 23
                ELSE
                    DO Iz=K1, K2
                        Js=Iz-K1+1
                        CALL ADD_TO(adjoint_fields(I)%E_a(Iz, :, Ix, Iy), C(Js)*E(:,I))
                        CALL ADD_TO(adjoint_fields(I)%H_a(Iz, :, Ix, Iy), C(Js)*H(:,I))
                    ENDDO
                ENDIF
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
#else
    SUBROUTINE ADD_SRC_TO_FIELDS_INTERP(Station, E, H,  adjoint_fields)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        COMPLEX(DP), INTENT(IN) :: E(E_X:,:), H(H_X:,:)
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: adjoint_fields(:)
        INTEGER :: I_src
        INTEGER :: K1, K2, Iz, Js
        INTEGER :: Id, Ix, Iy, I_nie, J_nie

        DO I_src=1, SIZE(E,2)
            IF (adjoint_fields(I_src)%SPHERICAL) THEN
                PRINT*, "NOT IMPLEMENTED", __FILE__, __LINE__
                STOP 23
            ENDIF

            DO I_nie=1, Station%N_NIE
                Id=Station%grid_coords(1, I_nie)
                Ix=Station%grid_coords(2, I_nie)
                Iy=Station%grid_coords(3, I_nie)
                K1=(Id-1)*SIZE(Station%interp_coeffs,1)+1
                K2=(Id)*SIZE(Station%interp_coeffs,1)
                IF (Station%ind_NIE(I_nie)>0) THEN
                    J_nie=Station%ind_NIE(I_nie)
                    CALL ADD_TO(adjoint_fields(I_src)%nested(J_nie)%E_a(Iz, :, Ix, Iy), &
                        Station%interp_coeffs(Js, I_nie)*E(:,I))

                ELSE
                    DO Iz=K1, K2
                        Js=Iz-K1+1
                        CALL ADD_TO(adjoint_fields(I_src)%E_a(Iz, :, Ix, Iy), &
                           Station%interp_coeffs(Js, I_nie)*E(:,I))
                        CALL ADD_TO(adjoint_fields(I_src)%H_a(Iz, :, Ix, Iy), &
                           Station%interp_coeffs(Js, I_nie)*H(:,I))
                    ENDDO
                ENDIF
            ENDDO
        ENDDO
    END ASSOCIATE
ENDSUBROUTINE
#endif
    SUBROUTINE CALCULATE_ADJOINT_SOURCES_VALUES(Station, Irp, E, H, E_b, H_b)
        TYPE(STATION_TYPE), INTENT(INOUT) :: Station
        INTEGER, INTENT(IN) :: Irp
        COMPLEX(DP), INTENT(INOUT) :: E(E_X:,:)
        COMPLEX(DP), INTENT(INOUT) :: H(H_X:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_b(E_X:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: H_b(H_X:,:,:)

        COMPLEX(DP) :: E_loc(E_X:E_Z,  SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: Eb_loc(E_X:E_Z, SIZE(Station%modelled_data(Irp)%I_src))

        COMPLEX(DP) :: H_loc(H_X:H_Z,  SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: Hb_loc(H_X:H_Z, SIZE(Station%modelled_data(Irp)%I_src))

        COMPLEX(DP) :: E_t(E_X:E_Z, 1) 
        INTEGER :: Ip, I, J, I_src


        IF ( .NOT. ALLOCATED(Station%M_interp_freq)) THEN
            CALL CALC_DERIVS_WRT_NOT_DISTORTED_FIELDS(&
                Station%obs_data(Irp), Station%modelled_data(Irp), &
                E_loc, H_loc, Eb_loc, Hb_loc )
        ELSE
            CALL CALC_DERIVS_WRT_NOT_DISTORTED_FIELDS_INTERP_FREQ(Station%obs_data(Irp), &
                Station%modelled_data(Irp), Station%M_interp_freq, &
                E_loc, H_loc, Eb_loc, Hb_loc )

        ENDIF

        IF (ALLOCATED(Station%D_E)) THEN
            DO Ip=1, SIZE(Station%modelled_data(Irp)%I_src)

                I_src=Station%modelled_data(Irp)%I_src(Ip)
                E_t(:,1)=Station%EH_tot(E_X:E_Z, I_src)

                CALL ROTATE_FIELDS(Station%modelled_data(Irp), ROT_FWD, E_t)
                DO I=E_X, E_y
                    DO J=E_X, E_Y
                        Station%DD_E(J,I)=Station%DD_E(J,I)&
                            +REAL(E_loc(J, Ip)*E_t(I,1) , DP)
                    ENDDO
                ENDDO
            ENDDO
            CALL APPLY_DISTORTION_MATRIX_E(Station, FOR_GRADIENT, E_loc)
        ENDIF

        CALL ADD_VALUES_TO_SOURCES( Station%modelled_data(Irp), E, H, E_b, H_b, &
            E_loc, H_loc,   Eb_loc, Hb_loc)

    ENDSUBROUTINE


    SUBROUTINE CALC_DERIVS_WRT_NOT_DISTORTED_FIELDS(obs_data, model_data, E, H, Eb, Hb )
        !ROTATION INSIDE
        TYPE (OBSERVED_RESPONSES), INTENT(IN) :: obs_data
        TYPE (RESPONSES_TYPE), INTENT(IN) :: model_data
        COMPLEX(DP), INTENT(OUT) :: E(E_X:, :)
        COMPLEX(DP), INTENT(OUT) :: Eb(E_X:, :)

        COMPLEX(DP), INTENT(OUT) :: H(H_X:, :)
        COMPLEX(DP), INTENT(OUT) :: Hb(H_X:,: )

        REAL(DP)  :: X(2,2), Y(2,2)
        INTEGER :: Ns, I, Ic 

        ASSOCIATE(I_src=>model_data%I_src, I_b=>model_data%J_base_ind)
            Ns=SIZE(model_data%I_src)
            
            IF (model_data%resp_kind/=Impedance_Phase) THEN
                DO I=1, Ns

                    DO Ic=E_X, E_Z
                        E(Ic, I)=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                            *model_data%dval_E(:,:,Ic, I))
                    ENDDO
                    DO Ic=H_X, H_Z
                        H(Ic, I)=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                            *model_data%dval_H(:,:,Ic, I))
                    ENDDO

                ENDDO
                IF ((model_data%I_base/=INSITE_RESP)) THEN
                    DO I=1,Ns
                        DO Ic=E_X, E_Z
                            Eb(Ic, I)=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                                *model_data%dval_Eb(:,:,Ic, I))
                        ENDDO

                        DO Ic=H_X, H_Z
                            Hb(Ic, I)=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                                *model_data%dval_Hb(:,:,Ic, I))
                        ENDDO
                    ENDDO
                ENDIF
            ELSE
                X=REAL(model_data%val, DP)
                Y=REAL(obs_data%val, DP)
                DO I=1,Ns
                    DO Ic=E_X, E_Z
                        E(Ic, I)=SUM(obs_data%W*SUBSTRUCT_ANGLE(X, Y)&
                            *model_data%dval_E(:,:,Ic, I))
                    ENDDO
                    DO Ic=H_X, H_Z
                        H(Ic, I)=SUM(obs_data%W*SUBSTRUCT_ANGLE(X, Y)&
                            *model_data%dval_H(:,:,Ic, I))
                    ENDDO
                ENDDO
            ENDIF

            CALL ROTATE_FIELDS(model_data, ROT_BWD, E)
            CALL ROTATE_FIELDS(model_data, ROT_BWD, H)

        END ASSOCIATE

    ENDSUBROUTINE
    
    SUBROUTINE CALC_DERIVS_WRT_NOT_DISTORTED_FIELDS_INTERP_FREQ(obs_data, model_data, M_interp, E, H, Eb, Hb )
        !ROTATION INSIDE
        TYPE (OBSERVED_RESPONSES), INTENT(IN) :: obs_data
        TYPE (RESPONSES_TYPE), INTENT(IN) :: model_data
        COMPLEX(DP), INTENT(IN) :: M_interp(:, :)
        COMPLEX(DP), INTENT(OUT) :: E(E_X:, :)
        COMPLEX(DP), INTENT(OUT) :: Eb(E_X:, :)

        COMPLEX(DP), INTENT(OUT) :: H(H_X:, :)
        COMPLEX(DP), INTENT(OUT) :: Hb(H_X:,: )

        REAL(DP)  :: X(2,2), Y(2,2)
        INTEGER :: Ns, I, Ic, Ifr_resp, Np, Ip
        COMPLEX(DP) :: tmp

        E=C_ZERO
        H=C_ZERO
        Eb=C_ZERO
        Hb=C_ZERO
        ASSOCIATE(I_src=>model_data%I_src, I_b=>model_data%J_base_ind)
            Ns=SIZE(M_interp, 1)
            Np=SIZE(model_data%dval_E, 4)
            DO Ifr_resp=1, SIZE(M_interp, 2)
                IF (model_data%resp_kind/=Impedance_Phase) THEN
                    DO I=1, Ns
                        DO Ip=1, Np
                            DO Ic=E_X, E_Z
                                tmp=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                                    *model_data%dval_E(:,:, Ic, Ip))
                                tmp=tmp*M_interp(I, Ifr_resp)
                                E(Ic, Ip)= E(Ic, Ip)+ tmp
                            ENDDO
                            DO Ic=H_X, H_Z
                                tmp=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                                    *model_data%dval_H(:, :, Ic, Ip))
                                tmp=tmp*M_interp(I, Ifr_resp)
                                H(Ic, Ip)= H(Ic, Ip)+ tmp
                            ENDDO
                        ENDDO

                    ENDDO
                    IF ((model_data%I_base/=INSITE_RESP)) THEN
                        DO I=1,Ns
                            DO Ip=1, Np
                                DO Ic=E_X, E_Z
                                    tmp=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                                        *model_data%dval_Eb(:,:,Ic, Ip))
                                    tmp=tmp*M_interp(I, Ifr_resp)

                                    Eb(Ic, Ip)= Eb(Ic, Ip)+tmp
                                ENDDO

                                DO Ic=H_X, H_Z
                                    tmp=SUM(obs_data%W*CONJG(model_data%val-obs_data%val)&
                                        *model_data%dval_Hb(:,:,Ic, Ip))
                                    tmp=tmp*M_interp(I, Ifr_resp)
                                    Hb(Ic, Ip)=Hb(Ic, Ip)+tmp
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDIF
                ELSE
                    X=REAL(model_data%val, DP)
                    Y=REAL(obs_data%val, DP)
                    DO I=1,Ns
                        DO Ip=1, Np
                            DO Ic=E_X, E_Z
                                tmp=SUM(obs_data%W*SUBSTRUCT_ANGLE(X, Y)&
                                    *model_data%dval_E(:,:,Ic, Ip))
                                tmp=tmp*M_interp(I, Ifr_resp)
                                E(Ic, Ip)= E(Ic, Ip)+ tmp
                            ENDDO
                            DO Ic=H_X, H_Z
                                tmp=SUM(obs_data%W*SUBSTRUCT_ANGLE(X, Y)&
                                    *model_data%dval_H(:,:,Ic, Ip))
                                tmp=tmp*M_interp(I, Ifr_resp)
                                H(Ic, Ip)= H(Ic, Ip)+ tmp
                            ENDDO
                        ENDDO
                    ENDDO
                ENDIF
            ENDDO

            CALL ROTATE_FIELDS(model_data, ROT_BWD, E)
            CALL ROTATE_FIELDS(model_data, ROT_BWD, H)

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE ADD_VALUES_TO_SOURCES( model_data, E, H, E_b, H_b, E_loc, H_loc, &
            Eb_loc, Hb_loc)

        TYPE (RESPONSES_TYPE), INTENT(IN) :: model_data
        COMPLEX(DP), INTENT(INOUT) :: E(E_X:,:)
        COMPLEX(DP), INTENT(INOUT) :: H(H_X:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_b(E_X:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: H_b(H_X:,:,:)
        COMPLEX(DP), INTENT(IN)  :: E_loc(E_X:E_Z, SIZE(model_data%dval_E,4))
        COMPLEX(DP), INTENT(IN) :: Eb_loc(E_X:E_Z, SIZE(model_data%dval_E,4))

        COMPLEX(DP), INTENT(IN) :: H_loc(H_X:H_Z, SIZE(model_data%dval_E,4))
        COMPLEX(DP), INTENT(IN) :: Hb_loc(H_X:H_Z, SIZE(model_data%dval_E,4))

        INTEGER :: Ns, I 
        
        ASSOCIATE(I_src=>model_data%I_src, I_b=>model_data%J_base_ind)
            Ns=SIZE(model_data%I_src)
            
            DO I=1, Ns
                CALL ADD_TO(E(:, I_src(I)), E_loc(:,I))
                CALL ADD_TO(H(:, I_src(I)), H_loc(:,I))
            ENDDO

            IF ((model_data%I_base/=INSITE_RESP)) THEN
                DO I=1, Ns
                    CALL ADD_TO(E_b (:, I_src(I), I_b), Eb_loc(:,I))
                    CALL ADD_TO(H_b (:, I_src(I), I_b), Hb_loc(:,I))
                ENDDO
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_MISFIT_GRADIENT_BY_ADJOINT( fwd_problem, m_data, adjoint_fields, &
            gradient, grad_per_cell)
        TYPE(FORWARD_PROBLEM), INTENT(INOUT) :: fwd_problem
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: adjoint_fields(:)
        REAL(DP), INTENT(INOUT) :: gradient(:)
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: grad_per_cell(:,:,:)

        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents_src(:)
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents_add(:)
        INTEGER :: Ns, Isrc
        INTEGER :: SRC_HASH, SRC_HASH_PREV
        LOGICAL :: guess_prev
        TYPE(FGMRES_CTL_TYPE), POINTER :: fwd_fgmres
        TYPE(FGMRES_CTL_TYPE), POINTER :: fwd_fgmres_set(:)

        Ns=SIZE(fwd_problem%run_data%Sources)
        fwd_fgmres=>NULL()
        fwd_fgmres_set=>NULL()

        IF (.NOT. ALLOCATED(adjoint_fields)) THEN
            ALLOCATE(adjoint_fields(Ns))
            adjoint_fields(:)%SPHERICAL=fwd_problem%run_data%solver%SPHERICAL
        ENDIF
        guess_prev=fwd_problem%run_data%solver%USE_PREVIOUS_SOL_AS_GUESS

        fwd_problem%run_data%Adjoint_problem=.TRUE.
        SRC_HASH_PREV=0
        fwd_problem%run_data%solver%USE_PREVIOUS_SOL_AS_GUESS=.TRUE.

        IF (ASSOCIATED(fwd_problem%run_data%inv_input%inv_fgmres)) THEN
            fwd_fgmres=>fwd_problem%run_data%fgmres_data
            fwd_problem%run_data%fgmres_data=>fwd_problem%run_data%inv_input%inv_fgmres
        ENDIF
        IF (ASSOCIATED(fwd_problem%run_data%inv_input%inv_fgmres_set)) THEN
            fwd_fgmres_set=>fwd_problem%run_data%fgmres_set
            fwd_problem%run_data%fgmres_set=>fwd_problem%run_data%inv_input%inv_fgmres_set
        ENDIF

        ASSOCIATE(run_data=>fwd_problem%run_data, mpi=>fwd_problem%mpi, &
                fwd_fields=>fwd_problem%res_fields, OP_cache=>fwd_problem%OP_tree%Cached_OP)
            ALL_SOURCES: DO Isrc=1, Ns
                SRC_HASH=GET_OP_HASH(run_data, Isrc)
                IF (SRC_HASH==SRC_HASH_PREV) CYCLE ALL_SOURCES
                SRC_HASH_PREV=SRC_HASH
                CALL CALCULATE_ADJOINT_RHS(run_data, mpi, SRC_HASH, OP_cache, adjoint_fields)
                CALL SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents_src, Currents_add,&
                    SRC_HASH, OP_cache, adjoint_fields)
            ENDDO  ALL_SOURCES

            IF ( .NOT. ALLOCATED(grad_per_cell)) THEN
                gradient=R_ZERO
                DO Isrc=1, Ns
                    CALL UPDATE_GRADIENT( fwd_fields%fields, adjoint_fields, Isrc, m_data, gradient)
                ENDDO
            ELSE
                gradient=R_ZERO
                grad_per_cell=R_ZERO
                DO Isrc=1, Ns
                    CALL UPDATE_GRADIENT( fwd_fields%fields, adjoint_fields, Isrc, m_data, &
                        gradient, grad_per_cell)
                ENDDO
            ENDIF
            fwd_problem%run_data%Adjoint_problem=.FALSE.
            fwd_problem%run_data%solver%USE_PREVIOUS_SOL_AS_GUESS=guess_prev
        END ASSOCIATE

        IF (ASSOCIATED(fwd_problem%run_data%inv_input%inv_fgmres)) THEN
            fwd_problem%run_data%fgmres_data=>fwd_fgmres
        ENDIF
        IF (ASSOCIATED(fwd_problem%run_data%inv_input%inv_fgmres_set)) THEN
            fwd_problem%run_data%fgmres_set=>fwd_fgmres_set
        ENDIF

    ENDSUBROUTINE 

    SUBROUTINE SET_SOL_AT_PREV_PREIOD_AS_GUESS(run_data, SRC_HASH, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
        INTEGER :: J, K, SRC_HASH_PREV
        INTEGER :: Iprev, Isrc
        INTEGER :: BND_SPH(4,2), BND_CART(7,2)
        SRC_HASH_PREV=SRC_HASH-1
        IF (SRC_HASH_PREV<=0) RETURN
        Iprev=-2
        Isrc=-2
        DO K=1, SIZE(fields)
            J=GET_OP_HASH(run_data, K)
            IF (Iprev==-2 .AND. J==SRC_HASH_PREV) Iprev=K
            IF (Isrc==-2 .AND. J==SRC_HASH) Isrc=K
            IF (Iprev>0 .AND. Isrc>0) EXIT
        ENDDO

        IF (fields(Iprev)%SPHERICAL) THEN
            BND_SPH(:,1)=LBOUND(fields(Iprev)%E_sol_sph)
            BND_SPH(:,2)=UBOUND(fields(Iprev)%E_sol_sph)
        ELSE
            BND_CART(:,1)=LBOUND(fields(Iprev)%E_sol_cart)
            BND_CART(:,2)=UBOUND(fields(Iprev)%E_sol_cart)
        ENDIF

        K=Isrc
        IF (fields(Iprev)%SPHERICAL) THEN
            DO J=Iprev, Isrc-1
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(K)%E_guess_sph, BND_SPH)
                fields(K)%E_guess_sph=fields(J)%E_sol_sph
                K=K+1
            ENDDO
        ELSE
            DO J=Iprev, Isrc-1
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(fields(K)%E_guess_cart, BND_CART)
                fields(K)%E_guess_cart=fields(J)%E_sol_cart
                K=K+1
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ADJOINT_RHS(run_data, mpi, SRC_HASH, OP_cache, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(OPERATORS_CONTAINER),  INTENT(INOUT) :: OP_cache
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        TYPE (CURRENTS_CONTAINER), ALLOCATABLE :: E_or_J(:)
        INTEGER :: I, Ns
        Ns=SIZE(run_data%Sources)

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            CALL ALLOCATE_E_BKG(run_data, I, fields)
        ENDDO
        CALL BARRIER(mpi)
        CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
            run_data, SOURCE_IS_ANOMALY, E_or_J,  mpi, APPLY_TO_FIELD,&
            SRC_HASH, OP_cache, fields)
    ENDSUBROUTINE 

    SUBROUTINE UPDATE_GRADIENT( fields, fields_adjoint, I_src, m_data, gradient, grad_per_cell)
        TYPE(FIELDS_CONTAINER),  INTENT(IN) :: fields(:)
        TYPE(FIELDS_CONTAINER),  INTENT(IN) :: fields_adjoint(:)
        INTEGER, INTENT(IN) :: I_src
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: gradient(:)
        REAL(DP), INTENT(INOUT), OPTIONAL :: grad_per_cell(:,:,:)
        IF ( .NOT. PRESENT(grad_per_cell)) THEN
            IF (fields(I_src)%SPHERICAL) THEN
                CALL INTEGRATE_FIELDS_PRODUCT_SPH(fields(I_src)%E_sol_sph, fields_adjoint(I_src)%E_sol_sph,&
                    m_data, gradient)
            ELSE
                CALL INTEGRATE_FIELDS_PRODUCT_CART(fields(I_src)%E_sol_cart, fields_adjoint(I_src)%E_sol_cart,&
                    m_data, gradient)
            ENDIF
        ELSE
            IF (fields(I_src)%SPHERICAL) THEN
                CALL INTEGRATE_FIELDS_PRODUCT_SPH_2(fields(I_src)%E_sol_sph, fields_adjoint(I_src)%E_sol_sph,&
                    m_data, gradient, grad_per_cell)
            ELSE
                CALL INTEGRATE_FIELDS_PRODUCT_CART_2(fields(I_src)%E_sol_cart, fields_adjoint(I_src)%E_sol_cart,&
                    m_data, gradient, grad_per_cell)
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_FIELDS_PRODUCT_SPH(E_sol_sph, E_adjoint, m_data, res)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        COMPLEX(DP), INTENT(IN) :: E_sol_sph(:,:,:,LBOUND(m_data%mask,3):)
        COMPLEX(DP), INTENT(IN) :: E_adjoint(:,:,:,LBOUND(m_data%mask,3):)
        REAL(DP), INTENT(INOUT) :: res(:)

        COMPLEX(DP) :: a
        INTEGER :: Iz, Ix, Iy, Ny_loc(2), L
        Ny_loc(1)=LBOUND(m_data%mask,3)
        Ny_loc(2)=UBOUND(m_data%mask,3)
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    a=SUM(E_sol_sph(Iz,Ix,:,Iy)*E_adjoint(Iz, Ix, :, Iy))
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        res(L)=res(L)+R_TWO*REAL(a, DP)*m_data%cell_volume(Iz, Ix, Iy)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO 

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_FIELDS_PRODUCT_CART(E_sol_cart, E_adjoint, m_data, res)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        COMPLEX(DP), INTENT(IN) :: E_sol_cart    (:,:,:,:,:,:, LBOUND(m_data%mask,3):)
        COMPLEX(DP), INTENT(IN) :: E_adjoint(:,:,:,:,:,:, LBOUND(m_data%mask,3):)
        REAL(DP), INTENT(INOUT) :: res(:)

        COMPLEX(DP) :: a
        INTEGER :: Iz, Ix, Iy, Ny_loc(2), L
        Ny_loc(1)=LBOUND(m_data%mask,3)
        Ny_loc(2)=UBOUND(m_data%mask,3)
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    a=INTEGRATE_FIELDS_PRODUCT_CART_CELL(E_sol_cart(Iz,:,:,:,:,Ix, Iy),&
                        E_adjoint(Iz,:,:,:,:, Ix, Iy))
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        res(L)=res(L)+R_TWO*REAL(a, DP)*m_data%cell_volume(Iz, Ix, Iy)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO 

    ENDSUBROUTINE

    FUNCTION INTEGRATE_FIELDS_PRODUCT_CART_CELL(E1, E2) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: E1(1:,0:,0:,0:)
        COMPLEX(DP), INTENT(IN) :: E2(1:,0:,0:,0:)
        COMPLEX(DP) :: res

        INTEGER  :: Iz, Ix, Iy, Ic
        REAL(DP) :: S
        RES=C_ZERO
        DO Iy=0, UBOUND(E1,4)
            DO Ix=0, UBOUND(E1,3)
                DO Iz=0, UBOUND(E1,2)
                    S=(R_TWO*Iz+R_ONE)*(R_TWO*Ix+R_ONE)*(R_TWO*Iy+R_ONE)
                    DO Ic=1, UBOUND(E1,1)
                        RES=RES+E1(Ic,Iz, Ix, Iy)*E2(Ic, Iz, Ix, Iy)/S
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDFUNCTION

    SUBROUTINE INTEGRATE_FIELDS_PRODUCT_SPH_2(E_sol_sph, E_adjoint, m_data, res, grad_per_cell)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        COMPLEX(DP), INTENT(IN) :: E_sol_sph(:,:,:,LBOUND(m_data%mask,3):)
        COMPLEX(DP), INTENT(IN) :: E_adjoint(:,:,:,LBOUND(m_data%mask,3):)
        REAL(DP), INTENT(INOUT) :: res(:)
        REAL(DP), INTENT(INOUT) :: grad_per_cell(:,:,LBOUND(m_data%mask,3):)

        COMPLEX(DP) :: a
        REAL(DP) :: b
        INTEGER :: Iz, Ix, Iy, Ny_loc(2), L
        Ny_loc(1)=LBOUND(m_data%mask,3)
        Ny_loc(2)=UBOUND(m_data%mask,3)
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    a=SUM(E_sol_sph(Iz,Ix,:,Iy)*E_adjoint(Iz, Ix, :, Iy))
                    b=R_TWO*REAL(a, DP)*m_data%cell_volume(Iz, Ix, Iy)
                    grad_per_cell(Iz, Ix, Iy)=grad_per_cell(Iz, Ix, Iy)+b
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        res(L)=res(L)+R_TWO*REAL(a, DP)*m_data%cell_volume(Iz, Ix, Iy)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO 

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_FIELDS_PRODUCT_CART_2(E_sol_cart, E_adjoint, m_data, res, grad_per_cell)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        COMPLEX(DP), INTENT(IN) :: E_sol_cart    (:,:,:,:,:,:, LBOUND(m_data%mask,3):)
        COMPLEX(DP), INTENT(IN) :: E_adjoint(:,:,:,:,:,:, LBOUND(m_data%mask,3):)
        REAL(DP), INTENT(INOUT) :: res(:)
        REAL(DP), INTENT(INOUT) :: grad_per_cell(:,:,LBOUND(m_data%mask,3):)

        COMPLEX(DP) :: a
        REAL(DP) :: b
        INTEGER :: Iz, Ix, Iy, Ny_loc(2), L
        Ny_loc(1)=LBOUND(m_data%mask,3)
        Ny_loc(2)=UBOUND(m_data%mask,3)
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    a=INTEGRATE_FIELDS_PRODUCT_CART_CELL(E_sol_cart(Iz,:,:,:,:,Ix, Iy),&
                        E_adjoint(Iz,:,:,:,:, Ix, Iy))
                    b=R_TWO*REAL(a, DP)*m_data%cell_volume(Iz, Ix, Iy)
                    grad_per_cell(Iz, Ix, Iy)=grad_per_cell(Iz, Ix, Iy)+b
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        res(L)=res(L)+b
                    ENDIF
                ENDDO
            ENDDO
        ENDDO 

    ENDSUBROUTINE
     

    SUBROUTINE COLLECT_DISTORTION_MATRICIES_GRADIENTS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            inv_problem%DD_E=R_ZERO
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%DD_E(:,:, inv_problem%Stations(Ist)%Nst)=&
                        inv_problem%Stations(Ist)%DD_E
                ENDDO
            ENDIF
            CALL GET_ARRAY_SUM(inv_problem%DD_E, inv_problem%mpi)
        ENDIF
    ENDSUBROUTINE
    

    FUNCTION GEOM_AVERAGE(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(:)
        REAL(DP) :: RES
        RES= SUM(LOG(A))/SIZE(A)
        RES=EXP(RES)
    ENDFUNCTION



    SUBROUTINE BND_CHECK(m_data, in_bnd)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(OUT) :: in_bnd
        INTEGER :: I
        in_bnd=.TRUE.
        DO I=1, m_data%L
            IF (m_data%m(I)>=m_data%u_bnd(I)) THEN
                in_bnd=.FALSE.
                RETURN
            ELSEIF (m_data%m(I)<=m_data%l_bnd(I)) THEN
                in_bnd=.FALSE.
                RETURN
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ENFORCE_TO_BOX(m_data, in_bnd)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        LOGICAL, INTENT(OUT) :: in_bnd
        INTEGER :: I
        in_bnd=.TRUE.
        DO I=1, m_data%L
            IF (m_data%m(I)>m_data%max_m) THEN
                in_bnd=.FALSE.
                m_data%m(I)=m_data%max_m
            ELSEIF (m_data%m(I)<m_data%min_m) THEN
                in_bnd=.FALSE.
                m_data%m(I)=m_data%min_m
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ADD_PENALTY_FUNCTION(x, m_data,  mfit, g)
        REAL(DP), INTENT(IN) :: x(:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: mfit
        REAL(DP), INTENT(INOUT) :: g(:)
        INTEGER, PARAMETER :: PW=4
        REAL(DP), PARAMETER :: P_MULT=1e30_DP
        INTEGER :: I
        REAL(DP) :: HM
        HM=P_MULT/m_data%L
        DO I=1, m_data%L
            IF (x(I)>m_data%max_m) THEN
                mfit=mfit+g(I)*(x(I)-m_data%max_m)&
                +HM*(x(I)-m_data%max_m)**PW
                g(I)=g(I)+HM*PW*(x(I)-m_data%max_m)**(PW-1)
            ELSEIF (x(I)<m_data%min_m) THEN
                mfit=mfit+g(I)*(x(I)-m_data%min_m)&
                    + HM*(x(I)-m_data%min_m)**PW
                g(I)=g(I)+HM*PW*(x(I)-m_data%min_m)**(PW-1)
            ENDIF
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE WEIGHTED_DIFFERENCE(W, A, B, WD_sum, WD_max) 
        REAL(DP), INTENT(IN) :: W(:,:)
        COMPLEX(DP), INTENT(IN) :: A(:,:), B(:,:)
        REAL(DP), INTENT(INOUT) :: WD_sum, WD_max
        REAL(DP) :: X
        INTEGER :: I, J
        DO I=1, SIZE(W,2)
            DO J=1, SIZE(W,1)
                X=ABS(A(J,I)-B(J,I))**2*W(J,I)
                WD_sum=WD_sum+X
                WD_max=MAX(WD_max, X)
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE WEIGHTED_DIFFERENCE_ANGLE(W, A, B, WD_sum, WD_max) 
        REAL(DP), INTENT(IN) :: W(:,:)
        REAL(DP), INTENT(IN) :: A(:,:), B(:,:)
        REAL(DP), INTENT(INOUT) :: WD_sum, WD_max
        REAL(DP) :: X
        INTEGER :: I, J
        DO I=1, SIZE(W,2)
            DO J=1, SIZE(W,1)
                X=ABS(SUBSTRUCT_ANGLE(A(J,I), B(J,I)))**2*W(J,I)
                WD_sum=WD_sum+X
                WD_max=MAX(WD_max, X)
            ENDDO
        ENDDO
    ENDSUBROUTINE


    ELEMENTAL FUNCTION SUBSTRUCT_ANGLE(X,Y) RESULT(RES) !X-Y
        REAL(DP), INTENT(IN) :: X, Y
        REAL(DP) :: RES
        RES=X-Y
        IF (RES>PI) THEN
            RES=RES-PI*R_TWO
        ELSEIF (RES<-PI) THEN
            RES=RES+PI*R_TWO
        ENDIF
    ENDFUNCTION


    SUBROUTINE MULT_INV_HESSIAN_APPROX(inv_problem, s, y, v_in, v_out)
        TYPE(INVERSE_PROBLEM), TARGET :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        CLASS(*), POINTER :: pA
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER :: pApply
#ifdef use_fgmres
        TYPE (FGMRES_CTL_TYPE) ::fgmres_ctl
        TYPE(RESULT_INFO)::info
        PROCEDURE (MANY_DOT_PRODUCTS_REAL), POINTER :: calc_DP
#else
        PROCEDURE (CALC_DOT_PRODUCT_TYPE), POINTER :: calc_DP
#endif
        INTEGER :: L1, L2, I
        INTEGER :: K1, K2
        LOGICAL :: use_scalar_approx
        REAL(DP), PARAMETER :: tol=1e-12


        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                Nm_loc=>inv_problem%Nm_loc, &
                work_in=>inv_problem%st_work%work_in, &
                work_out=>inv_problem%st_work%work_out)

            IF (inv_problem%HESSIAN_APPROX_TP==HESSIAN_STAB) THEN
                CALL FIND_OPTIMAL_SC_FACTOR(inv_problem, s, y)
            ELSEIF(inv_problem%HESSIAN_APPROX_TP==HESSIAN_FACTR) THEN
                CALL OL_SC_FACTOR(inv_problem, s, y)
            ELSE
                CALL FIND_OPTIMAL_SC_FACTOR2(inv_problem, s, y)
            ENDIF
            IF (inv_problem%tau_hess(3)< R_ZERO) THEN
                v_out=v_in
                RETURN
            ENDIF
            L1=SIZE(inv_problem%work_in)
            L2=inv_problem%m_data%L
            
            use_scalar_approx=inv_problem%HESSIAN_APPROX_TP==HESSIAN_OL &
                .OR. inv_problem%HESSIAN_APPROX_TP==HESSIAN_FACTR

            IF ( use_scalar_approx ) THEN
                K1=MIN(SIZE(v_out), L2-Nm_loc(1)+1)
                DO I=1, K1
                    v_out(I)=v_in(I)*inv_problem%tau_hess(1)
                ENDDO
    
                K2=MAX(K1+1, 1)
                DO I=K2, SIZE(v_out)
                    v_out(I)=v_in(I)*inv_problem%tau_dm
                ENDDO

                RETURN
            ENDIF

            pA=>inv_problem
            pApply=>MULT_HESSIAN_APPROX_WRP
#ifdef use_fgmres
            calc_DP=>DISTRIBUTED_MV_PRODUCT_WRP
            fgmres_ctl%misfit=1.0E-12_DP
            fgmres_ctl%fgmres_maxit=10 
            fgmres_ctl%fgmres_buf=50 
            fgmres_ctl%gmres_buf=25
#endif

            IF (.NOT. ALLOCATED(inv_problem%st_work%work_dist)) THEN
                ALLOCATE(inv_problem%st_work%work_dist(&
                    inv_problem%Nm_loc(1):inv_problem%Nm_loc(2)))
            ENDIF
            inv_problem%st_work%work_dist=R_ZERO

#ifdef use_fgmres
            CALL SOLVE_BY_FGMRES(pA, fgmres_ctl, v_in, &
                inv_problem%st_work%work_dist, v_out, pApply, calc_DP, info)
#else
            calc_DP=>DISTRIBUTED_DOT_PRODUCT_WRP

            CALL SOLVE_BY_CG(pA, tol, v_in, &
                inv_problem%st_work%work_dist, v_out, pApply, calc_DP)
#endif

        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE MULT_INIT_INV_HESS_SCALAR_APPROX(inv_problem, s, y, v_in, v_out)
        TYPE(INVERSE_PROBLEM), TARGET :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        INTEGER :: L1, L2, I
        INTEGER :: K1, K2

        CALL OL_SC_FACTOR(inv_problem, s, y)
        IF (inv_problem%tau_hess(3)< R_ZERO) THEN
            v_out=v_in
            RETURN
        ENDIF
        L1=SIZE(inv_problem%work_in)
        L2=inv_problem%m_data%L

        K1=MIN(SIZE(v_out), L2-inv_problem%Nm_loc(1)+1)
        DO I=1, K1
            v_out(I)=v_in(I)*inv_problem%tau_hess(1)
        ENDDO

        K2=MAX(K1+1, 1)
        DO I=K2, SIZE(v_out)
            v_out(I)=v_in(I)*inv_problem%tau_dm
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE FIND_OPTIMAL_SC_FACTOR(inv_problem, s, y)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP) :: s2, z2, sz
        INTEGER :: L1, L2

        REAL(DP), PARAMETER :: tau_min=1e-6_DP
        REAL(DP), PARAMETER :: zero_step=1e-20_DP

        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                Nm_loc=>inv_problem%Nm_loc &
                )
            
            CALL DISTRIBUTED_DOT_PRODUCT(s, s, s2, mpi)
            IF (s2 <= zero_step) THEN
                    inv_problem%tau_hess=-R_ONE
                    RETURN
            ENDIF

            L1=SIZE(inv_problem%work_in)
            L2=inv_problem%m_data%L
            IF (inv_problem%HESSIAN_APPROX_TP==HESSIAN_OL) THEN
                inv_problem%work_in(Nm_loc(1):Nm_loc(2))=s
                CALL GATHER_ARRAY(inv_problem%work_in, mpi)
                inv_problem%work_out(Nm_loc(1):Nm_loc(2))=y
                CALL GATHER_ARRAY(inv_problem%work_out, mpi)

                sz=DOT_PRODUCT(inv_problem%work_in(1:L2), &
                    inv_problem%work_out(1:L2))
                z2=DOT_PRODUCT(inv_problem%work_out(1:L2), &
                    inv_problem%work_out(1:L2))
                inv_problem%tau_hess=sz/z2

                IF (L2<L1) THEN
                    sz=DOT_PRODUCT(inv_problem%work_in(L2+1:), &
                        inv_problem%work_out(L2+1:))
                    z2=DOT_PRODUCT(inv_problem%work_out(L2+1:), &
                        inv_problem%work_out(L2+1:))
                    inv_problem%tau_dm=sz/z2
                ENDIF

                RETURN
            ENDIF
            inv_problem%work_in(Nm_loc(1):Nm_loc(2))=s
            CALL GATHER_ARRAY(inv_problem%work_in, mpi)
            inv_problem%work_out=R_ZERO
            CALL MULT_STAB_HESSIAN_TO_M(inv_problem)

            ! play with DM

            inv_problem%work_in(Nm_loc(1):Nm_loc(2))=y
            CALL GATHER_ARRAY(inv_problem%work_in, mpi)

            !Cf. Eq 7 Aggrawal et. al 2021
            inv_problem%work_in=&
                inv_problem%work_in-inv_problem%work_out

            inv_problem%work_out(Nm_loc(1):Nm_loc(2))=s
            CALL GATHER_ARRAY(inv_problem%work_out, mpi)

            L2=L1
            sz=DOT_PRODUCT(inv_problem%work_out, &
                inv_problem%work_in)
            z2=DOT_PRODUCT(inv_problem%work_in, &
                inv_problem%work_in)

            inv_problem%tau_hess(1)=MAX(sz/s2, tau_min)
            inv_problem%tau_hess(2)=MAX(SQRT(z2/s2), tau_min)
            inv_problem%tau_hess(3)=MAX(z2/sz, tau_min)
            inv_problem%I_hess=2
            CALL PRINTF_LOG('HESS_tau:', inv_problem%tau_hess)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE OL_SC_FACTOR(inv_problem, s, y)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP) :: s2, z2, sz
        INTEGER :: L1, L2

        REAL(DP), PARAMETER :: tau_min=1e-6_DP
        REAL(DP), PARAMETER :: zero_step=1e-20_DP

        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            CALL DISTRIBUTED_DOT_PRODUCT(s, s, s2, mpi)
            IF (s2 <= zero_step) THEN
                inv_problem%tau_hess=-R_ONE
                RETURN
            ENDIF

            L1=SIZE(inv_problem%work_in)
            L2=inv_problem%m_data%L
            inv_problem%work_in(Nm_loc(1):Nm_loc(2))=s
            CALL GATHER_ARRAY(inv_problem%work_in, mpi)
            inv_problem%work_out(Nm_loc(1):Nm_loc(2))=y
            CALL GATHER_ARRAY(inv_problem%work_out, mpi)

            sz=DOT_PRODUCT(inv_problem%work_in(1:L2), &
                inv_problem%work_out(1:L2))
            z2=DOT_PRODUCT(inv_problem%work_out(1:L2), &
                inv_problem%work_out(1:L2))
            inv_problem%tau_hess=sz/z2

            IF (L2<L1) THEN
                sz=DOT_PRODUCT(inv_problem%work_in(L2+1:), &
                    inv_problem%work_out(L2+1:))
                z2=DOT_PRODUCT(inv_problem%work_out(L2+1:), &
                    inv_problem%work_out(L2+1:))
                inv_problem%tau_dm=sz/z2
            ENDIF

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FIND_OPTIMAL_SC_FACTOR2(inv_problem, s, y)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP) :: s2, z2, sz
        INTEGER :: L1, L2

        REAL(DP), PARAMETER :: tau_min=1e-6_DP
        REAL(DP), PARAMETER :: zero_step=1e-20_DP

        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                Nm_loc=>inv_problem%Nm_loc &
                )
            

            L1=SIZE(inv_problem%work_in)
            L2=inv_problem%m_data%L
                
            inv_problem%work_in(Nm_loc(1):Nm_loc(2))=s
            CALL GATHER_ARRAY(inv_problem%work_in, mpi)
            s2=DOT_PRODUCT(inv_problem%work_in(1:L2), &
                inv_problem%work_in(1:L2))
            
            IF (s2 <= zero_step) THEN
                    inv_problem%tau_hess=-R_ONE
                    RETURN
            ENDIF

            inv_problem%work_out(Nm_loc(1):Nm_loc(2))=y
            CALL GATHER_ARRAY(inv_problem%work_out, mpi)

            inv_problem%tau_hess=sz/z2

            IF (L2<L1) THEN
                sz=DOT_PRODUCT(inv_problem%work_in(L2+1:), &
                    inv_problem%work_out(L2+1:))
                z2=DOT_PRODUCT(inv_problem%work_out(L2+1:), &
                    inv_problem%work_out(L2+1:))
                inv_problem%tau_dm=sz/z2
            ENDIF

            inv_problem%work_out=R_ZERO
            CALL MULT_STAB_HESSIAN_TO_M(inv_problem)

            ! play with DM

            inv_problem%work_in(Nm_loc(1):Nm_loc(2))=y
            CALL GATHER_ARRAY(inv_problem%work_in, mpi)

            !Cf. Eq 7 Aggrawal et. al 2021
            inv_problem%work_in=&
                inv_problem%work_in-inv_problem%work_out

            inv_problem%work_out(Nm_loc(1):Nm_loc(2))=s
            CALL GATHER_ARRAY(inv_problem%work_out, mpi)
            
            sz=DOT_PRODUCT(inv_problem%work_out(1:L2), &
                inv_problem%work_in(1:L2))
            z2=DOT_PRODUCT(inv_problem%work_in(1:L2), &
                inv_problem%work_in(1:L2))

            inv_problem%tau_hess(1)=MAX(sz/s2, tau_min)
            inv_problem%tau_hess(2)=MAX(SQRT(z2/s2), tau_min)
            inv_problem%tau_hess(3)=MAX(z2/sz, tau_min)
            inv_problem%I_hess=2
            IF (inv_problem%HESSIAN_APPROX_TP/=HESSIAN_FACTR) &
                CALL PRINTF_LOG('HESS_tau:', inv_problem%tau_hess)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE MULT_STAB_HESSIAN_TO_M(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        inv_problem%st_work%work_in=inv_problem%work_in(1:inv_problem%m_data%L)
        CALL MULT_STAB_HESSIAN_TO_VECTOR(inv_problem)
        CALL BROADCAST(inv_problem%st_work%work_out, inv_problem%mpi)  
        inv_problem%work_out(1:inv_problem%m_data%L)=inv_problem%st_work%work_out&
            *inv_problem%lambda
    ENDSUBROUTINE

    SUBROUTINE MULT_HESSIAN_APPROX_WRP(p, v_in, v_out)
        CLASS(*)   , POINTER,  INTENT(IN)::p
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)

        SELECT TYPE (p)
            TYPE IS (INVERSE_PROBLEM)
                CALL MULT_HESSIAN_APPROX_D(p, v_in, v_out)
        ENDSELECT

        ENDSUBROUTINE

        SUBROUTINE MULT_HESSIAN_APPROX_D(inv_problem, v_in, v_out)
            TYPE(INVERSE_PROBLEM) :: inv_problem    
            REAL(DP), INTENT(IN)  :: v_in(:)
            REAL(DP), INTENT(INOUT) :: v_out(:)

            REAL(DP) :: tau
            INTEGER :: L1, L2

            tau=inv_problem%tau_hess(inv_problem%I_hess)

            inv_problem%work_in(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))=v_in
            CALL GATHER_ARRAY(inv_problem%work_in, inv_problem%mpi)
            inv_problem%work_out=R_ZERO
            CALL MULT_STAB_HESSIAN_TO_M(inv_problem)

            IF (inv_problem%HESSIAN_APPROX_TP==HESSIAN_STAB2) THEN
                inv_problem%work_in(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))=v_in
                CALL GATHER_ARRAY(inv_problem%work_in, inv_problem%mpi)
                L1=SIZE(inv_problem%work_in)
                L2=inv_problem%m_data%L
                inv_problem%work_in(1:L2)=inv_problem%work_in(1:L2)*tau
                IF (L1 > L2) THEN
                    inv_problem%work_in(L2+1:)=inv_problem%work_in(L2+1:)*inv_problem%tau_dm
                ENDIF
                v_out=inv_problem%work_in(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
                v_out=v_out+inv_problem%work_out(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
            ELSE
                v_out=v_in*tau&
                    +inv_problem%work_out(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
            ENDIF
        ENDSUBROUTINE


    SUBROUTINE DISTRIBUTED_MV_PRODUCT_WRP(M, v, N, res, func_inst)
        REAL(DP), INTENT(IN):: M(:,:)
        REAL(DP), INTENT(IN):: v(:)
        INTEGER , INTENT(IN):: N
        REAL(DP),  INTENT(INOUT):: res(:)
        CLASS(*), POINTER, INTENT(IN) :: func_inst

        SELECTTYPE (func_inst)
            TYPE IS (INVERSE_PROBLEM)
                CALL DISTRIBUTED_MV_PRODUCT(M, v, N, res, func_inst%mpi)
        ENDSELECT

    ENDSUBROUTINE
    
    SUBROUTINE DISTRIBUTED_DP_WRP(q, v, res, func_inst)
        REAL(DP), INTENT(IN):: q(:)
        REAL(DP), INTENT(IN):: v(:)
        REAL(DP),  INTENT(INOUT):: res
        CLASS(*), POINTER, INTENT(IN) :: func_inst

        SELECTTYPE (func_inst)
            TYPE IS (INVERSE_PROBLEM)
                CALL  DISTRIBUTED_DOT_PRODUCT(q, v,  res, func_inst%mpi)
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE MULT_INV_HESSIAN_APPROX_WRP(H, s, y, v_in, v_out)
        CLASS(*), POINTER, INTENT(IN) :: H
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(IN)::v_in(:)
        REAL(DP), INTENT(INOUT)::v_out(:)
        SELECTTYPE (H)
            TYPE IS (INVERSE_PROBLEM)
                CALL MULT_INV_HESSIAN_APPROX(H, s, y, v_in, v_out) 
            TYPE IS (OPT_FUNC_DATA)
                IF (H%inv_problem%HESSIAN_APPROX_TP/=HESSIAN_FACTR) THEN
                    CALL MULT_INV_HESSIAN_APPROX(H%inv_problem, s, y, v_in, v_out) 
                ELSE
                    CALL MULT_INIT_INV_HESS_SCALAR_APPROX(H%inv_problem, s, y, v_in, v_out) 
                ENDIF
        ENDSELECT
    ENDSUBROUTINE

#ifdef use_hess_1D

    SUBROUTINE MULT_HESSIAN_TO_VEC_APPROX_1D(inv_problem, v_in, v_out)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(OUT) :: v_out(:)
        INTEGER :: Isrc, Ns
        INTEGER :: SRC_HASH

        CALL ALLOCATE_SAME_SHAPE(inv_problem%m_data%m, inv_problem%hess%v_in)
        CALL ALLOCATE_SAME_SHAPE(inv_problem%m_data%m, inv_problem%hess%v_out)
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, mpi=>inv_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields, &
                adj_fields=>inv_problem%adjoint_fields, &
                Nm_loc=>inv_problem%Nm_loc, &
                hess=>inv_problem%hess, &
                m_data=>inv_problem%m_data, &
                OP_cache=>inv_problem%fwd_problem%OP_tree%Cached_OP)

            hess%v_in(Nm_loc(1):Nm_loc(2))=v_in
            CALL GATHER_ARRAY(hess%v_in, mpi)
            CALL VEC_TO_SIGMA(m_data, hess%v_in)

            Ns=SIZE(adj_fields%fields)
            CALL ALLOCATE_SAME_SHAPE(fwd_fields%fields(1)%E_sol_cart, hess%E_tmp_cart)
            CALL ALLOCATE_SAME_SHAPE(fwd_fields%fields(1)%E_sol_cart, hess%E_tmp_cart2)
            inv_problem%hess%v_out=R_ZERO
            ALL_SOURCES: DO Isrc=1, Ns
                SRC_HASH=GET_OP_HASH(run_data, Isrc)

                CALL MULT_FIELD_TO_VECTOR(fwd_fields%fields(Isrc)%E_sol_cart, hess%v_in, &
                    m_data, hess%E_tmp_cart)
                CALL APPLY_OPERATOR_A2A(OP_cache%A2A_OP(SRC_HASH)%p, hess%E_tmp_cart,hess%E_tmp_cart2)
                ! SOLVE IE EQUATION with RHS in hess%E_tmp_cart2 ))
                CALL INTEGRATE_FIELDS_PRODUCT_CART(hess%E_tmp_cart2, adj_fields%fields(Isrc)%E_sol_cart, &
                    m_data, hess%v_out)

                CALL MULT_FIELD_TO_VECTOR(adj_fields%fields(Isrc)%E_sol_cart, hess%v_in, &
                    m_data, hess%E_tmp_cart)
                CALL APPLY_OPERATOR_A2A(OP_cache%A2A_OP(SRC_HASH)%p, hess%E_tmp_cart,hess%E_tmp_cart2)
                ! SOLVE IE EQUATION with RHS in hess%E_tmp_cart2 ))
                CALL INTEGRATE_FIELDS_PRODUCT_CART(hess%E_tmp_cart2, fwd_fields%fields(Isrc)%E_sol_cart, &
                    m_data, hess%v_out)
            ENDDO  ALL_SOURCES
            CALL GET_ARRAY_SUM(hess%v_out, mpi)

            CALL VEC_TO_SIGMA(m_data, hess%v_out)
            CALL PREPARE_HESS_ADD_DIAG(inv_problem)

            v_out=hess%v_out(Nm_loc(1):Nm_loc(2))
            v_out=v_out+hess%add_diag(Nm_loc(1):Nm_loc(2))*v_in
            
        ENDASSOCIATE
    ENDSUBROUTINE
#endif

    SUBROUTINE VEC_TO_SIGMA(m_data, v_out)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: v_out(:)
        INTEGER :: I
        REAL(DP) :: tmp

        IF (ALLOCATED(m_data%m_weights)) THEN
            DO I=1, SIZE(v_out)
                tmp=v_out(I)
                tmp=tmp*Diff_Sigma_By_M(m_data, I)
                tmp=tmp*m_data%m_weights(I)
                v_out(I)=tmp
            ENDDO
        ELSE
            DO I=1, SIZE(v_out)
                tmp=v_out(I)
                tmp=tmp*Diff_Sigma_By_M(m_data, I)
                v_out(I)=tmp
            ENDDO
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE MULT_FIELD_TO_VECTOR(E_in, sg_vec, m_data, E_out)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: sg_vec(:)
        COMPLEX(DP), INTENT(IN) :: E_in   (:,:,:,:,:,:, LBOUND(m_data%mask,3):)
        COMPLEX(DP), INTENT(INOUT) :: E_out(:,:,:,:,:,:, LBOUND(m_data%mask,3):)

        INTEGER :: Iz, Ix, Iy, Ny_loc(2), L
        Ny_loc(1)=LBOUND(m_data%mask,3)
        Ny_loc(2)=UBOUND(m_data%mask,3)
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        E_out(Iz,:,:,:,:,Ix, Iy)=E_in(Iz,:,:,:,:,Ix, Iy)*sg_vec(L)
                    ELSE
                        E_out(Iz,:,:,:,:,Ix, Iy)=C_ZERO
                    ENDIF
                ENDDO
            ENDDO
        ENDDO 

    ENDSUBROUTINE

#ifdef use_hess_1D
    SUBROUTINE PREPARE_HESS_ADD_DIAG(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I

        ASSOCIATE( &
                m_data=>inv_problem%m_data, &
                hess=>inv_problem%hess)
            DO I=1, SIZE(inv_problem%grad)
                hess%add_diag(I)=Diff2_Sigma_By_M2(m_data, I)*hess%add_diag(I)
            ENDDO
            IF (ALLOCATED(m_data%m_weights)) THEN
                DO I=1, SIZE(inv_problem%grad)
                    hess%add_diag(I)=hess%add_diag(I)*m_data%m_weights(I)**2
                ENDDO
            ENDIF

        END ASSOCIATE
    ENDSUBROUTINE
#endif

    
    SUBROUTINE CHECK_FOR_HOT_SPOTS(inv_problem, no_hs)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        LOGICAL, INTENT(OUT) :: no_hs
        REAL(DP), ALLOCATABLE :: sig_tmp(:,:,:)
        INTEGER :: N_fix
        no_hs=.TRUE.
        IF (.NOT. ALLOCATED(inv_problem%filter)) RETURN
        IF (inv_problem%filter%change_dir) RETURN
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                m_data0=>inv_problem%m_data0, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lims=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                x=>inv_problem%x_work, &
                filter=>inv_problem%filter)

            CALL GATHER_QUND_ARRAY_AT_MASTER(m_data%siga, &
                inv_problem%mpi, inv_problem%filter%log_sig_in)

            IF (mpi%master) THEN
                inv_problem%filter%log_sig_in=&
                    LOG(inv_problem%filter%log_sig_in)
                CALL ALLOCATE_SAME_SHAPE(inv_problem%filter%log_sig_in, sig_tmp)
                N_fix=HUGE(1)

                CALL RM_HOT_SPOTS_BY_USE_SIG_REF(filter, m_data0,  &
                    sig_tmp, N_fix)
                no_hs= N_fix == 0
                IF (N_fix>0) THEN
                    CALL PRINTF_LOG('Number of hotspots:', N_fix)
                ENDIF
            ENDIF
            CALL BROADCAST(no_hs, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
ENDMODULE

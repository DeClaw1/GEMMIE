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
    USE RESPONSES_MODULE
    USE STABILIZERS_MODULE
    USE RESPONSES_IO
    USE MODEL_DATA_MODULE
    USE IO_UTILITIES
    USE OPTIMIZATION_MODULE

    IMPLICIT NONE

    PRIVATE



    TYPE INVERSE_PROBLEM
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE (MODEL_DOMAIN_TYPE) :: m_data
        REAL(DP) :: V_domain=R_ZERO

        TYPE (FORWARD_PROBLEM) :: fwd_problem
        TYPE (STATION_TYPE), ALLOCATABLE :: stations(:)
        INTEGER, ALLOCATABLE :: Base_stations(:) 
        INTEGER, ALLOCATABLE :: Base_stations_proc(:) 
        REAL(DP) :: resp_misfit2
        REAL(DP) :: max_wdiff
        INTEGER  :: Nrf=R_ONE

        TYPE (FIELDS_TREE)  :: adjoint_fields
        REAL(DP), ALLOCATABLE :: grad(:)
        REAL(DP), ALLOCATABLE :: D_E(:,:,:)
        REAL(DP), ALLOCATABLE :: DD_E(:,:,:)

        REAL(DP) :: lambda=R_ZERO
        REAL(DP) :: stab_val=R_ZERO
        REAL(DP)  :: stab_params(2, STAB_M_DIFF_NORM:STAB_MIN_GRAD_SUPPORT)=R_ZERO
        REAL(DP), ALLOCATABLE :: stab_grad(:)
        REAL(DP), ALLOCATABLE :: m0(:)

        REAL(DP) :: t_func
        LOGICAL :: use_computed_grad=.FALSE.
        LOGICAL :: store_grad=.FALSE.
        INTEGER :: w_by_grad=-1
        REAL(DP), ALLOCATABLE :: grad_per_cell(:,:,:)
        INTEGER :: K_func=0
        INTEGER :: K_grad=0
    ENDTYPE

    CHARACTER(len=*), PARAMETER :: LBFGS_LOG_FILE="LBFGS.log"
    CHARACTER(len=*), PARAMETER :: DM_LBFGS_LOG_FILE="DM_LBFGS.log"
    CHARACTER(len=*), PARAMETER :: DESC_GRAD_LOG_FILE="DESC_GRAD.log"
    CHARACTER(len=*), PARAMETER :: BB_GRAD_LOG_FILE="BB_GRAD.log"
    CHARACTER(len=*), PARAMETER :: CG_GRAD_LOG_FILE="CG_GRAD.log"
    CHARACTER(len=*), PARAMETER :: STATIONS_IND_FILE="Stations_in_use.lst"

    REAL(DP), PARAMETER :: STAB_MIN_GRAD_SUPPORT_SCALE=100.0_DP

    INTEGER, PARAMETER ::LBFGS_FWD_RUN =1
    INTEGER, PARAMETER ::LBFGS_NEW_X =2
    INTEGER, PARAMETER ::LBFGS_ERROR =3
    INTEGER, PARAMETER ::LBFGS_CONVERGED =4
    INTEGER, PARAMETER ::LBFGS_STOP =5


    INTEGER, PARAMETER :: COMPUTE_FG=1
    INTEGER, PARAMETER :: COMPUTE_TF=COMPUTE_FG+1
    INTEGER, PARAMETER :: COMPUTE_GRAD=COMPUTE_TF+1
    INTEGER, PARAMETER :: STOP_CALCULATION=COMPUTE_GRAD+1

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
CONTAINS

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
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED OPTIMIZATION SOLVER: "&
                        &//run_data_in%inv_input%solver_type)
                    CALL FINALIZE_GEMMIE()
                    STOP 27
            ENDSELECT
        ENDIF
            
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

    SUBROUTINE LOAD_INVERSION_DATA(run_data_in, mpi, inv_problem)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_in
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Nrf, Nst
        INTEGER, ALLOCATABLE :: all_st_ind(:)

        inv_problem%fwd_problem%run_data=run_data_in
        inv_problem%fwd_problem%run_data%STORE_TO_DISK=.FALSE.
        inv_problem%fwd_problem%mpi=mpi
        inv_problem%lambda=run_data_in%inv_input%lambda
        inv_problem%store_grad=run_data_in%inv_input%store_grad

        inv_problem%w_by_grad=run_data_in%inv_input%w_by_grad
        IF (inv_problem%store_grad) THEN
            CALL LOGGER("Gradients will be stored to disk")
        ENDIF

        CALL RESHAPE_ANOMALY_BY_MPI(inv_problem%fwd_problem%run_data, mpi)


        CALL LOAD_ALL_STATIONS(inv_problem%fwd_problem%run_data, mpi, inv_problem%Stations,&
            inv_problem%Base_stations, Nrf, all_st_ind)

        CALL SET_STATION_INDECIES(inv_problem, all_st_ind, Nst )
        CALL SAVE_STATIONS_LST(inv_problem, all_st_ind)

        IF (run_data_in%inv_input%Normalize_by_Nrf) THEN 
            CALL SCALE_WEIGHTS(inv_problem%stations, R_ONE/Nrf)
            inv_problem%Nrf=Nrf
            CALL PRINTF_LOG("Weights in responses' misfit are normalized by the number of responses:", Nrf)
            CALL LOGGER("In typical (ideal) case that means that acceptable final mistfit should be less than 1")
        ENDIF

        IF (run_data_in%inv_input%store_fields) THEN 
            CALL LOGGER("Modelled fields at stations will be stored for EVERY response in h5 files!")
            CALL LOGGER("Stored fields are NOT distorted but ROTATED by corresponding angle at station")
        ENDIF
        CALL SET_BASE_STATIONS_PROC(inv_problem)
        CALL  SET_OP_BY_FREQS(inv_problem%fwd_problem%run_data)       

        IF (ALLOCATED(inv_problem%stations)) THEN
            CALL PREPARE_MODELLED_RESPONSES(inv_problem%fwd_problem%run_data, &
                inv_problem%Base_stations,  inv_problem%stations)
        ENDIF
        IF (run_data_in%inv_input%use_DM) THEN 
            ALLOCATE(inv_problem%D_E(2,2, Nst))
            ALLOCATE(inv_problem%DD_E(2,2, Nst))
            inv_problem%D_E=R_ZERO
            inv_problem%DD_E=R_ZERO
            CALL COLLECT_DISTORTION_MATRICIES(inv_problem)
            CALL LOGGER("Distortion matrix approach will be used!")
        ENDIF
        CALL INITIALAIZE_M(inv_problem)
        CALL FINALIZE_INV_DOMAIN_SETUP(inv_problem)
    ENDSUBROUTINE

    SUBROUTINE SCALE_WEIGHTS(Stations, Q)
        TYPE(STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
        REAL(DP), INTENT(IN) :: Q
        INTEGER :: Ist, Irp
        IF (.NOT. ALLOCATED(Stations)) RETURN
        DO Ist=1, SIZE(Stations)
            IF (ALLOCATED(Stations(Ist)%obs_data)) THEN
                DO Irp=1, SIZE(Stations(Ist)%obs_data)
                    Stations(Ist)%obs_data(Irp)%W=Q*Stations(Ist)%obs_data(Irp)%W
                ENDDO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SET_STATION_INDECIES(inv_problem, all_st_ind, Nst )
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER, ALLOCATABLE,  INTENT(IN) :: all_st_ind(:)
        INTEGER, INTENT(OUT) :: Nst
        INTEGER, ALLOCATABLE :: all_st(:) 
        INTEGER :: N, I, Ist
        N=1
        IF (inv_problem%mpi%master) THEN
            N=SIZE(all_st_ind)
            CALL BROADCAST(N, inv_problem%mpi)
            ALLOCATE(all_st(N))
            all_st=all_st_ind
            CALL BROADCAST(all_st, inv_problem%mpi)
        ELSE
            CALL BROADCAST(N, inv_problem%mpi)
            ALLOCATE(all_st(N))
            CALL BROADCAST(all_st, inv_problem%mpi)
        ENDIF
        Nst=N
        IF (ALLOCATED(inv_problem%stations)) THEN
            DO Ist=1, SIZE(inv_problem%stations)
                ALL_ST_LOOP: DO I=1, N
                    IF (inv_problem%stations(Ist)%N==all_st(I))  THEN
                        inv_problem%stations(Ist)%Nst=I
                        EXIT ALL_ST_LOOP
                    ENDIF
                ENDDO ALL_ST_LOOP

            ENDDO
        ENDIF
    ENDSUBROUTINE

    FUNCTION SMALL_MISFIT_WRP(f, func_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: f
        CLASS(*), POINTER, INTENT(IN) :: func_data
        LOGICAL :: RES
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
            RES=SMALL_MISFIT(func_data)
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

                CALL LBFGS_METHOD(lbfgs_prms, func_ptr, grad_ptr, &
                    chk_ptr, p_inv_problem,  x)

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

                CALL LBFGS_METHOD(lbfgs_prms, func_ptr, grad_ptr, &
                    chk_ptr, p_inv_problem,  x)

                cmd=STOP_CALCULATION
                CALL BROADCAST(cmd, mpi)
            ELSE
                CALL SOLVE_OPTIMIZATION_PROBLEM_WORKERS_DM_ONLY(inv_problem)
            ENDIF

            CALL STORE_ALL_STATIONS(inv_problem%stations, mpi, &
                inv_problem%fwd_problem%run_data%inv_input%final_responses//"DM")
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DISTORTION_MATRIX_TO_U_VEC(D_E, d_lms, u)
        REAL(DP), INTENT(IN) :: D_E(2,2)
        REAL(DP), INTENT(IN) :: d_lms
        REAL(DP), INTENT(OUT) :: u(4)
        INTEGER :: I, J, l 
        
        IF (d_lms>0) THEN
            l=1
            DO I=1,2
                DO J=1,2
                    u(l)=LR_TRANSFORM_FWD(D_E(J, I)-IDENT2(J,I), d_lms, -d_lms)
                    l=l+1
                ENDDO
            ENDDO
        ELSE
            u=RESHAPE(D_E-IDENT2,[4])
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE U_VEC_TO_DISTORTION_MATRIX(u, d_lms, D_E)
        REAL(DP), INTENT(IN) :: u(4)
        REAL(DP), INTENT(IN) :: d_lms
        REAL(DP), INTENT(OUT) :: D_E(2,2)
        INTEGER :: I, J, l 
        
        IF (d_lms>0) THEN
            l=1
            DO I=1,2
                DO J=1,2
                    D_E(J, I)=IDENT2(J, I)+LR_TRANSFORM_INV(u(l), d_lms, -d_lms)
                    l=l+1
                ENDDO
            ENDDO
        ELSE
           D_E=RESHAPE(u, [2,2])+IDENT2
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE CORRECT_DISTORTION_MATRIX_DERIVATIVE(D_E, d_lms, DD_E)
        REAL(DP), INTENT(IN) :: D_E(2,2)
        REAL(DP), INTENT(IN) :: d_lms
        REAL(DP), INTENT(OUT) :: DD_E(2,2)
        INTEGER :: I, J 
        
        IF (d_lms>0) THEN
            DO I=1,2
                DO J=1,2
                    DD_E(J, I)=DD_E(J, I) &
                        *LR_TRANSFORM_INV_DER_X(D_E(J,I), d_lms, -d_lms)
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
        REAL(DP), INTENT(OUT) :: res(SIZE(x))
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
        REAL(DP), INTENT(OUT) :: grad(SIZE(x))
        SELECTTYPE(func_data)
            TYPE IS (INVERSE_PROBLEM)
                CALL CALCULATE_GRADIENT_MASTER(func_data, grad)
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


    SUBROUTINE SAVE_RESPONSES(Stations, K, mpi, fname)
        TYPE (STATION_TYPE), ALLOCATABLE, INTENT(IN) :: Stations(:)
        INTEGER, INTENT(IN) :: K
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        CHARACTER(len=5) :: num
        INTEGER :: N
        WRITE(num, '(I0.5)') K
        N=LEN_TRIM(fname)
        fname2=fname(1:N-3)//"_"//num//".h5"
        CALL STORE_ALL_STATIONS(Stations, mpi, fname2)
    ENDSUBROUTINE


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


    SUBROUTINE SAVE_LBFGS_STATE(state, fname)
        TYPE (LBFGS_STATE), INTENT(IN ) :: state
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        IF (fname=='') RETURN
        CALL CREATE_EMPTY_FILE(fname)
        CALL OPEN_FILE_RW(fname, file_id)
        CALL WRITE_ARRAY(state%x, 'x', file_id)
        CALL ADD_ATTRIBUTE(file_id, 'task',  state%task)
        CALL ADD_ATTRIBUTE(file_id, 'csave',  state%csave)
        CALL WRITE_ARRAY(state%lsave, 'lsave', file_id)
        CALL WRITE_ARRAY(state%isave, 'isave', file_id)
        CALL WRITE_ARRAY(state%dsave, 'dsave', file_id)
        CALL WRITE_ARRAY(state%iwa, 'iwa', file_id)
        CALL WRITE_ARRAY(state%wa, 'wa', file_id)
        CALL WRITE_ARRAY(state%g,'g', file_id)
        CALL ADD_ATTRIBUTE(file_id, 'f',  state%f)
        CALL ADD_ATTRIBUTE(file_id, 'L',  state%L)
        CALL ADD_ATTRIBUTE(file_id, 'L_mem',  state%L_mem)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE LOAD_LBFGS_STATE(fname, state)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (LBFGS_STATE), INTENT(INOUT) :: state
        INTEGER(HID_T) :: file_id
        INTEGER :: N
        CALL OPEN_FILE_RD(fname, file_id)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'f',  state%f)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L',  state%L)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L_mem',  state%L_mem)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'task',  state%task)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'csave',  state%csave)
        
        CALL READ_ARRAY  (file_id, 'lsave', state%lsave)
        CALL READ_ARRAY (file_id, 'isave', state%isave)
        CALL READ_ARRAY (file_id, 'dsave', state%dsave)

        ALLOCATE(state%x(state%L))
        CALL READ_ARRAY  (file_id, 'x', state%x)
        ALLOCATE(state%g(state%L))
        CALL READ_ARRAY  (file_id, 'g', state%g)

        ALLOCATE ( state%iwa(3*state%L) )
        CALL READ_ARRAY  (file_id, 'iwa', state%iwa)

        N=2*state%L_mem*state%L + 5*state%L + 11*state%L_mem**2 + 8*state%L_mem
        ALLOCATE ( state%wa(N) )
        CALL READ_ARRAY  (file_id, 'wa', state%wa)

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_TARGET_FUNCTION(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                res_fields=>inv_problem%fwd_problem%res_fields)
            CALL SOLVE_PROBLEM_FOR_ALL_SOURCES(inv_problem%fwd_problem, &
                run_data%inv_input%store_kernels)
            
            CALL CP_SOLUTION_TO_GUESS(res_fields%fields)

        END ASSOCIATE

        CALL CALCULATE_MISFIT(inv_problem)

        CALL CALCULATE_STABILIZER(inv_problem)

        inv_problem%t_func=inv_problem%resp_misfit2&
            +inv_problem%lambda*inv_problem%stab_val
        CALL PRINTF_LOG("Parts of target func: ", [inv_problem%resp_misfit2, &
            inv_problem%lambda*inv_problem%stab_val])
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_STABILIZER(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        ASSOCIATE(SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind, &
                mpi=>inv_problem%fwd_problem%mpi, m_data=>inv_problem%m_data, &
                stab=>inv_problem%stab_val, stab_grad=>inv_problem%stab_grad)
            IF (mpi%pr_grp_index==1) THEN
                SELECTCASE (SK)
                    CASE(STAB_M_DIFF_NORM)
                        CALL CALCULATE_STAB_M_NORM2(m_data, mpi,inv_problem%m0,&
                            stab , stab_grad )
                    CASE(STAB_GRAD_NORM)
                        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
                            CALL CALCULATE_STAB_GRAD_NORM2(m_data,mpi,&
                                inv_problem%fwd_problem%run_data%SPH_Anomaly,&
                                stab, stab_grad)
                        ELSE
                            CALL CALCULATE_STAB_GRAD_NORM2(inv_problem%m_data,mpi,&
                                inv_problem%fwd_problem%run_data%CART_Anomaly,&
                                stab, stab_grad)
                        ENDIF
                    CASE(STAB_GRAD_NORM_BKG)
                            CALL CALCULATE_GRAD_NORM2_CART_USE_BKG(inv_problem%m_data, &
                                inv_problem%fwd_problem%run_data%CART_Anomaly,&
                                mpi,  stab, stab_grad)
                    CASE(STAB_MIN_GRAD_SUPPORT)
                        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
                        ELSE
                            CALL  CALCULATE_STAB_MIN_GRAD_SUPPORT(inv_problem%m_data,mpi,&
                                inv_problem%fwd_problem%run_data%CART_Anomaly, &
                                inv_problem%stab_params(1, SK), &
                                stab, stab_grad)
                        ENDIF
                    CASE(STAB_MIN_GRAD_SUPPORT_BKG)
                        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
                        ELSE
                            CALL CALCULATE_MIN_GRAD_SUPPORT_CART_USE_BKG(inv_problem%m_data,&
                                inv_problem%fwd_problem%run_data%CART_Anomaly, &
                                inv_problem%stab_params(1, SK), mpi, &
                                stab, stab_grad)
                        ENDIF
                    CASE DEFAULT
                        CALL PRINTF_ERR("UNSUPPORTED GRADIENT TYPE: ", SK)
                        STOP 26 
                ENDSELECT 
                IF (mpi%master) THEN
                    stab=stab*inv_problem%stab_params(2, SK)
                    stab_grad=stab_grad*inv_problem%stab_params(2, SK)
                ENDIF
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE TEST_GRADIENT(run_data, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INVERSE_PROBLEM) :: inv_problem
        INTEGER ::  Nf, I, K
        INTEGER :: Js, Jr
        REAL(DP) :: step, m1, m2

        CALL LOGGER (" TEST GRADIENT !!!!")
        CALL LOAD_INVERSION_DATA(run_data, mpi, inv_problem)
        CALL CALCULATE_TARGET_FUNCTION(inv_problem)

        CALL STORE_ALL_STATIONS(inv_problem%stations, mpi, &
            inv_problem%fwd_problem%run_data%inv_input%final_responses)
        

        m1=inv_problem%resp_misfit2
        CALL CALCULATE_GRADIENT(inv_problem)


        step=1.e-6_DP
        IF (mpi%master) THEN
            inv_problem%m_data%m(19)=inv_problem%m_data%m(19)+step
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)

        CALL CALCULATE_TARGET_FUNCTION(inv_problem)
        m2=inv_problem%resp_misfit2

        IF (mpi%master) THEN

            PRINT*, "m1=", m1
            PRINT*, "m2=", m2
            PRINT*, (m2-m1)/step
            PRINT*, inv_problem%grad(19)
            PRINT*, (m2-m1)/step/inv_problem%grad(19)
        ENDIF


        IF (mpi%master) THEN
            inv_problem%m_data%m(19)=inv_problem%m_data%m(19)-step
            inv_problem%m_data%m(122)=inv_problem%m_data%m(122)+step
        ENDIF

        CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
        CALL CALCULATE_TARGET_FUNCTION(inv_problem)
        m2=inv_problem%resp_misfit2
        IF (mpi%master) THEN
            PRINT*, "m1=", m1
            PRINT*, "m2=", m2
            PRINT*, (m2-m1)/step
            PRINT*, inv_problem%grad(122)
            PRINT*, (m2-m1)/step/inv_problem%grad(122)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_BASE_STATIONS_PROC(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist, Ib
        IF (.NOT. ALLOCATED(inv_problem%Base_stations)) RETURN
        ALLOCATE(inv_problem%Base_stations_proc(SIZE(inv_problem%Base_stations)))
        ASSOCIATE(Stations=>inv_problem%Stations, &
                Base_Stations=>inv_problem%Base_stations, &
                Base_Stations_proc=>inv_problem%Base_stations_proc,&
                mpi=>inv_problem%fwd_problem%mpi)
            inv_problem%Base_stations_proc=0
            IF (ALLOCATED(inv_problem%Stations)) THEN
                DO Ib=1, SIZE(Base_Stations)
                    DO Ist=1, SIZE(Stations)
                        IF (Stations(Ist)%N==Base_Stations(Ib)) THEN
                            Base_Stations_proc(Ib)=mpi%me
                        ENDIF
                    ENDDO
                ENDDO
            ENDIF
            CALL GET_SUM(Base_Stations_proc, mpi)
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CP_SOLUTION_TO_GUESS(fields)
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields(:)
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

    SUBROUTINE CALCULATE_MISFIT(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist,  Irp
        CALL CALCULATE_ALL_INSITE_RESPONSES(inv_problem)
        CALL CALCULATE_ALL_INTERSITE_RESPONSES(inv_problem)

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Stations=>inv_problem%stations, &
                mfit=>inv_problem%resp_misfit2, &
                WD_max=>inv_problem%max_wdiff)
            mfit=R_ZERO
            WD_max=R_ZERO
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%stations)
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
        IF (ALLOCATED(inv_problem%stations)) THEN 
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
                                    res_fields%fields, Irp, Stations(Ist), add_prm)
                            ENDIF
                        ENDDO
                    ENDIF
                ENDDO
            END ASSOCIATE
        ENDIF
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
        IF (ALLOCATED(inv_problem%stations)) THEN 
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
                                    res_fields%fields, F_b, Irp, Stations(Ist))
                            ENDIF
                        ENDDO
                    ENDIF
                ENDDO
            END ASSOCIATE
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ALL_INTERSITE_RESPONSES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ibase, I_src
        COMPLEX(DP) :: F_b(6, SIZE(inv_problem%fwd_problem%run_data%Sources))
        COMPLEX(DP) :: E(3), H(3)
        INTEGER :: I_st

        IF (.NOT. ALLOCATED(inv_problem%Base_stations)) RETURN
        ASSOCIATE(mpi=>inv_problem%fwd_problem%mpi, &
                fields=>inv_problem%fwd_problem%res_fields%fields, &
                Base_stations=>inv_problem%Base_stations, &
                Base_stations_proc=>inv_problem%Base_stations_proc, &
                Stations=>inv_problem%stations )
            DO Ibase=1, SIZE(Base_stations)
                IF (Base_stations_proc(Ibase)==mpi%me) THEN
                    I_st=GET_STATION_LOC_INDEX(Stations, Base_stations(Ibase))
                    DO I_src=1, SIZE(F_b,2)
                        CALL EXTRACT_TOTAL_FIELDS_AT_STATION(&
                            inv_problem%Stations(I_st),&
                            I_src, fields, E, H)
                        F_b(1:3, I_src)=E
                        F_b(4:6, I_src)=H
                    ENDDO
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


    SUBROUTINE CALCULATE_INSITE_RESPONSE_AT_STATION(fields, Irp, Station, add_prm)
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        INTEGER, INTENT(IN) :: Irp
        TYPE (STATION_TYPE), INTENT(INOUT) :: Station
        REAL(DP), INTENT(IN) :: add_prm
        COMPLEX(DP) :: E_t(3, SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: H_t(3, SIZE(Station%modelled_data(Irp)%I_src))
        INTEGER :: Ns, I
        ASSOCIATE(RESP=>Station%modelled_data(Irp))
            Ns=SIZE(RESP%I_src)
            DO I=1, Ns
                CALL EXTRACT_TOTAL_FIELDS_AT_STATION(Station, RESP%I_src(I),&
                    fields, E_t(:,I), H_t(:,I))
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


    SUBROUTINE CALCULATE_INTERSITE_RESPONSE_AT_STATION(fields, F_b, Irp,  Station)
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields(:)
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
                CALL EXTRACT_TOTAL_FIELDS_AT_STATION(Station, RESP%I_src(I),&
                    fields, E_t(:,I), H_t(:,I))
                E_b(:,I)=F_b(1:3, RESP%I_src(I))
                H_b(:,I)=F_b(4:6, RESP%I_src(I))
            ENDDO
            CALL ROTATE_FIELDS(RESP, ROT_FWD, E_t)
            CALL ROTATE_FIELDS(RESP, ROT_FWD, H_t)

            CALL APPLY_DISTORTION_MATRIX_E(Station, FOR_RESPONSES, E_t)

            CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E_t, H_t, E_b, H_b, RESP)
        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE EXTRACT_TOTAL_FIELDS_AT_STATION(Station, I_src, fields, E, H)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        INTEGER, INTENT(IN) :: I_src
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        COMPLEX(DP), INTENT(INOUT) :: E(E_X:E_Z), H(H_X:H_Z)

        IF (ALLOCATED(Station%interp_coeffs)) THEN
            CALL EXTRACT_TOTAL_FIELDS_AT_STATION_INTERP(Station, I_src, fields, E, H)
            RETURN
        ENDIF

        ASSOCIATE(&
                Iz=>Station%grid_coords(1), &
                Ix=>Station%grid_coords(2), &
                Iy=>Station%grid_coords(3))
            IF (fields(I_src)%SPHERICAL) THEN
                E=fields(I_src)%E_a(:,Iz, Ix, Iy)+&
                    fields(I_src)%E_n(:,Iz, Ix, Iy)
                H=fields(I_src)%H_a(:,Iz, Ix, Iy)+&
                    fields(I_src)%H_n(:,Iz, Ix, Iy)
            ELSE
                E=fields(I_src)%E_a(Iz, :, Ix, Iy)+&
                    fields(I_src)%E_n(Iz, :,  Ix, Iy)
                H=fields(I_src)%H_a(Iz, :, Ix, Iy)+&
                    fields(I_src)%H_n(Iz, :, Ix, Iy)
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE EXTRACT_TOTAL_FIELDS_AT_STATION_INTERP(Station, I_src, fields, E, H)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        INTEGER, INTENT(IN) :: I_src
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        COMPLEX(DP), INTENT(INOUT) :: E(E_X:E_Z), H(H_X:H_Z)
        COMPLEX(DP) :: TMP(SIZE(Station%interp_coeffs))
        INTEGER :: K1, K2, Ic
        ASSOCIATE(&
                Id=>Station%grid_coords(1), &
                Ix=>Station%grid_coords(2), &
                Iy=>Station%grid_coords(3), &
                C=>Station%interp_coeffs)
            K1=(Id-1)*SIZE(Station%interp_coeffs)+1
            K2=(Id)*SIZE(Station%interp_coeffs)
            IF (fields(I_src)%SPHERICAL) THEN
                PRINT*, "NOT IMPLEMENTED", __FILE__, __LINE__
                STOP 23
            ELSE
                DO Ic=E_X, E_Z
                    TMP=fields(I_src)%E_a(K1:K2, Ic, Ix, Iy)+&
                        fields(I_src)%E_n(K1:K2, Ic,  Ix, Iy)
                    E(Ic)=SUM(C*TMP)
                ENDDO
                DO Ic=H_X, H_Z
                    TMP=fields(I_src)%H_a(K1:K2, Ic, Ix, Iy)+&
                        fields(I_src)%H_n(K1:K2, Ic,  Ix, Iy)
                    H(Ic)=SUM(C*TMP)
                ENDDO
            ENDIF
        END ASSOCIATE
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

            IF (ALLOCATED(inv_problem%stations)) THEN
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
                                inv_problem%fwd_problem%res_fields%fields, &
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


        ASSOCIATE(Iz=>Station%grid_coords(1),&
                Ix=>Station%grid_coords(2), &
                Iy=>Station%grid_coords(3))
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

    SUBROUTINE ADD_SRC_TO_FIELDS_INTERP(Station, E, H,  adjoint_fields)
        TYPE (STATION_TYPE), INTENT(IN) :: Station
        COMPLEX(DP), INTENT(IN) :: E(E_X:,:), H(H_X:,:)
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: adjoint_fields(:)
        INTEGER :: I
        INTEGER :: K1, K2, Iz, Js
        ASSOCIATE(&
                Id=>Station%grid_coords(1), &
                Ix=>Station%grid_coords(2), &
                Iy=>Station%grid_coords(3), &
                C=>Station%interp_coeffs)
            K1=(Id-1)*SIZE(Station%interp_coeffs)+1
            K2=(Id)*SIZE(Station%interp_coeffs)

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
   
    SUBROUTINE CALCULATE_ADJOINT_SOURCES_VALUES(Station, Irp, fields, E, H, E_b, H_b)
        TYPE(STATION_TYPE), INTENT(INOUT) :: Station
        INTEGER, INTENT(IN) :: Irp
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        COMPLEX(DP), INTENT(INOUT) :: E(E_X:,:)
        COMPLEX(DP), INTENT(INOUT) :: H(H_X:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_b(E_X:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: H_b(H_X:,:,:)

        COMPLEX(DP) :: E_loc(E_X:E_Z,  SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: Eb_loc(E_X:E_Z, SIZE(Station%modelled_data(Irp)%I_src))

        COMPLEX(DP) :: H_loc(H_X:H_Z,  SIZE(Station%modelled_data(Irp)%I_src))
        COMPLEX(DP) :: Hb_loc(H_X:H_Z, SIZE(Station%modelled_data(Irp)%I_src))

        COMPLEX(DP) :: E_t(E_X:E_Z, 1), H_t(H_X:H_Z, 1) 
        INTEGER :: Ip, I, J, I_src


        CALL CALC_DERIVS_WRT_NOT_DISTORTED_FIELDS(&
           Station%obs_data(Irp), Station%modelled_data(Irp), &
            E_loc, H_loc, Eb_loc, Hb_loc )

        IF (ALLOCATED(Station%D_E)) THEN
            DO Ip=1, SIZE(Station%modelled_data(Irp)%I_src)

                I_src=Station%modelled_data(Irp)%I_src(Ip)
                CALL EXTRACT_TOTAL_FIELDS_AT_STATION(Station, I_src, &
                    fields, E_t(:,1), H_t(:,1))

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

        REAL(DP)  :: X(2,2), Y(2,2)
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

        Ns=SIZE(fwd_problem%run_data%Sources)
        IF (.NOT. ALLOCATED(adjoint_fields)) THEN
            ALLOCATE(adjoint_fields(Ns))
            adjoint_fields(:)%SPHERICAL=fwd_problem%run_data%solver%SPHERICAL
        ENDIF
        fwd_problem%run_data%Adjoint_problem=.TRUE.
        SRC_HASH_PREV=0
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
            CALL CP_SOLUTION_TO_GUESS(adjoint_fields)
            fwd_problem%run_data%Adjoint_problem=.FALSE.


        END ASSOCIATE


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
     
    SUBROUTINE UPDATE_SIGA_BY_NODE_0(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m*inv_problem%m_data%m_weights
        ENDIF

        CALL BROADCAST(inv_problem%m_data%m, inv_problem%mpi)
        CALL Sigma_By_M(inv_problem%m_data, &
            inv_problem%fwd_problem%run_data%siga)
        CALL GET_MIN(inv_problem%m_data%sigma_min_max(1), &
            inv_problem%mpi%comm)
        CALL GET_MAX(inv_problem%m_data%sigma_min_max(2), &
            inv_problem%mpi%comm)
    ENDSUBROUTINE


    SUBROUTINE UPDATE_DISTORTION_MATRICIES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            CALL BROADCAST(inv_problem%D_E, inv_problem%mpi)
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%Stations(Ist)%D_E= &
                        inv_problem%D_E(:,:, inv_problem%Stations(Ist)%Nst)
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE COLLECT_DISTORTION_MATRICIES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            inv_problem%D_E=R_ZERO
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%D_E(:,:, inv_problem%Stations(Ist)%Nst)=&
                        inv_problem%Stations(Ist)%D_E
                ENDDO
            ENDIF
            CALL GET_SUM_AT_MASTER(inv_problem%D_E, inv_problem%fwd_problem%mpi)
        ENDIF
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
            CALL GET_SUM_AT_MASTER(inv_problem%DD_E, inv_problem%mpi)
        ENDIF
    ENDSUBROUTINE




    SUBROUTINE INITIALAIZE_M(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        INTEGER :: loc_size(3)
        ASSOCIATE(siga=>inv_problem%fwd_problem%run_data%siga, &
                m_data=>inv_problem%m_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                run_data=>inv_problem%fwd_problem%run_data)

            loc_size=SHAPE(siga)
            ALLOCATE(m_data%mask(loc_size(1),loc_size(2), &
                LBOUND(siga,3):UBOUND(siga,3)))
            ALLOCATE(m_data%siga(loc_size(1),loc_size(2), &
                LBOUND(siga,3):UBOUND(siga,3)))
            ALLOCATE(m_data%cell_volume(loc_size(1),loc_size(2), &
                LBOUND(siga,3):UBOUND(siga,3)))
            m_data%sigma2m=run_data%inv_input%sigma2m
            m_data%min_m=inv_problem%fwd_problem%run_data%inv_input%min_sig
            m_data%max_m=inv_problem%fwd_problem%run_data%inv_input%max_sig

            CALL LOAD_MODEL_DATA(inv_problem%fwd_problem%run_data%inv_input%initial_model_file,&
                mpi, m_data,  inv_problem%D_E)

            IF (inv_problem%fwd_problem%run_data%inv_input%Stab_kind==STAB_M_DIFF_NORM) THEN
                ALLOCATE(inv_problem%m0(SIZE(m_data%m)))
                inv_problem%m0=m_data%m
            ENDIF
            CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
             
            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
            
            IF (m_data%sigma2m==M_AS_LOG_SIGMA) THEN
                m_data%min_m=GET_M_BY_SIGMA(m_data%min_m, m_data)
                m_data%max_m=GET_M_BY_SIGMA(m_data%max_m, m_data)
            ENDIF

        END ASSOCIATE
    ENDSUBROUTINE



    SUBROUTINE FINALIZE_INV_DOMAIN_SETUP(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        INTEGER ::  Iz, Ix, Iy, L
        REAL(DP) :: V0, hmin, w_cell, z0, V1
        ASSOCIATE(siga=>inv_problem%fwd_problem%run_data%siga, &
                m_data=>inv_problem%m_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                run_data=>inv_problem%fwd_problem%run_data)


            ALLOCATE(inv_problem%grad(m_data%L))
            ALLOCATE(inv_problem%stab_grad(m_data%L))

            inv_problem%grad=R_ZERO
            inv_problem%stab_grad=R_ZERO
            IF (.NOT.  run_data%solver%SPHERICAL) THEN
                DO Iz=1,run_data%CART_Anomaly%Nz
                    m_data%cell_volume(Iz,:,:)=run_data%CART_Anomaly%dx* &
                        run_data%CART_Anomaly%dy*run_data%CART_Anomaly%dz(Iz)
                ENDDO
                hmin=GEOM_AVERAGE([run_data%CART_Anomaly%dx, run_data%CART_Anomaly%dy, &
                    run_data%CART_Anomaly%dz])
            ENDIF
            IF (.NOT. ALLOCATED(m_data%cell_weights)) THEN
                CALL ALLOCATE_SAME_SHAPE(m_data%cell_volume, m_data%cell_weights)
                IF (run_data%inv_input%stab_w_by_depths/=R_ZERO) THEN
                    V1=R_ZERO
                    DO Iz=1,run_data%CART_Anomaly%Nz
                        z0=run_data%CART_Anomaly%dx**2+ &
                            run_data%CART_Anomaly%dy*2+ &
                            ((run_data%CART_Anomaly%z(Iz-1)+run_data%CART_Anomaly%z(Iz))/R_TWO)**2
                        z0=SQRT(z0)
                        z0=z0**(-run_data%inv_input%stab_w_by_depths)
                        m_data%cell_weights(Iz,:,:)=z0*m_data%cell_volume(Iz,:,:)
                    ENDDO
                    V0=SUM(m_data%cell_weights)
                    V1=SUM(m_data%cell_volume)
                    CALL GET_SUM(V0, mpi%comm)
                    CALL GET_SUM(V1, mpi%comm)
                    m_data%cell_weights=m_data%cell_weights/V0*V1
                ELSE
                    m_data%cell_weights=m_data%cell_volume
                ENDIF
            ELSE
                m_data%cell_weights=m_data%cell_volume*m_data%cell_weights
            ENDIF
            V0=SUM(m_data%cell_weights)
            IF (mpi%comm_size>1)CALL GET_SUM(V0, mpi%comm)
            ALLOCATE(m_data%m_volume(m_data%L))
            m_data%m_volume=R_ZERO
            DO Iy=LBOUND(siga,3), UBOUND(siga,3)
                DO Ix=1, SIZE(siga,2)
                    DO Iz=1, SIZE(siga,1)
                        L=m_data%mask(Iz, Ix, Iy)
                        IF (L>0) THEN
                            m_data%m_volume(L)=m_data%m_volume(L)&
                                +m_data%cell_weights(Iz, Ix, Iy)
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            IF (mpi%comm_size>1) CALL GET_ARRAY_SUM(m_data%m_volume, mpi%comm)
            m_data%m_volume=m_data%m_volume/V0


            inv_problem%V_domain=V0

            inv_problem%stab_params(2,:)=R_ONE

            inv_problem%stab_params(2, STAB_GRAD_NORM)=hmin*V0**(R_ONE/R_THREE)/V0
            inv_problem%stab_params(2, STAB_GRAD_NORM_BKG)=hmin*V0**(R_ONE/R_THREE)/V0
            IF (inv_problem%fwd_problem%run_data%inv_input%Stab_kind==STAB_MIN_GRAD_SUPPORT) THEN
                inv_problem%stab_params(1, STAB_MIN_GRAD_SUPPORT)=&
                    inv_problem%fwd_problem%run_data%inv_input%stab_params(1)**2
                inv_problem%stab_params(1, STAB_MIN_GRAD_SUPPORT)=&
                    inv_problem%stab_params(1, STAB_MIN_GRAD_SUPPORT)/hmin**2

                inv_problem%stab_params(2, STAB_MIN_GRAD_SUPPORT)=STAB_MIN_GRAD_SUPPORT_SCALE/V0
            ENDIF
            IF (inv_problem%w_by_grad>0) THEN
                CALL ALLOCATE_SAME_SHAPE(m_data%cell_weights, inv_problem%grad_per_cell)
            ENDIF
            IF (.NOT.  run_data%solver%SPHERICAL) THEN
                IF ( run_data%inv_input%w_by_depths>R_ZERO ) THEN
                    IF (m_data%sigma2m==M_AS_LOG_SIGMA .AND. ALLOCATED(m_data%m_weights)) THEN
                        m_data%u_bnd=m_data%u_bnd*m_data%m_weights
                        m_data%l_bnd=m_data%l_bnd*m_data%m_weights
                    ENDIF
                    CALL RESCALE_M_BY_DEPTHS(run_data%CART_Anomaly, R_ONE/run_data%inv_input%w_by_depths, inv_problem%m_data)
                    CALL GET_SUM_AT_MASTER(inv_problem%m_data%m_weights, mpi)
                    IF (mpi%master) m_data%m_weights=m_data%m_weights/MAXVAL(m_data%m_weights)
                    CALL BROADCAST(inv_problem%m_data%m_weights, inv_problem%mpi)
                    m_data%m=m_data%m/m_data%m_weights

                    IF (m_data%sigma2m==M_AS_LOG_SIGMA ) THEN
                        m_data%u_bnd=m_data%u_bnd/m_data%m_weights
                        m_data%l_bnd=m_data%l_bnd/m_data%m_weights
                    ENDIF

                    CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
                ENDIF
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE
    



    FUNCTION GEOM_AVERAGE(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(:)
        REAL(DP) :: RES
        RES= SUM(LOG(A))/SIZE(A)
        RES=EXP(RES)
    ENDFUNCTION


    SUBROUTINE PRINT_STEP_INFO(K, inv_problem)
        INTEGER, INTENT(IN) :: K
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        REAL(DP) :: mmsig(2)

        mmsig(1)=EXP(MINVAL(inv_problem%m_data%m))*inv_problem%m_data%sigma0
        mmsig(2)=EXP(MAXVAL(inv_problem%m_data%m))*inv_problem%m_data%sigma0
     
        CALL PRINT_FORMATTED_INFO_LINE(K, "Responses' misfit", SQRT(inv_problem%resp_misfit2))
        CALL PRINT_FORMATTED_INFO_LINE(K, "Responses' max misfit", inv_problem%max_wdiff)
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Misfit gradient max',  MAXVAL(ABS(inv_problem%grad)))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Misfit gradient L2 norm', &
            SQRT(DOT_PRODUCT(inv_problem%grad, inv_problem%grad)))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer value',  inv_problem%stab_val)
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer gradient max', MAXVAL(ABS(inv_problem%stab_grad)))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer gradient L2 norm', &
            SQRT(DOT_PRODUCT(inv_problem%stab_grad, inv_problem%stab_grad)))

!            CALL PRINT_FORMATTED_INFO_LINE(K, 'Min sigma', mmsig(1))
!            CALL PRINT_FORMATTED_INFO_LINE(K, 'Max sigma', mmsig(2))
    ENDSUBROUTINE

    SUBROUTINE PRINT_MINMAX_SIGMA(K, inv_problem)
        INTEGER, INTENT(IN) :: K
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem

        CALL PRINT_FORMATTED_INFO_LINE(K, 'Min sigma', &
           inv_problem%m_data%sigma_min_max(1))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Max sigma', &
           inv_problem%m_data%sigma_min_max(2))
    ENDSUBROUTINE

    SUBROUTINE PRINT_FORMATTED_INFO_LINE(K, label, val)
        INTEGER, INTENT(IN) :: K
        CHARACTER(len=*), INTENT(IN) :: label
        REAL(DP), INTENT(IN) :: val
        CHARACTER(len=128) :: msg
        CHARACTER(len=*), PARAMETER :: INFO_FMT='(A, 1X, I4, 1X, A30, 1X, ES12.5E3)'
        CHARACTER(len=30) :: str
        str=TRIM(label)//':'
        WRITE(msg, INFO_FMT) 'FWD RUN:', K, str, val
        CALL LOGGER(msg)
    ENDSUBROUTINE

    SUBROUTINE SAVE_STATIONS_LST(inv_problem, all_st)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        INTEGER, INTENT(IN) :: all_st(:)
        INTEGER :: U
        CHARACTER(len=:), ALLOCATABLE :: fname
        IF (inv_problem%mpi%master) THEN
            ALLOCATE(CHARACTER(len=LEN(STATIONS_IND_FILE)):: fname)
            fname=STATIONS_IND_FILE
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR, fname)
            U=OPEN_FOR_WRITE(fname)
            WRITE(U, '(I8)') all_st
            CLOSE(U)
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE BND_CHECK(m_data, in_bnd, mfit, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(OUT) :: in_bnd
        REAL(DP), INTENT(OUT) :: mfit
        REAL(DP), INTENT(OUT) :: grad(:)
        INTEGER, PARAMETER :: PW=4
        INTEGER :: I
        REAL(DP) :: HM
        mfit=R_ZERO
        grad=R_ZERO
        in_bnd=.TRUE.
        HM=SQRT(HUGE(R_ONE))/m_data%L
        DO I=1, m_data%L
            IF (m_data%m(I)>m_data%max_m) THEN
                in_bnd=.FALSE.
                mfit=mfit+HM*(m_data%m(I)-m_data%max_m)**PW
                grad(I)=PW*HM*(m_data%m(I)-m_data%max_m)**(PW-1)
            ELSEIF (m_data%m(I)<m_data%min_m) THEN
                in_bnd=.FALSE.
                mfit=mfit+HM*(m_data%m(I)-m_data%min_m)**PW
                grad(I)=PW*HM*(m_data%m(I)-m_data%min_m)**(PW-1)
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
ENDMODULE

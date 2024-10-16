PROGRAM VALIDATE_GEMMIE_INPUT
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE CONTAINERS_MODULE
    USE SAVE_LOAD_DATA_ARRAYS_MODULE
#ifdef USE_HDF5_IO
    USE HDF5_IO_UTILITIES_MODULE, ONLY: INIT_WORK_WITH_HDF5, &
        FINALIZE_WORK_WITH_HDF5
#endif
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE NIE_UTILITIES
    USE INVERSE_SOLVER_IO_MODULE
    USE OPTIMIZATION_MODULE 
    USE STABILIZERS_MODULE
    USE MODEL_DATA_MODULE
    USE INFORMATION_MODULE
    USE CARTESIAN_OPERATORS_MODULE
    USE DISTRIBUTED_LBFGS_MODULE
    USE INVERSE_SOLVER_MODULE
    USE SECS_MODULE
    USE SECS_IO_MODULE
    USE RECEIVERS_UTILS_MODULE
    USE HESSIAN_APPROX_M
    IMPLICIT NONE


    TYPE (RUN_INPUT) :: run_data
    TYPE(NIE_RUN_DATA_TREE), POINTER :: NIE_runs(:)=>NULL()

    CHARACTER(len = 4096):: input_file
    CHARACTER(len=128) ::log_flag
    LOGICAL :: use_log, success, print_bkg
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: I, N
    CHARACTER(len=*), PARAMETER :: VAL_NAME="Validator for "

    use_log=.FALSE.
    print_bkg=.FALSE.
    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        PRINT*, "NO INPUT FILES"
        STOP 2
    ELSE
        CALL GET_COMMAND_ARGUMENT(N, log_flag)
        IF (TRIM(log_flag)=="-l" .OR. TRIM(log_flag)=="-L" ) THEN
            IF (N==1) THEN
                PRINT*, "Input file MUST have another name than "//TRIM(log_flag)
                STOP 3
            ELSE
                use_log=.TRUE.
                N=N-1
            ENDIF
        ENDIF
        CALL GET_COMMAND_ARGUMENT(N, log_flag)
        IF (TRIM(log_flag)=="--print_bkg" .OR. TRIM(log_flag)=="--print-bkg" ) THEN
            IF (N==1) THEN
                PRINT*, "Input file MUST have another name than "//TRIM(log_flag)
                STOP 3
            ELSE
                print_bkg=.TRUE.
                N=N-1
            ENDIF
        ENDIF
    ENDIF

    mpi%me=0
    mpi%comm_size=1


!    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
!    CALL INIT_MPI_STATE(mpi)

    CALL GET_COMMAND_ARGUMENT(1, input_file)
#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(VAL_NAME//GEMMIE_STARTED_MSG, use_log, mpi%me, fname="Validator_for_"//PROG_NAME//"_"//trim(input_file))
#else 
    CALL INITILIZE_LOGGER(VAL_NAME//GEMMIE_STARTED_MSG, use_log,fname="Validator_for_"//PROG_NAME//"_"//trim(input_file))
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

#ifdef USE_HDF5_IO
    CALL INIT_WORK_WITH_HDF5()
#endif

    DO I=1, N   
        IF (I==1) CALL LOGGER("############################################################ ")
        CALL GET_COMMAND_ARGUMENT(I, input_file)
        CALL LOGGER( trim(input_file)//" is used as input file")

        IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
        ALLOCATE(CHARACTER (len=LEN_TRIM(input_file))::run_data%input_file)
        run_data%input_file=TRIM(input_file)

        CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
        CALL LOAD_RUN_INPUT(run_data, mpi, success)
        IF ( .NOT. success ) THEN
            CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
            CALL FINALIZE_GEMMIE()
            STOP 1
        ENDIF
        CALL SHOW_GENERAL_INFO(run_data)

        CALL CHECK_SOURCES(run_data, mpi)
        
        CALL READ_ALL_NIE_RUN_INPUTS(run_data, mpi, NIE_runs)
        CALL VALIDATE_NESTED_IE(NIE_runs, mpi)

        IF (print_bkg) CALL PRINT_WORK_BKG(run_data)                                                                                                                                                    
        CALL CLEAN_RUN_DATA(run_data)
    ENDDO
    CALL LOGGER("As far as this version of "//VAL_NAME//PROG_NAME//" can see the input is OK!")
    CALL LOGGER("You can run "//PROG_NAME//" with this input")
    CALL LOGGER("Have a nice run!")
#ifdef USE_HDF5_IO
    CALL FINALIZE_WORK_WITH_HDF5()
#endif
    CALL FINALIZE_GEMMIE()

CONTAINS

    SUBROUTINE CHECK_SOURCES(run_data, mpi)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER ::  J
        TYPE(CURRENTS_CONTAINER) :: Currents
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        TYPE(INVERSE_PROBLEM) :: inv_problem
        INTEGER :: I, K
        REAL(DP), ALLOCATABLE :: sg(:), u_bnd(:), l_bnd(:)
        TYPE( LBFGS_DATA) :: lbfgs_prms
        LOGICAL :: no_hs

        IF (ALLOCATED(run_data%inv_input)) THEN
            CALL LOGGER("============== Checking input for inversion =================")
            inv_problem%mpi=mpi

            CALL LOAD_INVERSION_DATA(run_data, mpi, inv_problem)
            CALL CALCULATE_STABILIZER(inv_problem)
            CALL CHECK_OBS_LOCATIONS(inv_problem)
            IF (ALLOCATED(inv_problem%filter)) THEN
                CALL PRINTF_LOG('Filter C:', inv_problem%filter%c_th)
                CALL PRINTF_LOG('Filter Nxy:', inv_problem%filter%N_xy)
                CALL PRINTF_LOG('Filter Change dir:', inv_problem%filter%change_dir)
                CALL PRINTF_LOG('Filter Median:', inv_problem%filter%med_flt)
            ENDIF
            CALL CHECK_FOR_HOT_SPOTS(inv_problem, no_hs)
            IF ( .NOT. no_hs) THEN
                CALL LOGGER('There are hot spots in the initial model. Are you sure you want to use it?')
            ENDIF


            
            CALL PRINTF_LOG("Stabilizer value for initial model: ", inv_problem%stab_val)
            ASSOCIATE(mpi=>inv_problem%mpi, &
                    m_data=>inv_problem%m_data, &
                    L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                    inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                    f=>inv_problem%t_func,&
                    use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM)
                    IF (inv_params%use_sigma_bnd) THEN
                        ALLOCATE(u_bnd(SIZE(m_data%m)))
                        ALLOCATE(l_bnd(SIZE(m_data%m)))
                        IF (m_data%sigma2m==M_AS_LOG_SIGMA .AND. ALLOCATED(m_data%m_weights)) THEN
                            u_bnd=m_data%u_bnd*m_data%m_weights
                            l_bnd=m_data%l_bnd*m_data%m_weights
                        ELSE
                            u_bnd=m_data%u_bnd
                            l_bnd=m_data%l_bnd
                        ENDIF
                        K=0
                        ALLOCATE(sg(SIZE(m_data%m)))
                        IF  (inv_params%sigma2m/=M_AS_LOG_RT_SIGMA) THEN
                            DO I=1, SIZE(m_data%m)
                                sg(I)=M_TO_LOG_SIGMA(m_data,I)
                            ENDDO 
                        ELSE
                            DO I=1, SIZE(m_data%m)
                                CALL M_TO_SIGMA(m_data,I, sg(I))
                            ENDDO 
                        ENDIF
                        IF (ALLOCATED(m_data%u_bnd)) THEN 
                            DO I=1, SIZE(m_data%m)
                                IF (sg(I)>=u_bnd(I)) THEN
                                    CALL PRINTF_LOG("UBOUND ", [I*R_ONE, sg(I), u_bnd(I)])
                                    K=K+1
                                ENDIF
                            ENDDO
                        ENDIF
                        IF (ALLOCATED(m_data%l_bnd)) THEN 
                            DO I=1, SIZE(m_data%m)
                                IF (sg(I)<=l_bnd(I)) THEN
                                    CALL PRINTF_LOG("LBOUND ", [I*R_ONE, sg(I), l_bnd(I)])
                                    K=K+1
                                ENDIF
                            ENDDO
                        ENDIF
                    ENDIF
                    IF (K>0)    CALL PRINTF_LOG('Number of values at boundaries: ', K)
                    CALL PRINT_M_PARAMETRIZATION(inv_params%sigma2m, 'solver')
                    IF (inv_params%lbfgs_state_in/='') THEN
                        CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%INPUT_DIR,&
                            inv_params%lbfgs_state_in)
                    ENDIF
                    SELECTCASE(TRIM(run_data%inv_input%solver_type))
                        CASE ("BB", "DG", "CG")
                        CASE ("LBFGS")
                            ALLOCATE(lbfgs_prms%state)
                            IF (inv_params%lbfgs_state_in/='') THEN
                                CALL LOAD_LBFGS_STATE(inv_params%lbfgs_state_in, lbfgs_prms%state)
                            ENDIF
                        CASE ("LBFGS2")
                            CALL CHECK_LBFGS2(inv_problem)
                        CASE ("LBFGS3")
                            CALL CHECK_LBFGS3(inv_problem)
                        CASE DEFAULT
                            CALL LOGGER_ERROR("UNSUPPORTED OPTIMIZATION SOLVER: "&
                                &//run_data%inv_input%solver_type)
                            CALL FINALIZE_GEMMIE()
                            STOP 27
                    ENDSELECT
                END ASSOCIATE
            CALL PRINT_CONTRAST(inv_problem%fwd_problem%run_data)
            CALL PRINTF_LOG("Number of periods: ", SIZE(inv_problem%fwd_problem%run_data%Sources)/2)
            RETURN
        ENDIF

        CALL LOGGER("============== Checking Sources =================")
        SOURCES: DO J=1, SIZE(run_data%Sources)

            CALL SHOW_SOURCE_INFO(run_data%Sources, J)

            ASSOCIATE(src_type=>run_data%Sources(J)%src_type, &
                    Source=>run_data%Sources(J),&
                    Nphi_loc=>run_data%SPH_Anomaly%Nphi_loc)

                IERROR=0
                SELECT CASE (src_type)
                    CASE(SHS_SOURCE, TIPPERS_SOURCE, MT_PX_SOURCE, MT_PY_SOURCE)
                    CASE (RHS_SOURCE, INSIDE_ANOMALY_SOURCE)
                        CALL   LOAD_VECTOR_FIELD(run_data, J,  mpi, SOURCE_IS_ANOMALY, Currents)
                    CASE (OUTSIDE_ANOMALY_SOURCE)
                        CALL   LOAD_VECTOR_FIELD(run_data, J,  mpi, SOURCE_IS_NOT_ANOMALY, Currents)
                    CASE (SECS_SOURCE)
                        ALLOCATE( SECS_SOURCE_TYPE :: Currents%J_by_eq)
                            SELECTTYPE (SECS_src=>Currents%J_by_eq)
                            TYPE IS (SECS_SOURCE_TYPE)
                                CALL READ_SECS_DATA(run_data%Sources(J)%Source_Data_fn, &
                                    SECS_src, mpi)
                            ENDSELECT
                    CASE DEFAULT
                        CALL PRINTF_ERR("Unsupported source type for source   ", J)
                        STOP 8
                ENDSELECT
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During loading currents")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
                IF (ALLOCATED(Currents%J_ext_sph))  DEALLOCATE(Currents%J_ext_sph)
                IF (ALLOCATED(Currents%J_ext_cart))  DEALLOCATE(Currents%J_ext_cart)
                IF (ALLOCATED(Currents%J_by_eq))  DEALLOCATE(Currents%J_by_eq)
            END ASSOCIATE
            CALL LOGGER("=============================================")
        ENDDO SOURCES
        CALL LOGGER("############################################################ ")
    ENDSUBROUTINE

    SUBROUTINE CHECK_OBS_LOCATIONS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        INTEGER :: I
        REAL(DP) :: check_arr(5)
        DO I=1, SIZE(inv_problem%stations)
            CALL CHECK_GRID_COORDS_CART( &
                inv_problem%fwd_problem%run_data, &
                inv_problem%stations(I)%coords(1), &
                inv_problem%stations(I)%coords(2), &
                inv_problem%stations(I)%coords(3), &
                check_arr )
            IF (check_arr(1) <R_ZERO) THEN
                CALL PRINTF_LOG('OUT: ', [&
                    check_arr(2)-check_arr(3), &
                    check_arr(4)-check_arr(5)])
            ENDIF
        ENDDO
    ENDSUBROUTINE


    RECURSIVE SUBROUTINE VALIDATE_NESTED_IE(NIE_runs, mpi)
        TYPE(NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER :: I
        IF (.NOT. ASSOCIATED(NIE_runs)) RETURN
        DO I=1, SIZE(NIE_runs)
            CALL VALIDATE_NESTED_IE(NIE_runs(I)%NIE_runs, mpi)
            CALL CHECK_SOURCES(NIE_runs(I)%run_data, mpi)
        ENDDO

    ENDSUBROUTINE

     SUBROUTINE PRINT_WORK_BKG(run_data)                                                                                                                                                    
         TYPE(RUN_INPUT) , INTENT(IN) :: run_data
         INTEGER :: I, Nl
         REAL(DP) :: d(SIZE(run_data%work_bkg%r)-1)
         PRINT*, ' "Background":{ '
         Nl=SIZE(run_data%work_bkg%r)-1
         d=run_data%work_bkg%r(2:Nl+1)-run_data%work_bkg%r(1:Nl)
         PRINT*, ' "Thickness":['
         DO I=Nl, 2, -1
             PRINT*, d(I), ","
         ENDDO

         PRINT*, d(1), "],"
 
         PRINT*, ' "Conductivity":['
         DO I=SIZE(run_data%work_bkg%sigma)-1, 1, -1
             PRINT*, run_data%work_bkg%sigma(I), ","
         ENDDO
         PRINT*, run_data%work_bkg%sigma(0), "]"
 
         PRINT*, '}'
 
     ENDSUBROUTINE

    SUBROUTINE PRINT_CONTRAST(run_data)
         TYPE(RUN_INPUT) , INTENT(IN) :: run_data
         INTEGER :: Iz
         REAL(DP) :: min_sg, max_sg
         REAL(DP), ALLOCATABLE :: sigb(:)
         CHARACTER(len=1024) :: msg
         IF (run_data%solver%Spherical) RETURN
         IF (.NOT. ALLOCATED(run_data%siga)) RETURN
         CALL GET_SIGB_FOR_ANOMALY(run_data%work_bkg, run_data%CART_Anomaly, sigb)
         CALL LOGGER('Layer |  Contrast  | sig3D_max | sig3D_min |   sig_bkg')
         ASSOCIATE (siga=>run_data%siga) 
             DO Iz=1, SIZE(siga,1)
                 min_sg=MINVAL(siga(Iz,:,:))
                 max_sg=MAXVAL(siga(Iz,:,:))
                  WRITE(msg, '(I5, A3, F10.2, A3, ES9.2E2, A3, ES9.2E2, A3, ES9.2E2 )')   Iz, ' | ', &
                      MAX(sigb(Iz)/min_sg, max_sg/sigb(Iz)), ' | ',&
                      max_sg, ' | ',  min_sg, ' | ',  sigb(Iz)
                CALL LOGGER(msg)
             ENDDO
         END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CHECK_LBFGS2(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        CLASS(*), POINTER :: p_inv_problem
        PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER :: pH
        PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER :: pDP
        TYPE(LBFGS_DATA_TYPE) :: dlbfgs
        REAL(DP), ALLOCATABLE  :: p(:)
        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                f=>inv_problem%t_func,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lms=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                Nm_loc=>inv_problem%Nm_loc)
            Nm_loc=GET_SUB_ARRAY_INDEXES(m_data%L, mpi)
            CALL SET_HESSIAN_APPROX_PARAMS(inv_problem, pH)

            pDP=>DISTRIBUTED_DOT_PRODUCT_WRP
            p_inv_problem=>inv_problem
            IF (inv_params%lbfgs_state_in/='') THEN
                CALL LOAD_DLBFGS_STATE(dlbfgs, mpi,&
                    inv_params%lbfgs_state_in)
                dlbfgs%Mult_H=>pH
                dlbfgs%CALC_DP=>pDP
                dlbfgs%A=>p_inv_problem
                ALLOCATE(p(SIZE(dlbfgs%gk)))
                ALLOCATE(inv_problem%work_in(dlbfgs%N_u), inv_problem%work_out(dlbfgs%N_u))
                CALL CALC_SEARCH_DIRECTION(dlbfgs, p, .FALSE.)
            ENDIF

            IF (inv_params%ie_sol_in/='') THEN
                CALL LOAD_IE_SOLUTIONS_FROM_DISK(inv_params%ie_sol_in, inv_problem)
            ENDIF
         END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CHECK_LBFGS3(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER :: pH
        TYPE(LBFGS_DATA_TYPE) :: dlbfgs
        ASSOCIATE(mpi=>inv_problem%mpi, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input)
            
            CALL SET_HESSIAN_APPROX_PARAMS(inv_problem, pH)
            
            CALL LOAD_DLBFGS_STATE(dlbfgs, mpi,&
                inv_params%lbfgs_state_in)

         END ASSOCIATE
    ENDSUBROUTINE
ENDPROGRAM

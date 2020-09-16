
MODULE SOLVERS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LOAD_INPUT_MODULE
    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE S2O_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE
    USE GLOBE_SOURCES
    USE SLAE_SOLVER 
    USE APPLY_OPERATOR_A2O_MODULE
    USE INTEGRAL_OPERATORS_MODULE
    USE LAYERED_MEDIA_MODULE
    USE CHECK_MEMORY
    USE INFORMATION_MODULE
    USE Distributed_IO_Module
    IMPLICIT NONE
    PRIVATE

    TYPE :: FIELDS_CONTAINER
        COMPLEX(DP), ALLOCATABLE  ::  E_sol( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_bkg( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_n(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_a(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  H_n(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  H_a(:, :, :, :)
    ENDTYPE

    TYPE :: OPERATORS_CONTAINER
        TYPE (OPERATOR_D2D_MATCH), ALLOCATABLE :: A2A_OP
        TYPE (OPERATOR_D2O), ALLOCATABLE :: A2O_OP
        TYPE (OPERATOR_D2O), ALLOCATABLE :: S2O_OP
        TYPE (OPERATOR_D2D), ALLOCATABLE :: S2A_OP
    ENDTYPE

    PUBLIC :: FIELDS_CONTAINER
    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES
CONTAINS


    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES(run_data, mpi, results, I_source)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: results(:)
        INTEGER, OPTIONAL, INTENT(IN) :: I_source
        COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
        INTEGER :: I

        CALL SHOW_GENERAL_INFO(run_data)

        SOURCES: DO I=1, SIZE(run_data%Sources)
            IF (PRESENT(I_source)) THEN
                IF (I<I_source) CYCLE
                IF (I>I_source) EXIT SOURCES
            ENDIF

            CALL SHOW_SOURCE_INFO(run_data%Sources, I)

            CALL SOLVE_IE_FOR_ONE_SOURCE(run_data, I,  mpi, E_sol, results)
            CALL CHECK_MEM("BETWEEN A2A and A2O", mpi)
            CALL CALCUALTE_EM_FOR_ONE_SOURCE(run_data,  I, E_sol, mpi, results)

        ENDDO SOURCES

    ENDSUBROUTINE

    SUBROUTINE SOLVE_IE_FOR_ONE_SOURCE(run_data, I, mpi, E_sol, results)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: results(:)

        COMPLEX(DP), ALLOCATABLE ::  E_bkg(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE ::  J_ext(:, :, :,:)
        TYPE (OPERATOR_D2D_MATCH) :: A2A_OP
        TYPE (BACKGROUND_TYPE) :: bkg 


        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        CALL LOGGER("Calculate  E background")
        bkg=run_data%work_bkg


        CALL SET_FREQUENCY(run_data%Sources(I)%freq,&
            bkg)


        ASSOCIATE(src_type=>run_data%Sources(I)%src_type, input_dir=>run_data%solver%INPUT_DIR,&
                Source=>run_data%Sources(I), Nphi_loc=>run_data%Anomaly%Nphi_loc)

            ALLOCATE (E_bkg(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, Nphi_loc(1): Nphi_loc(2)))

            SELECT CASE (src_type)
            CASE(SHS_SOURCE) 
                CALL  CALCULATE_RHS_FOR_IE_BY_SH_COEFFS(bkg, run_data%Anomaly,&
                    Source%shs_coeffs,  E_bkg)
                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, results)

            CASE (RHS_SOURCE)
                CALL LOAD_SRC_INSIDE_ANOMALY(input_dir, Source, mpi, E_bkg)
                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, results)

            CASE(INSIDE_ANOMALY_SOURCE)
                ALLOCATE (J_ext(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                    &E_THETA:E_R, Nphi_loc(1): Nphi_loc(2)))
                CALL LOAD_SRC_INSIDE_ANOMALY(input_dir, Source, mpi, J_ext)

            !CASE (OUTSIDE_ANOMALY_SOURCE)

                !CALL LOAD_SRC_OUTSIDE_ANOMALY(input_dir, Source, mpi, J_ext)
                !CALL APPLY_OPERATOR_S2A(S2A_OP, J_ext, E_bkg, APPLY_TO_CURRENT)
                !CALL STORE_E_BKG(run_data, I, E_bkg, mpi, results)

            CASE DEFAULT
                CALL PRINTF_LOG("Unsupported source type for source   ", I)
                CALL FINALIZE_GEMMIE()
                STOP 8
            ENDSELECT

            CALL CREATE_A2A_OPERATOR(run_data, I, mpi, A2A_OP)

            
            IF (src_type==INSIDE_ANOMALY_SOURCE) THEN
                CALL APPLY_OPERATOR_A2A(A2A_OP, J_ext, E_bkg, APPLY_TO_CURRENT)
                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, results)
            ENDIF

            CALL CALCULATE_FIELD_IN_ANOMALY(run_data, I,  E_bkg, A2A_OP, E_sol)

            CALL STORE_E_SOL(run_data, I, E_sol, mpi, results)
        ENDASSOCIATE
        CALL DEALLOCATE_FFT_BUFFERS(A2A_OP)
    ENDSUBROUTINE

    SUBROUTINE CREATE_A2A_OPERATOR(run_data, I, mpi, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP


            CALL LOGGER("Calculate  A2A")

            CALL PREPARE_OPERATOR(run_data, mpi, A2A_OP)

            CALL CALCULATE_A2A(run_data, I, A2A_OP)

            IF (run_data%Sources(I)%dump_tensors .AND. .NOT. run_data%Sources(I)%load_a2a_tensors ) &        
                CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP, "N", run_data%solver%OUTPUT_DIR)

            IF ( run_data%Sources(I)%tensors_before_fft) THEN
                CALL CALC_FFT_OF_TENSOR(A2A_OP)
                CALL CHECK_MEM("FFT FOR A2A HAS BEEN DONE", A2A_OP%IE_OP%MPI)
            ELSE
                A2A_OP%IE_OP%FFT_IS_DONE=.TRUE.
            ENDIF

            CALL  CHECK_MEM("A2A TENSOR HAS BEEN DONE", A2A_OP%IE_OP%MPI)

            
    ENDSUBROUTINE

    SUBROUTINE STORE_E_BKG(run_data, I, E_bkg, mpi, results)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) ::  E_bkg(:, :, :,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: results(:)
        IF (run_data%solver%SAVE_SOLUTION) THEN
            CALL DUMP_ARRAY(E_bkg, mpi,&
                GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_bkg))
        ENDIF

        IF (ALLOCATED(results)) THEN
            IF (ALLOCATED(results(I)%E_bkg)) DEALLOCATE(results(I)%E_bkg)
            ALLOCATE (results(I)%E_bkg(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            results(I)%E_bkg=E_bkg
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE STORE_E_SOL(run_data, I, E_sol, mpi, results)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) ::  E_sol(:, :, :,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: results(:)
        IF (run_data%solver%SAVE_SOLUTION) THEN
            CALL DUMP_ARRAY(E_sol, mpi,&
                GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_sol))
        ENDIF

        IF (ALLOCATED(results)) THEN
            IF (ALLOCATED(results(I)%E_sol)) DEALLOCATE(results(I)%E_sol)
            ALLOCATE (results(I)%E_sol(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            results(I)%E_sol=E_sol
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CALCUALTE_EM_FOR_ONE_SOURCE(run_data, I,  E_sol, mpi, results)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: results(:)

        TYPE (OPERATOR_D2O)       :: S2O_OP
        COMPLEX(DP), ALLOCATABLE :: E_a(:,:,:), H_a(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: E_a_tmp(:,:,:), H_a_tmp(:,:,:)

        INTEGER :: I_obs_r,  J_theta(2)
        CHARACTER(len=LEN(prefix_E_a)+5) :: str


        IF (.NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN

        CALL CALCULATE_NORMAL_FIELD(run_data, I, mpi, results)

        IF (run_data%solver%PROBLEM==PROBLEM_GLOBAL_1D) RETURN

        IF (.NOT. run_data%solver%SOLVE_EQUATION) THEN
            IF (ALLOCATED(run_data%Sources(I)%guess_path)) THEN
                ALLOCATE( E_sol(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta, 3, &
                    run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2) ))
                CALL LOAD_ARRAY(run_data%Sources(I)%guess_path, mpi, E_sol)
            ELSE
                CALL PRINTF_ERR("There are no data about IE solution for the source: ", I )
                RETURN
            ENDIF

        ENDIF
        ASSOCIATE(N_loc_max=>S2O_OP%Ntheta_obs_max, N_theta_obs=>SIZE(run_data%recvs%thetas))

            ALLOCATE( E_a(1:N_theta_obs, 1:3,   run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2) ))
            ALLOCATE( H_a(1:N_theta_obs,  1:3,  run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2) ))

            IF (run_data%solver%SAVE_EM_FIELDS) THEN
                ALLOCATE( E_a_tmp(1:3, 1:N_theta_obs,run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2) ))
                ALLOCATE( H_a_tmp(1:3, 1:N_theta_obs, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2) ))
            ENDIF

            IF (ALLOCATED(results)) THEN

                IF (ALLOCATED(results(I)%E_a)) DEALLOCATE(results(I)%E_a)
                IF (ALLOCATED(results(I)%H_a)) DEALLOCATE(results(I)%H_a)

                ALLOCATE (results(I)%E_a(E_THETA:E_R, SIZE(run_data%recvs%thetas),&
                    SIZE(run_data%recvs%r),&
                    run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

                ALLOCATE (results(I)%H_a(H_THETA:H_R, SIZE(run_data%recvs%thetas),&
                    SIZE(run_data%recvs%r),&
                    run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

            ENDIF
            
            DO I_obs_r=1, SIZE(run_data%recvs%r)

                CALL PRINTF_LOG("Start A2O for observations at  depth:", run_data%recvs%depths(I_obs_r))

                CALL PREPARE_OPERATOR(run_data, I_obs_r,  mpi, S2O_OP)

                CALL LOGGER("CALCULATE SCALARS FOR S2O")
                CALL CALCULATE_SCALARS_S2O(run_data, I, S2O_OP)

                J_theta(1)=1
                J_theta(2)=N_loc_max

                DO WHILE(J_theta(1)<N_theta_obs)
                    CALL PRINTF_LOG("CALCULATE A2O FOR THETAS IN:", run_data%recvs%thetas(J_theta))

                    CALL CALCULATE_S2O_PART(run_data, I, S2O_OP, J_theta)

                    IF (run_data%Sources(I)%dump_tensors  ) &        
                        CALL DUMP_WHOLE_S2O_TENSOR(S2O_OP, "", run_data%solver%OUTPUT_DIR)

                    CALL CALC_FFT_OF_TENSOR(S2O_OP)

                    CALL CHECK_MEM("S2O TENSOR PART HAS BEEN DONE", S2O_OP%IE_OP%MPI)
                    CALL BARRIER(S2O_OP)
                    CALL CALCULATE_EM_FIELDS( S2O_OP, E_sol, E_a, H_a)

                    J_theta(1)=J_theta(2)+1
                    J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
                ENDDO
                IF (run_data%solver%SAVE_EM_FIELDS) THEN

                    str=ADD_NUMBER_TO_PREFIX(prefix_E_a, I_obs_r)
                    E_a_tmp=RESHAPE(E_a, SHAPE(E_a_tmp), ORDER=[2,1,3])
                    CALL DUMP_ARRAY(E_a_tmp, S2O_OP%IE_OP%MPI, GET_FULL_OUTPUT_NAME(run_data, I, str)) 

                    str=ADD_NUMBER_TO_PREFIX(prefix_H_a, I_obs_r)
                    H_a_tmp=RESHAPE(H_a, SHAPE(E_a_tmp), ORDER=[2,1,3])
                    CALL DUMP_ARRAY(H_a_tmp, S2O_OP%IE_OP%MPI, GET_FULL_OUTPUT_NAME(run_data, I, str)) 
                ENDIF
                IF (ALLOCATED(results)) THEN
                    results(I)%E_a(:, :, I_obs_r, :)=E_a_tmp
                    results(I)%H_a(:, :, I_obs_r, :)=H_a_tmp
                ENDIF
                CALL DEALLOCATE_FFT_BUFFERS(S2O_OP)
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_NORMAL_FIELD(run_data, I, mpi, results)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: results(:)

        COMPLEX(DP) :: E(E_THETA:E_R, SIZE(run_data%recvs%thetas),&
            run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2))
        COMPLEX(DP) :: H(H_THETA:H_R, SIZE(run_data%recvs%thetas),&
            run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2))


        REAL(DP) :: phi_s(run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2))
        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE) :: domain

        INTEGER:: I_phi, I_obs, L_obs
        REAL(DP) :: r_obs
        CHARACTER(len=LEN(prefix_E_n)+5) :: str

        IF (run_data%Sources(I)%src_type==RHS_SOURCE) RETURN
        IF (run_data%Sources(I)%src_type==INSIDE_ANOMALY_SOURCE) RETURN


        IF (ALLOCATED(results)) THEN

            IF (ALLOCATED(results(I)%E_n)) DEALLOCATE(results(I)%E_n)
            IF (ALLOCATED(results(I)%H_n)) DEALLOCATE(results(I)%H_n)

            ALLOCATE (results(I)%E_n(E_THETA:E_R, SIZE(run_data%recvs%thetas),&
                SIZE(run_data%recvs%r),&
                run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

            ALLOCATE (results(I)%H_n(H_THETA:H_R, SIZE(run_data%recvs%thetas),&
                SIZE(run_data%recvs%r),&
                run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
                
        ENDIF
        DO I_obs=1, SIZE(run_data%recvs%r)
            IF (run_data%Sources(I)%src_type==SHS_SOURCE) THEN

                DO I_phi=run_data%Anomaly%Nphi_loc(1), run_data%Anomaly%Nphi_loc(2)
                    phi_s(I_phi)=(I_phi-0.5_DP)*run_data%Anomaly%dphi
                ENDDO

                r_obs=run_data%recvs%r(I_obs)
                CALL ADD_LAYER_TO_DOMAIN(r_obs, &
                    run_data%anomaly, run_data%work_bkg, domain, bkg)
                L_obs=GET_OBS_LAYER_INDEX(r_obs, bkg%r)+1
                CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
                CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  L_obs, run_data%Sources(I)%shs_coeffs,&
                    run_data%recvs%thetas, phi_s, E, H)

            ELSE
                CALL LOGGER("UNSUPPORTED SOURCE TYPE")
                CALL FINALIZE_GEMMIE()
                STOP 3 
            ENDIF
            IF (run_data%solver%SAVE_EM_FIELDS) THEN
                str=ADD_NUMBER_TO_PREFIX(prefix_E_n, I_obs)
                CALL DUMP_ARRAY(E, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str)) 
                str=ADD_NUMBER_TO_PREFIX(prefix_H_n, I_obs)
                CALL DUMP_ARRAY(H, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str))
            ENDIF

            IF (ALLOCATED(results)) THEN
                results(I)%E_n(:,:,I_obs,:)=E
                results(I)%H_n(:,:,I_obs,:)=H
            ENDIF
        ENDDO 

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_IN_ANOMALY(run_data,I, E_bkg, A2A_OP, E_sol)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_bkg(:, :, :,:)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)

        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)

        IF (ALLOCATED(E_sol)) DEALLOCATE(E_sol)


        ASSOCIATE(IE_OP=>A2A_OP%IE_OP)
            IF (A2A_OP%IE_OP%IS_COMPUTED) THEN 

                ALLOCATE (E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                    A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))

                E_sol=C_ZERO

                IF (ALLOCATED(run_data%Sources(I)%guess_path))  THEN
                    ALLOCATE (E0(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                        A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))
                    CALL LOAD_ARRAY(run_data%Sources(I)%guess_path, A2A_OP%IE_OP%mpi, E0)
                ENDIF
                CALL Solve_IE(A2A_OP, run_data%fgmres_data, E_bkg, E_sol, E0)
            ENDIF
        ENDASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS( S2O_OP, E_sol, E_a, H_a)
        TYPE(OPERATOR_D2O),INTENT(INOUT) :: S2O_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_sol(:, :, :,:)

        COMPLEX(DP), INTENT(INOUT) :: E_a(:,:,:)

        COMPLEX(DP), INTENT(INOUT) :: H_a(:,:,:)

        COMPLEX(DP) :: E_a_loc(S2O_OP%Ntheta_obs, 1:3,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: H_a_loc(S2O_OP%Ntheta_obs, 1:3, &
             S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )


        IF( S2O_OP%IE_OP%IS_COMPUTED) THEN
            CALL APPLY_OPERATOR_S2O(S2O_OP, E_sol, E_a_loc, H_a_loc)
            E_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2),:,:)=E_a_loc
            H_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2), :,:)=H_a_loc
        ENDIF

    ENDSUBROUTINE

    FUNCTION ADD_NUMBER_TO_PREFIX(prefix, I) RESULT(RES)
        CHARACTER(len=*), INTENT(IN) :: prefix
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=LEN(prefix)+5) :: RES
        INTEGER :: J       

        WRITE(RES, "(A, I4, A)") prefix, I, "_"
        DO J=1, LEN(RES) 
            IF (RES(J:J)==" ") RES(J:J)="0"
        ENDDO
    ENDFUNCTION

    FUNCTION GET_FULL_OUTPUT_NAME(run_data, I, fn) RESULT(RES)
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
END MODULE  

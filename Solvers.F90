
MODULE SOLVERS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES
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

    !For integral equation kernel!

    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES
CONTAINS


    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES(input_data, mpi)
        TYPE(FSON_VALUE),  POINTER, INTENT(IN):: input_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        
        REAL(DP), ALLOCATABLE  :: siga(:,:,:)
        TYPE (SOURCE_PARAMS_TYPE), ALLOCATABLE :: SRC_PRMS(:)
        TYPE (OUTPUT_PARAMS_TYPE), ALLOCATABLE:: OUT_PRMS(:)
        COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
        TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
        TYPE (SOLVER_CTL_TYPE)::solver_ctl
        INTEGER :: I
        cpt = READ_COMPUTATIONAL_PARAMS(input_data)
        CALL SHOW_CTL_PARAMS(cpt)

        CALL LOAD_SOURCES_PARAMS(input_data, SRC_PRMS, OUT_PRMS)

        IF (solver_ctl%PROBLEM/="QUASI 1D") THEN
            CALL LOAD_ANOMALOUS_CONDUCTIVITY(input_data, mpi, siga)
        ENDIF

        DO I=1, SIZE(SRC_PRMS)
            CALL SHOW_IO_INFO_FOR_SINGLE_SOURCE(I, SRC_PRMS, OUT_PRMS)

            CALL SOLVE_IE_FOR_ONE_SOURCE(input_data, siga,  SRC_PRMS(I), OUT_PRMS(I), mpi, E_sol)
            CALL CHECK_MEM("BETWEEN A2A and A2O", mpi)
            CALL CALCUALTE_EM_FOR_ONE_SOURCE(input_data, siga,  SRC_PRMS(I), OUT_PRMS(I), mpi, E_sol)
        ENDDO

    ENDSUBROUTINE


    SUBROUTINE SOLVE_IE_FOR_ONE_SOURCE(input_data, siga,  SRC_PRMS, OUT_PRMS, mpi, E_sol)
        TYPE(FSON_VALUE),  POINTER, INTENT(IN):: input_data
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga(:,:,:)
        TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS
        TYPE (OUTPUT_PARAMS_TYPE), INTENT(IN):: OUT_PRMS
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)

        TYPE(BACKGROUND_TYPE):: BKG
        TYPE(DOMAIN_SHAPE_TYPE):: Anomaly_Shape
        TYPE (FGMRES_CTL_TYPE)::fgmres_ctl

        TYPE (SOLVER_CTL_TYPE)::solver_ctl
        TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
        TYPE (OPERATOR_D2D_MATCH) :: A2A_OP
        

        solver_ctl=LOAD_SOLVER_CTL(input_data)

        IF (.NOT. solver_ctl%SOLVE_EQUATION) RETURN

        cpt = READ_COMPUTATIONAL_PARAMS(input_data)
        BKG=CREATE_BACKGROUND(input_data)
        Anomaly_Shape = LOAD_ANOMALY_SHAPE(input_data)
        fgmres_ctl=Load_FGMRES_Ctl(input_data)

        CALL LOGGER("CALCULATE  A2A")

        CALL PREPARE_OPERATOR(BKG, Anomaly_Shape, cpt, mpi%comm, A2A_OP)
        CALL CALCULATE_A2A(SRC_PRMS%freq, A2A_OP, cpt%use_opt_cond, siga)
        

        IF ( cpt%load_a2a_tensors) THEN 
            CALL LOAD_WHOLE_A2A_TENSOR(A2A_OP,cpt%tensors_tag,&
                cpt%tensors_path)
            A2A_OP%IE_OP%IS_COMPUTED=.TRUE.
            IF (cpt%tensors_tag=="N_1") THEN
                CALL CALC_FFT_OF_TENSOR(A2A_OP)
                CALL CHECK_MEM("FFT FOR A2A HAS BEEN DONE", A2A_OP%IE_OP%MPI)
                CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP,"F_1", OUT_PRMS)
            ELSE
                CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP,"F_2", OUT_PRMS)
                A2A_OP%IE_OP%IS_COMPUTED=.TRUE.
                A2A_OP%IE_OP%FFT_IS_DONE=.TRUE.
            ENDIF
        ELSE
            CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP,"N_1", OUT_PRMS)
            CALL CALC_FFT_OF_TENSOR(A2A_OP)
            CALL CHECK_MEM("FFT FOR A2A HAS BEEN DONE", A2A_OP%IE_OP%MPI)
            CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP,"F_1", OUT_PRMS)
        ENDIF



        CALL  CHECK_MEM("A2A TENSOR HAS BEEN DONE", A2A_OP%IE_OP%MPI)


        CALL CALCULATE_FIELD_IN_ANOMALY(A2A_OP, fgmres_ctl, SRC_PRMS, OUT_PRMS, E_sol)

        IF (solver_ctl%SAVE_SOLUTION) THEN
            CALL DUMP_ARRAY(E_sol, A2A_OP%IE_OP%MPI, GET_FULL_NAME(OUT_PRMS, "E_sol_")) 
        ENDIF

        CALL DEALLOCATE_FFT_BUFFERS(A2A_OP)
    ENDSUBROUTINE

    SUBROUTINE CALCUALTE_EM_FOR_ONE_SOURCE(input_data, siga,  SRC_PRMS, OUT_PRMS, mpi, E_sol)
        TYPE(FSON_VALUE),  POINTER, INTENT(IN):: input_data
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga(:,:,:)
        TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS
        TYPE (OUTPUT_PARAMS_TYPE), INTENT(IN):: OUT_PRMS
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)

        TYPE(BACKGROUND_TYPE):: BKG
        TYPE(DOMAIN_SHAPE_TYPE):: Anomaly_Shape

        TYPE (SOLVER_CTL_TYPE)::solver_ctl
        TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
        TYPE (OPERATOR_D2O)       :: S2O_OP
        REAL(DP), ALLOCATABLE :: recv_r(:), theta_r(:)

        solver_ctl=LOAD_SOLVER_CTL(input_data)

        IF (.NOT. solver_ctl%COMPUTE_EM_FIELD) RETURN
        cpt = READ_COMPUTATIONAL_PARAMS(input_data)
        BKG=CREATE_BACKGROUND(input_data)
        Anomaly_Shape = LOAD_ANOMALY_SHAPE(input_data)
        CALL LOAD_RECIEVERS(input_data, recv_r, theta_r)

        CALL LOGGER("PREPARE A2O")

        CALL PREPARE_OPERATOR(BKG, Anomaly_Shape, cpt, mpi%comm, theta_r , recv_r(1), S2O_OP)

        CALL LOGGER("CALCUALTE A2O")
        CALL CALCULATE_S2O(SRC_PRMS%freq, S2O_OP, cpt%use_opt_cond, siga)

        CALL DUMP_WHOLE_S2O_TENSOR(S2O_OP,"", OUT_PRMS)

        CALL CALC_FFT_OF_TENSOR(S2O_OP)
        CALL  CHECK_MEM("S2O TENSOR HAS BEEN DONE", S2O_OP%IE_OP%MPI)

        IF (.NOT. solver_ctl%SOLVE_EQUATION) THEN
            ALLOCATE( E_sol(S2O_OP%IE_OP%Domain%Nr, S2O_OP%IE_OP%Domain%Ntheta, 3, &
                S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) ))
            CALL LOAD_ARRAY(GET_FULL_NAME(OUT_PRMS, "E_sol_"), S2O_OP%IE_OP%mpi, E_sol)
        ENDIF

        CALL CALCUALTE_EM_FIELDS(S2O_OP, SRC_PRMS, E_sol, OUT_PRMS)

        CALL DEALLOCATE_FFT_BUFFERS(S2O_OP)
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_NORMAL_FIELD(S2O_OP,  SRC_PRMS, fname_E, fname_H,OUT_PRMS)
        TYPE(OPERATOR_D2O),INTENT(IN) :: S2O_OP
        TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS
        CHARACTER(len=*), INTENT(IN) :: fname_E
        CHARACTER(len=*), INTENT(IN) :: fname_H
        TYPE(OUTPUT_PARAMS_TYPE), INTENT(IN) :: OUT_PRMS

        COMPLEX(DP) :: E(E_THETA:E_R, S2O_OP%Ntheta_obs ,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP):: H(E_THETA:E_R, S2O_OP%Ntheta_obs ,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        REAL(DP) :: phi_s(S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), ALLOCATABLE :: e_coeffs(:, :)
        INTEGER ::  Nr
        INTEGER::I

        IF (SRC_PRMS%src_type=="SHS") THEN 
            CALL LOAD_SHS_BASED_SRC(SRC_PRMS, e_coeffs, S2O_OP%IE_OP%mpi)
            Nr=S2O_OP%L_obs+1

            CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(S2O_OP%IE_OP%bkg,  Nr, e_coeffs,&
                S2O_OP%theta_obs, phi_s, E, H)
        ELSE
            CALL LOGGER("UNSUPPORTED SOURCE TYPE")
            CALL FINALIZE_GEMMIE()
            STOP 3 
        ENDIF

        DO I=S2O_OP%IE_OP%Domain%Nphi_loc(1), S2O_OP%IE_OP%Domain%Nphi_loc(2)
            phi_s(I)=(I-0.5_DP)*S2O_OP%IE_OP%Domain%Dphi
        ENDDO



        CALL DUMP_ARRAY(E, S2O_OP%IE_OP%MPI, GET_FULL_NAME(OUT_PRMS, fname_E)) 
        CALL DUMP_ARRAY(H, S2O_OP%IE_OP%MPI, GET_FULL_NAME(OUT_PRMS, fname_H)) 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_IN_ANOMALY(A2A_OP, fgmres_ctl, SRC_PRMS, OUT_PRMS, E_sol)
        TYPE(OPERATOR_D2D_MATCH),INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS
        TYPE (OUTPUT_PARAMS_TYPE), INTENT(IN):: OUT_PRMS
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE ::  E_bkg(:, :, :,:)


        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: e_coeffs(:, :)

        IF (ALLOCATED(E_sol)) DEALLOCATE(E_sol)


        ASSOCIATE(IE_OP=>A2A_OP%IE_OP)
            IF (A2A_OP%IE_OP%IS_COMPUTED) THEN 
                ALLOCATE (E_bkg(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                    A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))
               
                IF (SRC_PRMS%src_type=="SHS") THEN 
                    CALL LOAD_SHS_BASED_SRC(SRC_PRMS, e_coeffs, IE_OP%mpi)
                ELSE
                    CALL FINALIZE_GEMMIE()
                    STOP "UNSUPPORTED SOURCE TYPE"
                ENDIF

                E_bkg=C_ZERO

                CALL  CALCULATE_RHS_FOR_IE(IE_OP%bkg, IE_OP%Domain,   e_coeffs,  E_bkg)

                CALL DUMP_ARRAY(E_bkg, IE_OP%MPI, GET_FULL_NAME(OUT_PRMS, "E_bkg_"))

                ALLOCATE (E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                    A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))

                E_sol=C_ZERO
               
                IF (ALLOCATED(SRC_PRMS%guess_path))  THEN
                    ALLOCATE (E0(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                        A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))
                    CALL LOAD_ARRAY(SRC_PRMS%guess_path, A2A_OP%IE_OP%mpi, E0)
                ENDIF

                CALL Solve_IE(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)
            ENDIF
        ENDASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALCUALTE_EM_FIELDS(S2O_OP, SRC_PRMS, E_sol, OUT_PRMS)
        TYPE(OPERATOR_D2O),INTENT(INOUT) :: S2O_OP
        TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_sol(:, :, :,:)
        TYPE (OUTPUT_PARAMS_TYPE), INTENT(IN):: OUT_PRMS


        COMPLEX(DP) :: E_a(S2O_OP%Ntheta_obs, 1:3,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: H_a(S2O_OP%Ntheta_obs, 1:3,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        IF( S2O_OP%IE_OP%IS_COMPUTED) THEN
            CALL APPLY_OPERATOR_S2O(S2O_OP, E_sol, E_a, H_a)

            CALL DUMP_ARRAY(E_a,S2O_OP%IE_OP%MPI, GET_FULL_NAME(OUT_PRMS, "E_a_")) 
            CALL DUMP_ARRAY(H_a, S2O_OP%IE_OP%MPI, GET_FULL_NAME(OUT_PRMS, "H_a_")) 

            CALL CALCULATE_NORMAL_FIELD(S2O_OP, SRC_PRMS,&
                "E_bkg0_", "H_bkg0_", OUT_PRMS)
        ENDIF

    ENDSUBROUTINE

    FUNCTION GET_FULL_NAME(O_PRM,fn) RESULT(RES)
        TYPE( OUTPUT_PARAMS_TYPE), INTENT(IN) :: O_PRM
        CHARACTER(len=*), INTENT(IN)::fn
        CHARACTER( len=LEN_TRIM(fn)+&
            LEN(O_PRM%out_path)+LEN(O_PRM%fn_template)+5) :: RES
        RES=O_PRM%out_path//"/"//trim(fn)//O_PRM%fn_template//".bin"
    ENDFUNCTION
END MODULE  

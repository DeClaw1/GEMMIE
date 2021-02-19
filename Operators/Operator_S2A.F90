MODULE  S2A_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE TIMER_MODULE
    USE LOGGER_MODULE

    USE INTEGRAL_OPERATORS_MODULE

    USE SERIES_ASYMPTOTICS    
    USE MPI_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE MAPPERS_MODULE
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES_MODULE
    USE Distributed_IO_Module
    USE CHECK_MEMORY
    USE ARRAYS_UTILITIES
    
    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER :: S2A_SCALE=6


    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_S2A
    ENDINTERFACE

    INTERFACE CALCULATE_S2A_PART
        MODULE PROCEDURE INTEGRATE_S2A_COMPONENTS_LATERALLY
    ENDINTERFACE

    INTERFACE DUMP_TENSOR_COMPONENT
        MODULE PROCEDURE DUMP_TENSOR_COMPONENT_S2A
    ENDINTERFACE

    INTERFACE CALC_FFT_OF_TENSOR
        MODULE PROCEDURE CALC_FFT_S2A
    ENDINTERFACE

    PUBLIC :: OPERATOR_D2D
    PUBLIC :: PREPARE_OPERATOR, CALCULATE_SCALARS_S2A
    PUBLIC :: CALCULATE_S2A_PART, CALC_FFT_OF_TENSOR
    PUBLIC :: DUMP_WHOLE_S2A_TENSOR
    PUBLIC :: BARRIER 

    PUBLIC :: FFT_CURRENTS_FORWARD_S2A
    PUBLIC :: FFT_FIELDS_BACKWARD_S2A
    PUBLIC :: CALCULATE_SERIES_S2A, DUMP_S2A_SCALARS
CONTAINS
!#define dump_series

    SUBROUTINE PREPARE_OPERATOR_S2A(run_data, I_src,  mpi, store_op, S2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D), INTENT(OUT) :: S2A_OP
        LOGICAL, INTENT(IN) :: store_op
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: TMP_domain
        INTEGER :: N_src, N_recv

        CALL MERGE_TWO_DOMAINS(run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain,&
            run_data%SPH_Anomaly, &
            run_data%work_bkg, TMP_domain)

        S2A_OP%Src=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain
        S2A_OP%Recv=run_data%SPH_Anomaly
    
        IF ((S2A_OP%Recv%Nphi==S2A_OP%Src%Nphi)) THEN
            S2A_OP%Nphi_recv_ind=[1, S2A_OP%Src%Nphi]
        ELSE
            S2A_OP%Nphi_recv_ind(1)=FLOOR(S2A_OP%Recv%phi0/S2A_OP%Recv%dphi)+1
            S2A_OP%Nphi_recv_ind(2)=S2A_OP%Nphi_recv_ind(1)+S2A_OP%Recv%Nphi-1
        ENDIF

        CALL PREPARE_OPERATOR(run_data, TMP_domain,&
            THETAS_BY_ANOMALY, mpi, S2A_OP%IE_OP)

        S2A_OP%IE_OP%TENSOR_TYPE=COLLOC_KERNEL

        CALL SET_BKG_INDEXES(S2A_OP%IE_OP%bkg, S2A_OP%Src)
        CALL SET_BKG_INDEXES(S2A_OP%IE_OP%bkg, S2A_OP%Recv)


        S2A_OP%IE_OP%TN_rr=9*S2A_OP%Src%Nr*S2A_OP%Recv%Nr

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(run_data%cpt%STEP_POW, S2A_OP%IE_OP)

        N_src=S2A_OP%Src%Nr*S2A_OP%Src%Ntheta
        N_recv=S2A_OP%Recv%Nr*S2A_OP%Recv%Ntheta

        S2A_OP%USE_ONLY_LATERAL_PART=run_data%cpt%use_only_lat  

        IF ( .NOT. store_op) THEN
            CALL SET_N_theta_recv_chunk(S2A_OP)
        ELSE
            S2A_OP%N_theta_recv_max=S2A_OP%Recv%Ntheta
            S2A_OP%N_theta_recv_chunk=S2A_OP%Recv%Ntheta
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_N_theta_recv_chunk(S2A_OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        INTEGER :: N_theta_chunk
        REAL(DP) :: S

        S=MEM_REQ_S2A_TENSOR(S2A_OP)/MEM_REQ_A2A_TENSOR(S2A_OP)
        S=MAX(R_ONE, S)
        N_theta_chunk=INT(S2A_OP%Recv%Ntheta/S)
        N_theta_chunk=MAX(N_theta_chunk, 1)
        S2A_OP%N_theta_recv_max=N_theta_chunk
        S2A_OP%N_theta_recv_chunk=N_theta_chunk
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_SCALARS_TIPPER_SRC(run_data, I_source, S2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP

        INTEGER:: Ir_recv, Ir_src, I 
        INTEGER::   J_rs, N_src
        INTEGER :: Src_ind(2)
        INTEGER :: Recv_ind(2)
        REAL(DP), ALLOCATABLE :: TMP_A(:)
        REAL(DP) :: s

        CALL ALLOCATE_SERIES_S2A(S2A_OP)
        ASSOCIATE(bkg=>S2A_OP%IE_OP%bkg, Domain=>S2A_OP%IE_OP%Domain,&
                Nterms=>S2A_OP%IE_OP%Nterms, mpi=>S2A_OP%IE_OP%mpi,&
                IE_OP=>S2A_OP%IE_OP, rad_op=>S2A_OP%IE_OP%rad_op, &
                SERIES=>S2A_OP%IE_OP%SERIES, GR_TABLE=>S2A_OP%IE_OP%GR_TABLE,&
                freq=>run_data%Sources(I_source)%freq)
           
            s=GET_MIN_S(S2A_OP%IE_OP)    

            CALL CREATE_SYMM_TABLE_STRUCTURE(IE_OP%GRID_LAT, s, IE_OP%Ng_theta, &
                IE_OP%Ng_phi, run_data%cpt%STEP_POW, mpi, GR_TABLE%TABLE)

            CALL SET_FREQUENCY_AND_NORMALIZE(freq, Domain, bkg)

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)

            CALL  CHECK_MEM("SERIES CALCULATION FOR S2A HAS BEEN STARTED", S2A_OP%IE_OP%MPI)

            Src_ind= GET_SUB_DOMAIN_INDEXES(Domain, S2A_OP%Src)
            Recv_ind= GET_SUB_DOMAIN_INDEXES(Domain, S2A_OP%Recv)
            J_rs=1


            DO Ir_recv=Recv_ind(1), Recv_ind(2)
                DO Ir_src=Src_ind(1), Src_ind(2)
                    CALL INTEGRATE_RADIAL_D2D(rad_op, Ir_src, Ir_recv, J_rs, mpi, &
                       S2A_OP%IE_OP%SERIES)
                    J_rs=J_rs+1
                ENDDO
            ENDDO


            CALL LOGGER("SERIES WERE OBTAINED")
            IF (run_data%Sources(I_source)%dump_series) CALL DUMP_SERIES_S2A(S2A_OP)

#ifdef dump_series
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SERIES"
#endif
            
            CALL DELETE_RADIAL_OPERATOR(IE_OP%rad_op)
            IE_OP%MEM_COUNTER(MEM_SERIES)=R_ZERO

!#define dump_scalar
            ALLOCATE(TMP_A(0:IE_OP%Nterms))

            CALL TIPPERS_SERIES_CORRECTORS(TMP_A)

            DO I=SERIES(1)%N_loc(1), SERIES(1)%N_loc(2)
                   SERIES(RC_E_LP)%S(I,:)=SERIES(RC_E_LP)%S(I,:)*TMP_A(I)
                   SERIES(RC_E_RL)%S(I,:)=SERIES(RC_E_RL)%S(I,:)*TMP_A(I)
            ENDDO

            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(S2A_OP%IE_OP%SERIES, S2A_OP%IE_OP%GR_TABLE, mpi)
            CALL DEALLOCATE_SERIES(S2A_OP)

            CALL  CHECK_MEM("SCALARS FOR S2A  HAS BEEN  OBTAINED", S2A_OP%IE_OP%MPI)


            
             CALL DUMP_S2A_SCALARS(GR_TABLE, mpi)

!#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
!#endif
            
        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_SCALARS_S2A(run_data, I_source, S2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP

        INTEGER::  N_src

        CALL CALCULATE_SERIES_S2A(run_data, I_source, S2A_OP)

        ASSOCIATE(IE_OP=>S2A_OP%IE_OP, SERIES=>S2A_OP%IE_OP%SERIES, &
                mpi=>S2A_OP%IE_OP%mpi, GR_TABLE=>S2A_OP%IE_OP%GR_TABLE)

            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(S2A_OP%IE_OP%SERIES, S2A_OP%IE_OP%GR_TABLE, mpi)
            CALL DEALLOCATE_SERIES(S2A_OP)

            CALL  CHECK_MEM("SCALARS FOR S2A  HAS BEEN  OBTAINED", S2A_OP%IE_OP%MPI)

            CALL SET_QS_BY_LAT_CMPS(IE_OP%Q_THRESHOLD, GR_TABLE )
            CALL SET_FIRST_Q_NNODES(IE_OP)

            
            IF (run_data%Sources(I_source)%dump_scalars) CALL DUMP_S2A_SCALARS(GR_TABLE, mpi)

#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
#endif
            
            CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%Q_SWITCHES, IE_OP%GR_TABLE%TABLE)

            CALL LOGGER("MAPPER FOR S2A HAS BEEN CREATED")
        ENDASSOCIATE
        N_src=S2A_OP%Src%Nr*S2A_OP%Src%Ntheta

        S2A_OP%FFT_calc_dom_src=CREATE_DISTRIBUTED_FFT_CALCULATOR(3*N_src,&
            S2A_OP%IE_OP%len_fft, S2A_OP%IE_OP%mpi)

        S2A_OP%FFT_calc_dom_recv=CREATE_DISTRIBUTED_FFT_CALCULATOR(&
            3*S2A_OP%N_theta_recv_max*S2A_OP%Recv%Nr,&
            S2A_OP%IE_OP%len_fft, S2A_OP%IE_OP%mpi)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_SERIES_S2A(run_data, I_source, S2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP

        INTEGER:: Ir_recv, Ir_src 
        INTEGER::   J_rs
        INTEGER :: Src_ind(2)
        INTEGER :: Recv_ind(2)

        CALL ALLOCATE_SERIES_S2A(S2A_OP)
        ASSOCIATE(bkg=>S2A_OP%IE_OP%bkg, Domain=>S2A_OP%IE_OP%Domain,&
                Nterms=>S2A_OP%IE_OP%Nterms, mpi=>S2A_OP%IE_OP%mpi,&
                IE_OP=>S2A_OP%IE_OP, rad_op=>S2A_OP%IE_OP%rad_op, &
                SERIES=>S2A_OP%IE_OP%SERIES, GR_TABLE=>S2A_OP%IE_OP%GR_TABLE,&
                freq=>run_data%Sources(I_source)%freq)
                
            CALL SET_FREQUENCY_AND_NORMALIZE(freq, Domain, bkg)

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)

            CALL  CHECK_MEM("SERIES CALCULATION FOR S2A HAS BEEN STARTED", S2A_OP%IE_OP%MPI)

            Src_ind= GET_SUB_DOMAIN_INDEXES(Domain, S2A_OP%Src)
            Recv_ind= GET_SUB_DOMAIN_INDEXES(Domain, S2A_OP%Recv)
            J_rs=1


            DO Ir_recv=Recv_ind(1), Recv_ind(2)
                DO Ir_src=Src_ind(1), Src_ind(2)
                    CALL INTEGRATE_RADIAL_D2D(rad_op, Ir_src, Ir_recv, J_rs, mpi, &
                       S2A_OP%IE_OP%SERIES)
                    J_rs=J_rs+1
                ENDDO
            ENDDO


            CALL LOGGER("SERIES WERE OBTAINED")
            IF (run_data%Sources(I_source)%dump_series) CALL DUMP_SERIES_S2A(S2A_OP)

#ifdef dump_series
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SERIES"
#endif
            
            CALL DELETE_RADIAL_OPERATOR(IE_OP%rad_op)
            IE_OP%MEM_COUNTER(MEM_SERIES)=R_ZERO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_S2A_COMPONENTS_LATERALLY(run_data, I_source, S2A_OP, Theta_chunk)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        INTEGER, INTENT(IN), OPTIONAL :: Theta_chunk(2)
        INTEGER(COORDS_KIND) :: cells(4, S2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(S2A_OP%IE_OP%TN_rr,&
            S2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems_loc(S2A_OP%IE_OP%TN_rr, 1)
        
        INTEGER :: shifts(0: S2A_OP%IE_OP%mpi%comm_size)
        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK,  Ng,   I_kind,  L_chunk, I_kind2
        INTEGER :: chunk_start, chunk_end
        LOGICAL :: DEPLETED
        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(S2A_OP%IE_OP%mpi%comm_size)
        INTEGER :: N_req, Nr
        INTEGER :: G_BNDS(6,2)

        IF ( .NOT. ALLOCATED(S2A_OP%IE_OP%GR_TABLE%TF)) &
           CALL CALCULATE_SCALARS_S2A(run_data, I_source, S2A_OP) 

        IF (PRESENT(Theta_chunk)) THEN
            CALL SET_Ntheta_loc(S2A_OP, Theta_chunk)
        ELSE
            CALL SET_Ntheta_loc(S2A_OP, [1, S2A_OP%N_theta_recv_max])
        ENDIF

        ASSOCIATE(Nphi_op=>S2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>S2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>S2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>S2A_OP%IE_OP%GR_TABLE,&
                TABLE=>S2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>S2A_OP%IE_OP%mpi,&
                min_chunk=>S2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%min_chunk,&
                coords=>S2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords, &
                N_recv_loc=>S2A_OP%Ntheta_recv_loc,&
                Nr_src=>S2A_OP%Src%Nr,&
                Nr_recv=>S2A_OP%Recv%Nr)


            Nr=Nr_src*Nr_recv

            G_BNDS(:,1)=[1, 1, 1, N_recv_loc(1), Nphi_op(1), S2O_E_TT]
            G_BNDS(:,2)=[S2A_OP%Src%Nr, Ntheta, S2A_OP%Recv%Nr,N_recv_loc(2), &
                Nphi_op(2), S2A_E_RR]

            CALL REALLOCATE_IF_SHAPE_DIFFERENT(S2A_OP%G, G_BNDS)

            CALL  CHECK_MEM("LATERAL INTEGRATION FOR S2A HAS BEEN STARTED", S2A_OP%IE_OP%MPI)
            chunk_start=1
            N_req=-1

            DO I_kind=1, SIZE(TABLE%L_MAP%counters)
                Ng=GR_TABLE%Q_NNodes(I_kind)

                CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

                DEPLETED=.FALSE.
                !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, J, I_kind2, tensor_elems_loc) 
                !$OMP  DO SCHEDULE(GUIDED) 
                DO KK=0, min_chunk(I_kind)-1
                    J=chunk_start+KK
                    CALL UNPACK_GRID_COORDS_2(coords(:, J), Iphi, Itheta_s,&
                        Itheta_r, I_kind2)


                    tensor_elems_loc(:, 1) = INTEGRATE_G_E_COMPONENTS_SINGLE(&
                        &NR, GR_TABLE%TF, TABLE, Iphi-1, GRID%dphi,&
                        &GRID%thetas(Itheta_s-1:Itheta_s),&
                        &GRID%thetas_obs(Itheta_r),&
                        &Ng, I_kind)

                    CALL LOCAL_REPACK_OUTPUT_OF_SINGLE_INTEGRATION_D2D(GRID, TABLE,&
                        &  tensor_elems_loc,  Nr_recv, Nr_src, N_recv_loc,&
                        J, J, S2A_OP%G)

                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL 

                chunk_end=TABLE%L_MAP%kind_shifts_loc(I_kind)-1
                chunk_start=chunk_end+1

                CALL PRINTF_LOG("Serial part of kind done", I_kind)
                IF (mpi%comm_size>1) THEN
                    CHUNKS: DO 

                        CALL PREPARE_INPUT_FOR_INTEGRATION(TABLE, mpi,&
                            I_kind, chunk_start, chunk_end, shifts, cells, L_chunk, DEPLETED)

                        CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

                        IF (DEPLETED) EXIT CHUNKS

                        DO KK=1, L_chunk
                            CALL UNPACK_GRID_COORDS_2(cells(:, KK),  Iphi, Itheta_s,&
                                Itheta_r,  J)

                            tensor_elems(:, KK) = INTEGRATE_G_E_COMPONENTS_SINGLE(&
                                &NR, GR_TABLE%TF,TABLE,Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas_obs(Itheta_r),&
                                &Ng, I_kind)

                        ENDDO
                        CALL REPACK_OUTPUT_OF_SINGLE_INTEGRATION_D2D(GRID, TABLE, mpi, I_kind,&
                            &  tensor_elems,  shifts, Nr_recv, Nr_src, N_recv_loc,&
                            chunk_start, chunk_end,S2A_OP%G, &
                            REQUESTS_SENDER, N_req)

                    ENDDO CHUNKS
                ENDIF
                CALL PRINTF_LOG("Kind done", I_kind)
            ENDDO

            CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

            IF (S2A_OP%Ntheta_recv_loc(2) == GRID%Ntheta_obs)   CALL DEALLOCATE_SCALARS(S2A_OP)
        ENDASSOCIATE
        CALL DETACH_BUFF()

        S2A_OP%IE_OP%IS_COMPUTED=.TRUE.
    ENDSUBROUTINE

    SUBROUTINE SET_Ntheta_loc(S2A_OP, N_theta_chunk)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        INTEGER, INTENT(IN) :: N_theta_chunk(2)

        S2A_OP%Ntheta_recv_loc=N_theta_chunk
        S2A_OP%N_theta_recv_chunk=N_theta_chunk(2)-N_theta_chunk(1)+1
        CALL FOCUS_DISTRIBUTED_MAPPER_S2O(S2A_OP%IE_OP%GRID_LAT,&
            S2A_OP%IE_OP%GR_TABLE%TABLE, N_theta_chunk, S2A_OP%IE_OP%mpi)
        S2A_OP%N_src=S2A_OP%Src%Nr*S2A_OP%Src%Ntheta
        S2A_OP%N_recv=S2A_OP%Recv%Nr*S2A_OP%N_theta_recv_chunk

        CALL SHOW_MAPPER_COUNTERS(S2A_OP%IE_OP)
    ENDSUBROUTINE


    SUBROUTINE ALLOCATE_SERIES_S2A( S2A_OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        INTEGER :: I, L, N(2) 
        INTEGER :: N_src, N_recv
        ASSOCIATE(Nterms=>S2A_OP%IE_OP%Nterms)

            N=GET_SUB_ARRAY_INDEXES(Nterms, S2A_OP%IE_OP%mpi)
            ALLOCATE(S2A_OP%IE_OP%SERIES(RC_E_LP:RC_E_RR))
            N_src=S2A_OP%Src%Nr
            N_recv=S2A_OP%Recv%Nr
            L=N_src*N_recv
            DO I=RC_E_LP, RC_E_RR
                CALL ALLOCATE_SERIES2(Nterms, L, N, S2A_OP%IE_OP%SERIES(I))
            ENDDO

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_SERIES_S2A(S2A_OP) 
        TYPE (OPERATOR_D2D), INTENT(IN) :: S2A_OP
        CHARACTER(len=*), PARAMETER :: fnames(5)=[ &
            "IE_E_LP.dat",&
            "IE_E_LT.dat",&
            "IE_E_LR.dat",&
            "IE_E_RL.dat",&
            "IE_E_RR.dat" ]

        INTEGER :: I
        ASSOCIATE( SERIES=>S2A_OP%IE_OP%SERIES,&
                mpi=>S2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN 
                DO I=RC_E_LP, RC_E_RR
                    CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:, 1), fnames(I))
                    IF (SERIES(I)%Nrr>1)& 
                        CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:, 2), "Q3_"//fnames(I))
                ENDDO
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_S2A_SCALARS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), PARAMETER :: fnames(5)=[ &
            "G_IE_E_LP.dat",&
            "G_IE_E_LT.dat",&
            "G_IE_E_LR.dat",&
            "G_IE_E_RL.dat",&
            "G_IE_E_RR.dat"]

        INTEGER :: I


        IF (mpi%me==0) THEN 
            DO I=RC_E_LP, RC_E_RR
                CALL DUMP_SCALAR(GR_TABLE, I, "Q1_"//fnames(I),1)
                IF (GR_TABLE%TF(1)%Nrr>1) CALL DUMP_SCALAR(GR_TABLE, I, "Q2_"//fnames(I),2)
            ENDDO
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_S2A(S2A_OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        INTEGER :: N, I

        N=SIZE(S2A_OP%G,1)*SIZE(S2A_OP%G,2)*SIZE(S2A_OP%G,3)*SIZE(S2A_OP%G,4)


        ASSOCIATE(G=>S2A_OP%G, &
                IE_OP=>S2A_OP%IE_OP, FFT_calc=>S2A_OP%FFT_calc_dom_src)
            IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN

                DO I=S2A_E_TT, S2A_E_RR
                    CALL CALC_FFT_FOR_LARGE_ARRAY( &
                        FFT_calc, FFT_FWD, S2A_E_SYMM(I), G(:, :, :, :, :, I)) 
                ENDDO
            ELSE
                DO I=S2A_E_TT, S2A_E_RR
                    CALL CALC_FFT_FOR_LARGE_ARRAY(N, & 
                        FFT_calc, FFT_FWD, S2A_E_SYMM(I) ) 
                ENDDO
            ENDIF
            IE_OP%FFT_IS_DONE=.TRUE.
        ENDASSOCIATE
        CALL LOGGER("FFT FOR S2A WAS DONE")
    ENDSUBROUTINE

    SUBROUTINE FFT_CURRENTS_FORWARD_S2A(S2A_OP, j_in, j_out)
        TYPE(OPERATOR_D2D), INTENT(INOUT) :: S2A_OP 
        COMPLEX(DP), INTENT(IN) :: j_in(S2A_OP%FFT_calc_dom_src%Nt,&
            S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(S2A_OP%FFT_calc_dom_src%Nt, 1:2,&
            S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        LOGICAL :: ADD_ZEROS

        ADD_ZEROS = S2A_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(S2A_OP%IE_OP%GRID_LAT%Nphi,j_in, S2A_OP%FFT_calc_dom_src,&
            FFT_FWD, j_out, ADD_ZEROS)

    ENDSUBROUTINE

    SUBROUTINE FFT_FIELDS_BACKWARD_S2A(S2A_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2A_OP%Recv%Nr,S2A_OP%N_theta_recv_chunk, E_THETA:E_R, &
            1:2,  S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::EH_out(S2A_OP%Recv%Nr, S2A_OP%N_theta_recv_chunk, E_THETA:E_R,&
               S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2) )
        
        COMPLEX(DP)  :: tmp_in(S2A_OP%Recv%Nr, S2A_OP%N_theta_recv_max, E_THETA:E_R, &
            1:2,  S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) ::tmp_out(S2A_OP%Recv%Nr, S2A_OP%N_theta_recv_max, E_THETA:E_R,&
               S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2) )

        tmp_in(:,1:S2A_OP%N_theta_recv_chunk,:,:,:)=EH_in
        tmp_in(:, S2A_OP%N_theta_recv_chunk+1:,:,:,:)=C_ZERO
        CALL FFT_FIELDS_BACKWARD_MAX_SIZE(S2A_OP, tmp_in, tmp_out)
        EH_out=tmp_out(:, 1:S2A_OP%N_theta_recv_chunk,:,:)
    ENDSUBROUTINE

    SUBROUTINE FFT_FIELDS_BACKWARD_MAX_SIZE(S2A_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2A_OP%FFT_calc_dom_recv%Nt, 1:2,&
            S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: EH_out(S2A_OP%FFT_calc_dom_recv%Nt,&
            S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF
        
        GET_FIRST_HALF = S2A_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(S2A_OP%IE_OP%GRID_LAT%Nphi,EH_in, S2A_OP%FFT_calc_dom_recv,&
            FFT_BWD, EH_out, GET_FIRST_HALF)

    ENDSUBROUTINE

    SUBROUTINE DUMP_WHOLE_S2A_TENSOR(S2A_OP, tag, out_dir)
        TYPE (OPERATOR_D2D), INTENT(IN) :: S2A_OP
        CHARACTER(len=*), INTENT(IN):: tag
        CHARACTER(len=*), INTENT(IN):: out_dir
        CHARACTER(len=MAX(1, LEN_TRIM(out_dir))+1):: path


        IF (out_dir=="") THEN
            path="./"
        ELSE
            path=TRIM(out_dir)//"/"
        ENDIF

        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_TT,  path//"G_S2A_E_THETA_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_TP,  path//"G_S2A_E_THETA_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_TR,  path//"G_S2A_E_THETA_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_PP,  path//"G_S2A_E_PHI_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_PT,  path//"G_S2A_E_PHI_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_PR,  path//"G_S2A_E_PHI_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_RT,  path//"G_S2A_E_R_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_RP,  path//"G_S2A_E_R_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2A_OP, S2A_E_RR,  path//"G_S2A_E_R_R"//tag//".bin")



    ENDSUBROUTINE


    SUBROUTINE DUMP_TENSOR_COMPONENT_S2A(S2A_OP, I_cmp,  fname )
        TYPE (OPERATOR_D2D), INTENT(IN) :: S2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG


        CALL DUMP_ARRAY( S2A_OP%G(:, :, :, :, :, I_cmp), &
            S2A_OP%IE_OP%mpi, fname, IERROR, ERR_MSG)

        IF (IERROR/=0) THEN
            CALL LOGGER_ERROR("During saving tensor component to "//fname//":")
            CALL LOGGER_ERROR(TRIM(ERR_MSG))
            CALL FINALIZE_LOGGER()
            STOP 1
        ENDIF
    ENDSUBROUTINE
ENDMODULE 

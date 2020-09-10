MODULE  A2A_OPERATOR_MODULE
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
    USE  CHECK_MEMORY
    IMPLICIT NONE
    PRIVATE 


    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_A2A
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_A2A
    ENDINTERFACE

    INTERFACE DUMP_TENSOR_COMPONENT
        MODULE PROCEDURE DUMP_TENSOR_COMPONENT_A2A
    ENDINTERFACE

    INTERFACE LOAD_TENSOR_COMPONENT
        MODULE PROCEDURE LOAD_TENSOR_COMPONENT_A2A
    ENDINTERFACE

    INTERFACE CALC_FFT_OF_TENSOR
        MODULE PROCEDURE CALC_FFT_A2A
    ENDINTERFACE

    PUBLIC :: OPERATOR_D2D_MATCH
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_A2A
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY

    PUBLIC ::  DUMP_TENSOR_COMPONENT, LOAD_TENSOR_COMPONENT
    PUBLIC ::  LOAD_WHOLE_A2A_TENSOR, DUMP_WHOLE_A2A_TENSOR
    PUBLIC :: CALC_FFT_OF_TENSOR

CONTAINS
!#define dump_series

    SUBROUTINE PREPARE_OPERATOR_A2A(run_data,  mpi, A2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH), INTENT(OUT) :: A2A_OP

        INTEGER :: Nr,  Nt

        CALL PREPARE_OPERATOR(run_data, run_data%Anomaly,&
            .TRUE., mpi, A2A_OP%IE_OP)

        A2A_OP%USE_ONLY_LATERAL_PART=run_data%cpt%use_only_lat   

        Nt=A2A_OP%IE_OP%GRID_LAT%Ntheta
        Nr=A2A_OP%IE_OP%Domain%Nr
        A2A_OP%IE_OP%TENSOR_TYPE=IE_KERNEL

        A2A_OP%IE_OP%TN_rr=5*((Nr*(Nr+1))/2)+4*Nr**2
        IF (ALLOCATED(A2A_OP%sq_sigb)) DEALLOCATE(A2A_OP%sq_sigb)
        IF (ALLOCATED(A2A_OP%siga))   DEALLOCATE(A2A_OP%siga)
        IF (ALLOCATED(A2A_OP%sq_v_r)) DEALLOCATE(A2A_OP%sq_v_r)
        IF (ALLOCATED(A2A_OP%sq_v_lat)) DEALLOCATE(A2A_OP%sq_v_lat)

        ALLOCATE(A2A_OP%sq_sigb(Nr))
        ALLOCATE(A2A_OP%sq_v_r(Nr))
        ALLOCATE(A2A_OP%sq_v_lat(Nt))

#ifndef dump_series

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(A2A_OP%IE_OP)
        A2A_OP%L=((Nr*Nt+1)*(Nr*Nt))/2
        A2A_OP%Ns=Nr*Nt
        A2A_OP%Ns2=A2A_OP%Ns**2
        IF (ALLOCATED(A2A_OP%G_lin)) DEALLOCATE(A2A_OP%G_lin)
        IF (ALLOCATED(A2A_OP%G_sq))  DEALLOCATE(A2A_OP%G_sq)

        A2A_OP%sq_v_lat=SQRT(A2A_OP%IE_OP%GRID_LAT%elem_sq)
#endif
        CALL  CHECK_MEM("A2A HAS BEEN PREPARED", A2A_OP%IE_OP%MPI)
    ENDSUBROUTINE

!#define dump_scalar
    SUBROUTINE CALCULATE_A2A(run_data, I_source, A2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        
        INTEGER:: Ir_s 

        ASSOCIATE(bkg=>A2A_OP%IE_OP%bkg, Anomaly=>A2A_OP%IE_OP%Domain,&
                Nterms=>A2A_OP%IE_OP%Nterms, mpi=>A2A_OP%IE_OP%mpi,&
                IE_OP=>A2A_OP%IE_OP, GR_TABLE=>A2A_OP%IE_OP%GR_TABLE, &
                SERIES=>A2A_OP%IE_OP%SERIES, N_sc_loc=>A2A_OP%IE_OP%Nterms_loc, &
                freq=>run_data%Sources(I_source)%freq, siga=>run_data%siga)


            CALL SET_FREQUENCY_AND_NORMALIZE(freq, Anomaly, bkg)


            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)

#ifndef dump_scalar
            CALL SET_ANOMALOUS_CONDUCTIVITY(siga, A2A_OP)
#endif
            DO Ir_s=1, Anomaly%Nr
                A2A_OP%sq_sigb(Ir_s)=SQRT(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer%sigma)
                A2A_OP%sq_v_r(Ir_s)=SQRT(GET_LAYER_VR(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer))
            ENDDO

            IF ( run_data%Sources(I_source)%load_a2a_tensors) THEN
                CALL DELETE_RADIAL_OPERATOR(A2A_OP%IE_OP%rad_op)
                CALL LOAD_WHOLE_A2A_TENSOR(A2A_OP, run_data%Sources(I_source)%tensors_tag,&
                    run_data%Sources(I_source)%tensors_path)
                RETURN
            ENDIF

            CALL  CHECK_MEM("SERIES CALCULATION  FOR A2A HAS BEEN STARTED", A2A_OP%IE_OP%MPI)
            CALL ALLOCATE_SERIES_A2A(A2A_OP)

            CALL DOUBLE_INTEGRATE_RADIAL(bkg, IE_OP%rad_op, N_sc_loc, A2A_OP%IE_OP%SERIES) 
            CALL GATHER_SERIES(A2A_OP%IE_OP)


            CALL  CHECK_MEM("SERIES FOR A2A HAVE BEEN OBTAINED", A2A_OP%IE_OP%MPI)

#ifndef full_performance
#ifdef dump_series
            CALL DUMP_SERIES_A2A_1(A2A_OP)
#endif
#endif

            CALL SERIES_TO_TABLE_FUNC(A2A_OP%IE_OP%SERIES, Anomaly%Nr,Anomaly%Nr, GR_TABLE, mpi)
            CALL DEALLOCATE_SERIES(A2A_OP)

            CALL  CHECK_MEM("SCALARS FOR A2A HAVE BEEN OBTAINED ", A2A_OP%IE_OP%MPI)
            CALL SET_QS_BY_LAT_CMPS(GR_TABLE)
            CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%Q_SWITCHES, IE_OP%GR_TABLE%TABLE)


            IE_OP%GR_TABLE%Q_NNodes(1)=MAX(A2A_OP%IE_OP%Ng_theta, A2A_OP%IE_OP%Ng_phi)
            CALL SHOW_MAPPER_COUNTERS(IE_OP)

            CALL LOGGER("MAPPER FOR A2A HAS BEEN FINALIZED")
#ifndef full_performance
            CALL DUMP_SCALARS_A2A_1(A2A_OP)

#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP
#endif

            CALL  CHECK_MEM("SCALARS FOR A2A HAS BEEN DUMPED", A2A_OP%IE_OP%MPI)
#endif
            CALL INTEGRATE_A2A_COMPONENTS_LATERALLY_2(A2A_OP)
            CALL  CHECK_MEM("INTEGRATION FOR A2A HAS BEEN DONE",A2A_OP%IE_OP%MPI)

        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_A2A(siga, A2A_OP )
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        INTEGER :: Ir

        IF (ALLOCATED(A2A_OP%siga))   DEALLOCATE(A2A_OP%siga)
        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,&
                Nt=>A2A_OP%IE_OP%Domain%Ntheta, &
                Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc,&
                w=>A2A_OP%IE_OP%BKG%w)
            ALLOCATE(A2A_OP%siga(Nr, Nt, &
                Nphi_a(1): Nphi_a(2)))

            A2A_OP%siga=siga-C_IONE*w*EPS0
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SERIES_A2A(mpi, SC_COEFFS)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT)  :: SC_COEFFS(:,1:)
        INTEGER :: I

        DO I=1, N_A2A_SCALARS
            CALL GATHER_ARRAY(SC_COEFFS(:,I), mpi)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_SERIES_A2A( A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER :: Nr1, Nr2 
        ASSOCIATE(Nterms=>A2A_OP%IE_OP%Nterms, &
                SERIES=>A2A_OP%IE_OP%SERIES,  Nr=>A2A_OP%IE_OP%Domain%Nr)
            Nr1=(Nr*(Nr+1))/2
            Nr2=Nr**2

            ALLOCATE(A2A_OP%IE_OP%SERIES(IE_LP:IE_RR2))

            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_LP))
            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_LT))
            CALL ALLOCATE_SERIES(Nterms, Nr2, A2A_OP%IE_OP%SERIES(IE_LR))
            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_RR))
            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_RR2))

        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE DUMP_SERIES(SC_COEFFS, mpi)
        COMPLEX(DP), INTENT(IN) :: SC_COEFFS(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%me==0) THEN 

            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LT), "S_LT.dat")

            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LP), "S_LP.dat")
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LR), "S_LR.dat")
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_RR), "S_RR.dat")
        ENDIF
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE

    SUBROUTINE DUMP_SERIES_A2A_1(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: K
        ASSOCIATE( SERIES=>A2A_OP%IE_OP%SERIES,&
                mpi=>A2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN
                K=2
                K=MIN(K, SERIES(IE_LP)%Nrr) 
                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LT)%S(:,K), "S_LT.dat")

                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LP)%S(:,K), "S_LP.dat")
                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_RR)%S(:,K), "S_RR.dat")

                !PRINT*, "IE_LR", SERIES(IE_LR)%S(1,:)
                K=2
                K=MIN(K, SERIES(IE_LR)%Nrr) 
                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LR)%S(:,K), "S_LR.dat")
                IF (SERIES(IE_LR)%Nrr>2) &
                    CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LR)%S(:,3), "S_LR2.dat")

            ENDIF
        ENDASSOCIATE
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALARS_A2A_1(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        ASSOCIATE( GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                mpi=>A2A_OP%IE_OP%mpi)
            !            PRINT*, GR_TABLE%TF(IE_LT)%F_cos_der
            IF (mpi%master) THEN 
                CALL DUMP_SCALAR(GR_TABLE,IE_LT,"Q_1"//"GT.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_LR,"Q_1"//"GLR.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_LP,"Q_1"//"GP.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_RR,"Q_1"//"GRR.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_RR2,"Q_1"//"GRR2.dat",1)
                IF (GR_TABLE%TF(1)%Nrr>1) THEN
                    CALL DUMP_SCALAR(GR_TABLE,IE_LT,"Q_2"//"GT.dat",2)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LR,"Q_2"//"GLR.dat",2)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LP,"Q_2"//"GP.dat",2)
                    CALL DUMP_SCALAR(GR_TABLE,IE_RR,"Q_2"//"GRR.dat",2)
                ENDIF
                IF (GR_TABLE%TF(1)%Nrr>2) THEN
                    CALL DUMP_SCALAR(GR_TABLE,IE_LT,"Q_3"//"GT.dat",3)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LR,"Q_3"//"GLR.dat",3)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LP,"Q_3"//"GP.dat",3)
                    CALL DUMP_SCALAR(GR_TABLE,IE_RR,"Q_3"//"GRR.dat",3)
                ENDIF
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_A2A_COMPONENTS_LATERALLY(A2A_OP)
        USE DEBUG_UTILITIES
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER(C_INT64_T) :: cells(A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(A2A_OP%IE_OP%TN_rr,&
            A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: A2A_OP%IE_OP%mpi%comm_size)

        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK,   I2, I_kind, K_chunk, L_chunk
        INTEGER :: pack_shifts(A2A_TT:A2A_PR_T)

        INTEGER :: I_nan

        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA2
        TYPE(INTEGRATION_NODES_GRID) :: INT_GRID_LAT
        INTEGER :: Ng_max_theta, Ng_max_phi, Ng_t, Ng_p

        TYPE( TIMER_COUNTER)  :: T_COUNT(3)
        REAL(DP) :: TT(4)
        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(A2A_OP%IE_OP%mpi%comm_size)
        INTEGER :: N_req
        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi )

            Ng_max_theta= MAX(A2A_OP%IE_OP%Ng_theta, MAXVAL(GR_TABLE%Q_NNodes))
            Ng_max_phi= MAX(A2A_OP%IE_OP%Ng_phi, MAXVAL(GR_TABLE%Q_NNodes))

            INT_GRID_LAT=ALLOCATE_INTEGRATION_NODES_GRID(&
                GRID%Nphi, GRID%thetas, Ng_max_phi, Ng_max_theta, .TRUE.)

            CALL  CHECK_MEM("AFTER GAUSS NODES PREPARATIONS", A2A_OP%IE_OP%MPI)

            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))

                A2A_OP%G_lin=C_ZERO
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))
                A2A_OP%G_sq=C_ZERO
            ELSE
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))

            ENDIF

            CALL  CHECK_MEM("BEFORE INTEGRATION", A2A_OP%IE_OP%MPI)

            H_SIN_DTHETA=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta2, &
                MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)
            H_SIN_DTHETA2=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta2, &
                MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)

            pack_shifts=PREPARE_PACK_SHIFTS(Nr)

            T_COUNT(:)%T=R_ZERO
            T_COUNT(:)%N=0
            N_req=-1
            DO I_kind=1, SIZE(TABLE%L_MAP%counters)
                CALL PRINTF_LOG("Kind start: ", I_kind)
                K_chunk=1
                IF (I_kind==1) THEN
                    Ng_p=A2A_OP%IE_OP%Ng_phi
                    Ng_t=Ng_max_theta
                ELSE
                    Ng_t=GR_TABLE%Q_NNodes(I_kind)
                    Ng_p=GR_TABLE%Q_NNodes(I_kind)
                ENDIF
                CALL CALCULATE_PHI_WEIGHTS_NODES(GRID%dphi, GRID%Nphi, &
                    Ng_p, I_kind==1, INT_GRID_LAT%WN_phi) 

                CALL CALCULATE_THETA_WEIGHTS_NODES(GRID%thetas, &
                    Ng_t, I_kind==1, INT_GRID_LAT%WN_theta)

                CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
                IF (I_kind==1) THEN
                    CHUNKS_N: DO WHILE (K_chunk>0)
                        CALL START_TIMER(T_COUNT(1)) 
                        CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                            I_kind, K_chunk, cells, L_chunk, shifts)
                        CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
                        CALL STOP_TIMER(T_COUNT(1)) 
                        CALL START_TIMER(T_COUNT(2)) 
                        IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N
                        !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I2, J) 
                        !$OMP  DO SCHEDULE(GUIDED) 
                        DO KK=1, L_chunk
                            CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                                Itheta_r, I2, J)
#ifndef full_performance
                            IF (J /= I_kind) THEN
                                PRINT*, " ??? A2A",  J, I_kind, K_chunk
                                STOP
                            ENDIF
#endif
                            tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                                &NR, GRID, INT_GRID_LAT, INT_GRID_LAT, GR_TABLE,&
                                Iphi-1, Itheta_s, Itheta_r,&
                                H_SIN_DTHETA, H_SIN_DTHETA2, I_kind)
                        ENDDO

                        !$OMP END DO
                        !$OMP END PARALLEL 
                        
                        CALL STOP_TIMER(T_COUNT(2)) 
                        CALL START_TIMER(T_COUNT(3))
                        CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, pack_shifts, GRID, TABLE, mpi, &
                            & I_kind, K_chunk, tensor_elems, shifts,  A2A_OP%G_lin, A2A_OP%G_sq, &
                            REQUESTS_SENDER, N_req)
                        CALL STOP_TIMER(T_COUNT(3)) 
                    ENDDO CHUNKS_N
                ELSE
                    CHUNKS_N_2: DO WHILE (K_chunk>0) 

                        CALL START_TIMER(T_COUNT(1)) 
                        CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                            I_kind, K_chunk, cells, L_chunk, shifts)
                        CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
                        CALL STOP_TIMER(T_COUNT(1))

                        CALL START_TIMER(T_COUNT(2)) 
                        IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N_2
                        !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I2, J) 
                        !$OMP  DO SCHEDULE(GUIDED) 
                        DO KK=1, L_chunk
                            CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                                Itheta_r, I2, J)

                            tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                                &NR, GRID, INT_GRID_LAT, INT_GRID_LAT, GR_TABLE,&
                                Iphi-1, Itheta_s, Itheta_r,&
                                H_SIN_DTHETA2)
                        ENDDO

                        !$OMP END DO
                        !$OMP END PARALLEL 
                        CALL STOP_TIMER(T_COUNT(2)) 

                        CALL START_TIMER(T_COUNT(3)) 

                        CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, pack_shifts, GRID, TABLE, mpi, &
                            & I_kind, K_chunk, tensor_elems, shifts,  A2A_OP%G_lin, A2A_OP%G_sq, &
                            REQUESTS_SENDER, N_req)

                        CALL STOP_TIMER(T_COUNT(3)) 
                    ENDDO CHUNKS_N_2
                ENDIF
                CALL PRINTF_LOG("Kind done: ", I_kind)
                TT=[T_COUNT(:)%T, SUM(T_COUNT(:)%T)]
                CALL PRINTF_LOG("Timers: ", TT )
                T_COUNT(:)%T=R_ZERO
                T_COUNT(:)%N=0
            ENDDO

            CALL DEALLOCATE_SCALARS(A2A_OP)
            CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
            A2A_OP%IE_OP%IS_COMPUTED=.TRUE.
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_A2A_COMPONENTS_LATERALLY_2(A2A_OP)
        USE DEBUG_UTILITIES
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER(C_INT16_T) :: cells(4, A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(A2A_OP%IE_OP%TN_rr,&
            A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: A2A_OP%IE_OP%mpi%comm_size)

        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK,   I2, I_kind, chunk_start, chunk_end, L_chunk
        INTEGER :: pack_shifts(A2A_TT:A2A_PR_T)

        INTEGER :: I_nan

        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA2
        TYPE(INTEGRATION_NODES_GRID) :: INT_GRID_LAT
        INTEGER :: Ng_max_theta, Ng_max_phi, Ng_t, Ng_p

        TYPE( TIMER_COUNTER)  :: T_COUNT(3)
        REAL(DP) :: TT(4)
        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(A2A_OP%IE_OP%mpi%comm_size)
        INTEGER :: N_req
        LOGICAL :: IS_DEPLETED
        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi )

            Ng_max_theta= MAX(A2A_OP%IE_OP%Ng_theta, MAXVAL(GR_TABLE%Q_NNodes))
            Ng_max_phi= MAX(A2A_OP%IE_OP%Ng_phi, MAXVAL(GR_TABLE%Q_NNodes))

            INT_GRID_LAT=ALLOCATE_INTEGRATION_NODES_GRID(&
                GRID%Nphi, GRID%thetas, Ng_max_phi, Ng_max_theta, .TRUE.)

            CALL  CHECK_MEM("AFTER GAUSS NODES PREPARATIONS", A2A_OP%IE_OP%MPI)

            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))

                A2A_OP%G_lin=C_ZERO
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))
                A2A_OP%G_sq=C_ZERO
            ELSE
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))

            ENDIF

            CALL  CHECK_MEM("BEFORE INTEGRATION", A2A_OP%IE_OP%MPI)

            H_SIN_DTHETA=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta2, &
                MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)
            H_SIN_DTHETA2=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta2, &
                MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)

            pack_shifts=PREPARE_PACK_SHIFTS(Nr)

            T_COUNT(:)%T=R_ZERO
            T_COUNT(:)%N=0
            N_req=-1
            chunk_start=1

                T_UNPACK(:)%T=0
            DO I_kind=1, SIZE(TABLE%L_MAP%counters)
                IS_DEPLETED=.FALSE.
                CALL PRINTF_LOG("Kind start: ", I_kind)
                IF (I_kind==1) THEN
                    Ng_p=A2A_OP%IE_OP%Ng_phi
                    Ng_t=Ng_max_theta
                ELSE
                    Ng_t=GR_TABLE%Q_NNodes(I_kind)
                    Ng_p=GR_TABLE%Q_NNodes(I_kind)
                ENDIF

                CALL CALCULATE_PHI_WEIGHTS_NODES(GRID%dphi, GRID%Nphi, &
                    Ng_p, I_kind==1, INT_GRID_LAT%WN_phi) 

                CALL CALCULATE_THETA_WEIGHTS_NODES(GRID%thetas, &
                    Ng_t, I_kind==1, INT_GRID_LAT%WN_theta)

                CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)


                CHUNKS_N_2_1: DO
                    CALL START_TIMER(T_COUNT(1))

                    CALL PREPARE_INPUT_FOR_INTEGRATION_2(TABLE, mpi,&
                        I_kind, chunk_start, chunk_end, shifts, cells, L_chunk, IS_DEPLETED)

                    CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

                    CALL STOP_TIMER(T_COUNT(1)) 

                    IF (IS_DEPLETED) EXIT CHUNKS_N_2_1

                    CALL START_TIMER(T_COUNT(2))

                    !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I2, J) 
                    !$OMP  DO SCHEDULE(GUIDED) 
                    DO KK=1, L_chunk
                        CALL UNPACK_GRID_COORDS_2(cells(:,KK), Iphi, Itheta_s,&
                            Itheta_r, J)

                        IF (I_kind==1) THEN
                            tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                                &NR, GRID, INT_GRID_LAT, INT_GRID_LAT, GR_TABLE,&
                                Iphi-1, Itheta_s, Itheta_r,&
                                H_SIN_DTHETA, H_SIN_DTHETA2, I_kind)
                        ELSE
                            tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                                &NR, GRID, INT_GRID_LAT, INT_GRID_LAT, GR_TABLE,&
                                Iphi-1, Itheta_s, Itheta_r,&
                                H_SIN_DTHETA2)
                        ENDIF
                    ENDDO

                    !$OMP END DO
                    !$OMP END PARALLEL 

                    CALL STOP_TIMER(T_COUNT(2))

                    CALL START_TIMER(T_COUNT(3))

                    CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION_2(Nr, pack_shifts, GRID, TABLE, mpi, &
                        & I_kind,  tensor_elems, shifts, chunk_start, chunk_end, A2A_OP%G_lin, A2A_OP%G_sq, &
                        REQUESTS_SENDER, N_req)

                    CALL STOP_TIMER(T_COUNT(3)) 
                ENDDO CHUNKS_N_2_1

                CALL PRINTF_LOG("Kind done: ", I_kind)
                TT=[T_COUNT(:)%T, SUM(T_COUNT(:)%T)]
                !CALL PRINTF_LOG("Timers: ", TT )
                PRINT*, mpi%me, "||", TT
                PRINT*, mpi%me, "||", T_UNPACK(:)%T
                T_COUNT(:)%T=R_ZERO
                T_COUNT(:)%N=0
                T_UNPACK(:)%T=0
            ENDDO

            CALL DEALLOCATE_SCALARS(A2A_OP)
            CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
            A2A_OP%IE_OP%IS_COMPUTED=.TRUE.
        ENDASSOCIATE
    ENDSUBROUTINE



    SUBROUTINE CALC_FFT_A2A(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        ASSOCIATE(G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq, &
                IE_OP=>A2A_OP%IE_OP, FFT_calc=>A2A_OP%IE_OP%FFT_calc )
            IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_lin(:,:,P_A2A_TT)) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_lin(:,:,P_A2A_PP)) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_lin(:,:,P_A2A_RR))

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_sq(:,:,:,P_A2A_TP)) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_sq(:,:,:,P_A2A_TR))

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_sq(:,:,:,P_A2A_PR))
            ELSE
                CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%L, &
                    FFT_calc, FFT_FWD, SET_SYMM) 

                CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%L,&
                    FFT_calc, FFT_FWD, SET_SYMM) 

                CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%L,&
                    FFT_calc, FFT_FWD, SET_SYMM)

                CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%Ns2, &
                    FFT_calc, FFT_FWD, SET_ASYM) 

                CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%Ns2, &
                    FFT_calc, FFT_FWD, SET_SYMM)

                CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%Ns2, &
                    FFT_calc, FFT_FWD, SET_ASYM) 
            ENDIF
            IE_OP%FFT_IS_DONE=.TRUE.
        ENDASSOCIATE
    ENDSUBROUTINE


    FUNCTION TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2) RESULT(RES)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: Ir1, Ir2, It1, It2
        REAL(DP)::RES
        RES=A2A_OP%sq_v_r(Ir1)*A2A_OP%sq_v_lat(It1)*&
            A2A_OP%sq_v_r(Ir2)*A2A_OP%sq_v_lat(It2)
        !        PRINT*, "NN", RES
        !        RES=RES**2
        RES=R_ONE
    ENDFUNCTION




    FUNCTION AT_THIS_PROC(I, bnd) RESULT(RES)
        INTEGER, INTENT(IN):: I
        INTEGER, INTENT(IN) :: bnd(2)
        LOGICAL :: RES
        RES= I>=bnd(1) .AND. I<=bnd(2)
    ENDFUNCTION


    SUBROUTINE DUMP_TENSOR_COMPONENT_A2A(A2A_OP, I_cmp,  fname)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname

        CHARACTER(len=:), ALLOCATABLE::full_path
        COMPLEX(DP), ALLOCATABLE :: G_tmp(:,:,:,:,:)

        full_path=fname

        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                mpi=>A2A_OP%IE_OP%mpi)
            ALLOCATE(G_tmp(IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta,  Nphi_op(1):Nphi_op(2)))
            CALL UNPACK_A2A_CMP(A2A_OP, I_cmp, G_tmp)
            CALL DUMP_ARRAY(G_tmp, mpi, full_path)
            DEALLOCATE(G_tmp)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE LOAD_TENSOR_COMPONENT_A2A(A2A_OP, I_cmp,  fname, dir)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        CHARACTER(len=*), OPTIONAl, INTENT(IN) :: dir

        CHARACTER(len=:), ALLOCATABLE::full_path
        COMPLEX(DP), ALLOCATABLE :: G_tmp(:,:,:,:,:)

        IF (.NOT. PRESENT(dir) ) THEN
            full_path=fname
        ELSE
            full_path=trim(dir)//"/"//fname
        ENDIF
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                mpi=>A2A_OP%IE_OP%mpi)
            ALLOCATE(G_tmp(IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta,  Nphi_op(1):Nphi_op(2)))
            CALL LOAD_ARRAY(full_path, mpi, G_tmp)
            CALL PACK_A2A_CMP(A2A_OP, I_cmp, G_tmp)
            DEALLOCATE(G_tmp)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE LOAD_WHOLE_A2A_TENSOR(A2A_OP, tag, dir)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        CHARACTER(len=*), INTENT(IN) :: tag
        CHARACTER(len=*), INTENT(IN):: dir

        IF (ALLOCATED(A2A_OP%G_lin)) DEALLOCATE(A2A_OP%G_lin)
        IF (ALLOCATED(A2A_OP%G_sq)) DEALLOCATE(A2A_OP%G_sq)

        ASSOCIATE( Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc &
                )

            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))

                A2A_OP%G_lin=C_ZERO
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))
                A2A_OP%G_sq=C_ZERO
            ELSE
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))

            ENDIF
        ENDASSOCIATE

        CALL LOAD_TENSOR_COMPONENT_A2A(A2A_OP, A2A_TT,  "G_THETA_THETA_"//tag//".bin", dir)
        CALL LOAD_TENSOR_COMPONENT_A2A(A2A_OP, A2A_TP,  "G_THETA_PHI_"//tag//".bin", dir)
        CALL LOAD_TENSOR_COMPONENT_A2A(A2A_OP, A2A_TR,  "G_THETA_R_"//tag//".bin", dir)

        CALL LOAD_TENSOR_COMPONENT_A2A(A2A_OP, A2A_PP,  "G_PHI_PHI_"//tag//".bin", dir)
        CALL LOAD_TENSOR_COMPONENT_A2A(A2A_OP, A2A_PR,  "G_PHI_R_"//tag//".bin", dir)
        CALL LOAD_TENSOR_COMPONENT_A2A(A2A_OP, A2A_RR,  "G_R_R_"//tag//".bin", dir)

        A2A_OP%IE_OP%IS_COMPUTED=.TRUE.
        CALL LOGGER("A2A TENSORS WITH TAG: "//tag//" were loaded from "//dir)
    ENDSUBROUTINE

    SUBROUTINE DUMP_WHOLE_A2A_TENSOR(A2A_OP, tag, out_dir)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        CHARACTER(len=*), INTENT(IN) :: tag
        CHARACTER(len=*), INTENT(IN) :: out_dir

        CHARACTER(len=MAX(1, LEN_TRIM(out_dir))+1):: path


        IF (out_dir=="") THEN
            path="./"
        ELSE
            path=TRIM(out_dir)//"/"
        ENDIF
        

        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TT, path//"G_THETA_THETA_"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TP, path//"G_THETA_PHI_"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TR, path//"G_THETA_R_"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_PP, path//"G_PHI_PHI_"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_PR, path// "G_PHI_R_"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_RR, path//"G_R_R_"//tag//".bin")
    ENDSUBROUTINE


    SUBROUTINE LOAD_TENSOR_COMPONENT_A2A_OLD(A2A_OP, I_cmp,  fname, dir)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        CHARACTER(len=*), INTENT(IN):: fname
        CHARACTER(len=*), INTENT(IN), OPTIONAL ::dir
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), ALLOCATABLE :: G_chunk(:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: G_symm(:,:)
        COMPLEX(DP), ALLOCATABLE :: G_nsymm(:, :,:)
        INTEGER :: loc_sizes(A2A_OP%IE_OP%mpi%comm_size)
        INTEGER :: K, Ndims(5), Ndims_A2A(5) 
        INTEGER :: U
        INTEGER :: I, N, L, J_cmp
        LOGICAL :: symm_cmp

        CALL GET_PACKED_INDEX(I_cmp, J_cmp, symm_cmp)

        ASSOCIATE(mpi=>A2A_OP%IE_OP%mpi, IE_OP=>A2A_OP%IE_OP)
            Ndims_A2A=[IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta,  IE_OP%GRID_LAT%Nphi ]
            IF (mpi%master) THEN 
                IF (PRESENT(dir)) THEN 
                    U=OPEN_FOR_BINARY_READ(dir, fname)
                ELSE
                    U=OPEN_FOR_BINARY_READ(fname=fname)
                ENDIF

                READ(UNIT=U) K
                IF (K /= SIZE(Ndims)) THEN
                    CALL LOGGER_ERROR("INCONSISTENT TENSOR SIZES!")
                    STOP
                ENDIF
                READ(UNIT=U) Ndims
                IF ( ANY( Ndims /= Ndims_A2A ) ) THEN
                    CALL LOGGER_ERROR("INCONSISTENT TENSOR SHAPES!")
                    PRINT*, Ndims
                    PRINT*, Ndims_A2A
                    STOP
                ENDIF
                loc_sizes=GET_SUB_ARRAYS_LENGTHS(IE_OP%GRID_LAT%Nphi, mpi%comm_size)
                ALLOCATE(G_chunk(IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                    IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta, MAXVAL(loc_sizes)))
                IF (symm_cmp) THEN 
                    ALLOCATE(G_symm(A2A_OP%L, MAXVAL(loc_sizes)))
                    N=A2A_OP%L
                ELSE
                    ALLOCATE(G_nsymm(A2A_OP%Ns, A2A_OP%Ns, MAXVAL(loc_sizes)))
                    N=A2A_OP%Ns*A2A_OP%Ns
                ENDIF

                DO I=0, mpi%comm_size-1
                    L=loc_sizes(I+1)
                    IF (L>0) THEN
                        READ(UNIT=U) G_chunk(:,:,:,:,1:L)
                        IF (symm_cmp) THEN
                            CALL PACK_SYMM_CMP(A2A_OP, G_chunk, G_symm(:, 1:L))
                        ELSE
                            CALL PACK_NSYMM_CMP(A2A_OP, G_chunk, G_nsymm(:,:, 1:L))
                        ENDIF
                        IF (I/=mpi%me) THEN
                            IF (symm_cmp) THEN
                                CALL SEND_ARRAY(G_symm(:, 1:L), mpi, I, I)
                            ELSE
                                CALL SEND_ARRAY(G_nsymm(:, :, 1:L), mpi, I, I)
                            ENDIF
                        ELSE
                            IF (symm_cmp) THEN
                                A2A_OP%G_lin(:,:, J_cmp)=G_symm(:, 1: L)
                            ELSE
                                A2A_OP%G_sq(:,:,:, J_cmp)=G_nsymm(:, :, 1: L)
                            ENDIF
                        ENDIF
                    ENDIF
                ENDDO
                IF (ALLOCATED(G_symm)) DEALLOCATE(G_symm)
                IF (ALLOCATED(G_nsymm)) DEALLOCATE(G_nsymm)
                CLOSE(U)

            ELSEIF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
                IF (symm_cmp) THEN
                    CALL RECIEVE_ARRAY(mpi, mpi%master_proc, mpi%me, A2A_OP%G_lin(:,:, J_cmp))
                ELSE
                    CALL RECIEVE_ARRAY(mpi, mpi%master_proc, mpi%me, A2A_OP%G_sq(:, :,:, J_cmp))
                ENDIF
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PACK_A2A_CMP(A2A_OP, I_cmp, G_in)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:,:)
        INTEGER  :: J_cmp
        LOGICAL  :: symm_cmp
        CALL GET_PACKED_INDEX(I_cmp, J_cmp, symm_cmp)
        IF (symm_cmp) THEN
            CALL SET_SYMM_CMP(A2A_OP, J_cmp, G_in)
        ELSE
            CALL SET_NSYMM_CMP(A2A_OP, J_cmp, G_in)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE UNPACK_A2A_CMP(A2A_OP, I_cmp, G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:, :,:,:)
        INTEGER  :: J_cmp
        LOGICAL  :: symm_cmp
        CALL GET_PACKED_INDEX(I_cmp, J_cmp, symm_cmp)
        IF (symm_cmp) THEN
            CALL UNPACK_SYMM_CMP(A2A_OP, J_cmp, G_out)
        ELSE
            CALL UNPACK_NSYMM_CMP(A2A_OP, J_cmp, G_out)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PACK_SYMM_CMP(A2A_OP, G_in, G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:,:)
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2, J
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq)
            DO Iphi=1, SIZE(G_out,2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, It1
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta

                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                G_out(J, Iphi)=G_in(Ir2, Ir1, It1, It2, Iphi)*v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_SYMM_CMP(A2A_OP, I_cmp, G_in)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2, J
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, It1
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta

                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)

                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                G_lin(J, Iphi, I_cmp)=G_in(Ir2, Ir1, It1, It2, Iphi)*v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE UNPACK_SYMM_CMP(A2A_OP, I_cmp,  G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2, J
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1,  IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta

                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                G_out(Ir2, Ir1, It1, It2, Iphi)=G_lin(J, Iphi, I_cmp)/v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PACK_NSYMM_CMP(A2A_OP, G_in, G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:,:)
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:,:)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq)
            DO Iphi=1, SIZE(G_out,3)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta
                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                G_out(J1, J2, Iphi)=G_in(Ir2, Ir1, It1, It2, Iphi)*v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_NSYMM_CMP(A2A_OP, I_cmp, G_in)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta
                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                G_sq(J1, J2, Iphi, I_cmp)=G_in(Ir2, Ir1, It1, It2, Iphi)*v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE UNPACK_NSYMM_CMP(A2A_OP, I_cmp, G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                 G_sq=>A2A_OP%G_sq)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta
                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                               G_out(Ir2, Ir1, It1, It2, Iphi)= G_sq(J1, J2, Iphi, I_cmp)/v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GET_PACKED_INDEX(I_cmp, J_cmp, symm_cmp)
        INTEGER, INTENT(IN) :: I_cmp
        INTEGER, INTENT(OUT) :: J_cmp
        LOGICAL, INTENT(OUT) :: symm_cmp
        SELECTCASE (I_cmp)
            CASE (A2A_TT)
                J_cmp=P_A2A_TT; symm_cmp=.TRUE.
            CASE (A2A_TP)
                J_cmp=P_A2A_TP; symm_cmp=.FALSE.
            CASE (A2A_TR)
                J_cmp=P_A2A_TR; symm_cmp=.FALSE.
            CASE (A2A_PP)
                J_cmp=P_A2A_PP; symm_cmp=.TRUE.
            CASE (A2A_PR)
                J_cmp=P_A2A_PR; symm_cmp=.FALSE.
            CASE (A2A_RR)
                J_cmp=P_A2A_RR; symm_cmp=.TRUE.
            CASE DEFAULT
                CALL LOGGER_ERROR("INCONSISTENT TENSOR COMPONENT!")
                CALL FINALIZE_GEMMIE()
                STOP 222
        ENDSELECT
    ENDSUBROUTINE
ENDMODULE 

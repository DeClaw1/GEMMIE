MODULE  A2A_OPERATOR_MODULE

#ifdef USE_OPEN_ACC
#undef USE_OPEN_ACC
#endif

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
    USE FFT_CTL_MODULE

    USE CTL_TYPES_MODULE
    USE Distributed_IO_Module
    USE  CHECK_MEMORY
    USE ARRAYS_UTILITIES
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

    INTERFACE FFT_CURRENTS_FORWARD
        MODULE PROCEDURE FFT_CURRENTS_FORWARD_A2A
    ENDINTERFACE

    INTERFACE FFT_CURRENTS_BACKWARD
        MODULE PROCEDURE FFT_CURRENTS_BACKWARD_A2A
    ENDINTERFACE



    PUBLIC :: OPERATOR_D2D_MATCH
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_A2A
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY

    PUBLIC ::  DUMP_TENSOR_COMPONENT, LOAD_TENSOR_COMPONENT
    PUBLIC ::  LOAD_WHOLE_A2A_TENSOR, DUMP_WHOLE_A2A_TENSOR
    PUBLIC :: CALC_FFT_OF_TENSOR
    PUBLIC :: FFT_CURRENTS_FORWARD_A2A, FFT_CURRENTS_BACKWARD_A2A
CONTAINS

    SUBROUTINE PREPARE_OPERATOR_A2A(run_data,  mpi, A2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH), INTENT(OUT) :: A2A_OP

        INTEGER :: Nr,  Nt

        CALL PREPARE_OPERATOR(run_data, run_data%SPH_Anomaly,&
            VOLUME_RECVS, mpi, A2A_OP%IE_OP)

        A2A_OP%USE_ONLY_LATERAL_PART=run_data%cpt%use_only_lat   


        Nt=A2A_OP%IE_OP%GRID_LAT%Ntheta
        Nr=A2A_OP%IE_OP%Domain%Nr
        A2A_OP%IE_OP%TENSOR_TYPE=IE_KERNEL
        A2A_OP%IE_OP%TN_rr=5*((Nr*(Nr+1))/2)+4*Nr**2

        A2A_OP%L=((Nr*Nt+1)*(Nr*Nt))/2
        A2A_OP%Ns=Nr*Nt
        A2A_OP%Ns2=A2A_OP%Ns**2
        
        CALL ALLOCATE_A2A_COMPONENTS(A2A_OP, .TRUE.)

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(run_data%cpt%STEP_POW, A2A_OP%IE_OP)

        IF (ALLOCATED(A2A_OP%sq_sigb)) DEALLOCATE(A2A_OP%sq_sigb)
        IF (ALLOCATED(A2A_OP%siga))   DEALLOCATE(A2A_OP%siga)
        IF (ALLOCATED(A2A_OP%sq_v_r)) DEALLOCATE(A2A_OP%sq_v_r)
        IF (ALLOCATED(A2A_OP%sq_v_lat)) DEALLOCATE(A2A_OP%sq_v_lat)

        ALLOCATE(A2A_OP%sq_sigb(Nr))
        ALLOCATE(A2A_OP%sq_v_r(Nr))
        ALLOCATE(A2A_OP%sq_v_lat(Nt))



        A2A_OP%sq_v_lat=SQRT(A2A_OP%IE_OP%GRID_LAT%elem_sq)
        
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_A2A(run_data, I_source, A2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER:: Ir_s, Jr_s
        INTEGER :: Nr_chunk_size 

        ASSOCIATE(bkg=>A2A_OP%IE_OP%bkg, Anomaly=>A2A_OP%IE_OP%Domain,&
                Nterms=>A2A_OP%IE_OP%Nterms, mpi=>A2A_OP%IE_OP%mpi,&
                IE_OP=>A2A_OP%IE_OP, GR_TABLE=>A2A_OP%IE_OP%GR_TABLE, &
                SERIES=>A2A_OP%IE_OP%SERIES, &
                freq=>run_data%Sources(I_source)%freq,&
                siga=>run_data%siga, eps=>run_data%eps)


            CALL SET_FREQUENCY_AND_NORMALIZE(freq, Anomaly, bkg)
            
            ALLOCATE(A2A_OP%IE_OP%SERIES(IE_LP:IE_RR2))
            CALL PREALLOCATE_DOUBLE_SERIES(Anomaly, &
                IE_OP%Nterms, mpi, A2A_OP%IE_OP%SERIES) 


            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)

            CALL PRINTF_LOG("RAM consumed by background: ", &
                IE_OP%MEM_COUNTER(MEM_SPEC_OP))
            IF (.NOT. run_data%cpt%only_scalars) THEN
                CALL SET_ANOMALOUS_CONDUCTIVITY(siga, eps, A2A_OP)
            ENDIF
            
            DO Ir_s=1, Anomaly%Nr
                A2A_OP%sq_sigb(Ir_s)=SQRT(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer%sigma)
                A2A_OP%sq_v_r(Ir_s)=SQRT(GET_LAYER_VR(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer))
            ENDDO

            IF ( run_data%Sources(I_source)%load_a2a_tensors) THEN
                CALL DELETE_RADIAL_OPERATOR(A2A_OP%IE_OP%rad_op)
                CALL DEALLOCATE_SERIES(A2A_OP)
                CALL LOAD_WHOLE_A2A_TENSOR(A2A_OP, run_data%Sources(I_source)%tensors_tag,&
                    run_data%Sources(I_source)%tensors_path)
                RETURN
            ENDIF

            CALL  CHECK_MEM("SERIES CALCULATION  FOR A2A HAS BEEN STARTED",&
                A2A_OP%IE_OP%MPI)


            CALL DOUBLE_INTEGRATE_RADIAL(bkg, IE_OP%rad_op, IE_OP%Nterms, &
                mpi, A2A_OP%IE_OP%SERIES) 

            Nr_chunk_size=GET_NRR_MAX_CHUNK(A2A_OP)

            CALL DELETE_RADIAL_OPERATOR(IE_OP%rad_op)

            CALL CALC_MEM_FOR_SERIES(IE_OP)
            CALL PRINTF_LOG("MEMORY FOR SERIES: ",&
                IE_OP%MEM_COUNTER(MEM_SERIES))
            CALL  CHECK_MEM("SERIES FOR A2A HAVE BEEN OBTAINED",&
                A2A_OP%IE_OP%MPI)

            
            IF (run_data%Sources(I_source)%dump_series)&
                CALL DUMP_SERIES_A2A_BIN(A2A_OP)

#ifdef dump_series
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SERIES"
#endif
            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(A2A_OP%IE_OP%SERIES, &
                GR_TABLE, mpi, Nr_chunk_size)

            CALL DEALLOCATE_SERIES(A2A_OP)

            CALL CALC_MEM_FOR_SCALARS(IE_OP)
            CALL PRINTF_LOG("MEMORY FOR SCALARS: ",&
                IE_OP%MEM_COUNTER(MEM_SCALARS))
            IE_OP%MEM_COUNTER(MEM_SERIES)=R_ZERO

            CALL  CHECK_MEM("SCALARS FOR A2A HAVE BEEN OBTAINED ", &
                A2A_OP%IE_OP%MPI)
            
            CALL SET_QS_BY_LAT_CMPS(IE_OP%Q_THRESHOLD, GR_TABLE )
            CALL SET_FIRST_Q_NNODES(IE_OP)

            CALL FINALIZE_DISTRIBUTED_MAPPER_A2A(IE_OP%GRID_LAT,&
                IE_OP%GR_TABLE%Q_SWITCHES,&
                IE_OP%GR_TABLE%TABLE, IE_OP%mpi)


            CALL SHOW_MAPPER_COUNTERS(IE_OP)


            IF (run_data%Sources(I_source)%dump_scalars)&
                CALL DUMP_SCALARS_A2A_BIN(A2A_OP)
            
            IF (run_data%cpt%only_scalars) THEN
                CALL FINALIZE_GEMMIE()
                STOP "DUMP SCALARS"
            ENDIF

            CALL INTEGRATE_A2A_COMPONENTS_LATERALLY(A2A_OP)
            CALL  CHECK_MEM("INTEGRATION FOR A2A HAS BEEN DONE",&
                A2A_OP%IE_OP%MPI)

        END ASSOCIATE
    ENDSUBROUTINE


    FUNCTION GET_NRR_MAX_CHUNK(A2A_OP) RESULT(RES)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: RES
        INTEGER :: N1
        N1=SIZE(A2A_OP%IE_OP%SERIES)

        RES=MAX(FLOOR(A2A_OP%IE_OP%MEM_COUNTER(MEM_SPEC_OP)/&
            N1/A2A_OP%IE_OP%Nterms/R_SIZE_GB/R_TWO),1)

    ENDFUNCTION

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_A2A(siga, eps, A2A_OP )
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        REAL(DP), INTENT(IN) :: eps(:,:,:)

        IF (ALLOCATED(A2A_OP%siga))   DEALLOCATE(A2A_OP%siga)
        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,&
                Nt=>A2A_OP%IE_OP%Domain%Ntheta, &
                Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc,&
                w=>A2A_OP%IE_OP%BKG%w)
            ALLOCATE(A2A_OP%siga(Nr, Nt, &
                Nphi_a(1): Nphi_a(2)))

#ifndef NO_DISPLACEMENT_CURRENTS
            A2A_OP%siga=siga-C_IONE*w*EPS0*eps
#else
            A2A_OP%siga=CMPLX(siga, KIND=DP)
#endif
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_SERIES_A2A( A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER :: Nr1, Nr2, I 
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
            CALL CALC_MEM_FOR_SERIES(A2A_OP%IE_OP)
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_TMP_SERIES_A2A(Nterms,  Nrr, SERIES)
        INTEGER, INTENT(IN) ::Nterms, Nrr
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        INTEGER ::  I 
        
        DO I=IE_LP, IE_RR2
            CALL ALLOCATE_SERIES(Nterms, Nrr, SERIES(I))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_TMP_SERIES_A2A(SERIES)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        INTEGER ::  I 
        
        DO I=IE_LP, IE_RR2
            DEALLOCATE(SERIES(I)%S)
            DEALLOCATE(SERIES(I)%A_CORR)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE DUMP_SERIES_A2A(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: K, I
        CHARACTER (len=2) :: tag
        CHARACTER (len=4), PARAMETER :: S_NAME(4)=["S_LP", "S_LT", "S_LR", "S_RR"]

        ASSOCIATE( SERIES=>A2A_OP%IE_OP%SERIES,&
                mpi=>A2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN
                DO I=IE_LP, IE_RR
                    DO K=1, SIZE(SERIES(I)%S,2) 
                        WRITE(tag,'(I2)') K
                        tag=ADJUSTL(tag)
                        CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:,K), S_NAME(I)//trim(tag)//".dat")
                    ENDDO
                ENDDO

            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_SERIES_A2A_SUM(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: I
        CHARACTER (len=4), PARAMETER :: S_NAME(4)=["S_LP", "S_LT", "S_LR", "S_RR"]

        ASSOCIATE( SERIES=>A2A_OP%IE_OP%SERIES,&
                mpi=>A2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN
                DO I=IE_LP, IE_RR
                    CALL DUMP_ARRAY_CHARACTER(SUM(SERIES(I)%S(:,:),2), S_NAME(I)//"_sum"//".dat")
                ENDDO

            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_SERIES_A2A_BIN(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: I
        CHARACTER (len=4), PARAMETER :: S_NAME(4)=["S_LP", "S_LT", "S_LR", "S_RR"]
        INTEGER :: IERROR
        CHARACTER(len=1024) :: ERR_MSG
        ASSOCIATE( SERIES=>A2A_OP%IE_OP%SERIES,&
                mpi=>A2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN
                DO I=IE_LP, IE_RR
                    CALL DUMP_ARRAY(SERIES(I)%S, S_NAME(I)//".bin", IERROR, ERR_MSG)
                ENDDO

            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALARS_A2A(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: I1, I2, I, J
        CHARACTER (len=5) :: tag
        ASSOCIATE( GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                mpi=>A2A_OP%IE_OP%mpi, Nr=>A2A_OP%IE_OP%Domain%Nr)
            !            PRINT*, GR_TABLE%TF(IE_LT)%F_cos_der
            IF (mpi%master) THEN
                DO I1=1, Nr
                    DO I2=1, I1
                        I=I2+(I1*(I1-1))/2
                        J=I2+(I1-1)*Nr
                        WRITE(tag, '(I1, A1, I1)') I2, "_", I1
                        tag=ADJUSTL(tag)
                        CALL DUMP_SCALAR(GR_TABLE, IE_LT, "Q_"//trim(tag)//"_GT.dat",I)
                        CALL DUMP_SCALAR(GR_TABLE, IE_LR, "Q_"//trim(tag)//"_GLR.dat",J)
                        CALL DUMP_SCALAR(GR_TABLE, IE_LP, "Q_"//trim(tag)//"_GP.dat",I)
                        CALL DUMP_SCALAR(GR_TABLE, IE_RR, "Q_"//trim(tag)//"_GRR.dat",I)
                        CALL DUMP_SCALAR(GR_TABLE, IE_RR2, "Q_"//trim(tag)//"_GRR2.dat",I)
                    ENDDO
                    DO I2=I1+1, Nr
                        WRITE(tag, '(I1, A1, I1)') I2, "_", I1
                        tag=ADJUSTL(tag)
                        J=I2+(I1-1)*Nr
                        CALL DUMP_SCALAR(GR_TABLE, IE_LR, "Q_"//trim(tag)//"_GLR.dat",J)
                    ENDDO
                ENDDO
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALARS_A2A_BIN(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: I1
        CHARACTER (len=4), PARAMETER :: S_NAME(4)=["G_LP", "G_LT", "G_LR", "G_RR"]
        ASSOCIATE( GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                mpi=>A2A_OP%IE_OP%mpi, Nr=>A2A_OP%IE_OP%Domain%Nr)
            !            PRINT*, GR_TABLE%TF(IE_LT)%F_cos_der
            IF (mpi%master) THEN
                DO I1=IE_LP, IE_RR
                        CALL DUMP_SCALAR_BIN(GR_TABLE, I1, S_NAME(I1)//".bin")
                ENDDO
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_A2A_COMPONENTS_LATERALLY(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
#ifdef USE_MPI
        COMPLEX(DP) :: tensor_elems(A2A_OP%IE_OP%TN_rr,&
            A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
#endif
        INTEGER ::   chunk_start, chunk_end
        INTEGER ::  I_kind
        TYPE (LATERAL_INTEGRATION_UTILITIES_CONTAINER) :: INT_UTILS
        INTEGER :: Ng_t, Ng_p

        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(A2A_OP%IE_OP%mpi%comm_size)
        INTEGER :: N_req
        INTEGER :: G_LIN_BNDS(3,2), G_SQ_BNDS(4,2)

        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi,&
                min_chunk=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%min_chunk,&
                coords=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords)
                
            CALL BARRIER(A2A_OP)


            INT_UTILS%INT_GRID_LAT=ALLOCATE_INTEGRATION_NODES_GRID(&
                GRID%Nphi, GRID%thetas,&
                GR_TABLE%Q_NNodes(1), GR_TABLE%Q_NNodes(1), .TRUE.)
            CALL ALLOCATE_A2A_COMPONENTS(A2A_OP, .FALSE.)


            INT_UTILS%H_SIN_DTHETA=INIT_CACHED_DTHETA_SINES_ARRAY(&
                MIN(GRID%Ntheta2,  MAX_SIN_DTHETA_CACHE_SIZE),&
                SIN_DTHETA_MAX_NODES_N,  GR_TABLE%Q_NNodes(1))

            INT_UTILS%H_SIN_DTHETA2=INIT_CACHED_DTHETA_SINES_ARRAY(&
                MIN(GRID%Ntheta2, MAX_SIN_DTHETA_CACHE_SIZE),&
                SIN_DTHETA_MAX_NODES_N,  GR_TABLE%Q_NNodes(1))


            CALL  CHECK_MEM("BEFORE INTEGRATION", A2A_OP%IE_OP%MPI)

            INT_UTILS%pack_shifts=PREPARE_PACK_SHIFTS(Nr)
            N_req=-1
            chunk_start=1

            DO I_kind=1, SIZE(TABLE%L_MAP%counters)
                Ng_t=GR_TABLE%Q_NNodes(I_kind)
                Ng_p=GR_TABLE%Q_NNodes(I_kind)

                CALL CALCULATE_PHI_WEIGHTS_NODES(GRID%dphi, GRID%Nphi, &
                    Ng_p, I_kind==1, INT_UTILS%INT_GRID_LAT%WN_phi) 

                CALL CALCULATE_THETA_WEIGHTS_NODES(GRID%thetas, &
                    Ng_t, I_kind==1, INT_UTILS%INT_GRID_LAT%WN_theta)

                CALL INTEGRATE_A2A_COMPONENTS_LATERALLY_SINGLE_KIND_SERIAL(A2A_OP,&
                    I_kind, INT_UTILS, chunk_start, chunk_end)

#ifdef USE_MPI
                CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

                CALL INTEGRATE_A2A_COMPONENTS_LATERALLY_SINGLE_KIND_DISTRIBUTED(A2A_OP,&
                    I_kind, INT_UTILS,  chunk_start, chunk_end, tensor_elems, &
                    N_req, REQUESTS_SENDER)
#endif
                CALL PRINTF_LOG("Kind done: ", I_kind)
                CALL CHECK_AG_K(mpi)

            ENDDO
            CALL DETACH_BUFF()

            CALL DEALLOCATE_SCALARS(A2A_OP)
            CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
            A2A_OP%IE_OP%IS_COMPUTED=.TRUE.
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_A2A_COMPONENTS(A2A_OP, TEST)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        LOGICAL, INTENT(IN) :: TEST

        INTEGER :: G_LIN_BNDS(3,2), G_SQ_BNDS(4,2)

        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi,&
                min_chunk=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%min_chunk,&
                coords=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords)

            CALL BARRIER(A2A_OP)

            CALL  CHECK_MEM("BEFORE TENSORS ALLOCATION", A2A_OP%IE_OP%MPI)

            G_LIN_BNDS(:,1)=[1, Nphi_op(1), P_A2A_TT]
            G_LIN_BNDS(:,2)=[A2A_OP%L, Nphi_op(2), P_A2A_RR]

            G_SQ_BNDS(:,1)=[1, 1, Nphi_op(1), P_A2A_TT]
            G_SQ_BNDS(:,2)=[A2A_OP%Ns, A2A_OP%Ns, Nphi_op(2), P_A2A_RR]

            CALL REALLOCATE_IF_SHAPE_DIFFERENT(A2A_OP%G_lin, G_LIN_BNDS)
            CALL REALLOCATE_IF_SHAPE_DIFFERENT(A2A_OP%G_sq, G_SQ_BNDS)
            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                A2A_OP%G_lin=C_ZERO
                A2A_OP%G_sq=C_ZERO
            ENDIF
        END ASSOCIATE
        IF (TEST) THEN
            IF (ALLOCATED(A2A_OP%G_lin)) DEALLOCATE(A2A_OP%G_lin)
            IF (ALLOCATED(A2A_OP%G_sq)) DEALLOCATE(A2A_OP%G_sq)
        ENDIF
#ifdef check_G_mem
        PRINT*, A2A_OP%IE_OP%mpi%me, SIZE(A2A_OP%G_lin), SIZE(A2A_OP%G_sq)
#endif
        CALL  CHECK_MEM("AFTER TENSORS ALLOCATION", A2A_OP%IE_OP%MPI)
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_A2A_COMPONENTS_LATERALLY_SINGLE_KIND_SERIAL(A2A_OP,&
        I_kind, INT_UTILS,  chunk_start, chunk_end)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_kind

        TYPE (LATERAL_INTEGRATION_UTILITIES_CONTAINER), INTENT(INOUT) :: INT_UTILS
        INTEGER, INTENT(INOUT) :: chunk_start, chunk_end
        
        COMPLEX(DP) :: tensor_elems_loc(A2A_OP%IE_OP%TN_rr, 1)

        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK 
        INTEGER ::  I_kind2


        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi,&
                min_chunk=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%min_chunk,&
                coords=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords)


            !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, J, I_kind2, tensor_elems_loc) 
            !$OMP  DO SCHEDULE(GUIDED) 
            DO KK=0, min_chunk(I_kind)-1
                J=chunk_start+KK
                CALL UNPACK_GRID_COORDS_2(coords(:, J), Iphi, Itheta_s,&
                    Itheta_r, I_kind2)

                IF (I_kind==1) THEN
                    tensor_elems_loc(:, 1) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                        &NR, GRID, INT_UTILS%INT_GRID_LAT, INT_UTILS%INT_GRID_LAT, GR_TABLE,&
                        Iphi-1, Itheta_s, Itheta_r,&
                        INT_UTILS%H_SIN_DTHETA, INT_UTILS%H_SIN_DTHETA2, I_kind)
                ELSE
                    tensor_elems_loc(:, 1) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                        &NR, GRID,  INT_UTILS%INT_GRID_LAT, GR_TABLE,&
                        Iphi-1, Itheta_s, Itheta_r,&
                        INT_UTILS%H_SIN_DTHETA2)
                ENDIF

                CALL LOCAL_REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, INT_UTILS%pack_shifts,&
                    GRID, TABLE, tensor_elems_loc,  J, J, A2A_OP%G_lin, A2A_OP%G_sq)
            ENDDO

            !$OMP END DO
            !$OMP END PARALLEL 

            chunk_end=TABLE%L_MAP%kind_shifts_loc(I_kind)-1
            chunk_start=chunk_end+1
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_A2A_COMPONENTS_LATERALLY_SINGLE_KIND_DISTRIBUTED(A2A_OP,&
            I_kind, INT_UTILS,  chunk_start, chunk_end, tensor_elems, N_req, REQUESTS_SENDER)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_kind
        TYPE (LATERAL_INTEGRATION_UTILITIES_CONTAINER), INTENT(INOUT) :: INT_UTILS
        INTEGER, INTENT(INOUT) :: chunk_start, chunk_end
        COMPLEX(DP), INTENT(INOUT) :: tensor_elems(A2A_OP%IE_OP%TN_rr,&
            A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        INTEGER(MPI_CTL_KIND), INTENT(INOUT) :: REQUESTS_SENDER(A2A_OP%IE_OP%mpi%comm_size)
        INTEGER, INTENT(INOUT) :: N_req

        INTEGER(COORDS_KIND) :: cells(4, A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: A2A_OP%IE_OP%mpi%comm_size)

        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  KK, L_chunk 
        INTEGER ::  I_kind2
        LOGICAL :: IS_DEPLETED

        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi,&
                min_chunk=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%min_chunk,&
                coords=>A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords)

            IF (mpi%comm_size>1) THEN
                IS_DEPLETED=.FALSE.
                CHUNKS: DO

                    CALL PREPARE_INPUT_FOR_INTEGRATION(TABLE, mpi,&
                        I_kind, chunk_start, chunk_end, shifts, cells, L_chunk, IS_DEPLETED)

                    CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

                    IF (IS_DEPLETED) EXIT CHUNKS

                    !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I_kind2) 
                    !$OMP  DO SCHEDULE(GUIDED) 
                    DO KK=1, L_chunk
                        CALL UNPACK_GRID_COORDS_2(cells(:,KK), Iphi, Itheta_s,&
                            Itheta_r, I_kind2)

                        IF (I_kind==1) THEN
                            tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                                &NR, GRID, INT_UTILS%INT_GRID_LAT, INT_UTILS%INT_GRID_LAT, GR_TABLE,&
                                Iphi-1, Itheta_s, Itheta_r,&
                                INT_UTILS%H_SIN_DTHETA, INT_UTILS%H_SIN_DTHETA2, I_kind)
                        ELSE
                            tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                                &NR, GRID,  INT_UTILS%INT_GRID_LAT, GR_TABLE,&
                                Iphi-1, Itheta_s, Itheta_r,&
                                INT_UTILS%H_SIN_DTHETA2)
                        ENDIF
                    ENDDO

                    !$OMP END DO
                    !$OMP END PARALLEL 

                    CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, INT_UTILS%pack_shifts, GRID, TABLE, mpi, &
                        & I_kind,  tensor_elems, shifts, chunk_start, chunk_end, A2A_OP%G_lin, A2A_OP%G_sq, &
                        REQUESTS_SENDER, N_req)

                ENDDO CHUNKS
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_A2A(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP

        CALL DEALLOCATE_FFT_BUFFERS(A2A_OP)
        CALL CREATE_DISTRIBUTED_FFT_CALCULATOR(3*A2A_OP%Ns,&
            A2A_OP%IE_OP%len_fft, A2A_OP%IE_OP%mpi, A2A_OP%FFT_calc_a2a)
        ASSOCIATE(G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq, &
                IE_OP=>A2A_OP%IE_OP, FFT_calc=>A2A_OP%FFT_calc_a2a )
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
        END ASSOCIATE
    ENDSUBROUTINE


    FUNCTION TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2) RESULT(RES)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: Ir1, Ir2, It1, It2
        REAL(DP)::RES
        RES=A2A_OP%sq_v_r(Ir1)*A2A_OP%sq_v_lat(It1)*&
            A2A_OP%sq_v_r(Ir2)*A2A_OP%sq_v_lat(It2)
        !        PRINT*, "NN", RES
        !        RES=RES**2
        !RES=R_ONE
    ENDFUNCTION


    SUBROUTINE DUMP_TENSOR_COMPONENT_A2A(A2A_OP, I_cmp,  fname)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname

        CHARACTER(len=:), ALLOCATABLE::full_path
        COMPLEX(DP), ALLOCATABLE :: G_tmp(:,:,:,:,:)
        INTEGER:: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        full_path=fname

        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                mpi=>A2A_OP%IE_OP%mpi)
            ALLOCATE(G_tmp(IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta,  Nphi_op(1):Nphi_op(2)))
            CALL UNPACK_A2A_CMP(A2A_OP, I_cmp, G_tmp)
           
            CALL DUMP_ARRAY(G_tmp, mpi, full_path, IERROR, ERR_MSG)
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving tensor component to "//full_path//":")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_LOGGER()
                STOP 1
            ENDIF
            DEALLOCATE(G_tmp)
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE LOAD_TENSOR_COMPONENT_A2A(A2A_OP, I_cmp,  fname, dir)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        CHARACTER(len=*), OPTIONAl, INTENT(IN) :: dir

        CHARACTER(len=:), ALLOCATABLE::full_path
        COMPLEX(DP), ALLOCATABLE :: G_tmp(:,:,:,:,:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (.NOT. PRESENT(dir) ) THEN
            full_path=fname
        ELSE
            full_path=trim(dir)//"/"//fname
        ENDIF
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                mpi=>A2A_OP%IE_OP%mpi)
            ALLOCATE(G_tmp(IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta,  Nphi_op(1):Nphi_op(2)))
            CALL LOAD_ARRAY(full_path, mpi, G_tmp, IERROR, ERR_MSG)
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During loading tensor component from "//full_path//":")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_LOGGER()
                STOP 1
            ENDIF
            CALL PACK_A2A_CMP(A2A_OP, I_cmp, G_tmp)
            DEALLOCATE(G_tmp)
        END ASSOCIATE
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
        END ASSOCIATE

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


    SUBROUTINE SET_SYMM_CMP(A2A_OP, I_cmp, G_in)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2, J
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq, Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, It1
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=Ir1+Nr*(It1-1)
                                J2=Ir2+Nr*(It2-1)

                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)

                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                G_lin(J, Iphi, I_cmp)=G_in(Ir2, Ir1, It1, It2, Iphi)*v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE UNPACK_SYMM_CMP(A2A_OP, I_cmp,  G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2, J
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1,  IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, Nr
                            DO Ir2=1, Nr
                                J1=Ir1+Nr*(It1-1)
                                J2=Ir2+Nr*(It2-1)

                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                G_out(Ir2, Ir1, It1, It2, Iphi)=G_lin(J, Iphi, I_cmp)/v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE SET_NSYMM_CMP(A2A_OP, I_cmp, G_in)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(IN) :: G_in(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                 G_sq=>A2A_OP%G_sq, Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=Ir1+Nr*(It1-1)
                                J2=Ir2+Nr*(It2-1)
                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                G_sq(J1, J2, Iphi, I_cmp)=G_in(Ir2, Ir1, It1, It2, Iphi)*v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE UNPACK_NSYMM_CMP(A2A_OP, I_cmp, G_out)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        COMPLEX(DP), INTENT(OUT) :: G_out(:,:, :,:, A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi
        INTEGER :: J1, J2
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_sq=>A2A_OP%G_sq, Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_op(1), Nphi_op(2)
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, IE_OP%GRID_LAT%Ntheta
                        DO Ir1=1, Nr
                            DO Ir2=1, Nr
                                J1=Ir1+Nr*(It1-1)
                                J2=Ir2+Nr*(It2-1)
                                v_mult=TENSOR_NORMALIZER(A2A_OP,Ir1, Ir2, It1, It2)
                                G_out(Ir2, Ir1, It1, It2, Iphi)= G_sq(J1, J2, Iphi, I_cmp)/v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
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

    SUBROUTINE FFT_CURRENTS_FORWARD_A2A(A2A_OP, j_in, j_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: j_in(A2A_OP%FFT_calc_a2a%Nt,&
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(A2A_OP%FFT_calc_a2a%Nt, 1:2,&
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        LOGICAL :: ADD_ZEROS

        ADD_ZEROS = A2A_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(A2A_OP%IE_OP%GRID_LAT%Nphi,j_in, A2A_OP%FFT_calc_a2a,&
            FFT_FWD, j_out, ADD_ZEROS)

    ENDSUBROUTINE

    SUBROUTINE FFT_CURRENTS_BACKWARD_A2A(A2A_OP, j_in, j_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: j_in(A2A_OP%FFT_calc_a2a%Nt, 1:2,&
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: j_out(A2A_OP%FFT_calc_a2a%Nt,&
            A2A_OP%IE_OP%Domain%Nphi_loc(1): A2A_OP%IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF

        GET_FIRST_HALF = A2A_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(A2A_OP%IE_OP%GRID_LAT%Nphi,j_in, A2A_OP%FFT_calc_a2a,&
            FFT_BWD, j_out, GET_FIRST_HALF)

    ENDSUBROUTINE
ENDMODULE 

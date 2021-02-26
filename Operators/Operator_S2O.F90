
MODULE  S2O_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE TIMER_MODULE
    USE LOGGER_MODULE
    USE INTEGRAL_OPERATORS_MODULE
    USE SERIES_ASYMPTOTICS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE MAPPERS_MODULE
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES_MODULE
    USE  CHECK_MEMORY
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER :: THETA_PART_SCALE=6
    INTEGER, PARAMETER :: THETA_PART_SCALE_MAX=20

    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_S2O
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_S2O
    ENDINTERFACE

    INTERFACE CALCULATE_S2O_PART
        MODULE PROCEDURE INTEGRATE_S2O_COMPONENTS_LATERALLY
    ENDINTERFACE


    INTERFACE DUMP_TENSOR_COMPONENT
        MODULE PROCEDURE DUMP_TENSOR_COMPONENT_S2O
    ENDINTERFACE

    INTERFACE CALC_FFT_OF_TENSOR
        MODULE PROCEDURE CALC_FFT_S2O
    ENDINTERFACE


    LOGICAL, PARAMETER, PUBLIC:: DUMP_E=.TRUE.
    LOGICAL, PARAMETER, PUBLIC:: DUMP_H= .NOT. DUMP_E

    PUBLIC :: OPERATOR_D2O
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_SCALARS_S2O
    PUBLIC :: CALCULATE_S2O_PART
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY
    PUBLIC ::  DUMP_TENSOR_COMPONENT
    PUBLIC :: FFT_CURRENTS_FORWARD_S2O
    PUBLIC :: FFT_FIELDS_BACKWARD_S2O
    PUBLIC :: DUMP_WHOLE_S2O_TENSOR
    PUBLIC :: DUMP_S2O_SCALARS
    PUBLIC :: CALCULATE_SERIES_S2O
    PUBLIC :: CALC_FFT_OF_TENSOR
CONTAINS
!#define dump_series

    SUBROUTINE PREPARE_OPERATOR_S2O(run_data, I_src, A_or_S, I_obs_r, mpi, store_op, S2O_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        LOGICAL, INTENT(IN) :: A_or_S
        INTEGER, INTENT(IN) :: I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        LOGICAL, INTENT(IN) :: store_op
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: tmp_domain
        REAL(DP) :: anom_bnd(2)
        INTEGER :: N_theta_chunk
        INTEGER :: N_src, Mr
        INTEGER :: T_SCALE
        LOGICAL :: cut_part


        S2O_OP%r_obs=run_data%sph_recvs%r(I_obs_r)
        IF ( A_or_S .EQV. SOURCE_IS_ANOMALY) THEN 
            CALL ADD_LAYER_TO_DOMAIN(S2O_OP%r_obs, run_data%SPH_Anomaly,&
                run_data%work_bkg, tmp_domain)
            anom_bnd(1)=run_data%SPH_Anomaly%r(0)
            anom_bnd(2)=run_data%SPH_Anomaly%r(run_data%SPH_Anomaly%Nr)
        ELSE
            CALL ADD_LAYER_TO_DOMAIN(S2O_OP%r_obs,&
                run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain,&
                run_data%work_bkg, tmp_domain)

            anom_bnd(1)=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%r(0)
            Mr=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%Nr
            anom_bnd(2)=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%r(Mr)
        ENDIF
        

        CALL PREPARE_OPERATOR(run_data, tmp_domain, THETAS_BY_RECVS,  mpi, S2O_OP%IE_OP)

        cut_part=.FALSE.
        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_3D) THEN
            IF (tmp_domain%Nphi==run_data%SPH_Anomaly%Nphi) THEN
                cut_part=.TRUE.
            ENDIF
        ENDIF

        IF (cut_part) THEN
            S2O_OP%Nphi_recv_ind(1)=FLOOR(run_data%SPH_Anomaly%phi0/tmp_domain%dphi)+1
            S2O_OP%Nphi_recv_ind(2)=S2O_OP%Nphi_recv_ind(1)+run_data%SPH_Anomaly%Nphi-1
        ELSE
            S2O_OP%Nphi_recv_ind=[1, tmp_domain%Nphi]
        ENDIF

        S2O_OP%L_obs=GET_OBS_LAYER_INDEX(S2O_OP%r_obs, S2O_OP%IE_OP%bkg%r)
        S2O_OP%L_src=GET_BACKGROUND_LAYER_INDEX(anom_bnd, S2O_OP%IE_OP%bkg%r)


        IF (S2O_OP%r_obs<=S2O_OP%IE_OP%Domain%r(1)) THEN
            S2O_OP%L_obs_r_op=1
        ELSE
            S2O_OP%L_obs_r_op=GET_OBS_LAYER_INDEX(S2O_OP%r_obs, S2O_OP%IE_OP%Domain%r)
        ENDIF


        S2O_OP%Nr_src=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1


        N_src=S2O_OP%Nr_src*S2O_OP%IE_OP%Domain%Ntheta
        S2O_OP%IE_OP%TENSOR_TYPE=RC_EH_KERNEL
        S2O_OP%IE_OP%TN_rr=17*S2O_OP%Nr_src
        
        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(run_data%cpt%STEP_POW, S2O_OP%IE_OP)
        
        IF (ALLOCATED(S2O_OP%theta_obs)) DEALLOCATE(S2O_OP%theta_obs)

        ALLOCATE(S2O_OP%theta_obs(S2O_OP%IE_OP%GRID_LAT%Ntheta_obs))
        S2O_OP%theta_obs=S2O_OP%IE_OP%GRID_LAT%thetas_obs 
        IF (store_op .OR. run_data%Sources(I_src)%dump_tensors) THEN
            N_theta_chunk=SIZE(S2O_OP%theta_obs)
            S2O_OP%Ntheta_obs_max=N_theta_chunk
            S2O_OP%Ntheta_obs=N_theta_chunk
        ELSEIF ( run_data%solver%PROBLEM == PROBLEM_SPHERICAL_3D) THEN 
            CALL SET_N_theta_recv_chunk(run_data%SPH_Anomaly, S2O_OP)
        ELSE
            T_SCALE=THETA_PART_SCALE
            DO WHILE (MODULO(S2O_OP%IE_OP%GRID_LAT%Ntheta, T_SCALE)/=0&
                    .AND. T_SCALE <= THETA_PART_SCALE_MAX)
                T_SCALE=T_SCALE+1
            ENDDO
            N_theta_chunk=S2O_OP%IE_OP%GRID_LAT%Ntheta/T_SCALE
            N_theta_chunk=MIN(SIZE(S2O_OP%theta_obs), N_theta_chunk)
            S2O_OP%Ntheta_obs_max=N_theta_chunk
            S2O_OP%Ntheta_obs=N_theta_chunk
        ENDIF

        S2O_OP%Ns=S2O_OP%IE_OP%GRID_LAT%Ntheta*S2O_OP%Nr_src

        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)

        IF (ALLOCATED(S2O_OP%G_E)) DEALLOCATE(S2O_OP%G_E)
        IF (ALLOCATED(S2O_OP%G_H)) DEALLOCATE(S2O_OP%G_H)

        

        CALL  CHECK_MEM("S2O HAS BEEN PREPARED", S2O_OP%IE_OP%MPI)
    ENDSUBROUTINE

    SUBROUTINE SET_N_theta_recv_chunk(Anomaly, S2O_OP)
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER :: N_theta_chunk
        REAL(DP) :: S

        S=MEM_REQ_S2O_TENSOR(S2O_OP)/MEM_REQ_A2A_TENSOR(Anomaly)
        S=MAX(R_ONE, S)
        N_theta_chunk=INT(SIZE(S2O_OP%theta_obs)/S)
        N_theta_chunk=MAX(N_theta_chunk, 1)
        S2O_OP%Ntheta_obs_max=N_theta_chunk
        S2O_OP%Ntheta_obs=N_theta_chunk
    ENDSUBROUTINE


!#define dump_scalar
    SUBROUTINE CALCULATE_SCALARS_S2O(run_data, I_source, S2O_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP

        INTEGER :: N_src

        CALL CALCULATE_SERIES_S2O(run_data, I_source, S2O_OP)

        ASSOCIATE(bkg=>S2O_OP%IE_OP%bkg, Domain=>S2O_OP%IE_OP%Domain,&
                Nterms=>S2O_OP%IE_OP%Nterms, mpi=>S2O_OP%IE_OP%mpi,&
                IE_OP=>S2O_OP%IE_OP, rad_op=>S2O_OP%IE_OP%rad_op, &
                SERIES=>S2O_OP%IE_OP%SERIES, GR_TABLE=>S2O_OP%IE_OP%GR_TABLE,&
                freq=>run_data%Sources(I_source)%freq, siga=>run_data%siga)

            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(S2O_OP%IE_OP%SERIES, S2O_OP%IE_OP%GR_TABLE, mpi)
            CALL DEALLOCATE_SERIES(S2O_OP)

            CALL CHECK_MEM("SCALARS FOR S2O  HAS BEEN  OBTAINED", S2O_OP%IE_OP%MPI)

            CALL SET_QS_BY_LAT_CMPS(IE_OP%Q_THRESHOLD, GR_TABLE )
            CALL SET_FIRST_Q_NNODES(IE_OP)

            
            IF (run_data%Sources(I_source)%dump_scalars) CALL DUMP_S2O_SCALARS(GR_TABLE, mpi)

#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
#endif
           

            CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%Q_SWITCHES, IE_OP%GR_TABLE%TABLE)

            CALL LOGGER("MAPPER FOR S2O HAS BEEN CREATED")
            N_src=S2O_OP%Nr_src*S2O_OP%IE_OP%Domain%Ntheta

            CALL DEALLOCATE_FFT_BUFFERS(S2O_OP)
            S2O_OP%FFT_calc_dom=CREATE_DISTRIBUTED_FFT_CALCULATOR(&
                3*N_src, S2O_OP%IE_OP%len_fft, S2O_OP%IE_OP%mpi)

            S2O_OP%FFT_calc_obs=CREATE_DISTRIBUTED_FFT_CALCULATOR(&
                3*S2O_OP%Ntheta_obs_max,&
                S2O_OP%IE_OP%len_fft, S2O_OP%IE_OP%mpi)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_SERIES_S2O(run_data, I_source, S2O_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP

        INTEGER:: Ir_s, J_obs 
        INTEGER:: L, J_bkg, J_rs, TOUCH_DIR
        REAL(DP) ::r_obs_n


        ASSOCIATE(bkg=>S2O_OP%IE_OP%bkg, Domain=>S2O_OP%IE_OP%Domain,&
                Nterms=>S2O_OP%IE_OP%Nterms, mpi=>S2O_OP%IE_OP%mpi,&
                IE_OP=>S2O_OP%IE_OP, rad_op=>S2O_OP%IE_OP%rad_op, &
                SERIES=>S2O_OP%IE_OP%SERIES, GR_TABLE=>S2O_OP%IE_OP%GR_TABLE,&
                freq=>run_data%Sources(I_source)%freq, siga=>run_data%siga)
                
            CALL SET_FREQUENCY_AND_NORMALIZE(freq, Domain, bkg)

            CALL VALIDATE_FOR_INTEGRATION(S2O_OP%L_src, bkg)

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)

            CALL ALLOCATE_SERIES_S2O(S2O_OP)


            CALL  CHECK_MEM("SERIES CALCULATION FOR S2O HAS BEEN STARTED", S2O_OP%IE_OP%MPI)

            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            J_rs=1
           
            r_obs_n=S2O_OP%r_obs/bkg%MainSphereRadius
            
            DO Ir_s=1, rad_op%Nr
                J_bkg=rad_op%Layers(Ir_s)%I_bkg
                IF (J_bkg>=S2O_OP%L_src(1) .AND. J_bkg<=S2O_OP%L_src(2)) THEN

                    TOUCH_DIR=NO_TOUCH

                    IF (J_bkg==S2O_OP%L_obs ) THEN
                        TOUCH_DIR=RECIEVER_ABOVE_SOURCE
                    ELSEIF (J_bkg==S2O_OP%L_obs+1) THEN
                        TOUCH_DIR=SOURCE_ABOVE_RECIEVER
                    ENDIF
                   
                    J_obs=S2O_OP%L_obs_r_op
                    IF (Ir_s >  S2O_OP%L_obs_r_op .AND. r_obs_n >rad_op%Layers(1)%Spherical_Layer%r1) THEN
                        J_obs=J_obs+1
                    ENDIF

                    CALL PRINTF_LOG("TEST: ",&
                        [J_bkg, Ir_s, S2O_OP%L_obs_r_op,  S2O_OP%L_obs, J_obs,  TOUCH_DIR])

                    CALL INTEGRATE_RADIAL_D2O(bkg, rad_op, Ir_s, J_rs,&
                        J_obs, mpi, TOUCH_DIR, S2O_OP%IE_OP%SERIES)

                    J_rs=J_rs+1
                ENDIF
            ENDDO

            CALL DELETE_RADIAL_OPERATOR(IE_OP%rad_op)
            IE_OP%MEM_COUNTER(MEM_SERIES)=R_ZERO

            CALL LOGGER("SERIES WERE OBTAINED")
            IF (run_data%Sources(I_source)%dump_series) CALL DUMP_SERIES_S2O(S2O_OP)

#ifdef dump_series
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SERIES"
#endif

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_S2O(siga, S2O_OP )
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga(:,:,:)
        
        IF (.NOT. ALLOCATED(siga)) RETURN
        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)
        ASSOCIATE(Nr=>S2O_OP%Nr_src,&
                Nt=>S2O_OP%IE_OP%Domain%Ntheta, &
                Nphi_a=>S2O_OP%IE_OP%Domain%Nphi_loc,&
                w=>S2O_OP%IE_OP%BKG%w)
            ALLOCATE(S2O_OP%siga(Nr, Nt, &
                Nphi_a(1): Nphi_a(2)))
            S2O_OP%siga=siga-C_IONE*w*EPS0
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_SERIES_S2O( S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER :: I, L, N2(2) 
        ASSOCIATE(Nterms=>S2O_OP%IE_OP%Nterms, &
                SERIES=>S2O_OP%IE_OP%SERIES,  Nr=>S2O_OP%IE_OP%Domain%Nr)
            ALLOCATE(S2O_OP%IE_OP%SERIES(RC_E_LP:RC_H_RL))
            
            N2=GET_SUB_ARRAY_INDEXES(Nterms, S2O_OP%IE_OP%mpi)
            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            DO I=RC_E_LP, RC_H_RL
                CALL ALLOCATE_SERIES2(Nterms, L, N2, S2O_OP%IE_OP%SERIES(I))
            ENDDO

        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE DUMP_SERIES_S2O(S2O_OP) 
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        CHARACTER(len=*), PARAMETER :: fnames(9)=[ &
            "RC_E_LP.dat",&
            "RC_E_LT.dat",&
            "RC_E_LR.dat",&
            "RC_E_RL.dat",&
            "RC_E_RR.dat",&
            "RC_H_LP.dat",&
            "RC_H_LT.dat",&
            "RC_H_LR.dat",&
            "RC_H_RL.dat" ]

        INTEGER :: I
        ASSOCIATE( SERIES=>S2O_OP%IE_OP%SERIES,&
                mpi=>S2O_OP%IE_OP%mpi)
            IF (mpi%master) THEN 
                DO I=RC_E_LP, RC_H_RL
                    CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:, 1), fnames(I))
                    IF (SERIES(I)%Nrr>1)& 
                        CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:, 2), "Q2_"//fnames(I))
                ENDDO
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE DUMP_S2O_SCALARS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), PARAMETER :: fnames(9)=[ &
            "G_RC_E_LP.dat",&
            "G_RC_E_LT.dat",&
            "G_RC_E_LR.dat",&
            "G_RC_E_RL.dat",&
            "G_RC_E_RR.dat",&
            "G_RC_H_LP.dat",&
            "G_RC_H_LT.dat",&
            "G_RC_H_LR.dat",&
            "G_RC_H_RL.dat" ]

        INTEGER :: I


        IF (mpi%me==0) THEN 
            DO I=RC_E_LP, RC_H_RL
                CALL DUMP_SCALAR(GR_TABLE, I, "Q1_"//fnames(I),1)
                IF (GR_TABLE%TF(1)%Nrr>1) CALL DUMP_SCALAR(GR_TABLE, I, "Q2_"//fnames(I),2)
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_S2O_COMPONENTS_LATERALLY(run_data, I_source, S2O_OP, Theta_chunk)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER, INTENT(IN), OPTIONAL :: Theta_chunk(2)
        INTEGER(COORDS_KIND) :: cells(4, S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(S2O_OP%IE_OP%TN_rr,&
            S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems_loc(S2O_OP%IE_OP%TN_rr, 1)
        
        INTEGER :: shifts(0: S2O_OP%IE_OP%mpi%comm_size)
        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK,  Ng,   I_kind,  L_chunk, I_kind2
        INTEGER :: chunk_start, chunk_end
        LOGICAL :: DEPLETED
        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(S2O_OP%IE_OP%mpi%comm_size)
        INTEGER :: N_req
        INTEGER :: G_E_BNDS(5, 2), G_H_BNDS(5, 2), N_chunk

        IF ( .NOT. ALLOCATED(S2O_OP%IE_OP%GR_TABLE%TF)) &
           CALL CALCULATE_SCALARS_S2O(run_data, I_source, S2O_OP) 

        IF (PRESENT(Theta_chunk)) THEN
            CALL SET_Ntheta_loc(S2O_OP, Theta_chunk)
        ELSE
            CALL SET_Ntheta_loc(S2O_OP, [1, S2O_OP%Ntheta_obs_max])
        ENDIF

        ASSOCIATE(Nr=>S2O_OP%Nr_src,  &
                Nphi_op=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>S2O_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>S2O_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>S2O_OP%IE_OP%GR_TABLE,&
                TABLE=>S2O_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>S2O_OP%IE_OP%mpi,&
                N_obs_loc=>S2O_OP%Ntheta_obs_loc,&
                min_chunk=>S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%min_chunk,&
                coords=>S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords)

            G_E_BNDS(:,1)=[1, 1, N_obs_loc(1), Nphi_op(1), S2O_E_TT]
            G_E_BNDS(:,2)=[Nr, Ntheta, N_obs_loc(2), Nphi_op(2), S2O_E_RR]

            G_H_BNDS(:,1)=[1, 1, N_obs_loc(1), Nphi_op(1), S2O_H_TT]
            G_H_BNDS(:,2)=[Nr, Ntheta, N_obs_loc(2), Nphi_op(2), S2O_H_RP]
           CALL  CHECK_MEM("BEFORE S2O TENSORS ALLOCATION", S2O_OP%IE_OP%MPI)
           CALL REALLOCATE_IF_SHAPE_DIFFERENT(S2O_OP%G_E, G_E_BNDS)
           CALL REALLOCATE_IF_SHAPE_DIFFERENT(S2O_OP%G_H, G_H_BNDS)
            S2O_OP%G_E=C_ZERO
            S2O_OP%G_H=C_ZERO
            CALL  CHECK_MEM("LATERAL INTEGRATION FOR S2O HAS BEEN STARTED", S2O_OP%IE_OP%MPI)
            chunk_start=1
            N_req=-1
#ifdef USE_OPEN_ACC
            !$ACC ENTER DATA COPYIN(S2O_OP)
            !$ACC ENTER DATA COPYIN(S2O_OP%Ntheta_obs_loc)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GR_TABLE)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GR_TABLE%TF)

            DO J=RC_E_LP, RC_H_RL
                !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GR_TABLE%TF(J)%F_func_der) 
            ENDDO

            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GR_TABLE%TABLE)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GRID_LAT)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GRID_LAT%thetas)
            !$ACC ENTER DATA COPYIN(S2O_OP%IE_OP%GRID_LAT%thetas_obs)
            !$ACC ENTER DATA COPYIN(S2O_OP%G_E)
            !$ACC ENTER DATA COPYIN(S2O_OP%G_H)
            CALL INCREASE_CUDA_HEAP()
#endif
            DO I_kind=1, SIZE(TABLE%L_MAP%counters)
                IF (I_kind==1) THEN
                    Ng=S2O_OP%IE_OP%Ng_theta
                ELSE
                    Ng=GR_TABLE%Q_NNodes(I_kind)
                ENDIF

                CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

                DEPLETED=.FALSE.
                N_chunk=min_chunk(I_kind)-1
#if defined(USE_OPENMP)  && !defined(USE_OPEN_ACC)
                !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, J, I_kind2, tensor_elems_loc) 
                !$OMP  DO SCHEDULE(GUIDED) 
#endif
                
#ifdef USE_OPEN_ACC
                !$ACC PARALLEL PRESENT(&
                !$ACC& S2O_OP, &
                !$ACC& S2O_OP%Ntheta_obs_loc, &
                !$ACC& S2O_OP%IE_OP, &
                !$ACC& S2O_OP%IE_OP%GR_TABLE, &
                !$ACC& S2O_OP%IE_OP%GR_TABLE%TF, &
                !$ACC& S2O_OP%IE_OP%GR_TABLE%TF%F_func_der, &
                !$ACC& S2O_OP%IE_OP%GR_TABLE%TABLE, &
                !$ACC& S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP, &
                !$ACC& S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords, &
                !$ACC& S2O_OP%IE_OP%GRID_LAT, &
                !$ACC& S2O_OP%IE_OP%GRID_LAT%Nphi_loc, &
                !$ACC& S2O_OP%IE_OP%GRID_LAT%thetas, &
                !$ACC& S2O_OP%IE_OP%GRID_LAT%thetas_obs, &
                !$ACC& S2O_OP%G_E, &
                !$ACC& S2O_OP%G_H ) COPYIN(chunk_start, Ng, I_kind)
                !$ACC LOOP INDEPENDENT PRIVATE(KK, J, Iphi, Itheta_s, Itheta_r, I_kind2,&
                !$ACC& theta_s, tensor_elems_loc) 
#endif
                DO KK=0, N_chunk
                    J=chunk_start+KK
                    CALL UNPACK_GRID_COORDS_2(S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%coords(:, J),&
                        Iphi, Itheta_s,  Itheta_r, I_kind2)

                    tensor_elems_loc(:, 1) = INTEGRATE_G_COMPONENTS_SINGLE(&
                        NR, S2O_OP%IE_OP%GR_TABLE%TF, S2O_OP%IE_OP%GR_TABLE%TABLE, &
                        Iphi-1, S2O_OP%IE_OP%GRID_LAT%dphi,&
                        S2O_OP%IE_OP%GRID_LAT%thetas(Itheta_s-1:Itheta_s),&
                        S2O_OP%IE_OP%GRID_LAT%thetas_obs(Itheta_r),&
                        Ng, I_kind)

                    CALL LOCAL_REPACK_OUTPUT_OF_SINGLE_INTEGRATION(S2O_OP%IE_OP%GRID_LAT,&
                        S2O_OP%IE_OP%GR_TABLE%TABLE,&
                        tensor_elems_loc,  Nr, S2O_OP%Ntheta_obs_loc,&
                        J, J, S2O_OP%G_E, S2O_OP%G_H)

                ENDDO
#ifdef USE_OPEN_ACC
                !$ACC END LOOP
                !$ACC END PARALLEL
#endif

#if defined(USE_OPENMP)  && !defined(USE_OPEN_ACC)
                !$OMP END DO
                !$OMP END PARALLEL
#endif 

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

                            tensor_elems(:, KK) = INTEGRATE_G_COMPONENTS_SINGLE(&
                                &NR, GR_TABLE%TF,TABLE,Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas_obs(Itheta_r),&
                                &Ng, I_kind)

                        ENDDO
                        CALL REPACK_OUTPUT_OF_SINGLE_INTEGRATION(GRID, TABLE, mpi, I_kind,&
                            &  tensor_elems,  shifts, Nr, N_obs_loc,&
                            chunk_start, chunk_end,S2O_OP%G_E, S2O_OP%G_H, &
                            REQUESTS_SENDER, N_req)

                    ENDDO CHUNKS
                ENDIF
                CALL PRINTF_LOG("Kind done", I_kind)
            ENDDO
#ifdef USE_OPEN_ACC
            !$ACC UPDATE HOST(S2O_OP%G_E)
            !$ACC UPDATE HOST(S2O_OP%G_H)
#endif

            S2O_OP%G_H=S2O_OP%G_H*S2O_OP%IE_OP%BKG%MainSphereRadius
            CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)

        ENDASSOCIATE
        CALL DETACH_BUFF()
        S2O_OP%IE_OP%IS_COMPUTED=.TRUE.
        CALL  CHECK_MEM("LATERAL INTEGRATION FOR S2O HAS BEEN DONE", S2O_OP%IE_OP%MPI)
    ENDSUBROUTINE

#ifdef USE_OPEN_ACC
    SUBROUTINE INCREASE_CUDA_HEAP()
#ifdef USE_CUDA
    USE CUDAFOR

    integer(kind=cuda_count_kind) :: lim, err, lim2
    err= cudaDeviceGetLimit(lim, cudaLimitMallocHeapSize)
    lim2=lim*100 
    err= cudaDeviceSetLimit(cudaLimitMallocHeapSize, lim2)

    err= cudaDeviceGetLimit(lim, cudaLimitStackSize)
    lim2=lim*10 
    err= cudaDeviceSetLimit(cudaLimitStackSize, lim2)
#endif
    ENDSUBROUTINE
#endif


    SUBROUTINE SET_Ntheta_loc(S2O_OP, N_theta_chunk)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER, INTENT(IN) :: N_theta_chunk(2)

        S2O_OP%Ntheta_obs_loc=N_theta_chunk
        S2O_OP%Ntheta_obs=N_theta_chunk(2)-N_theta_chunk(1)+1
        CALL FOCUS_DISTRIBUTED_MAPPER_S2O(S2O_OP%IE_OP%GRID_LAT,&
            S2O_OP%IE_OP%GR_TABLE%TABLE, N_theta_chunk, S2O_OP%IE_OP%mpi)
        
        CALL SHOW_MAPPER_COUNTERS(S2O_OP%IE_OP)
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_S2O(S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER :: N, I 
        N=S2O_OP%Ns*S2O_OP%Ntheta_obs_max


        ASSOCIATE(G_E=>S2O_OP%G_E, G_H=>S2O_OP%G_H, &
                IE_OP=>S2O_OP%IE_OP, FFT_calc=>S2O_OP%FFT_calc_dom )
            IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN

                DO I=S2O_E_TT, S2O_E_RR
                    CALL CALC_FFT_FOR_LARGE_ARRAY( &
                        FFT_calc, FFT_FWD, S2O_E_SYMM(I), G_E(:,:,:,:, I)) 
                ENDDO

                DO I=S2O_H_TT, S2O_H_RP
                    CALL CALC_FFT_FOR_LARGE_ARRAY( &
                        FFT_calc, FFT_FWD, S2O_H_SYMM(I), G_H(:,:,:,:, I)) 
                ENDDO
            ELSE
                DO I=S2O_E_TT, S2O_E_RR
                    CALL CALC_FFT_FOR_LARGE_ARRAY(N, & 
                        FFT_calc, FFT_FWD, S2O_E_SYMM(I) ) 
                ENDDO

                DO I=S2O_H_TT, S2O_H_RP
                    CALL CALC_FFT_FOR_LARGE_ARRAY(N, & 
                        FFT_calc, FFT_FWD, S2O_H_SYMM(I) ) 
                ENDDO
            ENDIF
            IE_OP%FFT_IS_DONE=.TRUE.
        ENDASSOCIATE
        CALL CHECK_MEM("FFT FOR S2O WAS DONE", S2O_OP%IE_OP%MPI)
!            CALL LOGGER("FFT FOR S2O WAS DONE")
    ENDSUBROUTINE

    SUBROUTINE FFT_CURRENTS_FORWARD_S2O(S2O_OP, j_in, j_out)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN) :: j_in(S2O_OP%FFT_calc_dom%Nt,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(S2O_OP%FFT_calc_dom%Nt, 1:2,&
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        LOGICAL :: ADD_ZEROS

        ADD_ZEROS = S2O_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE
        CALL CALC_FFT_REPACK(S2O_OP%IE_OP%GRID_LAT%Nphi,j_in, S2O_OP%FFT_calc_dom,&
            FFT_FWD, j_out, ADD_ZEROS)

    ENDSUBROUTINE



    SUBROUTINE FFT_FIELDS_BACKWARD_S2O(S2O_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2O_OP%Ntheta_obs, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT)::EH_out(S2O_OP%Ntheta_obs, E_THETA:E_R,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        
        COMPLEX(DP)  :: tmp_in(S2O_OP%Ntheta_obs_max, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) ::tmp_out(S2O_OP%Ntheta_obs_max, E_THETA:E_R,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        
        tmp_in(1:S2O_OP%Ntheta_obs,:,:,:)=EH_in
        tmp_in(S2O_OP%Ntheta_obs+1:,:,:,:)=C_ZERO
        CALL FFT_FIELDS_BACKWARD_MAX_SIZE(S2O_OP, tmp_in, tmp_out)
        EH_out=tmp_out(1:S2O_OP%Ntheta_obs,:,:)
    ENDSUBROUTINE

    SUBROUTINE FFT_FIELDS_BACKWARD_MAX_SIZE(S2O_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2O_OP%FFT_calc_obs%Nt, 1:2,&
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: EH_out(S2O_OP%FFT_calc_obs%Nt,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF
        
        GET_FIRST_HALF = S2O_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE

        CALL CALC_FFT_REPACK(S2O_OP%IE_OP%GRID_LAT%Nphi,EH_in, S2O_OP%FFT_calc_obs,&
            FFT_BWD, EH_out, GET_FIRST_HALF)

    ENDSUBROUTINE

    SUBROUTINE DUMP_WHOLE_S2O_TENSOR(S2O_OP, tag, out_dir)
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        CHARACTER(len=*), INTENT(IN):: tag
        CHARACTER(len=*), INTENT(IN):: out_dir
        CHARACTER(len=MAX(1, LEN_TRIM(out_dir))+1):: path


        IF (out_dir=="") THEN
            path="./"
        ELSE
            path=TRIM(out_dir)//"/"
        ENDIF

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_TT,  path//"G_E_THETA_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_TP,  path//"G_E_THETA_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_TR,  path//"G_E_THETA_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_PP,  path//"G_E_PHI_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_PT,  path//"G_E_PHI_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_PR,  path//"G_E_PHI_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_RT,  path//"G_E_R_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_RP,  path//"G_E_R_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_RR,  path//"G_E_R_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_TT,  path//"G_H_THETA_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_TP,  path//"G_H_THETA_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_TR,  path//"G_H_THETA_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_PP,  path//"G_H_PHI_PHI"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_PT,  path//"G_H_PHI_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_PR,  path//"G_H_PHI_R"//tag//".bin")

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_RT,  path//"G_H_R_THETA"//tag//".bin")
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_RP,  path//"G_H_R_PHI"//tag//".bin")


    ENDSUBROUTINE


    SUBROUTINE DUMP_TENSOR_COMPONENT_S2O(S2O_OP, EH, I_cmp,  fname )
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        LOGICAL, INTENT(IN) :: EH
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG


        IF (EH .EQV. DUMP_E ) THEN
            CALL DUMP_ARRAY( S2O_OP%G_E(:, :, :,:, I_cmp), &
                S2O_OP%IE_OP%mpi, fname, IERROR, ERR_MSG)
        ELSE
            CALL DUMP_ARRAY( S2O_OP%G_H(:, :, :,:, I_cmp), &
                S2O_OP%IE_OP%mpi, fname, IERROR, ERR_MSG)
        ENDIF

        IF (IERROR/=0) THEN
            CALL LOGGER_ERROR("During saving tensor component to "//fname//":")
            CALL LOGGER_ERROR(TRIM(ERR_MSG))
            CALL FINALIZE_LOGGER()
            STOP 1
        ENDIF
    ENDSUBROUTINE

ENDMODULE 

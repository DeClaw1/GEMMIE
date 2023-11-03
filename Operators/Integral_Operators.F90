MODULE  INTEGRAL_OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE ANGULAR_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE FFT_Module
    USE CTL_TYPES_MODULE
    USE RECEIVERS_UTILS_MODULE
    USE CHECK_MEMORY
    USE TIMER_MODULE
    IMPLICIT NONE
    PRIVATE 

    REAL(DP), PUBLIC,  PARAMETER :: ZERO_FREQ=-1


    TYPE :: INTEGRAL_OPERATOR

        TYPE(BACKGROUND_TYPE) :: BKG
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Domain
        TYPE(MPI_STATE_TYPE)::mpi
        ! For computations
        INTEGER :: len_fft=-1 
        INTEGER :: Nterms = -1 !Number of terms in series
        INTEGER :: TN_rr  = -1 !packed size along R in balancing during integration
        INTEGER :: TENSOR_TYPE=IE_KERNEL
        TYPE(RADIAL_OPERATOR_TYPE) :: rad_op
        TYPE(GRID_TRIGONOMETRY) :: GRID_LAT
        INTEGER :: Ng_theta
        INTEGER :: Ng_phi
        REAL(DP):: Q_THRESHOLD=1e-5_DP

        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: SERIES(:)
        TYPE (GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        REAL(DP):: Period=ZERO_FREQ-1

        LOGICAL :: FFT_IS_DONE=.FALSE.
        LOGICAL :: IS_COMPUTED =.FALSE.
        REAL(DP) :: MEM_COUNTER(4)=R_ZERO
    ENDTYPE  


    TYPE ::  OPERATOR_D2D_MATCH
        TYPE(INTEGRAL_OPERATOR) :: IE_OP
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_a2a

        INTEGER :: L, Ns, Ns2 
        COMPLEX(DP), ALLOCATABLE ::G_lin(:,:,:)  !G_lin(L, Nphi, 3)
        COMPLEX(DP), ALLOCATABLE ::G_sq(:,:,:,:) !G_sq(Ns,Ns, Nphi,3)

        COMPLEX(DP), ALLOCATABLE :: siga(:,:,:)
        REAL(DP), ALLOCATABLE :: sq_sigb(:)
        REAL(DP), ALLOCATABLE :: sq_v_r(:)
        REAL(DP), ALLOCATABLE :: sq_v_lat(:)

        LOGICAL :: USE_ONLY_LATERAL_PART=.FALSE.

        INTEGER :: Mult_counter=0
        TYPE(TIMER_COUNTER) :: FFT_TIMER
        TYPE(TIMER_COUNTER) :: ZGEMV_TIMER

    ENDTYPE

    TYPE :: OPERATOR_D2O
        TYPE(INTEGRAL_OPERATOR) :: IE_OP
        REAL(DP) :: r_obs
        INTEGER  :: Ntheta_obs_max, Ns, Ntheta_obs
        INTEGER  :: Ntheta_obs_loc(2)=[-1,-1]
        INTEGER  :: Nphi_recv_ind(2)=[-1,1]
        REAL(DP), ALLOCATABLE :: theta_obs(:)
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_dom
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_obs


        INTEGER  :: L_obs
        INTEGER  :: L_obs_r_op
        INTEGER  :: L_src(2) 
        INTEGER  :: Nr_src
        COMPLEX(DP), ALLOCATABLE :: siga(:,:,:)

        COMPLEX(DP), ALLOCATABLE :: G_E(:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: G_H(:,:,:,:,:)
    ENDTYPE

    TYPE :: OPERATOR_D2D
        TYPE(INTEGRAL_OPERATOR) :: IE_OP
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_dom_src
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_dom_recv
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Src
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Recv

        INTEGER  :: Ntheta_recv_loc(2)=[-1,-1]
        INTEGER  :: Nphi_recv_ind(2)=[-1,1]
        INTEGER :: N_theta_recv_chunk =-1
        INTEGER :: N_theta_recv_max =-1
        INTEGER :: N_src, N_recv

        LOGICAL :: USE_ONLY_LATERAL_PART=.FALSE.

        COMPLEX(DP), ALLOCATABLE :: G(:,:,:,:,:,:)
    ENDTYPE

    INTERFACE BARRIER
        MODULE PROCEDURE OP_BARRIER
        MODULE PROCEDURE D2D_MATCH_BARRIER
        MODULE PROCEDURE D2O_BARRIER
        MODULE PROCEDURE D2D_BARRIER
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_INTEGRAL_OPERATOR
    ENDINTERFACE

    INTERFACE DEALLOCATE_SERIES
        MODULE PROCEDURE DEALLOCATE_SERIES_IE_OP
        MODULE PROCEDURE DEALLOCATE_SERIES_D2D
        MODULE PROCEDURE DEALLOCATE_SERIES_D2D_MATCH
        MODULE PROCEDURE DEALLOCATE_SERIES_D2O
    ENDINTERFACE

    INTERFACE DEALLOCATE_SCALARS
        MODULE PROCEDURE DEALLOCATE_SCALARS_IE_OP
        MODULE PROCEDURE DEALLOCATE_SCALARS_D2D
        MODULE PROCEDURE DEALLOCATE_SCALARS_D2D_MATCH
        MODULE PROCEDURE DEALLOCATE_SCALARS_D2O
    ENDINTERFACE

    INTERFACE DEALLOCATE_FFT_BUFFERS
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_D2D_MATCH
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_D2O
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_D2D
    ENDINTERFACE

    INTERFACE MEM_REQ_A2A_TENSOR
        MODULE PROCEDURE MEM_REQ_A2A_TENSOR_A
        MODULE PROCEDURE MEM_REQ_A2A_TENSOR_A2A
        MODULE PROCEDURE MEM_REQ_A2A_TENSOR_S2A
    ENDINTERFACE

    INTERFACE REWIND_IE_OP
        MODULE PROCEDURE REWIND_OP_D2D
        MODULE PROCEDURE REWIND_OP_D2O
        MODULE PROCEDURE REWIND_OP_D2D_MATCH
    ENDINTERFACE

    INTEGER, PUBLIC, PARAMETER :: VOLUME_RECVS=1
    INTEGER, PUBLIC, PARAMETER :: THETAS_BY_RECVS=2
    INTEGER, PUBLIC, PARAMETER :: THETAS_BY_ANOMALY=3
    INTEGER, PUBLIC, PARAMETER :: THETAS_BY_RECV_DOMAIN=4

    INTEGER, PUBLIC, PARAMETER :: MEM_DIST=1
    INTEGER, PUBLIC, PARAMETER :: MEM_SERIES=2
    INTEGER, PUBLIC, PARAMETER :: MEM_SPEC_OP=3
    INTEGER, PUBLIC, PARAMETER :: MEM_SCALARS=4


    PUBLIC :: OPERATOR_D2D_MATCH, OPERATOR_D2O, OPERATOR_D2D
    PUBLIC :: BARRIER 
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: PREPARE_TABLES_FOR_GREENS_SCALARS
    PUBLIC :: PREPARE_SPECTRAL_OPERATOR
    PUBLIC :: GATHER_SERIES
    PUBLIC :: DEALLOCATE_SERIES, DEALLOCATE_SCALARS

    PUBLIC :: SET_FIRST_Q_NNODES, SHOW_MAPPER_COUNTERS
    PUBLIC :: DEALLOCATE_FFT_BUFFERS

    PUBLIC :: ZERIFY_SCALAR
    PUBLIC :: CALC_MEM_FOR_SERIES, CALC_MEM_FOR_SCALARS
    PUBLIC :: GET_MIN_S
    PUBLIC :: MEM_REQ_S2O_TENSOR, MEM_REQ_S2A_TENSOR, MEM_REQ_A2A_TENSOR
    PUBLIC :: REWIND_IE_OP
CONTAINS

    SUBROUTINE PREPARE_INTEGRAL_OPERATOR(run_data, domain, RECVS_TYPE, mpi, IE_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: domain
        INTEGER, INTENT(IN) :: RECVS_TYPE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        REAL(DP),   ALLOCATABLE :: thetas_tmp(:)
        INTEGER :: Nr, Nphi, Nt

        IE_OP%mpi=mpi
        IE_OP%Domain=domain

        IE_OP%Bkg=run_data%work_bkg

        CALL ADD_TO_BKG(IE_OP%Domain, IE_OP%Bkg)

        CALL SET_BKG_INDEXES(IE_OP%BKG, IE_OP%Domain)

        IF ( RECVS_TYPE==VOLUME_RECVS) THEN 
            IE_OP%Nterms=run_data%cpt%Nterms_IE
        ELSE
            IE_OP%Nterms=run_data%cpt%Nterms_RC
        ENDIF
        IE_OP%Q_THRESHOLD=run_data%cpt%Q_THRESHOLD
        Nr=Domain%Nr 


        SELECT CASE(Domain%PHI_TYPE)
            CASE (PHI_GLOBE) 
                Nphi=domain%Nphi/2+1
                IE_OP%len_fft=domain%Nphi
            CASE (PHI_LOC_SYMM) 
                Nphi=domain%Nphi
                IE_OP%len_fft=2*domain%Nphi
            CASE (PHI_LOC_NO_SYMM) 
                Nphi=2*domain%Nphi
                IE_OP%len_fft=2*domain%Nphi
                CALL LOGGER_ERROR("UNSUPPORTED FEATURE ") 
                CALL FINALIZE_GEMMIE()
                STOP 6
            CASE DEFAULT
                CALL LOGGER_ERROR("WRONG VALUE FOR PHI_GLOBE AT "//__FILE__ ) 
                CALL FINALIZE_GEMMIE()
                STOP 6
        ENDSELECT 


        IF ( RECVS_TYPE==VOLUME_RECVS ) THEN 
            IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi)

            IE_OP%TENSOR_TYPE=IE_KERNEL
        ELSEIF (RECVS_TYPE==THETAS_BY_ANOMALY) THEN
            ALLOCATE(thetas_tmp(run_data%SPH_Anomaly%Ntheta))
            thetas_tmp=GET_INTERVALS_CENTRES(run_data%SPH_Anomaly%thetas)
            IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi, &
                thetas_tmp)
            IE_OP%TENSOR_TYPE=COLLOC_KERNEL

        ELSEIF (RECVS_TYPE==THETAS_BY_RECVS) THEN
            IF (run_data%sph_recvs%thetas_by_source) THEN
                ALLOCATE(thetas_tmp(Domain%Ntheta))
                thetas_tmp=GET_INTERVALS_CENTRES(Domain%thetas)
                IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi, &
                    thetas_tmp)
            ELSE
                IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi, &
                    run_data%sph_recvs%thetas)
            ENDIF

            IE_OP%TENSOR_TYPE=COLLOC_KERNEL
        ELSE
            STOP 149
        ENDIF

        Nt=IE_OP%GRID_LAT%Ntheta
        

        IE_OP%Domain%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%Domain%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)


        IE_OP%GRID_LAT%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%GRID_LAT%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)



        IE_OP%GRID_LAT%Nphi_loc_max=IE_OP%GRID_LAT%Nphi_loc(2)-IE_OP%GRID_LAT%Nphi_loc(1)+1

        CALL GET_MAX(IE_OP%GRID_LAT%Nphi_loc_max, IE_OP%mpi%comm)


        IF (IE_OP%TENSOR_TYPE==IE_KERNEL) THEN
            IE_OP%Ng_phi=run_data%cpt%Ng_IE_phi
            IE_OP%Ng_theta=run_data%cpt%Ng_IE_theta
        ELSE
            IE_OP%Ng_theta=run_data%cpt%Ng_RC_theta
            IE_OP%Ng_phi=run_data%cpt%Ng_RC_phi
        ENDIF


    ENDSUBROUTINE


    SUBROUTINE PREPARE_TABLES_FOR_GREENS_SCALARS(g_pow, IE_OP)
        INTEGER, INTENT(IN) :: g_pow
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        REAL(DP) :: s
        ASSOCIATE (Nr=>IE_OP%Domain%Nr, Domain=>IE_OP%Domain)

            s=GET_MIN_S(IE_OP)
            CALL  PREPARE_GREENS_SCALARS_TABLES(IE_OP%GRID_LAT, s,&
                IE_OP%Ng_theta, IE_OP%Ng_phi, g_pow,  IE_OP%mpi, &
                IE_OP%GR_TABLE)

            IE_OP%GR_TABLE%TENSOR_TYPE=IE_OP%TENSOR_TYPE
            CALL SET_MAX_CHUNK_SIZE(Nr, IE_OP%TN_rr, IE_OP%GRID_LAT, IE_OP%GR_TABLE%TABLE)
            IE_OP%MEM_COUNTER(MEM_DIST)= SIZE(IE_OP%GR_TABLE%TABLE%DIST)*R_SIZE_GB
        END ASSOCIATE

    ENDSUBROUTINE
   
    PURE FUNCTION GET_MIN_S(IE_OP) RESULT(RES)
        TYPE (INTEGRAL_OPERATOR), INTENT(IN) :: IE_OP
        REAL(DP) :: RES

        ASSOCIATE (Nr=>IE_OP%Domain%Nr, Domain=>IE_OP%Domain)
            RES=MINVAL(R_ONE-IE_OP%Domain%r(0:Nr-1)/Domain%r(1:Nr))
        END ASSOCIATE
    ENDFUNCTION

    SUBROUTINE CALC_MEM_FOR_SERIES(IE_OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        INTEGER :: I
        IE_OP%MEM_COUNTER(MEM_SERIES)=R_ZERO
        IF (ALLOCATED(IE_OP%SERIES)) THEN
            DO I=1, SIZE(IE_OP%SERIES)
                IF (ASSOCIATED(IE_OP%SERIES(I)%S)) THEN
                    IE_OP%MEM_COUNTER(MEM_SERIES)=IE_OP%MEM_COUNTER(MEM_SERIES)+&
                        SIZE(IE_OP%SERIES(I)%S)*R_SIZE_GB*R_TWO
                ENDIF
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALC_MEM_FOR_SCALARS(IE_OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        INTEGER :: I
        
        IE_OP%MEM_COUNTER(MEM_SCALARS)=R_ZERO
        IF (.NOT. ALLOCATED(IE_OP%GR_TABLE%TF)) RETURN
        DO I=1, SIZE(IE_OP%GR_TABLE%TF)
            IF (ALLOCATED(IE_OP%GR_TABLE%TF(I)%F_func_der)) THEN
                IE_OP%MEM_COUNTER(MEM_SCALARS)= IE_OP%MEM_COUNTER(MEM_SCALARS)+ &
                    SIZE(IE_OP%GR_TABLE%TF(I)%F_func_der)*R_SIZE_GB*R_TWO

                IE_OP%MEM_COUNTER(MEM_SCALARS)= IE_OP%MEM_COUNTER(MEM_SCALARS)+ &
                    SIZE(IE_OP%GR_TABLE%TF(I)%CORR_MULT)*R_SIZE_GB*R_TWO
            ENDIF

        ENDDO
    ENDSUBROUTINE


    SUBROUTINE GATHER_SERIES(IE_OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        INTEGER :: I, J
        ASSOCIATE(SERIES=>IE_OP%SERIES)
        DO I=1, SIZE(SERIES)
            DO J=1, SERIES(I)%Nrr
                CALL GATHER_ARRAY(SERIES(I)%S(:,J), IE_OP%mpi)
            ENDDO
        ENDDO
    END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE PREPARE_SPECTRAL_OPERATOR(IE_OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        REAL(DP) :: T
        ASSOCIATE(Domain=>IE_OP%Domain, bkg=>IE_OP%bkg,&
                mpi=>IE_OP%mpi, Nterms=>IE_OP%Nterms)
            IF ( ABS(bkg%w) <TINY(T) ) THEN
                T=ZERO_FREQ
            ELSE
                T=R_TWO*PI/bkg%w/3600.0_DP
            ENDIF
            IE_OP%Period=T
            CALL  CREATE_RADIAL_DOMAIN(Domain, bkg, mpi,  Nterms,  IE_OP%rad_op )
            IE_OP%MEM_COUNTER(MEM_SPEC_OP)=CALC_RADIAL_OPERATOR_MEM(IE_OP%rad_op)
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_FIRST_Q_NNODES(IE_OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        INTEGER :: Ng, Ng_max
        Ng=MIN(IE_OP%Ng_theta, IE_OP%Ng_phi)
        Ng_max=MAXVAL(IE_OP%GR_TABLE%Q_NNodes(2:))
        IE_OP%GR_TABLE%Q_NNodes(1)=&
            MAX(IE_OP%Ng_theta, IE_OP%Ng_phi)

        IF (Ng_max>Ng) THEN
            CALL LOGGER("GEMMIE suspect that you set up too small value for gauss nodes number")
            CALL PRINTF_LOG("Gauss node number for close distances:", Ng)
            CALL PRINTF_LOG("Maximal gauss node number for far distances:", Ng_max)
            CALL LOGGER("GEMMIE _increase_ number of gauss nodes at short distances!!!")
            IF (MODULO(Ng_max,2)==1) Ng_max=Ng_max+1
            IE_OP%GR_TABLE%Q_NNodes(1)=Ng_max
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SHOW_MAPPER_COUNTERS(IE_OP)
        USE MODIFIED_FUNCTIONS_MODULE
        TYPE (INTEGRAL_OPERATOR), INTENT(IN) :: IE_OP
        INTEGER :: counters(SIZE(IE_OP%GR_TABLE%Q_SWITCHES))
        INTEGER :: min_chunk(SIZE(IE_OP%GR_TABLE%Q_SWITCHES))
        INTEGER :: max_chunk(SIZE(IE_OP%GR_TABLE%Q_SWITCHES))
        REAL(DP) :: angles(SIZE(IE_OP%GR_TABLE%Q_SWITCHES))
        counters=IE_OP%GR_TABLE%TABLE%L_MAP%counters
        min_chunk=IE_OP%GR_TABLE%TABLE%L_MAP%counters
        max_chunk=min_chunk
        CALL GET_ARRAY_SUM(counters, IE_OP%mpi%comm)
        CALL GET_MIN(min_chunk, IE_OP%mpi%comm)
        CALL GET_MAX(max_chunk, IE_OP%mpi%comm)
        CALL PRINTF_LOG("Number of gauss nodes: ", IE_OP%GR_TABLE%Q_NNodes)
        angles=R_TWO*ASIN(IE_OP%GR_TABLE%Q_SWITCHES)
        angles(2:)=RAD2DEG(angles(SIZE(angles):2:-1))
        angles(1)=R_ZERO
        CALL PRINTF_LOG("Change at distance   : ", angles)
        CALL PRINTF_LOG("Number of integrals  : ", counters)
        CALL PRINTF_LOG("Min number of integrals  : ", min_chunk)
        CALL PRINTF_LOG("Max number of integrals  : ", max_chunk)
    ENDSUBROUTINE


    SUBROUTINE OP_BARRIER(OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(IN) :: OP
        CALL BARRIER(OP%mpi)
    ENDSUBROUTINE

    SUBROUTINE D2D_MATCH_BARRIER(OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: OP
        CALL BARRIER(OP%IE_OP)
    ENDSUBROUTINE
    SUBROUTINE D2O_BARRIER(OP)
        TYPE (OPERATOR_D2O), INTENT(IN) :: OP
        CALL BARRIER(OP%IE_OP)
    ENDSUBROUTINE
    SUBROUTINE D2D_BARRIER(OP)
        TYPE (OPERATOR_D2D), INTENT(IN) :: OP
        CALL BARRIER(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SERIES_IE_OP(OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: OP
        IF (ALLOCATED(OP%SERIES)) CALL DEALLOCATE_SERIES(OP%SERIES)
        CALL DELETE_RADIAL_OPERATOR(OP%rad_op)
        OP%MEM_COUNTER(MEM_SERIES)=R_ZERO
        OP%MEM_COUNTER(MEM_SPEC_OP)=R_ZERO
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SERIES_D2D_MATCH(OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: OP
        CALL DEALLOCATE_SERIES(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SERIES_D2D(OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: OP
        CALL DEALLOCATE_SERIES(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SERIES_D2O(OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: OP
        CALL DEALLOCATE_SERIES(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SCALARS_IE_OP(OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: OP
        IF (ALLOCATED(OP%GR_TABLE%TF))   DEALLOCATE(OP%GR_TABLE%TF)
        IF (ALLOCATED(OP%GR_TABLE%TABLE%Y))  &
                DEALLOCATE(OP%GR_TABLE%TABLE%Y)

        IF (ALLOCATED(OP%GR_TABLE%TABLE%Y22))  &
                DEALLOCATE(OP%GR_TABLE%TABLE%Y22)

        IF (ALLOCATED(OP%GR_TABLE%TABLE%alpha))  &
                DEALLOCATE(OP%GR_TABLE%TABLE%alpha)

        IF (ALLOCATED(OP%GR_TABLE%TABLE%DIST))  &
                DEALLOCATE(OP%GR_TABLE%TABLE%DIST)
        IF (ALLOCATED(OP%GR_TABLE%TABLE%L_MAP%int_kind))  &
                DEALLOCATE(OP%GR_TABLE%TABLE%L_MAP%int_kind)
        IF (ALLOCATED(OP%GR_TABLE%TABLE%L_MAP%coords))  &
                DEALLOCATE(OP%GR_TABLE%TABLE%L_MAP%coords)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SCALARS_D2D_MATCH(OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: OP
        CALL DEALLOCATE_SCALARS(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SCALARS_D2D(OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: OP
        CALL DEALLOCATE_SCALARS(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_SCALARS_D2O(OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: OP
        CALL DEALLOCATE_SCALARS(OP%IE_OP)
    ENDSUBROUTINE


    SUBROUTINE DEALLOCATE_FFT_BUFFERS_D2D_MATCH(OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: OP
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc_a2a)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_D2O(OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: OP
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc_dom)
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc_obs)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_D2D(OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: OP
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc_dom_src)
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc_dom_recv)
    ENDSUBROUTINE

    SUBROUTINE ZERIFY_SCALAR(K, IE_OP)
        INTEGER, INTENT(IN) :: K
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%F_func_der)) &
            IE_OP%GR_TABLE%TF(K)%F_func_der=C_ZERO
        !IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%F_func_der_leg)) &
        !    IE_OP%GR_TABLE%TF(K)%F_func_der_leg=C_ZERO
        !IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%F_antid)) &
        !    IE_OP%GR_TABLE%TF(K)%F_antid=C_ZERO
        IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%CORR_MULT))&
            IE_OP%GR_TABLE%TF(K)%CORR_MULT=C_ZERO
    ENDSUBROUTINE


    FUNCTION MEM_REQ_S2O_TENSOR(S2O_OP) RESULT(RES)
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        REAL(DP) :: RES
        INTEGER :: Nr_src, Ntheta, Nphi
        Nr_src=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
        Ntheta=S2O_OP%IE_OP%Domain%Ntheta
        Nphi=S2O_OP%IE_OP%Domain%Nphi
        IF (S2O_OP%IE_OP%Domain%GLOBE) THEN
            RES=17.0_DP*Nr_src*Ntheta*(Nphi+1) &
                *SIZE(S2O_OP%theta_obs)/R_TWO
        ELSE
            RES=17.0_DP*Nr_src*Ntheta*(Nphi) &
                *SIZE(S2O_OP%theta_obs)
        ENDIF
        RES=RES*R_TWO*R_SIZE_GB;
    ENDFUNCTION

    FUNCTION MEM_REQ_S2A_TENSOR(S2A_OP) RESULT(RES)
        TYPE (OPERATOR_D2D), INTENT(IN) :: S2A_OP
        REAL(DP) :: RES
        IF (S2A_OP%Src%GLOBE) THEN
            RES=9.0_DP*S2A_OP%Src%Nr*(S2A_OP%Src%Nphi+1)*S2A_OP%Src%Ntheta &
                *S2A_OP%Recv%Nr*S2A_OP%Recv%Ntheta/R_TWO
        ELSE
            RES=9.0_DP*S2A_OP%Src%Nr*(S2A_OP%Src%Nphi)*S2A_OP%Src%Ntheta &
                *S2A_OP%Recv%Nr*S2A_OP%Recv%Ntheta
        ENDIF
        RES=RES*R_TWO*R_SIZE_GB;
    ENDFUNCTION

    FUNCTION MEM_REQ_A2A_TENSOR_S2A(S2A_OP) RESULT(RES)
        TYPE (OPERATOR_D2D), INTENT(IN) :: S2A_OP
        REAL(DP) :: RES
        RES=MEM_REQ_A2A_TENSOR_A(S2A_OP%Recv)
    ENDFUNCTION

    FUNCTION MEM_REQ_A2A_TENSOR_A2A(A2A_OP) RESULT(RES)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        REAL(DP) :: RES
        RES=MEM_REQ_A2A_TENSOR_A(A2A_OP%IE_OP%Domain)
    ENDFUNCTION

    FUNCTION MEM_REQ_A2A_TENSOR_A(Anomaly) RESULT(RES)
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Anomaly
        REAL(DP) :: RES

        IF (Anomaly%GLOBE) THEN
            RES=3.0_DP*(3.0_DP*Anomaly%Ntheta*Anomaly%Nr+R_ONE)&
                *Anomaly%Ntheta*Anomaly%Nr*(Anomaly%Nphi+1)/4.0_DP;
        ELSE
            RES=3.0_DP*(3.0_DP*Anomaly%Ntheta*Anomaly%Nr+R_ONE)&
                *Anomaly%Ntheta*Anomaly%Nr*Anomaly%Nphi/2.0_DP;
        ENDIF

        RES=RES*R_TWO*R_SIZE_GB;
    ENDFUNCTION

    SUBROUTINE REWIND_OP_IE(IE_OP)
        TYPE(INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        IE_OP%IS_COMPUTED=.FALSE.
        IE_OP%FFT_IS_DONE=.FALSE.
    ENDSUBROUTINE

    SUBROUTINE REWIND_OP_D2D(OP)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: OP
        CALL REWIND_OP_IE(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE REWIND_OP_D2O(OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: OP
        CALL REWIND_OP_IE(OP%IE_OP)
    ENDSUBROUTINE

    SUBROUTINE REWIND_OP_D2D_MATCH(OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: OP
        CALL REWIND_OP_IE(OP%IE_OP)
    ENDSUBROUTINE
ENDMODULE 

MODULE  INTEGRAL_OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES_MODULE
    USE CHECK_MEMORY
    USE TIMER_MODULE
    IMPLICIT NONE
    PRIVATE 

    REAL(DP), PUBLIC,  PARAMETER :: ZERO_FREQ=-1


    TYPE :: INTEGRAL_OPERATOR

        TYPE(BACKGROUND_TYPE) :: BKG
        TYPE(DOMAIN_SHAPE_TYPE) :: Domain
        TYPE(MPI_STATE_TYPE)::mpi
        ! For computations 
        INTEGER :: Nterms = -1 !Number of terms in series
!        INTEGER :: Nterms_loc(2)=-1 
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
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc

        LOGICAL :: FFT_IS_DONE=.FALSE.
        LOGICAL :: IS_COMPUTED =.FALSE.
    ENDTYPE  


    TYPE ::  OPERATOR_D2D_MATCH
        TYPE(INTEGRAL_OPERATOR) :: IE_OP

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
        REAL(DP), ALLOCATABLE :: theta_obs(:)
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_obs


        INTEGER  :: L_obs
        INTEGER  :: L_src(2) 
        INTEGER  :: Nr_src
        COMPLEX(DP), ALLOCATABLE :: siga(:,:,:)

        COMPLEX(DP), ALLOCATABLE :: G_E(:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: G_H(:,:,:,:,:)
    ENDTYPE

    TYPE :: OPERATOR_D2D
        TYPE(INTEGRAL_OPERATOR) :: IE_OP
        TYPE(DOMAIN_SHAPE_TYPE) :: Src
        TYPE(DOMAIN_SHAPE_TYPE) :: Recv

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
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_IE_OP
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_D2D_MATCH
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_D2O
    ENDINTERFACE


    PUBLIC :: OPERATOR_D2D_MATCH, OPERATOR_D2O, OPERATOR_D2D
    PUBLIC :: BARRIER 
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: PREPARE_TABLES_FOR_GREENS_SCALARS
    PUBLIC :: PREPARE_SPECTRAL_OPERATOR
    PUBLIC :: GATHER_SERIES
    PUBLIC :: DEALLOCATE_SERIES, DEALLOCATE_SCALARS

    PUBLIC :: SHOW_MAPPER_COUNTERS
    PUBLIC :: FFT_CURRENTS_FORWARD, FFT_CURRENTS_BACKWARD
    PUBLIC :: DEALLOCATE_FFT_BUFFERS

    PUBLIC :: ZERIFY_SCALAR, DUMP_TF_FOR_EACH_PROCESS, &
        DUMP_SERIES_FOR_EACH_PROCESS,TRANSFROM_SERIES_FOR_LAPLACIAN

CONTAINS

    SUBROUTINE PREPARE_INTEGRAL_OPERATOR(run_data, domain, VOLUME_RECVS, mpi, IE_OP, bkg)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: domain
        LOGICAL, INTENT(IN) :: VOLUME_RECVS
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        TYPE (BACKGROUND_TYPE), INTENT(IN), OPTIONAL :: bkg
        INTEGER :: Nr, Nphi, Nt, len_fft

        IE_OP%mpi=mpi
        IE_OP%Domain=domain

        IF (PRESENT(bkg)) THEN
            IE_OP%Bkg=bkg
        ELSE
            IE_OP%Bkg=run_data%work_bkg
        ENDIF

        CALL ADD_TO_BKG(IE_OP%Domain, IE_OP%Bkg)
        CALL SET_BKG_INDEXES(IE_OP%BKG, IE_OP%Domain)

        IF ( VOLUME_RECVS) THEN 
            IE_OP%Nterms=run_data%cpt%Nterms_IE
        ELSE
            IE_OP%Nterms=run_data%cpt%Nterms_RC
        ENDIF
        IE_OP%Q_THRESHOLD=run_data%cpt%Q_THRESHOLD
        Nr=Domain%Nr 


        SELECT CASE(Domain%PHI_TYPE)
        CASE (PHI_GLOBE) 
            Nphi=domain%Nphi/2+1
            len_fft=domain%Nphi
        CASE (PHI_LOC_SYMM) 
            Nphi=domain%Nphi
            len_fft=2*domain%Nphi
        CASE (PHI_LOC_NO_SYMM) 
            Nphi=2*domain%Nphi
            len_fft=2*domain%Nphi
            CALL LOGGER_ERROR("UNSUPPORTED FEATURE ") 
            CALL FINALIZE_GEMMIE()
            STOP 6
        CASE DEFAULT
            CALL LOGGER_ERROR("WRONG VALUE FOR PHI_GLOBE AT "//__FILE__ ) 
            CALL FINALIZE_GEMMIE()
            STOP 6
        ENDSELECT 


        IF ( VOLUME_RECVS ) THEN 
            IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi)

            IE_OP%TENSOR_TYPE=IE_KERNEL
        ELSE
            IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi, &
                run_data%recvs%thetas)

            IE_OP%TENSOR_TYPE=COLLOC_KERNEL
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

        CALL  CHECK_MEM("BEFORE FFTW CALCULATOR CONSTRUCTION", IE_OP%mpi)
        IE_OP%FFT_calc=CREATE_DISTRIBUTED_FFT_CALCULATOR(3*Nr*Nt, len_fft, IE_OP%mpi)

        CALL  CHECK_MEM("PREPARATIONS ARE DONE", IE_OP%mpi)
    ENDSUBROUTINE



    SUBROUTINE PREPARE_TABLES_FOR_GREENS_SCALARS(g_pow, IE_OP)
        INTEGER, INTENT(IN) :: g_pow
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        REAL(DP) :: s
        ASSOCIATE (Nr=>IE_OP%Domain%Nr, Domain=>IE_OP%Domain)
            s=MINVAL(R_ONE-IE_OP%Domain%r(0:Nr-1)/Domain%r(1:Nr))
            IE_OP%GR_TABLE=PREPARE_GREENS_SCALARS_TABLES(IE_OP%GRID_LAT, s,&
               IE_OP%Ng_theta, IE_OP%Ng_phi, g_pow,  IE_OP%mpi)

            IE_OP%GR_TABLE%TENSOR_TYPE=IE_OP%TENSOR_TYPE
            CALL SET_MAX_CHUNK_SIZE(Nr, IE_OP%GRID_LAT, IE_OP%GR_TABLE%TABLE)
        ENDASSOCIATE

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
    ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE TRANSFROM_SERIES_FOR_LAPLACIAN(IE_OP, Ns)
        USE SERIES_ASYMPTOTICS
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        INTEGER, INTENT(IN) :: Ns
        INTEGER :: I, J, K
        TYPE (ASYMP_CORRECTORS_TYPE) :: A_TMP 
        REAL(DP):: sn(4), sn0(4)
        COMPLEX(DP) :: a(ASYMP_TYPE_0:ASYMP_TYPE_3)
        ASSOCIATE(SERIES=>IE_OP%SERIES(Ns))
!            SERIES%S=C_ZERO

!            SERIES%A_CORR(1)%TERMS(:, ASYMP_TYPE_1:)=C_ZERO
!            SERIES%A_CORR(1)%A0=C_ZERO
            !RETURN
            DO J=1, SERIES%Nrr
                sn=R_ONE-SERIES%A_CORR(J)%alpha
                sn0=sn

                DO I=1, SERIES%Nterms
                    
                    DO K=ASYMP_TYPE_0, ASYMP_TYPE_3
                        a(K)=SUM(MULT_OR_ZERO(sn,SERIES%A_CORR(J)%TERMS(:, K)))
                    ENDDO
                    
                    SERIES%S(I,J)= SERIES%S(I,J)+&
  !                      ((a(2)+4.0_DP*a(1)+6.0_DP*a(0))*I+a(3)+3.0_DP*a(2)+6.0_DP*a(1)+6.0_DP*a(0))/&
  !                      (I*(I*(I*(I+6.0_DP)+11.0_DP)+6.0_DP))*(2.0_DP*I+1.0_DP)
                    ((a(3)+6.0_DP*a(2)+18.0_DP*a(1)+24.0_DP*a(0))*I+4.0_DP*a(3)+12.0_DP*a(2)+24.0_DP*a(1)+24.0_DP*a(0))/&
                        &(I*(I*(I*(I*(I+10.0_DP)+35.0_DP)+50.0_DP)+24.0_DP))*(2.0_DP*I+1.0_DP)

                    SERIES%S(I,J)=SERIES%S(I,J)/I/(I+R_ONE)
                    sn=MULT_OR_ZERO(sn0,sn)
                ENDDO
                A_TMP=SERIES%A_CORR(J)
                PRINT*, SERIES%A_CORR(J)%A0, SERIES%A_CORR(J)%TERMS(0,:)
            !    A_TMP%A0=C_ZERO
                A_TMP%ASYMP_TYPE=MIN(SERIES%A_CORR(J)%ASYMP_TYPE+2, ASYMP_NO_ASYMP)
                A_TMP%TERMS=C_ZERO
                A_TMP%A=C_ZERO

                A_TMP%TERMS(0, ASYMP_TYPE_1)=-SERIES%A_CORR(J)%A0

                A_TMP%TERMS(:, ASYMP_TYPE_2)=SERIES%A_CORR(J)%TERMS(:,ASYMP_TYPE_0) 
                A_TMP%TERMS(:, ASYMP_TYPE_3)=SERIES%A_CORR(J)%TERMS(:,ASYMP_TYPE_1)+&
                   R_TWO* SERIES%A_CORR(J)%TERMS(:,ASYMP_TYPE_0) 

                A_TMP%TERMS(:, ASYMP_TYPE_4)=SERIES%A_CORR(J)%TERMS(:,ASYMP_TYPE_2)+&
                   4.0_DP* SERIES%A_CORR(J)%TERMS(:,ASYMP_TYPE_1)+&
                   6.0_DP* SERIES%A_CORR(J)%TERMS(:,ASYMP_TYPE_0)

                A_TMP%A(1)=A_TMP%TERMS(0, A_TMP%ASYMP_TYPE)
                A_TMP%A(2)=SERIES%A_CORR(J)%A0!A_TMP%TERMS(0, MIN(A_TMP%ASYMP_TYPE+1, ASYMP_TYPE_MAX))
                SERIES%A_CORR(J)=A_TMP
            ENDDO
        ENDASSOCIATE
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
            IE_OP%rad_op = CREATE_RADIAL_DOMAIN(Domain, bkg, mpi,  Nterms)
        ENDASSOCIATE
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


    SUBROUTINE DUMP_TF_FOR_EACH_PROCESS(IE_OP, I_cmp, fname)
        USE IO_UTILITIES
        TYPE (INTEGRAL_OPERATOR), INTENT(IN) :: IE_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER (len=*) , INTENT(IN) :: fname
        CHARACTER (len=4) :: me_str
        WRITE(me_str, '(I4)') IE_OP%mpi%me
        me_str=ADJUSTL(me_str)
        CALL DUMP_ARRAY_COMPLEX(SHAPE(IE_OP%GR_TABLE%TF(I_cmp)%F_func_der), &
            IE_OP%GR_TABLE%TF(I_cmp)%F_func_der, & 
            "Proc_"//trim(me_str)//"_TF_"//fname)

    ENDSUBROUTINE

    SUBROUTINE DUMP_SERIES_FOR_EACH_PROCESS(IE_OP, I_cmp, fname)
        USE IO_UTILITIES
        TYPE (INTEGRAL_OPERATOR), INTENT(IN) :: IE_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER (len=*) , INTENT(IN) :: fname
        CHARACTER (len=4) :: me_str
        WRITE(me_str, '(I4)') IE_OP%mpi%me
        me_str=ADJUSTL(me_str)
        CALL DUMP_ARRAY_COMPLEX(SHAPE(IE_OP%SERIES(I_cmp)%S), &
            IE_OP%SERIES(I_cmp)%S, & 
            "Proc_"//trim(me_str)//"_SERIES_"//fname)

    ENDSUBROUTINE

    SUBROUTINE FFT_CURRENTS_FORWARD(IE_OP, j_in, j_out)
        TYPE(INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        COMPLEX(DP), INTENT(IN) :: j_in(IE_OP%FFT_calc%Nt, IE_OP%Domain%Nphi_loc(1):IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(IE_OP%FFT_calc%Nt, 1:2,&
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )

        LOGICAL :: ADD_ZEROS
        IF (IE_OP%FFT_IS_DONE) THEN 
            ADD_ZEROS = IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
            CALL CALC_FFT_REPACK(IE_OP%GRID_LAT%Nphi,j_in, IE_OP%FFT_calc,&
                FFT_FWD, j_out, ADD_ZEROS)
        ELSE
            CALL CALC_FFT_REPACK(IE_OP%GRID_LAT%Nphi,j_in, IE_OP%FFT_calc,&
                FFT_FWD, j_out)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE FFT_CURRENTS_BACKWARD(IE_OP, j_in, j_out)
        TYPE(INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP 
        COMPLEX(DP), INTENT(IN) :: j_in(IE_OP%FFT_calc%Nt, 1:2,&
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: j_out(IE_OP%FFT_calc%Nt, IE_OP%Domain%Nphi_loc(1):IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF

        GET_FIRST_HALF = IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(IE_OP%GRID_LAT%Nphi,j_in, IE_OP%FFT_calc,&
            FFT_BWD, j_out, GET_FIRST_HALF)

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
        IF (ALLOCATED(OP%SERIES)) DEALLOCATE(OP%SERIES)
        CALL DELETE_RADIAL_OPERATOR(OP%rad_op)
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

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_IE_OP(OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: OP
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_D2D_MATCH(OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: OP
        CALL DEALLOCATE_FFT_BUFFERS(OP%IE_OP%FFT_calc)
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_D2O(OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: OP
        CALL DEALLOCATE_FFT_BUFFERS(OP%IE_OP%FFT_calc)
        CALL DEALLOCATE_FFT_BUFFERS(OP%FFT_calc_obs)
    ENDSUBROUTINE
    SUBROUTINE ZERIFY_SCALAR(K, IE_OP)
        INTEGER, INTENT(IN) :: K
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%F_func_der)) &
            IE_OP%GR_TABLE%TF(K)%F_func_der=C_ZERO
        IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%F_func_der_leg)) &
            IE_OP%GR_TABLE%TF(K)%F_func_der_leg=C_ZERO
        IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%F_antid)) &
            IE_OP%GR_TABLE%TF(K)%F_antid=C_ZERO
        IF (ALLOCATED(IE_OP%GR_TABLE%TF(K)%CORR_MULT))&
            IE_OP%GR_TABLE%TF(K)%CORR_MULT=C_ZERO
    ENDSUBROUTINE
ENDMODULE 

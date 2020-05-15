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
    USE CTL_TYPES
    USE CHECK_MEMORY
    IMPLICIT NONE
    PRIVATE 

    REAL(DP), PUBLIC,  PARAMETER :: ZERO_FREQ=-1


    TYPE :: INTEGRAL_OPERATOR

        TYPE(BACKGROUND_TYPE) :: BKG
        TYPE(DOMAIN_SHAPE_TYPE) :: Domain
        TYPE(MPI_STATE_TYPE)::mpi
        ! For computations 
        INTEGER :: Nterms = -1 !Number of terms in series
        INTEGER :: Nterms_loc(2)=-1 
        INTEGER :: TN_rr  = -1 !packed size along R in balancing during integration
        INTEGER :: TENSOR_TYPE=IE_KERNEL
        TYPE(RADIAL_OPERATOR_TYPE) :: rad_op

        TYPE(GRID_TRIGONOMETRY) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), ALLOCATABLE :: INT_GRID_LAT(:)
        TYPE(INTEGRATION_NODES_GRID), ALLOCATABLE :: INT_GRID_LAT2(:)

        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: SERIES(:)
        TYPE (GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        LOGICAL :: FFT_IS_DONE=.FALSE.
        LOGICAL :: IS_COMPUTED =.FALSE.
        REAL(DP):: Period=ZERO_FREQ-1
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc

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


        COMPLEX(DP), ALLOCATABLE :: G_tot(:,:,:,:,:,:) !Only for dump and testing
    ENDTYPE

    TYPE :: OPERATOR_D2O
        TYPE(INTEGRAL_OPERATOR) :: IE_OP
        REAL(DP) :: r_obs
        INTEGER  :: Ntheta_obs, Ns
        REAL(DP), ALLOCATABLE :: theta_obs(:)
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc_obs


        INTEGER  :: L_obs
        INTEGER  :: L_src(2) 
        INTEGER  :: Nr_src
        COMPLEX(DP), ALLOCATABLE :: siga(:,:,:)

        COMPLEX(DP), ALLOCATABLE :: G_E(:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: G_H(:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: G_E_tot(:,:,:,:,:) !Only for dump and testing
        COMPLEX(DP), ALLOCATABLE :: G_H_tot(:,:,:,:,:) !Only for dump and testing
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


    PUBLIC :: OPERATOR_D2D_MATCH, OPERATOR_D2O
    PUBLIC :: BARRIER 
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: PREPARE_TABLES_FOR_GREENS_SCALARS
    PUBLIC :: PREPARE_SPECTRAL_OPERATOR
    PUBLIC :: GATHER_SERIES
    PUBLIC :: DEALLOCATE_SERIES
    PUBLIC :: FFT_CURRENTS_FORWARD, FFT_CURRENTS_BACKWARD
CONTAINS
    SUBROUTINE PREPARE_INTEGRAL_OPERATOR(bkg, domain, cpt,  comm, IE_OP, thetas_obs)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: domain
        TYPE(COMPUTATIONAL_PARAMETERS_TYPE), INTENT(IN) :: cpt
        INTEGER (MPI_CTL_KIND), INTENT(IN) :: comm
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        REAL(DP), OPTIONAL, INTENT(IN) :: thetas_obs(:)
        INTEGER :: Nr, Nphi, Nt, len_fft
        INTEGER :: I
        INTEGER :: N_q

        CALL INIT_MPI_STATE(IE_OP%mpi, comm)
        IE_OP%Domain=domain
        IE_OP%Bkg=bkg
        CALL ADD_TO_BKG(IE_OP%Domain, IE_OP%Bkg)
        CALL SET_BKG_INDEXES(IE_OP%BKG, IE_OP%Domain)
        IE_OP%Nterms=cpt%Nterms
        Nr=Domain%Nr 

        IE_OP%Nterms_loc=GET_SUB_ARRAY_INDEXES(IE_OP%Nterms, IE_OP%mpi)
        N_q=SIZE(cpt%Ns) 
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

        CALL  CHECK_MEM(IE_OP%mpi)
        CALL LOGGER("BEFORE INT_GRID_TRIG")

        IF ( .NOT. PRESENT(thetas_obs)) THEN 
            IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi)
            IE_OP%TENSOR_TYPE=IE_KERNEL
        ELSE
            IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(Domain%dphi, Domain%thetas, Nphi, thetas_obs)
            IE_OP%TENSOR_TYPE=COLLOC_KERNEL
        ENDIF
        Nt=IE_OP%GRID_LAT%Ntheta
        

        IE_OP%Domain%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%Domain%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)


        IE_OP%GRID_LAT%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%GRID_LAT%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)



        IE_OP%GRID_LAT%Nphi_loc_max=IE_OP%GRID_LAT%Nphi_loc(2)-IE_OP%GRID_LAT%Nphi_loc(1)+1

        CALL GET_MAX(IE_OP%GRID_LAT%Nphi_loc_max, IE_OP%mpi%comm)

        CALL  CHECK_MEM(IE_OP%mpi)
        CALL LOGGER("BEFORE INT_GRID_LAT")

        IF (ALLOCATED(IE_OP%INT_GRID_LAT)) DEALLOCATE(IE_OP%INT_GRID_LAT)
        IF (ALLOCATED(IE_OP%INT_GRID_LAT2)) DEALLOCATE(IE_OP%INT_GRID_LAT2)

        ALLOCATE(IE_OP%INT_GRID_LAT(N_q))
        ALLOCATE(IE_OP%INT_GRID_LAT2(N_q))
#define dint2
        DO I=1, N_q
#ifdef dint2
            IE_OP%INT_GRID_LAT(I)%WN_phi=PREPARE_PHI_WEIGHTS_NODES&
                &(Domain%dphi,Nphi, cpt%Nr(I), cpt%Nr(I))
            IE_OP%INT_GRID_LAT(I)%WN_theta=PREPARE_THETA_WEIGHTS_NODES&
                &(Domain%thetas, cpt%Ns(I),cpt%Ns(I))
#else
            IE_OP%INT_GRID_LAT(I)%WN_phi=PREPARE_PHI_WEIGHTS_NODES&
                &(Domain%dphi,Nphi, cpt%Ns(I), cpt%Nr(I))
            IE_OP%INT_GRID_LAT(I)%WN_theta=PREPARE_THETA_WEIGHTS_NODES&
                &(Domain%thetas, cpt%Ns(I),cpt%Nr(I))
#endif
        ENDDO

        DO I=1, N_q
            IE_OP%INT_GRID_LAT2(I)%WN_phi=PREPARE_PHI_WEIGHTS_NODES&
                &(Domain%dphi,Nphi, cpt%Ns(I), cpt%Ns(I))
            IE_OP%INT_GRID_LAT2(I)%WN_theta=PREPARE_THETA_WEIGHTS_NODES&
                &(Domain%thetas, cpt%Ns(I),cpt%Ns(I))
        ENDDO
         
        CALL  CHECK_MEM(IE_OP%mpi)
        CALL LOGGER("FFT CALCULATOR")
        IE_OP%FFT_calc=CREATE_DISTRIBUTED_FFT_CALCULATOR(3*Nr*Nt, len_fft, IE_OP%mpi)

        CALL  CHECK_MEM(IE_OP%mpi)
        CALL LOGGER("PREPARATIONS ARE DONE")
    ENDSUBROUTINE

    SUBROUTINE PREPARE_TABLES_FOR_GREENS_SCALARS(IE_OP)
        TYPE (INTEGRAL_OPERATOR), INTENT(INOUT) :: IE_OP
        REAL(DP) :: s
        ASSOCIATE (Nr=>IE_OP%Domain%Nr, Domain=>IE_OP%Domain)
            s=MINVAL(R_ONE-IE_OP%Domain%r(0:Nr-1)/Domain%r(1:Nr))
            IE_OP%GR_TABLE=PREPARE_GREENS_SCALARS_TABLES(IE_OP%GRID_LAT, s, IE_OP%Nterms,&
                & IE_OP%mpi)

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
ENDMODULE 

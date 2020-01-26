MODULE  OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    
    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE EXPAND_GREEN_SCALARS_MODULE, ONLY: SINGULARITY_GPP_COEFFS=>EXPAND_LOG_COS2,&
        ASSYMP_COS_EXPAND
    USE DOUBLE_LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES
    IMPLICIT NONE
    PRIVATE 

    TYPE OPERATOR_A2A
        TYPE(BACKGROUND_TYPE) :: BKG
        TYPE(DOMAIN_SHAPE_TYPE) :: Anomaly
        TYPE(RADIAL_OPERATOR_TYPE) :: rad_op

        TYPE(GRID_TRIGONOMETRY) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), ALLOCATABLE :: INT_GRID_LAT(:)
        
        INTEGER :: L, Ns 
        INTEGER:: Nterms !Number of terms in series
        TYPE (GREEN_SCALARS_TABLE_TYPE) ::GR_TABLE

        COMPLEX(DP),ALLOCATABLE :: SC_COEFFS(:,:) !SC_COEFFS(Nterms,4)
        COMPLEX(DP), ALLOCATABLE ::G_lin(:,:,:)  !G_lin(L, Nphi, 3)
        COMPLEX(DP), ALLOCATABLE ::G_sq(:,:,:,:) !G_sq(Ns,Ns, Nphi,3)
        COMPLEX(DP), ALLOCATABLE :: siga(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: sigb(:)
        REAL(DP), ALLOCATABLE :: sq_sigb(:)
        REAL(DP), ALLOCATABLE :: sq_v_r(:)
        REAL(DP), ALLOCATABLE :: sq_v_lat(:)

        TYPE(MPI_STATE_TYPE)::mpi

        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc

        COMPLEX(DP), ALLOCATABLE :: G(:,:,:,:,:,:)
    ENDTYPE

    INTERFACE BARRIER
        MODULE PROCEDURE IE_OP_BARRIER
    ENDINTERFACE

    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_A2A
    ENDINTERFACE


    INTEGER, PARAMETER ::    IE_LT_LAT_F(*)=[1, 2, 3]!, 4]
    INTEGER, PARAMETER ::    IE_LP_LAT_F(*)=[1, 2, 3]!, 4]
    INTEGER, PARAMETER ::    IE_LR_LAT_F(*)=[5, 6]
    INTEGER, PARAMETER ::    IE_RR_F(*)=[7]

    PUBLIC :: OPERATOR_A2A
    PUBLIC :: PREPARE_OPERATOR_A2A
    PUBLIC :: CALCULATE_A2A
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY

    PUBLIC :: PRINT_IE_FOR_CMP, DUMP_TENSOR_COMPONENT

CONTAINS
!#define dump_series
    SUBROUTINE PREPARE_OPERATOR_A2A(bkg, anomaly, cpt,  comm, IE_OP)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        TYPE(COMPUTATIONAL_PARAMETERS_TYPE), INTENT(IN) :: cpt
        INTEGER (MPI_CTL_KIND), INTENT(IN) :: comm
        TYPE (OPERATOR_A2A), INTENT(OUT) :: IE_OP
        REAL(DP)::s
        INTEGER :: Nr, Nphi, Nt, len_fft
        INTEGER :: I
        INTEGER :: N_q, Ng_r_max, Ng_s_max, NN
        INTEGER :: LEN_NR(4)
        CALL INIT_MPI_STATE(IE_OP%mpi, comm)
        IE_OP%Anomaly=anomaly
        IE_OP%Bkg=bkg
        CALL ADD_TO_BKG(IE_OP%Anomaly, IE_OP%Bkg)
        CALL SET_BKG_INDEXES(IE_OP%BKG, IE_OP%Anomaly)
        IE_OP%Nterms=cpt%Nterms
        Nr=anomaly%Nr 
        s=MINVAL(R_ONE-anomaly%r(0:Nr-1)/anomaly%r(1:Nr))

        N_q=SIZE(cpt%Ns)  
        IF (Anomaly%GLOBE) THEN
            Nphi=Anomaly%Nphi/2+1
            len_fft=Anomaly%Nphi
        ELSE
            Nphi=Anomaly%Nphi
            len_fft=2*Anomaly%Nphi
        ENDIF
        IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(anomaly%dphi,anomaly%thetas,Nphi)
        Nt=IE_OP%GRID_LAT%Ntheta


        IE_OP%Anomaly%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%Anomaly%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)


        IE_OP%GRID_LAT%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%GRID_LAT%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)



        IE_OP%GRID_LAT%Nphi_loc_max=IE_OP%GRID_LAT%Nphi_loc(2)-IE_OP%GRID_LAT%Nphi_loc(1)+1
        
        CALL GET_MAX(IE_OP%GRID_LAT%Nphi_loc_max, IE_OP%mpi%comm)

        NN = (Nt*(Nt+1))/2
        IE_OP%GRID_LAT%Ntheta2=NN

        IF (ALLOCATED(IE_OP%INT_GRID_LAT)) DEALLOCATE(IE_OP%INT_GRID_LAT)
        IF (ALLOCATED(IE_OP%sigb)) DEALLOCATE(IE_OP%sigb)
        IF (ALLOCATED(IE_OP%sq_sigb)) DEALLOCATE(IE_OP%sq_sigb)
        IF (ALLOCATED(IE_OP%sq_v_r)) DEALLOCATE(IE_OP%sq_v_r)
        IF (ALLOCATED(IE_OP%sq_v_lat)) DEALLOCATE(IE_OP%sq_v_lat)
        IF (ALLOCATED(IE_OP%siga))   DEALLOCATE(IE_OP%siga)

        ALLOCATE(IE_OP%INT_GRID_LAT(N_q))
        ALLOCATE(IE_OP%sigb(Nr))
        ALLOCATE(IE_OP%sq_sigb(Nr))
        ALLOCATE(IE_OP%sq_v_r(Nr))
        ALLOCATE(IE_OP%sq_v_lat(Nt))

        Ng_s_max=MAXVAL(cpt%Ns)
        Ng_r_max=MAXVAL(cpt%Nr)
        DO I=1, N_q
            IE_OP%INT_GRID_LAT(I)%WN_phi=PREPARE_PHI_WEIGHTS_NODES&
                &(anomaly%dphi,0,Nphi-1,cpt%Nr(I), cpt%Nr(I))
            IE_OP%INT_GRID_LAT(I)%WN_theta=PREPARE_THETA_WEIGHTS_NODES&
                &(anomaly%thetas,0, IE_OP%GRID_LAT%Ntheta-1, 0, IE_OP%GRID_LAT%Ntheta-1, cpt%Ns(I),cpt%Ns(I))
        ENDDO
        IE_OP%sq_v_lat=SQRT(IE_OP%GRID_LAT%SC_Theta_d(1,2,:)*IE_OP%GRID_LAT%dphi)
#ifndef dump_series
        LEN_NR(IE_LP)=(Nr*(Nr+1))/2
        LEN_NR(IE_LT)=(Nr*(Nr+1))/2
        LEN_NR(IE_LR)=Nr**2
        LEN_NR(IE_RR)=(Nr*(Nr+1))/2

        IE_OP%GR_TABLE=PREPARE_GREENS_SCALARS_TABLE(IE_OP%GRID_LAT,s,IE_OP%Nterms,&
            & IE_OP%mpi, 4, LEN_NR, Ng_s_max, Ng_r_max )
        CALL SET_MAX_CHUNK_SIZE(Nr, IE_OP%GRID_LAT, IE_OP%GR_TABLE%TABLE)
        
        IE_OP%L=((Nr*Nt+1)*(Nr*Nt))/2
        IE_OP%Ns=Nr*Nt
        IF (ALLOCATED(IE_OP%G_lin)) DEALLOCATE(IE_OP%G_lin)
        IF (ALLOCATED(IE_OP%G_sq))  DEALLOCATE(IE_OP%G_sq)
        
        IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
            ALLOCATE(IE_OP%G_lin(IE_OP%L,  &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), 3))

            IE_OP%G_lin=C_ZERO
            ALLOCATE(IE_OP%G_sq(IE_OP%Ns, IE_OP%Ns, &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), 3))
            IE_OP%G_sq=C_ZERO
        ENDIF

        IE_OP%FFT_calc=CREATE_DISTRIBUTED_FFT_CALCULATOR(Nr*Nt*3, len_fft, IE_OP%mpi)
#endif
    ENDSUBROUTINE

!#define dump_scalar
    !#define no_singl
    !#define use_funcs
    SUBROUTINE CALCULATE_A2A(freq, IE_OP, siga)
        REAL(DP), INTENT(IN) :: freq
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        REAL(DP), INTENT(IN), OPTIONAL :: siga(:,:,:)

        INTEGER:: Ir_s, Ir_r
        INTEGER::N_sc_loc(2)
        COMPLEX(DP):: G_A1(4), G_A2(9), G_A(5), G_ARR_1(0:1), G_ARR_2(0:3)
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GPP=>SINGULARITY_GPP_COEFFS
        REAL(DP) :: s

        ASSOCIATE(bkg=>IE_OP%bkg, Anomaly=>IE_OP%Anomaly, Nterms=>IE_OP%Nterms, mpi=>IE_OP%mpi)
            IF (PRESENT(siga)) THEN
                CALL SET_OPTIMAL_CONDUCTIVITY(siga, Anomaly,  mpi, BKG)
            ENDIF

            CALL SET_FREQUENCY(freq, bkg)
            CALL VALIDATE_FOR_INTEGRATION(Anomaly, bkg)
            IF (PRESENT(siga)) THEN
                CALL SET_ANOMALOUS_CONDUCTIVITY(siga, IE_OP)
            ELSEIF (ALLOCATED(IE_OP%siga)) THEN
                DEALLOCATE(IE_OP%siga)
            ENDIF

            IE_OP%rad_op = CREATE_RADIAL_DOMAIN(Anomaly, bkg, mpi,  Nterms)
            N_sc_loc=GET_SUB_ARRAY_INDEXES(Nterms, mpi)

            G_A=C_ZERO
            G_A1=C_ZERO
            G_A2=C_ZERO

            CALL LOGGER("SERIES CALCULATION STARTED")
            DO Ir_s=1, Anomaly%Nr
                IE_OP%sigb(Ir_s)=IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer%c_sigma
                IE_OP%sq_sigb(Ir_s)=SQRT(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer%sigma)
                IE_OP%sq_v_r(Ir_s)=SQRT(GET_LAYER_VR(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer))
                DO Ir_r=1, Ir_s
                    IF (Ir_s == Ir_r) THEN 
                        IE_OP%SC_COEFFS=DOUBLE_RADIAL_INTEGRATE_MATCH(bkg, IE_OP%rad_op%Layers(Ir_r),&
                            N_sc_loc, IE_OP%Nterms, G_A1, G_ARR_1, G_A2, G_ARR_2)
                        s=IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer%s
                        CALL FINALIZE_SERIES(N_sc_loc, IE_OP)
#ifdef dump_series
                        CALL DUMP_SERIES(IE_OP)
#endif

                        CALL LOGGER("SERIES ARE DONE")
                        CALL TRANSFORM_SERIES_MATCH(IE_OP, Ir_s, Ir_r, s,  G_A1, G_A2, G_ARR_1, G_ARR_2)
                    ELSE
                        G_A=C_ZERO
                        s=-R_ONE
                    ENDIF

#ifdef dump_scalar

                    IF (IE_OP%mpi%me==0) THEN 
                        CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LT,"GT.dat")
                        CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LR,"GLR.dat")
                        CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LP,"GP.dat")
                        CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_RR,"GRR.dat")
                    ENDIF
                    CALL FINALIZE_GEMMIE()

                    STOP
#endif

                ENDDO
            ENDDO

            CALL LOGGER("SCALARS ARE OBTAINED")
#define test_fft
#define int
#ifdef int
            CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE_MPI(IE_OP%anomaly%Nr,&
                IE_OP%GRID_LAT,&
                IE_OP%INT_GRID_LAT,&
                IE_OP%GR_TABLE%TABLE,&
                IE_OP%GR_TABLE%TF,IE_OP%mpi, &
                IE_OP%G_lin, IE_OP%G_sq&
                )
            CALL LOGGER("INTEGRATION IS DONE")
#endif
#ifdef test_fft
 !           CALL TEST_FFT_A2A(IE_OP)
            CALL DUMP_BEFORE_AFTER_FFT(IE_OP)
#endif
!            CALL CALC_FFT_A2A(IE_OP)

!            CALL LOGGER("FFT IS DONE")
            CALL BARRIER(IE_OP)
#define gather_g
#ifdef gather_g
            CALL GATHER_TENSOR(IE_OP)

#endif
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_A2A(siga, IE_OP )
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        REAL(DP), INTENT(IN) :: siga(:,:,:)

        IF (ALLOCATED(IE_OP%siga))   DEALLOCATE(IE_OP%siga)
        ALLOCATE(IE_OP%siga(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Ntheta, &
            IE_OP%Anomaly%Nphi_loc(1): IE_OP%Anomaly%Nphi_loc(2)))

        IE_OP%siga=siga-C_IONE*IE_OP%bkg%w*EPS0
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SERIES(N_sc_loc, IE_OP)
        INTEGER, INTENT(IN) :: N_sc_loc(2)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        INTEGER :: I
        FORALL (I=N_sc_loc(1) : N_sc_loc(2) )
            IE_OP%SC_COEFFS(I,IE_LP) = IE_OP%SC_COEFFS(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
            IE_OP%SC_COEFFS(I,IE_LT) = IE_OP%SC_COEFFS(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
            IE_OP%SC_COEFFS(I,IE_LR) = IE_OP%SC_COEFFS(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
            IE_OP%SC_COEFFS(I,IE_RR) = IE_OP%SC_COEFFS(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
        ENDFORALL

        DO I=LBOUND(IE_OP%SC_COEFFS,2), UBOUND(IE_OP%SC_COEFFS,2)
            CALL GATHER_ARRAY(IE_OP%SC_COEFFS(:,I), IE_OP%mpi)
        ENDDO

    ENDSUBROUTINE

#ifdef dump_series
    SUBROUTINE DUMP_SERIES(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(IN) :: IE_OP
        IF (IE_OP%mpi%me==0) THEN 
            
            CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_LT), "S_LT.dat")

            CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_LP), "S_LP.dat")
            CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_LR), "S_LR.dat")
            CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_RR), "S_RR.dat")
        ENDIF
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE
#endif

    SUBROUTINE TRANSFORM_SERIES_MATCH(IE_OP, Ir1, Ir2, s, G_A1, G_A2, G_ARR_1, G_ARR_2)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        INTEGER, INTENT(IN) :: Ir1, Ir2
        REAL(DP), INTENT(IN) :: s 
        COMPLEX(DP), INTENT(IN) :: G_A1(4), G_A2(9),  G_ARR_1(0:1), G_ARR_2(0:3)
        COMPLEX(DP) ::  G_A(IE_LP:IE_RR), B1(0:3), B2(4), B3(3)
        INTEGER :: L1, L2
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GPP=>SINGULARITY_GPP_COEFFS

        G_A(1:4)=G_A1+G_A2(1:4)

        B1=G_ARR_2
        B1(0:1)=B1(0:1)+G_ARR_1
        B1=B1/PI4

        G_A=G_A/PI4

        B2=G_ARR_2/PI4


        B3=G_A2(5:7)
        B3(1)=B3(1)+G_A1(IE_LR)

        IE_OP%GR_TABLE%TF(IE_LR)%CORR_MULT2(1:3)=B3/PI4
        IE_OP%GR_TABLE%TF(IE_LR)%s=s

        IE_OP%GR_TABLE%TF(IE_RR)%CORR_MULT2(1:3)=B1(1:3)
        IE_OP%GR_TABLE%TF(IE_RR)%s=s
        G_A(IE_RR)=B1(0)




        L1=Ir1+(Ir2*(Ir2-1))/2
        L2=Ir1+IE_OP%anomaly%Nr*(Ir2-1)

        CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LT),&
            IE_OP%GR_TABLE, IE_LT, L1, IE_LT_LAT_F, IE_OP%mpi )

        CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LP),&
            IE_OP%GR_TABLE, IE_LP, L1,  IE_LP_LAT_F, IE_OP%mpi,&
            G_A(IE_LP), COEFFS_GPP)

        CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LR),&
            IE_OP%GR_TABLE, IE_LR, L2, IE_LR_LAT_F, IE_OP%mpi,&
            G_A(IE_LR), COEFFS_GPP)

        CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_RR),&
            IE_OP%GR_TABLE, IE_RR, L1,  IE_RR_F, IE_OP%mpi,&
            G_A(IE_RR))
    ENDSUBROUTINE


    SUBROUTINE IE_OP_BARRIER(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(IN) :: IE_OP
        CALL BARRIER(IE_OP%mpi)
    ENDSUBROUTINE

    FUNCTION GET_LAYER_VR(Layer) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(IN) :: Layer
        REAL(DP) :: RES
        RES=(Layer%r2**3*Layer%s*(Layer%s**2-3.0_DP*Layer%s+3.0_DP))/3e0_DP
    ENDFUNCTION

    SUBROUTINE CALC_FFT_A2A(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        INTEGER :: N2
        IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_lin(:,:,P_E_TT)) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_lin(:,:,P_E_PP)) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_lin(:,:,P_E_RR))

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                IE_OP%FFT_calc, FFT_FWD, SET_ASYM, IE_op%G_sq(:,:,:,P_E_TP)) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_sq(:,:,:,P_E_TR))

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                IE_OP%FFT_calc, FFT_FWD, SET_ASYM, IE_op%G_sq(:,:,:,P_E_PR))
        ELSE
            N2=IE_OP%Ns**2
            CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%L, &
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( IE_OP%L,&
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( IE_OP%L,&
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM)

            CALL CALC_FFT_FOR_LARGE_ARRAY(N2, &
                IE_OP%FFT_calc, FFT_FWD, SET_ASYM) 

            CALL CALC_FFT_FOR_LARGE_ARRAY(N2, &
                IE_OP%FFT_calc, FFT_FWD, SET_SYMM)

            CALL CALC_FFT_FOR_LARGE_ARRAY(N2, &
                IE_OP%FFT_calc, FFT_FWD, SET_ASYM) 
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE TEST_FFT_A2A(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
            IE_op%G_lin(:,:,P_E_TT)=C_ONE

            IE_op%G_lin(:,:,P_E_PP)=C_ONE

            IE_op%G_lin(:,:,P_E_RR)=C_ONE
            
            IE_op%G_sq=C_ONE
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE GATHER_TENSOR(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        COMPLEX(DP) :: G1(IE_OP%L,  IE_OP%GRID_LAT%Nphi, 3)
        COMPLEX(DP) :: G2(IE_OP%Ns, IE_OP%Ns,  IE_OP%GRID_LAT%Nphi, 3)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi, Itt

        IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
            G1(:,IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), : )=IE_OP%G_lin
            G2(:,:,IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2),: )=IE_OP%G_sq
        ENDIF
        CALL GATHER_ARRAY(G1(:,:,1), IE_OP%mpi)
        CALL GATHER_ARRAY(G1(:,:,2), IE_OP%mpi)
        CALL GATHER_ARRAY(G1(:,:,3), IE_OP%mpi)

        CALL GATHER_ARRAY(G2(:,:,:,1), IE_OP%mpi)
        CALL GATHER_ARRAY(G2(:,:,:,2), IE_OP%mpi)
        CALL GATHER_ARRAY(G2(:,:,:,3), IE_OP%mpi)

        IF (ALLOCATED(IE_OP%G)) DEALLOCATE(IE_OP%G)
        ALLOCATE(IE_OP%G(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Nr,&
            IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta, 6, IE_OP%GRID_LAT%Nphi))

        DO Iphi=1, IE_OP%GRID_LAT%Nphi
            DO It1=1, IE_OP%GRID_LAT%Ntheta
                DO It2=1, It1
                    Itt=It2+(It1*(It1-1))/2
                    DO Ir1=1, 1!IE_OP%Anomaly%Nr
                        DO Ir2=1, 1!IE_OP%Anomaly%Nr
                            IE_OP%G(Ir2, Ir1, It1, It2, E_TT, Iphi) = G1(Itt, Iphi, P_E_TT)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_PP, Iphi) = G1(Itt, Iphi, P_E_PP)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_RR, Iphi) = G1(Itt, Iphi, P_E_RR)

                            IE_OP%G(Ir2, Ir1, It1, It2, E_TP, Iphi) = G2(It1, It2, Iphi, P_E_TP)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_TR, Iphi) = G2(It1, It2, Iphi, P_E_TR)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_PR, Iphi) = G2(It1, It2, Iphi, P_E_PR)
                        ENDDO
                    ENDDO

                ENDDO
                DO It2=It1+1, IE_OP%GRID_LAT%Ntheta
                    Itt=It1+(It2*(It2-1))/2
                    DO Ir1=1, 1!IE_OP%Anomaly%Nr
                        DO Ir2=1, 1!IE_OP%Anomaly%Nr
                            IE_OP%G(Ir2, Ir1, It1, It2, E_TT, Iphi) = G1(Itt, Iphi, P_E_TT)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_PP, Iphi) = G1(Itt, Iphi, P_E_PP)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_RR, Iphi) = G1(Itt, Iphi, P_E_RR)

                            IE_OP%G(Ir2, Ir1, It1, It2, E_TP, Iphi) = G2(It1, It2, Iphi, P_E_TP)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_TR, Iphi) = G2(It1, It2, Iphi, P_E_TR)
                            IE_OP%G(Ir2, Ir1, It1, It2, E_PR, Iphi) = G2(It1, It2, Iphi, P_E_PR)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    FUNCTION AT_THIS_PROC(I, bnd) RESULT(RES)
        INTEGER, INTENT(IN):: I
        INTEGER, INTENT(IN) :: bnd(2)
        LOGICAL :: RES
        RES= I>=bnd(1) .AND. I<=bnd(2)
    ENDFUNCTION

    SUBROUTINE PRINT_IE_FOR_CMP(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(IN) :: IE_OP
        REAL(DP) :: v_mult
        INTEGER :: Itheta1, Itheta2
        IF (AT_THIS_PROC(1, IE_OP%GRID_LAT%Nphi_loc)) THEN
            
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta1=IE_OP%GRID_LAT%Ntheta/2
            ELSE
                Itheta1=1
            ENDIF
            v_mult=IE_OP%sq_v_r(1)**2*IE_OP%sq_v_lat(Itheta1)**2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%s

            Itheta2=Itheta1+(Itheta1*(Itheta1-1))/2

            PRINT*, "=======================MATCH======================="
            PRINT*, "G_TT:",   IE_OP%G_lin(Itheta2,1 ,P_E_TT)/v_mult
            PRINT*, "G_PP:",   IE_OP%G_lin(Itheta2, 1 ,P_E_PP)/v_mult
            PRINT*, "G_RR:",   IE_OP%G_lin(Itheta2, 1 ,P_E_RR)/v_mult
            PRINT*, "G_TP:",   IE_OP%G_sq(Itheta1, Itheta1,  1 ,P_E_TP)/v_mult
            PRINT*, "G_TR:",   IE_OP%G_sq(Itheta1, Itheta1,  1 ,P_E_TR)/v_mult
            PRINT*, "G_PR:",   IE_OP%G_sq(Itheta1, Itheta1,  1 ,P_E_PR)/v_mult
            PRINT*, "=====================   ========================="
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta2=Itheta1+(Itheta1*(Itheta1+1))/2
            PRINT*, "======================= NEXT THETA======================="
            PRINT*, "G_TT:",   IE_OP%G_lin(Itheta2,1 ,P_E_TT)/v_mult
            PRINT*, "G_PP:",   IE_OP%G_lin(Itheta2, 1 ,P_E_PP)/v_mult
            PRINT*, "G_RR:",   IE_OP%G_lin(Itheta2, 1 ,P_E_RR)/v_mult
            PRINT*, "G_TP:",   IE_OP%G_sq(Itheta1, Itheta1+1,  1 ,P_E_TP)/v_mult
            PRINT*, "G_TR:",   IE_OP%G_sq(Itheta1, Itheta1+1,  1 ,P_E_TR)/v_mult
            PRINT*, "G_PR:",   IE_OP%G_sq(Itheta1, Itheta1+1,  1 ,P_E_PR)/v_mult
            PRINT*, "=====================   ========================="
        ENDIF
        ENDIF
        CALL SLEEP(1)        
        CALL BARRIER(IE_OP)
        IF (AT_THIS_PROC(2, IE_OP%GRID_LAT%Nphi_loc)) THEN
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta1=IE_OP%GRID_LAT%Ntheta/2
            ELSE
                Itheta1=1
            ENDIF
            v_mult=IE_OP%sq_v_r(1)**2*IE_OP%sq_v_lat(Itheta1)**2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%s
            Itheta2=Itheta1+(Itheta1*(Itheta1-1))/2
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta2=Itheta1+(Itheta1*(Itheta1+1))/2
            PRINT*, "======================= NEXT DIAG======================="
                PRINT*, "G_TT:",   IE_OP%G_lin(Itheta2,2 ,P_E_TT)/v_mult
                PRINT*, "G_PP:",   IE_OP%G_lin(Itheta2, 2 ,P_E_PP)/v_mult
                PRINT*, "G_RR:",   IE_OP%G_lin(Itheta2, 2 ,P_E_RR)/v_mult
                PRINT*, "G_TP:",   IE_OP%G_sq(Itheta1, Itheta1+1,  2 ,P_E_TP)/v_mult
                PRINT*, "G_TR:",   IE_OP%G_sq(Itheta1, Itheta1+1,  2 ,P_E_TR)/v_mult
                PRINT*, "G_PR:",   IE_OP%G_sq(Itheta1, Itheta1+1,  2 ,P_E_PR)/v_mult
            PRINT*, "=====================   ========================="
            ENDIF
        ENDIF
    ENDSUBROUTINE
    SUBROUTINE DUMP_TENSOR_COMPONENT(IE_OP, I_cmp, fname)
        TYPE (OPERATOR_A2A), INTENT(IN) :: IE_OP
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        IF (IE_OP%mpi%me == 0) THEN 
            CALL DUMP_ARRAY_COMPLEX([IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta,&
                & IE_OP%GRID_LAT%Nphi], IE_OP%G(1, 1, :,:, I_cmp, :), fname)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE DUMP_BEFORE_AFTER_FFT(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP

        CALL PRINT_IE_FOR_CMP2(IE_OP, 1)
        CALL SLEEP(1)
        CALL BARRIER(IE_OP)
        CALL PRINT_IE_FOR_CMP2(IE_OP, 20)
        CALL SLEEP(1)
        CALL BARRIER(IE_OP)
        CALL PRINT_IE_FOR_CMP2(IE_OP, IE_OP%GRID_LAT%Nphi)
        CALL SLEEP(1)
        CALL BARRIER(IE_OP)
        CALL PRINT_IE_FOR_CMP2(IE_OP, IE_OP%GRID_LAT%Nphi-1)

        CALL SLEEP(1)
        CALL BARRIER(IE_OP)
        CALL GATHER_TENSOR(IE_OP)

        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_TT, "G_THETA_THETA_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_PP, "G_PHI_PHI_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_RR, "G_R_R_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_TP, "G_THETA_PHI_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_TR, "G_THETA_R_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_PR, "G_PHI_R_NO_FFT.bin")
                                          
        CALL CALC_FFT_A2A(IE_OP)

        CALL PRINT_IE_FOR_CMP2(IE_OP, 1)
        CALL PRINT_IE_FOR_CMP2(IE_OP, 20)
        CALL PRINT_IE_FOR_CMP2(IE_OP, IE_OP%GRID_LAT%Nphi)

        CALL LOGGER("FFT IS DONE")
        CALL GATHER_TENSOR(IE_OP)

        
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_TT, "G_THETA_THETA_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_PP, "G_PHI_PHI_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_RR, "G_R_R_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_TP, "G_THETA_PHI_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_TR, "G_THETA_R_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(IE_OP, E_PR, "G_PHI_R_FFT.bin")
        
        CALL LOGGER("DUMP FFT BEFORE AFTER IS DONE")
        CALL FINALIZE_GEMMIE()
        STOP 
    ENDSUBROUTINE
    SUBROUTINE PRINT_IE_FOR_CMP2(IE_OP, Iphi)
        TYPE (OPERATOR_A2A), INTENT(IN) :: IE_OP
        INTEGER, INTENT(IN) :: Iphi
        REAL(DP) :: v_mult
        INTEGER :: Itheta1, Itheta2
        IF (AT_THIS_PROC(Iphi, IE_OP%GRID_LAT%Nphi_loc)) THEN
            
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta1=IE_OP%GRID_LAT%Ntheta/2
            ELSE
                Itheta1=1
            ENDIF
            v_mult=1
            Itheta2=Itheta1+(Itheta1*(Itheta1-1))/2

            PRINT*, "=======================AT Iphi=", Iphi
            PRINT*, "G_TT:",   IE_OP%G_lin(Itheta2, Iphi ,P_E_TT)
            PRINT*, "G_PP:",   IE_OP%G_lin(Itheta2, Iphi ,P_E_PP)
            PRINT*, "G_RR:",   IE_OP%G_lin(Itheta2, Iphi ,P_E_RR)
            PRINT*, "G_TP:",   IE_OP%G_sq(Itheta1, Itheta1,  Iphi ,P_E_TP)
            PRINT*, "G_TR:",   IE_OP%G_sq(Itheta1, Itheta1,  Iphi ,P_E_TR)
            PRINT*, "G_PR:",   IE_OP%G_sq(Itheta1, Itheta1,  Iphi ,P_E_PR)
            PRINT*, "=====================   ========================="
#ifdef ttt
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta2=Itheta1+(Itheta1*(Itheta1+1))/2
                PRINT*, "======================= NEXT THETA======================="
                PRINT*, "G_TT:",   IE_OP%G_lin(Itheta2,1 ,P_E_TT)/v_mult
                PRINT*, "G_PP:",   IE_OP%G_lin(Itheta2, 1 ,P_E_PP)/v_mult
                PRINT*, "G_RR:",   IE_OP%G_lin(Itheta2, 1 ,P_E_RR)/v_mult
                PRINT*, "G_TP:",   IE_OP%G_sq(Itheta1, Itheta1+1,  1 ,P_E_TP)/v_mult
                PRINT*, "G_TR:",   IE_OP%G_sq(Itheta1, Itheta1+1,  1 ,P_E_TR)/v_mult
                PRINT*, "G_PR:",   IE_OP%G_sq(Itheta1, Itheta1+1,  1 ,P_E_PR)/v_mult
                PRINT*, "=====================   ========================="
            ENDIF
#endif
        ENDIF
    ENDSUBROUTINE
END MODULE  OPERATORS_MODULE

MODULE  OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    USE RADIAL_DATA_TYPES_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE ANALYTICAL_INTEGRATION_MODULE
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
    IMPLICIT NONE
    TYPE OPERATOR_A2A
        INTEGER:: Nterms !Number of terms in series
        TYPE(ANOMALY_SHAPE_TYPE)::anomaly
        TYPE(GRID_TRIGONOMETRY) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), ALLOCATABLE :: INT_GRID_LAT(:)
        TYPE (GREEN_SCALARS_TABLE_TYPE) ::GR_TABLE
        INTEGER :: L, Ns 
        COMPLEX(DP),ALLOCATABLE :: SC_COEFFS(:,:) !SC_COEFFS(Nterms,4)
        COMPLEX(DP), ALLOCATABLE ::G_lin(:,:,:)  !G_lin(L, Nphi, 3)
        COMPLEX(DP), ALLOCATABLE ::G_sq(:,:,:,:) !G_sq(Ns,Ns, Nphi,3)
        TYPE(MPI_STATE_TYPE)::mpi
        
        TYPE( DISTRIBUTED_FFT_CALCULATOR_TYPE) :: FFT_calc

        COMPLEX(DP), ALLOCATABLE :: G(:,:,:,:,:,:)
    ENDTYPE

    INTERFACE BARRIER
        MODULE PROCEDURE IE_OP_BARRIER
    ENDINTERFACE

    INTEGER, PARAMETER ::    IE_LT_LAT_F(*)=[1, 2, 3]!, 4]
    INTEGER, PARAMETER ::    IE_LP_LAT_F(*)=[1, 2, 3]!, 4]
    INTEGER, PARAMETER ::    IE_LR_LAT_F(*)=[5, 6]
    INTEGER, PARAMETER ::    IE_RR_F(*)=[7]
CONTAINS
!#define dump_series
    SUBROUTINE PREPARE_OPERATOR_A2A(anomaly,Ng_s,Ng_r, Nterms, comm, IE_OP)
        TYPE(ANOMALY_SHAPE_TYPE), INTENT(IN)::anomaly
        INTEGER, INTENT(IN) :: Ng_s(:), Ng_r(:)
        INTEGER, INTENT(IN) :: Nterms
        INTEGER (MPI_CTL_KIND), INTENT(IN) :: comm
        TYPE (OPERATOR_A2A), INTENT(OUT) :: IE_OP
        REAL(DP)::s
        INTEGER::Nt, Nr, Nphi
        INTEGER :: I
        INTEGER :: N_q, Ng_r_max, Ng_s_max, NN

        CALL INIT_MPI_STATE(IE_OP%mpi, comm)

        Nt=SIZE(anomaly%thetas)-1
        Nr=SIZE(anomaly%r)-1
        N_q=SIZE(Ng_s)  
        IF (Anomaly%GLOBE) THEN
            Nphi=Anomaly%Nphi/2
        ELSE
            Nphi=Anomaly%Nphi
        ENDIF

        IE_OP%Anomaly=anomaly
        s=MINVAL(R_ONE-anomaly%r(0:Nr-1)/anomaly%r(1:Nr))
        IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(anomaly%dphi,anomaly%thetas,Nphi)

        IE_OP%GRID_LAT%Ntheta_loc=GET_SUB_ARRAY_INDEXES(IE_OP%GRID_LAT%Ntheta,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)

        IE_OP%GRID_LAT%Nphi_loc=GET_SUB_ARRAY_INDEXES(IE_OP%GRID_LAT%Nphi,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)

        NN = (IE_OP%GRID_LAT%Ntheta*(IE_OP%GRID_LAT%Ntheta+1))/2
        IE_OP%GRID_LAT%Ntheta2=NN
        IE_OP%GRID_LAT%Ntheta2_loc=GET_SUB_ARRAY_INDEXES(NN,&
            IE_OP%mpi%me, IE_op%mpi%comm_size)

        ALLOCATE(IE_OP%INT_GRID_LAT(N_q))

        Ng_s_max=MAXVAL(Ng_s)
        Ng_r_max=MAXVAL(Ng_r)
        DO I=1, N_q
            IE_OP%INT_GRID_LAT(I)%WN_phi=PREPARE_PHI_WEIGHTS_NODES&
                &(anomaly%dphi,0,Nphi-1,Ng_s(I),Ng_r(I))
            IE_OP%INT_GRID_LAT(I)%WN_theta=PREPARE_THETA_WEIGHTS_NODES&
                &(anomaly%thetas,0, Nphi-1,0,Nt-1,Ng_s(I),Ng_s(I))
        ENDDO

        IE_OP%Nterms=Nterms
#ifndef dump_series
        IE_OP%GR_TABLE=PREPARE_GREENS_SCALARS_TABLE(IE_OP%GRID_LAT,s,IE_OP%Nterms,&
            & IE_OP%mpi, 4, Ng_s_max, Ng_r_max )
        IE_OP%L=((Nr*Nt+1)*(Nr*Nt))/2
        IE_OP%Ns=Nr*Nt
        ALLOCATE(IE_OP%G_lin(IE_OP%L,  &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), 3))
        ALLOCATE(IE_OP%G_sq(IE_OP%Ns, IE_OP%Ns, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), 3))
#endif
        IE_OP%FFT_calc=CREATE_DISTRIBUTED_FFT_CALCULATOR(Nr*Nt*3, 2,  Nphi, IE_OP%mpi)
    ENDSUBROUTINE

!#define dump_scalar
!#define no_singl
!#define use_funcs
    SUBROUTINE CALCULATE_A2A(anomaly,bkg,IE_OP)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
        TYPE(RADIAL_ANOMALY_TYPE), INTENT(IN) ::Anomaly
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP

        COMPLEX(DP) :: G1(3, (IE_OP%GRID_LAT%Ntheta*&
            &(IE_OP%GRID_LAT%Ntheta+1))/2,&
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2))
        COMPLEX(DP) :: G2(3, IE_OP%GRID_LAT%Ntheta,&
            IE_OP%GRID_LAT%Ntheta,&
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2))

        
        INTEGER::I, Ir1, Ir2
        INTEGER::Ngs, Ngr, N_sc_loc(2)
        COMPLEX(DP):: G_A1(4), G_A2(9), G_A(4), G_AZZ_1(0:1), G_AZZ_2(0:3)
 !       REAL(DP)::r0
 !       COMPLEX(DP)::sigma0
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GPP=>SINGULARITY_GPP_COEFFS
        REAL(DP) :: s
        Ngs=IE_OP%INT_GRID_LAT(1)%WN_phi%Ng_s
        Ngr=IE_OP%INT_GRID_LAT(1)%WN_phi%Ng_r
        N_sc_loc=GET_SUB_ARRAY_INDEXES(IE_OP%Nterms, IE_OP%mpi%me, IE_OP%mpi%comm_size)
!        r0=bkg%Layers(bkg%Nl-1)%r2
!        sigma0=bkg%Layers(bkg%Nl-1)%c_sigma
        G_A=C_ZERO
        G_A1=C_ZERO
        G_A2=C_ZERO
!#define fft_only
#ifndef fft_only
        DO Ir1=1,IE_OP%Anomaly%Nr
            DO Ir2=1,IE_OP%Anomaly%Nr
                CALL LOGGER("SERIES CALCULATION STARTED")
                IF (Ir1==Ir2) THEN 
                    IE_OP%SC_COEFFS=&
                    INTEGRATE_MATCH_SINGULAR_PART_ALL(Anomaly%Layers(Ir1), N_sc_loc, IE_OP%Nterms,G_A1, G_AZZ_1) &
                        + &
                        INTEGRATE_MATCH_SMOOTH_PART2(bkg,Anomaly%Layers(Ir1), N_sc_loc, IE_OP%Nterms,G_A2, G_AZZ_2)
                    G_A=G_A1+G_A2(1:4)
                    G_AZZ_2(0:1)=G_AZZ_2(0:1)+G_AZZ_1
                    G_A=G_A/PI4
                    G_AZZ_2=G_AZZ_2/PI4
                    s=Anomaly%Layers(Ir1)%Spherical_Layer%s
#ifdef dump_series
                    PRINT*,"% G_pp=complex",  G_A(IE_LP)
                    PRINT*,"% G_lr=complex", G_A(IE_LR)
                    PRINT*,"% G_rr=complex", G_A(IE_RR)
                    PRINT*,"% G_rr=complex", G_AZZ_2, SUM(G_AZZ_2)
                    PRINT*, G_A2
#endif
                ELSE
                    G_A=C_ZERO
                    s=-R_ONE
                ENDIF

                FORALL (I=N_sc_loc(1) : N_sc_loc(2) )
                    IE_OP%SC_COEFFS(I,IE_LP) = IE_OP%SC_COEFFS(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                    IE_OP%SC_COEFFS(I,IE_LT) = IE_OP%SC_COEFFS(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                    IE_OP%SC_COEFFS(I,IE_LR) = IE_OP%SC_COEFFS(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
                    IE_OP%SC_COEFFS(I,IE_RR) = IE_OP%SC_COEFFS(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
                ENDFORALL

                DO I=LBOUND(IE_OP%SC_COEFFS,2), UBOUND(IE_OP%SC_COEFFS,2)
                    CALL GATHER_ARRAY(IE_OP%SC_COEFFS(:,I), IE_OP%mpi)
                ENDDO

                CALL LOGGER("SERIES ARE DONE")
                CALL LOGGER("START TRANSFORMATION")
#ifdef dump_series
                PRINT*,"% G_lr=complex",  IE_OP%SC_COEFFS(IE_OP%Nterms, IE_LR)&
                    *IE_OP%Nterms

                CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_LR), "S_LR.dat")
                CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_RR), "S_RR.dat")
                PRINT*, G_A2(5)/PI4
                PRINT*, s
                STOP "DUMP SERIES"
#endif
                G_A2(5)=G_A2(5)+G_A1(IE_LR)
                IE_OP%GR_TABLE%TF(IE_LR)%CORR_MULT2(1:3)=G_A2(5:7)/PI4
                IE_OP%GR_TABLE%TF(IE_LR)%s=s
                
                IE_OP%GR_TABLE%TF(IE_RR)%CORR_MULT2(1:3)=G_AZZ_2(1:3)
                IE_OP%GR_TABLE%TF(IE_RR)%s=s
                G_A(IE_RR)=G_AZZ_2(0)
                
                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LT),&
                    IE_OP%GR_TABLE, IE_LT, IE_LT_LAT_F, IE_OP%mpi )

                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LP),&
                    IE_OP%GR_TABLE, IE_LP, IE_LP_LAT_F, IE_OP%mpi,&
                    G_A(IE_LP), COEFFS_GPP)

                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LR),&
                    IE_OP%GR_TABLE, IE_LR, IE_LR_LAT_F, IE_OP%mpi,&
                    G_A(IE_LR), COEFFS_GPP)

                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_RR),&
                    IE_OP%GR_TABLE, IE_RR, IE_RR_F, IE_OP%mpi,&
                    G_A(IE_RR))

                CALL LOGGER("SCALARS ARE OBTAINED")
#ifdef dump_scalar
!            PRINT*, "% G_PP=", G_A(IE_LP)
!            PRINT*, "% G_LR=", G_A(IE_LR)
!            PRINT*, "% G_RR=", G_A(IE_RR)

            IF (IE_OP%mpi%me==0) THEN 
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LT,"GT.dat")
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LR,"GLR.dat")
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LP,"GP.dat")
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_RR,"GRR.dat")
            ENDIF
                CALL FINALIZE_GEMMIE()

                STOP
                !"DUMP SCALAR"
#endif

#ifdef validate_spline
                CALL VALIDATE_SPLINE(IE_OP%GR_TABLE,IE_LP,"GP_VAL.dat")
                PRINT*, "????"
                STOP
#endif

                CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE_MPI(&
                    IE_OP%GRID_LAT,&
                    IE_OP%INT_GRID_LAT,&
                    IE_OP%GR_TABLE%TABLE,&
                    IE_OP%GR_TABLE%TF,IE_OP%mpi, &
                    IE_OP%G_lin, IE_OP%G_sq&
                    )
                CALL LOGGER("INTEGRATION IS DONE")
            ENDDO
        ENDDO
#else
                    IE_OP%G_lin=C_ONE
                    IE_OP%G_sq=C_TWO
#endif
        CALL CALC_FFT_A2A(IE_OP)

        CALL LOGGER("FFT IS DONE")
#define gather_g
#ifdef gather_g
        CALL GATHER_TENSOR(IE_OP)

#endif
    ENDSUBROUTINE

    SUBROUTINE IE_OP_BARRIER(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(IN) :: IE_OP
        CALL BARRIER(IE_OP%mpi)
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_A2A(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
    
        CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%L, &
            IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_lin(:,:,P_E_TT)) 

        CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%L, &
            IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_lin(:,:,P_E_PP)) 

        CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%L, &
            IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_lin(:,:,P_E_PP))

        CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%Ns**2, &
            IE_OP%FFT_calc, FFT_FWD, SET_ASYM, IE_op%G_sq(:,:,:,P_E_TP)) 

        CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%Ns**2, &
            IE_OP%FFT_calc, FFT_FWD, SET_SYMM, IE_op%G_sq(:,:,:,P_E_TR))

        CALL CALC_FFT_FOR_LARGE_ARRAY(IE_OP%Ns**2, &
            IE_OP%FFT_calc, FFT_FWD, SET_ASYM, IE_op%G_sq(:,:,:,P_E_PR)) 
    ENDSUBROUTINE


    SUBROUTINE GATHER_TENSOR(IE_OP)
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        COMPLEX(DP) :: G1(IE_OP%L,  IE_OP%GRID_LAT%Nphi, 3)
        COMPLEX(DP) :: G2(IE_OP%Ns, IE_OP%Ns,  IE_OP%GRID_LAT%Nphi, 3)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi, Itt
        
        G1(:,IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), : )=IE_OP%G_lin
        G2(:,:,IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2),: )=IE_OP%G_sq
        CALL GATHER_ARRAY(G1, IE_OP%mpi)
        CALL GATHER_ARRAY(G2, IE_OP%mpi)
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
END MODULE  OPERATORS_MODULE

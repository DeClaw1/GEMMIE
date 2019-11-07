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
        SINGULARITY_GPP_COEFFS2=>EXPAND_LOG_SIN2,&
        SINGULARITY_GRR_COEFFS=>EXPAND_GRR_ASYMP_COS,&
        ASSYMP_COS_EXPAND
    USE DOUBLE_LATERAL_INTEGRATION_MODULE

    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES

    IMPLICIT NONE
    TYPE OPERATOR_A2A
        INTEGER:: Nterms !Number of terms in series
        TYPE(ANOMALY_SHAPE_TYPE)::anomaly
        TYPE(GRID_TRIGONOMETRY) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), ALLOCATABLE :: INT_GRID_LAT(:)
        TYPE (GREEN_SCALARS_TABLE_TYPE) ::GR_TABLE
        COMPLEX(DP),ALLOCATABLE :: SC_COEFFS(:,:) !SC_COEFFS(Nterms,4)
        COMPLEX(DP), ALLOCATABLE ::G(:,:,:,:,:,:)
        TYPE(MPI_POSITION_TYPE)::mpi
    ENDTYPE
    INTEGER, PARAMETER ::    IE_LP=1
    INTEGER, PARAMETER ::    IE_LT=2
    INTEGER, PARAMETER ::    IE_LR=3
    INTEGER, PARAMETER ::    IE_RR=4

    INTEGER, PARAMETER ::    IE_LT_LAT_F(*)=[1, 2, 3]!, 4]
    INTEGER, PARAMETER ::    IE_LP_LAT_F(*)=[1, 2, 3]!, 4]
    INTEGER, PARAMETER ::    IE_LR_LAT_F(*)=[5, 6]
    INTEGER, PARAMETER ::    IE_RR_F(*)=[7]
CONTAINS
!#define dump_series
    SUBROUTINE PREPARE_OPERATOR_A2A(anomaly,Ng_s,Ng_r, Nterms,IE_OP)
        TYPE(ANOMALY_SHAPE_TYPE), INTENT(IN)::anomaly
        INTEGER, INTENT(IN) :: Ng_s(:), Ng_r(:)
        INTEGER, INTENT(IN) :: Nterms
        TYPE (OPERATOR_A2A), INTENT(OUT) :: IE_OP
        REAL(DP)::s
        INTEGER::Nt, Nr, Nphi
        INTEGER :: I
        INTEGER :: N_q, Ng_r_max, Ng_s_max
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
#ifndef MPI 
        IE_OP%GR_TABLE=PREPARE_GREENS_SCALARS_TABLE(IE_OP%GRID_LAT,s,IE_OP%Nterms,&
            & 0, -1,4,Ng_s_max, Ng_r_max )
#else
#endif
#endif
        ALLOCATE(IE_OP%G(Nr,Nr,Nt,Nt,6,Nphi))
        ALLOCATE(IE_OP%SC_COEFFS(IE_OP%Nterms,4))
        ! CREATE FFT PLANS ....
    ENDSUBROUTINE

#define dump_scalar
!#define no_singl
!#define use_funcs
    SUBROUTINE CALCULATE_A2A(anomaly,bkg,IE_OP)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
        TYPE(RADIAL_ANOMALY_TYPE), INTENT(IN) ::Anomaly
        TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        COMPLEX(DP) :: G(3, IE_OP%GRID_LAT%Ntheta,&
            IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Nphi)
        INTEGER::I,Ir1,Ir2,J
        INTEGER::Ngs,Ngr
        COMPLEX(DP)::G_A1(4), G_A2(8), G_A(4)
 !       REAL(DP)::r0
 !       COMPLEX(DP)::sigma0
        PROCEDURE(REAL_FUNC),POINTER :: FUNC_ZERO=>REAL_ZERO_CONST
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GPP=>SINGULARITY_GPP_COEFFS
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GPP_SIN=>SINGULARITY_GPP_COEFFS2
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GRR=>SINGULARITY_GRR_COEFFS
        PROCEDURE(REAL_FUNC),POINTER :: GPP_FUNC=>SINGULARITY_GPP
        PROCEDURE(REAL_FUNC),POINTER :: GPP_DERIV=>SINGULARITY_GPP_DERIV
        PROCEDURE(REAL_FUNC),POINTER :: GRR_FUNC=>SINGULARITY_GRR
        REAL(DP) :: s
        Ngs=IE_OP%INT_GRID_LAT(1)%WN_phi%Ng_s
        Ngr=IE_OP%INT_GRID_LAT(1)%WN_phi%Ng_r

!        r0=bkg%Layers(bkg%Nl-1)%r2
!        sigma0=bkg%Layers(bkg%Nl-1)%c_sigma
        G_A=C_ZERO
        G_A1=C_ZERO
        G_A2=C_ZERO
        DO Ir1=1,IE_OP%Anomaly%Nr
            DO Ir2=1,IE_OP%Anomaly%Nr
                CALL LOGGER("SERIES CALCULATION STARTED")
                IF (Ir1==Ir2) THEN 
                    IE_OP%SC_COEFFS=&
                    INTEGRATE_MATCH_SINGULAR_PART_ALL(Anomaly%Layers(Ir1),IE_OP%Nterms,G_A1) &
                        + &
                        INTEGRATE_MATCH_SMOOTH_PART2(bkg,Anomaly%Layers(Ir1),IE_OP%Nterms,G_A2)
                    G_A=G_A1+G_A2(1:4)
                    G_A=G_A/PI4
                    s=Anomaly%Layers(Ir1)%Spherical_Layer%s
#ifdef dump_series
                    PRINT*,"% G_pp=complex",  G_A(IE_LP)
                    PRINT*,"% G_lr=complex", G_A(IE_LR)
                    PRINT*,"% G_rr=complex", G_A(IE_RR)
#endif
                ELSE
                    G_A=C_ZERO
                    s=-R_ONE
                ENDIF
                FORALL (I=1:IE_OP%Nterms)
                    IE_OP%SC_COEFFS(I,IE_LP) = IE_OP%SC_COEFFS(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                    IE_OP%SC_COEFFS(I,IE_LT) = IE_OP%SC_COEFFS(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                    IE_OP%SC_COEFFS(I,IE_LR) = IE_OP%SC_COEFFS(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
                    IE_OP%SC_COEFFS(I,IE_RR) = IE_OP%SC_COEFFS(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
                ENDFORALL
                CALL LOGGER("SERIES ARE DONE")
                CALL LOGGER("START TRANSFORMATION")
#ifdef dump_series
                PRINT*,"% G_rp=complex", IE_OP%SC_COEFFS(IE_OP%Nterms,IE_LP)/(C_TWO*IE_OP%Nterms+C_ONE)*IE_OP%Nterms&
                    &*(IE_OP%Nterms+C_ONE)/G_A(IE_LP)-R_ONE
                
                PRINT*,"% G_lr=complex",  IE_OP%SC_COEFFS(IE_OP%Nterms,IE_LR)&
                    /(C_TWO*IE_OP%Nterms+C_ONE)*IE_OP%Nterms&
                            &*(IE_OP%Nterms+C_ONE)/G_A(IE_LR)-R_ONE

                PRINT*,"% G_rr=complex", IE_OP%SC_COEFFS(IE_OP%Nterms,IE_RR)/G_A(IE_RR)-R_ONE
                CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_LR), "S_LR.dat")
                CALL DUMP_ARRAY_CHARACTER(IE_OP%SC_COEFFS(:,IE_RR), "S_RR.dat")
                PRINT*, G_A2(5:)/PI4
                PRINT*, s
                STOP "DUMP SERIES"
#endif
                IE_OP%GR_TABLE%TF(IE_LR)%CORR_FUNC2=>SINGULARITY_GLR
                IE_OP%GR_TABLE%TF(IE_LR)%CORR_DERIV_FUNC2=>SINGULARITY_GLR_DERIV
!#define separate
#ifdef separate
                IE_OP%GR_TABLE%TF(IE_LR)%CORR_MULT2(1:2)=G_A2(5:6)/PI4
#else
                IE_OP%GR_TABLE%TF(IE_LR)%CORR_MULT2(1:2)=G_A2(7:8)
                IE_OP%GR_TABLE%TF(IE_LR)%CORR_MULT2(3)=G_A2(IE_LR)/PI4
                G_A(IE_LR)=G_A1(IE_LR)/PI4
#endif
                PRINT*, IE_OP%GR_TABLE%TF(IE_LR)%CORR_MULT2
                IE_OP%GR_TABLE%TF(IE_LR)%s=s
                
                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LT),&
                    IE_OP%GR_TABLE, IE_LT, IE_LT_LAT_F )
#ifdef dump_scalar
            PRINT*, "% G_PP=", G_A(IE_LP)
            PRINT*, "% G_LR=", G_A(IE_LR)
            PRINT*, "% G_RR=", G_A(IE_RR)
#endif



#ifdef use_funcs
                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LP),&
                    IE_OP%GR_TABLE, IE_LP, IE_LP_LAT_F,&
                    G_A(IE_LP), COEFFS_GPP, GPP_DERIV, GPP_FUNC)

                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LR),&
                    IE_OP%GR_TABLE, IE_LR, IE_LR_LAT_F,&
                    G_A(IE_LR), COEFFS_GPP, GPP_DERIV, GPP_FUNC)

                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_RR),&
                    IE_OP%GR_TABLE, IE_RR, IE_RR_F,&
                    G_A(IE_RR), COEFFS_GRR, FUNC_ZERO ,GRR_FUNC)
#else
                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LP),&
                    IE_OP%GR_TABLE, IE_LP, IE_LP_LAT_F,&
                    G_A(IE_LP), COEFFS_GPP_SIN, COEFFS_GPP)

                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LR),&
                    IE_OP%GR_TABLE, IE_LR, IE_LR_LAT_F,&
                    G_A(IE_LR), COEFFS_GPP_SIN, COEFFS_GPP)
#endif

                CALL LOGGER("SCALARS ARE OBTAINED")
#ifdef dump_scalar

                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LT,"GT.dat")
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LR,"GLR.dat")
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LP,"GP.dat")
                CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_RR,"GRR.dat")
                STOP "DUMP SCALAR"
#endif

#ifdef validate_spline
                CALL VALIDATE_SPLINE(IE_OP%GR_TABLE,IE_LP,"GP_VAL.dat")
                PRINT*, "????"
                STOP
#endif

                CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE2(&
                    IE_OP%GRID_LAT,&
                    IE_OP%INT_GRID_LAT,&
                    IE_OP%GR_TABLE%TABLE,&
                    IE_OP%GR_TABLE%TF,&
                    Ngs, Ngr,&
                    G&
                    )
                IE_OP%G(Ir1,Ir2,:,:,1,:)=G(1,:,:,:)
                IE_OP%G(Ir1,Ir2,:,:,2,:)=G(2,:,:,:)
                IE_OP%G(Ir1,Ir2,:,:,3,:)=G(3,:,:,:)
                CALL LOGGER("INTEGRATION IS DONE")
            ENDDO
        ENDDO
    ENDSUBROUTINE

    PURE FUNCTION SINGULARITY_GPP_DERIV(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        RES=-R_TWO/x
    ENDFUNCTION

    PURE FUNCTION SINGULARITY_GPP(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        RES=-R_TWO*LOG(X)-R_ONE
    ENDFUNCTION

    PURE FUNCTION SINGULARITY_GRR(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        RES=R_ONE/x/R_TWO-R_ONE
    ENDFUNCTION

    PURE FUNCTION SINGULARITY_GLR(y,s) RESULT(RES)
        REAL(DP),INTENT(IN)::y,s
        REAL(DP)::RES
        REAL(DP) ::r
        r = sqrt(s**2-R_TWO*(s-R_ONE)*y)
        RES= -(log(4.0_DP/(s+r)**2)+s*log(-(s**2-R_TWO*s-r**2-R_TWO*r)/4.0_DP)+s-R_ONE)/(&
                &s-R_ONE)
    ENDFUNCTION

    PURE FUNCTION SINGULARITY_GLR_DERIV(y,s) RESULT(RES)
        REAL(DP),INTENT(IN)::y,s
        REAL(DP)::RES
        REAL(DP) ::r
        r = sqrt(s**2-R_TWO*(s-R_ONE)*y)
        RES= (R_TWO*(r+R_TWO)*(s-R_ONE))/(r*(s-r-R_TWO)*(s+r))
    ENDFUNCTION

END MODULE  OPERATORS_MODULE

MODULE SERIES_ASYMPTOTICS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE RADIAL_INTEGRATION_CTLS
    USE HORNER_SCHEME_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE MODIFIED_FUNCTIONS_MODULE

    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE

    IMPLICIT NONE

    PRIVATE
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_P2=-2 
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_P1=-1 
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_0=0   
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1=1   
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_2=2   
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_3=3   
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_4=4   
    
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_MIN=ASYMP_TYPE_P2  
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_MAX=ASYMP_TYPE_4  

    INTEGER, PARAMETER, PUBLIC :: ASYMP_NO_ASYMP=ASYMP_TYPE_MAX+1


    INTEGER, PARAMETER :: ASYMP_MATCH_N_TERM=3
    INTEGER, PARAMETER :: ASYMP_FX_12_N_TERM=3

    LOGICAL, PARAMETER, PUBLIC :: AT_LAYER_TOP=.TRUE.    
    LOGICAL, PARAMETER, PUBLIC :: AT_LAYER_BOTTOM= .NOT. AT_LAYER_TOP

    INTEGER, PARAMETER, PUBLIC :: IE_LP_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: IE_LT_ASYMP=ASYMP_TYPE_3
    INTEGER, PARAMETER, PUBLIC :: IE_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: IE_RR_ASYMP=ASYMP_TYPE_0


    LOGICAL, PARAMETER :: FIX_ONLY_FIRST=.FALSE.
    LOGICAL, PARAMETER :: FIX_ALL= .NOT. FIX_ONLY_FIRST


    INTEGER, PARAMETER, PUBLIC :: MAX_ORDER_S=3

    INTERFACE ZERIFY_CORRS
        MODULE PROCEDURE ZERIFY_CORRS_SINGLE
        MODULE PROCEDURE ZERIFY_CORRS_ARRAY
    ENDINTERFACE

    INTERFACE TENSOR_PRODUCT
        MODULE PROCEDURE TENSOR_PRODUCT_CMPLX
        MODULE PROCEDURE TENSOR_PRODUCT_REAL
    ENDINTERFACE

    TYPE :: ASYMP_CORRECTORS_TYPE
        INTEGER :: ASYMP_TYPE=ASYMP_NO_ASYMP
        COMPLEX(DP) :: A(2)=C_ZERO 
        COMPLEX(DP) :: A0=C_ZERO
        COMPLEX(DP), ALLOCATABLE :: TERMS_HEAD(:,:)!TERMS_HEAD(:,ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        COMPLEX(DP), ALLOCATABLE :: TERMS(:,:)!TERMS_HEAD(:,ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL(DP), ALLOCATABLE:: alpha(:)
        INTEGER  :: K_max=-1
    ENDTYPE


    PUBLIC :: ASYMP_CORRECTORS_TYPE, REMOVE_ASYMPTOTICS_FROM_SERIES
    PUBLIC :: ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH
    PUBLIC :: ASYMPTOTTICS_FIELDS_AT_BOUNDARIES

    PUBLIC:: INTEGRATE_ASYMP_1_NEAR_ZERO
    PUBLIC :: CALCULATE_ALL_ASYMPS
    PUBLIC :: CALCULATE_ALL_ASYMPS_DIFFS1
    PUBLIC :: CALCULATE_ALL_ASYMPS_DIFFS2

    PUBLIC :: ASYMPTOTICS_FOR_VERTICAL_TOUCH
    PUBLIC :: ASYMPTOTICS_NOT_TOUCH_D2O

    PUBLIC :: MAX_HERMIT_N_SMOOTH, MAX_HERMIT_N_SINGULARITY
CONTAINS

    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR,  N_loc , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT) :: A_CORR
        INTEGER, INTENT(IN) :: N_loc(2)
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        IF (ALLOCATED(A_CORR%alpha)) THEN
            IF (A_CORR%K_max>= N_loc(1) ) THEN
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR, N_loc, FIX_ONLY_FIRST , SC_SERIES)
            ENDIF
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,  N_loc , FIX_ALL  ,SC_SERIES)

            A_CORR%TERMS=A_CORR%TERMS+A_CORR%TERMS_HEAD
            A_CORR%TERMS_HEAD=C_ZERO
            A_CORR%A(1)=A_CORR%TERMS(0, A_CORR%ASYMP_TYPE)
            A_CORR%A(2)=A_CORR%TERMS(0, MIN(A_CORR%ASYMP_TYPE+1, ASYMP_TYPE_MAX))
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,   N_loc, FIX_TYPE , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) ::N_loc(2)
        LOGICAL, INTENT(IN) :: FIX_TYPE
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        REAL(DP), DIMENSION(SIZE(A_CORR%alpha)) ::  alpha_1, alpha_n1
        INTEGER :: I, K, I1, Ia
        COMPLEX(DP) ::A0,  A, B(SIZE(A_CORR%alpha))
        COMPLEX(DP) :: C(SIZE(A_CORR%alpha), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)

        IF (FIX_TYPE .EQV. FIX_ONLY_FIRST) THEN 
            K=MIN(N_loc(2), A_CORR%K_max)
            C=A_CORR%TERMS_HEAD
        ELSE
            K=N_loc(2)
            C=A_CORR%TERMS
        ENDIF

        SELECT CASE (A_CORR%ASYMP_TYPE)
        CASE (ASYMP_NO_ASYMP)
            RETURN

        CASE(ASYMP_TYPE_P1:ASYMP_TYPE_MAX)
            alpha_1=R_ONE-A_CORR%alpha
            alpha_n1=EXP_Z(LOG_SHIFTED(-A_CORR%alpha)*N_loc(1))
            DO I=N_loc(1), K
                A=C_ZERO
                DO Ia=ASYMP_TYPE_MAX, A_CORR%ASYMP_TYPE, -1
                    A0=(C_TWO*I+C_ONE)
                    DO I1=0, Ia
                        A0=A0/(I+I1)
                    ENDDO
                    B=MULT_OR_ZERO(alpha_n1, C(:, Ia))
                    A=A+MULT_OR_ZERO(A0,SUM(B))
                ENDDO
                SC_SERIES(I)=SC_SERIES(I)-A
                alpha_n1=MULT_OR_ZERO(alpha_n1, alpha_1)
            ENDDO

        CASE DEFAULT
            PRINT*, A_CORR%ASYMP_TYPE
            PRINT*, A_CORR%TERMS(:, ASYMP_TYPE_P2)
            PRINT*, A_CORR%TERMS(0,:)
            PRINT*, A_CORR%alpha(0)
            CALL LOGGER_ERROR("WRONG TYPE FOR ASYMPTOTICS")
            CALL FINALIZE_GEMMIE()
            STOP 6 
        ENDSELECT
    ENDSUBROUTINE

    FUNCTION MAX_HERMIT_N_SMOOTH(s) RESULT(N)
        REAL(DP) :: s
        INTEGER :: N
        N=MAX(MIN_N_THRESHOLD,INT(ABS(SMALL_SN_THRESHOLD_SMOOTH/s)))
    ENDFUNCTION

    FUNCTION MAX_HERMIT_N_SINGULARITY(s) RESULT(N)
        REAL(DP) :: s
        INTEGER :: N
        N=MAX(MIN_N_THRESHOLD,INT(ABS(SMALL_SN_THRESHOLD_SINGULARITY/s)))
    ENDFUNCTION

    FUNCTION FIXED_HORNER(sn, C) RESULT(RES)
        REAL(DP), INTENT(IN) :: sn
        COMPLEX(DP), INTENT(IN) :: C(0:)
        COMPLEX(DP) :: RES
        INTEGER :: I, N
        N=SIZE(C)-1
        RES=C(N)
        DO I=N-1, 0, -1
            RES=MULT_OR_ZERO(sn, RES)+C(I)
        ENDDO
    ENDFUNCTION


    FUNCTION ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer) RESULT(A_CORR)
        USE RADIAL_DOUBLE_INT_INCLUDES
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP) ::  sigma3(3)
        COMPLEX(DP) :: a, b
        REAL(DP) :: r3, r5, s2, s3
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                sn=>Layer%sn,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
            )

            r3=r**3
            r5=r**5
            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma

            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, ASYMP_MATCH_N_TERM)
            DO I=IE_LP,  IE_RR
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO
#ifndef NO_SINGULARITY
            A_CORR(:)%K_max=MAX_HERMIT_N_SINGULARITY(s)



            INCLUDE "include/Radial/Double/SINGULARITIES_ASYMP_COEFFICIENTS.F90"

            A_CORR(IE_LP)%TERMS_HEAD=  -A_CORR(IE_LP)%TERMS_HEAD/PI4/sigma

            A_CORR(IE_LT)%TERMS_HEAD=  -A_CORR(IE_LT)%TERMS_HEAD/PI4*iwm
            A_CORR(IE_LR)%TERMS_HEAD=   A_CORR(IE_LR)%TERMS_HEAD/PI4/sigma
            A_CORR(IE_RR)%TERMS_HEAD=  -A_CORR(IE_RR)%TERMS_HEAD/PI4/sigma


            A_CORR(IE_LP)%A=A_CORR(IE_LP)%TERMS_HEAD(0, ASYMP_TYPE_1)

            A_CORR(IE_RR)%A0=-(INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, 0))/&
                &Layer%Spherical_Layer%c_sigma/PI4    
            A_CORR(IE_RR)%A=C_ZERO
#endif
#ifndef UNIFORM_SPACE
            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            INCLUDE "include/Radial/Double/ASYMP_DOUBLE_INT_MATCH_SMOOTH_INC.F90"

            A_CORR(IE_LP)%TERMS=  -A_CORR(IE_LP)%TERMS/PI4/sigma
            A_CORR(IE_LT)%TERMS=  -A_CORR(IE_LT)%TERMS/PI4*iwm
            A_CORR(IE_LR)%TERMS=   A_CORR(IE_LR)%TERMS/PI4/sigma
            A_CORR(IE_RR)%TERMS=  -A_CORR(IE_RR)%TERMS/PI4/sigma

            A_CORR(IE_RR)%TERMS(:, ASYMP_TYPE_3:)=C_ZERO   !??
#endif

            CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(IE_RR), ASYMP_TYPE_3)

        ENDASSOCIATE
    ENDFUNCTION


    SUBROUTINE FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR, A_type, corr_type)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT):: A_CORR
        INTEGER, INTENT(IN) :: A_type
        INTEGER, OPTIONAL, INTENT(IN) :: corr_type
        COMPLEX(DP) :: v_end(0:2), q(3)
        REAL(DP) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0: SIZE(A_CORR%alpha)-1,0:2)
        INTEGER :: I, J, Ic
        IF (.NOT. ALLOCATED(A_CORR%alpha)) RETURN
        DO I=0, SIZE(A_CORR%alpha)-1
            V(:,:,I,0)=CALCULATE_ALL_ASYMPS([R_TWO], A_CORR%alpha(I))
            V(:,:,I,1)=CALCULATE_ALL_ASYMPS_DIFFS1([R_TWO], A_CORR%alpha(I))
            V(:,:,I,2)=CALCULATE_ALL_ASYMPS_DIFFS2([R_TWO], A_CORR%alpha(I))
        ENDDO


        v_end=C_ZERO
        IF (A_CORR%ASYMP_TYPE==IE_RR_ASYMP) v_end(0)=A_CORR%A0
        DO I=ASYMP_TYPE_0, ASYMP_TYPE_MAX
            DO J=0,3
                v_end=v_end+A_CORR%TERMS_HEAD(J, I)*V(1,I,J,:)
                v_end=v_end+A_CORR%TERMS(J, I)*V(1,I,J,:)
            ENDDO
        ENDDO
        Ic=1
        IF (PRESENT(corr_type)) Ic=corr_type

        IF (Ic==1) THEN 
            q=GET_ASYMP_CORRECTORS(V,v_end, A_type)
            A_CORR%TERMS(0:1, A_type)=A_CORR%TERMS(0:1, A_type)-q(1:2)
        ELSE
            q=GET_ASYMP_CORRECTORS2(V,v_end, A_type)
            A_CORR%TERMS(0:2, A_type)=A_CORR%TERMS(0:2, A_type)-q(1:3)
        ENDIF

    ENDSUBROUTINE

    PURE FUNCTION GET_ASYMP_CORRECTORS(V,s_end, A_type) RESULT(RES)
        REAL(DP), INTENT(IN) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        COMPLEX(DP), INTENT(IN) :: s_end(0:)
        INTEGER, INTENT(IN) :: A_type
        COMPLEX(DP) :: RES(0:SIZE(s_end)-1)
        ASSOCIATE( a00=>V(1,A_type, 0, 0), a01=>V(1,A_type, 1, 0), &
                   a10=>V(1,A_type, 0, 1), a11=>V(1,A_type, 1, 1), &
                   a20=>V(1,A_type, 0, 2), a21=>V(1,A_type, 1, 2), &
                   b0=>s_end(0), b1=>s_end(1), b2=>s_end(2)&
                )

            RES(0)= -(a01*b1-a11*b0)/(a00*a11-a01*a10)
            RES(1) = (a00*b1-a10*b0)/(a00*a11-a01*a10)
            RES(2:)=C_ZERO
        ENDASSOCIATE
    ENDFUNCTION
  PURE FUNCTION GET_ASYMP_CORRECTORS2(V,s_end, A_type) RESULT(RES)
        REAL(DP), INTENT(IN) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        COMPLEX(DP), INTENT(IN) :: s_end(0:2)
        INTEGER, INTENT(IN) :: A_type
        COMPLEX(DP) :: RES(0:2)
        ASSOCIATE( a00=>V(1,A_type, 0, 0), a01=>V(1,A_type, 1, 0), a02=>V(1,ASYMP_TYPE_2, 1, 0), &
                   a10=>V(1,A_type, 0, 1), a11=>V(1,A_type, 1, 1), a12=>V(1,ASYMP_TYPE_2, 1, 1), &
                   a20=>V(1,A_type, 0, 2), a21=>V(1,A_type, 1, 2), a22=>V(1,ASYMP_TYPE_2, 1, 2), &
                b0=>s_end(0), b1=>s_end(1), b2=>s_end(2)&
                )
            RES(0) = (a01*a12*b2-a02*a11*b2-a01*a22*b1+a02*a21*b1+a11*a22*b0-a1&
                &2*a21*b0)/(a00*a11*a22-a01*a10*a22-a00*a12*a21+a02*a10*a21+a01*a1&
                &2*a20-a02*a11*a20)
            RES(1) = -(a00*a12*b2-a02*a10*b2-a00*a22*b1+a02*a20*b1+a10*a22*b0-a&
                &12*a20*b0)/(a00*a11*a22-a01*a10*a22-a00*a12*a21+a02*a10*a21+a01*a&
                &12*a20-a02*a11*a20)
            RES(2) = (a00*a11*b2-a01*a10*b2-a00*a21*b1+a01*a20*b1+a10*a21*b0-a1&
                &1*a20*b0)/(a00*a11*a22-a01*a10*a22-a00*a12*a21+a02*a10*a21+a01*a1&
                &2*a20-a02*a11*a20)
        ENDASSOCIATE
    ENDFUNCTION

    SUBROUTINE ZERIFY_CORRS_SINGLE(A_CORR, N)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT):: A_CORR
        INTEGER, OPTIONAL, INTENT(IN) :: N

            A_CORR%ASYMP_TYPE=ASYMP_NO_ASYMP
            A_CORR%A=C_ZERO
            A_CORR%A0=C_ZERO
            A_CORR%K_max=-1
            IF (PRESENT(N)) THEN
                
                ALLOCATE(A_CORR%TERMS_HEAD(0:N, ASYMP_TYPE_MIN:ASYMP_TYPE_MAX))
                ALLOCATE(A_CORR%TERMS(0:N, ASYMP_TYPE_MIN:ASYMP_TYPE_MAX))
                ALLOCATE(A_CORR%alpha(0:N))

                A_CORR%alpha=R_ZERO
                A_CORR%TERMS=C_ZERO
                A_CORR%TERMS_HEAD=C_ZERO

            ENDIF

    ENDSUBROUTINE
    SUBROUTINE ZERIFY_CORRS_ARRAY(A_CORR, N)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT):: A_CORR(:)
        INTEGER, OPTIONAL, INTENT(IN) :: N

        INTEGER:: I
        IF (PRESENT(N)) THEN 
            DO I=1, SIZE(A_CORR)
                CALL ZERIFY_CORRS(A_CORR(I),N)
            ENDDO
        ELSE
            DO I=1, SIZE(A_CORR)
                CALL ZERIFY_CORRS(A_CORR(I))
            ENDDO
        ENDIF

    ENDSUBROUTINE

    FUNCTION MULT_TWO_ASYMPTOTOTICS(A1, A2) RESULT(RES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN):: A1, A2
        TYPE(ASYMP_CORRECTORS_TYPE) :: RES

        CALL ZERIFY_CORRS(RES, SIZE(A1%alpha)*SIZE(A2%alpha)-1)
        RES%alpha=MULT_ALPHAS(A1%alpha,A2%alpha)
        RES%ASYMP_TYPE=MIN(A1%ASYMP_TYPE+A2%ASYMP_TYPE+1, ASYMP_NO_ASYMP) !Due to the defenition of the ASYMP_TYPE
        ASSOCIATE(&
                A_p2=>A1%TERMS(:,ASYMP_TYPE_P2),&
                A_p1=>A1%TERMS(:,ASYMP_TYPE_P1),&
                A_0=>A1%TERMS(:,ASYMP_TYPE_0),&
                A_1=>A1%TERMS(:,ASYMP_TYPE_1),&
                A_2=>A1%TERMS(:,ASYMP_TYPE_2),&
                A_3=>A1%TERMS(:,ASYMP_TYPE_3),&
                A_4=>A1%TERMS(:,ASYMP_TYPE_4),&

                B_p1=>A2%TERMS(:,ASYMP_TYPE_P1),&
                B_0=>A2%TERMS(:,ASYMP_TYPE_0),&
                B_1=>A2%TERMS(:,ASYMP_TYPE_1),&
                B_2=>A2%TERMS(:,ASYMP_TYPE_2),&
                B_3=>A2%TERMS(:,ASYMP_TYPE_3),&
                B_4=>A2%TERMS(:,ASYMP_TYPE_4),&

                C_p1=>RES%TERMS(:,ASYMP_TYPE_P1),&
                C_0=>RES%TERMS(:,ASYMP_TYPE_0),&
                C_1=>RES%TERMS(:,ASYMP_TYPE_1),&
                C_2=>RES%TERMS(:,ASYMP_TYPE_2),&
                C_3=>RES%TERMS(:,ASYMP_TYPE_3),&
                C_4=>RES%TERMS(:,ASYMP_TYPE_4)&
                )


            C_p1 = TENSOR_PRODUCT(A_p1,B_p1)
            C_0  = TENSOR_PRODUCT(A_p1,B_0)+TENSOR_PRODUCT(A_0,B_p1)
            C_1  = TENSOR_PRODUCT(A_p1,B_1)+TENSOR_PRODUCT(A_1,B_p1)+&
                &TENSOR_PRODUCT(A_0,B_0)
            C_2  = TENSOR_PRODUCT(A_p1,B_2)+TENSOR_PRODUCT(A_2,B_p1)+&
                TENSOR_PRODUCT(A_1,B_0)+TENSOR_PRODUCT(A_0,B_1)+TENSOR_PRODUCT(A_0,B_0)

            C_3  = TENSOR_PRODUCT(A_p1,B_3)+TENSOR_PRODUCT(A_3,B_p1)+&
                TENSOR_PRODUCT(A_2,B_0)+TENSOR_PRODUCT(A_1,B_1)+&
                C_TWO*TENSOR_PRODUCT(A_1,B_0)+TENSOR_PRODUCT(A_0,B_2)+&
                C_TWO*TENSOR_PRODUCT(A_0,B_1)+C_TWO*TENSOR_PRODUCT(A_0,B_0)


            C_4=TENSOR_PRODUCT(A_4,B_p1)+TENSOR_PRODUCT(A_3,B_0)+&
                TENSOR_PRODUCT(A_2,B_1)+3.0_DP*TENSOR_PRODUCT(A_2,B_0)+&
                TENSOR_PRODUCT(A_1,B_2)+4.0_DP*TENSOR_PRODUCT(A_1,B_1)+&
                6.0_DP*TENSOR_PRODUCT(A_1,B_0)+TENSOR_PRODUCT(A_0,B_3)+&
                3.0_DP*TENSOR_PRODUCT(A_0,B_2)+6.0_DP*TENSOR_PRODUCT(A_0,B_1)+&
                &6.0_DP*TENSOR_PRODUCT(A_0,B_0)

            IF (A1%ASYMP_TYPE==ASYMP_TYPE_P2 .AND. A2%ASYMP_TYPE>=ASYMP_TYPE_0) THEN
                C_p1 = C_p1+ TENSOR_PRODUCT(B_0,A_p2)
                C_0 = C_0+ TENSOR_PRODUCT(B_1, A_p2)
                C_1 = C_1+ TENSOR_PRODUCT(B_2, A_p2)-TENSOR_PRODUCT(B_1, A_p2)
                C_2 = C_2+TENSOR_PRODUCT(B_3,A_p2)-C_TWO*TENSOR_PRODUCT(B_2, A_p2)
                C_3 = C_3-3.0_DP*TENSOR_PRODUCT(B_3, A_p2)
            ENDIF
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION TENSOR_PRODUCT_CMPLX(A, B) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: A(:), B(:)
        COMPLEX(DP) :: RES(SIZE(A)*SIZE(B))
        INTEGER :: I, I1, I2
        I=0
        DO I1=1, SIZE(A)
            DO I2=1, SIZE(B)
                I=I+1
                RES(I)=A(I1)*B(I2)
            ENDDO
        ENDDO
    ENDFUNCTION

    FUNCTION TENSOR_PRODUCT_REAL(A, B) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(:), B(:)
        REAL(DP) :: RES(SIZE(A)*SIZE(B))
        INTEGER :: I, I1, I2
        I=0
        DO I1=1, SIZE(A)
            DO I2=1, SIZE(B)
                I=I+1
                RES(I)=A(I1)*B(I2)
            ENDDO
        ENDDO
    ENDFUNCTION

    FUNCTION MULT_ALPHAS(alpha1, alpha2) RESULT(RES)
        REAL(DP), INTENT(IN) :: alpha1(:), alpha2(:)
        REAL(DP) :: RES(SIZE(alpha1)*SIZE(alpha2))
        INTEGER :: I, I1, I2
        I=0
        DO I1=1, SIZE(alpha1)
            DO I2=1, SIZE(alpha2)
                I=I+1
                RES(I)=alpha1(I1)+alpha2(I2)&
                    -alpha1(I1)*alpha2(I2)
            ENDDO
        ENDDO
    ENDFUNCTION


    FUNCTION ASYMPTOTICS_FOR_VERTICAL_TOUCH(bkg, Layers, Isrc, TOP_BOT) RESULT(A_CORR)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN) :: Isrc
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layers(:)
        LOGICAL, INTENT(IN) :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)

        TYPE(ASYMP_CORRECTORS_TYPE):: A_recv(RECV_PROXY_ASYMPS_MIN:RECV_PROXY_ASYMPS_MAX)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_src(SRC_PROXY_ASYMPS_MIN:SRC_PROXY_ASYMPS_MAX)
        INTEGER :: Irecv, I
        CALL ZERIFY_CORRS(A_CORR)

        A_src=ASYMPTOTTICS_SRC_PROXIES_AT_BOUNDARIES(bkg, Layers(Isrc), TOP_BOT)
        IF (TOP_BOT .EQV. AT_LAYER_TOP) THEN
            Irecv=Isrc+1
        ELSE
            Irecv=Isrc-1
        ENDIF

        A_recv=ASYMPTOTTICS_INT_RECV_PROXIES_AT_BOUNDARIES(bkg, Layers(Irecv),  TOP_BOT)

        DO I=IE_LP, IE_RR
            A_src(SRC_PROXY_ASYMPS2(I))%TERMS(1:,:)=C_ZERO
            A_recv(SRC_PROXY_ASYMPS2(I))%TERMS(1:,:)=C_ZERO
            A_CORR(I)=MULT_TWO_ASYMPTOTOTICS(A_src(SRC_PROXY_ASYMPS2(I)),&
                A_recv(RECV_PROXY_ASYMPS(I)))
        ENDDO

!        PRINT*,"LR ?",  A_CORR(IE_LR)%ASYMP_TYPE, A_CORR(IE_LR)%TERMS(0,:)
!        PRINT*, A_CORR(IE_LR)%alpha
!        A_CORR(IE_LR)%TERMS(1:, :)=C_ZERO
!        A_CORR(IE_RR)%TERMS(1:, :)=C_ZERO

        A_CORR(IE_LR)%TERMS=-A_CORR(IE_LR)%TERMS
        A_CORR(IE_RR)%TERMS(:, ASYMP_TYPE_3:)=C_ZERO
!        CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(IE_LR),ASYMP_TYPE_3,1)
    ENDFUNCTION

    FUNCTION ASYMPTOTICS_NOT_TOUCH_D2O(bkg, Layers, Isrc, Irecv) RESULT(A_CORR)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN) :: Isrc, Irecv
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layers(:)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)

        LOGICAL :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_src(1:3)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_match(RC_E_LP:RC_H_RL)
        INTEGER :: I, J
        REAL(DP):: s
        COMPLEX(DP) :: Q, a, b, sigma3(3)
        CALL ZERIFY_CORRS(A_CORR)

        TOP_BOT=AT_LAYER_TOP
        IF (Irecv<Isrc) TOP_BOT=AT_LAYER_BOTTOM

        A_src=ASYMPTOTTICS_PROXIES_AT_BOUNDARIES(bkg, Layers(Isrc),  TOP_BOT)
        A_match=ASYMPTOTTICS_MATCHES_AT_BOUNDARIES(bkg, Layers(Irecv),  TOP_BOT)
        Q=C_ONE
        s=R_ZERO
        IF (Irecv>Isrc) THEN
            DO J=Isrc+1, Irecv
                s=s+Layers(J)%Spherical_Layer%s*(R_ONE-s)
                sigma3=bkg%Layers(Layers(J)%I_bkg-1:Layers(J)%I_bkg+1)%c_sigma
                CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
                Q=Q*(b+C_ONE)
            ENDDO
        ELSE
            DO J=Isrc-1, Irecv, -1
                s=s+Layers(J)%Spherical_Layer%s*(R_ONE-s)
                sigma3=bkg%Layers(Layers(J)%I_bkg-1:Layers(J)%I_bkg+1)%c_sigma
                CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
                Q=Q*(a+C_ONE)
            ENDDO
        ENDIF


        A_CORR(RC_E_LP)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_E_LP),A_src(RC_E_LP_SRC))
        A_CORR(RC_E_LT)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_E_LT),A_src(RC_E_LT_SRC))

        A_CORR(RC_E_LR)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_E_LR),A_src(RC_E_LR_SRC))
        A_CORR(RC_E_RL)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_E_RL),A_src(RC_E_RL_SRC))

        A_CORR(RC_E_RR)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_E_RR),A_src(RC_E_RR_SRC))

        A_CORR(RC_H_LP)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_H_LP),A_src(RC_H_LP_SRC))
        A_CORR(RC_H_LT)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_H_LT),A_src(RC_H_LT_SRC))
        A_CORR(RC_H_LR)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_H_LR),A_src(RC_H_LR_SRC))
        A_CORR(RC_H_RL)=MULT_TWO_ASYMPTOTOTICS(A_match(RC_H_RL),A_src(RC_H_RL_SRC))

        DO I=RC_E_LP, RC_H_RL
            A_CORR(I)%alpha=s+A_CORR(I)%alpha*(R_ONE-s)
        ENDDO

        A_CORR(RC_E_LP)%TERMS=A_CORR(RC_E_LP)%TERMS*Q
        A_CORR(RC_E_LT)%TERMS=A_CORR(RC_E_LT)%TERMS
                                                   
        A_CORR(RC_E_LR)%TERMS=A_CORR(RC_E_LR)%TERMS*Q
        A_CORR(RC_E_RL)%TERMS=A_CORR(RC_E_RL)%TERMS*Q
                                                   
        A_CORR(RC_E_RR)%TERMS=A_CORR(RC_E_RR)%TERMS*Q
                                                   
        A_CORR(RC_H_LP)%TERMS=A_CORR(RC_H_LP)%TERMS*Q
        A_CORR(RC_H_LT)%TERMS=A_CORR(RC_H_LT)%TERMS
        A_CORR(RC_H_LR)%TERMS=A_CORR(RC_H_LR)%TERMS*Q
        A_CORR(RC_H_RL)%TERMS=A_CORR(RC_H_RL)%TERMS

        A_CORR(RC_E_RR)%TERMS(:, ASYMP_TYPE_3:)=C_ZERO
        A_CORR(RC_E_LR)%TERMS(:, ASYMP_TYPE_4:)=C_ZERO
        A_CORR(RC_E_RL)%TERMS(:, ASYMP_TYPE_4:)=C_ZERO

        CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RL), ASYMP_TYPE_4)
        CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RR), ASYMP_TYPE_3)
        CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_H_LR), ASYMP_TYPE_4)
    ENDFUNCTION

    FUNCTION ASYMPTOTTICS_PROXIES_AT_BOUNDARIES(bkg, Layer, TOP_BOT) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        LOGICAL, INTENT(IN) :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(1:3)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) ::  sigma3(3)
        REAL(DP) :: s2, s3, r3
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )
            r3=r**3
            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma

            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            
            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, 3)

            DO I=FUNC_1,  DER_1
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO

            IF (TOP_BOT .EQV. AT_LAYER_TOP) THEN
                INCLUDE "include/Radial/Single/ASYMP_PROXY_INT_S2_INC.F90"
            ELSE
                INCLUDE "include/Radial/Single/ASYMP_PROXY_INT_S1_INC.F90"
            ENDIF

        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION ASYMPTOTTICS_SRC_PROXIES_AT_BOUNDARIES(bkg, Layer, TOP_BOT) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        LOGICAL, INTENT(IN) :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(SRC_PROXY_ASYMPS_MIN:SRC_PROXY_ASYMPS_MAX)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) ::  sigma3(3)
        REAL(DP) :: s2, s3, r3
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )
            r3=r**3
            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma

            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            
            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, 3)

            DO I=SRC_PROXY_ASYMPS_MIN, SRC_PROXY_ASYMPS_MAX
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO

            IF (TOP_BOT .EQV. AT_LAYER_TOP) THEN
                INCLUDE "include/Radial/Single/ASYMP_SRC_PROXY_X2_INC.F90"
            ELSE
                INCLUDE "include/Radial/Single/ASYMP_SRC_PROXY_X1_INC.F90"
            ENDIF

            A_CORR(SRC_PROXY_ASYMPS(RC_E_LP))%TERMS=-&
                A_CORR(SRC_PROXY_ASYMPS(RC_E_LP))%TERMS/PI4

            A_CORR(SRC_PROXY_ASYMPS(RC_E_LR))%TERMS=-&
                A_CORR(SRC_PROXY_ASYMPS(RC_E_LR))%TERMS/PI4

            A_CORR(SRC_PROXY_ASYMPS(RC_E_RL))%TERMS=-&
                A_CORR(SRC_PROXY_ASYMPS(RC_E_RL))%TERMS/PI4

            A_CORR(SRC_PROXY_ASYMPS(RC_E_RR))%TERMS=-&
                A_CORR(SRC_PROXY_ASYMPS(RC_E_RR))%TERMS/PI4

            A_CORR(SRC_PROXY_ASYMPS(RC_E_LT))%TERMS=-&
                A_CORR(SRC_PROXY_ASYMPS(RC_E_LT))%TERMS*iwm/PI4

            A_CORR(SRC_PROXY_ASYMPS(RC_H_RL))%TERMS=-&
                A_CORR(SRC_PROXY_ASYMPS(RC_H_RL))%TERMS/PI4
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION ASYMPTOTTICS_INT_RECV_PROXIES_AT_BOUNDARIES(bkg, Layer, TOP_BOT) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        LOGICAL, INTENT(IN) :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RECV_PROXY_ASYMPS_MIN:RECV_PROXY_ASYMPS_MAX)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) ::  sigma3(3)
        REAL(DP) :: s2, s3, r3
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )
            r3=r**3
            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma

            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            
            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, 3)

            DO I=RECV_PROXY_ASYMPS_MIN, RECV_PROXY_ASYMPS_MAX
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO

            IF (TOP_BOT .EQV. AT_LAYER_TOP) THEN
                INCLUDE "include/Radial/Single/ASYMP_INT_RECV_PROXY_X2_INC.F90"
            ELSE
                INCLUDE "include/Radial/Single/ASYMP_INT_RECV_PROXY_X1_INC.F90"
            ENDIF
            A_CORR(RECV_PROXY_ASYMPS(IE_LP))%TERMS=A_CORR(RECV_PROXY_ASYMPS(IE_LP))%TERMS/sigma
            A_CORR(RECV_PROXY_ASYMPS(IE_RR))%TERMS=A_CORR(RECV_PROXY_ASYMPS(IE_RR))%TERMS/sigma
        ENDASSOCIATE

    ENDFUNCTION

    FUNCTION ASYMPTOTTICS_FIELDS_AT_BOUNDARIES(bkg, Layer, TOP_BOT) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        LOGICAL, INTENT(IN) :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) :: Kt, Kp, sigma3(3)
        REAL(DP) :: s2, s3
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )

            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma

            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            
            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, ASYMP_MATCH_N_TERM)
            DO I=RC_E_LP,  RC_H_RL
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO
            IF (TOP_BOT .EQV. AT_LAYER_TOP) THEN 
                INCLUDE "include/Radial/Single/ASYMP_F_X2_INC.F90"
            ELSE
                INCLUDE "include/Radial/Single/ASYMP_F_X1_INC.F90"
            ENDIF

            Kt=iwm
            Kp=C_ONE/sigma

            A_CORR(RC_E_LP)%TERMS=-A_CORR(RC_E_LP)%TERMS*Kp/PI4
            A_CORR(RC_E_LT)%TERMS=-A_CORR(RC_E_LT)%TERMS*Kt/PI4

            A_CORR(RC_E_LR)%TERMS=-A_CORR(RC_E_LR)%TERMS*Kp/PI4
            A_CORR(RC_E_RL)%TERMS=-A_CORR(RC_E_RL)%TERMS*Kp/PI4

            A_CORR(RC_E_RR)%TERMS=-A_CORR(RC_E_RR)%TERMS*Kp/PI4


            A_CORR(RC_H_LP)%TERMS=-A_CORR(RC_H_LP)%TERMS*Kp/PI4
            A_CORR(RC_H_LT)%TERMS=-A_CORR(RC_H_LT)%TERMS*C_ONE/PI4

            A_CORR(RC_H_LR)%TERMS=-A_CORR(RC_H_LR)%TERMS*Kp/PI4
            A_CORR(RC_H_RL)%TERMS=-A_CORR(RC_H_RL)%TERMS/PI4

            DO I=RC_E_LP, RC_H_RL
                A_CORR(I)%A=A_CORR(I)%TERMS(0,A_CORR(I)%ASYMP_TYPE)
            !    A_CORR(I)%TERMS(1:,:)=C_ZERO
            ENDDO

            A_CORR(RC_E_RR)%TERMS(:,ASYMP_TYPE_3:)=C_ZERO

            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_LR))
            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RL))
            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RR))
            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_H_LR))
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION ASYMPTOTTICS_MATCHES_AT_BOUNDARIES(bkg, Layer, TOP_BOT) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        LOGICAL, INTENT(IN) :: TOP_BOT
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) :: Kt, Kp, sigma3(3)
        REAL(DP) :: s2, s3, r3
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )

            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma

            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            r3=r**3
            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, ASYMP_MATCH_N_TERM)
            DO I=RC_E_LP,  RC_H_RL
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO
            IF (TOP_BOT .EQV. AT_LAYER_TOP) THEN 
                INCLUDE "include/Radial/Single/ASYMP_MATCH_R2_INC.F90"
            ELSE
                INCLUDE "include/Radial/Single/ASYMP_MATCH_R1_INC.F90"
            ENDIF

            Kt=iwm
            Kp=C_ONE/sigma

            A_CORR(RC_E_LP)%TERMS=-A_CORR(RC_E_LP)%TERMS*Kp/PI4
            A_CORR(RC_E_LT)%TERMS=-A_CORR(RC_E_LT)%TERMS*Kt/PI4

            A_CORR(RC_E_LR)%TERMS=-A_CORR(RC_E_LR)%TERMS*Kp/PI4
            A_CORR(RC_E_RL)%TERMS=-A_CORR(RC_E_RL)%TERMS*Kp/PI4

            A_CORR(RC_E_RR)%TERMS=-A_CORR(RC_E_RR)%TERMS*Kp/PI4


            A_CORR(RC_H_LP)%TERMS=-A_CORR(RC_H_LP)%TERMS*Kp/PI4
            A_CORR(RC_H_LT)%TERMS=-A_CORR(RC_H_LT)%TERMS*C_ONE/PI4

            A_CORR(RC_H_LR)%TERMS=-A_CORR(RC_H_LR)%TERMS*Kp/PI4
            A_CORR(RC_H_RL)%TERMS=-A_CORR(RC_H_RL)%TERMS/PI4

            DO I=RC_E_LP, RC_H_RL
                A_CORR(I)%A=A_CORR(I)%TERMS(0,A_CORR(I)%ASYMP_TYPE)
            ENDDO

            A_CORR(RC_E_RR)%TERMS(:,ASYMP_TYPE_3:)=C_ZERO

            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_LR))
            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RL))
            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RR))
            !CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_H_LR))
        ENDASSOCIATE
    ENDFUNCTION

    SUBROUTINE GET_ASYMPTOTICAL_AB(sigma, a, b)
        COMPLEX(DP), INTENT(IN) :: sigma(3)
        COMPLEX(DP), INTENT(OUT) :: a, b
        a=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        b=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
        IF (ABS(a) <ACCURACY) a=C_ZERO
        IF (ABS(b) <ACCURACY) b=C_ZERO
    ENDSUBROUTINE

    PURE FUNCTION INTEGRATE_ASYMP_1_NEAR_ZERO(U) RESULT(RES)
        REAL(DP), INTENT(IN) :: U
        REAL(DP) :: RES
        RES=2.3862943611198909e+0_DP*U-R_TWO*U*LOG(U)
    ENDFUNCTION

  PURE  FUNCTION CALCULATE_ALL_ASYMPS(x,s) RESULT(F)
        REAL(DP), INTENT(IN) :: x(:), s
        REAL (DP) :: F( SIZE(x), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL  (DP), PARAMETER :: K_SCALE=1e-2_DP
        REAL (DP) :: s1, s2, sa, sb, K, a
        REAL(DP) ::x2(SIZE(x))
        INTEGER :: I
        INCLUDE 'include/Lateral/expand/CALCULATE_ASYMPTOTICS_INC.F90'
    ENDFUNCTION

   PURE  FUNCTION CALCULATE_ALL_ASYMPS_DIFFS1(x,s) RESULT(F)
        REAL(DP), INTENT(IN) :: x(:), s
        REAL (DP) :: F( SIZE(x), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL  (DP), PARAMETER :: K_SCALE=1e-2_DP
        REAL (DP) :: s1, s2, sa, sb, K, a
        REAL(DP) ::x2(SIZE(x))
        INTEGER :: I
        INCLUDE 'include/Lateral/expand/CALCULATE_ASYMPTOTICS_DIFFS_1_INC.F90'
    ENDFUNCTION

    PURE   FUNCTION CALCULATE_ALL_ASYMPS_DIFFS2(x,s) RESULT(F)
        REAL(DP), INTENT(IN) :: x(:), s
        REAL (DP) :: F( SIZE(x), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL  (DP), PARAMETER :: K_SCALE=1e-2_DP
        REAL (DP) :: s1, s2, sa, sb, K, a
        REAL(DP) ::x2(SIZE(x))
        INTEGER :: I
        INCLUDE 'include/Lateral/expand/CALCULATE_ASYMPTOTICS_DIFFS_2_INC.F90'
    ENDFUNCTION
ENDMODULE

MODULE SERIES_ASYMPTOTICS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE HORNER_SCHEME_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE MODIFIED_FUNCTIONS_MODULE

    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE

    IMPLICIT NONE

    PRIVATE
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_P1=-1 ! n^(+1)
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_0=0   ! n^0
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1=1   ! n^(-1)
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_2=2   ! n^(-2)
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_3=3   ! n^(-3)
    
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_MIN=ASYMP_TYPE_P1  
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_MAX=ASYMP_TYPE_3  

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


    TYPE :: ASYMP_CORRECTORS_TYPE
        INTEGER :: ASYMP_TYPE=ASYMP_NO_ASYMP
        COMPLEX(DP) :: A=C_ZERO 
        COMPLEX(DP) :: A0=C_ZERO
        COMPLEX(DP), ALLOCATABLE :: TERMS_HEAD(:,:)!TERMS_HEAD(:,ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        COMPLEX(DP), ALLOCATABLE :: TERMS(:,:)!TERMS_HEAD(:,ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL(DP), ALLOCATABLE:: alpha(:)
        INTEGER  :: K_max=-1
    ENDTYPE


    PUBLIC :: ASYMP_CORRECTORS_TYPE, REMOVE_ASYMPTOTICS_FROM_SERIES
    PUBLIC :: ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH
    PUBLIC :: ASYMPTOTTICS_FIELDS_AT_BOUNDARIES


    PUBLIC :: CALCULATE_ALL_ASYMPS
    PUBLIC :: CALCULATE_ALL_ASYMPS_DIFFS1
    PUBLIC :: CALCULATE_ALL_ASYMPS_DIFFS2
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
!            A_CORR%TERMS_HEAD=C_ZERO
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,   N_loc, FIX_TYPE , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) ::N_loc(2)
        LOGICAL, INTENT(IN) :: FIX_TYPE
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        REAL(DP), DIMENSION(0:SIZE(A_CORR%alpha)-1) ::  alpha_1, alpha_n1
        INTEGER :: I, K, I1, Ia
        COMPLEX(DP) ::A0,  A, B(0:SIZE(A_CORR%alpha)-1)
        COMPLEX(DP) :: C(0:SIZE(A_CORR%alpha)-1, ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)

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
            alpha_1(1:)=R_ONE-A_CORR%alpha(1:)

            alpha_n1(1:)=EXP_Z(LOG_SHIFTED(-A_CORR%alpha(1:))*N_loc(1))

            alpha_1(0)=R_ONE
            alpha_n1(0)=R_ONE
            DO I=N_loc(1), K
                A=C_ZERO
                DO Ia=ASYMP_TYPE_MAX, A_CORR%ASYMP_TYPE, -1
                    A0=(C_TWO*I+C_ONE)
                    DO I1=0, Ia
                        A0=A0/(I+I1)
                    ENDDO
                    B=MULT_OR_ZERO(alpha_n1, C(:, Ia))
                    A=A+A0*SUM(B)
                ENDDO
                SC_SERIES(I)=SC_SERIES(I)-A
                alpha_n1(1:)=MULT_OR_ZERO(alpha_n1(1:), alpha_1(1:))
            ENDDO

        CASE DEFAULT
            PRINT*, A_CORR%ASYMP_TYPE
            CALL LOGGER_ERROR("WRONG TYPE FOR ASYMPTOTICS")
            CALL FINALIZE_GEMMIE()
            STOP 6 
        ENDSELECT
    ENDSUBROUTINE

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
            A_CORR(:)%K_max=MAX(MIN_N_THRESHOLD, INT(ABS(z/SMALL_KRN_THRESHOLD)))



            INCLUDE "include/Radial/Double/SINGULARITIES_ASYMP_COEFFICIENTS.F90"

            A_CORR(IE_LP)%TERMS_HEAD=  -A_CORR(IE_LP)%TERMS_HEAD/PI4/sigma

            A_CORR(IE_LT)%TERMS_HEAD=  -A_CORR(IE_LT)%TERMS_HEAD/PI4*iwm
            A_CORR(IE_LR)%TERMS_HEAD=   A_CORR(IE_LR)%TERMS_HEAD/PI4/sigma
            A_CORR(IE_RR)%TERMS_HEAD=  -A_CORR(IE_RR)%TERMS_HEAD/PI4/sigma


            A_CORR(IE_LP)%A=A_CORR(IE_LP)%TERMS_HEAD(0, ASYMP_TYPE_1)

            A_CORR(IE_RR)%A0=-(INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, 0))/&
                &Layer%Spherical_Layer%c_sigma/PI4    
            A_CORR(IE_RR)%A=C_ZERO

            CALL GET_ASYMPTOTICAL_AB(sigma3, a ,b)
            INCLUDE "include/Radial/Double/ASYMP_DOUBLE_INT_MATCH_SMOOTH_INC.F90"

            A_CORR(IE_LP)%TERMS=  -A_CORR(IE_LP)%TERMS/PI4/sigma
            A_CORR(IE_LT)%TERMS=  -A_CORR(IE_LT)%TERMS/PI4*iwm
            A_CORR(IE_LR)%TERMS=   A_CORR(IE_LR)%TERMS/PI4/sigma
            A_CORR(IE_RR)%TERMS=  -A_CORR(IE_RR)%TERMS/PI4/sigma

            A_CORR(IE_RR)%TERMS(:, ASYMP_TYPE_3:)=C_ZERO   !??

            CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(IE_RR))

        ENDASSOCIATE
    ENDFUNCTION


    ELEMENTAL SUBROUTINE FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT):: A_CORR
        COMPLEX(DP) :: v_end(0:2), q(3)
        REAL(DP) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0: SIZE(A_CORR%alpha)-1,0:2)
        INTEGER :: I, J
        IF (.NOT. ALLOCATED(A_CORR%alpha)) RETURN
        DO I=0, SIZE(A_CORR%alpha)-1
            V(:,:,I,0)=CALCULATE_ALL_ASYMPS([R_TWO], A_CORR%alpha(I))
            V(:,:,I,1)=CALCULATE_ALL_ASYMPS_DIFFS1([R_TWO], A_CORR%alpha(I))
            V(:,:,I,2)=CALCULATE_ALL_ASYMPS_DIFFS2([R_TWO], A_CORR%alpha(I))
        ENDDO


        v_end=C_ZERO
        IF (A_CORR%ASYMP_TYPE==IE_RR_ASYMP) v_end(0)=A_CORR%A0
        DO I=ASYMP_TYPE_0, ASYMP_TYPE_3
            DO J=0,3
                v_end=v_end+A_CORR%TERMS_HEAD(J, I)*V(1,I,J,:)
                v_end=v_end+A_CORR%TERMS(J, I)*V(1,I,J,:)
            ENDDO
        ENDDO

        q=GET_ASYMP_CORRECTORS(V,v_end)
        A_CORR%TERMS(0:1, ASYMP_TYPE_3)=A_CORR%TERMS(0:1, ASYMP_TYPE_3)-q(1:2)

    ENDSUBROUTINE

    PURE FUNCTION GET_ASYMP_CORRECTORS(V,s_end) RESULT(RES)
        REAL(DP), INTENT(IN) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        COMPLEX(DP), INTENT(IN) :: s_end(0:)
        COMPLEX(DP) :: RES(0:SIZE(s_end)-1)
        ASSOCIATE( a00=>V(1,ASYMP_TYPE_3, 0, 0), a01=>V(1,ASYMP_TYPE_3, 1, 0), &
                   a10=>V(1,ASYMP_TYPE_3, 0, 1), a11=>V(1,ASYMP_TYPE_3, 1, 1), &
                   a20=>V(1,ASYMP_TYPE_3, 0, 2), a21=>V(1,ASYMP_TYPE_3, 1, 2), &
                   b0=>s_end(0), b1=>s_end(1), b2=>s_end(2)&
                )

            RES(0)= -(a01*b1-a11*b0)/(a00*a11-a01*a10)
            RES(1) = (a00*b1-a10*b0)/(a00*a11-a01*a10)
            RES(2:)=C_ZERO
        ENDASSOCIATE
    ENDFUNCTION
    
  PURE FUNCTION GET_ASYMP_CORRECTORS2(V,s_end) RESULT(RES)
        REAL(DP), INTENT(IN) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        COMPLEX(DP), INTENT(IN) :: s_end(0:2)
        COMPLEX(DP) :: RES(0:2)
        ASSOCIATE( a00=>V(1,ASYMP_TYPE_3, 0, 0), a01=>V(1,ASYMP_TYPE_3, 1, 0), a02=>V(1,ASYMP_TYPE_2, 1, 0), &
                   a10=>V(1,ASYMP_TYPE_3, 0, 1), a11=>V(1,ASYMP_TYPE_3, 1, 1), a12=>V(1,ASYMP_TYPE_2, 1, 1), &
                   a20=>V(1,ASYMP_TYPE_3, 0, 2), a21=>V(1,ASYMP_TYPE_3, 1, 2), a22=>V(1,ASYMP_TYPE_2, 1, 2), &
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

    SUBROUTINE ZERIFY_CORRS(A_CORR, N)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT):: A_CORR(:)
        INTEGER, OPTIONAL, INTENT(IN) :: N

        INTEGER:: I
        DO I=1, SIZE(A_CORR)
            A_CORR(I)%ASYMP_TYPE=ASYMP_NO_ASYMP
            A_CORR(I)%A=C_ZERO
            A_CORR(I)%A0=C_ZERO
            A_CORR(I)%K_max=-1
            IF (PRESENT(N)) THEN

                ALLOCATE(A_CORR(I)%TERMS_HEAD(0:N, ASYMP_TYPE_MIN:ASYMP_TYPE_MAX))
                ALLOCATE(A_CORR(I)%TERMS(0:N, ASYMP_TYPE_MIN:ASYMP_TYPE_MAX))
                ALLOCATE(A_CORR(I)%alpha(0:N))

                A_CORR(I)%alpha=R_ZERO
                A_CORR(I)%TERMS=C_ZERO
                A_CORR(I)%TERMS_HEAD=C_ZERO

            ENDIF
        ENDDO

    ENDSUBROUTINE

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
            ENDDO

            A_CORR(RC_E_RR)%TERMS(:,ASYMP_TYPE_3:)=C_ZERO

            CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_LR))
            CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RL))
            CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_E_RR))
            CALL FIX_CORRECTORS_FOR_HALF_CIRCLE(A_CORR(RC_H_LR))
        ENDASSOCIATE
    ENDFUNCTION

    SUBROUTINE GET_ASYMPTOTICAL_AB(sigma, a, b)
        COMPLEX(DP), INTENT(IN) :: sigma(3)
        COMPLEX(DP), INTENT(OUT) :: a, b
        a=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        b=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
    ENDSUBROUTINE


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

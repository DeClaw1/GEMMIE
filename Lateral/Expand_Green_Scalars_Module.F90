MODULE  EXPAND_GREEN_SCALARS_MODULE  
    USE PRECISION_CONTROL_MODULE
    USE LEGENDRE_POLYNOMIALS
    USE SERIES_ASYMPTOTICS
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)
    INTEGER, PUBLIC, PARAMETER :: MAX_SPLINE_ORDER=3

    INTERFACE POL_HORNER1
        MODULE PROCEDURE SCALAR_POL_HORNER1
        MODULE PROCEDURE VECTOR_POL_HORNER1
    ENDINTERFACE

    INTERFACE POL_HORNER2
        MODULE PROCEDURE SCALAR_POL_HORNER2
        MODULE PROCEDURE VECTOR_POL_HORNER2
    ENDINTERFACE

    INTERFACE POL_HORNER3
        MODULE PROCEDURE SCALAR_POL_HORNER3
        MODULE PROCEDURE VECTOR_POL_HORNER3
    ENDINTERFACE

    INTERFACE POL_HORNER4
        MODULE PROCEDURE SCALAR_POL_HORNER4
        MODULE PROCEDURE VECTOR_POL_HORNER4
    ENDINTERFACE

    INTERFACE POL_HORNER5
        MODULE PROCEDURE SCALAR_POL_HORNER5
        MODULE PROCEDURE VECTOR_POL_HORNER5
    ENDINTERFACE

    INTERFACE GET_LEG_COEFFS_FOR_ASYMPTOTICS
        MODULE PROCEDURE GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_1
        MODULE PROCEDURE GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_VEC_S
    ENDINTERFACE

    INTERFACE FIX_FUNC_COEFFS_BY_DER_COEFFS
        MODULE PROCEDURE FIX_FUNC_COEFFS_BY_DER_COEFFS_CMPLX2
        MODULE PROCEDURE FIX_FUNC_COEFFS_BY_DER_COEFFS_REAL2
    ENDINTERFACE

    PUBLIC :: PROCESS_LEG_POLS_TYPE2
    PUBLIC :: GET_MATRIX_FOR_LOCAL_POLYNOMIAL


    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL
    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE


    PUBLIC :: POL_LEG3_TO_POL_MONOM2
    PUBLIC :: POL_LEG5_TO_POL_MONOM2
    PUBLIC :: POL_LEGS_TO_MONOMS

    PUBLIC :: POL_HORNER1, POL_HORNER2, POL_HORNER3 
    PUBLIC :: POL_HORNER4, POL_HORNER5 

    PUBLIC :: GET_P_WEIGHTS
    PUBLIC ::GET_LEG_COEFFS_FOR_ASYMPTOTICS

    PUBLIC :: GET_TRANSFORMATION_COEFFS
    PUBLIC :: FIX_FUNC_COEFFS_BY_DER_COEFFS

    PUBLIC :: GET_COEFFS_FOR_ANTID_WRT_SIN
    PUBLIC :: GET_INTEGRAL_WRT_SIN_OVER_INTERVAL
    PUBLIC :: ASYMP_1_ANITD_WRT_SIN_NEAR_ZERO
    PUBLIC :: CALCULATE_CORRECTORS_FOR_TRIG_INT

#ifdef use_lap
    PUBLIC :: LAP_INTEGRATION, LAP_DIFF, FIX_BY_LEG_EQ_FUNC
    PUBLIC ::  FIX_BY_LEG_EQ_DERIV1, FIX_BY_LEG_EQ_FUNC_SOB
#endif
CONTAINS


    FUNCTION PROCESS_LEG_POLS_TYPE2(z1, z2, N, Ns, N0) RESULT(C) !z1=1-x2, z2=1-x1 \eqref{calc_C}
        INTEGER,INTENT(IN)::N, Ns, N0
        REAL(DP),INTENT(IN)::z1,z2  
        REAL(DP)::C(N0:N,0:Ns)
        REAL(DP)::D(0:N, 0:Ns)
        REAL(DP)::PD2(2, 0:N+1)

        REAL(DP)::l,s,t1,t2,s2,l2,q,t3
        INTEGER::Jn,Js,K
        C=R_ZERO
        D=R_ZERO
        l=z2-z1
        l2=l/R_TWO
        s=R_TWO-(z2+z1)
        s2=s/R_TWO
        K=N+1
        PD2(1,0)=R_TWO/l
        PD2(2,0)=R_ZERO
        PD2(1,1)=s/l
        PD2(2,1)=R_ONE
        DO Jn=2,K
            PD2(:,Jn)=GET_NEXT_DELTA_POL(Jn,s2,l2,PD2(:,Jn-1),PD2(:,Jn-2))
        ENDDO

        IF (N0==0) C(0,0)=R_ONE

        DO Jn=1,N 
            C(Jn,0)=(PD2(2,Jn+1)-PD2(2,Jn-1))/(R_TWO*Jn+R_ONE)
            D(Jn,0)=PD2(2,Jn)/Jn
        ENDDO

        IF (Ns==0) RETURN

        q=l2
        DO Js=1,Ns
            C(Js,Js)=q!R_ONE
            D(Js,Js)=R_ZERO
            t3=(R_TWO*Js+R_ONE)/(R_TWO*Js-R_ONE)
            DO Jn=Js+1,N
                t2=R_ONE-R_ONE/Jn
                t1=R_ONE/(R_ONE+(Js+R_ONE)/Jn)
                D(Jn,Js)=GET_NEXT_DER_POL(Jn,C(Jn-1,Js),D(Jn-2,Js))
                C(Jn,Js)=(-t2*D(Jn-1,Js)+s2*D(Jn,Js)+l2*t3*D(Jn,Js-1))*t1
                !C(Jn,Js)=(-t2*D(Jn-1,Js)+s2*D(Jn,Js)+t3*D(Jn,Js-1))*t1
            ENDDO
            q=q*l2
        ENDDO
    ENDFUNCTION
#ifdef TRUNCATED_SERIES
#define calc_pow2
#endif
!#define calc_pow2
 PURE FUNCTION GET_TRANSFORMATION_COEFFS(z1, z2, N, Ns) RESULT(C)  !z1=1-x2, z2=1-x1 \eqref{calc_C}
        INTEGER,INTENT(IN)::N, Ns
        REAL(DP),INTENT(IN)::z1,z2 
        REAL(DP) :: C(0:N,0:Ns, 0:2) 
        REAL(DP)::PD2(2, 0:N+1)

        REAL(DP)::l,s,t1,t2,s2,l2,q,t3
        INTEGER::Jn,Js,K
        C=R_ZERO

        l=z2-z1
        l2=l/R_TWO
        s=R_TWO-(z2+z1)
        s2=s/R_TWO
        K=N+1
        PD2(1,0)=R_TWO/l
        PD2(2,0)=R_ZERO
        PD2(1,1)=s/l
        PD2(2,1)=R_ONE
        DO Jn=2,K
            PD2(:,Jn)=GET_NEXT_DELTA_POL(Jn,s2,l2,PD2(:,Jn-1),PD2(:,Jn-2))
        ENDDO

        C(0,0,0)=R_ONE

        DO Jn=1,N 
            C(Jn, 0, 0)=(PD2(2,Jn+1)-PD2(2,Jn-1))/(R_TWO*Jn+R_ONE)
        ENDDO
        DO Jn=1,N 
            C(Jn, 0, 1)=PD2(2,Jn)/Jn
        ENDDO
#ifdef calc_pow2
        DO Jn=2,N 
            C(Jn, 0, 2)=C(Jn-1,0,1)*(R_TWO*Jn-R_ONE)*(Jn-1)+C(Jn-2,0,2)
        ENDDO
#endif
        IF (Ns==0) RETURN

        q=l2
        DO Js=1, MIN(Ns, N)
            C(Js, Js, 0)=q
            C(Js, Js, 1)=R_ZERO
            t3=(R_TWO*Js+R_ONE)/(R_TWO*Js-R_ONE)
            DO Jn=Js+1,N
                t2=R_ONE-R_ONE/Jn
                t1=R_ONE/(R_ONE+(Js+R_ONE)/Jn)
                C(Jn, Js, 1)=GET_NEXT_DER_POL(Jn,C(Jn-1,Js,0), C(Jn-2,Js,1))
#ifdef calc_pow2
                C(Jn, Js, 2)=(R_TWO*Jn-R_ONE)*C(Jn-1,Js,1)*(Jn-1)+C(Jn-2,Js,2)
#endif
                C(Jn, Js, 0)=(-t2*C(Jn-1,Js,1)+s2*C(Jn,Js,1)+l2*t3*C(Jn,Js-1,1))*t1
            ENDDO
            q=q*l2
        ENDDO
        DO Js=0,Ns
            DO Jn=0,N
                C(Jn, Js, 1)=C(Jn, Js, 1)*Jn
            ENDDO
        ENDDO
    ENDFUNCTION


    SUBROUTINE GET_MATRIX_FOR_LOCAL_POLYNOMIAL(II, K,  Y0, A)
        INTEGER, INTENT(IN) :: II(2), K
        REAL(DP), INTENT(IN) :: Y0(0:)
        REAL(DP), INTENT(INOUT) :: A(0:,0:)
        REAL(DP) :: u1, u2, z1, z2, w1, w2, l2, lw2
        INTEGER :: Jn, Js
        u1=Y0(II(1))
        u2=Y0(II(2)+1)

        l2=(u2-u1)/R_TWO

        z1=Y0(K)
        z2=Y0(K+1)

        w1=(z1-u1)/l2
        w2=(z2-u1)/l2

        lw2=(z2-z1)/(u2-u1) 
        A=PROCESS_LEG_POLS_TYPE2(w1, w2, UBOUND(A,1), UBOUND(A,2), 0)
        DO Js=0, UBOUND(A,2)
            DO Jn=0, UBOUND(A,1)
                A(Jn, Js)=A(Jn, Js)*(R_TWO*Jn+R_ONE)/(R_TWO*Js+R_ONE)*lw2
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE GET_MATRIX_FOR_LOCAL_POLYNOMIAL2(II, K, Y0, v1, v2, A)
        INTEGER, INTENT(IN) :: II(2), K
        REAL(DP), INTENT(IN) :: Y0(0:)
        REAL(DP), INTENT(IN) :: v1, v2
        REAL(DP), INTENT(INOUT) :: A(0:,0:)
        REAL(DP) :: u1, u2, z1, z2, w1, w2, l2, lw2
        REAL(DP) :: Al(0:SIZE(A,1)-1,0:MINVAL(SHAPE(A))-1)
        REAL(DP) :: As(0:SIZE(A,2)-1,0:MINVAL(SHAPE(A))-1)
        INTEGER :: Jn, Js
        u1=Y0(II(1))
        u2=Y0(II(2)+1)

        l2=(u2-u1)/R_TWO


        w1=(v1-u1)/l2
        w2=(v2-u1)/l2

        z1=Y0(K)
        z2=Y0(K+1)

        w1=(z1-u1)/l2
        w2=(z2-u1)/l2
        lw2=(z2-z1)/(u2-u1) 
        Al=PROCESS_LEG_POLS_TYPE2(w1, w2, UBOUND(Al,1), UBOUND(Al,2), 0)
        As=PROCESS_LEG_POLS_TYPE2(w1, w2, UBOUND(As,1), UBOUND(As,2), 0)

        DO Js=0, UBOUND(A,2)
            DO Jn=0, UBOUND(A,1)
                A(Jn, Js)=A(Jn, Js)*(R_TWO*Jn+R_ONE)/(R_TWO*Js+R_ONE)*lw2
            ENDDO
        ENDDO
    ENDSUBROUTINE

   PURE FUNCTION GET_P_WEIGHTS(N, M) RESULT(P)
        USE GAUSS_INTEGRATION_MODULE
        INTEGER, INTENT(IN) :: N, M
        REAL (DP) :: X0(N), W0(N)
        REAL (DP) :: P(N, 0:  M)
        REAL (DP)  :: t
        INTEGER :: I
        CALL GET_GAUSS_WEIGHTS_NODES(X0, W0)
        P(:, 0 )=W0
        P(:, 1 )=X0*W0
        DO I=2, M
            t=R_ONE/I
            P(:, I)=(R_TWO-t)*X0*P(:,I-1)-(R_ONE-t)*P(:,I-2)
        ENDDO

        DO I=0, M
            P(:, I)=P(:,I)*(R_TWO*I+R_ONE)/R_TWO
        ENDDO

    ENDFUNCTION   

  PURE SUBROUTINE GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_1(P, y1, y2, s,  A)
        REAL (DP), INTENT(IN) :: P(1:, 0: )
        REAL(DP), INTENT(IN):: y1, y2, s
        REAL(DP), INTENT(INOUT) :: A(0:,1:,1:,0:)
        REAL(DP) :: ss(0:3)
        ss(0)=R_ZERO
        ss(1)=s
        ss(2)=-(s - R_TWO)*s
        ss(3)=s*(s**2-3.0_DP*s+3.0_DP)
        CALL GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_VEC_S(P, y1, y2, ss,  A)
    ENDSUBROUTINE

   PURE SUBROUTINE GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_VEC_S(P, y1, y2, ss,  A)
        USE GAUSS_INTEGRATION_MODULE
        REAL (DP), INTENT(IN) :: P(1:, 0: )
        REAL(DP), INTENT(IN):: y1, y2, ss(:)
        REAL(DP), INTENT(INOUT) :: A(1:, 0:, ASYMP_TYPE_MIN:, 0:)

        REAL (DP), DIMENSION(SIZE(P,1)) :: X0, W0, Y
        REAL (DP) :: F( SIZE(P,1), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL (DP) :: F1( SIZE(P,1), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
#ifdef calc_pow2
        REAL (DP) :: F2( SIZE(P,1), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
#endif
        INTEGER :: I, Js, K
        CALL GET_GAUSS_WEIGHTS_NODES(X0, W0)
        Y=(y2+y1)/R_TWO-X0*(y2-y1)/R_TWO
        A=R_ZERO
        DO Js=1, SIZE(ss)
            DO I=0, SIZE(P,2)-1
                DO K=ASYMP_TYPE_MIN, ASYMP_TYPE_MAX
                    F=CALCULATE_ALL_ASYMPS(Y,ss(Js))
                    A(Js,I,K,0)=DOT_PRODUCT(P(:, I),F(:,K))
                    F1=CALCULATE_ALL_ASYMPS_DIFFS1(Y,ss(Js))
                    A(Js,I,K,1)=DOT_PRODUCT(P(:, I),F1(:,K))
#ifdef calc_pow2
                    F2=CALCULATE_ALL_ASYMPS_DIFFS2(Y,ss(Js))
                    A(Js,I,K,2)=DOT_PRODUCT(P(:, I),F2(:,K))
#endif

                ENDDO
            ENDDO
        ENDDO


    ENDSUBROUTINE

    SUBROUTINE FIX_FUNC_COEFFS_BY_DER_COEFFS_CMPLX(y1,y2, B, A) 
        REAL(DP), INTENT(IN) :: y1, y2
        COMPLEX(DP), INTENT(IN) :: B(0:3)
        COMPLEX(DP), INTENT(INOUT) :: A(0:3)
        REAL(DP), PARAMETER :: FIX_THRESHOLD=1e-10_DP
        IF (ABS(A(2)/A(0))<FIX_THRESHOLD) &
            A(2)=-((-R_TWO*B(2)-7.0_DP*B(0))*(y2-y1)**2)/84.0_DP
        IF (ABS(A(3)/A(1))<FIX_THRESHOLD) &
            A(3)=-((-R_TWO*B(3)-3.0_DP*B(1))*(y2-y1)**2)/180.0_DP
    ENDSUBROUTINE

    SUBROUTINE FIX_FUNC_COEFFS_BY_DER_COEFFS_REAL(y1,y2, B, A) 
        REAL(DP), INTENT(IN) :: y1, y2
        REAL(DP), INTENT(IN) :: B(0:3)
        REAL(DP), INTENT(INOUT) :: A(0:3)
        REAL(DP), PARAMETER :: FIX_THRESHOLD=1e-12_DP
        IF (ABS(A(2)/A(0))<FIX_THRESHOLD) &
            A(2)=-((-R_TWO*B(2)-7.0_DP*B(0))*(y2-y1)**2)/84.0_DP
        IF (ABS(A(3)/A(1))<FIX_THRESHOLD) &
            A(3)=-((-R_TWO*B(3)-3.0_DP*B(1))*(y2-y1)**2)/180.0_DP
    ENDSUBROUTINE

    SUBROUTINE FIX_FUNC_COEFFS_BY_DER_COEFFS_REAL2(y1,y2, B, A) 
        REAL(DP), INTENT(IN) :: y1, y2
        REAL(DP), INTENT(IN) :: B(0:3)
        REAL(DP), INTENT(INOUT) :: A(0:3)
        REAL(DP) :: C(2:3)
        REAL(DP), PARAMETER :: FIX_THRESHOLD=1e-10_DP
        C(2)=-((-R_TWO*B(2)-7.0_DP*B(0))*(y2-y1)**2)/84.0_DP
        C(3)=-((-R_TWO*B(3)-3.0_DP*B(1))*(y2-y1)**2)/180.0_DP
        IF (ABS(A(2)) > ABS(C(2))) A(2)=C(2)
        IF (ABS(A(3)) > ABS(C(3))) A(3)=C(3)

    ENDSUBROUTINE

    SUBROUTINE FIX_FUNC_COEFFS_BY_DER_COEFFS_CMPLX2(y1,y2, B, A) 
        REAL(DP), INTENT(IN) :: y1, y2
        COMPLEX(DP), INTENT(IN) :: B(0:3)
        COMPLEX(DP), INTENT(INOUT) :: A(0:3)
        COMPLEX(DP) :: C(2:3)
        REAL(DP) :: A0(2), C0(2)
        REAL(DP), PARAMETER :: FIX_THRESHOLD=1e-10_DP
        C(2)=-((-R_TWO*B(2)-7.0_DP*B(0))*(y2-y1)**2)/84.0_DP
        C(3)=-((-R_TWO*B(3)-3.0_DP*B(1))*(y2-y1)**2)/180.0_DP
        A0=TRANSFER(A(2),A0)
        C0=TRANSFER(C(2),C0)
        IF (ABS(A0(1)) > ABS(C0(1))) A0(1)=C0(1)
        IF (ABS(A0(2)) > ABS(C0(2))) A0(2)=C0(2)

        A(2)=TRANSFER(A0,A(2))

        A0=TRANSFER(A(3),A0)
        C0=TRANSFER(C(3),C0)
        IF (ABS(A0(1)) > ABS(C0(1))) A0(1)=C0(1)
        IF (ABS(A0(2)) > ABS(C0(2))) A0(2)=C0(2)

        A(3)=TRANSFER(A0,A(3))
    ENDSUBROUTINE


    FUNCTION ASYMP_1_ANITD_WRT_SIN_NEAR_ZERO(y2) RESULT(RES)
        REAL(DP), INTENT(IN):: y2
        REAL(DP) :: RES
        RES=1.1972358529208212e+0_DP*SQRT(y2)-&
            7.071067811865475e-1_DP*SQRT(y2)*log(y2)
    ENDFUNCTION

    FUNCTION GET_COEFFS_FOR_ANTID_WRT_SIN(A,y1,y2) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: A(0:3)
        REAL(DP), INTENT(IN) :: y1, y2
        COMPLEX(DP) :: RES(0:3)
        REAL(DP) :: y22, g

        y22=SQRT(y2)
        g=SQRT(y1)/y22

        RES(0) = (1.5873015873015872E-3_DP*(1.E+0_DP*g*(1.E&
            &+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP&
            &*((-A(0)*1.48492424049175E+2_DP)-A(1)*2.9698484809834996E+1_DP&
            &+A(2)*4.2426406871192845E+0_DP-1.414213562373095E+0_DP*A(3))&
            &*g-A(0)*5.939696961966999E+2_DP-A(1)*1.1879393923933998E+2_DP+A(2)&
            &*1.697056274847714E+1_DP-A(3)*5.65685424949238E+0_DP)-A(0)&
            &*5.939696961966999E+2_DP-A(1)*2.3758787847867996E+2_DP+A(2)&
            &*6.788225099390855E+1_DP-A(3)*3.9597979746446665E+1_DP)+A(0)*2.9698484809834996E&
            &+2_DP+A(3)*1.6687720036002524E+2_DP-A(2)&
            &*1.103086578651014E+2_DP-A(1)*5.939696961966999E+1_DP)+A(0)*7.424621202458749E+2_DP&
            &+A(1)*2.6728636328851496E+2_DP-A(3)*1.8526197667087546E&
            &+2_DP-A(2)*7.212489168102785E+1_DP)+A(0)*2.9698484809834996E+2_DP+A(1)&
            &*1.7819090885900998E+2_DP+A(2)*9.333809511662426E+1_DP+A(3)&
            &*6.505382386916236E+1_DP)*y22)/(g+1.E+0_DP)**4
        RES(1) = (8.658008658008658E-4_DP*(1.E+0_DP*g*(1.E&
            &+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E&
            &+0_DP*(A(0)*3.2668333290818496E+2_DP-A(2)&
            &*4.666904755831213E+1_DP-A(1)*4.666904755831213E+1_DP+A(3)*9.899494936611666E+0_DP)&
            &*g+A(0)*1.6334166645409248E+3_DP-A(2)*2.3334523779156066E&
            &+2_DP-A(1)*2.3334523779156066E+2_DP+A(3)*4.949747468305833E+1_DP)&
            &+A(0)*2.286783330357295E+3_DP-A(2)*7.000357133746821E+2_DP+A(3)*2.729432175380073E&
            &+2_DP+A(1)*4.666904755831213E+1_DP)-A(3)*6.646803743153546E&
            &+2_DP+A(1)*4.666904755831214E+2_DP)-A(0)*2.286783330357295E&
            &+3_DP+A(2)*7.000357133746821E+2_DP+A(3)*2.729432175380073E&
            &+2_DP+A(1)*4.666904755831213E+1_DP)-A(0)*1.6334166645409248E&
            &+3_DP+A(2)*2.3334523779156066E+2_DP-A(1)*2.3334523779156066E+2_DP&
            &+A(3)*4.949747468305833E+1_DP)-A(0)*3.2668333290818496E+2_DP&
            &+A(2)*4.666904755831213E+1_DP-A(1)*4.666904755831213E+1_DP+A(3)&
            &*9.899494936611666E+0_DP)*y22)/(g+1.E+0_DP)**5
        RES(2) = (1.1100011100011101E-4_DP*(1.E+0_DP*g*(1.E&
            &+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g&
            &*(1.E+0_DP*(A(1)*1.0111626970967628E+3_DP-A(0)&
            &*6.066976182580578E+2_DP-A(3)*2.8991378028648446E+2_DP-A(2)*1.6546298679765212E+2_DP)&
            &*g+A(1)*6.066976182580578E+3_DP-A(0)&
            &*3.640185709548347E+3_DP-A(3)*1.7394826817189069E+3_DP-A(2)*9.927779207859126E&
            &+2_DP)+A(1)*8.898231734451514E+3_DP-A(3)&
            &*6.658117451652531E+3_DP-A(0)*2.4267904730322312E+3_DP+A(2)*1.5443212101114198E&
            &+3_DP)+A(0)*6.673673800838635E+3_DP+A(1)*3.842418248967699E+3_DP&
            &+A(3)*1.579676549170747E+3_DP-A(2)*3.8608030252785497E+2_DP)&
            &+A(0)*6.673673800838635E+3_DP-A(1)*3.842418248967699E+3_DP-A(3)&
            &*1.579676549170747E+3_DP-A(2)*3.8608030252785497E+2_DP)-A(1)*8.898231734451514E&
            &+3_DP+A(3)*6.658117451652531E+3_DP-A(0)*2.4267904730322312E&
            &+3_DP+A(2)*1.5443212101114198E+3_DP)-A(1)&
            &*6.066976182580578E+3_DP-A(0)*3.640185709548347E+3_DP+A(3)&
            &*1.7394826817189069E+3_DP-A(2)*9.927779207859126E+2_DP)-A(1)&
            &*1.0111626970967628E+3_DP-A(0)*6.066976182580578E+2_DP+A(3)*2.8991378028648446E&
            &+2_DP-A(2)*1.6546298679765212E+2_DP)*y22)/(g+1.E+0_DP)**6
        RES(3) = (1.554001554001554E-4_DP*(1.E+0_DP*g*(1.E&
            &+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E&
            &+0_DP*g*(1.E+0_DP*(A(2)*4.398204178980326E&
            &+2_DP-A(1)*2.3900209204105308E+2_DP+A(0)*2.0223253941935262E&
            &+2_DP-A(3)*6.929646455628167E+1_DP)*g+A(2)*3.078742925286228E+3_DP-A(1)&
            &*1.6730146442873714E+3_DP+A(0)*1.4156277759354682E+3_DP-A(3)&
            &*4.8507525189397155E+2_DP)+A(2)*5.127938377164842E+3_DP+A(3)&
            &*1.428355697996826E+3_DP-A(1)*5.515432893255071E+2_DP-A(0)*4.0446507883870525E&
            &+2_DP)+A(2)*7.870098474606274E+3_DP-A(0)&
            &*4.246883327806405E+3_DP-A(3)*3.474722722750695E+3_DP+A(1)*1.6730146442873714E&
            &+3_DP)+A(3)*5.201477482408243E+3_DP+A(1)&
            &*1.5810907627331203E+3_DP)-A(2)*7.870098474606274E+3_DP+A(0)*4.246883327806405E&
            &+3_DP-A(3)*3.474722722750695E+3_DP+A(1)*1.6730146442873714E+3_DP)-A(2)&
            &*5.127938377164842E+3_DP+A(3)*1.428355697996826E+3_DP-A(1)*5.515432893255071E&
            &+2_DP+A(0)*4.0446507883870525E+2_DP)-A(2)&
            &*3.078742925286228E+3_DP-A(1)*1.6730146442873714E+3_DP-A(0)&
            &*1.4156277759354682E+3_DP-A(3)*4.8507525189397155E+2_DP)-A(2)&
            &*4.398204178980326E+2_DP-A(1)*2.3900209204105308E+2_DP-A(0)&
            &*2.0223253941935262E+2_DP-A(3)*6.929646455628167E+1_DP)*y22)/(g+1.E+0_DP)**7

    ENDFUNCTION


    FUNCTION GET_INTEGRAL_WRT_SIN_OVER_INTERVAL(A,y1,y2) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: A(0:3)
        REAL(DP), INTENT(IN) :: y1, y2
        COMPLEX(DP) :: RES
        REAL(DP) :: y22, g

        y22=SQRT(y2)
        g=SQRT(y1)/y22 

        RES = (6.734350297014737E-3_DP*(g-1.E&
            &+0_DP)*((-A(0)*1.0500000000000001E+2_DP*g**3)+A(1)*3.5E+1_DP*g&
            &**3-A(2)*2.1000000000000002E+1_DP*g**3+A(3)*1.5E+1_DP*g**3-A(0)*3.15E+2_DP*g&
            &**2-A(3)*4.5E+1_DP*g**2+A(1)*3.5E+1_DP*g**2+A(2)&
            &*2.1000000000000002E+1_DP*g**2-A(0)*3.15E+2_DP*g+A(3)*4.5E+1_DP*g-A(1)*3.5E+1_DP&
            &*g+A(2)*2.1000000000000002E+1_DP*g-A(0)&
            &*1.0500000000000001E+2_DP-A(1)*3.5E+1_DP-A(2)*2.1000000000000002E+1_DP-A(3)&
            &*1.5E+1_DP)*y22)/(g+1.E+0_DP)**3
    ENDFUNCTION

#define trig 5
    
    FUNCTION CALCULATE_CORRECTORS_FOR_TRIG_INT(a, y1, y2) RESULT(RES) 
        REAL(DP), INTENT(IN) :: a, y1, y2
        REAL(DP) :: RES(0:3)
        REAL(DP), PARAMETER :: S_THRESHOLD=R_TWO*SIN(PI/12.0_DP)**2
        REAL(DP) :: s1, s2, l, b, ssqrt, s12, s22
        l=y2-y1
        s12=DIM(y1, a)
        s22=DIM(y2, a)
        IF (s22> S_THRESHOLD ) THEN
            RES=R_ZERO
            RETURN
        ENDIF
        s1=SQRT(s12)
        s2=SQRT(s22)
        ssqrt=s1+s2
#if trig==19
        INCLUDE "include/Lateral/expand/trig_int_corr_0_19.F90"
#endif
#if trig==5
        INCLUDE "include/Lateral/expand/trig_int_corr_0_5.F90"
#endif
    ENDFUNCTION


    PURE FUNCTION POL_LEG3_TO_POL_MONOM2(A, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3)
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(0:3)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        RES(0) = g*(g*(A(3)*2.E+1_DP*g+A(3)*3.E+1_DP+A(2)&
            &*6.E+0_DP)+A(3)*1.2E+1_DP+A(2)*6.E+0_DP+A(1)*2.E+0_DP)+A(3)+A(2)+A(1)+A(0)
        RES(1) = (g*((-A(3)*6.E+1_DP*g)-A(3)*6.E&
            &+1_DP-A(2)*1.2E+1_DP)-A(3)*1.2E+1_DP-A(2)*6.E+0_DP-A(1)*2.E+0_DP)/l
        RES(2) = (A(3)*6.E+1_DP*g+A(3)*3.E+1_DP+A(2)*6.E+0_DP)/l**2
        RES(3) = -(A(3)*2.E+1_DP)/l**3
    ENDFUNCTION
#ifdef use_lap
    PURE FUNCTION LAP_DIFF(A, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3)
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(0:3)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l

        RES(0) = (-2.E+0_DP*A(3)*g**2*l)-A(1)*2.E+0_DP*g*&
            &*2*l-2.E+0_DP*A(3)*g*l+A(2)*2.E+0_DP*g*l-A(1)*2.E+0_DP*g*l+A(0)*2.E&
            &+0_DP*g*l-1.E+0_DP*A(3)*l+1.E+0_DP*A(2)*l-A(1)*1.E+0_DP*l&
            &+A(0)*1.E+0_DP*l+A(3)*4.E+0_DP*g+A(1)*4.E+0_DP*g+2.E+0_DP&
            &*A(3)-A(2)*2.E+0_DP+A(1)*2.E+0_DP-A(0)*2.E+0_DP
        RES(1) = (-A(2)*6.E+0_DP*g**2*l)+A(3)*6.E+0_DP*g&
            &*l-A(2)*6.E+0_DP*g*l+A(1)*4.E+0_DP*g*l+A(3)*3.E&
            &+0_DP*l-A(2)*2.7999999999999997E+0_DP*l+A(1)*2.E+0_DP*l-A(0)*1.E+0_DP*l+A(2)&
            &*1.2E+1_DP*g-A(3)*6.E+0_DP+A(2)*6.E+0_DP-A(1)*4.E+0_DP
        RES(2) = (-A(3)*1.E+1_DP*g**2*l)-A(3)*1.E+1_DP*g*l&
            &+A(2)*6.E+0_DP*g*l-A(3)*4.5714285714285713E+0_DP*l+A(2)*3.E&
            &+0_DP*l-A(1)*1.E+0_DP*l+A(3)*2.E+1_DP*g+A(3)*1.E+1_DP-A(2)*6.E+0_DP
        RES(3) = A(3)*8.E+0_DP*g*l+A(3)*4.E+0_DP*l-1.2E&
            &+0_DP*A(2)*l-A(3)*8.E+0_DP


    ENDFUNCTION

    PURE FUNCTION FIX_BY_LEG_EQ(A, B, W, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3), B(0:3)
        REAL(DP), INTENT(IN) :: W
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(1:4)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        INCLUDE "include/Lateral/lap_stab"
    ENDFUNCTION

    PURE FUNCTION FIX_BY_LEG_EQ_FUNC(A, B, W, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3), B(0:3)
        REAL(DP), INTENT(IN) :: W
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(1:4)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        INCLUDE "include/Lateral/lap_stab0"
    ENDFUNCTION

    PURE FUNCTION FIX_BY_LEG_EQ_FUNC_SOB(A, B, W, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3), B(0:3)
        REAL(DP), INTENT(IN) :: W
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(1:4)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        INCLUDE "include/Lateral/lap_stab_sob0"
    ENDFUNCTION

    PURE FUNCTION FIX_BY_LEG_EQ_DERIV1(A, B, W, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3), B(0:3)
        REAL(DP), INTENT(IN) :: W
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(1:4)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        INCLUDE "include/Lateral/lap_stab1"
    ENDFUNCTION

    PURE FUNCTION LAP_INTEGRATION(B, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::B(0:3)
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(1:4)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l

        RES(1) = (1.E+0_DP*(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP&
            &*g*(B(3)*4.2E+2_DP*g+B(3)*1.26E+3_DP+B(2)*3.36E+2_DP)+B(3)&
            &*1.452E+3_DP+B(2)*8.4E+2_DP+B(1)*2.52E+2_DP)+B(3)*8.04E&
            &+2_DP+B(2)*7.559999999999999E+2_DP+B(1)*5.04E+2_DP+B(0)*3.36E+2_DP)&
            &+B(0)*5.04E+2_DP+B(1)*3.76E+2_DP+B(2)*2.94E+2_DP&
            &+B(3)*2.1600000000000003E+2_DP)+B(0)*2.0600000000000002E+2_DP+B(1)*1.24E&
            &+2_DP+B(2)*5.599999999999999E+1_DP+B(3)*2.4E+1_DP)+B(0)*1.9E+1_DP+B(1)&
            &*1.3E+1_DP+B(2)*7.E+0_DP+B(3)*3.E+0_DP)*l+1.E+0_DP*g*(1.E+0_DP&
            &*g*(1.E+0_DP*g*(1.E+0_DP*g*((-B(3)*2.52E+3_DP*g)-B(3)&
            &*6.3E+3_DP-B(2)*1.6799999999999998E+3_DP)-B(3)*5.808E+3_DP-B(2)&
            &*3.36E+3_DP-B(1)*1.008E+3_DP)-B(3)*2.412E+3_DP-B(2)&
            &*2.268E+3_DP-B(1)*1.5119999999999997E+3_DP-B(0)*1.008E+3_DP)-B(0)*1.008E&
            &+3_DP-B(1)*7.52E+2_DP-B(2)*5.88E+2_DP-B(3)&
            &*4.3200000000000005E+2_DP)-B(0)*2.0600000000000002E+2_DP-B(1)*1.24E&
            &+2_DP-B(2)*5.599999999999999E+1_DP-B(3)*2.4E+1_DP)+1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP&
            &*g*(B(3)*5.04E+3_DP*g+B(3)*1.008E+4_DP+B(2)&
            &*2.6880000000000004E+3_DP)+B(3)*6.704E+3_DP+B(2)*4.032E+3_DP+B(1)&
            &*1.3440000000000002E+3_DP)+B(3)*1.6640000000000002E+3_DP+B(2)&
            &*1.6240000000000002E+3_DP+B(1)*1.3440000000000002E+3_DP+B(0)*1.3440000000000002E&
            &+3_DP)+B(0)*6.72E+2_DP+B(1)*3.64E+2_DP+B(2)*1.3999999999999999E&
            &+2_DP+B(3)*6.4E+1_DP)+1.E+0_DP*g*(1.E+0_DP*g*((-B(3)*3.36E&
            &+3_DP*g)-B(3)*5.04E+3_DP-B(2)&
            &*1.3440000000000002E+3_DP)-B(3)*1.7919999999999997E+3_DP-B(2)*1.3440000000000002E+3_DP-B(1)&
            &*6.72E+2_DP)-B(0)*6.72E+2_DP-B(1)*3.36E+2_DP-B(2)&
            &*1.1199999999999999E+2_DP-B(3)*5.599999999999999E+1_DP))/(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*l*(1.E+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(4.2E&
            &+2_DP*g+8.4E+2_DP)+5.4E+2_DP)+1.2E+2_DP)+6.E+0_DP)*l+1.E+0_DP&
            &*g*(1.E+0_DP*g*((-1.6799999999999998E&
            &+3_DP*g)-2.52E+3_DP)-1.0800000000000001E+3_DP)-1.2E+2_DP)+1.E+0_DP*g*(3.36E+3_DP&
            &*g+3.36E+3_DP)+7.2E+2_DP)-3.36E+3_DP&
            &*g-1.6799999999999998E+3_DP)+1.3440000000000002E+3_DP)
        RES(2) = (1.E+0_DP*(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(B(3)*7.E&
            &+2_DP*g+B(3)*1.75E+3_DP+B(2)*5.6E+2_DP)+B(3)*1.58E&
            &+3_DP+B(2)*1.1200000000000002E+3_DP+B(1)*4.2E+2_DP)+B(2)&
            &*7.979999999999999E+2_DP+B(1)*6.3E+2_DP+B(3)*6.2E+2_DP+B(0)*2.1000000000000002E&
            &+2_DP)+B(1)*2.8600000000000003E+2_DP+B(2)*2.38E&
            &+2_DP+B(0)*2.1000000000000002E+2_DP+B(3)*1.1599999999999999E+2_DP)+B(1)*3.8E&
            &+1_DP+B(0)*3.8E+1_DP+B(2)*2.7999999999999997E+1_DP+B(3)*1.3E+1_DP)&
            &*l+1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*((-B(3)*3.5E+3_DP&
            &*g)-B(3)*7.E+3_DP-B(2)*2.24E+3_DP)-B(3)*4.74E+3_DP-B(2)&
            &*3.36E+3_DP-B(1)*1.26E+3_DP)-B(2)*1.596E+3_DP-B(1)*1.26E+3_DP-B(3)&
            &*1.24E+3_DP-B(0)*4.2E+2_DP)-B(1)*2.8600000000000003E+2_DP-B(2)&
            &*2.38E+2_DP-B(0)*2.1000000000000002E+2_DP-B(3)*1.1599999999999999E&
            &+2_DP)+1.E+0_DP*g*(1.E+0_DP*g*(B(3)*5.6E+3_DP*g+B(3)*8.4E+3_DP&
            &+B(2)*2.8E+3_DP)+B(3)*3.44E+3_DP+B(2)*2.8E+3_DP&
            &+B(1)*1.3999999999999999E+3_DP)+B(1)*7.E+2_DP+B(2)*6.44E+2_DP+B(3)*3.2E+2_DP&
            &+B(0)*2.8E+2_DP)+1.E+0_DP*g*((-B(3)*2.8E+3_DP*g)-B(3)&
            &*2.8E+3_DP-B(2)*1.1200000000000002E+3_DP)-B(2)*5.6E+2_DP-B(1)*5.6E&
            &+2_DP-B(3)*2.8E+2_DP))/(1.E+0_DP*l*(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(7.E+2_DP&
            &*g+1.3999999999999999E+3_DP)+9.E+2_DP)+2.E+2_DP)+1.E+1_DP)*l+1.E+0_DP*g&
            &*(1.E+0_DP*g*((-2.8E+3_DP*g)-4.2E+3_DP)-1.8E+3_DP)-2.E+2_DP)+1.E&
            &+0_DP*g*(5.6E+3_DP*g+5.6E+3_DP)+1.2E+3_DP)-5.6E+3_DP&
            &*g-2.8E+3_DP)+2.24E+3_DP)
        RES(3) = (1.E+0_DP*(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(B(3)*2.1000000000000002E&
            &+2_DP*g+B(3)*4.2E+2_DP+B(2)*1.68E+2_DP)+B(3)*3.06E+2_DP&
            &+B(2)*2.52E+2_DP+B(1)*5.599999999999999E+1_DP)+B(2)&
            &*1.1199999999999999E+2_DP+B(3)*9.6E+1_DP+B(1)*5.599999999999999E&
            &+1_DP+B(0)*2.7999999999999997E+1_DP)+B(2)*1.3999999999999999E&
            &+1_DP+B(1)*1.3999999999999999E+1_DP+B(0)*1.3999999999999999E+1_DP+B(3)*9.E+0_DP)&
            &*l+1.E+0_DP*g*(1.E+0_DP*g*((-B(3)*8.4E+2_DP*g)-B(3)&
            &*1.26E+3_DP-B(2)*5.04E+2_DP)-B(3)*6.12E+2_DP-B(2)&
            &*5.04E+2_DP-B(1)*1.1199999999999999E+2_DP)-B(2)*1.1199999999999999E+2_DP-B(3)&
            &*9.6E+1_DP-B(1)*5.599999999999999E+1_DP-B(0)*2.7999999999999997E&
            &+1_DP)+1.E+0_DP*g*(B(3)*1.1200000000000002E+3_DP*g&
            &+B(3)*1.1200000000000002E+3_DP+B(2)*5.6E+2_DP)+B(3)*2.9600000000000004E+2_DP&
            &+B(2)*2.8E+2_DP+B(1)*5.599999999999999E+1_DP)-B(3)*5.6E+2_DP&
            &*g-B(3)*2.8E+2_DP-B(2)*2.2399999999999998E+2_DP))/(1.E+0_DP*l*(1.E&
            &+0_DP*l*(1.E+0_DP*l*(1.E+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP&
            &*g*(4.2E+2_DP*g+8.4E+2_DP)+5.4E+2_DP)+1.2E+2_DP)+6.E+0_DP)&
            &*l+1.E+0_DP*g*(1.E+0_DP*g*((-1.6799999999999998E&
            &+3_DP*g)-2.52E+3_DP)-1.0800000000000001E+3_DP)-1.2E+2_DP)+1.E+0_DP*g*(3.36E&
            &+3_DP*g+3.36E+3_DP)+7.2E+2_DP)-3.36E+3_DP&
            &*g-1.6799999999999998E+3_DP)+1.3440000000000002E+3_DP)
        RES(4) = (1.E+0_DP*(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(B(3)*1.3999999999999999E+2_DP&
            &*g+B(3)*2.1000000000000002E+2_DP+B(2)*4.2000000000000004E&
            &+1_DP)+B(3)*8.400000000000001E+1_DP+B(2)*4.2000000000000004E&
            &+1_DP+B(1)*1.3999999999999999E+1_DP)+B(3)*7.E+0_DP+B(2)*7.E+0_DP+B(1)*7.E&
            &+0_DP+B(0)*7.E+0_DP)*l+1.E+0_DP*g*((-B(3)*4.2E+2_DP&
            &*g)-B(3)*4.2E+2_DP-B(2)*8.400000000000001E+1_DP)-B(3)&
            &*8.400000000000001E+1_DP-B(2)*4.2000000000000004E+1_DP-B(1)*1.3999999999999999E+1_DP)&
            &+B(3)*5.6E+2_DP*g+B(3)*2.8E+2_DP+B(2)*5.599999999999999E&
            &+1_DP)-B(3)*2.8E+2_DP))/(1.E+0_DP*l*(1.E+0_DP*l*(1.E+0_DP*l*(1.E&
            &+0_DP*(1.E+0_DP*g*(1.E+0_DP*g*(1.E+0_DP*g*(7.E+2_DP&
            &*g+1.3999999999999999E+3_DP)+9.E+2_DP)+2.E+2_DP)+1.E+1_DP)*l+1.E+0_DP*g&
            &*(1.E+0_DP*g*((-2.8E+3_DP*g)-4.2E+3_DP)-1.8E+3_DP)-2.E+2_DP)&
            &+1.E+0_DP*g*(5.6E+3_DP*g+5.6E+3_DP)+1.2E+3_DP)-5.6E+3_DP&
            &*g-2.8E+3_DP)+2.24E+3_DP)

    ENDFUNCTION
#endif
    PURE SUBROUTINE POL_LEGS_TO_MONOMS(A, y1, y2, B0, B1, B2) 
        COMPLEX(DP),INTENT(IN)::A(0:3)
        COMPLEX(DP),INTENT(OUT)::B0(0:3), B1(0:2), B2(0:1)
        REAL(DP),INTENT(IN)::y1, y2
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        B0(0) = g*(g*(A(3)*2.E+1_DP*g+A(3)*3.E+1_DP+A(2)&
            &*6.E+0_DP)+A(3)*1.2E+1_DP+A(2)*6.E+0_DP+A(1)*2.E+0_DP)+A(3)+A(2)+A(1)+A(0)
        B0(1) = (g*((-A(3)*6.E+1_DP*g)-A(3)*6.E&
            &+1_DP-A(2)*1.2E+1_DP)-A(3)*1.2E+1_DP-A(2)*6.E+0_DP-A(1)*2.E+0_DP)/l
        B0(2) = (A(3)*6.E+1_DP*g+A(3)*3.E+1_DP+A(2)*6.E+0_DP)/l**2
        B0(3) = -(A(3)*2.E+1_DP)/l**3

        B1(0) = (g*(60.0_DP*A(3)*g+60.0_DP*A(3)+12.0_DP*A(2))+12.0_DP*A(3)+6.0_DP*A(2)+2.0_DP*A(1))/l

        B1(1) =((-120.0_DP*A(3)*g)-60.0_DP*A(3)-12.0_DP*A(2))/l**2
        B1(2) =(60.0_DP*A(3))/l**3

        B2(0) = (120.0_DP*A(3)*g+60.0_DP*A(3)+12.0_DP*A(2))/l**2
        B2(1) = -(120.0_DP*A(3))/l**3

    ENDSUBROUTINE




    PURE FUNCTION POL_LEG5_TO_POL_MONOM2(A, y1, y2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:5)
        REAL(DP),INTENT(IN)::y1, y2
        COMPLEX(DP)::RES(0:5)
        REAL(DP)::l, g
        l=y2-y1
        g=y1/l
        RES(0) = g*(g*(g*(g*(252.0_DP*A(5)*g+630.0_DP*A(5)+70.0_DP*A(4))+560.0_DP*A(5)+140.0_DP*A(&
            &4)+20.0_DP*A(3))+210.0_DP*A(5)+90.0_DP*A(4)+30.0_DP*A(3)+6.0_DP*A(2))+30.0_DP*A(5)+20.0_DP*A(4)+12.0_DP*A&
            &(3)+6.0_DP*A(2)+2.0_DP*A(1))+A(5)+A(4)+A(3)+A(2)+A(1)+A(0)
        RES(1) = (g*(g*(g*((-1260.0_DP*A(5)*g)-2520.0_DP*A(5)-280.0_DP*A(4))-1680.0_DP*A(5)-4&
            &20.0_DP*A(4)-60.0_DP*A(3))-420.0_DP*A(5)-180.0_DP*A(4)-60.0_DP*A(3)-12.0_DP*A(2))-30.0_DP*A(5)-20.0_DP*A(&
            &4)-12.0_DP*A(3)-6.0_DP*A(2)-2.0_DP*A(1))/l
        RES(2) = (g*(g*(2520.0_DP*A(5)*g+3780.0_DP*A(5)+420.0_DP*A(4))+1680.0_DP*A(5)+420.0_DP*A(4&
            &)+60.0_DP*A(3))+210.0_DP*A(5)+90.0_DP*A(4)+30.0_DP*A(3)+6.0_DP*A(2))/l**2
        RES(3) = (g*((-2520.0_DP*A(5)*g)-2520.0_DP*A(5)-280.0_DP*A(4))-560.0_DP*A(5)-140.0_DP*A(4)&
            &-20.0_DP*A(3))/l**3
        RES(4) = (1260.0_DP*A(5)*g+630.0_DP*A(5)+70.0_DP*A(4))/l**4
        RES(5) = -(252.0_DP*A(5))/l**5
    ENDFUNCTION

    PURE FUNCTION SCALAR_POL_HORNER1(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(1:2)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*A(2)+A(1)
    ENDFUNCTION

    PURE FUNCTION VECTOR_POL_HORNER1(Na, A, x) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        COMPLEX(DP),INTENT(IN)::A(1:2, Na)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES(Na)
        COMPLEX(DP)::y
        INTEGER:: I
        y=x
        DO I=1, Na
            RES(I)=y*A(2, I)+A(1, I)
        ENDDO
    ENDFUNCTION


    PURE FUNCTION SCALAR_POL_HORNER2(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(1:3)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*(A(3)*y+A(2))+A(1)
    ENDFUNCTION

    PURE FUNCTION VECTOR_POL_HORNER2(Na, A, x) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        COMPLEX(DP),INTENT(IN)::A(1:3, Na)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES(Na)
        COMPLEX(DP)::y
        INTEGER:: I
        y=x
        DO I=1, Na
            RES(I)=y*(A(3, I)*y+A(2, I))+A(1, I)
        ENDDO
    ENDFUNCTION


    PURE FUNCTION SCALAR_POL_HORNER3(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*(y*(A(3)*y+A(2))+A(1))+A(0)
    ENDFUNCTION

    PURE FUNCTION VECTOR_POL_HORNER3(Na, A, x) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        COMPLEX(DP),INTENT(IN)::A(0:3, Na)
        REAL(DP), INTENT(IN)::x
        COMPLEX(DP)::RES(Na)
        COMPLEX(DP)::y
        INTEGER :: I
        y=x
        DO I=1, Na
            RES(I) = y*(y*(A(3, I)*y+A( 2, I))+A(1, I))+A(0, I)
        ENDDO
    ENDFUNCTION 

    PURE FUNCTION SCALAR_POL_HORNER4(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*(y*(y*(A(4)*y+A(3))+A(2))+A(1))+A(0)
    ENDFUNCTION

    PURE FUNCTION VECTOR_POL_HORNER4(Na, A, x) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        COMPLEX(DP),INTENT(IN)::A(0:4, Na)
        REAL(DP), INTENT(IN)::x
        COMPLEX(DP)::RES(Na)
        COMPLEX(DP)::y
        INTEGER :: I
        y=x
        DO I=1, Na
            RES(I) = y*(y*(y*(A(4, I)*y+A(3, I))+A(2, I))+A(1, I))+A(0, I)
        ENDDO
    ENDFUNCTION 

    PURE FUNCTION SCALAR_POL_HORNER5(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*(y*(y*(y*(A(5)*y+A(4))+A(3))+A(2))+A(1))+A(0)
    ENDFUNCTION

    PURE FUNCTION VECTOR_POL_HORNER5(Na, A, x) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        COMPLEX(DP),INTENT(IN)::A(0:5, Na)
        REAL(DP), INTENT(IN)::x
        COMPLEX(DP)::RES(Na)
        COMPLEX(DP)::y
        INTEGER :: I
        y=x
        DO I=1, Na
            RES(I) = y*(y*(y*(y*(A(5, I)*y+A(4, I))+A(3, I))+A(2, I))+A(1, I))+A(0, I)
        ENDDO
    ENDFUNCTION 

    PURE FUNCTION VECTOR_POL_HORNER3_1(Na, A, x) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        COMPLEX(DP),INTENT(IN)::A(Na, 0:3)
        REAL(DP), INTENT(IN)::x
        COMPLEX(DP)::RES(Na)
        COMPLEX(DP)::y
        INTEGER :: I
        y=x
        DO I=1, Na
            RES(I) = y*(y*(A(I, 3)*y+A(I, 2))+A(I, 1))+A(I, 0)
        ENDDO
    ENDFUNCTION 

ENDMODULE  EXPAND_GREEN_SCALARS_MODULE

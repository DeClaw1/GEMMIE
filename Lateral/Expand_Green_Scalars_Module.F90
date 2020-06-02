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
    PUBLIC :: EXPAND_ACOS_DIFF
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
#ifdef first_harmonics
#define calc_pow2
#endif
    FUNCTION GET_TRANSFORMATION_COEFFS(z1, z2, N, Ns) RESULT(C)  !z1=1-x2, z2=1-x1 \eqref{calc_C}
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
        DO Js=1,Ns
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

    FUNCTION GET_P_WEIGHTS(N, M) RESULT(P)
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

    SUBROUTINE GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_1(P, y1, y2, s,  A)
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

    SUBROUTINE GET_LEG_COEFFS_FOR_ASYMPTOTICS_NUM_VEC_S(P, y1, y2, ss,  A)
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


    FUNCTION EXPAND_ACOS_DIFF1(a, y1, y2) RESULT(RES)
        REAL(DP), INTENT(IN) :: a, y1, y2
        REAL(DP) :: RES(0:3)
        REAL(DP) :: g, p,  asin_delta, y22
        g=y1/y2
        p=(R_ONE-a)/y2
        y22=SQRT(y2)
        !PRINT*, g, p, y2, y22
        asin_delta=ASIN( (sqrt(y2)*(y2*sqrt((p-g)*((p+g)*y2-R_TWO))&
            -sqrt((p-g)*((p+g)*y2-R_TWO))-g*y2*sqrt((p-1)*((p+1)*y2-2))+&
            sqrt((p-1)*((p+1)*y2-2))))/(p*y2-R_ONE)**2)
        !PRINT*, asin_delta

        RES(0) = asin_delta
        RES(1) = (1.E+0_DP*(2.E+0_DP*sqrt(1.E+0_DP*(p-1.E&
            &+0_DP*g)*(1.E+0_DP*(p+g)*y2-2.E+0_DP))-2.E+0_DP*sqrt(1.E&
            &+0_DP*(p-1.E+0_DP)*(1.E+0_DP*(p+1.E+0_DP)*y2-2.E+0_DP))))/((g-1.E&
            &+0_DP)*y22)+(1.E+0_DP*asin_delta*(1.E+0_DP*((-1.E+0_DP*g)-1.E&
            &+0_DP)*y2+2.E+0_DP))/((g-1.E+0_DP)*y2)

        RES(2) = (1.E+0_DP*(1.E+0_DP*(1.E+0_DP*((-3.E&
            &+0_DP*g)-6.E+0_DP)*y2+9.E+0_DP)*sqrt(1.E+0_DP*(p-1.E+0_DP*g)*(1.E&
            &+0_DP*(p+g)*y2-2.E+0_DP))+1.E+0_DP*(1.E+0_DP*(6.E+0_DP*g&
            &+3.E+0_DP)*y2-9.E+0_DP)*sqrt(1.E+0_DP*(p-1.E+0_DP)*(1.E+0_DP*(p&
            &+1.E+0_DP)*y2-2.E+0_DP))))/((1.E+0_DP*g*(g-2.E+0_DP)+1.E+0_DP)*y22&
            &**3)+(1.E+0_DP*asin_delta*(1.E+0_DP*y2*(1.E+0_DP*(3.E+0_DP*p*&
            &*2+1.E+0_DP*g*(g+4.E+0_DP)+1.E+0_DP)*y2-6.E+0_DP*p-6.E&
            &+0_DP*g-6.E+0_DP)+9.E+0_DP))/((1.E+0_DP*g*(g-2.E+0_DP)+1.E+0_DP)*y2**2)
        RES(3) = (1.E+0_DP*(1.E+0_DP*sqrt(1.E+0_DP*(p-1.E&
            &+0_DP*g)*(1.E+0_DP*(p+g)*y2-2.E+0_DP))*(1.E+0_DP*y2*(1.E+0_DP&
            &*(4.E+1_DP*p**2+1.E+0_DP*g*(1.1000000000000001E+1_DP*g+6.3E&
            &+1_DP)+3.6E+1_DP)*y2-8.E+1_DP*p-8.5E+1_DP*g-1.35E+2_DP)+1.5E&
            &+2_DP)+1.E+0_DP*sqrt(1.E+0_DP*(p-1.E+0_DP)*(1.E+0_DP*(p+1.E&
            &+0_DP)*y2-2.E+0_DP))*(1.E+0_DP*y2*(1.E+0_DP*((-4.E+1_DP*p**2)+1.E&
            &+0_DP*g*((-3.6E+1_DP*g)-6.3E+1_DP)-1.1000000000000001E+1_DP)&
            &*y2+8.E+1_DP*p+1.35E+2_DP*g+8.5E+1_DP)-1.5E+2_DP)))/((1.E+0_DP&
            &*g*(1.E+0_DP*g*(3.E+0_DP*g-9.E+0_DP)+9.E+0_DP)-3.E+0_DP)*y22*&
            &*5)+(1.E+0_DP*asin_delta*(1.E+0_DP*y2*(1.E+0_DP*y2*(1.E&
            &+0_DP*(1.E+0_DP*((-1.5E+1_DP*g)-1.5E+1_DP)*p**2+1.E+0_DP*g*(1.E&
            &+0_DP*g*((-1.E+0_DP*g)-9.E+0_DP)-9.E+0_DP)-1.E+0_DP)*y2+1.E+0_DP&
            &*p*(3.E+1_DP*p+3.E+1_DP*g+3.E+1_DP)+1.E+0_DP*g*(1.2E+1_DP&
            &*g+3.6E+1_DP)+1.2E+1_DP)-6.E+1_DP*p-4.5E+1_DP*g-4.5E&
            &+1_DP)+5.E+1_DP))/((1.E+0_DP*g*(1.E+0_DP*g*(g-3.E+0_DP)+3.E&
            &+0_DP)-1.E+0_DP)*y2**3)

        RES(2:)=R_ZERO
    ENDFUNCTION

    FUNCTION EXPAND_ACOS_DIFF(a1, y1, y2) RESULT(RES) !7
        REAL(DP), INTENT(IN) :: a1, y1, y2
        REAL(DP) :: RES(0:3)
        REAL(DP) :: s1, s2, l, b, ssqrt, a
        l=y2-y1
        a=R_ONE-a1
        s1=SQRT(DIM(y1, a1))
        s2=SQRT(DIM(y2, a1))
        b=SQRT(a**7)
        ssqrt=s1+s2
        RES(0) = (1.0522422339085528E-4_DP*l*(1.E+0_DP*s2&
            &*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(7.5E+1_DP&
            &*s2+7.5E+1_DP*s1)+7.5E+1_DP*s1**2+2.52E+2_DP*a)+1.E+0_DP*s1&
            &*(7.5E+1_DP*s1**2+2.52E+2_DP*a))+1.E+0_DP*s1**2*(7.5E+1_DP*s1*&
            &*2+2.52E+2_DP*a)+1.1200000000000002E+3_DP*a**2)+1.E+0_DP*s1*(1.E&
            &+0_DP*s1**2*(7.5E+1_DP*s1**2+2.52E+2_DP*a)+1.1200000000000002E+3_DP&
            &*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(7.5E+1_DP*s1*&
            &*2+2.52E+2_DP*a)+1.1200000000000002E+3_DP*a**2)+1.3440000000000002E&
            &+4_DP*a**3))/(b*ssqrt)
        RES(1) = (3.507474113028509E-5_DP*l**2*(1.E+0_DP*s2&
            &*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2&
            &*((-1.25E+2_DP*s2)-3.75E+2_DP*s1)-5.25E+2_DP*s1**2-3.24E+2_DP*a)+1.E&
            &+0_DP*s1*((-5.75E+2_DP*s1**2)-9.72E+2_DP*a))+1.E+0_DP*s1**2&
            &*((-5.25E+2_DP*s1**2)-1.1879999999999999E+3_DP*a)-6.72E+2_DP*a**2)&
            &+1.E+0_DP*s1*(1.E+0_DP*s1**2*((-3.75E+2_DP*s1**2)-9.72E&
            &+2_DP*a)-2.016E+3_DP*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-1.25E+2_DP&
            &*s1**2)-3.24E+2_DP*a)-6.72E+2_DP*a**2)+1.3440000000000002E+4_DP&
            &*a**3))/(b*ssqrt**3)
        RES(2) = (9.565838490077754E-6_DP*l**3*(1.E+0_DP*s2&
            &*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.25E&
            &+2_DP*s2+6.25E+2_DP*s1)+1.325E+3_DP*s1**2+1.3199999999999998E+2_DP&
            &*a)+1.E+0_DP*s1*(1.625E+3_DP*s1**2+6.6E+2_DP*a))+1.E+0_DP*s1&
            &**2*(1.325E+3_DP*s1**2+1.1879999999999999E&
            &+3_DP*a)-3.5200000000000004E+2_DP*a**2)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(6.25E+2_DP*s1*&
            &*2+6.6E+2_DP*a)-1.76E+3_DP*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
            &**2*(1.25E+2_DP*s1**2+1.3199999999999998E&
            &+2_DP*a)-3.5200000000000004E+2_DP*a**2)+2.9568E+4_DP*a**3))/(b*ssqrt**5)
        RES(3) = (2.4527791000199367E-7_DP*l**4*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2&
            &*((-3.75E+2_DP*s2)-2.625E+3_DP*s1)-7.575E+3_DP*s1**2+4.6799999999999997E&
            &+2_DP*a)+1.E+0_DP*s1*(3.276E+3_DP*a-1.1025E+4_DP*s1**2))+1.E+0_DP&
            &*s1**2*(7.956E+3_DP*a-7.575E+3_DP*s1**2)-4.576E+3_DP*a*&
            &*2)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(3.276E+3_DP*a-2.625E+3_DP&
            &*s1**2)-3.2032E+4_DP*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
            &**2*(4.6799999999999997E+2_DP*a-3.75E+2_DP*s1**2)-4.576E+3_DP*a**2)+8.2368E&
            &+5_DP*a**3))/(b*ssqrt**7)

    ENDFUNCTION

    FUNCTION EXPAND_ACOS_DIFF_9(a1, y1, y2) RESULT(RES)
        REAL(DP), INTENT(IN) :: a1, y1, y2
        REAL(DP) :: RES(0:3)
        REAL(DP) :: s1, s2, l, b, ssqrt, a
        l=y2-y1
        a=R_ONE-a1
        s1=SQRT(y1+a1)
        s2=SQRT(y2+a1)
        b=SQRT(a**9)
        ssqrt=s1+s2
        RES(0) = (2.1921713206428184E-6_DP*l*(1.E+0_DP*s2&
            &*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*(1.2250000000000001E+3_DP*s2&
            &+1.2250000000000001E+3_DP*s1)+1.2250000000000001E+3_DP*s1**2+3.6E+3_DP*a)+1.E&
            &+0_DP*s1*(1.2250000000000001E+3_DP*s1**2+3.6E+3_DP*a))+1.E+0_DP*s1&
            &**2*(1.2250000000000001E+3_DP*s1**2+3.6E+3_DP*a)+1.2096E+4_DP*a*&
            &*2)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(1.2250000000000001E+3_DP*s1*&
            &*2+3.6E+3_DP*a)+1.2096E+4_DP*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
            &**2*(1.2250000000000001E+3_DP*s1**2+3.6E+3_DP*a)+1.2096E+4_DP*a&
            &**2)+5.376E+4_DP*a**3)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1&
            &**2*(1.2250000000000001E+3_DP*s1**2+3.6E+3_DP*a)+1.2096E+4_DP&
            &*a**2)+5.376E+4_DP*a**3))+1.E+0_DP*s1**2*(1.E+0_DP*s1*&
            &*2*(1.E+0_DP*s1**2*(1.2250000000000001E+3_DP*s1**2+3.6E+3_DP&
            &*a)+1.2096E+4_DP*a**2)+5.376E+4_DP*a**3)+6.4512E+5_DP*a**4))/(b*ssqrt)
        RES(1) = (1.992883018766199E-7_DP*l**2*(1.E+0_DP*s2&
            &*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*((-8.575E+3_DP*s2)-2.5725E+4_DP*s1)-3.7975E+4_DP&
            &*s1**2-2.2E+4_DP*a)+1.E+0_DP*s1*((-4.5325E+4_DP*s1*&
            &*2)-6.6E+4_DP*a))+1.E+0_DP*s1**2*((-4.7775E+4_DP*s1**2)-9.24E&
            &+4_DP*a)-5.7024E+4_DP*a**2)+1.E+0_DP*s1*(1.E+0_DP*s1**2*((-4.5325E+4_DP&
            &*s1**2)-1.012E+5_DP*a)-1.71072E+5_DP*a**2))+1.E+0_DP*s1*&
            &*2*(1.E+0_DP*s1**2*((-3.7975E+4_DP*s1**2)-9.24E+4_DP*a)-2.09088E+5_DP&
            &*a**2)-1.18272E+5_DP*a**3)+1.E+0_DP*s1*(1.E+0_DP*s1**2&
            &*(1.E+0_DP*s1**2*((-2.5725E+4_DP*s1**2)-6.6E+4_DP*a)-1.71072E+5_DP&
            &*a**2)-3.5481599999999996E+5_DP*a**3))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
            &**2*(1.E+0_DP*s1**2*((-8.575E+3_DP*s1**2)-2.2E&
            &+4_DP*a)-5.7024E+4_DP*a**2)-1.18272E+5_DP*a**3)+2.36544E+6_DP*a**4))/(b*ssqrt**3)
        RES(2) = (1.5329869375124605E-8_DP*l**3*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*(4.2875E+4_DP*s2+2.1437499999999998E&
            &+5_DP*s1)+4.83875E+5_DP*s1**2+7.8E+4_DP*a)+1.E+0_DP*s1*(7.04375E+5_DP*s1&
            &**2+3.9E+5_DP*a))+1.E+0_DP*s1**2*(7.87675E+5_DP*s1**2&
            &+8.268E+5_DP*a)+8.2368E+4_DP*a**2)+1.E+0_DP*s1*(1.E+0_DP*s1*&
            &*2*(7.04375E+5_DP*s1**2+1.014E+6_DP*a)+4.1184E+5_DP*a**2))+1.E+0_DP*s1&
            &**2*(1.E+0_DP*s1**2*(4.83875E+5_DP*s1**2+8.268E+5_DP&
            &*a)+7.41312E+5_DP*a**2)-2.1964799999999998E+5_DP*a**3)+1.E+0_DP*s1&
            &*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(2.1437499999999998E+5_DP*s1**2&
            &+3.9E+5_DP*a)+4.1184E+5_DP*a**2)-1.09824E+6_DP*a**3))+1.E+0_DP*s1&
            &**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(4.2875E+4_DP*s1**2+7.8E&
            &+4_DP*a)+8.2368E+4_DP*a**2)-2.1964799999999998E+5_DP*a*&
            &*3)+1.8450432E+7_DP*a**4))/(b*ssqrt**5)
        RES(3) = (1.5329869375124605E-8_DP*l**4*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
            &*s2*(1.E+0_DP*s2*((-8.575E+3_DP*s2)-6.0025E+4_DP*s1)-1.84975E&
            &+5_DP*s1**2-6.E+3_DP*a)+1.E+0_DP*s1*((-3.34425E+5_DP*s1*&
            &*2)-4.2E+4_DP*a))+1.E+0_DP*s1**2*((-4.00575E+5_DP*s1**2)-1.212E&
            &+5_DP*a)+7.487999999999999E+3_DP*a**2)+1.E+0_DP*s1*(1.E+0_DP*s1&
            &**2*((-3.34425E+5_DP*s1**2)-1.764E+5_DP*a)+5.241600000000001E+4_DP*a&
            &**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-1.84975E+5_DP*s1&
            &**2)-1.212E+5_DP*a)+1.2729600000000002E+5_DP*a**2)-7.3216E+4_DP*a*&
            &*3)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-6.0025E+4_DP&
            &*s1**2)-4.2E+4_DP*a)+5.241600000000001E+4_DP*a**2)-5.12512E+5_DP&
            &*a**3))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1*&
            &*2*((-8.575E+3_DP*s1**2)-6.E+3_DP*a)+7.487999999999999E+3_DP*a&
            &**2)-7.3216E+4_DP*a**3)+1.3178879999999998E+7_DP*a**4))/(b*ssqrt**7)
    ENDFUNCTION


    FUNCTION EXPAND_ACOS_DIFF_11(a1, y1, y2) RESULT(RES)
        REAL(DP), INTENT(IN) :: a1, y1, y2
        REAL(DP) :: RES(0:3)
        REAL(DP) :: s1, s2, l, b, ssqrt, a
        l=y2-y1
        a=R_ONE-a1
        s1=SQRT(y1+a1)
        s2=SQRT(y2+a1)
        b=SQRT(a**11)
        ssqrt=s1+s2
RES(0) = (4.9822075469154975E-8_DP*l*(1.E+0_DP*s2&
	&*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
	&*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.9845E+4_DP&
	&*s2+1.9845E+4_DP*s1)+1.9845E+4_DP*s1**2+5.39E+4_DP*a)+1.E+0_DP&
	&*s1*(1.9845E+4_DP*s1**2+5.39E+4_DP*a))+1.E+0_DP*s1**2*(1.9845E+4_DP*s1&
	&**2+5.39E+4_DP*a)+1.584E+5_DP*a**2)+1.E+0_DP*s1*(1.E+0_DP*s1&
	&**2*(1.9845E+4_DP*s1**2+5.39E+4_DP*a)+1.584E+5_DP*a**2))+1.E&
	&+0_DP*s1**2*(1.E+0_DP*s1**2*(1.9845E+4_DP*s1**2+5.39E+4_DP&
	&*a)+1.584E+5_DP*a**2)+5.32224E+5_DP*a**3)+1.E+0_DP*s1*(1.E+0_DP*s1&
	&**2*(1.E+0_DP*s1**2*(1.9845E+4_DP*s1**2+5.39E+4_DP*a)+1.584E+5_DP&
	&*a**2)+5.32224E+5_DP*a**3))+1.E+0_DP*s1**2*(1.E+0_DP*s1*&
	&*2*(1.E+0_DP*s1**2*(1.9845E+4_DP*s1**2+5.39E+4_DP*a)+1.584E+5_DP*a&
	&**2)+5.32224E+5_DP*a**3)+2.36544E+6_DP*a**4)+1.E+0_DP&
	&*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.9845E+4_DP*s1&
	&**2+5.39E+4_DP*a)+1.584E+5_DP*a**2)+5.32224E+5_DP*a*&
	&*3)+2.36544E+6_DP*a**4))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1*&
	&*2*(1.E+0_DP*s1**2*(1.9845E+4_DP*s1**2+5.39E+4_DP*a)+1.584E+5_DP&
	&*a**2)+5.32224E+5_DP*a**3)+2.36544E+6_DP*a**4)+2.838528E+7_DP&
	&*a**5))/(b*ssqrt)
RES(1) = (3.8324673437811513E-9_DP*l**2*(1.E+0_DP&
	&*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
	&*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
	&*s2*((-1.7860499999999999E+5_DP*s2)-5.35815E+5_DP*s1)-8.13645E+5_DP*s1**2-4.459E+5_DP&
	&*a)+1.E+0_DP*s1*((-1.012095E+6_DP*s1**2)-1.3377E+6_DP*a))&
	&+1.E+0_DP*s1**2*((-1.131165E+6_DP*s1*&
	&*2)-1.9746999999999998E+6_DP*a)-1.1439999999999999E+6_DP*a**2)+1.E+0_DP*s1*(1.E+0_DP*s1&
	&**2*((-1.170855E+6_DP*s1**2)-2.3569E+6_DP*a)-3.432E+6_DP*a**2))&
	&+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-1.131165E+6_DP*s1*&
	&*2)-2.4843E+6_DP*a)-4.8048E+6_DP*a**2)-2.965248E+6_DP*a**3)+1.E+0_DP&
	&*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-1.012095E+6_DP*s1*&
	&*2)-2.3569E+6_DP*a)-5.2624E+6_DP*a**2)-8.895744E+6_DP*a**3))+1.E+0_DP*s1&
	&**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-8.13645E+5_DP&
	&*s1**2)-1.9746999999999998E+6_DP*a)-4.8048E+6_DP*a**2)-1.0872576E+7_DP&
	&*a**3)-6.150144000000001E+6_DP*a**4)+1.E+0_DP*s1*(1.E+0_DP*s1*&
	&*2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*((-5.35815E+5_DP*s1&
	&**2)-1.3377E+6_DP*a)-3.432E+6_DP*a**2)-8.895744E+6_DP*a**3)-1.8450432E+7_DP&
	&*a**4))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2&
	&*(1.E+0_DP*s1**2*((-1.7860499999999999E+5_DP*s1*&
	&*2)-4.459E+5_DP*a)-1.1439999999999999E+6_DP*a**2)-2.965248E+6_DP&
	&*a**3)-6.150144000000001E+6_DP*a**4)+1.2300288E+8_DP*a**5))/(b*ssqrt**3)
RES(2) = (3.8324673437811513E-9_DP*l**3*(1.E+0_DP&
	&*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP&
	&*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(8.3349E+4_DP&
	&*s2+4.16745E+5_DP*s1)+9.72405E+5_DP*s1**2+1.715E+5_DP*a)+1.E&
	&+0_DP*s1*(1.528065E+6_DP*s1**2+8.575E+5_DP*a))+1.E+0_DP*s1&
	&**2*(1.9249650000000001E+6_DP*s1**2+1.9355E+6_DP*a)+3.12E+5_DP*a**2)&
	&+1.E+0_DP*s1*(1.E+0_DP*s1**2*(2.067849E+6_DP*s1**2+2.8175E+6_DP&
	&*a)+1.56E+6_DP*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
	&**2*(1.9249650000000001E+6_DP*s1**2+3.1507E+6_DP*a)+3.3072E+6_DP*a**2)&
	&+3.29472E+5_DP*a**3)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1*&
	&*2*(1.528065E+6_DP*s1**2+2.8175E+6_DP*a)+4.056E+6_DP*a**2)+1.64736E+6_DP&
	&*a**3))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1*&
	&*2*(9.72405E+5_DP*s1**2+1.9355E+6_DP*a)+3.3072E+6_DP*a**2)&
	&+2.965248E+6_DP*a**3)-8.785919999999999E+5_DP*a**4)+1.E+0_DP*s1*(1.E+0_DP&
	&*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(4.16745E+5_DP*s1*&
	&*2+8.575E+5_DP*a)+1.56E+6_DP*a**2)+1.64736E+6_DP*a**3)-4.39296E+6_DP&
	&*a**4))+1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2&
	&*(1.E+0_DP*s1**2*(8.3349E+4_DP*s1**2+1.715E+5_DP*a)+3.12E+5_DP*a&
	&**2)+3.29472E+5_DP*a**3)-8.785919999999999E+5_DP*a**4)&
	&+7.3801728E+7_DP*a**5))/(b*ssqrt**5)
RES(3) = (2.2543925551653832E-10_DP*l**4*(1.E+0_DP&
	&*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E&
	&+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2*(1.E+0_DP*s2&
	&*((-4.16745E+5_DP*s2)-2.917215E+6_DP*s1)-9.307305E+6_DP*s1**2-5.831E+5_DP*a)&
	&+1.E+0_DP*s1*((-1.8475695E+7_DP*s1**2)-4.0817E+6_DP*a))+1.E+0_DP*s1&
	&**2*((-2.6453385E+7_DP*s1**2)-1.25783E+7_DP*a)-4.08E+5_DP*a*&
	&*2)+1.E+0_DP*s1*(1.E+0_DP*s1**2*((-2.9588895E+7_DP*s1&
	&**2)-2.27409E+7_DP*a)-2.856E+6_DP*a**2))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
	&**2*((-2.6453385E+7_DP*s1**2)-2.72391E+7_DP*a)-8.2416E+6_DP*a&
	&**2)+5.09184E+5_DP*a**3)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1&
	&**2*((-1.8475695E+7_DP*s1**2)-2.27409E&
	&+7_DP*a)-1.1995199999999999E+7_DP*a**2)+3.564288E+6_DP*a**3))+1.E+0_DP*s1**2*(1.E+0_DP*s1&
	&**2*(1.E+0_DP*s1**2*((-9.307305E+6_DP*s1*&
	&*2)-1.25783E+7_DP*a)-8.2416E+6_DP*a**2)+8.656128000000001E+6_DP*a**3)-4.978688E+6_DP&
	&*a**4)+1.E+0_DP*s1*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP&
	&*s1**2*((-2.917215E+6_DP*s1**2)-4.0817E+6_DP*a)-2.856E+6_DP*a&
	&**2)+3.564288E+6_DP*a**3)-3.4850816E+7_DP*a**4))+1.E+0_DP*s1&
	&**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2*(1.E+0_DP*s1**2&
	&*((-4.16745E+5_DP*s1**2)-5.831E+5_DP*a)-4.08E+5_DP*a**2)+5.09184E+5_DP&
	&*a**3)-4.978688E+6_DP*a**4)+8.9616384E+8_DP*a**5))/(b*ssqrt**7)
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

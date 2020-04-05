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


    PUBLIC :: PROCESS_LEG_POLS_TYPE2
    PUBLIC :: GET_MATRIX_FOR_LOCAL_POLYNOMIAL


    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL
    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE


    PUBLIC :: POL_LEG3_TO_POL_MONOM2
    PUBLIC :: POL_LEG5_TO_POL_MONOM2
    PUBLIC :: POL_HORNER1, POL_HORNER2, POL_HORNER3 
    PUBLIC :: POL_HORNER4, POL_HORNER5 

    PUBLIC :: GET_P_WEIGHTS
    PUBLIC ::GET_LEG_COEFFS_FOR_ASYMPTOTICS
    PUBLIC :: EXPAND_ASYMP_1_MANY
    PUBLIC :: EXPAND_ASYMP_2_MANY
    PUBLIC :: EXPAND_ASYMP_3_MANY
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
        REAL(DP), INTENT(INOUT) :: A(0:,1:,1:)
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
        REAL(DP), INTENT(INOUT) :: A(1:, 0:, ASYMP_TYPE_0:)

        REAL (DP), DIMENSION(SIZE(P,1)) :: X0, W0, Y
        REAL (DP) :: t, F( SIZE(P,1), ASYMP_TYPE_0 : ASYMP_TYPE_3)
        INTEGER :: I, Js, K
        CALL GET_GAUSS_WEIGHTS_NODES(X0, W0)
        Y=(y2+y1)/R_TWO-X0*(y2-y1)/R_TWO
        DO Js=1, SIZE(ss)
            F(:, ASYMP_TYPE_0)=ASYMP_0(Y,ss(Js))
            F(:, ASYMP_TYPE_1)=ASYMP_1(Y,ss(Js))
            F(:, ASYMP_TYPE_2)=ASYMP_2(Y,ss(Js))
            F(:, ASYMP_TYPE_3)=ASYMP_3(Y,ss(Js))
            DO I=0, SIZE(P,2)-1
                DO K=ASYMP_TYPE_0, ASYMP_TYPE_3
                    A(Js,I,K)=DOT_PRODUCT(P(:, I),F(:,K))
                ENDDO
            ENDDO
        ENDDO
    CONTAINS

        PURE FUNCTION ASYMP_0(x,s) RESULT(RES)
            REAL(DP), INTENT(IN) :: x(:), s
            REAL (DP) :: RES(SIZE(x))
            RES=R_ZERO

        ENDFUNCTION

        PURE FUNCTION ASYMP_1(x,s) RESULT(RES)
            REAL(DP), INTENT(IN) :: x(:), s
            REAL (DP) :: RES(SIZE(x))
            REAL (DP), PARAMETER :: K_SCALE=1e-2_DP
            REAL(DP) :: K, s2
            INTEGER :: I
            IF (ABS(s) <TINY(s)) THEN
                RES=log(R_TWO/x)-R_ONE
            ELSE
                s2=s**2
                DO I=1, SIZE(x)
                    K=x(I)/s2
                    IF (K<K_SCALE) THEN
                        RES(I)=s*(1.E+0_DP*log(s)+1)-2.E+0_DP*log(s)+k*(k*(k*(k*(k*(s&
                            &*(s*(s*(s*(s*(2.8875E+0_DP-6.25E-3_DP*s**6)-1.2375E&
                            &+1_DP)+2.165625E+1_DP)-1.925E+1_DP)+8.6625E+0_DP)-1.575E+0_DP)+s*(s&
                            &*(s*(s*(1.9687499999999997E+0_DP-1.5625E-2_DP*s**5)-6.5625E&
                            &+0_DP)+8.4375E+0_DP)-4.921875E+0_DP)+1.09375E+0_DP)+s&
                            &*(s*(s*(1.4583333333333331E+0_DP-4.1666666666666663E-2_DP*s*&
                            &*4)-3.5E+0_DP)+2.9166666666666663E+0_DP)-8.333333333333334E-1_DP)+s&
                            &*(s*(1.25E+0_DP-1.25E-1_DP*s**3)-1.875E+0_DP)&
                            &+7.499999999999999E-1_DP)+s*(1.4999999999999997E+0_DP-5.E-1_DP*s**2)-1.E+0_DP)&
                            -1.E+0_DP
                        RES(I)=RES(I)/(R_ONE-s)
                    ELSE
                        RES(I)=-(s*(log(R_TWO/(sqrt(s**2+R_TWO*(R_ONE-s)*x(I))+(R_ONE-s)*x(I)+s))-R_ONE)&
                            &+log(((x(I)*(sqrt(s**2+R_TWO*(R_ONE-s)*x(I))+(R_ONE-s)*x(I)+s))/&
                            (sqrt(s**2+R_TWO*(R_ONE-s)*x(I))+x(I)-s))/R_TWO)+R_ONE)/(R_ONE-s)
                    ENDIF
                ENDDO
            ENDIF
        ENDFUNCTION

        PURE FUNCTION ASYMP_2(x,s) RESULT(RES)
            REAL(DP), INTENT(IN) :: x(:), s
            REAL (DP) :: RES(SIZE(x))
            IF (ABS(s) <TINY(s)) THEN
                RES=R_ONE/(sqrt(R_TWO)*sqrt(x))-R_ONE
            ELSE
                RES=R_ONE/sqrt(s**2+R_TWO*(R_ONE-s)*x)-R_ONE
            ENDIF

        ENDFUNCTION

        PURE FUNCTION ASYMP_3(x,s) RESULT(RES)
            REAL(DP), INTENT(IN) :: x(:), s
            REAL (DP) :: RES(SIZE(x))

            IF (ABS(s) <TINY(s)) THEN
                RES=-R_ONE
            ELSE
                RES=((R_TWO*(R_ONE-s)*(x-s))/((R_TWO*s*x-R_TWO*x-s**2)*&
                    &sqrt(s**2+R_TWO*(R_ONE-s)*x)))+R_ONE/sqrt(s**2+R_TWO*(R_ONE-s)*x)-R_ONE 
            ENDIF
        ENDFUNCTION

        PURE FUNCTION ASYMP_4(x,s) RESULT(RES)
            REAL(DP), INTENT(IN) :: x(:), s
            REAL (DP) :: RES(SIZE(x))

            RES=((R_TWO*(R_ONE-s)*(y-s))/((R_TWO*s*y-R_TWO*y-s**2)*&
                &sqrt(s**2+R_TWO*(R_ONE-s)*y)))+R_ONE/sqrt(s**2+R_TWO*(R_ONE-s)*y)-R_ONE 
        ENDFUNCTION
    ENDSUBROUTINE


    PURE FUNCTION EXPAND_ASYMP_1_MANY(y1, y2, s, K, M) RESULT(RES)
        REAL(DP), INTENT(IN):: y1, y2, s
        INTEGER, INTENT(IN) :: M, K
        REAL(DP) :: RES(0:M, 0:K)
        REAL(DP) :: s_tmp
        RES(:,0)=EXPAND_LOG_COS_S(y1, y2, R_ZERO, M)
        IF (K==0) RETURN
        RES(:,1)=EXPAND_LOG_COS_S(y1, y2, s, M)
        IF (K==1) RETURN
        s_tmp=-(s - R_TWO)*s
        RES(:,2)=EXPAND_LOG_COS_S(y1, y2, s_tmp, M)
        IF (K==2) RETURN
        s_tmp=s*(s**2-3.0_DP*s+3.0_DP)
        RES(:,3)=EXPAND_LOG_COS_S(y1, y2, s_tmp, M)
        IF (K==3) RETURN
    ENDFUNCTION


    PURE FUNCTION EXPAND_LOG_COS_S(y1, y2, s, M) RESULT(RES)
        REAL(DP),INTENT(IN) :: y1, y2, s
        INTEGER,INTENT(IN) :: M
        REAL(DP) :: RES(0:M)
        REAL(QP) :: u1, u2, g, q, l
        REAL(QP) ::W (36)
        l=y2-y1
        g=y1/l
        q=s/l
        W=0.0_QP
        IF ( (ABS(y1)<TINY(y1)) .AND. ABS(s) <TINY(s)) THEN
            u1=0.0_QP
            u2=SQRT(2.0_QP/l)
            INCLUDE 'include/Lateral/expand/log_cos_1_1.inc'

        ENDIF

        u2=sqrt( q**2+2.0_QP*(1.0_QP-s)/l*(g+1.0_QP))
        IF ( (ABS(y1)<TINY(y1)) .AND. ABS(s) > TINY(s)) THEN

            u1=q
            INCLUDE 'include/Lateral/expand/log_cos_1_2.inc'

        ENDIF

        u1=sqrt( q**2+2.0_QP*(1.0_QP-s)/l*g)
        IF ( (ABS(y1)>TINY(y1)) .AND. ABS(s) <TINY(s)) THEN

            IF (y1>s) THEN 
                INCLUDE 'include/Lateral/expand/log_cos_2_1.inc'
            ELSE
                INCLUDE 'include/Lateral/expand/log2_cos_2_1.inc'
            ENDIF

        ENDIF

        IF ( (ABS(y1)>TINY(y1)) .AND. ABS(s) > TINY(s)) THEN
            IF (y1> s /20.0_DP) THEN 
                INCLUDE 'include/Lateral/expand/log_cos_2_2.inc'
            ELSE
                INCLUDE 'include/Lateral/expand/log2_cos_2_2.inc'
            ENDIF

        ENDIF
    ENDFUNCTION

    PURE FUNCTION EXPAND_ASYMP_2_MANY(y1, y2, s, K, M) RESULT(RES)
        REAL(DP), INTENT(IN):: y1, y2, s
        INTEGER, INTENT(IN) :: M, K
        REAL(DP) :: RES(0:M, 0:K)
        REAL(DP) :: s_tmp
        RES(:,0)=EXPAND_INV_SQRT(y1, y2, R_ZERO, M)
        IF (K==0) RETURN
        RES(:,1)=EXPAND_INV_SQRT(y1, y2, s, M)
        IF (K==1) RETURN
        s_tmp=-(s - R_TWO)*s
        RES(:,2)=EXPAND_INV_SQRT(y1, y2, s_tmp, M)
        IF (K==2) RETURN
        s_tmp=s*(s**2-3.0_DP*s+3.0_DP)
        RES(:,3)=EXPAND_INV_SQRT(y1, y2, s_tmp, M)
        IF (K==3) RETURN
    ENDFUNCTION



    PURE FUNCTION EXPAND_INV_SQRT(y1, y2, s, M) RESULT(RES)
        REAL(DP), INTENT(IN):: y1, y2, s
        INTEGER, INTENT(IN) :: M
        REAL(DP) :: RES(0:M)

        REAL(DP) :: s1, s2, l, g

        l=y2-y1
        g=y1/l

        s1=SQRT(s**2+R_TWO*(R_ONE-s)*y1)
        s2=SQRT(s**2+R_TWO*(R_ONE-s)*y2)

        !RES(0) = 2.E+0_DP/(s2+s1)

        RES(0) = ((-1.E+0_DP*s2)-1.E+0_DP*s1+2.E+0_DP)/(s2+s1)

        IF (M== 0 ) RETURN 

        RES(1) = (2.E+0_DP*s1*s2+s*((4.E+0_DP*g+2.E+0_DP)&
            &*l-2.E+0_DP*s)+((-4.E+0_DP*g)-2.E+0_DP)*l)/(l*(s-1.E+0_DP)*(s2+s1))
        IF (M== 1 ) RETURN 

        RES(2) = (s*(s*((-4.E+0_DP*s1*s2)+s*(4.E+0_DP*s&
            &+((-1.6E+1_DP*g)-8.E+0_DP)*l)+l*((g*(1.6E+1_DP*g+1.6E+1_DP)+2.E&
            &+0_DP)*l+1.6E+1_DP*g+8.E+0_DP))+(8.E+0_DP*g+4.E+0_DP)*l*s1*s2&
            &+(g*((-3.2E+1_DP*g)-3.2E+1_DP)-4.E+0_DP)*l**2)+((-8.E+0_DP&
            &*g)-4.E+0_DP)*l*s1*s2+(g*(1.6E+1_DP*g+1.6E+1_DP)+2.E+0_DP)*l**2)/(l&
            &**2*(s-1.E+0_DP)**2*(s2+s1))
        IF (M== 2 ) RETURN 

        RES(3) = (s*(s*(s*(s*(8.E+0_DP*s1*s2+s*((4.8E+1_DP&
            &*g+2.4E+1_DP)*l-8.E+0_DP*s)+l*((g*((-9.6E+1_DP*g)-9.6E&
            &+1_DP)-1.8E+1_DP)*l-4.8E+1_DP*g-2.4E+1_DP))+((-3.2E+1_DP*g)-1.6E+1_DP)*l&
            &*s1*s2+l**2*((g*(g*(6.4E+1_DP*g+9.6E+1_DP)+3.6E+1_DP)+2.E+0_DP)&
            &*l+g*(1.92E+2_DP*g+1.92E+2_DP)+3.6E+1_DP))+l*((g*(3.2E+1_DP&
            &*g+3.2E+1_DP)+6.E+0_DP)*l+3.2E+1_DP*g+1.6E+1_DP)*s1*s2+l**2&
            &*((g*(g*((-1.92E+2_DP&
            &*g)-2.8800000000000003E+2_DP)-1.0800000000000001E+2_DP)-6.E+0_DP)*l+g*((-9.6E+1_DP*g)-9.6E+1_DP)-1.8E&
            &+1_DP))+(g*((-6.4E+1_DP*g)-6.4E+1_DP)-1.2E+1_DP)*l**2*s1*s2+(g&
            &*(g*(1.92E+2_DP*g+2.8800000000000003E+2_DP)&
            &+1.0800000000000001E+2_DP)+6.E+0_DP)*l**3)+(g*(3.2E+1_DP*g+3.2E+1_DP)+6.E+0_DP)*l**2&
            &*s1*s2+(g*(g*((-6.4E+1_DP*g)-9.6E+1_DP)-3.6E+1_DP)-2.E+0_DP)&
            &*l**3)/(l**3*(s-1.E+0_DP)**3*(s2+s1))
        IF (M== 3 ) RETURN 
    ENDFUNCTION

    FUNCTION EXPAND_ASYMP_3_MANY(y1, y2, s, K, M) RESULT(RES)
        REAL(DP), INTENT(IN):: y1, y2, s
        INTEGER, INTENT(IN) :: M, K
        REAL(DP) :: RES(0:M, 0:K)
        REAL(DP) :: s_tmp
        RES(:,0)=EXPAND_ASYMP_3(y1, y2, R_ZERO, M)
        IF (K==0) RETURN
        RES(:,1)=EXPAND_ASYMP_3(y1, y2, s, M)
        IF (K==1) RETURN
        s_tmp=-(s - R_TWO)*s
        RES(:,2)=EXPAND_ASYMP_3(y1, y2, s_tmp, M)
        IF (K==2) RETURN
        s_tmp=s*(s**2-3.0_DP*s+3.0_DP)
        RES(:,3)=EXPAND_ASYMP_3(y1, y2, s_tmp, M)
        IF (K==3) RETURN
    ENDFUNCTION

    FUNCTION EXPAND_ASYMP_3(y1, y2, s, M) RESULT(RES)
        REAL(DP), INTENT(IN):: y1, y2, s
        INTEGER, INTENT(IN) :: M
        REAL(DP) :: RES(0:M)

        REAL(DP) :: s1, s2, l, g

    

        IF (ABS(s)<TINY(s) .AND. y1>R_ZERO) THEN
            RES=R_ZERO
            RES(0)=-R_ONE
            RETURN
        ENDIF

        IF (ABS(y1)<TINY(y1) .AND. ABS(s) <TINY(s)) THEN
            RES(0) = -(y2-2.0_DP)/y2
            IF (M== 0 ) RETURN 
            RES(1) = 6.0_DP/y2
            IF (M== 1 ) RETURN 
            RES(2) = 10.0_DP/y2
            IF (M== 2 ) RETURN 
            RES(3) = 14.0_DP/y2
            RETURN
        ENDIF

        l=y2-y1
        g=y1/l

        s1=SQRT(s**2+R_TWO*(R_ONE-s)*y1)
        s2=SQRT(s**2+R_TWO*(R_ONE-s)*y2)

!        PRINT*, y1, y2, s, s1, s2

!        PRINT*, ((s**2-2.E+0_DP*g*l*s+2.E+0_DP*g*l)&
!            &*(s**2-2.E+0_DP*g*l*s-2.E+0_DP*l*s+2.E+0_DP*g*l+2.E+0_DP*l)*(s2+s1))


        RES(0) = (s*(s*(s*(s*((-1.E+0_DP*s2)-1.E+0_DP*s1)&
            &+(4.E+0_DP*g+2.E+0_DP)*l*s2+(4.E+0_DP*g+2.E+0_DP)*l*s1)+(l&
            &*(g*((-4.E+0_DP*g)-4.E+0_DP)*l-4.E+0_DP*g-2.E+0_DP)-2.E+0_DP*s1)&
            &*s2+l*(g*((-4.E+0_DP*g)-4.E+0_DP)*l-4.E+0_DP*g-2.E+0_DP)&
            &*s1)+(4.E+0_DP*s1+g*(8.E+0_DP*g+8.E+0_DP)*l**2)*s2+g*(8.E+0_DP*g+8.E&
            &+0_DP)*l**2*s1)+g*((-4.E+0_DP*g)-4.E+0_DP)*l**2*s2+g&
            &*((-4.E+0_DP*g)-4.E+0_DP)*l**2*s1)/((s**2-2.E+0_DP*g*l*s+2.E+0_DP*g*l)&
            &*(s**2-2.E+0_DP*g*l*s-2.E+0_DP*l*s+2.E+0_DP*g*l+2.E+0_DP*l)*(s2+s1))
        IF (M== 0 ) RETURN 

        RES(1) = (s*(s*((-6.E+0_DP*s1*s2)+s*(6.E+0_DP&
            &*s+((-1.2E+1_DP*g)-6.E+0_DP)*l-1.2E+1_DP)+(3.6E+1_DP*g+1.8E&
            &+1_DP)*l)+1.2E+1_DP*s1*s2+((-2.4E+1_DP*g)-1.2E+1_DP)*l))/(l*(s-1.E&
            &+0_DP)*s1*(s1*s2+s**2-2.E+0_DP*g*l*s-2.E+0_DP*l*s+2.E+0_DP*g*l+2.E+0_DP*l))
        IF (M== 1 ) RETURN 

        RES(2) = (s*(s*(s*(s*(2.E+1_DP*s1*s2+s*((-2.E&
            &+1_DP*s)+(8.E+1_DP*g+4.E+1_DP)*l+4.E+1_DP)+l*((g*((-8.E&
            &+1_DP*g)-8.E+1_DP)-1.E+1_DP)*l-2.4E+2_DP*g-1.2E+2_DP))+(((-4.E&
            &+1_DP*g)-2.E+1_DP)*l-4.E+1_DP)*s1*s2+l*((g*(3.2E+2_DP*g+3.2E+2_DP)&
            &+4.E+1_DP)*l+1.6E+2_DP*g+8.E+1_DP))+(1.2E+2_DP*g+6.E+1_DP)*l*s1&
            &*s2+(g*((-4.E+2_DP*g)-4.E+2_DP)-5.E+1_DP)*l**2)+((-8.E&
            &+1_DP*g)-4.E+1_DP)*l*s1*s2+(g*(1.6E+2_DP*g+1.6E+2_DP)+2.E+1_DP)*l*&
            &*2))/(l**2*(s-1.E+0_DP)**2*s1*(s1*s2+s**2-2.E+0_DP*g*l*s-2.E+0_DP&
            &*l*s+2.E+0_DP*g*l+2.E+0_DP*l))
        IF (M== 2 ) RETURN 

        RES(3) = (s*(s*(s*(s*(s*(s*(s*(s*(5.599999999999999E&
            &+1_DP*s1*s2+s*((-5.599999999999999E+1_DP*s)&
            &+(4.4799999999999995E+2_DP*g+2.2399999999999998E+2_DP)*l+1.1199999999999999E&
            &+2_DP)+l*((g*((-1.3440000000000002E&
            &+3_DP*g)-1.3440000000000002E+3_DP)-2.66E+2_DP)*l-1.3440000000000002E+3_DP*g-6.72E&
            &+2_DP))+(((-3.36E+2_DP*g)-1.68E+2_DP)*l-1.1199999999999999E+2_DP)*s1*s2+l&
            &*(l*((g*(g*(1.7919999999999997E+3_DP&
            &*g+2.6880000000000004E+3_DP)+1.0640000000000001E+3_DP)+8.400000000000001E+1_DP)&
            &*l+g*(5.376000000000001E+3_DP*g+5.376000000000001E&
            &+3_DP)+1.0640000000000001E+3_DP)+8.959999999999999E+2_DP*g+4.4799999999999995E+2_DP))&
            &+l*((g*(6.72E+2_DP*g+6.72E+2_DP)+1.26E+2_DP)*l+1.008E+3_DP*g&
            &+5.04E+2_DP)*s1*s2+l**2*(l*(g*(g&
            &*(g*((-8.959999999999999E+2_DP*g)-1.7919999999999997E+3_DP)-1.0640000000000001E+3_DP)-1.68E+2_DP)&
            &*l+g*(g*((-8.96E+3_DP*g)-1.3440000000000002E+4_DP)-5.32E&
            &+3_DP)-4.2E+2_DP)+g*((-6.72E+3_DP*g)-6.72E+3_DP)-1.33E+3_DP))+l&
            &*(l*((g*(g*((-4.4799999999999995E&
            &+2_DP*g)-6.72E+2_DP)-2.52E+2_DP)-1.3999999999999999E+1_DP)*l&
            &+g*((-2.6880000000000004E+3_DP*g)-2.6880000000000004E+3_DP)-5.04E+2_DP)-6.72E+2_DP*g-3.36E+2_DP)*s1*s2+l&
            &**2*(l*(g*(g*(g*(5.376000000000001E+3_DP&
            &*g+1.0752000000000002E+4_DP)+6.384E+3_DP)+1.008E+3_DP)*l+g*(g&
            &*(1.6128E+4_DP*g+2.4191999999999997E+4_DP)+9.576E+3_DP)&
            &+7.559999999999999E+2_DP)+g*(2.6880000000000004E+3_DP*g+2.6880000000000004E+3_DP)+5.32E+2_DP))&
            &+l**2*((g*(g*(2.24E+3_DP*g+3.36E+3_DP)+1.26E+3_DP)+7.E&
            &+1_DP)*l+g*(3.36E+3_DP*g+3.36E+3_DP)+6.3E+2_DP)*s1*s2+l**3&
            &*(g*(g*(g*((-1.2544000000000002E&
            &+4_DP*g)-2.5088E+4_DP)-1.4895999999999998E+4_DP)-2.352E+3_DP)*l+g*(g&
            &*((-1.2544000000000002E+4_DP*g)-1.8816E+4_DP)-7.447999999999999E+3_DP)-5.88E+2_DP))+l*&
            &*2*((g*(g*((-4.032E+3_DP*g)-6.048E+3_DP)-2.268E+3_DP)-1.26E&
            &+2_DP)*l+g*((-1.3440000000000002E+3_DP*g)-1.3440000000000002E&
            &+3_DP)-2.52E+2_DP)*s1*s2+l**3*(g*(g*(g*(1.4336E+4_DP*g+2.8672E&
            &+4_DP)+1.7024E+4_DP)+2.6880000000000004E+3_DP)*l+g*(g&
            &*(3.584E+3_DP*g+5.376000000000001E+3_DP)+2.1280000000000002E+3_DP)+1.68E&
            &+2_DP))+(g*(g*(3.1360000000000005E+3_DP*g+4.704E&
            &+3_DP)+1.764E+3_DP)+9.800000000000001E+1_DP)*l**3*s1*s2+g*(g*(g&
            &*((-8.064E+3_DP*g)-1.6128E+4_DP)-9.576E+3_DP)-1.5119999999999997E+3_DP)*l*&
            &*4)+(g*(g*((-8.959999999999999E&
            &+2_DP*g)-1.3440000000000002E+3_DP)-5.04E+2_DP)-2.7999999999999997E+1_DP)*l**3*s1*s2+g*(g&
            &*(g*(1.7919999999999997E+3_DP*g+3.584E+3_DP)+2.1280000000000002E+3_DP)+3.36E&
            &+2_DP)*l**4))/(l**3*(s-1.E+0_DP)**3*(s**2-2.E+0_DP*g*l*s+2.E+0_DP*g&
            &*l)*(s**2-2.E+0_DP*g*l*s-2.E+0_DP*l*s+2.E+0_DP*g*l+2.E+0_DP*l)*(s2+s1))
        IF (M== 3 ) RETURN 

    ENDFUNCTION




    ELEMENTAL FUNCTION XLOG(X) RESULT(RES)
        REAL(QP), INTENT(IN) ::X
        REAL(QP) :: RES
        RES=R_ZERO
        IF (X<TINY(X)*10) RETURN
        RES=X*LOG(X)
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG1(X,Y) RESULT(RES)
        REAL(QP), INTENT(IN) ::X, Y
        REAL(QP) :: RES
        REAL(QP) :: U
        IF (ABS(X) <10*TINY(X)) THEN
            RES=R_ZERO
            RETURN
        ENDIF
        U=X/Y
        IF (ABS(U) < 1e-4) THEN
            RES=(U*(U*((4.0_DP-3.0_DP*U)*U-6.0_DP)+12.0_DP))/12.0_DP
        ELSE
            RES=LOG(R_ONE+U)
        ENDIF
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

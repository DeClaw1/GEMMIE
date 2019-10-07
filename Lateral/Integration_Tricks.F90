
MODULE  INTEGRATION_TRICKS
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
CONTAINS

    ELEMENTAL  FUNCTION THETA_THETA_POLAR_CORR_FUNC(x,y,A) RESULT(RES)
        REAL(DP), INTENT(IN):: x, y, A
        REAL(DP) :: RES
        RES=R_ZERO
        IF ((x==y) .AND. A==0) RETURN
        RES=LOG(((x-y)/R_TWO)**2+x*y*A**2)
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_CORR_LIN(x,y,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x,y, q
        REAL(DP) ::RES
        RES=LOG ( (x-y)**2/4.0_DP+q**2)
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_CORR_SIN(x,y,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x,y, q
        REAL(DP) ::RES
        RES=LOG ( SIN((x-y)/2.0_DP)**2+q**2)
    ENDFUNCTION

    FUNCTION INTEGRATE_THETA_THETA_POLAR(x1,x2,y1,y2,A, A1) RESULT(RES)
        REAL(DP), INTENT(IN):: x1, x2, y1, y2, A
        REAL(DP), OPTIONAL, INTENT(IN) ::A1
        REAL(DP) :: RES
        REAL(DP) :: B, B2
        REAL(DP) :: log_r_x1y1
        REAL(DP) :: log_r_x1y2
        REAL(DP) :: log_r_x2y1
        REAL(DP) :: log_r_x2y2
        REAL(DP) :: P, Q1, Q2
        REAL(DP) :: A12, A22
        B=SQRT(R_ONE-A**2)
        A12=4.0_DP*A**2-2.0_DP
    
        IF (PRESENT(A1)) THEN
            B2=SQRT(R_ONE-A1**2)
            A22=4.0_DP*A1**2-2.0_DP
            log_r_x1y1=-LOG_DIST2(x1, y1, A12, A22)
            log_r_x1y2= LOG_DIST2(x1, y2, A12, A22)
            log_r_x2y1= LOG_DIST2(x2, y1, A12, A22)
            log_r_x2y2=-LOG_DIST2(x2, y2, A12, A22)
        ELSE

            log_r_x1y1=-LOG_DIST(x1,y1,A12)
            log_r_x1y2= LOG_DIST(x1,y2,A12)
            log_r_x2y1= LOG_DIST(x2,y1,A12)
            log_r_x2y2=-LOG_DIST(x2,y2,A12)
        ENDIF

        P = log_r_x1y1+ log_r_x1y2&
            + log_r_x2y1+ log_r_x2y2
        IF ( .NOT. PRESENT(A1)) P=P -(2.0_DP*LOG(2.0_DP)+3.0_DP)*(x2-x1)*(y2-y1)
        Q1=R_ZERO
        Q2=R_ZERO
        IF (A /= R_ZERO ) THEN
            Q1=CALC_Q1(x1, x2, y1, y2, A)
            Q2=CALC_Q2(x1, x2, y1, y2, A12)
        ENDIF
        IF (PRESENT(A1)) THEN
            RES=P-Q1*B*R_TWO*A+Q2*A**2
            Q1=R_ZERO
            Q2=R_ZERO
            IF (A1 /= R_ZERO ) THEN
                Q1=CALC_Q1(x1, x2, y1, y2, A1)
                Q2=CALC_Q2(x1, x2, y1, y2, A22)
            ENDIF
            RES=RES+Q1*B2*R_TWO*A1+Q2*A1**2
        ELSE
            RES=P+Q1*B*R_TWO*A+Q2*A**2
        ENDIF
    CONTAINS 
        FUNCTION LOG_DIST(x,y,C) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, C
            REAL(DP) :: RES
            RES=R_ZERO
            IF (x==y) RETURN
            RES=(x-y)**2*LOG(y**2+C*x*y+x**2)/R_TWO
        ENDFUNCTION
        FUNCTION LOG_DIST2(x,y,C1, C2) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, C1, C2
            REAL(DP) :: RES
            RES=R_ZERO
            IF (x==y) RETURN
            RES=(x-y)**2*LOG((y**2+C2*x*y+x**2)/(y**2+C1*x*y+x**2))/R_TWO
        ENDFUNCTION
        FUNCTION CALC_Q1(x1,x2,y1,y2,A) RESULT(Q)
            REAL(DP), INTENT(IN):: x1, x2, y1, y2, A
            REAL(DP) :: Q
            REAL(DP) :: A2, A21,  A22
            Q=R_ZERO
            IF (A /= R_ZERO ) THEN
                A2=A*SQRT(R_ONE-A**2)*R_TWO
                A21=R_TWO*A**2-R_ONE
                IF (y2 /= R_ZERO) &
                    Q=Q+y2**2*ATAN((A2*(x2-x1)*y2)/(y2*(y2+A21*x2+A21*x1)+x1*x2))
                IF (x2 /= R_ZERO) &
                    Q=Q+x2**2*ATAN((A2*x2*(y2-y1))/((y1+A21*x2)*y2+A21*x2*y1+x2**2))
                IF (x1 /= R_ZERO) &
                    Q=Q -x1**2*ATAN((A2*x1*(y2-y1))/((y1+A21*x1)*y2+A21*x1*y1+x1**2))
                IF (y1 /= R_ZERO) &
                    Q=Q-y1**2*ATAN((A2*(x2-x1)*y1)/(y1*(y1+A21*x2+A21*x1)+x1*x2))
            ENDIF
        ENDFUNCTION
        FUNCTION CALC_Q2(x1,x2,y1,y2,C) RESULT(Q2)
            REAL(DP), INTENT(IN):: x1, x2, y1, y2, C
            REAL(DP) :: Q2
            Q2=R_ZERO 
            IF (y2/=R_ZERO) &
                Q2=Q2+y2**2*LOG((y2**2+C*x2*y2+x2**2)/(y2**2+C*x1*y2+x1**2))
            IF (x2/=R_ZERO) &
                Q2=Q2+x2**2*  LOG((y2**2+C*x2*y2+x2**2)/(y1**2+C*x2*y1+x2**2))
            IF (x1/=R_ZERO) &
                Q2=Q2+x1**2*   LOG((y1**2+C*x1*y1+x1**2)/(y2**2+C*x1*y2+x1**2))
            IF (y1/=R_ZERO) &
                Q2=Q2+y1**2*  LOG((y1**2+C*x1*y1+x1**2)/(y1**2+C*x2*y1+x2**2))
        ENDFUNCTION
    ENDFUNCTION


    FUNCTION INTEGRATE_LOG_CORR_LIN(x1,x2,y1,y2,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
        REAL(DP) ::RES
        REAL(DP) ::A0, A1, A2
        REAL(DP) :: log_r_x1y1
        REAL(DP) :: log_r_x1y2
        REAL(DP) :: log_r_x2y1
        REAL(DP) :: log_r_x2y2
        REAL(DP) :: q2,q4

        log_r_x1y1=-LOG_DIST_CHECK(x1, y1, q)
        log_r_x1y2= LOG_DIST_CHECK(x1, y2, q)
        log_r_x2y1= LOG_DIST_CHECK(x2, y1, q)
        log_r_x2y2=-LOG_DIST_CHECK(x2, y2, q)

        A0 = log_r_x1y1+ log_r_x1y2&
            + log_r_x2y1+ log_r_x2y2

        A0=A0 -(LOG(4.0_DP)+3.0_DP)*(x2-x1)*(y2-y1)

        A1=R_ZERO
        A2=R_ZERO
        IF (q/=R_ZERO) THEN
            q2=q*R_TWO
            q4=q**2*4.0_DP
            IF (y2/=R_ZERO) &
                A1=A1+ y2*ATAN((q2*(x2-x1))/(y2*(y2-x2-x1)+x1*x2+q4))
            IF (x2/=R_ZERO) &
                A1=A1 + x2*ATAN((q2*(y2-y1))/((y1-x2)*y2-x2*y1+x2**2+q4))
            IF (x1/=R_ZERO) &
                A1= A1 -x1*ATAN((q2*(y2-y1))/((y1-x1)*y2-x1*y1+x1**2+q4))
            IF (y1/=R_ZERO) &
                A1=A1 -y1*ATAN((q2*(x2-x1))/(y1*(y1-x2-x1)+x1*x2+q4))
            A1=A1*4.0_DP
            log_r_x1y1=LOG_DIST(x1, y1, q)
            log_r_x1y2=LOG_DIST(x1, y2, q)
            log_r_x2y1=LOG_DIST(x2, y1, q)
            log_r_x2y2=LOG_DIST(x2, y2, q)
            A2=2.0_DP*(log_r_x2y2-log_r_x2y1-log_r_x1y2+log_r_x1y1)
        ENDIF

        RES=q*(A2*q+A1)+A0

    CONTAINS
        FUNCTION LOG_DIST_CHECK(x,y,Q) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, Q
            REAL(DP) :: RES
            RES=R_ZERO
            IF (x==y) RETURN
            RES=(x-y)**2*LOG_DIST(x,y,Q)/R_TWO
        ENDFUNCTION
        FUNCTION LOG_DIST(x,y,Q) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, Q
            REAL(DP) :: RES
            RES=LOG( (x-y)**2+4.0_DP*Q**2)
        ENDFUNCTION
    ENDFUNCTION
END MODULE  INTEGRATION_TRICKS

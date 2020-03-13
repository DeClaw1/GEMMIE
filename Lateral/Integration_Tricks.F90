
MODULE  INTEGRATION_TRICKS
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    REAL(DP), PARAMETER :: HIGH_LATTITUDES=PI/6.0_DP
CONTAINS

    ELEMENTAL  FUNCTION THETA_THETA_POLAR_CORR_FUNC(x,y,A) RESULT(RES)
        REAL(DP), INTENT(IN):: x, y, A
        REAL(DP) :: RES
        RES=R_ZERO
        IF ((x==y) .AND. A==0) RETURN
        RES=LOG(((x-y)/R_TWO)**2+x*y*A**2)
    ENDFUNCTION

    ELEMENTAL FUNCTION THETA_THETA_POLAR_CORR_DERIV(x,y,t) RESULT(RES)
        REAL(DP), INTENT(IN)::x, y, t
        REAL(DP) ::RES
        RES=R_ZERO
        IF (t<R_ZERO) RETURN
        RES=((4.0_DP*t**2-2.0_DP)*x*y+2.0_DP*x**2)/(y*(y+(4.0_DP*t**2-2.0_DP)*x)+x**2)
    ENDFUNCTION



    ELEMENTAL FUNCTION LOG_CORR_LIN(x,y,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x,y, q
        REAL(DP) ::RES
        RES=R_ZERO
!        IF (q<0) RETURN
        RES=LOG ( (x-y)**2/4.0_DP+q**2)
    ENDFUNCTION
#define terms_4
    ELEMENTAL FUNCTION LOG_CORR_SIN(x,y,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x,y, q
        REAL(DP) ::RES
        REAL(DP) :: t2, r2
!        IF (q<0) RETURN
        t2=(x-y)**2/4.0_DP
        r2=t2+q**2
        RES=LOG(r2)+&
#ifdef terms_4
            (t2**2*(t2*(4.E+0_DP*r2-5.E+0_DP*t2)-3.E+1_DP&
                &*r2))/(9.E+1_DP*r2**2)
#endif
#ifdef terms_8
            (t2**2*(t2*(t2*(t2*(t2*(t2*(2.8E+2_DP*r2-1.75E+2_DP&
                &*t2)+r2*((-1.1599999999999999E+2_DP*r2)-7.E+2_DP))+r2**2*(8.E&
                &+0_DP*r2+8.4E+2_DP))+r2**2*((-1.8E+2_DP*r2)-3.15E+3_DP))+2.52E+3_DP&
                &*r2**3)-1.89E+4_DP*r2**3))/(5.67E+4_DP*r2**4)
#endif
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
            RES=P-Q1*B*R_TWO*A-Q2*A**2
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


    FUNCTION INTEGRATE_THETA_THETA_POLAR_DERIV(x1,x2,y1,y2,t) RESULT(RES)
        REAL(DP), INTENT(IN):: x1, x2, y1, y2, t
        REAL(DP) :: RES
        REAL(DP) ::A0, A1, A2
        RES=R_ZERO
        IF (t<R_ZERO) RETURN

        A2=CALC_A2(x1,x2,y1,y2,t)
        A0=-A2/R_TWO+(x2-x1)*(y2-y1)
        A1=R_ZERO
        if (t>R_ZERO) A1=CALC_A1(x1,x2,y1,y2,t)
        RES=t*(A2*t+A1)+A0

        CONTAINS
            FUNCTION CALC_A2(x1,x2,y1,y2,t) RESULT(A2)
                REAL(DP), INTENT(IN):: x1, x2, y1, y2, t
                REAL(DP) :: A2
                REAL(DP) ::q
                A2=R_ZERO
                q=4.0_DP*t**2-2.0_DP
                IF (y2/=x2) A2=A2+(y2**2-x2**2)*LOG(y2**2+q*x2*y2+x2**2)
                IF (y2/=x1) A2=A2+(x1**2-y2**2)*LOG(y2**2+q*x1*y2+x1**2)
                IF (y1/=x2) A2=A2+(x2**2-y1**2)*LOG(y1**2+q*x2*y1+x2**2)
                IF (y1/=x1) A2=A2+(y1**2-x1**2)*LOG(y1**2+q*x1*y1+x1**2)
                A2=-A2
            ENDFUNCTION

            FUNCTION CALC_A1(x1,x2,y1,y2,t) RESULT(A1)
                REAL(DP), INTENT(IN):: x1, x2, y1, y2, t
                REAL(DP) ::A1
                REAL(DP) :: B, B2
                A1=R_ZERO
                B=SQRT(R_ONE-t**2)
                B2=R_TWO*B*(t**2+R_ONE)

                IF (y2/=0) A1=A1+y2**2*ATAN((B2*t*(x2-x1)*y2)/(y2*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*y2+&
                    (2.0_DP*B**2*t**2-B**2)*x2+(2.0_DP*B**2*t**2-B**2)*x1)+B**2*x1*x2))

                IF (x2/=0) A1=A1-x2**2*ATAN((B2*t*(y2-y1)*x2)/(x2*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*x2+&
                    (2.0_DP*B**2*t**2-B**2)*y1+(2.0_DP*B**2*t**2-B**2)*y2)+B**2*y2*y1))

                IF (y1/=0) A1=A1-y1**2*ATAN((B2*t*(x2-x1)*y1)/(y1*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*y1+&
                    (2.0_DP*B**2*t**2-B**2)*x2+(2.0_DP*B**2*t**2-B**2)*x1)+B**2*x1*x2))

                IF (x1/=0) A1=A1+x1**2*ATAN((B2*t*(y2-y1)*x1)/(x1*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*x1+&
                    (2.0_DP*B**2*t**2-B**2)*y1+(2.0_DP*B**2*t**2-B**2)*y2)+B**2*y2*y1))

                A1=A1*B*R_TWO

            ENDFUNCTION



        ENDFUNCTION


    FUNCTION INTEGRATE_LOG_CORR_LIN(x1,x2,y1,y2,q,q1) RESULT(RES)
        REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
        REAL(DP), OPTIONAL, INTENT(IN)::q1
        REAL(DP) ::RES
        REAL(DP) ::A0, A1, A2, q0
        REAL(DP) :: log_r_x1y1
        REAL(DP) :: log_r_x1y2
        REAL(DP) :: log_r_x2y1
        REAL(DP) :: log_r_x2y2

        RES=R_ZERO
        IF ( PRESENT(q1) ) THEN
                log_r_x1y1=-LOG_DIST2(x1, y1, q, q1)
                log_r_x1y2= LOG_DIST2(x1, y2, q, q1)
                log_r_x2y1= LOG_DIST2(x2, y1, q, q1)
                log_r_x2y2=-LOG_DIST2(x2, y2, q, q1)
                A0 = log_r_x1y1+ log_r_x1y2&
                    + log_r_x2y1+ log_r_x2y2
        ELSE
            log_r_x1y1=-LOG_DIST_CHECK(x1, y1, q)
            log_r_x1y2= LOG_DIST_CHECK(x1, y2, q)
            log_r_x2y1= LOG_DIST_CHECK(x2, y1, q)
            log_r_x2y2=-LOG_DIST_CHECK(x2, y2, q)

            A0 = log_r_x1y1+ log_r_x1y2&
                + log_r_x2y1+ log_r_x2y2

            A0=A0 -(LOG(4.0_DP)+3.0_DP)*(x2-x1)*(y2-y1)
        ENDIF
        A1=R_ZERO
        A2=R_ZERO
        IF (q>R_ZERO) THEN
            A1=CALC_A1(x1, x2, y1, y2, q)
            A2=CALC_A2(x1, x2, y1, y2, q)
        ENDIF
        IF (PRESENT(q1)) THEN
                RES=-q*(A2*q+A1)+A0
            A1=R_ZERO
            A2=R_ZERO
            IF (q1>R_ZERO) THEN
                A1=CALC_A1(x1, x2, y1, y2, q1)
                A2=CALC_A2(x1, x2, y1, y2, q1)
            ENDIF
            RES=q1*(A2*q1+A1)+RES
        ELSE
            RES=q*(A2*q+A1)+A0
        ENDIF 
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

        FUNCTION LOG_DIST2(x, y, Q1, Q2) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, Q1, Q2
            REAL(DP) :: RES
            RES=R_ZERO
            IF (x==y) RETURN
            RES=(x-y)**2*LOG( ( (x-y)**2+4.0_DP*Q2**2)/( (x-y)**2+4.0_DP*Q1**2))/R_TWO
        ENDFUNCTION
        FUNCTION CALC_A1(x1,x2,y1,y2,q) RESULT(A1)
            REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
            REAL(DP) ::A1
            REAL(DP)::q2,q4
            A1=R_ZERO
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
        ENDFUNCTION

        FUNCTION CALC_A2(x1,x2,y1,y2,q) RESULT(A2)
            REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
            REAL(DP) :: A2
            REAL(DP) :: log_r_x1y1
            REAL(DP) :: log_r_x1y2
            REAL(DP) :: log_r_x2y1
            REAL(DP) :: log_r_x2y2
            log_r_x1y1=LOG_DIST(x1, y1, q)
!            PRINT*,x1, y2, q
            log_r_x1y2=LOG_DIST(x1, y2, q)
            log_r_x2y1=LOG_DIST(x2, y1, q)
            log_r_x2y2=LOG_DIST(x2, y2, q)
            A2=2.0_DP*(log_r_x2y2-log_r_x2y1-log_r_x1y2+log_r_x1y1)
        ENDFUNCTION
    ENDFUNCTION

    FUNCTION INTEGRATE_LOG_CORR_SIN(x1,x2,y1,y2,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
        REAL(DP) ::RES
        REAL(DP) :: T(2,2),A(2,2)
        T(1,1)=(x1-y1)/R_TWO
        T(1,2)=(x1-y2)/R_TWO
        T(2,1)=(x2-y1)/R_TWO
        T(2,2)=(x2-y2)/R_TWO

        T=ABS(T)
        !PRINT*,t,q
        A=-CALCULATE_INT(T,q)*4.0_DP
        RES=INTEGRATE_LOG_CORR_LIN(x1,x2,y1,y2,q)
        RES=RES+A(1,1)+A(2,2)-A(1,2)-A(2,1)
    CONTAINS
        ELEMENTAL FUNCTION CALCULATE_INT(t,q) RESULT(RES)
            REAL(DP), INTENT(IN) :: t,q
            REAL(DP) ::RES
            REAL(DP), PARAMETER :: THRESHOLD=EPSILON(R_ONE)**(0.5_DP)
            IF (t>=q*THRESHOLD) THEN
                RES=CALC_A0(t)+CALC_FOR_NON_ZERO_Q(t,q)
            ELSE
                
                RES=CALC_FOR_LARGE_Q(t,q)
            ENDIF
        ENDFUNCTION

        ELEMENTAL   FUNCTION CALC_A0(t) RESULT(RES)
            REAL(DP), INTENT(IN) :: t
            REAL(DP) ::RES
            REAL(DP) ::t2
            RES=R_ZERO
            IF (t==R_ZERO) RETURN
            t2=t**2
#ifdef terms_4
            RES=3.7037037037037035E-4_DP*t2**2*((-1.E+0_DP*t2)-7.5E+1_DP)
#endif
#ifdef terms_8
            RES=(8.398421096833796E-8_DP*t2**4*(1.E+0_DP*t2*(1.E&
                &+0_DP*t2*((-7.E+0_DP*t2)-1.5E+2_DP)-4.41E+3_DP)-3.3075E+5_DP))/(t2+q**2)**2
#endif
        ENDFUNCTION



        ELEMENTAL    FUNCTION CALC_FOR_NON_ZERO_Q(t,q) RESULT(RES)
            REAL(DP), INTENT(IN) :: t,q
            REAL(DP) ::RES
            REAL(DP) ::t2
            REAL(DP) ::log_q, log_t1, atan_tq
            RES=R_ZERO
            IF ( q<= SQRT(TINY(R_ONE)) ) RETURN
            t2=t*t
            log_q=LOG(q)
            log_t1=LOG(t2+q*q)
            atan_tq=ATAN(t/q)
#ifdef terms_4
            RES=5.555555555555556E-3_DP*q**2*(1.E+0_DP*q*(1.E&
                &+0_DP*q*((-1.1000000000000001E+1_DP*t2)+1.E+0_DP*q*(2.7E+1_DP*atan_tq&
                &*t+1.E+0_DP*(3.2E+1_DP*log_q-1.6E+1_DP*log_t1)*q)+3.E&
                &+1_DP*log_t1-6.E+1_DP*log_q)-6.E+1_DP*atan_tq*t)+1.E+0_DP*t2*(t2+3.E+1_DP))

#endif
#ifdef terms_8
            RES=(1.0498026371042243E-8_DP*q**2*(1.E+0_DP*q*(1.E+0_DP&
                &*q*(1.E+0_DP*q*(1.E+0_DP*q*(1.E+0_DP*q*(1.E+0_DP*q*(1.E+0_DP&
                &*q*(1.E+0_DP*q*(1.E+0_DP*q*(1.E+0_DP*q*(1.E+0_DP&
                &*((-7.74144E+6_DP*log_t1)+1.5482880000000002E+7_DP*log_q-1.917405E+6_DP)&
                &*t2+1.E+0_DP*q*(5.788125E+6_DP*atan_tq*t+1.E+0_DP&
                &*(7.74144E+6_DP*log_q-3.87072E+6_DP*log_t1)*q)+5.4432E+6_DP&
                &*log_t1-1.08864E+7_DP*log_q)+1.1576249999999999E+7_DP*atan_tq*t*t2-8.505E+6_DP&
                &*atan_tq*t)+1.E+0_DP*t2*(1.E+0_DP*((-3.87072E+6_DP*log_t1)&
                &+7.74144E+6_DP*log_q-3.840795E+6_DP)*t2+1.08864E+7_DP&
                &*log_t1-2.17728E+7_DP*log_q+3.0618E+6_DP)-8.4672E+6_DP*log_t1+1.69344E+7_DP&
                &*log_q)+1.E+0_DP*t2*(5.788125E+6_DP*atan_tq*t*t2-1.701E+7_DP&
                &*atan_tq*t)+1.42884E+7_DP*atan_tq*t)+1.E+0_DP*t2*(1.E+0_DP&
                &*t2*((-1.79676E+6_DP*t2)+5.4432E+6_DP*log_t1-1.08864E+7_DP&
                &*log_q+6.0102E+6_DP)-1.69344E+7_DP*log_t1+3.38688E+7_DP&
                &*log_q-5.8212E+6_DP)+1.5875999999999998E+7_DP*log_t1-3.1752E+7_DP*log_q)+1.E&
                &+0_DP*t2*(2.85768E+7_DP*atan_tq*t-8.505E+6_DP*atan_tq*t&
                &*t2)-3.1752E+7_DP*atan_tq*t)+1.E+0_DP*t2*(1.E+0_DP*t2*(1.E&
                &+0_DP*t2*(1.1843999999999999E+5_DP*t2+2.7216E+6_DP)-8.4672E+6_DP*log_t1&
                &+1.69344E+7_DP*log_q-1.1113200000000001E+7_DP)+3.1752E&
                &+7_DP*log_t1-6.3504E+7_DP*log_q+1.5875999999999998E+7_DP))+1.E+0_DP&
                &*t2*(1.42884E+7_DP*atan_tq*t*t2-6.3504E+7_DP*atan_tq*t))+1.E+0_DP*t2*&
                &*2*(1.E+0_DP*t2*(1.E+0_DP*t2*((-1.7976E+4_DP&
                &*t2)-1.944E+5_DP)-4.79808E+6_DP)+1.5875999999999998E+7_DP*log_t1-3.1752E&
                &+7_DP*log_q+2.9106E+7_DP))-3.1752E+7_DP*atan_tq*t*t2**2)+1.E+0_DP*t2*&
                &*3*(1.E+0_DP*t2*(1.E+0_DP*t2*(2.4080000000000001E+3_DP*t2&
                &+3.12E+4_DP)+4.5864E+5_DP)+1.0584E+7_DP)))/(t2+q**2)**2
#endif
        ENDFUNCTION

        ELEMENTAL       FUNCTION CALC_FOR_LARGE_Q(t,q) RESULT(RES)
            REAL(DP), INTENT(IN) :: t,q
            REAL(DP) :: RES
            REAL(DP) :: K, K2
            REAL(DP) :: t2
            RES=R_ZERO
            IF (t==R_ZERO) RETURN
            K=t/q
            K2=K**2
            t2=t**2
#ifdef terms_4
            RES=K2*(K2*t2*&
                &*2*(5.952380952380952E-3_DP-1.1111111111111112E-3_DP*t2)+&
                t2**2*(7.936507936507936E-4_DP*t2-1.1111111111111112E-2_DP)&
                &)
#endif
#ifdef terms_8
            RES=K2*(K2*t2**2*(t2*(t2*(1.3628346961680296E-4_DP-1.2016202492392969E-5_DP*t2)&
                -1.1111111111111112E-3_DP)+5.952380952380952E-3_DP)+t2**2*(t2*(t2*(1.0688899577788466E-6_DP*t2&
                -3.527336860670194E-5_DP)+7.936507936507936E-4_DP)-1.1111111111111112E-2_DP))
#endif
        ENDFUNCTION
    ENDFUNCTION


    FUNCTION GET_CORRECTORS_FOR_LP_MATCH(phi_r, theta_r, phi_s, theta_s) RESULT(RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(:,:), theta_s(:,:)
        REAL(DP) :: RES(SIZE(phi_s,1), SIZE(phi_s,2),4)
        REAL(DP) :: c
        c=SIN(theta_r)

        RES(:,:,1) = -(2.E+0_DP&
            &*(theta_s-1.E+0_DP*theta_r-1.E+0_DP*c*phi_s+1.E+0_DP*c*phi_r)*(theta_s-1.E&
            &+0_DP*theta_r+1.E+0_DP*c*phi_s-1.E+0_DP*c*phi_r))/(theta_s&
            &**2-2.E+0_DP*theta_r*theta_s+theta_r**2+1.E+0_DP*c**2*phi_s**2-2.E+0_DP*c*&
            &*2*phi_r*phi_s+1.E+0_DP*c**2*phi_r**2)**2
        RES(:,:,2) = -(4.E+0_DP*c*&
            &*2*(phi_s-1.E+0_DP*phi_r)*(theta_s-1.E+0_DP*theta_r))/(theta_s**2-2.E+0_DP&
            &*theta_r*theta_s+theta_r**2+1.E+0_DP*c**2*phi_s**2-2.E+0_DP*c**2*phi_r*phi_s&
            &+1.E+0_DP*c**2*phi_r**2)**2
        RES(:,:,3) = -(4.E+0_DP*c*&
            &*2*(phi_s-1.E+0_DP*phi_r)*(theta_s-1.E+0_DP*theta_r))/(theta_s**2-2.E+0_DP&
            &*theta_r*theta_s+theta_r**2+1.E+0_DP*c**2*phi_s**2-2.E+0_DP*c**2*phi_r*phi_s&
            &+1.E+0_DP*c**2*phi_r**2)**2
        RES(:,:,4) = (2.E+0_DP*c**2&
            &*(theta_s-1.E+0_DP*theta_r-1.E+0_DP*c*phi_s+1.E+0_DP*c*phi_r)*(theta_s-1.E&
            &+0_DP*theta_r+1.E+0_DP*c*phi_s-1.E+0_DP*c*phi_r))/(theta_s&
            &**2-2.E+0_DP*theta_r*theta_s+theta_r**2+1.E+0_DP*c**2*phi_s**2-2.E+0_DP*c&
            &**2*phi_r*phi_s+1.E+0_DP*c**2*phi_r**2)**2
        RES=RES*c
    ENDFUNCTION

    FUNCTION GET_INTEGRALS_FOR_LP_MATCH(phi_r, theta_r, phi_s, theta_s) RESULT(RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP) :: RES(4)
        REAL(DP) :: c,a ,b ,q, dphi, dtheta
        c=SIN(theta_r)
        dphi=phi_s(2)-phi_s(1)
        dtheta=theta_s(2)-theta_s(1)
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        q=dtheta/dphi

        RES(1) = (2.E+0_DP*atan((1.E+0_DP&
            &*q*(1.E+0_DP*b*(1.E+0_DP-1.E+0_DP*b)*c*q**2+1.E+0_DP*a*(a-1.E+0_DP)*c&
            &**3))/(1.E+0_DP*q**2*(1.E+0_DP*b**2*(1.E+0_DP*b*(b-2.E+0_DP)+1.E&
            &+0_DP)*q**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(1.E&
            &+0_DP*a*(2.E+0_DP*a-2.E+0_DP)+1.E+0_DP)*b+1.E+0_DP*a*(2.E&
            &+0_DP-2.E+0_DP*a)-1.E+0_DP)+1.E+0_DP*a*(a-1.E+0_DP))*c**2)+1.E+0_DP*a*&
            &*2*(1.E+0_DP*a*(a-2.E+0_DP)+1.E+0_DP)*c**4)))/c
        RES(2) = log((1.E+0_DP*(1.E+0_DP*b**2*q**2+1.E+0_DP&
            &*a**2*c**2)*(1.E+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q*&
            &*2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2))/((1.E+0_DP*b**2*q*&
            &*2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2)*(1.E+0_DP*(b&
            &**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*a**2*c**2)))
        RES(3) = log((1.E+0_DP*(1.E+0_DP*b**2*q**2+1.E+0_DP&
            &*a**2*c**2)*(1.E+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q*&
            &*2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2))/((1.E+0_DP*b**2*q*&
            &*2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2)*(1.E+0_DP*(b&
            &**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*a**2*c**2)))
        RES(4) = 2.E+0_DP*c*atan((1.E+0_DP&
            &*q*(1.E+0_DP*b*(b-1.E+0_DP)*c*q**2+1.E+0_DP*a*(1.E+0_DP-1.E+0_DP*a)*c&
            &**3))/(1.E+0_DP*q**2*(1.E+0_DP*b**2*(1.E+0_DP*b*(b-2.E+0_DP)+1.E&
            &+0_DP)*q**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(1.E&
            &+0_DP*a*(2.E+0_DP*a-2.E+0_DP)+1.E+0_DP)*b+1.E+0_DP*a&
            &*(2.E+0_DP-2.E+0_DP*a)-1.E+0_DP)+1.E+0_DP*a*(a-1.E+0_DP))*c**2)+1.E+0_DP*a*&
            &*2*(1.E+0_DP*a*(a-2.E+0_DP)+1.E+0_DP)*c**4))
        RES=RES*c
    ENDFUNCTION

    FUNCTION GET_CORRECTORS_FOR_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s) RESULT(RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(:,:), theta_s(:,:)
        REAL(DP) :: RES(SIZE(phi_s,1), SIZE(phi_s,2),4)
        REAL(DP) :: c
        c=SIN(theta_r)

        RES(:,:,1) = 1.E+0_DP*(theta_s-1.E&
            &+0_DP*theta_r)*(theta_s**2-2.E+0_DP*theta_r*theta_s+theta_r**2+1.E+0_DP*c*&
            &*2*phi_s**2-2.E+0_DP*c**2*phi_r*phi_s+1.E+0_DP*c**2*phi_r**2)**((-3.E+0)/2.E+0)
        RES(:,:,2) = 1.E+0_DP*c**2*(phi_s-1.E&
            &+0_DP*phi_r)*(theta_s**2-2.E+0_DP*theta_r*theta_s+theta_r**2+1.E+0_DP*c&
            &**2*phi_s**2-2.E+0_DP*c**2*phi_r*phi_s+1.E+0_DP*c**2*phi_r**2)**((-3.E+0)/2.E+0)
        RES(:,:,3) = -1.E+0_DP*(theta_s-1.E&
            &+0_DP*theta_r)*(theta_s**2-2.E+0_DP*theta_r*theta_s+theta_r**2+1.E+0_DP*c&
            &**2*phi_s**2-2.E+0_DP*c**2*phi_r*phi_s+1.E+0_DP*c**2*phi_r**2)**((-3.E+0)/2.E+0)
        RES(:,:,4) = -1.E+0_DP*c**2*(phi_s-1.E&
            &+0_DP*phi_r)*(theta_s**2-2.E+0_DP*theta_r*theta_s+theta_r**2+1.E+0_DP*c&
            &**2*phi_s**2-2.E+0_DP*c**2*phi_r*phi_s+1.E+0_DP*c**2*phi_r**2)**((-3.E+0)/2.E+0)
        RES=RES*c
    ENDFUNCTION

    FUNCTION GET_INTEGRALS_FOR_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s) RESULT(RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP) :: RES(4)
        REAL(DP) :: c,a ,b ,q, dphi, dtheta
        c=SIN(theta_r)
        dphi=phi_s(2)-phi_s(1)
        dtheta=theta_s(2)-theta_s(1)
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        q=dtheta/dphi

        RES(1) = (1.E+0_DP*log((1.E+0_DP*(sqrt(1.E+0_DP*b*&
            &*2*q**2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c)*(sqrt(1.E&
            &+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*(a**2-2.E+0_DP*a&
            &+1.E+0_DP)*c**2)+1.E+0_DP*(a-1.E+0_DP)*c))/((sqrt(1.E+0_DP*b**2*q&
            &**2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2)&
            &+1.E+0_DP*(a-1.E+0_DP)*c)*(sqrt(1.E+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*a&
            &**2*c**2)+1.E+0_DP*a*c))))/c
        RES(2) = log((1.E+0_DP*(sqrt(1.E+0_DP*b**2*q**2&
            &+1.E+0_DP*a**2*c**2)+1.E+0_DP*b*q)*(sqrt(1.E+0_DP*(b&
            &**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)&
            &*c**2)+1.E+0_DP*(b-1.E+0_DP)*q))/((sqrt(1.E+0_DP*b**2*q**2&
            &+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2)+1.E+0_DP*b*q)&
            &*(sqrt(1.E+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*a**2*c&
            &**2)+1.E+0_DP*(b-1.E+0_DP)*q)))
        RES(3) = (1.E+0_DP*log((1.E+0_DP*(sqrt(1.E+0_DP*b*&
            &*2*q**2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c*&
            &*2)+1.E+0_DP*(a-1.E+0_DP)*c)*(sqrt(1.E+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q&
            &**2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c))/((sqrt(1.E+0_DP*b**2*q*&
            &*2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c)*(sqrt(1.E+0_DP*(b&
            &**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)&
            &*c**2)+1.E+0_DP*(a-1.E+0_DP)*c))))/c
        RES(4) = log((1.E+0_DP*(sqrt(1.E+0_DP*b**2*q*&
            &*2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c**2)+1.E+0_DP*b&
            &*q)*(sqrt(1.E+0_DP*(b**2-2.E+0_DP*b+1.E+0_DP)*q**2+1.E+0_DP*a**2&
            &*c**2)+1.E+0_DP*(b-1.E+0_DP)*q))/((sqrt(1.E+0_DP*b**2*q**2+1.E+0_DP*a&
            &**2*c**2)+1.E+0_DP*b*q)*(sqrt(1.E+0_DP*(b**2-2.E+0_DP*b&
            &+1.E+0_DP)*q**2+1.E+0_DP*(a**2-2.E+0_DP*a+1.E+0_DP)*c&
            &**2)+1.E+0_DP*(b-1.E+0_DP)*q)))
        RES=RES*c
    ENDFUNCTION
END MODULE  INTEGRATION_TRICKS

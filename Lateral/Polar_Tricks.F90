
MODULE  POLAR_TRICKS
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    CONTAINS
        ELEMENTAL  FUNCTION THETA_THETA_POLAR_CORR(x,y,A) RESULT(RES)
            REAL(DP), INTENT(IN):: x, y, A
            REAL(DP) :: RES
            RES=R_ZERO
            IF ((x==y) .AND. A==0) RETURN
            RES=LOG(((x-y)/R_TWO)**2+x*y*A**2)
        ENDFUNCTION
        FUNCTION INTEGRATE_THETA_THETA_POLAR(x1,x2,y1,y2,A) RESULT(RES)
            REAL(DP), INTENT(IN):: x1, x2, y1, y2, A
            REAL(DP) :: RES
            REAL(DP) :: B
            REAL(DP) :: log_r_x1y1
            REAL(DP) :: log_r_x1y2
            REAL(DP) :: log_r_x2y1
            REAL(DP) :: log_r_x2y2
            REAL(DP) :: P, Q
            REAL(DP) :: A2, A21, A41, A22
            B=SQRT(R_ONE-A**2)
            A22=4.0_DP*A**2-2.0_DP

            log_r_x1y1=-LOG_DIST(x1,y1,A22)
            log_r_x1y2= LOG_DIST(x1,y2,A22)
            log_r_x2y1= LOG_DIST(x2,y1,A22)
            log_r_x2y2=-LOG_DIST(x2,y2,A22)

    
            P = log_r_x1y1+ log_r_x1y2&
                + log_r_x2y1+ log_r_x2y2!&
!            -(2.0_DP*log(2.0_DP)+3.0_DP)*(x2-x1)*(y2-y1)
            Q=R_ZERO
            IF (A /= R_ZERO ) THEN
                A2=A*R_TWO
                A21=A**2-R_ONE
                A41=A**4+R_ONE
                IF (y2 /= R_ZERO) &
                        & Q=Q+y2**2*ATAN((A2*(x2-x1)*y2)/(y2*(A41*y2+A21*x2+A21*x1)+x1*x2))
                IF (x2 /= R_ZERO) &
                    Q=Q+x2**2*ATAN((A2*x2*(y2-y1))/((y1+A21*x2)*y2+A21*x2*y1+A41*x2**2))

                IF (x1 /= R_ZERO) &
                   Q=Q -x1**2*ATAN((A2*x1*(y2-y1))/((y1+A21*x1)*y2+A21*x1*y1+A41*x1**2))

                IF (y1 /= R_ZERO) &
                    Q=Q-y1**2*ATAN((A2*(x2-x1)*y1)/(y1*(A41*y1+A21*x2+A21*x1)+x1*x2))
            ENDIF
            RES=P+Q*B*R_TWO*A
            CONTAINS 
                FUNCTION LOG_DIST(x,y,C) RESULT(RES)
                    REAL(DP), INTENT(IN)::x, y, C
                    REAL(DP) :: RES
                    RES=R_ZERO
                    IF (x==y) RETURN
                    RES=(x-y)**2*LOG(y**2+C*x*y+x**2)/R_TWO
                ENDFUNCTION
        ENDFUNCTION
        FUNCTION INTEGRATE_THETA_THETA_POLAR2(x1,x2,y1,y2,A1,A2) RESULT(RES)
            REAL(DP), INTENT(IN):: x1, x2, y1, y2, A1,A2
            REAL(DP) :: RES
            REAL(DP) :: B
            REAL(DP) :: log_r_x1y1
            REAL(DP) :: log_r_x1y2
            REAL(DP) :: log_r_x2y1
            REAL(DP) :: log_r_x2y2
            REAL(DP) :: P, Q1, Q2
            REAL(DP) :: A12, A22, B1, B2
            B1=SQRT(R_ONE-A1**2)
            B2=SQRT(R_ONE-A2**2)

            A12=4.0_DP*A1**2-2.0_DP
            A22=4.0_DP*A2**2-2.0_DP

            log_r_x1y1=-LOG_DIST(x1, y1, A12, A22)
            log_r_x1y2= LOG_DIST(x1, y2, A12, A22)
            log_r_x2y1= LOG_DIST(x2, y1, A12, A22)
            log_r_x2y2=-LOG_DIST(x2, y2, A12, A22)

    
            P = log_r_x1y1+ log_r_x1y2&
                + log_r_x2y1+ log_r_x2y2
            Q1=CALC_Q(x1,x2,y1,y2,A1)
            Q2=CALC_Q(x1,x2,y1,y2,A2)

            RES=P+R_TWO*(A2*B2*Q2-A1*B1*Q1)

            CONTAINS 
                FUNCTION LOG_DIST(x,y,C1, C2) RESULT(RES)
                    REAL(DP), INTENT(IN)::x, y, C1, C2
                    REAL(DP) :: RES
                    RES=R_ZERO
                    IF (x==y) RETURN
                    RES=(x-y)**2*LOG((y**2+C2*x*y+x**2)/(y**2+C1*x*y+x**2))/R_TWO
                ENDFUNCTION

                FUNCTION CALC_Q(x1,x2,y1,y2,A) RESULT(Q)
                    REAL(DP), INTENT(IN):: x1, x2, y1, y2, A
                    REAL(DP) :: Q
                    REAL(DP) :: A2, A21, A41, A22
                    Q=R_ZERO
                    IF (A /= R_ZERO ) THEN
                        A2=A*R_TWO
                        A21=A**2-R_ONE
                        A41=A**4+R_ONE
                        IF (y2 /= R_ZERO) &
                                & Q=Q+y2**2*ATAN((A2*(x2-x1)*y2)/(y2*(A41*y2+A21*x2+A21*x1)+x1*x2))
                        IF (x2 /= R_ZERO) &
                            Q=Q+x2**2*ATAN((A2*x2*(y2-y1))/((y1+A21*x2)*y2+A21*x2*y1+A41*x2**2))

                        IF (x1 /= R_ZERO) &
                           Q=Q -x1**2*ATAN((A2*x1*(y2-y1))/((y1+A21*x1)*y2+A21*x1*y1+A41*x1**2))

                        IF (y1 /= R_ZERO) &
                            Q=Q-y1**2*ATAN((A2*(x2-x1)*y1)/(y1*(A41*y1+A21*x2+A21*x1)+x1*x2))
                    ENDIF
                ENDFUNCTION
        ENDFUNCTION
END MODULE  POLAR_TRICKS

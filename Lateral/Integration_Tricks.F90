
MODULE  INTEGRATION_TRICKS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    IMPLICIT NONE
    PRIVATE
    REAL(DP), PROTECTED, PUBLIC :: HIGH_LATTITUDES=PI/60.0_DP
    REAL(DP), PARAMETER, PUBLIC:: HIGH_LATTITUDES_COLLOC=PI/30.0_DP
    REAL(DP), PARAMETER, PUBLIC:: HL_CORR=1e-6_DP
    REAL(DP), PROTECTED :: HIGH_NORTH
    REAL(DP), PROTECTED :: HIGH_SOUTH

    REAL(DP), PARAMETER :: HIGH_NORTH_COLLOC=HIGH_LATTITUDES_COLLOC+HL_CORR
    REAL(DP), PARAMETER :: HIGH_SOUTH_COLLOC=PI-HIGH_NORTH_COLLOC

    INTEGER, PARAMETER, PUBLIC  :: MATCH_DIST_1=0
    INTEGER, PARAMETER, PUBLIC  :: MATCH_DIST_2=-1
    INTEGER, PARAMETER, PUBLIC  :: USE_CORR_FOR_COLLOCATION=-2
    INTEGER, PARAMETER, PUBLIC  :: USE_CORR_FOR_GALERKIN=1
    INTEGER, PARAMETER, PUBLIC  :: SHORT_CARTESIAN_DIST=2
    INTEGER, PARAMETER, PUBLIC  :: LONG_SPHERICAL_DIST=3
    INTEGER, PARAMETER, PUBLIC  :: NEAR_NORTH_POLE=4
    INTEGER, PARAMETER, PUBLIC  :: NEAR_SOUTH_POLE=-NEAR_NORTH_POLE


    INTERFACE IN_NORTH_POLAR_AREA
        MODULE PROCEDURE IN_NORTH_POLAR_AREA2
        MODULE PROCEDURE IN_NORTH_POLAR_AREA1
    ENDINTERFACE

    INTERFACE IN_SOUTH_POLAR_AREA
        MODULE PROCEDURE IN_SOUTH_POLAR_AREA2
        MODULE PROCEDURE IN_SOUTH_POLAR_AREA1
    ENDINTERFACE

    INTERFACE IN_POLAR_AREA
        MODULE PROCEDURE IN_POLAR_AREA2
        MODULE PROCEDURE IN_POLAR_AREA_COLLOC
    ENDINTERFACE

    PUBLIC :: SET_HIGH_LATTITUDES
    PUBLIC :: IN_NORTH_POLAR_AREA_FOR_COLLOCATION
    PUBLIC :: IN_SOUTH_POLAR_AREA_FOR_COLLOCATION
    PUBLIC :: IN_NORTH_POLAR_AREA_FOR_COLLOCATION2
    PUBLIC :: IN_SOUTH_POLAR_AREA_FOR_COLLOCATION2
    PUBLIC :: IN_NORTH_POLAR_AREA
    PUBLIC :: IN_POLAR_AREA
    PUBLIC :: IN_SOUTH_POLAR_AREA
    PUBLIC :: GET_CORRECTORS_FOR_E_LP_TT_POLAR
    PUBLIC :: GET_INTEGRALS_FOR_E_LP_TT_POLAR
    PUBLIC :: GET_INTEGRALS_FOR_E_LP_POLAR
    PUBLIC :: GET_CORRECTORS_FOR_E_LP_POLAR
    PUBLIC :: INTEGRATE_THETA_THETA_POLAR
    PUBLIC :: INTEGRATE_LOG_CORR_LIN
    PUBLIC :: INTEGRATE_LOG_CORR_SIN
    PUBLIC :: LOG_CORR_LIN
    PUBLIC :: LOG_CORR_SIN
    PUBLIC :: THETA_THETA_POLAR_CORR_FUNC
    PUBLIC :: GET_CORRECTORS_FOR_E_LP_MATCH
    PUBLIC :: GET_CORRECTORS_FOR_E_LR_RL_MATCH
    PUBLIC :: GET_INTEGRALS_FOR_E_LP_MATCH
    PUBLIC :: GET_INTEGRALS_FOR_E_LR_RL_MATCH
CONTAINS

    SUBROUTINE SET_HIGH_LATTITUDES(HL)
        REAL(DP), INTENT(IN) :: HL
        HIGH_LATTITUDES=PI*HL/180.0_DP
        HIGH_NORTH=HIGH_LATTITUDES+HL_CORR
        HIGH_SOUTH=PI-HIGH_NORTH
    ENDSUBROUTINE

    PURE FUNCTION IN_NORTH_POLAR_AREA2(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r(2)
        LOGICAL :: RES
        RES=(MAX(theta_s(2), theta_r(2))<=HIGH_NORTH) 
    ENDFUNCTION

    PURE FUNCTION IN_SOUTH_POLAR_AREA2(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r(2)
        LOGICAL :: RES
        RES=(MIN(theta_s(1), theta_r(1))>=HIGH_SOUTH) 
    ENDFUNCTION

    PURE  FUNCTION IN_POLAR_AREA2(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r(2)
        LOGICAL :: RES
        RES=IN_NORTH_POLAR_AREA(theta_s, theta_r)
        RES=RES .OR. IN_SOUTH_POLAR_AREA(theta_s, theta_r)
    ENDFUNCTION

    PURE  FUNCTION IN_NORTH_POLAR_AREA1(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=(MAX(theta_s(2), theta_r)<=HIGH_NORTH) 
    ENDFUNCTION

    PURE  FUNCTION IN_SOUTH_POLAR_AREA1(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=(MIN(theta_s(1), theta_r)>=HIGH_SOUTH) 
    ENDFUNCTION

    PURE  FUNCTION IN_NORTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=(MAX(theta_s(2), theta_r)<=HIGH_NORTH_COLLOC) 
    ENDFUNCTION

    PURE  FUNCTION IN_SOUTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=(MIN(theta_s(1), theta_r)>=HIGH_SOUTH_COLLOC) 
    ENDFUNCTION

    PURE  FUNCTION IN_POLAR_AREA_COLLOC(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=IN_NORTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r)
        RES=RES .OR. IN_SOUTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r)
    ENDFUNCTION

    PURE  FUNCTION IN_NORTH_POLAR_AREA_FOR_COLLOCATION2(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=(MAX(theta_s(2), theta_r)<=HIGH_NORTH_COLLOC) 
    ENDFUNCTION

    PURE  FUNCTION IN_SOUTH_POLAR_AREA_FOR_COLLOCATION2(theta_s, theta_r) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta_s(2)
        REAL(DP), INTENT(IN) :: theta_r
        LOGICAL :: RES
        RES=(MIN(theta_s(1), theta_r)>=HIGH_SOUTH_COLLOC) 
    ENDFUNCTION

    ELEMENTAL FUNCTION THETA_THETA_POLAR_CORR_FUNC(x,y,A) RESULT(RES)
        REAL(DP), INTENT(IN):: x, y, A
        REAL(DP) :: RES
        RES=R_ZERO
        IF ( ABS(x-y) < TINY(R_ONE) .AND. ABS(A) < TINY(R_ONE)) RETURN
        RES=LOG(((x-y)/R_TWO)**2+x*y*A**2)
    ENDFUNCTION

    ELEMENTAL FUNCTION THETA_THETA_POLAR_CORR_DERIV(x,y,t) RESULT(RES)
        REAL(DP), INTENT(IN)::x, y, t
        REAL(DP) ::RES
        RES=R_ZERO
        IF (t<R_ZERO) RETURN
        RES=((4.0_DP*t**2-2.0_DP)*x*y+2.0_DP*x**2)/(y*(y+(4.0_DP*t**2-2.0_DP)*x)+x**2)
    ENDFUNCTION


    ELEMENTAL FUNCTION LOG_CORR_POLAR_RR2(x, y) RESULT(RES)
        REAL(DP), INTENT(IN) :: x,y
        REAL(DP) :: RES
        RES=R_ZERO
        IF (x<TINY(x)) RETURN
        RES=-3.0_DP*x*LOG(x)*y
    ENDFUNCTION

    ELEMENTAL FUNCTION INTEGRAL_CORR_POLAR_RR2(x) RESULT(RES)
        REAL(DP), INTENT(IN) :: x
        REAL(DP) :: RES
        RES=R_ZERO
        IF (x<TINY(x)) RETURN
        RES=-x**3*(LOG(x)- R_ONE/3.0_DP)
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



   PURE  FUNCTION INTEGRATE_THETA_THETA_POLAR(x1,x2,y1,y2,A, A1) RESULT(RES)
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
        IF ( ABS(A )>TINY(R_ONE) ) THEN
            Q1=CALC_Q1(x1, x2, y1, y2, A)
            Q2=CALC_Q2(x1, x2, y1, y2, A12)
        ENDIF
        IF (PRESENT(A1)) THEN
            RES=P-Q1*B*R_TWO*A-Q2*A**2
            Q1=R_ZERO
            Q2=R_ZERO
            IF (ABS(A1 )>TINY(R_ONE) ) THEN
                Q1=CALC_Q1(x1, x2, y1, y2, A1)
                Q2=CALC_Q2(x1, x2, y1, y2, A22)
            ENDIF
            RES=RES+Q1*B2*R_TWO*A1+Q2*A1**2



        ELSE
            RES=P+Q1*B*R_TWO*A+Q2*A**2
        ENDIF
    CONTAINS 
PURE FUNCTION LOG_DIST(x,y,C) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, C
            REAL(DP) :: RES
            RES=R_ZERO
            IF (ABS(x-y) <TINY(R_ONE)) RETURN
            RES=(x-y)**2*LOG(y**2+C*x*y+x**2)/R_TWO
        ENDFUNCTION
PURE FUNCTION LOG_DIST2(x,y,C1, C2) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, C1, C2
            REAL(DP) :: RES
            RES=R_ZERO
            IF (ABS(x-y) < TINY(R_ONE)) RETURN
            RES=(x-y)**2*LOG((y**2+C2*x*y+x**2)/(y**2+C1*x*y+x**2))/R_TWO
        ENDFUNCTION
PURE FUNCTION CALC_Q1(x1,x2,y1,y2,A) RESULT(Q)
            REAL(DP), INTENT(IN):: x1, x2, y1, y2, A
            REAL(DP) :: Q
            REAL(DP) :: A2, A21,  A22
            Q=R_ZERO
            IF ( ABS(A )>TINY(R_ONE) ) THEN
                A2=A*SQRT(R_ONE-A**2)*R_TWO
                A21=R_TWO*A**2-R_ONE
                IF (ABS(y2 )>TINY(R_ONE)) &
                    Q=Q+y2**2*ATAN((A2*(x2-x1)*y2)/(y2*(y2+A21*x2+A21*x1)+x1*x2))
                IF (ABS(x2 )>TINY(R_ONE)) &
                    Q=Q+x2**2*ATAN((A2*x2*(y2-y1))/((y1+A21*x2)*y2+A21*x2*y1+x2**2))
                IF (ABS(x1 )>TINY(R_ONE)) &
                    Q=Q -x1**2*ATAN((A2*x1*(y2-y1))/((y1+A21*x1)*y2+A21*x1*y1+x1**2))
                IF (ABS(y1 )>TINY(R_ONE)) &
                    Q=Q-y1**2*ATAN((A2*(x2-x1)*y1)/(y1*(y1+A21*x2+A21*x1)+x1*x2))
            ENDIF
        ENDFUNCTION
PURE FUNCTION CALC_Q2(x1,x2,y1,y2,C) RESULT(Q2)
            REAL(DP), INTENT(IN):: x1, x2, y1, y2, C
            REAL(DP) :: Q2
            Q2=R_ZERO 
            IF (ABS(y2)>TINY(R_ONE)) &
                Q2=Q2+y2**2*LOG((y2**2+C*x2*y2+x2**2)/(y2**2+C*x1*y2+x1**2))
            IF (ABS(x2)>TINY(R_ONE)) &
                Q2=Q2+x2**2*  LOG((y2**2+C*x2*y2+x2**2)/(y1**2+C*x2*y1+x2**2))
            IF (ABS(x1)>TINY(R_ONE)) &
                Q2=Q2+x1**2*   LOG((y1**2+C*x1*y1+x1**2)/(y2**2+C*x1*y2+x1**2))
            IF (ABS(y1)>TINY(R_ONE)) &
                Q2=Q2+y1**2*  LOG((y1**2+C*x1*y1+x1**2)/(y1**2+C*x2*y1+x2**2))
        ENDFUNCTION
    ENDFUNCTION


PURE FUNCTION INTEGRATE_THETA_THETA_POLAR_DERIV(x1,x2,y1,y2,t) RESULT(RES)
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
PURE FUNCTION CALC_A2(x1,x2,y1,y2,t) RESULT(A2)
                REAL(DP), INTENT(IN):: x1, x2, y1, y2, t
                REAL(DP) :: A2
                REAL(DP) ::q
                A2=R_ZERO
                q=4.0_DP*t**2-2.0_DP
                IF (ABS(y2-x2) >TINY(R_ONE)) A2=A2+(y2**2-x2**2)*LOG(y2**2+q*x2*y2+x2**2)
                IF (ABS(y2-x1) >TINY(R_ONE)) A2=A2+(x1**2-y2**2)*LOG(y2**2+q*x1*y2+x1**2)
                IF (ABS(y1-x2) >TINY(R_ONE)) A2=A2+(x2**2-y1**2)*LOG(y1**2+q*x2*y1+x2**2)
                IF (ABS(y1-x1) >TINY(R_ONE)) A2=A2+(y1**2-x1**2)*LOG(y1**2+q*x1*y1+x1**2)
                A2=-A2
            ENDFUNCTION

PURE FUNCTION CALC_A1(x1,x2,y1,y2,t) RESULT(A1)
                REAL(DP), INTENT(IN):: x1, x2, y1, y2, t
                REAL(DP) ::A1
                REAL(DP) :: B, B2
                A1=R_ZERO
                B=SQRT(R_ONE-t**2)
                B2=R_TWO*B*(t**2+R_ONE)

                IF (ABS(y2)>TINY(R_ONE)) A1=A1+y2**2*ATAN((B2*t*(x2-x1)*y2)/(y2*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*y2+&
                    (2.0_DP*B**2*t**2-B**2)*x2+(2.0_DP*B**2*t**2-B**2)*x1)+B**2*x1*x2))

                IF (ABS(x2)>TINY(R_ONE)) A1=A1-x2**2*ATAN((B2*t*(y2-y1)*x2)/(x2*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*x2+&
                    (2.0_DP*B**2*t**2-B**2)*y1+(2.0_DP*B**2*t**2-B**2)*y2)+B**2*y2*y1))

                IF (ABS(y1)>TINY(R_ONE)) A1=A1-y1**2*ATAN((B2*t*(x2-x1)*y1)/(y1*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*y1+&
                    (2.0_DP*B**2*t**2-B**2)*x2+(2.0_DP*B**2*t**2-B**2)*x1)+B**2*x1*x2))

                IF (ABS(x1)>TINY(R_ONE)) A1=A1+x1**2*ATAN((B2*t*(y2-y1)*x1)/(x1*((t**2*(t**2*(4.0_DP*t**2&
                    &+4.0_DP*B**2-8.0_DP)-4.0_DP*B**2+4.0_DP)+B**2)*x1+&
                    (2.0_DP*B**2*t**2-B**2)*y1+(2.0_DP*B**2*t**2-B**2)*y2)+B**2*y2*y1))

                A1=A1*B*R_TWO

            ENDFUNCTION



        ENDFUNCTION


PURE FUNCTION INTEGRATE_LOG_CORR_LIN(x1,x2,y1,y2,q,q1) RESULT(RES)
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
PURE FUNCTION LOG_DIST_CHECK(x,y,Q) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, Q
            REAL(DP) :: RES
            RES=R_ZERO
            IF (ABS(x-y) <TINY(R_ONE)) RETURN
            RES=(x-y)**2*LOG_DIST(x,y,Q)/R_TWO
        ENDFUNCTION
PURE FUNCTION LOG_DIST(x,y,Q) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, Q
            REAL(DP) :: RES
            RES=LOG( (x-y)**2+4.0_DP*Q**2)
        ENDFUNCTION

PURE FUNCTION LOG_DIST2(x, y, Q1, Q2) RESULT(RES)
            REAL(DP), INTENT(IN)::x, y, Q1, Q2
            REAL(DP) :: RES
            RES=R_ZERO
            IF (ABS(x-y) <TINY(R_ONE)) RETURN
            RES=(x-y)**2*LOG( ( (x-y)**2+4.0_DP*Q2**2)/( (x-y)**2+4.0_DP*Q1**2))/R_TWO
        ENDFUNCTION
PURE FUNCTION CALC_A1(x1,x2,y1,y2,q) RESULT(A1)
            REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
            REAL(DP) ::A1
            REAL(DP)::q2,q4
            A1=R_ZERO
            q2=q*R_TWO
            q4=q**2*4.0_DP
            IF (ABS(y2)>TINY(R_ONE)) &
                A1=A1+ y2*ATAN((q2*(x2-x1))/(y2*(y2-x2-x1)+x1*x2+q4))
            IF (ABS(x2)>TINY(R_ONE)) &
                A1=A1 + x2*ATAN((q2*(y2-y1))/((y1-x2)*y2-x2*y1+x2**2+q4))
            IF (ABS(x1)>TINY(R_ONE)) &
                A1= A1 -x1*ATAN((q2*(y2-y1))/((y1-x1)*y2-x1*y1+x1**2+q4))
            IF (ABS(y1)>TINY(R_ONE)) &
                A1=A1 -y1*ATAN((q2*(x2-x1))/(y1*(y1-x2-x1)+x1*x2+q4))
            A1=A1*4.0_DP
        ENDFUNCTION

PURE FUNCTION CALC_A2(x1,x2,y1,y2,q) RESULT(A2)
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

PURE FUNCTION INTEGRATE_LOG_CORR_SIN(x1,x2,y1,y2,q) RESULT(RES)
        REAL(DP), INTENT(IN)::x1, x2, y1, y2, q
        REAL(DP) ::RES
        REAL(DP) :: T(2,2),A(2,2)
        T(1,1)=(x1-y1)/R_TWO
        T(1,2)=(x1-y2)/R_TWO
        T(2,1)=(x2-y1)/R_TWO
        T(2,2)=(x2-y2)/R_TWO

        T=ABS(T)
	RES=R_ZERO
        !PRINT*,t,q
        A=-CALCULATE_INT(T,q)*4.0_DP
        RES=INTEGRATE_LOG_CORR_LIN(x1,x2,y1,y2,q)
        RES=RES+A(1,1)+A(2,2)-A(1,2)-A(2,1)
    CONTAINS
        ELEMENTAL FUNCTION CALCULATE_INT(t,q) RESULT(RES)
            REAL(DP), INTENT(IN) :: t,q
            REAL(DP) ::RES
            REAL(DP), PARAMETER :: THRESHOLD=EPSILON(R_ONE)**(0.5_DP)
	    RES=R_ZERO
		IF ( t+ABS(q) <= TINY(R_ONE)*10.0_DP ) RETURN
            IF (t>=q*THRESHOLD) THEN
                RES=CALC_A0(t)+CALC_FOR_NON_ZERO_Q(t,q)
            ELSE
                
                RES=CALC_FOR_LARGE_Q(t,q)
            ENDIF
        ENDFUNCTION

        ELEMENTAL FUNCTION CALC_A0(t) RESULT(RES)
            REAL(DP), INTENT(IN) :: t
            REAL(DP) ::RES
            REAL(DP) ::t2
            RES=R_ZERO
            IF (ABS(t)<=TINY(R_ONE)) RETURN
            t2=t**2
#ifdef terms_4
            RES=3.7037037037037035E-4_DP*t2**2*((-1.E+0_DP*t2)-7.5E+1_DP)
#endif
#ifdef terms_8
            RES=(8.398421096833796E-8_DP*t2**4*(1.E+0_DP*t2*(1.E&
                &+0_DP*t2*((-7.E+0_DP*t2)-1.5E+2_DP)-4.41E+3_DP)-3.3075E+5_DP))/(t2+q**2)**2
#endif
        ENDFUNCTION



        ELEMENTAL FUNCTION CALC_FOR_NON_ZERO_Q(t,q) RESULT(RES)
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

        ELEMENTAL FUNCTION CALC_FOR_LARGE_Q(t,q) RESULT(RES)
            REAL(DP), INTENT(IN) :: t,q
            REAL(DP) :: RES
            REAL(DP) :: K, K2
            REAL(DP) :: t2
            RES=R_ZERO
            IF (ABS(t)<=TINY(R_ONE)) RETURN
	    t2=R_ONE/q
	    K=MULT_OR_ZERO(t, t2)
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


    SUBROUTINE GET_CORRECTORS_FOR_E_LP_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, c, RES) 
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s, theta_s
        REAL(DP), INTENT(IN) ::  c_r, c_s, c
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: s_theta, s_phi, R2, c2
        s_theta=theta_s-theta_r
        s_phi=phi_s-phi_r
        R2=(s_theta**2+c**2*s_phi**2)**2
        c2=c**2

        RES(S2O_E_TT) =  R_TWO*(c2*s_phi**2-s_theta**2)/R2
        RES(S2O_E_TP) = -4.0_DP*c2*s_phi*s_theta/R2
        RES(S2O_E_PT) =RES(S2O_E_TP)
        RES(S2O_E_PP) = -c2*RES(S2O_E_TT)

        RES(S2O_E_TT)=RES(S2O_E_TT)*c_s
        RES(S2O_E_PT)=RES(S2O_E_PT)*c_s/c_r
        RES(S2O_E_PP)=RES(S2O_E_PP)/c_r
    ENDSUBROUTINE

    SUBROUTINE GET_CORRECTORS_FOR_E_LP_MATCH2(phi_r, theta_r, phi_s, theta_s, c_s, c_r, c, RES) 
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s, theta_s
        REAL(DP), INTENT(IN) ::  c_r, c_s, c
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: s_theta, s_phi, R2, c2
        s_theta=theta_s-theta_r
        s_phi=phi_s-phi_r
        R2=(s_theta**2+c**2*s_phi**2)**(1.5_DP)
        c2=c**2


        RES(S2O_E_TT)=  R_TWO*c2*s_phi**2*c_s/R2
        RES(S2O_E_TP)= -R_TWO*c2*s_phi*s_theta/R2
        RES(S2O_E_PT)= -R_TWO*c2*s_phi*s_theta*c_s/c_r/R2
        RES(S2O_E_PP)= R_TWO*c2*s_theta**2*c_s/R2
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGRALS_FOR_E_LP_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP), INTENT(IN) :: c_s, c_r
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: c,a ,b ,q, dphi, dtheta, a1, b1
        REAL(DP) :: x1, x2, x3, x4
        c=SQRT(c_s*c_r)
        dphi=phi_s(2)-phi_s(1)
        dtheta=theta_s(2)-theta_s(1)
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        q=dtheta/dphi
        
        a1=R_ONE-a
        b1=R_ONE-b

        x1=a1*c/(b1*q)
        x2=a*c /(b1*q)
        x3=a1*c/(b*q)
        x4=a*c /(b*q)

        RES(S2O_E_TT) =2.0_DP* SUM_ATAN4(x1,x2,x3,x4)/c

        RES(S2O_E_TP) = log((1.E+0_DP*(1.E+0_DP*b**2*q**2+1.E+0_DP&
            &*a**2*c**2)*(1.E+0_DP*b1**2*q**2+1.E+0_DP*a1**2*c**2))/((1.E&
            &+0_DP*b**2*q**2+1.E+0_DP*a1**2*c**2)*(1.E+0_DP*b1**2*q**2+1.E+0_DP*a**2*c**&
            &2)))
        RES(S2O_E_PT) = log((1.E+0_DP*(1.E+0_DP*b**2*q**2+1.E+0_DP&
            &*a**2*c**2)*(1.E+0_DP*b1**2*q**2+1.E+0_DP*a1**2*c**2))/((1.E&
            &+0_DP*b**2*q**2+1.E+0_DP*a1**2*c**2)*(1.E+0_DP*b1**2*q**2+1.E+0_DP*a**2*c**&
            &2)))
        
        x1=(b1*q)/(a1*c)
        x2=(b1*q)/(a*c) 
        x3=(b*q) /(a1*c)
        x4=(b*q) /(a*c) 

        RES(S2O_E_PP) = 2.0_DP*c* SUM_ATAN4(x1,x2,x3,x4)

        RES(S2O_E_TT)=RES(S2O_E_TT)*c_s
        RES(S2O_E_PT)=RES(S2O_E_PT)*c_s/c_r
        RES(S2O_E_PP)=RES(S2O_E_PP)/c_r
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGRALS_FOR_E_LP_MATCH2(phi_r, theta_r, phi_s, theta_s, c_s, c_r, RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP), INTENT(IN) :: c_s, c_r
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: c,a ,b ,q, dphi, dtheta, a1, b1
        REAL(DP) :: a2, b2, a12, b12, c2, q2
        c2=c_s*c_r 
        c=SQRT(c_s*c_r)
        dphi=phi_s(2)-phi_s(1)
        dtheta=theta_s(2)-theta_s(1)
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        q=dtheta/dphi
        
        a1=R_ONE-a
        b1=R_ONE-b
        a2=a**2
        b2=b**2
        a12=a1**2
        b12=b1**2
        q2=q**2

        RES(S2O_E_TT) = -(R_TWO*c_s*dphi*q*(b*LOG(((SQRT(b12*q2+a12*c2)+a1*c)*&
            &(SQRT(b2*q2+a2*c2)-a*c))/((SQRT(b12*q2+a2*c2)-a*c)*(SQRT(b2*q2+a12*c2)+a1*c)))+&
            LOG((SQRT(b12*q2+a2*c2)-a*c)/(SQRT(b12*q2+a12*c2)+a1*c))))/c

        RES(S2O_E_TP) = R_TWO*dphi*(SQRT(b2*q2+a2*c2)-SQRT(b2*q2+a12*c2)-&
            SQRT(b12*q2+a2*c2)+SQRT(b12*q2+a12*c2))
        RES(S2O_E_PT) = (R_TWO*c_s*dphi*(SQRT(b2*q2+a2*c2)-&
            SQRT(b2*q2+a12*c2)-SQRT(b12*q2+a2*c2)+SQRT(b12*q2+a12*c2)))/c_r

        RES(S2O_E_PP) =- (R_TWO*c2*dphi*(a*LOG(((SQRT(b12*q2+a12*c2)+b1*q)*&
            (SQRT(b2*q2+a2*c2)-b*q))/((SQRT(b12*q2+a2*c2)+b1*q)*(SQRT(b2*q2+a12*c2)-b*q)))+&
            LOG((SQRT(b2*q2+a12*c2)-b*q)/(SQRT(b12*q2+a12*c2)+b1*q))))/c_r

    ENDSUBROUTINE

   PURE SUBROUTINE SUM_ATAN_ARGS(x,y,a,shift)
        REAL(DP), INTENT(IN)  :: x,y
        REAL(DP), INTENT(OUT) :: a
        INTEGER, INTENT(OUT) ::  shift
        REAL(DP) :: m
        shift=0
        m=x*y
        IF (ABS(R_ONE-m) <=ACCURACY) THEN
            a=R_ZERO
            IF (x>0) shift=1
            IF (x<0) shift=-1
            RETURN
        ENDIF
        a=(x+y)/(R_ONE-m)
        IF (m <R_ONE) RETURN
        IF (x>0) shift=2
        IF (x<0) shift=-2
    ENDSUBROUTINE

    PURE  FUNCTION SUM_ATAN2(x,y) RESULT(RES)
        REAL(DP), INTENT(IN):: x,y
        REAL(DP) :: RES
        REAL(DP) :: A
        INTEGER :: s
        CALL SUM_ATAN_ARGS(x,y,a,s)
        RES=ATAN(A)+(s*PI/R_TWO)
    ENDFUNCTION

    PURE  FUNCTION SUM_ATAN4(x1,x2,x3,x4) RESULT(RES)
        REAL(DP), INTENT(IN):: x1,x2,x3,x4
        REAL(DP) :: RES
        REAL(DP) :: A1, A2, A
        INTEGER :: s1, s2, s
        CALL SUM_ATAN_ARGS(x1, x2, A1, s1)
        CALL SUM_ATAN_ARGS(x3, x4, A2, s2)
        CALL SUM_ATAN_ARGS(A1, A2, A,  s)
        RES=ATAN(A)+((s+s1+s2)*PI/R_TWO)
    ENDFUNCTION


    SUBROUTINE GET_CORRECTORS_FOR_E_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, c2, RES) 
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s, theta_s
        REAL(DP), INTENT(IN) :: c_s, c_r,c2
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: RR


        RR =SQRT( ((theta_s-theta_r)**2+c2*(phi_s-phi_r)**2)**3)

        RES( S2O_E_TR) = (theta_s-theta_r)/RR
        RES( S2O_E_PR)  = (c2*(phi_s-phi_r))/RR
        RES( S2O_E_RT)  = (theta_s-theta_r)/RR
        RES( S2O_E_RP)  = (c2*(phi_s-phi_r))/RR


        RES(S2O_E_TR)=RES(S2O_E_TR)*c_s
        RES(S2O_E_PR)=RES(S2O_E_PR)*c_s/c_r
        RES(S2O_E_RT)=RES(S2O_E_RT)*c_s
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGRALS_FOR_E_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP), INTENT(IN):: c_s, c_r
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: c,a ,b ,q, dphi, dtheta, a1, b1
        c=SQRT(c_s*c_r)
        dphi=phi_s(2)-phi_s(1)
        dtheta=theta_s(2)-theta_s(1)
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        q=dtheta/dphi

        a1=R_ONE-a
        b1=R_ONE-b

        RES(S2O_E_TR) = (1.E+0_DP*log((1.E+0_DP*(sqrt(1.E+0_DP*b*&
            &*2*q**2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c)*(sqrt(1.E+0_DP*b1*&
            &*2*q**2+1.E+0_DP*a1**2*c**2)-1.E+0_DP*a1*c))/((sqrt(1.E+0_DP*b*&
            &*2*q**2+1.E+0_DP*a1**2*c**2)-1.E+0_DP*a1*c)*(sqrt(1.E+0_DP*b1*&
            &*2*q**2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c))))/c
        RES(S2O_E_PR) = log((1.E+0_DP*(sqrt(1.E+0_DP*b**2*q**2&
            &+1.E+0_DP*a**2*c**2)+1.E+0_DP*b*q)*(sqrt(1.E+0_DP*b1**2*q**2&
            &+1.E+0_DP*a1**2*c**2)-1.E+0_DP*b1*q))/((sqrt(1.E+0_DP*b**2*q**2&
            &+1.E+0_DP*a1**2*c**2)+1.E+0_DP*b*q)*(sqrt(1.E+0_DP*b1**2*q**2+1.E&
            &+0_DP*a**2*c**2)-1.E+0_DP*b1*q)))
        RES(S2O_E_RT) = - (1.E+0_DP*log((1.E+0_DP*(sqrt(1.E+0_DP*b*&
            &*2*q**2+1.E+0_DP*a1**2*c**2)-1.E+0_DP*a1*c)*(sqrt(1.E+0_DP*b1*&
            &*2*q**2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c))/((sqrt(1.E+0_DP*b*&
            &*2*q**2+1.E+0_DP*a**2*c**2)+1.E+0_DP*a*c)*(sqrt(1.E+0_DP*b1*&
            &*2*q**2+1.E+0_DP*a1**2*c**2)-1.E+0_DP*a1*c))))/c
        RES(S2O_E_RP) = - log((1.E+0_DP*(sqrt(1.E+0_DP*b**2*q*&
            &*2+1.E+0_DP*a1**2*c**2)+1.E+0_DP*b*q)*(sqrt(1.E+0_DP*b1**2*q**2&
            &+1.E+0_DP*a**2*c**2)-1.E+0_DP*b1*q))/((sqrt(1.E+0_DP*b**2*q**2&
            &+1.E+0_DP*a**2*c**2)+1.E+0_DP*b*q)*(sqrt(1.E+0_DP*b1**2*q**2+1.E&
            &+0_DP*a1**2*c**2)-1.E+0_DP*b1*q)))

        RES(S2O_E_TR)=RES(S2O_E_TR)*c_s
        RES(S2O_E_PR)=RES(S2O_E_PR)*c_s/c_r
        RES(S2O_E_RT)=RES(S2O_E_RT)*c_s
    ENDSUBROUTINE

    SUBROUTINE GET_CORRECTORS_FOR_H_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, c2, RES) 
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s, theta_s
        REAL(DP), INTENT(IN) :: c_s, c_r, c2
        REAL(DP), INTENT(INOUT) :: RES(S2O_H_TT:S2O_H_RP)
        REAL(DP) :: RR

        RR = (theta_s-theta_r)**2+c2*(phi_s-phi_r)**2

        RES( S2O_H_TR ) = (R_TWO*c2*(phi_s-phi_r))/RR
        RES( S2O_H_PR ) = -(R_TWO*(theta_s-theta_r))/RR
        RES( S2O_H_RT ) = -(R_TWO*c2*(phi_s-phi_r))/RR
        RES( S2O_H_RP ) = (R_TWO*(theta_s-theta_r))/RR


        RES(S2O_H_TR)=RES(S2O_H_TR)*c_s/c_r
        RES(S2O_H_PR)=RES(S2O_H_PR)*c_s
        RES(S2O_H_RP)=RES(S2O_H_RP)*c_s

    ENDSUBROUTINE

    SUBROUTINE GET_INTEGRALS_FOR_H_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP), INTENT(IN):: c_s, c_r
        REAL(DP), INTENT(INOUT) :: RES(S2O_H_TT:S2O_H_RP)
        REAL(DP) :: c,a ,b ,q, dphi, dtheta, a1, b1
        c=SQRT(c_s*c_r)
        dphi=phi_s(2)-phi_s(1)
        dtheta=theta_s(2)-theta_s(1)
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        q=dtheta/dphi

        a1=R_ONE-a
        b1=R_ONE-b



        RES(S2O_H_TR) = dphi*q*(b1*log((b1**2*q**2+a1**2*c**2)/(b1**2*q**2+a**2&
            &*c**2))+b*log((b**2*q**2+a1**2*c**2)/(b**2*q**2+a**2*c**2)))+R_TWO*a1&
            &*c*dphi*atan((b1*q)/(a1*c))-R_TWO*a*c*dphi*atan((b1*q)/(a*c))+R_TWO*a1*c*&
            &dphi*atan((b*q)/(a1*c))-R_TWO*a*c*dphi*atan((b*q)/(a*c))

        RES(S2O_H_PR) = (dphi*(c*log((b**2*q**2+a1**2*c**2)/(b1**2*q**2+a1**2*c&
            &**2))+a*c*log(((b**2*q**2+a**2*c**2)*(b1**2*q**2+a1**2*c**2))/((b&
            &**2*q**2+a1**2*c**2)*(b1**2*q**2+a**2*c**2)))+R_TWO*b*atan((a1*c)/(b1&
            &*q))*q-R_TWO*atan((a1*c)/(b1*q))*q+R_TWO*b*atan((a*c)/(b1*q))*q-R_TWO*atan((a&
            &*c)/(b1*q))*q+R_TWO*b*atan((a1*c)/(b*q))*q+R_TWO*b*atan((a*c)/(b*q))*q))/&
            &c
        RES(S2O_H_RT) = dphi*q*(b1*log((b1**2*q**2+a**2*c**2)/(b1**2*q**2+a1**2&
            &*c**2))+b*log((b**2*q**2+a**2*c**2)/(b**2*q**2+a1**2*c**2)))-R_TWO*a1&
            &*c*dphi*atan((b1*q)/(a1*c))+R_TWO*a*c*dphi*atan((b1*q)/(a*c))-R_TWO*a1*c*&
            &dphi*atan((b*q)/(a1*c))+R_TWO*a*c*dphi*atan((b*q)/(a*c))

        RES(S2O_H_RP) = -(dphi*(c*log((b**2*q**2+a1**2*c**2)/(b1**2*q**2+a1**2*&
            &c**2))+a*c*log(((b**2*q**2+a**2*c**2)*(b1**2*q**2+a1**2*c**2))/((&
            &b**2*q**2+a1**2*c**2)*(b1**2*q**2+a**2*c**2)))+R_TWO*b*atan((a1*c)/(b&
            &1*q))*q-R_TWO*atan((a1*c)/(b1*q))*q+R_TWO*b*atan((a*c)/(b1*q))*q-R_TWO*atan((&
            &a*c)/(b1*q))*q+R_TWO*b*atan((a1*c)/(b*q))*q+R_TWO*b*atan((a*c)/(b*q))*q))&
            &/c



        RES(S2O_H_TR)=RES(S2O_H_TR)*c_s/c_r
        RES(S2O_H_PR)=RES(S2O_H_PR)*c_s
        RES(S2O_H_RP)=RES(S2O_H_RP)*c_s
    ENDSUBROUTINE

   PURE SUBROUTINE GET_CORRECTORS_FOR_E_LP_POLAR(sin_dphi2, sin_dphi,  theta_r,  theta_s, dtheta, sin_r, RES)
        REAL(DP), INTENT(IN):: sin_dphi2, sin_dphi
        REAL(DP), INTENT(IN)::  theta_r, theta_s, sin_r, dtheta
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: RR, isinc_r, p, q
        isinc_r=theta_r/sin_r
        q=theta_r/dtheta
        p=theta_s/dtheta
        RR = dtheta*(4.0_DP*p*q*sin_dphi2+(q-p)**2)**2

        RES(S2O_E_TT) = R_TWO*p*(R_TWO*(p**2+q**2)*sin_dphi2-(p-q)**2)/RR
        RES(S2O_E_TP) = -2.0_DP*p*(q**2-p**2)*sin_dphi/RR
        RES(S2O_E_PT) = RES(S2O_E_TP)*isinc_r
        RES(S2O_E_PP) = -RES(S2O_E_TT)*isinc_r 

    ENDSUBROUTINE

 PURE   SUBROUTINE GET_INTEGRALS_FOR_E_LP_POLAR(sin_dphi, cos_dphi,  theta_r,  theta_s, sin_r, RES)
        REAL(DP), INTENT(IN)::  theta_r, sin_r
        REAL(DP), INTENT(IN):: sin_dphi(2), cos_dphi(2), theta_s(2)
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: dtheta, p, q, s_b1, s_b2
        REAL(DP) :: atans(4), logs(2), W, isinc_r, A, B
        ASSOCIATE( a1=>cos_dphi(1), a2=>cos_dphi(2), b1=>sin_dphi(1), b2=>sin_dphi(2))
            dtheta=theta_s(2)-theta_s(1)
            q=theta_r/dtheta
            p=theta_s(1)/dtheta
            s_b1=SIGN(R_ONE,b1)
            s_b2=SIGN(R_ONE,b2)
            isinc_r=theta_r/sin_r
            W=b1*q
            IF (ABS(W)>TINY(W)) THEN
                atans(1) = atan((a1*q-p-R_ONE)/(b1*q*s_b1))
                atans(2) = atan((a1*q-p)/(b1*q*s_b1))
                A=SUM_ATAN2(-(a1*q-p-R_ONE)/(b1*q*s_b1),(a1*q-p)/(b1*q*s_b1))
            ELSE
                atans(1)=SIGN(PI/R_TWO, a1*q-p-R_ONE)
                atans(2)=SIGN(PI/R_TWO, a1*q-p)
                A=atans(2)-atans(1)
            ENDIF
            W=b2*q
            IF (ABS(W)>TINY(W)) THEN
                atans(3) = atan((a2*q-p-R_ONE)/(b2*q*s_b2))
                atans(4) = atan((a2*q-p)/(b2*q*s_b2))
                B=SUM_ATAN2(-(a2*q-p-R_ONE)/(b2*q*s_b2),(a2*q-p)/(b2*q*s_b2))
            ELSE
                atans(3)=SIGN(PI/R_TWO, a2*q-p-R_ONE)
                atans(4)=SIGN(PI/R_TWO, a2*q-p)
                B=atans(4)-atans(3)
            ENDIF


            logs(1) = log((q**2-R_TWO*a1*p*q+p**2)/&
                (q**2-R_TWO*a1*p*q-R_TWO*a1*q+p**2+R_TWO*p+R_ONE))
            logs(2) = log((q**2-R_TWO*a2*p*q+p**2)/&
                (q**2-R_TWO*a2*p*q-R_TWO*a2*q+p**2+R_TWO*p+R_ONE))
            
            RES(S2O_E_TT) = R_TWO*a2*s_b2*B-&
                R_TWO*a1*s_b1*(A)-logs(2)*b2+logs(1)*b1

            RES(S2O_E_TP) = -R_TWO*b2*s_b2*B+&
                R_TWO*b1*s_b1*A-logs(2)*a2+logs(1)*a1

            RES(S2O_E_PT) = isinc_r*RES(S2O_E_TP)
            RES(S2O_E_PP) = -isinc_r*RES(S2O_E_TT)

        END ASSOCIATE
    ENDSUBROUTINE
   PURE SUBROUTINE GET_CORRECTORS_FOR_E_LP_POLAR_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, c, RES) 
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s, theta_s
        REAL(DP), INTENT(IN) ::  c_r, c_s, c
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: s_theta, s_phi, R2, c2, xi
        s_theta=theta_s-theta_r
        s_phi=phi_s-phi_r
        R2=(s_theta**2*theta_r+c**2*s_phi**2*theta_s)**2
        c2=c**2
        xi=c_r/theta_r


        RES(S2O_E_TT) = theta_r**2*(theta_r*(4.0_DP*theta_s**2-2.0_DP*theta_r*theta_s)+&
            theta_s*(3.0_DP*c**2*s_phi**2-2.0_DP*theta_s**2))-c**2*s_phi**2*theta_s**3

        RES(S2O_E_PT)= 2.0_DP*c**2*s_phi*theta_s**3+theta_r*&
            (6.0_DP*c**2*s_phi*theta_r*theta_s-8.0_DP*c**2*s_phi*theta_s**2)

        RES(S2O_E_TP) = theta_r*(2.0_DP*c**2*s_phi*theta_r**2*theta_s-&
            2.0_DP*c**2*s_phi*theta_s**3)

        RES(S2O_E_PP) =theta_r*(2.0_DP*c**2*theta_s**3+theta_r*(2.0_DP*c**2*theta_r*theta&
            &_s-4.0_DP*c**2*theta_s**2))-2.0_DP*c**4*s_phi**2*theta_s**2

       RES(S2O_E_TT)=RES(S2O_E_TT)/R2*xi
       RES(S2O_E_TP)=RES(S2O_E_TP)/R2
       RES(S2O_E_PT)=RES(S2O_E_PT)/R2*xi/c_r
       RES(S2O_E_PP)=RES(S2O_E_PP)/R2/c_r

    ENDSUBROUTINE
    
    SUBROUTINE GET_INTEGRALS_FOR_E_LP_POLAR_MATCH(phi_r, theta_r, phi_s,  theta_s, sin_r, RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r, sin_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP), INTENT(INOUT) :: RES(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: dtheta, dphi, a, b, a1, b1, q, xi, w
        REAL(DP) :: dphi2, a2, b2, a12, b12,  xi2, w2
        REAL(DP) :: atans(8), logs(8), CC(7)  
        dtheta=theta_s(2)-theta_s(1)
        dphi=phi_s(2)-phi_s(1)
        q=dtheta/dphi
        xi=sin_r/theta_r
        a=(phi_r-phi_s(1))/dphi
        b=(theta_r-theta_s(1))/dtheta
        w=theta_s(1)/dtheta

        a1=R_ONE-a
        b1=R_ONE-b
        
        dphi2=dphi**2
        a2=a**2
        b2=b**2
        a12=a1**2
        b12=b1**2
        w2=w**2
        xi2=xi**2

        atans(1) = ATAN((a*dphi*SQRT(w)*SQRT(w+b)*xi)/b)
        atans(2) = ATAN((a1*dphi*SQRT(w)*SQRT(w+b)*xi)/b)
        atans(3) = ATAN((a*dphi*SQRT(w+1.0_DP)*SQRT(w+b)*xi)/b1)
        atans(4) = ATAN((a1*dphi*SQRT(w+1.0_DP)*SQRT(w+b)*xi)/b1)

        atans(5) = ATAN(((a2*dphi2*w+a2*b*dphi2)*xi2-2.0_DP*b)/&
            (a*dphi*(w+b)*xi*SQRT(4.0_DP-a2*dphi2*xi2)))
        atans(6) = ATAN(((a2*dphi2*w+a2*b*dphi2)*xi2-2.0_DP*b+2.0_DP)/&
            (a*dphi*(w+b)*xi*SQRT(4.0_DP-a2*dphi2*xi2)))
        atans(7) = ATAN(((a12*dphi2*w+a12*b*dphi2)*xi2-2.0_DP*b)/&
            (a1*dphi*(w+b)*xi*SQRT(4.0_DP-a12*dphi2*xi2)))
        atans(8) = ATAN(((a12*dphi2*w+a12*b*dphi2)*xi2-2.0_DP*b+2.0_DP)/&
            (a1*dphi*(w+b)*xi*SQRT(4.0_DP-a12*dphi2*xi2)))
        
        logs(1) = log(((a2*dphi2*w2+(a2*b+a2)*dphi2*w+a2*b*dphi2)*xi2+b12)/&
            ((a2*dphi2*w2+a2*b*dphi2*w)*xi2+b2))

        logs(2) = log(((a12*dphi2*w2+(a12*b+a12)*dphi2*w+a12*b*dphi2)*xi2+b12)/&
            ((a12*dphi2*w2+a12*b*dphi2*w)*xi2+b2))

        logs(3) = log((((a2*dphi2*w2+a2*b*dphi2*w)*xi2+b2)*&
        ((a12*dphi2*w2+(a12*b+a12)*dphi2*w+a12*b*dphi2)*xi2+b12))/&
            (((a2*dphi2*w2+(a2*b+a2)*dphi2*w+a2*b*dphi2)*xi2+b12)*&
            ((a12*dphi2*w2+a12*b*dphi2*w)*xi2+b2)))

        logs(4) = log(((a12*dphi2*w2+(a12*b+a12)*dphi2*w+a12*b*dphi2)*xi2+b12)/&
            ((a12*dphi2*w2+a12*b*dphi2*w)*xi2+b2))

        logs(5) = log((((a2*dphi2*w2+a2*b*dphi2*w)*xi2+b2)*&
            &((a12*dphi2*w2+(a12*b+a12)*dphi2*w+a12*b*dphi2)*&
            xi2+b12))/(((a2*dphi2*w2+(a2*b+a2)*dphi2*w+a2*b*dphi2)*xi2+b12)&
            *((a12*dphi2*w2+a12*b*dphi2*w)*xi2+b2)))

        logs(6) = log(((a2*dphi2*w2+a2*b*dphi2*w)*xi2+b2)/(&
            &(a2*dphi2*w2+(a2*b+a2)*dphi2*w+a2*b*dphi2)*xi2+&
            &b12))
        logs(7) = log(((a12*dphi2*w2+a12*b*dphi2*w)*xi2+b2)/&
            ((a12*dphi2*w2+(a12*b+a12)*dphi2*w+a12*b*dphi2)*xi2+b12))

        logs(8) = log((((a2*dphi2*w2+(a2*b+a2)*dphi2*w+a2*b*dphi2)*xi2+b12)*&
            ((a12*dphi2*w2+a12*b*dphi2*w)*xi2+b2))/&
            (((a2*dphi2*w2+a2*b*dphi2*w)*xi2+b2)*&
            ((a12*dphi2*w2+(a12*b+a12)*dphi2*w+a12*b*dphi2)*xi2+b12)))

        CC(1) = -((sqrt(w)*(w+b)**(-1.5_DP)*(10.0_DP*w+9.0_DP*b))/xi)/3.0_DP
        CC(2) = -((sqrt(w+1.0_DP)*(w+b)**(-1.5_DP)*(10.0_DP*w+9.0_DP*b+1.0_DP))/xi)/3.0_DP

        CC(3) =((a1*dphi*xi+a*dphi*xi+32.0_DP*PI*w+32.0_DP*PI*b)/((w+b)*xi))/3.0_DP
            
        CC(4) = -(a*dphi*(a2*dphi2*xi2+6.0_DP))/6.0_DP
        CC(5) = -(((a2*dphi2*xi2-4.0_DP)*(a2*dphi2*xi2+8.0_DP))/&
            (xi*sqrt(4.0_DP-a2*dphi2*xi2)))/3.0_DP

        CC(6) = -(a1*dphi*(a12*dphi2*xi2+6.0_DP))/6.0_DP
        CC(7) = -(((a12*dphi2*xi2-4.0_DP)*(a12*dphi2*xi2+8.0_DP))/&
            (xi*sqrt(4.0_DP-a12*dphi2*xi2)))/3.0_DP
        
        RES(S2O_E_TT) = (-CC(7)*(atans(8)-atans(7)))-CC(5)*(atans(6)-atans(5))+&
            logs(4)*CC(6)+CC(2)*(atans(4)+atans(3))+logs(1)*CC(4)+CC(3)+&
            CC(1)*(atans(2)+atans(1))

        CC(1) = 0.0_DP
        CC(2) = 1.0_DP
        CC(3) = (a2*dphi2*xi2)/2.0_DP
        CC(4) = (a12*dphi2*xi2)/2.0_DP
        CC(5) = -(a**3*dphi**3*xi**3)/sqrt(4.0_DP-a2*dphi2*xi2)
        CC(6) = (a1**3*dphi**3*xi**3)/sqrt(4.0_DP-a12*dphi2*xi2)

        RES(S2O_E_PT) = (-CC(6)*(atans(8)-atans(7)))+CC(3)*logs(6)-&
            CC(5)*(atans(6)-atans(5))+CC(2)*logs(5)+CC(4)*logs(4)

        CC(1) = 0
        CC(2) = dphi*q*(w+b)
        CC(3) = (dphi**3*q*(w+b)*xi2)/2.0_DP
        CC(4) = a*dphi**3*q*(w+b)*xi2
        CC(5) = (a2*dphi**3*q*(w+b)*xi2)/2.0_DP
        CC(6) = (a*dphi**2*q*(w+b)*xi*(a2*dphi2*xi2-4.0_DP))/&
            sqrt(4.0_DP-a2*dphi2*xi2)
        CC(7) = ((a-1)*dphi**2*q*(w+b)*xi*(a*dphi*xi-dphi*xi-2)*&
            (a*dphi*xi-dphi*xi+2.0_DP))/sqrt(4.0_DP-a12*dphi2*xi2)
        RES(S2O_E_TP) = CC(5)*logs(8)-CC(7)*(atans(8)-atans(7))+CC(3)*logs(7)-&
            CC(6)*(atans(6)-atans(5))+logs(2)*CC(4)+CC(2)*logs(3)

        CC(1) = 0
        CC(2) = dphi2*q*(w+b)*xi2
        CC(3) = a*dphi2*q*(w+b)*xi2
        CC(4) = (2.0_DP*dphi*q*(w+b)*xi*(a2*dphi2*xi2-2.0_DP))/&
            sqrt(4.0_DP-a2*dphi2*xi2)

        CC(5) = (2.0_DP*dphi*q*(w+b)*xi*(a2*dphi2*xi2-2.0_DP*a*dphi2*xi2+&
            &dphi2*xi2-2.0_DP))/sqrt(4.0_DP-a12*dphi2*xi2)
        RES(S2O_E_PP) = CC(3)*logs(8)-CC(5)*(atans(8)-atans(7))-&
            CC(4)*(atans(6)-atans(5))+CC(2)*logs(2)

        RES(S2O_E_TT)=RES(S2O_E_TT)*xi
        RES(S2O_E_PT)=RES(S2O_E_PT)*xi/sin_r
        RES(S2O_E_PP)=RES(S2O_E_PP)/sin_r

    ENDSUBROUTINE
PURE FUNCTION GET_CORRECTORS_FOR_E_LP_TT_POLAR(phi_r, theta_r, phi_s,  theta_s) RESULT(RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s
        REAL(DP) :: RES
        REAL(DP) ::a1, a2, b1, b2, t, t1
        REAL(DP) ::a12, a22, b12, b22
        a1=SIN((phi_r-phi_s(1))/R_TWO)
        a2=SIN((phi_r-phi_s(2))/R_TWO)

        b1=COS((phi_r-phi_s(1))/R_TWO)
        b2=COS((phi_r-phi_s(2))/R_TWO)


        a12=a1**2
        b12=b1**2

        a22=a2**2
        b22=b2**2
        t=theta_s/theta_r
        t1=(t-R_ONE)**2


        RES=(t*(t*((4.0_DP*a1*b1-4.0_DP*a2*b2)*t+(8.0_DP-16.0_DP*a12)*a2*b2+&
            (16.0_DP*a1*a22-8.0_DP*a1)*b1)-&
            &4.0_DP*a2*b2+4.0_DP*a1*b1))/(t*(t*(t*(t+4.0_DP*a22+4.0_DP*a12-4.0_DP)+&
            (16.0_DP*a12-8.0_DP)*a22-8.0_DP*a12+6.0_DP)+4.0_DP*a22+4.0_DP*a12-4.0_DP)+1.0_DP)

    ENDFUNCTION

PURE FUNCTION GET_INTEGRALS_FOR_E_LP_TT_POLAR(phi_r, theta_r, phi_s,  theta_s) RESULT(RES)
        REAL(DP), INTENT(IN):: phi_r, theta_r
        REAL(DP), INTENT(IN):: phi_s(2), theta_s(2)
        REAL(DP) :: RES

        REAL(DP) :: atans(4), logs(2)
        REAL(DP) ::a1, a2, b1, b2, p, q, sb1, sb2, c1, c2
        REAL(DP) ::a12, a22, b12, b22, p2, q2, theta2
        a1=SIN((phi_r-phi_s(1))/R_TWO)
        a2=SIN((phi_r-phi_s(2))/R_TWO)

        b1=COS((phi_r-phi_s(1))/R_TWO)
        b2=COS((phi_r-phi_s(2))/R_TWO)

        sb1=SIGN(R_ONE,b1)
        sb2=SIGN(R_ONE,b2)

        c1=COS((phi_r-phi_s(1)))
        c2=COS((phi_r-phi_s(2)))

        a12=a1**2
        b12=b1**2

        a22=a2**2
        b22=b2**2

        theta2=theta_s(2)**2

        p=theta_r/theta_s(2)
        q=theta_s(1)/theta_s(2)

        p2=p**2
        q2=q**2
        IF (ABS(b1)>TINY(b1) ) THEN 
            atans(1) = -ATAN(((2.0_DP*a1**2*p-p+1.0_DP)/(a1*b1*p*sb1))/2.0_DP)
            atans(3) = -ATAN(((q+2.0_DP*a1**2*p-p)/(a1*b1*p*sb1))/2.0_DP)
        ELSE
            atans(1)=-SIGN(PI/2,(2.0_DP*a1**2*p-p+1.0_DP)/a1)
            atans(2)=-SIGN(PI/2,(q+2.0_DP*a1**2*p-p)/a1)    
        ENDIF
        IF (ABS(b2)>TINY(b2) ) THEN 
            atans(2) = -ATAN(((2.0_DP*a2**2*p-p+1.0_DP)/(a2*b2*p*sb2))/2.0_DP)
            atans(4) = -ATAN(((q+2.0_DP*a2**2*p-p)/(a2*b2*p*sb2))/2.0_DP)
        ELSE
            atans(2) = -SIGN(PI/2,(2.0_DP*a2**2*p-p+1.0_DP)/a2)
            atans(4) = -SIGN(PI/2,(q+2.0_DP*a2**2*p-p)/a2)
        ENDIF

        logs(1) = LOG(((p-1.0_DP)**2+4.0_DP*a12*p)/((q-p)**2+4.0_DP*a12*p*q))
        logs(2) = LOG(((p-1.0_DP)**2+4.0_DP*a22*p)/((q-p)**2+4.0_DP*a22*p*q))

        RES = -2.0_DP*p*(atans(4)*c2*sb2-atans(2)*c2*sb2-&
            atans(3)*c1*sb1+atans(1)*c1*sb1+&
            logs(2)*a2*b2-logs(1)*a1*b1)*theta_s(2)
    ENDFUNCTION
END MODULE  INTEGRATION_TRICKS


MODULE  DOUBLE_LATERAL_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE
    PUBLIC::GET_QUADRUPLE_INTEGRATION_COEFFS
    PUBLIC::GET_TRIPLE_INTEGRATION_COEFFS
    PUBLIC::GET_DOUBLE_INTEGRATION_COEFFS_SAME_DIRECTION
    PUBLIC::GET_DOUBLE_INTEGRATION_ALONG_PHI
    PUBLIC::GET_DOUBLE_INTEGRATION_ALONG_THETA
    PUBLIC::GET_QUADRUPLE_INTEGRATION_ANGLES
    PUBLIC::GET_TRIPLE_INTEGRATION_ANGLES
CONTAINS

    FUNCTION GET_DOUBLE_INTEGRATION_ALONG_PHI(phi_s,phi_r,theta_s,theta_r,N) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(1:N)
        REAL(DP)::W(0:N)
        REAL(DP)::a,b,y,x1,x2,x3,x4,tau2
        REAL(DP),PARAMETER::sum_sing(2,2)=RESHAPE([R_ONE,-R_ONE,-R_ONE,R_ONE],[2,2])
        INTEGER::Is,Ir
        b=R_TWO
        RES=R_ZERO
        CALL PREPARE_PHI_INTERVAL(phi_s,phi_r,x1,x2,x3,x4,tau2)
        DO Is=1,2; DO Ir=1,2
            a=SIN(theta_s(Is))*SIN(theta_r(Ir))*R_HALF
            IF (a>R_ZERO) THEN
                y=SIN((theta_s(Is)-theta_r(Ir))*R_HALF)
                W=GET_DOUBLE_INTEGRATION_COEFFS_SAME_DIRECTION(&
                    &x1,x2,x3,x4,a,b,y,N)
                RES=RES+W(1:)*a*sum_sing(Is,Ir)/tau2*R_TWO
            ENDIF
        ENDDO;ENDDO

    ENDFUNCTION 

    FUNCTION GET_DOUBLE_INTEGRATION_ALONG_THETA(phi_s,phi_r,theta_s,theta_r,N) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(1:N)
        REAL(DP)::W(0:N)
        REAL(DP)::a,b,y,x1,x2,x3,x4,tau2
        REAL(DP),PARAMETER::sum_sing(2,2)=RESHAPE([R_ONE,-R_ONE,-R_ONE,R_ONE],[2,2])
        INTEGER::Is,Ir
        b=SIN(SUM(theta_r)*R_HALF)*SIN(SUM(theta_s)*R_HALF)
        RES=R_ZERO
        DO Is=1,2; DO Ir=1,2
            a=R_HALF
            y=SIN((phi_s(Is)-phi_r(Ir))*R_HALF)
            W=GET_DOUBLE_INTEGRATION_COEFFS_SAME_DIRECTION(&
                &theta_s(1),theta_s(2),theta_r(1),theta_r(2),a,b,y,N)
            RES=RES+W(1:)*sum_sing(Is,Ir)
        ENDDO;ENDDO

    ENDFUNCTION 
    FUNCTION GET_QUADRUPLE_INTEGRATION_ANGLES(phi_s,phi_r,theta_s,theta_r,N) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(1:N)
        REAL(DP)::W(0:N)
        REAL(DP)::a,b,y,x1,x2,x3,x4,tau2
        a=SIN(SUM(theta_r)*R_HALF)*SIN(SUM(theta_s)*R_HALF)*R_HALF
        b=R_HALF
        CALL PREPARE_PHI_INTERVAL(phi_s,phi_r,x1,x2,x3,x4,tau2)
        W=GET_QUADRUPLE_INTEGRATION_COEFFS(x1,x2,x3,x4,theta_s(1),theta_s(2),theta_r(1),theta_r(2),a,b,N)
        RES=W(1:)*COS(SUM(theta_r)*R_HALF)*COS(SUM(theta_s)*R_HALF)/tau2
    ENDFUNCTION

    FUNCTION GET_TRIPLE_INTEGRATION_ANGLES(phi_s,phi_r,theta_s,theta_r,N) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(1:N)
        REAL(DP)::W(0:N)
        REAL(DP)::a,b,y,x1,x2,x3,x4,tau2,y1,y2
        REAL(DP),PARAMETER::sum_sing(2,2)=RESHAPE([R_ONE,-R_ONE,-R_ONE,R_ONE],[2,2])
        INTEGER::Is,Ir,s
        b=R_HALF
        RES=R_ZERO
        CALL PREPARE_PHI_INTERVAL(phi_s,phi_r,x1,x2,x3,x4,tau2)
        s=1
        DO Is=1,2
            IF (theta_s(Is)>0) THEN
                a=SIN(theta_s(Is))*SIN(SUM(theta_r)*R_HALF)*R_HALF
                y1=theta_r(1)-theta_s(Is)
                y2=theta_r(2)-theta_s(Is)

                W=GET_TRIPLE_INTEGRATION_COEFFS(x1,x2,x3,x4,y1,y2,a,b,N)
                RES=RES+s*W(1:)*COS(SUM(theta_r)*R_HALF)*SIN(theta_s(Is))/tau2
            ENDIF
            s=-s
        ENDDO

        s=1
        DO Ir=1,2
            IF (theta_r(Ir)>0) THEN
                a=SIN(theta_r(Ir))*SIN(SUM(theta_s)*R_HALF)*R_HALF
                y1=theta_s(1)-theta_r(Ir)
                y2=theta_s(2)-theta_r(Ir)

                W=GET_TRIPLE_INTEGRATION_COEFFS(x1,x2,x3,x4,y1,y2,a,b,N)
                RES=RES+s*W(1:)*COS(SUM(theta_s)*R_HALF)*SIN(theta_r(Ir))/tau2
            ENDIF
            s=-s
        ENDDO


    ENDFUNCTION 

    SUBROUTINE PREPARE_PHI_INTERVAL(phi_s,phi_r,x1,x2,x3,x4,tau2)
        REAL(DP),INTENT(IN)::phi_s(2),phi_r(2)
        REAL(DP),INTENT(OUT)::x1,x2,x3,x4,tau2
        REAL(DP)::u0,t1,t2
        u0=MINVAL(ABS(phi_s-phi_r(1)))*R_HALF
        t1=COS(u0)
        t2=SIN(u0)
        x1=phi_s(1)*t1
        x2=phi_s(2)*t1
        x3=phi_r(1)*t1-t2
        x4=phi_r(2)*t1-t2
        tau2=t1*t1
    ENDSUBROUTINE

    FUNCTION GET_QUADRUPLE_INTEGRATION_COEFFS(x1,x2,x3,x4,y1,y2,y3,y4,a,b,N) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2,x3,x4,y1,y2,y3,y4,a,b
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(0:N)
        REAL(DP)::LEG_POLS(16,0:N+2)
        REAL(DP)::XX(16)
        REAL(DP)::An1(16,0:N+1)
        REAL(DP)::Bn(8,0:N+1)
        REAL(DP)::Dn1(4,0:N)
        REAL(DP)::AB(2),D2(8)

        INTEGER::I,J
        AB(1)=a
        AB(2)=b
        CALL INIT_LEG_POLS()
        XX=LEG_POLS(:,1)
        DO I=2, N+2
            LEG_POLS(:,I)=GET_NEXT_LEG_POL(I,XX,LEG_POLS(:,I-1),LEG_POLS(:,I-2))
        ENDDO
        CALL INIT_A1()
        DO I=1, N+1
            DO J=1,16
                An1(J,I)=GET_A1(J,I)
            ENDDO
        ENDDO
        CALL INIT_D2()
        CALL INIT_B()

        DO I=2, N+1
            DO J=1,8
                Bn(J,I)=GET_B(J,I)
            ENDDO
        ENDDO
        CALL INIT_D1()

        DO I=1, N
            DO J=1,4
                Dn1(J,I)=GET_D1(J,I)
            ENDDO
        ENDDO
        CALL INIT_E()
        DO I=2, N
            RES(I)=GET_E(I)
        ENDDO
    CONTAINS

        SUBROUTINE INIT_LEG_POLS()
            LEG_POLS(:,0)=R_ONE
            LEG_POLS(1,1) = y3*(R_TWO*b*y1-b*y3)-b&
                &*y1**2+x3*(R_TWO*a*x1-a*x3)-a*x1**2+R_ONE
            LEG_POLS(2,1) = y4*(R_TWO*b*y1-b*y4)-b&
                &*y1**2+x3*(R_TWO*a*x1-a*x3)-a*x1**2+R_ONE
            LEG_POLS(3,1) = y3*(R_TWO*b*y1-b*y3)-b&
                &*y1**2+x4*(R_TWO*a*x1-a*x4)-a*x1**2+R_ONE
            LEG_POLS(4,1) = y4*(R_TWO*b*y1-b*y4)-b&
                &*y1**2+x4*(R_TWO*a*x1-a*x4)-a*x1**2+R_ONE
            LEG_POLS(5,1) = y3*(R_TWO*b*y2-b*y3)-b&
                &*y2**2+x3*(R_TWO*a*x1-a*x3)-a*x1**2+R_ONE
            LEG_POLS(6,1) = y4*(R_TWO*b*y2-b*y4)-b&
                &*y2**2+x3*(R_TWO*a*x1-a*x3)-a*x1**2+R_ONE
            LEG_POLS(7,1) = y3*(R_TWO*b*y2-b*y3)-b&
                &*y2**2+x4*(R_TWO*a*x1-a*x4)-a*x1**2+R_ONE
            LEG_POLS(8,1) = y4*(R_TWO*b*y2-b*y4)-b&
                &*y2**2+x4*(R_TWO*a*x1-a*x4)-a*x1**2+R_ONE
            LEG_POLS(9,1) = y3*(R_TWO*b*y1-b*y3)-b&
                &*y1**2+x3*(R_TWO*a*x2-a*x3)-a*x2**2+R_ONE
            LEG_POLS(10,1) = y4*(R_TWO*b*y1-b*y4)-b&
                &*y1**2+x3*(R_TWO*a*x2-a*x3)-a*x2**2+R_ONE
            LEG_POLS(11,1) = y3*(R_TWO*b*y1-b*y3)-b&
                &*y1**2+x4*(R_TWO*a*x2-a*x4)-a*x2**2+R_ONE
            LEG_POLS(12,1) = y4*(R_TWO*b*y1-b*y4)-b&
                &*y1**2+x4*(R_TWO*a*x2-a*x4)-a*x2**2+R_ONE
            LEG_POLS(13,1) = y3*(R_TWO*b*y2-b*y3)-b&
                &*y2**2+x3*(R_TWO*a*x2-a*x3)-a*x2**2+R_ONE
            LEG_POLS(14,1) = y4*(R_TWO*b*y2-b*y4)-b&
                &*y2**2+x3*(R_TWO*a*x2-a*x3)-a*x2**2+R_ONE
            LEG_POLS(15,1) = y3*(R_TWO*b*y2-b*y3)-b&
                &*y2**2+x4*(R_TWO*a*x2-a*x4)-a*x2**2+R_ONE
            LEG_POLS(16,1) = y4*(R_TWO*b*y2-b*y4)-b&
                &*y2**2+x4*(R_TWO*a*x2-a*x4)-a*x2**2+R_ONE
        ENDSUBROUTINE
        SUBROUTINE INIT_A1()
            An1(1,0) = ((x4-x3)*(x4+x3-R_TWO*x1))/R_TWO
            An1(2,0) = ((x4-x3)*(x4+x3-R_TWO*x1))/R_TWO
            An1(3,0) = ((x4-x3)*(x4+x3-R_TWO*x1))/R_TWO
            An1(4,0) = ((x4-x3)*(x4+x3-R_TWO*x1))/R_TWO
            An1(5,0) = ((x4-x3)*(x4+x3-R_TWO*x2))/R_TWO
            An1(6,0) = ((x4-x3)*(x4+x3-R_TWO*x2))/R_TWO
            An1(7,0) = ((x4-x3)*(x4+x3-R_TWO*x2))/R_TWO
            An1(8,0) = ((x4-x3)*(x4+x3-R_TWO*x2))/R_TWO
            An1(9,0) = ((y4-y3)*(y4+y3-R_TWO*y1))/R_TWO
            An1(10,0) = ((y4-y3)*(y4+y3-R_TWO*y1))/R_TWO
            An1(11,0) = ((y4-y3)*(y4+y3-R_TWO*y1))/R_TWO
            An1(12,0) = ((y4-y3)*(y4+y3-R_TWO*y1))/R_TWO
            An1(13,0) = ((y4-y3)*(y4+y3-R_TWO*y2))/R_TWO
            An1(14,0) = ((y4-y3)*(y4+y3-R_TWO*y2))/R_TWO
            An1(15,0) = ((y4-y3)*(y4+y3-R_TWO*y2))/R_TWO
            An1(16,0) = ((y4-y3)*(y4+y3-R_TWO*y2))/R_TWO
        ENDSUBROUTINE

        SUBROUTINE INIT_D2()
            D2(1) = (x4-x1)**2
            D2(2) = (x4-x2)**2
            D2(3) = (x3-x1)**2
            D2(4) = (x3-x2)**2
            D2(5) = (y4-y1)**2
            D2(6) = (y4-y2)**2
            D2(7) = (y3-y1)**2
            D2(8) = (y3-y2)**2
        ENDSUBROUTINE


        SUBROUTINE INIT_B()
            Bn(1,0) = (1.E+0_DP*x2-1.E&
                &+0_DP*x1)*x4+(1.E+0_DP*x1-1.E+0_DP*x2)*x3
            Bn(1,1) = y3*(((1.E+0_DP&
                &*b*x1-1.E+0_DP*b*x2)*x4+(1.E+0_DP*b*x2-1.E&
                &+0_DP*b*x1)*x3)*y3+((2.E+0_DP*b*x2-2.E&
                &+0_DP*b*x1)*x4+(2.E+0_DP*b*x1-2.E+0_DP&
                &*b*x2)*x3)*y1)+((1.E+0_DP*b*x1-1.E+0_DP&
                &*b*x2)*x4+(1.E+0_DP*b*x2-1.E+0_DP*b*x1)&
                &*x3)*y1**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a&
                &*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1*&
                &*2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a&
                &*x2**2)+x1*(3.333333333333333E-1_DP*a&
                &*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP&
                &*a*x1)*x3-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1&
                &**2)+x2*(3.333333333333333E-1_DP*a&
                &*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
            Bn(2,0) = (1.E+0_DP*x2-1.E&
                &+0_DP*x1)*x4+(1.E+0_DP*x1-1.E+0_DP*x2)*x3
            Bn(2,1) = y3*(((1.E+0_DP&
                &*b*x1-1.E+0_DP*b*x2)*x4+(1.E+0_DP*b*x2-1.E&
                &+0_DP*b*x1)*x3)*y3+((2.E+0_DP*b*x2-2.E&
                &+0_DP*b*x1)*x4+(2.E+0_DP*b*x1-2.E+0_DP&
                &*b*x2)*x3)*y2)+((1.E+0_DP*b*x1-1.E+0_DP&
                &*b*x2)*x4+(1.E+0_DP*b*x2-1.E+0_DP*b*x1)&
                &*x3)*y2**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a&
                &*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1*&
                &*2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a&
                &*x2**2)+x1*(3.333333333333333E-1_DP*a&
                &*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP&
                &*a*x1)*x3-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1&
                &**2)+x2*(3.333333333333333E-1_DP*a&
                &*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
            Bn(3,0) = (1.E+0_DP*x2-1.E&
                &+0_DP*x1)*x4+(1.E+0_DP*x1-1.E+0_DP*x2)*x3
            Bn(3,1) = y4*(((1.E+0_DP&
                &*b*x1-1.E+0_DP*b*x2)*x4+(1.E+0_DP*b*x2-1.E&
                &+0_DP*b*x1)*x3)*y4+((2.E+0_DP*b*x2-2.E&
                &+0_DP*b*x1)*x4+(2.E+0_DP*b*x1-2.E+0_DP&
                &*b*x2)*x3)*y1)+((1.E+0_DP*b*x1-1.E+0_DP&
                &*b*x2)*x4+(1.E+0_DP*b*x2-1.E+0_DP*b*x1)&
                &*x3)*y1**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a&
                &*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1*&
                &*2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a&
                &*x2**2)+x1*(3.333333333333333E-1_DP*a&
                &*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP&
                &*a*x1)*x3-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1&
                &**2)+x2*(3.333333333333333E-1_DP*a&
                &*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
            Bn(4,0) = (1.E+0_DP*x2-1.E&
                &+0_DP*x1)*x4+(1.E+0_DP*x1-1.E+0_DP*x2)*x3
            Bn(4,1) = y4*(((1.E+0_DP&
                &*b*x1-1.E+0_DP*b*x2)*x4+(1.E+0_DP*b*x2-1.E&
                &+0_DP*b*x1)*x3)*y4+((2.E+0_DP*b*x2-2.E&
                &+0_DP*b*x1)*x4+(2.E+0_DP*b*x1-2.E+0_DP&
                &*b*x2)*x3)*y2)+((1.E+0_DP*b*x1-1.E+0_DP&
                &*b*x2)*x4+(1.E+0_DP*b*x2-1.E+0_DP*b*x1)&
                &*x3)*y2**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a&
                &*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1*&
                &*2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a&
                &*x2**2)+x1*(3.333333333333333E-1_DP*a&
                &*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP&
                &*a*x1)*x3-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1&
                &**2)+x2*(3.333333333333333E-1_DP*a&
                &*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
            Bn(5,0) = (1.E+0_DP*y2-1.E&
                &+0_DP*y1)*y4+(1.E+0_DP*y1-1.E+0_DP*y2)*y3
            Bn(5,1) = y4&
                &*(y4*((3.333333333333333E-1_DP*b*y1-3.333333333333333E-1_DP&
                &*b*y2)*y4+5.E-1_DP*b*y2**2-5.E-1_DP*b*y1&
                &**2)+y2*((-3.333333333333333E-1_DP*b*y2&
                &**2)+x3*(2.E+0_DP*a*x1-1.E+0_DP&
                &*a*x3)-1.E+0_DP*a*x1**2+1.E&
                &+0_DP)+y1*(3.333333333333333E-1_DP*b*y1**2+x3*(1.E&
                &+0_DP*a*x3-2.E+0_DP*a*x1)+1.E+0_DP*a*x1&
                &**2-1.E+0_DP))+y3&
                &*(y3*((3.333333333333333E-1_DP*b*y2-3.333333333333333E-1_DP&
                &*b*y1)*y3-5.E-1_DP*b*y2**2+5.E-1_DP*b*y1*&
                &*2)+y2*(3.333333333333333E-1_DP*b*y2*&
                &*2+x3*(1.E+0_DP*a*x3-2.E+0_DP*a*x1)+1.E&
                &+0_DP*a*x1**2-1.E&
                &+0_DP)+y1*((-3.333333333333333E-1_DP*b*y1**2)+x3*(2.E+0_DP&
                &*a*x1-1.E+0_DP*a*x3)-1.E+0_DP*a*x1**2+1.E+0_DP)&
                &)
            Bn(6,0) = (1.E+0_DP*y2-1.E&
                &+0_DP*y1)*y4+(1.E+0_DP*y1-1.E+0_DP*y2)*y3
            Bn(6,1) = y4&
                &*(y4*((3.333333333333333E-1_DP*b*y1-3.333333333333333E-1_DP&
                &*b*y2)*y4+5.E-1_DP*b*y2**2-5.E-1_DP*b*y1&
                &**2)+y2*((-3.333333333333333E-1_DP*b*y2&
                &**2)+x3*(2.E+0_DP*a*x2-1.E+0_DP&
                &*a*x3)-1.E+0_DP*a*x2**2+1.E&
                &+0_DP)+y1*(3.333333333333333E-1_DP*b*y1**2+x3*(1.E&
                &+0_DP*a*x3-2.E+0_DP*a*x2)+1.E+0_DP*a*x2&
                &**2-1.E+0_DP))+y3&
                &*(y3*((3.333333333333333E-1_DP*b*y2-3.333333333333333E-1_DP&
                &*b*y1)*y3-5.E-1_DP*b*y2**2+5.E-1_DP*b*y1*&
                &*2)+y2*(3.333333333333333E-1_DP*b*y2*&
                &*2+x3*(1.E+0_DP*a*x3-2.E+0_DP*a*x2)+1.E&
                &+0_DP*a*x2**2-1.E&
                &+0_DP)+y1*((-3.333333333333333E-1_DP*b*y1**2)+x3*(2.E+0_DP&
                &*a*x2-1.E+0_DP*a*x3)-1.E+0_DP*a*x2**2+1.E+0_DP)&
                &)
            Bn(7,0) = (1.E+0_DP*y2-1.E&
                &+0_DP*y1)*y4+(1.E+0_DP*y1-1.E+0_DP*y2)*y3
            Bn(7,1) = y4&
                &*(y4*((3.333333333333333E-1_DP*b*y1-3.333333333333333E-1_DP&
                &*b*y2)*y4+5.E-1_DP*b*y2**2-5.E-1_DP*b*y1&
                &**2)+y2*((-3.333333333333333E-1_DP*b*y2&
                &**2)+x4*(2.E+0_DP*a*x1-1.E+0_DP&
                &*a*x4)-1.E+0_DP*a*x1**2+1.E&
                &+0_DP)+y1*(3.333333333333333E-1_DP*b*y1**2+x4*(1.E&
                &+0_DP*a*x4-2.E+0_DP*a*x1)+1.E+0_DP*a*x1&
                &**2-1.E+0_DP))+y3&
                &*(y3*((3.333333333333333E-1_DP*b*y2-3.333333333333333E-1_DP&
                &*b*y1)*y3-5.E-1_DP*b*y2**2+5.E-1_DP*b*y1*&
                &*2)+y2*(3.333333333333333E-1_DP*b*y2*&
                &*2+x4*(1.E+0_DP*a*x4-2.E+0_DP*a*x1)+1.E&
                &+0_DP*a*x1**2-1.E&
                &+0_DP)+y1*((-3.333333333333333E-1_DP*b*y1**2)+x4*(2.E+0_DP&
                &*a*x1-1.E+0_DP*a*x4)-1.E+0_DP*a*x1**2+1.E+0_DP)&
                &)
            Bn(8,0) = (1.E+0_DP*y2-1.E&
                &+0_DP*y1)*y4+(1.E+0_DP*y1-1.E+0_DP*y2)*y3
            Bn(8,1) = y4&
                &*(y4*((3.333333333333333E-1_DP*b*y1-3.333333333333333E-1_DP&
                &*b*y2)*y4+5.E-1_DP*b*y2**2-5.E-1_DP*b*y1&
                &**2)+y2*((-3.333333333333333E-1_DP*b*y2&
                &**2)+x4*(2.E+0_DP*a*x2-1.E+0_DP&
                &*a*x4)-1.E+0_DP*a*x2**2+1.E&
                &+0_DP)+y1*(3.333333333333333E-1_DP*b*y1**2+x4*(1.E&
                &+0_DP*a*x4-2.E+0_DP*a*x2)+1.E+0_DP*a*x2&
                &**2-1.E+0_DP))+y3&
                &*(y3*((3.333333333333333E-1_DP*b*y2-3.333333333333333E-1_DP&
                &*b*y1)*y3-5.E-1_DP*b*y2**2+5.E-1_DP*b*y1*&
                &*2)+y2*(3.333333333333333E-1_DP*b*y2*&
                &*2+x4*(1.E+0_DP*a*x4-2.E+0_DP*a*x2)+1.E&
                &+0_DP*a*x2**2-1.E&
                &+0_DP)+y1*((-3.333333333333333E-1_DP*b*y1**2)+x4*(2.E+0_DP&
                &*a*x2-1.E+0_DP*a*x4)-1.E+0_DP*a*x2**2+1.E+0_DP)&
                &)
        ENDSUBROUTINE

        SUBROUTINE INIT_D1()
            Dn1(1,0) = y4&
                &*(((5.E-1_DP*x2-5.E-1_DP*x1)*x4+(5.E-1_DP*x1-5.E-1_DP&
                &*x2)*x3)*y4+((1.E+0_DP*x1-1.E+0_DP*x2)&
                &*x4+(1.E+0_DP*x2-1.E+0_DP*x1)*x3)&
                &*y1)+y3*(((5.E-1_DP*x1-5.E-1_DP*x2)&
                &*x4+(5.E-1_DP*x2-5.E-1_DP*x1)*x3)*y3+((1.E&
                &+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP&
                &*x1-1.E+0_DP*x2)*x3)*y1)
            Dn1(2,0) = y4&
                &*(((5.E-1_DP*x2-5.E-1_DP*x1)*x4+(5.E-1_DP*x1-5.E-1_DP&
                &*x2)*x3)*y4+((1.E+0_DP*x1-1.E+0_DP*x2)&
                &*x4+(1.E+0_DP*x2-1.E+0_DP*x1)*x3)&
                &*y2)+y3*(((5.E-1_DP*x1-5.E-1_DP*x2)&
                &*x4+(5.E-1_DP*x2-5.E-1_DP*x1)*x3)*y3+((1.E&
                &+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP&
                &*x1-1.E+0_DP*x2)*x3)*y2)
            Dn1(3,0) = ((x4*(5.E-1_DP&
                &*x4-1.E+0_DP*x1)+x3*(1.E+0_DP*x1-5.E-1_DP&
                &*x3))*y2+(x4*(1.E+0_DP*x1-5.E-1_DP&
                &*x4)+x3*(5.E-1_DP*x3-1.E+0_DP*x1))*y1)*y4&
                &+((x4*(1.E+0_DP*x1-5.E-1_DP*x4)&
                &+x3*(5.E-1_DP*x3-1.E+0_DP*x1))*y2+(x4&
                &*(5.E-1_DP*x4-1.E+0_DP*x1)+x3*(1.E&
                &+0_DP*x1-5.E-1_DP*x3))*y1)*y3
            Dn1(4,0) = ((x4*(5.E-1_DP&
                &*x4-1.E+0_DP*x2)+x3*(1.E+0_DP*x2-5.E-1_DP&
                &*x3))*y2+(x4*(1.E+0_DP*x2-5.E-1_DP&
                &*x4)+x3*(5.E-1_DP*x3-1.E+0_DP*x2))*y1)*y4&
                &+((x4*(1.E+0_DP*x2-5.E-1_DP*x4)&
                &+x3*(5.E-1_DP*x3-1.E+0_DP*x2))*y2+(x4&
                &*(5.E-1_DP*x4-1.E+0_DP*x2)+x3*(1.E&
                &+0_DP*x2-5.E-1_DP*x3))*y1)*y3
        ENDSUBROUTINE

        SUBROUTINE INIT_E()
            RES(0) = (((1.E+0_DP&
                &*x2-1.E+0_DP*x1)*x4+(1.E+0_DP*x1-1.E+0_DP&
                &*x2)*x3)*y2+((1.E+0_DP*x1-1.E+0_DP*x2)&
                &*x4+(1.E+0_DP*x2-1.E+0_DP*x1)*x3)*y1)&
                &*y4+(((1.E+0_DP*x1-1.E+0_DP*x2)*x4&
                &+(1.E+0_DP*x2-1.E+0_DP*x1)*x3)*y2+((1.E&
                &+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP*x1-1.E&
                &+0_DP*x2)*x3)*y1)*y3
            RES(1) = y4&
                &*(y4*((((3.333333333333333E-1_DP&
                &*b*x1-3.333333333333333E-1_DP*b*x2)*x4&
                &+(3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b*x1)&
                &*x3)*y2&
                &+((3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b&
                &*x1)*x4+(3.333333333333333E-1_DP&
                &*b*x1-3.333333333333333E-1_DP*b*x2)*x3)*y1)*y4&
                &+((5.E-1_DP*b*x2-5.E-1_DP*b*x1)*x4+(5.E-1_DP*b&
                &*x1-5.E-1_DP*b*x2)*x3)*y2**2&
                &+((5.E-1_DP*b*x1-5.E-1_DP*b*x2)*x4+(5.E-1_DP*b&
                &*x2-5.E-1_DP*b*x1)*x3)*y1*&
                &*2)+y2*(((3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP&
                &*b*x2)*x4&
                &+(3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b*x1)*x3)*y2*&
                &*2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x4&
                &+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1**2)&
                &+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1&
                &**2-1.E+0_DP))+x3*(x3&
                &*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP&
                &*a*x1)*x3-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1*&
                &*2)+x2*(3.333333333333333E-1_DP*a*x2*&
                &*2-1.E+0_DP)+x1&
                &*(1.E+0_DP-3.333333333333333E-1_DP*a*x1*&
                &*2)))+y1*(((3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b&
                &*x1)*x4&
                &+(3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b*x2)*x3)*y1**2&
                &+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)*x4-5.E-1_DP&
                &*a*x2**2+5.E-1_DP*a*x1*&
                &*2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1&
                &**2))+x3*(x3&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a&
                &*x2)*x3+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1**2)&
                &+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1&
                &**2-1.E+0_DP))))&
                &+y3*(y3*((((3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP&
                &*b*x1)*x4&
                &+(3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b*x2)&
                &*x3)*y2&
                &+((3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b&
                &*x2)*x4+(3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP&
                &*b*x1)*x3)*y1)*y3+((5.E-1_DP*b&
                &*x1-5.E-1_DP*b*x2)*x4+(5.E-1_DP*b*x2-5.E-1_DP&
                &*b*x1)*x3)*y2**2+((5.E-1_DP*b&
                &*x2-5.E-1_DP*b*x1)*x4+(5.E-1_DP*b*x1-5.E-1_DP&
                &*b*x2)*x3)*y1**2)&
                &+y2*(((3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b&
                &*x1)*x4&
                &+(3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b*x2)*x3)*y2**2&
                &+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)*x4-5.E-1_DP*a&
                &*x2**2+5.E-1_DP*a*x1*&
                &*2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1*&
                &*2))+x3*(x3&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)&
                &*x3+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1**2)&
                &+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1&
                &**2-1.E+0_DP)))+y1&
                &*(((3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b&
                &*x2)*x4&
                &+(3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b*x1)*x3)*y1**2&
                &+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x4+5.E-1_DP*a&
                &*x2**2-5.E-1_DP*a*x1**2)&
                &+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1**2-1.E&
                &+0_DP))+x3*(x3&
                &*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)&
                &*x3-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1*&
                &*2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E+0_DP)&
                &+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))&
                &))
        ENDSUBROUTINE

        PURE    FUNCTION GET_A1(I,K) RESULT(A1)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::A1
            INTEGER::I1,I2,I3
            REAL(DP)::p(0:1,2)
            SELECT CASE(I) 
            CASE( 1 ) 
                I1= 1 ; I2= 3 ; I3= 1 
            CASE( 2 ) 
                I1= 5 ; I2= 7 ; I3= 1 
            CASE( 3 ) 
                I1= 2 ; I2= 4 ; I3= 1 
            CASE( 4 ) 
                I1= 6 ; I2= 8 ; I3= 1 
            CASE( 5 ) 
                I1= 9 ; I2= 11 ; I3= 1 
            CASE( 6 ) 
                I1= 13 ; I2= 15 ; I3= 1 
            CASE( 7 ) 
                I1= 10 ; I2= 12 ; I3= 1 
            CASE( 8 ) 
                I1= 14 ; I2= 16 ; I3= 1 
            CASE( 9 ) 
                I1= 1 ; I2= 2 ; I3= 2 
            CASE( 10 ) 
                I1= 9 ; I2= 10 ; I3= 2 
            CASE( 11 ) 
                I1= 3 ; I2= 4 ; I3= 2 
            CASE( 12 ) 
                I1= 11 ; I2= 12 ; I3= 2 
            CASE( 13 ) 
                I1= 5 ; I2= 6 ; I3= 2 
            CASE( 14 ) 
                I1= 13 ; I2= 14 ; I3= 2 
            CASE( 15 ) 
                I1= 7 ; I2= 8 ; I3= 2 
            CASE( 16 ) 
                I1= 15 ; I2= 16 ; I3= 2 
            ENDSELECT 
            p(0,1)=LEG_POLS(I1,K-1)
            p(0,2)=LEG_POLS(I2,K-1)
            p(1,1)=LEG_POLS(I1,K+1)
            p(1,2)=LEG_POLS(I2,K+1)
            A1=-R_ONE/R_TWO/AB(I3)/(R_TWO*K+R_ONE)*((p(1,2)-p(1,1))-(p(0,2)-p(0,1)))
        ENDFUNCTION

        PURE    FUNCTION GET_B(I,K) RESULT(B)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::B
            INTEGER::I1,I2,I3,I4
            REAL(DP)::p,q
            SELECT CASE(I) 
            CASE( 1 ) 
                I1= 5 ; I2 = 1 ; I3 = 2 ; I4 = 7 
            CASE( 2 ) 
                I1= 6 ; I2 = 2 ; I3 = 2 ; I4 = 8 
            CASE( 3 ) 
                I1= 7 ; I2 = 3 ; I3 = 2 ; I4 = 5 
            CASE( 4 ) 
                I1= 8 ; I2 = 4 ; I3 = 2 ; I4 = 6 
            CASE( 5 ) 
                I1= 13 ; I2 = 9 ; I3 = 1 ; I4 = 3 
            CASE( 6 ) 
                I1= 14 ; I2 = 10 ; I3 = 1 ; I4 = 4 
            CASE( 7 ) 
                I1= 15 ; I2 = 11 ; I3 = 1; I4 = 1 
            CASE( 8 ) 
                I1= 16 ; I2 = 12 ; I3 = 1 ; I4 = 2 
            ENDSELECT
            p=An1(I2,K)-An1(I1,K)
            q=An1(I2,K-2)-An1(I1,K-2)

            B=R_TWO*(R_TWO*K-R_ONE)/(R_TWO*K+R_ONE)*Bn(I,K-1)*(R_ONE-D2(I4)*AB(I3))&
                &-(R_TWO*K-R_THREE)/(R_TWO*K+R_ONE)*Bn(I,K-2)&
                &+R_ONE/(R_TWO*K+R_ONE)*(p-q)

        ENDFUNCTION

        PURE FUNCTION GET_D1(I,K) RESULT(D1)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::D1
            INTEGER::I1,I2,I3,I4
            REAL(DP)::p,q
            SELECT CASE(I) 
            CASE( 1 ) 
                I1= 1 ; I2 = 3 ; I3 = 2 
            CASE( 2 ) 
                I1= 2 ; I2 = 4 ; I3 = 2 
            CASE( 3 ) 
                I1= 5 ; I2 = 7 ; I3 = 1 
            CASE( 4 ) 
                I1= 6 ; I2 = 8 ; I3 = 1 
            ENDSELECT 


            p=Bn(I2,K+1)-Bn(I1,K+1)
            q=Bn(I2,K-1)-Bn(I1,K-1)
            D1=-(p-q)/(R_TWO*K+R_ONE)/R_TWO/AB(I3)

        ENDFUNCTION

        FUNCTION GET_E(K) RESULT(E)
            INTEGER,INTENT(IN)::K
            REAL(DP)::E
            REAL(DP)::ax1,ax2,ay1,ay2
            ay1=(Dn1(2,K-2)-Dn1(1,K-2))/R_TWO
            ay2=(Dn1(2,K)-Dn1(1,K))/R_TWO

            ax1=(Dn1(4,K-2)-Dn1(3,K-2))/R_TWO
            ax2=(Dn1(4,K)-Dn1(3,K))/R_TWO
            E=(R_TWO*K-R_ONE)*RES(K-1)&
                &-(K-R_TWO)*RES(K-2)&
                &-ax2+ax1+ay1-ay2

            E=E/(K+R_ONE)
        ENDFUNCTION

    ENDFUNCTION



    FUNCTION GET_DOUBLE_INTEGRATION_COEFFS_SAME_DIRECTION(x1,x2,x3,x4,a,b,y,N)  RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2,x3,x4,a,b,y
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(0:N)
        REAL(DP)::LEG_POLS(4,0:N+2)
        REAL(DP)::XX(4)
        REAL(DP)::An1(2,0:N+1),p,q
        INTEGER::I,J
        CALL INIT_LEG_POLS()
        DO I=2, N+2
            LEG_POLS(:,I)=GET_NEXT_LEG_POL(I,XX,LEG_POLS(:,I-1),LEG_POLS(:,I-2))
        ENDDO
        CALL INIT_A1()
        DO I=1,N+1
            p=LEG_POLS(1,I+1)-LEG_POLS(1,I-1)
            q=LEG_POLS(2,I+1)-LEG_POLS(2,I-1)
            An1(1,I)=-(q-p)/a/R_TWO/(R_TWO*I+R_ONE)
            p=LEG_POLS(3,I+1)-LEG_POLS(3,I-1)
            q=LEG_POLS(4,I+1)-LEG_POLS(4,I-1)
            An1(2,I)=-(q-p)/a/R_TWO/(R_TWO*I+R_ONE)
        ENDDO   
        CALL INIT_B()
        DO I=2,N
            p=An1(2,I)-An1(1,I)
            q=An1(2,I-2)-An1(1,I-2)
            RES(I)=R_TWO*(R_TWO*I-R_ONE)/(R_TWO*I+R_ONE)*RES(I-1)*(R_ONE-b*y**2)&
                &-(R_TWO*I-R_THREE)/(R_TWO*I+R_ONE)*RES(I-2)&
                &+R_ONE/(R_TWO*I+R_ONE)*(q-p)
        ENDDO

    CONTAINS
        SUBROUTINE INIT_LEG_POLS
            LEG_POLS(:,0)=R_ONE

            LEG_POLS(1,1)= R_ONE -b*y**2-a*(x3-x1)**2
            LEG_POLS(2,1)= R_ONE -b*y**2-a*(x4-x1)**2
            LEG_POLS(3,1)= R_ONE -b*y**2-a*(x3-x2)**2
            LEG_POLS(4,1)= R_ONE -b*y**2-a*(x4-x2)**2
            XX=LEG_POLS(:,1)
        ENDSUBROUTINE
        SUBROUTINE INIT_A1
            An1(1,0) = ((x4-x3)*(x4+x3-R_TWO*x1))/R_TWO
            An1(2,0) = ((x4-x3)*(x4+x3-R_TWO*x2))/R_TWO
        ENDSUBROUTINE
        SUBROUTINE INIT_B
            RES(0) = (1.E+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP&
                &*x1-1.E+0_DP*x2)*x3
            RES(1) = ((1.E+0_DP*b*x1-1.E+0_DP*b*x2)*x4+(1.E&
                &+0_DP*b*x2-1.E+0_DP*b*x1)*x3)*y**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a&
                &*x1**2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)*x3-5.E-1_DP*a*x2&
                &**2+5.E-1_DP*a*x1**2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E&
                &+0_DP)+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
        ENDSUBROUTINE

    ENDFUNCTION

    FUNCTION GET_TRIPLE_INTEGRATION_COEFFS(x1,x2,x3,x4,y1,y2,a,b,N) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2,x3,x4,y1,y2,a,b
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES(0:N)
        REAL(DP)::LEG_POLS(8,0:N+2)
        REAL(DP)::XX(8),YY(4)
        REAL(DP)::An0(4,0:N+2)
        REAL(DP)::An1(4,0:N+1)
        REAL(DP)::Bn0(2,0:N+1)
        REAL(DP)::Cn1(2,0:N+1)
        REAL(DP)::AB(2)

        INTEGER::I,J
        AB(1)=a
        AB(2)=b
        YY(1) = x3-x1
        YY(2) = x3-x2
        YY(3) = x4-x1
        YY(4) = x4-x2

        CALL INIT_LEG_POLS()
        XX=LEG_POLS(:,1)
        DO I=2, N+2
            LEG_POLS(:,I)=GET_NEXT_LEG_POL(I,XX,LEG_POLS(:,I-1),LEG_POLS(:,I-2))
        ENDDO
        CALL INIT_A0()
        DO I=2, N+2
            DO J=1,4
                An0(J,I)=GET_A0(J,I)
            ENDDO
        ENDDO
        CALL INIT_A1()
        DO I=1, N+1
            DO J=1,4
                An1(J,I)=GET_A1(J,I)
            ENDDO
        ENDDO

        CALL INIT_B0()

        DO I=2, N+1
            DO J=1,2
                Bn0(J,I)=GET_B0(J,I)
            ENDDO
        ENDDO
        CALL INIT_C1()

        DO I=1, N+1
            DO J=1,2
                Cn1(J,I)=GET_C1(J,I)
            ENDDO
        ENDDO

        CALL INIT_D0()

        DO I=2, N
            RES(I)=GET_D0(I)
        ENDDO
    CONTAINS

        SUBROUTINE INIT_LEG_POLS()
            LEG_POLS(:,0)=R_ONE
            LEG_POLS(1,1) = (-b*y1**2)-a*(x3-x1)**2+R_ONE
            LEG_POLS(2,1) = (-b*y1**2)-a*(x3-x2)**2+R_ONE
            LEG_POLS(3,1) = (-b*y1**2)-a*(x4-x1)**2+R_ONE
            LEG_POLS(4,1) = (-b*y1**2)-a*(x4-x2)**2+R_ONE
            LEG_POLS(5,1) = (-b*y2**2)-a*(x3-x1)**2+R_ONE
            LEG_POLS(6,1) = (-b*y2**2)-a*(x3-x2)**2+R_ONE
            LEG_POLS(7,1) = (-b*y2**2)-a*(x4-x1)**2+R_ONE
            LEG_POLS(8,1) = (-b*y2**2)-a*(x4-x2)**2+R_ONE

        ENDSUBROUTINE
        SUBROUTINE INIT_A0()
            !An0 0 
            An0(:,0) = y2-y1
            !An0 1 
            An0(1,1) = y2*((-3.333333333333333E-1_DP*b*y2**2)+x3*(2.E&
                &+0_DP*a*x1-1.E+0_DP*a*x3)-1.E+0_DP*a*x1**2&
                &+1)+y1*(3.333333333333333E-1_DP*b*y1**2+x3*(1.E+0_DP*a*x3-2.E+0_DP*a*x1)+1.E+0_DP*a&
                &*x1**2-1.E+0_DP)
            An0(2,1) = y2*((-3.333333333333333E-1_DP*b*y2**2)+x3*(2.E&
                &+0_DP*a*x2-1.E+0_DP*a*x3)-1.E+0_DP*a*x2**2&
                &+1)+y1*(3.333333333333333E-1_DP*b*y1**2+x3*(1.E+0_DP*a*x3-2.E+0_DP*a*x2)+1.E+0_DP*a&
                &*x2**2-1.E+0_DP)
            An0(3,1) = y2*((-3.333333333333333E-1_DP*b*y2**2)+x4*(2.E&
                &+0_DP*a*x1-1.E+0_DP*a*x4)-1.E+0_DP*a*x1**2&
                &+1)+y1*(3.333333333333333E-1_DP*b*y1**2+x4*(1.E+0_DP*a*x4-2.E+0_DP*a*x1)+1.E+0_DP*a&
                &*x1**2-1.E+0_DP)
            An0(4,1) = y2*((-3.333333333333333E-1_DP*b*y2**2)+x4*(2.E&
                &+0_DP*a*x2-1.E+0_DP*a*x4)-1.E+0_DP*a*x2**2&
                &+1)+y1*(3.333333333333333E-1_DP*b*y1**2+x4*(1.E+0_DP*a*x4-2.E+0_DP*a*x2)+1.E+0_DP*a&
                &*x2**2-1.E+0_DP)
        ENDSUBROUTINE

        SUBROUTINE INIT_A1()
            An1(1,0) = x4*(5.E-1_DP*x4-1.E+0_DP*x1)+x3&
                &*(1.E+0_DP*x1-5.E-1_DP*x3)
            An1(2,0) = x4*(5.E-1_DP*x4-1.E+0_DP*x1)+x3&
                &*(1.E+0_DP*x1-5.E-1_DP*x3)
            An1(3,0) = x4*(5.E-1_DP*x4-1.E+0_DP*x2)+x3&
                &*(1.E+0_DP*x2-5.E-1_DP*x3)
            An1(4,0) = x4*(5.E-1_DP*x4-1.E+0_DP*x2)+x3&
                &*(1.E+0_DP*x2-5.E-1_DP*x3)
        ENDSUBROUTINE

        SUBROUTINE INIT_B0()
            !Bn0 0 
            Bn0(1,0) = (1.E+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP&
                &*x1-1.E+0_DP*x2)*x3
            Bn0(2,0) = (1.E+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP&
                &*x1-1.E+0_DP*x2)*x3
            !Bn0 1 
            Bn0(1,1) = ((1.E+0_DP*b*x1-1.E+0_DP*b*x2)*x4+(1.E+0_DP&
                &*b*x2-1.E+0_DP*b*x1)*x3)*y1**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a&
                &*x1**2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)*x3-5.E-1_DP*a*x2&
                &**2+5.E-1_DP*a*x1**2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E&
                &+0_DP)+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
            Bn0(2,1) = ((1.E+0_DP*b*x1-1.E+0_DP*b*x2)*x4+(1.E+0_DP&
                &*b*x2-1.E+0_DP*b*x1)*x3)*y2**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a&
                &*x1**2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)*x3-5.E-1_DP*a*x2&
                &**2+5.E-1_DP*a*x1**2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E&
                &+0_DP)+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1**2))
        ENDSUBROUTINE

        SUBROUTINE INIT_C1()
            Cn1(1,0) = (x4*(5.E-1_DP*x4-1.E+0_DP*x1)+x3&
                &*(1.E+0_DP*x1-5.E-1_DP*x3))*y2+(x4*(1.E+0_DP*x1-5.E-1_DP*x4)+x3&
                &*(5.E-1_DP*x3-1.E+0_DP*x1))*y1
            Cn1(2,0) = (x4*(5.E-1_DP*x4-1.E+0_DP*x2)+x3&
                &*(1.E+0_DP*x2-5.E-1_DP*x3))*y2+(x4*(1.E+0_DP*x2-5.E-1_DP*x4)+x3&
                &*(5.E-1_DP*x3-1.E+0_DP*x2))*y1
        ENDSUBROUTINE

        SUBROUTINE INIT_D0()
            RES(0) = ((1.E+0_DP*x2-1.E+0_DP*x1)*x4+(1.E+0_DP&
                &*x1-1.E+0_DP*x2)*x3)*y2+((1.E+0_DP*x1-1.E+0_DP*x2)*x4+(1.E&
                &+0_DP*x2-1.E+0_DP*x1)*x3)*y1
            RES(1) = y2*(((3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b*x2)*x4&
                &+(3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b*x1)*x3)*y2**2+x4*(x4&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x4+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1&
                &**2)+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2*&
                &*2)+x1*(3.333333333333333E-1_DP*a*x1**2-1.E+0_DP))&
                &+x3*(x3*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP*a*x1)*x3-5.E-1_DP*a*x2&
                &**2+5.E-1_DP*a*x1**2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E&
                &+0_DP)+x1*(1.E+0_DP-3.333333333333333E-1_DP*a*x1*&
                &*2)))+y1*(((3.333333333333333E-1_DP*b*x2-3.333333333333333E-1_DP*b&
                &*x1)*x4+(3.333333333333333E-1_DP*b*x1-3.333333333333333E-1_DP*b*x2)*x3)*y1**2&
                &+x4*(x4*((3.333333333333333E-1_DP*a*x2-3.333333333333333E-1_DP&
                &*a*x1)*x4-5.E-1_DP*a*x2**2+5.E-1_DP*a*x1*&
                &*2)+x2*(3.333333333333333E-1_DP*a*x2**2-1.E+0_DP)+x1*(1.E+0_DP-3.333333333333333E-1_DP*a&
                &*x1**2))+x3*(x3&
                &*((3.333333333333333E-1_DP*a*x1-3.333333333333333E-1_DP*a*x2)*x3+5.E-1_DP*a*x2**2-5.E-1_DP*a*x1**2)&
                &+x2*(1.E+0_DP-3.333333333333333E-1_DP*a*x2**2)+x1&
                &*(3.333333333333333E-1_DP*a*x1**2-1.E+0_DP)))
        ENDSUBROUTINE

        FUNCTION GET_A0(I,K) RESULT(A0)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::A0
            INTEGER::I1,I2,I3
            REAL(DP)::p(2)
            SELECT CASE( I ) 
            CASE( 1 ) 
                I1 = 1 ; I2 = 5 ; I3 = 1 
            CASE( 2 ) 
                I1 = 2 ; I2 = 6 ; I3 = 1 
            CASE( 3 ) 
                I1 = 3 ; I2 = 7 ; I3 = 1 
            CASE( 4 ) 
                I1 = 4 ; I2 = 8 ; I3 = 1 
            ENDSELECT 


            A0=R_TWO*(R_TWO*K-R_ONE)/(R_TWO*K+R_ONE)&
                &*An0(I,K-1)*(R_ONE-AB(I3)*YY(I)**2)&
                &-(R_TWO*K-R_THREE)/(R_TWO*K+R_ONE)*An0(I,K-2)&
                &+y2/(R_TWO*K+R_ONE)*(LEG_POLS(I2,K)-LEG_POLS(I2,K-2))&
                &-y1/(R_TWO*K+R_ONE)*(LEG_POLS(I1,K)-LEG_POLS(I1,K-2))
        ENDFUNCTION

        PURE    FUNCTION GET_A1(I,K) RESULT(A1)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::A1
            INTEGER::I1,I2,I3
            REAL(DP)::p(2)
            SELECT CASE( I ) 
            CASE( 1 ) 
                I1 = 1 ; I2 = 3 ; I3 = 1 
            CASE( 2 ) 
                I1 = 5 ; I2 = 7 ; I3 = 1 
            CASE( 3 ) 
                I1 = 2 ; I2 = 4 ; I3 = 1 
            CASE( 4 ) 
                I1 = 6 ; I2 = 8 ; I3 = 1 
            ENDSELECT 
            p(1)=LEG_POLS(I1,K+1)-LEG_POLS(I1,K-1)
            p(2)=LEG_POLS(I2,K+1)-LEG_POLS(I2,K-1)
            A1=-R_HALF/AB(I3)/(R_TWO*K+R_ONE)*(p(2)-p(1))
        ENDFUNCTION

        PURE    FUNCTION GET_B0(I,K) RESULT(B0)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::B0
            INTEGER::I1,I2,I3
            REAL(DP)::p,q,tt(2)
            tt(1)=y1
            tt(2)=y2
            SELECT CASE( I ) 
            CASE( 1 ) 
                I1 = 3 ; I2 = 1 ; I3 = 2  
            CASE( 2 ) 
                I1 = 4 ; I2 = 2 ; I3 = 2  
            ENDSELECT 

            p=An1(I2,K)-An1(I1,K)
            q=An1(I2,K-2)-An1(I1,K-2)

            B0=((R_TWO*(R_TWO*K-R_ONE)/(R_TWO*K+R_ONE)*Bn0(I,K-1)*(R_ONE-AB(I3)*tt(I)**2)&
                &-(R_TWO*K-R_THREE)/(R_TWO*K+R_ONE)*Bn0(I,K-2)&
                &+R_ONE/(R_TWO*K+R_ONE)*(p-q)))

        ENDFUNCTION

        FUNCTION GET_C1(I,K) RESULT(C1)
            INTEGER,INTENT(IN)::I,K
            REAL(DP)::C1
            INTEGER::I1,I2,I3,I4
            REAL(DP)::p,q
            SELECT CASE( I ) 
            CASE( 1 ) 
                I1 = 1 ; I2 = 3 
            CASE( 2 ) 
                I1 = 2 ; I2 = 4 
            ENDSELECT 

            p=An0(I2,K+1)-An0(I1,K+1)
            q=An0(I2,K-1)-An0(I1,K-1)
            C1=-R_HALF/AB(1)*(p-q)/(R_TWO*K+R_ONE)

        ENDFUNCTION

        FUNCTION GET_D0(K) RESULT(D0)
            INTEGER,INTENT(IN)::K
            REAL(DP)::D0
            REAL(DP)::ax1,ax2,ay1,ay2

            ax2=(Cn1(2,K)-Cn1(1,K))*R_HALF
            ax1=(Cn1(2,K-2)-Cn1(1,K-2))*R_HALF

            ay2=(y2*Bn0(2,K)-y1*Bn0(1,K))*R_HALF
            ay1=(y2*Bn0(2,K-2)-y1*Bn0(1,K-2))*R_HALF

            D0=((R_TWO*K-R_ONE)*RES(K-1)&
                &-(K-R_TWO)*RES(K-2)&
                &-ax2+ax1-ay1+ay2)/(K+R_ONE)
        ENDFUNCTION

    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_NEXT_LEG_POL(N,z,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z,P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*z*P1-(R_ONE-t)*P2
    ENDFUNCTION
END MODULE  DOUBLE_LATERAL_INTEGRATION_MODULE

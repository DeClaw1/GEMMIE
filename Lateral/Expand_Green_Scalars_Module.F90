MODULE  EXPAND_GREEN_SCALARS_MODULE  
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    INTERFACE MOMENTS_TO_COEFFS
        MODULE PROCEDURE MOMENTS_TO_COEFFS_REAL
        MODULE PROCEDURE MOMENTS_TO_COEFFS_COMPLEX
        MODULE PROCEDURE MOMENTS_TO_COEFFS_REAL2
        MODULE PROCEDURE MOMENTS_TO_COEFFS_COMPLEX2
    ENDINTERFACE

    INTERFACE MOMENTS_TO_LEG_COEFFS
        MODULE PROCEDURE MOMENTS_TO_COEFFS_REAL4
        MODULE PROCEDURE MOMENTS_TO_COEFFS_COMPLEX4
    ENDINTERFACE

    INTERFACE COMPUTE_LEGENDRE_BASED_POLYNOMIAL
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL1
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL2
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL1
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL2
        MODULE PROCEDURE SUM_LEGENDRE_SERIES
    ENDINTERFACE

    INTERFACE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_DER2
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE2
        MODULE PROCEDURE SUM_LEGENDRE_SERIES_DERIVATIVE
    ENDINTERFACE
    INTERFACE 
        PURE FUNCTION ASSYMP_MOMENTS(t1,t2) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::t1,t2
            REAL(DP)::RES(0:5)
        ENDFUNCTION
        PURE FUNCTION ASSYMP_MOMENTS10(t1,t2) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::t1,t2
            REAL(DP)::RES(0:10)
        ENDFUNCTION
    ENDINTERFACE
CONTAINS
    FUNCTION PROCESS_LEG_POLS_TYPE1(z1,z2,N,Ns) RESULT(C) !\eqref{def_C, calc_C}  (14), (15)
        INTEGER,INTENT(IN)::N,Ns
        REAL(DP),INTENT(IN)::z1,z2  
        REAL(DP)::C(1:N,0:Ns)
        REAL(DP)::D(0:N,0:Ns)
        REAL(DP)::PD2(2,0:N+1)

        REAL(DP)::l,s,z(2),t1,t2,s2,l2,q,t3
        INTEGER::Jn,Js,K
        C=R_ZERO
        D=R_ZERO
        z=[z1,z2]
        l=z2-z1
        l2=l/R_TWO
        s=z2+z1
        s2=s/R_TWO
        K=N+1
        PD2(1,0)=R_TWO/l
        PD2(2,0)=R_ZERO
        PD2(1,1)=s/l
        PD2(2,1)=R_ONE
        DO Jn=2,K
            PD2(:,Jn)=GET_NEXT_DELTA_POL(Jn,s2,l2,PD2(:,Jn-1),PD2(:,Jn-2))
        ENDDO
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

    SUBROUTINE CALCULATE_MOMENT_COEFFS_MANY(t1,t2,N,RES)
        REAL(DP),INTENT(IN)::t1,t2
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(INOUT)::RES(1:,0:)
        REAL(DP)::LEG_POL(2,0:N+2)
        REAL(DP)::A0(2,0:N+1),A1(2,0:N+1)
        REAL(DP)::y(2),tmp(2),t(2)
        INTEGER::I,J
        t(1)=t1
        t(2)=t2
        y=R_ONE-R_TWO*t**2
        LEG_POL(:,0)=R_ONE
        LEG_POL(:,1)=y
        RES=R_ZERO
        A0(1,0)=t1
        A0(2,0)=t2
        A0(1,1)=-R_TWO*t1**3/R_THREE+t1
        A0(2,1)=-R_TWO*t2**3/R_THREE+t2

        A1(1,0)=t1**2*R_HALF
        A1(2,0)=t2**2*R_HALF

        DO I=2,N+2
            LEG_POL(:,I)=GET_NEXT_LEG_POL(I,y,LEG_POL(:,I-1),LEG_POL(:,I-2))
        ENDDO
        DO I=2,N+1
            A0(:,I)=GET_NEXT_A0(I,t,A0(:,I-1),A0(:,I-2),LEG_POL(:,I),LEG_POL(:,I-2))
        ENDDO
        DO I=1,N+1
            A1(:,I)=-(LEG_POL(:,I+1)-LEG_POL(:,I-1))/(R_TWO*I+R_ONE)/4.0_DP
        ENDDO

        RES(:,0)=A0(2,1:N)-A0(1,1:N)
        RES(:,1)=A1(2,1:N)-A1(1,1:N)


        DO I=1,N
            tmp=GET_NEXT_Am(I,A0(:,I+1),A0(:,I),A0(:,I-1))
            RES(I,2)=tmp(2)-tmp(1)
        ENDDO   
        IF (SIZE(RES,2)>3) THEN
            DO I=1,N
                tmp=GET_NEXT_Am(I,A1(:,I+1),A1(:,I),A1(:,I-1))
                RES(I,3)=tmp(2)-tmp(1)
            ENDDO   
        ENDIF

    CONTAINS
        ELEMENTAL FUNCTION GET_NEXT_A0(I,t,A1,A2,Lp0,Lp2) RESULT(RES)
            INTEGER,INTENT(IN)::I
            REAL(DP),INTENT(IN)::t,A1,A2,Lp0,Lp2
            REAL(DP)::RES
            RES=R_TWO*(R_TWO*I-R_ONE)/(R_TWO*I+R_ONE)*A1&
                &-(R_TWO*I-R_THREE)/(R_TWO*I+R_ONE)*A2&
                &+t/(R_TWO*I+R_ONE)*(Lp0-Lp2)
        ENDFUNCTION
        ELEMENTAL FUNCTION GET_NEXT_Am(I,A1,A2,A3) RESULT(RES)
            INTEGER,INTENT(IN)::I
            REAL(DP),INTENT(IN)::A1,A2,A3
            REAL(DP)::RES
            RES=-((I+R_ONE)*A1+((-R_TWO*I)-R_ONE)*A2&
                &+A3*I)/(4.0_DP*I+R_TWO)
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_MOMENT_COEFFS_MANY2(t1,t2,N,M,RES)
        REAL(DP),INTENT(IN)::t1,t2
        INTEGER,INTENT(IN)::N,M
        REAL(DP),INTENT(INOUT)::RES(1:N,0:M)
        REAL(DP)::DLEG_POL(2,0:N+M)
        REAL(DP)::A(0:N+M,0:M)
        REAL(DP)::y(2),t(2),l,s,ly2,sy2,q1,q2
        INTEGER::I,J
        A=R_ZERO
        q1=t1/t2
        q2=R_ONE-q1
        t(1)=t1
        t(2)=t2
        y=R_ONE-R_TWO*t**2
        l=t2-t1
        s=t2+t1
        ly2=-l*s
        sy2=R_ONE-(t1**2+t2**2)
        DO I=0,M
            A(0,I)=(R_ONE-q1**(I+1))*q2**(-I-1)/(I+R_ONE)
        ENDDO
        A(1,0)=-(s**2/R_TWO+l**2/6e0_DP-R_ONE)

        DLEG_POL(1,0)=R_TWO/l
        DLEG_POL(2,0)=R_ZERO
        DLEG_POL(1,1)=sy2/l*R_TWO
        DLEG_POL(2,1)=-R_TWO*s
        DO I=2,N+M
            DLEG_POL(:,I)=GET_NEXT_DELTA_POL(I,sy2,ly2,DLEG_POL(:,I-1),DLEG_POL(:,I-2))
        ENDDO

        DO I=2,N+M
            A(I,0)=GET_NEXT_A0(I,s,l,A(I-1,0),A(I-2,0),DLEG_POL(:,I),DLEG_POL(:,I-2))
        ENDDO
        DO I=1,N+M-1
            A(I,1)=-(DLEG_POL(2,I+1)-DLEG_POL(2,I-1))/(R_TWO*I+R_ONE)/4.0_DP/l
        ENDDO


        DO J=2,M
            DO I=1,N+M-J
                A(I,J)=GET_NEXT_Am(I,A(I+1,J-2),A(I,J-2),A(I-1,J-2))/l/l
            ENDDO
        ENDDO   
        RES=A(1:N,:)

    CONTAINS
        PURE FUNCTION GET_NEXT_A0(I,s,l,A1,A2,DLp0,DLp2) RESULT(RES)
            INTEGER,INTENT(IN)::I
            REAL(DP),INTENT(IN)::s,l,A1,A2,DLp0(2),DLp2(2)
            REAL(DP)::RES
            RES=R_TWO*(R_TWO*I-R_ONE)/(R_TWO*I+R_ONE)*A1&
                &-(R_TWO*I-R_THREE)/(R_TWO*I+R_ONE)*A2&
                &+(l*(DLp0(1)-DLp2(1))*R_HALF&
                &+s*(DLp0(2)-DLp2(2))*R_HALF)&
                &/(R_TWO*I+R_ONE)
        ENDFUNCTION
        ELEMENTAL FUNCTION GET_NEXT_Am(I,A1,A2,A3) RESULT(RES)
            INTEGER,INTENT(IN)::I
            REAL(DP),INTENT(IN)::A1,A2,A3
            REAL(DP)::RES
            RES=-((I+R_ONE)*A1+((-R_TWO*I)-R_ONE)*A2&
                &+A3*I)/(4.0_DP*I+R_TWO)
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FUNC2DERIV_MOMENTS(t1,t2,An)
        REAL(DP),INTENT(IN)::t1,t2
        REAL(DP),INTENT(INOUT)::An(1:,0:)
        REAL(DP)::A(0:SIZE(An,1))
        REAL(DP)::y(2),t(2),l,s,ly2,sy2,q1,q2
        INTEGER::I,J
        q1=t1/t2
        q2=R_ONE-q1
        DO I=0,SIZE(An,2)-1
            A(0)=R_ZERO
            A(1)=(R_ONE-q1**(I+1))*q2**(-I-1)/(I+R_ONE)
            DO J=2,SIZE(An,1)
                A(J)=(R_TWO*J-R_ONE)*An(J-1,I)+A(J-2)
            ENDDO
            An(:,I)=A(1:)
        ENDDO
    ENDSUBROUTINE

    PURE FUNCTION GP_ASSYMP_MOMENTS(t1,t2) RESULT(RES)
        REAL(DP),INTENT(IN)::t1,t2
        REAL(DP)::RES(0:5)
        REAL(DP)::t,q,log_t,log_q
        q=t1/t2
        t=t2
        IF (q>ACCURACY) THEN
            log_q=LOG(q)
        ELSE
            log_q=R_ZERO
        ENDIF
        log_t=LOG(t)

        RES(0) = 1.E+0_DP*(2.E+0_DP*log_q*q-1.E+0_DP*q+1.E&
            &+0_DP)*t+1.E+0_DP*log_t*(2.E+0_DP*q-2.E+0_DP)*t
        RES(1) = 1.E+0_DP*log_t*q**2*t**2+1.E+0_DP*log_q*q**2*t&
            &**2-1.E+0_DP*log_t*t**2
        RES(2) = 1.1111111111111112E-1_DP*(1.E+0_DP*(6.E+0_DP&
            &*log_q*q**3+q**3)*t**3+6.E+0_DP*log_t*q**3&
            &*t**3)-1.1111111111111112E-1_DP*(6.E+0_DP*log_t*t**3+t**3)
        RES(3) = 1.25E-1_DP*(1.E+0_DP*(4.E+0_DP*log_q*q**4+q**4)*t&
            &**4+4.E+0_DP*log_t*q**4*t**4)-1.25E-1_DP*(4.E+0_DP*log_t*t**4+t**4&
            &)
        RES(4) = 4.E-2_DP*(1.E+0_DP*(1.E+1_DP*log_q*q**5+3.E+0_DP&
            &*q**5)*t**5+1.E+1_DP*log_t*q**5*t**5)-4.E-2_DP*(1.E+1_DP*log_t&
            &*t**5+3.E+0_DP*t**5)
        RES(5) = 1.1111111111111112E-1_DP*(1.E+0_DP*(3.E+0_DP&
            &*log_q*q**6+q**6)*t**6+3.E+0_DP*log_t*q**6&
            &*t**6)-1.1111111111111112E-1_DP*(3.E+0_DP*log_t*t**6+t**6)
    ENDFUNCTION

    PURE FUNCTION GP_ASSYMP_MOMENTS2(t1,t2) RESULT(RES)
        REAL(DP),INTENT(IN)::t1,t2
        REAL(DP)::RES(0:5)
        REAL(DP)::t,q,log_t,log_q
        q=t1/t2
        t=t2
        log_t=LOG(t)
        IF (q>TINY(q)) THEN
            log_q=LOG(q)
        ELSE
            log_q=R_ZERO
        ENDIF

        RES(0) = -(1.E+0_DP*(2.E+0_DP*log_t*q+2.E+0_DP&
            &*log_q*q-1.E+0_DP*q-2.E+0_DP*log_t+1.E+0_DP))/(q-1.E+0_DP)
        RES(1) = (1.E+0_DP*(1.E+0_DP*log_t*q**2+1.E+0_DP*log_q&
            &*q**2-1.E+0_DP*log_t))/(q-1.E+0_DP)**2
        RES(2) = -(1.1111111111111112E-1_DP*(6.E+0_DP*log_t*q*&
            &*3+6.E+0_DP*log_q*q**3+q**3-6.E+0_DP*log_t-1.E+0_DP))/(q-1.E+0_DP)**3
        RES(3) = (1.25E-1_DP*(4.E+0_DP*log_t*q**4+4.E+0_DP*log_q*q&
            &**4+q**4-4.E+0_DP*log_t-1.E+0_DP))/(q-1.E+0_DP)**4
        RES(4) = -(4.E-2_DP*(1.E+1_DP*log_t*q**5+1.E+1_DP*log_q*q&
            &**5+3.E+0_DP*q**5-1.E+1_DP*log_t-3.E+0_DP))/(q-1.E+0_DP)**5
        RES(5) = (1.1111111111111112E-1_DP*(3.E+0_DP*log_t*q*&
            &*6+3.E+0_DP*log_q*q**6+q**6-3.E+0_DP*log_t-1.E+0_DP))/(q-1.E+0_DP)**6

    ENDFUNCTION

    PURE FUNCTION GP_ASSYMP_EXPANSION_COS(x1,x2) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2
        REAL(DP)::RES(0:10)
        REAL(DP)::log_x,log_g,g1,g
        IF (x1>0) THEN

            g=x2/x1 
            g1=g**2-R_ONE
            log_g=LOG(g)
            log_x=LOG(x1)

            RES(0) = ((1.E+0_DP*2.E+0_DP-1.E+0_DP*2.E+0_DP*g&
                &**2)*log_x-1.E+0_DP*2.E+0_DP*g**2*log_g)/g1
            RES(1) = ((-3.E+0_DP*4.E+0_DP*g**2*log_g)+1.E+0_DP&
                &*3.E+0_DP*g**4-1.E+0_DP*3.E+0_DP)/(2.E+0_DP*g1**2)
            RES(2) = (g**2*((-5.E+0_DP*1.2E+1_DP*g**2)-5.E&
                &+0_DP*1.2E+1_DP)*log_g+g**2*(g**2*(1.E+0_DP*5.E+0_DP*g**2+5.E&
                &+0_DP*9.E+0_DP)-5.E+0_DP*9.E+0_DP)-1.E+0_DP*5.E+0_DP)/(6.E+0_DP*g1**3)
            RES(3) = (g**2*(g**2*((-7.E+0_DP*2.4E+1_DP*g*&
                &*2)-7.E+0_DP*7.2E+1_DP)-7.E+0_DP*2.4E+1_DP)*log_g+g**2*(g**4*(1.E&
                &+0_DP*7.E+0_DP*g**2+7.E+0_DP*2.7999999999999997E&
                &+1_DP)-7.E+0_DP*2.7999999999999997E+1_DP)-1.E+0_DP*7.E+0_DP)/(1.2E+1_DP*g1**4)
            RES(4) = (g**2*(g**2*(g**2*((-3.E+0_DP*1.2E+2_DP*g&
                &**2)-3.E+0_DP*7.2E+2_DP)-3.E+0_DP*7.2E+2_DP)-3.E+0_DP*1.2E&
                &+2_DP)*log_g+g**2*(g**2*(g**2*(g**2*(3.E+0_DP**2*g**2+3.E+0_DP&
                &*1.75E+2_DP)+3.E+0_DP*3.E+2_DP)-3.E+0_DP*3.E+2_DP)-3.E&
                &+0_DP*1.75E+2_DP)-3.E+0_DP**2)/(2.E+1_DP*g1**5)
            RES(5) = (g**2*(g**2*(g**2*(g**2&
                &*((-1.1000000000000001E+1_DP*6.E+1_DP*g**2)-1.1000000000000001E&
                &+1_DP*6.E+2_DP)-1.1000000000000001E+1_DP*1.2E+3_DP)-1.1000000000000001E&
                &+1_DP*6.E+2_DP)-1.1000000000000001E+1_DP*6.E+1_DP)*log_g+g**2*(g**2*(g**4*(g&
                &**2*(1.E+0_DP*1.1000000000000001E+1_DP*g**2&
                &+1.1000000000000001E+1_DP*1.01E+2_DP)+1.1000000000000001E&
                &+1_DP*4.25E+2_DP)-1.1000000000000001E+1_DP*4.25E+2_DP)-1.1000000000000001E&
                &+1_DP*1.01E+2_DP)-1.E+0_DP*1.1000000000000001E+1_DP)/(3.E+1_DP*g1**6)
            RES(6) = (g**2*(g**2*(g**2*(g**2*(g**2*((-1.3E+1_DP&
                &*4.2E+2_DP*g**2)-1.3E+1_DP*6.3E+3_DP)-1.3E+1_DP*2.1E&
                &+4_DP)-1.3E+1_DP*2.1E+4_DP)-1.3E+1_DP*6.3E+3_DP)-1.3E+1_DP*4.2E+2_DP)*log_g&
                &+g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(5.E+0_DP*1.3E+1_DP*g*&
                &*2+1.3E+1_DP*7.84E+2_DP)+1.3E+1_DP*5.88E+3_DP)+1.3E&
                &+1_DP*6.125E+3_DP)-1.3E+1_DP*6.125E+3_DP)-1.3E+1_DP*5.88E&
                &+3_DP)-1.3E+1_DP*7.84E+2_DP)-5.E+0_DP*1.3E+1_DP)/(2.1000000000000002E+2_DP*g1**7)
            RES(7) = (g**2*(g**2*(g**2*(g**2*(g**2*(g**2*((-3.E&
                &+0_DP*5.6E+2_DP*g**2)-3.E+0_DP*1.176E+4_DP)-3.E+0_DP&
                &*5.88E+4_DP)-3.E+0_DP*9.8E+4_DP)-3.E+0_DP*5.88E+4_DP)-3.E+0_DP&
                &*1.176E+4_DP)-3.E+0_DP*5.6E+2_DP)*log_g+g**2*(g**2*(g**2*(g**4*(g**2*(g*&
                &*2*(3.E+0_DP*5.E+0_DP*g**2+3.E+0_DP*1.1320000000000001E&
                &+3_DP)+3.E+0_DP*1.3132000000000002E+4_DP)+3.E+0_DP*3.038E&
                &+4_DP)-3.E+0_DP*3.038E+4_DP)-3.E+0_DP*1.3132000000000002E&
                &+4_DP)-3.E+0_DP*1.1320000000000001E+3_DP)-3.E+0_DP&
                &*5.E+0_DP)/(5.599999999999999E+1_DP*g1**8)
            RES(8) = (g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g&
                &**2*((-1.6999999999999998E+1_DP*5.04E+3_DP*g*&
                &*2)-1.6999999999999998E+1_DP*1.4112E+5_DP)-1.6999999999999998E&
                &+1_DP*9.8784E+5_DP)-1.6999999999999998E+1_DP*2.4696E+6_DP)-1.6999999999999998E&
                &+1_DP*2.4696E+6_DP)-1.6999999999999998E+1_DP&
                &*9.8784E+5_DP)-1.6999999999999998E+1_DP*1.4112E+5_DP)-1.6999999999999998E+1_DP*5.04E&
                &+3_DP)*log_g+g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g&
                &**2*(1.6999999999999998E+1_DP*3.5E+1_DP*g**2+1.6999999999999998E+1_DP&
                &*1.0863E+4_DP)+1.6999999999999998E+1_DP*1.79424E&
                &+5_DP)+1.6999999999999998E+1_DP*6.91488E+5_DP)+1.6999999999999998E&
                &+1_DP*5.5566E+5_DP)-1.6999999999999998E+1_DP*5.5566E&
                &+5_DP)-1.6999999999999998E+1_DP*6.91488E+5_DP)-1.6999999999999998E&
                &+1_DP*1.79424E+5_DP)-1.6999999999999998E+1_DP*1.0863E+4_DP)-1.6999999999999998E&
                &+1_DP*3.5E+1_DP)/(2.52E+3_DP*g1**9)
            RES(9) = (g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g*&
                &*2*((-1.9E+1_DP*2.52E+3_DP*g**2)-1.9E+1_DP*9.072E&
                &+4_DP)-1.9E+1_DP*8.4672E+5_DP)-1.9E+1_DP*2.96352E+6_DP)-1.9E&
                &+1_DP*4.44528E+6_DP)-1.9E+1_DP*2.96352E+6_DP)-1.9E+1_DP*8.4672E&
                &+5_DP)-1.9E+1_DP*9.072E+4_DP)-1.9E+1_DP*2.52E+3_DP)*log_g+g**2*(g**2*(g**2*(g&
                &**2*(g**4*(g**2*(g**2*(g**2*(1.3999999999999999E+1_DP*1.9E+1_DP&
                &*g**2+1.9E+1_DP*5.729E+3_DP)+1.9E+1_DP*1.27494E+5_DP)&
                &+1.9E+1_DP*7.237439999999999E+5_DP)+1.9E&
                &+1_DP*1.2101039999999999E+6_DP)-1.9E+1_DP*1.2101039999999999E&
                &+6_DP)-1.9E+1_DP*7.237439999999999E+5_DP)-1.9E+1_DP*1.27494E+5_DP)-1.9E&
                &+1_DP*5.729E+3_DP)-1.3999999999999999E+1_DP*1.9E+1_DP)/(1.26E+3_DP*g1**10)
            RES(10) = (g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g&
                &**2*((-2.772E+4_DP*g**2)-1.2474E&
                &+6_DP)-1.49688E+7_DP)-6.98544E+7_DP)-1.4669424E+8_DP)-1.4669424E&
                &+8_DP)-6.98544E+7_DP)-1.49688E+7_DP)-1.2474E+6_DP)-2.772E+4_DP)*log_g+g**2*(g**2*(g**2*(g&
                &**2*(g**2*(g**2*(g**2*(g**2*(g**2*(g**2*(1.26E+2_DP*g*&
                &*2+6.5945E+4_DP)+1.900305E+6_DP)+1.479951E+7_DP)+3.933468E&
                &+7_DP)+2.6893944E+7_DP)-2.6893944E&
                &+7_DP)-3.933468E+7_DP)-1.479951E+7_DP)-1.900305E+6_DP)-6.5945E+4_DP)-1.26E+2_DP)/(6.6E+2_DP*g1**11)
        ELSE 
            RES(0) = -2.E+0_DP*LOG(x2)
            RES(1) = 1.4999999999999997E+0_DP
            RES(2) = 8.333333333333334E-1_DP
            RES(3) = 5.833333333333333E-1_DP
            RES(4) = 4.4999999999999996E-1_DP
            RES(5) = 3.6666666666666664E-1_DP
            RES(6) = 3.0952380952380953E-1_DP
            RES(7) = 2.6785714285714285E-1_DP
            RES(8) = 2.361111111111111E-1_DP
            RES(9) = 2.111111111111111E-1_DP
            RES(10) = 1.9090909090909092E-1_DP
        ENDIF 
    ENDFUNCTION


    FUNCTION MOMENTS_TO_COEFFS_REAL(A,t) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:2)
        REAL(DP),INTENT(IN)::t
        REAL(DP)::RES(0:2)
        RES(0) = (3.0_DP*(3.0_DP*A(0)*t**2-12.0_DP*A(1)*t+10.0_DP*A(2)))/t**3
        RES(1) = -(12.0_DP*(3.0_DP*A(0)*t**2-16.0_DP*A(1)*t+15.0_DP*A(2)))/t**4
        RES(2) = (30.0_DP*(A(0)*t**2-6.0_DP*A(1)*t+6.0_DP*A(2)))/t**5
    ENDFUNCTION

    FUNCTION MOMENTS_TO_COEFFS_COMPLEX(A,t) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:2)
        REAL(DP),INTENT(IN)::t
        COMPLEX(DP)::RES(0:2)
        RES(0) = (3.0_DP*(3.0_DP*A(0)*t**2-12.0_DP*A(1)*t+10.0_DP*A(2)))/t**3
        RES(1) = -(12.0_DP*(3.0_DP*A(0)*t**2-16.0_DP*A(1)*t+15.0_DP*A(2)))/t**4
        RES(2) = (30.0_DP*(A(0)*t**2-6.0_DP*A(1)*t+6.0_DP*A(2)))/t**5
    ENDFUNCTION

    FUNCTION MOMENTS_TO_COEFFS_REAL2(A,z1,z2) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:2),z1,z2
        REAL(DP)::RES(0:2)
        REAL(DP)::l
        l=z2-z1
        RES(0) = (z2*(z2*(z2*(9.E+0_DP*A(0)*z2+3.6E+1_DP&
            &*A(0)*z1-3.6E+1_DP*A(1))+z1*(9.E+1_DP*A(0)*z1-1.44E+2_DP*A(1))+3.E+1_DP*A(2))&
            &+z1*(z1*(3.6E+1_DP*A(0)*z1-1.44E+2_DP*A(1))+1.2E+2_DP*A(2)))+z1**2&
            &*(z1*(9.E+0_DP*A(0)*z1-3.6E+1_DP*A(1))+3.E+1_DP*A(2)))/l**5
        RES(1) = (z2*(z2*((-3.6E+1_DP*A(0)*z2)-1.44E+2_DP*A(0)&
            &*z1+1.92E+2_DP*A(1))+z1*(3.36E+2_DP*A(1)-1.44E+2_DP*A(0)*z1)-1.8E+2_DP&
            &*A(2))+z1*(z1*(1.92E+2_DP*A(1)-3.6E+1_DP*A(0)*z1)-1.8E+2_DP*A(2)))/l**5
        RES(2) = (z2*(3.E+1_DP*A(0)*z2+1.2E+2_DP*A(0)*z1-1.8E+2_DP&
            &*A(1))+z1*(3.E+1_DP*A(0)*z1-1.8E+2_DP*A(1))+1.8E+2_DP*A(2))/l**5
    ENDFUNCTION

    FUNCTION MOMENTS_TO_COEFFS_COMPLEX2(A,z1,z2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:2)
        REAL(DP),INTENT(IN)::z1,z2
        COMPLEX(DP)::RES(0:2)
        REAL(DP)::l
        l=z2-z1
        RES(0) = (z2*(z2*(z2*(9.E+0_DP*A(0)*z2+3.6E+1_DP&
            &*A(0)*z1-3.6E+1_DP*A(1))+z1*(9.E+1_DP*A(0)*z1-1.44E+2_DP*A(1))+3.E+1_DP*A(2))&
            &+z1*(z1*(3.6E+1_DP*A(0)*z1-1.44E+2_DP*A(1))+1.2E+2_DP*A(2)))+z1**2&
            &*(z1*(9.E+0_DP*A(0)*z1-3.6E+1_DP*A(1))+3.E+1_DP*A(2)))/l**5
        RES(1) = (z2*(z2*((-3.6E+1_DP*A(0)*z2)-1.44E+2_DP*A(0)&
            &*z1+1.92E+2_DP*A(1))+z1*(3.36E+2_DP*A(1)-1.44E+2_DP*A(0)*z1)-1.8E+2_DP&
            &*A(2))+z1*(z1*(1.92E+2_DP*A(1)-3.6E+1_DP*A(0)*z1)-1.8E+2_DP*A(2)))/l**5
        RES(2) = (z2*(3.E+1_DP*A(0)*z2+1.2E+2_DP*A(0)*z1-1.8E+2_DP&
            &*A(1))+z1*(3.E+1_DP*A(0)*z1-1.8E+2_DP*A(1))+1.8E+2_DP*A(2))/l**5
    ENDFUNCTION


    FUNCTION MOMENTS_TO_COEFFS_COMPLEX3(A,z1,z2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::z1,z2
        COMPLEX(DP)::RES(0:SIZE(A)-1)
        REAL(DP)::l,q
        INTEGER::N
        q=z1/z2
        l=R_ONE-q
        N=SIZE(A)-1
        SELECT CASE(N)
        CASE(2)
            INCLUDE 'include/Lateral/m2c_2.F90'
        CASE(3)
            INCLUDE 'include/Lateral/m2c_3.F90'
        CASE(4)
            INCLUDE 'include/Lateral/m2c_4.F90'
        CASE(5)
            INCLUDE 'include/Lateral/m2c_5.F90'
        CASE DEFAULT
            PRINT*,"NOT IMPLEMENTED"
        ENDSELECT
    ENDFUNCTION

    FUNCTION MOMENTS_TO_COEFFS_REAL3(A,z1,z2) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::z1,z2
        REAL(DP)::RES(0:SIZE(A)-1)
        REAL(DP)::l,q
        INTEGER::N
        q=z1/z2
        l=R_ONE-q
        N=SIZE(A)-1
        SELECT CASE(N)
        CASE(2)
            INCLUDE 'include/Lateral/m2c_2.F90'
        CASE(3)
            INCLUDE 'include/Lateral/m2c_3.F90'
        CASE(4)
            INCLUDE 'include/Lateral/m2c_4.F90'
        CASE(5)
            INCLUDE 'include/Lateral/m2c_5.F90'
        CASE DEFAULT
            PRINT*,"NOT IMPLEMENTED"
        ENDSELECT
    ENDFUNCTION

    FUNCTION MOMENTS_TO_COEFFS_COMPLEX4(A,z1,z2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::z1,z2
        COMPLEX(DP)::RES(0:SIZE(A)-1)
        REAL(DP)::l,q
        INTEGER::N
        q=z1/z2
        l=R_ONE-q
        N=SIZE(A)-1
        SELECT CASE(N)
        CASE(1)
            INCLUDE 'include/Lateral/m2cl_1.F90'
        CASE(2)
            INCLUDE 'include/Lateral/m2cl_2.F90'
        CASE(3)
            INCLUDE 'include/Lateral/m2cl_3.F90'
        CASE(4)
            INCLUDE 'include/Lateral/m2cl_4.F90'
        CASE(5)
            INCLUDE 'include/Lateral/m2cl_5.F90'
        CASE DEFAULT
            PRINT*,"NOT IMPLEMENTED"
        ENDSELECT
    ENDFUNCTION
    FUNCTION MOMENTS_TO_COEFFS_REAL4(A,z1,z2) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::z1,z2
        REAL(DP)::RES(0:SIZE(A)-1)
        REAL(DP)::l,q
        INTEGER::N
        q=z1/z2
        l=R_ONE-q
        N=SIZE(A)-1
        SELECT CASE(N)
        CASE(1)
            INCLUDE 'include/Lateral/m2cl_1.F90'
        CASE(2)
            INCLUDE 'include/Lateral/m2cl_2.F90'
        CASE(3)
            INCLUDE 'include/Lateral/m2cl_3.F90'
        CASE(4)
            INCLUDE 'include/Lateral/m2cl_4.F90'
        CASE(5)
            INCLUDE 'include/Lateral/m2cl_5.F90'
        CASE DEFAULT
            PRINT*,"NOT IMPLEMENTED"
        ENDSELECT
    ENDFUNCTION

    PURE    FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL1(A,x,x1,x2) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x,x1,x2
        REAL(DP)::RES
        REAL(DP)::y
        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(A,y)
    ENDFUNCTION

    PURE    FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL2(A,x,x1,x2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x,x1,x2
        COMPLEX(DP)::RES
        REAL(DP)::y
        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(A,y)
    ENDFUNCTION

    PURE    FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_DER2(A,x,x1,x2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x,x1,x2
        COMPLEX(DP)::RES
        REAL(DP)::y
        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(A,y)
        RES=RES*R_TWO/(x2-x1)
    ENDFUNCTION

    PURE    FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL1(A,x) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        REAL(DP)::p0,p1,p2,S
        INTEGER::I
        p0=R_ONE
        p1=x
        S=A(0)
        DO I=1, SIZE(A)-1
            S=S+A(I)*p1
            p2=GET_NEXT_LEG_POL(I+1,x,p1,p0)
            p0=p1
            p1=p2
        ENDDO
        RES=S
    ENDFUNCTION

    PURE  FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL2(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        REAL(DP)::p0,p1,p2
        COMPLEX(DP)::S
        INTEGER::I
        p0=R_ONE
        p1=x
        S=A(0)
        DO I=1, SIZE(A)-1
            S=S+A(I)*p1
            p2=GET_NEXT_LEG_POL(I+1,x,p1,p0)
            p0=p1
            p1=p2
        ENDDO
        RES=S
    ENDFUNCTION

    PURE FUNCTION SUM_LEGENDRE_SERIES(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(1:)
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        REAL(DP)::p0(SIZE(x)),p1(SIZE(x)),p2(SIZE(x))
        COMPLEX(DP)::S(SIZE(x))
        INTEGER::I
        p0=R_ONE
        p1=x
        S=C_ZERO
        DO I=1, SIZE(A)
            S=S+A(I)*p1
            p2=GET_NEXT_LEG_POL(I+1,x,p1,p0)
            p0=p1
            p1=p2
        ENDDO
        RES=S

    ENDFUNCTION

    PURE  FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE2(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        REAL(DP)::p0,p1,p2,dp0,dp1,dp2
        COMPLEX(DP)::S
        INTEGER::I
        p0=R_ONE
        p1=x
        dp0=R_ZERO
        dp1=R_ONE
        S=C_ZERO
        DO I=1, SIZE(A)-1
            S=S+A(I)*dp1*I
            dp2=GET_NEXT_DER_POL(I+1,p1,dp0)
            p2=GET_NEXT_LEG_POL(I+1,x,p1,p0)
            p0=p1
            p1=p2
            dp0=dp1
            dp1=dp2
        ENDDO
        RES=S
    ENDFUNCTION

    FUNCTION SUM_LEGENDRE_SERIES_DERIVATIVE(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(1:)
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        REAL(DP),DIMENSION(SIZE(x))::p0,p1,p2,dp0,dp1,dp2
        COMPLEX(DP)::S(SIZE(x))
        INTEGER::I
        p0=R_ONE
        p1=x
        dp0=R_ZERO
        dp1=R_ONE
        S=C_ZERO
        DO I=1, SIZE(A)
            S=S+A(I)*dp1*I

            dp2=GET_NEXT_DER_POL(I+1,p1,dp0)
            p2=GET_NEXT_LEG_POL(I+1,x,p1,p0)
            p0=p1
            p1=p2
            dp0=dp1
            dp1=dp2
        ENDDO
        RES=S
    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_NEXT_LEG_POL(N,z,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z,P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*z*P1-(R_ONE-t)*P2
    ENDFUNCTION

    PURE     FUNCTION GET_NEXT_DELTA_POL(N,s,l,W1,W2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,PARAMETER::PolS=1
        INTEGER,PARAMETER::PolD=2
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::s,l
        REAL(DP),INTENT(IN)::W1(PolS:PolD),W2(PolS:PolD)
        REAL(DP)::RES(PolS:PolD)
        REAL(DP)::t,q(PolS:PolD)
        t=R_ONE/(N)
        q(PolS)=s*W1(PolS)+l*W1(PolD)
        q(PolD)=s*W1(PolD)+l*W1(PolS)
        RES=(R_TWO-t)*q-(R_ONE-t)*W2
    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_NEXT_DER_POL(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)
    ENDFUNCTION

ENDMODULE  EXPAND_GREEN_SCALARS_MODULE

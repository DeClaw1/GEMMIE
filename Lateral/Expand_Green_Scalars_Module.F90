MODULE  EXPAND_GREEN_SCALARS_MODULE  
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)

    INTERFACE GET_NEXT_DELTA_POL
        MODULE PROCEDURE GET_NEXT_DELTA_POL_DP
#ifndef QUAD
        MODULE PROCEDURE GET_NEXT_DELTA_POL_QP
#endif
    ENDINTERFACE



    INTERFACE MOMENTS_TO_LEG_COEFFS
        MODULE PROCEDURE MOMENTS_TO_COEFFS_REAL4
        MODULE PROCEDURE MOMENTS_TO_COEFFS_COMPLEX4
#ifndef QUAD
        MODULE PROCEDURE MOMENTS_TO_COEFFS_COMPLEX_QUAD_3
#endif
    ENDINTERFACE

    INTERFACE COMPUTE_LEGENDRE_BASED_POLYNOMIAL
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL1
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL2
        MODULE PROCEDURE COMPUTE_LEG_EXPANSION_VECTOR

        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL1
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL2
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_VECTOR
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
        PURE FUNCTION ASSYMP_COS_EXPAND(t1,t2,M) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::t1,t2
            INTEGER, INTENT(IN)::M
            REAL(DP)::RES(0:M)
        ENDFUNCTION
    ENDINTERFACE

    PUBLIC:: PROCESS_LEG_POLS_TYPE1
    PUBLIC:: CALCULATE_MOMENTS_COEFFS
    PUBLIC:: CALCULATE_MOMENTS_COEFFS_QP
    PUBLIC:: COMPUTE_LEGENDRE_BASED_POLYNOMIAL
    PUBLIC:: COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE
    PUBLIC:: MOMENTS_TO_LEG_COEFFS

    PUBLIC :: ASSYMP_COS_EXPAND
    PUBLIC :: EXPAND_LOG_COS

    PUBLIC::POL_LEG3_TO_POL_MONOM, HORNER_DERIVATIVE
    PUBLIC:: POL_HORNER2, POL_HORNER3 
    PUBLIC:: VECTOR_POL_HORNER2, VECTOR_POL_HORNER3
    PUBLIC:: COMPUTE_LEG_EXPANSION_VECTOR
    PUBLIC:: COMPUTE_LEG_EXPANSION_DER_VECTOR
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

    FUNCTION CALCULATE_MOMENTS_COEFFS(t1,t2,N,M) RESULT(RES)
        REAL(DP),INTENT(IN)::t1,t2
        INTEGER,INTENT(IN)::N,M
        REAL(DP)::RES(1:N,0:M)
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
    ENDFUNCTION

    FUNCTION CALCULATE_MOMENTS_COEFFS_QP(t1,t2,N,M) RESULT(RES)
        REAL(DP),INTENT(IN)::t1,t2
        INTEGER,INTENT(IN)::N,M
        REAL(DP)::RES(1:N,0:M)
        REAL(QP)::DLEG_POL(2,0:N+M)
        REAL(QP)::A(0:N+M,0:M)
        REAL(QP)::y(2),t(2),l,s,ly2,sy2,q1,q2
        INTEGER::I,J
        REAL(QP),PARAMETER::R_ZERO=0.0_QP
        REAL(QP),PARAMETER::R_ONE=1.0_QP
        REAL(QP),PARAMETER::R_TWO=2.0_QP
        A=0.0_QP
        q1=t1/t2
        q2=1.0_QP-q1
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
        A(1,0)=-(s**2/R_TWO+l**2/6e0_QP-R_ONE)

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
            A(I,1)=-(DLEG_POL(2,I+1)-DLEG_POL(2,I-1))/(R_TWO*I+R_ONE)/4.0_QP/l
        ENDDO


        DO J=2,M
            DO I=1,N+M-J
                A(I,J)=GET_NEXT_Am(I,A(I+1,J-2),A(I,J-2),A(I-1,J-2))/l/l
            ENDDO
        ENDDO   
        RES=REAL(A(1:N,:),KIND=DP)

    CONTAINS
        PURE FUNCTION GET_NEXT_A0(I,s,l,A1,A2,DLp0,DLp2) RESULT(RES)
            INTEGER,INTENT(IN)::I
            REAL(QP),INTENT(IN)::s,l,A1,A2,DLp0(2),DLp2(2)
            REAL(QP)::RES
            REAL(QP),PARAMETER::R_ONE=1.0_QP
            REAL(QP),PARAMETER::R_TWO=2.0_QP
            REAL(QP),PARAMETER::R_THREE=3.0_QP
            REAL(QP),PARAMETER::R_HALF=0.5_QP
            RES=R_TWO*(R_TWO*I-R_ONE)/(R_TWO*I+R_ONE)*A1&
                &-(R_TWO*I-R_THREE)/(R_TWO*I+R_ONE)*A2&
                &+(l*(DLp0(1)-DLp2(1))*R_HALF&
                &+s*(DLp0(2)-DLp2(2))*R_HALF)&
                &/(R_TWO*I+R_ONE)
        ENDFUNCTION
        ELEMENTAL FUNCTION GET_NEXT_Am(I,A1,A2,A3) RESULT(RES)
            INTEGER,INTENT(IN)::I
            REAL(QP),INTENT(IN)::A1,A2,A3
            REAL(QP)::RES
            REAL(QP),PARAMETER::R_ONE=1.0_QP
            REAL(QP),PARAMETER::R_TWO=2.0_QP
            RES=-((I+R_ONE)*A1+((-R_TWO*I)-R_ONE)*A2&
                &+A3*I)/(4.0_QP*I+R_TWO)
        ENDFUNCTION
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

    FUNCTION MOMENTS_TO_COEFFS_COMPLEX_QUAD_3(A,u1,u2) RESULT(RES)
        COMPLEX(QP),INTENT(IN)::A(0:3)
        REAL(DP),INTENT(IN)::u1,u2
        COMPLEX(DP)::RES(0:3)
        COMPLEX(QP)::RES1(0:3)
        REAL(QP)::l,q,z1,z2
        z1=u1
        z2=u2
        q=z1/z2
        l=1.0_QP-q
        RES1(0) = A(0)
        RES1(1) = (((-A(1)*6.0e0_QP)-A(0)*3.0e0_QP)&
            &*q+A(1)*6.0e0_QP-A(0)*3.0e0_QP)/l
        RES1(2) = (q*((A(2)*3.0e1_QP+A(1)*3.0e1_QP&
            &+A(0)*5.0e0_QP)*q-A(2)*6.0e1_QP+A(0)*2.0e1_QP)+A(2)*3.0e1_QP-A(1)&
            &*3.0e1_QP+A(0)*5.0e0_QP)/l**2
        RES1(3) = (q*(q*(((-A(2)&
            &*2.1e2_QP)-A(3)*1.4e2_QP-A(1)*8.4e1_QP-A(0)*7.0e0_QP)*q+A(3)*4.2e2_QP&
            &+A(2)*2.1e2_QP-A(1)*1.68e2_QP-A(0)*6.3e1_QP)-A(3)*4.2e2_QP+A(2)&
            &*2.1e2_QP+A(1)*1.68e2_QP-A(0)*6.3e1_QP)-A(2)*2.1e2_QP+A(3)*1.4e2_QP&
            &+A(1)*8.4e1_QP-A(0)*7.0e0_QP)/l**3

        RES=CMPLX(RES1,KIND=DP)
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


    PURE FUNCTION EXPAND_LOG_COS(x1,x2,M) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2
        INTEGER,INTENT(IN)::M
        REAL(DP)::RES(0:M)
        REAL(DP)::y1,y2,log_g,log_x,g1

        y1=R_ONE-x1
        y2=R_ONE-x2
        log_g=LOG(y2/y1)
        g1=R_ONE-y2/y1
        log_x=LOG(y1)
        RES(0) = ((-1.E+0_DP*g1*log_x)+(1.0_DP-1.E+0_DP&
            &*g1)*log_g+6.931471805599452E-1_DP*g1)/g1
        IF (M== 0) RETURN 
        RES(1) = ((2.E+0_DP*3.E+0_DP-2.E+0_DP*3.E+0_DP*g1)&
            &*log_g+g1*(2.E+0_DP*3.E+0_DP-3.E+0_DP*g1))/(2.E+0_DP*g1**2)
        IF (M== 1) RETURN 
        RES(2) = ((g1*(5.E+0_DP*6.E+0_DP*g1-5.E+0_DP*1.8E&
            &+1_DP)+5.E+0_DP*1.2E+1_DP)*log_g+g1*(g1*(5.E+0_DP*g1-5.E&
            &+0_DP*1.2E+1_DP)+5.E+0_DP*1.2E+1_DP))/(6.E+0_DP*g1**3)
        IF (M== 2) RETURN 
        RES(3) = ((g1*(g1*(7.E+0_DP*7.2E+1_DP-7.E+0_DP&
            &*1.2E+1_DP*g1)-7.E+0_DP*1.2E+2_DP)+7.E+0_DP*6.E+1_DP)*log_g+g1*(g1&
            &*(g1*(7.E+0_DP*3.2E+1_DP-7.E+0_DP*g1)-7.E+0_DP*9.E+1_DP)&
            &+7.E+0_DP*6.E+1_DP))/(1.2E+1_DP*g1**4)
        IF (M== 3) RETURN 
        RES(4) = ((g1*(g1*(g1*(3.E+0_DP*6.E+1_DP*g1-3.E&
            &+0_DP*6.E+2_DP)+3.E+0_DP*1.8E+3_DP)-3.E+0_DP*2.1E+3_DP)+3.E&
            &+0_DP*8.4E+2_DP)*log_g+g1*(g1*(g1*(g1*(3.E+0_DP**2*g1-3.E+0_DP&
            &*1.9E+2_DP)+3.E+0_DP*1.0300000000000001E+3_DP)-3.E&
            &+0_DP*1.6799999999999998E+3_DP)+3.E+0_DP*8.4E+2_DP))/(2.E+1_DP*g1**5)
        IF (M== 4) RETURN 
        RES(5) = ((g1*(g1*(g1*(g1*(1.1000000000000001E&
            &+1_DP*4.5E+2_DP-1.1000000000000001E+1_DP*3.E+1_DP&
            &*g1)-1.1000000000000001E+1_DP*2.1E+3_DP)+1.1000000000000001E&
            &+1_DP*4.2E+3_DP)-1.1000000000000001E+1_DP*3.78E+3_DP)+1.1000000000000001E+1_DP&
            &*1.26E+3_DP)*log_g+g1*(g1*(g1*(g1*(g1&
            &*(1.1000000000000001E+1_DP*1.0699999999999998E+2_DP-1.1000000000000001E&
            &+1_DP*g1)-1.1000000000000001E+1_DP*9.45E+2_DP)+1.1000000000000001E&
            &+1_DP*2.73E+3_DP)-1.1000000000000001E+1_DP*3.15E+3_DP)+1.1000000000000001E&
            &+1_DP*1.26E+3_DP))/(3.E+1_DP*g1**6)
        IF (M== 5) RETURN 
        RES(6) = ((g1*(g1*(g1*(g1*(g1*(1.3E&
            &+1_DP*2.1000000000000002E+2_DP*g1-1.3E+1_DP*4.41E+3_DP)+1.3E+1_DP*2.94E&
            &+4_DP)-1.3E+1_DP*8.82E+4_DP)+1.3E+1_DP*1.323E+5_DP)-1.3E+1_DP&
            &*9.702E+4_DP)+1.3E+1_DP*2.772E+4_DP)*log_g+g1*(g1*(g1*(g1*(g1*(g1&
            &*(5.E+0_DP*1.3E+1_DP*g1-1.3E+1_DP*8.190000000000001E+2_DP)&
            &+1.3E+1_DP*1.0689000000000001E+4_DP)-1.3E+1_DP*4.746E+4_DP)+1.3E&
            &+1_DP*9.303E+4_DP)-1.3E+1_DP*8.316E+4_DP)+1.3E&
            &+1_DP*2.772E+4_DP))/(2.1000000000000002E+2_DP*g1**7)
        IF (M== 6) RETURN 
        RES(7) = ((g1*(g1*(g1*(g1*(g1*(g1*(3.E+0_DP&
            &*7.84E+3_DP-3.E+0_DP*2.8E+2_DP*g1)-3.E+0_DP*7.056E+4_DP)+3.E&
            &+0_DP*2.94E+5_DP)-3.E+0_DP*6.468E+5_DP)+3.E+0_DP*7.7616E&
            &+5_DP)-3.E+0_DP*4.8048E+5_DP)+3.E+0_DP*1.2012E+5_DP)*log_g+g1*(g1*(g1*(g1&
            &*(g1*(g1*(g1*(3.E+0_DP*1.172E+3_DP-3.E+0_DP*5.E+0_DP&
            &*g1)-3.E+0_DP*2.1195999999999998E+4_DP)+3.E+0_DP&
            &*1.3322399999999998E+5_DP)-3.E+0_DP*3.8885E+5_DP)+3.E+0_DP*5.7596E+5_DP)-3.E&
            &+0_DP*4.2042E+5_DP)+3.E+0_DP*1.2012E+5_DP))/(5.599999999999999E+1_DP*g1**8)
        IF (M== 7) RETURN 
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
    
    PURE    FUNCTION COMPUTE_LEG_EXPANSION_VECTOR(A,x,x1,x2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(:,:)
        REAL(DP),INTENT(IN)::x(:),x1(:),x2(:)
        COMPLEX(DP)::RES(SIZE(x))
        REAL(DP)::y(SIZE(x))
        INTEGER::I
        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        FORALL (I=1:SIZE(x))&
               & RES(I)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(A(:,I),y(I))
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

    PURE    FUNCTION COMPUTE_LEG_EXPANSION_DER_VECTOR(A,x,x1,x2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(:,:)
        REAL(DP),INTENT(IN)::x(:),x1(:),x2(:)
        COMPLEX(DP)::RES(SIZE(x))
        REAL(DP)::y(SIZE(x))
        INTEGER::I
        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        FORALL (I=1:SIZE(x))&
               & RES(I)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(A(:,I),y(I))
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

    PURE  FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_VECTOR(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        REAL(DP),DIMENSION(SIZE(x))::p0,p1,p2
        COMPLEX(DP)::S(SIZE(x))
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

    PURE     FUNCTION GET_NEXT_DELTA_POL_DP(N,s,l,W1,W2) RESULT(RES)  !\eqref{def_DP, calc_DP}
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

    PURE FUNCTION GET_NEXT_DELTA_POL_QP(N,s,l,W1,W2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,PARAMETER::PolS=1
        INTEGER,PARAMETER::PolD=2
        INTEGER,INTENT(IN)::N
        REAL(QP),INTENT(IN)::s,l
        REAL(QP),INTENT(IN)::W1(PolS:PolD),W2(PolS:PolD)
        REAL(QP)::RES(PolS:PolD)
        REAL(QP)::t,q(PolS:PolD)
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

    PURE FUNCTION POL_LEG3_TO_POL_MONOM(A,x1,x2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3)
        REAL(DP),INTENT(IN)::x1,x2
        COMPLEX(DP)::RES(0:3)
        REAL(DP)::l
        l=x2-x1
        RES(0)=(x1*(x1*((6.0_DP*a(2)-30.0_DP*a(3))*l-20.0_DP*a(3)*x1)+&
            ((-12.0_DP*a(3))+6.0_DP*a(2)-2.0_DP*a(1))*l**2)+&
            ((-a(3))+a(2)-a(1)+a(0))*l**3)/l**3
        RES(1)=(x1*(60.0_DP*a(3)*x1+(60.0_DP*a(3)-12.0_DP*a(2))*l)+&
            (12.0_DP*a(3)-6.0_DP*a(2)+2.0_DP*a(1))*l**2)/l**3
        RES(2)=((6.0_DP*a(2)-30.0_DP*a(3))*l-60.0_DP*a(3)*x1)/l**3
        RES(3)=(20.0_DP*a(3))/l**3
    ENDFUNCTION

    PURE FUNCTION HORNER_DERIVATIVE(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,N
        RES=C_ZERO
        N=SIZE(A)-1
        DO I=N,1,-1
            RES=RES*x+A(I)*I
        ENDDO
    ENDFUNCTION

    PURE FUNCTION POL_HORNER2(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(1:3)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*(A(3)*y+A(2))+A(1)
    ENDFUNCTION
    
    PURE FUNCTION VECTOR_POL_HORNER2(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(1:3)
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        COMPLEX(DP)::y(SIZE(x))
        y=x
        RES=y*(A(3)*y+A(2))+A(1)
    ENDFUNCTION

    PURE FUNCTION POL_HORNER3(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        COMPLEX(DP)::y
        y=x
        RES=y*(y*(A(3)*y+A(2))+A(1))+A(0)
    ENDFUNCTION
    
    PURE FUNCTION VECTOR_POL_HORNER3(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:3)
        REAL(DP), INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        COMPLEX(DP)::y(SIZE(x))
        y=x
        RES=y*(y*(A(3)*y+A(2))+A(1))+A(0)
    ENDFUNCTION 

ENDMODULE  EXPAND_GREEN_SCALARS_MODULE

MODULE  EXPAND_GREEN_SCALARS_MODULE  
    USE PRECISION_CONTROL_MODULE
    USE LEGENDRE_POLYNOMIALS
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)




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

    PUBLIC :: PROCESS_LEG_POLS_TYPE1
    PUBLIC :: PROCESS_LEG_POLS_TYPE1_QP

    PUBLIC :: PROCESS_LEG_POLS_TYPE2


    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL
    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE

    PUBLIC :: ASSYMP_COS_EXPAND
!    PUBLIC :: EXPAND_LOG_COS,  EXPAND_GRR_ASYMP_COS
    PUBLIC :: EXPAND_LOG_COS2

 !   PUBLIC :: POL_LEG3_TO_POL_MONOM, HORNER_DERIVATIVE
    PUBLIC :: POL_LEG3_TO_POL_MONOM2
    PUBLIC :: POL_HORNER2, POL_HORNER3 
!    PUBLIC :: VECTOR_POL_HORNER2, VECTOR_POL_HORNER3
!    PUBLIC ::  MOMENTS_TO_COEFFS01


    PUBLIC :: EXPAND_INV_SQRT_MANY
    PUBLIC :: EXPAND_LOG_MANY
!    PUBLIC :: EXPAND_ASSYMP_2
    PUBLIC :: EXPAND_ASSYMP_3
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

    FUNCTION PROCESS_LEG_POLS_TYPE1_QP(z1_d,z2_d,N,Ns) RESULT(C_d) !\eqref{def_C, calc_C}  (14), (15)
        INTEGER,INTENT(IN)::N,Ns
        REAL(DP),INTENT(IN)::z1_d,z2_d  
        REAL(DP)::C_d(1:N,0:Ns)
        REAL(QP)::C(1:N,0:Ns)
        REAL(QP)::D(0:N,0:Ns)
        REAL(QP)::PD2(2,0:N+1)
        REAL(QP),PARAMETER::R_ZERO=0.0_QP
        REAL(QP),PARAMETER::R_ONE=1.0_QP
        REAL(QP),PARAMETER::R_TWO=2.0_QP
        INTEGER,PARAMETER :: N_STABLE_7=200000
        INTEGER,PARAMETER :: P_STABLE=5
        REAL(QP)::z1,z2
        REAL(QP)::l,s,z(2),t1,t2,s2,l2,q,t3
        INTEGER::Jn,Js,K
        z1=z1_d
        z2=z2_d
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
        DO Js=1,MIN(Ns,P_STABLE)
            C(Js,Js)=q!R_ONE
            D(Js,Js)=R_ZERO
            t3=(R_TWO*Js+R_ONE)/(R_TWO*Js-R_ONE)
            DO Jn=Js+1,N
                t2=R_ONE-R_ONE/Jn
                t1=R_ONE/(R_ONE+(Js+R_ONE)/Jn)
                D(Jn,Js)=GET_NEXT_DER_POL(Jn,C(Jn-1,Js),D(Jn-2,Js))
                C(Jn,Js)=(-t2*D(Jn-1,Js)+s2*D(Jn,Js)+l2*t3*D(Jn,Js-1))*t1
            ENDDO
            q=q*l2
        ENDDO

        DO Js=P_STABLE+1, Ns
            C(Js,Js)=q!R_ONE
            D(Js,Js)=R_ZERO
            t3=(R_TWO*Js+R_ONE)/(R_TWO*Js-R_ONE)
            DO Jn=Js+1, MIN(N_STABLE_7,N)
                t2=R_ONE-R_ONE/Jn
                t1=R_ONE/(R_ONE+(Js+R_ONE)/Jn)
                D(Jn,Js)=GET_NEXT_DER_POL(Jn,C(Jn-1,Js),D(Jn-2,Js))
                C(Jn,Js)=(-t2*D(Jn-1,Js)+s2*D(Jn,Js)+l2*t3*D(Jn,Js-1))*t1
            ENDDO
            q=q*l2
        ENDDO

        C_d=REAL(C,KIND=DP)
    ENDFUNCTION



    FUNCTION PROCESS_LEG_POLS_TYPE2(z1,z2,N,Ns) RESULT(C) !z1=1-x2, z2=1-x1
        INTEGER,INTENT(IN)::N,Ns
        REAL(DP),INTENT(IN)::z1,z2  
        REAL(DP)::C(1:N,0:Ns)
        REAL(DP)::D(0:N,0:Ns)
        REAL(DP)::PD2(2,0:N+1)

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







    PURE FUNCTION EXPAND_LOG_COS(x1,x2,M) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2
        INTEGER,INTENT(IN)::M
        REAL(DP)::RES(0:M)
        REAL(DP)::y1,y2,log_g,log_x,g1
        IF (ABS(R_ONE-x2)>EPSILON(R_ONE)) THEN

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
        ELSE
            y1=R_ONE-x1
            log_x=LOG(y1)

            RES(0) = 6.931471805599452E-1_DP-1.E+0_DP*log_x
            IF (M== 0 ) RETURN 
            RES(1) = 1.4999999999999997E+0_DP
            IF (M== 1 ) RETURN 
            RES(2) = 8.333333333333334E-1_DP
            IF (M== 2 ) RETURN 
            RES(3) = 5.833333333333333E-1_DP
            IF (M== 3 ) RETURN 
            RES(4) = 4.4999999999999996E-1_DP
            IF (M== 4 ) RETURN 
            RES(5) = 3.6666666666666664E-1_DP
            IF (M== 5 ) RETURN 
            RES(6) = 3.0952380952380953E-1_DP
            IF (M== 6 ) RETURN 
            RES(7) = 2.6785714285714285E-1_DP
            IF (M== 7 ) RETURN 
            RES(8) = 2.361111111111111E-1_DP
            IF (M== 8 ) RETURN 
            RES(9) = 2.111111111111111E-1_DP
            IF (M== 9 ) RETURN 
            RES(10) = 1.9090909090909092E-1_DP
            IF (M== 10 ) RETURN 
        ENDIF 
    ENDFUNCTION
    
    PURE FUNCTION EXPAND_LOG_COS2(y1, y2,M) RESULT(RES)
        REAL(DP),INTENT(IN)::y1, y2
        INTEGER,INTENT(IN)::M
        REAL(DP)::RES(0:M)
        REAL(DP)::log_g,log_x,g1
        IF (ABS(y1)>SQRT(TINY(R_ONE))) THEN

            log_g=LOG(y1/y2)
            g1=R_ONE-y1/y2
            log_x=LOG(y2)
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
        ELSE
            log_x=LOG(y2)

            RES(0) = 6.931471805599452E-1_DP-1.E+0_DP*log_x
            IF (M== 0 ) RETURN 
            RES(1) = 1.4999999999999997E+0_DP
            IF (M== 1 ) RETURN 
            RES(2) = 8.333333333333334E-1_DP
            IF (M== 2 ) RETURN 
            RES(3) = 5.833333333333333E-1_DP
            IF (M== 3 ) RETURN 
            RES(4) = 4.4999999999999996E-1_DP
            IF (M== 4 ) RETURN 
            RES(5) = 3.6666666666666664E-1_DP
            IF (M== 5 ) RETURN 
            RES(6) = 3.0952380952380953E-1_DP
            IF (M== 6 ) RETURN 
            RES(7) = 2.6785714285714285E-1_DP
            IF (M== 7 ) RETURN 
            RES(8) = 2.361111111111111E-1_DP
            IF (M== 8 ) RETURN 
            RES(9) = 2.111111111111111E-1_DP
            IF (M== 9 ) RETURN 
            RES(10) = 1.9090909090909092E-1_DP
            IF (M== 10 ) RETURN 
        ENDIF 
    ENDFUNCTION

    PURE FUNCTION EXPAND_GRR_ASYMP_COS(y1,y2,M) RESULT(RES)
        REAL(DP),INTENT(IN)::y1,y2
        INTEGER,INTENT(IN)::M
        REAL(DP)::RES(0:M)
        REAL(DP)::x1, x2, sqrt_g, sqrt_x, g 

        x1=R_ONE-y1
        x2=R_ONE-y2
        sqrt_x=SQRT(x1)
        g=x2/x1
        sqrt_g=SQRT(g)
        RES(0) = ((1-1.E+0_DP*g)*x1&
            &+(1.414213562373095E+0_DP*sqrt_g-1.414213562373095E+0_DP)*sqrt_x)/((1.E+0_DP*g-1.E+0_DP**2)*x1)
        IF (M== 0 ) RETURN 
        RES(1) = ((-1.414213562373095E+0_DP&
            &*3.E+0_DP*sqrt_g)-1.414213562373095E+0_DP*g**(3.E+0/2.E+0)+1.414213562373095E&
            &+0_DP*3.E+0_DP*g+1.E+0_DP*1.414213562373095E+0_DP)/((g*(1.E+0_DP&
            &*g-2*1.E+0_DP**2)+1.E+0_DP**3)*sqrt_x)
        IF (M== 1 ) RETURN 
        RES(2) = (1.414213562373095E+0_DP*5.E+0_DP&
            &*sqrt_g+g*((-1.414213562373095E+0_DP*5.E+0_DP*g)-1.414213562373095E&
            &+0_DP*1.E+1_DP)+g**(3.E+0/2.E+0)*(1.414213562373095E+0_DP&
            &*g+1.414213562373095E+0_DP*1.E+1_DP)-1.E+0_DP*1.414213562373095E+0_DP)/((g&
            &*(g*(1.E+0_DP*g-3*1.E+0_DP**2)+3*1.E+0_DP**3)-1.E+0_DP**4)*sqrt_x)
        IF (M== 2 ) RETURN 
        RES(3) = ((-1.414213562373095E+0_DP*7.E+0_DP*sqrt_g)&
            &+g*(g*(1.414213562373095E+0_DP*7.E+0_DP*g+1.414213562373095E&
            &+0_DP*3.5E+1_DP)+1.414213562373095E+0_DP*2.1000000000000002E+1_DP)+g&
            &**(3.E+0/2.E+0)*(g*((-1.414213562373095E&
            &+0_DP*g)-1.414213562373095E+0_DP*2.1000000000000002E+1_DP)-1.414213562373095E&
            &+0_DP*3.5E+1_DP)+1.E+0_DP*1.414213562373095E+0_DP)/((g*(g*(g*(1.E&
            &+0_DP*g-4*1.E+0_DP**2)+6*1.E+0_DP**3)-4*1.E+0_DP**4)+1.E+0_DP**5)*sqrt_x)
        IF (M== 3 ) RETURN 
        RES(4) = (1.414213562373095E+0_DP*9.E+0_DP*sqrt_g+g&
            &*(g*(g*((-1.414213562373095E+0_DP*9.E+0_DP&
            &*g)-1.414213562373095E+0_DP*8.400000000000001E+1_DP)-1.414213562373095E&
            &+0_DP*1.26E+2_DP)-1.414213562373095E+0_DP*3.6E+1_DP)+g**(3.E+0/2.E+0)&
            &*(g*(g*(1.414213562373095E+0_DP*g+1.414213562373095E+0_DP&
            &*3.6E+1_DP)+1.414213562373095E+0_DP*1.26E+2_DP)&
            &+1.414213562373095E+0_DP*8.400000000000001E+1_DP)-1.E+0_DP*1.414213562373095E+0_DP)/((g*(g&
            &*(g*(g*(1.E+0_DP*g-5*1.E+0_DP**2)+10*1.E+0_DP**3)-10*1.E+0_DP*&
            &*4)+5*1.E+0_DP**5)-1.E+0_DP**6)*sqrt_x)
        IF (M== 4 ) RETURN 
        RES(5) = ((-1.414213562373095E+0_DP&
            &*1.1000000000000001E+1_DP*sqrt_g)+g*(g*(g*(g*(1.414213562373095E&
            &+0_DP*1.1000000000000001E+1_DP*g+1.414213562373095E+0_DP&
            &*1.6499999999999998E+2_DP)+1.414213562373095E+0_DP*4.62E+2_DP)+1.414213562373095E&
            &+0_DP*3.3E+2_DP)+1.414213562373095E+0_DP*5.5E+1_DP)+g**(3.E+0/2.E+0)&
            &*(g*(g*(g*((-1.414213562373095E+0_DP*g)-1.414213562373095E&
            &+0_DP*5.5E+1_DP)-1.414213562373095E+0_DP&
            &*3.3E+2_DP)-1.414213562373095E+0_DP*4.62E+2_DP)-1.414213562373095E&
            &+0_DP*1.6499999999999998E+2_DP)+1.E+0_DP*1.414213562373095E+0_DP)/((g*(g*(g*(g*(g&
            &*(1.E+0_DP*g-6*1.E+0_DP**2)+15*1.E+0_DP**3)-20*1.E+0_DP**4)+15*1.E&
            &+0_DP**5)-6*1.E+0_DP**6)+1.E+0_DP**7)*sqrt_x)
        IF (M== 5 ) RETURN 
        RES(6) = (1.414213562373095E+0_DP*1.3E+1_DP*sqrt_g+g*(g&
            &*(g*(g*(g*((-1.414213562373095E+0_DP*1.3E&
            &+1_DP*g)-1.414213562373095E+0_DP*2.8600000000000003E&
            &+2_DP)-1.414213562373095E+0_DP*1.2869999999999998E+3_DP)-1.414213562373095E&
            &+0_DP*1.716E+3_DP)-1.414213562373095E+0_DP*7.15E+2_DP)-1.414213562373095E&
            &+0_DP*7.8E+1_DP)+g**(3.E+0/2.E+0)*(g*(g*(g*(g*(1.414213562373095E&
            &+0_DP*g+1.414213562373095E+0_DP*7.8E+1_DP)+1.414213562373095E&
            &+0_DP*7.15E+2_DP)+1.414213562373095E+0_DP*1.716E&
            &+3_DP)+1.414213562373095E+0_DP*1.2869999999999998E+3_DP)&
            &+1.414213562373095E+0_DP*2.8600000000000003E+2_DP)-1.E+0_DP*1.414213562373095E+0_DP)/((g&
            &*(g*(g*(g*(g*(g*(1.E+0_DP*g-7*1.E+0_DP**2)+21*1.E+0_DP*&
            &*3)-35*1.E+0_DP**4)+35*1.E+0_DP**5)-21*1.E+0_DP**6)+7*1.E+0_DP*&
            &*7)-1.E+0_DP**8)*sqrt_x)
        IF (M== 6 ) RETURN 
        RES(7) = ((-1.414213562373095E+0_DP*1.5E+1_DP*sqrt_g)+g&
            &*(g*(g*(g*(g*(g*(1.414213562373095E+0_DP*1.5E&
            &+1_DP*g+1.414213562373095E+0_DP*4.55E+2_DP)+1.414213562373095E+0_DP&
            &*3.003E+3_DP)+1.414213562373095E+0_DP*6.435E+3_DP)+1.414213562373095E&
            &+0_DP*5.005E+3_DP)+1.414213562373095E+0_DP*1.365E&
            &+3_DP)+1.414213562373095E+0_DP*1.0500000000000001E+2_DP)+g**(3.E+0/2.E+0)*(g*(g*(g&
            &*(g*(g*((-1.414213562373095E+0_DP&
            &*g)-1.414213562373095E+0_DP*1.0500000000000001E+2_DP)-1.414213562373095E&
            &+0_DP*1.365E+3_DP)-1.414213562373095E+0_DP*5.005E+3_DP)-1.414213562373095E&
            &+0_DP*6.435E+3_DP)-1.414213562373095E+0_DP&
            &*3.003E+3_DP)-1.414213562373095E+0_DP*4.55E+2_DP)+1.E+0_DP*1.414213562373095E+0_DP)/((g&
            &*(g*(g*(g*(g*(g*(g*(1.E+0_DP*g-8*1.E+0_DP**2)+28*1.E+0_DP*&
            &*3)-56*1.E+0_DP**4)+70*1.E+0_DP**5)-56*1.E+0_DP**6)+28*1.E+0_DP*&
            &*7)-8*1.E+0_DP**8)+1.E+0_DP**9)*sqrt_x)
        IF (M== 7 ) RETURN 
        RES(8) = (1.414213562373095E+0_DP&
            &*1.6999999999999998E+1_DP*sqrt_g+g*(g*(g*(g*(g*(g*(g&
            &*((-1.414213562373095E+0_DP*1.6999999999999998E+1_DP*g)-1.414213562373095E&
            &+0_DP*6.8E+2_DP)-1.414213562373095E+0_DP*6.187999999999999E&
            &+3_DP)-1.414213562373095E+0_DP*1.9448E+4_DP)-1.414213562373095E&
            &+0_DP*2.431E+4_DP)-1.414213562373095E+0_DP*1.2375999999999998E&
            &+4_DP)-1.414213562373095E+0_DP*2.38E+3_DP)-1.414213562373095E+0_DP&
            &*1.3599999999999998E+2_DP)+g**(3.E+0/2.E+0)*(g*(g*(g*(g*(g*(g*(1.414213562373095E&
            &+0_DP*g+1.414213562373095E+0_DP&
            &*1.3599999999999998E+2_DP)+1.414213562373095E+0_DP*2.38E+3_DP)&
            &+1.414213562373095E+0_DP*1.2375999999999998E+4_DP)+1.414213562373095E+0_DP&
            &*2.431E+4_DP)+1.414213562373095E+0_DP*1.9448E+4_DP)&
            &+1.414213562373095E+0_DP*6.187999999999999E+3_DP)+1.414213562373095E+0_DP*6.8E&
            &+2_DP)-1.E+0_DP*1.414213562373095E+0_DP)/((g*(g*(g*(g*(g*(g*(g*(g*(1.E+0_DP&
            &*g-9*1.E+0_DP**2)+36*1.E+0_DP**3)-84*1.E+0_DP**4)+126*1.E+0_DP&
            &**5)-126*1.E+0_DP**6)+84*1.E+0_DP**7)-36*1.E+0_DP**8)+9*1.E+0_DP&
            &**9)-1.E+0_DP**10)*sqrt_x)
        IF (M== 8 ) RETURN 
        RES(9) = ((-1.414213562373095E+0_DP*1.9E+1_DP*sqrt_g)+g&
            &*(g*(g*(g*(g*(g*(g*(g*(1.414213562373095E+0_DP*1.9E&
            &+1_DP*g+1.414213562373095E+0_DP*9.690000000000001E+2_DP)&
            &+1.414213562373095E+0_DP*1.1628000000000001E+4_DP)+1.414213562373095E&
            &+0_DP*5.0388E+4_DP)+1.414213562373095E+0_DP&
            &*9.237799999999999E+4_DP)+1.414213562373095E+0_DP*7.558199999999999E+4_DP)&
            &+1.414213562373095E+0_DP*2.7132E+4_DP)+1.414213562373095E+0_DP&
            &*3.876E+3_DP)+1.414213562373095E+0_DP*1.71E+2_DP)+g**(3.E+0/2.E+0)*(g*(g*(g*(g*(g&
            &*(g*(g*((-1.414213562373095E+0_DP*g)-1.414213562373095E&
            &+0_DP*1.71E+2_DP)-1.414213562373095E+0_DP&
            &*3.876E+3_DP)-1.414213562373095E+0_DP*2.7132E+4_DP)-1.414213562373095E&
            &+0_DP*7.558199999999999E+4_DP)-1.414213562373095E&
            &+0_DP*9.237799999999999E+4_DP)-1.414213562373095E+0_DP*5.0388E&
            &+4_DP)-1.414213562373095E+0_DP*1.1628000000000001E+4_DP)-1.414213562373095E&
            &+0_DP*9.690000000000001E+2_DP)+1.E+0_DP*1.414213562373095E+0_DP)/((g*(g*(g*(g*(g*(g*(g&
            &*(g*(g*(1.E+0_DP*g-10*1.E+0_DP**2)+45*1.E+0_DP**3)-120*1.E+0_DP&
            &**4)+210*1.E+0_DP**5)-252*1.E+0_DP**6)+210*1.E+0_DP*&
            &*7)-120*1.E+0_DP**8)+45*1.E+0_DP**9)-10*1.E+0_DP**10)+1.E+0_DP**11)*sqrt_x)
        IF (M== 9 ) RETURN 
        RES(10) = (1.414213562373095E+0_DP&
            &*2.1000000000000002E+1_DP*sqrt_g+g*(g*(g*(g*(g*(g*(g*(g*(g&
            &*((-1.414213562373095E+0_DP*2.1000000000000002E+1_DP*g)-1.414213562373095E&
            &+0_DP*1.33E+3_DP)-1.414213562373095E+0_DP*2.0349E&
            &+4_DP)-1.414213562373095E+0_DP*1.1628000000000001E+5_DP)-1.414213562373095E&
            &+0_DP*2.9393E+5_DP)-1.414213562373095E+0_DP*3.52716E&
            &+5_DP)-1.414213562373095E+0_DP*2.0349E+5_DP)-1.414213562373095E&
            &+0_DP*5.4264E+4_DP)-1.414213562373095E+0_DP*5.985E&
            &+3_DP)-1.414213562373095E+0_DP*2.1000000000000002E+2_DP)+g**(3.E+0/2.E+0)*(g*(g*(g*(g*(g*(g&
            &*(g*(g*(1.414213562373095E+0_DP*g+1.414213562373095E&
            &+0_DP*2.1000000000000002E+2_DP)+1.414213562373095E+0_DP*5.985E&
            &+3_DP)+1.414213562373095E+0_DP*5.4264E+4_DP)+1.414213562373095E+0_DP&
            &*2.0349E+5_DP)+1.414213562373095E+0_DP*3.52716E+5_DP)&
            &+1.414213562373095E+0_DP*2.9393E+5_DP)+1.414213562373095E+0_DP&
            &*1.1628000000000001E+5_DP)+1.414213562373095E+0_DP*2.0349E+4_DP)&
            &+1.414213562373095E+0_DP*1.33E+3_DP)-1.E+0_DP*1.414213562373095E+0_DP)/((g*(g*(g*(g&
            &*(g*(g*(g*(g*(g*(g*(1.E+0_DP*g-11*1.E+0_DP**2)+55*1.E+0_DP&
            &**3)-165*1.E+0_DP**4)+330*1.E+0_DP**5)-462*1.E+0_DP**6)+462*1.E&
            &+0_DP**7)-330*1.E+0_DP**8)+165*1.E+0_DP**9)-55*1.E+0_DP**10)&
            &+11*1.E+0_DP**11)-1.E+0_DP**12)*sqrt_x)
        IF (M== 10 ) RETURN 
    ENDFUNCTION
    
    PURE FUNCTION EXPAND_LOG_MANY(y1, y2, s, K, M) RESULT(RES)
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
        W=R_ZERO
        IF ( (ABS(y1)<TINY(y1)) .AND. ABS(s) <TINY(s)) THEN
            u1=R_ZERO
            u2=SQRT(R_TWO/l)
            INCLUDE 'include/Lateral/expand/log_cos_1_1.inc'

        ENDIF

        u2=sqrt( q**2+R_TWO*(R_ONE-s)/l*(g+R_ONE))
        IF ( (ABS(y1)<TINY(y1)) .AND. ABS(s) > TINY(s)) THEN

            u1=q
            INCLUDE 'include/Lateral/expand/log_cos_1_2.inc'

        ENDIF

        u1=sqrt( q**2+R_TWO*(R_ONE-s)/l*g)
        IF ( (ABS(y1)>TINY(y1)) .AND. ABS(s) <TINY(s)) THEN

            INCLUDE 'include/Lateral/expand/log_cos_2_1.inc'

        ENDIF

        IF ( (ABS(y1)>TINY(y1)) .AND. ABS(s) > TINY(s)) THEN
            
            INCLUDE 'include/Lateral/expand/log_cos_2_2.inc'

        ENDIF
    ENDFUNCTION

    PURE FUNCTION EXPAND_INV_SQRT_MANY(y1, y2, s, K, M) RESULT(RES)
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

        RES(0) = 2.E+0_DP/(s2+s1)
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


    PURE FUNCTION TRANSFORM_2_LOG_BASIS(x,c) RESULT(RES)
        REAL(DP), INTENT(IN) ::x(2)
        COMPLEX(DP), INTENT(IN) :: C(0:1)
        COMPLEX(DP) :: RES(0:1)
        REAL(DP)::g, log_g, log_x
        g=x(2)/x(1)
        log_g=LOG(g)
        log_x=LOG(x(1))

        RES(0) = ((c(1)*g**2*log_g+6.0_DP*c(0)*g*log_g-c(1)*log_g-2*c(1)*g**2-3.0_DP*&
            &c(0)*g**2+4*c(1)*g-2*c(1)+3.0_DP*c(0))/(2*g*log_g-g**2+1))/3.0_DP

        RES(1) = -((c(1)*(g-1)**2*log_g)/(2*g*log_g-g**2+1))/3.0_DP


    ENDFUNCTION

    PURE FUNCTION EXPAND_ASSYMP_2(y11,y21,s1, M) RESULT (RES)
        REAL(DP), INTENT(IN) ::y11, y21, s1
        INTEGER, INTENT(IN) :: M
        REAL(DP) :: RES(0:M)
        REAL(QP) :: r1, r2, y1, y2, s
        REAL(QP) :: log_d1, log_d2, log_d3, log_d4, log_d5, log1
        s=s1
        y1=y11
        y2=y21
        r1=SQRT(s**2+R_TWO*(R_ONE-s)*y1) 
        r2=SQRT(s**2+R_TWO*(R_ONE-s)*y2)

        log_d1=log( (s**2+R_TWO*r2*s+r2**2)/(s**2+R_TWO*r1*s+r1**2))
        log_d2=log ( (s+r2)/(s+r1))
        log_d3=log( (R_TWO+r2-s)/(R_TWO+r1-s))
        log_d4= log  ( ((-s**2)+R_TWO*s+r2**2+R_TWO*r2)/( (-s**2)+R_TWO*s+r1**2+R_TWO*r1) )
        log_d5= log  ( ((-s**2)+R_TWO*s+r1**2+R_TWO*r1)/(s**2+R_TWO*s*r1+r1**2) )
        log1 = log(s**2+R_TWO*s*r1+r1**2)

        RES(0) = (1.E+0_DP*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*(log_d3+log_d2)*s-4.E+0_DP*log_d3-2.E+0_DP*log_d2)+4.E&
            &+0_DP*log_d3)+1.E+0_DP*r2**2*(1.E+0_DP*((-1.E+0_DP&
            &*log_d5)-1.E+0_DP*log_d4-1.E+0_DP*log1+1.3862943611198902E+0_DP)&
            &*s+log_d1+log1-1.3862943611198902E+0_DP)+1.E+0_DP*r1**2*(1.E&
            &+0_DP*(log_d5+log1-1.3862943611198902E+0_DP)*s-1.E+0_DP&
            &*log1+1.3862943611198902E+0_DP)))/(1.E+0_DP*r1**2*(1.E+0_DP-1.E+0_DP*s)+1.E+0_DP*r2**2*(s-1.E+0_DP&
            &))
        IF (M== 0 ) RETURN 
        RES(1) = (1.E+0_DP*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*(6.E+0_DP*log_d4-1.2E+1_DP&
            &*log_d3-1.2E+1_DP*log_d2)*s-2.4E+1_DP*log_d4+7.2E+1_DP*log_d3&
            &+4.8E+1_DP*log_d2-6.E+0_DP*log_d1)+4.8E+1_DP*log_d4-1.92E+2_DP&
            &*log_d3-9.6E+1_DP*log_d2+2.4E+1_DP*log_d1)-4.8E+1_DP*log_d4+2.4E&
            &+2_DP*log_d3+1.44E+2_DP*log_d2-4.8E+1_DP*log_d1)+2.4E+1_DP&
            &*log_d4-1.2E+2_DP*log_d3-1.2E+2_DP*log_d2+4.8E+1_DP*log_d1)+1.E+0_DP&
            &*r1*(1.E+0_DP*r1*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(6.E+0_DP&
            &*log_d3+6.E+0_DP*log_d2+6.E+0_DP)*s-2.4E+1_DP&
            &*log_d3-1.2E+1_DP*log_d2-1.8E+1_DP)+2.4E+1_DP*log_d3+1.2E+1_DP)+1.E+0_DP*r1*&
            &*2*(3.E+0_DP-3.E+0_DP*s))+1.E+0_DP*s*(1.E+0_DP*s*(7.2E&
            &+1_DP-2.4E+1_DP*s)-4.8E+1_DP))+1.E+0_DP*r2*(1.E+0_DP*r2*(1.E+0_DP*s&
            &*(1.E+0_DP*s*(1.E+0_DP*(6.E+0_DP*log_d3+6.E+0_DP*log_d2-6.E&
            &+0_DP)*s-2.4E+1_DP*log_d3-1.2E+1_DP*log_d2+1.8E+1_DP)&
            &+2.4E+1_DP*log_d3-1.2E+1_DP)+1.E+0_DP*r1**2*(6.E+0_DP*log_d1-6.E+0_DP&
            &*log_d4*s)+1.E+0_DP*r2**2*(3.E+0_DP*s-3.E+0_DP))+1.E+0_DP*s*(1.E&
            &+0_DP*s*(2.4E+1_DP*s-7.2E+1_DP)+4.8E+1_DP))+4.8E&
            &+1_DP*log_d2-2.4E+1_DP*log_d1))/(1.E+0_DP*r2**2*(1.E+0_DP*r1**2*(4.E&
            &+0_DP-4.E+0_DP*s)+1.E+0_DP*r2**2*(2.E+0_DP*s-2.E+0_DP))+1.E+0_DP*r1*&
            &*4*(2.E+0_DP*s-2.E+0_DP))
        IF (M== 1 ) RETURN 
        RES(2) = (1.E+0_DP*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP&
            &*((-1.2E+2_DP*log_d4)+1.8E+2_DP*log_d3+1.8E+2_DP*log_d2)*s+7.2E&
            &+2_DP*log_d4-1.44E+3_DP*log_d3-1.0800000000000001E+3_DP*log_d2&
            &+1.2E+2_DP*log_d1)-2.16E+3_DP*log_d4+5.76E+3_DP*log_d3+3.6E&
            &+3_DP*log_d2-7.2E+2_DP*log_d1)+3.84E+3_DP&
            &*log_d4-1.3440000000000002E+4_DP*log_d3-8.16E+3_DP*log_d2+2.16E+3_DP*log_d1)-4.32E+3_DP&
            &*log_d4+1.872E+4_DP*log_d3+1.2E+4_DP*log_d2-3.84E+3_DP*log_d1)&
            &+2.88E+3_DP*log_d4-1.44E+4_DP*log_d3-1.152E+4_DP*log_d2+4.32E&
            &+3_DP*log_d1)-9.6E+2_DP*log_d4+4.8E+3_DP*log_d3+6.72E+3_DP&
            &*log_d2-2.88E+3_DP*log_d1)+1.E+0_DP*r2*(1.E+0_DP*r2*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(9.E+1_DP&
            &*log_d4-1.8E+2_DP*log_d3-1.8E+2_DP*log_d2+6.E+1_DP)*s-3.6E&
            &+2_DP*log_d4+1.0800000000000001E+3_DP*log_d3+7.2E+2_DP*log_d2-9.E+1_DP&
            &*log_d1-3.E+2_DP)+7.2E+2_DP*log_d4-2.88E+3_DP*log_d3-1.44E+3_DP&
            &*log_d2+3.6E+2_DP*log_d1+7.2E+2_DP)-7.2E+2_DP*log_d4+3.6E+3_DP&
            &*log_d3+2.16E+3_DP*log_d2-7.2E+2_DP*log_d1-9.6E+2_DP)+3.6E&
            &+2_DP*log_d4-1.8E+3_DP*log_d3-1.8E+3_DP*log_d2+7.2E+2_DP*log_d1+4.8E&
            &+2_DP)+1.E+0_DP*r1*(1.E+0_DP*r1*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*(1.2E+2_DP*log_d3+1.2E+2_DP*log_d2)*s-4.8E+2_DP&
            &*log_d3-2.4E+2_DP*log_d2)+4.8E+2_DP*log_d3)+1.E+0_DP*r1**2*(1.E+0_DP&
            &*((-3.E+1_DP*log_d4)-4.5E+1_DP)*s+3.E+1_DP*log_d1+4.5E+1_DP))+1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.0800000000000001E+3_DP-3.6E+2_DP&
            &*s)-7.2E+2_DP))+1.E+0_DP*r2*(1.E+0_DP*r2*(1.E+0_DP*s*(1.E+0_DP*s&
            &*(1.E+0_DP*(3.E+1_DP*log_d3+3.E+1_DP*log_d2-6.E+1_DP)&
            &*s-1.2E+2_DP*log_d3-6.E+1_DP*log_d2+1.8E+2_DP)+1.2E+2_DP*log_d3-1.2E&
            &+2_DP)+1.E+0_DP*r1**2*(1.E+0_DP*(4.5E+1_DP-3.E+1_DP*log_d4)*s&
            &+3.E+1_DP*log_d1-4.5E+1_DP)+1.E+0_DP*r2**2*(5.E+0_DP*s-5.E&
            &+0_DP))+1.E+0_DP*s*(1.E+0_DP*s*(2.8E+2_DP*s-8.4E+2_DP)+5.6E&
            &+2_DP))+7.2E+2_DP*log_d2-3.6E+2_DP*log_d1)+1.E+0_DP*s*(1.E+0_DP*s&
            &*(1.E+0_DP*s*(1.E+0_DP*s*(2.4E+3_DP-4.8E+2_DP*s)-4.8E&
            &+3_DP)+4.8E+3_DP)-1.92E+3_DP)+1.E+0_DP*r1**2*s*(1.E+0_DP*s&
            &*(3.6E+2_DP*s-1.0800000000000001E+3_DP)+7.2E+2_DP))+1.E+0_DP*r1*(1.E+0_DP&
            &*r1*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*(9.E+1_DP*log_d4-1.8E+2_DP*log_d3-1.8E+2_DP*log_d2-6.E&
            &+1_DP)*s-3.6E+2_DP*log_d4+1.0800000000000001E+3_DP*log_d3&
            &+7.2E+2_DP*log_d2-9.E+1_DP*log_d1+3.E+2_DP)+7.2E+2_DP&
            &*log_d4-2.88E+3_DP*log_d3-1.44E+3_DP*log_d2+3.6E+2_DP*log_d1-7.2E&
            &+2_DP)-7.2E+2_DP*log_d4+3.6E+3_DP*log_d3+2.16E+3_DP*log_d2-7.2E+2_DP&
            &*log_d1+9.6E+2_DP)+3.6E+2_DP*log_d4-1.8E+3_DP*log_d3-1.8E+3_DP&
            &*log_d2+7.2E+2_DP*log_d1-4.8E+2_DP)+1.E+0_DP*r1*(1.E+0_DP*r1*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(3.E+1_DP*log_d3+3.E+1_DP&
            &*log_d2+6.E+1_DP)*s-1.2E+2_DP*log_d3-6.E+1_DP*log_d2-1.8E+2_DP)&
            &+1.2E+2_DP*log_d3+1.2E+2_DP)+1.E+0_DP*r1**2*(5.E+0_DP-5.E+0_DP&
            &*s))+1.E+0_DP*s*(1.E+0_DP*s*(8.4E+2_DP-2.8E+2_DP*s)-5.6E&
            &+2_DP))+7.2E+2_DP*log_d2-3.6E+2_DP*log_d1)+1.E+0_DP*s*(1.E+0_DP*s&
            &*(1.E+0_DP*s*(1.E+0_DP*s*(4.8E+2_DP*s-2.4E+3_DP)+4.8E&
            &+3_DP)-4.8E+3_DP)+1.92E+3_DP))-1.92E+3_DP*log_d2+9.6E+2_DP&
            &*log_d1))/(1.E+0_DP*r2**2*(1.E+0_DP*r2**2*(1.E+0_DP*r1**2*(1.8E+1_DP-1.8E&
            &+1_DP*s)+1.E+0_DP*r2**2*(6.E+0_DP*s-6.E+0_DP))+1.E+0_DP*r1*&
            &*4*(1.8E+1_DP*s-1.8E+1_DP))+1.E+0_DP*r1**6*(6.E+0_DP-6.E+0_DP*s))
        IF (M== 2 ) RETURN 
        RES(3) = (1.E+0_DP*(1.E+0_DP*r1*(1.E+0_DP*r1*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*((-1.6799999999999998E+3_DP*log_d4)+2.52E&
            &+3_DP*log_d3+2.52E+3_DP*log_d2+4.2E+2_DP)*s+1.008E+4_DP&
            &*log_d4-2.016E+4_DP*log_d3-1.512E+4_DP*log_d2+1.6799999999999998E&
            &+3_DP*log_d1-2.94E+3_DP)-3.024E+4_DP*log_d4+8.064E+4_DP*log_d3&
            &+5.04E+4_DP*log_d2-1.008E+4_DP*log_d1+1.26E+4_DP)+5.376E&
            &+4_DP*log_d4-1.8816E+5_DP*log_d3-1.1424000000000001E+5_DP*log_d2&
            &+3.024E+4_DP*log_d1-3.36E+4_DP)-6.048E+4_DP*log_d4+2.6208E&
            &+5_DP*log_d3+1.6799999999999998E+5_DP*log_d2-5.376E+4_DP*log_d1+5.04E&
            &+4_DP)+4.032E+4_DP*log_d4-2.016E+5_DP*log_d3-1.6128E+5_DP*log_d2&
            &+6.048E+4_DP*log_d1-4.032E+4_DP)-1.3440000000000002E+4_DP*log_d4&
            &+6.72E+4_DP*log_d3+9.408E+4_DP*log_d2-4.032E+4_DP&
            &*log_d1+1.3440000000000002E+4_DP)+1.E+0_DP*r1*(1.E+0_DP*r1*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(5.04E+2_DP&
            &*log_d4-1.008E+3_DP*log_d3-1.008E+3_DP*log_d2-6.3E+2_DP)*s-2.016E&
            &+3_DP*log_d4+6.048E+3_DP*log_d3+4.032E+3_DP*log_d2-5.04E+2_DP&
            &*log_d1+3.15E+3_DP)+4.032E+3_DP*log_d4-1.6128E+4_DP*log_d3-8.064E&
            &+3_DP*log_d2+2.016E+3_DP*log_d1-7.56E+3_DP)-4.032E+3_DP*log_d4&
            &+2.016E+4_DP*log_d3+1.2096E+4_DP*log_d2-4.032E+3_DP*log_d1&
            &+1.008E+4_DP)+2.016E+3_DP*log_d4-1.008E+4_DP*log_d3-1.008E+4_DP&
            &*log_d2+4.032E+3_DP*log_d1-5.04E+3_DP)+1.E+0_DP*r1*(1.E+0_DP*r1*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(8.400000000000001E&
            &+1_DP*log_d3+8.400000000000001E+1_DP*log_d2+2.2399999999999998E+2_DP)&
            &*s-3.36E+2_DP*log_d3-1.68E+2_DP*log_d2-6.72E+2_DP)+3.36E&
            &+2_DP*log_d3+4.4799999999999995E+2_DP)+1.E+0_DP*r1**2*(7.E+0_DP-7.E+0_DP&
            &*s))+1.E+0_DP*s*(1.E+0_DP*s*(3.6960000000000004E&
            &+3_DP-1.232E+3_DP*s)-2.464E+3_DP))+4.032E+3_DP*log_d2-2.016E+3_DP*log_d1)&
            &+1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(5.6E&
            &+3_DP*s-2.8E+4_DP)+5.6E+4_DP)-5.6E+4_DP)+2.24E+4_DP))-2.688E&
            &+4_DP*log_d2+1.3440000000000002E+4_DP*log_d1)+1.E+0_DP*s*(1.E+0_DP*s&
            &*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s&
            &*(3.528E+4_DP-5.04E+3_DP*s)-1.176E+5_DP)+2.352E+5_DP)-2.8224E&
            &+5_DP)+1.8816E+5_DP)-5.376E+4_DP))+1.E+0_DP*r2*(1.E+0_DP*r2*(1.E+0_DP*s&
            &*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s&
            &*(1.E+0_DP*((-1.6799999999999998E+3_DP*log_d4)+2.52E+3_DP&
            &*log_d3+2.52E+3_DP*log_d2-4.2E+2_DP)*s+1.008E+4_DP&
            &*log_d4-2.016E+4_DP*log_d3-1.512E+4_DP*log_d2+1.6799999999999998E+3_DP&
            &*log_d1+2.94E+3_DP)-3.024E+4_DP*log_d4+8.064E+4_DP*log_d3+5.04E&
            &+4_DP*log_d2-1.008E+4_DP*log_d1-1.26E+4_DP)+5.376E+4_DP&
            &*log_d4-1.8816E+5_DP*log_d3-1.1424000000000001E+5_DP*log_d2+3.024E+4_DP&
            &*log_d1+3.36E+4_DP)-6.048E+4_DP*log_d4+2.6208E+5_DP&
            &*log_d3+1.6799999999999998E+5_DP*log_d2-5.376E+4_DP*log_d1-5.04E+4_DP)&
            &+4.032E+4_DP*log_d4-2.016E+5_DP*log_d3-1.6128E+5_DP*log_d2+6.048E&
            &+4_DP*log_d1+4.032E+4_DP)-1.3440000000000002E+4_DP*log_d4+6.72E&
            &+4_DP*log_d3+9.408E+4_DP*log_d2-4.032E+4_DP&
            &*log_d1-1.3440000000000002E+4_DP)+1.E+0_DP*r1*(1.E+0_DP*r1*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(1.5119999999999997E&
            &+3_DP*log_d4-3.024E+3_DP*log_d3-3.024E+3_DP*log_d2)*s-6.048E&
            &+3_DP*log_d4+1.8144000000000002E+4_DP*log_d3+1.2096E&
            &+4_DP*log_d2-1.5119999999999997E+3_DP*log_d1)+1.2096E+4_DP&
            &*log_d4-4.8383999999999994E+4_DP*log_d3-2.4191999999999997E+4_DP*log_d2+6.048E&
            &+3_DP*log_d1)-1.2096E+4_DP*log_d4+6.048E+4_DP*log_d3&
            &+3.6288000000000004E+4_DP*log_d2-1.2096E+4_DP*log_d1)+6.048E+3_DP&
            &*log_d4-3.024E+4_DP*log_d3-3.024E+4_DP*log_d2+1.2096E+4_DP*log_d1)+1.E+0_DP*r1&
            &*(1.E+0_DP*r1*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP&
            &*(7.559999999999999E+2_DP*log_d3+7.559999999999999E+2_DP*log_d2+5.88E&
            &+2_DP)*s-3.024E+3_DP*log_d3-1.5119999999999997E+3_DP*log_d2-1.764E&
            &+3_DP)+3.024E+3_DP*log_d3+1.176E+3_DP)+1.E+0_DP*r1**2&
            &*(1.E+0_DP*((-8.400000000000001E+1_DP*log_d4)-1.96E+2_DP)*s&
            &+8.400000000000001E+1_DP*log_d1+1.96E+2_DP))+1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.4784000000000003E+4_DP-4.928E+3_DP*s)-9.856E+3_DP))+1.2096E&
            &+4_DP*log_d2-6.048E+3_DP*log_d1)+1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(6.72E+3_DP*s-3.36E+4_DP)+6.72E+4_DP)-6.72E&
            &+4_DP)+2.688E+4_DP))+1.E+0_DP*r2*(1.E+0_DP*r2*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(5.04E+2_DP&
            &*log_d4-1.008E+3_DP*log_d3-1.008E+3_DP*log_d2+6.3E+2_DP)*s-2.016E+3_DP&
            &*log_d4+6.048E+3_DP*log_d3+4.032E+3_DP*log_d2-5.04E+2_DP&
            &*log_d1-3.15E+3_DP)+4.032E+3_DP*log_d4-1.6128E+4_DP*log_d3-8.064E&
            &+3_DP*log_d2+2.016E+3_DP*log_d1+7.56E+3_DP)-4.032E+3_DP*log_d4&
            &+2.016E+4_DP*log_d3+1.2096E+4_DP*log_d2-4.032E+3_DP&
            &*log_d1-1.008E+4_DP)+2.016E+3_DP*log_d4-1.008E+4_DP*log_d3-1.008E+4_DP&
            &*log_d2+4.032E+3_DP*log_d1+5.04E+3_DP)+1.E+0_DP*r1*(1.E+0_DP*r1*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(7.559999999999999E&
            &+2_DP*log_d3+7.559999999999999E+2_DP*log_d2-5.88E+2_DP)&
            &*s-3.024E+3_DP*log_d3-1.5119999999999997E+3_DP*log_d2+1.764E+3_DP)+3.024E&
            &+3_DP*log_d3-1.176E+3_DP)+1.E+0_DP*r1**2*(2.52E+2_DP*log_d1-2.52E&
            &+2_DP*log_d4*s))+1.E+0_DP*s*(1.E+0_DP*s*(6.048E+3_DP-2.016E&
            &+3_DP*s)-4.032E+3_DP))+1.E+0_DP*r2*(1.E+0_DP*r2*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*(8.400000000000001E+1_DP*log_d3&
            &+8.400000000000001E+1_DP*log_d2-2.2399999999999998E+2_DP)*s-3.36E+2_DP&
            &*log_d3-1.68E+2_DP*log_d2+6.72E+2_DP)+3.36E&
            &+2_DP*log_d3-4.4799999999999995E+2_DP)+1.E+0_DP*r1**2*(1.E+0_DP&
            &*(1.96E+2_DP-8.400000000000001E+1_DP*log_d4)*s+8.400000000000001E+1_DP*log_d1-1.96E&
            &+2_DP)+1.E+0_DP*r2**2*(7.E+0_DP*s-7.E+0_DP))+1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.232E+3_DP*s-3.6960000000000004E+3_DP)+2.464E+3_DP))&
            &+4.032E+3_DP*log_d2-2.016E+3_DP*log_d1)+1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(2.8E+4_DP-5.6E+3_DP*s)-5.6E&
            &+4_DP)+5.6E+4_DP)-2.24E+4_DP)+1.E+0_DP*r1**2*s*(1.E+0_DP*s&
            &*(4.928E+3_DP*s-1.4784000000000003E+4_DP)+9.856E+3_DP))-2.688E&
            &+4_DP*log_d2+1.3440000000000002E+4_DP*log_d1)+1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(5.04E+3_DP&
            &*s-3.528E+4_DP)+1.176E+5_DP)-2.352E+5_DP)+2.8224E+5_DP)-1.8816E&
            &+5_DP)+5.376E+4_DP)+1.E+0_DP*r1**2*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(3.36E+4_DP-6.72E+3_DP*s)-6.72E&
            &+4_DP)+6.72E+4_DP)-2.688E+4_DP)+1.E+0_DP*r1**2*s*(1.E+0_DP*s&
            &*(2.016E+3_DP*s-6.048E+3_DP)+4.032E+3_DP)))+1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*(1.26E+3_DP&
            &*log_d4-1.6799999999999998E+3_DP*log_d3-1.6799999999999998E+3_DP*log_d2)*s-1.008E+4_DP*log_d4&
            &+1.68E+4_DP*log_d3+1.3440000000000002E+4_DP*log_d2-1.26E&
            &+3_DP*log_d1)+4.032E+4_DP*log_d4-8.736E+4_DP*log_d3-6.048E+4_DP&
            &*log_d2+1.008E+4_DP*log_d1)-1.008E+5_DP*log_d4+2.8896E+5_DP*log_d3&
            &+1.8144E+5_DP*log_d2-4.032E+4_DP*log_d1)+1.7136E+5_DP&
            &*log_d4-6.4176E+5_DP*log_d3-3.7296E+5_DP*log_d2+1.008E+5_DP&
            &*log_d1)-2.016E+5_DP*log_d4+9.5424E+5_DP*log_d3+5.4432E+5_DP&
            &*log_d2-1.7136E+5_DP*log_d1)+1.6128E+5_DP*log_d4-9.1392E+5_DP*log_d3-5.6448E&
            &+5_DP*log_d2+2.016E+5_DP*log_d1)-8.064E+4_DP*log_d4+5.1072E&
            &+5_DP*log_d3+4.032E+5_DP*log_d2-1.6128E+5_DP*log_d1)&
            &+2.016E+4_DP*log_d4-1.2768E+5_DP*log_d3-1.8144E+5_DP*log_d2+8.064E+4_DP&
            &*log_d1)+4.032E+4_DP*log_d2-2.016E+4_DP*log_d1))/(1.E+0_DP*r2**2*(1.E+0_DP&
            &*r2**2*(1.E+0_DP*r2**2*(1.E+0_DP*r1**2*(4.8E+1_DP-4.8E&
            &+1_DP*s)+1.E+0_DP*r2**2*(1.2E+1_DP*s-1.2E+1_DP))+1.E+0_DP*r1*&
            &*4*(7.2E+1_DP*s-7.2E+1_DP))+1.E+0_DP*r1**6*(4.8E+1_DP-4.8E+1_DP&
            &*s))+1.E+0_DP*r1**8*(1.2E+1_DP*s-1.2E+1_DP))
        IF (M== 3 ) RETURN 




    ENDFUNCTION


    FUNCTION EXPAND_ASSYMP_3(y1, y2, s1, a1, b1) RESULT(RES) !y_{1,2}=sin(gamma_{1,2}/2)
        REAL(DP), INTENT(IN) :: y1, y2, s1 
        COMPLEX(DP), INTENT(IN) :: a1, b1
        COMPLEX(DP) :: RES(0:1)
        REAL(QP) :: k1, k2, g, s
        COMPLEX(QP) :: W(1:26)
        COMPLEX(DP) ::  a, b
        COMPLEX(DP) :: TMP1, TMP2, TMP3
        a=a1
        b=b1
        s=s1
        IF (y1<s*10) THEN
            k1=y1/s
            k2=y2/s
            W=C_ZERO
            INCLUDE "include/Lateral/expand/GLR_A_0_1"
            RES(0)=SUM(W)

            W=C_ZERO
            INCLUDE "include/Lateral/expand/GLR_A_1_1"
            RES(1)=SUM(W)
        ELSE
            !k1=s/y1
            !k2=s/y2
            g=y2/y1!k2/k1
            W=C_ZERO
            INCLUDE "include/Lateral/expand/GLR_B_0_2"
            RES(0)=SUM(W)

            W=C_ZERO
            INCLUDE "include/Lateral/expand/GLR_B_1_2"
            RES(1)=SUM(W)

        ENDIF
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

    PURE FUNCTION HORNER_POL(A,x) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::A(0:)
        COMPLEX(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,N
        RES=C_ZERO
        N=SIZE(A)-1
        DO I=N,0,-1
            RES=RES*x+A(I)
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
        COMPLEX(DP),INTENT(IN)::A(0:)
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

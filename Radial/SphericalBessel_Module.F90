!Formulas from ../../Notes/green_1d_general.pdf
!Author=Mikhail Kruglyakov
MODULE SPHERICAL_BESSEL_MODULE
    USE PRECISION_CONTROL_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE DEBUG_UTILITIES
    IMPLICIT NONE
    REAL(DP),PRIVATE, PARAMETER::SQRT_PI=1.772453850905516027298167483341145182798_DP



    REAL(DP),PRIVATE,PARAMETER ::SP_BESSEL_RATIO_J_0_THRESHOLD=1e-7_DP
    INTEGER, PRIVATE,PARAMETER:: SP_BESSEL_RATIO_N_DEPTH=25
    INTEGER,PARAMETER::INVERT_FUNC_MAX_ORDER=100
    INTEGER,PRIVATE,PARAMETER::NEAR_FIELD_MAX_N=10000

    INTERFACE INIT_SP_HANKEL_INTEGRAL
        MODULE PROCEDURE INIT_SP_HANKEL_INTEGRAL_M
    ENDINTERFACE
    INTERFACE GENERATE_SP_HANKEL_INTEGRAL
        MODULE PROCEDURE GENERATE_SP_HANKEL_INTEGRALS_MODIFIED_0
        MODULE PROCEDURE GENERATE_SP_HANKEL_INTEGRAL_1
        MODULE PROCEDURE GENERATE_SP_HANKEL_INTEGRAL_K
    ENDINTERFACE

    INTERFACE GENERATE_SP_BESSEL_INTEGRAL
        MODULE PROCEDURE GENERATE_SP_BESSEL_INTEGRALS_MODIFIED_0
        MODULE PROCEDURE GENERATE_SP_BESSEL_INTEGRAL_1
        MODULE PROCEDURE GENERATE_SP_BESSEL_INTEGRAL_K
    ENDINTERFACE

CONTAINS

    FUNCTION CREATE_INTERVAL_DATA(z,s,N,M) RESULT(int_data)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::N,M
        TYPE(INTERVAL_DATA)::int_data

        COMPLEX(DP)::z1,z2
        COMPLEX(DP)::s1
        COMPLEX(DP)::Chi0
        COMPLEX(DP)::T1(0:N)
        COMPLEX(DP)::T2(0:N)
        INTEGER::I
        s1=C_ONE-s
        z1=s1*z
        z2=z
        ASSOCIATE(sp_bess=>int_data%sp_bessel)
            sp_bess%N=N
            sp_bess%M=M
            ALLOCATE(sp_bess%R1(0:N+1))!?
            ALLOCATE(sp_bess%R2(0:N+1))!?
            ALLOCATE(sp_bess%Chi(0:N))!?
            ALLOCATE(sp_bess%Kappa(0:N))!?
            ALLOCATE(sp_bess%Mu(0:N))!?
            ALLOCATE(sp_bess%Q1(0:N,0:M))!?
            ALLOCATE(sp_bess%Q2(0:N,0:M))!?
            ASSOCIATE(R1=>sp_bess%R1,R2=>sp_bess%R2,Chi=>sp_bess%Chi,&
                    &Mu=>sp_bess%Mu,Q1=>sp_bess%Q1,Q2=>sp_bess%Q2,&
                    &Kappa=>sp_bess%Kappa)
                R1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N+1)
                R2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N+1)
                Q1=GENERATE_SP_BESSEL_INTEGRALS_MODIFIED(z1,R1,N,M)
                Q2=GENERATE_SP_BESSEL_INTEGRALS_MODIFIED(z2,R2,N,M)
                Chi=SP_BESSEL_CHI(R1,R2,z,s,N)
                Mu=SP_BESSEL_MU(z,s,R1,R2,N)
                !                    Kappa=SP_BESSEL_KAPPA(z,s,R1,R2,N)
            ENDASSOCIATE
        ENDASSOCIATE
        ASSOCIATE(sp_bess=>int_data%sp_hankel)
            sp_bess%N=N
            sp_bess%M=M
            ALLOCATE(sp_bess%R1(0:N+1))!?
            ALLOCATE(sp_bess%R2(0:N+1))!?
            ALLOCATE(sp_bess%Chi(0:N))!?
            ALLOCATE(sp_bess%Mu(0:N))!?
            ALLOCATE(sp_bess%Q1(0:N,0:M))!?
            ALLOCATE(sp_bess%Q2(0:N,0:M))!?
            ASSOCIATE(R1=>sp_bess%R1,R2=>sp_bess%R2,Chi=>sp_bess%Chi,&
                    &Mu=>sp_bess%Mu,Q1=>sp_bess%Q1,Q2=>sp_bess%Q2)
                R1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N+1)
                R2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N+1)
                Q1=GENERATE_SP_HANKEL_INTEGRALS_MODIFIED(z1,R1,N,M)
                Q2=GENERATE_SP_HANKEL_INTEGRALS_MODIFIED(z2,R2,N,M)
                Chi=SP_HANKEL_CHI(R1,R2,z,s,N)
                Mu=SP_HANKEL_MU(z,s,R1,R2,N)
            ENDASSOCIATE
        ENDASSOCIATE
        int_data%z1=z1
        int_data%s=s
        int_data%z2=z2
        int_data%N=N
        int_data%M=M
        ALLOCATE(int_data%sn(0:N+1))
        ALLOCATE(int_data%tn(0:N+1))
        ALLOCATE(int_data%Xi1(0:N))
        ALLOCATE(int_data%Xi2(0:N))
        ALLOCATE(int_data%TT(0:N))
        ALLOCATE(int_data%Xi1_mod(0:N))
        ALLOCATE(int_data%Xi2_mod(0:N))
        !        int_data%Xi1=SP_BESSEL_SP_HANKEL_SHIFT(z1,int_data%sp_bessel%R1,&
        !                            &int_data%sp_hankel%R1,N)
        !        int_data%Xi2=SP_BESSEL_SP_HANKEL_SHIFT(z2,int_data%sp_bessel%R2,&
        !                            &int_data%sp_hankel%R2,N)
        !        int_data%DeltaMu=CALCULATE_DELTA_MU(z2,s,int_data%sp_bessel%Chi,int_data%sp_hankel%Chi,N)
        !        int_data%DeltaMu2=CALCULATE_DELTA_MU2(z2,s,int_data%Xi1,int_data%Xi2,int_data%sp_bessel%Kappa,N)
        !        int_data%DeltaMu=UNDEFINED
        !        int_data%DeltaMu2=UNDEFINED
        int_data%Xi1=XI_MODIFIED(z1,int_data%sp_bessel%R1,&
            &int_data%sp_hankel%R1,N)
        int_data%Xi2=XI_MODIFIED(z2,int_data%sp_bessel%R2,&
            &int_data%sp_hankel%R2,N)


        int_data%sn(0)=R_ONE
        int_data%tn(0)=R_ZERO
        DO I=1,N+1
            int_data%sn(I)=int_data%sn(I-1)*(R_ONE-s)
            int_data%tn(I)=s+int_data%tn(I-1)-s*int_data%tn(I-1)
        ENDDO
        T1=UNDEFINED
        T2=UNDEFINED
    ENDFUNCTION


    !------------------------------------------------------------- Single site  Functions ------------------------------------!
    !###################################        BESSEL        ################################################!
    FUNCTION GET_SP_BESSEL_0(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=C_ONE
        IF (AIMAG(z)>EXP_ARG_LIMIT) THEN
            RES=C_ZERO
            RETURN
        ENDIF
        IF (ABS(z)>SQRT(ACCURACY)) RES=SIN(z)/z
    ENDFUNCTION    

    FUNCTION GET_RICCATY_BESSEL_0(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=SIN(z)
    ENDFUNCTION    


    FUNCTION GENERATE_SP_BESSEL_RATIO(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::R
        R=INIT_SP_BESSEL_RATIO(z,N)
        RES(N)=R
        DO I=N-1,0,-1
            R=SP_BESSEL_RATIO_STEP(z,I,R)
            RES(I)=R
        ENDDO
    ENDFUNCTION

    FUNCTION SP_BESSEL_RATIO_STEP(z,n,R) RESULT(RES) !provide R_{n}
        COMPLEX(DP),INTENT(IN)::z,R
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::q
        q=C_TWO*n+C_THREE-R*z
        RES=z/q
    ENDFUNCTION


    FUNCTION GENERATE_SP_BESSEL_RATIO_NRM(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::R
        R=INIT_SP_BESSEL_RATIO_NRM(z,N)
        RES(N)=R
        DO I=N-1,0,-1
            R=SP_BESSEL_RATIO_STEP_NRM(z,I,R)
            RES(I)=R
        ENDDO
    ENDFUNCTION

    FUNCTION SP_BESSEL_RATIO_STEP_NRM(z,n,R) RESULT(RES) !provide R_{n} / z
        COMPLEX(DP),INTENT(IN)::z,R
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::q
        q=C_TWO*n+C_THREE-R*z*z
        RES=C_ONE/q
    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_RATIO(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER::N
        COMPLEX(DP)::RES
        INTEGER::I,K,M
        COMPLEX(DP)::R,W,A
        COMPLEX(DP)::r0,rN,H,M1,M2

        IF (ABS(z)<N) THEN 
            RES=INIT_SP_BESSEL_RATIO_FRACTION(z,N)
            RETURN
        ELSEIF (ABS(z)<NEAR_FIELD_MAX_N) THEN
            M=INT(ABS(z))+1
            R=INIT_SP_BESSEL_RATIO_FRACTION(z,M)
            DO I=M-1,N,-1
                R=SP_BESSEL_RATIO_STEP(z,I,R)
            ENDDO
            RES=R
            RETURN
        ENDIF
        H=INIT_SP_HANKEL_1_RATIO(z)
        DO I=1,N
            H=SP_BESSEL_RATIO_STEP(z,I,H)
        ENDDO
        M1=COMPUTE_M(z,N)
        M2=COMPUTE_M(z,N+1)
        R=M2/M1/H 
        RES=R
    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_RATIO_FRACTION(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER::N
        COMPLEX(DP)::RES
        INTEGER::I,K
        COMPLEX(DP)::R,W,A
        R=C_ONE
        W=-z*z
        DO I=SP_BESSEL_RATIO_N_DEPTH,1,-1
            K=I+1
            A=W/(C_TWO*(N+K)-C_ONE)/(C_TWO*(N+K)+C_ONE)
            R=C_ONE+A/R
        ENDDO
        R=z/(C_TWO*N+C_THREE)/R
        RES=R

    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_RATIO_NRM(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER::N
        COMPLEX(DP)::RES
        INTEGER::I,K,M
        COMPLEX(DP)::R,W,A
        COMPLEX(DP)::r0,rN,H,M1,M2

        IF (ABS(z)<N) THEN 
            RES=INIT_SP_BESSEL_RATIO_FRACTION_NRM(z,N)
            RETURN
        ELSEIF (ABS(z)<NEAR_FIELD_MAX_N) THEN
            M=INT(ABS(z))+1
            R=INIT_SP_BESSEL_RATIO_FRACTION_NRM(z,M)
            DO I=M-1,N,-1
                R=SP_BESSEL_RATIO_STEP_NRM(z,I,R)
            ENDDO
            RES=R
            RETURN
        ENDIF
        H=INIT_SP_HANKEL_1_RATIO_NRM(z)
        DO I=1,N
            H=SP_HANKEL_RATIO_STEP_NRM(z,I,H)
        ENDDO
        M1=COMPUTE_M(z,N)
        M2=COMPUTE_M(z,N+1)
        R=M2/M1/H 
        RES=R
    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_RATIO_FRACTION_NRM(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER::N
        COMPLEX(DP)::RES
        INTEGER::I,K
        COMPLEX(DP)::R,W,A
        R=C_ONE
        W=-z*z
        DO I=SP_BESSEL_RATIO_N_DEPTH,1,-1
            K=I+1
            A=W/(C_TWO*(N+K)-C_ONE)/(C_TWO*(N+K)+C_ONE)
            R=C_ONE+A/R
        ENDDO
        R=C_ONE/(C_TWO*N+C_THREE)/R
        RES=R

    ENDFUNCTION

    FUNCTION GET_MODIFIED_R_BESSEL(z,R,N) RESULT(RES) !\eqref{R_j_mod}  (41)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES
        COMPLEX(DP)::T
        T=C_TWO*N+C_THREE
        RES=R(N+1)/T/(T-z*z*R(N+1))
    ENDFUNCTION

    !###################################        HANKEL        ################################################!
    FUNCTION GET_SP_HANKEL_0(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=-C_IONE*EXP_Z(C_IONE*z)/z
    ENDFUNCTION    

    FUNCTION GET_RICCATY_HANKEL_0(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=-C_IONE*EXP_Z(C_IONE*z)
    ENDFUNCTION    

    FUNCTION GENERATE_SP_HANKEL_RATIO(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::R
        R=INIT_SP_HANKEL_1_RATIO(z)
        RES(0)=R
        DO I=1,N
            R=SP_HANKEL_RATIO_STEP(z,I,R)
            RES(I)=R
        ENDDO
    ENDFUNCTION

    FUNCTION SP_HANKEL_RATIO_STEP(z,n,R) RESULT(RES) !provide R_{n} 
        COMPLEX(DP),INTENT(IN)::z,R
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::q
        q=(C_TWO*n+C_ONE)/z
        RES=q-C_ONE/R
    ENDFUNCTION

    FUNCTION GENERATE_SP_HANKEL_RATIO_NRM(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::R
        R=INIT_SP_HANKEL_1_RATIO_NRM(z)
        RES(0)=R
        DO I=1,N
            R=SP_HANKEL_RATIO_STEP_NRM(z,I,R)
            RES(I)=R
        ENDDO
    ENDFUNCTION



    FUNCTION SP_HANKEL_RATIO_STEP_NRM(z,n,R) RESULT(RES) !provide R_{n} * z
        COMPLEX(DP),INTENT(IN)::z,R
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::q,z2
        z2=z*z
        q=(C_TWO*n+C_ONE)
        RES=q-z2/R
    ENDFUNCTION




    FUNCTION INIT_SP_HANKEL_1_RATIO(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=C_ONE/z-C_IONE
    ENDFUNCTION

    FUNCTION INIT_SP_HANKEL_1_RATIO_NRM(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=C_ONE-C_IONE*z
    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_0_HANKEL_0(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        COMPLEX(DP)::s
        s=C_TWO*C_IONE*z
        s=EXP_Z(s)
        RES=-(s-C_ONE)/C_TWO/z/z
    ENDFUNCTION

    FUNCTION GET_MODIFIED_R_HANKEL(z,R,N) RESULT(RES) !\eqref{R_h_mod}  (42)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES

        RES=-C_ONE/R(N-1)
    ENDFUNCTION
    !------------------------------------------------------------------------------------------------------------------------!

    FUNCTION COMPUTE_M(z,N,C) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP),INTENT(OUT),OPTIONAL::C(0:N)
        COMPLEX(DP)::RES

        INTEGER::I
        COMPLEX(DP)::S,R,z2
        z2=C_ONE/z/z
        S=z2
        R=S
        IF (PRESENT(C)) THEN
            C=C_ZERO
            C(0)=C_ONE
        ENDIF
        DO I=1,N
            S=S*z2*(N-I+C_ONE)*(N+I)*(C_TWO*I-C_ONE)/I/C_TWO
            R=R+S
            IF (ABS(S/R) <ACCURACY) THEN
                EXIT
            ENDIF
            IF (PRESENT(C)) C(I)=S/z2
        ENDDO
        RES=R
    ENDFUNCTION

    FUNCTION COEFFS_FOR_INVERTED_FUNC(C) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::C(0:)
        COMPLEX(DP)::RES(0:SIZE(C)-1)

        INTEGER::I,J
        COMPLEX(DP)::S
        RES(0)=C(0)
        RES(1)=-C(1)
        DO I=2,INVERT_FUNC_MAX_ORDER
            S=C_ZERO
            DO J=1,I-1 
                S=S+C(J)*RES(I-J)
            ENDDO
            RES(I)=-C(I)-S
        ENDDO
    ENDFUNCTION

    FUNCTION OBTAIN_ALPHA_BY_MCOEFFS(C) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::C(0:)
        COMPLEX(DP)::RES
        INTEGER::I,J
        COMPLEX(DP)::S,R,B(0:INVERT_FUNC_MAX_ORDER)
        COMPLEX(DP)::R0,S0
        B=C_ZERO
        B(0)=C(0)
        B(1)=-C(1)
        R=-B(1)
        DO I=2,INVERT_FUNC_MAX_ORDER
            S=C_ZERO
            DO J=1,MIN(I-1,SIZE(C)-1)
                S=S+C(J)*B(I-J)
            ENDDO
            B(I)=-S
            IF (I<SIZE(C)-1) B(I)=B(I)-C(I)
            R=R-B(I)/(C_TWO*I-C_ONE)
        ENDDO
        RES=R
    ENDFUNCTION
    !------------------------------------- Two sites ratios        ---------------------------------------------------------------------------!

    !###################################        BESSEL        ################################################!
    FUNCTION SP_BESSEL_MU(z,s,R1,R2,N) RESULT(RES) !\eqref{mu_j}  (36)
        COMPLEX(DP),INTENT(IN)::z,R1(0:),R2(0:)
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)
        COMPLEX(DP)::Chi(0:N)
        COMPLEX(DP)::s1,Chi0,z2
        INTEGER::I
        s1=C_ONE-s
        Chi=SP_BESSEL_CHI(R1,R2,z,s,N)
        RES(0)=UNDEFINED
        RES(1)=SP_BESSEL_MU_1(z,s)
        z2=z*z
        DO I=2,N
            RES(I)=RES(I-1)*(C_ONE-z2*Chi(I-1))-Chi(I-1)
        ENDDO

    CONTAINS
        FUNCTION SP_BESSEL_MU_1(z,s) RESULT(RES)
            USE HORNER_SCHEME_MODULE
            COMPLEX(DP),INTENT(IN)::z
            REAL(DP),INTENT(IN)::s
            COMPLEX(DP)::RES
            REAL(DP),PARAMETER::MU_J1_THRESHOLD=1e-1_DP
            INCLUDE "include/Radial/SP_BESSEL1_MU_INC.F90"
            COMPLEX(DP)::ES,ES1,u,ss,s1,z1,A,B
            s1=C_ONE-s
            ES=C_IONE*s*z
            ES1=C_IONE*s1*z
            ss=s
            IF (REAL(ES)>0) THEN 
                ES=-ES
                ES1=-ES1
                z1=-z
            ELSE
                z1=z
            ENDIF
            IF (ABS(z1)<MU_J1_THRESHOLD) THEN
                RES=COMPUTE_POLYNOMIAL(Mu_1_T,ss,z1)
            ELSEIF (ABS(z1)<R_ONE) THEN
                ES=EXP_Z(ES)
                ES1=EXP_Z(ES1)

                A=COMPUTE_POLYNOMIAL(Mu_1_Z_NUM,ES,ES1,ss,z1)
                B=COMPUTE_POLYNOMIAL(Mu_1_Z_DENOM,ES,ES1,ss,z1)
                RES=A/B
            ELSE
                z1=C_ONE/z1
                ES=EXP_Z(ES)
                ES1=EXP_Z(ES1)
                A=COMPUTE_POLYNOMIAL(Mu_1_U_NUM,ES,ES1,ss,z1)
                B=COMPUTE_POLYNOMIAL(Mu_1_U_DENOM,ES,ES1,ss,z1)
                RES=A/B
            ENDIF

        ENDFUNCTION
    ENDFUNCTION

    FUNCTION SP_BESSEL_CHI(Rx,Ry,z,s,N) RESULT(RES) !\eqref{chi_j2}  (34)
        COMPLEX(DP),INTENT(IN)::Rx(0:),Ry(0:),z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)
        INTEGER::I,M
        COMPLEX(DP)::T,s2,z2,R1,R2,x,y
        x=(C_ONE-s)*z
        y=z
        z2=z*z
        s2=s*s
        DO I=0,N
            R1=GET_MODIFIED_R_BESSEL(x,Rx,I)
            R2=GET_MODIFIED_R_BESSEL(y,Ry,I)
            T=C_ONE/(C_TWO*I+C_THREE)
            RES(I)=-((R1*s2-C_TWO*R1*s-R2+R1))/(R2*z2+T)
        ENDDO
    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_CHI(z,s,R1,R2,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z,R1(0:),R2(0:)
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES
        INTEGER::I,K,M
        COMPLEX(DP)::R
        COMPLEX(DP)::s1,Y,T

        IF (ABS(z)<N) THEN 
            R=INIT_SP_BESSEL_CHI_FRACTION(z,s,N)
            RES=R
        ELSE 
            RES=(C_ONE-R1(N)/R2(N))/z!/s
        ENDIF
    ENDFUNCTION

    FUNCTION INIT_SP_BESSEL_CHI_FRACTION(z,s,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER::N
        COMPLEX(DP)::RES
        INTEGER::I,K
        COMPLEX(DP)::R(2),W(2),A(2)
        R=C_ONE
        W(2)=-z*z
        W(1)=W(2)*(C_ONE-s)*(C_ONE-s)
        DO I=SP_BESSEL_RATIO_N_DEPTH,2,-1
            K=I+1
            A=W/(C_TWO*(N+K)-C_ONE)/(C_TWO*(N+K)+C_ONE)
            R=C_ONE+A/R
        ENDDO
        K=2
        W(2)=-z
        W(1)=W(2)*(C_ONE-s)*(C_ONE-s)
        A=W/(C_TWO*(N+K)-C_ONE)/(C_TWO*(N+K)+C_ONE)
        R=A/R

        RES=(R(1)-R(2))/(C_ONE+z*R(1))!/s

    ENDFUNCTION

    !###################################        HANKEL        ################################################!
    FUNCTION SP_HANKEL_MU(z,s,R1,R2,N) RESULT(RES) !\eqref{mu_h}  (37)
        USE HORNER_SCHEME_MODULE
        COMPLEX(DP),INTENT(IN)::z,R1(0:),R2(0:)
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)
        COMPLEX(DP)::Chi(0:N)
        COMPLEX(DP)::s1,Chi0,sz3,sz,ss,z2
        INTEGER::I
        RES(0)=UNDEFINED
        RES(1)=SP_HANKEL_MU_1(z,s)

        Chi=SP_HANKEL_CHI(R1,R2,z,s,N)
        z2=z*z
        DO I=2,N 
            RES(I)=RES(I-1)*(C_ONE-z2*Chi(I-1))-Chi(I-1)
        ENDDO
    CONTAINS

        FUNCTION SP_HANKEL_MU_1(z,s) RESULT(RES)
            USE HORNER_SCHEME_MODULE
            COMPLEX(DP),INTENT(IN)::z
            REAL(DP),INTENT(IN)::s
            COMPLEX(DP)::RES
            REAL(DP),PARAMETER::MU_J1_THRESHOLD=1e-1_DP
            INCLUDE "include/Radial/SP_HANKEL1_MU_INC.F90"
            COMPLEX(DP)::ES,ES1,u,ss,s1,z1,A,B
            s1=C_ONE-s
            ES=C_IONE*s*z
            ES1=C_IONE*s1*z
            ss=s
            IF (REAL(ES)>0) THEN 
                ES=-ES
                ES1=-ES1
                z1=-z
            ELSE
                z1=z
            ENDIF
            IF (ABS(z1)<MU_J1_THRESHOLD) THEN
                RES=COMPUTE_POLYNOMIAL(Mu_1_T,ss,z1)
            ELSEIF (ABS(z1)<R_ONE) THEN
                ES=EXP(ES)
                ES1=EXP(ES1)
                A=COMPUTE_POLYNOMIAL(Mu_1_Z_NUM,ES,ES1,ss,z1)
                B=COMPUTE_POLYNOMIAL(Mu_1_Z_DENOM,ES,ES1,ss,z1)
                RES=A/B
            ELSE
                z1=C_ONE/z1
                ES=EXP_Z(ES)
                ES1=EXP_Z(ES1)
                A=COMPUTE_POLYNOMIAL(Mu_1_U_NUM,ES,ES1,ss,z1)
                B=COMPUTE_POLYNOMIAL(Mu_1_U_DENOM,ES,ES1,ss,z1)
                RES=A/B
            ENDIF
        ENDFUNCTION
    ENDFUNCTION

    FUNCTION SP_HANKEL_CHI(Rx,Ry,z,s,N) RESULT(RES) !\eqref{chi_j2}  (34)
        COMPLEX(DP),INTENT(IN)::Rx(0:),Ry(0:),z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)
        INTEGER::I,M
        COMPLEX(DP)::T,s2,z2,R1,R2,x,y
        x=(C_ONE-s)*z
        y=z
        z2=z*z
        s2=s*s
        RES(0)=SP_HANKEL_CHI0(z,s)/z
        DO I=1,N
            R1=GET_MODIFIED_R_HANKEL(x,Rx,I)
            R2=GET_MODIFIED_R_HANKEL(y,Ry,I)
            T=C_ONE/(C_TWO*I+C_ONE)
            RES(I)=-(T*(R2-s2*R1+C_TWO*s*R1-R1))&
                &/(T*s2*R1*z2-C_TWO*T*s*R1*z2+T*R1*z2+C_ONE)
        ENDDO
    CONTAINS 
        FUNCTION SP_HANKEL_CHI0(z,s) RESULT(RES)
            COMPLEX(DP),INTENT(IN)::z
            REAL(DP),INTENT(IN)::s
            COMPLEX(DP)::RES
            COMPLEX(DP)::x
            IF (ABS(z)<R_ONE) THEN
                x=(C_ONE-s)*z*C_IONE
                RES=s/(C_ONE-x)*C_IONE
            ELSE
                x=C_ONE/z
                RES=s/(x-(C_ONE-s)*C_IONE)*C_IONE/z
            ENDIF
        ENDFUNCTION
    ENDFUNCTION
    !-------------------------------------- Integrals --------------------------------------------------------------!
    !###################################        BESSEL        ################################################!
    FUNCTION GENERATE_SP_BESSEL_INTEGRALS_MODIFIED(z,R,N,M) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N,M
        COMPLEX(DP)::RES(0:N,0:M)
        COMPLEX(DP)::F0(2)
        INTEGER::I
        RES=UNDEFINED
        RES(:,0)=GENERATE_SP_BESSEL_INTEGRAL(z,R,N)
        RES(:,1)=GENERATE_SP_BESSEL_INTEGRAL(z,RES(:,0),R,N)
        DO I=2,M
            RES(:,I)=GENERATE_SP_BESSEL_INTEGRAL(z,RES(:,I-1),R,I,N)
        ENDDO
    ENDFUNCTION


    FUNCTION INIT_SP_BESSEL_INTEGRAL_M2(z,N,m,R) RESULT(RES) !\eqref{Integrate_U1}  (9)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N,m
        COMPLEX(DP)::RES
        COMPLEX(DP)::AB(3),U2,A,C,C0,T,R1,z2,T2
        AB=GET_INTEGRATION_COEFFS(z,N,m)
        R1=GET_MODIFIED_R_BESSEL(z,R,N)
        z2=z*z
        T2=C_ONE/(C_TWO*N+C_THREE)
        R1=-R1/(R1*z2+T2)/T2

        U2=z2/(C_ONE+N)/N
        T=C_ONE/(C_ONE+N)/N

        A=-AB(1)*T
        C=AB(2)*T
        C0=AB(3)
        RES=A+C/R(N)+C0*R1
    CONTAINS

        FUNCTION GET_INTEGRATION_COEFFS(z,n,m) RESULT(RES)
            USE HORNER_SCHEME_MODULE

            COMPLEX(DP),INTENT(IN)::z
            INTEGER,INTENT(IN)::n,m
            COMPLEX(DP)::RES(3)
            INCLUDE "include/Radial/SPHERICAL_BESSEL_INTEGRATION_COEFFICINTS_INC2.F90"
            REAL(DP)::Z2_ABS_THRESHOLD=1e-2_DP
            COMPLEX(DP)::T2,Dn2,Mc,Zm,Z2,U2,AB(4)
            Mc=m
            Z2=z*z
            U2=Z2/(n+C_ONE)/n
            RES(3)=C_ONE/(n+Mc+C_ONE)
            IF (ABS(U2)>=Z2_ABS_THRESHOLD) THEN
                T2=C_ONE/( n*(n+C_ONE)-z*z)
                Dn2=n*(n+C_ONE)*T2
                AB(1)=COMPUTE_POLYNOMIAL(A_10,Mc,Dn2,T2)
                AB(2)=COMPUTE_POLYNOMIAL(B_10,Mc,Dn2,T2)
                RES(1)=AB(1)/U2
                RES(2)=(AB(1)/(n+C_ONE)/U2+AB(2)*T2-RES(3))/U2
            ELSE
                T2=C_ONE/n/(n+C_ONE)
                AB(1)=COMPUTE_POLYNOMIAL(A_TAYLOR_10,Mc,T2,U2)
                AB(2)=COMPUTE_POLYNOMIAL(B_TAYLOR_10,Mc,T2,U2)
                AB(3)=COMPUTE_POLYNOMIAL(A0_TAYLOR_10,Mc,T2)
                AB(4)=COMPUTE_POLYNOMIAL(B0_TAYLOR_10,Mc,T2)
                RES(1)=AB(1)*U2+AB(3)
                RES(2)=AB(1)/(n+C_ONE)+AB(2)
            ENDIF
        ENDFUNCTION
    ENDFUNCTION

    FUNCTION GENERATE_SP_BESSEL_INTEGRAL_0(z,F0,R,N) RESULT(RES) !\eqref{Integral_Bessel}  (27)
        COMPLEX(DP),INTENT(IN)::z,F0(2),R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::W(2),T(2),z2
        RES(N-1:N)=F0
        W=F0
        z2=z*z
        DO I=N-2,2,-2
            T=[C_ONE/(I-1),C_ONE/I]
            W=z2*W*R(I:I+1)*R(I-1:I)*(C_ONE+T)+(C_TWO+T)
            RES(I-1:I)=W!-(C_TWO+T)
        ENDDO
    ENDFUNCTION

    FUNCTION GENERATE_SP_BESSEL_INTEGRALS_MODIFIED_0(z,R,N) RESULT(RES) !\eqref{Integral_Bessel_Mod}  (28)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)
        INTEGER::I
        COMPLEX(DP)::W(2),T(2),z2,RR(2),T2(2)
        W(2)=INIT_SP_BESSEL_INTEGRAL_M2(z,N-1,0,R)
        W(1)=INIT_SP_BESSEL_INTEGRAL_M2(z,N-2,0,R)
        RES(N-1:N)=W
        z2=z*z
        DO I=N-2,2,-2
            RR=R(I:I+1)*R(I-1:I)
            T=[I-1,I]
            T=C_ONE/T
            T2=(C_ONE+2.5e0_DP*T)/(C_ONE+C_TWO*T)
            W=z2*W*RR*(C_ONE+T)+C_TWO*RR*(C_ONE+T)*T2
            RES(I-1:I)=W

        ENDDO
    ENDFUNCTION
    FUNCTION GENERATE_SP_BESSEL_INTEGRAL_1(z,F0,R,N) RESULT(RES) !\eqref{Integral_Bessel_k}  (29)
        COMPLEX(DP),INTENT(IN)::z,F0(0:),R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::W(2),T(2),z2
        z2=z*z
        RES(N)=z2*INIT_SP_BESSEL_INTEGRAL_M2(z,N-1,1,R)+(C_TWO+C_ONE/N)
        RES(0)=UNDEFINED
        DO I=1,N-1
            RES(I)=C_ONE+(I)*(z2*F0(I+1)+C_TWO+C_ONE/I)*R(I)!
        ENDDO
    ENDFUNCTION

    FUNCTION GENERATE_SP_BESSEL_INTEGRAL_K(z,F0,R,K,N) RESULT(RES) !\eqref{Integral_Bessel_k}  (29)
        COMPLEX(DP),INTENT(IN)::z,F0(0:),R(0:)
        INTEGER,INTENT(IN)::K,N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::W(2),T(2),z2
        z2=z*z
        RES(N)=z2*INIT_SP_BESSEL_INTEGRAL_M2(z,N-1,K,R)+C_TWO+C_ONE/(N+K-1)
        RES(0)=UNDEFINED
        DO I=1,N-1
            RES(I)=C_ONE+(I+C_ONE-K)*F0(I+1)*R(I)
        ENDDO
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL(int_data,n,k) RESULT(RES)!~Q_{n+1}^j
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::n,k
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22
        IF (k==0) THEN
            R=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,n)
        ELSE
            ASSOCIATE(Q1=>int_data%sp_bessel%Q1(n+1,0),Q2=>int_data%sp_bessel%Q2(n+1,0),&
                    &Mu=>int_data%sp_bessel%Mu(n+1),z1=>int_data%z1,z2=>int_data%z2,sn=>int_data%sn)
                z22=z2*z2
                R=Q2-Q1*(C_ONE+z22*Mu)*sn(n+1)*sn(k)
            ENDASSOCIATE
        ENDIF
        RES=R
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_INTERVAL(int_data,n,k) RESULT(RES)!~Q_{n-1}^h
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::n,k
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22
        IF (k==0) THEN
            R=GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_INTERVAL0(int_data,n)
        ELSE
            ASSOCIATE(Q1=>int_data%sp_hankel%Q1(n-1,k),Q2=>int_data%sp_hankel%Q2(n-1,k),&
                    &Mu=>int_data%sp_hankel%Mu(n-1),z1=>int_data%z1,z2=>int_data%z2,sn=>int_data%sn)
                z22=z2*z2
                R=Q2*(C_ONE+z22*Mu)*sn(n)/sn(k)-Q1
            ENDASSOCIATE
        ENDIF
        RES=R
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,n) RESULT(RES)!~Q_{n+1}^j
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22
        ASSOCIATE(Q1=>int_data%sp_bessel%Q1(n+1,0),Q2=>int_data%sp_bessel%Q2(n+1,0),&
                &Mu=>int_data%sp_bessel%Mu(n+1),z1=>int_data%z1,z2=>int_data%z2,sn=>int_data%sn)
            z12=z1*z1
            z22=z2*z2
            A1=z12*Q1+(C_TWO+C_ONE/(n+C_ONE))
            A2=z22*Q2+(C_TWO+C_ONE/(n+C_ONE))
            R=A2-A1*(C_ONE+z22*Mu)*sn(n+1)
        ENDASSOCIATE
        RES=R
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_INTERVAL0(int_data,n) RESULT(RES)!~Q_{n-1}^h
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22,C
        ASSOCIATE(Q1=>int_data%sp_hankel%Q1(n-1,0),Q2=>int_data%sp_hankel%Q2(n-1,0),&
                &Mu=>int_data%sp_hankel%Mu(n-1),z1=>int_data%z1,z2=>int_data%z2,sn=>int_data%sn,tn=>int_data%tn)
            z12=z1*z1
            z22=z2*z2
            A1=z12*Q1-(C_TWO-C_ONE/(n))
            A2=z22*Q2-(C_TWO-C_ONE/(n))
            R=A2*(C_ONE+z22*Mu)*sn(n)-A1
            !        Mu*((C-Q2)*tn+Q2-C)+(C-Q2)*tn+Q2-Q1
            !            C=(C_TWO-C_ONE/(n))
            !            R=z22*Mu*((C-z22*Q2)*tn(n)+z22*Q2-C)+(C-z22*Q2)*tn(n)+z22*Q2-z12*Q1
        ENDASSOCIATE
        RES=R
    ENDFUNCTION

    FUNCTION INTEGRAL_OVER_INTERVAL_BESSEL_REC(int_data,N) RESULT(RES)
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(1:N)
        COMPLEX(DP)::z22,W(2),Kappa(2),T1(2),T2(2)
        INTEGER::I
        ASSOCIATE(Rj=>int_data%sp_bessel%R2,Rh=>int_data%sp_hankel%R2,&
                &Mu=>int_data%sp_bessel%Mu,z2=>int_data%z2,sn=>int_data%sn)
            z22=z2*z2
            W=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[N-1,N])
            Kappa=C_IONE*Rj(N-1:N)/(z22*Rj(N-1:N)-Rh(N-1:N))
            W=W*Kappa
            RES(N-1:N)=W
            DO I=N-2,2,-2
                T1=C_ONE+[C_ONE/I,C_ONE/(I+C_ONE)]
                T2=C_ONE+T1
                Kappa=C_IONE*Rj(I-1:I)/(z22*Rj(I-1:I)-Rh(I-1:I))
                W=T1*W*z22/Rh(I-1:I)/Rh(I:I+1)&
                    &+T2*Kappa*(C_ONE-(C_ONE+z22*Mu(I:I+1))*sn(I:I+1))
                RES(I-1:I)=W
                PRINT*,I,ABS(RES(I)/(GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,I)*Kappa(2))-C_ONE)
            ENDDO
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRAL_OVER_INTERVAL_BESSEL_REC_M(int_data,N) RESULT(RES)
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(1:N)
        COMPLEX(DP)::z22,W(2),Kappa(2),T1(2),T2(2),RR(2),Nu(2),Q(2)
        INTEGER::I
        ASSOCIATE(Rj=>int_data%sp_bessel%R2,Rh=>int_data%sp_hankel%R2,&
                &Mu=>int_data%sp_bessel%Mu,Xi=>int_data%Xi2,z2=>int_data%z2,sn=>int_data%sn)
            z22=z2*z2
            W=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[N-1,N])
            Kappa=C_IONE*Rj(N-1:N)/(z22*Rj(N-1:N)-Rh(N-1:N))
            T2=[N-1,N]+C_ONE
            W=W*Kappa*Rh(N-1:N)*T2/z22+C_IONE*(C_ONE-sn(N:N+1))/z22
            RES(N-1:N)=W
            DO I=N-2,2,-2
                T1=C_ONE-[C_ONE/(I+C_TWO),C_ONE/(I+C_THREE)]
                T2=C_TWO*[I-1,I]+C_THREE
                RR=C_ONE/(Rh(I:I+1)*Rh(I+1:I+2))
                Nu=(C_ONE-(C_ONE+z22*Mu(I:I+1))*sn(I:I+1))
                Kappa=C_IONE*Rj(I-1:I)/(z22*Rj(I-1:I)-Rh(I-1:I))
                W=z22*T1*W*RR-C_IONE*(C_ONE-sn(I+2:I+3))*T1*RR&
                    &+T2*Nu*Xi(I:I+1)&
                    &+C_IONE*Mu(I:I+1)*sn(I:I+1)



                Kappa=C_IONE*Rj(I-1:I)/(z22*Rj(I-1:I)-Rh(I-1:I))
                Q=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[I-1,I])
                Q=Q*Kappa*Rh(I-1:I)*(C_ONE+[I-1,I])/z2+C_IONE*(C_ONE-sn(I:I+1))/z2

                RES(I-1:I)=W
                PRINT*,I,ABS(RES(I)/(Q(2)/z2)-C_ONE)

            ENDDO
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION SP_BESSEL_TAU(int_data,N) RESULT(RES)
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(1:N)
        COMPLEX(DP)::z22,W1(2),Kappa(2),T1(2),T2(2),RR(2),Nu1(2),Q(2),Nu2(2)
        COMPLEX(DP)::W(2),W2(2),T3(2),Kappa1(2),Kappa2(2)
        INTEGER::I
        ASSOCIATE(Rj=>int_data%sp_bessel%R2,Rh=>int_data%sp_hankel%R2,&
                &Mu=>int_data%sp_bessel%Mu,Xi=>int_data%Xi2,z2=>int_data%z2,&
                &sn=>int_data%sn,tn=>int_data%tn)

            z22=z2*z2
            W1=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[N-2,N-1])
            Kappa=C_IONE*Rj(N-2:N-1)/(z22*Rj(N-2:N-1)-Rh(N-2:N-1))
            T2=[N-2,N-1]+C_ONE
            W1=W1*Kappa*Rh(N-2:N-1)*T2/z22+C_IONE*(C_ONE-sn(N-1:N))/z22

            W2=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[N,N+1])
            Kappa=C_IONE*Rj(N:N+1)/(z22*Rj(N:N+1)-Rh(N:N+1))
            T2=[N-1,N]+C_ONE
            W2=W2*Kappa*T2/Rh(N-1:N)
            W=W1+W2
            RES(N-1:N)=W-C_IONE*Mu(N-1:N)*sn(N-1:N)

            DO I=N-2,2,-2
                T1=C_ONE-C_ONE/[I+C_ONE,I+C_TWO]
                T2=C_TWO*[I-1,I]+C_ONE
                T3=(C_TWO+C_ONE/[I+C_ONE,I+C_TWO])*(C_ONE+[I-1,I])
                RR=C_ONE/(Rh(I-1:I)*Rh(I:I+1))
                !                Nu=(C_ONE-(C_ONE+z22*Mu(I-1:I))*sn(I-1:I))

                Nu1=tn(I-1:I)-z2*z2*Mu(I-1:I)+z2*z2*tn(I-1:I)*Mu(I-1:I)
                Nu2=tn(I+1:I+2)-z2*z2*Mu(I+1:I+2)+z2*z2*tn(I+1:I+2)*Mu(I+1:I+2)

                Kappa=C_IONE*Rj(I:I+1)/(z22*Rj(I:I+1)-Rh(I:I+1))


                W=z22*T1*W*RR-C_IONE*(C_ONE-sn(I+1:I+2))*T1*RR&
                    &+T2*Nu1*Xi(I-1:I)&
                    !                    &+C_IONE*Mu(I-1:I)*sn(I-1:I)&
                &+T3*Kappa*Nu2/Rh(I-1:I)
                !&+T3*Kappa*(C_ONE-(C_ONE+z22*Mu(I+1:I+2))*sn(I+1:I+2))/Rh(I-1:I)

                !            W1=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[I-2,I-1])
                !            Kappa1=C_IONE*Rj(I-2:I-1)/(z22*Rj(I-2:I-1)-Rh(I-2:I-1))
                !            T2=[I-2,I-1]+C_ONE
                !            W1=W1*Kappa1*Rh(I-2:I-1)*T2/z22+C_IONE*(C_ONE-sn(I-1:I))/z22

                !            W2=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_INTERVAL0(int_data,[I,I+1])
                !            Kappa2=C_IONE*Rj(I:I+1)/(z22*Rj(I:I+1)-Rh(I:I+1))
                !            T2=[I-1,I]+C_ONE
                !            W2=W2*Kappa2*T2/Rh(I-1:I)
                !            Q=W1+W2


                RES(I-1:I)=W
                W=W+C_IONE*Mu(I-1:I)*sn(I-1:I)

            ENDDO
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION SP_HANKEL_TAU(int_data,N) RESULT(RES)
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(2:N)
        COMPLEX(DP)::W1(2),Kappa(2),T1(2),T2(2),RR(2),Nu1(2),Q(2),Nu2(2)
        COMPLEX(DP)::W(2),W2(2),T3(2),Kappa1(2),Kappa2(2),z12
        INTEGER::I
        ASSOCIATE(Rj=>int_data%sp_bessel%R1,Rh=>int_data%sp_hankel%R1,&
                &Mu=>int_data%sp_hankel%Mu,Xi=>int_data%Xi1,z2=>int_data%z2,sn=>int_data%sn,&
                &z1=>int_data%z1,tn=>int_data%tn)

            z12=z1*z1
            W1=GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_INTERVAL0(int_data,[2,3])
            Kappa=C_IONE*Rj(1:2)/(z12*Rj(1:2)-Rh(1:2))
            T2=[3,4]
            W1=W1*Kappa*Rj(2:3)*T2*sn(1)

            W2=GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_INTERVAL0(int_data,[4,5])
            !Kappa=C_IONE*Rj(3:4)/(z12*Rj(3:4)-Rh(3:4))
            Kappa=C_ONE/(z12*Rj(3:4)-Rh(3:4))
            T2=[4,5]
            W2=C_IONE*(W2*Kappa*T2+tn(4:5))/z1/z2!C_IONE*(C_ONE-sn(3:4))/z2/z2
            !W2=W2*Kappa*T2/z1/z2+C_IONE/z1/z2-C_IONE*sn(3:4)/z2/z2!C_IONE*(C_ONE-sn(3:4))/z2/z2
            W=W1+W2

            RES(3:4)=W-C_IONE*Mu(3:4)*sn(3:4)
            !            RES(3)=SP_HANKEL_TAU_3(z2,int_data%s)

            !            PRINT*,"TH:",RES(3),ABS(RES(3)/(W(1)-C_IONE*Mu(3)*sn(3))-C_ONE)


            !            W(1)=RES(3)+C_IONE*Mu(3)*sn(3)
            DO I=5,N-1,2
                T1=C_ONE+C_ONE/[I-C_ONE,I+C_ZERO]
                T2=C_TWO*[I,I+1]+C_ONE
                T3=(C_TWO-C_ONE/[I-C_ONE,I+C_ZERO])*([I,I+1])
                RR=Rj(I-2:I-1)*Rj(I-1:I)
                !Nu=(C_ONE-(C_ONE+z2*z2*Mu(I:I+1))*sn(I+1:I+2))
                Nu1=tn(I+1:I+2)-z2*z2*Mu(I:I+1)+z2*z2*tn(I+1:I+2)*Mu(I:I+1)
                Nu2=tn(I-1:I)-z2*z2*Mu(I-2:I-1)+z2*z2*tn(I-1:I)*Mu(I-2:I-1)

                Kappa=C_IONE*Rj(I-2:I-1)/(z12*Rj(I-2:I-1)-Rh(I-2:I-1))

                W=z12*T1*W*RR-C_IONE*(tn(I-1:I))*T1*RR*sn(1)&
                    &+T2*Nu1*Xi(I:I+1)*sn(1)&
                    !    &+C_IONE*Mu(I:I+1)*sn(I:I+1)&
                &+T3*Kappa*Nu2*Rj(I-1:I)*sn(1)

                RES(I:I+1)=W
                W=W+C_IONE*Mu(I:I+1)*sn(I:I+1)
            ENDDO
            !            RES(5)=SP_HANKEL_TAU_5(z2,int_data%s)
        ENDASSOCIATE
    ENDFUNCTION

    !###################################        HANKEL        ################################################!
    FUNCTION GENERATE_SP_HANKEL_INTEGRALS_MODIFIED(z,R,N,M) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N,M
        COMPLEX(DP)::RES(0:N,0:M)
        COMPLEX(DP)::F0(2)
        INTEGER::I
        RES=UNDEFINED
        RES(:,0)=GENERATE_SP_HANKEL_INTEGRALS_MODIFIED_0(z,R,N)
        IF (M==0) RETURN
        RES(:,1)=GENERATE_SP_HANKEL_INTEGRAL(z,RES(:,0),R,N)
        DO I=2,M
            RES(:,I)=GENERATE_SP_HANKEL_INTEGRAL(z,RES(:,I-1),R,I,N)
        ENDDO
    ENDFUNCTION


    FUNCTION INIT_SP_HANKEL_INTEGRAL_M(z,m) RESULT(RES)
        USE EXPONENTIONAL_INTEGRAL_MODULE
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::m
        COMPLEX(DP)::RES
        INCLUDE "include/Radial/hankels0.F90"
    ENDFUNCTION

    FUNCTION GENERATE_SP_HANKEL_INTEGRALS_MODIFIED_0(z,R,N) RESULT(RES) !\eqref{Integral_Hankel_Mod}  (32)
        COMPLEX(DP),INTENT(IN)::R(0:),z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::W(2),T(2),z2,Q(2),T2(2),RR(2)
        RES(0:1)=INIT_SP_HANKEL_INTEGRAL_MOD_01(z)
        W=INIT_SP_HANKEL_INTEGRAL_MOD_23(z)
        RES(2:3)=W
        z2=z*z
        DO I=4,N-1,2
            RR=R(I-2:I-1)*R(I-1:I)
            RR=C_ONE/RR
            T=[I*C_ONE,I+C_ONE]/[I+C_ONE,I+C_TWO]
            T2=[C_TWO*I-C_THREE,C_TWO*(I+1)-C_THREE]/[I-C_ONE,I*C_ONE]
            W=z2*T*RR*W-T2*T*RR
            RES(I:I+1)=W
        ENDDO
    CONTAINS

        FUNCTION INIT_SP_HANKEL_INTEGRAL_MOD_01(z) RESULT(RES)
            USE EXPONENTIONAL_INTEGRAL_MODULE
            COMPLEX(DP),INTENT(IN)::z
            COMPLEX(DP)::RES(0:1)
            RES(0)=C_ZERO
            RES(1)=(E1_SCALED(-C_IONE*z))/(z+C_IONE)/C_TWO/z
        ENDFUNCTION

        FUNCTION INIT_SP_HANKEL_INTEGRAL_MOD_23(z) RESULT(RES)
            USE EXPONENTIONAL_INTEGRAL_MODULE
            COMPLEX(DP),INTENT(IN)::z
            COMPLEX(DP)::RES(2:3)
            RES(2)=(C_TWO*C_IONE)/(C_IONE*z*z-C_THREE*z-C_THREE*C_IONE)/C_THREE
            RES(3)=((-C_THREE)*(z*E1_SCALED(-C_IONE*z)-C_THREE*z-C_THREE*C_IONE))&
                &/(8.0_DP*(z**3+6.0_DP*C_IONE*z**2-15.0_DP*z-15.0_DP*C_IONE))
        ENDFUNCTION
    ENDFUNCTION

    FUNCTION GENERATE_SP_HANKEL_INTEGRAL_1(z,F0,R,N) RESULT(RES) !\eqref{Integral_Fwd_k}  (33)
        COMPLEX(DP),INTENT(IN)::z,F0(0:),R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::W(2),T(2),zk,z2
        RES(0)=INIT_SP_HANKEL_INTEGRAL(z,1)
        z2=z*z
        DO I=1,N
            RES(I)=-C_ONE+(I+C_ONE)*(z2*F0(I-1)-(C_TWO-C_ONE/(I+C_ONE) ))/R(I-1)
        ENDDO
    ENDFUNCTION

    FUNCTION GENERATE_SP_HANKEL_INTEGRAL_K(z,F0,R,K,N) RESULT(RES) !\eqref{Integral_Fwd_k}  (33)
        COMPLEX(DP),INTENT(IN)::z,F0(0:),R(0:)
        INTEGER,INTENT(IN)::K,N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        COMPLEX(DP)::W(2),T(2),zk,z2
        RES(0)=INIT_SP_HANKEL_INTEGRAL(z,K)
        DO I=1,N
            RES(I)=-C_ONE+(I+K)*F0(I-1)/R(I-1)
        ENDDO
    ENDFUNCTION
    !------------------------------------------- HANKEL & BESSEL --------------------------------------------------------!

    FUNCTION SP_BESSEL_MULT_SP_HANKEL(jh0,Rj,Rh,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::jh0
        COMPLEX(DP),INTENT(IN)::Rj(0:),Rh(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)

        INTEGER::I
        RES(0)=jh0
        DO I=0,N-1
            RES(I+1)=RES(I)*Rj(I)*Rh(I)
        ENDDO
    ENDFUNCTION

    FUNCTION XI_MODIFIED(z,R_j,R_h,N) RESULT(RES)
        USE HORNER_SCHEME_MODULE
        COMPLEX(DP),INTENT(IN)::z,R_j(0:),R_h(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES(0:N)
        INCLUDE "include/Radial/Xi_CONST_ARRAYS_INC.F90"
        COMPLEX(DP)::Xi_A(SIZE(Xi_A0,1),SIZE(Xi_A0,2))
        COMPLEX(DP)::Xi_B(SIZE(Xi_B0,1),SIZE(Xi_B0,2))
        COMPLEX(DP)::A,B,T
        INTEGER::I
        RES(0)=UNDEFINED
        Xi_A=Xi_A0
        Xi_B=Xi_B0
        RES(1)=CALC_XI_1(z)
        DO I=2,N
            INCLUDE "include/Radial/Xi_FUNC_ARRAYS_INC.F90"
            T=C_ONE/(C_TWO*I-C_ONE)
            A=COMPUTE_POLYNOMIAL(Xi_A,T,z)
            B=COMPUTE_POLYNOMIAL(Xi_B,T,z)
            RES(I)=C_IONE*A/B
            RES(I)=RES(I)*z*z+XI_LIN_PART(I)
        ENDDO
    CONTAINS
        FUNCTION CALC_XI_1(z) RESULT(RES)
            COMPLEX(DP),INTENT(IN)::z
            COMPLEX(DP)::RES
            REAL(DP),PARAMETER::XI1_THRESHOLD=1e-1_DP
            COMPLEX(DP)::E
            INCLUDE "include/Radial/XI_1_INC.F90"
            IF (ABS(z)<XI1_THRESHOLD) THEN
                RES=COMPUTE_POLYNOMIAL(XI_1,z)
            ELSE
                E=EXP_Z(C_IONE*z)
                RES=z*(z*(C_TWO*C_IONE*z+C_THREE*(E+C_ONE))+6.0_DP*C_IONE*E)&
                    &-C_THREE*(E-C_ONE)
                RES=RES/6.0_DP/(z*z*z*z)
            ENDIF
        ENDFUNCTION

        FUNCTION XI_LIN_PART(n) RESULT(RES)
            INTEGER,INTENT(IN)::n
            COMPLEX(DP)::RES
            RES=-C_TWO/((C_TWO*n-C_ONE)*(C_TWO*n+C_ONE)*(C_TWO*n+C_THREE));
            RES=RES*C_IONE
        ENDFUNCTION
    ENDFUNCTION

    ELEMENTAL FUNCTION  CALC_DELTA_MU(int_data,n) RESULT(RES)
        TYPE (INTERVAL_DATA),INTENT(IN)::int_data
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::A,B,C,R
        ASSOCIATE(Rhx=>int_data%sp_hankel%R1(n),Rjy=>int_data%sp_bessel%R2(n),&
                ChiJ=>int_data%sp_bessel%Chi(n),ChiH=>int_data%sp_hankel%Chi(n),&
                &s=>int_data%s,z=>int_data%z2,z1=>int_data%z1,&
                &Rjx=>int_data%sp_bessel%R1(n),Muj=>int_data%sp_bessel%Mu(n))
            A = (s*(C_TWO*ChiJ*Rjy-ChiJ*Rjy*s)-ChiJ*Rjy)*z**2+s*(Rjy*s-C_TWO*Rjy)-&
                &ChiH*Rhx
            B = z**2*(z**2*((s*(Rjy*(ChiJ*Rjy+ChiH*ChiJ*Rhx)*s+Rjy*((-C_TWO*ChiJ*Rjy)-C_TWO*ChiH*ChiJ*Rhx))&
                &+Rjy*(ChiJ*Rjy+ChiH*ChiJ*Rhx))*z**2&
                &+s*((((-ChiJ)-ChiH)*Rhx-Rjy)*Rjy*s+Rjy*(C_TWO*Rjy+(C_TWO*ChiJ+C_TWO*ChiH)*Rhx))&
                &+(((-ChiJ)-ChiH)*Rhx-Rjy)*Rjy)+s*(Rhx*Rjy*s-C_TWO*Rhx*Rjy)+C_TWO*Rhx*Rjy+ChiH*Rhx**2)-Rhx**2
            C=z1**2*Rjx-Rhx
            R=A/B*C*(C_ONE+z*z*Muj)
        ENDASSOCIATE
        RES=R
    ENDFUNCTION

    !---------------------------------------------------------------------------------------------------------!
ENDMODULE

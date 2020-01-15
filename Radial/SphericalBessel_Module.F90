!Formulas from ../../Notes/green_1d_general.pdf
!Author=Mikhail Kruglyakov
MODULE SPHERICAL_BESSEL_MODULE
    USE PRECISION_CONTROL_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE DEBUG_UTILITIES
    IMPLICIT NONE
    PRIVATE
    REAL(DP),PRIVATE, PARAMETER::SQRT_PI=1.772453850905516027298167483341145182798_DP



    REAL(DP),PRIVATE,PARAMETER ::SP_BESSEL_RATIO_J_0_THRESHOLD=1e-7_DP
    INTEGER, PRIVATE,PARAMETER:: SP_BESSEL_RATIO_N_DEPTH=25
    INTEGER,PARAMETER::INVERT_FUNC_MAX_ORDER=100
    INTEGER,PRIVATE,PARAMETER::NEAR_FIELD_MAX_N=10000


    PUBLIC:: GENERATE_SP_BESSEL_RATIO_NRM, GENERATE_SP_HANKEL_RATIO_NRM
    PUBLIC:: SP_BESSEL_MU, SP_HANKEL_MU
CONTAINS


    !------------------------------------------------------------- Single site  PURE FUNCTIONs ------------------------------------!
    !###################################        BESSEL        ################################################!

    PURE FUNCTION GENERATE_SP_BESSEL_RATIO_NRM(z,N) RESULT(RES)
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

    PURE FUNCTION SP_BESSEL_RATIO_STEP_NRM(z,n,R) RESULT(RES) !provide R_{n} / z
        COMPLEX(DP),INTENT(IN)::z,R
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::q
        q=C_TWO*n+C_THREE-R*z*z
        RES=C_ONE/q
    ENDFUNCTION


    PURE FUNCTION INIT_SP_BESSEL_RATIO_NRM(z,N) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: z
        INTEGER,     INTENT(IN) :: N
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

    PURE FUNCTION INIT_SP_BESSEL_RATIO_FRACTION_NRM(z,N) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: z
        INTEGER,     INTENT(IN) :: N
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

    PURE FUNCTION GET_MODIFIED_R_BESSEL(z,R,N) RESULT(RES) !\eqref{R_j_mod}  (41)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES
        COMPLEX(DP)::T
        T=C_TWO*N+C_THREE
        RES=R(N+1)/T/(T-z*z*R(N+1))
    ENDFUNCTION

    !###################################        HANKEL        ################################################!

    PURE FUNCTION GENERATE_SP_HANKEL_RATIO_NRM(z,N) RESULT(RES)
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



    PURE FUNCTION SP_HANKEL_RATIO_STEP_NRM(z,n,R) RESULT(RES) !provide R_{n} * z
        COMPLEX(DP),INTENT(IN)::z,R
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::q,z2
        z2=z*z
        q=(C_TWO*n+C_ONE)
        RES=q-z2/R
    ENDFUNCTION

    PURE FUNCTION INIT_SP_HANKEL_1_RATIO_NRM(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        RES=C_ONE-C_IONE*z
    ENDFUNCTION


    PURE FUNCTION GET_MODIFIED_R_HANKEL(z,R,N) RESULT(RES) !\eqref{R_h_mod}  (42)
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES

        RES=-C_ONE/R(N-1)
    ENDFUNCTION
    !------------------------------------------------------------------------------------------------------------------------!
    PURE FUNCTION COMPUTE_M(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
!        COMPLEX(DP),INTENT(OUT),OPTIONAL::C(0:N)
        COMPLEX(DP)::RES

        INTEGER::I
        COMPLEX(DP)::S,R,z2
        z2=C_ONE/z/z
        S=z2
        R=S
!        IF (PRESENT(C)) THEN
!            C=C_ZERO
!            C(0)=C_ONE
!        ENDIF
        DO I=1,N
            S=S*z2*(N-I+C_ONE)*(N+I)*(C_TWO*I-C_ONE)/I/C_TWO
            R=R+S
            IF (ABS(S/R) <ACCURACY) THEN
                EXIT
            ENDIF
 !           IF (PRESENT(C)) C(I)=S/z2
        ENDDO
        RES=R
    ENDFUNCTION

    !------------------------------------- Two sites ratios        ---------------------------------------------------------------------------!

    !###################################        BESSEL        ################################################!
    PURE FUNCTION SP_BESSEL_MU(z,s,R1,R2,N) RESULT(RES) !\eqref{mu_j}  (36)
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
        PURE FUNCTION SP_BESSEL_MU_1(z,s) RESULT(RES)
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
#ifdef trap_errorneous
                IF (ABS(ES1) < SQRT(TINY(R_ONE))) ES1 = R_ZERO
                IF (ABS(ES) < SQRT(TINY(R_ONE))) ES = R_ZERO
#endif
                A=COMPUTE_POLYNOMIAL(Mu_1_U_NUM,ES,ES1,ss,z1)
                B=COMPUTE_POLYNOMIAL(Mu_1_U_DENOM,ES,ES1,ss,z1)
                RES=A/B
            ENDIF

        ENDFUNCTION
    ENDFUNCTION

    PURE FUNCTION SP_BESSEL_CHI(Rx,Ry,z,s,N) RESULT(RES) !\eqref{chi_j2}  (34)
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

    PURE FUNCTION INIT_SP_BESSEL_CHI(z,s,R1,R2,N) RESULT(RES)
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

    PURE FUNCTION INIT_SP_BESSEL_CHI_FRACTION(z,s,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN)::N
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
    PURE FUNCTION SP_HANKEL_MU(z,s,R1,R2,N) RESULT(RES) !\eqref{mu_h}  (37)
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

        PURE FUNCTION SP_HANKEL_MU_1(z,s) RESULT(RES)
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

    PURE FUNCTION SP_HANKEL_CHI(Rx,Ry,z,s,N) RESULT(RES) !\eqref{chi_j2}  (34)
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
        PURE FUNCTION SP_HANKEL_CHI0(z,s) RESULT(RES)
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
ENDMODULE

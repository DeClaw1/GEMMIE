!Formulas from ../../Notes/green_1d_general.pdf
!Author=Mikhail Kruglyakov
MODULE SPHERICAL_BESSEL_MODULE
!    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER :: SP  = SELECTED_REAL_KIND(5) 
#ifdef SINGLE
    INTEGER, PARAMETER :: DP  = SELECTED_REAL_KIND(5) 
    INTEGER, PARAMETER :: R_SIZE =4 
#else
#ifdef QUAD
    INTEGER, PARAMETER :: DP  = SELECTED_REAL_KIND(30) 
    INTEGER, PARAMETER :: R_SIZE =16 
#else
    INTEGER, PARAMETER :: DP  = SELECTED_REAL_KIND(15) 
    INTEGER, PARAMETER :: R_SIZE =8 
#endif
#endif
    
    REAL(DP), PARAMETER :: R_ONE =1.0_DP 

    REAL(DP), PARAMETER :: ACCURACY =EPSILON(R_ONE) 

    COMPLEX(DP), PARAMETER :: C_ZERO =(0.0_DP,0.0_DP) 
    COMPLEX(DP), PARAMETER :: C_ONE =(1.0_DP,0.0_DP) 
    COMPLEX(DP), PARAMETER :: C_IONE =(0.0_DP,1.0_DP) 
    COMPLEX(DP), PARAMETER :: C_TWO =(2.0_DP,0.0_DP) 
    COMPLEX(DP), PARAMETER :: C_THREE =(3.0_DP,0.0_DP) 

    REAL(DP), PRIVATE, PARAMETER :: SQRT_PI=1.772453850905516027298167483341145182798_DP



    REAL(DP), PRIVATE, PARAMETER ::SP_BESSEL_RATIO_J_0_THRESHOLD=1e-7_DP
    INTEGER, PRIVATE, PARAMETER :: SP_BESSEL_RATIO_N_DEPTH=30!25
    INTEGER, PARAMETER :: INVERT_FUNC_MAX_ORDER=100
    INTEGER, PRIVATE, PARAMETER :: NEAR_FIELD_MAX_N=10000


    PUBLIC:: GENERATE_SP_BESSEL_RATIO_NRM, GENERATE_SP_HANKEL_RATIO_NRM
CONTAINS


    !------------------------------------------------------------- Single site  PURE FUNCTIONs ------------------------------------!
    !###################################        BESSEL        ################################################!

    PURE FUNCTION GENERATE_SP_BESSEL_RATIO_NRM(z,N) RESULT(RES) !\eqref{R_j_nrm}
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

    PURE FUNCTION SP_BESSEL_RATIO_STEP_NRM(z,n,R) RESULT(RES) 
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
        INTEGER::I, M
        COMPLEX(DP)::R
        COMPLEX(DP)::H, M1, M2

        IF (ABS(z)<N) THEN 
            RES=INIT_SP_BESSEL_RATIO_FRACTION_NRM(z,N)
            RETURN
        ELSEIF (ABS(z)<NEAR_FIELD_MAX_N) THEN
            M=NINT(ABS(z))+1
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

    PURE FUNCTION GET_MODIFIED_R_BESSEL(z,R,N) RESULT(RES) 
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES
        COMPLEX(DP)::T
        T=C_TWO*N+C_THREE
        RES=R(N+1)/T/(T-z*z*R(N+1))
    ENDFUNCTION

    !###################################        HANKEL        ################################################!

    PURE FUNCTION GENERATE_SP_HANKEL_RATIO_NRM(z,N) RESULT(RES) !\eqref{R_h_nrm}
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


    PURE FUNCTION GET_MODIFIED_R_HANKEL(z,R,N) RESULT(RES) 
        COMPLEX(DP),INTENT(IN)::z,R(0:)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES

        RES=-C_ONE/R(N-1)
    ENDFUNCTION
    !------------------------------------------------------------------------------------------------------------------------!
    PURE FUNCTION COMPUTE_M(z,N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        INTEGER,INTENT(IN)::N
        COMPLEX(DP)::RES

        INTEGER::I
        COMPLEX(DP)::S,R,z2
        z2=C_ONE/z/z
        S=z2
        R=S
        DO I=1,N
            S=S*z2*(N-I+C_ONE)*(N+I)*(C_TWO*I-C_ONE)/I/C_TWO
            R=R+S
            IF (ABS(S/R) <ACCURACY) THEN
                EXIT
            ENDIF
        ENDDO
        RES=R
    ENDFUNCTION

ENDMODULE

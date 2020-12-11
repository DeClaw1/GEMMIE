MODULE  LEGENDRE_POLYNOMIALS

    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE
#ifdef __PGI
#define NO_QP
#endif
#ifndef NO_QP
    INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)
#endif

    INTERFACE GET_NEXT_DELTA_POL
        MODULE PROCEDURE GET_NEXT_DELTA_POL_DP
#ifndef QUAD
#ifndef NO_QP
        MODULE PROCEDURE GET_NEXT_DELTA_POL_QP
#endif
#endif
    ENDINTERFACE

    INTERFACE GET_NEXT_DER_POL
        MODULE PROCEDURE GET_NEXT_DER_POL_DP
#ifndef QUAD
#ifndef NO_QP
        MODULE PROCEDURE GET_NEXT_DER_POL_QP
#endif
#endif
    ENDINTERFACE
    
    INTERFACE COMPUTE_LEGENDRE_BASED_POLYNOMIAL
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_REAL
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_CMPLX
        MODULE PROCEDURE COMPUTE_LEG_EXPANSION_VECTOR

        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL1
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL2
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_VECTOR
    ENDINTERFACE

    INTERFACE COMPUTE_LEGENDRE_POLYNOMIALS
        MODULE PROCEDURE COMPUTE_LEGENDRE_POLYNOMIALS_FOR_INTERVAL_DP
        MODULE PROCEDURE COMPUTE_LEGENDRE_POLYNOMIALS_DP
    ENDINTERFACE
    

    INTERFACE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_DER2
        MODULE PROCEDURE COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE2
        MODULE PROCEDURE SUM_LEGENDRE_SERIES_DERIVATIVE
    ENDINTERFACE

    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL
    PUBLIC :: COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE
    PUBLIC :: COMPUTE_LEGENDRE_POLYNOMIALS
    PUBLIC :: GET_NEXT_DELTA_POL
    PUBLIC :: GET_NEXT_DER_POL
CONTAINS


    PURE    FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_REAL(A,x,x1,x2) RESULT(RES)
        REAL(DP),INTENT(IN)::A(0:)
        REAL(DP),INTENT(IN)::x,x1,x2
        REAL(DP)::RES
        REAL(DP)::y
        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(A,y)
    ENDFUNCTION

    PURE    FUNCTION COMPUTE_LEGENDRE_BASED_POLYNOMIAL_AT_INTERVAL_CMPLX(A,x,x1,x2) RESULT(RES)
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

    PURE FUNCTION COMPUTE_LEGENDRE_POLYNOMIALS_FOR_INTERVAL_DP(x, x1, x2, N) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(:)
        REAL(DP), INTENT(IN) :: x1, x2
        INTEGER, INTENT(IN) :: N
        REAL(DP) :: RES(SIZE(x), 0:N)
        REAL(DP) :: y(SIZE(x))

        y=R_TWO*(x-x1)/(x2-x1)-R_ONE
        RES=COMPUTE_LEGENDRE_POLYNOMIALS_DP(y, N)
    ENDFUNCTION

    PURE FUNCTION COMPUTE_LEGENDRE_POLYNOMIALS_DP(x, N) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(:)
        INTEGER, INTENT(IN) :: N
        REAL(DP) :: RES(SIZE(x), 0:N)
        INTEGER::I
        RES(:,0)=R_ONE
        IF (N==0) RETURN
        RES(:,1)=x
        DO I=2, N
            RES(:,I)=GET_NEXT_LEG_POL(I, x , RES(:,I-1), RES(:,I-2))
        ENDDO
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

#ifndef NO_QP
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
#endif
    ELEMENTAL   FUNCTION GET_NEXT_DER_POL_DP(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)
    ENDFUNCTION

#ifndef NO_QP
    ELEMENTAL   FUNCTION GET_NEXT_DER_POL_QP(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(QP),INTENT(IN)::P1,P2
        REAL(QP)::RES
        REAL(QP)::t
        REAL(QP),PARAMETER::R_ONE=1.0_QP
        REAL(QP),PARAMETER::R_TWO=2.0_QP
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)
    ENDFUNCTION
#endif
END MODULE  LEGENDRE_POLYNOMIALS

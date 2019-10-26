
PROGRAM TEST
    USE PRECISION_CONTROL_MODULE
    USE  LEGENDRE_POLYNOMIALS
    IMPLICIT NONE
    INTEGER, PARAMETER ::N=100
    INTEGER, PARAMETER ::M=1000000

    REAL(DP)::A(N), B(N), C(N)
    REAL(DP) :: X(N)
    INTEGER :: I ,J, K(N)
    CALL RANDOM_NUMBER(X)
    A=0
    B=0
    C=0
#define masked_forall
!#define double_calc2
    DO I=1, M
#ifdef masked_forall
            FORALL (J=1:N, X(J)<0.5d0) A(J)=A(J)+SIN(X(J)+A(J))
            FORALL (J=1:N, X(J)>=0.5d0) A(J)=A(J)+COS(X(J)+A(J))
#endif
#ifdef double_calc1
          FORALL (J=1:N)
                 A(J)=A(J)+SIN(X(J)+A(J))
                 B(J)=B(J)+COS(X(J)+B(J))
                 K(J)=INDICATOR(X(J),0.0_DP,0.5_DP)
                 C(J)=A(J)*K(J)+B(J)*(1-K(J))
          ENDFORALL
#endif
#ifdef double_calc2
         A=A+SIN(X+A)
         B=B+COS(X+B)
         K=INDICATOR(X,0.0_DP,0.5_DP)
         C=A*K+B*(1-K)
#endif
    ENDDO
#ifdef masked_forall
    C=A
#endif
            PRINT*, SUM(C)
          CONTAINS 
              ELEMENTAL FUNCTION INDICATOR(x,x1,x2) RESULT(RES)
                  REAL(DP), INTENT(IN)::x,x1,x2
                  INTEGER :: RES
                  RES=CEILING( DIM(x,x1)*DIM(x2,x1))  
              ENDFUNCTION
ENDPROGRAM

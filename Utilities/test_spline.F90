PROGRAM TEST_SP
    USE PRECISION_CONTROL_MODULE
    USE  SPLINE_MODULE
    USE LEGENDRE_POLYNOMIALS
    IMPLICIT NONE
    INTEGER, PARAMETER::N=500
    INTEGER, PARAMETER::K=10
    REAL(DP), PARAMETER::B_S=0.00001_DP
    COMPLEX(DP) ::F(0:K,N)
    REAL(DP):: TT(0:K-2,N)
    REAL(DP):: X(0:N),y,d
    REAL(DP) ::g=1.01_DP
    COMPLEX(DP) ::w1, w2, q1,q2
    INTEGER:: I
    X(0)=0d-10
    X(1)=1d-10
    DO I=2,N  
      X(I)=X(I-1)*g
    ENDDO
    CALL RANDOM_NUMBER(TT)
    F=0
    F(0:K-2,:)=TT
!      F(1,:)=1
      CALL RANDOM_NUMBER(y)
    F(K,1)=y
      CALL RANDOM_NUMBER(y)
    F(K,N)=y
    CALL FIT_BY_LEG_BASED_SPLINE(X,N,K,F)
    DO I=1,N-1
      y=X(I)!*(1-B_S)
      !w= COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE&
      w1= COMPUTE_LEGENDRE_BASED_POLYNOMIAL&
                    &(F(:,I),y,X(I-1),X(I))
      w2= COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE&
                    &(F(:,I),X(I),X(I-1),X(I))
      y=X(I)!*(1+B_S)
      q1= COMPUTE_LEGENDRE_BASED_POLYNOMIAL&
                    &(F(:,I+1),y,X(I),X(I+1))
      q2= COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE&
                    &(F(:,I+1),X(I),X(I),X(I+1))
      PRINT*, y, abs(q1/w1-1.0_DP), abs(q2/w2-1.0_DP)
    ENDDO  
ENDPROGRAM

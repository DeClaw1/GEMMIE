
!File=COMPUTE_TAYLOR_Module.F90
!Author=kruglyakovms
!Created=Thu 29 Aug 2019 10:38:27 PM CEST
!Last Modified=Thu 29 Aug 2019 10:38:27 PM CEST
MODULE  COMPUTE_TAYLOR_Module
IMPLICIT NONE
CONTAINS
      SUBROUTINE COMPUTE_POLYNOMIAL_TAYLOR(A,N,x,F,P)
          INTEGER,PARAMETER::DP=8
          REAL(DP),INTENT(IN)::A(0:)
          INTEGER,INTENT(IN)::N
          REAL(DP),INTENT(IN)::x,F
          REAL(DP),INTENT(OUT)::P
          INTEGER::I,M
          REAL(DP)::S,y
          M=UBOUND(A,1)
          P=A(M)
          y=1.0_DP
          DO I=M-1,0,-2
              y=y*x
              s=y*A(I)
              IF (I>0) THEN
                  y=y*x
                  s=s+y*A(I-1)
              ENDIF
              P=P+s
              IF (ABS(s/P)<EPSILON(s)**2 .AND.&
                 ABS(s)>TINY(s)*10 .AND. ABS(P)>TINY(P)*10) EXIT
          ENDDO
          P=P*F
      ENDSUBROUTINE


      SUBROUTINE COMPUTE_POLYNOMIAL_FAST(A,N,x,F,P)
          USE CALCULATE_POLYNOMIAL_MODULE
          INTEGER,PARAMETER::DP=8
          REAL(DP),INTENT(IN)::A(0:)
          INTEGER,INTENT(IN)::N
          REAL(DP),INTENT(IN)::x,F
          REAL(DP),INTENT(OUT)::P
          REAL(DP)::C
          INTEGER :: Nmax
          Nmax=MAXLOC(ABS(A),1)-1
          Nmax=-1
          IF (ABS(x) <1.0_DP) THEN
              CALL COMPUTE_POLYNOMIAL_TAYLOR(A,N,x,F,P)
          ELSE
              C=0.0_DP
              CALL COMPUTE_POLYNOMIAL_MULT_FUNC_NEUMAR(A, N, x, F, P, C)
          ENDIF
      ENDSUBROUTINE
  ENDMODULE


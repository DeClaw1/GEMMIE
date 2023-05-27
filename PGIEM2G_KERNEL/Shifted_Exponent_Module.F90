MODULE  SHIFTED_EXPONENT_MODULE
    IMPLICIT NONE
    PRIVATE
    INTEGER,PARAMETER::DP=SELECTED_REAL_KIND(15)
    INTEGER,PARAMETER::QP=SELECTED_REAL_KIND(30)
      REAL(DP),PARAMETER::R_ONE=1.0_DP
      REAL(DP),PARAMETER::R_TWO=2.0_DP
      REAL(DP),PARAMETER::R_THREE=3.0_DP

!    REAL(DP),PARAMETER::SHIFTED_EXP_THRESHOLD=0.25_DP
    REAL(DP),PARAMETER::ACCURACY=EPSILON(R_ONE)

      INTERFACE SHIFTED_EXP
          MODULE PROCEDURE SHIFTED_EXP_CMPX1
          MODULE PROCEDURE SHIFTED_EXP_REAL1
          MODULE PROCEDURE SHIFTED_EXP_CMPX2
          MODULE PROCEDURE SHIFTED_EXP_REAL2
      ENDINTERFACE

      INTERFACE SHIFTED_ERF
          MODULE PROCEDURE SHIFTED_ERF1
      ENDINTERFACE

    PUBLIC:: SHIFTED_EXP
    PUBLIC:: SHIFTED_ERF
CONTAINS
    ELEMENTAL FUNCTION SHIFTED_EXP_CMPX1(x,n) RESULT(RES)
      COMPLEX(DP),INTENT(IN)::x
      INTEGER,INTENT(IN)::n
      COMPLEX(DP)::RES
      INTEGER::I
      COMPLEX(DP)::s,y,a,e
      IF (ABS(x) < n+1 ) THEN
          s=CMPLX(1.0_DP,KIND=DP)
          y=s
          I=n+1
          DO
              I=I+1
              y=y*x/I
              s=s+y
              IF (ABS(y/s)<ACCURACY) EXIT
          ENDDO
      ELSE
          y=1.0_DP/x
          s=CMPLX(0.0_DP,KIND=DP)
          a=CMPLX(1.0_DP,KIND=DP)
          DO I=n+1,2,-1
              a=a*I*y
              s=s+a
          ENDDO
          e=EXP(x)
          a=a*(1.0_DP-e)*y
          s=s+a
          s=-s
      ENDIF
      RES=s
  ENDFUNCTION

    ELEMENTAL FUNCTION SHIFTED_EXP_REAL1(x,n) RESULT(RES)
      REAL(DP),INTENT(IN)::x
      INTEGER,INTENT(IN)::n
      REAL(DP)::RES
      INTEGER::I
      REAL(DP)::s,y,a,e
      IF (ABS(x) < n+1 ) THEN
          s=1.0_DP
          y=s
          I=n+1
          DO
              I=I+1
              y=y*x/I
              s=s+y
              IF (ABS(y/s)<ACCURACY) EXIT
          ENDDO
      ELSE
          y=1.0_DP/x
          s=0.0_DP
          a=1.0_DP
          DO I=n+1,2,-1
              a=a*I*y
              s=s+a
          ENDDO
          e=EXP(x)
          a=a*(1.0_DP-e)*y
          s=s+a
          s=-s
      ENDIF
      RES=s
  ENDFUNCTION

    ELEMENTAL FUNCTION SHIFTED_EXP_CMPX2(x,e,n) RESULT(RES)
      COMPLEX(DP),INTENT(IN)::x,e
      INTEGER,INTENT(IN)::n
      COMPLEX(DP)::RES
      INTEGER::I
      COMPLEX(DP)::s,y,a
      IF (ABS(x) < n+1 ) THEN
          s=CMPLX(1.0_DP,KIND=DP)
          y=s
          I=n+1
          DO
              I=I+1
              y=y*x/I
              s=s+y
              IF (ABS(y/s)<ACCURACY) EXIT
          ENDDO
      ELSE
          y=1.0_DP/x
          s=CMPLX(0.0_DP,KIND=DP)
          a=CMPLX(1.0_DP,KIND=DP)
          DO I=n+1,2,-1
              a=a*I*y
              s=s+a
          ENDDO
          a=a*(1.0_DP-e)*y
          s=s+a
          s=-s
      ENDIF
      RES=s
  ENDFUNCTION

    ELEMENTAL FUNCTION SHIFTED_EXP_REAL2(x,e,n) RESULT(RES)
      REAL(DP),INTENT(IN)::x,e
      INTEGER,INTENT(IN)::n
      REAL(DP)::RES
      INTEGER::I
      REAL(DP)::s,y,a
      IF (ABS(x) < n+1 ) THEN
          s=1.0_DP
          y=s
          I=n+1
          DO
              I=I+1
              y=y*x/I
              s=s+y
              IF (ABS(y/s)<ACCURACY) EXIT
          ENDDO
      ELSE
          y=1.0_DP/x
          s=0.0_DP
          a=1.0_DP
          DO I=n+1,2,-1
              a=a*I*y
              s=s+a
          ENDDO
          a=a*(1.0_DP-e)*y
          s=s+a
          s=-s
      ENDIF
      RES=s
  ENDFUNCTION

  ELEMENTAL FUNCTION SHIFTED_ERF1(x,n) RESULT(RES)
      REAL(DP),INTENT(IN)::x
      INTEGER,INTENT(IN)::n
      REAL(DP)::RES
      REAL(DP),PARAMETER::SQPI2=8.862269254527580136490837416705725913988e-1_DP
      INTEGER::I
      REAL(DP)::s,y,a,e,x2,p,u
      x2=x**2
      IF (ABS(x2) < (n+1) ) THEN
          s=1.0_DP
          y=s
          I=n+1
          DO
              I=I+1
              y=-y*x2/I/(R_TWO*I+R_ONE)*(R_TWO*I-R_ONE)
              s=s+y
              IF (ABS(y/s)<ACCURACY) EXIT
          ENDDO
          
      ELSE
          x2=1.0_DP/x2
          s=0.0_DP
          y=1.0_DP
          DO I=n+1,2,-1
              y=-y*x2*I*(R_TWO*I+R_ONE)/(R_TWO*I-R_ONE)
              s=s+y
          ENDDO
          e=ERF(x)*SQPI2
          y=-y*x2*(R_ONE-e/x)*R_THREE
          s=s+y
          s=-s
      ENDIF
      RES=s
  ENDFUNCTION


ENDMODULE  SHIFTED_EXPONENT_MODULE

MODULE  SPLINE_MODULE
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE
    INTERFACE FIT_BY_LEG_BASED_SPLINE
        MODULE PROCEDURE CREATE_LEG_BASED_SPLINE_3RD_ORDER_CMPLX
        MODULE PROCEDURE CREATE_LEG_BASED_SPLINE_2
        MODULE PROCEDURE CREATE_LEG_BASED_SPLINE_HIGH_ORDER_CMPLX
        MODULE PROCEDURE CREATE_LEG_BASED_SPLINE_3RD_ORDER_REAL
        MODULE PROCEDURE CREATE_LEG_BASED_SPLINE_HIGH_ORDER_REAL
    ENDINTERFACE
    PUBLIC :: FIT_BY_LEG_BASED_SPLINE

    PUBLIC :: CREATE_APPROX_SPLINE

CONTAINS
    SUBROUTINE CREATE_LEG_BASED_SPLINE_2(X,N,L,F,dir)
        INTEGER,INTENT(IN)::N,L
        REAL(DP),INTENT(IN)::X(0:N)
        COMPLEX(DP),INTENT(INOUT)::F(0:L, N)
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP)::F1(0:L, N )
        REAL(DP) :: X1(0:N)
        IF (dir==1) THEN
            IF (L==3) THEN 
                CALL FIT_BY_LEG_BASED_SPLINE(X, N, F)
            ELSE
                CALL FIT_BY_LEG_BASED_SPLINE(X, N, L, F)
            ENDIF
        ELSEIF( dir==-1) THEN
            X1=X(N:0:-1)
            F1=F(:,N:1:-1)
            IF (L==3) THEN 
                CALL FIT_BY_LEG_BASED_SPLINE(X1, N, F1)
            ELSE
                CALL FIT_BY_LEG_BASED_SPLINE(X1, N, L, F1)
            ENDIF
            F=F1(:,N:1:-1)
        ELSE
            STOP 22
        ENDIF

    ENDSUBROUTINE   

    SUBROUTINE CREATE_APPROX_SPLINE(X, F, L)
        INTEGER,INTENT(IN)::L
        REAL(DP),INTENT(IN)::X(0:)
        COMPLEX(DP),INTENT(INOUT)::F(0:, 1:)
        COMPLEX(DP)::TMP(0:ABS(L), SIZE(F,2) )
        INTEGER ::N, I, J, L1
        N=SIZE(F,2)
        SELECT CASE(L)
        CASE  (0) 
            RETURN
        CASE (-1)
            F(2:,:)=C_ZERO
            RETURN
        CASE(-5)
            CALL CREATE_APPROX_SPLINE_5_4_1(X, N, F, TMP)
        CASE(2)
            CALL CREATE_APPROX_SPLINE_2_1_1(X, N, F, TMP)
        CASE(3)
            !CALL CREATE_APPROX_SPLINE_3_2_SOBOLEV2(X, N, F, TMP)
            CALL CREATE_APPROX_SPLINE_3_2_SOBOLEV_R(X, N, F, TMP)
        CASE(5)
            CALL CREATE_APPROX_SPLINE_5_4_3(X, N, F, TMP)
        CASE DEFAULT
            STOP 10
        ENDSELECT
        L1=ABS(L)
        DO I=1,N
            F(L1+1:,I)=C_ZERO
        ENDDO
        DO I=1,N
            DO J=0, L1
                F(J,I)=TMP(J,I)
            ENDDO
        ENDDO
    ENDSUBROUTINE  

    SUBROUTINE CREATE_LEG_BASED_SPLINE_3RD_ORDER_CMPLX(X,N,F)
        EXTERNAL ZGBSV
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::X(0:N)
        COMPLEX(DP),INTENT(INOUT)::F(1:4,N)
        COMPLEX(DP)::AB(7,2*N),B(2*N)
        COMPLEX(DP),PARAMETER::ODD_COL(7)=[0.0_DP,0.0_DP, 0.0_DP,  -1.0_DP,   17.0_Dp, 1.0_DP, 3.0_DP ]
        COMPLEX(DP),PARAMETER::EVEN_COL(7)=[0.0_DP,0.0_DP, 1.0_DP,  17.0_DP,   1.0_Dp, 6.0_DP, 0.0_DP ]
        INTEGER::I,K,N2
        REAL(DP)::g
        INTEGER::IPIV(2*N),INFO
        AB=0.0_DP
        K=0
        N2=2*N

        AB(5,1)=0.0_DP
        AB(6,1)=1.0_DP
        AB(7,1)=3.0_DP

        AB(4,2)=1.0_DP
        AB(5,2)=1.0_DP
        AB(6,2)=6.0_DP


        DO I=1,N-2 
            g=(X(I)-X(I-1))/(X(I+1)-X(I))
            AB(:,2*I+1)=ODD_COL
            AB(5,2*I+1)=3.0_DP*g
            AB(:,2*I+2)=EVEN_COL
            AB(4,2*I+2)=-6.0_DP*g

            B(2*I)=F(1,I+1)-F(1,I)-F(2,I+1)-F(2,I)
            B(2*I+1)=F(2,I+1)*g-F(2,I)
        ENDDO

        g=(X(N-1)-X(N-2))/(X(N)-X(N-1))

        AB(3,2*N-1)=0.0_DP
        AB(4,2*N-1)=-1.0_DP
        AB(5,2*N-1)=3.0_DP*g
        AB(6,2*N-1)=0.0_DP

        AB(3,2*N)=1.0_DP
        AB(4,2*N)=-6.0_DP*g
        AB(5,2*N)=1.0_DP

        B(2*N-2)=F(1,N)-F(1,N-1)-F(2,N)-F(2,N-1)
        B(2*N-1)=F(2,N)*g-F(2,N-1)


        B(1)=F(4,1)
        B(N2)=F(4,N)

        CALL ZGBSV(N2, 2, 2, 1, AB, 7, IPIV, B, N2, info)

        F(3,:)=B(1:N2:2)
        F(4,:)=B(2:N2:2)
    ENDSUBROUTINE

    SUBROUTINE CREATE_LEG_BASED_SPLINE_HIGH_ORDER_CMPLX(X,N,L,F)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN)::N, L
        REAL(DP), INTENT(IN)::X(0:N)
        COMPLEX(DP), INTENT(INOUT)::F(0:L,N)
        COMPLEX(DP) :: A(2*N,2*N), B(2*N)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( 2*N ), INFO
        COMPLEX(DP)::ODD_ROW(4)
        COMPLEX(DP)::EVEN_ROW(4)
        COMPLEX(DP)::s,s1,s2
        REAL(DP)::g, w, w_m
        w_m=R_ONE
        IF (MODULO(L,2)==0) w_m=-R_ONE
        s=L
        ODD_ROW=C_ZERO
        s1=s*(s-R_ONE)/R_TWO
        s2=s*(s+R_ONE)/R_TWO
        ODD_ROW(1)=s1
        ODD_ROW(2)=s2
        EVEN_ROW=[1.0_DP,1.0_DP,-w_m, w_m]
        A=C_ZERO
        B=C_ZERO
        K=0
        N2=2*N
        DO I=1,N-1
            g=(X(I)-X(I-1))/(X(I+1)-X(I))
            A(2*I,K+1:K+4)=EVEN_ROW
            A(2*I+1,K+1:K+4)=ODD_ROW
            A(2*I+1,K+3)=s1*g*w_m
            A(2*I+1,K+4)=-s2*g*w_m
            K=K+2
        ENDDO
        A(1,2)=1.0_DP
        A(N2,N2)=1.0_DP

        B(1)=F(L,1)
        DO I=1,N-1
            g=(X(I)-X(I-1))/(X(I+1)-X(I))
            w=R_ONE
            DO J=0, L-2
                B(2*I)=B(2*I)+w*F(J,I+1)-F(J,I)
                w=-w
            ENDDO
            w=R_ONE
            DO J=1, L-2
                B(2*I+1)=B(2*I+1)+(w*F(J,I+1)*g-F(J,I))*&
                    J*(J+1)/R_TWO
                w=-w
            ENDDO

        ENDDO
        B(N2)=F(L,N)
        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)
        F(L-1,:)=B(1:N2:2)
        F(L,:)=B(2:N2:2)
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_0(Y,N,C,F)
        INTEGER, PARAMETER :: P_max=3
        INTEGER, PARAMETER :: S_max=2
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        A=C_ZERO
        AB=C_ZERO
        B=C_ZERO

        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'inv_spline_main_3_2_0.inc'


        INCLUDE 'inv_spline_cont_3_2_0.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE



    SUBROUTINE CREATE_APPROX_SPLINE_1(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=3
        INTEGER, PARAMETER :: S_max=2
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        A=C_ZERO
        AB=C_ZERO
        B=C_ZERO

        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'inv_spline_main_3_2_1.inc'


        INCLUDE 'inv_spline_cont_3_2_1.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_3_2_SOBOLEV(Y,N,C,F)
        EXTERNAL ZGESV, DGESV
        INTEGER, PARAMETER :: P_max=3
        INTEGER, PARAMETER :: S_max=2
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        REAL(DP) :: ALPHA
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        AB=C_ZERO
        B=C_ZERO
        !ALPHA=1d35
        ALPHA=R_ZERO!(ABS(C(1,1)))/1e10_DP
        !PRINT*, "ALPHA=", ALPHA
        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)
#define old

#ifdef old
        INCLUDE 'sobolev_spline_main_3_2_1.inc'
        INCLUDE 'sobolev_spline_cont_3_2_1.inc'
#else
        INCLUDE 'sobolev_spline2_main_3_2_1.inc'
        INCLUDE 'sobolev_spline2_cont_3_2_1.inc'
#endif
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        !        CALL SOLVE_BANDED_SYSTEM(M, 2*M, AB, B)
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
#ifndef old
        F(0,:)=F(0,:)*C(0,1:N)
        DO I=1,P_max
            F(I,:)=F(I,:)*C(1,1:N)
        ENDDO
#endif
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_3_2_SOBOLEV_R(Y,N, CZ,F)
        EXTERNAL ZGESV, DGESV
        INTEGER, PARAMETER :: P_max=3
        INTEGER, PARAMETER :: S_max=2
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: CZ(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        REAL(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        REAL(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        REAL(DP) :: C(0:UBOUND(CZ,1),1:UBOUND(CZ,2))
        !COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        REAL(DP) :: ALPHA
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        AB=R_ZERO
        B=R_ZERO
        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)

        C=REAL(CZ, DP)
        INCLUDE 'sobolev_spline_main_3_2_1.inc'
        INCLUDE 'sobolev_spline_cont_3_2_1.inc'

        CALL DGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=CMPLX(B(J:J+P_max),DP)
            J=J+P_max+S_max+2
        ENDDO

        AB=R_ZERO
        B=R_ZERO


        ALPHA=1d2

        C=AIMAG(CZ)
        INCLUDE 'sobolev_spline_main_3_2_1.inc'
        INCLUDE 'sobolev_spline_cont_3_2_1.inc'

        CALL DGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=F(:,I)+B(J:J+P_max)*C_IONE
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_3_2_SOBOLEV2(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=3
        INTEGER, PARAMETER :: S_max=2
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        REAL(DP) :: ALPHA
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        M=P_max+S_max+1
        N2=SIZE(B)
        !ALPHA=0d0!1d35!!
        ALPHA=SQRT(ABS(F(1,1)))
        DO I=1, N2
            AB(:,I)=C_ZERO
            B(I)=C_ZERO
        ENDDO
        DO I=0, N-1
            g(I)=R_ONE-Y(I)/Y(I+1)
        ENDDO

        INCLUDE 'sobolev_spline3_main_3_2_1.inc'
        INCLUDE 'sobolev_spline3_cont_3_2_1.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO

        F(0,:)=F(0,:)*C(0,1:N)
        DO I=1,P_max
            F(I,:)=F(I,:)*C(1,1:N)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_2_1_1(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=2
        INTEGER, PARAMETER :: S_max=1
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        REAL(DP) :: ALPHA
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        A=C_ZERO
        AB=C_ZERO
        B=C_ZERO
        ALPHA=ABS(C(1,1))
        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'sobolev_spline3_main_2_1_1.inc'
        INCLUDE 'sobolev_spline3_cont_2_1_1.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO

        F(0,:)=F(0,:)*C(0,1:N)
        DO I=1,P_max
            F(I,:)=F(I,:)*C(1,1:N)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_5_4_1(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=5
        INTEGER, PARAMETER :: S_max=4
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        REAL(DP) :: ALPHA
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        AB=C_ZERO
        B=C_ZERO
        ALPHA=0d0
        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'sobolev_spline3_main_5_4_1.inc'
        INCLUDE 'sobolev_spline3_cont_5_4_1.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO

        F(0,:)=F(0,:)*C(0,1:N)
        DO I=1,P_max
            F(I,:)=F(I,:)*C(1,1:N)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_5_4_3(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=5
        INTEGER, PARAMETER :: S_max=4
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_max+S_max+1)+1,SIZE(B))
        COMPLEX(DP) ::  B1(SIZE(B))
        REAL(DP) ::g(0:N-1)
        REAL(DP) :: ALPHA
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        A=C_ZERO
        AB=C_ZERO
        B=C_ZERO
        ALPHA=0d0!1d35
        M=P_max+S_max+1

        N2=SIZE(B)

        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'sobolev_spline3_main_5_4_3.inc'
        INCLUDE 'sobolev_spline3_cont_5_4_3.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO

        DO I=0, 3
            F(I,:)=F(I,:)*C(I,1:N)
        ENDDO
        DO I=4,P_max
            F(I,:)=F(I,:)*C(3,1:N)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CREATE_LEG_BASED_SPLINE_3RD_ORDER_REAL(X,N,F)
        EXTERNAL DGBSV
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::X(0:N)
        REAL(DP),INTENT(INOUT)::F(1:4,N)
        REAL(DP)::AB(7,2*N),B(2*N)
        REAL(DP),PARAMETER::ODD_COL(7)=[0.0_DP,0.0_DP, 0.0_DP,  -1.0_DP,   17.0_Dp, 1.0_DP, 3.0_DP ]
        REAL(DP),PARAMETER::EVEN_COL(7)=[0.0_DP,0.0_DP, 1.0_DP,  17.0_DP,   1.0_Dp, 6.0_DP, 0.0_DP ]
        INTEGER::I,K,N2
        REAL(DP)::g
        INTEGER::IPIV(2*N),INFO
        AB=0.0_DP
        K=0
        N2=2*N

        AB(5,1)=0.0_DP
        AB(6,1)=1.0_DP
        AB(7,1)=3.0_DP

        AB(4,2)=1.0_DP
        AB(5,2)=1.0_DP
        AB(6,2)=6.0_DP


        DO I=1,N-2 
            g=(X(I)-X(I-1))/(X(I+1)-X(I))
            AB(:,2*I+1)=ODD_COL
            AB(5,2*I+1)=3.0_DP*g
            AB(:,2*I+2)=EVEN_COL
            AB(4,2*I+2)=-6.0_DP*g

            B(2*I)=F(1,I+1)-F(1,I)-F(2,I+1)-F(2,I)
            B(2*I+1)=F(2,I+1)*g-F(2,I)
        ENDDO

        g=(X(N-1)-X(N-2))/(X(N)-X(N-1))

        AB(3,2*N-1)=0.0_DP
        AB(4,2*N-1)=-1.0_DP
        AB(5,2*N-1)=3.0_DP*g
        AB(6,2*N-1)=0.0_DP

        AB(3,2*N)=1.0_DP
        AB(4,2*N)=-6.0_DP*g
        AB(5,2*N)=1.0_DP

        B(2*N-2)=F(1,N)-F(1,N-1)-F(2,N)-F(2,N-1)
        B(2*N-1)=F(2,N)*g-F(2,N-1)


        B(1)=F(4,1)
        B(N2)=F(4,N)

        CALL DGBSV(N2, 2, 2, 1, AB, 7, IPIV, B, N2, info)

        F(3,:)=B(1:N2:2)
        F(4,:)=B(2:N2:2)
    ENDSUBROUTINE

    SUBROUTINE CREATE_LEG_BASED_SPLINE_HIGH_ORDER_REAL(X,N,L,F)
        EXTERNAL DGESV
        INTEGER, INTENT(IN)::N, L
        REAL(DP), INTENT(IN)::X(0:N)
        REAL(DP), INTENT(INOUT)::F(0:L,N)
        REAL(DP) :: A(2*N,2*N), B(2*N)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( 2*N ), INFO
        REAL(DP)::ODD_ROW(4)
        REAL(DP)::EVEN_ROW(4)
        REAL(DP)::s,s1,s2
        REAL(DP)::g, w, w_m
        w_m=R_ONE
        IF (MODULO(L,2)==0) w_m=-R_ONE
        s=L
        ODD_ROW=C_ZERO
        s1=s*(s-R_ONE)/R_TWO
        s2=s*(s+R_ONE)/R_TWO
        ODD_ROW(1)=s1
        ODD_ROW(2)=s2
        EVEN_ROW=[1.0_DP,1.0_DP,-w_m, w_m]
        A=C_ZERO
        B=C_ZERO
        K=0
        N2=2*N
        DO I=1,N-1
            g=(X(I)-X(I-1))/(X(I+1)-X(I))
            A(2*I,K+1:K+4)=EVEN_ROW
            A(2*I+1,K+1:K+4)=ODD_ROW
            A(2*I+1,K+3)=s1*g*w_m
            A(2*I+1,K+4)=-s2*g*w_m
            K=K+2
        ENDDO
        A(1,2)=1.0_DP
        A(N2,N2)=1.0_DP

        B(1)=F(L,1)
        DO I=1,N-1
            g=(X(I)-X(I-1))/(X(I+1)-X(I))
            w=R_ONE
            DO J=0, L-2
                B(2*I)=B(2*I)+w*F(J,I+1)-F(J,I)
                w=-w
            ENDDO
            w=R_ONE
            DO J=1, L-2
                B(2*I+1)=B(2*I+1)+(w*F(J,I+1)*g-F(J,I))*&
                    J*(J+1)/R_TWO
                w=-w
            ENDDO

        ENDDO
        B(N2)=F(L,N)
        CALL DGESV (N2,1,A,N2,IPIV,B,N2,INFO)
        F(L-1,:)=B(1:N2:2)
        F(L,:)=B(2:N2:2)
    ENDSUBROUTINE


    ! Resulting polynomials are stored  as ones in local Legendre basis
    FUNCTION CREATE_SPLINE(xi,yi,bctype,bcval) RESULT(RES)
        EXTERNAL ZGESV,ZGBSV 
        ! Returns parameters c defining cubic spline interpolating x-y data xi, yi, with
        ! boundary conditions specified by bcytpe, bcvals
        REAL(DP), INTENT(IN):: xi(1:)        ! x values of data
        COMPLEX(DP), INTENT(IN):: yi(1:)        ! y values of data
        INTEGER, INTENT(IN):: bctype(2)     ! type of boundary condition at each end:
        ! bctype(1) = type at left end, bctype(2) = type at right end.
        ! 1 = specified 2nd derivative, 2 = 2nd derivative consistent with interpolating cubic.
        COMPLEX(DP), INTENT(IN):: bcval(2)     ! boundary condition values at each end:
        ! bcval(1) = value at left end, bcval(2) = value at right end
        COMPLEX(DP)  ::  RES (0:3,1:SIZE(xi)-1)     ! parameters defining spline: c(i,j) = ith parameter of jth
        ! spline polynomial, p_j = sum_{i=1}^4 c(i,j) (x-c(0,j))^(i-1), j = 1..n-1, n = # of data pts.
        ! dimensions: c(0:4,1:n-1)
        COMPLEX(DP) :: As(5,2*size(RES,2))            ! spline eq. matrix -- LAPACK band form
        COMPLEX(DP) :: bs(2*size(RES,2))               ! spline eq. rhs vector
        COMPLEX(DP) :: cs(2*size(RES,2))               ! spline eq. solution vector
        REAL(DP)    :: hi(size(RES,2))                 ! spline intervals
        COMPLEX(DP) :: Ae(4,4)                       ! end-cubic eq. matrix
        COMPLEX(DP) :: be(4)                         ! end-cubic eq. rhs vector
        COMPLEX(DP) :: ce(4)                         ! end-cubic eq. solution vector
        COMPLEX(DP) :: xe(4),ye(4)                   ! x,y values at ends
        COMPLEX(DP) :: d2p1,d2pn                     ! 2nd derivatives at ends
        REAL(DP)    :: x0                            ! expansion center
        COMPLEX(DP)     :: c1,c2,c3,c4                  ! expansion coefficients
        INTEGER     :: N                                    ! number of data points
        INTEGER     ::  I,J,I2
        ! LAPACK VARIABLES
        INTEGER     :: IPIV(4),IPIV2(2*SIZE(RES,2))
        COMPLEX(DP) :: BEMAT(4,1),BMAT(2*SIZE(RES,2),1)
        INTEGER     :: INFO

        ! check input parameters
        !if (bctype(1) < 1 .or. bctype(1) > 2) call stop_error("spline3pars error: bctype /= 1 or 2.")
        !if (bctype(2) < 1 .or. bctype(2) > 2) call stop_error("spline3pars error: bctype /= 1 or 2.")
        !if (size(c,1) /= 5) call stop_error("spline3pars error: size(c,1) /= 5.")
        !if (size(c,2) /= size(xi)-1) call stop_error("spline3pars error: size(c,2) /= size(xi)-1.")
        !if (size(xi) /= size(yi)) call stop_error("spline3pars error: size(xi) /= size(yi)")

        ! To get rid of compiler warnings:
        d2p1 = 0
        d2pn = 0

        ! initializations
        N=SIZE(xi)
        DO I=1,N-1
            hi(I)=xi(I+1)-xi(I)
        END DO

#ifdef use_interpolation_in_spline
        ! compute interpolating-cubic 2nd derivs at ends, if required
        ! left end
        IF (bctype(1)==2) THEN
            !           if (n < 4) call stop_error("spline3pars error: n < 4")
            xe=xi(1:4)
            ye=yi(1:4)
            x0=xe(1) ! center at end
            DO I=1,4
                DO J=1,4
                    Ae(I,J) = (xe(I)-X0)**(J-1)
                END DO
            END DO
            Ae(:,1) = 1    ! set 0^0 = 1
            be=ye;
            bemat(:,1)=be
            CALL ZGESV(4, 1, Ae, 4, ipiv, bemat, 4, info)
            !           if (info /= 0) call stop_error("spline3pars error: dgesv error.")
            ce=bemat(:,1)
            d2p1=R_TWO*ce(3)
        END IF

        ! right end
        IF (bctype(2)==2) THEN
            !IF (n < 4) call stop_error("spline3pars error: n < 4")
            xe=xi(N-3:N)
            ye=yi(N-3:N)
            x0=xe(4) ! center at end
            DO I=1,4
                DO J=1,4
                    Ae(I,J) = (xe(I)-x0)**(J-1)
                END DO
            END DO
            Ae(:,1) = R_ONE    ! set 0^0 = 1
            be=ye;
            bemat(:,1)=be
            CALL ZGESV(4, 1, Ae, 4, ipiv, bemat, 4, info)
            !if (info /= 0) call stop_error("spline3pars error: dgesv error.")
            ce=bemat(:,1)
            d2pn=R_TWO*ce(3)
        END IF
#endif
        ! set 2nd derivs at ends
        IF  (bctype(1)==1) d2p1=bcval(1)
        IF  (bctype(2)==1) d2pn=bcval(2)
        !write(*,*) d2p1,d2pn

        ! construct spline equations -- LAPACK band form
        ! basis: phi1 = -(x-x_i)/h_i, phi2 = (x-x_{i+1})/h_i, phi3 = phi1^3-phi1, phi4 = phi2^3-phi2
        ! on interval [x_i,x_{i+1}] of length h_i = x_{i+1}-x_i
        !A=0  ! full matrix
        As=C_ZERO
        ! left end condition
        !A(1,1)=6/hi(1)**2   ! full matrix
        As(4,1)=6.0_DP/hi(1)**2
        bs(1)=d2p1
        ! internal knot conditions
        DO I=2,N-1
            I2=2*(I-1)
            !   A(i2,i2-1) = 1/hi(i-1)    ! full matrix ...
            !   A(i2,i2)   = 2/hi(i-1)
            !   A(i2,i2+1) = 2/hi(i)
            !   A(i2,i2+2) = 1/hi(i)
            !   A(i2+1,i2) = 1/hi(i-1)**2
            !   A(i2+1,i2+1) = -1/hi(i)**2
            As(5,I2-1) = C_ONE/hi(I-1)
            As(4,I2)   = C_TWO/hi(I-1)
            As(3,I2+1) = C_TWO/hi(I)
            As(2,I2+2) = C_ONE/hi(I)
            As(5,I2)   = C_ONE/hi(I-1)**2
            As(4,I2+1) = -C_ONE/hi(I)**2
            bs(I2) = (yi(I+1) - yi(I))/hi(I) - (yi(I) - yi(I-1))/hi(I-1)
            bs(I2+1) = C_ZERO
        END DO
        ! right end condition   
        !A(2*(n-1),2*(n-1))=6/hi(n-1)**2 ! full matrix
        As(4,2*(N-1))=6.0_DP/hi(n-1)**2
        bs(2*(N-1))=d2pn

        ! solve spline equations -- full matrix
        !bmat(:,1)=bs
        !call dgesv(2*(n-1), 1, A, 2*(n-1), ipiv2, bmat, 2*(n-1), info)
        !if (info /= 0) call stop_error("spline3pars error: dgesv error.")
        !cs=bmat(:,1)

        ! solve spline equations -- LAPACK band form
        bmat(:,1)=bs
        CALL ZGBSV(2*(n-1), 1, 2, 1, As, 5, ipiv2, bmat, 2*(n-1), info)
        !       if (info /= 0) call stop_error("spline3pars error: dgbsv error.")
        cs=bmat(:,1)
        !write(*,*) cs(1:6)
        !write(*,*) cs(2*(n-1)-5:2*(n-1))

        ! transform to (x-x0)^(i-1) basis and return
        DO I=1,N-1
            ! coefficients in spline basis:
            c1=yi(I)
            c2=yi(I+1)
            c3=cs(2*I-1)
            c4=cs(2*I)
            ! coefficients in local Legendre  basis

            RES(0,I) = (-2.5e-1_DP*c4)-2.5e-1_DP*c3+5.e-1_DP*c2+5.e-1_DP*c1
            RES(1,I) = (-5.e-2_DP*c4)+5.e-2_DP*c3+5.e-1_DP*c2-5.e-1_DP*c1
            RES(2,I) = 2.5e-1_DP*c4+2.5e-1_DP*c3
            RES(3,I) = 5.e-2_DP*c4-5.e-2_DP*c3
        END DO
    ENDFUNCTION
END MODULE  SPLINE_MODULE

MODULE  SPLINE_MODULE
    USE PRECISION_CONTROL_MODULE
    USE LINEAR_SOLVERS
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
    PUBLIC :: CREATE_LEG_BASED_SPLINE_LOG
    PUBLIC :: CREATE_LEG_BASED_SPLINE_LOG2
    PUBLIC :: CREATE_LEG_BASED_SPLINE_LOG3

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
        INTEGER ::N
        N=SIZE(F,2)
        SELECT CASE(L)
             CASE(-3)
                CALL CREATE_APPROX_SPLINE_3_1_SOBOLEV(X, N, F, TMP)
             CASE(2)
                CALL CREATE_APPROX_SPLINE_2_1_SOBOLEV(X, N, F, TMP)
             CASE(3)
                CALL CREATE_APPROX_SPLINE_3_2_SOBOLEV(X, N, F, TMP)
             CASE(5)
                CALL CREATE_APPROX_SPLINE_5_3_SOBOLEV(X, N, F, TMP)
             CASE(7)
                CALL CREATE_APPROX_SPLINE_1_7(X, N, F, TMP)
            CASE DEFAULT
                STOP 10
        ENDSELECT
        F(ABS(L)+1:,:)=C_ZERO
        F(0:ABS(L),:)=TMP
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

        INCLUDE 'Utilities/inv_spline_main_3_2_0.inc'


        INCLUDE 'Utilities/inv_spline_cont_3_2_0.inc'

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

        INCLUDE 'Utilities/inv_spline_main_3_2_1.inc'


        INCLUDE 'Utilities/inv_spline_cont_3_2_1.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_3_2_SOBOLEV(Y,N,C,F)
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
#define old

#ifdef old
        INCLUDE 'Utilities/sobolev_spline_main_3_2_1.inc'
        INCLUDE 'Utilities/sobolev_spline_cont_3_2_1.inc'
#else
        INCLUDE 'Utilities/sobolev_spline2_main_3_2_1.inc'
        INCLUDE 'Utilities/sobolev_spline2_cont_3_2_1.inc'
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

    SUBROUTINE CREATE_APPROX_SPLINE_5_3_SOBOLEV(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=5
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
        INCLUDE 'Utilities/sobolev_spline2_main_5_2_1.inc'
        INCLUDE 'Utilities/sobolev_spline2_cont_5_2_1.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
!        CALL SOLVE_BANDED_SYSTEM(M, 2*M, AB, B)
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

    SUBROUTINE CREATE_APPROX_SPLINE_3_1_SOBOLEV(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=3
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
        ALPHA=0d0!1d35
        M=P_max+S_max+1
        
        N2=SIZE(B)
        
        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'Utilities/sobolev_spline_main_3_1_1.inc'


        INCLUDE 'Utilities/sobolev_spline_cont_3_1_1.inc'

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_2_1_SOBOLEV(Y,N,C,F)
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
        ALPHA=1d20!1d35
        M=P_max+S_max+1
        
        N2=SIZE(B)
        
        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'Utilities/sobolev_spline_main_2_1_1.inc'


        INCLUDE 'Utilities/sobolev_spline_cont_2_1_1.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        J=1
        DO I=1,N 
            F(0:P_max,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CREATE_APPROX_SPLINE_1_5(Y,N,C,F)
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
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        A=C_ZERO
        AB=C_ZERO
        B=C_ZERO
        
        M=P_max+S_max+1
        
        N2=SIZE(B)
        
        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'Utilities/inv_spline_main_5_4_1.inc'


        INCLUDE 'Utilities/inv_spline_cont_5_4_1.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_1_7(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=7
        INTEGER, PARAMETER :: S_max=6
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

        INCLUDE 'Utilities/inv_spline_main_7_6_1.inc'


        INCLUDE 'Utilities/inv_spline_cont_7_6_1.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_2_5(Y,N,C,F)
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
        INTEGER::I, K, N2, J, M 
        INTEGER::IPIV( SIZE(B) ), INFO

        A=C_ZERO
        AB=C_ZERO
        B=C_ZERO
        
        M=P_max+S_max+1
        
        N2=SIZE(B)
        
        g=R_ONE-Y(0:N-1)/Y(1:N)

        INCLUDE 'Utilities/inv_spline_main_5_4_2.inc'


        INCLUDE 'Utilities/inv_spline_cont_5_4_2.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE2_5(Y,N,C,F)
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

        INCLUDE 'Utilities/inv_spline_main2.inc'


        INCLUDE 'Utilities/inv_spline_cont2.inc'
        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        
        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_max)
            J=J+P_max+S_max+2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE5(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=5
        INTEGER, PARAMETER :: S_max=3
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( SIZE(B) ), INFO
        REAL(DP)::g, d

        A=C_ZERO
        B=C_ZERO

        N2=SIZE(B)

        DO I=1, N 

            A(6*I-5,6*I-5) = 2.E+0_DP
            IF (4*I-7>0 ) A(6*I-5,6*N+4*I-7) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*I-5,6*N+4*I-3) = -1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I-5) = -1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I+1) = 1.E+0_DP
            B(6*I-5) = C(0,I)*2.E+0_DP

            A(6*I-4,6*I-4) = 2.E+0_DP
            IF (4*I-7>0 ) A(6*I-4,6*N+4*I-7) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*I-4,6*N+4*I-3) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I-4) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I+2) = 1.E+0_DP
            IF (4*I-6>0 ) A(6*I-4,6*N+4*I-6) = -2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*I-4,6*N+4*I-2) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I-4) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I+2) = -2.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
            B(6*I-4) = C(1,I)*2.E+0_DP

            A(6*I-3,6*I-3) = 2.E+0_DP
            IF (4*I-7>0 ) A(6*I-3,6*N+4*I-7) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*I-3,6*N+4*I-3) = -1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I-3) = -1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I+3) = 1.E+0_DP
            IF (4*I-6>0 ) A(6*I-3,6*N+4*I-6) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*I-3,6*N+4*I-2) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I-3) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I+3) = -6.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (4*I-5>0 ) A(6*I-3,6*N+4*I-5) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*I-3,6*N+4*I-1) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I-3) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I+3) = 1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
            B(6*I-3) = C(2,I)*2.E+0_DP

            A(6*I-2,6*I-2) = 2.E+0_DP
            IF (4*I-7>0 ) A(6*I-2,6*N+4*I-7) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*I-2,6*N+4*I-3) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I-2) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I+4) = 1.E+0_DP
            IF (4*I-6>0 ) A(6*I-2,6*N+4*I-6) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*I-2,6*N+4*I-2) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I-2) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I+4) = -1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (4*I-5>0 ) A(6*I-2,6*N+4*I-5) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*I-2,6*N+4*I-1) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I-2) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I+4) = 6.E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
            IF (4*I-4>0 ) A(6*I-2,6*N+4*I-4) = -1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*I-2,6*N+4*I) = 1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*N+4*I,6*I-2) = 1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*N+4*I,6*I+4) = -1.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**3
            B(6*I-2) = 2.E+0_DP*C(3,I)

            A(6*I-1,6*I-1) = 2.E+0_DP
            IF (4*I-7>0 ) A(6*I-1,6*N+4*I-7) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*I-1,6*N+4*I-3) = -1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I-1) = -1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I+5) = 1.E+0_DP
            IF (4*I-6>0 ) A(6*I-1,6*N+4*I-6) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*I-1,6*N+4*I-2) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I-1) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I+5) = -2.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (4*I-5>0 ) A(6*I-1,6*N+4*I-5) = 1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*I-1,6*N+4*I-1) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I-1) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I+5) = 1.8E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
            IF (4*I-4>0 ) A(6*I-1,6*N+4*I-4) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*I-1,6*N+4*I) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*N+4*I,6*I-1) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*N+4*I,6*I+5) = -8.4E+2_DP/(y(I+1)-1.E+0_DP*y(I))**3
            B(6*I-1) = 2.E+0_DP*C(4,I)

            A(6*I,6*I) = 2.E+0_DP
            IF (4*I-7>0 ) A(6*I,6*N+4*I-7) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*I,6*N+4*I-3) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I) = 1.E+0_DP
            IF ( N2>=6*N+4*I-3) A(6*N+4*I-3,6*I+6) = 1.E+0_DP
            IF (4*I-6>0 ) A(6*I,6*N+4*I-6) = -3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*I,6*N+4*I-2) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+4*I-2) A(6*N+4*I-2,6*I+6) = -3.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (4*I-5>0 ) A(6*I,6*N+4*I-5) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*I,6*N+4*I-1) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+4*I-1) A(6*N+4*I-1,6*I+6) = 4.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
            IF (4*I-4>0 ) A(6*I,6*N+4*I-4) = -3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*I,6*N+4*I) = 3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*N+4*I,6*I) = 3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
            IF ( N2>=6*N+4*I) A(6*N+4*I,6*I+6) = -3.36E+3_DP/(y(I+1)-1.E+0_DP*y(I))**3
            B(6*I) = 2.E+0_DP*C(5,I)
        ENDDO 


        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)


        F=RESHAPE(B(1:N*(P_max+1)),[P_max+1,N])
    ENDSUBROUTINE


    SUBROUTINE CREATE_APPROX_SPLINE52(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=5
        INTEGER, PARAMETER :: S_max=2
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( SIZE(B) ), INFO
        REAL(DP)::g, d

        A=C_ZERO
        B=C_ZERO

        N2=SIZE(B)

        DO I=1, N 

            A(6*I-5,6*I-5) = 2.E+0_DP
            IF (3*I-5>0 ) A(6*I-5,6*N+3*I-5) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*I-5,6*N+3*I-2) = -1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I-5) = -1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I+1) = 1.E+0_DP
            B(6*I-5) = C(0,I)*2.E+0_DP

            A(6*I-4,6*I-4) = 2.E+0_DP
            IF (3*I-5>0 ) A(6*I-4,6*N+3*I-5) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*I-4,6*N+3*I-2) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I-4) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I+2) = 1.E+0_DP
            IF (3*I-4>0 ) A(6*I-4,6*N+3*I-4) = -2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*I-4,6*N+3*I-1) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I-4) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I+2) = -2.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
            B(6*I-4) = C(1,I)*2.E+0_DP

            A(6*I-3,6*I-3) = 2.E+0_DP
            IF (3*I-5>0 ) A(6*I-3,6*N+3*I-5) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*I-3,6*N+3*I-2) = -1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I-3) = -1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I+3) = 1.E+0_DP
            IF (3*I-4>0 ) A(6*I-3,6*N+3*I-4) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*I-3,6*N+3*I-1) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I-3) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I+3) = -6.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (3*I-3>0 ) A(6*I-3,6*N+3*I-3) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*I-3,6*N+3*I) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I-3) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I+3) = 1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
            B(6*I-3) = C(2,I)*2.E+0_DP

            A(6*I-2,6*I-2) = 2.E+0_DP
            IF (3*I-5>0 ) A(6*I-2,6*N+3*I-5) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*I-2,6*N+3*I-2) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I-2) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I+4) = 1.E+0_DP
            IF (3*I-4>0 ) A(6*I-2,6*N+3*I-4) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*I-2,6*N+3*I-1) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I-2) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I+4) = -1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (3*I-3>0 ) A(6*I-2,6*N+3*I-3) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*I-2,6*N+3*I) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I-2) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I+4) = 6.E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
            B(6*I-2) = 2.E+0_DP*C(3,I)

            A(6*I-1,6*I-1) = 2.E+0_DP
            IF (3*I-5>0 ) A(6*I-1,6*N+3*I-5) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*I-1,6*N+3*I-2) = -1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I-1) = -1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I+5) = 1.E+0_DP
            IF (3*I-4>0 ) A(6*I-1,6*N+3*I-4) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*I-1,6*N+3*I-1) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I-1) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I+5) = -2.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (3*I-3>0 ) A(6*I-1,6*N+3*I-3) = 1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*I-1,6*N+3*I) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I-1) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I+5) = 1.8E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
            B(6*I-1) = 2.E+0_DP*C(4,I)

            A(6*I,6*I) = 2.E+0_DP
            IF (3*I-5>0 ) A(6*I,6*N+3*I-5) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*I,6*N+3*I-2) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I) = 1.E+0_DP
            IF ( N2>=6*N+3*I-2) A(6*N+3*I-2,6*I+6) = 1.E+0_DP
            IF (3*I-4>0 ) A(6*I,6*N+3*I-4) = -3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*I,6*N+3*I-1) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
            IF ( N2>=6*N+3*I-1) A(6*N+3*I-1,6*I+6) = -3.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
            IF (3*I-3>0 ) A(6*I,6*N+3*I-3) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*I,6*N+3*I) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
            IF ( N2>=6*N+3*I) A(6*N+3*I,6*I+6) = 4.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
            B(6*I) = 2.E+0_DP*C(5,I)
        ENDDO 


        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)
        F=RESHAPE(B(1:N*(P_max+1)),[P_max+1,N])
    ENDSUBROUTINE


    SUBROUTINE CREATE_APPROX_SPLINE54(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=5
        INTEGER, PARAMETER :: S_max=4
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( SIZE(B) ), INFO
        REAL(DP)::g, d

        A=C_ZERO
        B=C_ZERO

        N2=SIZE(B)

DO I=1, N 

A(6*I-5,6*I-5) = 2.E+0_DP
IF (5*I-9>0 ) A(6*I-5,6*N+5*I-9) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*I-5,6*N+5*I-4) = -1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I-5) = -1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I+1) = 1.E+0_DP
B(6*I-5) = C(0,I)*2.E+0_DP

A(6*I-4,6*I-4) = 2.E+0_DP
IF (5*I-9>0 ) A(6*I-4,6*N+5*I-9) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*I-4,6*N+5*I-4) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I-4) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I+2) = 1.E+0_DP
IF (5*I-8>0 ) A(6*I-4,6*N+5*I-8) = -2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*I-4,6*N+5*I-3) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I-4) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I+2) = -2.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
B(6*I-4) = C(1,I)*2.E+0_DP

A(6*I-3,6*I-3) = 2.E+0_DP
IF (5*I-9>0 ) A(6*I-3,6*N+5*I-9) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*I-3,6*N+5*I-4) = -1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I-3) = -1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I+3) = 1.E+0_DP
IF (5*I-8>0 ) A(6*I-3,6*N+5*I-8) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*I-3,6*N+5*I-3) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I-3) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I+3) = -6.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
IF (5*I-7>0 ) A(6*I-3,6*N+5*I-7) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*I-3,6*N+5*I-2) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I-3) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I+3) = 1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
B(6*I-3) = C(2,I)*2.E+0_DP

A(6*I-2,6*I-2) = 2.E+0_DP
IF (5*I-9>0 ) A(6*I-2,6*N+5*I-9) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*I-2,6*N+5*I-4) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I-2) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I+4) = 1.E+0_DP
IF (5*I-8>0 ) A(6*I-2,6*N+5*I-8) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*I-2,6*N+5*I-3) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I-2) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I+4) = -1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (5*I-7>0 ) A(6*I-2,6*N+5*I-7) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*I-2,6*N+5*I-2) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I-2) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I+4) = 6.E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (5*I-6>0 ) A(6*I-2,6*N+5*I-6) = -1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*I-2,6*N+5*I-1) = 1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*N+5*I-1,6*I-2) = 1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*N+5*I-1,6*I+4) = -1.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**3
B(6*I-2) = 2.E+0_DP*C(3,I)

A(6*I-1,6*I-1) = 2.E+0_DP
IF (5*I-9>0 ) A(6*I-1,6*N+5*I-9) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*I-1,6*N+5*I-4) = -1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I-1) = -1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I+5) = 1.E+0_DP
IF (5*I-8>0 ) A(6*I-1,6*N+5*I-8) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*I-1,6*N+5*I-3) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I-1) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I+5) = -2.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (5*I-7>0 ) A(6*I-1,6*N+5*I-7) = 1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*I-1,6*N+5*I-2) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I-1) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I+5) = 1.8E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (5*I-6>0 ) A(6*I-1,6*N+5*I-6) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*I-1,6*N+5*I-1) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*N+5*I-1,6*I-1) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*N+5*I-1,6*I+5) = -8.4E+2_DP/(y(I+1)-1.E+0_DP*y(I))**3
IF (5*I-5>0 ) A(6*I-1,6*N+5*I-5) = 1.6799999999999998E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=6*N+5*I) A(6*I-1,6*N+5*I) = -1.6799999999999998E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=6*N+5*I) A(6*N+5*I,6*I-1) = -1.6799999999999998E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=6*N+5*I) A(6*N+5*I,6*I+5) = 1.6799999999999998E+3_DP/(y(I&
	&+1)-1.E+0_DP*y(I))**4
B(6*I-1) = 2.E+0_DP*C(4,I)

A(6*I,6*I) = 2.E+0_DP
IF (5*I-9>0 ) A(6*I,6*N+5*I-9) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*I,6*N+5*I-4) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I) = 1.E+0_DP
IF ( N2>=6*N+5*I-4) A(6*N+5*I-4,6*I+6) = 1.E+0_DP
IF (5*I-8>0 ) A(6*I,6*N+5*I-8) = -3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*I,6*N+5*I-3) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=6*N+5*I-3) A(6*N+5*I-3,6*I+6) = -3.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (5*I-7>0 ) A(6*I,6*N+5*I-7) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*I,6*N+5*I-2) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=6*N+5*I-2) A(6*N+5*I-2,6*I+6) = 4.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (5*I-6>0 ) A(6*I,6*N+5*I-6) = -3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*I,6*N+5*I-1) = 3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*N+5*I-1,6*I) = 3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=6*N+5*I-1) A(6*N+5*I-1,6*I+6) = -3.36E+3_DP/(y(I+1)-1.E+0_DP*y(I))**3
IF (5*I-5>0 ) A(6*I,6*N+5*I-5) = 1.512E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=6*N+5*I) A(6*I,6*N+5*I) = 1.512E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=6*N+5*I) A(6*N+5*I,6*I) = 1.512E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=6*N+5*I) A(6*N+5*I,6*I+6) = 1.512E+4_DP/(y(I+1)-1.E+0_DP*y(I))**4
B(6*I) = 2.E+0_DP*C(5,I)
ENDDO 


        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)
        F=RESHAPE(B(1:N*(P_max+1)),[P_max+1,N])
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE76(Y,N,C,F)
        EXTERNAL ZGESV
        INTEGER, PARAMETER :: P_max=7
        INTEGER, PARAMETER :: S_max=6
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_max, N)
        COMPLEX(DP) :: A(N*(P_max+S_max+2)-S_max-1,N*(P_max+S_max+2)-S_max-1)
        COMPLEX(DP) :: B(N*(P_max+S_max+2)-S_max-1)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( SIZE(B) ), INFO
        REAL(DP)::g, d

        A=C_ZERO
        B=C_ZERO

        N2=SIZE(B)

DO I=1, N 

A(8*I-7,8*I-7) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-7,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-7,8*N+7*I-6) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-7) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+1) = 1.E+0_DP
B(8*I-7) = C(0,I)*2.E+0_DP

A(8*I-6,8*I-6) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-6,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-6,8*N+7*I-6) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-6) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+2) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I-6,8*N+7*I-12) = -2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I-6,8*N+7*I-5) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I-6) = 2.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+2) = -2.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
B(8*I-6) = C(1,I)*2.E+0_DP

A(8*I-5,8*I-5) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-5,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-5,8*N+7*I-6) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-5) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+3) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I-5,8*N+7*I-12) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I-5,8*N+7*I-5) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I-5) = -6.E+0_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+3) = -6.E+0_DP/(y(I+1)-1.E+0_DP*y(I))
IF (7*I-11>0 ) A(8*I-5,8*N+7*I-11) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*I-5,8*N+7*I-4) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I-5) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I+3) = 1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
B(8*I-5) = C(2,I)*2.E+0_DP

A(8*I-4,8*I-4) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-4,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-4,8*N+7*I-6) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-4) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+4) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I-4,8*N+7*I-12) = -1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I-4,8*N+7*I-5) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I-4) = 1.2E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+4) = -1.2E+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (7*I-11>0 ) A(8*I-4,8*N+7*I-11) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*I-4,8*N+7*I-4) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I-4) = 6.E+1_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I+4) = 6.E+1_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (7*I-10>0 ) A(8*I-4,8*N+7*I-10) = -1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*I-4,8*N+7*I-3) = 1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I-4) = 1.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I+4) = -1.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**3
B(8*I-4) = 2.E+0_DP*C(3,I)

A(8*I-3,8*I-3) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-3,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-3,8*N+7*I-6) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-3) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+5) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I-3,8*N+7*I-12) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I-3,8*N+7*I-5) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I-3) = -2.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+5) = -2.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (7*I-11>0 ) A(8*I-3,8*N+7*I-11) = 1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*I-3,8*N+7*I-4) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I-3) = -1.8E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I+5) = 1.8E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (7*I-10>0 ) A(8*I-3,8*N+7*I-10) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*I-3,8*N+7*I-3) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I-3) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I+5) = -8.4E+2_DP/(y(I+1)-1.E+0_DP*y(I))**3
IF (7*I-9>0 ) A(8*I-3,8*N+7*I-9) = 1.6799999999999998E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*I-3,8*N+7*I-2) = -1.6799999999999998E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I-3) = -1.6799999999999998E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I+5) = 1.6799999999999998E+3_DP/(y(I&
	&+1)-1.E+0_DP*y(I))**4
B(8*I-3) = 2.E+0_DP*C(4,I)

A(8*I-2,8*I-2) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-2,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-2,8*N+7*I-6) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-2) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+6) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I-2,8*N+7*I-12) = -3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I-2,8*N+7*I-5) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I-2) = 3.E+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+6) = -3.E+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (7*I-11>0 ) A(8*I-2,8*N+7*I-11) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*I-2,8*N+7*I-4) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I-2) = 4.2E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I+6) = 4.2E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (7*I-10>0 ) A(8*I-2,8*N+7*I-10) = -3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*I-2,8*N+7*I-3) = 3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I-2) = 3.36E+3_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I+6) = -3.36E+3_DP/(y(I+1)-1.E+0_DP*y(I))**3
IF (7*I-9>0 ) A(8*I-2,8*N+7*I-9) = 1.512E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*I-2,8*N+7*I-2) = 1.512E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I-2) = 1.512E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I+6) = 1.512E+4_DP/(y(I+1)-1.E+0_DP*y(I))**4
IF (7*I-8>0 ) A(8*I-2,8*N+7*I-8) = -3.024E+4_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*I-2,8*N+7*I-1) = 3.024E+4_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*N+7*I-1,8*I-2) = 3.024E+4_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*N+7*I-1,8*I+6) = -3.024E+4_DP/(y(I+1)-1.E+0_DP*y(I))**5
B(8*I-2) = 2.E+0_DP*C(5,I)

A(8*I-1,8*I-1) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I-1,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I-1,8*N+7*I-6) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I-1) = -1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+7) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I-1,8*N+7*I-12) = -4.2000000000000004E&
	&+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I-1,8*N+7*I-5) = -4.2000000000000004E&
	&+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I-1) = -4.2000000000000004E&
	&+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+7) = -4.2000000000000004E&
	&+1_DP/(y(I+1)-1.E+0_DP*y(I))
IF (7*I-11>0 ) A(8*I-1,8*N+7*I-11) = 8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*I-1,8*N+7*I-4) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I-1) = -8.4E+2_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I+7) = 8.4E+2_DP/(y(I+1)-1.E+0_DP*y(I))**2
IF (7*I-10>0 ) A(8*I-1,8*N+7*I-10) = -1.008E+4_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*I-1,8*N+7*I-3) = -1.008E+4_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I-1) = -1.008E+4_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I+7) = -1.008E+4_DP/(y(I+1)-1.E+0_DP*y(I))**3
IF (7*I-9>0 ) A(8*I-1,8*N+7*I-9) = 7.56E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*I-1,8*N+7*I-2) = -7.56E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I-1) = -7.56E+4_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I+7) = 7.56E+4_DP/(y(I+1)-1.E+0_DP*y(I))**4
IF (7*I-8>0 ) A(8*I-1,8*N+7*I-8) = -3.3264E+5_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*I-1,8*N+7*I-1) = -3.3264E+5_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*N+7*I-1,8*I-1) = -3.3264E+5_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*N+7*I-1,8*I+7) = -3.3264E+5_DP/(y(I+1)-1.E+0_DP*y(I))**5
IF (7*I-7>0 ) A(8*I-1,8*N+7*I-7) = 6.6528E+5_DP/(y(I)-1.E+0_DP*y(I-1))**6
IF ( N2>=8*N+7*I) A(8*I-1,8*N+7*I) = -6.6528E+5_DP/(y(I)-1.E+0_DP*y(I-1))**6
IF ( N2>=8*N+7*I) A(8*N+7*I,8*I-1) = -6.6528E+5_DP/(y(I)-1.E+0_DP*y(I-1))**6
IF ( N2>=8*N+7*I) A(8*N+7*I,8*I+7) = 6.6528E+5_DP/(y(I+1)-1.E+0_DP*y(I))**6
B(8*I-1) = 2.E+0_DP*C(6,I)

A(8*I,8*I) = 2.E+0_DP
IF (7*I-13>0 ) A(8*I,8*N+7*I-13) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*I,8*N+7*I-6) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I) = 1.E+0_DP
IF ( N2>=8*N+7*I-6) A(8*N+7*I-6,8*I+8) = 1.E+0_DP
IF (7*I-12>0 ) A(8*I,8*N+7*I-12) = -5.599999999999999E&
	&+1_DP/(y(I)-1.E+0_DP*y(I-1))
IF ( N2>=8*N+7*I-5) A(8*I,8*N+7*I-5) = 5.599999999999999E+1_DP/(y(I)-1.E+0_DP*y(I-1&
	&))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I) = 5.599999999999999E+1_DP/(y(I)-1.E+0_DP*y(I-1&
	&))
IF ( N2>=8*N+7*I-5) A(8*N+7*I-5,8*I+8) = -5.599999999999999E+1_DP/(y(I+1)-1.E+0_DP*&
	&y(I))
IF (7*I-11>0 ) A(8*I,8*N+7*I-11) = 1.5119999999999997E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*I,8*N+7*I-4) = 1.5119999999999997E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I) = 1.5119999999999997E&
	&+3_DP/(y(I)-1.E+0_DP*y(I-1))**2
IF ( N2>=8*N+7*I-4) A(8*N+7*I-4,8*I+8) = 1.5119999999999997E+3_DP/(y(I&
	&+1)-1.E+0_DP*y(I))**2
IF (7*I-10>0 ) A(8*I,8*N+7*I-10) = -2.52E+4_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*I,8*N+7*I-3) = 2.52E+4_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I) = 2.52E+4_DP/(y(I)-1.E+0_DP*y(I-1))**3
IF ( N2>=8*N+7*I-3) A(8*N+7*I-3,8*I+8) = -2.52E+4_DP/(y(I+1)-1.E+0_DP*y(I))**3
IF (7*I-9>0 ) A(8*I,8*N+7*I-9) = 2.772E+5_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*I,8*N+7*I-2) = 2.772E+5_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I) = 2.772E+5_DP/(y(I)-1.E+0_DP*y(I-1))**4
IF ( N2>=8*N+7*I-2) A(8*N+7*I-2,8*I+8) = 2.772E+5_DP/(y(I+1)-1.E+0_DP*y(I))**4
IF (7*I-8>0 ) A(8*I,8*N+7*I-8) = -1.99584E+6_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*I,8*N+7*I-1) = 1.99584E+6_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*N+7*I-1,8*I) = 1.99584E+6_DP/(y(I)-1.E+0_DP*y(I-1))**5
IF ( N2>=8*N+7*I-1) A(8*N+7*I-1,8*I+8) = -1.99584E+6_DP/(y(I+1)-1.E+0_DP*y(I))**5
IF (7*I-7>0 ) A(8*I,8*N+7*I-7) = 8.64864E+6_DP/(y(I)-1.E+0_DP*y(I-1))**6
IF ( N2>=8*N+7*I) A(8*I,8*N+7*I) = 8.64864E+6_DP/(y(I)-1.E+0_DP*y(I-1))**6
IF ( N2>=8*N+7*I) A(8*N+7*I,8*I) = 8.64864E+6_DP/(y(I)-1.E+0_DP*y(I-1))**6
IF ( N2>=8*N+7*I) A(8*N+7*I,8*I+8) = 8.64864E+6_DP/(y(I+1)-1.E+0_DP*y(I))**6
B(8*I) = 2.E+0_DP*C(7,I)
ENDDO 


        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)
        F=RESHAPE(B(1:N*(P_max+1)),[P_max+1,N])
    ENDSUBROUTINE
    SUBROUTINE CREATE_LEG_BASED_SPLINE_LOG(Y,N,F)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN)::N 
        REAL(DP), INTENT(IN)::Y(0:N)
        COMPLEX(DP), INTENT(INOUT)::F(0:5,2,N)
        COMPLEX(DP) :: A(2*N,2*N), B(2*N)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( 2*N ), INFO
        COMPLEX(DP)::s,s1,s2
        REAL(DP)::g, d, LOG_Y(0:N)
        A=C_ZERO
        B=C_ZERO
        LOG_Y=LOG(Y)
        K=0
        N2=2*N

        DO I=1,N-1
            g=(Y(I)-Y(I-1))/(Y(I+1)-Y(I))
            A(2*I,K+1:K+4)=[-1, 1, 1, 1 ]
            A(2*I+1,K+1:K+4)=[20.0_DP, - 30.0_DP, 20.0_DP*g,  30.0_DP*g]
            K=K+2
        ENDDO
        A(1,2)=1.0_DP
        A(N2,N2)=1.0_DP

        B(1)=F(5,2,1)
        DO I=1,N-1
            g=(Y(I)-Y(I-1))/(Y(I+1)-Y(I))
            d=Y(I+1)-Y(I)

            B(2*I) = (-F(1,1,I+1)*log_y(I))-F(1,1,I)*log_y(I)-F(0,1,I+1)*log_y(I)&
                +F(0,1,I)*log_y(I)-F(1,2,I+1)-F(1,2,I)-F(0,2,I+1)+F(0,2,I)

            B(2*I+1) = (F(1,1,I+1)*d*g)/Y(I)+(F(1,1,I)*d*g)/Y(I)+(F(0,1,I+1)*d*g&
                &)/Y(I)-(F(0,1,I)*d*g)/Y(I)-R_TWO*F(1,1,I+1)*log_y(I)*g-R_TWO*F(1,2,I+1)*g&
                &+R_TWO*F(1,1,I)*log_y(I)+R_TWO*F(1,2,I)
        ENDDO
        B(N2)=F(5,2,N)

        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)
        F(4,2,:)=B(1:N2:2)
        F(5,2,:)=B(2:N2:2)
    ENDSUBROUTINE

    SUBROUTINE CREATE_LEG_BASED_SPLINE_LOG2(Y,N,F)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN)::N 
        REAL(DP), INTENT(IN)::Y(0:N)
        COMPLEX(DP), INTENT(INOUT)::F(0:2, 2, N)
        COMPLEX(DP) :: A(2*N,2*N), B(2*N)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( 2*N ), INFO
        COMPLEX(DP)::s,s1,s2
        REAL(DP)::g, d, LOG_Y(0:N)
        A=C_ZERO
        B=C_ZERO
        LOG_Y(1:N)=LOG(Y(1:N))
        K=0
        N2=2*N


        DO I=1,N-1
            g=(Y(I)-Y(I-1))/(Y(I+1)-Y(I))
            d=Y(I+1)-Y(I)

            A(2*I,K+1:K+4)=[LOG_Y(I), R_ONE, -LOG_Y(I),-R_ONE]
            A(2*I+1,K+1:K+4)=[(-d*g)-6.0_DP*Y(I)*log_y(I),-6.0_DP*Y(I),&
                &d*g-6.0_DP*Y(I)*log_y(I)*g,-6.0_DP*Y(I)*g]

            K=K+2
        ENDDO

        A(1,2)=1.0_DP
        A(N2,N2)=1.0_DP

        B(1)=F(2,2,1)

        DO I=1,N-1
            g=(Y(I)-Y(I-1))/(Y(I+1)-Y(I))
            d=Y(I+1)-Y(I)

            B(2*I) = F(1,1,I+1)*log_y(I)+F(1,1,I)*log_y(I)+F(0,1,I+1)*log_y(I)&
                &-F(0,1,I)*log_y(I)+F(1,2,I+1)+F(1,2,I)+F(0,2,I+1)-F(0,2,I)


            B(2*I+1)=  (-F(1,1,I+1)*d*g)-F(1,1,I)*d*g-F(0,1,I+1)*d*g+F(0,1,I)*d*g&
                +R_TWO*F(1,1,I+1)*Y(I)*log_y(I)*g+R_TWO*F(1,2,I+1)*Y(I)*g&
                -R_TWO*F(1,1,I)*Y(I)*log_y(I)-R_TWO*F(1,2,I)*Y(I)



        ENDDO

        B(N2)=F(2,2,N)

        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)

        F(2,1,:)=B(1:N2:2)
        F(2,2,:)=B(2:N2:2)
    ENDSUBROUTINE

    SUBROUTINE CREATE_LEG_BASED_SPLINE_LOG3(Y,N,C,F, CORR, I_corr)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN) :: N 
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:2, 2, N)
        COMPLEX(DP), INTENT(IN), OPTIONAL :: CORR(2)
        INTEGER,     INTENT(IN), OPTIONAL :: I_corr
        COMPLEX(DP), DIMENSION(0:1,N) :: a_0, b_0, a_a, a_b, b_a, b_b
        COMPLEX(DP) :: A(2*N,2*N), B(2*N)
        INTEGER::I, K, N2, J
        INTEGER::IPIV( 2*N ), INFO
        COMPLEX(DP)::s,s1,s2
        REAL(DP)::g, d, LOG_Y(0:N)
        A=C_ZERO
        B=C_ZERO
        LOG_Y(1:N)=LOG(Y(1:N))
        IF (ABS(y(0))>=SQRT(TINY(R_ONE))) LOG_Y(0)=LOG(y(0))

        K=0
        N2=2*N

        DO I=1, N
            CALL OBTAIN_A01_COEFFS(I)
        ENDDO

        IF (PRESENT(CORR)) THEN
            a_0(0,I_corr)=a_0(0, I_corr)+CORR(1)
            b_0(0,I_corr)=b_0(0, I_corr)+CORR(2)
        ENDIF

        DO I=1,N-1
            g=(Y(I+1)-Y(I))/(Y(I)-Y(I-1))
            d=Y(I)-Y(I-1)


            A(2*I,K+1) = (((-a_a(0,I)*1.E+0_DP)-1.E&
                &+0_DP+a_a(1,I))*log_y(I)-b_a(0,I)*1.E+0_DP+b_a(1,I))*y(I)
            A(2*I,K+2) = ((a_b(1,I)-a_b(0,I)*1.E&
                &+0_DP)*log_y(I)-b_b(0,I)*1.E+0_DP-1.E+0_DP+b_b(1,I))*y(I)
            A(2*I,K+3) = ((1.E+0_DP+a_a(1,I+1)+a_a(0,I+1))&
                &*log_y(I)+b_a(1,I+1)+b_a(0,I+1))*y(I)
            A(2*I,K+4) = ((a_b(1,I+1)+a_b(0,I+1))*log_y(I)+1.E&
                &+0_DP+b_b(1,I+1)+b_b(0,I+1))*y(I)

            A(2*I+1,K+1) = (((-a_a(1,I)*1.E+0_DP)+1.E+0_DP&
                &+a_a(0,I))*d+((6.E+0_DP-a_a(1,I)*2.E+0_DP)*log_y(I)-b_a(1,I)*2.E+0_DP)*y(I))*g
            A(2*I+1,K+2) = ((a_b(0,I)-a_b(1,I)*1.E+0_DP)*d&
                &+((-a_b(1,I)*2.E+0_DP*log_y(I))+6.E+0_DP-b_b(1,I)*2.E+0_DP)*y(I))*g
            A(2*I+1,K+3) = ((-a_a(1,I+1)*1.E+0_DP)-a_a(0,I+1)&
                &*1.E+0_DP-1.E+0_DP)*d*g+((6.E+0_DP+a_a(1,I+1)*2.E+0_DP)*log_y(I)&
                &+b_a(1,I+1)*2.E+0_DP)*y(I)
            A(2*I+1,K+4) = ((-a_b(1,I+1)*1.E+0_DP)-a_b(0,I+1)*1.E&
                &+0_DP)*d*g+(a_b(1,I+1)*2.E+0_DP*log_y(I)+6.E+0_DP+b_b(1,I+1)*2.E+0_DP)*y&
                &(I)

            K=K+2

            B(2*I) = (((-a_0(1,I+1)*1.E+0_DP)-a_0(1,I)*1.E&
                &+0_DP-a_0(0,I+1)*1.E+0_DP+a_0(0,I))*log_y(I)-b_0(1,I+1)*1.E&
                &+0_DP-b_0(1,I)*1.E+0_DP-b_0(0,I+1)*1.E+0_DP+b_0(0,I))*y(I)

            B(2*I+1) = (((-a_0(0,I)*1.E+0_DP)+a_0(1,I+1)&
                &+a_0(1,I)+a_0(0,I+1))*d+(a_0(1,I)*2.E+0_DP*log_y(I)+b_0(1,I)*2.E+0_DP)&
                &*y(I))*g+((-a_0(1,I+1)*2.E+0_DP*log_y(I))-b_0(1,I+1)*2.E+0_DP)*y(I)
        ENDDO

        A(1,2)=1.0_DP
        A(N2,N2)=1.0_DP

        B(1)=F(2,2,1)


        B(N2)=F(2,2,N)

        CALL ZGESV (N2,1,A,N2,IPIV,B,N2,INFO)

        F(2,1,:)=B(1:N2:2)
        F(2,2,:)=B(2:N2:2)

        DO I=1,N
            F(0,1,I)=a_0(0,I)+a_a(0,I)*F(2,1,I)+a_b(0,I)*F(2,2,I)
            F(1,1,I)=a_0(1,I)+a_a(1,I)*F(2,1,I)+a_b(1,I)*F(2,2,I)

            F(0,2,I)=b_0(0,I)+b_a(0,I)*F(2,1,I)+b_b(0,I)*F(2,2,I)
            F(1,2,I)=b_0(1,I)+b_a(1,I)*F(2,1,I)+b_b(1,I)*F(2,2,I)
        ENDDO

    CONTAINS 
        SUBROUTINE OBTAIN_A01_COEFFS(I) 
            INTEGER, INTENT(IN) :: I
            REAL(DP) :: g, log_g

            IF (ABS(y(I-1))<SQRT(TINY(R_ONE))) THEN 
                a_0(0,I) = 2.857142857142857E-2_DP*(c(2,I)&
                    &*1.68E+2_DP-c(3,I)*3.E+2_DP)
                a_0(1,I) = 1.4285714285714285E-1_DP*(c(3,I)&
                    &*4.E+1_DP-c(2,I)*2.7999999999999997E+1_DP)
                b_0(0,I) = 2.857142857142857E-2_DP*((c(3,I)&
                    &*3.E+2_DP-c(2,I)*1.68E+2_DP)*log_y(I)-c(3,I)*2.E+2_DP&
                    &+c(2,I)*9.800000000000001E+1_DP+c(0,I)*3.5E+1_DP)
                b_0(1,I) = 9.523809523809524E-3_DP*((c(2,I)&
                    &*4.2E+2_DP-c(3,I)*6.E+2_DP)*log_y(I)-c(3,I)*5.5E+2_DP+c(2,I)*1.96E&
                    &+2_DP+c(1,I)*1.0500000000000001E+2_DP)

                a_a(0,I) = 4.E-2_DP*((-1.2E+2_DP*log_y(I))-8.6E+1_DP)
                a_a(1,I) = 2.E-1_DP*(2.E+1_DP*log_y(I)+6.E+0_DP)
                b_a(0,I) = 6.666666666666666E-3_DP*(log_y(I)&
                    &*(7.2E+2_DP*log_y(I)+9.6E+1_DP)-4.01E+2_DP)
                b_a(1,I) = 3.333333333333333E-3_DP*(log_y(I)&
                    &*((-1.2E+3_DP*log_y(I))-9.2E+2_DP)-8.43E+2_DP)

                a_b(0,I) = -4.8E+0_DP
                a_b(1,I) = 4.E+0_DP
                b_b(0,I) = 2.E-1_DP*(2.4E+1_DP*log_y(I)-1.3999999999999999E+1_DP&
                    &)
                b_b(1,I) = 6.666666666666666E-2_DP&
                    &*((-6.E+1_DP*log_y(I))-2.7999999999999997E+1_DP)



            ELSE 
                G=y(I)/y(I-1)
                log_g=log_y(I)-log_y(I-1)

                a_0(0,I) = (G*(G*(G*(G*(G*(G*((c(2,I)*5.04E&
                    &+3_DP-c(3,I)*3.6E+3_DP)*G+c(3,I)*1.0800000000000001E&
                    &+4_DP)-c(2,I)*1.512E+4_DP-c(3,I)*1.0800000000000001E+4_DP)+c(3,I)*7.2E+3_DP)&
                    &+c(2,I)*1.512E+4_DP-c(3,I)*1.0800000000000001E+4_DP)&
                    &+c(3,I)*1.0800000000000001E+4_DP)-c(2,I)*5.04E+3_DP-c(3,I)*3.6E+3_DP)*log_g+G*(G*(G&
                    &*(G*(G*(G*(G*((c(3,I)*9.E+2_DP-c(2,I)*5.04E+2_DP)&
                    &*G-c(2,I)*9.408E+3_DP)+c(2,I)*2.6208000000000004E+4_DP-c(3,I)*9.E&
                    &+3_DP)+c(3,I)*1.44E+4_DP-c(2,I)*1.2096E+4_DP)-c(2,I)*8.4E&
                    &+3_DP)-c(3,I)*1.44E+4_DP-c(2,I)*1.2096E+4_DP)+c(2,I)*2.6208000000000004E&
                    &+4_DP+c(3,I)*9.E+3_DP)-c(2,I)*9.408E+3_DP)-c(3,I)*9.E&
                    &+2_DP-c(2,I)*5.04E+2_DP)/(log_g*(2.52E+4_DP*G**4*log_g+G*(G*(G*(G*&
                    &*2*(G*(1.6799999999999998E+3_DP*G-2.52E+3_DP)-2.52E+4_DP)+2.52E&
                    &+4_DP)+2.52E+3_DP)-1.6799999999999998E+3_DP))+G*(G*(G*(G*(G&
                    &*(G*(G*((-1.0500000000000001E+2_DP*G)-3.92E+3_DP)+2.352E+4_DP)-3.192E&
                    &+4_DP)+2.485E+4_DP)-3.192E+4_DP)&
                    &+2.352E+4_DP)-3.92E+3_DP)-1.0500000000000001E+2_DP)
                a_0(1,I) = (G*(G*(G*(G*(G*(G*((c(3,I)*7.2E&
                    &+2_DP-c(2,I)*1.008E+3_DP)*G-c(3,I)*2.88E+3_DP+c(2,I)*1.008E+3_DP)&
                    &+c(2,I)*5.04E+3_DP+c(3,I)*3.6E+3_DP)-c(2,I)*1.008E+4_DP)&
                    &+c(2,I)*5.04E+3_DP-c(3,I)*3.6E+3_DP)+c(3,I)*2.88E+3_DP+c(2,I)&
                    &*1.008E+3_DP)-c(2,I)*1.008E+3_DP-c(3,I)*7.2E+2_DP)*log_g+G*(G*(G*(G*(G*(G&
                    &*(G*((c(2,I)*8.400000000000001E+1_DP-c(3,I)*1.2E+2_DP)*G&
                    &+c(2,I)*2.016E+3_DP-c(3,I)*4.8E+2_DP)-c(2,I)*8.904E+3_DP+c(3,I)&
                    &*5.28E+3_DP)-c(3,I)*1.488E+4_DP+c(2,I)*1.1424000000000001E+4_DP)&
                    &+c(3,I)*2.04E+4_DP)-c(3,I)*1.488E+4_DP-c(2,I)*1.1424000000000001E&
                    &+4_DP)+c(2,I)*8.904E+3_DP+c(3,I)*5.28E+3_DP)-c(2,I)*2.016E&
                    &+3_DP-c(3,I)*4.8E+2_DP)-c(3,I)*1.2E+2_DP-c(2,I)&
                    &*8.400000000000001E+1_DP)/(log_g*(5.04E+3_DP*G**4*log_g+G*(G*(G*(G**2*(G*(3.36E&
                    &+2_DP*G-5.04E+2_DP)-5.04E+3_DP)+5.04E+3_DP)+5.04E+2_DP)-3.36E+2_DP))+G&
                    &*(G*(G*(G*(G*(G*(G*((-2.1000000000000002E+1_DP*G)-7.84E&
                    &+2_DP)+4.704E+3_DP)-6.384E+3_DP)+4.97E+3_DP)-6.384E+3_DP)&
                    &+4.704E+3_DP)-7.84E+2_DP)-2.1000000000000002E+1_DP)
                b_0(0,I) = (log_y(I-1)*(G*(G*(G*(G*(G*(G&
                    &*((c(3,I)*3.6E+3_DP-c(2,I)*5.04E+3_DP)*G-c(3,I)*1.0800000000000001E&
                    &+4_DP)+c(2,I)*1.512E+4_DP+c(3,I)*1.0800000000000001E&
                    &+4_DP)-c(3,I)*7.2E+3_DP)-c(2,I)*1.512E+4_DP+c(3,I)&
                    &*1.0800000000000001E+4_DP)-c(3,I)*1.0800000000000001E+4_DP)+c(2,I)*5.04E+3_DP+c(3,I)*3.6E+3_DP)&
                    &*log_g+G*(G*(G*(G*(G*(G*(G*((c(2,I)*5.04E+2_DP-c(3,I)*9.E+2_DP)&
                    &*G+c(2,I)*9.408E+3_DP)-c(2,I)*2.6208000000000004E+4_DP&
                    &+c(3,I)*9.E+3_DP)-c(3,I)*1.44E+4_DP+c(2,I)*1.2096E+4_DP)+c(2,I)&
                    &*8.4E+3_DP)+c(3,I)*1.44E+4_DP+c(2,I)*1.2096E&
                    &+4_DP)-c(2,I)*2.6208000000000004E+4_DP-c(3,I)*9.E+3_DP)+c(2,I)*9.408E+3_DP)+c(3,I)&
                    &*9.E+2_DP+c(2,I)*5.04E+2_DP)+log_g*(G**4*(G*(G*((c(3,I)&
                    &*3.6E+3_DP-c(2,I)*5.04E+3_DP)*G-c(3,I)*1.0800000000000001E+4_DP)+c(2,I)&
                    &*1.512E+4_DP+c(3,I)*1.0800000000000001E+4_DP)+c(0,I)&
                    &*2.52E+4_DP-c(2,I)*1.008E+4_DP-c(3,I)*3.6E+3_DP)*log_g+G*(G*(G*(G*(G*(G&
                    &*(G*((c(2,I)*5.04E+2_DP-c(3,I)*9.E+2_DP)*G+c(2,I)*1.2012E&
                    &+4_DP-c(3,I)*2.1E+3_DP+c(0,I)*1.6799999999999998E+3_DP)-c(2,I)*2.9736E&
                    &+4_DP+c(3,I)*1.89E+4_DP-c(0,I)*2.52E+3_DP)-c(3,I)*3.87E&
                    &+4_DP-c(0,I)*2.52E+4_DP+c(2,I)*1.638E+4_DP)+c(3,I)*3.93E+4_DP+c(2,I)&
                    &*4.2E+3_DP)+c(0,I)*2.52E+4_DP-c(3,I)*2.43E+4_DP-c(2,I)*4.284E&
                    &+3_DP)+c(3,I)*9.9E+3_DP+c(2,I)*3.528E+3_DP+c(0,I)&
                    &*2.52E+3_DP)-c(2,I)*2.6039999999999996E+3_DP-c(3,I)*2.1E&
                    &+3_DP-c(0,I)*1.6799999999999998E+3_DP))+G*(G*(G*(G*(G*(G*(G*((c(3,I)*6.E&
                    &+2_DP-c(2,I)*2.94E+2_DP-c(0,I)*1.0500000000000001E+2_DP)*G-c(2,I)&
                    &*3.948E+3_DP-c(0,I)*3.92E+3_DP-c(3,I)*1.8E+3_DP)+c(0,I)*2.352E+4_DP&
                    &+c(2,I)*1.4448E+4_DP+c(3,I)*1.2E+3_DP)-c(0,I)*3.192E+4_DP-c(2,I)&
                    &*1.7556E+4_DP+c(3,I)*6.E+2_DP)+c(0,I)*2.485E+4_DP+c(2,I)&
                    &*1.47E+4_DP)-c(0,I)*3.192E+4_DP-c(2,I)*1.7556E+4_DP-c(3,I)*6.E+2_DP)&
                    &+c(0,I)*2.352E+4_DP+c(2,I)*1.4448E+4_DP-c(3,I)*1.2E&
                    &+3_DP)-c(2,I)*3.948E+3_DP-c(0,I)*3.92E+3_DP+c(3,I)*1.8E+3_DP)-c(3,I)&
                    &*6.E+2_DP-c(2,I)*2.94E+2_DP-c(0,I)*1.0500000000000001E+2_DP)/(log_g&
                    &*(2.52E+4_DP*G**4*log_g+G*(G*(G*(G**2*(G*(1.6799999999999998E&
                    &+3_DP*G-2.52E+3_DP)-2.52E+4_DP)+2.52E+4_DP)&
                    &+2.52E+3_DP)-1.6799999999999998E+3_DP))+G*(G*(G*(G*(G*(G*(G*((-1.0500000000000001E&
                    &+2_DP*G)-3.92E+3_DP)+2.352E+4_DP)-3.192E+4_DP)+2.485E&
                    &+4_DP)-3.192E+4_DP)+2.352E+4_DP)-3.92E+3_DP)-1.0500000000000001E+2_DP)
                b_0(1,I) = (log_y(I-1)*(G*(G*(G*(G*(G*(G&
                    &*((c(2,I)*5.04E+3_DP-c(3,I)*3.6E+3_DP)*G+c(3,I)*1.44E+4_DP-c(2,I)&
                    &*5.04E+3_DP)-c(2,I)*2.52E+4_DP-c(3,I)*1.8E+4_DP)+c(2,I)*5.04E&
                    &+4_DP)-c(2,I)*2.52E+4_DP+c(3,I)*1.8E+4_DP)-c(3,I)*1.44E+4_DP-c(2,I)&
                    &*5.04E+3_DP)+c(2,I)*5.04E+3_DP+c(3,I)*3.6E+3_DP)*log_g+G*(G*(G*(G*(G&
                    &*(G*(G*((c(3,I)*6.E+2_DP-c(2,I)*4.2E+2_DP)*G-c(2,I)*1.008E&
                    &+4_DP+c(3,I)*2.4E+3_DP)+c(2,I)*4.452E+4_DP-c(3,I)*2.64E+4_DP)&
                    &+c(3,I)*7.44E+4_DP-c(2,I)*5.712E+4_DP)-c(3,I)&
                    &*1.0200000000000001E+5_DP)+c(3,I)*7.44E+4_DP+c(2,I)*5.712E+4_DP)-c(2,I)&
                    &*4.452E+4_DP-c(3,I)*2.64E+4_DP)+c(2,I)*1.008E+4_DP+c(3,I)*2.4E+3_DP)+c(3,I)&
                    &*6.E+2_DP+c(2,I)*4.2E+2_DP)+log_g*(G**4*(G*(G*((c(2,I)&
                    &*5.04E+3_DP-c(3,I)*3.6E+3_DP)*G+c(3,I)*1.44E+4_DP-c(2,I)&
                    &*5.04E+3_DP)-c(2,I)*2.52E+4_DP-c(3,I)*1.8E+4_DP)+c(2,I)*2.52E+4_DP+c(1,I)&
                    &*2.52E+4_DP+c(3,I)*7.2E+3_DP)*log_g+G*(G*(G*(G*(G*(G*(G&
                    &*((c(3,I)*6.E+2_DP-c(2,I)*4.2E+2_DP)*G-c(2,I)*8.987999999999999E&
                    &+3_DP+c(1,I)*1.6799999999999998E+3_DP+c(3,I)*9.E+2_DP)+c(2,I)&
                    &*4.3428E+4_DP-c(3,I)*1.86E+4_DP-c(1,I)*2.52E+3_DP)+c(3,I)*4.77E&
                    &+4_DP-c(2,I)*3.402E+4_DP-c(1,I)*2.52E+4_DP)-c(3,I)*5.1E+4_DP-c(2,I)&
                    &*2.31E+4_DP)+c(3,I)*2.67E+4_DP+c(1,I)*2.52E+4_DP+c(2,I)&
                    &*2.31E+4_DP)-c(3,I)*7.8E+3_DP+c(1,I)*2.52E+3_DP-c(2,I)&
                    &*1.092E+3_DP)-c(1,I)*1.6799999999999998E+3_DP+c(3,I)*1.5E+3_DP+c(2,I)*1.092E+3_DP))&
                    &+G*(G*(G*(G*(G*(G*(G*((c(3,I)*5.5E+2_DP-c(2,I)&
                    &*1.96E+2_DP-c(1,I)*1.0500000000000001E+2_DP)*G-c(1,I)*3.92E&
                    &+3_DP-c(3,I)*2.9E+3_DP-c(2,I)*5.04E+2_DP)+c(1,I)*2.352E+4_DP+c(3,I)&
                    &*1.E+4_DP-c(2,I)*6.103999999999999E+3_DP)-c(1,I)*3.192E+4_DP-c(3,I)&
                    &*2.27E+4_DP+c(2,I)*1.4504E+4_DP)+c(3,I)*3.01E+4_DP+c(1,I)&
                    &*2.485E+4_DP)-c(1,I)*3.192E+4_DP-c(3,I)*2.27E+4_DP-c(2,I)*1.4504E&
                    &+4_DP)+c(1,I)*2.352E+4_DP+c(3,I)*1.E+4_DP+c(2,I)&
                    &*6.103999999999999E+3_DP)-c(1,I)*3.92E+3_DP-c(3,I)*2.9E+3_DP+c(2,I)*5.04E+2_DP)&
                    &+c(3,I)*5.5E+2_DP+c(2,I)*1.96E+2_DP-c(1,I)&
                    &*1.0500000000000001E+2_DP)/(log_g*(2.52E+4_DP*G**4*log_g+G*(G*(G*(G**2*(G&
                    &*(1.6799999999999998E+3_DP*G-2.52E+3_DP)-2.52E+4_DP)+2.52E&
                    &+4_DP)+2.52E+3_DP)-1.6799999999999998E+3_DP))+G*(G*(G*(G*(G*(G&
                    &*(G*((-1.0500000000000001E+2_DP*G)-3.92E+3_DP)+2.352E+4_DP)-3.192E&
                    &+4_DP)+2.485E+4_DP)-3.192E+4_DP)+2.352E+4_DP)-3.92E+3_DP)-1.0500000000000001E+2_DP)

                a_a(0,I) = (log_y(I-1)*(G*(G*(G*(G*(G**2*(G&
                    &*(G*(7.2E+3_DP-3.6E+3_DP*G)+7.2E+3_DP)-2.16E+4_DP)+2.16E&
                    &+4_DP)-7.2E+3_DP)-7.2E+3_DP)+3.6E+3_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(G*(G*(3.6E&
                    &+2_DP*G+6.E+3_DP)-3.18E+4_DP)+5.28E+4_DP)-3.E+4_DP)&
                    &+5.28E+3_DP)-3.E+4_DP)+5.28E+4_DP)-3.18E+4_DP)+6.E+3_DP)+3.6E+2_DP)&
                    &+log_g*(G**4*(G*(G*(G*(G*(7.2E+3_DP-3.6E+3_DP*G)+7.2E&
                    &+3_DP)+1.44E+4_DP)-1.8E+4_DP)+3.6E+4_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(G&
                    &*(G*(3.6E+2_DP*G+5.22E+3_DP)-2.844E+4_DP)+1.476E&
                    &+4_DP)-7.08E+3_DP)+2.64E+3_DP)-2.292E+4_DP)+3.804E+4_DP)-3.36E+3_DP)+7.8E&
                    &+2_DP))+G*(G*(G*(G*(G*(G*(G*(G*(G*(2.58E+2_DP&
                    &*G-1.6599999999999998E+3_DP)+1.433E+4_DP)-2.608E+4_DP)&
                    &+3.866E+4_DP)-5.101600000000001E+4_DP)+3.866E+4_DP)-2.608E+4_DP)&
                    &+1.433E+4_DP)-1.6599999999999998E+3_DP)+2.58E+2_DP)/(log_g*(G**4*(G*(1.8E+4_DP&
                    &*G-3.6E+4_DP)+1.8E+4_DP)*log_g+G*(G*(G*(G*(G**2*(G*(G*(1.2E&
                    &+3_DP*G-4.2E+3_DP)-1.32E+4_DP)+3.42E+4_DP)-3.42E+4_DP)+1.32E&
                    &+4_DP)+4.2E+3_DP)-1.2E+3_DP))+G*(G*(G*(G*(G*(G*(G*(G*(G*((-7.5E&
                    &+1_DP*G)-2.65E+3_DP)+2.2325E+4_DP)-5.92E+4_DP)+8.015E+4_DP)-8.11E&
                    &+4_DP)+8.015E+4_DP)-5.92E+4_DP)+2.2325E+4_DP)-2.65E+3_DP)-7.5E+1_DP)
                a_a(1,I) = (log_y(I-1)*(G*(G*(G*(G*(G*(G*(G&
                    &*(7.2E+2_DP*G-1.44E+3_DP)-2.88E&
                    &+3_DP)+1.0800000000000001E+4_DP)-1.0800000000000001E+4_DP)+2.88E+3_DP)+1.44E+3_DP)-7.2E+2_DP)*log_g+G*(G&
                    &*(G*(G*(G*(G*(G*(G*((-6.E+1_DP*G)-1.3799999999999998E&
                    &+3_DP)+7.8E+3_DP)-1.452E+4_DP)+8.16E+3_DP)+8.16E+3_DP)-1.452E&
                    &+4_DP)+7.8E+3_DP)-1.3799999999999998E+3_DP)-6.E+1_DP)+log_g*(G**4*(G*&
                    &*2*(G*(7.2E+2_DP*G-1.44E+3_DP)-2.88E&
                    &+3_DP)-1.0800000000000001E+4_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(G*((-6.E+1_DP*G)-1.464E&
                    &+3_DP)+7.248E+3_DP)-4.104E+3_DP)&
                    &+1.236E+4_DP)-4.2E+3_DP)-1.0415999999999999E+4_DP)+5.52E+2_DP)+8.400000000000001E+1_DP))+G*(G*(G&
                    &*(G*(G*(G*(G*(G*(6.459999999999999E+2_DP-1.8E+1_DP*G)-3.8E&
                    &+3_DP)+5.04E+2_DP)+2.6680000000000004E+3_DP)&
                    &+2.6680000000000004E+3_DP)+5.04E+2_DP)-3.8E+3_DP)&
                    &+6.459999999999999E+2_DP)-1.8E+1_DP)/(log_g*(G**4*(3.6E+3_DP*G-3.6E+3_DP)*log_g+G*(G*(G*(G*(G*(G&
                    &*(G*(2.4E+2_DP*G-6.E+2_DP)-3.24E+3_DP)+3.6E+3_DP)&
                    &+3.6E+3_DP)-3.24E+3_DP)-6.E+2_DP)+2.4E+2_DP))+G*(G*(G*(G*(G*(G*(G*(G&
                    &*((-1.5E+1_DP*G)-5.45E+2_DP)+3.92E+3_DP)-7.92E+3_DP)&
                    &+8.11E+3_DP)-8.11E+3_DP)+7.92E+3_DP)-3.92E+3_DP)+5.45E+2_DP)+1.5E+1_DP)
                b_a(0,I) = (log_y(I-1)*(log_y(I-1)*(G*(G*(G**2*(G*(G*(G*(G&
                    &**2*(2.16E+4_DP*G-6.48E+4_DP)+1.728E&
                    &+5_DP)-1.296E+5_DP)-1.296E+5_DP)+1.728E+5_DP)-6.48E+4_DP)+2.16E+4_DP)*log_g+G*(G*(G&
                    &*(G*(G*(G*(G*(G*(G*(G*((-2.16E+3_DP&
                    &*G)-3.384E+4_DP)+2.2679999999999997E+5_DP)-5.076E+5_DP)+4.968E+5_DP)-2.1168E&
                    &+5_DP)+2.1168E+5_DP)-4.968E+5_DP)+5.076E+5_DP)-2.2679999999999997E&
                    &+5_DP)+3.384E+4_DP)+2.16E+3_DP)+log_g*(G**4*(G*(G*(G*(G**2&
                    &*(4.32E+4_DP*G-1.296E+5_DP)+1.728E+5_DP)-1.296E+5_DP)-1.296E+5_DP)&
                    &+1.728E+5_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(G*(G*(G*((-4.32E&
                    &+3_DP*G)-7.416E+4_DP)+4.7736E+5_DP)-8.64E+5_DP)+7.5744E+5_DP)-3.24E&
                    &+5_DP)+9.936E+4_DP)-2.3616E+5_DP)+1.512E+5_DP)+2.376E&
                    &+4_DP)-6.48E+3_DP))+G*(G*(G*(G*(G*(G*(G*(G*(G*(G&
                    &*(2.4648E+4_DP-2.8800000000000003E+2_DP*G)-2.0484E+5_DP)+5.5296E+5_DP)-8.7984E&
                    &+5_DP)+1.089936E+6_DP)-1.089936E+6_DP)+8.7984E+5_DP)-5.5296E&
                    &+5_DP)+2.0484E+5_DP)-2.4648E+4_DP)+2.8800000000000003E+2_DP)+log_g*(log_g*(G&
                    &**9*(2.16E+4_DP*G-6.48E+4_DP)*log_g+G**4*(G*(G*(G*(G*(G&
                    &*(G*((-2.16E+3_DP*G)-4.032E+4_DP)+2.5056E+5_DP)-3.564E&
                    &+5_DP)+3.672E+5_DP)-4.2984E+5_DP)+3.1752E+5_DP)-1.0656000000000002E+5_DP))+G&
                    &*(G*(G*(G*(G*(G*(G*(G*(G*(G*(1.935E&
                    &+4_DP-2.8800000000000003E+2_DP*G)-1.7145E+5_DP)+3.6108E+5_DP)-4.1244E&
                    &+5_DP)+4.95036E+5_DP)-5.949E+5_DP)+4.674E+5_DP)-1.9188E&
                    &+5_DP)+3.339E+4_DP)-5.297999999999999E+3_DP))+G*(G*(G*(G*(G*(G*(G*(G*(G*(G&
                    &*(1.203E+3_DP*G-5.293E+3_DP)+3.1485E+4_DP)-9.0915E+4_DP)&
                    &+1.4961E+5_DP)-1.80246E+5_DP)+1.80246E+5_DP)-1.4961E+5_DP)+9.0915E&
                    &+4_DP)-3.1485E+4_DP)+5.293E+3_DP)-1.203E+3_DP)/(log_g*(G**4&
                    &*(G*(G*(1.0800000000000001E+5_DP*G-3.24E+5_DP)+3.24E&
                    &+5_DP)-1.0800000000000001E+5_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(G*(G*(7.2E+3_DP&
                    &*G-3.24E+4_DP)-5.4E+4_DP)+2.844E+5_DP)-2.052E+5_DP)-2.052E&
                    &+5_DP)+2.844E+5_DP)-5.4E+4_DP)-3.24E+4_DP)+7.2E+3_DP))+G*(G*(G*(G*(G*(G*(G*(G&
                    &*(G*(G*((-4.5E+2_DP*G)-1.545E+4_DP)&
                    &+1.4984999999999998E+5_DP)-4.8915E+5_DP)+8.361E+5_DP)-9.675E+5_DP)+9.675E&
                    &+5_DP)-8.361E+5_DP)+4.8915E+5_DP)-1.4984999999999998E+5_DP)+1.545E+4_DP)+4.5E+2_DP)
                b_a(1,I) = (log_y(I-1)*(log_y(I-1)*(G*(G*(G*(G*(G*(G*(G&
                    &*(G*(G*(G*(2.1600000000000003E+5_DP-4.32E&
                    &+4_DP*G)-2.1600000000000003E+5_DP)-8.64E+5_DP)+3.024E+6_DP)-4.2336E&
                    &+6_DP)+3.024E+6_DP)-8.64E+5_DP)-2.1600000000000003E&
                    &+5_DP)+2.1600000000000003E+5_DP)-4.32E+4_DP)*log_g+G*(G*(G*(G*(G*(G**2*(G*(G*(G*(G*(3.6E&
                    &+3_DP*G+7.2E+4_DP)-7.056E+5_DP)+2.52E+6_DP)-4.59E&
                    &+6_DP)+4.0608E+6_DP)-4.0608E+6_DP)+4.59E+6_DP)-2.52E+6_DP)&
                    &+7.056E+5_DP)-7.2E+4_DP)-3.6E+3_DP)+log_g*(G**4*(G*(G*(G*(G*(G*(G&
                    &*(4.32E+5_DP-8.64E+4_DP*G)-4.32E+5_DP)-8.64E+5_DP)+3.024E&
                    &+6_DP)-4.2336E+6_DP)+3.024E+6_DP)-8.64E+5_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(G*(G&
                    &*(G*(G*(7.2E+3_DP*G+1.3968E+5_DP)-1.3464E+6_DP)&
                    &+4.0392E+6_DP)-6.3792E+6_DP)+5.976E+6_DP)-2.15136E+6_DP)-2.1456E&
                    &+6_DP)+2.8008E+6_DP)-1.0007999999999999E+6_DP)+6.48E+4_DP)-4.32E+3_DP))+G&
                    &*(G*(G*(G*(G*(G**2*(G*(G*(G*(G*(2.76E+3_DP*G-4.44E&
                    &+4_DP)+3.9264E+5_DP)-1.146E+6_DP)+1.449E+6_DP)-8.2512E&
                    &+5_DP)+8.2512E+5_DP)-1.449E+6_DP)+1.146E+6_DP)-3.9264E+5_DP)+4.44E&
                    &+4_DP)-2.76E+3_DP)+log_g*(log_g*(G**9*(G*(2.1600000000000003E&
                    &+5_DP-4.32E+4_DP*G)-2.1600000000000003E+5_DP)*log_g+G**4*(G*(G*(G*(G*(G*(G&
                    &*(G*(3.6E+3_DP*G+6.768E+4_DP)-6.408E+5_DP)+1.5192E&
                    &+6_DP)-1.674E+6_DP)+1.404E+6_DP)-1.07568E+6_DP)+5.112E+5_DP)-1.152E+5_DP))+G&
                    &*(G*(G*(G*(G*(G*(G*(G*(G*(G*(G*(2.76E+3_DP*G-5.7708E&
                    &+4_DP)+4.8294E+5_DP)-1.5423E+6_DP)+2.5788E+6_DP)-2.98356E&
                    &+6_DP)+2.867016E+6_DP)-2.15844E+6_DP)+1.1298E+6_DP)-3.963E&
                    &+5_DP)+9.03E+4_DP)-1.3308E+4_DP))+G*(G*(G*(G*(G*(G**2*(G*(G*(G*(G*(2.529E&
                    &+3_DP*G-6.1E+3_DP)-3.04E+2_DP)+4.5E+3_DP)+4.0125E&
                    &+4_DP)-7.7208E+4_DP)+7.7208E+4_DP)-4.0125E+4_DP)-4.5E+3_DP)+3.04E&
                    &+2_DP)+6.1E+3_DP)-2.529E+3_DP)/(log_g*(G**4*(G*(G*(G&
                    &*(2.1600000000000003E+5_DP*G-8.64E+5_DP)+1.296E+6_DP)-8.64E+5_DP)&
                    &+2.1600000000000003E+5_DP)*log_g+G*(G*(G*(G*(G*(G**2*(G*(G*(G*(1.44E&
                    &+4_DP*G-7.92E+4_DP)-4.32E+4_DP)+6.768E+5_DP)-9.792E+5_DP)&
                    &+9.792E+5_DP)-6.768E+5_DP)+4.32E+4_DP)+7.92E+4_DP)-1.44E+4_DP))+G*(G*(G*(G*(G*(G&
                    &*(G*(G*(G*(G*(G*((-9.E+2_DP*G)-3.E+4_DP)+3.306E&
                    &+5_DP)-1.278E+6_DP)+2.6505E+6_DP)-3.6072E+6_DP)+3.87E+6_DP)-3.6072E&
                    &+6_DP)+2.6505E+6_DP)-1.278E+6_DP)+3.306E+5_DP)-3.E+4_DP)-9.E+2_DP)

                a_b(0,I) = (G*(G**2*(G**2*(2.16E+3_DP-7.2E+2_DP*G&
                    &**2)-2.16E+3_DP)+7.2E+2_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(7.2E&
                    &+1_DP*G+1.3440000000000002E+3_DP)-3.7439999999999996E+3_DP)&
                    &+1.728E+3_DP)+1.2E+3_DP)+1.728E&
                    &+3_DP)-3.7439999999999996E+3_DP)+1.3440000000000002E+3_DP)+7.2E+1_DP)/(log_g*(3.6E+3_DP*G**4*log_g+G*(G*(G&
                    &*(G**2*(G*(2.4E+2_DP*G-3.6E+2_DP)-3.6E+3_DP)+3.6E&
                    &+3_DP)+3.6E+2_DP)-2.4E+2_DP))+G*(G*(G*(G*(G*(G*(G*((-1.5E+1_DP&
                    &*G)-5.6E+2_DP)+3.36E+3_DP)-4.56E+3_DP)+3.55E+3_DP)-4.56E&
                    &+3_DP)+3.36E+3_DP)-5.6E+2_DP)-1.5E+1_DP)
                a_b(1,I) = (G*(G*(G*(G*(G*(G*(1.44E+2_DP&
                    &*G-1.44E+2_DP)-7.2E+2_DP)+1.44E+3_DP)-7.2E+2_DP)-1.44E+2_DP)+1.44E+2_DP)&
                    &*log_g+G*(G*(G*(G**2*(G*(G*((-1.2E+1_DP&
                    &*G)-2.8800000000000003E+2_DP)+1.272E+3_DP)-1.6319999999999998E&
                    &+3_DP)+1.6319999999999998E+3_DP)-1.272E+3_DP)+2.8800000000000003E+2_DP)&
                    &+1.2E+1_DP)/(log_g*(7.2E+2_DP*G**4*log_g+G*(G*(G*(G**2*(G*(4.8E&
                    &+1_DP*G-7.2E+1_DP)-7.2E+2_DP)+7.2E+2_DP)+7.2E+1_DP)-4.8E+1_DP))+G*(G*(G*(G*(G&
                    &*(G*(G*((-3.E+0_DP*G)-1.1199999999999999E+2_DP)&
                    &+6.72E+2_DP)-9.12E+2_DP)+7.1E+2_DP)-9.12E+2_DP)&
                    &+6.72E+2_DP)-1.1199999999999999E+2_DP)-3.E+0_DP)
                b_b(0,I) = (log_y(I-1)*(G*(G**2*(G**2*(7.2E+2_DP*G&
                    &**2-2.16E+3_DP)+2.16E+3_DP)-7.2E+2_DP)*log_g+G*(G*(G*(G*(G*(G&
                    &*(G*((-7.2E+1_DP*G)-1.3440000000000002E&
                    &+3_DP)+3.7439999999999996E+3_DP)-1.728E+3_DP)-1.2E+3_DP)-1.728E&
                    &+3_DP)+3.7439999999999996E+3_DP)-1.3440000000000002E+3_DP)-7.2E+1_DP)+log_g*(G**4*(G&
                    &*(7.2E+2_DP*G**2-2.16E+3_DP)+1.44E+3_DP)*log_g+G*(G*(G*(G*(G*(G&
                    &*(G*((-7.2E+1_DP*G)-1.716E+3_DP)+4.248E+3_DP)-2.34E&
                    &+3_DP)-6.E+2_DP)+6.12E+2_DP)-5.04E+2_DP)+3.7200000000000005E+2_DP))+G*(G*(G&
                    &*(G*(G*(G*(G*(4.2000000000000004E+1_DP*G+5.64E&
                    &+2_DP)-2.064E+3_DP)+2.508E+3_DP)-2.1E+3_DP)+2.508E+3_DP)-2.064E+3_DP)&
                    &+5.64E+2_DP)+4.2000000000000004E+1_DP)/(log_g*(3.6E+3_DP*G**4*log_g+G&
                    &*(G*(G*(G**2*(G*(2.4E+2_DP*G-3.6E+2_DP)-3.6E+3_DP)+3.6E&
                    &+3_DP)+3.6E+2_DP)-2.4E+2_DP))+G*(G*(G*(G*(G*(G*(G*((-1.5E&
                    &+1_DP*G)-5.6E+2_DP)+3.36E+3_DP)-4.56E+3_DP)+3.55E+3_DP)-4.56E&
                    &+3_DP)+3.36E+3_DP)-5.6E+2_DP)-1.5E+1_DP)
                b_b(1,I) = (log_y(I-1)*(G*(G*(G*(G*(G*(G&
                    &*(7.2E+2_DP-7.2E+2_DP*G)+3.6E+3_DP)-7.2E+3_DP)+3.6E+3_DP)+7.2E&
                    &+2_DP)-7.2E+2_DP)*log_g+G*(G*(G*(G**2*(G*(G*(6.E+1_DP*G+1.44E&
                    &+3_DP)-6.36E+3_DP)+8.16E+3_DP)-8.16E+3_DP)+6.36E+3_DP)-1.44E&
                    &+3_DP)-6.E+1_DP)+log_g*(G**4*(G*(G*(7.2E+2_DP-7.2E+2_DP*G)+3.6E&
                    &+3_DP)-3.6E+3_DP)*log_g+G*(G*(G*(G*(G*(G*(G*(6.E+1_DP&
                    &*G+1.2840000000000001E+3_DP)-6.204E+3_DP)+4.86E+3_DP)+3.3E+3_DP)-3.3E&
                    &+3_DP)+1.56E+2_DP)-1.56E+2_DP))+G*(G*(G*(G**2*(G*(G*(2.7999999999999997E&
                    &+1_DP*G+7.2E+1_DP)+8.72E+2_DP)-2.072E+3_DP)&
                    &+2.072E+3_DP)-8.72E+2_DP)-7.2E+1_DP)-2.7999999999999997E+1_DP)/(log_g*(3.6E+3_DP*G&
                    &**4*log_g+G*(G*(G*(G**2*(G*(2.4E+2_DP*G-3.6E+2_DP)-3.6E&
                    &+3_DP)+3.6E+3_DP)+3.6E+2_DP)-2.4E+2_DP))+G*(G*(G*(G*(G*(G*(G&
                    &*((-1.5E+1_DP*G)-5.6E+2_DP)+3.36E+3_DP)-4.56E+3_DP)&
                    &+3.55E+3_DP)-4.56E+3_DP)+3.36E+3_DP)-5.6E+2_DP)-1.5E+1_DP)
            ENDIF 
        ENDSUBROUTINE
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

MODULE  LEGENDRE_SPLINES_MODULE
    IMPLICIT NONE
    PRIVATE
    INTEGER, PARAMETER ::DP = SELECTED_REAL_KIND(15)

    REAL(DP), PARAMETER :: R_ZERO=0.0_DP
    REAL(DP), PARAMETER :: C_ZERO=CMPLX(R_ZERO, R_ZERO, DP)
!#define compile_all
    INTERFACE CREATE_APPROX_SPLINE
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CMPLX
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CMPLX_INPLACE
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CONT_WEIGHT_CMPLX
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CMPLX_CONT_WEIGHT_INPLACE
#ifdef compile_all
        MODULE PROCEDURE CREATE_APPROX_SPLINE_REAL
        MODULE PROCEDURE CREATE_APPROX_SPLINE_REAL_INPLACE
#endif
    ENDINTERFACE
    
    INTERFACE CALC_APPROX_SPLINE_COEFFS
        MODULE PROCEDURE CALC_APPROX_SPLINE_COEFFS_CMPLX
#ifdef compile_all
        MODULE PROCEDURE CALC_APPROX_SPLINE_COEFFS_REAL
#endif
    ENDINTERFACE

    INTERFACE CREATE_APPROX_SPLINE_CONT_WEIGHT
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CONT_WEIGHT_CMPLX
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CMPLX_CONT_WEIGHT_INPLACE
#ifdef compile_all
        MODULE PROCEDURE CREATE_APPROX_SPLINE_CONT_WEIGHT_REAL
#endif
    ENDINTERFACE

    INTERFACE CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT
        MODULE PROCEDURE CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT_CMPLX
#ifdef compile_all
        MODULE PROCEDURE CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT_REAL
#endif
    ENDINTERFACE
    PUBLIC :: CREATE_APPROX_SPLINE
#ifdef compile_all
    PUBLIC :: CREATE_APPROX_SPLINE_CONT_WEIGHT
#endif

    INTERFACE CREATE_APPROX_SPLINE_X_NEAR_1
        MODULE PROCEDURE CALC_APPROX_SPLINE_COEFFS_Y_NEAR_1_CMPLX_INPLACE
    ENDINTERFACE

    PUBLIC :: CREATE_APPROX_SPLINE_X_NEAR_1
CONTAINS
    SUBROUTINE CREATE_APPROX_SPLINE_CMPLX_INPLACE(X, A, P_in, P_out, S_max, IERROR)
        INTEGER,INTENT(IN) ::  P_in, P_out, S_max
        REAL(DP),INTENT(IN) :: X(0:) 
        COMPLEX(DP),INTENT(INOUT) :: A(0:, 1:) 
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        COMPLEX(DP) :: C(0:P_out, 1:SIZE(X)-1)
        IF (SIZE(X)/=SIZE(A,2)+1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF INTERVALS IS INCONSISTENT WITH SHAPE OF A:", SIZE(X)-1, SIZE(A, 2)
                STOP 31
            ENDIF
        ENDIF
        IF (P_out >SIZE(A,1)) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(A, 1)
                STOP 30
            ENDIF
        ELSE
            IF (PRESENT(IERROR)) THEN 
               CALL CREATE_APPROX_SPLINE(X, A, P_in, P_out, S_max,  C, IERROR)
            ELSE
               CALL CREATE_APPROX_SPLINE(X, A, P_in, P_out, S_max,  C)
            ENDIF
        ENDIF
        A(P_out+1:, : )=C_ZERO
        A(0:P_out, 1: SIZE(X)-1 )=C
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_CMPLX_CONT_WEIGHT_INPLACE(X, A, W, P_in, P_out, IERROR)
        REAL(DP),INTENT(IN) :: X(0:) 
        COMPLEX(DP),INTENT(INOUT) :: A(0:, 1:) 
        COMPLEX(DP), INTENT(IN) :: W(1:)
        INTEGER,INTENT(IN) ::  P_in, P_out
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        COMPLEX(DP) :: C(0:P_out, 1:SIZE(X)-1)
        IF (SIZE(X)/=SIZE(A,2)+1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF INTERVALS IS INCONSISTENT WITH SHAPE OF A:", SIZE(X)-1, SIZE(A, 2)
                STOP 31
            ENDIF
        ENDIF
        IF (SIZE(W)/=SIZE(A,2)) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF WEIGHTS IS INCONSISTENT WITH SHAPE OF A:", SIZE(W), SIZE(A, 2)
                STOP 31
            ENDIF
        ENDIF
        IF (P_out >SIZE(A,1)) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(A, 1)
                STOP 30
            ENDIF
        ELSE
            IF (PRESENT(IERROR)) THEN
                CALL CREATE_APPROX_SPLINE_CONT_WEIGHT_CMPLX(X, A, P_in, P_out, W,  C, IERROR)
            ELSE
                CALL CREATE_APPROX_SPLINE_CONT_WEIGHT_CMPLX(X, A, P_in, P_out, W,  C)
            ENDIF
        ENDIF
        A(P_out+1:, : )=C_ZERO
        A(0:P_out, 1: SIZE(X)-1 )=C

    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_CMPLX(X, A, P_in, P_out, S_max,  C, IERROR)
        INTEGER,INTENT(IN) ::  P_in, P_out, S_max
        REAL(DP),INTENT(IN) :: X(0:) 
        COMPLEX(DP),INTENT(IN) :: A(0:, 1:) 
        COMPLEX(DP),INTENT(OUT) :: C(0:, 1:)
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        COMPLEX(DP)::TMP(0:P_out, SIZE(C, 2))
        INTEGER ::N

        IF (PRESENT(IERROR)) IERROR=0

        IF (P_in> SIZE(A, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-1
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF INPUT IS INCONSISTENT WITH SHAPE OF A:", P_in, SIZE(A,1)
                STOP 30
            ENDIF
        ENDIF

        IF (P_out> SIZE(C, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(C, 1)
                STOP 30
            ENDIF
        ENDIF
        N=SIZE(C,2)
        IF (N >  SIZE(X)-1 ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF OUTPUT POLYNOMIALS AND INTERVALS ARE INCONSITENT", N, SIZE(X)
                STOP 30
            ENDIF
        ENDIF
        IF (N >  SIZE(A,2) ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF INPUT AND  OUTPUT POLYNOMIALS INCONSITENT", N, SIZE(A,2)
                STOP 30
            ENDIF
        ENDIF

        IF (PRESENT(IERROR)) THEN
            CALL CALC_APPROX_SPLINE_COEFFS(X, A, N,  P_in, P_out, S_max, TMP, IERROR)
        ELSE
            CALL CALC_APPROX_SPLINE_COEFFS(X, A, N,  P_in, P_out, S_max, TMP)
        ENDIF
        C(P_out+1:, : )=0
        C(0:P_out, : )=TMP
    ENDSUBROUTINE 

    SUBROUTINE CREATE_APPROX_SPLINE_CONT_WEIGHT_CMPLX(X, A, P_in, P_out, W,  RES, IERROR)
        INTEGER,INTENT(IN) ::  P_in, P_out
        REAL(DP),INTENT(IN) :: X(0:) 
        COMPLEX(DP),INTENT(IN) :: A(0:, 1:) 
        COMPLEX(DP),INTENT(IN) :: W(1:) 
        COMPLEX(DP),INTENT(OUT) :: RES(0:, 1:)
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        COMPLEX(DP)::TMP(0:P_out, SIZE(RES, 2))
        INTEGER ::N

        IF (PRESENT(IERROR)) IERROR=0

        IF (P_in> SIZE(A, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-1
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF INPUT IS INCONSISTENT WITH SHAPE OF A:", P_in, SIZE(A,1)
                STOP 30
            ENDIF
        ENDIF

        IF (P_out> SIZE(RES, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(RES, 1)
                STOP 30
            ENDIF
        ENDIF
        N=SIZE(RES,2)
        IF (N >  SIZE(X)-1 ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF OUTPUT POLYNOMIALS AND INTERVALS ARE INCONSITENT", N, SIZE(X)
                STOP 30
            ENDIF
        ENDIF
        IF (N >  SIZE(A,2) ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF INPUT AND  OUTPUT POLYNOMIALS INCONSITENT", N, SIZE(A,2)
                STOP 30
            ENDIF
        ENDIF
        IF (N >  SIZE(W) ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF OUTPUT POLYNOMIALS AND WEIGHTS ARE INCONSITENT", N, SIZE(W)
                STOP 30
            ENDIF
        ENDIF
        IF (PRESENT(IERROR)) THEN 
            CALL CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT(X, A, N,  P_in, P_out, W, TMP, IERROR)
        ELSE
            CALL CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT(X, A, N,  P_in, P_out, W, TMP)
        ENDIF
        RES(P_out+1:, : )=R_ZERO
        RES(0:P_out, : )=TMP
    ENDSUBROUTINE 

    SUBROUTINE CALC_APPROX_SPLINE_COEFFS_CMPLX(Y, C, N,  P_in, P_out, S_max, F, IERROR)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN) :: N, P_in, P_out, S_max
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_out, N)
        INTEGER, INTENT(OUT), OPTIONAL :: IERROR
        COMPLEX(DP) :: B(N*(P_out+S_max+2)-S_max-1)
        COMPLEX(DP) :: AB(3*(P_out+S_max+1)+1,SIZE(B))
        INTEGER::I,  N2,  M, J, II 
        INTEGER::IPIV( SIZE(B) ), INFO
        IF (PRESENT(IERROR)) IERROR=0
        AB=0.0_DP
        B=0.0_DP
        M=P_out+S_max+1

        N2=SIZE(B)
        II = S_max+25*P_out+5*P_in
        SELECT CASE(II) 
#ifdef compile_all
        CASE(25) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_1_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_1_0_0.inc'
#endif 
        CASE(30) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_1_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_1_0_1.inc' 
        CASE(123) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_4.inc' 
        CASE(122) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_4.inc' 
#ifdef compile_all
        CASE(50) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_0_0.inc' 
        CASE(51) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_1_0.inc' 
        CASE(55) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_0_1.inc' 
        CASE(56) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_1_1.inc' 
        CASE(60) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_0_2.inc' 
        CASE(61) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_1_2.inc' 
        CASE(75) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_0.inc' 
        CASE(76) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_0.inc' 
        CASE(77) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_0.inc' 
        CASE(80) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_1.inc' 
        CASE(81) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_1.inc' 
        CASE(82) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_1.inc' 
        CASE(85) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_2.inc' 
        CASE(86) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_2.inc' 
        CASE(87) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_2.inc' 
        CASE(90) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_3.inc' 
        CASE(91) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_3.inc'
#endif
        CASE(92) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_3.inc' 
#ifdef compile_all
        CASE(100) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_0.inc' 
        CASE(101) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_0.inc' 
        CASE(102) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_0.inc' 
        CASE(103) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_0.inc' 
        CASE(105) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_1.inc' 
        CASE(106) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_1.inc' 
        CASE(107) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_1.inc' 
        CASE(108) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_1.inc' 
        CASE(110) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_2.inc' 
        CASE(111) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_2.inc' 
        CASE(112) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_2.inc' 
        CASE(113) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_2.inc' 
        CASE(115) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_3.inc' 
        CASE(116) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_3.inc' 
        CASE(117) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_3.inc' 
        CASE(118) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_3.inc' 
        CASE(120) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_4.inc' 
        CASE(121) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_4.inc' 
        CASE(125) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_0.inc' 
        CASE(126) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_0.inc' 
        CASE(127) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_0.inc' 
        CASE(128) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_0.inc' 
        CASE(129) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_0.inc' 
        CASE(130) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_1.inc' 
        CASE(131) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_1.inc' 
        CASE(132) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_1.inc' 
        CASE(133) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_1.inc' 
        CASE(134) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_1.inc' 
        CASE(135) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_2.inc' 
        CASE(136) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_2.inc' 
        CASE(137) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_2.inc' 
        CASE(138) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_2.inc' 
        CASE(139) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_2.inc' 
        CASE(140) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_3.inc' 
        CASE(141) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_3.inc' 
        CASE(142) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_3.inc' 
        CASE(143) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_3.inc' 
        CASE(144) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_3.inc' 
        CASE(145) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_4.inc' 
        CASE(146) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_4.inc' 
        CASE(147) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_4.inc' 
        CASE(148) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_4.inc' 
        CASE(149) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_4.inc' 
        CASE(150) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_5.inc' 
        CASE(151) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_5.inc' 
        CASE(152) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_5.inc' 
        CASE(153) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_5.inc' 
        CASE(154) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_5.inc'
#endif
        CASE DEFAULT 
            IF (PRESENT(IERROR)) THEN
                IERROR=1
                PRINT*, "CODE IN SELECT:", II
                RETURN
            ELSE
                PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                        P_in, P_out, S_max
                STOP 77 
            ENDIF
        END SELECT 


        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        IF (info /= 0 ) THEN
            IF (PRESENT(IERROR)) THEN
                IERROR=info
            ELSE
                PRINT*, "PROBLEMS WITH SOLVING BY ZGBSV. INFO=", info
                STOP 77 
            ENDIF
        ENDIF

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_out)
            J=J+P_out+S_max+2
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALC_APPROX_SPLINE_COEFFS_Y_NEAR_1_CMPLX_INPLACE(Y, C,  P_in, P_out, S_max,IERROR)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN) :: P_in, P_out, S_max
        REAL(DP), INTENT(IN) :: Y(0:)
        COMPLEX(DP), INTENT(INOUT) :: C(0:,1:)
        INTEGER, INTENT(OUT), OPTIONAL :: IERROR
        !COMPLEX(DP) :: B((SIZE(Y)-1)*(P_out+S_max+2)-S_max-1)
        !COMPLEX(DP) :: AB(3*(P_out+S_max+1)+1,SIZE(B))
        COMPLEX(DP), ALLOCATABLE :: B(:)
        COMPLEX(DP), ALLOCATABLE :: AB(:,:)
        INTEGER::I,  N2,  M, J, II, N, INFO 
        !INTEGER::IPIV( SIZE(B) )
        INTEGER, ALLOCATABLE ::IPIV(: )
        ALLOCATE(B((SIZE(Y)-1)*(P_out+S_max+2)-S_max-1))
        ALLOCATE(AB(3*(P_out+S_max+1)+1,SIZE(B)))
        ALLOCATE(IPIV(SIZE(B)))
        AB=C_ZERO
        B= C_ZERO
        M=P_out+S_max+1
        N=SIZE(Y)-1
        N2=SIZE(B)
        II = S_max+25*P_out+5*P_in
        SELECT CASE(II)

        CASE(92) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_2_3.inc' 
#ifdef compile_all
        CASE(56) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_2_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_2_1_1.inc' 
        CASE(30) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_1_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_1_0_1.inc' 
        CASE(25) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_1_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_1_0_0.inc' 
        CASE(50) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_2_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_2_0_0.inc' 
        CASE(51) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_2_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_2_1_0.inc' 
        CASE(55) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_2_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_2_0_1.inc' 
        CASE(60) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_2_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_2_0_2.inc' 
        CASE(61) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_2_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_2_1_2.inc' 
        CASE(75) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_0_0.inc' 
        CASE(76) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_1_0.inc' 
        CASE(77) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_2_0.inc' 
        CASE(80) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_0_1.inc' 
        CASE(81) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_1_1.inc' 
        CASE(82) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_2_1.inc' 
        CASE(85) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_0_2.inc' 
        CASE(86) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_1_2.inc' 
        CASE(87) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_2_2.inc' 
        CASE(90) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_0_3.inc' 
        CASE(91) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_3_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_3_1_3.inc' 
        CASE(100) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_0_0.inc' 
        CASE(101) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_1_0.inc' 
        CASE(102) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_2_0.inc' 
        CASE(103) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_3_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_3_0.inc' 
        CASE(105) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_0_1.inc' 
        CASE(106) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_1_1.inc' 
        CASE(107) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_2_1.inc' 
        CASE(108) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_3_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_3_1.inc' 
        CASE(110) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_0_2.inc' 
        CASE(111) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_1_2.inc' 
        CASE(112) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_2_2.inc' 
        CASE(113) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_3_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_3_2.inc' 
        CASE(115) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_0_3.inc' 
        CASE(116) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_1_3.inc' 
        CASE(117) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_2_3.inc' 
        CASE(118) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_3_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_3_3.inc' 
        CASE(120) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_0_4.inc' 
        CASE(121) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_1_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_1_4.inc' 
        CASE(122) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_2_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_2_4.inc' 
        CASE(123) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_4_3_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_4_3_4.inc' 
        CASE(125) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_0_0.inc' 
        CASE(126) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_1_0.inc' 
        CASE(127) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_2_0.inc' 
        CASE(128) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_3_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_3_0.inc' 
        CASE(129) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_4_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_4_0.inc' 
        CASE(130) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_0_1.inc' 
        CASE(131) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_1_1.inc' 
        CASE(132) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_2_1.inc' 
        CASE(133) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_3_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_3_1.inc' 
        CASE(134) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_4_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_4_1.inc' 
        CASE(135) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_0_2.inc' 
        CASE(136) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_1_2.inc' 
        CASE(137) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_2_2.inc' 
        CASE(138) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_3_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_3_2.inc' 
        CASE(139) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_4_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_4_2.inc' 
        CASE(140) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_0_3.inc' 
        CASE(141) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_1_3.inc' 
        CASE(142) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_2_3.inc' 
        CASE(143) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_3_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_3_3.inc' 
        CASE(144) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_4_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_4_3.inc' 
        CASE(145) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_0_4.inc' 
        CASE(146) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_1_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_1_4.inc' 
        CASE(147) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_2_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_2_4.inc' 
        CASE(148) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_3_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_3_4.inc' 
        CASE(149) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_4_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_4_4.inc' 
        CASE(150) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_0_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_0_5.inc' 
        CASE(151) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_1_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_1_5.inc' 
        CASE(152) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_2_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_2_5.inc' 
        CASE(153) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_3_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_3_5.inc' 
        CASE(154) 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_matrix_5_4_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_x_near_1_rhs_5_4_5.inc' 
#endif
        CASE DEFAULT 
            IF (PRESENT(IERROR)) THEN
                IERROR=-1
            ELSE
                PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                    P_in, P_out, S_max
                STOP 77 
            ENDIF
        END SELECT 

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        IF (info /= 0 ) THEN
            IF (PRESENT(IERROR)) THEN
                IERROR=info
            ELSE
                PRINT*, "PROBLEMS WITH SOLVING BY ZGBSV. INFO=", info
                PRINT*, P_in, P_out, S_max
                STOP 77 
            ENDIF
        ENDIF

        J=1
        DO I=1,N 
            C(0:P_out,I)=B(J:J+P_out)
            C(P_out+1:,I)=C_ZERO
            J=J+P_out+S_max+2
        ENDDO
        DEALLOCATE(AB, B, IPIV)
    ENDSUBROUTINE


    SUBROUTINE CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT_CMPLX(Y, C, N,  P_in, P_out, sg, F, IERROR)
        EXTERNAL ZGESV
        INTEGER, INTENT(IN) :: N, P_in, P_out
        REAL(DP), INTENT(IN) :: Y(0:N)
        COMPLEX(DP), INTENT(IN) :: C(0:,1:)
        COMPLEX(DP), INTENT(IN) :: sg(0:)
        COMPLEX(DP), INTENT(INOUT)::F(0:P_out, N)
        INTEGER, INTENT(OUT), OPTIONAL :: IERROR
        COMPLEX(DP) :: B(N*(P_out+2)-1)
        COMPLEX(DP) :: AB(3*(P_out+1)+1,SIZE(B))
        INTEGER::I,  N2,  M, J, II 
        INTEGER::IPIV( SIZE(B) ), INFO
        IF (PRESENT(IERROR)) IERROR=0
        AB=0.0_DP
        B=0.0_DP
        M=P_out+1

        N2=SIZE(B)

        II = 5*P_out+P_in
        SELECT CASE(II) 
        CASE(5) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_1_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_1_0_0.inc' 
        CASE(6) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_1_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_1_0_1.inc' 
#ifdef compile_all
        CASE(10) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_2_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_2_0_0.inc' 
        CASE(11) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_2_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_2_0_1.inc' 
        CASE(12) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_2_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_2_0_2.inc' 
        CASE(15) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_0.inc' 
        CASE(16) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_1.inc' 
        CASE(17) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_2.inc'
#endif 
        CASE(18) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_3.inc' 
#ifdef compile_all
        CASE(20) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_0.inc' 
        CASE(21) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_1.inc' 
        CASE(22) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_2.inc' 
        CASE(23) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_3.inc' 
        CASE(24) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_4.inc' 
        CASE(25) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_0.inc' 
        CASE(26) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_1.inc' 
        CASE(27) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_2.inc' 
        CASE(28) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_3.inc' 
        CASE(29) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_4.inc' 
        CASE(30) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_5.inc'
#endif 
        CASE DEFAULT 
            IF (PRESENT(IERROR)) THEN
                IERROR=1
            ELSE
                PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS:", P_in, P_out
                STOP 77 
            ENDIF
        END SELECT 

        CALL ZGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        IF (info /= 0 ) THEN
            IF (PRESENT(IERROR)) THEN
                IERROR=info
            ELSE
                PRINT*, "PROBLEMS WITH SOLVING BY ZGBSV. INFO=", info
                STOP 77 
            ENDIF
        ENDIF

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_out)
            J=J+P_out+2
        ENDDO

    ENDSUBROUTINE

#ifdef compile_all
    SUBROUTINE CREATE_APPROX_SPLINE_REAL_INPLACE(X, A, P_in, P_out, S_max, IERROR)
        INTEGER,INTENT(IN) ::  P_in, P_out, S_max
        REAL(DP),INTENT(IN) :: X(0:) 
        REAL(DP),INTENT(INOUT) :: A(0:, 1:) 
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        REAL(DP) :: C(0:P_out, 1:SIZE(X)-1)
        IF (SIZE(X)/=SIZE(A,2)+1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF INTERVALS IS INCONSISTENT WITH SHAPE OF A:", SIZE(X)-1, SIZE(A, 1)
                STOP 31
            ENDIF
        ENDIF
        IF (P_out >SIZE(A,1)) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(A, 1)
                STOP 30
            ENDIF
        ELSE
            IF (PRESENT(IERROR)) THEN 
               CALL CREATE_APPROX_SPLINE(X, A, P_in, P_out, S_max,  C, IERROR)
            ELSE
               CALL CREATE_APPROX_SPLINE(X, A, P_in, P_out, S_max,  C)
            ENDIF
        ENDIF
        A(P_out+1:, : )=0
        A(0:P_out, 1: SIZE(X)-1 )=C
    ENDSUBROUTINE

    SUBROUTINE CREATE_APPROX_SPLINE_REAL(X, A, P_in, P_out, S_max,  C, IERROR)
        INTEGER,INTENT(IN) ::  P_in, P_out, S_max
        REAL(DP),INTENT(IN) :: X(0:) 
        REAL(DP),INTENT(IN) :: A(0:, 1:) 
        REAL(DP),INTENT(OUT) :: C(0:, 1:)
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        REAL(DP)::TMP(0:P_out, SIZE(C, 2))
        INTEGER ::N

        IF (PRESENT(IERROR)) IERROR=0

        IF (P_in> SIZE(A, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-1
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF INPUT IS INCONSISTENT WITH SHAPE OF A:", P_in, SIZE(A,1)
                STOP 30
            ENDIF
        ENDIF

        IF (P_out> SIZE(C, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(C, 1)
                STOP 30
            ENDIF
        ENDIF
        N=SIZE(C,2)
        IF (N >  SIZE(X)-1 ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF OUTPUT POLYNOMIALS AND INTERVALS ARE INCONSITENT", N, SIZE(X)
                STOP 30
            ENDIF
        ENDIF
        IF (N >  SIZE(A,2) ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF INPUT AND  OUTPUT POLYNOMIALS INCONSITENT", N, SIZE(A,2)
                STOP 30
            ENDIF
        ENDIF

        IF (PRESENT(IERROR)) THEN
            CALL CALC_APPROX_SPLINE_COEFFS(X, A, N,  P_in, P_out, S_max, TMP, IERROR)
        ELSE
            CALL CALC_APPROX_SPLINE_COEFFS(X, A, N,  P_in, P_out, S_max, TMP)
        ENDIF
        C(P_out+1:, : )=0
        C(0:P_out, : )=TMP
    ENDSUBROUTINE 

    SUBROUTINE CREATE_APPROX_SPLINE_CONT_WEIGHT_REAL(X, A, P_in, P_out, W,  RES, IERROR)
        INTEGER,INTENT(IN) ::  P_in, P_out
        REAL(DP),INTENT(IN) :: X(0:) 
        REAL(DP),INTENT(IN) :: A(0:, 1:) 
        REAL(DP),INTENT(IN) :: W(1:) 
        REAL(DP),INTENT(OUT) :: RES(0:, 1:)
        INTEGER, OPTIONAL, INTENT (OUT) :: IERROR
        REAL(DP)::TMP(0:P_out, SIZE(RES, 2))
        INTEGER ::N

        IF (PRESENT(IERROR)) IERROR=0

        IF (P_in> SIZE(A, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-1
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF INPUT IS INCONSISTENT WITH SHAPE OF A:", P_in, SIZE(A,1)
                STOP 30
            ENDIF
        ENDIF

        IF (P_out> SIZE(RES, 1)-1) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-2
                RETURN
            ELSE
                PRINT*, "VALUE FOR THE ORDER OF OUTPUT IS INCONSISTENT WITH SHAPE OF A:", P_out, SIZE(RES, 1)
                STOP 30
            ENDIF
        ENDIF
        N=SIZE(RES,2)
        IF (N >  SIZE(X)-1 ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-3
                RETURN
            ELSE
                PRINT*, "NUMBER OF OUTPUT POLYNOMIALS AND INTERVALS ARE INCONSITENT", N, SIZE(X)
                STOP 30
            ENDIF
        ENDIF
        IF (N >  SIZE(A,2) ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF INPUT AND  OUTPUT POLYNOMIALS INCONSITENT", N, SIZE(A,2)
                STOP 30
            ENDIF
        ENDIF
        IF (N >  SIZE(W) ) THEN
            IF (PRESENT(IERROR) ) THEN
                IERROR=-4
                RETURN
            ELSE
                PRINT*, "NUMBER OF OUTPUT POLYNOMIALS AND WEIGHTS ARE INCONSITENT", N, SIZE(W)
                STOP 30
            ENDIF
        ENDIF
        IF (PRESENT(IERROR)) THEN 
            CALL CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT(X, A, N,  P_in, P_out, W, TMP, IERROR)
        ELSE
            CALL CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT(X, A, N,  P_in, P_out, W, TMP)
        ENDIF
        RES(P_out+1:, : )=0
        RES(0:P_out, : )=TMP
    ENDSUBROUTINE 

    SUBROUTINE CALC_APPROX_SPLINE_COEFFS_REAL(Y, C, N,  P_in, P_out, S_max, F, IERROR)
        EXTERNAL DGESV
        INTEGER, INTENT(IN) :: N, P_in, P_out, S_max
        REAL(DP), INTENT(IN) :: Y(0:N)
        REAL(DP), INTENT(IN) :: C(0:,1:)
        REAL(DP), INTENT(INOUT)::F(0:P_out, N)
        INTEGER, INTENT(OUT), OPTIONAL :: IERROR
        REAL(DP) :: B(N*(P_out+S_max+2)-S_max-1)
        REAL(DP) :: AB(3*(P_out+S_max+1)+1,SIZE(B))
        INTEGER::I,  N2,  M, J, II 
        INTEGER::IPIV( SIZE(B) ), INFO

        IF (PRESENT(IERROR)) IERROR=0
        AB=0.0_DP
        B=0.0_DP
        M=P_out+S_max+1

        N2=SIZE(B)
        II = S_max+25*P_out+5*P_in
        SELECT CASE(II) 
        CASE(25) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_1_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_1_0_0.inc' 
        CASE(30) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_1_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_1_0_1.inc' 
        CASE(50) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_0_0.inc' 
        CASE(51) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_1_0.inc' 
        CASE(55) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_0_1.inc' 
        CASE(56) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_1_1.inc' 
        CASE(60) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_0_2.inc' 
        CASE(61) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_2_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_2_1_2.inc' 
        CASE(75) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_0.inc' 
        CASE(76) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_0.inc' 
        CASE(77) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_0.inc' 
        CASE(80) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_1.inc' 
        CASE(81) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_1.inc' 
        CASE(82) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_1.inc' 
        CASE(85) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_2.inc' 
        CASE(86) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_2.inc' 
        CASE(87) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_2.inc' 
        CASE(90) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_0_3.inc' 
        CASE(91) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_1_3.inc' 
        CASE(92) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_3_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_3_2_3.inc' 
        CASE(100) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_0.inc' 
        CASE(101) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_0.inc' 
        CASE(102) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_0.inc' 
        CASE(103) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_0.inc' 
        CASE(105) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_1.inc' 
        CASE(106) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_1.inc' 
        CASE(107) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_1.inc' 
        CASE(108) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_1.inc' 
        CASE(110) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_2.inc' 
        CASE(111) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_2.inc' 
        CASE(112) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_2.inc' 
        CASE(113) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_2.inc' 
        CASE(115) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_3.inc' 
        CASE(116) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_3.inc' 
        CASE(117) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_3.inc' 
        CASE(118) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_3.inc' 
        CASE(120) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_0_4.inc' 
        CASE(121) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_1_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_1_4.inc' 
        CASE(122) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_2_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_2_4.inc' 
        CASE(123) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_4_3_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_4_3_4.inc' 
        CASE(125) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_0.inc' 
        CASE(126) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_0.inc' 
        CASE(127) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_0.inc' 
        CASE(128) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_0.inc' 
        CASE(129) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_0.inc' 
        CASE(130) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_1.inc' 
        CASE(131) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_1.inc' 
        CASE(132) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_1.inc' 
        CASE(133) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_1.inc' 
        CASE(134) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_1.inc' 
        CASE(135) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_2.inc' 
        CASE(136) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_2.inc' 
        CASE(137) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_2.inc' 
        CASE(138) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_2.inc' 
        CASE(139) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_2.inc' 
        CASE(140) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_3.inc' 
        CASE(141) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_3.inc' 
        CASE(142) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_3.inc' 
        CASE(143) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_3.inc' 
        CASE(144) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_3.inc' 
        CASE(145) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_4.inc' 
        CASE(146) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_4.inc' 
        CASE(147) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_4.inc' 
        CASE(148) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_4.inc' 
        CASE(149) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_4.inc' 
        CASE(150) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_0_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_0_5.inc' 
        CASE(151) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_1_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_1_5.inc' 
        CASE(152) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_2_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_2_5.inc' 
        CASE(153) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_3_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_3_5.inc' 
        CASE(154) 
            INCLUDE 'legendre_splines_include/approx_spline_matrix_5_4_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_rhs_5_4_5.inc' 
        CASE DEFAULT 
            IF (PRESENT(IERROR)) THEN
                IERROR=1
            ELSE
                PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                        P_in, P_out, S_max
                STOP 77 
            ENDIF
        END SELECT 


        CALL DGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)
        IF (info /= 0 ) THEN
            IF (PRESENT(IERROR)) THEN
                IERROR=info
            ELSE
                PRINT*, "PROBLEMS WITH SOLVING BY DGBSV. INFO=", info
                STOP 77 
            ENDIF
        ENDIF

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_out)
            J=J+P_out+S_max+2
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALC_APPROX_SPLINE_COEFFS_CONT_WEIGHT_REAL(Y, C, N,  P_in, P_out, sg, F, IERROR)
        EXTERNAL DGESV
        INTEGER, INTENT(IN) :: N, P_in, P_out
        REAL(DP), INTENT(IN) :: Y(0:N)
        REAL(DP), INTENT(IN) :: C(0:,1:)
        REAL(DP), INTENT(IN) :: sg(1:)
        REAL(DP), INTENT(INOUT)::F(0:P_out, N)
        INTEGER, INTENT(OUT), OPTIONAL :: IERROR
        REAL(DP) :: B(N*(P_out+2)-1)
        REAL(DP) :: AB(3*(P_out+1)+1,SIZE(B))
        INTEGER::I,  N2,  M, J, II 
        INTEGER::IPIV( SIZE(B) ), INFO
        IF (PRESENT(IERROR)) IERROR=0
        AB=0.0_DP
        B=0.0_DP
        M=P_out+1

        N2=SIZE(B)

        II = 5*P_out+P_in
        SELECT CASE(II) 
        CASE(5) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_1_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_1_0_0.inc' 
        CASE(6) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_1_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_1_0_1.inc' 
        CASE(10) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_2_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_2_0_0.inc' 
        CASE(11) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_2_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_2_0_1.inc' 
        CASE(12) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_2_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_2_0_2.inc' 
        CASE(15) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_0.inc' 
        CASE(16) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_1.inc' 
        CASE(17) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_2.inc' 
        CASE(18) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_3_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_3_0_3.inc' 
        CASE(20) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_0.inc' 
        CASE(21) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_1.inc' 
        CASE(22) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_2.inc' 
        CASE(23) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_3.inc' 
        CASE(24) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_4_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_4_0_4.inc' 
        CASE(25) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_0.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_0.inc' 
        CASE(26) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_1.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_1.inc' 
        CASE(27) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_2.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_2.inc' 
        CASE(28) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_3.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_3.inc' 
        CASE(29) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_4.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_4.inc' 
        CASE(30) 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_matrix_5_0_5.inc' 
            INCLUDE 'legendre_splines_include/approx_spline_cont_weight_rhs_5_0_5.inc' 
        CASE DEFAULT 
            IF (PRESENT(IERROR)) THEN
                IERROR=1
            ELSE
                PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS:", P_in, P_out
                STOP 77 
            ENDIF
        END SELECT 

        CALL DGBSV(N2, M, M, 1, AB, 3*M+1, ipiv, B, N2, info)

        IF (info /= 0 ) THEN
            IF (PRESENT(IERROR)) THEN
                IERROR=info
            ELSE
                PRINT*, "PROBLEMS WITH SOLVING BY DGBSV. INFO=", info
                STOP 77 
            ENDIF
        ENDIF

        J=1
        DO I=1,N 
            F(:,I)=B(J:J+P_out)
            J=J+P_out+2
        ENDDO

    ENDSUBROUTINE
#endif

END MODULE  

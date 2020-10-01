MODULE  DEBUG_UTILITIES
#ifdef __GFORTRAN__
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    INTERFACE PRINT_COMPLEX_MAXIMA
        MODULE PROCEDURE PRINT_COMPLEX_MAXIMA1
        MODULE PROCEDURE PRINT_COMPLEX_MAXIMA2
    ENDINTERFACE

    INTERFACE NANS_IN_ARRAY
        MODULE PROCEDURE NANS_IN_ARRAY_1D
        MODULE PROCEDURE NANS_IN_ARRAY_2D
        MODULE PROCEDURE NANS_IN_ARRAY_3D

        MODULE PROCEDURE NANS_IN_ARRAY_1D_REAL
        MODULE PROCEDURE NANS_IN_ARRAY_2D_REAL
        MODULE PROCEDURE NANS_IN_ARRAY_3D_REAL
    ENDINTERFACE

CONTAINS
    SUBROUTINE PRINT_COMPLEX_MAXIMA1(z)
        COMPLEX(DP)::z
        PRINT*,REAL(z),"+",AIMAG(z),"*%i"
    ENDSUBROUTINE

    SUBROUTINE PRINT_COMPLEX_MAXIMA2(vn,z)
        CHARACTER(len=*),INTENT(IN)::vn
        COMPLEX(DP),INTENT(IN)::z
        PRINT*,vn,":bfloat(",REAL(z),"+",AIMAG(z),"*%i", ");"
    ENDSUBROUTINE

    FUNCTION MULT_FOR_CHECKER(phi_s,phi_r,theta_s,theta_r) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
        REAL(DP)::RES
        REAL(DP)::t_phi,t_theta2
        t_phi=phi_s(2)-phi_s(1)
        t_theta2=ABS((theta_s(2)-theta_s(1))*(theta_r(2)-theta_r(1)))
        RES=t_phi**2*t_theta2*MAXVAL(ABS(COS(theta_s)*COS(theta_r)))&
            &+4.0_DP*t_phi**2*MAXVAL(SIN(theta_s))*MAXVAL(SIN(theta_r))
    ENDFUNCTION

    FUNCTION GET_HALF_ANGLE(phi_s,phi_r,theta_s,theta_r) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_s,phi_r,theta_s,theta_r
        REAL(DP)::RES
        RES=SIN((theta_r-theta_s)*R_HALF)**2&
            &+SIN(theta_r)*SIN(theta_s)&
            &*SIN((phi_r-phi_s)*R_HALF)**2
        RES=SQRT(RES)
        RES=ASIN(RES)
    ENDFUNCTION

    SUBROUTINE STOP_CALCUALTIONS()
        PRINT*,"Something was wrong. I have to halt!"
        STOP
    ENDSUBROUTINE

    SUBROUTINE CHECK_FOR_NANS(N,A)
        INTEGER, INTENT(IN):: N
        COMPLEX(DP), INTENT(IN) :: A(N)
        REAL(DP) :: X, Y
        INTEGER:: I
        DO I=1, N
            X=REAL(A(I), DP)
            Y=AIMAG(A(I))
            IF (ISNAN(X) .OR. ISNAN(Y)) THEN
                PRINT*, I, A(I)
                CALL STOP_CALCUALTIONS
            ENDIF
        ENDDO
    ENDSUBROUTINE


    FUNCTION NANS_IN_ARRAY_1D(A) RESULT(I_pos)
        COMPLEX(DP), INTENT(IN) :: A(:)
        INTEGER :: I_pos
        I_pos=NANS_IN_ARRAY_N(SIZE(A), A)
    ENDFUNCTION

    FUNCTION NANS_IN_ARRAY_2D(A) RESULT(I_pos)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        INTEGER :: I_pos
        I_pos=NANS_IN_ARRAY_N(SIZE(A), A)
    ENDFUNCTION

    FUNCTION NANS_IN_ARRAY_3D(A) RESULT(I_pos)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:)
        INTEGER :: I_pos
        I_pos=NANS_IN_ARRAY_N(SIZE(A), A)
    ENDFUNCTION

    FUNCTION NANS_IN_ARRAY_N(N, A) RESULT(I_pos)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: A(N)
        INTEGER :: I_pos
        INTEGER :: I
        I_pos=-1
        DO I=1, N
            IF (ISNAN(REAL(A(I))) .OR. ISNAN(AIMAG(A(I)))) THEN
                I_pos=I
                RETURN
            ENDIF
        ENDDO
    ENDFUNCTION

    FUNCTION NANS_IN_ARRAY_1D_REAL(A) RESULT(I_pos)
        REAL(DP), INTENT(IN) :: A(:)
        INTEGER :: I_pos
        I_pos=NANS_IN_ARRAY_REAL_N(SIZE(A), A)
    ENDFUNCTION

    FUNCTION NANS_IN_ARRAY_2D_REAL(A) RESULT(I_pos)
        REAL(DP), INTENT(IN) :: A(:,:)
        INTEGER :: I_pos
        I_pos=NANS_IN_ARRAY_REAL_N(SIZE(A), A)
    ENDFUNCTION

    FUNCTION NANS_IN_ARRAY_3D_REAL(A) RESULT(I_pos)
        REAL(DP), INTENT(IN) :: A(:,:,:)
        INTEGER :: I_pos
        I_pos=NANS_IN_ARRAY_REAL_N(SIZE(A), A)
    ENDFUNCTION
    FUNCTION NANS_IN_ARRAY_REAL_N(N, A) RESULT(I_pos)
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: A(N)
        INTEGER :: I_pos
        INTEGER :: I
        I_pos=-1
        DO I=1, N
            IF (ISNAN(A(I)))THEN
                I_pos=I
                RETURN
            ENDIF
        ENDDO
    ENDFUNCTION
#endif
END MODULE  DEBUG_UTILITIES

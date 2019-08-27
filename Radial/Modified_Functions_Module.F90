MODULE  MODIFIED_FUNCTIONS_MODULE
    USE PRECISION_CONTROL_MODULE
!    USE EXPONENTIONAL_INTEGRAL_MODULE
    IMPLICIT NONE
    PRIVATE
    PUBLIC:: EXP_Z
CONTAINS
    ELEMENTAL FUNCTION LOG_SCALED(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        INTEGER::I
        COMPLEX(DP)::A,R
        IF (ABS(z)>0.5_DP) THEN
            RES=(LOG(C_ONE+z)+z*z/C_TWO-z)/z/z
        ELSE
            A=z
            R=C_ZERO
            I=3
            DO 
                R=R+A/I
                A=-z*A
                IF ( ABS(A/R)<ACCURACY) EXIT
                I=I+1
            ENDDO
            RES=R
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_SHIFTED(z) RESULT(RES) !log(1+z)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
        INTEGER::I
        COMPLEX(DP)::A,R
        IF (ABS(z)>0.5_DP) THEN
            RES=LOG(C_ONE+z)
        ELSE
            A=z
            R=C_ZERO
            I=1
            DO 
                R=R+A/I
                A=-z*A
                IF ( ABS(A/R)<ACCURACY/R_TWO) EXIT
                I=I+1
            ENDDO
            RES=R
        ENDIF
    ENDFUNCTION
#define DEBUG
    ELEMENTAL FUNCTION EXP_Z(z) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        COMPLEX(DP)::RES
#ifndef DEBUG
        RES=EXP(z)
#else
        IF ((REAL(z)<EXP_ARG_LIMIT) .AND.(REAL(z)>-EXP_ARG_LIMIT)) THEN
            RES=EXP(z)
        ELSEIF (REAL(z)<=-EXP_ARG_LIMIT) THEN
            RES=C_ZERO
        ELSE
            RES=UNDEFINED
            !            STOP
        ENDIF
#endif
    ENDFUNCTION
END MODULE  Modified_Functions_Module

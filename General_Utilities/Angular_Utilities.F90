MODULE ANGULAR_UTILITIES_MODULE
    USE PRECISION_CONTROL_MODULE
    
    IMPLICIT NONE
    PRIVATE
    
    INTERFACE DEG2RAD
        MODULE PROCEDURE DEG2RAD_INT
        MODULE PROCEDURE DEG2RAD_REAL
    ENDINTERFACE
   
   PUBLIC ::  GET_ANGULAR_DIST
   PUBLIC :: GET_SIN2_COS2, GET_ROTATION_ANGLE_SCALED

   PUBLIC :: DEG2RAD
   PUBLIC :: RAD2DEG

CONTAINS


   PURE SUBROUTINE GET_ANGULAR_DIST(theta1, theta2, phi1, phi2, sin_a2, cos_a)
        REAL(DP), INTENT(IN) :: theta1, theta2, phi1, phi2
        REAL(DP), INTENT(OUT) :: sin_a2
        REAL(DP), INTENT(OUT), OPTIONAL ::  cos_a
        REAL(DP) :: sin_z2, ss
        sin_z2=SIN((phi1-phi2)/R_TWO)**2
        ss=SIN(theta1)*SIN(theta2)*sin_z2

        sin_a2=SIN((theta1-theta2)/R_TWO)**2+ss
        IF (PRESENT(cos_a)) cos_a=R_ONE-R_TWO*sin_a2
    ENDSUBROUTINE


   PURE SUBROUTINE GET_SIN2_COS2(theta1, theta2, phi1, phi2, sin_a2, cos_a2)
        REAL(DP), INTENT(IN) :: theta1, theta2, phi1, phi2
        REAL(DP), INTENT(OUT) :: sin_a2, cos_a2
        REAL(DP) :: sin_z2, ss
        sin_z2=SIN((phi1-phi2)/R_TWO)**2
        ss=SIN(theta1)*SIN(theta2)*sin_z2

        sin_a2=SIN((theta1-theta2)/R_TWO)**2+ss
        cos_a2=COS((theta1-theta2)/R_TWO)**2-ss
    ENDSUBROUTINE

    SUBROUTINE GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, theta, phi, sin_alpha, cos_alpha )
        REAL(DP), INTENT(IN) :: theta_p, phi_p, theta, phi
        REAL(DP), INTENT(OUT) :: cos_alpha, sin_alpha
        REAL(DP) :: z
        z=phi-phi_p
        cos_alpha=SIN(theta-theta_p)+R_TWO*COS(theta)*SIN(theta_p)*SIN(z/R_TWO)**2
        sin_alpha=SIN(theta_p)*SIN(z)
    ENDSUBROUTINE

    ELEMENTAL FUNCTION RAD2DEG(X) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        REAL(DP)::RES
        RES=X/PI*180.0_DP
    ENDFUNCTION

    ELEMENTAL FUNCTION DEG2RAD_REAL(X) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        REAL(DP)::RES
        RES=X/180.0_DP*PI
    ENDFUNCTION

    ELEMENTAL FUNCTION DEG2RAD_INT(X) RESULT(RES)
        INTEGER, INTENT(IN)::X
        REAL(DP)::RES
        RES=REAL(X, DP)/180.0_DP*PI
    ENDFUNCTION
ENDMODULE

MODULE NIE_UTILITIES
    USE PRECISION_CONTROL_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LOGGER_MODULE
    IMPLICIT NONE
    PRIVATE
    TYPE :: NIE_DATA_TYPE

        TYPE (DOMAIN_SHAPE_TYPE) :: Main_Domain

        !----- LOC PLUS DOMAIN LOCATION---------!
        REAL(DP) :: R_plus_bnd(2)
        REAL(DP) :: Theta_plus_bnd(2)
        REAL(DP) :: Phi_plus_bnd(2)

        !---- Rim size in number of cells ---!
        INTEGER :: Nphi_rim(2)
        INTEGER :: Ntheta_rim(2)
        INTEGER :: Nr_rim(2)

        !------ LOC PLUS AT COARSE GRID-----------!

        INTEGER :: Nphi_loc_plus(2)
        INTEGER :: Ntheta_loc_plus(2)
        INTEGER :: Nr_loc_plus(2)

        !------ LOC AT COARSE GRID-----------!

        INTEGER :: Nphi_loc(2)
        INTEGER :: Ntheta_loc(2)
        INTEGER :: Nr_loc(2)


        CHARACTER(len=:), ALLOCATABLE :: NIE_input_file
    ENDTYPE
    
    INTERFACE INSIDE_LOCAL_DOMAIN
        MODULE PROCEDURE INSIDE_LOCAL_DOMAIN_COORDS
        MODULE PROCEDURE INSIDE_LOCAL_DOMAIN_COARSE_GRID
    ENDINTERFACE

    INTERFACE INSIDE_RIM_DOMAIN
        MODULE PROCEDURE INSIDE_RIM_DOMAIN_COORDS
    ENDINTERFACE

    PUBLIC :: NIE_DATA_TYPE
    PUBLIC :: INSIDE_LOCAL_DOMAIN
    PUBLIC :: INSIDE_RIM_DOMAIN

    PUBLIC :: R_COORD_IN_MAIN_DOMAIN
    PUBLIC :: THETA_COORD_IN_MAIN_DOMAIN
    PUBLIC :: PHI_COORD_IN_MAIN_DOMAIN

    PUBLIC :: R_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: THETA_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: PHI_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: ARE_CONSISTED_DOMAINS
    CONTAINS


       PURE FUNCTION INSIDE_LOCAL_DOMAIN_COORDS(NIE, r, theta, phi) RESULT(RES)
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: r, theta, phi
            LOGICAL :: RES

            RES= r>=NIE%Main_domain%r(NIE%Nr_loc(1)-1) 
            RES= r<=NIE%Main_domain%r(NIE%Nr_loc(2)) .AND. RES 

            RES= theta>=NIE%Main_domain%thetas(NIE%Ntheta_loc(1)-1) .AND. RES 
            RES= theta<=NIE%Main_domain%thetas(NIE%Ntheta_loc(2)) .AND. RES 

            RES= phi>=NIE%Main_domain%phis(NIE%Nphi_loc(1)-1) .AND. RES
            RES= phi<=NIE%Main_domain%phis(NIE%Nphi_loc(2)) .AND. RES

        ENDFUNCTION

       PURE FUNCTION INSIDE_LOCAL_PLUS_DOMAIN_COORDS(NIE, r, theta, phi) RESULT(RES)
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: r, theta, phi
            LOGICAL :: RES

            RES= r>=NIE%Main_domain%r(NIE%Nr_loc_plus(1)-1) 
            RES= r<=NIE%Main_domain%r(NIE%Nr_loc_plus(2)) .AND. RES 

            RES= theta>=NIE%Main_domain%thetas(NIE%Ntheta_loc_plus(1)-1) .AND. RES 
            RES= theta<=NIE%Main_domain%thetas(NIE%Ntheta_loc_plus(2)) .AND. RES 

            RES= phi>=NIE%Main_domain%phis(NIE%Nphi_loc_plus(1)-1) .AND. RES
            RES= phi<=NIE%Main_domain%phis(NIE%Nphi_loc_plus(2)) .AND. RES

        ENDFUNCTION

       PURE FUNCTION INSIDE_RIM_DOMAIN_COORDS(NIE, r, theta, phi) RESULT(RES)
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: r, theta, phi
            LOGICAL :: RES
            RES= .NOT. INSIDE_LOCAL_DOMAIN_COORDS(NIE, r, theta, phi)
            RES= RES .AND. INSIDE_LOCAL_PLUS_DOMAIN_COORDS(NIE, r, theta, phi)
        ENDFUNCTION

       PURE FUNCTION INSIDE_LOCAL_DOMAIN_COARSE_GRID(NIE, Ir, Itheta, Iphi) RESULT(RES)
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
            LOGICAL :: RES

            RES= Ir>=NIE%Nr_loc(1) 
            RES= Ir<=NIE%Nr_loc(2) .AND. RES 

            RES= Itheta>=NIE%Ntheta_loc(1) .AND. RES 
            RES= Itheta<=NIE%Ntheta_loc(2) .AND. RES 

            RES= Iphi>=NIE%Nphi_loc(1) .AND. RES
            RES= Iphi<=NIE%Nphi_loc(2) .AND. RES 

        ENDFUNCTION

        FUNCTION R_COORD_IN_MAIN_DOMAIN(NIE, r) RESULT(RES) 
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: r
            INTEGER :: RES
            RES=GET_CELL_INDEX(r, NIE%Main_Domain%r)
        ENDFUNCTION

        FUNCTION THETA_COORD_IN_MAIN_DOMAIN(NIE, theta) RESULT(RES) 
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: theta
            INTEGER :: RES
            RES=GET_CELL_INDEX(theta, NIE%Main_Domain%thetas)
        ENDFUNCTION

        FUNCTION PHI_COORD_IN_MAIN_DOMAIN(NIE, phi) RESULT(RES) 
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: phi
            INTEGER :: RES
            RES=GET_CELL_INDEX(phi, NIE%Main_Domain%phis)
        ENDFUNCTION

        FUNCTION R_COORD_IN_LOC_PLUS_DOMAIN(NIE, r) RESULT(RES) 
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: r
            INTEGER :: RES
            RES=R_COORD_IN_MAIN_DOMAIN(NIE, r)
            RES=RES-NIE%Nr_loc_plus(1)+1
        ENDFUNCTION

        FUNCTION THETA_COORD_IN_LOC_PLUS_DOMAIN(NIE, theta) RESULT(RES) 
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: theta
            INTEGER :: RES
            RES=THETA_COORD_IN_MAIN_DOMAIN(NIE, theta)
            RES=RES-NIE%Ntheta_loc_plus(1)+1
        ENDFUNCTION

        FUNCTION PHI_COORD_IN_LOC_PLUS_DOMAIN(NIE, phi) RESULT(RES) 
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE
            REAL(DP), INTENT(IN) :: phi
            INTEGER :: RES
            RES=PHI_COORD_IN_MAIN_DOMAIN(NIE, phi)
            RES=RES-NIE%Nphi_loc_plus(1)+1
        ENDFUNCTION

        FUNCTION ARE_CONSISTED_DOMAINS(NIE_domain, Anomaly) RESULT(RES)
            TYPE(NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
            TYPE (DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            LOGICAL :: RES
            REAL(DP) :: phi2, theta2, r2
            INTEGER :: Nphi2
            phi2=Anomaly%phis(Anomaly%Nphi)
            theta2=Anomaly%thetas(Anomaly%Ntheta)
            r2=Anomaly%r(Anomaly%Nr)
            RES=.TRUE.
            RES= ABS(r2/NIE_domain%R_plus_bnd(2)-R_ONE) <R_ACCURACY .AND. RES
            RES= ABS(Anomaly%r(0)/NIE_domain%R_plus_bnd(1)-R_ONE) <R_ACCURACY .AND. RES

            RES= ABS(theta2/NIE_domain%Theta_plus_bnd(2)-R_ONE) <R_ACCURACY .AND. RES
            RES= ABS(phi2/NIE_domain%Phi_plus_bnd(2)-R_ONE) <R_ACCURACY .AND. RES

            IF ( MIN(Anomaly%phis(0), NIE_domain%Phi_plus_bnd(1)) > R_ACCURACY) THEN
                RES= ABS(Anomaly%phis(0)/NIE_domain%Phi_plus_bnd(1)-R_ONE) <R_ACCURACY .AND. RES
            ELSE
                RES=ABS(Anomaly%phis(0)-NIE_domain%Phi_plus_bnd(1))<R_ACCURACY .AND. RES
            ENDIF

            IF (MIN(Anomaly%thetas(0), NIE_domain%Theta_plus_bnd(1))>R_ACCURACY) THEN
                RES= ABS(Anomaly%thetas(0)/NIE_domain%Theta_plus_bnd(1)-R_ONE) <R_ACCURACY .AND. RES
            ELSE
                RES=ABS(Anomaly%thetas(0)-NIE_domain%Theta_plus_bnd(1))<R_ACCURACY .AND. RES
            ENDIF
            Nphi2=NIE_domain%Nphi_loc_plus(2)-NIE_domain%Nphi_loc_plus(1)+1
            IF ( MODULO(Anomaly%Nphi, Nphi2)/=0 ) THEN
                CALL PRINTF_ERR("Inconsitent discretizations along Phi: ", [Nphi2, Anomaly%Nphi])
                RES=.FALSE.
            ENDIF
        ENDFUNCTION
ENDMODULE

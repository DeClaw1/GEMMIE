MODULE NIE_UTILITIES
    USE PRECISION_CONTROL_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LOGGER_MODULE
    USE LEGENDRE_SPLINES_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE  
    USE MPI_UTILITIES_MODULE
    USE LEGENDRE_POLYNOMIALS
    USE CARTESIAN_DATA_TYPES
    USE CTL_TYPES_MODULE
    USE ARRAYS_UTILITIES   
    IMPLICIT NONE
    PRIVATE


    INTERFACE INSIDE_LOCAL_DOMAIN
        MODULE PROCEDURE INSIDE_LOCAL_DOMAIN_COORDS
        MODULE PROCEDURE INSIDE_LOCAL_DOMAIN_COARSE_GRID
        MODULE PROCEDURE INSIDE_LOCAL_DOM_SPH_TO_CART
    ENDINTERFACE

    INTERFACE INSIDE_RIM_DOMAIN
        MODULE PROCEDURE INSIDE_RIM_DOMAIN_COORDS
    ENDINTERFACE

    INTERFACE ARE_CONSISTED_DOMAINS
        MODULE PROCEDURE ARE_CONSISTED_DOMAINS_CART
        MODULE PROCEDURE ARE_CONSISTED_DOMAINS_SPH
    ENDINTERFACE

    TYPE INTERPOLATE_SPH_TYPE
        TYPE(S2S_NIE_DATA_TYPE), POINTER :: NIE_domain
        COMPLEX(DP), ALLOCATABLE :: F_interp(:, :, :, :, :, :, :)
    ENDTYPE

    PUBLIC :: INSIDE_LOCAL_DOMAIN
    PUBLIC :: INSIDE_RIM_DOMAIN

    PUBLIC :: R_COORD_IN_MAIN_DOMAIN
    PUBLIC :: Z_INDEX_IN_MAIN_DOMAIN
    PUBLIC :: X_INDEX_IN_MAIN_DOMAIN
    PUBLIC :: Y_INDEX_IN_MAIN_DOMAIN
    PUBLIC :: THETA_COORD_IN_MAIN_DOMAIN
    PUBLIC :: PHI_COORD_IN_MAIN_DOMAIN

    PUBLIC :: R_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: Z_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: THETA_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: PHI_COORD_IN_LOC_PLUS_DOMAIN
    PUBLIC :: ARE_CONSISTED_DOMAINS
    PUBLIC :: PREPARE_INTERPOLANT
    PUBLIC :: CALCULATE_BY_INTERPOLANT
    PUBLIC :: GET_PROJECTION_COEFFS

    PUBLIC :: SMOOTH_ALONG_X
    PUBLIC :: SMOOTH_ALONG_Y
    PUBLIC :: SMOOTH_ALONG_Z

    PUBLIC :: INTERPOLATE_SPH_TYPE
    PUBLIC :: PREPARE_INTERPOLANT_FOR_SPH_TO_CART
    PUBLIC :: CALCULATE_FIELD_BY_INTERP_SHS_PWC_WRP
    PUBLIC :: CALCULATE_FIELD_BY_INTERP_SHS_POL_WRP
CONTAINS

    PURE FUNCTION INSIDE_LOCAL_DOMAIN_COORDS(NIE, z, x ,y) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: z ,x ,y
        LOGICAL :: RES
        IF (ALLOCATED(NIE%SPH_Main_Domain)) THEN
            RES=INSIDE_LOCAL_DOMAIN_COORDS_SPH(NIE, z, x,y)
        ELSE
            RES=INSIDE_LOCAL_DOMAIN_COORDS_CART(NIE, z, x,y)
        ENDIF

            
    ENDFUNCTION
    PURE FUNCTION INSIDE_LOCAL_DOMAIN_COORDS_SPH(NIE, r, theta, phi) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: r, theta, phi
        LOGICAL :: RES

        RES= r>=NIE%SPH_Main_domain%r(NIE%Nr_loc_dom(1)-1) 
        RES= r<=NIE%SPH_Main_domain%r(NIE%Nr_loc_dom(2)) .AND. RES 

        RES= theta>=NIE%SPH_Main_domain%thetas(NIE%Ntheta_loc_dom(1)-1) .AND. RES 
        RES= theta<=NIE%SPH_Main_domain%thetas(NIE%Ntheta_loc_dom(2)) .AND. RES 

        RES= phi>=NIE%SPH_Main_domain%phis(NIE%Nphi_loc_dom(1)-1) .AND. RES
        RES= phi<=NIE%SPH_Main_domain%phis(NIE%Nphi_loc_dom(2)) .AND. RES

    ENDFUNCTION

    PURE FUNCTION INSIDE_LOCAL_DOMAIN_COORDS_CART(NIE, z, x ,y) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: z ,x ,y
        REAL(DP) :: xd(2), yd(2)
        LOGICAL :: RES

        ASSOCIATE(Domain=>NIE%Cart_Main_Domain)
            RES= z>=Domain%z(NIE%Nr_loc_dom(1)-1) 
            RES= z<=Domain%z(NIE%Nr_loc_dom(2)) .AND. RES 

            xd(1)=(NIE%Ntheta_loc_dom(1)-1)*Domain%dx-Domain%X_origin
            xd(2)=(NIE%Ntheta_loc_dom(2))*Domain%dx-Domain%X_origin

            yd(1)=(NIE%Nphi_loc_dom(1)-1)*Domain%dy-Domain%Y_origin
            yd(2)=(NIE%Nphi_loc_dom(2))*Domain%dy-Domain%Y_origin
            
            RES= x>=xd(1) .AND. x<=xd(2) .AND. RES
            RES= y>=yd(1) .AND. y<=yd(2) .AND. RES

        END ASSOCIATE
    ENDFUNCTION

    PURE FUNCTION INSIDE_LOCAL_PLUS_DOMAIN_COORDS(NIE, r, theta, phi) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: r, theta, phi
        LOGICAL :: RES

        RES= r>=NIE%SPH_Main_domain%r(NIE%Nr_loc_plus_dom(1)-1) 
        RES= r<=NIE%SPH_Main_domain%r(NIE%Nr_loc_plus_dom(2)) .AND. RES 

        RES= theta>=NIE%SPH_Main_domain%thetas(NIE%Ntheta_loc_plus_dom(1)-1) .AND. RES 
        RES= theta<=NIE%SPH_Main_domain%thetas(NIE%Ntheta_loc_plus_dom(2)) .AND. RES 

        RES= phi>=NIE%SPH_Main_domain%phis(NIE%Nphi_loc_plus_dom(1)-1) .AND. RES
        RES= phi<=NIE%SPH_Main_domain%phis(NIE%Nphi_loc_plus_dom(2)) .AND. RES

    ENDFUNCTION

    PURE FUNCTION INSIDE_RIM_DOMAIN_COORDS(NIE, r, theta, phi) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: r, theta, phi
        LOGICAL :: RES
        RES= .NOT. INSIDE_LOCAL_DOMAIN_COORDS(NIE, r, theta, phi)
        RES= RES .AND. INSIDE_LOCAL_PLUS_DOMAIN_COORDS(NIE, r, theta, phi)
    ENDFUNCTION

    PURE FUNCTION INSIDE_LOCAL_DOMAIN_COARSE_GRID(NIE, Ir, Itheta, Iphi) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
        LOGICAL :: RES

        RES= Ir>=NIE%Nr_loc_dom(1) 
        RES= Ir<=NIE%Nr_loc_dom(2) .AND. RES 

        RES= Itheta>=NIE%Ntheta_loc_dom(1) .AND. RES 
        RES= Itheta<=NIE%Ntheta_loc_dom(2) .AND. RES 

        RES= Iphi>=NIE%Nphi_loc_dom(1) .AND. RES
        RES= Iphi<=NIE%Nphi_loc_dom(2) .AND. RES 

    ENDFUNCTION
    PURE FUNCTION INSIDE_LOCAL_PLUS_DOMAIN_COARSE_GRID(NIE, Ir, Itheta, Iphi) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
        LOGICAL :: RES

        RES= Ir>=NIE%Nr_loc_plus_dom(1) 
        RES= Ir<=NIE%Nr_loc_plus_dom(2) .AND. RES 

        RES= Itheta>=NIE%Ntheta_loc_plus_dom(1) .AND. RES 
        RES= Itheta<=NIE%Ntheta_loc_plus_dom(2) .AND. RES 

        RES= Iphi>=NIE%Nphi_loc_plus_dom(1) .AND. RES
        RES= Iphi<=NIE%Nphi_loc_plus_dom(2) .AND. RES 

    ENDFUNCTION
    
    PURE FUNCTION INSIDE_LOCAL_DOM_SPH_TO_CART(NIE, Anomaly, &
            Iz, Ix, Iy) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        LOGICAL :: RES

        RES= Iz >= NIE%Nz_rim(1)+1 
        RES= Iz <= Anomaly%Nz-NIE%Nz_rim(2) .AND. RES 

        RES= Ix >= NIE%Nx_rim(1)+1 .AND. RES
        RES= Ix <= Anomaly%Nx-NIE%Nx_rim(2) .AND. RES 

        RES= Iy >= NIE%Ny_rim(1)+1 .AND. RES
        RES= Iy <= Anomaly%Ny-NIE%Ny_rim(2) .AND. RES 


    ENDFUNCTION


    FUNCTION R_COORD_IN_MAIN_DOMAIN(NIE, r) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: r
        INTEGER :: RES
        RES=BIN_SEARCH_INTERVAL(NIE%SPH_Main_domain%r, r)
    ENDFUNCTION

    FUNCTION Z_INDEX_IN_MAIN_DOMAIN(NIE, z) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: z
        INTEGER :: RES
        RES=BIN_SEARCH_INTERVAL(NIE%Cart_Main_Domain%z, z)
    ENDFUNCTION

    FUNCTION X_INDEX_IN_MAIN_DOMAIN(NIE, x) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: x
        INTEGER :: RES
        RES=GET_CELL_INDEX(x, NIE%Cart_Main_Domain%dx, NIE%Cart_Main_Domain%x_origin)
    ENDFUNCTION

    FUNCTION Y_INDEX_IN_MAIN_DOMAIN(NIE, y) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: y
        INTEGER :: RES
        RES=GET_CELL_INDEX(y, NIE%Cart_Main_Domain%dy, NIE%Cart_Main_Domain%y_origin)
    ENDFUNCTION

    FUNCTION THETA_COORD_IN_MAIN_DOMAIN(NIE, theta) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: theta
        INTEGER :: RES
        RES=BIN_SEARCH_INTERVAL(NIE%SPH_Main_domain%thetas, theta)
    ENDFUNCTION

    FUNCTION PHI_COORD_IN_MAIN_DOMAIN(NIE, phi) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: phi
        INTEGER :: RES
        RES=BIN_SEARCH_INTERVAL( NIE%SPH_Main_domain%phis, phi)
    ENDFUNCTION

    FUNCTION R_COORD_IN_LOC_PLUS_DOMAIN(NIE, r) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: r
        INTEGER :: RES
        RES=R_COORD_IN_MAIN_DOMAIN(NIE, r)
        RES=RES-NIE%Nr_loc_plus_dom(1)+1
    ENDFUNCTION

    FUNCTION Z_COORD_IN_LOC_PLUS_DOMAIN(NIE, z) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: z
        INTEGER :: RES
        RES=Z_INDEX_IN_MAIN_DOMAIN(NIE, z)
        RES=RES-NIE%Nr_loc_plus_dom(1)+1
    ENDFUNCTION

    FUNCTION THETA_COORD_IN_LOC_PLUS_DOMAIN(NIE, theta) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: theta
        INTEGER :: RES
        RES=THETA_COORD_IN_MAIN_DOMAIN(NIE, theta)
        RES=RES-NIE%Ntheta_loc_plus_dom(1)+1
    ENDFUNCTION

    FUNCTION PHI_COORD_IN_LOC_PLUS_DOMAIN(NIE, phi) RESULT(RES) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE
        REAL(DP), INTENT(IN) :: phi
        INTEGER :: RES
        RES=PHI_COORD_IN_MAIN_DOMAIN(NIE, phi)
        RES=RES-NIE%Nphi_loc_plus_dom(1)+1
    ENDFUNCTION

    FUNCTION ARE_CONSISTED_DOMAINS_SPH(NIE_domain, Anomaly) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE (SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        LOGICAL :: RES
        REAL(DP) :: phi(2), theta(2), r(2)
        INTEGER :: Nphi2
        LOGICAL ::chk

        phi(1)=Anomaly%phis(0)
        theta(1)=Anomaly%thetas(0)
        r(1)=Anomaly%r(0)

        phi(2)=Anomaly%phis(Anomaly%Nphi)
        theta(2)=Anomaly%thetas(Anomaly%Ntheta)
        r(2)=Anomaly%r(Anomaly%Nr)
        RES=.TRUE.

        RES=.TRUE.
        CALL INFORM_WRONG_POSITION("R", r, NIE_domain%R_plus_bnd, chk)
        RES=chk .AND. RES
        CALL INFORM_WRONG_POSITION("Theta", theta, NIE_domain%Theta_plus_bnd, chk)
        RES=chk .AND. RES
        CALL INFORM_WRONG_POSITION("Phi", phi, NIE_domain%Phi_plus_bnd, chk)
        RES=chk .AND. RES
        Nphi2=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        IF ( MODULO(Anomaly%Nphi, Nphi2)/=0 ) THEN
            CALL PRINTF_ERR("Inconsitent discretizations along Phi: ", [Nphi2, Anomaly%Nphi])
            RES=.FALSE.
        ENDIF
    ENDFUNCTION

    FUNCTION ARE_CONSISTED_DOMAINS_CART(NIE_domain, Anomaly) RESULT(RES)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        LOGICAL :: RES
        REAL(DP) :: x(2), y(2), z(2)
        INTEGER :: Nx2, Ny2, Jz(2), Iz
        LOGICAL ::chk

        z(1)=Anomaly%z(0)
        z(2)=Anomaly%z(Anomaly%Nz)

        x(1)=-Anomaly%X_origin
        x(2)=-Anomaly%X_origin+Anomaly%Nx*Anomaly%dx

        y(1)=-Anomaly%Y_origin
        y(2)=-Anomaly%Y_origin+Anomaly%Ny*Anomaly%dy

        RES=.TRUE.
        CALL INFORM_WRONG_POSITION("Z", z, NIE_domain%R_plus_bnd, chk)
        RES=chk .AND. RES
        CALL INFORM_WRONG_POSITION("X", x, NIE_domain%Theta_plus_bnd, chk)
        RES=chk .AND. RES
        CALL INFORM_WRONG_POSITION("Y", y, NIE_domain%Phi_plus_bnd, chk)
        RES=chk .AND. RES

        Ny2=NIE_domain%Nphi_loc_plus_dom(2)-NIE_domain%Nphi_loc_plus_dom(1)+1
        IF ( MODULO(Anomaly%Ny, Ny2)/=0 ) THEN
            CALL PRINTF_ERR("Inconsitent discretizations along Y: ", [Ny2, Anomaly%Ny])
            RES=.FALSE.
        ENDIF

        Nx2=NIE_domain%Ntheta_loc_plus_dom(2)-NIE_domain%Ntheta_loc_plus_dom(1)+1
        IF ( MODULO(Anomaly%Nx, Nx2)/=0 ) THEN
            CALL PRINTF_ERR("Inconsitent discretizations along X: ", [Nx2, Anomaly%Nx])
            RES=.FALSE.
        ENDIF
        DO Iz=1, Anomaly%Nz
            Jz=GET_CELL_INDEX(Anomaly%z(Iz-1:Iz),NIE_domain%Cart_Main_Domain%z);
            IF (Jz(1)/=Jz(2)) THEN
                CALL PRINTF_ERR("Inconsitent discretizations along Z: ", [Anomaly%z(Iz-1:Iz), &
                   NIE_domain%Cart_Main_Domain%z(Jz-1) ])
                RES=.FALSE.
            ENDIF
        ENDDO
    ENDFUNCTION
    
    SUBROUTINE INFORM_WRONG_POSITION(dir, x_n, x_m, chk)
        CHARACTER(len=*), INTENT(IN) :: dir
        REAL(DP), INTENT(IN) :: x_n(2)
        REAL(DP), INTENT(IN) :: x_m(2)
        LOGICAL, INTENT(OUT) :: chk
        chk= ALL(EQ_REALS(x_n, x_m))
        IF (.NOT. chk) THEN
            CALL LOGGER_ERROR("Wrong position along "//dir)
            CALL PRINTF_ERR("Main domain subset:", x_m)
            CALL PRINTF_ERR("Nested domain", x_n)
        ENDIF
    ENDSUBROUTINE


    FUNCTION CALCULATE_BY_INTERPOLANT(r, theta, phi, NIE_domain, F) RESULT(RES)
        REAL(DP), INTENT(IN) ::r(2), theta(2), phi(2)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: F(0:, 1:,&
            0:, 1:, 0:, NIE_domain%Nphi_loc(1):, E_THETA:)
        COMPLEX(DP) :: RES(3)
        REAL(DP) :: r0, theta0, phi0
        INTEGER :: Ir, Itheta, Iphi
        REAL(DP) :: Wr(0:NIE_domain%P_INTERP, 0:0)
        REAL(DP) :: Wtheta (0:NIE_domain%P_INTERP, 0:0)
        REAL(DP) :: Wphi(0:NIE_domain%P_INTERP, 0:0)
        REAL(DP) :: r_main(2), theta_main(2), phi_main(2) 
        INTEGER :: Jr, Jtheta, Jphi, Jc

        RES=C_ZERO
        r0=(r(1)+r(2))/R_TWO
        theta0=(theta(1)+theta(2))/R_TWO
        phi0=(phi(1)+phi(2))/R_TWO

        IF (.NOT. INSIDE_LOCAL_DOMAIN(NIE_domain, r0, theta0, phi0)) RETURN

        Ir=R_COORD_IN_MAIN_DOMAIN(NIE_domain, r0)
        Itheta=THETA_COORD_IN_MAIN_DOMAIN(NIE_domain, theta0)
        Iphi=PHI_COORD_IN_MAIN_DOMAIN(NIE_domain, phi0)
    
        r_main=NIE_domain%SPH_Main_domain%r(Ir-1:Ir)
        theta_main=NIE_domain%SPH_Main_domain%thetas(Itheta-1:Itheta)
        phi_main=NIE_domain%SPH_Main_domain%phis(Iphi-1:Iphi)

        Wr=GET_PROJECTION_COEFFS(r(1), r(2),r_main(1), r_main(2), &
            NIE_domain%P_INTERP, 0)
        Wtheta=GET_PROJECTION_COEFFS(theta(1), theta(2), theta_main(1),&
            theta_main(2), NIE_domain%P_INTERP, 0)
        Wphi=GET_PROJECTION_COEFFS(phi(1), phi(2), phi_main(1), phi_main(2),&
            NIE_domain%P_INTERP, 0)

        Ir=Ir-NIE_domain%Nr_loc_dom(1)+1
        Itheta=Itheta-NIE_domain%Ntheta_loc_dom(1)+1
        Iphi=Iphi-NIE_domain%Nphi_loc_dom(1)+1
        
        RES=C_ZERO
        DO Jc=E_THETA, E_R
            DO Jphi=0, NIE_domain%P_INTERP
                DO Jtheta=0, NIE_domain%P_INTERP
                    DO Jr=0, NIE_domain%P_INTERP
                        RES(Jc)=RES(Jc)+F(Jr, Ir, Jtheta, Itheta, Jphi,&
                            Iphi, Jc)&
                            *Wr(Jr, 0)*Wtheta(Jtheta,0)*Wphi(Jphi,0)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

    ENDFUNCTION
    

    SUBROUTINE PREPARE_INTERPOLANT(NIE_domain, F_in, sig_b, mpi, F_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: F_in(NIE_domain%Nr_loc_dom(1):,&
            NIE_domain%NTheta_loc_dom(1):, E_THETA:, NIE_domain%Nphi_loc(1):)
        COMPLEX(DP), INTENT(IN) :: sig_b(NIE_domain%Nr_loc_dom(1):)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: F_out(0:, NIE_domain%Nr_loc_dom(1):,&
            0:, NIE_domain%NTheta_loc_dom(1):, 0:, NIE_domain%Nphi_loc(1):, E_THETA:)
        INTEGER :: Ic

        F_out=C_ZERO

        DO Ic=E_THETA, E_R
            F_out(0,:,0,:,0,:, Ic)=F_in(&
                NIE_domain%Nr_loc_dom(1):NIE_domain%Nr_loc_dom(2),&
                NIE_domain%Ntheta_loc_dom(1):NIE_domain%Ntheta_loc_dom(2), &
                Ic, NIE_domain%Nphi_loc(1):NIE_domain%Nphi_loc(2))
        ENDDO

        CALL SMOOTH_ALONG_R(NIE_domain, F_out(:,:,:,:,:,:, E_THETA)) 
        CALL SMOOTH_ALONG_PHI(NIE_domain, mpi, F_out(:,:,:,:,:,:, E_THETA)) 
        CALL SMOOTH_ALONG_THETA(NIE_domain, F_out(:,:,:,:,:,:, E_THETA))


        CALL SMOOTH_ALONG_THETA(NIE_domain, F_out(:,:,:,:,:,:, E_PHI)) 
        CALL SMOOTH_ALONG_R(NIE_domain, F_out(:,:,:,:,:,:, E_PHI)) 
        CALL SMOOTH_ALONG_PHI(NIE_domain, mpi, F_out(:,:,:,:,:,:, E_PHI)) 

        CALL SMOOTH_ALONG_PHI(NIE_domain, mpi, F_out(:,:,:,:,:,:, E_R)) 
        CALL SMOOTH_ALONG_THETA(NIE_domain, F_out(:,:,:,:,:,:, E_R))
        IF (ALL( (ABS(sig_b/sig_b(NIE_domain%Nr_loc_dom(1))-C_ONE)<1e-10_DP))) THEN
            CALL SMOOTH_ALONG_R(NIE_domain, F_out(:,:,:,:,:,:, E_R))
        ELSE
            CALL SMOOTH_ALONG_R_W_COND(NIE_domain, sig_b, F_out(:,:,:,:,:,:, E_R))
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_R(NIE_domain, F_out) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(INOUT) :: F_out(0:, NIE_domain%Nr_loc_plus_dom(1):,&
            1:, 1:, 1:, 1:)
        INTEGER :: IERROR
        INTEGER :: Itp, It, Ipp, Ip, S
        IF (NIE_domain%Nr_loc_dom(2)-NIE_domain%Nr_loc_dom(1)==0) RETURN

        S=MAX(NIE_domain%P_INTERP-1,0)
        DO Ip=1,SIZE(F_out, 6)
            DO Ipp=1, SIZE(F_out, 5)
                DO It=1, SIZE(F_out, 4)
                    DO Itp=1, SIZE(F_out, 3) 
                        CALL CREATE_APPROX_SPLINE(NIE_domain%SPH_Main_domain%r(&
                            NIE_domain%Nr_loc_dom(1)-1:NIE_domain%Nr_loc_dom(2)),&
                            F_out(:,:, Itp, It, Ipp, Ip), &
                           NIE_domain%P_INTERP, NIE_domain%P_INTERP, S, IERROR)
                        IF (IERROR/=0) THEN
                            PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                            STOP 45
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        ENDDO


    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_R_W_COND(NIE_domain, csigma, F_out) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: csigma(:)
        COMPLEX(DP), INTENT(INOUT) :: F_out(0:, NIE_domain%Nr_loc_plus_dom(1):,&
            1:, 1:, 1:, 1:)
        INTEGER :: IERROR
        INTEGER :: Itp, It, Ipp, Ip, S
        IF (NIE_domain%Nr_loc_dom(2)-NIE_domain%Nr_loc_dom(1)==0) RETURN

        S=MAX(NIE_domain%P_INTERP-1,0)
        DO Ip=1,SIZE(F_out, 6)
            DO Ipp=1, SIZE(F_out, 5)
                DO It=1, SIZE(F_out, 4)
                    DO Itp=1, SIZE(F_out, 3) 
                        CALL CREATE_APPROX_SPLINE(NIE_domain%SPH_Main_domain%r(&
                            NIE_domain%Nr_loc_dom(1)-1:NIE_domain%Nr_loc_dom(2)),&
                            F_out(:,:, Itp, It, Ipp, Ip), csigma, &
                            NIE_domain%P_INTERP, NIE_domain%P_INTERP, IERROR)
                        IF (IERROR/=0) THEN
                            PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                            STOP 45
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        ENDDO


    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_THETA(NIE_domain, F_out) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(INOUT) :: F_out(1:, 1:,&
            0:, NIE_domain%NTheta_loc_plus_dom(1):, 1:, 1:)
        INTEGER :: IERROR
        INTEGER :: Irp, Ir, Ipp, Ip, S
        IF (NIE_domain%Ntheta_loc_dom(2)-NIE_domain%Ntheta_loc_dom(1)==0) RETURN
        S=MAX(NIE_domain%P_INTERP-1,0)
        DO Ip=1,SIZE(F_out, 6)
            DO Ipp=1, SIZE(F_out, 5)
                DO Ir=1, SIZE(F_out, 2)
                    DO Irp=1, SIZE(F_out, 1) 
                        CALL CREATE_APPROX_SPLINE(NIE_domain%SPH_Main_domain%thetas(&
                            NIE_domain%Ntheta_loc_dom(1)-1:NIE_domain%Ntheta_loc_dom(2)),&
                            F_out(Irp, Ir,:, :, Ipp, Ip), &
                            NIE_domain%P_INTERP, NIE_domain%P_INTERP, S, IERROR)
                        IF (IERROR/=0) THEN
                            PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                            STOP 45
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_PHI(NIE_domain, mpi, F_out)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: F_out(1:, 1:,&
            1:, 1:, 0:, NIE_domain%Nphi_loc(1):)
        INTEGER :: K, FS(6)
        IF (NIE_domain%Nphi_loc_dom(2)-NIE_domain%Nphi_loc_dom(1)==0) RETURN
        FS=SHAPE(F_out)
        K=PRODUCT(FS(1:4))
        IF (mpi%comm_size==1) THEN
            CALL SMOOTH_ALONG_PHI_SERIAL(NIE_domain,K, F_out)
            RETURN
        ENDIF
        CALL SMOOTH_ALONG_PHI_MPI(NIE_domain,K, mpi, F_out)
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_PHI_MPI(NIE_domain, K,  mpi, F_out) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        INTEGER, INTENT(IN) ::K
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: F_out(K, 0: NIE_domain%P_INTERP,&
            NIE_domain%Nphi_loc(1): NIE_domain%Nphi_loc(2))
        COMPLEX(DP), ALLOCATABLE :: TMP1(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP2(:,:,:)
        INTEGER ::  K_loc(2), Ik, Ip, S
        INTEGER :: IERROR
        
        K_loc= GET_SUB_ARRAY_INDEXES(K, mpi)

        ALLOCATE(TMP1(0:NIE_domain%P_INTERP, K, &
            NIE_domain%Nphi_loc(1):NIE_domain%Nphi_loc(2)))
        ALLOCATE(TMP2(0:NIE_domain%P_INTERP,K_loc(1):K_loc(2),&
            NIE_domain%Nphi_loc_dom(1):NIE_domain%Nphi_loc_dom(2)))
        DO Ip=NIE_domain%Nphi_loc(1), NIE_domain%Nphi_loc(2)
            TMP1(:,:, Ip)=TRANSPOSE(F_out(:,:, Ip))
        ENDDO

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(TMP1, mpi, TMP2)

        S=MAX(NIE_domain%P_INTERP-1,0)
        DO Ik=K_loc(1), K_loc(2)
            CALL CREATE_APPROX_SPLINE(NIE_domain%SPH_Main_domain%phis(&
                NIE_domain%Nphi_loc_dom(1)-1:NIE_domain%Nphi_loc_dom(2)),&
                TMP2(:,Ik, : ),&
                NIE_domain%P_INTERP, NIE_domain%P_INTERP, S, IERROR)
            IF (IERROR/=0) THEN
                PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                STOP 45
            ENDIF
        ENDDO

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(TMP2, mpi, TMP1)

        DO Ip=NIE_domain%Nphi_loc(1), NIE_domain%Nphi_loc(2)
            F_out(:,:,Ip)=TRANSPOSE(TMP1(:,:, Ip))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_PHI_SERIAL(NIE_domain, K, F_out) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        INTEGER, INTENT(IN) :: K
        COMPLEX(DP), INTENT(INOUT) :: F_out(K, 0: NIE_domain%P_INTERP, &
            NIE_domain%Nphi_loc_dom(1): NIE_domain%Nphi_loc_dom(2))
        INTEGER :: IERROR
        INTEGER :: Ik, S
        IF (NIE_domain%Nphi_loc_dom(2)-NIE_domain%Nphi_loc_dom(1)==0) RETURN
        S=MAX(NIE_domain%P_INTERP-1,0)
        DO Ik=1, K
            CALL CREATE_APPROX_SPLINE(NIE_domain%SPH_Main_domain%phis(&
                NIE_domain%Nphi_loc_dom(1)-1:NIE_domain%Nphi_loc_dom(2)),&
                F_out(Ik, :, : ),&
                NIE_domain%P_INTERP, NIE_domain%P_INTERP, S, IERROR)
            IF (IERROR/=0) THEN
                PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                STOP 45
            ENDIF
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE SMOOTH_ALONG_X(NIE_domain, F) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(INOUT) :: F(1:, 1:, 1:, 0:, 1:, &
            NIE_domain%Ntheta_loc_plus_dom(1):, 1:)
        INTEGER :: IERROR
        INTEGER :: Iz, Ic, Izp, Iyp, Iy, Px, S
        REAL(DP) :: X(0:NIE_domain%Ntheta_loc_dom(2)-NIE_domain%Ntheta_loc_dom(1))
        COMPLEX(DP) :: TMP(SIZE(F,4),  SIZE(X)-1)
        INTEGER , PARAMETER :: Smooth_lvl=2
        IF (NIE_domain%Ntheta_loc_dom(2)-NIE_domain%Ntheta_loc_dom(1)==0) RETURN
        DO Iy=0, SIZE(X)-1
            X(Iy)=Iy*NIE_domain%Cart_Main_Domain%dx
        ENDDO
        Px=SIZE(F,4)-1
        S=Px-1
        DO Iy=1, SIZE(F,7)
            DO Iyp=1,SIZE(F, 5)
                DO Izp=1, SIZE(F, 3)
                    DO Ic=1, SIZE(F, 2)
                        DO Iz=1, SIZE(F, 1) 
                            TMP=F(Iz, Ic, Izp, :, Iyp, &
                                NIE_domain%Ntheta_loc_dom(1) :NIE_domain%Ntheta_loc_dom(2), Iy)
                            CALL CREATE_APPROX_SPLINE(X, TMP, Px, Px, S, IERROR) 
                            IF (IERROR/=0) THEN
                                IF (IERROR==1) THEN
                                    PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                                        Px, Px, S
                                ENDIF
                                PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                                STOP 45
                            ENDIF
                            F(Iz, Ic, Izp, :, Iyp, &
                                NIE_domain%Ntheta_loc_dom(1) :NIE_domain%Ntheta_loc_dom(2), Iy)=TMP
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_Z(NIE_domain, csigma, F) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: csigma(:)
        COMPLEX(DP), INTENT(INOUT) :: F(:, :,:,:,:,:,:)
        INTEGER :: K, FS(7), Pz
        IF (NIE_domain%Nr_loc_dom(2)-NIE_domain%Nr_loc_dom(1)==0) RETURN
        FS=SHAPE(F)
        K=PRODUCT(FS(4:))
        Pz=FS(3)-1
        IF (ALL( (ABS(csigma/csigma(1)-C_ONE)<1e-10_DP))) THEN
            CALL SMOOTH_ALONG_Z_CONT(NIE_domain, K, Pz, E_Z, F) 
        ELSE
            CALL SMOOTH_ALONG_Z_CONT(NIE_domain, K, Pz, E_Y, F)
            CALL SMOOTH_ALONG_Z_EZ(NIE_domain, K, Pz, csigma,  F) 
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_Z_CONT(NIE_domain, K, Pz, Lc, F) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        INTEGER, INTENT(IN) :: K, Pz, Lc
        COMPLEX(DP), INTENT(INOUT) :: F(&
            NIE_domain%Nr_loc_plus_dom(1):NIE_domain%Nr_loc_plus_dom(2)&
            ,E_X:E_Z, 0: Pz, K)
        INTEGER :: IERROR
        INTEGER ::  Ik, Ic, Ipz, Iz, S
        COMPLEX(DP) :: TMP(0:Pz, NIE_domain%Nr_loc_dom(1) :NIE_domain%Nr_loc_dom(2))
        INTEGER , PARAMETER :: Smooth_lvl=2
        IF (NIE_domain%Nr_loc_dom(2)-NIE_domain%Nr_loc_dom(1)==0) RETURN
        S=Pz-1
        DO Ik=1, K
            DO Ic=E_X, Lc
                DO Iz=NIE_domain%Nr_loc_dom(1) ,NIE_domain%Nr_loc_dom(2)
                    DO Ipz=0, Pz
                        TMP(Ipz, Iz)=F(Iz,Ic, Ipz, Ik)
                    ENDDO
                ENDDO
                CALL CREATE_APPROX_SPLINE(&
                    NIE_domain%Cart_Main_Domain%z(&
                    NIE_domain%Nr_loc_dom(1)-1:NIE_domain%Nr_loc_dom(2)), &
                    TMP, Pz, Pz, S, IERROR) 
                IF (IERROR/=0) THEN
                    IF (IERROR==1) THEN
                        PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                            Pz, Pz, S
                    ENDIF
                    PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                    STOP 45
                ENDIF
                DO Ipz=0, Pz
                    DO Iz=NIE_domain%Nr_loc_dom(1) ,NIE_domain%Nr_loc_dom(2)
                        F(Iz,Ic, Ipz, Ik)=TMP(Ipz, Iz)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_Z_EZ(NIE_domain, K, Pz, csigma,  F) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        INTEGER, INTENT(IN) :: K, Pz
        COMPLEX(DP), INTENT(IN) :: csigma(:)
        COMPLEX(DP), INTENT(INOUT) :: F(&
            NIE_domain%Nr_loc_plus_dom(1):NIE_domain%Nr_loc_plus_dom(2)&
            ,E_X:E_Z, 0: Pz, K)
        INTEGER :: IERROR
        INTEGER ::  Ik,  Ipz, Iz
        COMPLEX(DP) :: TMP(0:Pz, NIE_domain%Nr_loc_dom(1) :NIE_domain%Nr_loc_dom(2))
        IF (NIE_domain%Nr_loc_dom(2)-NIE_domain%Nr_loc_dom(1)==0) RETURN

        DO Ik=1, K
                DO Iz=NIE_domain%Nr_loc_dom(1) ,NIE_domain%Nr_loc_dom(2)
                    DO Ipz=0, Pz
                        TMP(Ipz, Iz)=F(Iz, E_Z, Ipz, Ik)
                    ENDDO
                ENDDO
                CALL CREATE_APPROX_SPLINE(&
                    NIE_domain%Cart_Main_Domain%z(&
                    NIE_domain%Nr_loc_dom(1)-1:NIE_domain%Nr_loc_dom(2)), &
                    TMP,  csigma,    Pz, Pz, IERROR) 
                IF (IERROR/=0) THEN
                    IF (IERROR==1) THEN
                        PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                            Pz, Pz, Pz-1
                    ENDIF
                    PRINT*, IERROR, "??", __FILE__ , " at ", __LINE__
                    STOP 45
                ENDIF
                DO Ipz=0, Pz
                    DO Iz=NIE_domain%Nr_loc_dom(1) ,NIE_domain%Nr_loc_dom(2)
                        F(Iz, E_Z, Ipz, Ik)=TMP(Ipz, Iz)
                    ENDDO
                ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_Y(NIE_domain, mpi, F)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: F(:, :,:,:,:,:,:)
        INTEGER :: K, FS(7), Py, Nx, Ny_loc
        IF (NIE_domain%Nphi_loc_dom(2)-NIE_domain%Nphi_loc_dom(1)==0) RETURN
        FS=SHAPE(F)
        K=PRODUCT(FS(1:4))
        IF (mpi%comm_size==1) THEN
            PRINT*, "NOT IMPLEMENTED"
            PRINT*, "In", __FILE__ , " at ", __LINE__
            STOP 45
            RETURN
        ENDIF
        Py=SIZE(F,5)-1
        Nx=SIZE(F,6)
        Ny_loc=SIZE(F,7)
        CALL SMOOTH_ALONG_Y_MPI(NIE_domain, K, Py, Nx, Ny_loc,  mpi, F)
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_ALONG_Y_MPI(NIE_domain, K, Py, Nx,Ny_loc,  mpi, F) 
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        INTEGER, INTENT(IN) ::K, Py, Nx, Ny_loc
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(INOUT) :: F(K, 0:Py, Nx, Ny_loc)
        COMPLEX(DP), ALLOCATABLE :: TMP1(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP2(:,:,:)
        REAL(DP) :: Y(0:NIE_domain%Nphi_loc_dom(2)-NIE_domain%Nphi_loc_dom(1)+1)
        INTEGER ::  K_loc(2), Ik, Iy, K2, Ix,  Ip,S
        INTEGER , PARAMETER :: Smooth_lvl=2
        INTEGER :: IERROR
        
        K2=K*SIZE(F,3)
        K_loc= GET_SUB_ARRAY_INDEXES(K2, mpi)
        ALLOCATE(TMP1(0:Py, K, SIZE(F,3),  Ny_loc))

        ALLOCATE(TMP2(0:Py,K_loc(1):K_loc(2),&
            NIE_domain%Nphi_loc_plus_dom(1):NIE_domain%Nphi_loc_plus_dom(2)))

        DO Iy=1, Ny_loc
            DO Ix=1, Nx
                DO Ik=1, K
                    TMP1(:, Ik, Ix, Iy)=F(Ik,:,Ix, Iy)
                ENDDO
            ENDDO
        ENDDO

        DO Iy=0, SIZE(Y)-1
            Y(Iy)=Iy*NIE_domain%Cart_Main_Domain%dy
        ENDDO

        S=Py-1
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(TMP1, mpi, TMP2)

        DO Ik=K_loc(1), K_loc(2)
            CALL CREATE_APPROX_SPLINE(Y, TMP2(:,Ik, &
               NIE_domain%Nphi_loc_dom(1): NIE_domain%Nphi_loc_dom(2)),&
               Py, Py, S, IERROR)
            IF (IERROR/=0) THEN
                IF (IERROR==1) THEN
                    PRINT*, "UNSUPPORTED POLYNOMIAL ORDERS OR SMOOTHNESS:",&
                        Py, Py, S
                ENDIF
                PRINT*, IERROR, "?? in", __FILE__ , " at ", __LINE__
                STOP 45
            ENDIF
        ENDDO

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(TMP2, mpi, TMP1)

        DO Iy=1, Ny_loc
            DO Ix=1, Nx
                DO Ip=0, Py
                    DO Ik=1, K
                        F(Ik, Ip, Ix, Iy)=TMP1(Ip, Ik, Ix, Iy)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    

    SUBROUTINE PREPARE_INTERPOLANT_FOR_SPH_TO_CART(NIE_domain, F_in,&
            sig_b, mpi, interp_data)
        TYPE(S2S_NIE_DATA_TYPE), TARGET, INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: F_in(:, :, :,:)
        COMPLEX(DP), INTENT(IN) :: sig_b(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (INTERPOLATE_SPH_TYPE), INTENT(INOUT) :: interp_data
        COMPLEX(DP), ALLOCATABLE :: F_tmp(:,:,:,:,:,:,:)
        INTEGER :: Ic, Nphi
        interp_data%NIE_domain=>NIE_domain

        ALLOCATE(F_tmp(0:NIE_domain%P_INTERP, &
            NIE_domain%Nr_loc_dom(1): NIE_domain%Nr_loc_dom(2), &
            0:NIE_domain%P_INTERP,&
            NIE_domain%Ntheta_loc_dom(1): NIE_domain%Ntheta_loc_dom(2), &
            0:NIE_domain%P_INTERP,&
            NIE_domain%Nphi_loc(1): NIE_domain%Nphi_loc(2), E_THETA:E_R))
        CALL PREPARE_INTERPOLANT(NIE_domain, F_in, sig_b, mpi, F_tmp)


        Nphi=NIE_domain%Nphi_loc_dom(2)-NIE_domain%Nphi_loc_dom(1)+1
        ALLOCATE(interp_data%F_interp(&
            0:NIE_domain%P_INTERP, &
            NIE_domain%Nr_loc_dom(1): NIE_domain%Nr_loc_dom(2), &
            0:NIE_domain%P_INTERP,&
            NIE_domain%Ntheta_loc_dom(1): NIE_domain%Ntheta_loc_dom(2), &
            0:NIE_domain%P_INTERP,&
            1: Nphi,&
            E_THETA:E_R))
        interp_data%F_interp=C_ZERO
        DO Ic=E_THETA, E_R
            interp_data%F_interp(:, :, :, :, :,&
                NIE_domain%Nphi_loc(1): NIE_domain%Nphi_loc(2), Ic)=&
                F_tmp(:, :, :, :, :, :, Ic)
            CALL GATHER_ARRAY(interp_data%F_interp(:, :, :, :, :, :, Ic), &
                mpi)
        ENDDO
        DEALLOCATE(F_tmp)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_BY_INTERP_SHS_POL_WRP(theta, phi, r, p, F)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: F(3)
        SELECTTYPE(p)
            TYPE IS (INTERPOLATE_SPH_TYPE)
                CALL CALCULATE_FIELD_BY_INTERP_POL_SHS(theta, phi, r, &
                   p%NIE_domain, p%F_interp, F)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_FIELD_BY_INTERP_SHS_PWC_WRP(theta, phi, r, p, F)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: F(3)
        SELECTTYPE(p)
            TYPE IS (INTERPOLATE_SPH_TYPE)
                CALL CALCULATE_FIELD_BY_INTERP_PWC_SHS(theta, phi, r, &
                   p%NIE_domain, p%F_interp(:, :, :, :, 1,1,1), F)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_FIELD_BY_INTERP_POL_SHS(theta, phi, r, NIE_domain, &
           F_interp,  F_out)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: F_interp(:, :, :, :, :, :, :)
        COMPLEX(DP), INTENT(INOUT) :: F_out(3)
        COMPLEX(DP) :: Leg_Coeffs_tp(SIZE(F_interp,3), SIZE(F_interp, 5))
        COMPLEX(DP) :: Leg_Coeffs_p(SIZE(F_interp,3))
        REAL(DP) :: r_main(2), theta_main(2), phi_main(2) 
        INTEGER :: Ir, Itheta, Iphi
        INTEGER :: Jc, Jtheta, Jphi

        F_out=C_ZERO
        IF (.NOT. INSIDE_LOCAL_DOMAIN_COORDS_SPH(&
            NIE_domain, r, theta, phi)) RETURN

        Ir=R_COORD_IN_MAIN_DOMAIN(NIE_domain, r)
        Itheta=THETA_COORD_IN_MAIN_DOMAIN(NIE_domain, theta)
        Iphi=PHI_COORD_IN_MAIN_DOMAIN(NIE_domain, phi)
    
        r_main=NIE_domain%SPH_Main_domain%r(Ir-1:Ir)
        theta_main=NIE_domain%SPH_Main_domain%thetas(Itheta-1:Itheta)
        phi_main=NIE_domain%SPH_Main_domain%phis(Iphi-1:Iphi)

        Ir=Ir-NIE_domain%Nr_loc_dom(1)+1
        Itheta=Itheta-NIE_domain%Ntheta_loc_dom(1)+1
        Iphi=Iphi-NIE_domain%Nphi_loc_dom(1)+1

                                
        F_out=C_ZERO
        DO Jc=E_THETA, E_R
            DO Jphi=1, SIZE(F_interp, 5)
                DO Jtheta=1, SIZE(F_interp, 3)
                    Leg_Coeffs_tp(Jtheta, Jphi)=&
                        COMPUTE_LEGENDRE_BASED_POLYNOMIAL(&
                        F_interp(:, Ir, Jtheta, Itheta, Jphi,&
                        Iphi, Jc), r, r_main(1), r_main(2))
                ENDDO
                Leg_Coeffs_p(Jphi)=&
                    COMPUTE_LEGENDRE_BASED_POLYNOMIAL(&
                    Leg_Coeffs_tp(:, Jphi), theta, &
                    theta_main(1), theta_main(2))
            ENDDO
            F_out(Jc)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(&
                Leg_Coeffs_p, phi, &
                phi_main(1), phi_main(2))
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_FIELD_BY_INTERP_PWC_SHS(theta, phi, r, NIE_domain, &
           F_in,  F_out)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        COMPLEX(DP), INTENT(IN) :: F_in(:, :, :, :)
        COMPLEX(DP), INTENT(INOUT) :: F_out(3)
        REAL(DP) :: r_main(2), theta_main(2), phi_main(2) 
        INTEGER :: Ir, Itheta, Iphi

        F_out=C_ZERO
        IF (.NOT. INSIDE_LOCAL_PLUS_DOMAIN_COORDS(&
            NIE_domain, r, theta, phi)) RETURN

        Ir=R_COORD_IN_MAIN_DOMAIN(NIE_domain, r)
        Itheta=THETA_COORD_IN_MAIN_DOMAIN(NIE_domain, theta)
        Iphi=PHI_COORD_IN_MAIN_DOMAIN(NIE_domain, phi)
   
        r_main=NIE_domain%SPH_Main_domain%r(Ir-1:Ir)
        theta_main=NIE_domain%SPH_Main_domain%thetas(Itheta-1:Itheta)
        phi_main=NIE_domain%SPH_Main_domain%phis(Iphi-1:Iphi)

        Ir=Ir-NIE_domain%Nr_loc_plus_dom(1)+1
        Itheta=Itheta-NIE_domain%Ntheta_loc_plus_dom(1)+1
        Iphi=Iphi-NIE_domain%Nphi_loc_plus_dom(1)+1

        F_out=F_in(Ir, Itheta, :, Iphi)                            
    ENDSUBROUTINE
ENDMODULE

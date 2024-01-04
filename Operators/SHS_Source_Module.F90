MODULE  SHS_SOURCE_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GLOBE_1D_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE SOURCES_MODULE
    USE ANGULAR_UTILITIES_MODULE
    USE SPHERICAL_HARMONICS
    IMPLICIT NONE
    PRIVATE

    TYPE EXT_COEFFS_P
        COMPLEX(DP), POINTER :: p(:, :)=>NULL()
    ENDTYPE

    TYPE SHS_1D_DATA
        REAL(DP) :: r_m=EARTH_MEAN_RADIUS
        REAL(DP), ALLOCATABLE :: z(:)
        COMPLEX(DP), ALLOCATABLE :: qt_e(:, :, :)
        COMPLEX(DP), ALLOCATABLE :: qt_h(:, :, :, :)
    ENDTYPE


    PUBLIC :: SHS_1D_DATA, EXT_COEFFS_P
    PUBLIC :: CALCULATE_E_FIELD_BY_SHS_WRP
    PUBLIC :: CALCULATE_H_FIELD_BY_SHS_WRP

    PUBLIC :: PREPARE_COEFFS_FOR_E_BY_SHS
    PUBLIC :: PREPARE_COEFFS_FOR_H_BY_SHS
CONTAINS
    
    SUBROUTINE CALCULATE_E_FIELD_BY_SHS_WRP(theta, phi, r, p, E)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: E(3)
        INTEGER :: N, Iz
        REAL(DP) :: z0 
        SELECTTYPE(p)
            TYPE IS (SHS_1D_DATA)
                N=SIZE(p%qt_e, 2)
                z0=p%r_m-r
                Iz=MINLOC(ABS(p%z-z0),1)
                CALL CALCULATE_E_FIELD_BY_SHS_FOR_SINGLE_SITE(&
                    N, N, theta, phi, p%qt_e(:, :, Iz), E) 
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_H_FIELD_BY_SHS_WRP(theta, phi, r, p, H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: H(3)
        INTEGER :: N, Iz
        REAL(DP) :: z0 
        SELECTTYPE(p)
            TYPE IS (SHS_1D_DATA)
                N=SIZE(p%qt_h, 2)
                z0=p%r_m-r
                Iz=MINLOC(ABS(p%z-z0),1)
                CALL CALCULATE_H_FIELD_BY_SHS_FOR_SINGLE_SITE(&
                    N, N, theta, phi, p%qt_h(:, :, :, Iz), H) 
        ENDSELECT
    ENDSUBROUTINE

    
    SUBROUTINE CALCULATE_E_FIELD_BY_SHS_FOR_SINGLE_SITE(N, N_m, theta_s, phi_s, coeffs, E) 
        INTEGER, INTENT(IN) :: N, N_m
        REAL(DP), INTENT(IN) :: theta_s
        REAL(DP), INTENT(IN) :: phi_s
        COMPLEX(DP), INTENT(IN) :: coeffs(-N_m:N_m, 1:N )
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R)
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        REAL(DP) :: COS_THETAS(1), SIN_THETAS(1)
        COMPLEX(DP) :: EXP_PHI(1:N_m)
        INTEGER :: I_n, I_m

        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1,&
            N, COS_THETAS, SIN_THETAS,  PM, PD)
        E=C_ZERO
        DO I_m=1, N_m
            EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s)
        ENDDO
        DO I_n=1, N

            E(E_PHI)=&
                E(E_PHI)+coeffs(0, I_n)*PD(1, 0,I_n)

            DO I_m=1, MIN(I_n, N_m)

                E(E_THETA)=E( E_THETA)&
                    -C_IONE*I_m*coeffs(I_m, I_n)*PM(1, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(1)&
                    +C_IONE*I_m*coeffs(-I_m, I_n)*PM(1, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(1)

                E(E_PHI)=E(E_PHI)&
                    +coeffs(I_m, I_n)*PD(1, I_m,I_n)*EXP_PHI(I_m)&
                    +coeffs(-I_m, I_n)*PD(1, I_m,I_n)*CONJG(EXP_PHI(I_m))

            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_H_FIELD_BY_SHS_FOR_SINGLE_SITE(N, N_m, theta_s, phi_s, coeffs, H) 
        INTEGER, INTENT(IN) :: N, N_m
        REAL(DP), INTENT(IN) :: theta_s
        REAL(DP), INTENT(IN) :: phi_s
        COMPLEX(DP), INTENT(IN) :: coeffs(-N_m:N_m, 1:N, 1:2 )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R)
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        REAL(DP) :: COS_THETAS(1), SIN_THETAS(1)
        COMPLEX(DP) :: EXP_PHI(1:N_m)
        INTEGER :: I_n, I_m

        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1,&
            N, COS_THETAS, SIN_THETAS,  PM, PD)
        H=C_ZERO
        DO I_m=1, N_m
            EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s)
        ENDDO
        DO I_n=1, N
                H(H_THETA)=&
                    H( H_THETA )-coeffs(0, I_n, 1)*PD(1, 0, I_n)

                H( H_R)=&
                    H( H_R)-coeffs(0, I_n, 2)*PM(1, 0, I_n)

                DO I_m=1, MIN(I_n, N_m)

                    H(H_THETA)=H(H_THETA)&
                        -coeffs(I_m, I_n, 1)*PD(1, I_m, I_n)*EXP_PHI(I_m)&
                        -coeffs(-I_m, I_n, 1)*PD(1, I_m, I_n)*CONJG(EXP_PHI(I_m))

                    H(H_PHI)=H(H_PHI)&
                        -C_IONE*I_m*coeffs(I_m, I_n, 1)*PM(1, I_m, I_n)*EXP_PHI(I_m)/SIN_THETAS(1)&
                        +C_IONE*I_m*coeffs(-I_m, I_n, 1)*PM(1, I_m, I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(1)

                    H(H_R)= H(H_R)&
                        -coeffs(I_m, I_n, 2)*PM(1, I_m, I_n)*EXP_PHI(I_m)&
                        -coeffs(-I_m, I_n, 2)*PM(1, I_m, I_n)*CONJG(EXP_PHI(I_m))

                ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PREPARE_COEFFS_FOR_E_BY_SHS(N, Nz, QT_LAT, ext_coeffs, SHS_1D)
        INTEGER, INTENT(IN) :: N, Nz
        COMPLEX(DP), INTENT(IN) :: QT_LAT(1, N, 3, Nz)
        COMPLEX(DP), INTENT(IN) :: ext_coeffs(-N:N, N)
        TYPE(SHS_1D_DATA), INTENT(INOUT) :: SHS_1D
        INTEGER :: Jm, Jn, Iz
        IF (ALLOCATED(SHS_1D%qt_e)) DEALLOCATE(SHS_1D%qt_e)
        ALLOCATE(SHS_1D%qt_e(-N:N, N, Nz))
        DO Iz=1, Nz
            DO Jn=1, N
                DO Jm=-Jn, Jn
                    SHS_1D%qt_e(Jm, Jn, Iz)=QT_LAT(1, Jn, 1, Iz)&
                        *ext_coeffs(Jm, Jn)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_COEFFS_FOR_H_BY_SHS(N, Nz, QT_LAT, ext_coeffs, SHS_1D)
        INTEGER, INTENT(IN) :: N, Nz
        COMPLEX(DP), INTENT(IN) :: QT_LAT(1, N, 3, Nz)
        COMPLEX(DP), INTENT(IN) :: ext_coeffs(-N:N, N)
        TYPE(SHS_1D_DATA), INTENT(INOUT) :: SHS_1D
        INTEGER :: Jm, Jn, Iz, K
        IF (ALLOCATED(SHS_1D%qt_h)) DEALLOCATE(SHS_1D%qt_h)
        ALLOCATE(SHS_1D%qt_h(-N:N, N, 2,  Nz))
        DO Iz=1, Nz
            DO K=1, 2
                DO Jn=1, N
                    DO Jm=-Jn, Jn
                        SHS_1D%qt_h(Jm, Jn, K , Iz)=QT_LAT(1, Jn, K+1, Iz)&
                            *ext_coeffs(Jm, Jn)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

ENDMODULE  

MODULE  GLOBE_SOURCES
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SPHERICAL_HARMONICS
    USE RADIAL_DATA_TYPES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE

    IMPLICIT NONE
    PRIVATE
    PUBLIC :: EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D
    PUBLIC :: CALCULATE_C1_RESPONSE
    PUBLIC :: CALCULATE_RHS_FOR_IE_BY_SH_COEFFS
CONTAINS

    FUNCTION CALCULATE_C1_RESPONSE(bkg, freqs, theta) RESULT (C)
        TYPE(BACKGROUND_TYPE),   INTENT(INOUT) :: bkg
        REAL(DP), INTENT(IN) :: freqs
        REAL(DP), INTENT(IN) :: theta
        COMPLEX(DP) :: C(3)
        COMPLEX(DP) :: E(E_THETA:E_R)
        COMPLEX(DP) :: H(H_THETA:H_R)
        COMPLEX(DP) :: e_coeffs(-1:1, 1)
        INTEGER :: Nr
        Nr=UBOUND(BKG%r,1)
        CALL SET_FREQUENCY(freqs, bkg)
        e_coeffs=C_ZERO
        e_coeffs(0,1)=C_ONE
        CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg, Nr, e_coeffs,&
            [theta], [R_ZERO], E, H) 
        C=C_ZERO
        C(1)=-BKG%r(Nr)*TAN(theta)/R_TWO*H(H_R)/H(H_THETA)
        C(2)=E(E_PHI)/H(H_THETA)
        !C(3)=E(E_THETA)/H(H_PHI)
    ENDFUNCTION

    SUBROUTINE EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  Nr, external_coeffs, theta_s, phi_s, E, H) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) ::   Nr
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:, :)
        REAL(DP) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E(E_THETA:E_R, SIZE(theta_s), SIZE(phi_s) )
        COMPLEX(DP), INTENT(OUT) :: H(H_THETA:H_R, SIZE(theta_s), SIZE(phi_s) )

        COMPLEX(DP) :: tot_coeffs(-SIZE(external_coeffs,2):SIZE(external_coeffs,2), 1:SIZE(external_coeffs,2), 1:3 )
        INTEGER:: N
        N=SIZE(external_coeffs,2)
        tot_coeffs=GET_TOTAL_EM_COEFFS(bkg, N,  Nr, external_coeffs )
        CALL GET_FIELDS_BY_COEFFICIENTS(N,theta_s, phi_s, tot_coeffs, E, H)
        H=H*bkg%ProblemRadius 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RHS_FOR_IE_BY_SH_COEFFS_OLD(bkg, Anomaly,   external_coeffs,  E_bkg)
        USE GAUSS_INTEGRATION_MODULE
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:, :)
        COMPLEX(DP), INTENT(OUT) :: E_bkg(Anomaly%Nr, Anomaly%Ntheta,&
            &E_THETA:E_R,Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))

        INTEGER, PARAMETER :: Ng=16

        REAL(DP) :: theta_s(Ng, Anomaly%Ntheta)
        REAL(DP) :: phi_s(Ng, Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))
        REAL(DP) :: W_theta(Ng, Anomaly%Ntheta)
        REAL(DP) :: W_phi(Ng, Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))
        COMPLEX(DP) :: tot_coeffs(Anomaly%Nr, -SIZE(external_coeffs,2):SIZE(external_coeffs,2), 1:SIZE(external_coeffs,2),3)
        COMPLEX(DP):: E(Anomaly%Nr, Ng,  E_THETA:E_R,&
            &Ng)

        INTEGER ::  It_g, Ip_g, I_phi, I_theta, Ic, N
        N=SIZE(external_coeffs,2)
        E_bkg=C_ZERO
        DO I_theta=1, Anomaly%Ntheta
            CALL GET_GAUSS_WEIGHTS_NODES(Anomaly%thetas(I_theta-1),&
                Anomaly%thetas(I_theta),theta_s(:, I_theta),W_theta(:, I_theta))
            W_theta(:, I_theta)=W_theta(:, I_theta)*SIN(theta_s(:, I_theta))
            W_theta(:, I_theta)=W_theta(:, I_theta)/SUM(W_theta(:,I_theta))
        ENDDO

        DO I_phi=Anomaly%Nphi_loc(1), Anomaly%Nphi_loc(2)
            CALL GET_GAUSS_WEIGHTS_NODES((I_phi-1)*Anomaly%dphi,&
                (I_phi)*Anomaly%dphi, phi_s(:, I_phi),W_phi(:, I_phi))
            W_phi(:, I_phi)=W_phi(:, I_phi)/Anomaly%dphi
        ENDDO

        tot_coeffs=GET_RADIAL_AVERAGED_E_COEFFS(bkg, Anomaly, N, external_coeffs)

        DO I_phi=Anomaly%Nphi_loc(1), Anomaly%Nphi_loc(2)
            DO I_theta=1, Anomaly%Ntheta

                CALL GET_FIELDS_BY_COEFFICIENTS_AT_MANY_DEPTHS(Anomaly%Nr, Ng, Ng, N,&
                    theta_s(:,I_theta), phi_s(:,I_phi), tot_coeffs, E)

                DO Ic=E_THETA, E_PHI
                    DO It_g=1, Ng
                        DO Ip_g=1, Ng
                            E_bkg(:,I_theta, Ic, I_phi)=E_bkg(:,I_theta, Ic,I_phi)+&
                                W_phi(Ip_g, I_phi)*W_theta(It_g, I_theta)*&
                                E(:,It_g,  Ic,  Ip_g)

                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RHS_FOR_IE_BY_SH_COEFFS(bkg, Anomaly,   external_coeffs,  E_bkg)
        USE GAUSS_INTEGRATION_MODULE
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:, :)
        COMPLEX(DP), INTENT(OUT) :: E_bkg(Anomaly%Nr, Anomaly%Ntheta,&
            &E_THETA:E_R,Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))

        COMPLEX(DP) :: tot_coeffs(Anomaly%Nr, -SIZE(external_coeffs,2):SIZE(external_coeffs,2), 1:SIZE(external_coeffs,2),3)

        INTEGER ::   N

        N=SIZE(external_coeffs,2)
        tot_coeffs=GET_RADIAL_AVERAGED_E_COEFFS(bkg, Anomaly, N, external_coeffs)
        CALL GET_E_FIELD_LAT_INTEGRALS(Anomaly%Nr,  N, Anomaly%dphi,&
           Anomaly%Nphi_loc, Anomaly%thetas,tot_coeffs, E_bkg)

    ENDSUBROUTINE


    FUNCTION GET_TOTAL_EM_COEFFS(bkg, N, Nr, external_coeffs) RESULT (RES)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: N,  Nr
        COMPLEX(DP), INTENT(IN) :: external_coeffs(-N:N, 1:N)
        COMPLEX(DP) :: RES(-N:N, 1:N, 1:3 )

        TYPE(DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP) :: EM_recv_part(3)
        COMPLEX(DP) :: TMP(RC_E_LP:RC_H_RL), cont(2)
        INTEGER :: I_n, I_m, J

        Domain_shape%Mr1=Nr
        Domain_shape%Mr2=UBOUND(bkg%r,1)+1
        Domain_shape%Nr=Domain_shape%Mr2-Domain_shape%Mr1

        Domain=CREATE_RADIAL_DOMAIN(Domain_shape, bkg, mpi,  N)
        
        EM_recv_part=C_ZERO

        DO I_n=1, N
            TMP=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Domain%Layers(Domain%Nr), I_n, AT_LAYER_BOTTOM)

            EM_recv_part(1)=TMP(RC_E_LT)*I_n*PI4
            EM_recv_part(2)=TMP(RC_H_LT)*I_n*PI4
            EM_recv_part(3)=TMP(RC_H_RL)*I_n*PI4

            DO J=Domain%Nr-1, 1, -1
                cont=CONTINUE_FIELD_DOWN(Domain%Layers(J),n)
                EM_recv_part=EM_recv_part*cont(1)
            ENDDO

            DO I_m=-I_n, I_n
                RES(I_m, I_n,:)=external_coeffs(I_m, I_n)*EM_recv_part
            ENDDO

        ENDDO
    ENDFUNCTION

    FUNCTION GET_RADIAL_AVERAGED_E_COEFFS(bkg, Anomaly, N,  external_coeffs) RESULT (RES)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: external_coeffs(-N:N, 1:N)
        COMPLEX(DP) :: RES(Anomaly%Nr, -N:N, 1:N, 3)

        TYPE(DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(BACKGROUND_TYPE)   :: bkg2
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        TYPE(MPI_STATE_TYPE)     :: mpi
        COMPLEX(DP) :: recv_proxy(3)
        COMPLEX(DP) :: A(4,3,1)
        COMPLEX(DP) :: TMP(RC_E_LP:RC_H_RL), cont(2), E_src
        INTEGER :: I_n,  J, L, Ns
        Ns=UBOUND(bkg%r,1)
        CALL ADD_LAYER_TO_DOMAIN(bkg%r(Ns), Anomaly, bkg, Domain_shape, bkg2)
        
        IF (Ns==Anomaly%Mr2+1) THEN
            Domain_shape%Mr2=Domain_shape%Mr2+1
            Domain_shape%Nr=Domain_shape%Nr+1
        ENDIF

        Domain=CREATE_RADIAL_DOMAIN(Domain_shape, bkg2, mpi,  N)
        L=Ns-Anomaly%Mr2-1
        RES=C_ZERO
        DO I_n=1, N
            TMP=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Domain%Layers(Domain_shape%Nr), I_n, AT_LAYER_BOTTOM)
            E_src=TMP(RC_E_LT)*I_n*PI4
            DO J=Domain_shape%Nr-1, Domain_shape%Nr-L ,-1
                cont=CONTINUE_FIELD_DOWN(Domain%Layers(J), I_n)
                E_src=E_src*cont(1)
            ENDDO 
            
            DO J=Domain_shape%Nr-L-1, 1 ,-1

                ASSOCIATE(z=>Domain%Layers(J)%Spherical_Layer%z2,&
                        &s=>Domain%Layers(J)%Spherical_Layer%s,&
                        &r=>Domain%Layers(J)%Spherical_Layer%r2)
                    A =  GET_INTEGRATION_COEFFS_MAIN(z, s, [I_n, I_n])
                ENDASSOCIATE
                recv_proxy= GET_INT_RECV_PROXIES_BND_N(Domain%Layers(J), I_n, A(:,:,1), AT_LAYER_TOP)
                RES(J, -I_n:I_n, I_n,1)=external_coeffs(-I_n:I_n, I_n)*E_src*recv_proxy(1)/&
                    GET_LAYER_VR(Domain%Layers(J)%Spherical_Layer)
                cont=CONTINUE_FIELD_DOWN(Domain%Layers(J), I_n)
                E_src=E_src*cont(1)
            ENDDO
        ENDDO
    ENDFUNCTION

    SUBROUTINE GET_FIELDS_BY_COEFFICIENTS(N,theta_s, phi_s, coeffs, E, H) 
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:N, 1:N, 1:3 )
        COMPLEX(DP), INTENT(OUT) :: E(E_THETA:E_R,SIZE(theta_s), SIZE(phi_s)  )
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: H(H_THETA:H_R,SIZE(theta_s), SIZE(phi_s)  )
        REAL(DP) :: PM(SIZE(theta_s),0:N, 0:N)
        REAL(DP) :: PD(SIZE(theta_s), 0:N, 0:N)
        REAL(DP) :: COS_THETAS(SIZE(theta_s)), SIN_THETAS(SIZE(theta_s))
        COMPLEX(DP) :: EXP_PHI(1:N)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi

        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(SIZE(theta_s),&
            N, COS_THETAS, SIN_THETAS,  PM, PD)
        E=C_ZERO
        IF (PRESENT(H)) H=C_ZERO
        DO I_phi=1, SIZE(phi_s)
            DO I_m=1, N
                EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s(I_phi))
            ENDDO
            DO I_theta=1, SIZE(theta_s)
                DO I_n=1,N

                    E(E_PHI, I_theta, I_phi)=&
                        E(E_PHI, I_theta, I_phi)-coeffs(0,I_n,1)*PD(I_theta, 0,I_n)

                    DO I_m=1, I_n

                        E(E_THETA, I_theta, I_phi)=E(E_THETA, I_theta, I_phi)&
                            +C_IONE*I_m*coeffs(I_m,I_n,1)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                            -C_IONE*I_m*coeffs(-I_m,I_n,1)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                        E(E_PHI, I_theta, I_phi)=E(E_PHI, I_theta, I_phi)&
                            -coeffs(I_m,I_n,1)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                            -coeffs(-I_m,I_n,1)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                    ENDDO
                ENDDO
            ENDDO
            IF (PRESENT(H)) THEN
                DO I_theta=1, SIZE(theta_s)
                    DO I_n=1,N


                        H(H_THETA, I_theta, I_phi)=&
                            H(H_THETA, I_theta, I_phi)+coeffs(0,I_n,2)*PD(I_theta, 0,I_n)

                        H(H_R, I_theta, I_phi)=&
                            H(H_R, I_theta, I_phi)+coeffs(0,I_n,3)*PM(I_theta, 0,I_n)

                        DO I_m=1, I_n


                            H(H_THETA, I_theta, I_phi)=H(H_THETA, I_theta, I_phi)&
                                +coeffs(I_m,I_n,2)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                                +coeffs(-I_m,I_n,2)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                            H(H_PHI, I_theta, I_phi)=H(H_PHI, I_theta, I_phi)&
                                +C_IONE*I_m*coeffs(I_m,I_n,2)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                                -C_IONE*I_m*coeffs(-I_m,I_n,2)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                            H(H_R, I_theta, I_phi)= H(H_R, I_theta, I_phi)&
                                +coeffs(I_m,I_n,3)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                                +coeffs(-I_m,I_n,3)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_FIELDS_BY_COEFFICIENTS_AT_MANY_DEPTHS(Nr,Nt, Np, N,theta_s, phi_s, coeffs, E, H) 
        INTEGER, INTENT(IN) :: Nr, N, Nt, Np
        REAL(DP), INTENT(IN) :: theta_s(Nt)
        REAL(DP), INTENT(IN) :: phi_s(Np)
        COMPLEX(DP), INTENT(IN) :: coeffs(Nr, -N:N, 1:N, 1:3 )
        COMPLEX(DP), INTENT(OUT) :: E(Nr, Nt, E_THETA:E_R, Np  )
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: H(Nr, Nt, H_THETA:H_R, Np )
        REAL(DP) :: PM(Nt, 0:N, 0:N)
        REAL(DP) :: PD(Nt, 0:N, 0:N)
        REAL(DP) :: COS_THETAS(Nt), SIN_THETAS(Nt)
        COMPLEX(DP) :: EXP_PHI(1:N)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi

        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(Nt,&
            N, COS_THETAS, SIN_THETAS,  PM, PD)
        E=C_ZERO
        IF (PRESENT(H)) H=C_ZERO
        DO I_phi=1, Np
            DO I_m=1, N
                EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s(I_phi))
            ENDDO
            DO I_theta=1, Nt
                DO I_n=1,N

                    E(:, I_theta, E_PHI, I_phi)=&
                        E(:, I_theta, E_PHI, I_phi)-coeffs(:,0,I_n,1)*PD(I_theta, 0,I_n)

                    DO I_m=1, I_n

                        E(:, I_theta, E_THETA, I_phi)=E(:, I_theta, E_THETA, I_phi)&
                            +C_IONE*I_m*coeffs(:,I_m,I_n,1)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                            -C_IONE*I_m*coeffs(:,-I_m,I_n,1)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                        E(:, I_theta,E_PHI,  I_phi)=E(:, I_theta, E_PHI, I_phi)&
                            -coeffs(:, I_m,I_n,1)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                            -coeffs(:, -I_m,I_n,1)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                    ENDDO
                ENDDO
            ENDDO
            IF (PRESENT(H)) THEN
                DO I_theta=1, SIZE(theta_s)
                    DO I_n=1,N


                        H(:, I_theta, H_THETA,  I_phi)=&
                            H(:, I_theta, H_THETA,  I_phi)+coeffs(:, 0,I_n,2)*PD(I_theta, 0,I_n)

                        H(:, I_theta, H_R, I_phi)=&
                            H(:, I_theta, H_R, I_phi)+coeffs(:, 0,I_n,3)*PM(I_theta, 0,I_n)

                        DO I_m=1, I_n


                            H(:, I_theta, H_THETA, I_phi)=H(:, I_theta, H_THETA, I_phi)&
                                +coeffs(:, I_m,I_n,2)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                                +coeffs(:, -I_m,I_n,2)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                            H(:, I_theta, H_PHI, I_phi)=H(:, I_theta, H_PHI, I_phi)&
                                +C_IONE*I_m*coeffs(:, I_m,I_n,2)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                                -C_IONE*I_m*coeffs(:, -I_m,I_n,2)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                            H(:,I_theta, H_R, I_phi)= H(:, I_theta, H_R, I_phi)&
                                +coeffs(:, I_m,I_n,3)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                                +coeffs(:, -I_m,I_n,3)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_E_FIELD_LAT_INTEGRALS(Nr,  N, dphi, Nphi, theta_s, coeffs, E)
        USE GAUSS_INTEGRATION_MODULE 
        INTEGER, INTENT(IN) :: Nr, N
        REAL(DP), INTENT(IN) :: theta_s(0:)
        REAL(DP), INTENT(IN) :: dphi
        INTEGER, INTENT(IN) :: Nphi(2)
        COMPLEX(DP), INTENT(IN) :: coeffs(Nr, -N:N, 1:N, 1:3 )
        COMPLEX(DP), INTENT(OUT) :: E(Nr,SIZE(theta_s)-1 , E_THETA:E_R, Nphi(1):Nphi(2)  )

        INTEGER, PARAMETER :: Ng=16
        REAL(DP) :: PM(Ng, 0:N, 0:N)
        REAL(DP) :: PD(Ng, 0:N, 0:N)
        REAL(DP) :: COS_THETAS(Ng), SIN_THETAS(Ng)
        REAL(DP) :: W(Ng), x(Ng)
        REAL(DP) :: PM_INT(0:N, 0:N)
        REAL(DP) :: PD_INT(0:N, 0:N)
        COMPLEX(DP) :: EXP_PHI(1:N, Nphi(1):Nphi(2))
        REAL(DP) :: dphi2, phi0
        REAL(DP) :: Stheta
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, J_n

        E=C_ZERO
        dphi2=dphi/R_TWO
        DO I_phi=Nphi(1), Nphi(2)
            phi0=dphi*(I_phi-0.5_DP)
            DO I_m=1, N
                EXP_PHI(I_m, I_phi)=R_TWO*SIN(dphi2*I_m)*&
                    EXP(C_IONE*I_m*phi0)/I_m/dphi
            ENDDO

        ENDDO

        DO I_theta=1, SIZE(theta_s)-1
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(I_theta-1),&
                theta_s(I_theta), x, W)
            COS_THETAS=COS(x)
            SIN_THETAS=SIN(x)

            Stheta=R_TWO*SIN((theta_s(I_theta)-theta_s(I_theta-1))/R_TWO)*&
                SIN((theta_s(I_theta)+theta_s(I_theta-1))/R_TWO)

            CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(Ng,&
                N, COS_THETAS, SIN_THETAS,  PM, PD)
            DO I_n=0, N
                DO J_n=0, N
                    PM_INT(J_n, I_n)=SUM(PM(:,J_n, I_n)*W)/Stheta
                    PD_INT(J_n, I_n)=SUM(PD(:,J_n, I_n)*W*SIN_THETAS)/Stheta
                ENDDO
            ENDDO


            DO I_phi= Nphi(1), Nphi(2)
                DO I_n=1,N
                    E(:, I_theta, E_PHI, I_phi)=&
                        E(:, I_theta, E_PHI, I_phi)-coeffs(:,0,I_n,1)*PD_INT(0, I_n)

                    DO I_m=1, I_n

                        E(:, I_theta, E_THETA, I_phi)=E(:, I_theta, E_THETA, I_phi)&
                            +C_IONE*I_m*coeffs(:,I_m,I_n,1)*PM_INT(I_m, I_n)*EXP_PHI(I_m, I_phi)&
                            -C_IONE*I_m*coeffs(:,-I_m,I_n,1)*PM_INT(I_m, I_n)*CONJG(EXP_PHI(I_m, I_phi))

                        E(:, I_theta,E_PHI,  I_phi)=E(:, I_theta, E_PHI, I_phi)&
                            -coeffs(:, I_m,I_n,1)*PD_INT(I_m, I_n)*EXP_PHI(I_m, I_phi)&
                            -coeffs(:, -I_m,I_n,1)*PD_INT(I_m, I_n)*CONJG(EXP_PHI(I_m, I_phi))

                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

END MODULE  GLOBE_SOURCES

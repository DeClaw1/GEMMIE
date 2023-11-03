MODULE  GLOBE_1D_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SPHERICAL_HARMONICS
    USE ANGULAR_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE LEGENDRE_POLYNOMIALS
    

    IMPLICIT NONE
    PRIVATE


    INTERFACE CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE
        MODULE PROCEDURE CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_1
        MODULE PROCEDURE CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_2
    ENDINTERFACE
    
    INTERFACE CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE
        MODULE PROCEDURE CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_1
        MODULE PROCEDURE CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_2
    ENDINTERFACE

    PUBLIC :: CALCULATE_Q_RESPONSES_MANY_FREQ
    PUBLIC :: CALCULATE_1D_TOT_EM_COEFFS
    PUBLIC :: CALCULATE_Q_RESPONSES_1D
    PUBLIC :: GET_TOTAL_EM_COEFFS
    PUBLIC :: GET_RADIAL_AVERAGED_E_COEFFS
    PUBLIC :: CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE
    PUBLIC :: CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE
    PUBLIC :: GET_Q_TOTAL_COEFFS, GET_RADIAL_AVERAGED_QT_LT_FOR_E

    PUBLIC :: GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS
    PUBLIC :: GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS
    PUBLIC :: GET_RADIAL_AVERAGED_QT_LP_RL_FOR_E
    PUBLIC :: GET_QT_AT_GAUSS_NODES
    PUBLIC :: GET_QT_AT_GAUSS_NODES_ALL_CMP
    PUBLIC :: GET_POLYNOMIAL_EXPANSION_ALONG_Z_FOR_QTE
CONTAINS


    SUBROUTINE CALCULATE_Q_RESPONSES_MANY_FREQ(bkg, freqs, Nmax, Q)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        REAL(DP), INTENT(IN) :: freqs(:)
        INTEGER , INTENT(IN) :: Nmax
        COMPLEX(DP), INTENT(OUT) :: Q(:,:)
        INTEGER :: I
        TYPE(BACKGROUND_TYPE) :: w_bkg
        w_bkg=bkg
        DO I=1, SIZE(freqs)
            CALL CALCULATE_Q_RESPONSES_1D(w_bkg, freqs(I), Nmax, Q(:,I))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_1D_TOT_EM_COEFFS(bkg, freqs, Nmax, C)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        REAL(DP), INTENT(IN) :: freqs(:)
        INTEGER , INTENT(IN) :: Nmax
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: C(:,:,:,:)
        INTEGER :: I
        TYPE(BACKGROUND_TYPE) :: w_bkg
        INTEGER :: Nr
        Nr=UBOUND(BKG%r,1)
        w_bkg=bkg
        ALLOCATE(C(0:0,Nmax, 3, SIZE(freqs)))
        DO I=1, SIZE(freqs)
            CALL SET_FREQUENCY(freqs(I), w_bkg)
            CALL GET_Q_TOTAL_COEFFS(w_bkg, Nmax, 0, Nr, C(:, :, :, I))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_Q_RESPONSES_1D(bkg, freq, Nmax, Q) 
        TYPE(BACKGROUND_TYPE),   INTENT(INOUT) :: bkg
        REAL(DP), INTENT(IN) :: freq
        INTEGER , INTENT(IN) :: Nmax
        COMPLEX(DP), INTENT(OUT) :: Q(:)
        COMPLEX(DP) :: t_coeffs(0:0, 1:Nmax, 1:3 )
        INTEGER :: Nr
        Nr=UBOUND(BKG%r,1)
        CALL SET_FREQUENCY(freq, bkg)
        CALL GET_Q_TOTAL_COEFFS(bkg, Nmax, 0, Nr, t_coeffs)
        Q=t_coeffs(0,:,2)-C_ONE
    ENDSUBROUTINE

    SUBROUTINE GET_TOTAL_EM_COEFFS(bkg, N, Nm, Nr, external_coeffs, t_coeffs)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: N, Nm,  Nr
        COMPLEX(DP), INTENT(IN) :: external_coeffs(-Nm:Nm, 1:N)
        COMPLEX(DP), INTENT(INOUT) :: t_coeffs(-Nm:Nm, 1:N, 1:3 )
        INTEGER :: I_n, I_m, I, J_n

        CALL GET_Q_TOTAL_COEFFS(bkg, N, Nm, Nr, t_coeffs)
        DO I=1,3
            DO I_n=1, N
                J_n=MIN(Nm, I_n)
                DO I_m=-J_n, J_n
                    t_coeffs(I_m, I_n, I)=external_coeffs(I_m, I_n)&
                        *t_coeffs(I_m, I_n, I)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_Q_TOTAL_COEFFS(bkg, N, Nm, Nr, qt_coeffs)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: N, Nm,  Nr
        COMPLEX(DP), INTENT(INOUT) :: qt_coeffs(-Nm:Nm, 1:N, 1:3 )

        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP) :: EM_recv_part(3)
        COMPLEX(DP) :: TMP(RC_E_LP:RC_H_RL)
        INTEGER :: I_n, I_m,  Ns, Nr2, J_n
        REAL(DP) :: S_model

        Ns=UBOUND(bkg%r,1)
        S_model=bkg%r(Ns)**2
        IF (bkg%normalized) S_model=S_model*bkg%MainSphereRadius**2

        Domain_shape%Mr1=Nr
        Domain_shape%Mr2=UBOUND(bkg%r,1)+1
        Domain_shape%Nr=Domain_shape%Mr2-Domain_shape%Mr1

        CALL CREATE_RADIAL_DOMAIN(Domain_shape, bkg, mpi,  N, Domain)
        Nr2=1
        EM_recv_part=C_ZERO
        DO I_n=1, N
            TMP= SITE_TO_SITE_RADIAL_D2O_SINGLE_TERM(Domain, Domain_shape%Nr, Nr2,&
                I_n, SOURCE_ABOVE_RECIEVER)

            EM_recv_part(1)=TMP(RC_E_LT)*I_n*PI4*S_model
            EM_recv_part(2)=TMP(RC_H_LT)*I_n*PI4*S_model
            EM_recv_part(3)=TMP(RC_H_RL)*I_n*PI4*S_model
            J_n=MIN(Nm, I_n)
            DO I_m=-J_n, J_n
                qt_coeffs(I_m, I_n,:)=EM_recv_part
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_RADIAL_AVERAGED_E_COEFFS(bkg, Anomaly, N, Nm,  external_coeffs, tot_coeffs) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: N, Nm
        COMPLEX(DP), INTENT(IN) :: external_coeffs(-Nm:Nm, 1:N)
        COMPLEX(DP), INTENT(INOUT) :: tot_coeffs(Anomaly%Nr, -Nm : Nm, 1:N)

        INTEGER :: I_n, J, J_n
        CALL GET_RADIAL_AVERAGED_QT_LT_FOR_E(bkg, Anomaly, N, Nm, tot_coeffs)
        DO I_n=1, N
            J_n=MIN(I_n, Nm)
            DO J=1, Anomaly%Nr
                tot_coeffs(J, -J_n:J_n, I_n)=tot_coeffs(J, -J_n:J_n, I_n)&
                    *external_coeffs(-J_n:J_n, I_n)
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_RADIAL_AVERAGED_QT_LT_FOR_E(bkg, Anomaly, N, Nm, tot_coeffs) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: N, Nm
        COMPLEX(DP), INTENT(INOUT) :: tot_coeffs(Anomaly%Nr, -Nm : Nm, 1:N)

        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(BACKGROUND_TYPE)   :: bkg2
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        TYPE(MPI_STATE_TYPE)     :: mpi
        COMPLEX(DP) :: TMP(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: A(4,3,1), Et
        REAL(DP) :: S_model
        INTEGER :: I_n,  J,  Ns, Ns2, J_n
        Ns=UBOUND(bkg%r,1)

        S_model=bkg%r(Ns)**2
        IF (bkg%normalized) S_model=S_model*bkg%MainSphereRadius**2
        CALL ADD_LAYER_TO_DOMAIN(bkg%r(Ns), Anomaly, bkg, Domain_shape, bkg2)

        CALL CREATE_RADIAL_DOMAIN(Domain_shape, bkg2, mpi,  N, Domain)
        Ns2=GET_OBS_LAYER_INDEX(bkg%r(Ns), Domain_shape%r)
        tot_coeffs=C_ZERO
        DO I_n=1, N
            J_n=MIN(I_n, Nm)
            DO J=1, Anomaly%Nr

                ASSOCIATE(z=>Domain%Layers(J)%Spherical_Layer%z2,&
                        &s=>Domain%Layers(J)%Spherical_Layer%s,&
                        &r=>Domain%Layers(J)%Spherical_Layer%r2)
                    A =  GET_INTEGRATION_COEFFS_MAIN(z, s, [I_n, I_n])
                    CALL INTEGRATE_RADIAL_D2O_SINGLE_TERM(domain, J,  Ns2, I_n, A(:,:,1),&
                        RECIEVER_ABOVE_SOURCE, TMP ) !We use reciprocity ))
                    Et=TMP(RC_E_LT)*I_n*PI4*S_model
                END ASSOCIATE
                tot_coeffs(J, -J_n:J_n, I_n)=Et/GET_LAYER_VR(Domain%Layers(J)%Spherical_Layer)
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS(bkg_orig, N, Nm, d, qt_coeffs, r_add0)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg_orig
        INTEGER, INTENT(IN) :: N, Nm
        REAL(DP), INTENT(IN) :: d(:)
        COMPLEX(DP), INTENT(INOUT) :: qt_coeffs(-Nm:, 1:, 1:, 1:)
        REAL(DP), ALLOCATABLE, INTENT(OUT), OPTIONAL :: r_add0(:)

        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP) :: EM_recv_part(3)
        COMPLEX(DP) :: TMP(RC_E_LP:RC_H_RL)
        INTEGER :: I_n, I_m,  J_n, I_d
        INTEGER :: L_obs, L_src
        REAL(DP) :: S_model, r_add(SIZE(d)), r0

        bkg=bkg_orig
        S_model=bkg%r(bkg%Nl)**2
        IF (bkg%normalized) THEN
            S_model=S_model*bkg%MainSphereRadius**2
        ENDIF
        r_add=bkg%r(bkg%Nl)-d/bkg%MainSphereRadius
        CALL ADD_TO_BKG(r_add, bkg)

        IF (ALLOCATED(bkg%Layers)) DEALLOCATE(bkg%Layers)
        CALL SET_FREQUENCY(bkg%w/PI/2, bkg)
        r0=MINVAL(r_add)*(R_ONE+R_ACCURACY)
        IF (r0>bkg%r(bkg%Nl)) THEN
            Domain_shape%Mr1=bkg%Nl
        ELSE
            Domain_shape%Mr1=GET_BACKGROUND_LAYER_INDEX(r0, bkg%r)
        ENDIF
        Domain_shape%Mr2=UBOUND(bkg%r,1)+1
        Domain_shape%Nr=Domain_shape%Mr2-Domain_shape%Mr1
        CALL CREATE_RADIAL_DOMAIN(Domain_shape, bkg, mpi,  N, Domain)
        L_src=Domain_shape%Nr
        DO I_d=1, SIZE(d)
            EM_recv_part=C_ZERO
            L_obs=GET_OBS_LAYER_INDEX(r_add(I_d), bkg%r)
            L_obs=L_obs-Domain_shape%Mr1+2
            DO I_n=1, N
                TMP= SITE_TO_SITE_RADIAL_D2O_SINGLE_TERM(Domain, L_src, L_obs,&
                    I_n, SOURCE_ABOVE_RECIEVER)

                EM_recv_part(1)=TMP(RC_E_LT)*I_n*PI4*S_model
                EM_recv_part(2)=TMP(RC_H_LT)*I_n*PI4*S_model
                EM_recv_part(3)=TMP(RC_H_RL)*I_n*PI4*S_model
                J_n=MIN(Nm, I_n)
                DO I_m=-J_n, J_n
                    qt_coeffs(I_m, I_n,:, I_d)=EM_recv_part
                ENDDO
            ENDDO
        ENDDO
        IF (PRESENT(r_add0)) THEN
            ALLOCATE(r_add0(SIZE(r_add)))
            r_add0=r_add
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE GET_POLYNOMIAL_EXPANSION_ALONG_Z_FOR_QTE(bkg, Np, z, N, Nm, qt_pol) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: Np
        REAL(DP), INTENT(IN) :: z(0:)
        INTEGER, INTENT(IN) :: N, Nm
        COMPLEX(DP), INTENT(INOUT) :: qt_pol( -Nm : Nm, 1:N,0: Np, SIZE(z)-1)
        COMPLEX(DP), ALLOCATABLE :: qt_z(:,:,:,:)
        INTEGER :: Ng, Nz,  Iz, N1, N2, Ip, K
        REAL(DP), ALLOCATABLE :: z2(:), W(:),leg_pol(:,:) 
        REAL(DP) :: S

        CALL GET_QT_AT_GAUSS_NODES(bkg, Ng, z, N, Nm, qt_z, z2, W) 

        ALLOCATE(leg_pol(Ng, 0:Np))

        DO Iz=1, Nz
            N1=(Iz-1)*Ng+1
            N2=N1+Ng-1
            leg_pol=COMPUTE_LEGENDRE_POLYNOMIALS(z2(N1:N2), z(Iz-1), z(Iz), Np)
            DO Ip=0, Np
                qt_pol(:,:, Ip, Iz)=C_ZERO
                DO K=1, Ng
                    S=W(N1+K-1)*(R_TWO*Ip+R_ONE)
                    qt_pol(:,:, Ip, Iz)=qt_pol(:,:, Ip, Iz)&
                        +S*leg_pol(K, Ip)*qt_z(:,:, 1, N1+K-1) 
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg_orig, freq, N, d, mpi, qt_coeffs)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg_orig
        REAL(DP), INTENT(IN) :: freq
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: qt_coeffs(1:, 1:, 1:)

        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        COMPLEX(DP) :: TMP(RC_E_LP:RC_H_RL)
        INTEGER :: I_n, I_d, N2(2)
        INTEGER :: L_obs, L_src
        REAL(DP) :: S_model, r_add(SIZE(d)), r0

        bkg=bkg_orig
        S_model=bkg%r(bkg%Nl)**2
        IF (bkg%normalized) THEN
            S_model=S_model*bkg%MainSphereRadius**2
            r_add=bkg%r(bkg%Nl)-d/bkg%MainSphereRadius
        ELSE
            r_add=bkg%r(bkg%Nl)-d
        ENDIF
        CALL ADD_TO_BKG(r_add, bkg)

        IF (ALLOCATED(bkg%Layers)) DEALLOCATE(bkg%Layers)
        CALL SET_FREQUENCY(freq, bkg)
        r0=MINVAL(r_add)*(R_ONE+R_ACCURACY)
        IF (r0>bkg%r(bkg%Nl)) THEN
            Domain_shape%Mr1=bkg%Nl
        ELSE
            Domain_shape%Mr1=GET_BACKGROUND_LAYER_INDEX(r0, bkg%r)
        ENDIF
        Domain_shape%Mr2=UBOUND(bkg%r,1)+1
        Domain_shape%Nr=Domain_shape%Mr2-Domain_shape%Mr1
        CALL CREATE_RADIAL_DOMAIN(Domain_shape, bkg, mpi,  N, Domain)
        L_src=Domain_shape%Nr
        qt_coeffs=C_ZERO

        N2=GET_SUB_ARRAY_INDEXES(N, mpi)
        DO I_d=1, SIZE(d)
            L_obs=GET_OBS_LAYER_INDEX(r_add(I_d), bkg%r)
            L_obs=L_obs-Domain_shape%Mr1+2
            DO I_n=N2(1), N2(2)
                TMP= SITE_TO_SITE_RADIAL_D2O_SINGLE_TERM(Domain, L_src, L_obs,&
                    I_n, SOURCE_ABOVE_RECIEVER)
                qt_coeffs(:, I_d, I_n-N2(1)+1)=TMP*S_model*PI4
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE GET_RADIAL_AVERAGED_QT_LP_RL_FOR_E(bkg, Anomaly, N, mpi, tot_coeffs) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: tot_coeffs(Anomaly%Nr, 1:N, 2)

        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: Domain_shape
        TYPE(BACKGROUND_TYPE)   :: bkg2
        TYPE(RADIAL_OPERATOR_TYPE)::Domain
        COMPLEX(DP) :: TMP(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: A(4,3,1)
        REAL(DP) :: S_model
        INTEGER :: I_n,  J,  Ns, Ns2, N2(2)
        Ns=UBOUND(bkg%r,1)

        S_model=bkg%r(Ns)**2
        IF (bkg%normalized) S_model=S_model*bkg%MainSphereRadius**2
        CALL ADD_LAYER_TO_DOMAIN(bkg%r(Ns), Anomaly, bkg, Domain_shape, bkg2)

        CALL CREATE_RADIAL_DOMAIN(Domain_shape, bkg2, mpi,  N, Domain)
        Ns2=GET_OBS_LAYER_INDEX(bkg%r(Ns), Domain_shape%r)
        tot_coeffs=C_ZERO
        N2=GET_SUB_ARRAY_INDEXES(N, mpi)
        DO I_n=N2(1), N2(2)
            DO J=1, Anomaly%Nr
                ASSOCIATE(z=>Domain%Layers(J)%Spherical_Layer%z2,&
                        &s=>Domain%Layers(J)%Spherical_Layer%s,&
                        &r=>Domain%Layers(J)%Spherical_Layer%r2)
                    A =  GET_INTEGRATION_COEFFS_MAIN(z, s, [I_n, I_n])
                    CALL INTEGRATE_RADIAL_D2O_SINGLE_TERM(domain, J,  Ns2, I_n, A(:,:,1),&
                        RECIEVER_ABOVE_SOURCE, TMP ) !We use reciprocity ))

                    tot_coeffs(J, I_n-N2(1)+1, 1)=TMP(RC_E_LP)*S_model*PI4&
                        /GET_LAYER_VR(Domain%Layers(J)%Spherical_Layer)
                    tot_coeffs(J, I_n-N2(1)+1, 2)=TMP(RC_E_RL)*S_model*PI4&
                        /GET_LAYER_VR(Domain%Layers(J)%Spherical_Layer)
                END ASSOCIATE
            ENDDO
        ENDDO
    ENDSUBROUTINE
   
    SUBROUTINE GET_QT_AT_GAUSS_NODES(bkg, Ng, z, N, Nm, qt_z, z2, W, rz) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: Ng
        REAL(DP), INTENT(IN) :: z(0:)
        INTEGER, INTENT(IN) :: N, Nm
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: qt_z(:,:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: z2(:), W(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT), OPTIONAL :: rz(:)
        INTEGER ::  Nz,  Iz, N1, N2 

        IF (ALLOCATED(z2)) DEALLOCATE(z2)
        IF (ALLOCATED(W)) DEALLOCATE(W)
        Nz=SIZE(z)-1
        ALLOCATE(z2(Ng*Nz), W(Ng*Nz))
        IF (ALLOCATED(qt_z)) DEALLOCATE(qt_z)
        ALLOCATE(qt_z(-Nm:Nm, 1:N, 3, Ng*Nz))
        DO Iz=1, Nz
            N1=(Iz-1)*Ng+1
            N2=N1+Ng-1
            CALL GET_GAUSS_WEIGHTS_NODES(z(Iz-1:Iz), z2(N1:N2), W(N1:N2))
            W(N1:N2)=W(N1:N2)/(z(Iz)-z(Iz-1))
        ENDDO
        IF (PRESENT(rz)) THEN
            CALL GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS(bkg, N, Nm, z2, qt_z, rz)
        ELSE
            CALL GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS(bkg, N, Nm, z2, qt_z)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE GET_QT_AT_GAUSS_NODES_ALL_CMP(bkg, Ng, z, N, mpi, qt_z, z2, W) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) :: Ng
        REAL(DP), INTENT(IN) :: z(0:)
        INTEGER, INTENT(IN) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: qt_z(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: z2(:), W(:)
        INTEGER ::  Nz,  Iz, N1, N2, M2(2) 

        IF (ALLOCATED(z2)) DEALLOCATE(z2)
        IF (ALLOCATED(W)) DEALLOCATE(W)
        Nz=SIZE(z)-1
        ALLOCATE(z2(Ng*Nz), W(Ng*Nz))
        IF (ALLOCATED(qt_z)) DEALLOCATE(qt_z)
        M2=GET_SUB_ARRAY_INDEXES(N, mpi)
        ALLOCATE(qt_z(RC_E_LP:RC_H_RL, Ng*Nz, M2(1):M2(2)))
        DO Iz=1, Nz
            N1=(Iz-1)*Ng+1
            N2=N1+Ng-1
            CALL GET_GAUSS_WEIGHTS_NODES(z(Iz-1:Iz), z2(N1:N2), W(N1:N2))
            W(N1:N2)=W(N1:N2)/(z(Iz)-z(Iz-1))
        ENDDO
        CALL GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg, &
           bkg%w/PI/R_TWO, N, z2, mpi,  qt_z)

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_1(C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta, F_phi, Nmax) 
        COMPLEX(DP), INTENT(IN) :: C0(:)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        COMPLEX(DP), INTENT(INOUT) :: F_theta, F_phi
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        COMPLEX(DP) :: F_theta1(1), F_phi1(1)
        
        IF (PRESENT(Nmax)) THEN
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_N(&
                1, SIZE(C0), &
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta1, F_phi1, Nmax)
        ELSE
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_N(&
                1, SIZE(C0), &
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta1, F_phi1)
        ENDIF
        F_theta=F_theta1(1)
        F_phi=F_phi1(1)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_N(Nf, Nshs, C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta, F_phi, Nmax)
        INTEGER, INTENT(IN) :: Nf, Nshs 
        COMPLEX(DP), INTENT(IN) :: C0(Nf, Nshs)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        COMPLEX(DP), INTENT(INOUT) :: F_theta(:), F_phi(:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        IF (PRESENT(Nmax)) THEN
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(&
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta, F_phi, Nmax)
        ELSE
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(&
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta, F_phi)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE_2(C0, theta_src, phi_src, &
            theta_r, phi_r,  F_theta, F_phi, Nmax) 
        COMPLEX(DP), INTENT(IN) :: C0(:,:)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        COMPLEX(DP), INTENT(INOUT) :: F_theta(:), F_phi(:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        REAL(DP)  :: PP(-1:1)
        REAL(DP)  :: PD(-1:1)
        REAL(DP) :: cos_gamma 
        REAL(DP) :: dtheta, dphi
        COMPLEX(DP) ::  c_t
        INTEGER :: I_n, J_f
        INTEGER ::  Nshs, Nf
        Nshs=SIZE(C0,2)
        IF (PRESENT(Nmax)) Nshs=MIN(Nshs, Nmax)
        Nf=SIZE(C0, 1)

        F_theta = C_ZERO
        F_phi = C_ZERO
        CALL INIT_LEGENDRE_SERIES(theta_src, phi_src, &
            theta_r, phi_r, cos_gamma, PP, PD, dtheta, dphi)
        DO I_n=1, Nshs
            DO J_f=1, Nf
                c_t=C0(J_f, I_n)
                c_t=c_t*PD(1)
                F_theta=F_theta+c_t*dtheta
                F_phi=F_phi+c_t*dphi
            ENDDO
            CALL UPDATE_PP_PD(cos_gamma, I_n, PP, PD)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_1(C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r, Nmax) 
        COMPLEX(DP), INTENT(IN) :: C0(:)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        COMPLEX(DP), INTENT(INOUT) :: F_r
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        COMPLEX(DP) :: F_r1(1)
        
        IF (PRESENT(Nmax)) THEN
            CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_N(&
                1, SIZE(C0), &
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r1, Nmax)
        ELSE
            CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_N(&
                1, SIZE(C0), &
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r1)
        ENDIF
        F_r=F_r1(1)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_N(Nf, Nshs, C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r, Nmax)
        INTEGER, INTENT(IN) :: Nf, Nshs 
        COMPLEX(DP), INTENT(IN) :: C0(Nf, Nshs)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        COMPLEX(DP), INTENT(INOUT) :: F_r(Nf)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        IF (PRESENT(Nmax)) THEN
            CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE(&
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r, Nmax)
        ELSE
            CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE(&
                C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r)
        ENDIF

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE_2(C0, theta_src, phi_src, &
            theta_r, phi_r,  F_r, Nmax) 
        COMPLEX(DP), INTENT(IN) :: C0(:,:)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        COMPLEX(DP), INTENT(INOUT) :: F_r(:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        REAL(DP)  :: PP(-1:1)
        REAL(DP) :: cos_gamma 
        COMPLEX(DP) ::  c_t
        INTEGER :: I_n, J_f
        INTEGER :: Nshs, Nf
        Nshs=SIZE(C0,2)
        IF (PRESENT(Nmax)) Nshs=MIN(Nshs, Nmax)
        Nf=SIZE(C0, 1)
        F_r = C_ZERO
        CALL INIT_LEGENDRE_SERIES(theta_src, phi_src, &
            theta_r, phi_r, cos_gamma, PP)
        DO I_n=1, Nshs
            DO J_f=1, Nf
                c_t=C0(J_f, I_n)
                F_r=F_r+c_t*PP(1)
            ENDDO
            CALL UPDATE_PP_PD(cos_gamma, I_n, PP)
        ENDDO
    ENDSUBROUTINE

   PURE SUBROUTINE INIT_LEGENDRE_SERIES(theta_src, phi_src, &
            theta_r, phi_r, cos_gamma, PP, PD, dtheta, dphi)
        REAL(DP), INTENT(IN) :: theta_src, phi_src
        REAL(DP), INTENT(IN) :: theta_r
        REAL(DP), INTENT(IN) :: phi_r
        REAL(DP), INTENT(INOUT) :: cos_gamma
        REAL(DP), INTENT(INOUT)  :: PP(-1:1)
        REAL(DP), INTENT(INOUT), OPTIONAL :: PD(-1:1)
        REAL(DP), INTENT(INOUT), OPTIONAL :: dtheta, dphi
        REAL(DP) :: sin_gamma2 
        REAL(DP) ::  sin_theta_src, sin_dphi2, sin_dphi 

        sin_theta_src = SIN(theta_src)

        sin_dphi=SIN(phi_r-phi_src)
        sin_dphi2=SIN((phi_r-phi_src)/R_TWO)**2
        CALL GET_ANGULAR_DIST(theta_src, theta_r, &
            phi_src, phi_r, sin_gamma2, cos_gamma )

        PP=R_ZERO
        PP(0)=R_ONE
        PP(1)=cos_gamma
        IF (PRESENT(PD)) THEN
            dtheta=-SIN( theta_r-theta_src) &
                -R_TWO*sin_theta_src*COS(theta_r) &
                *sin_dphi2
            dphi=-sin_theta_src*sin_dphi

            PD=R_ZERO
            PD(1)=R_ONE
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE UPDATE_PP_PD(cos_gamma, I_n, PP, PD)
        REAL(DP), INTENT(IN) :: cos_gamma
        INTEGER, INTENT(IN) :: I_n
        REAL(DP), INTENT(INOUT)  :: PP(-1:1)
        REAL(DP), INTENT(INOUT), OPTIONAL  :: PD(-1:1)
        PP(-1)=PP(0)
        PP(0)=PP(1)
        PP(1)=((R_TWO*I_n+R_ONE)*cos_gamma*PP(0)-I_n*PP(-1))/(I_n+R_ONE)

        IF (PRESENT(PD)) THEN
            PD(-1)=PD(0)
            PD(0)=PD(1)
            PD(1)=(R_ONE+I_n)*PP(0)+cos_gamma*PD(0)
        ENDIF
    ENDSUBROUTINE





ENDMODULE 

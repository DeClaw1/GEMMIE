
MODULE  LAYERED_MEDIA_MODULE
    USE PRECISION_CONTROL_MODULE
    USE  RADIAL_DATA_TYPES_MODULE
    USE SPHERICAL_BESSEL_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    IMPLICIT NONE
    REAL(DP), PARAMETER :: MU0=4.0_DP*PI*1E-7_DP
    REAL(DP),PARAMETER::EPS0=1.0_DP/(MU0*299792458*299792458)
    REAL(DP),PARAMETER::AIR_CONDUCTIVITY=1e-12_DP

    INTERFACE CALCULATE_NEXT_B
        MODULE PROCEDURE CALCULATE_NEXT_B_NAIVE
        MODULE PROCEDURE CALCULATE_NEXT_B_VEC
    ENDINTERFACE

    INTERFACE CALCULATE_NEXT_A
        MODULE PROCEDURE CALCULATE_NEXT_A_NAIVE
        MODULE PROCEDURE CALCULATE_NEXT_A_VEC
    ENDINTERFACE


CONTAINS

    SUBROUTINE MERGE_RAD_GRIDS(r1,r2,r3)
        USE ARRAYS_UTILITIES
        REAL(DP),INTENT(IN)::r1(1:)
        REAL(DP),INTENT(IN)::r2(1:)
        REAL(DP), ALLOCATABLE:: r3(:)
        REAL(DP) ::tmp_r(SIZE(r1)+SIZE(r2))
        LOGICAL :: mask(SIZE(r1)+SIZE(r2)-1)
        INTEGER::K
        tmp_r(1:SIZE(r1))=r1
        tmp_r(SIZE(r1)+1:)=r2
        CALL SORT_ARRAY(tmp_r)
        K=SIZE(tmp_r)
        tmp_r=tmp_r(K:1:-1)
        mask=.NOT. (ABS(R_ONE-tmp_r(2:)/tmp_r(:K-1))<1d-10)! to avoid division by zero
        K=COUNT(mask)+1
        ALLOCATE(r3(1:K))
        r3(1)=tmp_r(1)
        r3(2:)=PACK(tmp_r(2:), mask)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_BACKGROUND(r,sigma,BKG,anomaly)
        USE ARRAYS_UTILITIES
        REAL(DP),INTENT(IN)::r(1:), sigma(0:)
        TYPE(BACKGROUND_TYPE), INTENT(OUT)::BKG
        TYPE(ANOMALY_SHAPE_TYPE),INTENT(INOUT)::anomaly
        INTEGER:: I, J, M1, M2
        CALL MERGE_RAD_GRIDS(r,anomaly%r,BKG%r)
        BKG%Nl=SIZE(BKG%r)
        ALLOCATE(BKG%sigma(0:BKG%Nl-1))
        BKG%sigma(0)=sigma(0)
        DO I=1, BKG%Nl-1
            J=GET_LAYER(SUM(BKG%r(I:I+1))/R_TWO,r)
            BKG%sigma(I)=sigma(J)
        ENDDO
        M1=GET_LAYER(SUM(anomaly%r(0:1))/R_TWO,BKG%r)
        M2=GET_LAYER(SUM(anomaly%r(anomaly%Nr:))/R_TWO,BKG%r)
        anomaly%Mr1=M1
        anomaly%Mr2=M2
        BKG%anomaly_borders(1)=M1
        BKG%anomaly_borders(2)=M2
    CONTAINS
        FUNCTION GET_LAYER(x,R) RESULT(RES)
            REAL(DP),INTENT(IN)::x
            REAL(DP),INTENT(IN)::R(1:)
            INTEGER::RES
            RES=MINLOC(DIM(x,R),1)-1
            IF (RES==0) RES=SIZE(R)
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_SIGMA(sigma,BKG)
        REAL(DP), INTENT(IN)::  sigma(:)
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG
        BKG%sigma(BKG%anomaly_borders(1):&
                BKG%anomaly_borders(2))=sigma
    ENDSUBROUTINE

!#define old_c_bkg
#ifdef old_c_bkg

    SUBROUTINE CALCULATE_BKG(w,N,BKG)
        REAL(DP),INTENT(IN)::w
        INTEGER,INTENT(IN)::N
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG
        INTEGER::I
        ALLOCATE(BKG%Layers(0:BKG%Nl))
        BKG%Layers(0)=CREATE_SPHERICAL_LAYER(R_ZERO,BKG%r(1),BKG%sigma(0),w,N)
        DO I=1,BKG%Nl-1
            BKG%Layers(I)=CREATE_SPHERICAL_LAYER(BKG%r(I),BKG%r(I+1),BKG%sigma(I),w,N)
        ENDDO
        BKG%Layers(BKG%Nl)=CREATE_SPHERICAL_LAYER(BKG%r(BKG%Nl),-R_ONE,R_ZERO,w,N)
    ENDSUBROUTINE
#else

    SUBROUTINE CALCULATE_BKG(w,N,BKG)
        REAL(DP),INTENT(IN)::w
        INTEGER,INTENT(IN)::N
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG
        INTEGER::I
        ALLOCATE(BKG%Layers(0:BKG%Nl))
        
        CALL PREPARE_SPHERICAL_LAYER(R_ZERO,BKG%r(1),BKG%sigma(0),w,BKG%Layers(0))
        DO I=1,BKG%anomaly_borders(1)-1
            CALL PREPARE_SPHERICAL_LAYER(BKG%r(I),BKG%r(I+1),BKG%sigma(I),w,BKG%Layers(I))
        ENDDO

        DO I=BKG%anomaly_borders(1),BKG%anomaly_borders(2)-1
            BKG%Layers(I)=CREATE_SPHERICAL_LAYER(BKG%r(I),BKG%r(I+1),BKG%sigma(I),w,N)
        ENDDO
        DO I=BKG%anomaly_borders(2),BKG%Nl-1
            CALL PREPARE_SPHERICAL_LAYER(BKG%r(I),BKG%r(I+1),BKG%sigma(I),w,BKG%Layers(I))
        ENDDO
        CALL PREPARE_SPHERICAL_LAYER(BKG%r(BKG%Nl),-R_ONE,R_ZERO,w,BKG%Layers(BKG%Nl))

        BKG%b_bkg=CALCULATE_B_AT_LAYER(BKG%Layers,BKG%anomaly_borders(1),N)
        BKG%a_bkg=CALCULATE_A_AT_LAYER(BKG%Layers,BKG%anomaly_borders(2)-1,N)
    ENDSUBROUTINE
#endif
    FUNCTION CREATE_BACKGROUND(r,sigma,w,N) RESULT(RES)
        REAL(DP),INTENT(IN)::r(1:),sigma(0:)
        REAL(DP),INTENT(IN)::w
        INTEGER,INTENT(IN)::N
        TYPE(BACKGROUND_TYPE)::RES
        INTEGER::Nl,I
        Nl=SIZE(sigma)
        ALLOCATE(RES%Layers(0:Nl))
        RES%Nl=Nl
        RES%Layers(0)=CREATE_SPHERICAL_LAYER(R_ZERO,r(1),sigma(0),w,N)
        DO I=1,Nl-1
            RES%Layers(I)=CREATE_SPHERICAL_LAYER(r(I),r(I+1),sigma(I),w,N)
        ENDDO
        RES%Layers(Nl)=CREATE_SPHERICAL_LAYER(r(Nl),-R_ONE,R_ZERO,w,N)
    ENDFUNCTION

    FUNCTION CREATE_RADIAL_ANOMALY(Anomaly_Shape,bkg,M) RESULT(Anomaly)
        TYPE(ANOMALY_SHAPE_TYPE),INTENT(IN)::Anomaly_Shape
        TYPE(BACKGROUND_TYPE),INTENT(IN)::bkg
        INTEGER,INTENT(IN)::M
        TYPE(RADIAL_ANOMALY_TYPE)::Anomaly
        INTEGER::I,J
        ASSOCIATE(Nr=>Anomaly_Shape%Nr,Ar=>Anomaly_Shape%r,N=>bkg%Layers(&
                    &bkg%anomaly_borders(1))%N-M)
            Anomaly%Nr=Nr
            ALLOCATE(Anomaly%r(Nr+1))
            ALLOCATE(Anomaly%Layers(Nr))
            Anomaly%r=Ar
            Anomaly%Layers(:)%Spherical_Layer=CREATE_ANOMALOUS_LAYERS(Ar,bkg)
            DO I=1,Nr
                ASSOCIATE(Layer=>Anomaly%Layers(I))
                    !            ALLOCATE(Layer%Qj1(0:N,0:M))
                    !            ALLOCATE(Layer%Qj2(0:N,0:M))
                    !            ALLOCATE(Layer%Qh1(0:N,0:M))
                    !            ALLOCATE(Layer%Qh2(0:N,0:M))
                    ALLOCATE(Layer%Muj(0:N))
                    ALLOCATE(Layer%Muh(0:N))
                    ALLOCATE(Layer%sn(0:N))

                    ALLOCATE(Layer%Kappa_j(0:N))
                    ALLOCATE(Layer%Kappa_h(0:N))

                    ASSOCIATE(Rj1=>Layer%Spherical_Layer%Rj1,Rh1=>Layer%Spherical_Layer%Rh1,&
                                &Rj2=>Layer%Spherical_Layer%Rj2,Rh2=>Layer%Spherical_Layer%Rh2,&
                                &Qj1=>Layer%Qj1,Qh1=>Layer%Qh1,&
                                &Qj2=>Layer%Qj2,Qh2=>Layer%Qh2,&
                                &Muj=>Layer%Muj,Muh=>Layer%Muh,&
                                &z1=>Layer%Spherical_Layer%z1,&
                                &z2=>Layer%Spherical_Layer%z2,&
                                &s=>Layer%Spherical_Layer%s,&
                                &sn=>Layer%sn)


                        !                Qj1=GENERATE_SP_BESSEL_INTEGRALS_MODIFIED(z1,Rj1,N,M)
                        !                Qj2=GENERATE_SP_BESSEL_INTEGRALS_MODIFIED(z2,Rj2,N,M)
                        !                Qh1=GENERATE_SP_HANKEL_INTEGRALS_MODIFIED(z1,Rh1,N,M)
                        !                Qh2=GENERATE_SP_HANKEL_INTEGRALS_MODIFIED(z2,Rh2,N,M)

                        Muj=SP_BESSEL_MU(z2,s,Rj1,Rj2,N)
                        Muh=SP_HANKEL_MU(z2,s,Rh1,Rh2,N)
                        sn(0)=R_ONE
                        DO J=1,N
                            sn(J)=sn(J-1)*(R_ONE-s)
                        ENDDO
                        Layer%Kappa_j=(C_ONE+Muj*z2*z2)*sn
                        Layer%Kappa_h=(C_ONE+Muh*z2*z2)*sn*sn(1)
                    ENDASSOCIATE
                ENDASSOCIATE
            ENDDO
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION CREATE_RADIAL_ANOMALY2(Anomaly_Shape,bkg,M) RESULT(Anomaly)
        TYPE(ANOMALY_SHAPE_TYPE),INTENT(IN)::Anomaly_Shape
        TYPE(BACKGROUND_TYPE),INTENT(IN)::bkg
        INTEGER,INTENT(IN)::M
        TYPE(RADIAL_ANOMALY_TYPE2)::Anomaly
        INTEGER::I,J
        ASSOCIATE(Nr=>Anomaly_Shape%Nr,Ar=>Anomaly_Shape%r,N=>bkg%Layers(0)%N-M)
            Anomaly%Nr=Nr
            ALLOCATE(Anomaly%r(Nr+1))
            ALLOCATE(Anomaly%Layers(Nr))
            Anomaly%r=Ar
            Anomaly%Layers(:)%Spherical_Layer=CREATE_ANOMALOUS_LAYERS(Ar,bkg)
            DO I=1,Nr
                ASSOCIATE(Layer=>Anomaly%Layers(I))
                    ALLOCATE(Layer%Kappa_h(N))
                    ALLOCATE(Layer%Kappa_j(N))

                    ASSOCIATE(Rj1=>Layer%Spherical_Layer%Rj1,Rh1=>Layer%Spherical_Layer%Rh1,&
                                &Rj2=>Layer%Spherical_Layer%Rj2,Rh2=>Layer%Spherical_Layer%Rh2,&
                                &z1=>Layer%Spherical_Layer%z1,&
                                &z2=>Layer%Spherical_Layer%z2,&
                                &s=>Layer%Spherical_Layer%s)


                    ENDASSOCIATE
                ENDASSOCIATE
            ENDDO
        ENDASSOCIATE
    ENDFUNCTION


    FUNCTION CREATE_ANOMALOUS_LAYERS(r,bkg) RESULT(RES)
        REAL(DP),INTENT(IN)::r(1:)
        TYPE(BACKGROUND_TYPE),INTENT(IN)::bkg
        TYPE(SPHERICAL_LAYER_TYPE)::RES(SIZE(r)-1)
        INTEGER::I,Nr
        REAL(DP)::sg
        Nr=SIZE(r)-1
        ASSOCIATE(w=>bkg%Layers(1)%omega,N=>bkg%Layers(&
                    &bkg%anomaly_borders(1))%N)
            sg=GET_SIGMA(bkg%Layers,(r(1)+r(2))/R_TWO)
            RES(1)=CREATE_SPHERICAL_LAYER2(r(1),r(2),sg,w,N)
            DO I=2,Nr
                sg=GET_SIGMA(bkg%Layers,(r(I)+r(I+1))/R_TWO)
                RES(I)=CREATE_SPHERICAL_LAYER2(r(I),r(I+1),sg,w,N)
            ENDDO
        ENDASSOCIATE
    CONTAINS

        FUNCTION    GET_SIGMA(Layers,r) RESULT(RES)
            TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:)
            REAL(DP),INTENT(IN)::r
            REAL(DP)::RES
            INTEGER::I,N
            N=SIZE(Layers)-1
            DO I=0,N
                IF (r<Layers(I)%r2) THEN
                    RES=Layers(I)%sigma
                    RETURN
                ENDIF
            ENDDO
            RES=-R_ONE
        ENDFUNCTION
    ENDFUNCTION

#define old_bkg

    SUBROUTINE PREPARE_SPHERICAL_LAYER(r1,r2,sigma,w,layer)
        REAL(DP),INTENT(IN)::r1,r2,sigma
        REAL(DP),INTENT(IN)::w
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(OUT):: layer
        layer%r1=r1
        layer%r2=r2
        layer%s=R_ONE-r1/r2
        layer%sigma=sigma
        layer%omega=w
        layer%c_sigma=sigma-C_IONE*w*EPS0
        layer%iwm=C_IONE*w*MU0
        layer%k2=C_IONE*w*MU0*sigma
        layer%k=SQRT(C_IONE*w*MU0*sigma)
        layer%z1=layer%k*r1
        layer%z2=layer%k*r2
        layer%N=-2
    ENDSUBROUTINE

    FUNCTION CREATE_SPHERICAL_LAYER(r1,r2,sigma,w,N) RESULT(RES)
        REAL(DP),INTENT(IN)::r1,r2,sigma
        REAL(DP),INTENT(IN)::w
        INTEGER,INTENT(IN)::N
        TYPE(SPHERICAL_LAYER_TYPE)::RES
        INTEGER::I
        REAL(DP)::s2
        COMPLEX(DP)::A
        RES%r1=r1
        RES%r2=r2
        RES%s=R_ONE-r1/r2
        RES%sigma=sigma
        RES%omega=w
        RES%c_sigma=sigma-C_IONE*w*EPS0
        RES%iwm=C_IONE*w*MU0
        RES%k2=C_IONE*w*MU0*sigma
        RES%k=SQRT(C_IONE*w*MU0*sigma)
        RES%z1=RES%k*r1
        RES%z2=RES%k*r2
        RES%N=N
#ifdef old_bkg
        ALLOCATE(RES%Rj1(0:N),RES%Rj2(0:N))
        ALLOCATE(RES%Rh1(0:N),RES%Rh2(0:N))
        ALLOCATE(RES%Kappa(0:N))
        ASSOCIATE(    z1=>RES%z1,&
                    &    z2=>RES%z2,&
                    &    Rj1=>RES%Rj1,Rj2=>RES%Rj2,&
                    &    Rh1=>RES%Rh1,Rh2=>RES%Rh2,&
                    &    Kappa=>RES%Kappa,s=>RES%s&
                    &)
            Kappa=C_ZERO
            IF (r1>R_ZERO .AND. r2>R_ZERO) THEN
                Rj1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N)
                Rj2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N)
                Rh1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N)
                Rh2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N)
                Kappa(0)=INIT_KAPPA(z2,s)
                s2=(R_ONE-s)**2
                DO I=0,N-1
                    A=Rj1(I)*Rh2(I)/Rj2(I)/Rh1(I)*s2

                    IF (MIN(ABS(REAL(Kappa(I))),ABS(AIMAG(Kappa(I))))<&
                            &TINY(R_ONE)/MIN(ABS(REAL(A)),ABS(AIMAG(A)))) EXIT

                    Kappa(I+1)=Kappa(I)*A
                ENDDO
            ELSEIF (r2<=R_ZERO) THEN
                Rj1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N)
                DEALLOCATE(RES%Rj2)
                Rh1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N)
                DEALLOCATE(RES%Rh2)
                Kappa=C_ZERO
            ELSE
                DEALLOCATE(RES%Rj1)
                Rj2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N)
                DEALLOCATE(RES%Rh1)
                Rh2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N)
                Kappa=C_ZERO
            ENDIF
        ENDASSOCIATE
#else 
        !    CALL PREPARE_RATIOS(RES)
#endif
    CONTAINS
        FUNCTION INIT_KAPPA(z,s) RESULT(RES)
            COMPLEX(DP),INTENT(IN)::z
            REAL(DP),INTENT(IN)::s
            COMPLEX(DP)::RES
            REAL(DP),PARAMETER::Z_ABS_THRESHOLD=ACCURACY**0.2_DP
            COMPLEX(DP)::ES,EE,ES1
            IF (ABS(z)<Z_ABS_THRESHOLD) THEN
                RES=(z*(z*(z*(s*(s**2*((15.0_DP-6.0_DP*s)*s-10.0_DP)+1.0_DP)*z&
                        &+s**2*(s*(15.0_DP*C_IONE*s-30.0_DP*C_IONE)+15.0_DP*C_IONE))&
                        &+s*(s*(30.0_DP*s-45.0_DP)+15.0_DP))&
                        &+s*(45.0_DP*C_IONE-45.0_DP*C_IONE*s))-&
                        &45.0_DP*s+45.0_DP)/45.0_DP
            ELSE
                EE=EXP_Z(C_IONE*z*C_TWO)
                ES=EXP_Z(C_IONE*z*s*C_TWO)
                IF  (ABS(EE)<ACCURACY) THEN
                    RES=EE-ES
                ELSE
                    RES=(EE-ES)/(EE-C_ONE)
                ENDIF
            ENDIF
        ENDFUNCTION
    ENDFUNCTION

    FUNCTION CREATE_SPHERICAL_LAYER2(r1,r2,sigma,w,N) RESULT(RES)
        REAL(DP),INTENT(IN)::r1,r2,sigma
        REAL(DP),INTENT(IN)::w
        INTEGER,INTENT(IN)::N
        TYPE(SPHERICAL_LAYER_TYPE)::RES
        INTEGER::I
        REAL(DP)::s2
        COMPLEX(DP)::A
        RES%r1=r1
        RES%r2=r2
        RES%s=R_ONE-r1/r2
        RES%sigma=sigma
        RES%omega=w
        RES%c_sigma=sigma-C_IONE*w*EPS0
        RES%iwm=C_IONE*w*MU0
        RES%k2=C_IONE*w*MU0*sigma
        RES%k=SQRT(C_IONE*w*MU0*sigma)
        RES%z1=RES%k*r1
        RES%z2=RES%k*r2
        RES%N=N
        ALLOCATE(RES%Rj1(0:N),RES%Rj2(0:N))
        ALLOCATE(RES%Rh1(0:N),RES%Rh2(0:N))
        ALLOCATE(RES%Kappa(0:N))
        CALL PREPARE_RATIOS(RES)
    ENDFUNCTION

    SUBROUTINE PREPARE_RATIOS(Layer)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(INOUT)::Layer
        COMPLEX(DP) :: A
        REAL(DP) :: s2
        INTEGER :: I
        ASSOCIATE(  N=>Layer%N,&
                    r1=>Layer%r1,&
                    r2=>Layer%r2,&
                    z1=>Layer%z1,&
                    z2=>Layer%z2,&
                    Rj1=>Layer%Rj1,Rj2=>Layer%Rj2,&
                    Rh1=>Layer%Rh1,Rh2=>Layer%Rh2,&
                    Kappa=>Layer%Kappa,s=>Layer%s&
                    )
            Kappa=C_ZERO
            IF (r1>R_ZERO .AND. r2>R_ZERO) THEN
                Rj1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N)
                Rj2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N)
                Rh1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N)
                Rh2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N)
                Kappa(0)=INIT_KAPPA(z2,s)
                s2=(R_ONE-s)**2
                DO I=0,N-1
                    A=Rj1(I)*Rh2(I)/Rj2(I)/Rh1(I)*s2
                    IF (KAPPA_IS_SMALL(Kappa(I),&
                            &TINY(R_ONE)/MIN(ABS(REAL(A)),ABS(AIMAG(A))))) EXIT
                    Kappa(I+1)=Kappa(I)*A
                    IF (KAPPA_IS_SMALL(Kappa(I),TINY(R_ONE)/EPSILON(R_ONE))) EXIT
                ENDDO
            ELSEIF (r2<=R_ZERO) THEN
                Rj1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N)
                Rh1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N)
            ELSE
                Rj2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N)
                Rh2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N)
            ENDIF
        END ASSOCIATE
    CONTAINS
        PURE  FUNCTION KAPPA_IS_SMALL(Kappa,T) RESULT(RES)
            COMPLEX(DP), INTENT(IN)::Kappa
            REAL(DP), INTENT(IN):: T
            LOGICAL ::RES
            RES=.FALSE.
            IF (MIN(ABS(REAL(Kappa)),ABS(AIMAG(Kappa)))<T)&
                    RES=.TRUE.
        ENDFUNCTION
        PURE  FUNCTION INIT_KAPPA(z,s) RESULT(RES)
            COMPLEX(DP),INTENT(IN)::z
            REAL(DP),INTENT(IN)::s
            COMPLEX(DP)::RES
            REAL(DP),PARAMETER::Z_ABS_THRESHOLD=ACCURACY**0.2_DP
            COMPLEX(DP)::ES,EE,ES1
            IF (ABS(z)<Z_ABS_THRESHOLD) THEN
                RES=(z*(z*(z*(s*(s**2*((15.0_DP-6.0_DP*s)*s-10.0_DP)+1.0_DP)*z&
                        &+s**2*(s*(15.0_DP*C_IONE*s-30.0_DP*C_IONE)+15.0_DP*C_IONE))&
                        &+s*(s*(30.0_DP*s-45.0_DP)+15.0_DP))&
                        &+s*(45.0_DP*C_IONE-45.0_DP*C_IONE*s))-&
                        &45.0_DP*s+45.0_DP)/45.0_DP
            ELSE
                EE=EXP_Z(C_IONE*z*C_TWO)
                ES=EXP_Z(C_IONE*z*s*C_TWO)
                IF  (ABS(EE)<ACCURACY) THEN
                    RES=EE-ES
                ELSE
                    RES=(EE-ES)/(EE-C_ONE)
                ENDIF
            ENDIF
        ENDFUNCTION
    ENDSUBROUTINE

    FUNCTION CALCULATE_A_FOR_BKG(Layers,l,n) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:)
        INTEGER,INTENT(IN)::n,l
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::a(2)
        INTEGER::I,Nl
        Nl=SIZE(Layers)-1
        a=C_ZERO
        DO I=Nl-1,l,-1
            a=CALCULATE_NEXT_A(a,Layers(I:I+1),I,n)
        ENDDO
        RES=a
    ENDFUNCTION

    FUNCTION CALCULATE_A_FOR_ANOMALY(BKG,n) RESULT(RES)
        TYPE(BACKGROUND_TYPE)::BKG
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2,BKG%anomaly_borders(1):BKG%anomaly_borders(2))
        COMPLEX(DP)::a(2)
        INTEGER::I,Nl
        a=BKG%a_bkg(:,n)
        DO I=BKG%anomaly_borders(2),BKG%anomaly_borders(1),-1
            a=CALCULATE_NEXT_A(a,BKG%Layers(I:I+1),I,n)
            RES(:,I)=a
        ENDDO

    ENDFUNCTION
    FUNCTION CALCULATE_A_AT_LAYER(Layers,l,N) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:)
        INTEGER,INTENT(IN)::l,N
        COMPLEX(DP) ::RES(2,N)
        TYPE(SPHERICAL_LAYER_TYPE) :: tmp_layers(0:1)
        COMPLEX(DP) :: b(2)
        INTEGER  ::  J, Il, II(0:1),Nl

        ALLOCATE(tmp_layers(0)%Rj1(0:N))
        ALLOCATE(tmp_layers(0)%Rj2(0:N))
        ALLOCATE(tmp_layers(0)%Rh1(0:N))
        ALLOCATE(tmp_layers(0)%Rh2(0:N))
        ALLOCATE(tmp_layers(0)%Kappa(0:N))

        ALLOCATE(tmp_layers(1)%Rj1(0:N))
        ALLOCATE(tmp_layers(1)%Rj2(0:N))
        ALLOCATE(tmp_layers(1)%Rh1(0:N))
        ALLOCATE(tmp_layers(1)%Rh2(0:N))
        ALLOCATE(tmp_layers(1)%Kappa(0:N))

        Nl=SIZE(Layers)-1

        CALL COPY_LAYER_PARTLY(Layers(Nl),tmp_layers(1))
        tmp_layers(1)%N=N
        CALL PREPARE_RATIOS(tmp_layers(1))
        RES=C_ZERO
        II=[0,1]
        DO Il=Nl-1,l
            CALL COPY_LAYER_PARTLY(Layers(Il),tmp_layers(II(0)))
            tmp_layers(II(0))%N=N
            CALL PREPARE_RATIOS(tmp_layers(II(0)))
            DO J=1, N
                RES(:,J)=CALCULATE_NEXT_A(RES(:,J),tmp_layers,II,Il,J)
            ENDDO
            II=1-II
        ENDDO
    ENDFUNCTION


    FUNCTION CALCULATE_NEXT_A_NAIVE(a2,Layers,l,n) RESULT(RES)!a_{l+1} - > a_{l}
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::a2(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(l:l+1)
        COMPLEX(DP)::RES(2)
        INTEGER, PARAMETER::II(2)=[0,1]
        RES=CALCULATE_NEXT_A(a2,Layers,II,l,n)
    ENDFUNCTION

    FUNCTION CALCULATE_NEXT_A_VEC(a2,Layers,II,l,n) RESULT(RES)!a_{l+1} - > a_{l}
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::a2(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:1)
        INTEGER, INTENT(IN)::II(l:l+1)
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::sg,u2,z2,C, W0
        ASSOCIATE(    r=>Layers(II(l))%r2,&
                    &    sigma2=>Layers(II(l+1))%c_sigma,&
                    &    sigma1=>Layers(II(l))%c_sigma,&
                    &    Rj1=>Layers(II(l))%Rj2(n),&
                    &    Rj2=>Layers(II(l+1))%Rj1(n),&
                    &    Rh1=>Layers(II(l))%Rh2(n),&
                    &    Rh2=>Layers(II(l+1))%Rh1(n),&
                    &    W=>Layers(II(l+1))%Kappa(n)&
                    &)
            W0=W
            CALL ZEROFY_WRT_ONE(MAXVAL(ABS(a2)),W0)
            IF (ABS(sigma2)<ABS(sigma1)) THEN
                sg=sigma2/sigma1
                z2=r*r*Layers(II(l))%k2
                RES=CALCULATE_NEXT_A_1(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,a2)
            ELSE
                sg=sigma1/sigma2
                z2=r*r*Layers(II(l+1))%k2
                RES=CALCULATE_NEXT_A_2(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,a2)
            ENDIF

        ENDASSOCIATE
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_A_1(sg,z2,W,RH1,RH2,RJ1,RJ2,n,a2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,a2(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)
        RES(1) = ((-a2(1)*RJ2*W*sg*z2)+a2(1)*RH1*W-RH2&
                &+RH1)/((a2(1)*RJ2*W*sg-a2(1)*RJ1*W-RJ1)*z2+RH2)

        RES(2) = ((-a2(2)*RJ2*W*sg*z2)+(((-a2(2)*W)-C_ONE)*n+a2(2)&
                &*RH1*W+RH1)*sg+(a2(2)*W+C_ONE)*n-RH2)/(((a2(2)*RJ2-a2(2)*RJ1)*W-RJ1)&
                &*sg*z2+(a2(2)*W+C_ONE)*n*sg+((-a2(2)*W)-C_ONE)*n+RH2)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_A_2(sg,z2,W,RH1,RH2,RJ1,RJ2,n,a2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,a2(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)

        RES(1) = (a2(1)*RJ2*W*z2-a2(1)*RH1*W+RH2-RH1)/(((a2(1)&
                &*RJ1*W+RJ1)*sg-a2(1)*RJ2*W)*z2-RH2)

        RES(2) = ((-a2(2)*RJ2*W*sg*z2)+((a2(2)*W+C_ONE)*n-RH2)&
                &*sg+((-a2(2)*W)-C_ONE)*n+a2(2)*RH1*W+RH1)/(((a2(2)*RJ2-a2(2)*RJ1)*W-RJ1)&
                &*sg*z2+(((-a2(2)*W)-C_ONE)*n+RH2)*sg+(a2(2)*W+C_ONE)*n)
    ENDFUNCTION



    FUNCTION CALCULATE_B_FOR_BKG(Layers,l,n) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:)
        INTEGER,INTENT(IN)::n,l
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::b(2)
        INTEGER::I,Nl
        Nl=SIZE(Layers)-1
        b=C_ZERO
        DO I=1,l
            b=CALCULATE_NEXT_B(b,Layers(I-1:I),I,n)
        ENDDO
        RES=b
    ENDFUNCTION

    FUNCTION CALCULATE_B_FOR_ANOMALY(BKG,n) RESULT(RES)
        TYPE(BACKGROUND_TYPE)::BKG
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2,BKG%anomaly_borders(1):BKG%anomaly_borders(2))
        COMPLEX(DP)::b(2)
        INTEGER::I,Nl
        
        b=BKG%b_bkg(:,n)
        DO I=BKG%anomaly_borders(1),BKG%anomaly_borders(2)
            b=CALCULATE_NEXT_B(b,BKG%Layers(I-1:I),I,n)
            RES(:,I)=b
        ENDDO

    ENDFUNCTION

    FUNCTION CALCULATE_B_AT_LAYER(Layers,l,N) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:)
        INTEGER,INTENT(IN)::l,N
        COMPLEX(DP) ::RES(2,N)
        TYPE(SPHERICAL_LAYER_TYPE) :: tmp_layers(0:1)
        INTEGER  ::  J, Il, II(0:1)

        ALLOCATE(tmp_layers(0)%Rj1(0:N))
        ALLOCATE(tmp_layers(0)%Rj2(0:N))
        ALLOCATE(tmp_layers(0)%Rh1(0:N))
        ALLOCATE(tmp_layers(0)%Rh2(0:N))
        ALLOCATE(tmp_layers(0)%Kappa(0:N))

        ALLOCATE(tmp_layers(1)%Rj1(0:N))
        ALLOCATE(tmp_layers(1)%Rj2(0:N))
        ALLOCATE(tmp_layers(1)%Rh1(0:N))
        ALLOCATE(tmp_layers(1)%Rh2(0:N))
        ALLOCATE(tmp_layers(1)%Kappa(0:N))

        CALL COPY_LAYER_PARTLY(Layers(0),tmp_layers(0))
        tmp_layers(0)%N=N
        CALL PREPARE_RATIOS(tmp_layers(0))
        RES=C_ZERO
        II=[0,1]
        DO Il=1,l
            CALL COPY_LAYER_PARTLY(Layers(Il),tmp_layers(II(1)))
            tmp_layers(II(1))%N=N
            CALL PREPARE_RATIOS(tmp_layers(II(1)))
            DO J=1, N
                RES(:,J)=CALCULATE_NEXT_B(RES(:,J),tmp_layers,II,Il,J)
            ENDDO
            II=1-II
        ENDDO

    ENDFUNCTION


    FUNCTION CALCULATE_NEXT_B_NAIVE(b1,Layers,l,n) RESULT(RES)
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::b1(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(l-1:l)
        COMPLEX(DP)::RES(2)
        INTEGER, PARAMETER::II(2)=[0,1]
        RES=CALCULATE_NEXT_B(b1,Layers,II,l,n)
    ENDFUNCTION

    FUNCTION CALCULATE_NEXT_B_VEC(b1,Layers,II,l,n) RESULT(RES)
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::b1(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:1)
        INTEGER,INTENT(IN)::II(l-1:l)
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::sg,u2,z2,C, W0
        ASSOCIATE(    k2=>Layers(II(l))%k2,&
                    &    r=>Layers(II(l))%r2,&
                    &    sigma2=>Layers(II(l))%c_sigma,&
                    &    sigma1=>Layers(II(l-1))%c_sigma,&
                    &    Rj1=>Layers(II(l-1))%Rj2(n),&
                    &    Rj2=>Layers(II(l))%Rj1(n),&
                    &    Rh1=>Layers(II(l-1))%Rh2(n),&
                    &    Rh2=>Layers(II(l))%Rh1(n),&
                    &    W=>Layers(II(l-1))%Kappa(n)&
                    &)
            W0=W
            CALL ZEROFY_WRT_ONE(MAXVAL(ABS(b1)),W0)
            IF (ABS(sigma1)>ABS(sigma2)) THEN
                sg=sigma2/sigma1
                z2=r*r*Layers(II(l-1))%k2
                RES=CALCULATE_NEXT_B_1(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,b1)
            ELSE
                sg=sigma1/sigma2
                z2=r*r*Layers(II(l))%k2
                RES=CALCULATE_NEXT_B_2(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,b1)
            ENDIF
        ENDASSOCIATE
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_B_1(sg,z2,W,RH1,RH2,RJ1,RJ2,n,b1) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,b1(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)

        RES(1) = (((b1(1)*RJ2*W+RJ2)*sg-RJ1)*z2-b1(1)*RH1&
                &*W)/(RJ1*z2+(b1(1)*RH1-b1(1)*RH2)*W-RH2)

        RES(2) = ((b1(2)*RJ2*W+RJ2-RJ1)*sg*z2+((b1(2)*W+C_ONE)&
                &*n-b1(2)*RH1*W)*sg+((-b1(2)*W)-C_ONE)*n)/(RJ1*sg*z2+(((-b1(2)*W)-C_ONE)&
                &*n+b1(2)*RH1*W)*sg+(b1(2)*W+C_ONE)*n-b1(2)*RH2*W-RH2)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_B_2(sg,z2,W,RH1,RH2,RJ1,RJ2,n,b1) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,b1(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)

        RES(1) = (((-RJ1*sg)+b1(1)*RJ2*W+RJ2)*z2-b1(1)*RH1*W)/(RJ1&
                &*sg*z2+(b1(1)*RH1-b1(1)*RH2)*W-RH2)


        RES(2) = ((b1(2)*RJ2*W+RJ2-RJ1)*sg*z2+((-b1(2)*W)-C_ONE)&
                &*n*sg+(b1(2)*W+C_ONE)*n-b1(2)*RH1*W)/(RJ1*sg*z2+((b1(2)*W+C_ONE)&
                &*n-b1(2)*RH2*W-RH2)*sg+((-b1(2)*W)-C_ONE)*n+b1(2)*RH1*W)

    ENDFUNCTION

    SUBROUTINE COPY_LAYER_PARTLY(Layer_in,Layer_out)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layer_in
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(INOUT)::Layer_out
        Layer_out%r1      =Layer_in%r1         
        Layer_out%r2      =Layer_in%r2
        Layer_out%s       =Layer_in%s
        Layer_out%sigma   =Layer_in%sigma
        Layer_out%omega   =Layer_in%omega
        Layer_out%c_sigma =Layer_in%c_sigma
        Layer_out%k       =Layer_in%k
        Layer_out%k2      =Layer_in%k2
        Layer_out%z1      =Layer_in%z1
        Layer_out%z2      =Layer_in%z2
        Layer_out%iwm     =Layer_in%iwm
        Layer_out%N       =Layer_in%N
    ENDSUBROUTINE


    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_LAYER(Layer,n,k) RESULT(RES)!~Q_{n-1}^h
        TYPE (ANOMALY_LAYER_TYPE),INTENT(IN)::Layer
        INTEGER,INTENT(IN)::n,k
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22
        IF (k==0) THEN
            R=GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_LAYER0(Layer,n)
        ELSE
            ASSOCIATE(Q1=>Layer%Qh1(n-1,k),Q2=>Layer%Qh2(n-1,k),&
                        &Mu=>Layer%Muh(n-1),&
                        &z1=>Layer%Spherical_Layer%z1,&
                        &z2=>Layer%Spherical_Layer%z2,&
                        &sn=>Layer%sn)    
                z22=z2*z2
                R=Q2*(C_ONE+z22*Mu)*sn(n)/sn(k)-Q1
            ENDASSOCIATE
        ENDIF
        RES=R
    ENDFUNCTION


    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_HANKEL_OVER_LAYER0(Layer,n) RESULT(RES)!~Q_{n-1}^h
        TYPE (ANOMALY_LAYER_TYPE),INTENT(IN)::Layer
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22,C
        ASSOCIATE(Q1=>Layer%Qh1(n-1,0),Q2=>Layer%Qh2(n-1,0),&
                    &Mu=>Layer%Muh(n-1),&
                    &z1=>Layer%Spherical_Layer%z1,&
                    &z2=>Layer%Spherical_Layer%z2,&
                    &sn=>Layer%sn)    
            z12=z1*z1
            z22=z2*z2
            A1=z12*Q1-(C_TWO-C_ONE/(n))
            A2=z22*Q2-(C_TWO-C_ONE/(n))
            R=A2*(C_ONE+z22*Mu)*sn(n)-A1
        ENDASSOCIATE
        RES=R
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_LAYER(Layer,n,k) RESULT(RES)!~Q_{n-1}^h
        TYPE (ANOMALY_LAYER_TYPE),INTENT(IN)::Layer
        INTEGER,INTENT(IN)::n,k
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22
        IF (k==0) THEN
            R=GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_LAYER0(Layer,n)
        ELSE
            ASSOCIATE(Q1=>Layer%Qh1(n+1,k),Q2=>Layer%Qh2(n+1,k),&
                        &Mu=>Layer%Muh(n+1),&
                        &z1=>Layer%Spherical_Layer%z1,&
                        &z2=>Layer%Spherical_Layer%z2,&
                        &sn=>Layer%sn)

                z22=z2*z2
                R=Q2-Q1*(C_ONE+z22*Mu)*sn(n+1)
            ENDASSOCIATE
        ENDIF
        RES=R
    ENDFUNCTION


    ELEMENTAL FUNCTION GET_NORMALIZED_INTEGRAL_OF_SP_BESSEL_OVER_LAYER0(Layer,n) RESULT(RES)!~Q_{n-1}^h
        TYPE (ANOMALY_LAYER_TYPE),INTENT(IN)::Layer
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::A1,A2,R,z12,z22,C
        ASSOCIATE(Q1=>Layer%Qh1(n+1,0),Q2=>Layer%Qh2(n+1,0),&
                    &Mu=>Layer%Muh(n+1),&
                    &z1=>Layer%Spherical_Layer%z1,&
                    &z2=>Layer%Spherical_Layer%z2,&
                    &sn=>Layer%sn)    
            z12=z1*z1
            z22=z2*z2
            A1=z12*Q1+(C_TWO+C_ONE/(n+C_ONE))
            A2=z22*Q2+(C_TWO+C_ONE/(n+C_ONE))
            R=A2-A1*(C_ONE+z22*Mu)*sn(n+1)
        ENDASSOCIATE
        RES=R
    ENDFUNCTION
END MODULE  LAYERED_MEDIA_MODULE

PROGRAM TEST
    USE SPHERICAL_BESSEL_MODULE
    USE PRECISION_CONTROL_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LOAD_INPUT_MODULE
    USE LAYERED_MEDIA_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE 
    USE DEBUG_UTILITIES
    USE LATERAL_DATA_TYPES_MODULE   
    USE GLOBAL_LATERAL_INTEGRATION_2D_MODULE
    USE TABLE_INTEGRATION_MODULE
    USE DOUBLE_LATERAL_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
    USE OPERATORS_MODULE
    USE LOGGER_MODULE
!    USE INTEGRATE_SINGULARITY_MODULE
    IMPLICIT NONE
    INTEGER,PARAMETER::N=200000
    INTEGER,PARAMETER::NP=10000

    INTEGER,PARAMETER::Ngauss=8


    REAL(DP),ALLOCATABLE::r(:),sigma(:),freqs(:)
    TYPE(FSON_VALUE), POINTER :: input_data
    INTEGER::I,J,I1
    COMPLEX(DP)::C(4,5),D(4),Rl1,Rl2,a0(2),a(2),b(2),a1(2),a2(2),a3(2),b1(2),b2(2)
    COMPLEX(DP)::a_bkg(2),b_bkg(2),K_bkg(2),AA,AA1
    REAL(DP)::C0(1:N-10,0:2),t,tt(0:NP),tt1(0:NP),XX(0:Np,2)
    REAL(DP)::C1(0:N-9,0:2),P0(0:NP,2),P1(0:NP,2),P2(0:NP,2)
    REAL(DP)::B_2d(1:N-10),B_3d(1:N-10),B_4d(1:N-10),C_2d(1:N-10)
    REAL(DP)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
    REAL(DP)::COLLOC_COEFFS(12,0:N-10)
    REAL(DP)::MC(N-10,0:5),x1,x2,x,dx,M
    REAL(DP),ALLOCATABLE::YY(:)
    COMPLEX(DP)::MM3(0:3),MM4(0:4),MM5(0:5),GpA,ST(3)
    COMPLEX(DP)::SS0(0:2),Q0,Q1,SS1(0:2),F0(0:NP,2),FF,F(1:N),Q2(3),Q4(3),DF0(0:Np)
    COMPLEX(DP)::Gp1(1:N-10),GG(1:N-10,4)
    COMPLEX(DP)::Gp2(1:N-10)
    COMPLEX(DP)::Gt1(1:N-10),G3(1:N-10),G4(1:N-10),tmp
    COMPLEX(DP),ALLOCATABLE::Gtt(:,:)
    COMPLEX(DP)::tmp1,tmp2,tmp3
    TYPE(BACKGROUND_TYPE)::BKG
    TYPE(RADIAL_ANOMALY_TYPE)::Anomaly
    TYPE(ANOMALY_SHAPE_TYPE)::Anomaly_Shape
    TYPE(CELL_RECV_TRIG_DATA)::CR
    INTEGER::NNN
    TYPE(TABLE_FUNC)::G_LAT_P_TABLE
    TYPE(TABLE_FUNC2)::G_LAT_P_TABLE2
    TYPE(TABLE_FUNC)::G_LAT_T_TABLE
    TYPE(TABLE_FUNC)::G_LAT_Z_TABLE
    TYPE(TABLE_FUNC)::G_ZZ_TABLE
    PROCEDURE(ASSYMP_COS_EXPAND),POINTER::LOG_COS=>EXPAND_LOG_COS
    PROCEDURE(PREPARE_COEFFS_FOR_ANALYTICAL_INTEGRATION),&
                    &POINTER :: PREP_GTT=>PREPARE_COEFFS_FOR_G_TT
    PROCEDURE(PREPARE_COEFFS_FOR_ANALYTICAL_INTEGRATION),&
                    &POINTER :: PREP_GPP=>PREPARE_COEFFS_FOR_G_PP
    TYPE(TABLE_FUNC2)::TF(5)

    TYPE (NODES_WEIGHTS_PHI_TYPE)::WN_phi
    TYPE (NODES_WEIGHTS_THETA_TYPE)::WN_theta
    REAL(DP),ALLOCATABLE::thetas(:)

    TYPE (GRID_TRIGONOMETRY) :: GRID
    INTEGER::Nphi,Ntheta
    INTEGER,ALLOCATABLE::INTERVALS(:,:,:)
    REAL(DP)::g,dds, dd0, dd1, msin, dphi
    REAL(DP), ALLOCATABLE :: dist(:,:,:)
    COMPLEX(DP), ALLOCATABLE::A2A(:,:,:)
    REAL(DP),ALLOCATABLE::r3(:)
    TYPE (OPERATOR_A2A) ::IE_OP
    INTEGER::CC(3)
    REAL(DP):: storage
    CALL InitTimer
    CALL INITILIZE_LOGGER(.FALSE.)
    
    CALL LOGGER("GEMMIE BUILD FROM "//__TIME__//" "//__DATE__)

    input_data => fson_parse(trim("test.json"))
    CALL Load_Background(input_data,sigma,r)

    CALL LOAD_FREQUENCIES_FROM_LIST(input_data,freqs)
    Anomaly_Shape=LOAD_ANOMALY_SHAPE(input_data)
    CALL LOGGER("Load") 
    CALL PREPARE_BACKGROUND(r,sigma,BKG,Anomaly_Shape)
    CALL CALCULATE_BKG(R_TWO*PI*freqs(1), N, BKG)
 !   BKG=CREATE_BACKGROUND(r,sigma,R_TWO*PI*freqs(1),N)
    storage=GET_BKG_SIZE(BKG)/1024.0_DP/1024.0_DP/1024.0_DP
    CALL PRINT_CALC_NUMBER("STORAGE SPACE FOR BACKGROUND: ",storage, " GB")
    CALL LOGGER("PREPARE BKG")
    Anomaly=CREATE_RADIAL_ANOMALY(Anomaly_Shape,bkg,5)
    CALL LOGGER("PREPARE ANOMALY")
    
    Ntheta=Anomaly_Shape%Ntheta
    Nphi=Anomaly_Shape%Nphi/2
    ALLOCATE(thetas(0:Ntheta))
    thetas=Anomaly_Shape%thetas
    dphi=Anomaly_Shape%dphi
    WN_phi=PREPARE_PHI_WEIGHTS_NODES(dphi,0,Nphi-1,1,1)
    WN_theta=PREPARE_THETA_WEIGHTS_NODES(thetas,0,Nphi-1,0,Ntheta-1,1,1)
    GRID=LOAD_GRID_TRIGONOMETRY(dphi,thetas,Nphi)
    ALLOCATE(INTERVALS(Ntheta,Ntheta,Nphi))
    ALLOCATE(dist(Ntheta,Ntheta,Nphi))
    CALL PREPARE_MAPPER(GRID, INTERVALS, g, dd0, dd1, msin, CC ,dist) 

    ASSOCIATE(z=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%z2,&
            &s=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%s,&
            &Rj1=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%Rj1,&
            &Rj2=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%Rj2,&
            &Rh1=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%Rh1,&
            &Rh2=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%Rh2,&
            &z1=>Anomaly%Layers(Anomaly%Nr)%Spherical_Layer%z1,&
            &kappa_j=>Anomaly%Layers(Anomaly%Nr)%kappa_j,&
            &kappa_h=>Anomaly%Layers(Anomaly%Nr)%kappa_h,&
            &r0=>bkg%Layers(bkg%Nl-1)%r2,&
            &sigma1=>bkg%Layers(bkg%Nl-1)%c_sigma)

        CALL PREPARE_OPERATOR_A2A(Anomaly_Shape,1,1, N,IE_OP)
        !       PRINT*,z,s
        K_bkg=C_ONE
        a_bkg=[C_ZERO,-C_ONE]
        b_bkg=C_ZERO
        !       READ*,NNN
        NNN=-1

        phi_s=[R_ZERO,t]
        phi_r=[R_ZERO,t]!+15.0_DP*t

        !       theta_s=[HALF_PI-t,HALF_PI]!+15.0_DP*t
        theta_r=[HALF_PI-t,HALF_PI]!+15.0_DP*t

        !       theta_s=[R_ZERO,t]!+15.0_DP*t
        !       theta_r=[R_ZERO,t]

        theta_s=[t*R_TWO,t*R_TWO+t]+5.0_DP*t
        !       theta_r=[t*R_TWO,t*R_TWO+t]!+15.0_DP*t

        !   CR=LOAD_CELL_RECV_TRIG_DATA(SUM(theta_r)*R_HALF,SUM(phi_r)*R_HALF,&
        !           &theta_s(1),theta_s(2),phi_s(1),phi_s(2))

        CALL LOGGER("Lat coeffs")


        x1=t
        x2=1.25_DP*t


        !   CALL CALCULATE_MOMENT_COEFFS_MANY2(x1,x2,N-10,5,MC)
        GpA=G_LAT_P_ASSYMPTOTIC(r0,s,sigma1)

        SS1=0
        SS0=0
        F0=C_ZERO
        FF=0
        P0=R_ONE
        F=R_ZERO

        DO I=0,Np
            tt1(I)=(I*(x2-x1))/Np+x1
        ENDDO



        XX(:,1)=R_ONE-R_TWO*tt1(:)**2!-R_HALF*t**2
        XX(:,2)=R_ONE-R_TWO*SIN(tt1(:))**2!-R_HALF*t**2
        P1=XX
        GG=INTEGRATE_MATCH_SINGULAR_PART_ALL(Anomaly%Layers(Anomaly%Nr),N-10)
        GG=GG+INTEGRATE_MATCH_SMOOTH_PART2(bkg,Anomaly%Layers(Anomaly%Nr),N-10)
        STOP
        DO I=1,N-10,1
            !   a1=CALCULATE_A_FOR_BKG(bkg%Layers,bkg%Nl-1,I)
            !   b1=CALCULATE_B_FOR_BKG(bkg%Layers,bkg%Nl-1,I)
            !   D=INTEGRATE_MATCH_SMOOTH_PART(Anomaly%Layers(Anomaly%Nr),I,a1,b1)
            !   GG(I,:)=INTEGRATE_MATCH_SINGULAR_PART(Anomaly%Layers(Anomaly%Nr),I)
            !   D=D+INTEGRATE_MATCH_SINGULAR_PART(Anomaly%Layers(Anomaly%Nr),I)
            !   Gp1(I)=D(1)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
            !   Gt1(I)=D(2)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
            !   G3(I)=D(3)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)
            !   G4(I)=D(4)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)

            Gp1(I)=GG(I,1)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
            Gt1(I)=GG(I,2)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
            G3(I)=GG(I,3)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)
            G4(I)=GG(I,4)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)
        ENDDO

        CALL LOGGER("Gp")
        !       PRINT*,SUM(G4),SUM(G3),SUM(Gt1)
        !       PRINT*,SUM(GG(:,4)),SUM(GG(:,3)),SUM(GG(:,2))
        !       PRINT*,"????",  B_4d(1),B_4d(1000),B_4d(N-10)
        Q2=C_ZERO
        Q4=C_ZERO
        FF=C_ZERO
        AA=C_ZERO
        AA1=C_ZERO
        MM5=C_ZERO
        !   DO I=1,N-10,1
        !       Q2(1)=Q2(1)+Gp1(I)*COLLOC_COEFFS(2,I)
        !       Q2(2)=Q2(2)-Gp1(I)*COLLOC_COEFFS(3,I)

        !       Q4(1)=Q4(1)+B_2d(I)*Gp1(I)
        !       Q4(2)=Q4(2)+B_3d(I)*Gp1(I)
        !       Q4(3)=Q4(3)+B_4d(I)*Gp1(I)

        !       AA=AA+Gt1(I)*COLLOC_COEFFS(1,I)
        !       AA1=AA1+Gt1(I)*C_2d(I)
        !SS1=SS1+D(1)*C1(I,:)
        !       MM5=MM5+MC(I,:)*Gp1(I)
        !       F0=F0+Gp1(I)*P1
        !       FF=FF+Gp1(I)
        !       P2=GET_NEXT_LEG_POL(I+1,XX,P1,P0)
        !       P0=P1
        !       P1=P2
        !   ENDDO
        PRINT*,"%",s
        dds=GET_FIRST_NODE(s,512,1,dphi,dphi)
        TF(1)=CREATE_TABLE2([dds,dd0,dd1],[msin,R_ONE,R_ONE],[GEOM_STEP,g,g], PMAX)
        TF(2)=CREATE_TABLE2([dds,dd0,dd1],[msin,R_ONE,R_ONE],[GEOM_STEP,g,g], PMAX)
        G_LAT_P_TABLE = CREATE_TABLE(s,3,512,dphi, dphi)
        G_LAT_T_TABLE = CREATE_TABLE(s,3,512,dphi, dphi)
        G_LAT_Z_TABLE = CREATE_TABLE(s,3,512,dphi, dphi)
        G_ZZ_TABLE = CREATE_TABLE(s,3,512,dphi, dphi)

    !    PRINT*,"%",G_LAT_P_TABLE%X(G_LAT_P_TABLE%N-1:)
!        GpA=C_ZERO
!        GPA=0
        tmp2=C_ZERO
#ifdef QUAD
#if QUAD==1
        GP1=CMPLX(GP1,KIND=8)
        GT1=CMPLX(GT1,KIND=8)
        PRINT*,"%","QUAD=",QUAD
#endif
#endif
        !#define NOT_TABLE
#ifndef NOT_TABLE
        CALL FILL_TABLE(Gt1,G_LAT_T_TABLE)
        CALL FILL_TABLE(Gt1,TF(1),PREP_GTT)
       

        CALL FILL_TABLE(Gp1,G_LAT_P_TABLE,GpA/PI4)
        CALL FILL_TABLE(Gp1,TF(2),PREP_GPP,GpA/PI4,LOG_COS)

#endif
!#define validate_g0
#ifdef validate_g0
        CALL VALIDATE_BY_G0(TF(2),PI/180.0_DP*105,PI/180.0_DP*45,R_ZERO)
!        CALL VALIDATE_BY_G0(TF(1),PI/4,R_ZERO,R_ZERO)
!        STOP
#endif

        dx=(R_ONE)/NP
        PRINT*,"%", GEOM_STEP, TF(1)%Nsin, TF(1)%Ncos
        PRINT*,"%AA",GpA/PI4
        PRINT*,"%AA",TF(2)%CORR_MULT
!#define test_spline
#ifdef test_spline
        DO J=1,NP
            !           PRINT*,"=============== "
            !           ST=C_ZERO
            x=G_LAT_P_TABLE%X(LBOUND(G_LAT_P_TABLE%X,1))+J*dx

            tmp2=CALCULATE_BY_TABLE_DERIVATIVE(G_LAT_P_TABLE,x)-R_TWO/x*GpA/PI4!/x/(-4.0_DP)
            tmp1=CALCULATE_BY_TABLE_DERIVATIVE_ALL(TF(2),x)!/x/(-4.0_DP)
            PRINT*,x,REAL(tmp1), REAL(tmp2), AIMAG(tmp1), AIMAG(tmp2), ABS(tmp1/tmp2-1)
        ENDDO
        STOP
#endif


        PRINT*,"%",N
        tmp3=0
        ALLOCATE(A2A(Ntheta,Ntheta,Nphi))
        A2A=C_ZERO
        CALL LOGGER("G_THETA_THETA")
        CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE(GRID,INTERVALS,TF,32,1,WN_phi,WN_theta,A2A)
        PRINT*, "%", SUM(A2A)
        CALL LOGGER("INTEGRATION BY SCALAR DONE")

        CALL CALCULATE_A2A(anomaly,bkg,IE_OP)
#define dump_txt
#ifdef dump_txt
        DO J=1,1!GRID%Nphi
            DO I1=45,45!1,GRID%Ntheta
                DO I=45,45!GRID%Ntheta
                    PRINT '(8ES12.2E3)', (I-0.5)*dphi, (J-0.5)*dphi,&
                        IE_OP%G(1,1,I,I1,1,J), A2A(I,I1,J), IE_OP%G(1,1,I,I1,1,J)/A2A(I,I1,J)
                ENDDO
            ENDDO
        ENDDO
#endif
!#define TERM_WISE
#ifdef TERM_WISE
        M=R_ZERO
        PRINT*,"%AA",G_LAT_P_TABLE2%CORR_MULT
        DO I1=45,45
            theta_r(1)=I1*t
            theta_r(2)=I1*t+t
            DO I=0,179,1
                DO J=0,179,1
                    theta_s(1)=I*t
                    theta_s(2)=I*t+t
                    phi_s(1)=t*J
                    phi_s(2)=t*J+t

            !        IF (INTERVALS(I+1,I1+1,J+1)==0) THEN
                        CR=LOAD_CELL_RECV_TRIG_DATA(SUM(theta_r)*R_HALF,SUM(phi_r)*R_HALF,&
                            &theta_s(1),theta_s(2),phi_s(1),phi_s(2))
                        CALL COMPUTE_ALL_INTEGRALS(N-10,CR,R_ONE,R_ZERO,COLLOC_COEFFS)

                        tmp1=C_ZERO
                        tmp1=SUM(Gp1*(COLLOC_COEFFS(2,1:)-COLLOC_COEFFS(3,1:)))
                        tmp1=tmp1+SUM(Gt1*COLLOC_COEFFS(1,1:))
                        tmp3=GpA/PI4*INTEGRATE_G_PP_LOG(SUM(phi_r)*R_HALF,&
                                &SUM(theta_r)*R_HALF,phi_s,theta_s,1024)
                        tmp1=tmp1+tmp3             
                      !  IF ( ABS(A2A(I+1,I1+1,J+1)/tmp1-C_ONE) > 1d-2 ) THEN
                       !     PRINT*, I,I1,J, tmp1, A2A(I+1,I1+1,J+1), ABS(A2A(I+1,I1+1,J+1)/tmp1-C_ONE)
!                            STOP
                      !  ELSE
                            M=MAX(M,ABS(A2A(I+1,I1+1,J+1)/tmp1-C_ONE))
                            PRINT*, I, I1, J, dist(I+1,I1+1,J+1), tmp1, A2A(I+1,I1+1,J+1),  ABS(A2A(I+1,I1+1,J+1)/tmp1-C_ONE)
                      !  ENDIF
             !       ENDIF        
                ENDDO
            ENDDO
        ENDDO
        CALL PRINT_CALC_NUMBER("MAX DIFF: ", M)
        CALL LOGGER("DONE")
        STOP
#endif 
    ENDASSOCIATE

    CALL LOGGER("MAALI")    
ENDPROGRAM

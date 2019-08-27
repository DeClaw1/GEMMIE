PROGRAM TEST
    USE SPHERICAL_BESSEL_MODULE
    USE PRECISION_CONTROL_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LOAD_INPUT_MODULE
    USE LAYERED_MEDIA_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE 
    USE DOUBLE_LATERAL_INTEGRATION_MODULE
    USE DEBUG_UTILITIES
    USE LATERAL_DATA_TYPES_MODULE   
    USE GLOBAL_LATERAL_INTEGRATION_2D_MODULE
    USE TABLE_INTEGRATION_MODULE
    USE INTEGRATE_SINGULARITY_MODULE
    IMPLICIT NONE
    INTEGER,PARAMETER::N=50000
    INTEGER,PARAMETER::NP=10000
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
    REAL(DP)::MC(N-10,0:5),x1,x2,x,dx
    REAL(DP),ALLOCATABLE::YY(:)
    COMPLEX(DP)::MM3(0:3),MM4(0:4),MM5(0:5),GpA,ST(3)
    COMPLEX(DP)::SS0(0:2),Q0,Q1,SS1(0:2),F0(0:NP,2),FF,F(1:N),Q2(3),Q4(3),DF0(0:Np)
    COMPLEX(DP)::Gp1(1:N-10),GG(1:N-10,4)
    COMPLEX(DP)::Gt1(1:N-10),G3(1:N-10),G4(1:N-10),tmp
    COMPLEX(DP),ALLOCATABLE::Gtt(:,:)
    COMPLEX(DP)::tmp1,tmp2,tmp3
    TYPE(BACKGROUND_TYPE)::BKG
    TYPE(RADIAL_ANOMALY_TYPE)::Anomaly
    TYPE(ANOMALY_SHAPE_TYPE)::Anomaly_Shape
    TYPE(CELL_RECV_TRIG_DATA)::CR
    INTEGER::NNN
    PROCEDURE(ASSYMP_MOMENTS),POINTER::COR_FUNC=>GP_ASSYMP_MOMENTS2
    PROCEDURE(ASSYMP_MOMENTS10),POINTER::COR_FUNC2=>GP_ASSYMP_EXPANSION_COS

    TYPE(TABLE_FUNC)::G_LAT_P_TABLE
    TYPE(TABLE_FUNC)::G_LAT_P_TABLE_T(3)
    TYPE(TABLE_FUNC2)::G_LAT_P_TABLE_T2
    TYPE(TABLE_FUNC)::G_LAT_T_TABLE
    TYPE(TABLE_FUNC)::G_LAT_Z_TABLE
    TYPE(TABLE_FUNC)::G_ZZ_TABLE
    CALL InitTimer
    CALL INITILIZE_LOGGER(.FALSE.)


    input_data => fson_parse(trim("test.json"))
    CALL Load_Background(input_data,sigma,r)

    CALL LOAD_FREQUENCIES_FROM_LIST(input_data,freqs)
    Anomaly_Shape=LOAD_ANOMALY_SHAPE(input_data)
    CALL LOGGER("Load") 
    BKG=CREATE_BACKGROUND(r,sigma,R_TWO*PI*freqs(1),N)
    CALL LOGGER("PREPARE BKG")
    Anomaly=CREATE_RADIAL_ANOMALY(Anomaly_Shape,bkg,5)
    CALL LOGGER("PREPARE ANOMALY")
    !   PRINT*,Anomaly%Layers(1)%Spherical_Layer%sigma
    !   PRINT*,Anomaly%Layers(4)%Spherical_Layer%sigma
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

        !       PRINT*,z,s
        K_bkg=C_ONE
        a_bkg=[C_ZERO,-C_ONE]
        b_bkg=C_ZERO
        !       READ*,NNN
        NNN=-1
        t=PI/180.0_DP!/R_TWO
        !G_LAT_P_TABLE=CREATE_TABLE(t,3)
        !       C1=PROCESS_LEG_POLS_TYPE2(t,N-10)
        !       C1=PROCESS_LEG_POLS_TYPE2(t*4.0_DP,N-10)-C1
        !       C0=PROCESS_LEG_POLS_TYPE1(R_ONE-t,R_ONE,N-10,2)
        !B_int=GET_DOUBLE_INTEGRATTION_COEFFS_SAME_DIRECTION(R_ZERO,t,R_ZERO,t,R_HALF,R_ZERO,t,N-10)
        !B_1d=GET_DOUBLE_INTEGRATTION_ALONG_PHI(R_ZERO,t,R_ZERO,t,[HALF_PI-t,HALF_PI],[HALF_PI-t,HALF_PI],N-10)
        !B_2d=GET_DOUBLE_QUADRUPLE_INTEGRATION_ANGLES([t,R_ZERO],[t,R_ZERO],[HALF_PI-t,HALF_PI],[HALF_PI-t,HALF_PI],N-10)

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

        CALL LOGGER("COLLOC coeffs")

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

        G_LAT_P_TABLE=CREATE_TABLE2(s/320.0_DP,3)
        G_LAT_P_TABLE_T2=CREATE_TABLE3(s/320.0_DP,3)

        G_LAT_T_TABLE=CREATE_TABLE2(s/20.0_DP,3)
        PRINT*,"%",G_LAT_P_TABLE%X(G_LAT_P_TABLE%N-1:)
        !G_LAT_P_TABLE=CREATE_TABLE(t,3)
        !G_LAT_T_TABLE=CREATE_TABLE(t,3)

        G_LAT_P_TABLE_T=G_LAT_P_TABLE
        !GpA=C_ZERO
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

        CALL FILL_TABLE(Gp1,GpA/PI4,COR_FUNC,G_LAT_P_TABLE)
        CALL FILL_TABLE_COS(Gp1,G_LAT_P_TABLE_T(1),GpA/PI4,COR_FUNC2)
        CALL FILL_TABLE_SINCOS(Gp1,G_LAT_P_TABLE_T2,GpA/PI4,COR_FUNC,COR_FUNC2)
        !       CALL FILL_TABLE(Gp1,G_LAT_P_TABLE)
        CALL FILL_TABLE_GENERAL(Gt1,G_LAT_T_TABLE)
#endif
        dx=(R_ONE)/NP
        PRINT*,"%", GEOM_STEP, G_LAT_P_TABLE%N
        PRINT*,"%AA",GpA

        DO J=0,NP
            !           PRINT*,"=============== "
            !           ST=C_ZERO
            x=G_LAT_P_TABLE%X(LBOUND(G_LAT_P_TABLE%X,1))+J*dx

            !PRINT*,x,CALCULATE_BY_TABLE(G_LAT_P_TABLE,x)
            !   PRINT*,x,-4.0_DP*x*CALCULATE_BY_TABLE(G_LAT_P_TABLE_T(1),x)-R_TWO*GpA/PI4/x,&
            !   & CALCULATE_BY_TABLE(G_LAT_P_TABLE_T(3),x)-R_TWO*GpA/PI4/x,&
            !       &CALCULATE_BY_TABLE_DERIVATIVE(G_LAT_P_TABLE_T(2),x)-R_TWO*GpA/PI4/x,&
            !           PRINT*,x,-4.0_DP*x*CALCULATE_BY_TABLE(G_LAT_P_TABLE_T(1),x)-R_TWO*GpA/PI4/x,&
            !               CALCULATE_BY_TABLE_DERIVATIVE(G_LAT_P_TABLE_T(2),x)-R_TWO*GpA/PI4/x,&   
            !               -4.0_DP*x*CALCULATE_BY_TABLE(G_LAT_P_TABLE_T(3),x)-R_TWO*GpA/PI4/x,&    
            !       &   CALCULATE_BY_TABLE_DERIVATIVE(G_LAT_P_TABLE,x)
            tmp1=CALCULATE_BY_TABLE(G_LAT_P_TABLE,x)!/x/(-4.0_DP)
            tmp2=GpA*(-LOG(x)*R_TWO-R_ONE)/PI4
            PRINT*,x,&
                    ABS(CALCULATE_BY_TABLE_COS(G_LAT_P_TABLE_T(1),x)/tmp1-C_ONE),&
                    ABS(CALCULATE_BY_TABLE2(G_LAT_P_TABLE_T2,x)/tmp1-C_ONE)
          !  PRINT*,x,CALCULATE_BY_TABLE_DERIVATIVE_COS(G_LAT_P_TABLE_T(1),x),&
           !     &CALCULATE_BY_TABLE_DERIVATIVE(G_LAT_P_TABLE,x)/x/(-4.0_DP)
        ENDDO
        STOP

        !       tmp1=INTEGRATE_BY_TABLE_G_TT(G_LAT_T_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,128)
        !       tmp2=INTEGRATE_BY_TABLE_G_PP(G_LAT_P_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,128)
        !       tmp=tmp1+tmp2
        DO I=2,20
            !tmp1=INTEGRATE_BY_TABLE_G_TT(G_LAT_T_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,I)
            !tmp2=INTEGRATE_BY_TABLE_G_PP(G_LAT_P_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,I)
            !PRINT*,I,tmp1+tmp2!ABS((tmp1+tmp2)/tmp-R_ONE)!,ABS((tmp1+tmp2)/tmp2)
        ENDDO

        CALL LOGGER("Test1")
        PRINT*,"%",N
        DO I1=45,45
            theta_r(1)=I1*t
            theta_r(2)=I1*t+t
            DO I=I1,I1+45,5
                DO J=0,20,20
                    theta_s(1)=I*t
                    theta_s(2)=I*t+t
                    phi_s(1)=t*J
                    phi_s(2)=t*J+t
#ifndef NOT_TABLE
                    tmp2=INTEGRATE_BY_TABLE_G_PP(G_LAT_P_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,20)
                    !               tmp=INTEGRATE_BY_TABLE_G_PP(G_LAT_P_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,128)
                    tmp2=tmp2+INTEGRATE_BY_TABLE_G_TT(G_LAT_T_TABLE,SUM(phi_r)*R_HALF,SUM(theta_r)*R_HALF,phi_s,theta_s,20)
#endif
                    !           IF (IsNan(real(tmp2))) THEN
                    !#define TERM_WISE
#ifdef TERM_WISE
                    CR=LOAD_CELL_RECV_TRIG_DATA(SUM(theta_r)*R_HALF,SUM(phi_r)*R_HALF,&
                        &theta_s(1),theta_s(2),phi_s(1),phi_s(2))
                    CALL COMPUTE_ALL_INTEGRALS(N-10,CR,R_ONE,R_ZERO,COLLOC_COEFFS)
                    tmp1=SUM(Gp1*(COLLOC_COEFFS(2,1:)-COLLOC_COEFFS(3,1:)))


                    tmp1=tmp1+SUM(Gt1*COLLOC_COEFFS(1,1:))
#else
                    tmp1=C_ONE
#endif
                    tmp3=GpA/PI4*(&
                        &INTEGRATE_LOG_DTHETA_ALONG_PHI1(SUM(phi_r)*R_HALF&
                        &,SUM(theta_r)*R_HALF,phi_s,theta_s)&
                        &-INTEGRATE_LOG_DTHETA_ALONG_PHI_THETA1(SUM(phi_r)*R_HALF&
                        &,SUM(theta_r)*R_HALF,phi_s,theta_s)&
                        &)
                    !tmp1=tmp1+tmp2
                    !               ENDIF
#ifndef NOT_TABLE
                    !tmp2=tmp2+tmp3         
#endif  

#ifdef TERM_WISE
                    tmp1=tmp1+tmp3              
#endif

                    PRINT*,I,J,tmp2,tmp1,ABS(tmp2/tmp1-R_ONE)
                    !       PRINT*,ABS(tmp2/tmp-R_ONE)
                    !           ENDIF
                    !   PRINT*,I1*t+t*R_HALF,I*t+t*R_HALF,J*t+t*R_HALF,tmp1+tmp2
                ENDDO
            ENDDO
        ENDDO
        CALL LOGGER("DONE")
        PRINT*,"% K:",K_series
        STOP 
        !       CALL FILL_TABLE(YY,Gp1,Gtt)

        !   MM5=MM5+GP_ASSYMP_MOMENTS2(x1,x2)*GpA/PI4

        !       MM5=MOMENTS_TO_LEG_COEFFS(MM5,x1,x2)
        !       DO I=1,GP_TABLE%N-1
        !           x1=GP_TABLE%X(I)
        !           x2=GP_TABLE%X(I+1)
        !           DO J=0,NP
        !               x=x1+(J*(x2-x1))/Np
        !               PRINT*,x,CALCULATE_BY_TABLE(GP_TABLE,x,1),&
        !                   &CALCULATE_BY_TABLE(GP_TABLE,x,2),&
        !                   &CALCULATE_BY_TABLE(GP_TABLE,x,3),&
        !                   &CALCULATE_BY_TABLE_DERIVATIVE(GP_TABLE,x,1),&
        !                   &CALCULATE_BY_TABLE_DERIVATIVE(GP_TABLE,x,2),&
        !                   &CALCULATE_BY_TABLE_DERIVATIVE(GP_TABLE,x,3)
        !!!
        !           ENDDO
        !       ENDDO
        !   PRINT*,SUM(F),FF,ABS((SUM(F)/FF/t/t/t))

        !PRINT*,"======================"
        !PRINT*,Q4(1,1),Q4(1,2)
        !!PRINT*,Q4(2,1),Q4(2,2)
        !PRINT*,"======================"
        !   PRINT*,Q2
        !   PRINT*,ABS(Q2/SUM(Q2))
        !   PRINT*,SUM(Q2),AA!,FF*t*t
        !   PRINT*,SUM(Q4),AA1!,FF*t*t
        !   PRINT*,FF*t**2/AA
        !   PRINT*,AA/(SUM(Q2)+AA)
        !   PRINT*,SUM(Q2)/SUM(Q4),AA/AA1
        !   PRINT*,F0(1,2)-F0(1,1),&
        !       &ABS(ABS(F0(1,2)-F0(1,1))*MULT_FOR_CHECKER(phi_s,phi_r,theta_s,theta_r)/(Q2(1)+Q2(2)))
        !   PRINT*,tt1
        !   PRINT*,F0(:,1)
        !   PRINT*,F0(:,2)
        !   PRINT*,s
        !       PRINT*,FF
        !       PRINT*,"SS1",SS1
        !       PRINT*,"SS1",SS1(0),Q1,Q2
    ENDASSOCIATE
    CALL LOGGER("MAALI")    
ENDPROGRAM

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
	IMPLICIT NONE
	INTEGER,PARAMETER::N=100000
	INTEGER,PARAMETER::NP=1000
	REAL(DP),ALLOCATABLE::r(:),sigma(:),freqs(:)
	TYPE(FSON_VALUE), POINTER :: input_data
	INTEGER::I
	COMPLEX(DP)::C(4,5),D(4),Rl1,Rl2,a0(2),a(2),b(2),a1(2),a2(2),a3(2),b1(2),b2(2)
	COMPLEX(DP)::a_bkg(2),b_bkg(2),K_bkg(2),AA
	REAL(DP)::C0(1:N-10,0:2),t,tt(0:NP),tt1(0:NP),XX(0:Np,2)
	REAL(DP)::C1(0:N-9,0:2),P0(0:NP,2),P1(0:NP,2),P2(0:NP,2)
	REAL(DP)::B_2d(1:N-10),B_3d(1:N-10),B_4d(1:N-10),C_2d(1:N-10)
	REAL(DP)::phi_s(2),phi_r(2),theta_s(2),theta_r(2)
	COMPLEX(DP)::SS0(0:2),Q0,Q1,SS1(0:2),F0(0:NP,2),FF,F(1:N),Q2(3),Q4(2,2),DF0(0:Np)
	COMPLEX(DP)::Gp1(1:N-10),GG(1:N-10,4)
	COMPLEX(DP)::Gt1(1:N-10),G3(1:N-10),G4(1:N-10)
	TYPE(BACKGROUND_TYPE)::BKG
	TYPE(RADIAL_ANOMALY_TYPE)::Anomaly
	TYPE(ANOMALY_SHAPE_TYPE)::Anomaly_Shape
	INTEGER::NNN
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
	PRINT*,Anomaly%Layers(1)%Spherical_Layer%sigma
	PRINT*,Anomaly%Layers(4)%Spherical_Layer%sigma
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

		PRINT*,z,s
		K_bkg=C_ONE
		a_bkg=[C_ZERO,-C_ONE]
		b_bkg=C_ZERO
!		READ*,NNN
		NNN=-1
		t=PI/180.0_DP!*5!NNN
!		C1=PROCESS_LEG_POLS_TYPE2(t,N-10)
!		C1=PROCESS_LEG_POLS_TYPE2(t*4.0_DP,N-10)-C1
!		C0=PROCESS_LEG_POLS_TYPE1(R_ONE-t,R_ONE,N-10,2)
		!B_int=GET_DOUBLE_INTEGRATTION_COEFFS_SAME_DIRECTION(R_ZERO,t,R_ZERO,t,R_HALF,R_ZERO,t,N-10)
		!B_1d=GET_DOUBLE_INTEGRATTION_ALONG_PHI(R_ZERO,t,R_ZERO,t,[HALF_PI-t,HALF_PI],[HALF_PI-t,HALF_PI],N-10)
		!B_2d=GET_DOUBLE_QUADRUPLE_INTEGRATION_ANGLES([t,R_ZERO],[t,R_ZERO],[HALF_PI-t,HALF_PI],[HALF_PI-t,HALF_PI],N-10)

		phi_s=[R_ZERO,t]
		phi_r=[R_ZERO,t]
		
!		theta_s=[HALF_PI-t,HALF_PI]
!		theta_r=[HALF_PI-t,HALF_PI]

		theta_s=[R_ZERO,t]
		theta_r=[R_ZERO,t]

		B_2d=GET_DOUBLE_INTEGRATION_ALONG_PHI(phi_s,phi_r,theta_s,theta_r,N-10)
		C_2d=GET_DOUBLE_INTEGRATION_ALONG_THETA(phi_s,phi_r,theta_s,theta_r,N-10)
		B_3d=GET_TRIPLE_INTEGRATION_ANGLES(phi_s,phi_r,theta_s,theta_r,N-10)
		B_4d=GET_QUADRUPLE_INTEGRATION_ANGLES(phi_s,phi_r,theta_s,theta_r,N-10)
		CALL LOGGER("Lat coeffs")
		SS1=0
		SS0=0
		F0=C_ZERO
		FF=0
		P0=R_ONE
		F=R_ZERO
		
		!tt1(0)=GET_HALF_ANGLE(SUM(phi_s)*R_HALF,SUM(phi_r)*R_HALF,theta_s(1),theta_r(1))
		!tt1(1)=GET_HALF_ANGLE(SUM(phi_s)*R_HALF,SUM(phi_r)*R_HALF,theta_s(1),theta_r(2))
		!tt1(2)=GET_HALF_ANGLE(SUM(phi_s)*R_HALF,SUM(phi_r)*R_HALF,theta_s(2),theta_r(1))
		!tt1(3)=GET_HALF_ANGLE(SUM(phi_s)*R_HALF,SUM(phi_r)*R_HALF,theta_s(2),theta_r(2))
		DO I=0,Np
			tt1(I)=I*(t/Np)*1.5_DP
		ENDDO



		XX(:,1)=R_ONE-R_TWO*tt1(:)**2!-R_HALF*t**2
		XX(:,2)=R_ONE-R_TWO*SIN(tt1(:))**2!-R_HALF*t**2
		P1=XX
!		GG=INTEGRATE_MATCH_SINGULAR_PART_ALL(Anomaly%Layers(Anomaly%Nr),N-10)
		GG=INTEGRATE_MATCH_SMOOTH_PART2(bkg,Anomaly%Layers(Anomaly%Nr),N-10)
		DO I=1,N-10,1
		!	a1=CALCULATE_A_FOR_BKG(bkg%Layers,bkg%Nl-1,I)
		!	b1=CALCULATE_B_FOR_BKG(bkg%Layers,bkg%Nl-1,I)
		!	D=INTEGRATE_MATCH_SMOOTH_PART(Anomaly%Layers(Anomaly%Nr),I,a1,b1)
		!	GG(I,:)=INTEGRATE_MATCH_SINGULAR_PART(Anomaly%Layers(Anomaly%Nr),I)
		!	D=D+INTEGRATE_MATCH_SINGULAR_PART(Anomaly%Layers(Anomaly%Nr),I)
		!	Gp1(I)=D(1)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
		!	Gt1(I)=D(2)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
		!	G3(I)=D(3)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)
		!	G4(I)=D(4)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)

			Gp1(I)=GG(I,1)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
			Gt1(I)=GG(I,2)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4!*C0(I,:)
			G3(I)=GG(I,3)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)
			G4(I)=GG(I,4)*(C_TWO*I+C_ONE)/PI4!*C0(I,:)
		ENDDO
		
		CALL LOGGER("Gp")
		PRINT*,SUM(G4),SUM(G3),SUM(Gt1)
		PRINT*,SUM(GG(:,4)),SUM(GG(:,3)),SUM(GG(:,2))
		PRINT*,"????",	B_4d(1),B_4d(1000),B_4d(N-10)
		Q2=C_ZERO
		Q4=C_ZERO
		FF=C_ZERO
		AA=C_ZERO
		DO I=1,N-10,1
			Q2(1)=Q2(1)+B_2d(I)*Gp1(I)
!			Q4=Q4+B_1d(I,:,:)*Gp1(I)
			Q2(2)=Q2(2)+B_3d(I)*Gp1(I)
			Q2(3)=Q2(3)+B_4d(I)*Gp1(I)
			AA=AA+C_2d(I)*Gt1(I)
			!SS1=SS1+D(1)*C1(I,:)
			F0=F0+Gt1(I)*P1
			FF=FF+Gt1(I)
			P2=GET_NEXT_LEG_POL(I+1,XX,P1,P0)
			P0=P1
			P1=P2
		ENDDO

		CALL LOGGER("FFF")
		SS1=MOMENTS_TO_COEFFS(SS1,t,4.0_DP*t)
		!PRINT*,SS

!		Q1=SS1(0)+SS1(1)*s*R_HALF**2+SS1(2)*s**2*R_HALF**4
!		Q2=SS1(0)+SS1(1)*s*R_HALF+SS1(2)*s**2*R_HALF**2
!		Q2=-G_LAT_P_ASSYMPTOTIC(r0,s,sigma1)/PI4*(R_TWO*LOG(t)+R_ONE)

!		PRINT*,Q1,Q2
!		PRINT*,Q2/Q1!,LOG(t)
		!PRINT*,SS
!		PRINT*,G_LAT_P_ASSYMPTOTIC(r0,s,sigma1)/PI4
!	t=PI/180.0_DP
!		PRINT*,NNN,"Q2=complex",Q1
!		PRINT*,SS(0)
		!PRINT*,SS1(0)+(SS0(0)+SS0(1)*3.0_DP+SS0(2)*5.0_DP),F0
	!	PRINT*,SS1(0)+(SS0(0)+SS0(1)+SS0(2)),F0
	!	PRINT*,ABS((SS1(0)+(SS0(0)+SS0(1)+SS0(2)))/F0-R_ONE)
!	DO I=1,N-10
!			PRINT*,tt(I),F0(I)
!		PRINT*,I,F(I)
!	ENDDO
	DO I=0,NP
!		PRINT*,tt1(I),F0(I,1)!,F0(I,2),SS1(0)+SS1(1)*tt1(I)+SS1(2)*tt1(I)**2
	ENDDO
!	PRINT*,SUM(F),FF,ABS((SUM(F)/FF/t/t/t))

	!PRINT*,"======================"
	!PRINT*,Q4(1,1),Q4(1,2)
	!PRINT*,Q4(2,1),Q4(2,2)
	!PRINT*,"======================"
!	PRINT*,Q2
!	PRINT*,ABS(Q2/SUM(Q2))
	PRINT*,SUM(Q2),AA!,FF*t*t
!	PRINT*,FF*t**2/AA
!	PRINT*,AA/(SUM(Q2)+AA)
!	PRINT*,F0(1,2)-F0(1,1),&
!		&ABS(ABS(F0(1,2)-F0(1,1))*MULT_FOR_CHECKER(phi_s,phi_r,theta_s,theta_r)/(Q2(1)+Q2(2)))
!	PRINT*,tt1
!	PRINT*,F0(:,1)
!	PRINT*,F0(:,2)
!	PRINT*,s
!		PRINT*,FF
!		PRINT*,"SS1",SS1
!		PRINT*,"SS1",SS1(0),Q1,Q2
	ENDASSOCIATE
	CALL LOGGER("MAALI")	
ENDPROGRAM

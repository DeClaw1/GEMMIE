!!File=Testing_Utilities.F90
!Author=
!Created=Thu 11 Oct 2018 04:26:02 PM CEST
!Last Modified=Thu 11 Oct 2018 04:26:02 PM CEST
MODULE  Testing_Utilities
	USE DATA_TYPES_MODULE
	USE LEGENDRE_POLYNOMIALS_MODULE
!	USE GLOBAL_LATERAL_INTEGRATION_1D_MODULE
	USE GLOBAL_LATERAL_INTEGRATION_2D_MODULE
	USE GLOBAL_LATERAL_INTEGRATION_COEFFICIENTS_MODULE
	USE GLOBAL_TABULAR_INTEGRATION_MODULE
	IMPLICIT NONE
	REAL(DP),PARAMETER::PI=3.1415926535897932384626433832795029_DP
	CONTAINS
	SUBROUTINE TEST_DPOL()
		REAL(DP)::z(2,2)
		REAL(DP)::w(2,2)
		REAL(DP)::s12,s34,l12,l34
		REAL(DP)::F(2,2)
		REAL(DP),DIMENSION(2,2)::P0,P1,P2
		REAL(DP),DIMENSION(2,2)::DP0,DP1,DP2
		INTEGER::K
		w(1,1)=R_TWO-1e-5_DP
		w(1,2)=R_TWO-2e-5_DP
		w(2,1)=R_TWO-3e-5_DP
		w(2,2)=R_TWO-4e-5_DP
		z=R_ONE-w
		s12=R_ONE-(w(1,1)+w(1,2))/R_TWO
		s34=R_ONE-(w(2,1)+w(2,2))/R_TWO
		l12=-(w(1,2)-w(1,1))/R_TWO
		l34=-(w(2,2)-w(2,1))/R_TWO
		F(1,1)=(s34+s12)/R_TWO
		F(1,2)=(l34+l12)/R_TWO
		F(2,1)=(s34-s12)/R_TWO
		F(2,2)=(l34-l12)/R_TWO
		P0=R_ONE
		P1=z
		DP0=0.0_DP
		DP0(1,1)=R_FOUR
		DP1=F*R_FOUR
		DO K=2,10000
			P2=GET_NEXT_POL(K,z,P1,P0)
			DP2=GET_NEXT_DDELTA_POL(K,F,DP1,DP0)
			CALL UPDATE_REC(P2,P1,P0)
			CALL UPDATE_REC(DP2,DP1,DP0)
			PRINT*,K,DP2(2,2)/((P2(2,2)-P2(2,1))-(P2(1,2)-P2(1,1)))-R_ONE,DP2(2,2),((P2(2,2)-P2(2,1))-(P2(1,2)-P2(1,1)))
		ENDDO
!		PRINT*,DP2(1,1)/((P2(2,2)+P2(2,1))+(P2(1,2)+P2(1,1)))
!		PRINT*,DP2(1,2)/((P2(2,2)-P2(2,1))+(P2(1,2)-P2(1,1)))
!		PRINT*,DP2(2,1)/((P2(2,2)+P2(2,1))-(P2(1,2)+P2(1,1)))
	ENDSUBROUTINE
	SUBROUTINE CHECK_G8()
		INTEGER,PARAMETER::NMAX=10000
		REAL(DP)::RES(12,0:NMAX)
		REAL(DP)::a,b,p,q,theta,theta1,phi,u,v,S1,S2,S3,S4
		TYPE(CELL_TRIG_DATA)::cell
		TYPE(RECV_TRIG_DATA)::recv
		TYPE(CELL_RECV_TRIG_DATA)::CR
		INTEGER(LINT)::K,K2
		REAL(DP)::ALPHA_TAB,GAMMA_TAB
		!p=-0.008726646259971648_DP
		!q=0.008726646259971648_DP
		!theta=0.7853981633974483_DP
		!u=0.7766715171374766_DP 
		!v=0.7941248096574199_DP 
		p=PI-10*PI/360.0_DP
		q=PI-9*PI/360.0_DP
		theta=PI/R_TWO
		u=theta-PI/360.0_DP 
		v=theta+PI/360.0_DP 
		phi=R_ZERO!
		CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,v,p,q)
		ALPHA_TAB=R_ONE
		GAMMA_TAB=R_ZERO	
!		CALL COMPUTE_ALL_INTEGRALS(NMAX,CR,ALPHA_TAB,GAMMA_TAB,RES)
		DO K=0,45
			theta=PI/R_TWO+K*PI/180.0_DP
			CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,v,p,q)
!			CALL COMPUTE_ALL_INTEGRALS(NMAX,CR,ALPHA_TAB,GAMMA_TAB,RES)
!			S1=SUM(RES(8,1:))
!			S2=SUM(RES(8,1:NMAX/4))
!			S3=SUM(RES(8,1:NMAX/2))
!			S4=SUM(RES(8,1:3*NMAX/4))
			PRINT*,RES(8,1:)
		ENDDO
	ENDSUBROUTINE
	SUBROUTINE CHECK_TABLE()
		INTEGER,PARAMETER::NMAX=100000
		INTEGER,PARAMETER::LMAX=5
		INTEGER,PARAMETER::SMAX=1
		REAL(DP)::RES1(12,0:LMAX)
		REAL(DP)::RES(12,0:LMAX)
		REAL(DP)::a,b,p,q,theta,theta1,phi,u,v,S1(12)
		TYPE(CELL_TRIG_DATA)::cell
		TYPE(RECV_TRIG_DATA)::recv
		TYPE(CELL_RECV_TRIG_DATA)::CR
		INTEGER(LINT)::K,K2,I1,I2
		REAL(DP)::ALPHA_TAB,GAMMA_TAB
		REAL(DP)::ALPHA2,TGAMMA
		REAL(DP)::z(4),z1,z2,u1,u2
		REAL(DP)::dr,S(0:LMAX),w
		REAL(DP)::REST(1:NMAX,0:LMAX)
		REAL(DP)::CM(0:LMAX,0:LMAX)
		REAL(DP)::CM1(0:LMAX,0:LMAX)
		REAL(DP)::MC(0:LMAX)
		REAL(DP)::MINT(0:LMAX)
		INTEGER::INFO
		!p=-0.008726646259971648_DP
		!q=0.008726646259971648_DP
		!theta=0.7853981633974483_DP
		!u=0.7766715171374766_DP 
		!v=0.7941248096574199_DP 
		p=-PI/360.0_DP
		q=PI/360.0_DP
		!theta=PI/4.0_DP
		theta=PI/R_TWO
		u=theta-PI/360.0_DP !+ 10.0_DP*PI/180.0_DP
		v=theta+PI/360.0_DP 
		phi= 5.0_DP*PI/180.0_DP!PI/180.0_DP !R_ZERO+PI/R_FOUR+R_ONE/4.2_DP
		z(1)=CALC_Z(theta,theta,phi,p)
		z(2)=CALC_Z(theta,u,phi,q)
		z(3)=CALC_Z(theta,v,phi,p)
		z(4)=CALC_Z(theta,v,phi,q)
		CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,v,p,q)

		z1=MINVAL(z)!0.99_DP
		z2=R_ONE!MAXVAL(z)!R_ONE!R_ONE/R_FOUR*R_THREE
		z2=MAXVAL(z)
		PRINT*,z1,z2
		ALPHA_TAB=R_TWO/(z2-z1)
		GAMMA_TAB=-(z2+z1)/(z2-z1)
		u1=-R_ONE+GAMMA_TAB
		u2=R_ONE+GAMMA_TAB
		TGAMMA=-(z2+z1)/R_TWO
		ALPHA2=((z2-z1)/R_TWO)**R_TWO
!		PRINT*,z1,z2,ALPHA_TAB,GAMMA_TAB
		RES=R_ZERO
		!u=theta-PI/360.0_DP 
		!CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,v,p,q)
		CALL COMPUTE_ALL_INTEGRALS(LMAX,CR,ALPHA_TAB,GAMMA_TAB,TGAMMA,ALPHA2,RES)
		ALPHA_TAB=-1
		GAMMA_TAB=1
		u1=-R_ONE+GAMMA_TAB
		u2=R_ONE+GAMMA_TAB
		TGAMMA=-1
		ALPHA2=1
		CALL COMPUTE_ALL_INTEGRALS(LMAX,CR,-ALPHA_TAB,-GAMMA_TAB,TGAMMA,ALPHA2,RES1)
		DO K=0, LMAX
!			RES1(:,K)=RES1(:,K)*(R_ONE/TGAMMA)**(K)
!			RES(:,K)=RES(:,K)*(ALPHA_TAB)**(K)
			PRINT '(I4  ES20.10E3  ES20.10E3)',K,RES1(3,K),RES1(1,K)
		ENDDO
		RETURN
!		ALPHA_TAB=R_ONE
!		GAMMA_TAB=-R_ONE
!		TGAMMA=-R_ONE
!		ALPHA2=R_ONE
!		PRINT*,z1,z2,ALPHA_TAB,GAMMA_TAB
!		CALL COMPUTE_ALL_INTEGRALS(LMAX,CR,ALPHA_TAB,GAMMA_TAB,TGAMMA,ALPHA2,RES)
		DO K=0, LMAX
!			PRINT '(I4  ES20.10E3  ES20.10E3)',K,RES(3,K),RES(10,K)
		ENDDO
		w=6200.0_DP/6400.0_DP
		S=R_ZERO
		CALL CALC_LOCAL_EXPANTION_COEFFS(NMAX,LMAX,z1,z2,REST)
		DO K=1,NMAX
			S=S+REST(K,:)*q/K/K
	!		q=q*w
		ENDDO
		PRINT '(ES20.10E3)',phi
		PRINT '(6ES20.10E3)',S
		MC=MONOM_COEFFS(TGAMMA,(z2-z1)/R_TWO,S)
		PRINT '(6ES20.10E3)', MC
		MINT=INT_COS_GAMMA_5(phi,theta,u,v,p,q)
		PRINT '(6ES20.10E3)', MINT
		PRINT '(2ES20.10E3)', SUM(MINT*MC), SUM(S*RES(12,:))
		MINT=INT_COS_GAMMA_5_0_1(phi,theta,u,v,p,q)
		PRINT '(6ES20.10E3)', MINT
		PRINT '(2ES20.10E3)', SUM(MINT*MC), SUM(S*RES(7,:))
		MINT=INT_COS_GAMMA_5_1_0(phi,theta,u,v,p,q)
		PRINT '(6ES20.10E3)', MINT
		PRINT '(2ES20.10E3)', SUM(MINT*MC), SUM(S*RES(8,:))
		MINT=INT_COS_G3(phi,theta,u,v,p,q)
		PRINT '(6ES20.10E3)', MINT
		PRINT '(2ES20.10E3)', SUM(MINT*MC), SUM(S*RES(3,:))
		RETURN
		!PRINT '(6ES20.10E3)',MONOM_COEFFS(TGAMMA,(z2-z1)/R_TWO,S)
!		w=R_ZERO
		q=R_ONE
		DO K=0,LMAX
			S1=S1+S(K)*RES(:,K)
			PRINT '(3ES20.10E3)',S1(1),S(K),RES(1,K)
		ENDDO

	ENDSUBROUTINE

	FUNCTION CALC_Z(theta,theta1,phi,phi1) RESULT(RES)
		REAL(DP)::theta,theta1,phi,phi1
		REAL(DP)::RES
		RES=COS(theta)*COS(theta1)+SIN(theta)*SIN(theta1)*COS(phi-phi1)
	ENDFUNCTION


	SUBROUTINE CHECK_AB()
		INTEGER,PARAMETER::NMAX=150
		REAL(DP)::RES(12,0:NMAX)
		REAL(DP)::a,b,p,q,theta,theta1,phi,u,v,S1,S2
		TYPE(CELL_TRIG_DATA)::cell
		TYPE(RECV_TRIG_DATA)::recv
		TYPE(CELL_RECV_TRIG_DATA)::CR
		INTEGER(LINT)::K,K2
		REAL(DP)::ALPHA_TAB,GAMMA_TAB
		!p=-0.008726646259971648_DP
		!q=0.008726646259971648_DP
		!theta=0.7853981633974483_DP
		!u=0.7766715171374766_DP 
		!v=0.7941248096574199_DP 
		p=-PI/360.0_DP
		q=PI/360.0_DP
		theta=PI/R_FOUR
		u=theta-PI/360.0_DP 
		v=theta+PI/360.0_DP 
		phi=R_ZERO!
		CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,v,p,q)
		ALPHA_TAB=R_ONE
		GAMMA_TAB=R_ZERO	
!		CALL COMPUTE_ALL_INTEGRALS(NMAX,CR,ALPHA_TAB,GAMMA_TAB,RES)
		S1=R_ZERO
		S2=R_ZERO
		PRINT*, "TEST DA",RES(7,1)
		PRINT*,RES(7,2)/(1.230184890002251398639892736513651e-8_DP)-R_ONE
		PRINT*,RES(7,2)/(1.2301848896175028528679821801326126e-8_DP)-R_ONE
		PRINT*,RES(7,3)/(2.4602245716487465947109868919362979e-8_DP)-R_ONE
		PRINT*,RES(7,4)/(4.1000516185034827087860716946701079e-8_DP)-R_ONE
		PRINT*,RES(7,5)/(6.1494724610590396660698646901525749e-8_DP)-R_ONE
		PRINT*,RES(7,10)/(2.2530325581339820992666757760929128e-7_DP)-R_ONE
		PRINT*,RES(7,20)/(8.5762763410934973698609343231267919e-7_DP)-R_ONE
		PRINT*, "TEST DB",RES(3,1)
		PRINT*,RES(3,2)/(	-2.0503331321623886370954480746713323e-8_DP)-R_ONE
		PRINT*,RES(3,3)/(	-4.1005241768425040968278893265540373e-8_DP)-R_ONE
		PRINT*,RES(3,4)/(	-6.8338912207909871749930297591111398e-8_DP)-R_ONE
		PRINT*,RES(3,5)/(	-1.0250244840070164401483800703869352e-7_DP)-R_ONE
		PRINT*,RES(3,10)/(	-3.7566869312080821970520583686949758e-7_DP)-R_ONE
		PRINT*,RES(3,20)/(-1.4318047390283662977489481095290393e-6_DP)-R_ONE
		PRINT*,RES(3,50)/(-8.5865802721214685899070054758511204e-6_DP)-R_ONE
		PRINT*, "TEST GAMMA1"
		PRINT*,RES(1,1)/(2.153915754466231e-4_DP)-R_ONE
		PRINT*,RES(1,2)/(6.461542226181912e-4_DP)-R_ONE
		PRINT*,RES(1,10)/(1.18363904551979e-2_DP)-R_ONE
		PRINT*,RES(1,20)/(4.508243120382714e-2_DP)-R_ONE
	ENDSUBROUTINE
      SUBROUTINE CHECK_TAB()
		INTEGER,PARAMETER::NS=10
		REAL(DP),PARAMETER::TEST_TAB(0:10)=[-1.9525277635422518179365066609554091e-6_DP,& 
						&1.7902655106663399292278799138089518e-6_DP,& 
						&1.8617054857762184444928315121825513e-6_DP,& 
						&1.3571157746717887009018754362194015e-7_DP,& 
						&1.0046426351813022504930704437153821e-5_DP,& 
						&- 1.0073754638069574011315565273405603e-6_DP,& 
						&1.0747373907830642128730450068907487e-5_DP,& 
						&5.0540594845008620319038068757766524e-6_DP,& 
						&- 1.1282755090917040359825215811717669e-5_DP,& 
						&- 4.9715082520554430031527182176631641e-6_DP,& 
						&3.3801951786488148806765485776537616e-6_DP] 
		INTEGER,PARAMETER::NMAX=1000
		REAL(DP),PARAMETER::z1=0.998_DP
		REAL(DP),PARAMETER::z2=0.999_DP
		REAL(DP)::REST(1:NMAX,0:NS)
		INTEGER::K
		PRINT*, "TEST TAB"
		CALL CALC_LOCAL_EXPANTION_COEFFS(NMAX,NS,z1,z2,REST)
!		PRINT*,REST(:,NS)
!			PRINT*,REST(10,0)*(z2-z1)
!			PRINT*,REST(4,3)*(z2-z1)
!			PRINT*,REST(10,5)*(z2-z1)
!			PRINT*,REST(500,10)*(z2-z1)
		PRINT*, "============== "
		DO K=0,NS
			PRINT*,K,(((z2-z1)/R_TWO)**K)*(REST(1000,K)/TEST_TAB(K)*(z2-z1)/(R_TWO*K+R_ONE))-R_ONE
		ENDDO
      ENDSUBROUTINE
      SUBROUTINE CHECK_TAB2(zz)
		REAL(DP),OPTIONAL,INTENT(IN)::zz
		INTEGER,PARAMETER::NS=10
		INTEGER,PARAMETER::NMAX=100000
		REAL(DP),PARAMETER::z1=-R_ONE
		REAL(DP),PARAMETER::z2p=R_ONE/R_TWO
		REAL(DP)::REST(1:NMAX,0:NS)
		INTEGER::K
		REAL(DP)::q,S(0:NS),w,z2
		z2=z2p
		IF (PRESENT(zz)) z2=zz
		PRINT*, "TEST TAB"
		w=6390.0_DP/6400.0_DP
		CALL CALC_LOCAL_EXPANTION_COEFFS(NMAX,NS,z1,z2,REST)
		S=R_ZERO
		q=R_ONE
		DO K=1,NMAX
			S=S+REST(K,:)*q
			q=q*w
		ENDDO
		DO K=0,NS
			PRINT*,K,S(K)
		ENDDO
      ENDSUBROUTINE

      SUBROUTINE CHECK_TAB3()
		INTEGER,PARAMETER::NS=10
		INTEGER,PARAMETER::NMAX=100000
		REAL(DP),PARAMETER::z2=R_ONE!9.998476951563912e-1_DP
	       
!		9.999999536041141e-1_DP  !9.996953980451946e-1_DP

		REAL(DP),PARAMETER::z1=COS(4*PI/180.0_DP)!9.99768463891309e-1_DP
		!9.987666999627915e-1_DP
!		=9.972596956819154e-1_DP
		REAL(DP)::REST(1:NMAX,0:NS)
		INTEGER::K
		REAL(DP)::q,S(0:NS),w
		PRINT*, "TEST TAB"
		w=6390.0_DP/6400.0_DP
		CALL CALC_LOCAL_EXPANTION_COEFFS(NMAX,NS,z1,z2,REST)
		S=R_ZERO
		q=w
		DO K=1,NMAX
			S=S+REST(K,:)/K/K/K*(R_ONE-q)
			q=q*w
		ENDDO
		DO K=0,NS
			PRINT*,K,S(K)
		ENDDO
		PRINT*, S(10)+S(9)+S(8)+S(7)+S(6)+S(5)+S(4)+S(3)+S(2)+S(1)+S(0)
		PRINT*,	(-5.5d+1*S(10))-4.5d+1*S(9)-3.6d+1*S(8)-2.7999999999999997d+1*S(7&
		&)-2.1000000000000002d+1*S(6)-1.5d+1*S(5)-1.d+1*S(4)-6.d+0*S(3)-3.&
		&d+0*S(2)-1.d+0*S(1)
		PRINT*, 7.425d+2*S(10)+4.95d+2*S(9)+3.15d+2*S(8)+1.89d+2*S(7)+1.050000000&
			&0000001d+2*S(6)+5.25d+1*S(5)+2.25d+1*S(4)+7.5d+0*S(3)+1.499999999&
			&9999997d+0*S(2)
		PRINT*, (-4.29d+3*S(10))-2.31d+3*S(9)-1.155d+3*S(8)-5.25d+2*S(7)-2.100000&
			&0000000002d+2*S(6)-7.d+1*S(5)-1.75d+1*S(4)-2.5d+0*S(3)
		S(NS/2:)=0
		PRINT*,"============================== "
		PRINT*, S(10)+S(9)+S(8)+S(7)+S(6)+S(5)+S(4)+S(3)+S(2)+S(1)+S(0)
		PRINT*,	(-5.5d+1*S(10))-4.5d+1*S(9)-3.6d+1*S(8)-2.7999999999999997d+1*S(7&
		&)-2.1000000000000002d+1*S(6)-1.5d+1*S(5)-1.d+1*S(4)-6.d+0*S(3)-3.&
		&d+0*S(2)-1.d+0*S(1)
		PRINT*, 7.425d+2*S(10)+4.95d+2*S(9)+3.15d+2*S(8)+1.89d+2*S(7)+1.050000000&
			&0000001d+2*S(6)+5.25d+1*S(5)+2.25d+1*S(4)+7.5d+0*S(3)+1.499999999&
			&9999997d+0*S(2)
		PRINT*, (-4.29d+3*S(10))-2.31d+3*S(9)-1.155d+3*S(8)-5.25d+2*S(7)-2.100000&
			&0000000002d+2*S(6)-7.d+1*S(5)-1.75d+1*S(4)-2.5d+0*S(3)
      ENDSUBROUTINE
      SUBROUTINE CHECK_INIT_DELTA()
		REAL(DP)::a,b,p,q,theta,theta1,phi,u,v
		TYPE(CELL_TRIG_DATA)::cell
		TYPE(RECV_TRIG_DATA)::recv
		INTEGER(LINT)::K,K2
		TYPE(CELL_RECV_TRIG_DATA)::CR
		REAL(DP)::alpha,gamma,w(2)
		REAL(DP)::DV0(JS:JD0),DV1(JS:JD0)
		REAL(DP)::SV0(JS:JD0),SV1(JS:JD0)
		REAL(DP)::V0(JS:JD0,2),V1(JS:JD0,2)
		p=-0.008726646259971648_DP
		q=0.008726646259971648_DP
		theta=0.7853981633974483_DP
		u=0.7766715171374766_DP 
		v=0.7941248096574199_DP*R_TWO 
		phi=0.1_DP
		cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
		recv=LOAD_RECV_TRIG_DATA(phi,theta)
		alpha=1.0_DP
		gamma=0.0_DP
		CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,v,p,q)
		w(1)=cell%CosPhi_1*recv%CosPhi+cell%SinPhi_1*recv%SinPhi
		w(2)=cell%CosPhi_2*recv%CosPhi+cell%SinPhi_2*recv%SinPhi
!		CALL GET_INITAL_FOR_INTEGRALS_ALONG_THETA(cell,recv,w,V0,V1)
		!CALL GET_INITAL_FOR_DJ(cr,alpha,gamma,DV0,DV1,SV0,SV1)
		PRINT*,SV0/(V0(:,2)+V0(:,1))
		PRINT*,SV1/(V1(:,2)+V1(:,1))
		PRINT*,DV0/(V0(:,2)-V0(:,1))*SIN(theta)
		PRINT*,DV1/(V1(:,2)-V1(:,1))*SIN(theta)
      ENDSUBROUTINE
	SUBROUTINE CHECK_SHIFT_I()
		INTEGER,PARAMETER::NMAX=1000
		INTEGER,PARAMETER::LMAX=10
		REAL(DP)::RES(12,0:LMAX)
		REAL(DP)::a,b,p,q,theta,theta1,phi,u,v,S1(12)
		TYPE(CELL_TRIG_DATA)::cell
		TYPE(RECV_TRIG_DATA)::recv
		TYPE(CELL_RECV_TRIG_DATA)::CR
		INTEGER(LINT)::K,K2,I
		REAL(DP)::ALPHA_TAB,GAMMA_TAB
		REAL(DP)::ALPHA2,TGAMMA
		REAL(DP)::z(4),z1,z2
		REAL(DP)::dr,S(0:LMAX),w
		REAL(DP)::REST(1:NMAX,0:LMAX)
		REAL(DP)::CM(0:LMAX,0:LMAX)
		REAL(DP)::CM1(0:LMAX,0:LMAX)
		REAL(DP),DIMENSION(I0:IDC,2)::DELTA_I0,DELTA_I1,DELTA_I2
		REAL(DP),DIMENSION(I0:IDC,2)::DELTA_II0,DELTA_II1,DELTA_II2
		REAL(DP),DIMENSION(PolS:PolD)::A_I,B_I,ETA_I
		REAL(DP),DIMENSION(PolS:PolD)::A_I2,B_I2,ETA_I2
		REAL(DP),DIMENSION(2,2)::DELTA_pol0,&
					&DELTA_pol_dtheta0,DELTA_pol_dphi0
		REAL(DP),DIMENSION(2,2)::DELTA_pol1,&
					&DELTA_pol_dtheta1,DELTA_pol_dphi1
		REAL(DP),DIMENSION(2,2)::DELTA_pol2,&
					&DELTA_pol_dtheta2,DELTA_pol_dphi2

		REAL(DP),DIMENSION(2,2)::F_0,F_nrm,F_theta,F_phi
		REAL(DP),DIMENSION(2,2)::F_nrm2,F_theta2,F_phi2
		INTEGER::INFO
		p=-PI/360.0_DP
		q=PI/360.0_DP
		theta=PI/4.0_DP
		u=theta-PI/360.0_DP 
		v=theta+PI/360.0_DP 
		phi=PI/180.0_DP !R_ZERO+PI/R_FOUR+R_ONE/4.2_DP
		CR=LOAD_CELL_RECV_TRIG_DATA(theta,phi,u,theta,p,R_ZERO)
		z(1)=CALC_Z(theta,u,phi,p)
		z(2)=CALC_Z(theta,u,phi,q)
		z(3)=CALC_Z(theta,v,phi,p)
		z(4)=CALC_Z(theta,v,phi,q)
		z1=MINVAL(z)!*0.9
		z2=MAXVAL(z)!R_ONE!R_ONE/R_FOUR*R_THREE
		PRINT*,MINVAL(z)
		ALPHA_TAB=R_TWO/(z2-z1)
		GAMMA_TAB=-(z2+z1)/(z2-z1)
		TGAMMA=-(z2+z1)/R_TWO
		ALPHA2=((z2-z1)/R_TWO)**R_TWO
!		ALPHA_TAB=R_ONE
!		GAMMA_TAB=R_ZERO
!		TGAMMA=R_ZERO
!		ALPHA2=R_ONE
		PRINT*,z1,z2,ALPHA_TAB,GAMMA_TAB
		CALL INITIALIZE_DELTA_POLS(CR,ALPHA_TAB,GAMMA_TAB,&
				&DELTA_pol0,DELTA_pol_dtheta0,DELTA_pol_dphi0,&
				&DELTA_pol1,DELTA_pol_dtheta1,DELTA_pol_dphi1,&
				&F_0,F_nrm,F_theta,F_phi,&
				&F_nrm2,F_theta2,F_phi2)
		CALL LOAD_COEFFS_DI(CR,ALPHA_TAB,GAMMA_TAB,A_I,B_I,ETA_I) 
		CALL GET_INITAL_FOR_DI(CR,ALPHA_TAB,GAMMA_TAB,DELTA_I0,DELTA_I1)
		DELTA_II0=DELTA_I0
		DELTA_II1=DELTA_I1

		DELTA_II0(IC,:)=DELTA_I0(IC,:)-DELTA_I0(I0,:)*CR%CosNu
		DELTA_II0(IDC,:)=DELTA_I0(IDC,:)-DELTA_I0(ID0,:)*CR%CosNu

		DELTA_II1(IC,:)=DELTA_I1(IC,:)-DELTA_I1(I0,:)*CR%CosNu
		DELTA_II1(IDC,:)=DELTA_I1(IDC,:)-DELTA_I1(ID0,:)*CR%CosNu
		
		A_I2=A_I+B_I*CR%CosNu
		B_I2=B_I+A_I*CR%CosNu
		PRINT*,DELTA_II1(IC,:)
		PRINT*,DELTA_II1(IDC,:)
!		CALL COMPUTE_ALL_INTEGRALS(LMAX,CR,ALPHA_TAB,GAMMA_TAB,TGAMMA,ALPHA2,RES)
		PRINT*,0,DELTA_II0(I0,:)
		PRINT*,1,DELTA_II1(I0,:)
		DO I=2, LMAX
			DELTA_pol2=GET_NEXT_DDELTA_POL(I,F_nrm,F_nrm2,DELTA_pol1,DELTA_pol0,ALPHA2)
			CALL UPDATE_REC(DELTA_pol2,DELTA_pol1,DELTA_pol0)
			DELTA_I2=GET_NEXT_DI(I,A_I,B_I,ETA_I,DELTA_I0,DELTA_I1,Delta_Pol2,ALPHA2)
			CALL UPDATE_REC(DELTA_I2,DELTA_I1,DELTA_I0)
			DELTA_II2=GET_NEXT_DI2(I,A_I2,B_I,A_I,B_I2,ETA_I,CR%CosNu,DELTA_II0,DELTA_II1,Delta_Pol2,ALPHA2)
			CALL UPDATE_REC(DELTA_II2,DELTA_II1,DELTA_II0)
			PRINT*,I,DELTA_I2(I0,:)!,DELTA_I2(IC,:)-DELTA_I2(I0,:)*CR%CosNu
!			PRINT*,DELTA_pol2
		ENDDO
	ENDSUBROUTINE

	FUNCTION GET_NEXT_DI(N,A,B,ETA,V0,V1,DeltaP,ALPHA2) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),DIMENSION(PolS:PolD),INTENT(IN)::A,B,ETA
			REAL(DP),INTENT(IN)::V0(I0:IDC,PolS:PolD),V1(I0:IDC,PolS:PolD)
			REAL(DP),INTENT(IN)::DeltaP(PolS:PolD,PolS:PolD)
			REAL(DP),INTENT(IN)::ALPHA2
			REAL(DP)::Vout(I0:IDC,PolS:PolD)
			REAL(DP)::t,t1,t2,t3,t4,t5,t6
			Vout(ID0:IDC,:)=GET_NEXT_DER_POL(N,V1(I0:IC,:),V0(ID0:IDC,:),ALPHA2)
			t=R_ONE/N
			t1=R_TWO-t
			t3=R_ONE-t
			t6=R_ONE/(R_ONE+N)
			t4=R_ONE-t6
			t5=R_ONE-R_TWO*t6
			Vout(I0,:)=t1*(A(PolS)*V1(I0,:)+B(PolS)*V1(IC,:)+&
					& A(PolD)*V1(I0,[PolD,PolS])+B(PolD)*V1(IC,[PolD,PolS]))-&
					& ALPHA2*t3*V0(I0,:)

			Vout(IC,:)=t4*(A(PolS)*Vout(IDC,:)+B(PolS)*Vout(ID0,:)+&
					& A(PolD)*Vout(IDC,[PolD,PolS])+B(PolD)*Vout(ID0,[PolD,PolS]))-&
					&t5*ALPHA2*V1(IDC,:)+&
					&t6*(ETA(PolS)*DeltaP(:,PolD)+ETA(PolD)*DeltaP(:,PolS))
			
	ENDFUNCTION
	FUNCTION GET_NEXT_DI2(N,A,B,A2,B2,ETA,CN,V0,V1,DeltaP,ALPHA2) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),DIMENSION(PolS:PolD),INTENT(IN)::A,B,ETA,A2,B2
			REAL(DP),INTENT(IN)::V0(I0:IDC,PolS:PolD),V1(I0:IDC,PolS:PolD)
			REAL(DP),INTENT(IN)::DeltaP(PolS:PolD,PolS:PolD)
			REAL(DP),INTENT(IN)::ALPHA2,CN
			REAL(DP)::Vout(I0:IDC,PolS:PolD)
			REAL(DP)::t,t1,t2,t3,t4,t5,t6
			Vout(ID0:IDC,:)=GET_NEXT_DER_POL(N,V1(I0:IC,:),V0(ID0:IDC,:),ALPHA2)
			t=R_ONE/N
			t1=R_TWO-t
			t3=R_ONE-t
			t6=R_ONE/(R_ONE+N)
			t4=R_ONE-t6
			t5=R_ONE-R_TWO*t6
			Vout(I0,:)=t1*(A(PolS)*V1(I0,:)+B(PolS)*V1(IC,:)+&
					& A(PolD)*V1(I0,[PolD,PolS])+B(PolD)*V1(IC,[PolD,PolS]))-&
					& ALPHA2*t3*V0(I0,:)

			Vout(IC,:)=t4*(A2(PolS)*Vout(IDC,:)+B2(PolS)*Vout(ID0,:)+&
					& A2(PolD)*Vout(IDC,[PolD,PolS])+B2(PolD)*Vout(ID0,[PolD,PolS]))-&
					&t5*ALPHA2*(V1(IDC,:)+V1(ID0,:)*CN)+&
					&t6*(ETA(PolS)*DeltaP(:,PolD)+ETA(PolD)*DeltaP(:,PolS))-&
					&Vout(I0,:)*CN
			
	ENDFUNCTION
	SUBROUTINE GET_INITAL_FOR_DI(cr,alpha,GAMMA_SHIFT,DV0_D,DV1_D)
			TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
			REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
			REAL(DP),INTENT(INOUT)::DV0_D(I0:IDC,PolS:PolD)
			REAL(DP),INTENT(INOUT)::DV1_D(I0:IDC,PolS:PolD)
			REAL(QP)::DV0(I0:IDC,PolS:PolD)
			REAL(QP)::DV1(I0:IDC,PolS:PolD)
			ASSOCIATE(&	
					INCLUDE "associate_CR.F90"
				&)
				INCLUDE "initial_DI.F90"
			END ASSOCIATE
			DV0_D=DV0
			DV1_D=DV1
	ENDSUBROUTINE

	FUNCTION INT_Z5(phi,theta,u,v,p,q) RESULT(RES)
			REAL(DP),INTENT(IN)::phi,theta,u,v,p,q
			REAL(DP)::RES
			RES=1.220703125d-4*cos(4.d+0*phi)*sin(4.d+0*q)*cos(5.d+0*theta)*sin(5&
			&.d+0*v)-1.220703125d-4*sin(4.d+0*phi)*cos(4.d+0*q)*cos(5.d+0*thet&
			&a)*sin(5.d+0*v)+2.9296875d-3*cos(2.d+0*phi)*sin(2.d+0*q)*cos(5.d+&
			&0*theta)*sin(5.d+0*v)-2.9296875d-3*sin(2.d+0*phi)*cos(2.d+0*q)*co&
			&s(5.d+0*theta)*sin(5.d+0*v)+6.15234375d-3*q*cos(5.d+0*theta)*sin(&
			&5.d+0*v)+1.220703125d-4*cos(4.d+0*p)*sin(4.d+0*phi)*cos(5.d+0*the&
			&ta)*sin(5.d+0*v)-1.220703125d-4*sin(4.d+0*p)*cos(4.d+0*phi)*cos(5&
			&.d+0*theta)*sin(5.d+0*v)+2.9296875d-3*cos(2.d+0*p)*sin(2.d+0*phi)&
			&*cos(5.d+0*theta)*sin(5.d+0*v)-2.9296875d-3*sin(2.d+0*p)*cos(2.d+&
			&0*phi)*cos(5.d+0*theta)*sin(5.d+0*v)-6.15234375d-3*p*cos(5.d+0*th&
			&eta)*sin(5.d+0*v)-3.662109375d-4*cos(4.d+0*phi)*sin(4.d+0*q)*cos(&
			&3.d+0*theta)*sin(5.d+0*v)+3.662109375d-4*sin(4.d+0*phi)*cos(4.d+0&
			&*q)*cos(3.d+0*theta)*sin(5.d+0*v)-9.765625d-4*cos(2.d+0*phi)*sin(&
			&2.d+0*q)*cos(3.d+0*theta)*sin(5.d+0*v)+9.765625d-4*sin(2.d+0*phi)&
			&*cos(2.d+0*q)*cos(3.d+0*theta)*sin(5.d+0*v)+3.41796875d-3*q*cos(3&
			&.d+0*theta)*sin(5.d+0*v)-3.662109375d-4*cos(4.d+0*p)*sin(4.d+0*ph&
			&i)*cos(3.d+0*theta)*sin(5.d+0*v)+3.662109375d-4*sin(4.d+0*p)*cos(&
			&4.d+0*phi)*cos(3.d+0*theta)*sin(5.d+0*v)-9.765625d-4*cos(2.d+0*p)&
			&*sin(2.d+0*phi)*cos(3.d+0*theta)*sin(5.d+0*v)+9.765625d-4*sin(2.d&
			&+0*p)*cos(2.d+0*phi)*cos(3.d+0*theta)*sin(5.d+0*v)-3.41796875d-3*&
			&p*cos(3.d+0*theta)*sin(5.d+0*v)+2.44140625d-4*cos(4.d+0*phi)*sin(&
			&4.d+0*q)*cos(theta)*sin(5.d+0*v)-2.44140625d-4*sin(4.d+0*phi)*cos&
			&(4.d+0*q)*cos(theta)*sin(5.d+0*v)-1.953125d-3*cos(2.d+0*phi)*sin(&
			&2.d+0*q)*cos(theta)*sin(5.d+0*v)+1.953125d-3*sin(2.d+0*phi)*cos(2&
			&.d+0*q)*cos(theta)*sin(5.d+0*v)+2.9296875d-3*q*cos(theta)*sin(5.d&
			&+0*v)+2.44140625d-4*cos(4.d+0*p)*sin(4.d+0*phi)*cos(theta)*sin(5.&
			&d+0*v)-2.44140625d-4*sin(4.d+0*p)*cos(4.d+0*phi)*cos(theta)*sin(5&
			&.d+0*v)-1.953125d-3*cos(2.d+0*p)*sin(2.d+0*phi)*cos(theta)*sin(5.&
			&d+0*v)+1.953125d-3*sin(2.d+0*p)*cos(2.d+0*phi)*cos(theta)*sin(5.d&
			&+0*v)-2.9296875d-3*p*cos(theta)*sin(5.d+0*v)-9.765625d-6*cos(5.d+&
			&0*phi)*sin(5.d+0*q)*sin(5.d+0*theta)*cos(5.d+0*v)+9.765625d-6*sin&
			&(5.d+0*phi)*cos(5.d+0*q)*sin(5.d+0*theta)*cos(5.d+0*v)-7.32421875&
			&d-4*cos(3.d+0*phi)*sin(3.d+0*q)*sin(5.d+0*theta)*cos(5.d+0*v)+7.3&
			&2421875d-4*sin(3.d+0*phi)*cos(3.d+0*q)*sin(5.d+0*theta)*cos(5.d+0&
			&*v)-1.025390625d-2*cos(phi)*sin(q)*sin(5.d+0*theta)*cos(5.d+0*v)+&
			&1.025390625d-2*sin(phi)*cos(q)*sin(5.d+0*theta)*cos(5.d+0*v)-9.76&
			&5625d-6*cos(5.d+0*p)*sin(5.d+0*phi)*sin(5.d+0*theta)*cos(5.d+0*v)&
			&+9.765625d-6*sin(5.d+0*p)*cos(5.d+0*phi)*sin(5.d+0*theta)*cos(5.d&
			&+0*v)-7.32421875d-4*cos(3.d+0*p)*sin(3.d+0*phi)*sin(5.d+0*theta)*&
			&cos(5.d+0*v)+7.32421875d-4*sin(3.d+0*p)*cos(3.d+0*phi)*sin(5.d+0*&
			&theta)*cos(5.d+0*v)-1.025390625d-2*cos(p)*sin(phi)*sin(5.d+0*thet&
			&a)*cos(5.d+0*v)+1.025390625d-2*sin(p)*cos(phi)*sin(5.d+0*theta)*c&
			&os(5.d+0*v)+4.8828125d-5*cos(5.d+0*phi)*sin(5.d+0*q)*sin(3.d+0*th&
			&eta)*cos(5.d+0*v)-4.8828125d-5*sin(5.d+0*phi)*cos(5.d+0*q)*sin(3.&
			&d+0*theta)*cos(5.d+0*v)+1.0579427083333333d-3*cos(3.d+0*phi)*sin(&
			&3.d+0*q)*sin(3.d+0*theta)*cos(5.d+0*v)-1.0579427083333333d-3*sin(&
			&3.d+0*phi)*cos(3.d+0*q)*sin(3.d+0*theta)*cos(5.d+0*v)-3.41796875d&
			&-3*cos(phi)*sin(q)*sin(3.d+0*theta)*cos(5.d+0*v)+3.41796875d-3*si&
			&n(phi)*cos(q)*sin(3.d+0*theta)*cos(5.d+0*v)+4.8828125d-5*cos(5.d+&
			&0*p)*sin(5.d+0*phi)*sin(3.d+0*theta)*cos(5.d+0*v)-4.8828125d-5*si&
			&n(5.d+0*p)*cos(5.d+0*phi)*sin(3.d+0*theta)*cos(5.d+0*v)+1.0579427&
			&083333333d-3*cos(3.d+0*p)*sin(3.d+0*phi)*sin(3.d+0*theta)*cos(5.d&
			&+0*v)-1.0579427083333333d-3*sin(3.d+0*p)*cos(3.d+0*phi)*sin(3.d+0&
			&*theta)*cos(5.d+0*v)-3.41796875d-3*cos(p)*sin(phi)*sin(3.d+0*thet&
			&a)*cos(5.d+0*v)+3.41796875d-3*sin(p)*cos(phi)*sin(3.d+0*theta)*co&
			&s(5.d+0*v)-9.765625d-5*cos(5.d+0*phi)*sin(5.d+0*q)*sin(theta)*cos&
			&(5.d+0*v)+9.765625d-5*sin(5.d+0*phi)*cos(5.d+0*q)*sin(theta)*cos(&
			&5.d+0*v)+4.8828125d-4*cos(3.d+0*phi)*sin(3.d+0*q)*sin(theta)*cos(&
			&5.d+0*v)-4.8828125d-4*sin(3.d+0*phi)*cos(3.d+0*q)*sin(theta)*cos(&
			&5.d+0*v)-9.765625d-4*cos(phi)*sin(q)*sin(theta)*cos(5.d+0*v)+9.76&
			&5625d-4*sin(phi)*cos(q)*sin(theta)*cos(5.d+0*v)-9.765625d-5*cos(5&
			&.d+0*p)*sin(5.d+0*phi)*sin(theta)*cos(5.d+0*v)+9.765625d-5*sin(5.&
			&d+0*p)*cos(5.d+0*phi)*sin(theta)*cos(5.d+0*v)+4.8828125d-4*cos(3.&
			&d+0*p)*sin(3.d+0*phi)*sin(theta)*cos(5.d+0*v)-4.8828125d-4*sin(3.&
			&d+0*p)*cos(3.d+0*phi)*sin(theta)*cos(5.d+0*v)-9.765625d-4*cos(p)*&
			&sin(phi)*sin(theta)*cos(5.d+0*v)+9.765625d-4*sin(p)*cos(phi)*sin(&
			&theta)*cos(5.d+0*v)-6.103515625d-4*cos(4.d+0*phi)*sin(4.d+0*q)*co&
			&s(5.d+0*theta)*sin(3.d+0*v)+6.103515625d-4*sin(4.d+0*phi)*cos(4.d&
			&+0*q)*cos(5.d+0*theta)*sin(3.d+0*v)-1.6276041666666669d-3*cos(2.d&
			&+0*phi)*sin(2.d+0*q)*cos(5.d+0*theta)*sin(3.d+0*v)+1.627604166666&
			&6669d-3*sin(2.d+0*phi)*cos(2.d+0*q)*cos(5.d+0*theta)*sin(3.d+0*v)&
			&+5.696614583333333d-3*q*cos(5.d+0*theta)*sin(3.d+0*v)-6.103515625&
			&d-4*cos(4.d+0*p)*sin(4.d+0*phi)*cos(5.d+0*theta)*sin(3.d+0*v)+6.1&
			&03515625d-4*sin(4.d+0*p)*cos(4.d+0*phi)*cos(5.d+0*theta)*sin(3.d+&
			&0*v)-1.6276041666666669d-3*cos(2.d+0*p)*sin(2.d+0*phi)*cos(5.d+0*&
			&theta)*sin(3.d+0*v)+1.6276041666666669d-3*sin(2.d+0*p)*cos(2.d+0*&
			&phi)*cos(5.d+0*theta)*sin(3.d+0*v)-5.696614583333333d-3*p*cos(5.d&
			&+0*theta)*sin(3.d+0*v)+1.8310546875d-3*cos(4.d+0*phi)*sin(4.d+0*q&
			&)*cos(3.d+0*theta)*sin(3.d+0*v)-1.8310546875d-3*sin(4.d+0*phi)*co&
			&s(4.d+0*q)*cos(3.d+0*theta)*sin(3.d+0*v)+1.7903645833333331d-2*co&
			&s(2.d+0*phi)*sin(2.d+0*q)*cos(3.d+0*theta)*sin(3.d+0*v)-1.7903645&
			&833333331d-2*sin(2.d+0*phi)*cos(2.d+0*q)*cos(3.d+0*theta)*sin(3.d&
			&+0*v)+6.103515625d-2*q*cos(3.d+0*theta)*sin(3.d+0*v)+1.8310546875&
			&d-3*cos(4.d+0*p)*sin(4.d+0*phi)*cos(3.d+0*theta)*sin(3.d+0*v)-1.8&
			&310546875d-3*sin(4.d+0*p)*cos(4.d+0*phi)*cos(3.d+0*theta)*sin(3.d&
			&+0*v)+1.7903645833333331d-2*cos(2.d+0*p)*sin(2.d+0*phi)*cos(3.d+0&
			&*theta)*sin(3.d+0*v)-1.7903645833333331d-2*sin(2.d+0*p)*cos(2.d+0&
			&*phi)*cos(3.d+0*theta)*sin(3.d+0*v)-6.103515625d-2*p*cos(3.d+0*th&
			&eta)*sin(3.d+0*v)-1.220703125d-3*cos(4.d+0*phi)*sin(4.d+0*q)*cos(&
			&theta)*sin(3.d+0*v)+1.220703125d-3*sin(4.d+0*phi)*cos(4.d+0*q)*co&
			&s(theta)*sin(3.d+0*v)-1.6276041666666669d-2*cos(2.d+0*phi)*sin(2.&
			&d+0*q)*cos(theta)*sin(3.d+0*v)+1.6276041666666669d-2*sin(2.d+0*ph&
			&i)*cos(2.d+0*q)*cos(theta)*sin(3.d+0*v)+3.7434895833333337d-2*q*c&
			&os(theta)*sin(3.d+0*v)-1.220703125d-3*cos(4.d+0*p)*sin(4.d+0*phi)&
			&*cos(theta)*sin(3.d+0*v)+1.220703125d-3*sin(4.d+0*p)*cos(4.d+0*ph&
			&i)*cos(theta)*sin(3.d+0*v)-1.6276041666666669d-2*cos(2.d+0*p)*sin&
			&(2.d+0*phi)*cos(theta)*sin(3.d+0*v)+1.6276041666666669d-2*sin(2.d&
			&+0*p)*cos(2.d+0*phi)*cos(theta)*sin(3.d+0*v)-3.7434895833333337d-&
			&2*p*cos(theta)*sin(3.d+0*v)+8.138020833333333d-5*cos(5.d+0*phi)*s&
			&in(5.d+0*q)*sin(5.d+0*theta)*cos(3.d+0*v)-8.138020833333333d-5*si&
			&n(5.d+0*phi)*cos(5.d+0*q)*sin(5.d+0*theta)*cos(3.d+0*v)+1.7632378&
			&472222224d-3*cos(3.d+0*phi)*sin(3.d+0*q)*sin(5.d+0*theta)*cos(3.d&
			&+0*v)-1.7632378472222224d-3*sin(3.d+0*phi)*cos(3.d+0*q)*sin(5.d+0&
			&*theta)*cos(3.d+0*v)-5.696614583333333d-3*cos(phi)*sin(q)*sin(5.d&
			&+0*theta)*cos(3.d+0*v)+5.696614583333333d-3*sin(phi)*cos(q)*sin(5&
			&.d+0*theta)*cos(3.d+0*v)+8.138020833333333d-5*cos(5.d+0*p)*sin(5.&
			&d+0*phi)*sin(5.d+0*theta)*cos(3.d+0*v)-8.138020833333333d-5*sin(5&
			&.d+0*p)*cos(5.d+0*phi)*sin(5.d+0*theta)*cos(3.d+0*v)+1.7632378472&
			&222224d-3*cos(3.d+0*p)*sin(3.d+0*phi)*sin(5.d+0*theta)*cos(3.d+0*&
			&v)-1.7632378472222224d-3*sin(3.d+0*p)*cos(3.d+0*phi)*sin(5.d+0*th&
			&eta)*cos(3.d+0*v)-5.696614583333333d-3*cos(p)*sin(phi)*sin(5.d+0*&
			&theta)*cos(3.d+0*v)+5.696614583333333d-3*sin(p)*cos(phi)*sin(5.d+&
			&0*theta)*cos(3.d+0*v)-4.069010416666667d-4*cos(5.d+0*phi)*sin(5.d&
			&+0*q)*sin(3.d+0*theta)*cos(3.d+0*v)+4.069010416666667d-4*sin(5.d+&
			&0*phi)*cos(5.d+0*q)*sin(3.d+0*theta)*cos(3.d+0*v)-4.4759114583333&
			&326d-3*cos(3.d+0*phi)*sin(3.d+0*q)*sin(3.d+0*theta)*cos(3.d+0*v)+&
			&4.4759114583333326d-3*sin(3.d+0*phi)*cos(3.d+0*q)*sin(3.d+0*theta&
			&)*cos(3.d+0*v)-8.870442708333333d-2*cos(phi)*sin(q)*sin(3.d+0*the&
			&ta)*cos(3.d+0*v)+8.870442708333333d-2*sin(phi)*cos(q)*sin(3.d+0*t&
			&heta)*cos(3.d+0*v)-4.069010416666667d-4*cos(5.d+0*p)*sin(5.d+0*ph&
			&i)*sin(3.d+0*theta)*cos(3.d+0*v)+4.069010416666667d-4*sin(5.d+0*p&
			&)*cos(5.d+0*phi)*sin(3.d+0*theta)*cos(3.d+0*v)-4.4759114583333326&
			&d-3*cos(3.d+0*p)*sin(3.d+0*phi)*sin(3.d+0*theta)*cos(3.d+0*v)+4.4&
			&759114583333326d-3*sin(3.d+0*p)*cos(3.d+0*phi)*sin(3.d+0*theta)*c&
			&os(3.d+0*v)-8.870442708333333d-2*cos(p)*sin(phi)*sin(3.d+0*theta)&
			&*cos(3.d+0*v)+8.870442708333333d-2*sin(p)*cos(phi)*sin(3.d+0*thet&
			&a)*cos(3.d+0*v)+8.138020833333334d-4*cos(5.d+0*phi)*sin(5.d+0*q)*&
			&sin(theta)*cos(3.d+0*v)-8.138020833333334d-4*sin(5.d+0*phi)*cos(5&
			&.d+0*q)*sin(theta)*cos(3.d+0*v)+4.611545138888889d-3*cos(3.d+0*ph&
			&i)*sin(3.d+0*q)*sin(theta)*cos(3.d+0*v)-4.611545138888889d-3*sin(&
			&3.d+0*phi)*cos(3.d+0*q)*sin(theta)*cos(3.d+0*v)-1.790364583333333&
			&1d-2*cos(phi)*sin(q)*sin(theta)*cos(3.d+0*v)+1.7903645833333331d-&
			&2*sin(phi)*cos(q)*sin(theta)*cos(3.d+0*v)+8.138020833333334d-4*co&
			&s(5.d+0*p)*sin(5.d+0*phi)*sin(theta)*cos(3.d+0*v)-8.1380208333333&
			&34d-4*sin(5.d+0*p)*cos(5.d+0*phi)*sin(theta)*cos(3.d+0*v)+4.61154&
			&5138888889d-3*cos(3.d+0*p)*sin(3.d+0*phi)*sin(theta)*cos(3.d+0*v)&
			&-4.611545138888889d-3*sin(3.d+0*p)*cos(3.d+0*phi)*sin(theta)*cos(&
			&3.d+0*v)-1.7903645833333331d-2*cos(p)*sin(phi)*sin(theta)*cos(3.d&
			&+0*v)+1.7903645833333331d-2*sin(p)*cos(phi)*sin(theta)*cos(3.d+0*&
			&v)+1.220703125d-3*cos(4.d+0*phi)*sin(4.d+0*q)*cos(5.d+0*theta)*si&
			&n(v)-1.220703125d-3*sin(4.d+0*phi)*cos(4.d+0*q)*cos(5.d+0*theta)*&
			&sin(v)-9.765625d-3*cos(2.d+0*phi)*sin(2.d+0*q)*cos(5.d+0*theta)*s&
			&in(v)+9.765625d-3*sin(2.d+0*phi)*cos(2.d+0*q)*cos(5.d+0*theta)*si&
			&n(v)+1.46484375d-2*q*cos(5.d+0*theta)*sin(v)+1.220703125d-3*cos(4&
			&.d+0*p)*sin(4.d+0*phi)*cos(5.d+0*theta)*sin(v)-1.220703125d-3*sin&
			&(4.d+0*p)*cos(4.d+0*phi)*cos(5.d+0*theta)*sin(v)-9.765625d-3*cos(&
			&2.d+0*p)*sin(2.d+0*phi)*cos(5.d+0*theta)*sin(v)+9.765625d-3*sin(2&
			&.d+0*p)*cos(2.d+0*phi)*cos(5.d+0*theta)*sin(v)-1.46484375d-2*p*co&
			&s(5.d+0*theta)*sin(v)-3.662109375d-3*cos(4.d+0*phi)*sin(4.d+0*q)*&
			&cos(3.d+0*theta)*sin(v)+3.662109375d-3*sin(4.d+0*phi)*cos(4.d+0*q&
			&)*cos(3.d+0*theta)*sin(v)-4.8828125d-2*cos(2.d+0*phi)*sin(2.d+0*q&
			&)*cos(3.d+0*theta)*sin(v)+4.8828125d-2*sin(2.d+0*phi)*cos(2.d+0*q&
			&)*cos(3.d+0*theta)*sin(v)+1.123046875d-1*q*cos(3.d+0*theta)*sin(v&
			&)-3.662109375d-3*cos(4.d+0*p)*sin(4.d+0*phi)*cos(3.d+0*theta)*sin&
			&(v)+3.662109375d-3*sin(4.d+0*p)*cos(4.d+0*phi)*cos(3.d+0*theta)*s&
			&in(v)-4.8828125d-2*cos(2.d+0*p)*sin(2.d+0*phi)*cos(3.d+0*theta)*s&
			&in(v)+4.8828125d-2*sin(2.d+0*p)*cos(2.d+0*phi)*cos(3.d+0*theta)*s&
			&in(v)-1.123046875d-1*p*cos(3.d+0*theta)*sin(v)+2.44140625d-3*cos(&
			&4.d+0*phi)*sin(4.d+0*q)*cos(theta)*sin(v)-2.44140625d-3*sin(4.d+0&
			&*phi)*cos(4.d+0*q)*cos(theta)*sin(v)+5.859375d-2*cos(2.d+0*phi)*s&
			&in(2.d+0*q)*cos(theta)*sin(v)-5.859375d-2*sin(2.d+0*phi)*cos(2.d+&
			&0*q)*cos(theta)*sin(v)+4.98046875d-1*q*cos(theta)*sin(v)+2.441406&
			&25d-3*cos(4.d+0*p)*sin(4.d+0*phi)*cos(theta)*sin(v)-2.44140625d-3&
			&*sin(4.d+0*p)*cos(4.d+0*phi)*cos(theta)*sin(v)+5.859375d-2*cos(2.&
			&d+0*p)*sin(2.d+0*phi)*cos(theta)*sin(v)-5.859375d-2*sin(2.d+0*p)*&
			&cos(2.d+0*phi)*cos(theta)*sin(v)-4.98046875d-1*p*cos(theta)*sin(v&
			&)-4.8828125d-4*cos(5.d+0*phi)*sin(5.d+0*q)*sin(5.d+0*theta)*cos(v&
			&)+4.8828125d-4*sin(5.d+0*phi)*cos(5.d+0*q)*sin(5.d+0*theta)*cos(v&
			&)+2.44140625d-3*cos(3.d+0*phi)*sin(3.d+0*q)*sin(5.d+0*theta)*cos(&
			&v)-2.44140625d-3*sin(3.d+0*phi)*cos(3.d+0*q)*sin(5.d+0*theta)*cos&
			&(v)-4.8828125d-3*cos(phi)*sin(q)*sin(5.d+0*theta)*cos(v)+4.882812&
			&5d-3*sin(phi)*cos(q)*sin(5.d+0*theta)*cos(v)-4.8828125d-4*cos(5.d&
			&+0*p)*sin(5.d+0*phi)*sin(5.d+0*theta)*cos(v)+4.8828125d-4*sin(5.d&
			&+0*p)*cos(5.d+0*phi)*sin(5.d+0*theta)*cos(v)+2.44140625d-3*cos(3.&
			&d+0*p)*sin(3.d+0*phi)*sin(5.d+0*theta)*cos(v)-2.44140625d-3*sin(3&
			&.d+0*p)*cos(3.d+0*phi)*sin(5.d+0*theta)*cos(v)-4.8828125d-3*cos(p&
			&)*sin(phi)*sin(5.d+0*theta)*cos(v)+4.8828125d-3*sin(p)*cos(phi)*s&
			&in(5.d+0*theta)*cos(v)+2.44140625d-3*cos(5.d+0*phi)*sin(5.d+0*q)*&
			&sin(3.d+0*theta)*cos(v)-2.44140625d-3*sin(5.d+0*phi)*cos(5.d+0*q)&
			&*sin(3.d+0*theta)*cos(v)+1.3834635416666666d-2*cos(3.d+0*phi)*sin&
			&(3.d+0*q)*sin(3.d+0*theta)*cos(v)-1.3834635416666666d-2*sin(3.d+0&
			&*phi)*cos(3.d+0*q)*sin(3.d+0*theta)*cos(v)-5.37109375d-2*cos(phi)&
			&*sin(q)*sin(3.d+0*theta)*cos(v)+5.37109375d-2*sin(phi)*cos(q)*sin&
			&(3.d+0*theta)*cos(v)+2.44140625d-3*cos(5.d+0*p)*sin(5.d+0*phi)*si&
			&n(3.d+0*theta)*cos(v)-2.44140625d-3*sin(5.d+0*p)*cos(5.d+0*phi)*s&
			&in(3.d+0*theta)*cos(v)+1.3834635416666666d-2*cos(3.d+0*p)*sin(3.d&
			&+0*phi)*sin(3.d+0*theta)*cos(v)-1.3834635416666666d-2*sin(3.d+0*p&
			&)*cos(3.d+0*phi)*sin(3.d+0*theta)*cos(v)-5.37109375d-2*cos(p)*sin&
			&(phi)*sin(3.d+0*theta)*cos(v)+5.37109375d-2*sin(p)*cos(phi)*sin(3&
			&.d+0*theta)*cos(v)-4.8828125d-3*cos(5.d+0*phi)*sin(5.d+0*q)*sin(t&
			&heta)*cos(v)+4.8828125d-3*sin(5.d+0*phi)*cos(5.d+0*q)*sin(theta)*&
			&cos(v)-5.37109375d-2*cos(3.d+0*phi)*sin(3.d+0*q)*sin(theta)*cos(v&
			&)+5.37109375d-2*sin(3.d+0*phi)*cos(3.d+0*q)*sin(theta)*cos(v)-4.3&
			&9453125d-1*cos(phi)*sin(q)*sin(theta)*cos(v)+4.39453125d-1*sin(ph&
			&i)*cos(q)*sin(theta)*cos(v)-4.8828125d-3*cos(5.d+0*p)*sin(5.d+0*p&
			&hi)*sin(theta)*cos(v)+4.8828125d-3*sin(5.d+0*p)*cos(5.d+0*phi)*si&
			&n(theta)*cos(v)-5.37109375d-2*cos(3.d+0*p)*sin(3.d+0*phi)*sin(the&
			&ta)*cos(v)+5.37109375d-2*sin(3.d+0*p)*cos(3.d+0*phi)*sin(theta)*c&
			&os(v)-4.39453125d-1*cos(p)*sin(phi)*sin(theta)*cos(v)+4.39453125d&
			&-1*sin(p)*cos(phi)*sin(theta)*cos(v)-1.220703125d-4*cos(4.d+0*phi&
			&)*sin(4.d+0*q)*cos(5.d+0*theta)*sin(5.d+0*u)+1.220703125d-4*sin(4&
			&.d+0*phi)*cos(4.d+0*q)*cos(5.d+0*theta)*sin(5.d+0*u)-2.9296875d-3&
			&*cos(2.d+0*phi)*sin(2.d+0*q)*cos(5.d+0*theta)*sin(5.d+0*u)+2.9296&
			&875d-3*sin(2.d+0*phi)*cos(2.d+0*q)*cos(5.d+0*theta)*sin(5.d+0*u)-&
			&6.15234375d-3*q*cos(5.d+0*theta)*sin(5.d+0*u)-1.220703125d-4*cos(&
			&4.d+0*p)*sin(4.d+0*phi)*cos(5.d+0*theta)*sin(5.d+0*u)+1.220703125&
			&d-4*sin(4.d+0*p)*cos(4.d+0*phi)*cos(5.d+0*theta)*sin(5.d+0*u)-2.9&
			&296875d-3*cos(2.d+0*p)*sin(2.d+0*phi)*cos(5.d+0*theta)*sin(5.d+0*&
			&u)+2.9296875d-3*sin(2.d+0*p)*cos(2.d+0*phi)*cos(5.d+0*theta)*sin(&
			&5.d+0*u)+6.15234375d-3*p*cos(5.d+0*theta)*sin(5.d+0*u)+3.66210937&
			&5d-4*cos(4.d+0*phi)*sin(4.d+0*q)*cos(3.d+0*theta)*sin(5.d+0*u)-3.&
			&662109375d-4*sin(4.d+0*phi)*cos(4.d+0*q)*cos(3.d+0*theta)*sin(5.d&
			&+0*u)+9.765625d-4*cos(2.d+0*phi)*sin(2.d+0*q)*cos(3.d+0*theta)*si&
			&n(5.d+0*u)-9.765625d-4*sin(2.d+0*phi)*cos(2.d+0*q)*cos(3.d+0*thet&
			&a)*sin(5.d+0*u)-3.41796875d-3*q*cos(3.d+0*theta)*sin(5.d+0*u)+3.6&
			&62109375d-4*cos(4.d+0*p)*sin(4.d+0*phi)*cos(3.d+0*theta)*sin(5.d+&
			&0*u)-3.662109375d-4*sin(4.d+0*p)*cos(4.d+0*phi)*cos(3.d+0*theta)*&
			&sin(5.d+0*u)+9.765625d-4*cos(2.d+0*p)*sin(2.d+0*phi)*cos(3.d+0*th&
			&eta)*sin(5.d+0*u)-9.765625d-4*sin(2.d+0*p)*cos(2.d+0*phi)*cos(3.d&
			&+0*theta)*sin(5.d+0*u)+3.41796875d-3*p*cos(3.d+0*theta)*sin(5.d+0&
			&*u)-2.44140625d-4*cos(4.d+0*phi)*sin(4.d+0*q)*cos(theta)*sin(5.d+&
			&0*u)+2.44140625d-4*sin(4.d+0*phi)*cos(4.d+0*q)*cos(theta)*sin(5.d&
			&+0*u)+1.953125d-3*cos(2.d+0*phi)*sin(2.d+0*q)*cos(theta)*sin(5.d+&
			&0*u)-1.953125d-3*sin(2.d+0*phi)*cos(2.d+0*q)*cos(theta)*sin(5.d+0&
			&*u)-2.9296875d-3*q*cos(theta)*sin(5.d+0*u)-2.44140625d-4*cos(4.d+&
			&0*p)*sin(4.d+0*phi)*cos(theta)*sin(5.d+0*u)+2.44140625d-4*sin(4.d&
			&+0*p)*cos(4.d+0*phi)*cos(theta)*sin(5.d+0*u)+1.953125d-3*cos(2.d+&
			&0*p)*sin(2.d+0*phi)*cos(theta)*sin(5.d+0*u)-1.953125d-3*sin(2.d+0&
			&*p)*cos(2.d+0*phi)*cos(theta)*sin(5.d+0*u)+2.9296875d-3*p*cos(the&
			&ta)*sin(5.d+0*u)+9.765625d-6*cos(5.d+0*phi)*sin(5.d+0*q)*sin(5.d+&
			&0*theta)*cos(5.d+0*u)-9.765625d-6*sin(5.d+0*phi)*cos(5.d+0*q)*sin&
			&(5.d+0*theta)*cos(5.d+0*u)+7.32421875d-4*cos(3.d+0*phi)*sin(3.d+0&
			&*q)*sin(5.d+0*theta)*cos(5.d+0*u)-7.32421875d-4*sin(3.d+0*phi)*co&
			&s(3.d+0*q)*sin(5.d+0*theta)*cos(5.d+0*u)+1.025390625d-2*cos(phi)*&
			&sin(q)*sin(5.d+0*theta)*cos(5.d+0*u)-1.025390625d-2*sin(phi)*cos(&
			&q)*sin(5.d+0*theta)*cos(5.d+0*u)+9.765625d-6*cos(5.d+0*p)*sin(5.d&
			&+0*phi)*sin(5.d+0*theta)*cos(5.d+0*u)-9.765625d-6*sin(5.d+0*p)*co&
			&s(5.d+0*phi)*sin(5.d+0*theta)*cos(5.d+0*u)+7.32421875d-4*cos(3.d+&
			&0*p)*sin(3.d+0*phi)*sin(5.d+0*theta)*cos(5.d+0*u)-7.32421875d-4*s&
			&in(3.d+0*p)*cos(3.d+0*phi)*sin(5.d+0*theta)*cos(5.d+0*u)+1.025390&
			&625d-2*cos(p)*sin(phi)*sin(5.d+0*theta)*cos(5.d+0*u)-1.025390625d&
			&-2*sin(p)*cos(phi)*sin(5.d+0*theta)*cos(5.d+0*u)-4.8828125d-5*cos&
			&(5.d+0*phi)*sin(5.d+0*q)*sin(3.d+0*theta)*cos(5.d+0*u)+4.8828125d&
			&-5*sin(5.d+0*phi)*cos(5.d+0*q)*sin(3.d+0*theta)*cos(5.d+0*u)-1.05&
			&79427083333333d-3*cos(3.d+0*phi)*sin(3.d+0*q)*sin(3.d+0*theta)*co&
			&s(5.d+0*u)+1.0579427083333333d-3*sin(3.d+0*phi)*cos(3.d+0*q)*sin(&
			&3.d+0*theta)*cos(5.d+0*u)+3.41796875d-3*cos(phi)*sin(q)*sin(3.d+0&
			&*theta)*cos(5.d+0*u)-3.41796875d-3*sin(phi)*cos(q)*sin(3.d+0*thet&
			&a)*cos(5.d+0*u)-4.8828125d-5*cos(5.d+0*p)*sin(5.d+0*phi)*sin(3.d+&
			&0*theta)*cos(5.d+0*u)+4.8828125d-5*sin(5.d+0*p)*cos(5.d+0*phi)*si&
			&n(3.d+0*theta)*cos(5.d+0*u)-1.0579427083333333d-3*cos(3.d+0*p)*si&
			&n(3.d+0*phi)*sin(3.d+0*theta)*cos(5.d+0*u)+1.0579427083333333d-3*&
			&sin(3.d+0*p)*cos(3.d+0*phi)*sin(3.d+0*theta)*cos(5.d+0*u)+3.41796&
			&875d-3*cos(p)*sin(phi)*sin(3.d+0*theta)*cos(5.d+0*u)-3.41796875d-&
			&3*sin(p)*cos(phi)*sin(3.d+0*theta)*cos(5.d+0*u)+9.765625d-5*cos(5&
			&.d+0*phi)*sin(5.d+0*q)*sin(theta)*cos(5.d+0*u)-9.765625d-5*sin(5.&
			&d+0*phi)*cos(5.d+0*q)*sin(theta)*cos(5.d+0*u)-4.8828125d-4*cos(3.&
			&d+0*phi)*sin(3.d+0*q)*sin(theta)*cos(5.d+0*u)+4.8828125d-4*sin(3.&
			&d+0*phi)*cos(3.d+0*q)*sin(theta)*cos(5.d+0*u)+9.765625d-4*cos(phi&
			&)*sin(q)*sin(theta)*cos(5.d+0*u)-9.765625d-4*sin(phi)*cos(q)*sin(&
			&theta)*cos(5.d+0*u)+9.765625d-5*cos(5.d+0*p)*sin(5.d+0*phi)*sin(t&
			&heta)*cos(5.d+0*u)-9.765625d-5*sin(5.d+0*p)*cos(5.d+0*phi)*sin(th&
			&eta)*cos(5.d+0*u)-4.8828125d-4*cos(3.d+0*p)*sin(3.d+0*phi)*sin(th&
			&eta)*cos(5.d+0*u)+4.8828125d-4*sin(3.d+0*p)*cos(3.d+0*phi)*sin(th&
			&eta)*cos(5.d+0*u)+9.765625d-4*cos(p)*sin(phi)*sin(theta)*cos(5.d+&
			&0*u)-9.765625d-4*sin(p)*cos(phi)*sin(theta)*cos(5.d+0*u)+6.103515&
			&625d-4*cos(4.d+0*phi)*sin(4.d+0*q)*cos(5.d+0*theta)*sin(3.d+0*u)-&
			&6.103515625d-4*sin(4.d+0*phi)*cos(4.d+0*q)*cos(5.d+0*theta)*sin(3&
			&.d+0*u)+1.6276041666666669d-3*cos(2.d+0*phi)*sin(2.d+0*q)*cos(5.d&
			&+0*theta)*sin(3.d+0*u)-1.6276041666666669d-3*sin(2.d+0*phi)*cos(2&
			&.d+0*q)*cos(5.d+0*theta)*sin(3.d+0*u)-5.696614583333333d-3*q*cos(&
			&5.d+0*theta)*sin(3.d+0*u)+6.103515625d-4*cos(4.d+0*p)*sin(4.d+0*p&
			&hi)*cos(5.d+0*theta)*sin(3.d+0*u)-6.103515625d-4*sin(4.d+0*p)*cos&
			&(4.d+0*phi)*cos(5.d+0*theta)*sin(3.d+0*u)+1.6276041666666669d-3*c&
			&os(2.d+0*p)*sin(2.d+0*phi)*cos(5.d+0*theta)*sin(3.d+0*u)-1.627604&
			&1666666669d-3*sin(2.d+0*p)*cos(2.d+0*phi)*cos(5.d+0*theta)*sin(3.&
			&d+0*u)+5.696614583333333d-3*p*cos(5.d+0*theta)*sin(3.d+0*u)-1.831&
			&0546875d-3*cos(4.d+0*phi)*sin(4.d+0*q)*cos(3.d+0*theta)*sin(3.d+0&
			&*u)+1.8310546875d-3*sin(4.d+0*phi)*cos(4.d+0*q)*cos(3.d+0*theta)*&
			&sin(3.d+0*u)-1.7903645833333331d-2*cos(2.d+0*phi)*sin(2.d+0*q)*co&
			&s(3.d+0*theta)*sin(3.d+0*u)+1.7903645833333331d-2*sin(2.d+0*phi)*&
			&cos(2.d+0*q)*cos(3.d+0*theta)*sin(3.d+0*u)-6.103515625d-2*q*cos(3&
			&.d+0*theta)*sin(3.d+0*u)-1.8310546875d-3*cos(4.d+0*p)*sin(4.d+0*p&
			&hi)*cos(3.d+0*theta)*sin(3.d+0*u)+1.8310546875d-3*sin(4.d+0*p)*co&
			&s(4.d+0*phi)*cos(3.d+0*theta)*sin(3.d+0*u)-1.7903645833333331d-2*&
			&cos(2.d+0*p)*sin(2.d+0*phi)*cos(3.d+0*theta)*sin(3.d+0*u)+1.79036&
			&45833333331d-2*sin(2.d+0*p)*cos(2.d+0*phi)*cos(3.d+0*theta)*sin(3&
			&.d+0*u)+6.103515625d-2*p*cos(3.d+0*theta)*sin(3.d+0*u)+1.22070312&
			&5d-3*cos(4.d+0*phi)*sin(4.d+0*q)*cos(theta)*sin(3.d+0*u)-1.220703&
			&125d-3*sin(4.d+0*phi)*cos(4.d+0*q)*cos(theta)*sin(3.d+0*u)+1.6276&
			&041666666669d-2*cos(2.d+0*phi)*sin(2.d+0*q)*cos(theta)*sin(3.d+0*&
			&u)-1.6276041666666669d-2*sin(2.d+0*phi)*cos(2.d+0*q)*cos(theta)*s&
			&in(3.d+0*u)-3.7434895833333337d-2*q*cos(theta)*sin(3.d+0*u)+1.220&
			&703125d-3*cos(4.d+0*p)*sin(4.d+0*phi)*cos(theta)*sin(3.d+0*u)-1.2&
			&20703125d-3*sin(4.d+0*p)*cos(4.d+0*phi)*cos(theta)*sin(3.d+0*u)+1&
			&.6276041666666669d-2*cos(2.d+0*p)*sin(2.d+0*phi)*cos(theta)*sin(3&
			&.d+0*u)-1.6276041666666669d-2*sin(2.d+0*p)*cos(2.d+0*phi)*cos(the&
			&ta)*sin(3.d+0*u)+3.7434895833333337d-2*p*cos(theta)*sin(3.d+0*u)-&
			&8.138020833333333d-5*cos(5.d+0*phi)*sin(5.d+0*q)*sin(5.d+0*theta)&
			&*cos(3.d+0*u)+8.138020833333333d-5*sin(5.d+0*phi)*cos(5.d+0*q)*si&
			&n(5.d+0*theta)*cos(3.d+0*u)-1.7632378472222224d-3*cos(3.d+0*phi)*&
			&sin(3.d+0*q)*sin(5.d+0*theta)*cos(3.d+0*u)+1.7632378472222224d-3*&
			&sin(3.d+0*phi)*cos(3.d+0*q)*sin(5.d+0*theta)*cos(3.d+0*u)+5.69661&
			&4583333333d-3*cos(phi)*sin(q)*sin(5.d+0*theta)*cos(3.d+0*u)-5.696&
			&614583333333d-3*sin(phi)*cos(q)*sin(5.d+0*theta)*cos(3.d+0*u)-8.1&
			&38020833333333d-5*cos(5.d+0*p)*sin(5.d+0*phi)*sin(5.d+0*theta)*co&
			&s(3.d+0*u)+8.138020833333333d-5*sin(5.d+0*p)*cos(5.d+0*phi)*sin(5&
			&.d+0*theta)*cos(3.d+0*u)-1.7632378472222224d-3*cos(3.d+0*p)*sin(3&
			&.d+0*phi)*sin(5.d+0*theta)*cos(3.d+0*u)+1.7632378472222224d-3*sin&
			&(3.d+0*p)*cos(3.d+0*phi)*sin(5.d+0*theta)*cos(3.d+0*u)+5.69661458&
			&3333333d-3*cos(p)*sin(phi)*sin(5.d+0*theta)*cos(3.d+0*u)-5.696614&
			&583333333d-3*sin(p)*cos(phi)*sin(5.d+0*theta)*cos(3.d+0*u)+4.0690&
			&10416666667d-4*cos(5.d+0*phi)*sin(5.d+0*q)*sin(3.d+0*theta)*cos(3&
			&.d+0*u)-4.069010416666667d-4*sin(5.d+0*phi)*cos(5.d+0*q)*sin(3.d+&
			&0*theta)*cos(3.d+0*u)+4.4759114583333326d-3*cos(3.d+0*phi)*sin(3.&
			&d+0*q)*sin(3.d+0*theta)*cos(3.d+0*u)-4.4759114583333326d-3*sin(3.&
			&d+0*phi)*cos(3.d+0*q)*sin(3.d+0*theta)*cos(3.d+0*u)+8.87044270833&
			&3333d-2*cos(phi)*sin(q)*sin(3.d+0*theta)*cos(3.d+0*u)-8.870442708&
			&333333d-2*sin(phi)*cos(q)*sin(3.d+0*theta)*cos(3.d+0*u)+4.0690104&
			&16666667d-4*cos(5.d+0*p)*sin(5.d+0*phi)*sin(3.d+0*theta)*cos(3.d+&
			&0*u)-4.069010416666667d-4*sin(5.d+0*p)*cos(5.d+0*phi)*sin(3.d+0*t&
			&heta)*cos(3.d+0*u)+4.4759114583333326d-3*cos(3.d+0*p)*sin(3.d+0*p&
			&hi)*sin(3.d+0*theta)*cos(3.d+0*u)-4.4759114583333326d-3*sin(3.d+0&
			&*p)*cos(3.d+0*phi)*sin(3.d+0*theta)*cos(3.d+0*u)+8.87044270833333&
			&3d-2*cos(p)*sin(phi)*sin(3.d+0*theta)*cos(3.d+0*u)-8.870442708333&
			&333d-2*sin(p)*cos(phi)*sin(3.d+0*theta)*cos(3.d+0*u)-8.1380208333&
			&33334d-4*cos(5.d+0*phi)*sin(5.d+0*q)*sin(theta)*cos(3.d+0*u)+8.13&
			&8020833333334d-4*sin(5.d+0*phi)*cos(5.d+0*q)*sin(theta)*cos(3.d+0&
			&*u)-4.611545138888889d-3*cos(3.d+0*phi)*sin(3.d+0*q)*sin(theta)*c&
			&os(3.d+0*u)+4.611545138888889d-3*sin(3.d+0*phi)*cos(3.d+0*q)*sin(&
			&theta)*cos(3.d+0*u)+1.7903645833333331d-2*cos(phi)*sin(q)*sin(the&
			&ta)*cos(3.d+0*u)-1.7903645833333331d-2*sin(phi)*cos(q)*sin(theta)&
			&*cos(3.d+0*u)-8.138020833333334d-4*cos(5.d+0*p)*sin(5.d+0*phi)*si&
			&n(theta)*cos(3.d+0*u)+8.138020833333334d-4*sin(5.d+0*p)*cos(5.d+0&
			&*phi)*sin(theta)*cos(3.d+0*u)-4.611545138888889d-3*cos(3.d+0*p)*s&
			&in(3.d+0*phi)*sin(theta)*cos(3.d+0*u)+4.611545138888889d-3*sin(3.&
			&d+0*p)*cos(3.d+0*phi)*sin(theta)*cos(3.d+0*u)+1.7903645833333331d&
			&-2*cos(p)*sin(phi)*sin(theta)*cos(3.d+0*u)-1.7903645833333331d-2*&
			&sin(p)*cos(phi)*sin(theta)*cos(3.d+0*u)-1.220703125d-3*cos(4.d+0*&
			&phi)*sin(4.d+0*q)*cos(5.d+0*theta)*sin(u)+1.220703125d-3*sin(4.d+&
			&0*phi)*cos(4.d+0*q)*cos(5.d+0*theta)*sin(u)+9.765625d-3*cos(2.d+0&
			&*phi)*sin(2.d+0*q)*cos(5.d+0*theta)*sin(u)-9.765625d-3*sin(2.d+0*&
			&phi)*cos(2.d+0*q)*cos(5.d+0*theta)*sin(u)-1.46484375d-2*q*cos(5.d&
			&+0*theta)*sin(u)-1.220703125d-3*cos(4.d+0*p)*sin(4.d+0*phi)*cos(5&
			&.d+0*theta)*sin(u)+1.220703125d-3*sin(4.d+0*p)*cos(4.d+0*phi)*cos&
			&(5.d+0*theta)*sin(u)+9.765625d-3*cos(2.d+0*p)*sin(2.d+0*phi)*cos(&
			&5.d+0*theta)*sin(u)-9.765625d-3*sin(2.d+0*p)*cos(2.d+0*phi)*cos(5&
			&.d+0*theta)*sin(u)+1.46484375d-2*p*cos(5.d+0*theta)*sin(u)+3.6621&
			&09375d-3*cos(4.d+0*phi)*sin(4.d+0*q)*cos(3.d+0*theta)*sin(u)-3.66&
			&2109375d-3*sin(4.d+0*phi)*cos(4.d+0*q)*cos(3.d+0*theta)*sin(u)+4.&
			&8828125d-2*cos(2.d+0*phi)*sin(2.d+0*q)*cos(3.d+0*theta)*sin(u)-4.&
			&8828125d-2*sin(2.d+0*phi)*cos(2.d+0*q)*cos(3.d+0*theta)*sin(u)-1.&
			&123046875d-1*q*cos(3.d+0*theta)*sin(u)+3.662109375d-3*cos(4.d+0*p&
			&)*sin(4.d+0*phi)*cos(3.d+0*theta)*sin(u)-3.662109375d-3*sin(4.d+0&
			&*p)*cos(4.d+0*phi)*cos(3.d+0*theta)*sin(u)+4.8828125d-2*cos(2.d+0&
			&*p)*sin(2.d+0*phi)*cos(3.d+0*theta)*sin(u)-4.8828125d-2*sin(2.d+0&
			&*p)*cos(2.d+0*phi)*cos(3.d+0*theta)*sin(u)+1.123046875d-1*p*cos(3&
			&.d+0*theta)*sin(u)-2.44140625d-3*cos(4.d+0*phi)*sin(4.d+0*q)*cos(&
			&theta)*sin(u)+2.44140625d-3*sin(4.d+0*phi)*cos(4.d+0*q)*cos(theta&
			&)*sin(u)-5.859375d-2*cos(2.d+0*phi)*sin(2.d+0*q)*cos(theta)*sin(u&
			&)+5.859375d-2*sin(2.d+0*phi)*cos(2.d+0*q)*cos(theta)*sin(u)-4.980&
			&46875d-1*q*cos(theta)*sin(u)-2.44140625d-3*cos(4.d+0*p)*sin(4.d+0&
			&*phi)*cos(theta)*sin(u)+2.44140625d-3*sin(4.d+0*p)*cos(4.d+0*phi)&
			&*cos(theta)*sin(u)-5.859375d-2*cos(2.d+0*p)*sin(2.d+0*phi)*cos(th&
			&eta)*sin(u)+5.859375d-2*sin(2.d+0*p)*cos(2.d+0*phi)*cos(theta)*si&
			&n(u)+4.98046875d-1*p*cos(theta)*sin(u)+4.8828125d-4*cos(5.d+0*phi&
			&)*sin(5.d+0*q)*sin(5.d+0*theta)*cos(u)-4.8828125d-4*sin(5.d+0*phi&
			&)*cos(5.d+0*q)*sin(5.d+0*theta)*cos(u)-2.44140625d-3*cos(3.d+0*ph&
			&i)*sin(3.d+0*q)*sin(5.d+0*theta)*cos(u)+2.44140625d-3*sin(3.d+0*p&
			&hi)*cos(3.d+0*q)*sin(5.d+0*theta)*cos(u)+4.8828125d-3*cos(phi)*si&
			&n(q)*sin(5.d+0*theta)*cos(u)-4.8828125d-3*sin(phi)*cos(q)*sin(5.d&
			&+0*theta)*cos(u)+4.8828125d-4*cos(5.d+0*p)*sin(5.d+0*phi)*sin(5.d&
			&+0*theta)*cos(u)-4.8828125d-4*sin(5.d+0*p)*cos(5.d+0*phi)*sin(5.d&
			&+0*theta)*cos(u)-2.44140625d-3*cos(3.d+0*p)*sin(3.d+0*phi)*sin(5.&
			&d+0*theta)*cos(u)+2.44140625d-3*sin(3.d+0*p)*cos(3.d+0*phi)*sin(5&
			&.d+0*theta)*cos(u)+4.8828125d-3*cos(p)*sin(phi)*sin(5.d+0*theta)*&
			&cos(u)-4.8828125d-3*sin(p)*cos(phi)*sin(5.d+0*theta)*cos(u)-2.441&
			&40625d-3*cos(5.d+0*phi)*sin(5.d+0*q)*sin(3.d+0*theta)*cos(u)+2.44&
			&140625d-3*sin(5.d+0*phi)*cos(5.d+0*q)*sin(3.d+0*theta)*cos(u)-1.3&
			&834635416666666d-2*cos(3.d+0*phi)*sin(3.d+0*q)*sin(3.d+0*theta)*c&
			&os(u)+1.3834635416666666d-2*sin(3.d+0*phi)*cos(3.d+0*q)*sin(3.d+0&
			&*theta)*cos(u)+5.37109375d-2*cos(phi)*sin(q)*sin(3.d+0*theta)*cos&
			&(u)-5.37109375d-2*sin(phi)*cos(q)*sin(3.d+0*theta)*cos(u)-2.44140&
			&625d-3*cos(5.d+0*p)*sin(5.d+0*phi)*sin(3.d+0*theta)*cos(u)+2.4414&
			&0625d-3*sin(5.d+0*p)*cos(5.d+0*phi)*sin(3.d+0*theta)*cos(u)-1.383&
			&4635416666666d-2*cos(3.d+0*p)*sin(3.d+0*phi)*sin(3.d+0*theta)*cos&
			&(u)+1.3834635416666666d-2*sin(3.d+0*p)*cos(3.d+0*phi)*sin(3.d+0*t&
			&heta)*cos(u)+5.37109375d-2*cos(p)*sin(phi)*sin(3.d+0*theta)*cos(u&
			&)-5.37109375d-2*sin(p)*cos(phi)*sin(3.d+0*theta)*cos(u)+4.8828125&
			&d-3*cos(5.d+0*phi)*sin(5.d+0*q)*sin(theta)*cos(u)-4.8828125d-3*si&
			&n(5.d+0*phi)*cos(5.d+0*q)*sin(theta)*cos(u)+5.37109375d-2*cos(3.d&
			&+0*phi)*sin(3.d+0*q)*sin(theta)*cos(u)-5.37109375d-2*sin(3.d+0*ph&
			&i)*cos(3.d+0*q)*sin(theta)*cos(u)+4.39453125d-1*cos(phi)*sin(q)*s&
			&in(theta)*cos(u)-4.39453125d-1*sin(phi)*cos(q)*sin(theta)*cos(u)+&
			&4.8828125d-3*cos(5.d+0*p)*sin(5.d+0*phi)*sin(theta)*cos(u)-4.8828&
			&125d-3*sin(5.d+0*p)*cos(5.d+0*phi)*sin(theta)*cos(u)+5.37109375d-&
			&2*cos(3.d+0*p)*sin(3.d+0*phi)*sin(theta)*cos(u)-5.37109375d-2*sin&
			&(3.d+0*p)*cos(3.d+0*phi)*sin(theta)*cos(u)+4.39453125d-1*cos(p)*s&
			&in(phi)*sin(theta)*cos(u)-4.39453125d-1*sin(p)*cos(phi)*sin(theta&
			&)*cos(u)
	ENDFUNCTION

	FUNCTION INT_Z5_LEG(phi,theta,u,v,p,q,a,b) RESULT(RES)
		REAL(DP),INTENT(IN)::phi,theta,u,v,p,q,a,b
		REAL(DP)::RES
!	INCLUDE "F1.F90"

	ENDFUNCTION

	FUNCTION MONOM_COEFFS(a,b1,c) RESULT(RES)
		REAL(DP),INTENT(IN)::a,b1,c(0:5)
		REAL(DP)::RES(0:5)
		RES(0) = 1.25d-1*(b1**2*((1.5d+1*c(5)*a+3.d+0*c(4))*b1**2+a*(a*((&
		&-7.d+1*c(5)*a)-3.d+1*c(4))-1.2d+1*c(3))-4.d+0*c(2))+a*(a*(a*(a*(6&
		&.3d+1*c(5)*a+3.5d+1*c(4))+2.d+1*c(3))+1.2d+1*c(2))+8.d+0*c(1))+8.&
		&d+0*c(0))
		RES(1) = 1.25d-1*(b1**2*(1.5d+1*c(5)*b1**2+a*((-2.100000000000000&
		&2d+2*c(5)*a)-6.d+1*c(4))-1.2d+1*c(3))+a*(a*(a*(3.15d+2*c(5)*a+1.3&
		&999999999999999d+2*c(4))+6.d+1*c(3))+2.4d+1*c(2))+8.d+0*c(1))
		RES(2) = 2.5d-1*(((-1.0500000000000001d+2*c(5)*a)-1.5d+1*c(4))*b1&
		&**2+a*(a*(3.15d+2*c(5)*a+1.0500000000000001d+2*c(4))+3.d+1*c(3))+&
		&6.d+0*c(2))
		RES(3) = 2.5d-1*((-3.5d+1*c(5)*b1**2)+a*(3.15d+2*c(5)*a+7.d+1*c(4&
		&))+1.d+1*c(3))
		RES(4) = 1.25d-1*(3.15d+2*c(5)*a+3.5d+1*c(4))
		RES(5) = 7.875d+0*c(5)
	ENDFUNCTION
	FUNCTION INT_COS_GAMMA_5(phi,theta,theta1,theta2,phi1,phi2) RESULT(RES)
			REAL(DP),INTENT(IN)::phi,theta,phi1,phi2,theta1,theta2
			REAL(DP)::RES(0:5)
			INCLUDE "./F_INT_0.F90"
			INCLUDE "./F_INT_1.F90"
			INCLUDE "./F_INT_2.F90"
			INCLUDE "./F_INT_3.F90"
			INCLUDE "./F_INT_4.F90"
			INCLUDE "./F_INT_5.F90"
	ENDFUNCTION

	FUNCTION INT_COS_GAMMA_5_1_0(phi,theta,theta1,theta2,phi1,phi2) RESULT(RES)
			REAL(DP),INTENT(IN)::phi,theta,phi1,phi2,theta1,theta2
			REAL(DP)::RES(0:5)
			INCLUDE "./F_INT_0_1_0.F90"
			INCLUDE "./F_INT_1_1_0.F90"
			INCLUDE "./F_INT_2_1_0.F90"
			INCLUDE "./F_INT_3_1_0.F90"
			INCLUDE "./F_INT_4_1_0.F90"
			INCLUDE "./F_INT_5_1_0.F90"
	ENDFUNCTION
	FUNCTION INT_COS_GAMMA_5_0_1(phi,theta,theta1,theta2,phi1,phi2) RESULT(RES)
			REAL(DP),INTENT(IN)::phi,theta,phi1,phi2,theta1,theta2
			REAL(DP)::RES(0:5)
			INCLUDE "./F_INT_0_0_1.F90"
			INCLUDE "./F_INT_1_0_1.F90"
			INCLUDE "./F_INT_2_0_1.F90"
			INCLUDE "./F_INT_3_0_1.F90"
			INCLUDE "./F_INT_4_0_1.F90"
			INCLUDE "./F_INT_5_0_1.F90"
	ENDFUNCTION
	FUNCTION INT_COS_G3(phi,theta,theta1,theta2,phi1,phi2) RESULT(RES)
			REAL(DP),INTENT(IN)::phi,theta,phi1,phi2,theta1,theta2
			REAL(DP)::RES(0:5)
			INCLUDE "./F_INT_C_1_0_0_0_1.F90"
			INCLUDE "./F_INT_C_2_0_0_0_1.F90"
			INCLUDE "./F_INT_C_3_0_0_0_1.F90"
			INCLUDE "./F_INT_C_4_0_0_0_1.F90"
			INCLUDE "./F_INT_C_5_0_0_0_1.F90"

	ENDFUNCTION

	FUNCTION TEST_INT_W(Np1,Nt1,theta,dphi) RESULT(RES)
			INTEGER,INTENT(IN)::Np1,Nt1
			REAL(DP),INTENT(IN)::theta,dphi
			REAL(DP)::RES(0:5)
			REAL(DP)::NT,NP,ST(1:50),CT(1:50),x(1:50),TT(0:50,0:50)
			INTEGER::I
			NT=Nt1
			NP=Np1
			ST(1)=SIN(theta)
			CT(1)=COS(theta)
			x(1)=dphi
			DO I=2,50
				ST(I)=ST(I-1)*ST(1)
				CT(I)=CT(I-1)*CT(1)
				x(I)=x(I-1)*dphi
			ENDDO
			INCLUDE "./test3.F90"
	ENDFUNCTION

	FUNCTION TEST_INT_P(Np1,Nt1,theta,dphi,s,q) RESULT(RES)
			INTEGER,INTENT(IN)::Np1,Nt1
			REAL(DP),INTENT(IN)::theta,dphi
			REAL(DP),INTENT(IN)::s,q
			REAL(DP)::RES(0:5)
			REAL(DP)::NT,NP,ST(1:50),CT(1:50),x(1:50),TT(0:50,0:50),UU(0:50)
			REAL(DP)::SS(0:5)
			INTEGER::I
			NT=Nt1
			NP=Np1
			ST(1)=SIN(theta)
			CT(1)=COS(theta)
			x(1)=dphi
			SS(0)=R_ONE
			SS(1)=R_ONE/(s*(s+R_TWO*q))
			DO I=2,50
				ST(I)=ST(I-1)*ST(1)
				CT(I)=CT(I-1)*CT(1)
				x(I)=x(I-1)*dphi
			ENDDO
			DO I=2,5
				SS(I)=SS(I-1)*SS(1)
			ENDDO
			INCLUDE "./testP_5.F90"
	ENDFUNCTION
	FUNCTION TEST_INT_P2(np,nt,theta,dphi,Tq) RESULT(RES)
			USE COEFFS_MODULE
			REAL(DP),INTENT(IN)::np,nt
			REAL(DP),INTENT(IN)::theta,dphi
			INTEGER,INTENT(IN)::Tq
			REAL(DP)::RES(0:3)
			REAL(DP)::ST(0:50),CT(0:50),x(1:50),TT(0:1000),WW(0:20)
			INTEGER::I
			ST(0)=R_ONE
			CT(0)=R_ONE
			ST(1)=SIN(theta)
			CT(1)=COS(theta)
			x(1)=dphi
			DO I=2,50
				ST(I)=ST(I-1)*ST(1)
				CT(I)=CT(I-1)*CT(1)
				x(I)=x(I-1)*dphi
			ENDDO
			TT=0
			WW=0 
			INCLUDE "./FUNCS_1_0_1_0.F90"
	ENDFUNCTION
END MODULE  Testing_Utilities

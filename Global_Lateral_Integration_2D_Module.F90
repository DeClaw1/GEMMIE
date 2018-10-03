!Formulas from ../Notes/lateral_integration.pdf
!File=Global_Lateral_Integration_Module.F90
!Author= Mikhail Kruglyakov
!Created=Mon 10 Sep 2018 02:07:37 PM CEST
MODULE	GLOBAL_LATERAL_INTEGRATION_2D_MODULE
	USE GLOBAL_LATERAL_INTEGRATION_1D_MODULE
	USE TESTING_UTILITITES
IMPLICIT NONE
	PRIVATE

	INTEGER,PARAMETER,PUBLIC::AS=1 
	INTEGER,PARAMETER,PUBLIC::AC=2
	INTEGER,PARAMETER,PUBLIC::AD0=3
	INTEGER,PARAMETER,PUBLIC::ADS=4
	INTEGER,PARAMETER,PUBLIC::ADC=5
	INTEGER,PARAMETER,PUBLIC::ADD0=6 
	INTEGER,PARAMETER,PUBLIC::ADDS=7
	INTEGER,PARAMETER,PUBLIC::ADDC=8

	INTEGER,PARAMETER,PUBLIC::BS=1  
	INTEGER,PARAMETER,PUBLIC::BC=2 
	INTEGER,PARAMETER,PUBLIC::B0=3 
	INTEGER,PARAMETER,PUBLIC::BDSS=4 
	INTEGER,PARAMETER,PUBLIC::BDSC=5
	INTEGER,PARAMETER,PUBLIC::BDS=6
	INTEGER,PARAMETER,PUBLIC::BDC=7
	INTEGER,PARAMETER,PUBLIC::BD0=8
	INTEGER,PARAMETER,PUBLIC::BDDSS=9
	INTEGER,PARAMETER,PUBLIC::BDDSC=10
	INTEGER,PARAMETER,PUBLIC::BDDS=11
	INTEGER,PARAMETER,PUBLIC::BDDC=12 
	INTEGER,PARAMETER,PUBLIC::BDD0=13


	PUBLIC:: COMPUTE_INTEGRALS_ALONG_PHI,	COMPUTE_DTHETA_INTEGRALS_ALONG_PHI
	PUBLIC:: COMPUTE_INTEGRALS_ALONG_THETA, COMPUTE_DPHI_INTEGRALS_ALONG_THETA
	PUBLIC:: COMPUTE_INTEGRALS_B,  COMPUTE_DERIV_THETA_INTEGRALS_B

	INTERFACE LOAD_CELL_TRIG_DATA
		MODULE PROCEDURE LOAD_CELL_TRIG_DATA_ANGL, LOAD_CELL_TRIG_DATA_TRIG
	ENDINTERFACE

	INTERFACE LOAD_RECV_TRIG_DATA
		MODULE PROCEDURE LOAD_RECV_TRIG_DATA_ANGL, LOAD_RECV_TRIG_DATA_TRIG
	ENDINTERFACE

	INTERFACE GET_INITAL_FOR_A
		MODULE PROCEDURE GET_INITAL_FOR_A_SETCELL, GET_INITAL_FOR_A_CELLRECV
	ENDINTERFACE

	INTERFACE GET_INITAL_FOR_B
		MODULE PROCEDURE GET_INITAL_FOR_B_SETCELL, GET_INITAL_FOR_B_CELLRECV
	ENDINTERFACE
	INTERFACE GET_INITAL_FOR_DTHETA_B
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_B_SETCELL, GET_INITAL_FOR_DTHETA_B_CELLRECV
	ENDINTERFACE
	CONTAINS	
!\eqref{calc_B}  (14)
	SUBROUTINE COMPUTE_INTEGRALS_B(N,phi,theta,phi1,phi2,theta1,theta2,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::phi,theta
			REAL(DP),INTENT(IN)::phi1,phi2,theta1,theta2
			REAL(DP),INTENT(INOUT)::RES(BS:BDD0,0:N)
			REAL(DP),DIMENSION(BS:BDD0)::VB0,VB1,VB2
			REAL(DP),DIMENSION(JS:JD0,2)::VJ0,VJ1,VJ2
			REAL(DP),DIMENSION(I0:IDC,2)::VI0,VI1,VI2
			REAL(DP)::z(2,2),P0(2,2),P1(2,2),P2(2,2)
			REAL(DP)::ct(2),st(2)
			REAL(DP)::a(2),b(2),c(2),w(2),s2(2),sc(2),sind(2)
			REAL(DP)::t
			TYPE(CELL_TRIG_DATA)::cell
			TYPE(RECV_TRIG_DATA)::recv
			INTEGER::I
			cell=LOAD_CELL_TRIG_DATA(theta1,theta2,phi1,phi2)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)

			w(1)=cell%CosPhi_1*recv%CosPhi+cell%SinPhi_1*recv%SinPhi
			w(2)=cell%CosPhi_2*recv%CosPhi+cell%SinPhi_2*recv%SinPhi
			b=w*recv%SinTheta
			ct=[cell%CosTheta_1,cell%CosTheta_2]
			st=[cell%SinTheta_1,cell%SinTheta_2]
			
			sind(1)=recv%SinPhi*cell%CosPhi_1-recv%CosPhi*cell%SinPhi_1
			sind(2)=recv%SinPhi*cell%CosPhi_2-recv%CosPhi*cell%SinPhi_2
			s2=[cell%SinTheta2_1,cell%SinTheta2_2]
			sc=[cell%SinTheta_1*cell%CosTheta_1,cell%SinTheta_2*cell%CosTheta_2]
			a=recv%CosTheta*[cell%CosTheta_1,cell%CosTheta_2]
			c=recv%SinTheta*[cell%SinTheta_1,cell%SinTheta_2]

			CALL GET_INITIAL_FOR_POLS(cell,recv,w,z,P0,P1)
			CALL GET_INITAL_FOR_INTEGRALS_ALONG_THETA(cell,recv,w,VJ0,VJ1)
			CALL GET_INITAL_FOR_INTEGRALS_ALONG_PHI(cell,recv,VI0,VI1)
			CALL GET_INITAL_FOR_B(cell,recv,VB0,VB1)
			RES(:,0)=VB0
			IF (N==0) RETURN
			RES(:,1)=VB1 
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(R_ONE+I)
				P2=GET_NEXT_POL(I,z,P1,P0)
				
				VJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,ct,st,t,VJ1,VJ0,P2)

				VI2=GET_NEXT_ALONG_PHI(I,a,c,VI1,VI0,sind,t,P2)
				VB2= GET_NEXT_B(I,recv,st,s2,sc,sind,VB1,VB0,VI2,VJ2)

				RES(:,I)=VB2
				VB0=VB1
				VB1=VB2
				P0=P1
				P1=P2
				VI0=VI1
				VI1=VI2
				VJ0=VJ1
				VJ1=VJ2
			ENDDO
	ENDSUBROUTINE
!\eqref{calc_der_theta_B}  (17)
	SUBROUTINE COMPUTE_DERIV_THETA_INTEGRALS_B(N,phi,theta,phi1,phi2,theta1,theta2,RES, RESI)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::phi,theta
			REAL(DP),INTENT(IN)::phi1,phi2,theta1,theta2
			REAL(DP),INTENT(INOUT)::RES(BS:BDD0,0:N)
			REAL(DP),OPTIONAL,INTENT(OUT)::RESI(I0:IDC,0:N)
			REAL(DP),DIMENSION(BS:BDD0)::VB0,VB1,VB2
			REAL(DP),DIMENSION(JS:JD0,2)::VJ0,VJ1,VJ2
			REAL(DP),DIMENSION(I0:IDC,2)::VI0,VI1,VI2
			REAL(DP),DIMENSION(BS:BDD0)::DVB0,DVB1,DVB2
			REAL(DP),DIMENSION(JS:JD0,2)::DVJ0,DVJ1,DVJ2
			REAL(DP),DIMENSION(I0:IDC,2,N)::ITMP
			REAL(DP),DIMENSION(I0:IDC,2)::DVI0,DVI1,DVI2
			REAL(DP)::z(2,2),P0(2,2),P1(2,2),P2(2,2)
			REAL(DP)::DP0(2,2),DP1(2,2),DP2(2,2)
			REAL(DP)::ct(2),st(2)
			REAL(DP)::dct(2,2),dst(2,2)
			REAL(DP)::a(2),b(2),c(2),w(2),s2(2),sc(2),sind(2)
			REAL(DP)::da(2),db(2),dc(2),dw(2),ds2(2),dsc(2),dsind(2,2)
			REAL(DP)::t,td
			TYPE(CELL_TRIG_DATA)::cell
			TYPE(RECV_TRIG_DATA)::recv
			INTEGER::I
			cell=LOAD_CELL_TRIG_DATA(theta1,theta2,phi1,phi2)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)

			w(1)=cell%CosPhi_1*recv%CosPhi+cell%SinPhi_1*recv%SinPhi
			w(2)=cell%CosPhi_2*recv%CosPhi+cell%SinPhi_2*recv%SinPhi

			b=w*recv%SinTheta
			ct=[cell%CosTheta_1,cell%CosTheta_2]
			st=[cell%SinTheta_1,cell%SinTheta_2]
			
			sind(1)=recv%SinPhi*cell%CosPhi_1-recv%CosPhi*cell%SinPhi_1
			sind(2)=recv%SinPhi*cell%CosPhi_2-recv%CosPhi*cell%SinPhi_2


			s2=[cell%SinTheta2_1,cell%SinTheta2_2]
			sc=[cell%SinTheta_1*cell%CosTheta_1,cell%SinTheta_2*cell%CosTheta_2]
			a=recv%CosTheta*[cell%CosTheta_1,cell%CosTheta_2]
			c=recv%SinTheta*[cell%SinTheta_1,cell%SinTheta_2]

			da=-recv%SinTheta*[cell%CosTheta_1,cell%CosTheta_2]


			db=recv%CosTheta*w
			dc=recv%CosTheta*[cell%SinTheta_1,cell%SinTheta_2]

			dsind(:,1)=sind*(da(1)+dc(1)*w)
			dsind(:,2)=sind*(da(2)+dc(2)*w)
			

			dct(1,:)=ct*(da+db(1)*st)
			dct(2,:)=ct*(da+db(2)*st)
			dst(1,:)=st*(da+db(1)*st)
			dst(2,:)=st*(da+db(2)*st)

			CALL GET_INITIAL_FOR_POLS(cell,recv,w,z,P0,P1)
			CALL GET_INITIAL_FOR_DER_POLS(DP0,DP1)

			CALL GET_INITAL_FOR_INTEGRALS_ALONG_THETA(cell,recv,w,VJ0,VJ1)
			CALL GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA(cell,recv,DVJ0,DVJ1)

			CALL GET_INITAL_FOR_INTEGRALS_ALONG_PHI(cell,recv,VI0,VI1)
			CALL GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI(cell,recv,DVI0,DVI1)

			CALL GET_INITAL_FOR_B(cell,recv,VB0,VB1)
			CALL GET_INITAL_FOR_DTHETA_B(cell,recv,DVB0,DVB1)
			RES(:,0)=DVB0
			IF (N==0) RETURN
			RES(:,1)=DVB1 
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				td=R_ONE-t
				P2=GET_NEXT_POL(I,z,P1,P0)
				DP2=GET_NEXT_DER_POL(I,P1,DP0)

				VJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,ct,st,t,VJ1,VJ0,P2)

				DVJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,dct,dst,td,DVJ1,DVJ0,DP2)
				
				CALL ADD_TERM_DERIV_INTEGATE_ALONG_THETA(I,&
						&-recv%SinTheta,db,VJ2,VJ1,DVJ2) 

				VI2=GET_NEXT_ALONG_PHI(I,a,c,VI1,VI0,sind,t,P2)
				DVI2=GET_NEXT_ALONG_PHI(I,a,c,DVI1,DVI0,dsind,td,DP2)
				CALL ADD_TERM_DTHETA_INTEGATE_ALONG_PHI(I,da,&
						&dc,VI2,VI1,VI0,DVI2) 

				VB2= GET_NEXT_B(I,recv,st,s2,sc,sind,VB1,VB0,VI2,VJ2)
				
				DVB2(BDSS:BDD0)=GET_NEXT_B_DERIVATIVES(I,recv,s2,sc,DVB1,DVB0,DVI2)
				CALL ADD_TERM_DERIV_THETA_B_DERIVATIVES(I,recv,VB2,DVB2)
				DVB2(BS:B0)=GET_NEXT_B_FUNCS(I,recv,st,sind,DVB2(BDSS:BDD0),DVB1,DVB0,DVI2,DVJ2)
				CALL ADD_TERM_DERIV_THETA_B_FUNCS(I,recv,VB2,VB1,DVB2)


				RES(:,I)=DVB2
				ITMP(:,:,I)=DVI2
				DVB0=DVB1
				DVB1=DVB2

				VB0=VB1
				VB1=VB2

				P0=P1
				P1=P2

				DP0=DP1
				DP1=DP2

				VI0=VI1
				VI1=VI2

				VJ0=VJ1
				VJ1=VJ2
				DVI0=DVI1
				DVI1=DVI2

				DVJ0=DVJ1
				DVJ1=DVJ2
			ENDDO
			IF (PRESENT(RESI)) RESI=ITMP(:,2,:)-ITMP(:,1,:)
	ENDSUBROUTINE
!\eqref{calc_B}  (14)
	FUNCTION GET_NEXT_B(N,recv,s,s2,sc,sind,Bin1,Bin2,VI,VJ) RESULT(Bout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::s(2),s2(2),sc(2),sind(2)
			REAL(DP),INTENT(IN)::VI(I0:IDC,2),VJ(JS:JD0,2)
			REAL(DP),INTENT(IN)::Bin1(BS:BDD0),Bin2(BS:BDD0)
			REAL(DP)::Bout(BS:BDD0)
			REAL(DP)::t,t1,t2,t3,t4
			REAL(DP)::s2I(2),scI(2),sindJ(2),sI(2)
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			t4=(R_ONE-t)*t3

			s2I=s2*VI(IDC,:)
			scI=sc*VI(ID0,:)
			sindJ=sind*VJ(JS,:)
			sI=s*VI(I0,:)

			Bout(BDS:BD0)=GET_NEXT_DER_POL(N,Bin1(BS:B0),Bin2(BDS:BD0))
			Bout(BDDSS:BDD0)=GET_NEXT_DER2_POL(N,Bin1(BDSS:BD0),Bin2(BDDSS:BDD0))

			Bout(BDSC)=recv%CosTheta*Bout(BDDS)*t2-Bin1(BDDSC)*t4+(s2I(2)-s2I(1))*t1
			Bout(BDSS)=Bout(BD0)*t2+Bin1(BDD0)*t4-Bin1(BDDSS)*t4-recv%CosTheta*Bout(BDDC)*t2-(scI(2)-scI(1))*t1
			Bout(BS)=recv%CosTheta*Bout(BDSC)*t2+recv%SinTheta*Bout(BDSS)*t2-&
					&Bin1(BDS)*t3-(sindJ(2)-sindJ(1))*t1
			Bout(B0)=(R_TWO-t)*(recv%CosTheta*Bin1(BC)+recv%SinTheta*Bin1(BS))-(R_ONE-t)*Bin2(B0)
			Bout(BC)=recv%CosTheta*Bout(BD0)*t2-Bin1(BDC)*t3+(sI(2)-sI(1))*t1
	ENDFUNCTION
	FUNCTION GET_NEXT_B_DERIVATIVES(N,recv,s2,sc,Bin1,Bin2,VI) RESULT(Bout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::s2(2),sc(2)
			REAL(DP),INTENT(IN)::VI(I0:IDC,2)
			REAL(DP),INTENT(IN)::Bin1(BS:BDD0),Bin2(BS:BDD0)
			REAL(DP)::Bout(BDSS:BDD0)
			REAL(DP)::t,t1,t2,t3,t4
			REAL(DP)::s2I(2),scI(2)
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			t4=(R_ONE-t)*t3

			s2I=s2*VI(IDC,:)
			scI=sc*VI(ID0,:)

			Bout(BDS:BD0)=GET_NEXT_DER_POL(N,Bin1(BS:B0),Bin2(BDS:BD0))
			Bout(BDDSS:BDD0)=GET_NEXT_DER2_POL(N,Bin1(BDSS:BD0),Bin2(BDDSS:BDD0))

			Bout(BDSC)=recv%CosTheta*Bout(BDDS)*t2-Bin1(BDDSC)*t4+(s2I(2)-s2I(1))*t1
			Bout(BDSS)=Bout(BD0)*t2+Bin1(BDD0)*t4-Bin1(BDDSS)*t4-&
					&recv%CosTheta*Bout(BDDC)*t2-(scI(2)-scI(1))*t1
	ENDFUNCTION
	FUNCTION GET_NEXT_B_FUNCS(N,recv,s,sind,Bin0,Bin1,Bin2,VI,VJ) RESULT(Bout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::s(2),sind(2)
			REAL(DP),INTENT(IN)::VI(I0:IDC,2),VJ(JS:JD0,2)
			REAL(DP),INTENT(IN)::Bin0(BDSS:BDD0),Bin1(BS:BDD0),Bin2(BS:BDD0)
			REAL(DP)::Bout(BS:B0)
			REAL(DP)::t,t1,t2,t3,t4
			REAL(DP)::sindJ(2),sI(2)
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			t4=(R_ONE-t)*t3

			sindJ=sind*VJ(JS,:)
			sI=s*VI(I0,:)

			Bout(BS)=recv%CosTheta*Bin0(BDSC)*t2+recv%SinTheta*Bin0(BDSS)*t2-&
					&Bin1(BDS)*t3-(sindJ(2)-sindJ(1))*t1
			Bout(B0)=(R_TWO-t)*(recv%CosTheta*Bin1(BC)+recv%SinTheta*Bin1(BS))-(R_ONE-t)*Bin2(B0)
			Bout(BC)=recv%CosTheta*Bin0(BD0)*t2-Bin1(BDC)*t3+(sI(2)-sI(1))*t1
	ENDFUNCTION
!\eqref{calc_der_theta_B}  (17)
	SUBROUTINE ADD_TERM_DERIV_THETA_B_DERIVATIVES(N,recv,VB2,DBout) 
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),DIMENSION(BS:BDD0),INTENT(IN)::VB2
			REAL(DP),INTENT(INOUT)::DBout(BS:BDD0)
			REAL(DP)::t,t1
			t1=R_ONE-R_ONE/(N+R_ONE)
			DBout(BDSC)=DBout(BDSC)-recv%SinTheta*VB2(BDDS)*t1
			DBout(BDSS)=DBout(BDSS)+recv%SinTheta*VB2(BDDC)*t1
	ENDSUBROUTINE
	SUBROUTINE ADD_TERM_DERIV_THETA_B_FUNCS(N,recv,VB2,VB1,DBout) 
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),DIMENSION(BS:BDD0),INTENT(IN)::VB1,VB2
			REAL(DP),INTENT(INOUT)::DBout(BS:BDD0)
			REAL(DP)::t,t1
			t=R_ONE/N
			t1=R_ONE-R_ONE/(N+R_ONE)
			DBout(BS)=DBout(BS)+(-recv%SinTheta*VB2(BDSC)+recv%CosTheta*VB2(BDSS))*t1
			DBout(B0)=DBout(B0)+(R_TWO-t)*(-recv%SinTheta*VB1(BC)+recv%CosTheta*VB1(BS))
			DBout(BC)=DBout(BC)-recv%SinTheta*VB2(BD0)*t1
	ENDSUBROUTINE


	SUBROUTINE GET_INITAL_FOR_A_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(AS:ADDC),V1(AS:ADDC)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_A(cell,recv,V0,V1)
	ENDSUBROUTINE
!\eqref{def_A, initial_A0, initial_A1}  (20), , 
	SUBROUTINE GET_INITAL_FOR_A_CELLRECV(cell,recv,V0,V1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::V0(AS:ADDC),V1(AS:ADDC)
			ASSOCIATE(	sp=>cell%SinPhi_1, sq=>cell%SinPhi_2,&
					&cp=>cell%CosPhi_1, cq=>cell%CosPhi_2,&
					&su=>cell%SinTheta_1,	sv=>cell%SinTheta_2,&
					&cu=>cell%CosTheta_1,	cv=>cell%CosTheta_2,&
					&sp2=>cell%SinPhi2_1, sq2=>cell%SinPhi2_2,&
					&cp2=>cell%CosPhi2_1, cq2=>cell%CosPhi2_2,&
					&su2=>cell%SinTheta2_1, sv2=>cell%SinTheta2_2,&
					&cu2=>cell%CosTheta2_1, cv2=>cell%CosTheta2_2,&
					&cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
					&stheta=>recv%SinTheta,ctheta=>recv%CosTheta,&
					&cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
					&stheta2=>recv%SinTheta2,ctheta2=>recv%CosTheta2,&
					&u=>cell%Theta_1,v=>cell%Theta_2,&
					&p=>cell%Phi_1,q=>cell%Phi_2,&
					&phi=>recv%Phi,theta=>recv%Theta&
				&)
				INCLUDE "initial_A.F90"
			END ASSOCIATE
	ENDSUBROUTINE
	SUBROUTINE GET_INITAL_FOR_B_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_B(cell,recv,V0,V1)
	ENDSUBROUTINE
!\eqref{def_B, initial_B0, initial_B1}  (11), , 
	SUBROUTINE GET_INITAL_FOR_B_CELLRECV(cell,recv,V0,V1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
			ASSOCIATE(	sp=>cell%SinPhi_1, sq=>cell%SinPhi_2,&
					&cp=>cell%CosPhi_1, cq=>cell%CosPhi_2,&
					&su=>cell%SinTheta_1,	sv=>cell%SinTheta_2,&
					&cu=>cell%CosTheta_1,	cv=>cell%CosTheta_2,&
					&sp2=>cell%SinPhi2_1, sq2=>cell%SinPhi2_2,&
					&cp2=>cell%CosPhi2_1, cq2=>cell%CosPhi2_2,&
					&su2=>cell%SinTheta2_1, sv2=>cell%SinTheta2_2,&
					&cu2=>cell%CosTheta2_1, cv2=>cell%CosTheta2_2,&
					&cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
					&stheta=>recv%SinTheta,ctheta=>recv%CosTheta,&
					&cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
					&stheta2=>recv%SinTheta2,ctheta2=>recv%CosTheta2,&
					&u=>cell%Theta_1,v=>cell%Theta_2,&
					&p=>cell%Phi_1,q=>cell%Phi_2,&
					&phi=>recv%Phi,theta=>recv%Theta&
				&)
				INCLUDE "initial_B.F90"
			END ASSOCIATE
	ENDSUBROUTINE

	SUBROUTINE GET_INITAL_FOR_DTHETA_B_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_DTHETA_B(cell,recv,V0,V1)
	ENDSUBROUTINE
!\eqref{def_B, initial_B0, initial_B1}  (11), , 
	SUBROUTINE GET_INITAL_FOR_DTHETA_B_CELLRECV(cell,recv,V0,V1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
			ASSOCIATE(	sp=>cell%SinPhi_1, sq=>cell%SinPhi_2,&
					&cp=>cell%CosPhi_1, cq=>cell%CosPhi_2,&
					&su=>cell%SinTheta_1,	sv=>cell%SinTheta_2,&
					&cu=>cell%CosTheta_1,	cv=>cell%CosTheta_2,&
					&sp2=>cell%SinPhi2_1, sq2=>cell%SinPhi2_2,&
					&cp2=>cell%CosPhi2_1, cq2=>cell%CosPhi2_2,&
					&su2=>cell%SinTheta2_1, sv2=>cell%SinTheta2_2,&
					&cu2=>cell%CosTheta2_1, cv2=>cell%CosTheta2_2,&
					&cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
					&stheta=>recv%SinTheta,ctheta=>recv%CosTheta,&
					&cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
					&stheta2=>recv%SinTheta2,ctheta2=>recv%CosTheta2,&
					&u=>cell%Theta_1,v=>cell%Theta_2,&
					&p=>cell%Phi_1,q=>cell%Phi_2,&
					&phi=>recv%Phi,theta=>recv%Theta&
				&)
				INCLUDE "initial_der_theta_1_B.F90"
			END ASSOCIATE
	ENDSUBROUTINE
	FUNCTION LOAD_CELL_TRIG_DATA_TRIG(u,v,p,q,su,sv,cu,cv,sp,sq,cp,cq) RESULT (CELL)
		REAL(DP),INTENT(IN)::u,v,p,q
		REAL(DP),INTENT(IN)::sp,sq,cp,cq
		REAL(DP),INTENT(IN)::su,sv,cu,cv
		TYPE(CELL_TRIG_DATA)::CELL

		CELL%Theta_1=u
		CELL%Theta_2=v
		CELL%Phi_1=p
		CELL%Phi_2=q

		CELL%SinTheta_1=su
		CELL%SinTheta_2=sv
		CELL%CosTheta_1=cu
		CELL%CosTheta_2=cv

		CELL%SinPhi_1=sp
		CELL%SinPhi_2=sq
		CELL%CosPhi_1=cp
		CELL%CosPhi_2=cq

		CELL%SinTheta2_1=su*su
		CELL%SinTheta2_2=sv*sv
		CELL%CosTheta2_1=cu*cu
		CELL%CosTheta2_2=cv*cv


		CELL%SinPhi2_1=sp*sp
		CELL%SinPhi2_2=sq*sq
		CELL%CosPhi2_1=cp*cp
		CELL%CosPhi2_2=cq*cq
	ENDFUNCTION
	FUNCTION LOAD_CELL_TRIG_DATA_ANGL(u,v,p,q) RESULT (CELL)
		REAL(DP),INTENT(IN)::u,v,p,q
		TYPE(CELL_TRIG_DATA)::CELL

		CELL%Theta_1=u
		CELL%Theta_2=v
		CELL%Phi_1=p
		CELL%Phi_2=q

		CELL%SinTheta_1=SIN(u)
		CELL%SinTheta_2=SIN(v)
		CELL%CosTheta_1=COS(u)
		CELL%CosTheta_2=COS(v)


		CELL%SinPhi_1=SIN(p)
		CELL%SinPhi_2=SIN(q)
		CELL%CosPhi_1=COS(p)
		CELL%CosPhi_2=COS(q)

		CELL%SinTheta2_1=CELL%SinTheta_1**R_TWO
		CELL%SinTheta2_2=CELL%SinTheta_2**R_TWO
		CELL%CosTheta2_1=CELL%CosTheta_1**R_TWO
		CELL%CosTheta2_2=CELL%CosTheta_2**R_TWO
						
						
		CELL%SinPhi2_1=  CELL%SinPhi_1**R_TWO
		CELL%SinPhi2_2=  CELL%SinPhi_2**R_TWO
		CELL%CosPhi2_1=  CELL%CosPhi_1**R_TWO
		CELL%CosPhi2_2=  CELL%CosPhi_2**R_TWO
	ENDFUNCTION
	FUNCTION LOAD_RECV_TRIG_DATA_TRIG(phi,theta,sphi,cphi,stheta,ctheta) RESULT (RECV)
		REAL(DP),INTENT(IN)::phi
		REAL(DP),INTENT(IN)::theta
		REAL(DP),INTENT(IN)::sphi,cphi
		REAL(DP),INTENT(IN)::stheta,ctheta
		TYPE(RECV_TRIG_DATA)::RECV

		recv%Phi=phi
		recv%theta=theta
		recv%SinPhi=	sphi	
		recv%CosPhi=	cphi	
		recv%SinTheta=	stheta
		recv%CosTheta=	ctheta
		recv%SinPhi2=	recv%SinPhi**R_TWO	
		recv%CosPhi2=	recv%CosPhi**R_TWO	
		recv%SinTheta2= recv%SinTheta**R_TWO	
		recv%CosTheta2= recv%CosTheta**R_TWO	
	ENDFUNCTION

	FUNCTION LOAD_RECV_TRIG_DATA_ANGL(phi,theta) RESULT (RECV)
		REAL(DP),INTENT(IN)::phi
		REAL(DP),INTENT(IN)::theta
		TYPE(RECV_TRIG_DATA)::RECV
		recv%Phi=phi
		recv%theta=theta
		recv%SinPhi=SIN(phi)	
		recv%CosPhi=COS(phi)	
		recv%SinTheta=SIN(theta)
		recv%CosTheta=COS(theta)
		recv%SinPhi2=	recv%SinPhi**R_TWO	
		recv%CosPhi2=	recv%CosPhi**R_TWO	
		recv%SinTheta2= recv%SinTheta**R_TWO	
		recv%CosTheta2= recv%CosTheta**R_TWO	
	ENDFUNCTION
END MODULE  GLOBAL_LATERAL_INTEGRATION_2D_MODULE

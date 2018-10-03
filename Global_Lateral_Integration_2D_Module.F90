!Formulas from ../Notes/lateral_integration.pdf
!File=Global_Lateral_Integration_Module.F90
!Author= Mikhail Kruglyakov
!Created=Mon 10 Sep 2018 02:07:37 PM CEST
MODULE	GLOBAL_LATERAL_INTEGRATION_2D_MODULE
	USE GLOBAL_LATERAL_INTEGRATION_1D_MODULE
	USE LEGENDRE_POLYNOMIALS_MODULE
	USE DATA_TYPES_MODULE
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

	PUBLIC::COMPUTE_DERIV_THETA_INTEGRALS_AB
	PUBLIC:: COMPUTE_INTEGRALS_B,  COMPUTE_DERIV_THETA_INTEGRALS_B !\eqref{calc_B, calc_der_theta_B}  (14), (17)
	PUBLIC:: COMPUTE_INTEGRALS_A,  COMPUTE_DERIV_THETA_INTEGRALS_A !\eqref{calc_A, calc_der_theta_A}  (21), (24)


	INTERFACE GET_INITAL_FOR_A !\eqref{initial_A_0,initial_A_1}  (22), (23)
		MODULE PROCEDURE GET_INITAL_FOR_A_SETCELL, GET_INITAL_FOR_A_CELLRECV
	ENDINTERFACE

	INTERFACE GET_INITAL_FOR_B !\eqref{initial_B_0, initial_B_1}  (15), (16)
		MODULE PROCEDURE GET_INITAL_FOR_B_SETCELL, GET_INITAL_FOR_B_CELLRECV
	ENDINTERFACE

	INTERFACE GET_INITAL_FOR_DTHETA_B !\eqref{initial_der_1_theta_B_0, initial_der_1_theta_B_1}  (18), (19)
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_B_SETCELL, GET_INITAL_FOR_DTHETA_B_CELLRECV
	ENDINTERFACE

	INTERFACE GET_INITAL_FOR_DTHETA_A !\eqref{initial_der_1_theta_A_0, initial_der_1_theta_A_1}  (25), (26)
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_A_SETCELL, GET_INITAL_FOR_DTHETA_A_CELLRECV
	ENDINTERFACE
	INTERFACE COMPUTE_DERIV_THETA_INTEGRALS_A
		MODULE PROCEDURE COMPUTE_DERIV_THETA_INTEGRALS_A_ANG
		MODULE PROCEDURE COMPUTE_DERIV_THETA_INTEGRALS_A_CR
	ENDINTERFACE

	INTERFACE COMPUTE_DERIV_THETA_INTEGRALS_B
		MODULE PROCEDURE COMPUTE_DERIV_THETA_INTEGRALS_B_ANG
		MODULE PROCEDURE COMPUTE_DERIV_THETA_INTEGRALS_B_CR
	ENDINTERFACE
	CONTAINS

!\eqref{calc_A,calc_B,calc_der_1_theta_A,calc_der_1_theta_B}
	SUBROUTINE COMPUTE_DERIV_THETA_INTEGRALS_AB(N,recv,cell,RESA,RESB) 
			INTEGER(LINT),INTENT(IN)::N
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::RESA(AS:ADDC,0:N)
			REAL(DP),INTENT(INOUT)::RESB(BS:BDD0,0:N)

			REAL(DP),DIMENSION(BS:BDD0)::VB0,VB1,VB2
			REAL(DP),DIMENSION(BS:BDD0)::DVB0,DVB1,DVB2

			REAL(DP),DIMENSION(AS:ADDC)::VA0,VA1,VA2
			REAL(DP),DIMENSION(AS:ADDC)::DVA0,DVA1,DVA2

			REAL(DP),DIMENSION(JS:JD0,2)::VJ0,VJ1,VJ2
			REAL(DP),DIMENSION(I0:IDC,2)::VI0,VI1,VI2


			REAL(DP),DIMENSION(JS:JD0,2)::DVJ0,DVJ1,DVJ2
			REAL(DP),DIMENSION(I0:IDC,2)::DVI0,DVI1,DVI2
			REAL(DP)::z(2,2),P0(2,2),P1(2,2),P2(2,2)
			REAL(DP)::DP0(2,2),DP1(2,2),DP2(2,2)
			REAL(DP)::ct(2),st(2)
			REAL(DP)::dct(2,2),dst(2,2)
			REAL(DP)::a(2),b(2),c(2),w(2),s2(2),sc(2),sind(2)
			REAL(DP)::da(2),db(2),dc(2),dw(2),ds2(2),dsc(2),dsind(2,2)
			REAL(DP)::t,td
			INTEGER::I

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

			CALL GET_INITAL_FOR_A(cell,recv,VA0,VA1)
			CALL GET_INITAL_FOR_DTHETA_A(cell,recv,DVA0,DVA1)
			RESA(:,0)=DVA0
			RESB(:,0)=DVB0
			IF (N==0) RETURN
			RESB(:,1)=DVB1 
			RESA(:,1)=DVA1 
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				td=R_ONE-t

				P2=GET_NEXT_POL(I,z,P1,P0)
				DP2=GET_NEXT_DER_POL(I,P1,DP0)
				CALL UPDATE_REC(P2,P1,P0)
				CALL UPDATE_REC(DP2,DP1,DP0)

				VJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,ct,st,t,VJ1,VJ0,P2)
				DVJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,dct,dst,td,DVJ1,DVJ0,DP2)
				CALL ADD_TERM_DERIV_INTEGATE_ALONG_THETA(I,&
						&-recv%SinTheta,db,VJ2,VJ1,DVJ2) 
				CALL UPDATE_REC(VJ2,VJ1,VJ0)
				CALL UPDATE_REC(DVJ2,DVJ1,DVJ0)

				VI2=GET_NEXT_ALONG_PHI(I,a,c,VI1,VI0,sind,t,P2)
				DVI2=GET_NEXT_ALONG_PHI(I,a,c,DVI1,DVI0,dsind,td,DP2)
				CALL ADD_TERM_DTHETA_INTEGATE_ALONG_PHI(I,da,&
						&dc,VI2,VI1,VI0,DVI2) 
				CALL UPDATE_REC(VI2,VI1,VI0)
				CALL UPDATE_REC(DVI2,DVI1,DVI0)

				VB2= GET_NEXT_B(I,recv,st,s2,sc,sind,VB1,VB0,VI2,VJ2)
				DVB2(BDSS:BDD0)=GET_NEXT_B_DERIVATIVES(I,recv,s2,sc,DVB1,DVB0,DVI2)
				CALL ADD_TERM_DERIV_THETA_B_DERIVATIVES(I,recv,VB2,DVB2)
				DVB2(BS:B0)=GET_NEXT_B_FUNCS(I,recv,st,sind,DVB2(BDSS:BDD0),DVB1,DVB0,DVI2,DVJ2)
				CALL ADD_TERM_DERIV_THETA_B_FUNCS(I,recv,VB2,VB1,DVB2)
				CALL UPDATE_REC(VB2,VB1,VB0)
				CALL UPDATE_REC(DVB2,DVB1,DVB0)

				VA2= GET_NEXT_A(I,recv,ct,st,sind,VA1,VA0,VI2,VJ2)
				DVA2(AD0:ADDC)=GET_NEXT_A_DERIVATIVES(I,recv,sind,DVA1,DVA0,DVJ2)
				CALL ADD_TERM_DERIV_THETA_A_DERIVATIVES(I,recv,VA2,DVA2)
				DVA2(AS:AC)=GET_NEXT_A_FUNCS(I,recv,ct,st,DVA2(AD0:ADDC),DVA1,DVI2)
				CALL ADD_TERM_DERIV_THETA_A_FUNCS(I,recv,VA2,DVA2)

				CALL UPDATE_REC(VA2,VA1,VA0)
				CALL UPDATE_REC(DVA2,DVA1,DVA0)
				RESB(:,I)=DVB2
				RESA(:,I)=DVA2

			ENDDO
	ENDSUBROUTINE
!\eqref{calc_A}  (21)
	SUBROUTINE COMPUTE_INTEGRALS_A(N,phi,theta,phi1,phi2,theta1,theta2,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::phi,theta
			REAL(DP),INTENT(IN)::phi1,phi2,theta1,theta2
			REAL(DP),INTENT(INOUT)::RES(AS:ADDC,0:N)
			REAL(DP),DIMENSION(AS:ADDC)::VA0,VA1,VA2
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
			CALL GET_INITAL_FOR_A(cell,recv,VA0,VA1)
			RES(:,0)=VA0
			IF (N==0) RETURN
			RES(:,1)=VA1 
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(R_ONE+I)
				P2=GET_NEXT_POL(I,z,P1,P0)
				
				VJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,ct,st,t,VJ1,VJ0,P2)

				VI2=GET_NEXT_ALONG_PHI(I,a,c,VI1,VI0,sind,t,P2)
				VA2= GET_NEXT_A(I,recv,ct,st,sind,VA1,VA0,VI2,VJ2)

				RES(:,I)=VA2
				VA0=VA1
				VA1=VA2
				P0=P1
				P1=P2
				VI0=VI1
				VI1=VI2
				VJ0=VJ1
				VJ1=VJ2
			ENDDO
	ENDSUBROUTINE
!\eqref{calc_der_theta_A}  (24)
	SUBROUTINE COMPUTE_DERIV_THETA_INTEGRALS_A_ANG(N,phi,theta,phi1,phi2,theta1,theta2,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::phi,theta
			REAL(DP),INTENT(IN)::phi1,phi2,theta1,theta2
			REAL(DP),INTENT(INOUT)::RES(AS:ADDC,0:N)
			TYPE(CELL_TRIG_DATA)::cell
			TYPE(RECV_TRIG_DATA)::recv
			cell=LOAD_CELL_TRIG_DATA(theta1,theta2,phi1,phi2)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL COMPUTE_DERIV_THETA_INTEGRALS_A(N,recv,cell,RES)

	ENDSUBROUTINE
	SUBROUTINE COMPUTE_DERIV_THETA_INTEGRALS_A_CR(N,recv,cell,RES)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::RES(AS:ADDC,0:N)
			REAL(DP),DIMENSION(AS:ADDC)::VA0,VA1,VA2
			REAL(DP),DIMENSION(JS:JD0,2)::VJ0,VJ1,VJ2
			REAL(DP),DIMENSION(I0:IDC,2)::VI0,VI1,VI2
			REAL(DP),DIMENSION(AS:ADDC)::DVA0,DVA1,DVA2
			REAL(DP),DIMENSION(JS:JD0,2)::DVJ0,DVJ1,DVJ2
			REAL(DP),DIMENSION(I0:IDC,2)::DVI0,DVI1,DVI2
			REAL(DP)::z(2,2),P0(2,2),P1(2,2),P2(2,2)
			REAL(DP)::DP0(2,2),DP1(2,2),DP2(2,2)
			REAL(DP)::ct(2),st(2)
			REAL(DP)::dct(2,2),dst(2,2)
			REAL(DP)::a(2),b(2),c(2),w(2),s2(2),sc(2),sind(2)
			REAL(DP)::da(2),db(2),dc(2),dw(2),ds2(2),dsc(2),dsind(2,2)
			REAL(DP)::t,td
			INTEGER::I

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

			CALL GET_INITAL_FOR_A(cell,recv,VA0,VA1)
			CALL GET_INITAL_FOR_DTHETA_A(cell,recv,DVA0,DVA1)
			RES(:,0)=DVA0
			IF (N==0) RETURN
			RES(:,1)=DVA1 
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

				
				DVA2(AD0:ADDC)=GET_NEXT_A_DERIVATIVES(I,recv,sind,DVA1,DVA0,DVJ2)
				CALL ADD_TERM_DERIV_THETA_A_DERIVATIVES(I,recv,VA2,DVA2)
				DVA2(AS:AC)=GET_NEXT_A_FUNCS(I,recv,ct,st,DVA2(AD0:ADDC),DVA1,DVI2)
				CALL ADD_TERM_DERIV_THETA_A_FUNCS(I,recv,VA2,DVA2)
				RES(:,I)=DVA2
				DVA0=DVA1
				DVA1=DVA2

				VA0=VA1
				VA1=VA2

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
	ENDSUBROUTINE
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
	SUBROUTINE COMPUTE_DERIV_THETA_INTEGRALS_B_ANG(N,phi,theta,phi1,phi2,theta1,theta2,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::phi,theta
			REAL(DP),INTENT(IN)::phi1,phi2,theta1,theta2
			REAL(DP),INTENT(INOUT)::RES(BS:BDD0,0:N)
			TYPE(CELL_TRIG_DATA)::cell
			TYPE(RECV_TRIG_DATA)::recv
			cell=LOAD_CELL_TRIG_DATA(theta1,theta2,phi1,phi2)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL COMPUTE_DERIV_THETA_INTEGRALS_B(N,recv,cell,RES)
	ENDSUBROUTINE
	SUBROUTINE COMPUTE_DERIV_THETA_INTEGRALS_B_CR(N,recv,cell,RES)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::RES(BS:BDD0,0:N)

			REAL(DP),DIMENSION(BS:BDD0)::VB0,VB1,VB2
			REAL(DP),DIMENSION(JS:JD0,2)::VJ0,VJ1,VJ2
			REAL(DP),DIMENSION(I0:IDC,2)::VI0,VI1,VI2
			REAL(DP),DIMENSION(BS:BDD0)::DVB0,DVB1,DVB2
			REAL(DP),DIMENSION(JS:JD0,2)::DVJ0,DVJ1,DVJ2
			REAL(DP),DIMENSION(I0:IDC,2)::DVI0,DVI1,DVI2
			REAL(DP)::z(2,2),P0(2,2),P1(2,2),P2(2,2)
			REAL(DP)::DP0(2,2),DP1(2,2),DP2(2,2)
			REAL(DP)::ct(2),st(2)
			REAL(DP)::dct(2,2),dst(2,2)
			REAL(DP)::a(2),b(2),c(2),w(2),s2(2),sc(2),sind(2)
			REAL(DP)::da(2),db(2),dc(2),dw(2),ds2(2),dsc(2),dsind(2,2)
			REAL(DP)::t,td
			INTEGER::I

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
				CALL UPDATE_REC(P2,P1,P0)
				CALL UPDATE_REC(DP2,DP1,DP0)

				VJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,ct,st,t,VJ1,VJ0,P2)
				DVJ2= GET_NEXT_ALONG_THETA(I,recv%CosTheta,&
						&b,dct,dst,td,DVJ1,DVJ0,DP2)
				CALL ADD_TERM_DERIV_INTEGATE_ALONG_THETA(I,&
						&-recv%SinTheta,db,VJ2,VJ1,DVJ2) 
				CALL UPDATE_REC(VJ2,VJ1,VJ0)
				CALL UPDATE_REC(DVJ2,DVJ1,DVJ0)

				VI2=GET_NEXT_ALONG_PHI(I,a,c,VI1,VI0,sind,t,P2)
				DVI2=GET_NEXT_ALONG_PHI(I,a,c,DVI1,DVI0,dsind,td,DP2)
				CALL ADD_TERM_DTHETA_INTEGATE_ALONG_PHI(I,da,&
						&dc,VI2,VI1,VI0,DVI2) 
				CALL UPDATE_REC(VI2,VI1,VI0)
				CALL UPDATE_REC(DVI2,DVI1,DVI0)

				VB2= GET_NEXT_B(I,recv,st,s2,sc,sind,VB1,VB0,VI2,VJ2)
				DVB2(BDSS:BDD0)=GET_NEXT_B_DERIVATIVES(I,recv,s2,sc,DVB1,DVB0,DVI2)
				CALL ADD_TERM_DERIV_THETA_B_DERIVATIVES(I,recv,VB2,DVB2)
				DVB2(BS:B0)=GET_NEXT_B_FUNCS(I,recv,st,sind,DVB2(BDSS:BDD0),DVB1,DVB0,DVI2,DVJ2)
				CALL ADD_TERM_DERIV_THETA_B_FUNCS(I,recv,VB2,VB1,DVB2)
				CALL UPDATE_REC(VB2,VB1,VB0)
				CALL UPDATE_REC(DVB2,DVB1,DVB0)

				RES(:,I)=DVB2

			ENDDO
	ENDSUBROUTINE
!-------------------------------------------------------------------------------------------!
!\eqref{calc_A}  (21)
	FUNCTION GET_NEXT_A(N,recv,ct,st,sind,Ain1,Ain2,VI,VJ) RESULT(Aout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::ct(2),st(2),sind(2)
			REAL(DP),INTENT(IN)::VI(I0:IDC,2),VJ(JS:JD0,2)
			REAL(DP),INTENT(IN)::Ain1(AS:ADDC),Ain2(AS:ADDC)
			REAL(DP)::Aout(AS:ADDC)

			Aout(AD0:ADDC)=GET_NEXT_A_DERIVATIVES(N,recv,sind,Ain1,Ain2,VJ)
			Aout(AS:AC)=GET_NEXT_A_FUNCS(N,recv,ct,st,Aout(AD0:ADDC),Ain1,VI)
	ENDFUNCTION
	FUNCTION GET_NEXT_A_DERIVATIVES(N,recv,sind,Ain1,Ain2,VJ) RESULT(Aout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::sind(2)
			REAL(DP),INTENT(IN)::VJ(JS:JD0,2)
			REAL(DP),INTENT(IN)::Ain1(AS:ADDC),Ain2(AS:ADDC)
			REAL(DP)::Aout(AD0:ADDC)
			REAL(DP)::t,t1,t2,t3,t4
			REAL(DP)::stI(2),ctI(2),sindJ(2)
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			t4=(R_ONE-t)**R_TWO

			sindJ=sind*VJ(JD0,:)

			Aout(ADD0:ADDC)=GET_NEXT_DER2_POL(N,Ain1(AD0:ADC),Ain2(ADD0:ADDC))
			Aout(ADS:ADC)=GET_NEXT_DER_POL(N,Ain1(AS:AC),Ain2(ADS:ADC))
			Aout(AD0)=recv%SinTheta*Aout(ADDS)+recv%CosTheta*Aout(ADDC)-&
					&Ain1(ADD0)*t4-(sindJ(2)-sindJ(1))*t
	ENDFUNCTION
	FUNCTION GET_NEXT_A_FUNCS(N,recv,ct,st,Ain0,Ain1,VI) RESULT(Aout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::ct(2),st(2)
			REAL(DP),INTENT(IN)::VI(I0:IDC,2)
			REAL(DP),INTENT(IN)::Ain0(AD0:ADDC),Ain1(AS:ADDC)
			REAL(DP)::Aout(AS:AC)
			REAL(DP)::t,t1,t2,t3,t4
			REAL(DP)::stI(2),ctI(2),sindJ(2)
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			t4=(R_ONE-t)**R_TWO

			ctI=ct*VI(I0,:)
			stI=st*VI(IC,:)

			Aout(AS)=recv%SinTheta*Ain0(AD0)*t2-Ain1(ADS)*t3-(ctI(2)-ctI(1))*t1
			Aout(AC)=recv%CosTheta*Ain0(AD0)*t2-Ain1(ADC)*t3+(stI(2)-stI(1))*t1
	ENDFUNCTION
!-------------------------------------------------------------------------------------------!
!\eqref{calc_der_theta_A}  (24)
	SUBROUTINE ADD_TERM_DERIV_THETA_A_DERIVATIVES(N,recv,VA2,DAout) 
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),DIMENSION(AS:ADDC),INTENT(IN)::VA2
			REAL(DP),INTENT(INOUT)::DAout(AS:ADDC)
			DAout(AD0)=DAout(AD0)+recv%CosTheta*VA2(ADDS)-&
					&recv%SinTheta*VA2(ADDC)
	ENDSUBROUTINE
	SUBROUTINE ADD_TERM_DERIV_THETA_A_FUNCS(N,recv,VA2,DAout) 
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),DIMENSION(AS:ADDC),INTENT(IN)::VA2
			REAL(DP),INTENT(INOUT)::DAout(AS:ADDC)
			REAL(DP)::t,t1,t2
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			DAout(AS)=DAout(AS)+recv%CosTheta*VA2(AD0)*t2
			DAout(AC)=DAout(AC)-recv%SinTheta*VA2(AD0)*t2
	ENDSUBROUTINE

!-------------------------------------------------------------------------------------------!
!\eqref{calc_B}  (14)
	FUNCTION GET_NEXT_B(N,recv,s,s2,sc,sind,Bin1,Bin2,VI,VJ) RESULT(Bout)
			INTEGER(LINT),INTENT(IN)::N
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::s(2),s2(2),sc(2),sind(2)
			REAL(DP),INTENT(IN)::VI(I0:IDC,2),VJ(JS:JD0,2)
			REAL(DP),INTENT(IN)::Bin1(BS:BDD0),Bin2(BS:BDD0)
			REAL(DP)::Bout(BS:BDD0)
			Bout(BDSS:BDD0)=GET_NEXT_B_DERIVATIVES(N,recv,s2,sc,Bin1,Bin2,VI)
			Bout(BS:B0)=GET_NEXT_B_FUNCS(N,recv,s,sind,Bout(BDSS:BDD0),Bin1,Bin2,VI,VJ)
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
!-------------------------------------------------------------------------------------------!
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

!-------------------------------------------------------------------------------------------!
!\eqref{initial_A_0, initial_A_1}  (22), (23)
	SUBROUTINE GET_INITAL_FOR_A_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(AS:ADDC),V1(AS:ADDC)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_A(cell,recv,V0,V1)
	ENDSUBROUTINE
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
!-------------------------------------------------------------------------------------------!
!\eqref{initial_der_1_theta_A_0, initial_der_1_theta_A_1}  (25), (26)
	SUBROUTINE GET_INITAL_FOR_DTHETA_A_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(AS:ADDC),V1(AS:ADDC)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_DTHETA_A(cell,recv,V0,V1)
	ENDSUBROUTINE
	SUBROUTINE GET_INITAL_FOR_DTHETA_A_CELLRECV(cell,recv,V0,V1)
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
				INCLUDE "initial_der_theta_1_A.F90"
			END ASSOCIATE
	ENDSUBROUTINE
!-------------------------------------------------------------------------------------------!
!\eqref{initial_B_0, initial_B_1}  (15), (16)
	SUBROUTINE GET_INITAL_FOR_B_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_B(cell,recv,V0,V1)
	ENDSUBROUTINE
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

!-------------------------------------------------------------------------------------------!
!\eqref{initial_der_1_theta_B_0, initial_der_1_theta_B_1}  (18), (19)
	SUBROUTINE GET_INITAL_FOR_DTHETA_B_SETCELL(phi,theta,u,v,p,q,V0,V1,cell,recv)
			REAL(DP),INTENT(IN)::u,v,p,q,phi,theta
			REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
			TYPE(CELL_TRIG_DATA),INTENT(OUT)::cell
			TYPE(RECV_TRIG_DATA),INTENT(OUT)::recv
			cell=LOAD_CELL_TRIG_DATA(u,v,p,q)
			recv=LOAD_RECV_TRIG_DATA(phi,theta)
			CALL GET_INITAL_FOR_DTHETA_B(cell,recv,V0,V1)
	ENDSUBROUTINE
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
!-------------------------------------------------------------------------------------------!
END MODULE  GLOBAL_LATERAL_INTEGRATION_2D_MODULE

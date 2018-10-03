!Formulas from ../Notes/lateral_integration.pdf
!Author=Mikhail Kruglyakov
!Created=Wed 26 Sep 2018 04:48:18 PM CEST
MODULE  GLOBAL_LATERAL_INTEGRATION_1D_MODULE
	USE DATA_TYPES_MODULE
	USE LEGENDRE_POLYNOMIALS_MODULE
	IMPLICIT NONE
	PRIVATE
	INTEGER,PARAMETER,PUBLIC::I0=1 
	INTEGER,PARAMETER,PUBLIC::IC=2 
	INTEGER,PARAMETER,PUBLIC::ID0=3	
	INTEGER,PARAMETER,PUBLIC::IDC=4	

	INTEGER,PARAMETER,PUBLIC::JS=1 
	INTEGER,PARAMETER,PUBLIC::JC=2 
	INTEGER,PARAMETER,PUBLIC::J0=3
	INTEGER,PARAMETER,PUBLIC::JDS=4	
	INTEGER,PARAMETER,PUBLIC::JDC=5	
	INTEGER,PARAMETER,PUBLIC::JD0=6

	INTERFACE GET_INITAL_FOR_INTEGRALS_ALONG_THETA !\eqref{initial_J}  (34)
		MODULE PROCEDURE GET_INITAL_ALONG_THETA_SINGLE
		MODULE PROCEDURE GET_INITAL_ALONG_THETA_DOUBLE
	ENDINTERFACE

	INTERFACE GET_INITAL_FOR_INTEGRALS_ALONG_PHI !\eqref{initial_I}  (29)
		MODULE PROCEDURE GET_INITAL_ALONG_PHI_SINGLE
		MODULE PROCEDURE GET_INITAL_ALONG_PHI_DOUBLE
	ENDINTERFACE
	INTERFACE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI !\eqref{initial_der_1_theta_I}  (31)
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI_SINGLE
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI_DOUBLE
	ENDINTERFACE
	INTERFACE GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA !\eqref{initial_der_1_phi_J}  (36)
		MODULE PROCEDURE GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA_SINGLE
		MODULE PROCEDURE GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA_DOUBLE
	ENDINTERFACE
	INTERFACE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA !\eqref{initial_der_1_theta_J}  (37)
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA_SINGLE
		MODULE PROCEDURE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA_DOUBLE
	ENDINTERFACE

	INTERFACE ADD_TERM_DTHETA_INTEGATE_ALONG_PHI!\eqref{calc_der_nu_I}  (30)
		MODULE PROCEDURE ADD_TERM_DTHETA_INTEGATE_ALONG_PHI_SC 
		MODULE PROCEDURE ADD_TERM_DTHETA_INTEGATE_ALONG_PHI_VEC 
	ENDINTERFACE

	INTERFACE ADD_TERM_DERIV_INTEGATE_ALONG_THETA!\eqref{calc_der_nu_J}  (35)
		MODULE PROCEDURE ADD_TERM_DERIV_INTEGATE_ALONG_THETA_SC 
		MODULE PROCEDURE ADD_TERM_DERIV_INTEGATE_ALONG_THETA_VEC 
	ENDINTERFACE
	
	INTERFACE GET_NEXT_ALONG_PHI !\eqref{calc_I}  (28)
		MODULE PROCEDURE GET_NEXT_ALONG_PHI_SC
		MODULE PROCEDURE GET_NEXT_ALONG_PHI_VEC1
		MODULE PROCEDURE GET_NEXT_ALONG_PHI_VEC2
	ENDINTERFACE

	INTERFACE GET_NEXT_ALONG_THETA !\eqref{calc_J}  (33)
		MODULE PROCEDURE GET_NEXT_ALONG_THETA_SC
		MODULE PROCEDURE GET_NEXT_ALONG_THETA_VEC1
		MODULE PROCEDURE GET_NEXT_ALONG_THETA_VEC2
	ENDINTERFACE

	PUBLIC:: GET_INITAL_FOR_INTEGRALS_ALONG_THETA !\eqref{initial_J}  (34)
	PUBLIC:: GET_INITAL_FOR_INTEGRALS_ALONG_PHI !\eqref{initial_I}  (29)
	PUBLIC:: GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI !\eqref{initial_der_1_theta_I}  (31)
	PUBLIC:: GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA !\eqref{initial_der_1_phi_J}  (36)
	PUBLIC:: GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA !\eqref{initial_der_1_theta_J}  (37)
	PUBLIC:: ADD_TERM_DTHETA_INTEGATE_ALONG_PHI!\eqref{calc_der_nu_I}  (30)
	PUBLIC:: ADD_TERM_DERIV_INTEGATE_ALONG_THETA!\eqref{calc_der_nu_J}  (35)
	PUBLIC:: GET_NEXT_ALONG_PHI !\eqref{calc_I}  (28)
	PUBLIC:: GET_NEXT_ALONG_THETA !\eqref{calc_J}  (33)
	PUBLIC:: COMPUTE_INTEGRALS_ALONG_PHI,	COMPUTE_DTHETA_INTEGRALS_ALONG_PHI !\eqref{calc_I,calc_der_nu_I}  (28), (30)
	PUBLIC:: COMPUTE_INTEGRALS_ALONG_THETA, COMPUTE_DPHI_INTEGRALS_ALONG_THETA !\eqref{calc_J,calc_der_nu_J}  (33), (35)
	CONTAINS	

!\eqref{def_I, calc_I}  (27), (28)
	SUBROUTINE COMPUTE_INTEGRALS_ALONG_PHI(N,a,b,p,q,phi,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a,b,p,q,phi
			REAL(DP),INTENT(INOUT)::RES(I0:IDC,0:N)
			REAL(DP),DIMENSION(I0:IDC)::V0,V1,V2
			REAL(DP)::z(2),P0(2),P1(2),P2(2),s(2),t
			INTEGER::I
			CALL GET_INITIAL_FOR_POLS(a,b,p,q,phi,z,s,P0,P1)
			CALL GET_INITAL_FOR_INTEGRALS_ALONG_PHI(a,b,p,q,phi,V0,V1)
			RES(:,0)=V0(I0:IDC)
			IF (N==0) RETURN
			RES(:,1)=V1(I0:IDC)
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				P2=GET_NEXT_POL(I,z,P1,P0)
				V2=GET_NEXT_ALONG_PHI(I,a,b,V1,V0,s,t,P2)
				RES(:,I)=V2
				V0=V1
				V1=V2
				P0=P1
				P1=P2
			ENDDO
	ENDSUBROUTINE
!\eqref{calc_der_nu_I}  (30)
	SUBROUTINE COMPUTE_DTHETA_INTEGRALS_ALONG_PHI(N,theta,theta1,p,q,phi,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::theta,theta1,p,q,phi
			REAL(DP),INTENT(INOUT)::RES(I0:IDC,0:N)
			REAL(DP),DIMENSION(I0:IDC)::V0,V1,V2
			REAL(DP),DIMENSION(I0:IDC)::DV0,DV1,DV2
			REAL(DP)::a,b,da,db
			REAL(DP)::z(2),P0(2),P1(2),P2(2),s(2)
			REAL(DP)::DP0(2),DP1(2),DP2(2),ds(2)
			REAL(DP)::t,td
			INTEGER::I
			a=COS(theta)*COS(theta1)
			b=SIN(theta)*SIN(theta1)
			da=-SIN(theta)*COS(theta1)
			db=COS(theta)*SIN(theta1)
			CALL GET_INITIAL_FOR_POLS(a,b,p,q,phi,z,s,P0,P1)
			ds(1)=s(1)*(da+db*COS(phi-p))
			ds(2)=s(2)*(da+db*COS(phi-q))
			CALL GET_INITIAL_FOR_DER_POLS(DP0,DP1)
			CALL GET_INITAL_FOR_INTEGRALS_ALONG_PHI(a,b,p,q,phi,V0,V1)
			CALL GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI(theta,theta1,p,q,phi,DV0,DV1)
			RES(:,0)=DV0
			IF (N==0) RETURN
			RES(:,1)=DV1
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				td=R_ONE-t
				P2=GET_NEXT_POL(I,z,P1,P0)
				DP2=GET_NEXT_DER_POL(I,P1,DP0)
				V2=GET_NEXT_ALONG_PHI(I,a,b,V1,V0,s,t,P2)
				DV2=GET_NEXT_ALONG_PHI(I,a,b,DV1,DV0,ds,td,DP2)
				CALL ADD_TERM_DTHETA_INTEGATE_ALONG_PHI(I,da,db,V2,V1,V0,DV2) 
				RES(:,I)=DV2
				DV0=DV1
				DV1=DV2
				V0=V1
				V1=V2
				P0=P1
				P1=P2
				DP0=DP1
				DP1=DP2
			ENDDO
	ENDSUBROUTINE
!\eqref{def_J, calc_J}  (32), (33)
	SUBROUTINE COMPUTE_INTEGRALS_ALONG_THETA(N,a,b,u,v,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a,b,u,v
			REAL(DP),INTENT(INOUT)::RES(JS:JD0,0:N)
			REAL(DP),DIMENSION(JS:JD0)::V0,V1,V2
			REAL(DP),DIMENSION(2)::z,ct,st,P0,P1,P2
			REAL(DP)::t,td
			INTEGER::I
			CALL GET_INITIAL_FOR_POLS(a,b,u,v,z,ct,st,P0,P1)
			CALL GET_INITAL_FOR_INTEGRALS_ALONG_THETA(a,b,u,v,V0,V1)
			RES(:,0)=V0
			IF (N==0) RETURN
			RES(:,1)=V1 
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				P2=GET_NEXT_POL(I,z,P1,P0)
				V2=GET_NEXT_ALONG_THETA(I,a,b,ct,st,t,V1,V0,P2)
				RES(:,I)=V2
				V0=V1
				V1=V2
				P0=P1
				P1=P2
			ENDDO
	ENDSUBROUTINE

!\eqref{calc_der_nu_J}  (35)
	SUBROUTINE COMPUTE_DPHI_INTEGRALS_ALONG_THETA(N,theta,phi1,u,v,phi,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::theta,phi1,u,v,phi
			REAL(DP),INTENT(INOUT)::RES(JS:JD0,0:N)
			REAL(DP),DIMENSION(JS:JD0)::V0,V1,V2
			REAL(DP),DIMENSION(JS:JD0)::DV0,DV1,DV2
			REAL(DP)::a,b,da,db,ct(2),st(2),dct(2),dst(2)
			REAL(DP)::z(2),P0(2),P1(2),P2(2),s(2)
			REAL(DP)::DP0(2),DP1(2),DP2(2),ds(2)
			REAL(DP)::t,td
			INTEGER::I
			a=COS(theta)
			b=SIN(theta)*COS(phi-phi1)
			da=0
			db=-SIN(theta)*SIN(phi-phi1)
			CALL GET_INITIAL_FOR_POLS(a,b,u,v,z,ct,st,P0,P1)
			CALL GET_INITIAL_FOR_DER_POLS(DP0,DP1)
			dct=ct*st*db
			dst=st*st*db

			CALL GET_INITAL_FOR_INTEGRALS_ALONG_THETA(a,b,u,v,V0,V1)
			CALL GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA(theta,phi1,phi,u,v,DV0,DV1)
			RES(:,0)=DV0
			IF (N==0) RETURN
			RES(:,1)=DV1
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				td=R_ONE-t
				P2=GET_NEXT_POL(I,z,P1,P0)
				DP2=GET_NEXT_DER_POL(I,P1,DP0)
				V2=GET_NEXT_ALONG_THETA(I,a,b,ct,st,t,V1,V0,P2)
				DV2=GET_NEXT_ALONG_THETA(I,a,b,dct,dst,td,DV1,DV0,DP2)
				CALL ADD_TERM_DERIV_INTEGATE_ALONG_THETA(I,da,db,V2,V1,DV2) 
				RES(:,I)=DV2
				DV0=DV1
				DV1=DV2
				V0=V1
				V1=V2
				P0=P1
				P1=P2
				DP0=DP1
				DP1=DP2
			ENDDO
	ENDSUBROUTINE

!\eqref{calc_der_nu_J}  (35)
	SUBROUTINE COMPUTE_DTHETA_INTEGRALS_ALONG_THETA(N,theta,phi1,u,v,phi,RES)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::theta,phi1,u,v,phi
			REAL(DP),INTENT(INOUT)::RES(JS:JD0,0:N)
			REAL(DP),DIMENSION(JS:JD0)::V0,V1,V2
			REAL(DP),DIMENSION(JS:JD0)::DV0,DV1,DV2
			REAL(DP)::a,b,da,db,ct(2),st(2),dct(2),dst(2)
			REAL(DP)::z(2),P0(2),P1(2),P2(2),s(2)
			REAL(DP)::DP0(2),DP1(2),DP2(2),ds(2)
			REAL(DP)::t,td
			INTEGER::I
			a=COS(theta)
			b=SIN(theta)*COS(phi-phi1)
			da=-SIN(theta)
			db=COS(theta)*COS(phi-phi1)
			CALL GET_INITIAL_FOR_POLS(a,b,u,v,z,ct,st,P0,P1)
			CALL GET_INITIAL_FOR_DER_POLS(DP0,DP1)
			dct=ct*(da*ct+db*st)
			dst=st*(da*ct+db*st)

			CALL GET_INITAL_FOR_INTEGRALS_ALONG_THETA(a,b,u,v,V0,V1)
			CALL GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA(theta,phi1,phi,u,v,DV0,DV1)
			RES(:,0)=DV0
			IF (N==0) RETURN
			RES(:,1)=DV1
			IF (N==1) RETURN
			DO I=2,N
				t=R_ONE/(I+R_ONE)
				td=R_ONE-t
				P2=GET_NEXT_POL(I,z,P1,P0)
				DP2=GET_NEXT_DER_POL(I,P1,DP0)
				V2=GET_NEXT_ALONG_THETA(I,a,b,ct,st,t,V1,V0,P2)
				DV2=GET_NEXT_ALONG_THETA(I,a,b,dct,dst,td,DV1,DV0,DP2)
				CALL ADD_TERM_DERIV_INTEGATE_ALONG_THETA(I,da,db,V2,V1,DV2) 
				RES(:,I)=DV2
				DV0=DV1
				DV1=DV2
				V0=V1
				V1=V2
				P0=P1
				P1=P2
				DP0=DP1
				DP1=DP2
			ENDDO
	ENDSUBROUTINE
!---------------------------------------------------------------------------------!
!\eqref{calc_I}  (28)
	FUNCTION GET_NEXT_ALONG_PHI_SC(N,a,b,Vin1,Vin2,s,tscale,P) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a,b,s(2),tscale
			REAL(DP),INTENT(IN)::Vin1(I0:IDC),Vin2(I0:IDC),P(2)
			REAL(DP)::Vout(I0:IDC)
			REAL(DP)::t,t1,t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			Vout(ID0:IDC)=GET_NEXT_DER_POL(N,Vin1(I0:IC),Vin2(ID0:IDC))
			Vout(I0)=(R_TWO-t)*(a*Vin1(I0)+b*Vin1(IC))-(R_ONE-t)*Vin2(I0)
			Vout(IC)=a*Vout(IDC)*t2+b*Vout(ID0)*t2-Vin1(IDC)*t3&
					&-((s(2)*P(2)-s(1)*P(1)))*tscale
	ENDFUNCTION
	FUNCTION GET_NEXT_ALONG_PHI_VEC1(N,a,b,Vin1,Vin2,s,tscale,P) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a(2),b(2),s(2),tscale
			REAL(DP),INTENT(IN)::Vin1(I0:IDC,2),Vin2(I0:IDC,2),P(2,2)
			REAL(DP)::Vout(I0:IDC,2)
			REAL(DP)::t,t1,t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			Vout(ID0:IDC,:)=GET_NEXT_DER_POL(N,Vin1(I0:IC,:),Vin2(ID0:IDC,:))
			Vout(I0,:)=(R_TWO-t)*(a*Vin1(I0,:)+b*Vin1(IC,:))-(R_ONE-t)*Vin2(I0,:)
			Vout(IC,:)=a*Vout(IDC,:)*t2+b*Vout(ID0,:)*t2-Vin1(IDC,:)*t3&
					&-((s(2)*P(2,:)-s(1)*P(1,:)))*tscale
	ENDFUNCTION
	FUNCTION GET_NEXT_ALONG_PHI_VEC2(N,a,b,Vin1,Vin2,s,tscale,P) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a(2),b(2),s(2,2),tscale
			REAL(DP),INTENT(IN)::Vin1(I0:IDC,2),Vin2(I0:IDC,2),P(2,2)
			REAL(DP)::Vout(I0:IDC,2)
			REAL(DP)::t,t1,t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+R_ONE)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			Vout(ID0:IDC,:)=GET_NEXT_DER_POL(N,Vin1(I0:IC,:),Vin2(ID0:IDC,:))

			Vout(I0,:)=(R_TWO-t)*(a*Vin1(I0,:)+b*Vin1(IC,:))-(R_ONE-t)*Vin2(I0,:)
			Vout(IC,:)=a*Vout(IDC,:)*t2+b*Vout(ID0,:)*t2-Vin1(IDC,:)*t3&
					&-((s(2,:)*P(2,:)-s(1,:)*P(1,:)))*tscale
	ENDFUNCTION
!---------------------------------------------------------------------------------!
!\eqref{calc_der_nu_I}  (30)
	SUBROUTINE ADD_TERM_DTHETA_INTEGATE_ALONG_PHI_SC(N,da,db,V2,V1,V0,DVout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::da,db
			REAL(DP),DIMENSION(I0:IDC),INTENT(IN)::V2,V1,V0
			REAL(DP),INTENT(INOUT)::DVout(I0:IDC)
			REAL(DP)::t,t1,t2
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			DVout(I0)=DVout(I0)+(R_TWO-t)*(da*V1(I0)+db*V1(IC))
			DVout(IC)=DVout(IC)+(da*V2(IDC)+db*V2(ID0))*t2
	ENDSUBROUTINE

	SUBROUTINE ADD_TERM_DTHETA_INTEGATE_ALONG_PHI_VEC(N,da,db,V2,V1,V0,DVout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::da(2),db(2)
			REAL(DP),DIMENSION(I0:IDC,2),INTENT(IN)::V2,V1,V0
			REAL(DP),INTENT(INOUT)::DVout(I0:IDC,2)
			REAL(DP)::t,t1,t2
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			DVout(I0,:)=DVout(I0,:)+(R_TWO-t)*(da*V1(I0,:)+db*V1(IC,:))
			DVout(IC,:)=DVout(IC,:)+(da*V2(IDC,:)+db*V2(ID0,:))*t2
	ENDSUBROUTINE
!---------------------------------------------------------------------------------!
!\eqref{calc_J}  (33)
	FUNCTION GET_NEXT_ALONG_THETA_SC(N,a,b,ct,st,tscale,Vin1,Vin2,P) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a,b,tscale
			REAL(DP),INTENT(IN)::Vin1(JS:JD0),Vin2(JS:JD0)
			REAL(DP),INTENT(IN)::ct(2),st(2),P(2)
			REAL(DP)::Vout(JS:JD0)
			REAL(DP)::t,t1,sP(2),cP(2),t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			Vout(JDS:JD0)=GET_NEXT_DER_POL(N,Vin1(JS:J0),Vin2(JDS:JD0))
			sP=st*P
			cP=ct*P
			Vout(JS)=b*Vout(JD0)*t2-Vin1(JDS)*t3-(cP(2)-cP(1))*tscale
			Vout(JC)=a*Vout(JD0)*t2-Vin1(JDC)*t3+(sP(2)-sP(1))*tscale
			Vout(J0)=(R_TWO-t)*(a*Vin1(JC)+b*Vin1(JS))-(R_ONE-t)*Vin2(J0)
	ENDFUNCTION

	FUNCTION GET_NEXT_ALONG_THETA_VEC1(N,a,b,ct,st,tscale,Vin1,Vin2,P) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a,b(2),tscale
			REAL(DP),INTENT(IN)::Vin1(JS:JD0,2),Vin2(JS:JD0,2)
			REAL(DP),INTENT(IN)::ct(2),st(2),P(2,2)
			REAL(DP)::Vout(JS:JD0,2)
			REAL(DP)::t,t1,sP(2,2),cP(2,2),t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			Vout(JDS:JD0,:)=GET_NEXT_DER_POL(N,Vin1(JS:J0,:),Vin2(JDS:JD0,:))
			sP(:,1)=st*P(1,:)
			cP(:,1)=ct*P(1,:)
			sP(:,2)=st*P(2,:)
			cP(:,2)=ct*P(2,:)
			Vout(JS,:)=b*Vout(JD0,:)*t2-Vin1(JDS,:)*t3-(cP(2,:)-cP(1,:))*tscale
			Vout(JC,:)=a*Vout(JD0,:)*t2-Vin1(JDC,:)*t3+(sP(2,:)-sP(1,:))*tscale
			Vout(J0,:)=(R_TWO-t)*(a*Vin1(JC,:)+b*Vin1(JS,:))-(R_ONE-t)*Vin2(J0,:)
	ENDFUNCTION
	FUNCTION GET_NEXT_ALONG_THETA_VEC2(N,a,b,ct,st,tscale,Vin1,Vin2,P) RESULT(Vout)
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::a,b(2),tscale
			REAL(DP),INTENT(IN)::Vin1(JS:JD0,2),Vin2(JS:JD0,2)
			REAL(DP),INTENT(IN)::ct(2,2),st(2,2),P(2,2)
			REAL(DP)::Vout(JS:JD0,2)
			REAL(DP)::t,t1,sP(2,2),cP(2,2),t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			Vout(JDS:JD0,:)=GET_NEXT_DER_POL(N,Vin1(JS:J0,:),Vin2(JDS:JD0,:))
			sP(:,1)=st(1,:)*P(1,:)
			cP(:,1)=ct(1,:)*P(1,:)

			sP(:,2)=st(2,:)*P(2,:)
			cP(:,2)=ct(2,:)*P(2,:)

			Vout(JS,:)=b*Vout(JD0,:)*t2-Vin1(JDS,:)*t3-(cP(2,:)-cP(1,:))*tscale
			Vout(JC,:)=a*Vout(JD0,:)*t2-Vin1(JDC,:)*t3+(sP(2,:)-sP(1,:))*tscale
			Vout(J0,:)=(R_TWO-t)*(a*Vin1(JC,:)+b*Vin1(JS,:))-(R_ONE-t)*Vin2(J0,:)
	ENDFUNCTION
!---------------------------------------------------------------------------------!
!\eqref{calc_der_nu_J}  (35)
	SUBROUTINE ADD_TERM_DERIV_INTEGATE_ALONG_THETA_SC(N,da,db,V2,V1,DVout) 
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::da,db
			REAL(DP),INTENT(IN)::V2(JS:JD0),V1(JS:JD0)
			REAL(DP),INTENT(INOUT)::DVout(JS:JD0)
			REAL(DP)::t,t1,t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			DVout(JS)=DVout(JS)+(db*V2(JD0))*t2
			DVout(JC)=DVout(JC)+(da*V2(JD0))*t2
			DVout(J0)=DVout(J0)+(R_TWO-t)*(da*V1(JC)+db*V1(JS))
	ENDSUBROUTINE
	SUBROUTINE ADD_TERM_DERIV_INTEGATE_ALONG_THETA_VEC(N,da,db,V2,V1,DVout) 
			INTEGER(LINT),INTENT(IN)::N
			REAL(DP),INTENT(IN)::da,db(2)
			REAL(DP),INTENT(IN)::V2(JS:JD0,2),V1(JS:JD0,2)
			REAL(DP),INTENT(INOUT)::DVout(JS:JD0,2)
			REAL(DP)::t,t1,t2,t3
			t=R_ONE/N
			t1=R_ONE/(N+1)
			t2=R_ONE-t1
			t3=R_ONE-R_TWO*t1
			DVout(JS,:)=DVout(JS,:)+(db*V2(JD0,:))*t2
			DVout(JC,:)=DVout(JC,:)+(da*V2(JD0,:))*t2
			DVout(J0,:)=DVout(J0,:)+(R_TWO-t)*(da*V1(JC,:)+db*V1(JS,:))
	ENDSUBROUTINE


!---------------------------------------------------------------------------------!
!\eqref{def_I,initial_I}  (27), (29)
	SUBROUTINE GET_INITAL_ALONG_PHI_SINGLE(a,b,p,q,phi,V0,V1)
			REAL(DP),INTENT(IN)::a,b,p,q,phi
			REAL(DP),INTENT(INOUT)::V0(I0:IDC),V1(I0:IDC)
			REAL(DP)::sp,sq,cp,cq,cphi,sphi
			REAL(DP)::sp2,sq2,cp2,cq2,cphi2,sphi2
			sp=SIN(p)
			sq=SIN(q)
			cp=COS(p)
			cq=COS(q)
			cphi=COS(phi)
			sphi=SIN(phi)
			sp2=sp**R_TWO
			sq2=sq**R_TWO
			cp2=cp**R_TWO
			cq2=cq**R_TWO
			sphi2=sphi**R_TWO
			cphi2=cphi**R_TWO
			INCLUDE "initial_I.F90"
			
	ENDSUBROUTINE
	SUBROUTINE GET_INITAL_ALONG_PHI_DOUBLE(cell,recv,VI0,VI1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::VI0(I0:IDC,2),VI1(I0:IDC,2)
			REAL(DP)::a,b
			ASSOCIATE( sp=>cell%SinPhi_1, sq=>cell%SinPhi_2,&
				   &cp=>cell%CosPhi_1, cq=>cell%CosPhi_2,&
				   &sp2=>cell%SinPhi2_1, sq2=>cell%SinPhi2_2,&
				   &cp2=>cell%CosPhi2_1, cq2=>cell%CosPhi2_2,&
				   &cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
				   &cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
				   &p=>cell%Phi_1,q=>cell%Phi_2,&
				   &phi=>recv%Phi,theta=>recv%Theta&
				&)
				ASSOCIATE(V0=>VI0(:,1),V1=>VI1(:,1))
					a=recv%CosTheta*cell%CosTheta_1
					b=recv%SinTheta*cell%SinTheta_1
					INCLUDE "initial_I.F90"
				ENDASSOCIATE
				ASSOCIATE(V0=>VI0(:,2),V1=>VI1(:,2))
					a=recv%CosTheta*cell%CosTheta_2
					b=recv%SinTheta*cell%SinTheta_2
					INCLUDE "initial_I.F90"
				ENDASSOCIATE
			ENDASSOCIATE

	ENDSUBROUTINE
!---------------------------------------------------------------------------------!
!\eqref{initial_der_1_theta_I}  (31)
	SUBROUTINE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI_SINGLE(theta,theta1,p,q,phi,V0,V1)
			REAL(DP),INTENT(IN)::theta,theta1,p,q,phi
			REAL(DP),INTENT(INOUT)::V0(I0:IDC),V1(I0:IDC)
			REAL(DP)::sp,sq,cp,cq,cphi,sphi
			REAL(DP)::sp2,sq2,cp2,cq2,cphi2,sphi2
			REAL(DP)::su,su2,cu,cu2,stheta,ctheta,stheta2,ctheta2
			sp=SIN(p)
			sq=SIN(q)
			cp=COS(p)
			cq=COS(q)
			cphi=COS(phi)
			sphi=SIN(phi)
			sp2=sp**R_TWO
			sq2=sq**R_TWO
			cp2=cp**R_TWO
			cq2=cq**R_TWO
			sphi2=sphi**R_TWO
			cphi2=cphi**R_TWO
			su=SIN(theta1)
			cu=COS(theta1)
			su2=su**R_TWO
			cu2=cu**R_TWO
			stheta=SIN(theta)
			ctheta=COS(theta)
			stheta2=stheta**R_TWO
			ctheta2=ctheta**R_TWO
			INCLUDE "initial_der_1_I.F90"
			
	ENDSUBROUTINE
	SUBROUTINE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_PHI_DOUBLE(cell,recv,VI0,VI1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::VI0(I0:IDC,2),VI1(I0:IDC,2)
			REAL(DP)::a,b
			ASSOCIATE( sp=>cell%SinPhi_1, sq=>cell%SinPhi_2,&
				   &cp=>cell%CosPhi_1, cq=>cell%CosPhi_2,&
				   &sp2=>cell%SinPhi2_1, sq2=>cell%SinPhi2_2,&
				   &cp2=>cell%CosPhi2_1, cq2=>cell%CosPhi2_2,&
				   &cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
				   &cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
				   &p=>cell%Phi_1,q=>cell%Phi_2,&
				   &phi=>recv%Phi, theta=>recv%Theta,&
				   &ctheta=>recv%CosTheta,stheta=>recv%SinTheta,&
				   &ctheta2=>recv%CosTheta2,stheta2=>recv%SinTheta2&
				&)
				ASSOCIATE(V0=>VI0(:,1),V1=>VI1(:,1),&
					&cu=>cell%CosTheta_1,su=>cell%SinTheta_1,&
					&cu2=>cell%CosTheta2_1,su2=>cell%SinTheta2_1)
					INCLUDE "initial_der_1_I.F90"
				ENDASSOCIATE
				ASSOCIATE(V0=>VI0(:,2),V1=>VI1(:,2),&
					&cu=>cell%CosTheta_2,su=>cell%SinTheta_2,&
					&cu2=>cell%CosTheta2_2,su2=>cell%SinTheta2_2)
					INCLUDE "initial_der_1_I.F90"
				ENDASSOCIATE
			ENDASSOCIATE

	ENDSUBROUTINE
!---------------------------------------------------------------------------------!
!\eqref{initial_der_1_phi_J}  (36)
	SUBROUTINE GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA_SINGLE(theta,p,phi,u,v,V0,V1)
			REAL(DP),INTENT(IN)::theta,p,u,v,phi
			REAL(DP),INTENT(INOUT)::V0(JS:JD0),V1(JS:JD0)
			REAL(DP)::sp,cp,cphi,sphi
			REAL(DP)::sp2,cp2,cphi2,sphi2,sv,cv,sv2,cv2
			REAL(DP)::su,su2,cu,cu2,stheta,ctheta,stheta2,ctheta2
			sp=SIN(p)
			cp=COS(p)
			cphi=COS(phi)
			sphi=SIN(phi)
			sp2=sp**R_TWO
			cp2=cp**R_TWO
			sphi2=sphi**R_TWO
			cphi2=cphi**R_TWO
   
			su=SIN(u)
			cu=COS(u)
			sv=SIN(v)
			cv=COS(v)

			su2=su**R_TWO
			cu2=cu**R_TWO
			sv2=sv**R_TWO
			cv2=cv**R_TWO
			stheta=SIN(theta)
			ctheta=COS(theta)
			stheta2=stheta**R_TWO
			ctheta2=ctheta**R_TWO
			INCLUDE "initial_der_phi_1_J.F90"
			
	ENDSUBROUTINE
	SUBROUTINE GET_INITAL_FOR_DPHI_INTEGRALS_ALONG_THETA_DOUBLE(cell,recv,VJ0,VJ1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::VJ0(JS:JD0,2),VJ1(JS:JD0,2)
			REAL(DP)::a,b
			ASSOCIATE(su=>cell%SinTheta_1,	sv=>cell%SinTheta_2,&
				&cu=>cell%CosTheta_1,	cv=>cell%CosTheta_2,&
				&su2=>cell%SinTheta2_1, sv2=>cell%SinTheta2_2,&
				&cu2=>cell%CosTheta2_1, cv2=>cell%CosTheta2_2,&
				&u=>cell%Theta_1,v=>cell%Theta_2,&
				&cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
				&cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
				&phi=>recv%Phi, theta=>recv%Theta,&
				&ctheta=>recv%CosTheta,stheta=>recv%SinTheta,&
				&ctheta2=>recv%CosTheta2,stheta2=>recv%SinTheta2&
				&)
				ASSOCIATE(V0=>VJ0(:,1),V1=>VJ1(:,1),&
					&sp=>cell%SinPhi_1, cp=>cell%CosPhi_1,&
					&sp2=>cell%SinPhi2_1,cp2=>cell%CosPhi2_1,& 
					&p=>cell%Phi_1)
					INCLUDE "initial_der_phi_1_J.F90"
				ENDASSOCIATE
				ASSOCIATE(V0=>VJ0(:,2),V1=>VJ1(:,2),&
					&sp=>cell%SinPhi_2, cp=>cell%CosPhi_2,&
					&sp2=>cell%SinPhi2_2,cp2=>cell%CosPhi2_2,& 
					&p=>cell%Phi_2)
					INCLUDE "initial_der_phi_1_J.F90"
				ENDASSOCIATE
			ENDASSOCIATE

	ENDSUBROUTINE
!---------------------------------------------------------------------------------!
!\eqref{initial_der_1_theta_J}  (37)
	SUBROUTINE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA_SINGLE(theta,p,phi,u,v,V0,V1)
			REAL(DP),INTENT(IN)::theta,p,u,v,phi
			REAL(DP),INTENT(INOUT)::V0(JS:JD0),V1(JS:JD0)
			REAL(DP)::sp,cp,cphi,sphi
			REAL(DP)::sp2,sq2,cp2,cphi2,sphi2,sv,cv,sv2,cv2
			REAL(DP)::su,su2,cu,cu2,stheta,ctheta,stheta2,ctheta2
			sp=SIN(p)
			cp=COS(p)
			cphi=COS(phi)
			sphi=SIN(phi)
			sp2=sp**R_TWO
			cp2=cp**R_TWO
			sphi2=sphi**R_TWO
			cphi2=cphi**R_TWO

			su=SIN(u)
			cu=COS(u)
			sv=SIN(v)
			cv=COS(v)

			su2=su**R_TWO
			cu2=cu**R_TWO
			sv2=sv**R_TWO
			cv2=cv**R_TWO
			stheta=SIN(theta)
			ctheta=COS(theta)
			stheta2=stheta**R_TWO
			ctheta2=ctheta**R_TWO
			INCLUDE "initial_der_theta_1_J.F90"
			
	ENDSUBROUTINE
	SUBROUTINE GET_INITAL_FOR_DTHETA_INTEGRALS_ALONG_THETA_DOUBLE(cell,recv,VJ0,VJ1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(INOUT)::VJ0(JS:JD0,2),VJ1(JS:JD0,2)
			REAL(DP)::a,b
			ASSOCIATE(su=>cell%SinTheta_1,	sv=>cell%SinTheta_2,&
				&cu=>cell%CosTheta_1,	cv=>cell%CosTheta_2,&
				&su2=>cell%SinTheta2_1, sv2=>cell%SinTheta2_2,&
				&cu2=>cell%CosTheta2_1, cv2=>cell%CosTheta2_2,&
				&u=>cell%Theta_1,v=>cell%Theta_2,&
				&cphi=>recv%CosPhi,sphi=>recv%SinPhi,&
				&cphi2=>recv%CosPhi2,sphi2=>recv%SinPhi2,&
				&phi=>recv%Phi, theta=>recv%Theta,&
				&ctheta=>recv%CosTheta,stheta=>recv%SinTheta,&
				&ctheta2=>recv%CosTheta2,stheta2=>recv%SinTheta2&
				&)
				ASSOCIATE(V0=>VJ0(:,1),V1=>VJ1(:,1),&
					&sp=>cell%SinPhi_1, cp=>cell%CosPhi_1,&
					&sp2=>cell%SinPhi2_1,cp2=>cell%CosPhi2_1,& 
					&p=>cell%Phi_1)
					INCLUDE "initial_der_theta_1_J.F90"
				ENDASSOCIATE
				ASSOCIATE(V0=>VJ0(:,2),V1=>VJ1(:,2),&
					&sp=>cell%SinPhi_2, cp=>cell%CosPhi_2,&
					&sp2=>cell%SinPhi2_2,cp2=>cell%CosPhi2_2,& 
					&p=>cell%Phi_2)
					INCLUDE "initial_der_theta_1_J.F90"
				ENDASSOCIATE
			ENDASSOCIATE

	ENDSUBROUTINE

!---------------------------------------------------------------------------------!
!\eqref{def_J, initial_J}  (32), (34)
	SUBROUTINE GET_INITAL_ALONG_THETA_SINGLE(a,b,u,v,V0,V1)
			REAL(DP),INTENT(IN)::a,b,u,v
			REAL(DP),INTENT(INOUT)::V0(JS:JD0),V1(JS:JD0)
			REAL(DP)::su,sv,cu,cv
			REAL(DP)::su2,sv2,cu2,cv2
			su=SIN(u)
			sv=SIN(v)
			cu=COS(u)
			cv=COS(v)
			su2=su**R_TWO
			sv2=sv**R_TWO
			cu2=cu**R_TWO
			cv2=cv**R_TWO
			INCLUDE "initial_J.F90"

	ENDSUBROUTINE

	SUBROUTINE GET_INITAL_ALONG_THETA_DOUBLE(cell,recv,w,VJ0,VJ1)
			TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
			TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
			REAL(DP),INTENT(IN)::w(2)
			REAL(DP),INTENT(INOUT)::VJ0(JS:JD0,2),VJ1(JS:JD0,2)
			REAL(DP)::b
			ASSOCIATE(	su=>cell%SinTheta_1,	sv=>cell%SinTheta_2,&
					&cu=>cell%CosTheta_1,	cv=>cell%CosTheta_2,&
					&su2=>cell%SinTheta2_1, sv2=>cell%SinTheta2_2,&
					&cu2=>cell%CosTheta2_1, cv2=>cell%CosTheta2_2,&
					&u=>cell%Theta_1,v=>cell%Theta_2,&
					&a=>recv%CosTheta&
				&)
				ASSOCIATE(V0=>VJ0(:,1),V1=>VJ1(:,1))
					b=recv%SinTheta*w(1)
					INCLUDE "initial_J.F90"
				ENDASSOCIATE
				ASSOCIATE(V0=>VJ0(:,2),V1=>VJ1(:,2))
					b=recv%SinTheta*w(2)
					INCLUDE "initial_J.F90"
				ENDASSOCIATE
			ENDASSOCIATE
!---------------------------------------------------------------------------------!
	ENDSUBROUTINE
END MODULE  GLOBAL_LATERAL_INTEGRATION_1D_MODULE

!Formulas from ../Notes/lateral_integration.pdf
!Author=Mikhail Kruglyakov
!Created=Thu 04 Oct 2018 02:26:07 PM CEST
MODULE  GLOBAL_TABULAR_INTEGRATION_MODULE
	USE DATA_TYPES_MODULE
	USE LEGENDRE_POLYNOMIALS_MODULE
	IMPLICIT NONE
	PRIVATE
	PUBLIC::CALC_LOCAL_EXPANTION_COEFFS
	CONTAINS

	SUBROUTINE CALC_LOCAL_EXPANTION_COEFFS(N,Ns,z1,z2,RES)
		INTEGER,INTENT(IN)::N,Ns
		REAL(DP),INTENT(IN)::z1,z2	
		REAL(DP),INTENT(OUT)::RES(1:N,0:Ns)
		REAL(DP)::C(0:N+Ns+1,-1:Ns)
		REAL(DP)::P(2,0:N+Ns+1),PD(0:N+Ns+1)
		REAL(DP)::C0(2,2,0:N+Ns+1),PD2(2,0:N+Ns+1)

		REAL(DP)::l,s,z(2),t1,t2,t3
		INTEGER::Jn,Js,K
		C=R_ZERO
		P(:,0)=R_ONE
		z=[z1,z2]
		l=z2-z1
		s=z2+z1
		P(:,1)=z
		K=N+Ns+1
		PD(0)=R_ZERO
		PD(1)=R_ONE
		PD2(1,0)=R_TWO/l
		PD2(2,0)=R_ZERO
		PD2(1,1)=s/l
		PD2(2,1)=R_ONE
		DO Jn=2,K
			P(:,Jn)=GET_NEXT_POL(Jn,z,P(:,Jn-1),P(:,Jn-2))
			PD(Jn)=(P(2,Jn)-P(1,Jn))/l
			PD2(:,Jn)=GET_NEXT_DELTA_POL(Jn,s,l,PD2(:,Jn-1),PD2(:,Jn-2))
		ENDDO
		PRINT*,"PD",PD2(2,K)/PD(K)-R_ONE
		PD=PD2(2,:)
		C0(:,1,1)=(P(:,2)+P(:,0))/R_TWO
		C0(:,2,1)=(P(:,2)-P(:,0))/R_TWO
		C0(:,1,2)=(P(:,3)+P(:,1))/R_TWO
		C0(:,2,2)=(P(:,3)-P(:,1))/R_TWO
!------------------------\eqref{tab_C0n}
		C(0,0)=R_ONE
		DO Jn=1,K-1 
			C(Jn,0)=(PD(Jn+1)-PD(Jn-1))/(R_TWO*Jn+R_ONE)
		ENDDO
		
		DO Jn=3,K 
			C0(:,:,Jn)=GET_NEXT_INT_POL(Jn,z,C0(:,:,Jn-1),C0(:,:,Jn-2))
		ENDDO
		RES(:,0)=C(1:N,0)
		IF (Ns==0) RETURN
!------------------------\eqref{tab_C1n}

		C(1,1)=l/6.0_DP
!		DO Jn=2,K-2 
!			t1=R_TWO+R_TWO/Jn
!			t2=R_TWO+R_ONE/Jn
!			C(Jn,1)=PD(Jn+2)*t1/t2/(R_TWO*Jn+R_THREE)-&
!				&PD(Jn+1)*s/(R_TWO*Jn+R_ONE)+&
!				&PD(Jn)*R_TWO/(R_TWO*Jn-R_ONE)/(R_TWO*Jn+R_THREE)+&
!				&PD(Jn-1)*s/(R_TWO*Jn+R_ONE)-&
!				&PD(Jn-2)*R_TWO/t2/(R_TWO*Jn-R_ONE)
!			C(Jn,1)=C(Jn,1)/l
!		ENDDO
!		RES(:,1)=C(1:N,1)
!		IF (Ns==1) RETURN
!------------------------\eqref{tab_Csn_rec}
		DO Js=1,Ns
			DO Jn=0,Js-1
				C(Jn,Js)=R_ZERO
			ENDDO
			C(Js,Js)=(l/R_TWO)**Js/(R_TWO*Js+R_ONE)
			DO Jn=Js+1,K-Js-1
				t1=R_ONE/Jn
				t2=R_ONE+t1
				t3=R_TWO+t1
				C(Jn,Js)=C(Jn+1,Js-1)*t2/t3*(R_TWO*Js-R_ONE)/Js*R_TWO/l+&
					&C(Jn-1,Js-1)/t3*(R_TWO*Js-R_ONE)/Js*R_TWO/l-&
					&C(Jn,Js-1)*s/l*(R_TWO*Js-R_ONE)/Js-&
					&C(Jn,Js-2)*(R_ONE-R_ONE/Js)
			ENDDO
		ENDDO
		RES(:,1:Ns)=C(1:N,1:Ns)
	ENDSUBROUTINE
END MODULE  GLOBAL_TABULAR_INTEGRATION_MODULE


!File=lateral_integraion_api.F90
!Author=Mikhail Kruglyakov
!Created=Mon 01 Oct 2018 08:11:28 PM CEST
!Last Modified=Mon 01 Oct 2018 08:11:28 PM CEST
MODULE  LATERAL_INTEGRATION_C_API_MODULE 
	 USE ISO_C_BINDING
	 USE GLOBAL_LATERAL_INTEGRATION_2D_MODULE
	 USE GLOBAL_LATERAL_INTEGRATION_1D_MODULE
IMPLICIT NONE
	 CONTAINS
		FUNCTION COMPUTE_G_THETA_THETA_P(N,phi,theta,phi1,&
				&phi2,theta1,theta2,res1,res2) RESULT(RES)&
					&BIND(C,name='compute_g_theta_theta_p')
			INTEGER,VALUE,INTENT(IN)::N
			REAL(C_DOUBLE),VALUE,INTENT(IN)::phi,theta,phi1,phi2
			REAL(C_DOUBLE),VALUE,INTENT(IN)::theta1,theta2
			TYPE(C_PTR),VALUE,INTENT(IN)::res1,res2
			INTEGER(C_INT)::RES
			REAL(C_DOUBLE),POINTER::pres1(:),pres2(:)
			REAL(DP)::f_phi,f_theta,f_phi1,f_phi2
			REAL(DP)::f_theta1,f_theta2
			REAL(DP)::RESI(I0:IDC,0:N)
			REAL(DP)::RESB(BS:BDD0,0:N)
			RES=0
			IF (KIND(phi) /= DP) RES=1
			f_phi=phi
			f_theta=theta
			f_phi1=phi1
			f_phi2=phi2
			f_theta1=theta1
			f_theta2=theta2
			CALL COMPUTE_DERIV_THETA_INTEGRALS_B(N,f_phi,f_theta,&
				&f_phi1,f_phi2,f_theta1,f_theta2,RESB,RESI)
			CALL C_F_POINTER(res1,pres1,[N])
			CALL C_F_POINTER(res2,pres2,[N])
			pres1=RESB(BC,1:N)
			pres2=RESI(I0,1:N)
		ENDFUNCTION
		FUNCTION COMPUTE_G_THETA_THETA_T(N,phi,theta,phi1,&
				&phi2,theta1,theta2,res1) RESULT(RES)&
					&BIND(C,name='compute_g_theta_theta_t')
			INTEGER,VALUE,INTENT(IN)::N
			REAL(C_DOUBLE),VALUE,INTENT(IN)::phi,theta,phi1,phi2
			REAL(C_DOUBLE),VALUE,INTENT(IN)::theta1,theta2
			TYPE(C_PTR),VALUE,INTENT(IN)::res1
			INTEGER(C_INT)::RES
			REAL(C_DOUBLE),POINTER::pres1(:)
			REAL(DP)::f_phi,f_theta,f_phi1,f_phi2
			REAL(DP)::f_theta1,f_theta2
			REAL(DP)::RESJ1(JS:JD0,0:N)
			REAL(DP)::RESJ2(JS:JD0,0:N)
			RES=0
			IF (KIND(phi) /= DP) RES=1
			f_phi=phi
			f_theta=theta
			f_phi1=phi1
			f_phi2=phi2
			f_theta1=theta1
			f_theta2=theta2
			CALL COMPUTE_DPHI_INTEGRALS_ALONG_THETA(N,f_theta,f_phi1,f_theta1,f_theta2,f_phi,RESJ1) 
			CALL COMPUTE_DPHI_INTEGRALS_ALONG_THETA(N,f_theta,f_phi2,f_theta1,f_theta2,f_phi,RESJ2) 
			CALL C_F_POINTER(res1,pres1,[N])
			pres1=RESJ2(J0,1:N)-RESJ2(J0,1:N)
		ENDFUNCTION
END MODULE  LATERAL_INTEGRATION_C_API_MODULE
